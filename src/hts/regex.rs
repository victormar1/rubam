//! POSIX extended regular expressions on bytes, with the escapes of the GNU C
//! library, for the filters that htslib gives to `regcomp`.

/// Bytes a position may have, one bit each.
type Set = [u64; 4];

const MAX_REPEAT: u32 = 0x7fff;
/// Steps of an expression, and parts its repetitions copy.
const MAX_SIZE: usize = 1 << 16;
/// Groups or repetitions inside each other.
const MAX_DEPTH: usize = 200;

#[derive(Clone, Copy, Debug)]
enum Place {
    Start,
    End,
    Boundary,
    Inside,
    WordStart,
    WordEnd,
}

#[derive(Debug)]
enum Node {
    Set(Set),
    At(Place),
    Sequence(Vec<Node>),
    Either(Vec<Node>),
    Repeat(Box<Node>, u32, Option<u32>),
}

#[derive(Clone, Debug)]
enum Step {
    Set(Set),
    At(Place),
    /// Goes on at both places.
    Fork(usize, usize),
    Jump(usize),
    Found,
}

#[derive(Clone, Debug)]
pub struct Regex {
    steps: Vec<Step>,
}

fn is_word(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_'
}

fn set_of(test: impl Fn(u8) -> bool) -> Set {
    let mut set = Set::default();
    for c in (0..=255).filter(|&c| test(c)) {
        set[usize::from(c >> 6)] |= 1 << (c & 63);
    }
    set
}

/// Whether text has this byte: missing qualities, 255, are not characters.
fn is_character(c: u8) -> bool {
    !matches!(c, 0xc0 | 0xc1 | 0xf5..)
}

fn has(set: &Set, c: u8) -> bool {
    set[usize::from(c >> 6)] >> (c & 63) & 1 != 0
}

struct Parser<'a> {
    rest: &'a [u8],
    depth: usize,
}

impl Parser<'_> {
    fn eat(&mut self, text: &[u8]) -> bool {
        let rest = self.rest.strip_prefix(text);
        self.rest = rest.unwrap_or(self.rest);
        rest.is_some()
    }

    fn next(&mut self) -> Option<u8> {
        let (&first, rest) = self.rest.split_first()?;
        self.rest = rest;
        Some(first)
    }

    fn either(&mut self) -> Option<Node> {
        let mut choices = vec![self.sequence()?];
        while self.eat(b"|") {
            choices.push(self.sequence()?);
        }
        Some(Node::Either(choices))
    }

    fn sequence(&mut self) -> Option<Node> {
        let mut parts = Vec::new();
        while let Some(&next) = self.rest.first() {
            if next == b'|' || (next == b')' && self.depth > 0) {
                break;
            }
            let mut part = self.atom()?;
            let mut repeats = 0;
            // An anchor cannot be repeated.
            while !matches!(part, Node::At(_)) {
                let (least, most) = match self.rest.first() {
                    Some(b'*') => (0, None),
                    Some(b'+') => (1, None),
                    Some(b'?') => (0, Some(1)),
                    Some(b'{') => self.bounds()?,
                    _ => break,
                };
                self.next();
                repeats += 1;
                if repeats > MAX_DEPTH {
                    return None;
                }
                part = Node::Repeat(Box::new(part), least, most);
            }
            parts.push(part);
        }
        Some(Node::Sequence(parts))
    }

    /// The numbers of `{2,3}`, up to the closing brace.
    fn bounds(&mut self) -> Option<(u32, Option<u32>)> {
        self.next();
        let least = self.number();
        let (least, most) = if self.eat(b",") {
            (least.unwrap_or(0), self.number())
        } else {
            (least?, least)
        };
        let valid = least.max(most.unwrap_or(0)) <= MAX_REPEAT && most.is_none_or(|n| n >= least);
        (valid && self.rest.first() == Some(&b'}')).then_some((least, most))
    }

    fn number(&mut self) -> Option<u32> {
        let mut number = None;
        while let Some(digit @ b'0'..=b'9') = self.rest.first() {
            let tens = number.unwrap_or(0u32).saturating_mul(10);
            number = Some(tens.saturating_add(u32::from(digit - b'0')));
            self.next();
        }
        number
    }

    fn atom(&mut self) -> Option<Node> {
        let one = |c: u8| Some(Node::Set(set_of(|x| x == c)));
        match self.next()? {
            b'(' => {
                if self.depth == MAX_DEPTH {
                    return None;
                }
                self.depth += 1;
                let node = self.either()?;
                self.depth -= 1;
                self.eat(b")").then_some(node)
            }
            b'[' => self.bracket().map(Node::Set),
            b'.' => Some(Node::Set(set_of(is_character))),
            b'^' => Some(Node::At(Place::Start)),
            b'$' => Some(Node::At(Place::End)),
            b'*' | b'+' | b'?' | b'{' => None,
            b'\\' => match self.next()? {
                b'w' => Some(Node::Set(set_of(is_word))),
                b'W' => Some(Node::Set(set_of(|c| !is_word(c)))),
                b's' => Some(Node::Set(set_of(is_space))),
                b'S' => Some(Node::Set(set_of(|c| !is_space(c)))),
                b'b' => Some(Node::At(Place::Boundary)),
                b'B' => Some(Node::At(Place::Inside)),
                b'<' => Some(Node::At(Place::WordStart)),
                b'>' => Some(Node::At(Place::WordEnd)),
                b'`' => Some(Node::At(Place::Start)),
                b'\'' => Some(Node::At(Place::End)),
                // Back references would need another kind of search.
                b'1'..=b'9' => None,
                c => one(c),
            },
            c => one(c),
        }
    }

    /// What is after the `[` of a bracket expression.
    fn bracket(&mut self) -> Option<Set> {
        let negated = self.eat(b"^");
        let mut set = Set::default();
        let mut first = true;
        while first || !self.eat(b"]") {
            first = false;
            if self.eat(b"[:") {
                let end = self.rest.windows(2).position(|w| w == b":]")?;
                let class = set_of(class(&self.rest[..end])?);
                self.rest = &self.rest[end + 2..];
                set.iter_mut().zip(class).for_each(|(a, b)| *a |= b);
                continue;
            }
            let low = self.element()?;
            let mut high = low;
            if self.rest.first() == Some(&b'-') && !matches!(self.rest.get(1), None | Some(b']')) {
                self.next();
                high = self.element()?;
                if high < low {
                    return None;
                }
            }
            let range = set_of(|c| (low..=high).contains(&c));
            set.iter_mut().zip(range).for_each(|(a, b)| *a |= b);
        }
        Some(if negated {
            set_of(|c| is_character(c) && !has(&set, c))
        } else {
            set
        })
    }

    /// One byte of a bracket expression, which may be written `[.x.]` or `[=x=]`.
    fn element(&mut self) -> Option<u8> {
        for mark in *b".=" {
            if self.eat(&[b'[', mark]) {
                let c = self.next()?;
                return self.eat(&[mark, b']']).then_some(c);
            }
        }
        self.next()
    }
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

fn class(name: &[u8]) -> Option<fn(u8) -> bool> {
    Some(match name {
        b"alpha" => |c| c.is_ascii_alphabetic(),
        b"digit" => |c| c.is_ascii_digit(),
        b"alnum" => |c| c.is_ascii_alphanumeric(),
        b"upper" => |c| c.is_ascii_uppercase(),
        b"lower" => |c| c.is_ascii_lowercase(),
        b"space" => is_space,
        b"blank" => |c| matches!(c, b' ' | b'\t'),
        b"punct" => |c| c.is_ascii_punctuation(),
        b"print" => |c| matches!(c, b' '..=b'~'),
        b"graph" => |c| c.is_ascii_graphic(),
        b"cntrl" => |c| c.is_ascii_control(),
        b"xdigit" => |c| c.is_ascii_hexdigit(),
        _ => return None,
    })
}

#[derive(Default)]
struct Compiler {
    steps: Vec<Step>,
    copies: usize,
}

impl Compiler {
    /// Adds the steps of a node. None if there are too many.
    fn add(&mut self, node: &Node) -> Option<()> {
        self.copies += 1;
        if self.steps.len().max(self.copies) > MAX_SIZE {
            return None;
        }
        match node {
            Node::Set(set) => self.steps.push(Step::Set(*set)),
            Node::At(place) => self.steps.push(Step::At(*place)),
            Node::Sequence(parts) => parts.iter().try_for_each(|part| self.add(part))?,
            Node::Either(choices) => {
                let mut ends = Vec::new();
                for (i, choice) in choices.iter().enumerate() {
                    let fork = self.steps.len();
                    if i + 1 == choices.len() {
                        self.add(choice)?;
                        break;
                    }
                    self.steps.push(Step::Jump(0));
                    self.add(choice)?;
                    ends.push(self.steps.len());
                    self.steps.push(Step::Jump(0));
                    self.steps[fork] = Step::Fork(fork + 1, self.steps.len());
                }
                for at in ends {
                    self.steps[at] = Step::Jump(self.steps.len());
                }
            }
            Node::Repeat(part, least, most) => {
                for _ in 0..*least {
                    self.add(part)?;
                }
                let start = self.steps.len();
                let mut forks = Vec::new();
                for _ in 0..most.map_or(1, |most| most - least) {
                    forks.push(self.steps.len());
                    self.steps.push(Step::Jump(0));
                    self.add(part)?;
                }
                if most.is_none() {
                    self.steps.push(Step::Jump(start));
                }
                for at in forks {
                    self.steps[at] = Step::Fork(at + 1, self.steps.len());
                }
            }
        }
        Some(())
    }
}

impl Regex {
    /// None if the expression is not valid.
    pub fn new(text: &[u8]) -> Option<Self> {
        let mut parser = Parser {
            rest: text,
            depth: 0,
        };
        let mut compiler = Compiler::default();
        compiler.add(&parser.either()?)?;
        compiler.steps.push(Step::Found);
        Some(Self {
            steps: compiler.steps,
        })
    }

    /// Whether a part of the text matches.
    pub fn is_match(&self, text: &[u8]) -> bool {
        // Step `i` is already in the list of position `seen[i] - 1`.
        let mut seen = vec![0; self.steps.len()];
        let (mut now, mut then, mut todo) = (Vec::new(), Vec::new(), Vec::new());
        for at in 0..=text.len() {
            todo.push(0);
            todo.append(&mut now);
            while let Some(i) = todo.pop() {
                if std::mem::replace(&mut seen[i], at + 1) == at + 1 {
                    continue;
                }
                match &self.steps[i] {
                    Step::Found => return true,
                    Step::Jump(next) => todo.push(*next),
                    Step::Fork(a, b) => todo.extend([*a, *b]),
                    Step::At(place) if holds(*place, text, at) => todo.push(i + 1),
                    Step::Set(set) if text.get(at).is_some_and(|&c| has(set, c)) => {
                        then.push(i + 1);
                    }
                    _ => {}
                }
            }
            std::mem::swap(&mut now, &mut then);
        }
        false
    }
}

fn holds(place: Place, text: &[u8], at: usize) -> bool {
    let before = at > 0 && is_word(text[at - 1]);
    let after = text.get(at).is_some_and(|&c| is_word(c));
    match place {
        Place::Start => at == 0,
        Place::End => at == text.len(),
        Place::Boundary => before != after,
        Place::Inside => before == after,
        Place::WordStart => !before && after,
        Place::WordEnd => before && !after,
    }
}

#[cfg(test)]
mod tests {
    use super::Regex;

    #[test]
    fn finds_what_posix_does() {
        let cases: &[(&str, &str, bool)] = &[
            ("", "", true),
            ("b", "abc", true),
            ("^b", "abc", false),
            ("^(ab|a)(c|bcd)$", "abcd", true),
            ("a{2,3}$", "baaaa", true),
            ("^a{2,3}$", "aaaa", false),
            ("^(a*)*$", "aaab", false),
            ("[^[:digit:]]", "0123", false),
            ("[]a-]+$", "x]-a", true),
            ("x+y?z", "xz", true),
            (r"\bread\.[0-9]+\>", "a read.12 b", true),
            (")", "a)", true),
            ("(|a)b", "b", true),
        ];
        for (pattern, text, expected) in cases {
            let found = Regex::new(pattern.as_bytes()).map(|r| r.is_match(text.as_bytes()));
            assert_eq!(found, Some(*expected), "{pattern} in {text}");
        }
        for pattern in [
            "*a", "a|*b", "(a", "[a", "a{2", "a{3,2}", "[b-a]", "a\\", "^*",
        ] {
            assert!(Regex::new(pattern.as_bytes()).is_none(), "{pattern}");
        }
        for part in ["(", "a*", "()*", "(){9999}"] {
            let _ = Regex::new(part.repeat(100_000).as_bytes());
        }
        let nested = format!("(((){0}){0}){0}", "{32767}");
        assert!(Regex::new(nested.as_bytes()).is_none());
    }
}
