//! Filter expressions on alignments, as `samtools view -e` and the `filter`
//! format option take them.

use super::{
    bam::{find_aux, Header, Record},
    log,
    regex::Regex,
    sam,
};
use std::{borrow::Cow, collections::HashMap, io, sync::OnceLock};

/// Groups or operators inside each other.
const MAX_DEPTH: usize = 100;

#[derive(Clone, Copy, Debug)]
enum Field {
    Cigar,
    End,
    /// The bits of the flag that are in this mask.
    Flag(u16),
    HardClipped,
    Library,
    Mapq,
    MatePosition,
    MateName,
    MateTid,
    Operations,
    Position,
    QueryLength,
    Name,
    Qualities,
    ReferenceLength,
    ReferenceName,
    Tid,
    Sequence,
    SoftClipped,
    TemplateLength,
}

/// Names of the fields. An operator or a space may follow them at once.
const FIELDS: &[(&[u8], Field)] = &[
    (b"cigar", Field::Cigar),
    (b"endpos", Field::End),
    (b"flag.paired", Field::Flag(0x1)),
    (b"flag.proper_pair", Field::Flag(0x2)),
    (b"flag.unmap", Field::Flag(0x4)),
    (b"flag.munmap", Field::Flag(0x8)),
    (b"flag.reverse", Field::Flag(0x10)),
    (b"flag.mreverse", Field::Flag(0x20)),
    (b"flag.read1", Field::Flag(0x40)),
    (b"flag.read2", Field::Flag(0x80)),
    (b"flag.secondary", Field::Flag(0x100)),
    (b"flag.qcfail", Field::Flag(0x200)),
    (b"flag.dup", Field::Flag(0x400)),
    (b"flag.supplementary", Field::Flag(0x800)),
    (b"flag", Field::Flag(0xffff)),
    (b"hclen", Field::HardClipped),
    (b"library", Field::Library),
    (b"mapq", Field::Mapq),
    (b"mpos", Field::MatePosition),
    (b"mrname", Field::MateName),
    (b"mrefid", Field::MateTid),
    (b"ncigar", Field::Operations),
    (b"pos", Field::Position),
    (b"pnext", Field::MatePosition),
    (b"qlen", Field::QueryLength),
    (b"qname", Field::Name),
    (b"qual", Field::Qualities),
    (b"rlen", Field::ReferenceLength),
    (b"rname", Field::ReferenceName),
    (b"rnext", Field::MateName),
    (b"refid", Field::Tid),
    (b"seq", Field::Sequence),
    (b"sclen", Field::SoftClipped),
    (b"tlen", Field::TemplateLength),
];

#[derive(Clone, Copy, Debug, PartialEq)]
enum Function {
    Avg,
    Default,
    Exists,
    Exp,
    Length,
    Log,
    Min,
    Max,
    Pow,
    Sqrt,
}

const FUNCTIONS: &[(&[u8], Function)] = &[
    (b"avg(", Function::Avg),
    (b"default(", Function::Default),
    (b"exists(", Function::Exists),
    (b"exp(", Function::Exp),
    (b"length(", Function::Length),
    (b"log(", Function::Log),
    (b"min(", Function::Min),
    (b"max(", Function::Max),
    (b"pow(", Function::Pow),
    (b"sqrt(", Function::Sqrt),
];

#[derive(Clone, Copy, Debug, PartialEq)]
enum Op {
    Plus,
    Minus,
    Times,
    Divide,
    Modulo,
    And,
    Xor,
    Or,
    Greater,
    GreaterEqual,
    Less,
    LessEqual,
    Equal,
    Different,
    Matches,
    MatchesNot,
    Both,
    Any,
    Not,
    Complement,
}

type Child = Box<Node>;

#[derive(Clone, Debug)]
enum Node {
    Number(f64),
    Text(Vec<u8>),
    Field(Field),
    Tag([u8; 2]),
    Call(Function, Child, Option<Child>),
    Unary(Op, Child),
    /// Operators of one level, from left to right.
    Chain(Child, Vec<(Op, Node)>),
    Compare(Child, Op, Child),
    /// With the pattern, unless it depends on the record. None if it is not valid.
    Search(Child, bool, Child, Option<Option<Regex>>),
}

/// A value and its truth, which it may have without being a number or a text: a
/// tag is true if it is there, even with the value 0.
#[derive(Clone, Default)]
struct Value<'a> {
    is_text: bool,
    is_true: bool,
    text: Option<Cow<'a, [u8]>>,
    number: f64,
}

impl<'a> Value<'a> {
    fn exists(&self) -> bool {
        if self.is_text {
            self.text.is_some()
        } else {
            !self.number.is_nan()
        }
    }

    fn undefine(&mut self) {
        *self = Self {
            number: f64::NAN,
            text: self.text.take(),
            ..Self::default()
        };
    }

    fn set_number(&mut self, number: f64) {
        self.is_text = false;
        self.number = number;
    }

    /// Sets the result of a test.
    fn set_truth(&mut self, truth: bool) {
        self.set_number(f64::from(u8::from(truth)));
        self.is_true = truth;
    }

    fn set_text(&mut self, text: impl Into<Cow<'a, [u8]>>) {
        self.is_text = true;
        self.text = Some(text.into());
    }

    /// The text of a value that is one, up to its first zero.
    fn text(&self) -> Option<&[u8]> {
        let text = self.text.as_deref()?;
        text.split(|&c| c == 0).next()
    }

    fn holds(&self) -> bool {
        self.is_true || (self.is_text && self.text.is_some()) || self.number != 0.0
    }
}

/// `(int64_t) value`, with the result of the processors for what does not fit.
fn integer(value: f64) -> i64 {
    if value >= -(2f64.powi(63)) && value < 2f64.powi(63) {
        value as i64
    } else {
        i64::MIN
    }
}

struct Parser<'a> {
    rest: &'a [u8],
    depth: usize,
}

impl Parser<'_> {
    fn skip_blanks(&mut self) {
        while let [b' ' | b'\t', rest @ ..] = self.rest {
            self.rest = rest;
        }
    }

    fn eat(&mut self, text: &[u8]) -> bool {
        let rest = self.rest.strip_prefix(text);
        self.rest = rest.unwrap_or(self.rest);
        rest.is_some()
    }

    fn find<T: Copy>(&mut self, names: &[(&[u8], T)]) -> Option<T> {
        let &(name, value) = names.iter().find(|(name, _)| self.rest.starts_with(name))?;
        self.eat(name);
        Some(value)
    }

    /// The first of these operators that is next.
    fn operator(&mut self, names: &[(&[u8], Op)]) -> Option<Op> {
        self.skip_blanks();
        self.find(names)
    }

    fn deeper<T>(&mut self, parse: impl FnOnce(&mut Self) -> Option<T>) -> Option<T> {
        if self.depth == MAX_DEPTH {
            return None;
        }
        self.depth += 1;
        let parsed = parse(self);
        self.depth -= 1;
        parsed
    }

    /// `&&` and `||` have the same level.
    fn expression(&mut self) -> Option<Node> {
        self.deeper(|this| this.chain(6))
    }

    fn chain(&mut self, level: usize) -> Option<Node> {
        const LEVELS: [&[(&[u8], Op)]; 7] = [
            &[],
            &[(b"*", Op::Times), (b"/", Op::Divide), (b"%", Op::Modulo)],
            &[(b"+", Op::Plus), (b"-", Op::Minus)],
            &[(b"&", Op::And)],
            &[(b"^", Op::Xor)],
            &[(b"|", Op::Or)],
            &[(b"&&", Op::Both), (b"||", Op::Any)],
        ];
        let operand = |this: &mut Self| match level {
            1 => this.unary(),
            6 => this.equality(),
            _ => this.chain(level - 1),
        };
        let first = operand(self)?;
        let mut others = Vec::new();
        loop {
            self.skip_blanks();
            if level < 6 && (self.rest.starts_with(b"&&") || self.rest.starts_with(b"||")) {
                break;
            }
            let Some(op) = self.find(LEVELS[level]) else {
                break;
            };
            others.push((op, operand(self)?));
        }
        Some(if others.is_empty() {
            first
        } else {
            Node::Chain(first.into(), others)
        })
    }

    /// Goes from right to left: `a == b == c` is `a == (b == c)`.
    fn equality(&mut self) -> Option<Node> {
        let left = self.comparison()?;
        let found = self.operator(&[
            (b"==", Op::Equal),
            (b"!=", Op::Different),
            (b"=~", Op::Matches),
            (b"!~", Op::MatchesNot),
        ]);
        let Some(op) = found else {
            return Some(left);
        };
        let right = self.deeper(Self::equality)?;
        Some(match op {
            Op::Matches | Op::MatchesNot => {
                let regex = match &right {
                    Node::Text(text) => Some(Regex::new(text)),
                    _ => None,
                };
                Node::Search(left.into(), op == Op::Matches, right.into(), regex)
            }
            _ => Node::Compare(left.into(), op, right.into()),
        })
    }

    fn comparison(&mut self) -> Option<Node> {
        let left = self.chain(5)?;
        let found = self.operator(&[
            (b">=", Op::GreaterEqual),
            (b">", Op::Greater),
            (b"<=", Op::LessEqual),
            (b"<", Op::Less),
        ]);
        let Some(op) = found else {
            return Some(left);
        };
        let right = self.deeper(Self::comparison)?;
        Some(Node::Compare(left.into(), op, right.into()))
    }

    fn unary(&mut self) -> Option<Node> {
        let signs: &[(&[u8], Op)] = &[(b"+", Op::Plus), (b"-", Op::Minus)];
        if let Some(op) = self.operator(signs) {
            return Some(Node::Unary(op, self.simple()?.into()));
        }
        match self.find(&[(b"!", Op::Not), (b"~", Op::Complement)]) {
            Some(op) => Some(Node::Unary(op, self.deeper(Self::unary)?.into())),
            None => self.simple(),
        }
    }

    fn simple(&mut self) -> Option<Node> {
        self.skip_blanks();
        if self.eat(b"(") {
            let node = self.expression()?;
            self.skip_blanks();
            return self.eat(b")").then_some(node);
        }
        if let Some(number) = self.number() {
            return Some(Node::Number(number));
        }
        if self.eat(b"\"") {
            return self.quoted().map(Node::Text);
        }
        if let [b'[', a, b, b']', rest @ ..] = self.rest {
            self.rest = rest;
            return Some(Node::Tag([*a, *b]));
        }
        if let Some(field) = self.find(FIELDS) {
            // An unknown flag is not the whole flag.
            let whole = matches!(field, Field::Flag(0xffff));
            return (!whole || self.rest.first() != Some(&b'.')).then_some(Node::Field(field));
        }
        let function = self.find(FUNCTIONS)?;
        let first = self.expression()?;
        let mut second = None;
        if matches!(function, Function::Default | Function::Pow) {
            if !self.eat(b",") {
                return None;
            }
            second = Some(self.expression()?.into());
        }
        self.skip_blanks();
        self.eat(b")")
            .then_some(Node::Call(function, first.into(), second))
    }

    /// The text up to the closing quote.
    fn quoted(&mut self) -> Option<Vec<u8>> {
        let mut text = Vec::new();
        loop {
            let (&c, rest) = self.rest.split_first()?;
            self.rest = rest;
            match c {
                b'"' => return Some(text),
                b'\\' => {
                    let (&c, rest) = self.rest.split_first()?;
                    self.rest = rest;
                    match c {
                        b'"' | b'\\' => text.push(c),
                        b't' => text.push(b'\t'),
                        b'n' => text.push(b'\n'),
                        b'r' => text.push(b'\r'),
                        // Kept whole, for the regular expressions.
                        _ => text.extend([b'\\', c]),
                    }
                }
                _ => text.push(c),
            }
        }
    }

    /// The longest number that starts here, as `strtod`.
    fn number(&mut self) -> Option<f64> {
        let text = self.rest.trim_ascii_start();
        let digits = |text: &[u8]| text.iter().take_while(|c| c.is_ascii_digit()).count();
        let sign = usize::from(matches!(text.first(), Some(b'+' | b'-')));
        let body = &text[sign..];
        let lower = body[..body.len().min(8)].to_ascii_lowercase();
        let (value, size) = if lower.starts_with(b"infinity") {
            (f64::INFINITY, 8)
        } else if lower.starts_with(b"inf") {
            (f64::INFINITY, 3)
        } else if lower.starts_with(b"nan") {
            (f64::NAN, 3)
        } else if lower.starts_with(b"0x") && hexadecimal(&body[2..]).1 > 0 {
            let (value, size) = hexadecimal(&body[2..]);
            (value, size + 2)
        } else {
            let whole = digits(body);
            let mut size = whole;
            if body.get(size) == Some(&b'.') {
                let decimals = digits(&body[size + 1..]);
                if whole + decimals == 0 {
                    return None;
                }
                size += 1 + decimals;
            }
            if size == 0 {
                return None;
            }
            if let Some(b'e' | b'E') = body.get(size) {
                let signed = usize::from(matches!(body.get(size + 1), Some(b'+' | b'-')));
                let exponent = digits(&body[size + 1 + signed..]);
                if exponent > 0 {
                    size += 1 + signed + exponent;
                }
            }
            let number = std::str::from_utf8(&body[..size]).ok()?;
            (number.parse().ok()?, size)
        };
        let negative = text.first() == Some(&b'-');
        self.rest = &body[size..];
        Some(if negative { -value } else { value })
    }
}

/// Value and size of the hexadecimal number after `0x`. The size is 0 if none.
fn hexadecimal(text: &[u8]) -> (f64, usize) {
    let (mut value, mut size, mut count, mut scale) = (0.0, 0, 0, 0);
    let mut point = false;
    for &c in text {
        match char::from(c).to_digit(16) {
            Some(digit) => {
                value = value * 16.0 + f64::from(digit);
                count += 1;
                scale -= if point { 4 } else { 0 };
            }
            None if c == b'.' && !point => point = true,
            None => break,
        }
        size += 1;
    }
    if count == 0 {
        return (0.0, 0);
    }
    if let [b'p' | b'P', rest @ ..] = &text[size..] {
        let sign = usize::from(matches!(rest.first(), Some(b'+' | b'-')));
        let digits = rest[sign..].iter().take_while(|c| c.is_ascii_digit());
        let digits = digits.count();
        if digits > 0 {
            let number = std::str::from_utf8(&rest[..sign + digits]).unwrap_or_default();
            scale += number.parse().unwrap_or(0).clamp(-9999, 9999);
            size += 1 + sign + digits;
        }
    }
    (value * 2f64.powi(scale), size)
}

/// A record cannot be tested.
struct Failure;

/// An expression that keeps some records.
#[derive(Clone, Debug)]
pub struct Filter {
    /// None if the text is not an expression, which only fails with a record.
    node: Option<Node>,
    /// Libraries of the read groups.
    libraries: OnceLock<HashMap<Vec<u8>, Vec<u8>>>,
}

impl Filter {
    pub fn new(text: &str) -> Self {
        let mut parser = Parser {
            rest: text.as_bytes(),
            depth: 0,
        };
        let node = parser.expression().filter(|_| parser.rest.is_empty());
        Self {
            node,
            libraries: OnceLock::new(),
        }
    }

    /// Whether the expression is true for a record.
    pub fn accepts(&self, header: &Header, record: &Record) -> io::Result<bool> {
        let mut value = Value::default();
        let done = match &self.node {
            Some(node) => self.eval(node, header, record, &mut value),
            None => Err(Failure),
        };
        if done.is_err() {
            let reason = "Couldn't process filter expression";
            log::error!("sam_passes_filter", "{reason}");
            return Err(io::Error::new(io::ErrorKind::InvalidData, reason));
        }
        Ok(value.is_true
            || if value.is_text {
                value.text.is_some()
            } else {
                value.exists() && value.number != 0.0
            })
    }

    /// Every part is evaluated, even if another one is enough for the result: a
    /// failure anywhere is a failure of the whole.
    fn eval<'a>(
        &'a self,
        node: &'a Node,
        header: &'a Header,
        record: &'a Record,
        out: &mut Value<'a>,
    ) -> Result<(), Failure> {
        match node {
            Node::Number(number) => out.set_number(*number),
            Node::Text(text) => out.set_text(&text[..]),
            Node::Field(field) => self.field(*field, header, record, out),
            Node::Tag(tag) => read_tag(*tag, record, out)?,
            Node::Call(function, first, second) => {
                self.eval(first, header, record, out)?;
                let mut other = Value::default();
                if let Some(second) = second {
                    self.eval(second, header, record, &mut other)?;
                }
                call(*function, out, other)?;
            }
            Node::Unary(op, operand) => {
                self.eval(operand, header, record, out)?;
                unary(*op, out)?;
            }
            Node::Chain(first, others) => {
                self.eval(first, header, record, out)?;
                for (op, node) in others {
                    let mut other = Value::default();
                    self.eval(node, header, record, &mut other)?;
                    match op {
                        Op::Both | Op::Any => logic(*op, out, &other),
                        _ if !out.exists() || !other.exists() => out.undefine(),
                        _ if out.is_text || other.is_text => return Err(Failure),
                        _ => arithmetic(*op, out, other.number),
                    }
                }
            }
            Node::Compare(left, op, right) => {
                self.eval(left, header, record, out)?;
                let mut other = Value::default();
                self.eval(right, header, record, &mut other)?;
                if out.exists() && other.exists() {
                    out.set_truth(compare(*op, out, &other));
                } else {
                    out.undefine();
                }
            }
            Node::Search(left, expected, right, regex) => {
                self.eval(left, header, record, out)?;
                let mut other = Value::default();
                self.eval(right, header, record, &mut other)?;
                if !out.is_text || !other.is_text {
                    return Err(Failure);
                }
                match (out.text(), other.text()) {
                    (Some(text), Some(pattern)) => {
                        let made;
                        let regex = match regex {
                            Some(regex) => regex,
                            None => {
                                made = Regex::new(pattern);
                                &made
                            }
                        };
                        let found = regex.as_ref().ok_or(Failure)?.is_match(text);
                        out.set_truth(found == *expected);
                    }
                    (None, Some(_)) => out.set_truth(false),
                    _ => out.undefine(),
                }
            }
        }
        Ok(())
    }

    fn field<'a>(
        &'a self,
        field: Field,
        header: &'a Header,
        record: &'a Record,
        out: &mut Value<'a>,
    ) {
        let name = |tid: i32| {
            let name = usize::try_from(tid).ok().and_then(|i| header.names.get(i));
            name.map_or(&b"*"[..], Vec::as_slice)
        };
        let clipped = |op: Option<u32>, kind: u32| {
            let length = op.filter(|op| op & 0xf == kind).map(|op| op >> 4);
            length.unwrap_or(0)
        };
        let number = match field {
            Field::Cigar => {
                let mut text = Vec::new();
                sam::push_cigar(&mut text, record);
                return out.set_text(text);
            }
            Field::Library => return out.set_text(self.library(header, record)),
            Field::MateName => return out.set_text(name(record.mtid)),
            Field::ReferenceName => return out.set_text(name(record.tid)),
            Field::Name => return out.set_text(record.qname()),
            Field::Qualities => return out.set_text(record.qual()),
            Field::Sequence => {
                let mut text = Vec::new();
                let length = record.qual().len();
                sam::unpack_bases(record.packed_seq(), length, &mut text);
                return out.set_text(text);
            }
            Field::End => record.end() as f64,
            Field::Flag(mask) => f64::from(record.flag & mask),
            Field::HardClipped => {
                let mut ops = record.cigar();
                let left = clipped(ops.next(), 5);
                f64::from(left.wrapping_add(clipped(ops.next_back(), 5)))
            }
            Field::SoftClipped => {
                let hard = |op: &u32| op & 0xf == 5;
                let mut ops = record.cigar().peekable();
                ops.next_if(hard);
                let left = clipped(ops.next(), 4);
                let mut ops = ops.rev().peekable();
                ops.next_if(hard);
                f64::from(left.wrapping_add(clipped(ops.next(), 4)))
            }
            Field::Mapq => f64::from(record.mapq),
            Field::MatePosition => (record.mpos + 1) as f64,
            Field::MateTid => f64::from(record.mtid),
            Field::Operations => f64::from(record.n_cigar),
            Field::Position => (record.pos + 1) as f64,
            Field::QueryLength => record.cigar_lengths().0 as f64,
            Field::ReferenceLength => record.cigar_lengths().1 as f64,
            Field::Tid => f64::from(record.tid),
            Field::TemplateLength => record.isize as f64,
        };
        out.set_number(number);
    }

    /// Library of the read group of a record, empty if it is not known.
    fn library(&self, header: &Header, record: &Record) -> &[u8] {
        let libraries = self.libraries.get_or_init(|| {
            let mut libraries = HashMap::new();
            let lines = header.text.split(|&c| c == b'\n');
            for line in lines.filter_map(|line| line.strip_prefix(b"@RG\t")) {
                let value = |key: &[u8]| {
                    let mut fields = line.split(|&c| c == b'\t');
                    fields.find_map(|field| Some(field.strip_prefix(key)?.to_vec()))
                };
                if let (Some(id), Some(library)) = (value(b"ID:"), value(b"LB:")) {
                    libraries.entry(id).or_insert(library);
                }
            }
            libraries
        });
        let mut group = Value::default();
        let known = read_tag(*b"RG", record, &mut group).is_ok();
        let library = group
            .text()
            .filter(|_| known)
            .and_then(|g| libraries.get(g));
        library.map_or(b"", Vec::as_slice)
    }
}

fn read_tag<'a>(tag: [u8; 2], record: &'a Record, out: &mut Value<'a>) -> Result<(), Failure> {
    let aux = record.aux();
    let Some((start, end)) = find_aux(aux, tag) else {
        *out = Value {
            is_text: true,
            ..Value::default()
        };
        return Ok(());
    };
    let (kind, value) = (aux[start + 2], &aux[start + 3..end]);
    out.is_true = true;
    match kind {
        b'Z' | b'H' => out.set_text(value.strip_suffix(b"\0").unwrap_or(value)),
        b'A' => out.set_text(value),
        b'f' | b'd' => out.set_number(match *value {
            [a, b, c, d] => f32::from_le_bytes([a, b, c, d]).into(),
            _ => value
                .first_chunk()
                .map_or(0.0, |bytes| f64::from_le_bytes(*bytes)),
        }),
        _ => out.set_number(sam::int_value(kind, value).ok_or(Failure)? as f64),
    }
    Ok(())
}

fn call<'a>(function: Function, out: &mut Value<'a>, other: Value<'a>) -> Result<(), Failure> {
    match function {
        Function::Avg | Function::Length | Function::Max | Function::Min => {
            if !out.is_text {
                return Err(Failure);
            }
            let text = out.text.as_deref().unwrap_or_default();
            let number = match function {
                Function::Length => text.len() as f64,
                Function::Avg if text.is_empty() => 0.0,
                Function::Avg => {
                    let sum: u64 = text.iter().map(|&c| u64::from(c)).sum();
                    sum as f64 / text.len() as f64
                }
                Function::Max => text.iter().max().map_or(f64::NAN, |&c| c.into()),
                _ => text.iter().min().map_or(f64::NAN, |&c| c.into()),
            };
            out.set_number(number);
        }
        Function::Default => {
            if !out.is_true && !out.exists() {
                *out = other;
            }
        }
        Function::Exists => out.set_truth(out.is_true || out.exists()),
        Function::Exp | Function::Log | Function::Sqrt => {
            out.set_number(match function {
                Function::Exp => out.number.exp(),
                Function::Log => out.number.ln(),
                _ => out.number.sqrt(),
            });
            if out.number.is_nan() {
                out.undefine();
            }
        }
        Function::Pow => {
            if !out.exists() || !other.exists() {
                out.undefine();
            } else if out.is_text || other.is_text {
                return Err(Failure);
            } else {
                out.set_number(out.number.powf(other.number));
                if out.number.is_nan() {
                    out.undefine();
                }
            }
        }
    }
    Ok(())
}

fn unary(op: Op, out: &mut Value<'_>) -> Result<(), Failure> {
    if op == Op::Not {
        let truth = if out.is_true {
            false
        } else if !out.exists() {
            true
        } else {
            !out.is_text && integer(out.number) == 0
        };
        out.set_truth(truth);
        return Ok(());
    }
    if !out.exists() {
        out.undefine();
        return Ok(());
    }
    if out.is_text {
        return Err(Failure);
    }
    match op {
        Op::Minus => out.number = -out.number,
        Op::Complement => out.number = !integer(out.number) as f64,
        _ => {}
    }
    out.is_true = out.number != 0.0;
    Ok(())
}

fn arithmetic(op: Op, out: &mut Value<'_>, other: f64) {
    let bits = |f: fn(i64, i64) -> i64, a: f64| f(integer(a), integer(other)) as f64;
    out.number = match op {
        Op::Plus => out.number + other,
        Op::Minus => out.number - other,
        Op::Times => out.number * other,
        Op::Divide => out.number / other,
        Op::Modulo if integer(other) == 0 => f64::NAN,
        Op::Modulo => bits(i64::wrapping_rem, out.number),
        Op::And => bits(|a, b| a & b, out.number),
        Op::Xor => bits(|a, b| a ^ b, out.number),
        _ => bits(|a, b| a | b, out.number),
    };
    out.is_true = out.number != 0.0 && !out.number.is_nan();
}

/// `&&` and `||`, where an undefined value is false.
fn logic(op: Op, out: &mut Value<'_>, other: &Value<'_>) {
    let holds = |value: &Value<'_>| (value.is_true || value.exists()) && value.holds();
    let (a, b) = (holds(out), holds(other));
    out.set_truth(if op == Op::Both { a && b } else { a || b });
}

fn compare(op: Op, a: &Value<'_>, b: &Value<'_>) -> bool {
    use std::cmp::Ordering::{Equal, Greater, Less};
    let order = match (a.is_text, b.is_text) {
        (true, true) => a.text().cmp(&b.text()),
        (false, false) => match a.number.partial_cmp(&b.number) {
            Some(order) => order,
            None => return op == Op::Different,
        },
        _ => return op == Op::Different,
    };
    match op {
        Op::Equal => order == Equal,
        Op::Different => order != Equal,
        Op::Greater => order == Greater,
        Op::GreaterEqual => order != Less,
        Op::Less => order == Less,
        _ => order != Greater,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn follows_htslib() -> io::Result<()> {
        let text = b"@SQ\tSN:chr1\tLN:1000\n@RG\tID:a\tLB:lib\n".to_vec();
        let header = Header::from_text(text)?;
        let mut record = Record::default();
        let line =
            b"r/1\t99\tchr1\t10\t60\t2H1S5M3S\t=\t50\t45\tACGTACGTA\tIIIIIIII!\tNM:i:0\tRG:Z:a";
        sam::parse_line(line, &header, &mut record)?;
        let test = |text: &str| Filter::new(text).accepts(&header, &record).ok();
        for text in [
            "mapq==60 && pos==10 && endpos==14 && pnext==50 && tlen==45",
            "sclen==4 && hclen==2 && qlen==9 && rlen==5 && ncigar==4",
            "cigar==\"2H1S5M3S\" && rname==\"chr1\" && library==\"lib\"",
            "flag.paired && !flag.dup && flag & 64",
            "[NM] && [NM]==0 && !exists([XX])",
            "![XX] && default([XX],7) == 7",
            "1+2*3-4/2 == 5 && -7%4 == -3 && (1|2^3&1) == 3 && ~5 == -6",
            "qname =~ \"^r\\/[12]$\" && seq !~ \"N\"",
            "min(qual)==0 && max(qual)==40 && length(seq)==9",
            "0x10==16 && 1e3==1000 && .5<1 && sqrt(16)==4 && pow(2,3)==8",
            "3 > 2 > 0 && \"b\" > \"a\"",
            "[XX] == 5 || 1",
        ] {
            assert_eq!(test(text), Some(true), "{text}");
        }
        for text in [
            "[XX]",
            "[XX] == 5",
            "\"a\" == 1",
            "0",
            "[XX] && 1",
            "1/0 < 0",
        ] {
            assert_eq!(test(text), Some(false), "{text}");
        }
        for text in [
            "",
            "mapq>",
            "1)",
            "(1",
            "flag.x",
            "qname+1",
            "seq =~ \"(\"",
            "\"a",
        ] {
            assert_eq!(test(text), None, "{text}");
        }
        for part in ["(", "!", "1<", "1==", "-("] {
            assert_eq!(test(&part.repeat(100_000)), None);
        }
        Ok(())
    }
}
