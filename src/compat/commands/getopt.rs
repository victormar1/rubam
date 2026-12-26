//! Command line options, read as GNU `getopt_long` does.

/// Name, whether it takes a value, and the option it stands for: a short one,
/// or its own name.
pub(super) type Long = (&'static str, bool, &'static str);

/// Long options every command of samtools shares. A command gives the short
/// option of those it accepts.
pub(super) const INPUT_FMT_OPTION: Long = ("input-fmt-option", true, "input-fmt-option");
pub(super) const OUTPUT_FMT: Long = ("output-fmt", true, "O");
pub(super) const OUTPUT_FMT_OPTION: Long = ("output-fmt-option", true, "output-fmt-option");
pub(super) const WRITE_INDEX: Long = ("write-index", false, "write-index");
pub(super) const VERBOSITY: Long = ("verbosity", true, "verbosity");
pub(super) const THREADS: Long = ("threads", true, "@");
pub(super) const REFERENCE: Long = ("reference", true, "reference");
pub(super) const NO_PG: Long = ("no-PG", false, "no-PG");

/// An unknown option, or one without the value it needs.
pub(super) const BAD: &str = "?";

pub(super) struct Parsed {
    /// Options in order. A bad one has the text that describes it, if any.
    pub options: Vec<(&'static str, Vec<u8>)>,
    pub operands: Vec<Vec<u8>>,
    /// The arguments in the order getopt leaves them: operands come last.
    pub sorted: Vec<Vec<u8>>,
}

fn find_long(name: &[u8], longs: &[Long]) -> Option<Long> {
    // Every command that reads alignments knows `--input-fmt`, to refuse it.
    if longs.contains(&INPUT_FMT_OPTION) && b"input-fmt".starts_with(name) {
        return Some(("input-fmt", true, BAD));
    }
    let exact = longs.iter().find(|l| l.0.as_bytes() == name);
    let mut close = longs.iter().filter(|l| l.0.as_bytes().starts_with(name));
    exact
        .or_else(|| {
            let first = close.next()?;
            close
                .all(|other| (other.1, other.2) == (first.1, first.2))
                .then_some(first)
        })
        .copied()
}

/// `shorts` has the syntax of getopt, without optional values.
pub(super) fn parse(args: &[Vec<u8>], shorts: &'static str, longs: &[Long]) -> Parsed {
    parse_impl(args, shorts, longs, true)
}

/// Only accept full names where the real program has additional long options.
/// A prefix unique to our subset can still be ambiguous in that program.
pub(super) fn exact(args: &[Vec<u8>], shorts: &'static str, longs: &[Long]) -> Parsed {
    parse_impl(args, shorts, longs, false)
}

fn parse_impl(args: &[Vec<u8>], shorts: &'static str, longs: &[Long], abbreviate: bool) -> Parsed {
    let mut parsed = Parsed {
        options: Vec::new(),
        operands: Vec::new(),
        sorted: Vec::new(),
    };
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        if arg == b"--" {
            parsed.sorted.push(arg.clone());
            parsed.operands.extend(args.by_ref().cloned());
        } else if let Some(option) = arg.strip_prefix(b"--") {
            parsed.sorted.push(arg.clone());
            let equal = option.iter().position(|&c| c == b'=');
            let name = &option[..equal.unwrap_or(option.len())];
            let value = equal.map(|i| option[i + 1..].to_vec());
            let option = if abbreviate {
                find_long(name, longs)
            } else {
                longs.iter().find(|l| l.0.as_bytes() == name).copied()
            };
            let found = match (option, value) {
                (Some((_, _, BAD)), None) => Some((
                    BAD,
                    args.next().map_or(vec![], |value| {
                        parsed.sorted.push(value.clone());
                        vec![]
                    }),
                )),
                (Some((_, _, BAD)), Some(_)) => None,
                (Some((_, true, key)), Some(value)) => Some((key, value)),
                (Some((_, true, key)), None) => args.next().map(|value| {
                    parsed.sorted.push(value.clone());
                    (key, value.clone())
                }),
                (Some((_, false, key)), None) => Some((key, Vec::new())),
                _ => None,
            };
            parsed.options.push(found.unwrap_or((BAD, arg.clone())));
        } else if arg.len() > 1 && arg[0] == b'-' {
            parsed.sorted.push(arg.clone());
            let mut rest = &arg[1..];
            while let Some((&letter, after)) = rest.split_first() {
                rest = after;
                let at = shorts
                    .bytes()
                    .position(|c| c == letter && c != b':')
                    .filter(|_| letter.is_ascii());
                let Some(at) = at else {
                    parsed.options.push((BAD, vec![letter]));
                    continue;
                };
                let key = &shorts[at..=at];
                if shorts.as_bytes().get(at + 1) != Some(&b':') {
                    parsed.options.push((key, Vec::new()));
                    continue;
                }
                let value = if rest.is_empty() {
                    let next = args.next().cloned();
                    parsed.sorted.extend(next.clone());
                    next
                } else {
                    Some(rest.to_vec())
                };
                match value {
                    Some(value) => parsed.options.push((key, value)),
                    None => parsed.options.push((BAD, vec![letter])),
                }
                break;
            }
        } else {
            parsed.operands.push(arg.clone());
        }
    }
    parsed.sorted.extend(parsed.operands.iter().cloned());
    parsed
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_are_read_like_gnu_getopt() {
        let args = |line: &str| -> Vec<Vec<u8>> {
            line.split(' ').map(|a| a.as_bytes().to_vec()).collect()
        };
        let longs = [THREADS, NO_PG, ("min-MQ", true, "q"), ("min-mq", true, "q")];
        let line = "a.bam -hq20 --thr 3 -o - chr1 --no-P --min 4 -- -x";
        let parsed = parse(&args(line), "hq:o:@:", &longs);
        let text = |key: &'static str, value: &str| (key, value.as_bytes().to_vec());
        assert_eq!(
            parsed.options,
            [
                text("h", ""),
                text("q", "20"),
                text("@", "3"),
                text("o", "-"),
                text("no-PG", ""),
                text("q", "4"),
            ]
        );
        assert_eq!(parsed.operands, args("a.bam chr1 -x"));
        let sorted = "-hq20 --thr 3 -o - --no-P --min 4 -- a.bam chr1 -x";
        assert_eq!(parsed.sorted, args(sorted));
        let bad = parse(&args("-zh --no-PG=1 --x -q"), "hq:", &longs);
        let found: Vec<_> = bad.options.iter().map(|o| o.0).collect();
        assert_eq!(found, [BAD, "h", BAD, BAD, BAD]);
    }
}
