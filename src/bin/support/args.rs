//! Command-line parsing shared by the shadow CLIs.

/// Bad command lines exit with 2, failed work with 1.
pub enum Failure {
    Usage(String),
    Run(String),
}

impl From<std::io::Error> for Failure {
    fn from(e: std::io::Error) -> Self {
        Self::Run(e.to_string())
    }
}

pub type Outcome = Result<(), Failure>;

pub fn usage<T>(message: impl Into<String>) -> Result<T, Failure> {
    Err(Failure::Usage(message.into()))
}

/// Report the outcome of a subcommand and return its exit code.
pub fn exit_code(sub: &str, outcome: Outcome) -> i32 {
    let (code, message) = match outcome {
        Ok(()) => return 0,
        Err(Failure::Usage(message)) => (2, message),
        Err(Failure::Run(message)) => (1, message),
    };
    eprintln!("{sub}: {message}");
    code
}

/// Split getopt-style arguments: values may be attached (`-q30`) and flags
/// grouped (`-bh`). `valued` lists the options that take a value, `long` the
/// long names of either kind.
#[allow(clippy::type_complexity)]
pub fn options<'a>(
    args: &'a [String],
    flags: &str,
    valued: &str,
    long: &[(&str, char)],
) -> Result<(Vec<(char, &'a str)>, Vec<&'a str>), Failure> {
    let (mut found, mut files) = (Vec::new(), Vec::new());
    let mut it = args.iter().map(String::as_str);
    let missing = |name: &str| Failure::Usage(format!("option {name} needs a value"));
    while let Some(arg) = it.next() {
        if arg == "-" || !arg.starts_with('-') {
            files.push(arg);
            continue;
        }
        if let Some(text) = arg.strip_prefix("--") {
            let (name, attached) = match text.split_once('=') {
                Some((name, value)) => (name, Some(value)),
                None => (text, None),
            };
            let Some(&(_, c)) = long.iter().find(|(n, _)| *n == name) else {
                return usage(format!("unknown option {arg}"));
            };
            if valued.contains(c) {
                let value = attached.or_else(|| it.next());
                found.push((c, value.ok_or_else(|| missing(arg))?));
            } else if attached.is_some() {
                return usage(format!("option --{name} takes no value"));
            } else {
                found.push((c, ""));
            }
            continue;
        }
        for (i, c) in arg.char_indices().skip(1) {
            if valued.contains(c) {
                let attached = Some(&arg[i + c.len_utf8()..]).filter(|v| !v.is_empty());
                let value = attached.or_else(|| it.next());
                found.push((c, value.ok_or_else(|| missing(&format!("-{c}")))?));
                break;
            }
            if !flags.contains(c) {
                return usage(format!("unknown option {arg}"));
            }
            found.push((c, ""));
        }
    }
    Ok((found, files))
}
