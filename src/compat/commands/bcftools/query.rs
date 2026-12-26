//! Use the same format grammar as the standalone query tool. Read values
//! from the canonical HTSlib-style row so precision, missing alleles and
//! escapes match the compatibility API.
use super::{fail, unsupported, Console, Header, Stop};
use crate::{
    hts::vcf::{FORMAT, INFO},
    tools::bcftools::query::{parse_format, Token},
};
use std::io::{self, Write};

pub(super) fn compile(
    console: &mut Console,
    fmt: &[u8],
    header: &Header,
    no_newline: bool,
) -> Result<Vec<Token>, Stop> {
    let fmt = std::str::from_utf8(fmt).map_err(|_| unsupported(console, "-f non-UTF-8 format"))?;
    if fmt.is_empty() || fmt.contains("%FORMAT/") || fmt.contains("%FMT/") {
        return Err(unsupported(console, "-f format syntax"));
    }
    // The standalone grammar accepts a dot after a known placeholder as
    // literal punctuation. bcftools treats it as part of the tag instead.
    for part in fmt.split('%').skip(1) {
        let key = part
            .split(|c: char| !c.is_alphanumeric() && !matches!(c, '_' | '/' | '.'))
            .next()
            .unwrap_or_default();
        if key.contains('.') {
            return Err(unsupported(console, "-f dotted tag"));
        }
    }
    let mut chars = fmt.chars();
    while let Some(c) = chars.next() {
        if c == '\\' && !matches!(chars.next(), Some('t' | 'n')) {
            return Err(unsupported(console, "-f escape sequence"));
        }
    }
    let declared = |name: &str, sample: bool| {
        header
            .ids
            .find(name.as_bytes())
            .is_some_and(|entry| entry.has(if sample { FORMAT } else { INFO }))
    };
    let mut tokens =
        parse_format(fmt, declared).map_err(|e| unsupported(console, &format!("-f {e}")))?;
    fn validate(
        tokens: &[Token],
        console: &mut Console,
        declared: &impl Fn(&str, bool) -> bool,
    ) -> Result<(), Stop> {
        for token in tokens {
            match token {
                Token::Info(key) if !declared(key, false) => {
                    return Err(fail(
                        console,
                        format!("Error: no such tag defined in the VCF header: INFO/{key}"),
                    ))
                }
                Token::Format(key) if !declared(key, true) => {
                    return Err(unsupported(console, &format!("-f unknown FORMAT/{key}")))
                }
                Token::Alleles => return Err(unsupported(console, "-f %TGT")),
                Token::Item(..) => return Err(unsupported(console, "-f subscript")),
                Token::Samples(block) => validate(block, console, declared)?,
                _ => {}
            }
        }
        Ok(())
    }
    validate(&tokens, console, &declared)?;
    // bcftools 1.18 and later append a newline unless -N was requested.
    if !no_newline && !fmt.contains('\n') && !fmt.contains("\\n") {
        tokens.push(Token::Literal("\n".into()));
    }
    Ok(tokens)
}

struct Row<'a> {
    fields: Vec<&'a [u8]>,
    header: &'a Header,
    end: i64,
}

impl Row<'_> {
    fn info(&self, key: &str) -> &[u8] {
        for field in self.fields[7].split(|&b| b == b';') {
            let mut pair = field.splitn(2, |&b| b == b'=');
            if pair.next() == Some(key.as_bytes()) {
                return pair.next().unwrap_or(b"1");
            }
        }
        b"."
    }

    fn sample_value(&self, index: usize, key: &str) -> &[u8] {
        let Some(col) = self.fields[8]
            .split(|&b| b == b':')
            .position(|k| k == key.as_bytes())
        else {
            return b".";
        };
        self.fields[9 + index]
            .split(|&b| b == b':')
            .nth(col)
            .unwrap_or(b".")
    }

    fn render(&self, out: &mut dyn Write, tokens: &[Token], sample: usize) -> io::Result<()> {
        for t in tokens {
            let value = match t {
                Token::Chrom => self.fields[0],
                Token::Pos => self.fields[1],
                Token::End => {
                    write!(out, "{}", self.end)?;
                    continue;
                }
                Token::Id => self.fields[2],
                Token::Ref => self.fields[3],
                Token::Alt => self.fields[4],
                Token::Qual => self.fields[5],
                Token::Filter => self.fields[6],
                Token::Info(key) => self.info(key),
                Token::Literal(s) => s.as_bytes(),
                Token::Sample => self.header.samples()[sample].as_ref(),
                Token::Format(key) => self.sample_value(sample, key),
                Token::Samples(block) => {
                    for i in 0..self.header.samples().len() {
                        // An empty string suppresses this sample's entire block
                        // in bcftools. A missing value (".") still prints.
                        if !block.iter().any(|t| {
                            matches!(t, Token::Format(key)
                            if self.sample_value(i, key).is_empty())
                        }) {
                            self.render(out, block, i)?;
                        }
                    }
                    continue;
                }
                Token::Alleles | Token::Item(..) => {
                    return Err(io::Error::other("unsupported query token"))
                }
            };
            out.write_all(value)?;
        }
        Ok(())
    }
}

pub(super) fn write(
    out: &mut dyn Write,
    tokens: &[Token],
    header: &Header,
    line: &[u8],
    end: i64,
) -> io::Result<()> {
    let line = line.strip_suffix(b"\n").unwrap_or(line);
    let fields: Vec<_> = line.split(|&b| b == b'\t').collect();
    let n = header.samples().len();
    if fields.len() != if n == 0 { 8 } else { 9 + n } {
        return Err(io::Error::other("invalid number of VCF columns"));
    }
    Row {
        fields,
        header,
        end,
    }
    .render(out, tokens, 0)
}
