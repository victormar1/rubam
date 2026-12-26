//! `bcftools query` — format-string extraction.

use std::io::{self, BufWriter, Write};
use std::path::Path;

use noodles::vcf::{
    self,
    variant::{
        record::samples::series::value::genotype::Phasing,
        record_buf::samples::sample::value::{Array, Genotype, Value},
        RecordBuf,
    },
};
#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;

use super::io::{variant_end, Input};

fn invalid(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}

// ---------------------------------------------------------------------------
// Format string
// ---------------------------------------------------------------------------

/// Piece of the format string.
#[derive(Debug)]
pub(crate) enum Token {
    Literal(String),
    Chrom,
    Pos,
    End,
    Id,
    Ref,
    Alt,
    Qual,
    Filter,
    /// `%INFO/KEY`, or `%KEY` if it is no FORMAT key of a sample loop
    Info(String),
    /// `%SAMPLE` in a sample loop
    Sample,
    /// `%TGT` in a sample loop: genotype written with alleles
    Alleles,
    /// `%KEY` in a sample loop
    Format(String),
    /// `%KEY{n}`, one value of a list, from 0
    Item(Box<Token>, usize),
    /// `[...]`, repeated once per sample
    Samples(Vec<Token>),
}

/// Parse a format string. `%INFO/KEY` and FORMAT keys can be undeclared, and are
/// then written as `.` where absent.
pub(crate) fn parse_format(
    format: &str,
    declared: impl Fn(&str, bool) -> bool,
) -> io::Result<Vec<Token>> {
    let mut chars = format.chars().peekable();
    let mut tokens: Vec<Token> = Vec::new();
    let mut samples: Option<Vec<Token>> = None;
    let mut literal = String::new();
    loop {
        let next = chars.next();
        if matches!(next, None | Some('%' | '[' | ']')) && !literal.is_empty() {
            let text = Token::Literal(std::mem::take(&mut literal));
            samples.as_mut().unwrap_or(&mut tokens).push(text);
        }
        match next {
            None => break,
            Some('\\') => literal.push(match chars.next_if(|c| matches!(c, 't' | 'n')) {
                Some('t') => '\t',
                Some(_) => '\n',
                None => '\\',
            }),
            Some('[') if samples.is_some() => {
                return Err(invalid("nested [ ] blocks are not supported".into()));
            }
            Some('[') => samples = Some(Vec::new()),
            Some(']') => match samples.take() {
                Some(block) => tokens.push(Token::Samples(block)),
                None => return Err(invalid("unexpected ']' outside a sample loop".into())),
            },
            Some('%') => {
                let mut name = String::new();
                // Only the INFO and FORMAT namespaces consume a slash.
                // In %REF/%ALT and %INFO/DP/100 it separates literal text.
                while let Some(c) = chars.next_if(|c| {
                    c.is_ascii_alphanumeric()
                        || matches!(c, '_' | '.')
                        || (*c == '/' && matches!(name.as_str(), "INFO" | "FORMAT"))
                }) {
                    name.push(c);
                }
                // A key can hold dots, but "%CHROM.%POS" is valid as well
                let key = name.rsplit('/').next().unwrap_or(&name);
                let known = declared(key, false) || declared(key, true);
                if let (false, Some((tag, rest))) = (known, name.split_once('.')) {
                    literal = format!(".{rest}");
                    name = tag.to_owned();
                }
                let mut token = parse_tag(&name, samples.is_some(), &declared)?;
                if literal.is_empty() && chars.next_if_eq(&'{').is_some() {
                    let mut index = String::new();
                    while let Some(c) = chars.next_if(char::is_ascii_digit) {
                        index.push(c);
                    }
                    let list = matches!(token, Token::Info(_) | Token::Format(_) | Token::Alt);
                    token = match (chars.next(), index.parse()) {
                        (Some('}'), Ok(n)) if list => Token::Item(Box::new(token), n),
                        _ => return Err(invalid(format!("invalid subscript after %{name}"))),
                    };
                }
                samples.as_mut().unwrap_or(&mut tokens).push(token);
            }
            Some(c) => literal.push(c),
        }
    }
    if samples.is_some() {
        return Err(invalid("missing ']' after a sample loop".into()));
    }
    Ok(tokens)
}

fn parse_tag(
    name: &str,
    in_samples: bool,
    declared: &impl Fn(&str, bool) -> bool,
) -> io::Result<Token> {
    let unknown = || Err(invalid(format!("unknown placeholder %{name}")));
    if let Some(key) = name.strip_prefix("INFO/") {
        return Ok(Token::Info(key.into()));
    }
    let format = name.strip_prefix("FORMAT/").unwrap_or(name);
    Ok(match name {
        "SAMPLE" if in_samples => Token::Sample,
        "TGT" if in_samples => Token::Alleles,
        _ if in_samples && declared(format, true) => Token::Format(format.into()),
        "CHROM" => Token::Chrom,
        "POS" => Token::Pos,
        "END" => Token::End,
        "ID" => Token::Id,
        "REF" => Token::Ref,
        "ALT" => Token::Alt,
        "QUAL" => Token::Qual,
        "FILTER" => Token::Filter,
        "" => return unknown(),
        _ if declared(name, false) => Token::Info(name.into()),
        _ if in_samples => Token::Format(format.into()),
        _ => return unknown(),
    })
}

// ---------------------------------------------------------------------------
// Value rendering helpers
// ---------------------------------------------------------------------------

/// Render a `record_buf::info::field::Value` as text for query output.
fn render_info_value(v: &vcf::variant::record_buf::info::field::Value) -> String {
    use vcf::variant::record_buf::info::field::value::Array;
    use vcf::variant::record_buf::info::field::Value;
    match v {
        Value::Integer(n) => n.to_string(),
        Value::Float(f) => format!("{f}"),
        Value::Flag => "1".to_string(),
        Value::Character(c) => c.to_string(),
        Value::String(s) => s.clone(),
        Value::Array(arr) => match arr {
            Array::Integer(vals) => vals
                .iter()
                .map(|o| o.map_or(".".to_string(), |n| n.to_string()))
                .collect::<Vec<_>>()
                .join(","),
            Array::Float(vals) => vals
                .iter()
                .map(|o| o.map_or(".".to_string(), |f| f.to_string()))
                .collect::<Vec<_>>()
                .join(","),
            Array::Character(vals) => vals
                .iter()
                .map(|o| o.map_or(".".to_string(), |c| c.to_string()))
                .collect::<Vec<_>>()
                .join(","),
            Array::String(vals) => vals
                .iter()
                .map(|o| o.as_deref().unwrap_or(".").to_string())
                .collect::<Vec<_>>()
                .join(","),
        },
    }
}

/// Render a FORMAT value as text.
fn render_sample_value(v: &Value) -> String {
    fn list<T>(values: &[Option<T>], text: impl Fn(&T) -> String) -> String {
        let items = values.iter().map(|v| v.as_ref().map_or(".".into(), &text));
        items.collect::<Vec<_>>().join(",")
    }
    match v {
        Value::Integer(n) => n.to_string(),
        Value::Float(n) => n.to_string(),
        Value::Character(c) => c.to_string(),
        Value::String(s) => s.clone(),
        Value::Genotype(gt) => render_genotype(gt, |i| i.to_string()),
        Value::Array(Array::Integer(v)) => list(v, i32::to_string),
        Value::Array(Array::Float(v)) => list(v, f32::to_string),
        Value::Array(Array::Character(v)) => list(v, char::to_string),
        Value::Array(Array::String(v)) => list(v, String::clone),
    }
}

/// Render "0/1", "./.", "1|0" and so on.
fn render_genotype(genotype: &Genotype, allele: impl Fn(usize) -> String) -> String {
    let mut out = String::new();
    for (i, a) in genotype.as_ref().iter().enumerate() {
        if i > 0 {
            out.push(match a.phasing() {
                Phasing::Phased => '|',
                Phasing::Unphased => '/',
            });
        }
        match a.position() {
            Some(position) => out.push_str(&allele(position)),
            None => out.push('.'),
        }
    }
    out
}

fn or_missing(text: String) -> String {
    if text.is_empty() {
        ".".into()
    } else {
        text
    }
}

fn alt_text(alt: &Option<String>) -> &str {
    alt.as_deref().unwrap_or(".")
}

// ---------------------------------------------------------------------------
// Record expansion
// ---------------------------------------------------------------------------

/// Write one record, or its part for one sample inside a sample loop.
fn expand(
    out: &mut dyn Write,
    tokens: &[Token],
    record: &RecordBuf,
    header: &vcf::Header,
    sample: Option<usize>,
) -> io::Result<()> {
    let field = |key: &str| {
        let sample = record.samples().get_index(sample?)?;
        let column = sample.keys().as_ref().get_index_of(key)?;
        sample.values().get(column)?.as_ref()
    };
    for token in tokens {
        let text = match token {
            Token::Literal(s) => s.clone(),
            Token::Chrom => record.reference_sequence_name().to_owned(),
            Token::Pos => record.variant_start().map_or(0, usize::from).to_string(),
            Token::End => variant_end(header, record)?
                .map_or(0, usize::from)
                .to_string(),
            Token::Id => {
                let ids: Vec<_> = record.ids().as_ref().iter().map(String::as_str).collect();
                or_missing(ids.join(";"))
            }
            Token::Ref => record.reference_bases().to_owned(),
            Token::Alt => {
                let alts = record.alternate_bases().as_ref().iter().map(alt_text);
                or_missing(alts.collect::<Vec<_>>().join(","))
            }
            Token::Qual => record.quality_score().map_or(".".into(), |q| q.to_string()),
            Token::Filter => {
                let filters = record.filters().as_ref().iter().map(String::as_str);
                or_missing(filters.collect::<Vec<_>>().join(";"))
            }
            Token::Info(key) => match record.info().get(key.as_str()) {
                Some(Some(v)) => render_info_value(v),
                _ => ".".into(),
            },
            Token::Sample => sample
                .and_then(|i| header.sample_names().get_index(i))
                .cloned()
                .unwrap_or_default(),
            Token::Format(key) => field(key).map_or(".".into(), render_sample_value),
            Token::Alleles => match field("GT") {
                Some(Value::Genotype(gt)) => render_genotype(gt, |i| match i.checked_sub(1) {
                    None => record.reference_bases().to_owned(),
                    Some(i) => {
                        let alt = record.alternate_bases().as_ref().get(i);
                        alt.map_or(".", alt_text).to_owned()
                    }
                }),
                _ => ".".into(),
            },
            Token::Item(list, n) => {
                let mut text = Vec::new();
                expand(
                    &mut text,
                    std::slice::from_ref(list),
                    record,
                    header,
                    sample,
                )?;
                out.write_all(text.split(|&b| b == b',').nth(*n).unwrap_or(b"."))?;
                continue;
            }
            Token::Samples(block) => {
                for i in 0..header.sample_names().len() {
                    expand(out, block, record, header, Some(i))?;
                }
                continue;
            }
        };
        out.write_all(text.as_bytes())?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Native entry point
// ---------------------------------------------------------------------------

/// Native query. Returns the number of records emitted.
pub fn query_native(input: &str, format: &str, output: &Path) -> io::Result<usize> {
    crate::common::check_alias(input, output)?;
    let mut source = Input::open(input)?;
    let tokens = parse_format(format, |key, sample| {
        if sample {
            source.header.formats().contains_key(key)
        } else {
            source.header.infos().contains_key(key)
        }
    })?;
    let header = source.header.clone();
    crate::common::publish(output, |file| {
        let mut out = BufWriter::new(file);
        let mut count = 0;
        let mut record = RecordBuf::default();
        while source.read(&mut record)? {
            expand(&mut out, &tokens, &record, &header, None)?;
            count += 1;
        }
        out.flush()?;
        Ok(count)
    })
}

// ---------------------------------------------------------------------------
// Python-facing wrapper
// ---------------------------------------------------------------------------

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_query")]
#[pyo3(signature = (input, format, output))]
pub fn bcftools_query(input: &str, format: &str, output: &str) -> PyResult<usize> {
    if format.is_empty() {
        return Err(PyValueError::new_err("--format is required"));
    }
    query_native(input, format, Path::new(output))
        .map_err(|e| PyIOError::new_err(format!("bcftools query: {e}")))
}
