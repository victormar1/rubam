//! Conservative VCF compatibility and explicit, non-destructive recovery.
use flate2::read::MultiGzDecoder;
use noodles::{bgzf, vcf};
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    path::Path,
};

type Counts = BTreeMap<&'static str, u64>;

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

// Only ignore a description when it is the final, simple quoted attribute.
// Distinct IDX, Source, Version, Number, Type or other attributes must survive
// comparison. The normal parser rejects the remaining duplicate IDs.
fn definition(line: &str) -> (&str, bool) {
    if let Some((prefix, text)) = line.split_once(",Description=\"") {
        if text
            .strip_suffix("\">")
            .is_some_and(|s| !s.contains(['"', '\\']))
        {
            return (prefix, true);
        }
    }
    (line, false)
}

fn prepare_header(raw: &str, counts: &mut Counts, widen_af: bool) -> String {
    let v43 = raw.lines().next() == Some("##fileformat=VCFv4.3");
    let mut seen = HashSet::new();
    let mut result = String::with_capacity(raw.len());
    for line in raw.lines() {
        if (line.starts_with("##FORMAT=<ID=") || line.starts_with("##INFO=<ID="))
            && !seen.insert(definition(line))
        {
            *counts.entry("duplicate_definitions").or_default() += 1;
            continue;
        }
        let svlen = v43 && line.starts_with("##INFO=<ID=SVLEN,Number=1,Type=Integer,");
        let af = widen_af && line.starts_with("##FORMAT=<ID=AF,Number=1,Type=Float,");
        if svlen || af {
            *counts
                .entry(if af { "format_af" } else { "info_svlen" })
                .or_default() += 1;
            result.push_str(&line.replacen(",Number=1,", ",Number=.,", 1));
        } else {
            result.push_str(line);
        }
        result.push('\n');
    }
    result
}

fn parse(raw: &str) -> io::Result<vcf::Header> {
    vcf::header::Parser::default()
        .parse(raw)
        .map_err(|e| invalid(e.to_string()))
}

/// Legacy text headers only. Never change the numeric dictionary of a BCF.
pub(crate) fn read_header(mut reader: impl Read) -> io::Result<vcf::Header> {
    let mut raw = String::new();
    reader.read_to_string(&mut raw)?;
    parse(&raw).or_else(|_| parse(&prepare_header(&raw, &mut Counts::new(), false)))
}

pub(super) fn open(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let mut input = BufReader::new(File::open(path)?);
    if input.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(input))))
    } else {
        Ok(Box::new(input))
    }
}

fn has_af_list(line: &str) -> bool {
    let mut fields = line.split('\t').skip(8);
    let Some(i) = fields
        .next()
        .and_then(|f| f.split(':').position(|k| k == "AF"))
    else {
        return false;
    };
    fields.any(|s| s.split(':').nth(i).is_some_and(|v| v.contains(',')))
}

fn read_metadata(
    reader: &mut dyn BufRead,
    latin1: bool,
    counts: &mut Counts,
) -> io::Result<String> {
    let mut raw = String::new();
    let mut bytes = Vec::new();
    while reader.fill_buf()?.first() == Some(&b'#') {
        bytes.clear();
        reader.read_until(b'\n', &mut bytes)?;
        match std::str::from_utf8(&bytes) {
            Ok(line) => raw.push_str(line),
            Err(_) if latin1 && bytes.starts_with(b"##") => {
                raw.extend(bytes.iter().copied().map(char::from));
                *counts.entry("latin1_metadata").or_default() += 1;
            }
            Err(_) => return Err(invalid("invalid UTF-8 header")),
        }
    }
    Ok(raw)
}

fn write_row(
    line: &str,
    header: &vcf::Header,
    counts: &mut Counts,
    out: &mut impl Write,
) -> io::Result<()> {
    use vcf::header::record::value::map::info::{Number, Type};
    let mut fields = line.split('\t');
    for _ in 0..7 {
        let value = fields
            .next()
            .filter(|v| !v.is_empty())
            .ok_or_else(|| invalid("missing fixed field"))?;
        write!(out, "{value}\t")?;
    }
    let info = fields
        .next()
        .filter(|v| !v.is_empty())
        .ok_or_else(|| invalid("missing INFO column"))?;
    for (i, field) in info.split(';').enumerate() {
        if i > 0 {
            out.write_all(b";")?;
        }
        if let Some((key, value)) = field.split_once('=') {
            if header
                .infos()
                .get(key)
                .is_some_and(|def| def.ty() == Type::String && def.number() == Number::Unknown)
                && (value.is_empty()
                    || value.starts_with(',')
                    || value.ends_with(',')
                    || value.contains(",,"))
            {
                write!(out, "{key}=")?;
                for (j, item) in value.split(',').enumerate() {
                    if j > 0 {
                        out.write_all(b",")?;
                    }
                    if item.is_empty() {
                        out.write_all(b".")?;
                        *counts.entry("empty_info_items").or_default() += 1;
                    } else {
                        out.write_all(item.as_bytes())?;
                    }
                }
                continue;
            }
        }
        out.write_all(field.as_bytes())?;
    }
    let mut samples = 0;
    if let Some(format) = fields.next() {
        if header.sample_names().is_empty() || format.is_empty() {
            return Err(invalid("unexpected FORMAT column"));
        }
        write!(out, "\t{format}")?;
        for sample in fields {
            if sample.is_empty() {
                return Err(invalid("missing sample column"));
            }
            samples += 1;
            out.write_all(b"\t")?;
            if format.starts_with("GT:") && sample.starts_with(':') {
                out.write_all(b".")?;
                *counts.entry("empty_gt").or_default() += 1;
            }
            out.write_all(sample.as_bytes())?;
        }
    }
    if samples != header.sample_names().len() {
        return Err(invalid("sample column count differs from header"));
    }
    out.write_all(b"\n")
}

/// Write a new BGZF VCF and reparse every row before publishing it.
/// Only text inputs are accepted, including concatenated gzip members.
pub fn repair_native(input: &Path, output: &Path, latin1_metadata: bool) -> io::Result<Counts> {
    if !output.to_string_lossy().ends_with(".vcf.gz") {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected a .vcf.gz destination",
        ));
    }
    for suffix in ["", ".tbi", ".csi"] {
        let mut path = output.as_os_str().to_owned();
        path.push(suffix);
        match std::fs::symlink_metadata(path) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => (),
            Err(e) => return Err(e),
            Ok(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::AlreadyExists,
                    "destination or index exists",
                ))
            }
        }
    }
    let mut counts = Counts::new();
    let mut magic = [0; 16];
    if File::open(input)?.read_exact(&mut magic).is_ok()
        && magic.starts_with(&[0x1f, 0x8b, 8, 4])
        && &magic[12..] == b"BC\x02\x00"
    {
        super::super::merge::check_eof(input)?;
    }
    let mut src = open(input)?;
    let raw = read_metadata(&mut src, latin1_metadata, &mut counts)?;
    let mut line = String::new();
    let mut widen = false;
    if raw
        .lines()
        .any(|l| l.starts_with("##FORMAT=<ID=AF,Number=1,Type=Float,"))
    {
        while src.read_line(&mut line)? != 0 {
            if has_af_list(&line) {
                widen = true;
                break;
            }
            line.clear();
        }
        src = open(input)?;
        if read_metadata(&mut src, latin1_metadata, &mut Counts::new())? != raw {
            return Err(invalid("input header changed during repair"));
        }
    }
    let text = prepare_header(&raw, &mut counts, widen);
    let header = parse(&text)?;
    let tmp = tempfile::NamedTempFile::new_in(output.parent().unwrap_or(Path::new(".")))?;
    let mut writer = bgzf::io::Writer::new(BufWriter::new(tmp.as_file()));
    writer.write_all(text.as_bytes())?;
    let mut n = 0;
    let mut row = Vec::new();
    loop {
        line.clear();
        if src.read_line(&mut line)? == 0 {
            break;
        }
        n += 1;
        row.clear();
        write_row(
            line.trim_end_matches(['\n', '\r']),
            &header,
            &mut counts,
            &mut row,
        )
        .map_err(|e| invalid(format!("VCF row {n}: {e}")))?;
        writer.write_all(&row)?;
    }
    writer.finish()?.flush()?;
    let mut check = vcf::io::Reader::new(bgzf::io::Reader::new(tmp.reopen()?));
    let source = super::vcf_read_header(check.read_header()?);
    let mut record = vcf::variant::RecordBuf::default();
    let mut verified = 0;
    while check
        .read_record_buf(&source, &mut record)
        .map_err(|e| invalid(format!("VCF row {}: {e}", verified + 1)))?
        != 0
    {
        verified += 1;
    }
    if verified != n {
        return Err(invalid("VCF record count changed"));
    }
    drop(check);
    tmp.persist_noclobber(output)?;
    counts.insert("records", n);
    Ok(counts)
}

#[cfg(feature = "python")]
#[pyo3::pyfunction(signature = (input, output, *, latin1_metadata=false))]
/// Recover a text VCF to a new BGZF file. Returns record and change counts.
/// Set latin1_metadata only for known Latin-1 metadata. Never overwrites files.
pub fn repair_vcf(
    py: pyo3::Python<'_>,
    input: std::path::PathBuf,
    output: std::path::PathBuf,
    latin1_metadata: bool,
) -> pyo3::PyResult<Counts> {
    Ok(py.detach(|| repair_native(&input, &output, latin1_metadata))?)
}
