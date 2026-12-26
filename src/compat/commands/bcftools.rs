//! The pysam command surface has HTSlib header, formatting and stdout rules.
//! Decide whether a command is supported before opening any output. An input
//! or write error in an accepted command must never trigger a second run.
use super::{getopt, is_url, path, text, Console, Outcome, Stop};
use crate::{
    hts::{
        file::HtsReader,
        format::{Compression, Kind},
        log,
        vcf::{self, io as vcf_io, parse, Header, Record},
    },
    tools::bcftools::{
        index::{index_path, IndexKind},
        io::OutputFormat,
        output::Destination,
    },
};
use std::{
    fs::{self, File},
    io,
    path::{Path, PathBuf},
    time::UNIX_EPOCH,
};

mod query;

fn unsupported(console: &mut Console, reason: &str) -> Stop {
    console.message(reason);
    Stop::Unsupported
}

fn fail(console: &mut Console, message: impl AsRef<str>) -> Stop {
    console.message(message.as_ref());
    Stop::Status(-1)
}

pub(super) fn run(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let (cmd, args) = args.split_first().ok_or(Stop::Unsupported)?;
    if console.is_usage {
        return Err(unsupported(console, "usage"));
    }
    let output = ("output", true, "o");
    let parsed = match cmd.as_slice() {
        b"index" => getopt::exact(
            args,
            "ctfo:",
            &[
                ("csi", false, "c"),
                ("tbi", false, "t"),
                ("force", false, "f"),
                output,
            ],
        ),
        b"view" => getopt::exact(
            args,
            "hHO:o:",
            &[
                ("no-header", false, "H"),
                ("header-only", false, "h"),
                ("no-version", false, "no-version"),
                ("output-type", true, "O"),
                output,
            ],
        ),
        b"query" => getopt::exact(
            args,
            "lf:o:N",
            &[("list-samples", false, "l"), ("format", true, "f"), output],
        ),
        _ => return Err(Stop::Unsupported),
    };
    if let Some((_, value)) = parsed.options.iter().find(|(k, _)| *k == getopt::BAD) {
        let name = value.split(|b| *b == b'=').next().unwrap_or_default();
        let prefix = if name.starts_with(b"--") { "" } else { "-" };
        return Err(unsupported(console, &format!("{prefix}{}", text(name))));
    }
    let has = |key| parsed.options.iter().any(|(k, _)| *k == key);
    let value = |key| {
        parsed
            .options
            .iter()
            .rev()
            .find(|(k, _)| *k == key)
            .map(|(_, v)| v.as_slice())
    };
    let output = value("o");
    if parsed.options.iter().any(|(key, value)| {
        *key == "o" && (is_url(value) || super::index_delimiter(value).is_some())
    }) {
        return Err(unsupported(console, "-o with a URL or custom index"));
    }
    let [name] = &parsed.operands[..] else {
        return Err(unsupported(
            console,
            "expected one local input without regions",
        ));
    };
    if name == b"-" || is_url(name) || super::index_delimiter(name).is_some() {
        return Err(unsupported(console, "standard input, URL or custom index"));
    }
    let input = std::str::from_utf8(name).map_err(|_| unsupported(console, "non-UTF-8 input"))?;
    if fs::metadata(input).is_ok_and(|m| !m.is_file()) {
        return Err(unsupported(console, "non-regular input"));
    }
    if cmd == b"index" {
        if has("t") && has("c") || output == Some(b"-") {
            return Err(unsupported(console, "conflicting index options or -o -"));
        }
        let kind = if has("t") {
            IndexKind::Tbi
        } else {
            IndexKind::Csi
        };
        return index(console, input, output.map(path), kind, has("f"));
    }

    let mut format = OutputFormat::Vcf;
    let target = if cmd == b"view" {
        if !has("H") && !has("no-version") {
            return Err(unsupported(console, "versioned header (use --no-version)"));
        }
        format = match value("O") {
            None | Some(b"v") => OutputFormat::Vcf,
            Some(b"z") => OutputFormat::VcfGz,
            Some(b"b") => OutputFormat::Bcf,
            _ => return Err(unsupported(console, "-O (supported types are v, z and b)")),
        };
        // An explicit filename takes precedence over -O. A stdout redirect
        // does not change the format of a command writing to '-'.
        if let Some(name) = output {
            let name = name.to_ascii_lowercase();
            if name.ends_with(b".bcf") {
                format = OutputFormat::Bcf;
            } else if name.ends_with(b".vcf.gz") || name.ends_with(b".vcf.bgz") {
                format = OutputFormat::VcfGz;
            } else if name.ends_with(b".vcf") {
                format = OutputFormat::Vcf;
            }
        }
        if has("H") && format == OutputFormat::Bcf {
            return Err(unsupported(console, "-H with BCF output"));
        }
        console.target(output)
    } else {
        if has("l") && has("f") {
            return Err(unsupported(console, "-l combined with -f"));
        }
        if !has("l") && !has("f") {
            return Err(fail(console, "Error: Missing the --format option"));
        }
        match output {
            Some(name) if name != b"-" && !has("l") => path(name),
            _ => console.stdout.clone(),
        }
    };
    let mut source = Source::open(input).map_err(|e| {
        let reason = log::strerror(&e).unwrap_or_else(|| e.to_string());
        fail(console, format!("Failed to read from {input}: {reason}"))
    })?;
    let query = value("f")
        .map(|fmt| query::compile(console, fmt, &source.header, has("N")))
        .transpose()?;
    if source.bgzf && !has_eof(console, input)? && !has("l") && !has("h") {
        console.message("Error: no BGZF EOF marker; file may be truncated");
        return Ok(if cmd == b"view" { 6 } else { -1 });
    }
    let dest = destination(input, &target)
        .map_err(|e| fail(console, format!("Failed to open output: {e}")))?;
    let result = dest.publish(input, format, &mut || Ok(()), |out, _| {
        if has("l") {
            for sample in source.header.samples() {
                out.write_all(sample)?;
                out.write_all(b"\n")?;
            }
            return Ok(());
        }
        let bcf = format == OutputFormat::Bcf;
        if cmd == b"view" && !has("H") {
            let mut txt = Vec::new();
            source.header.write(&mut txt, bcf);
            vcf_io::write_header_bytes(out, txt, bcf)?;
        }
        if has("h") {
            return Ok(());
        }
        let mut line = Vec::new();
        while let Some(mut record) = source.read()? {
            line.clear();
            if bcf {
                record.write_bcf(&source.header, &mut line)
            } else {
                record.write_vcf(&source.header, &mut line)
            }
            .map_err(|_| io::Error::other("invalid variant record"))?;
            if let Some(tokens) = &query {
                query::write(out, tokens, &source.header, &line, record.end())?;
            } else {
                out.write_all(&line)?;
            }
        }
        Ok(())
    });
    result.map_err(|e| fail(console, format!("Error: {e}")))?;
    console.empty_redirect([Path::new(input), target.as_path()]);
    Ok(0)
}

fn destination(input: &str, target: &Path) -> io::Result<Destination> {
    if target.as_os_str() == "-" {
        Ok(Destination::Stdout)
    } else {
        Destination::prepare(input, target)
    }
}

fn has_eof(console: &mut Console, input: &str) -> Result<bool, Stop> {
    File::open(input)
        .and_then(|mut file| crate::common::has_bgzf_eof(&mut file))
        .map_err(|e| fail(console, format!("Failed to read from {input}: {e}")))
}

fn modified(path: &Path) -> Option<u64> {
    fs::metadata(path)
        .ok()?
        .modified()
        .ok()?
        .duration_since(UNIX_EPOCH)
        .ok()
        .map(|d| d.as_secs())
}

fn index(
    console: &mut Console,
    input: &str,
    output: Option<PathBuf>,
    kind: IndexKind,
    force: bool,
) -> Outcome {
    let name = Path::new(input);
    let target = output.unwrap_or_else(|| index_path(name, kind));
    let (mut reader, format) = HtsReader::open(name, 1)
        .map_err(|_| fail(console, format!("index: failed to open \"{input}\"")))?;
    if format.compression != Compression::Bgzf {
        return Err(fail(
            console,
            format!("index: the file is not BGZF compressed, cannot index: {input}"),
        ));
    }
    if !force && !has_eof(console, input)? {
        return Err(fail(
            console,
            format!("index: the input is probably truncated, use -f to index anyway: {input}"),
        ));
    }
    // Like bcftools, automatically refresh an older sidecar. Compare at
    // whole-second resolution and require force if timestamps are unavailable.
    let stale = modified(&target)
        .zip(modified(name))
        .is_some_and(|(t, s)| t < s);
    if target.exists() && !force && !stale {
        console.message(&format!(
            "[E::main_vcfindex] the index file exists. Please use '-f' to overwrite {}",
            target.display()
        ));
        return Ok(1);
    }
    let destination =
        Destination::prepare(input, &target).map_err(|e| fail(console, format!("index: {e}")))?;
    let shift = if kind == IndexKind::Tbi { 0 } else { 14 };
    let built = vcf_io::index_reader(&mut reader, format.kind, shift).map_err(|_| {
        fail(
            console,
            format!("index: failed to create index for \"{input}\""),
        )
    })?;
    destination
        .publish(input, OutputFormat::VcfGz, &mut || Ok(()), |mut out, _| {
            built.write(&mut out)
        })
        .map_err(|e| fail(console, format!("index: {e}")))?;
    console.empty_redirect([name, target.as_path()]);
    Ok(0)
}

struct Source {
    reader: HtsReader,
    header: Header,
    bcf: bool,
    bgzf: bool,
    line: Vec<u8>,
    scratch: parse::Scratch,
}

impl Source {
    fn open(input: &str) -> io::Result<Self> {
        let path = Path::new(input);
        let (mut reader, format) = HtsReader::open(path, 1)?;
        let bcf = match format.kind {
            Kind::Bcf => true,
            Kind::Vcf => false,
            _ => return Err(io::Error::other("unknown file type")),
        };
        let index = (format.compression == Compression::Bgzf).then_some(path);
        let header = vcf_io::read_header(&mut reader, bcf, index)
            .map_err(|_| io::Error::other("could not parse header"))?;
        Ok(Self {
            reader,
            header,
            bcf,
            bgzf: index.is_some(),
            line: Vec::new(),
            scratch: parse::Scratch::default(),
        })
    }

    fn read(&mut self) -> io::Result<Option<Record>> {
        let invalid = |e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid variant record ({})", vcf::describe_errors(e)),
            )
        };
        if self.bcf {
            let Some(mut record) = vcf_io::read_bcf(&mut self.reader)? else {
                return Ok(None);
            };
            vcf_io::check(&mut record, &self.header).map_err(|_| invalid(record.errors))?;
            Ok(Some(record))
        } else if self.reader.line(&mut self.line)? {
            parse::parse(&self.line, &mut self.header, 0, &mut self.scratch)
                .map(Some)
                .map_err(invalid)
        } else {
            Ok(None)
        }
    }
}
