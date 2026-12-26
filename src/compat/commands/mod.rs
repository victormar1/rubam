//! In-process samtools and bcftools command dispatch.
//!
//! A command that meets an option it does not know stops before it touches any
//! file, and the caller turns to another program.

use super::{
    alignment::{AlignmentIndex, Region},
    handle::{fetch, from_python, input, interruption},
};
use crate::{
    common::check_alias,
    hts::{
        aln::{AlnReader, AlnWriter},
        bam::{Header, Record},
        cram::{Crai, Detail, Options, Setup},
        expr::Filter,
        file::{HtsReader, HtsWriter},
        format::{Category, Compression, Format, Kind},
        index::Index,
        log,
        tbx::parse_long,
    },
};
use getopt::Parsed;
use pyo3::prelude::*;
use std::{
    fs::File,
    io::{self, IsTerminal, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

mod bcftools;
mod bed;
mod cat;
mod depth;
mod faidx;
mod flags;
mod getopt;
mod header;
mod index;
mod merge;
mod mpileup;
mod order;
pub(super) mod region;
mod sort;
mod stats;
mod usage;
mod view;

/// Why a command ends early.
pub(super) enum Stop {
    /// Its arguments are for another program.
    Unsupported,
    Status(i32),
}

type Outcome = Result<i32, Stop>;

/// What a command is given besides its arguments.
pub(super) struct Console {
    /// Where commands print.
    stdout: PathBuf,
    /// Where files named `-` go: catching what is printed does not catch them.
    dash: PathBuf,
    out: Option<io::BufWriter<Box<dyn Write + Send>>>,
    out_error: Option<io::Error>,
    stderr: Vec<u8>,
    /// Whether only the help of the command is wanted.
    is_usage: bool,
}

/// Message of the C library for a failure of the system, preceded by a colon.
/// Bad data has none.
fn strerror(error: &io::Error) -> String {
    log::strerror(error).map_or_else(String::new, |reason| format!(": {reason}"))
}

fn text(bytes: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(bytes)
}

fn path(name: &[u8]) -> PathBuf {
    #[cfg(unix)]
    let name = <std::ffi::OsStr as std::os::unix::ffi::OsStrExt>::from_bytes(name);
    #[cfg(not(unix))]
    let name = &*text(name);
    PathBuf::from(name)
}

/// Where a program writes: a file, or the standard output of this process.
fn create(target: &Path) -> io::Result<Box<dyn Write + Send>> {
    if target.as_os_str() == "-" {
        Ok(Box::new(io::stdout()))
    } else {
        Ok(Box::new(File::create(target)?))
    }
}

impl Console {
    fn message(&mut self, message: &str) {
        self.stderr.extend_from_slice(message.as_bytes());
        self.stderr.push(b'\n');
    }

    fn error(&mut self, command: &str, message: &str) {
        self.message(&format!("samtools {command}: {message}"));
    }

    fn os_error(&mut self, command: &str, message: &str, error: &io::Error) {
        self.message(&format!("samtools {command}: {message}{}", strerror(error)));
    }

    /// The standard output, opened by the first command that uses it.
    fn out(&mut self) -> io::Result<&mut impl Write> {
        if self.out.is_none() {
            let out = create(&self.stdout)?;
            self.out = Some(io::BufWriter::with_capacity(64 * 1024, out));
        }
        self.out.as_mut().ok_or_else(|| io::ErrorKind::Other.into())
    }

    fn print(&mut self, text: &[u8]) {
        // stdout may be a caller's save_stdout path, opened lazily after
        // option validation. Report its first failure even if open failed.
        if self.out_error.is_none() {
            self.out_error = self.out().and_then(|out| out.write_all(text)).err();
        }
    }

    /// Prints the help of a command: asked for if the status is 0, else as
    /// the answer to wrong arguments.
    fn usage(&mut self, command: &str, status: i32) -> Outcome {
        let text = usage::of(command).ok_or(Stop::Unsupported)?;
        if status == 0 {
            self.print(text.as_bytes());
        } else {
            self.stderr.extend_from_slice(text.as_bytes());
        }
        Ok(status)
    }

    /// Path of an output file, which is `-` by default.
    fn target(&self, name: Option<&[u8]>) -> PathBuf {
        match name {
            None | Some(b"-") => self.dash.clone(),
            Some(name) => path(without_index(name)),
        }
    }

    /// A successful command writing to a separate file still redirects an
    /// empty stdout. Wait for success, then protect inputs and actual outputs,
    /// including aliases through symlinks or hard links.
    fn empty_redirect<'a>(&mut self, paths: impl IntoIterator<Item = &'a Path>) {
        if self.stdout != self.dash || self.stdout.as_os_str() == "-" || self.out.is_some() {
            return;
        }
        for file in paths {
            if file == self.stdout {
                return;
            }
            if self.stdout.is_file() && file.is_file() {
                match crate::common::is_same_file(file, &self.stdout) {
                    Ok(true) => return,
                    Ok(false) => {}
                    Err(error) => {
                        self.out_error = Some(error);
                        return;
                    }
                }
            }
        }
        self.print(b"");
    }

    /// Whether a command without operands reads the standard input.
    fn has_input(&self) -> bool {
        !self.is_usage && !io::stdin().is_terminal()
    }

    /// Refuses an output that would erase a file still to be read.
    fn check_output(
        &mut self,
        command: &str,
        target: &Path,
        inputs: &[Vec<u8>],
    ) -> Result<(), Stop> {
        for name in inputs.iter().map(|name| without_index(name)) {
            if !is_url(name) && check_alias(&text(name), target).is_err() {
                self.error(
                    command,
                    &format!("\"{}\" is both an input and the output", text(name)),
                );
                return Err(Stop::Status(1));
            }
        }
        Ok(())
    }
}

/// `parse_int_value`.
fn integer(value: &[u8]) -> Option<i32> {
    let value = std::str::from_utf8(value).ok()?;
    value.trim_start().parse().ok()
}

/// Options that all commands share.
#[derive(Default)]
struct Global {
    threads: usize,
    reference: Option<Vec<u8>>,
    reading: Options,
    writing: Options,
    output: Option<Format>,
    write_index: bool,
}

/// Format of a name given to `--input-fmt` or `--output-fmt`.
fn format_of(name: &[u8]) -> Result<Option<Format>, Stop> {
    let (kind, compression) = match &name.to_ascii_lowercase()[..] {
        b"sam" => (Kind::Sam, Compression::None),
        b"sam.gz" => (Kind::Sam, Compression::Bgzf),
        b"bam" => (Kind::Bam, Compression::Bgzf),
        b"cram" => (Kind::Cram, Compression::Custom),
        b"fastq" | b"fq" | b"fastq.gz" | b"fq.gz" | b"fasta" | b"fa" | b"fasta.gz" | b"fa.gz" => {
            return Err(Stop::Unsupported)
        }
        _ => return Ok(None),
    };
    Ok(Some(Format::new(Category::Alignments, kind, compression)))
}

/// Letter that `sam_open_mode` gives to the extension of a file.
fn mode_of(name: Option<&[u8]>) -> Result<Option<&'static str>, Stop> {
    let name = without_index(name.unwrap_or_default()).to_ascii_lowercase();
    let mut parts = name.rsplit(|&c| c == b'/' || c == b'\\');
    let name = parts.next().unwrap_or_default();
    let ends = |suffix: &str| name.ends_with(suffix.as_bytes());
    let bases = [".fastq", ".fq", ".fasta", ".fa"];
    if bases.iter().any(|s| ends(s) || ends(&format!("{s}.gz"))) {
        return Err(Stop::Unsupported);
    }
    let modes = [
        (".bam", "b"),
        (".cram", "c"),
        (".sam.gz", "z"),
        (".sam", ""),
    ];
    let mode = modes.iter().find(|(suffix, _)| ends(suffix));
    Ok(mode.map(|(_, mode)| *mode))
}

/// Format of the output: the one that was asked for, or that of the mode.
fn output_format(global: &Global, mode: &str) -> Format {
    let (kind, compression) = match (global.output, mode) {
        (Some(format), mode) if format.kind != Kind::Sam || mode != "z" => return format,
        (_, "b") => (Kind::Bam, Compression::Bgzf),
        (_, "c") => (Kind::Cram, Compression::Custom),
        (_, "z") => (Kind::Sam, Compression::Bgzf),
        _ => (Kind::Sam, Compression::None),
    };
    Format::new(Category::Alignments, kind, compression)
}

/// `hts_readlines`: the lines of a file, or the words of `:a,b`.
fn read_lines(name: &[u8]) -> Option<Vec<Vec<u8>>> {
    match open_reader(name, 0) {
        Ok((mut reader, _)) => {
            let (mut lines, mut line) = (Vec::new(), Vec::new());
            while reader.line(&mut line).ok()? {
                if !line.is_empty() {
                    lines.push(line.clone());
                }
            }
            Some(lines)
        }
        Err(_) => {
            let words = name.strip_prefix(b":")?.split(|&c| c == b',');
            Some(words.map(<[u8]>::to_vec).collect())
        }
    }
}

/// Sets `key=value`. False once the reason is reported.
fn set_option(options: &mut Options, option: &[u8]) -> Result<bool, Stop> {
    let option = text(option);
    if option.to_ascii_lowercase().starts_with("required_fields") {
        return Err(Stop::Unsupported);
    }
    let done = options.set(&option);
    if done.is_err() {
        log::error!("hts_opt_add", "Unknown option '{option}'");
    }
    Ok(done.is_ok())
}

/// Level of BGZF compression that the options ask for, if any.
fn block_level(options: &Options) -> io::Result<Option<u32>> {
    let refused = |_| io::Error::new(io::ErrorKind::InvalidInput, "invalid compression level");
    options.bgzf_level().map_err(refused)
}

/// The integer that a whole argument is, in base 10 or as C reads it for 0.
fn long(value: &[u8], base: u32) -> Option<i64> {
    let (number, read, is_over) = parse_long(value, base);
    (read > 0 && read == value.len() && !is_over).then_some(number)
}

impl Global {
    fn setup(&self, options: &Options) -> Setup {
        Setup {
            options: options.clone(),
            threads: self.threads,
            fetch: Some(Arc::new(fetch)),
        }
    }

    /// Takes a shared option. `Err` holds the message of a bad value, if any.
    fn accept(&mut self, key: &str, value: &[u8]) -> Result<Result<(), String>, Stop> {
        match key {
            "@" => match integer(value) {
                Some(n) => self.threads = usize::try_from(n).unwrap_or(0),
                None => return Ok(Err("Invalid threads value.".into())),
            },
            "T" | "reference" => {
                self.reference = Some(value.to_vec());
                for options in [&mut self.reading, &mut self.writing] {
                    options.reference = Some(text(value).into_owned());
                }
            }
            "O" => {
                let mut words = value.split(|&c| c == b',');
                let Some(format) = format_of(words.next().unwrap_or_default())? else {
                    return Ok(Err(String::new()));
                };
                self.output = Some(format);
                for option in words {
                    if !set_option(&mut self.writing, option)? {
                        return Ok(Err(String::new()));
                    }
                }
            }
            "output-fmt-option" | "input-fmt-option" => {
                let options = match key {
                    "output-fmt-option" => &mut self.writing,
                    _ => &mut self.reading,
                };
                if !set_option(options, value)? {
                    return Ok(Err(String::new()));
                }
            }
            "write-index" => self.write_index = true,
            "verbosity" => match integer(value) {
                Some(level) => drop(log::set_level(level)),
                None => return Ok(Err("Invalid verbosity value.".into())),
            },
            _ => return Err(Stop::Unsupported),
        }
        // A level makes sense only for compressed SAM.
        if let (Some(format), Some(_)) = (&mut self.output, self.writing.level) {
            if format.kind == Kind::Sam {
                format.compression = Compression::Bgzf;
            }
        }
        Ok(Ok(()))
    }

    /// Takes a shared option, or ends the command.
    fn apply(
        &mut self,
        console: &mut Console,
        command: &str,
        key: &str,
        value: &[u8],
    ) -> Result<(), Stop> {
        if let Err(message) = self.accept(key, value)? {
            if !message.is_empty() {
                console.message(&message);
            }
            return Err(Stop::Status(console.usage(command, 1)?));
        }
        Ok(())
    }
}

/// The command line kept in the header, from arguments in getopt's order.
fn command_line(command: &str, parsed: &Parsed) -> Vec<u8> {
    let mut line = format!("samtools {command}").into_bytes();
    for arg in &parsed.sorted {
        line.push(b' ');
        line.extend(arg.iter().map(|&c| if c == b'\t' { b' ' } else { c }));
    }
    line
}

/// Alignments to read, with their header.
struct Input {
    reader: AlnReader,
    header: Header,
    format: Format,
}

/// Failure to open a file, or to read the header of one of that format.
enum Unread {
    File(io::Error),
    Header(Format),
}

/// Between the name of a file and that of its index.
const INDEX_DELIMITER: &[u8] = b"##idx##";

fn index_delimiter(name: &[u8]) -> Option<usize> {
    name.windows(INDEX_DELIMITER.len())
        .position(|w| w == INDEX_DELIMITER)
}

/// Name of a file, without that of its index.
fn without_index(name: &[u8]) -> &[u8] {
    &name[..index_delimiter(name).unwrap_or(name.len())]
}

/// Whether a name is an URL, with a file that only Python knows how to read.
fn is_url(name: &[u8]) -> bool {
    let is = |scheme: &[u8]| {
        name.get(..scheme.len())
            .is_some_and(|start| start.eq_ignore_ascii_case(scheme))
    };
    is(b"data:") || is(b"file:") || name.windows(3).any(|w| w == b"://")
}

/// Path of the file of an URL, or a stream if it is not a local one.
fn find_url(url: &[u8]) -> io::Result<(PathBuf, Option<Py<PyAny>>)> {
    Python::attach(|py| {
        py.import("rubam.compat.pysam.libchtslib")?
            .call_method1("_find", (text(url),))?
            .extract()
    })
    .map_err(from_python)
}

/// Path of the index of an URL, which is copied if it is not a local file.
fn find_url_index(name: &[u8], suffixes: &[&[u8]]) -> io::Result<PathBuf> {
    let suffixes: Vec<_> = suffixes.iter().map(|suffix| text(suffix)).collect();
    Python::attach(|py| {
        py.import("rubam.compat.pysam.libchtslib")?
            .call_method1("find_index", (text(name), suffixes))?
            .extract()
    })
    .map_err(from_python)
}

/// Opens a file, an URL, or the standard input for "-".
fn open_source(name: &[u8]) -> io::Result<crate::hts::input::Input> {
    let (path, stream) = match is_url(name) {
        true => find_url(name)?,
        false => (path(name), None),
    };
    input(&path, stream)
}

fn open_reader(name: &[u8], threads: usize) -> io::Result<(HtsReader, Format)> {
    HtsReader::new(open_source(name)?, Some(&text(name)), threads)
}

fn open(name: &[u8], global: &Global) -> Result<Result<Input, Unread>, Stop> {
    let threads = global.threads;
    let name = without_index(name);
    let unopened = |error| {
        let reason = strerror(&error);
        log::error!(
            "hts_open_format",
            "Failed to open file \"{}\" {reason}",
            text(name)
        );
        Unread::File(error)
    };
    let (reader, format) = match open_reader(name, threads) {
        Ok(opened) => opened,
        Err(error) => return Ok(Err(unopened(error))),
    };
    if matches!(format.kind, Kind::Htsget | Kind::Crypt4gh) {
        return Err(Stop::Unsupported);
    }
    let is_bam = format.compression == Compression::Bgzf && format.kind != Kind::Sam;
    if is_bam && global.reading.lacks_threads() {
        return Ok(Err(unopened(io::ErrorKind::InvalidInput.into())));
    }
    let setup = global.setup(&global.reading);
    Ok(match AlnReader::new(reader, format, setup) {
        Ok((mut reader, header)) => {
            reader.set_filter(global.reading.filter.as_deref().map(Filter::new));
            Ok(Input {
                reader,
                header,
                format,
            })
        }
        // The header of a CRAM file is read when it is opened.
        Err(error) if format.kind == Kind::Cram => {
            log::error!("hts_hopen", "Failed to open file {}", text(name));
            Err(unopened(error))
        }
        Err(_) => Err(Unread::Header(format)),
    })
}

fn load_index(path: &Path, kind: Kind, references: usize) -> Option<AlignmentIndex> {
    let name = path.as_os_str().as_encoded_bytes();
    let copy;
    let path = if is_url(name) {
        copy = find_url_index(name, &[]).ok()?;
        &copy
    } else {
        path
    };
    Some(if kind == Kind::Cram {
        AlignmentIndex::Cram(Arc::new(Crai::open(path, references).ok()?))
    } else {
        AlignmentIndex::Bgzf(Arc::new(Index::load(path).ok()?))
    })
}

/// Index of a file, where `sam_index_load` looks for it.
fn find_index(name: &[u8], kind: Kind, references: usize) -> Option<AlignmentIndex> {
    let stem = name.iter().rposition(|&c| c == b'.').map(|at| &name[..at]);
    let suffixes: &[&[u8]] = match kind {
        Kind::Cram => &[b".crai"],
        Kind::Bam | Kind::Sam => &[b".csi", b".bai"],
        _ => &[],
    };
    let beside = || {
        suffixes.iter().find_map(|suffix| {
            let beside = [name, suffix].concat();
            let replaced = stem.map(|stem| [stem, suffix].concat());
            [Some(beside), replaced]
                .into_iter()
                .flatten()
                .map(|name| path(&name))
                .find(|path| path.exists())
        })
    };
    let found = match index_delimiter(name) {
        Some(at) => Some(path(&name[at + INDEX_DELIMITER.len()..])),
        None if is_url(name) => find_url_index(name, suffixes).ok(),
        None => beside(),
    };
    if found.is_none() {
        let name = text(name);
        if kind == Kind::Cram {
            log::error!(
                "cram_index_load",
                "Could not retrieve index file for '{name}'"
            );
        } else {
            log::error!(
                "idx_find_and_load",
                "Could not retrieve index file for '{name}'"
            );
        }
    }
    load_index(&found?, kind, references)
}

/// Alignments to write, and their index if it was asked for.
struct Output<'a> {
    writer: AlnWriter,
    path: PathBuf,
    format: Format,
    global: &'a Global,
    /// Name of the index, if one is asked for, up to its extension.
    index: Option<IndexName>,
}

/// Whether a name of an index is given, or made from that of the file.
enum IndexName {
    Given(PathBuf),
    Beside,
}

impl<'a> Output<'a> {
    /// Makes an index with the file. False if this output cannot have one.
    fn with_index(&mut self, console: &mut Console, name: &[u8]) -> bool {
        if name.is_empty() || name == b"-" {
            return false;
        }
        if self.format.compression == Compression::None {
            let message = format!("failed to open index \"{}.csi\" for writing", text(name));
            console.error("auto_index", &message);
            return false;
        }
        self.index = Some(match index_delimiter(name) {
            Some(at) => IndexName::Given(path(&name[at + INDEX_DELIMITER.len()..])),
            None => IndexName::Beside,
        });
        true
    }

    /// The level is the one of the command, which format options override.
    fn create(
        path: PathBuf,
        format: Format,
        level: Option<u32>,
        global: &'a Global,
    ) -> io::Result<Self> {
        let mut options = global.writing.clone();
        let is_bgzf = format.compression == Compression::Bgzf;
        if is_bgzf && format.kind != Kind::Sam && options.lacks_threads() {
            return Err(io::ErrorKind::InvalidInput.into());
        }
        let blocks = match is_bgzf {
            true => block_level(&options)?.or(level).unwrap_or(6),
            false => 0,
        };
        options.level = options.level.or(level.map(i64::from));
        let out = create(&path)?;
        let writer = match format.compression {
            Compression::Bgzf => HtsWriter::bgzf(out, blocks, global.threads)?,
            _ => HtsWriter::plain(out),
        };
        Ok(Self {
            writer: AlnWriter::new(writer, format, global.setup(&options))?,
            path,
            format,
            global,
            index: None,
        })
    }

    fn finish(mut self) -> io::Result<()> {
        self.writer.finish()?;
        let Some(index) = self.index else {
            return Ok(());
        };
        let (reader, _) = HtsReader::open(&self.path, self.global.threads)?;
        let setup = self.global.setup(&self.global.writing);
        let (mut reader, header) = AlnReader::new(reader, self.format, setup)?;
        let is_bai =
            matches!(&index, IndexName::Given(name) if name.to_string_lossy().ends_with(".bai"));
        let min_shift = (!is_bai).then_some(14);
        index::Built::new(&mut reader, &header, min_shift)?.save(|extension| match index {
            IndexName::Given(name) => name,
            IndexName::Beside => {
                let mut name = self.path.clone().into_os_string();
                name.push(format!(".{extension}"));
                name.into()
            }
        })
    }
}

fn run(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let (command, args) = args.split_first().ok_or(Stop::Unsupported)?;
    match &command[..] {
        b"index" => index::index(console, args),
        b"idxstats" => stats::idxstats(console, args),
        b"flagstat" => stats::flagstat(console, args),
        b"quickcheck" => stats::quickcheck(console, args),
        b"faidx" => faidx::faidx(console, args, false),
        b"fqidx" => faidx::faidx(console, args, true),
        b"view" => view::view(console, args),
        b"head" => view::head(console, args),
        b"cat" => cat::cat(console, args),
        b"depth" => depth::depth(console, args),
        b"sort" => sort::sort(console, args),
        b"merge" => merge::merge(console, args),
        b"mpileup" => mpileup::mpileup(console, args),
        _ => Err(Stop::Unsupported),
    }
}

/// Runs a command and returns its exit status, or `None` if it is not for
/// rubam. Commands print to `stdout` and open `dash` for `-`: both can be `-`,
/// the standard output of this process.
#[pyfunction]
fn run_command(
    py: Python<'_>,
    collection: &str,
    args: Vec<Vec<u8>>,
    stdout: PathBuf,
    dash: PathBuf,
    stderr: PathBuf,
    is_usage: bool,
) -> PyResult<Option<i32>> {
    if !matches!(collection, "samtools" | "bcftools") {
        return Ok(None);
    }
    let status = py.detach(|| {
        let mut console = Console {
            stdout,
            dash,
            out: None,
            out_error: None,
            stderr: Vec::new(),
            is_usage,
        };
        let outcome = match collection {
            "bcftools" => bcftools::run(&mut console, &args),
            _ => run(&mut console, &args),
        };
        let mut status = match outcome {
            Ok(status) | Err(Stop::Status(status)) => status,
            Err(Stop::Unsupported) => {
                if collection == "bcftools" {
                    // Explain a refusal to callers that disallow an external process.
                    std::fs::write(stderr, &console.stderr)?;
                }
                return Ok(None);
            }
        };
        if let Some(error) = console.out_error {
            return Err(error);
        }
        if let Some(Err(error)) = console.out.as_mut().map(Write::flush) {
            let command = args
                .first()
                .map(|a| text(a).into_owned())
                .unwrap_or_default();
            console.os_error(&command, "closing standard output failed", &error);
            status = 1;
        }
        std::fs::write(stderr, &console.stderr)?;
        Ok(Some(status))
    });
    match interruption() {
        Some(interruption) => Err(interruption),
        None => status.map_err(|e| super::os_error(&e)),
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run_command, m)?)
}
