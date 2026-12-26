//! An open file, shared by the Python objects that read or write it.

use super::convert::CInt;
use crate::hts::{
    aln::{AlnReader, AlnWriter},
    cram::{Options, Setup},
    file::{HtsReader, HtsWriter},
    format::{Category, Compression, Format, Kind},
    input::{Input, Source, Unseekable},
    log::error,
};
use pyo3::{
    exceptions::{PyBlockingIOError, PyException, PyOSError, PyValueError},
    prelude::*,
    types::PyBytes,
};
use std::{
    io::{self, Read, Seek, SeekFrom, Write},
    path::Path,
    sync::{Arc, Mutex, MutexGuard, PoisonError},
};

/// A file whose format cannot be opened (`ENOEXEC`).
#[derive(Debug)]
struct UnknownFormat;

impl std::fmt::Display for UnknownFormat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Exec format error")
    }
}

impl std::error::Error for UnknownFormat {}

/// Text of an error, without the number `io::Error` appends.
fn message(error: &io::Error) -> String {
    let text = error.to_string();
    text.split(" (os error").next().unwrap_or(&text).to_owned()
}

/// Whether `hts_open` reads files of this kind.
fn is_readable(kind: Kind) -> bool {
    use Kind::*;
    matches!(
        kind,
        Bam | Bcf | Cram | Empty | Text | Bed | Fasta | Fastq | Sam | Vcf
    )
}

thread_local! {
    /// What a Python stream raised in this thread to stop the program.
    static INTERRUPTION: std::cell::RefCell<Option<PyErr>> =
        const { std::cell::RefCell::new(None) };
}

/// The exception to raise for a failure: `failure` itself, unless a stream was
/// stopped by one that is no `Exception`, such as that of Ctrl-C.
pub(crate) fn raised(failure: PyErr) -> PyErr {
    interruption().unwrap_or(failure)
}

pub(crate) fn interruption() -> Option<PyErr> {
    INTERRUPTION.with(|slot| slot.borrow_mut().take())
}

/// `OSError(errno, message)`, with the portable errno Python uses everywhere.
pub(crate) fn os_error(error: &io::Error) -> PyErr {
    use io::ErrorKind as K;
    if let Some(interruption) = interruption() {
        return interruption;
    }
    let code = match error.kind() {
        K::NotFound => Some(2),
        K::PermissionDenied => Some(13),
        K::AlreadyExists => Some(17),
        K::NotADirectory => Some(20),
        K::IsADirectory => Some(21),
        K::InvalidInput => Some(22),
        K::StorageFull => Some(28),
        K::BrokenPipe => Some(32),
        K::WouldBlock => Some(EAGAIN),
        _ if error.get_ref().is_some_and(|e| e.is::<UnknownFormat>()) => Some(8),
        _ if cfg!(unix) => error.raw_os_error(),
        _ => None,
    };
    let text = message(error);
    match code {
        Some(code) => PyOSError::new_err((code, text)),
        None => PyOSError::new_err(text),
    }
}

/// Error of a stream that is not ready.
const EAGAIN: i32 = if cfg!(target_os = "macos") { 35 } else { 11 };
/// Error of what cannot seek.
const ESPIPE: i32 = 29;

/// A Python object with `read`, `write` and `seek`. It takes the interpreter
/// lock for each call, so callers must release it before waiting on a stream.
struct PyStream(Py<PyAny>);

pub(super) fn from_python(error: PyErr) -> io::Error {
    Python::attach(|py| {
        let code = error
            .value(py)
            .getattr("errno")
            .and_then(|v| v.extract::<i32>());
        let failure = match code {
            // Python's EPIPE is 32 even on Windows, where raw OS error 32
            // would mean a sharing violation.
            Ok(32) => io::ErrorKind::BrokenPipe.into(),
            Ok(ESPIPE) => io::ErrorKind::Unsupported.into(),
            Ok(EAGAIN) => io::ErrorKind::WouldBlock.into(),
            Ok(code) if cfg!(unix) => io::Error::from_raw_os_error(code),
            _ => io::Error::other(error.to_string()),
        };
        if !error.is_instance_of::<PyException>(py) {
            INTERRUPTION.with(|slot| slot.replace(Some(error)));
        }
        failure
    })
}

impl Read for PyStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        Python::attach(|py| {
            let data = self.0.call_method1(py, "read", (out.len(),))?;
            if data.is_none(py) {
                return Err(PyBlockingIOError::new_err((EAGAIN, "nothing to read yet")));
            }
            let data = data
                .bind(py)
                .cast::<PyBytes>()
                .map_err(|_| PyValueError::new_err("read() should return bytes"))?;
            let data = data.as_bytes();
            let n = data.len().min(out.len());
            out[..n].copy_from_slice(&data[..n]);
            Ok(n)
        })
        .map_err(from_python)
    }
}

impl Write for PyStream {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        Python::attach(|py| {
            let done = self
                .0
                .call_method1(py, "write", (PyBytes::new(py, data),))?;
            // Raw streams may write less than they are given, and return None when
            // they can take nothing. Others may always return None.
            if done.is_none(py) {
                let raw = py.import("io")?.getattr("RawIOBase")?;
                if self.0.bind(py).is_instance(&raw)? {
                    return Err(PyBlockingIOError::new_err((EAGAIN, "cannot write yet")));
                }
            }
            match done.extract::<usize>(py) {
                Ok(size) if size > data.len() => Err(PyValueError::new_err(
                    "write() returned more than it was given",
                )),
                size => Ok(size.unwrap_or(data.len())),
            }
        })
        .map_err(from_python)
    }

    fn flush(&mut self) -> io::Result<()> {
        Python::attach(|py| match self.0.getattr(py, "flush") {
            Ok(flush) => flush.call0(py).map(drop),
            Err(_) => Ok(()),
        })
        .map_err(from_python)
    }
}

impl Seek for PyStream {
    fn seek(&mut self, target: SeekFrom) -> io::Result<u64> {
        let (offset, whence) = match target {
            SeekFrom::Start(n) => (n as i64, 0),
            SeekFrom::Current(n) => (n, 1),
            SeekFrom::End(n) => (n, 2),
        };
        Python::attach(|py| {
            let seekable = self
                .0
                .call_method0(py, "seekable")
                .and_then(|v| v.extract::<bool>(py))
                .unwrap_or(true);
            if !seekable {
                return Ok(None);
            }
            self.0.call_method1(py, "seek", (offset, whence))?;
            self.0.call_method0(py, "tell")?.extract(py).map(Some)
        })
        .map_err(from_python)?
        .ok_or_else(|| io::Error::new(io::ErrorKind::Unsupported, "stream is not seekable"))
    }
}

/// The standard input, which can be a file: its end can then be checked.
fn standard_input() -> Box<dyn Source> {
    #[cfg(unix)]
    let handle = std::os::fd::AsFd::as_fd(&io::stdin()).try_clone_to_owned();
    #[cfg(windows)]
    let handle = std::os::windows::io::AsHandle::as_handle(&io::stdin()).try_clone_to_owned();
    if let Ok(mut file) = handle.map(std::fs::File::from) {
        let is_file = file.metadata().is_ok_and(|metadata| metadata.is_file());
        if is_file && file.stream_position().is_ok_and(|at| at == 0) {
            return Box::new(file);
        }
    }
    Box::new(Unseekable(io::stdin()))
}

/// The bytes of a file, of the standard input (`-`) or of a Python stream.
pub(crate) fn input(name: &Path, stream: Option<Py<PyAny>>) -> io::Result<Input> {
    let by_caller = stream.is_some();
    let source: Box<dyn Source> = match stream {
        Some(object) => Box::new(PyStream(object)),
        None if name == Path::new("-") => standard_input(),
        None => {
            let file = std::fs::File::open(name)?;
            // Unix opens folders, and only fails to read them.
            if file.metadata()?.is_dir() {
                error!("hts_hopen", "Failed to open file {}", name.display());
                return Err(io::Error::new(
                    io::ErrorKind::IsADirectory,
                    "Is a directory",
                ));
            }
            Box::new(file)
        }
    };
    let mut input = Input::new(source);
    // A thread that waits for the interpreter may never end if the program does,
    // and signals only reach the main one.
    input.by_caller = by_caller;
    Ok(input)
}

/// Where a mode that writes puts its bytes.
pub(crate) fn output(
    name: &Path,
    mode: &str,
    stream: Option<Py<PyAny>>,
) -> io::Result<Box<dyn Write + Send>> {
    let mut options = std::fs::OpenOptions::new();
    let options = match mode.starts_with('a') {
        true => options.append(true).create(true),
        false => (options.write(true).truncate(true).create(true)).create_new(mode.contains('x')),
    };
    Ok(match stream {
        Some(object) => Box::new(PyStream(object)),
        None if name == Path::new("-") => Box::new(io::stdout()),
        None => Box::new(options.open(name)?),
    })
}

pub(crate) enum Stream {
    Read(HtsReader),
    Write(HtsWriter),
    /// Files of alignments, once their header is read or written.
    Alignments(Box<AlnReader>),
    AlignmentsOut(Box<AlnWriter>),
}

/// The counterpart of `htsFile`. Python classes keep one and share it with
/// their iterators; closing it makes every later use fail cleanly.
#[pyclass(module = "rubam._rubam", frozen)]
pub(crate) struct HtsHandle {
    stream: Mutex<Option<Stream>>,
    format: Mutex<Format>,
    options: Mutex<Options>,
    threads: usize,
    #[pyo3(get)]
    pub(crate) is_write: bool,
}

pub(super) fn closed() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, "I/O operation on closed file")
}

impl HtsHandle {
    /// Locks the stream. Do it with the interpreter released, or not at all if
    /// another thread may hold it while it waits for Python.
    pub(crate) fn lock(&self) -> MutexGuard<'_, Option<Stream>> {
        self.stream.lock().unwrap_or_else(PoisonError::into_inner)
    }

    pub(crate) fn try_lock(&self) -> Option<MutexGuard<'_, Option<Stream>>> {
        self.stream.try_lock().ok()
    }

    pub(crate) fn format(&self) -> Format {
        *self.format.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Sets what a writer produces, once its header tells it.
    pub(crate) fn set_format(&self, category: Category, kind: Kind) {
        let mut format = self.format.lock().unwrap_or_else(PoisonError::into_inner);
        format.category = category;
        format.kind = kind;
    }

    /// What CRAM files need to be read or written.
    pub(crate) fn setup(&self) -> Setup {
        let options = self.options.lock().unwrap_or_else(PoisonError::into_inner);
        Setup {
            options: options.clone(),
            threads: self.threads,
            fetch: Some(Arc::new(fetch)),
        }
    }

    pub(crate) fn set_options(&self, options: Options) {
        *self.options.lock().unwrap_or_else(PoisonError::into_inner) = options;
    }

    /// Runs `f` on the reader, with the interpreter released.
    pub(crate) fn read<T: Send>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&mut HtsReader) -> io::Result<T> + Send,
    ) -> io::Result<T> {
        py.detach(|| match self.lock().as_mut() {
            Some(Stream::Read(reader)) => f(reader),
            Some(Stream::Alignments(reader)) => f(reader.stream()?),
            Some(_) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "file is not open for reading",
            )),
            None => Err(closed()),
        })
    }

    /// Runs `f` on the writer, with the interpreter released.
    pub(crate) fn write<T: Send>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&mut HtsWriter) -> io::Result<T> + Send,
    ) -> io::Result<T> {
        py.detach(|| match self.lock().as_mut() {
            Some(Stream::Write(writer)) => f(writer),
            Some(_) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "file is not open for writing",
            )),
            None => Err(closed()),
        })
    }
}

/// Reads a whole remote file. The caller has released the interpreter.
pub(crate) fn fetch(url: &str) -> io::Result<Vec<u8>> {
    Python::attach(|py| {
        let remote = py.import("rubam.compat.pysam._remote")?;
        let data = remote.call_method1("read_url", (url,))?;
        Ok(data.cast::<PyBytes>()?.as_bytes().to_vec())
    })
    .map_err(from_python)
}

/// Compression level of an `hts_open` mode: htslib's default is zlib's.
pub(crate) fn level(mode: &str) -> u32 {
    mode.chars().find_map(|c| c.to_digit(10)).unwrap_or(6)
}

#[pymethods]
impl HtsHandle {
    /// Opens a path (`-` is the standard stream) or a binary Python stream,
    /// with a mode of `hts_open`.
    #[new]
    #[pyo3(signature = (name, mode, threads = CInt(1), stream = None), text_signature = "(name, mode, threads=1, stream=None)")]
    fn new(
        py: Python<'_>,
        name: std::path::PathBuf,
        mode: &str,
        threads: CInt<i32>,
        stream: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
        let threads = usize::try_from(threads.0).unwrap_or(1);
        let text = name.to_string_lossy().into_owned();
        let options = Options {
            prefix: text
                .rsplit(std::path::is_separator)
                .next()
                .unwrap_or(&text)
                .into(),
            ..Options::default()
        };
        let by_name = stream.is_none();
        let (stream, format, is_write) = py
            .detach(|| -> io::Result<_> {
                if mode.starts_with('r') {
                    let source = input(&name, stream)?;
                    let opened = HtsReader::new(source, Some(&text), threads).and_then(
                        |(reader, format)| match is_readable(format.kind) {
                            true => Ok((Stream::Read(reader), format, false)),
                            false => Err(io::Error::other(UnknownFormat)),
                        },
                    );
                    if opened.is_err() {
                        error!("hts_hopen", "Failed to open file {text}");
                    }
                    return opened;
                }
                let out = output(&name, mode, stream)?;
                let (binary, cram) = (mode.contains('b'), mode.contains('c'));
                let compression = if cram {
                    Compression::Custom
                } else if mode.contains('u') {
                    Compression::None
                } else if mode.contains('g') {
                    Compression::Gzip
                } else if binary || mode.contains('z') {
                    Compression::Bgzf
                } else {
                    Compression::None
                };
                let kind = match (cram, binary) {
                    (true, _) => Kind::Cram,
                    (_, true) => Kind::Binary,
                    _ => Kind::Text,
                };
                let writer = match compression {
                    Compression::Gzip => HtsWriter::gzip(out, level(mode)),
                    Compression::Bgzf => HtsWriter::bgzf(out, level(mode), threads)?,
                    _ => HtsWriter::plain(out),
                };
                let format = Format::new(Category::Unknown, kind, compression);
                Ok((Stream::Write(writer), format, true))
            })
            .map_err(|e| {
                if by_name {
                    let why = message(&e);
                    error!("hts_open_format", "Failed to open file \"{text}\" : {why}");
                }
                os_error(&e)
            })?;
        Ok(Self {
            stream: Mutex::new(Some(stream)),
            format: Mutex::new(format),
            options: Mutex::new(options),
            threads,
            is_write,
        })
    }

    /// Closes the file and reports what could not be read or written.
    fn close(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| match self.lock().take() {
            Some(Stream::Write(mut writer)) => writer.finish(),
            Some(Stream::AlignmentsOut(mut writer)) => writer.finish(),
            Some(Stream::Read(mut reader)) => reader.stop(),
            Some(Stream::Alignments(mut reader)) => reader.stop(),
            None => Ok(()),
        })
        .map_err(|e| os_error(&e))
    }

    #[getter]
    pub(crate) fn closed(&self, py: Python<'_>) -> bool {
        match self.try_lock() {
            Some(stream) => stream.is_none(),
            None => py.detach(|| self.lock().is_none()),
        }
    }

    fn flush(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| match self.lock().as_mut() {
            Some(Stream::Write(writer)) => writer.flush(),
            Some(Stream::AlignmentsOut(writer)) => writer.flush(),
            _ => Ok(()),
        })
        .map_err(|e| os_error(&e))
    }

    /// Virtual offset in BGZF files, plain offset otherwise.
    fn tell(&self, py: Python<'_>) -> PyResult<u64> {
        py.detach(|| match self.lock().as_mut() {
            Some(Stream::Read(reader)) => Ok(reader.tell()),
            Some(Stream::Write(writer)) => writer.tell(),
            Some(Stream::Alignments(reader)) => Ok(reader.tell()),
            Some(Stream::AlignmentsOut(writer)) => writer.tell(),
            None => Err(closed()),
        })
        .map_err(|e| os_error(&e))
    }

    /// `whence` as in `io`: only plain files seek from elsewhere than their start.
    #[pyo3(signature = (offset, whence = 0))]
    fn seek(&self, py: Python<'_>, offset: u64, whence: i32) -> PyResult<()> {
        self.read(py, |reader| match (reader, whence, offset as i64) {
            (reader, 0, _) => reader.seek(offset),
            (HtsReader::Plain(input), 1, n) => input.seek_to(SeekFrom::Current(n)).map(drop),
            (HtsReader::Plain(input), 2, n) => input.seek_to(SeekFrom::End(n)).map(drop),
            _ => Err(io::ErrorKind::InvalidInput.into()),
        })
        .map_err(|e| os_error(&e))
    }

    /// Whether the BGZF end marker is there; `None` if it cannot be known.
    fn has_end_marker(&self, py: Python<'_>) -> PyResult<Option<bool>> {
        self.read(py, |reader| match reader {
            HtsReader::Bgzf(reader) => reader.ends_with_marker(),
            _ => Ok(None),
        })
        .map_err(|e| os_error(&e))
    }

    #[getter]
    fn category(&self) -> &'static str {
        match self.format().category {
            Category::Unknown => "UNKNOWN",
            Category::Alignments => "ALIGNMENTS",
            Category::Variants => "VARIANTS",
            Category::Index => "INDEX",
            Category::Regions => "REGIONS",
        }
    }

    #[getter(format)]
    fn format_name(&self) -> &'static str {
        match self.format().kind {
            Kind::Binary => "BINARY_FORMAT",
            Kind::Text => "TEXT_FORMAT",
            Kind::Sam => "SAM",
            Kind::Bam => "BAM",
            Kind::Bai => "BAI",
            Kind::Cram => "CRAM",
            Kind::Crai => "CRAI",
            Kind::Vcf => "VCF",
            Kind::Bcf => "BCF",
            Kind::Csi => "CSI",
            Kind::Gzi => "GZI",
            Kind::Tbi => "TBI",
            Kind::Bed => "BED",
            _ => "UNKNOWN",
        }
    }

    #[getter]
    fn compression(&self) -> &'static str {
        match self.format().compression {
            Compression::Gzip => "GZIP",
            Compression::Bgzf => "BGZF",
            Compression::None => "NONE",
            _ => "CUSTOM",
        }
    }

    #[getter]
    fn version(&self) -> (i16, i16) {
        let format = self.format();
        (format.major, format.minor)
    }

    #[getter]
    fn description(&self) -> String {
        self.format().description()
    }
}
