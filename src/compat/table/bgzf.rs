//! `BGZFile`, the file object of BGZF files.

use super::{lock, split_line};
use crate::{
    compat::{
        handle::{input, level, output, raised},
        os_error,
    },
    hts::{
        fai::Gzi,
        file::{HtsReader, HtsWriter},
        format, log,
    },
};
use pyo3::{
    exceptions::{PyException, PyIOError, PyOSError, PyValueError},
    prelude::*,
    types::{PyBytes, PyDict, PyTuple, PyType},
};
use std::{
    io::{self, BufRead, Read, Write},
    path::PathBuf,
    sync::Mutex,
};

const EBADF: i32 = 9;
/// Size of the blocks a plain file is read or written by.
const BLOCK: u64 = 0x10000;

enum File {
    /// With the offset where plain files were last sought.
    Read(HtsReader, u64),
    Write(HtsWriter),
}

impl File {
    fn open(name: &str, mode: &str, indexed: bool, stream: Option<Py<PyAny>>) -> io::Result<Self> {
        let path = std::path::Path::new(name);
        if mode.contains('r') {
            let mut input = input(path, stream)?;
            let compression = format::detect(&mut input, Some(name))?.compression;
            return Ok(Self::Read(HtsReader::decompress(input, compression, 1)?, 0));
        }
        if !mode.contains(['w', 'a', 'x']) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Invalid argument",
            ));
        }
        let out = output(path, mode, stream)?;
        let mut writer = if mode.contains('u') {
            HtsWriter::plain(out)
        } else if mode.contains('g') {
            HtsWriter::gzip(out, level(mode))
        } else {
            HtsWriter::bgzf(out, level(mode), 1)?
        };
        if let (true, HtsWriter::Bgzf(writer)) = (indexed, &mut writer) {
            writer.keep_starts();
        }
        Ok(Self::Write(writer))
    }

    /// Virtual offset. Plain files have one too, in blocks of 64 KiB.
    fn tell(&mut self) -> io::Result<u64> {
        match self {
            Self::Read(reader @ HtsReader::Plain(_), base) => {
                let offset = reader.tell();
                let within = match reader.fill_buf()?.is_empty() {
                    true => 0,
                    false => (offset - *base) % BLOCK,
                };
                Ok(((offset - within) << 16) | within)
            }
            Self::Read(reader, _) => Ok(reader.tell()),
            Self::Write(writer @ (HtsWriter::Plain(..) | HtsWriter::Gzip(..))) => {
                let offset = writer.tell()?;
                Ok(((offset - offset % BLOCK) << 16) | (offset % BLOCK))
            }
            Self::Write(writer) => writer.tell(),
        }
    }

    fn seek(&mut self, offset: u64) -> io::Result<()> {
        match self {
            Self::Read(reader @ HtsReader::Plain(_), base) => {
                *base = offset >> 16;
                reader.seek(*base + (offset & 0xffff))
            }
            Self::Read(HtsReader::Gzip(_, 0), _) if offset == 0 => Ok(()),
            Self::Read(reader, _) => reader.seek(offset),
            Self::Write(_) => Err(io::ErrorKind::Unsupported.into()),
        }
    }

    fn close(mut self, index: Option<&[u8]>) -> Result<(), (&'static str, Option<Self>)> {
        if let Self::Write(writer) = &mut self {
            if writer.flush().is_err() {
                return Err(("Error flushing BGZFile object", Some(self)));
            }
        }
        if let Some(index) = index {
            let blocks = match &self {
                Self::Write(HtsWriter::Bgzf(writer)) => writer.starts(),
                // Without blocks, the index is empty.
                Self::Write(_) => &[],
                _ => {
                    log::error!("bgzf_index_dump", "Called for BGZF handle with no index");
                    return Err(("Cannot write index", Some(self)));
                }
            };
            // The first block needs no address.
            let blocks = Gzi(blocks.get(1..).unwrap_or_default().to_vec());
            let mut out = Vec::new();
            let path = PathBuf::from(String::from_utf8_lossy(index).into_owned());
            if blocks.write(&mut out).is_err() || std::fs::write(path, out).is_err() {
                return Err(("Cannot write index", Some(self)));
            }
        }
        let ended = match &mut self {
            Self::Write(writer) => writer.finish(),
            Self::Read(reader, _) => reader.stop(),
        };
        ended.map_err(|_| ("Error closing BGZFile object", None))
    }
}

/// The BGZFile class simulates most of the methods of a file object with
/// the exception of the truncate() method.
///
/// This class only supports opening files in binary mode. If you need to open a
/// compressed file in text mode, use the gzip.open() function.
///
/// The mode argument can be any of 'r', 'rb', 'a', 'ab', 'w', 'wb', 'x', or
/// 'xb' depending on whether the file will be read or written.  The default
/// is the mode of fileobj if discernible; otherwise, the default is 'rb'.
/// A mode of 'r' is equivalent to one of 'rb', and similarly for 'w' and
/// 'wb', 'a' and 'ab', and 'x' and 'xb'.
#[pyclass(module = "rubam.compat.pysam.libcbgzf", subclass)]
#[derive(Default)]
pub(super) struct BGZFile {
    file: Mutex<Option<File>>,
    writes: bool,
    #[pyo3(get)]
    name: Option<Py<PyBytes>>,
    #[pyo3(get)]
    index: Option<Py<PyBytes>>,
}

fn closed(method: &str) -> PyErr {
    PyValueError::new_err(format!("{method}() on closed BGZFile object"))
}

impl BGZFile {
    /// Runs `f` on the open file, with the interpreter released.
    fn with<T: Send>(
        &self,
        py: Python<'_>,
        method: &str,
        f: impl FnOnce(&mut File) -> T + Send,
    ) -> PyResult<T> {
        py.detach(|| lock(&self.file).as_mut().map(f))
            .ok_or_else(|| closed(method))
    }

    fn is_open(&self, py: Python<'_>) -> bool {
        super::is_open(py, &self.file)
    }
}

#[pymethods]
impl BGZFile {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self::default()
    }

    #[pyo3(signature = (filename, mode=None, index=None))]
    fn __init__(
        &mut self,
        py: Python<'_>,
        filename: &Bound<'_, PyAny>,
        mode: Option<&str>,
        index: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        let mode = match mode.unwrap_or_default() {
            mode if mode.contains(['t', 'U']) => {
                let mode = pyo3::types::PyString::new(py, mode).repr()?;
                return Err(PyValueError::new_err(format!("Invalid mode: {mode}")));
            }
            "" => "rb",
            mode => mode,
        };
        let package = py.import("rubam.compat.pysam.libcutils")?;
        let encode = |name: &Bound<'_, PyAny>| -> PyResult<Py<PyBytes>> {
            let name = package.call_method1("encode_filename", (name,))?;
            Ok(name.cast_into::<PyBytes>()?.unbind())
        };
        self.name = Some(encode(filename)?);
        self.index = index.map(encode).transpose()?;
        let (path, stream): (String, Option<Py<PyAny>>) = py
            .import("rubam.compat.pysam.libchtslib")?
            .call_method1(
                "_find",
                (package
                    .py()
                    .import("os")?
                    .call_method1("fsdecode", (filename,))?,),
            )?
            .extract()?;
        let indexed = self.index.is_some();
        let file = py
            .detach(|| File::open(&path, mode, indexed, stream))
            .map_err(|e| {
                let error = os_error(&e);
                let _ = error.value(py).setattr("filename", filename);
                error
            })?;
        self.writes = matches!(file, File::Write(_));
        self.file = Mutex::new(Some(file));
        Ok(())
    }

    fn write(&self, py: Python<'_>, data: &Bound<'_, PyAny>) -> PyResult<usize> {
        if !self.is_open(py) {
            return Err(closed("write"));
        }
        if !self.writes {
            let message = "write() on read-only BGZFile object";
            return Err(PyIOError::new_err((EBADF, message)));
        }
        let copy;
        let data = match data.cast::<PyBytes>() {
            Ok(data) => data,
            // Whatever has a buffer.
            Err(_) => {
                let view = py.import("builtins")?.call_method1("memoryview", (data,))?;
                copy = view.call_method0("tobytes")?.cast_into::<PyBytes>()?;
                &copy
            }
        };
        let bytes = data.as_bytes();
        self.with(py, "write", |file| match file {
            File::Write(writer) => writer.write_all(bytes),
            File::Read(..) => Err(io::ErrorKind::Unsupported.into()),
        })?
        .map_err(|_| raised(PyIOError::new_err("BGZFile write failed")))?;
        Ok(bytes.len())
    }

    #[pyo3(signature = (size=-1), text_signature = "($self, size=-1)")]
    fn read<'py>(&self, py: Python<'py>, size: i64) -> PyResult<Bound<'py, PyBytes>> {
        if !self.is_open(py) {
            return Err(closed("read"));
        }
        if self.writes {
            let message = "read() on write-only BGZFile object";
            return Err(PyIOError::new_err((EBADF, message)));
        }
        let limit = u64::try_from(size).unwrap_or(u64::MAX);
        let mut data = Vec::new();
        self.with(py, "read", |file| match file {
            File::Read(reader, _) => reader.take(limit).read_to_end(&mut data).map(drop),
            File::Write(_) => Err(io::ErrorKind::Unsupported.into()),
        })?
        .map_err(|_| raised(PyIOError::new_err("Error reading from BGZFile")))?;
        Ok(PyBytes::new(py, &data))
    }

    #[getter]
    fn closed(&self, py: Python<'_>) -> bool {
        !self.is_open(py)
    }

    fn close(&self, py: Python<'_>) -> PyResult<()> {
        let index = self.index.as_ref().map(|index| index.as_bytes(py).to_vec());
        let index = index.filter(|index| !index.is_empty());
        py.detach(|| {
            let mut slot = lock(&self.file);
            match slot.take().map(|file| file.close(index.as_deref())) {
                None | Some(Ok(())) => Ok(()),
                Some(Err((message, file))) => {
                    *slot = file;
                    Err(message)
                }
            }
        })
        .map_err(PyIOError::new_err)
    }

    fn __enter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    #[pyo3(name = "__exit__")]
    fn exit(
        slf: &Bound<'_, Self>,
        r#type: &Bound<'_, PyAny>,
        _value: &Bound<'_, PyAny>,
        _tb: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let py = slf.py();
        let stopped = r#type
            .cast::<PyType>()
            .is_ok_and(|kind| !kind.is_subclass_of::<PyException>().unwrap_or(true));
        match slf.call_method0("close") {
            // Ctrl-C goes on: that what it interrupted is not complete is no news.
            Err(e) if stopped && e.is_instance_of::<PyOSError>(py) => Ok(()),
            closed => closed.map(drop),
        }
    }

    fn flush(&self, py: Python<'_>) -> PyResult<()> {
        let done = self.with(py, "flush", |file| match file {
            File::Write(writer) => writer.flush(),
            File::Read(..) => Ok(()),
        });
        match done {
            Ok(Err(_)) => Err(PyIOError::new_err("Error flushing BGZFile object")),
            _ => Ok(()),
        }
    }

    /// Invoke the underlying file object's fileno() method.
    ///
    /// This will raise AttributeError if the underlying file object
    /// doesn't support fileno().
    ///
    fn fileno(&self) -> PyResult<()> {
        Err(pyo3::exceptions::PyAttributeError::new_err("fileno"))
    }

    /// Return the uncompressed stream file position indicator to the
    /// beginning of the file
    fn rewind(&self, py: Python<'_>) -> PyResult<()> {
        if self.writes && self.is_open(py) {
            return Err(PyIOError::new_err("Can't rewind in write mode"));
        }
        self.with(py, "rewind", |file| file.seek(0))?
            .map_err(|_| raised(PyIOError::new_err("Error seeking BGZFFile object")))
    }

    fn readable(&self, py: Python<'_>) -> PyResult<bool> {
        match self.is_open(py) {
            true => Ok(!self.writes),
            false => Err(closed("readable")),
        }
    }

    fn writable(&self, py: Python<'_>) -> bool {
        self.writes && self.is_open(py)
    }

    fn seekable(&self) -> bool {
        true
    }

    fn tell(&self, py: Python<'_>) -> PyResult<u64> {
        self.with(py, "seek", File::tell)?
            .map_err(|_| raised(PyIOError::new_err("Error in tell on BGZFFile object")))
    }

    #[pyo3(signature = (offset, whence=0))]
    fn seek(&self, py: Python<'_>, offset: i64, whence: i64) -> PyResult<i32> {
        if !self.is_open(py) {
            return Err(closed("seek"));
        }
        if whence != 0 {
            return Err(PyValueError::new_err("Seek from end not supported"));
        }
        self.with(py, "seek", |file| match u64::try_from(offset) {
            Ok(offset) => file.seek(offset),
            Err(_) => Err(io::ErrorKind::InvalidInput.into()),
        })?
        .map_err(|_| raised(PyIOError::new_err("Error seeking BGZFFile object")))?;
        Ok(0)
    }

    /// Reads the next line, and returns it without its end.
    #[pyo3(signature = (size=None))]
    fn readline<'py>(
        &self,
        py: Python<'py>,
        size: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let _ = size;
        let trim = |line: &mut Vec<u8>| {
            for end in [b'\n', b'\r'] {
                if line.last() == Some(&end) {
                    line.pop();
                }
            }
        };
        if let Ok(mut file) = self.file.try_lock() {
            if let Some(File::Read(reader, _)) = file.as_mut() {
                if let Some((line, _)) = split_line(reader.buffered()) {
                    let text = PyBytes::new(py, line.strip_suffix(b"\r").unwrap_or(line));
                    let size = line.len() + 1;
                    reader.consume(size);
                    return Ok(text);
                }
            }
        }
        let mut line = Vec::new();
        self.with(py, "readline", |file| match file {
            File::Read(reader, _) => reader.read_until(b'\n', &mut line).map(drop),
            File::Write(_) => Err(io::ErrorKind::Unsupported.into()),
        })?
        .map_err(|_| raised(PyIOError::new_err("Error reading line in BGZFFile object")))?;
        trim(&mut line);
        Ok(PyBytes::new(py, &line))
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyAny>>> {
        let line = slf.call_method0("readline")?;
        Ok(Some(line).filter(|line| line.is_truthy().unwrap_or(true)))
    }
}

impl Drop for BGZFile {
    fn drop(&mut self) {
        let index = self.index.take();
        let file = (self.file.get_mut()).unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(file) = file.take() {
            let index = Python::attach(|py| index.map(|index| index.as_bytes(py).to_vec()));
            let _ = file.close(index.as_deref());
        }
    }
}
