//! Iterators over the lines and the rows of tables.

use super::{lock, parser::Parser, split_line, text::Encoding};
use crate::{
    compat::{
        commands::region,
        convert::{c_int, force_bytes},
        handle::{input, interruption, os_error, raised, HtsHandle, Stream},
        variant::file::{Table, VariantIndex},
    },
    hts::{
        file::HtsReader,
        index::{Query, Span, START},
        log::error,
        tbx,
    },
};
use pyo3::{
    exceptions::{PyOSError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    types::{PyBytes, PyDict, PyString, PyTuple},
};
use std::{
    io::{self, BufRead},
    path::PathBuf,
    sync::{Arc, Mutex},
};

/// Copies the next line if all of it is in memory.
fn held_line(reader: &mut HtsReader, line: &mut Vec<u8>) -> bool {
    let bytes = reader.buffered();
    let Some((text, rest)) = split_line(bytes) else {
        return false;
    };
    let size = bytes.len() - rest.len();
    line.clear();
    line.extend_from_slice(text.strip_suffix(b"\r").unwrap_or(text));
    reader.consume(size);
    true
}

/// Next line. False at the end; `WouldBlock` if it takes to wait for it.
fn next_line(reader: &mut HtsReader, wait: bool, line: &mut Vec<u8>) -> io::Result<bool> {
    if wait {
        line.clear();
        if reader.read_until(b'\n', line)? == 0 {
            return Ok(false);
        }
        for end in [b'\n', b'\r'] {
            line.pop_if(|c| *c == end);
        }
        return Ok(true);
    }
    match held_line(reader, line) {
        true => Ok(true),
        false => Err(io::ErrorKind::WouldBlock.into()),
    }
}

/// A C string ends at its first null character.
fn c_string(bytes: &[u8]) -> &[u8] {
    bytes.split(|&c| c == 0).next().unwrap_or_default()
}

/// Rows of a region, in a file that others may read too.
struct Search {
    /// The iterator keeps its file open.
    _file: Py<PyAny>,
    handle: Py<HtsHandle>,
    table: Arc<Table>,
    query: Query,
    failed: bool,
    /// The last name that was looked up, and its number.
    name: Vec<u8>,
    tid: i32,
    line: Vec<u8>,
}

enum Stop {
    End,
    Closed,
    Failed,
    WouldBlock,
}

impl Search {
    fn next(&mut self, wait: bool) -> Result<(), Stop> {
        let handle = self.handle.get();
        let stream = match wait {
            true => Some(handle.lock()),
            false => handle.try_lock(),
        };
        let mut stream = stream.ok_or(Stop::WouldBlock)?;
        let Some(Stream::Read(reader)) = stream.as_mut() else {
            return Err(Stop::Closed);
        };
        if self.failed {
            return Err(Stop::End);
        }
        if !matches!(reader, HtsReader::Bgzf(_)) {
            error!(
                "tbx_itr_next1",
                "Only bgzf compressed files can be used with iterators"
            );
            return Err(Stop::Failed);
        }
        let (conf, ids) = &*self.table;
        let (line, name, tid) = (&mut self.line, &mut self.name, &mut self.tid);
        loop {
            let found = self.query.advance(reader, wait, |reader| {
                loop {
                    if !next_line(reader, wait, line)? {
                        return Ok(None);
                    }
                    if line.first().map(|&c| i32::from(c)) != Some(conf.comment) {
                        break;
                    }
                }
                let Some(interval) = tbx::parse(conf, line) else {
                    tbx::report(conf, line);
                    return Err(io::ErrorKind::InvalidData.into());
                };
                let found = &line[interval.name];
                if found != name.as_slice() {
                    *tid = *ids.get(found).ok_or(io::ErrorKind::InvalidData)?;
                    name.clear();
                    name.extend_from_slice(found);
                }
                Ok(Some(Span {
                    tid: *tid,
                    start: interval.start,
                    end: interval.end,
                }))
            });
            match found {
                Ok(true) if line.first() == Some(&b'#') => {}
                Ok(true) => return Ok(()),
                Ok(false) => return Err(Stop::End),
                Err(e) if e.kind() == io::ErrorKind::WouldBlock => return Err(Stop::WouldBlock),
                Err(_) => {
                    self.failed = true;
                    return Err(Stop::Failed);
                }
            }
        }
    }
}

/// iterates over rows in *tabixfile* in region
/// given by *tid*, *start* and *end*.
#[pyclass(module = "rubam.compat.pysam.libctabix", subclass, frozen)]
#[derive(Default)]
pub(super) struct TabixIterator {
    encoding: Mutex<Encoding>,
    search: Mutex<Option<Box<Search>>>,
}

impl TabixIterator {
    /// The next row, or None at the end. Its memory is to be given back.
    fn next(&self, py: Python<'_>) -> PyResult<Option<Vec<u8>>> {
        let take = |search: &mut Option<Box<Search>>, wait| {
            let search = search.as_mut().ok_or(Stop::Closed)?;
            search.next(wait)?;
            Ok(std::mem::take(&mut search.line))
        };
        let quick = match self.search.try_lock() {
            Ok(mut search) => take(&mut search, false),
            Err(_) => Err(Stop::WouldBlock),
        };
        let found = match quick {
            Err(Stop::WouldBlock) => py.detach(|| take(&mut lock(&self.search), true)),
            quick => quick,
        };
        match found {
            Ok(line) => Ok(Some(line)),
            Err(Stop::End) => Ok(None),
            Err(Stop::Closed) => Err(PyOSError::new_err("iteration on closed file")),
            Err(_) => Err(raised(PyValueError::new_err(
                "iteration failed (error code -2)",
            ))),
        }
    }

    fn give_back(&self, line: Vec<u8>) {
        if let Ok(mut search) = self.search.try_lock() {
            if let Some(search) = search.as_mut() {
                search.line = line;
            }
        }
    }
}

#[pymethods]
impl TabixIterator {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        Ok(Self {
            encoding: Mutex::new(Encoding::given(encoding)?),
            search: Mutex::default(),
        })
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let Some(line) = self.next(py)? else {
            return Ok(None);
        };
        let encoding = lock(&self.encoding).copy(py);
        let text = encoding.decode(py, c_string(&line));
        self.give_back(line);
        text.map(Some)
    }
}

/// iterates over mapped reads in a region.
///
/// The *parser* determines the encoding.
///
/// Returns parsed data.
#[pyclass(module = "rubam.compat.pysam.libctabix", extends = TabixIterator, subclass, frozen)]
pub(super) struct TabixIteratorParsed {
    parser: Py<Parser>,
}

fn parser_argument<'py>(parser: &Bound<'py, PyAny>) -> PyResult<Bound<'py, Parser>> {
    match parser.cast::<Parser>() {
        Ok(parser) => Ok(parser.clone()),
        Err(_) => Err(PyTypeError::new_err(format!(
            "Argument 'parser' has incorrect type (expected pysam.libctabix.Parser, got {})",
            parser.get_type().name()?
        ))),
    }
}

#[pymethods]
impl TabixIteratorParsed {
    #[new]
    fn new(parser: &Bound<'_, PyAny>) -> PyResult<PyClassInitializer<Self>> {
        let parser = parser_argument(parser)?.unbind();
        Ok(PyClassInitializer::from(TabixIterator::default()).add_subclass(Self { parser }))
    }

    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<Py<PyAny>>> {
        let rows = slf.as_super().get();
        let Some(line) = rows.next(slf.py())? else {
            return Ok(None);
        };
        let row = Parser::parse(slf.get().parser.bind(slf.py()), &line);
        rows.give_back(line);
        row.map(Some)
    }
}

/// Iterator over the rows of a region, or over all of them. None if the region
/// is not valid or not in the file.
#[pyfunction]
pub(super) fn tabix_rows(
    file: &Bound<'_, PyAny>,
    handle: Py<HtsHandle>,
    index: &Bound<'_, VariantIndex>,
    region: Option<&[u8]>,
    encoding: &Bound<'_, PyAny>,
    parser: &Bound<'_, PyAny>,
) -> PyResult<Option<Py<PyAny>>> {
    let py = file.py();
    let index = index.get();
    let Some(table) = &index.table else {
        return Ok(None);
    };
    let place = match region {
        None => Some((START, 0, 0)),
        Some(region) => region::find(c_string(region), |name| table.1.get(name).copied()),
    };
    let query = place.and_then(|(tid, start, end)| index.index.query(tid, start, end));
    let Some(query) = query else {
        return Ok(None);
    };
    let rows = TabixIterator {
        encoding: Mutex::new(Encoding::new(encoding)?),
        search: Mutex::new(Some(Box::new(Search {
            _file: file.clone().unbind(),
            handle,
            table: table.clone(),
            query,
            failed: false,
            name: Vec::new(),
            tid: -1,
            line: Vec::new(),
        }))),
    };
    if parser.is_none() {
        return Ok(Some(Py::new(py, rows)?.into_any()));
    }
    let parser = parser_argument(parser)?.unbind();
    let rows = PyClassInitializer::from(rows).add_subclass(TabixIteratorParsed { parser });
    Ok(Some(Py::new(py, rows)?.into_any()))
}

/// Lines at the start of a table that begin with its comment character.
#[pyfunction]
pub(super) fn tabix_header<'py>(
    py: Python<'py>,
    handle: &HtsHandle,
    index: &Bound<'py, VariantIndex>,
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    let comment = index.get().table.as_ref().map(|table| table.0.comment);
    let lines = handle.read(py, |reader| {
        let (mut lines, mut line) = (Vec::new(), Vec::new());
        // What follows a damaged block is not read.
        while reader.line(&mut line).unwrap_or(false) {
            if line.first().map(|&c| i32::from(c)) != comment {
                break;
            }
            lines.push(line.clone());
        }
        Ok(lines)
    });
    let lines = lines.map_err(|e| os_error(&e))?;
    let lines = lines.iter().map(|line| PyBytes::new(py, c_string(line)));
    Ok(lines.collect())
}

/// Lines of a file that nothing else reads.
#[derive(Default)]
struct Lines {
    reader: Mutex<Option<HtsReader>>,
    line: Mutex<Vec<u8>>,
}

impl Lines {
    fn open(py: Python<'_>, path: PathBuf, stream: Option<Py<PyAny>>) -> PyResult<Self> {
        let reader = py.detach(|| HtsReader::new(input(&path, stream)?, None, 1));
        let (reader, _) = reader.map_err(|e| os_error(&e))?;
        Ok(Self {
            reader: Mutex::new(Some(reader)),
            line: Mutex::default(),
        })
    }

    /// The next line that `keep` accepts. Its memory is to be given back.
    fn next(
        &self,
        py: Python<'_>,
        keep: impl Fn(&[u8]) -> bool + Sync,
    ) -> PyResult<Option<Vec<u8>>> {
        let mut line = std::mem::take(&mut *lock(&self.line));
        let read = |reader: &mut Option<HtsReader>, line: &mut Vec<u8>, wait| -> io::Result<bool> {
            let reader = reader.as_mut().ok_or(io::ErrorKind::NotFound)?;
            while next_line(reader, wait, line)? {
                if keep(line) {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        let quick = match self.reader.try_lock() {
            Ok(mut reader) => read(&mut reader, &mut line, false),
            Err(_) => Err(io::ErrorKind::WouldBlock.into()),
        };
        let found = match quick {
            Err(e) if e.kind() == io::ErrorKind::WouldBlock => {
                py.detach(|| read(&mut lock(&self.reader), &mut line, true))
            }
            quick => quick,
        };
        match found {
            Ok(more) => Ok(more.then_some(line)),
            Err(e) if e.kind() == io::ErrorKind::NotFound => Err(super::file_is_closed()),
            Err(e) => {
                // The lines end there in pysam, which says nothing of it.
                error!("bgzf_getline", "{e}");
                interruption().map_or(Ok(None), Err)
            }
        }
    }

    fn give_back(&self, line: Vec<u8>) {
        *lock(&self.line) = line;
    }
}

/// *(filename, buffer_size=65536, encoding="ascii")*
///
/// iterate line-by-line through gzip (or bgzip)
/// compressed file.
#[pyclass(module = "rubam.compat.pysam.libctabix", subclass, frozen)]
#[derive(Default)]
pub(super) struct GZIterator {
    lines: Lines,
    encoding: Encoding,
}

#[pymethods]
impl GZIterator {
    #[new]
    #[pyo3(signature = (filename, buffer_size=None, encoding=None))]
    fn new(
        filename: &Bound<'_, PyAny>,
        buffer_size: Option<&Bound<'_, PyAny>>,
        encoding: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let py = filename.py();
        if let Some(size) = buffer_size {
            c_int::<i32>(size, "int")?;
        }
        let os = py.import("os")?;
        if !os
            .getattr("path")?
            .call_method1("exists", (filename,))?
            .is_truthy()?
        {
            return Err(PyOSError::new_err(format!(
                "No such file or directory: {}",
                filename.str()?
            )));
        }
        let name = os.call_method1("fsdecode", (filename,))?;
        Ok(Self {
            lines: Lines::open(py, name.extract()?, None)?,
            encoding: Encoding::given(encoding)?,
        })
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let Some(line) = self.lines.next(py, |_| true)? else {
            return Ok(None);
        };
        let text = self.encoding.decode(py, c_string(&line));
        self.lines.give_back(line);
        text.map(Some)
    }
}

/// *(filename, buffer_size=65536, encoding="ascii")*
///
/// iterate line-by-line through gzip (or bgzip)
/// compressed file returning comments at top of file.
#[pyclass(module = "rubam.compat.pysam.libctabix", extends = GZIterator, subclass, frozen)]
pub(super) struct GZIteratorHead;

#[pymethods]
impl GZIteratorHead {
    #[new]
    #[pyo3(signature = (filename, buffer_size=None, encoding=None))]
    fn new(
        filename: &Bound<'_, PyAny>,
        buffer_size: Option<&Bound<'_, PyAny>>,
        encoding: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let lines = GZIterator::new(filename, buffer_size, encoding)?;
        Ok(PyClassInitializer::from(lines).add_subclass(Self))
    }

    fn __next__<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyBytes>>> {
        let line = slf.as_super().get().lines.next(slf.py(), |_| true)?;
        let line = line.filter(|line| line.first() == Some(&b'#'));
        Ok(line.map(|line| PyBytes::new(slf.py(), c_string(&line))))
    }
}

/// iterate line-by-line through gzip (or bgzip)
/// compressed file returning comments at top of file.
#[pyclass(module = "rubam.compat.pysam.libctabix", extends = GZIterator, subclass, frozen)]
pub(super) struct GZIteratorParsed {
    parser: Py<Parser>,
}

#[pymethods]
impl GZIteratorParsed {
    #[new]
    fn new(parser: &Bound<'_, PyAny>) -> PyResult<PyClassInitializer<Self>> {
        let parser = parser_argument(parser)?.unbind();
        Ok(PyClassInitializer::from(GZIterator::default()).add_subclass(Self { parser }))
    }

    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<Py<PyAny>>> {
        let lines = &slf.as_super().get().lines;
        let Some(line) = lines.next(slf.py(), |_| true)? else {
            return Ok(None);
        };
        let row = Parser::parse(slf.get().parser.bind(slf.py()), &line);
        lines.give_back(line);
        row.map(Some)
    }
}

/// Neither a comment nor an empty line.
fn is_row(line: &[u8]) -> bool {
    !matches!(line, [] | [b'#' | 0 | b'\n' | b'\r', ..])
}

/// *(infile, parser, buffer_size=65536)*
///
/// iterate over a compressed or uncompressed ``infile``.
///
#[pyclass(
    name = "tabix_file_iterator",
    module = "rubam.compat.pysam.libctabix",
    subclass,
    frozen
)]
pub(super) struct FileIterator {
    lines: Lines,
    parser: Py<Parser>,
}

#[pymethods]
impl FileIterator {
    #[new]
    #[pyo3(signature = (infile, parser, buffer_size=None))]
    fn new(
        infile: &Bound<'_, PyAny>,
        parser: &Bound<'_, PyAny>,
        buffer_size: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let py = infile.py();
        let parser = parser_argument(parser)?.unbind();
        if let Some(size) = buffer_size {
            c_int::<i32>(size, "int")?;
        }
        check_open(infile)?;
        // The file may be closed or moved without an effect on this one.
        let os = py.import("os")?;
        let copy = os.call_method1("dup", (infile.call_method0("fileno")?,))?;
        let stream = os.call_method1("fdopen", (copy, "rb", 0))?;
        Ok(Self {
            lines: Lines::open(py, PathBuf::new(), Some(stream.unbind()))?,
            parser,
        })
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        let Some(line) = self.lines.next(py, is_row)? else {
            return Ok(None);
        };
        let row = Parser::parse(self.parser.bind(py), &line);
        self.lines.give_back(line);
        row.map(Some)
    }
}

fn check_open(file: &Bound<'_, PyAny>) -> PyResult<()> {
    match file.getattr(intern!(file.py(), "closed"))?.is_truthy()? {
        true => Err(PyValueError::new_err("I/O operation on closed file.")),
        false => Ok(()),
    }
}

/// Rows of any object that has `readline`.
#[pyclass(module = "rubam._rubam", subclass)]
pub(super) struct TableIterator {
    #[pyo3(get, set)]
    infile: Py<PyAny>,
    #[pyo3(get, set)]
    parser: Py<PyAny>,
}

#[pymethods]
impl TableIterator {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(
        py: Python<'_>,
        _args: &Bound<'_, PyTuple>,
        _kwargs: Option<&Bound<'_, PyDict>>,
    ) -> Self {
        Self {
            infile: py.None(),
            parser: py.None(),
        }
    }

    fn __init__(&mut self, infile: Bound<'_, PyAny>, parser: Py<PyAny>) -> PyResult<()> {
        check_open(&infile)?;
        self.infile = infile.unbind();
        self.parser = parser;
        Ok(())
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<Py<PyAny>>> {
        let py = slf.py();
        let (infile, parser) = {
            let slf = slf.borrow();
            (slf.infile.clone_ref(py), slf.parser.clone_ref(py))
        };
        let (infile, parser) = (infile.bind(py), parser.bind(py));
        let ours = parser.cast::<Parser>().ok();
        let encoding = match ours {
            Some(parser) => parser.borrow().encoding.copy(py),
            None => Encoding::new(&parser.call_method0("get_encoding")?)?,
        };
        check_open(infile)?;
        loop {
            let line = infile.call_method0(intern!(py, "readline"))?;
            if !line.is_truthy()? {
                return Ok(None);
            }
            let bytes = encoding.encode(&line)?;
            let row = bytes.as_bytes();
            if !is_row(row) {
                continue;
            }
            if !matches!(row, [.., b'\n' | b'\r']) {
                return Err(PyValueError::new_err(format!(
                    "incomplete line at {}",
                    line.str()?
                )));
            }
            return match ours {
                Some(parser) => Parser::parse(parser, row).map(Some),
                None => parser
                    .call1((&bytes, row.len()))
                    .map(|row| Some(row.unbind())),
            };
        }
    }
}

impl Encoding {
    /// `force_bytes`
    fn encode<'py>(&self, line: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyBytes>> {
        let simple = match (self, line.cast::<PyString>()) {
            (Self::Ascii, Ok(text)) => text.to_cow().is_ok_and(|text| text.is_ascii()),
            (Self::Other(_), Ok(_)) => false,
            _ => true,
        };
        if simple {
            if let Some(bytes) = force_bytes(line)? {
                return Ok(bytes);
            }
        }
        let py = line.py();
        let bytes = py
            .import("rubam.compat.pysam.libcutils")?
            .call_method1("force_bytes", (line, self.object(py)))?;
        Ok(bytes.cast_into()?)
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<TabixIterator>()?;
    m.add_class::<TabixIteratorParsed>()?;
    m.add_class::<GZIterator>()?;
    m.add_class::<GZIteratorHead>()?;
    m.add_class::<GZIteratorParsed>()?;
    m.add_class::<FileIterator>()?;
    m.add_class::<TableIterator>()?;
    m.add_function(wrap_pyfunction!(tabix_rows, m)?)?;
    m.add_function(wrap_pyfunction!(tabix_header, m)?)
}
