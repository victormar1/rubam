//! Reading and writing of records, and the indexes of variant files.

use super::{header::VariantHeader, record::VariantRecord, typed_argument};
use crate::{
    compat::{interruption, os_error, raised, HtsHandle},
    hts::{
        file::HtsReader,
        format::{Category, Kind},
        index::{Index, Query, Span},
        input::Input,
        log::{error, warning},
        tbx::{self, Conf},
        vcf::{io as vcf_io, parse, record, Record},
    },
};
use pyo3::{
    exceptions::{PyOSError, PyValueError},
    prelude::*,
    types::{PyDict, PyTuple},
};
use std::{
    collections::HashMap,
    io,
    path::PathBuf,
    sync::{Arc, Mutex, MutexGuard, PoisonError},
    time::UNIX_EPOCH,
};

fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Outcome of a read. The inner error is the mask of a record that is refused.
type Outcome = io::Result<Result<Option<Record>, u32>>;

/// Buffers that are used again for every record.
#[derive(Default)]
struct Buffers {
    line: Vec<u8>,
    scratch: parse::Scratch,
}

const fn parts(drop_samples: bool) -> u8 {
    if drop_samples {
        record::SHARED
    } else {
        0
    }
}

/// `bcf_read`
fn read_next(
    reader: &mut HtsReader,
    header: &VariantHeader,
    is_bcf: bool,
    drop_samples: bool,
    buffers: &mut Buffers,
) -> Outcome {
    if !is_bcf {
        if !reader.line(&mut buffers.line)? {
            return Ok(Ok(None));
        }
        let header = &mut header.lock_detached();
        let parts = parts(drop_samples);
        return Ok(parse::parse(&buffers.line, header, parts, &mut buffers.scratch).map(Some));
    }
    let Some(mut record) = vcf_io::read_bcf(reader)? else {
        return Ok(Ok(None));
    };
    let header = header.lock_detached();
    if vcf_io::check(&mut record, &header).is_err() {
        return Ok(Err(record.errors));
    }
    record.select_samples(&header);
    Ok(Ok(Some(record)))
}

/// What an open file shares with the objects that read it.
#[derive(Default)]
struct State {
    handle: Option<Py<HtsHandle>>,
    header: Option<Py<VariantHeader>>,
    filename: Option<Py<PyAny>>,
    drop_samples: bool,
    is_reading: bool,
    header_written: bool,
    is_bcf: bool,
    buffers: Buffers,
}

fn closed() -> PyErr {
    PyValueError::new_err("I/O operation on closed file")
}

/// `OSError(errno, "<message>: <reason>", filename)`
fn write_error(py: Python<'_>, message: &str, error: &io::Error, state: &State) -> PyErr {
    if let Some(interruption) = interruption() {
        return interruption;
    }
    let source = os_error(error);
    let value = source.value(py);
    let errno = value.getattr("errno").ok().filter(|v| !v.is_none());
    let reason = value.getattr("strerror").ok().filter(|v| !v.is_none());
    let reason = reason.map_or_else(|| error.to_string(), |reason| reason.to_string());
    let filename = state.filename.as_ref().map(|name| name.clone_ref(py));
    let errno = errno.map(Bound::unbind);
    PyOSError::new_err((errno, format!("{message}: {reason}"), filename))
}

/// The part of :class:`VariantFile` that runs for every record.
#[pyclass(module = "rubam._rubam", subclass, frozen)]
pub(crate) struct VariantStream {
    state: Mutex<State>,
}

impl VariantStream {
    fn open_state(&self, py: Python<'_>) -> PyResult<(Py<HtsHandle>, Py<VariantHeader>, bool)> {
        let state = lock(&self.state);
        match (&state.handle, &state.header) {
            (Some(handle), Some(header)) => Ok((
                handle.clone_ref(py),
                header.clone_ref(py),
                state.drop_samples,
            )),
            _ => Err(closed()),
        }
    }
}

#[pymethods]
impl VariantStream {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self {
            state: Mutex::default(),
        }
    }

    /// Sets what is read or written. Without a handle, the file is closed.
    #[pyo3(signature = (handle = None, header = None, filename = None, drop_samples = false, is_reading = false, header_written = false))]
    fn _attach(
        &self,
        handle: Option<Py<HtsHandle>>,
        header: Option<Py<VariantHeader>>,
        filename: Option<Py<PyAny>>,
        drop_samples: bool,
        is_reading: bool,
        header_written: bool,
    ) {
        let format = handle.as_ref().map(|handle| handle.get().format().kind);
        let new = State {
            is_bcf: format == Some(Kind::Bcf),
            buffers: Buffers::default(),
            handle,
            header,
            filename,
            drop_samples,
            is_reading,
            header_written,
        };
        // The old objects are released once the lock is.
        let old = std::mem::replace(&mut *lock(&self.state), new);
        drop(old);
    }

    /// VariantHeader : the header of the file.
    #[getter]
    fn header(&self, py: Python<'_>) -> Option<Py<VariantHeader>> {
        let state = lock(&self.state);
        state.header.as_ref().map(|header| header.clone_ref(py))
    }

    #[getter]
    fn drop_samples(&self) -> bool {
        lock(&self.state).drop_samples
    }

    #[getter]
    fn is_reading(&self) -> bool {
        lock(&self.state).is_reading
    }

    #[getter]
    fn header_written(&self) -> bool {
        lock(&self.state).header_written
    }

    fn _start_reading(&self) {
        lock(&self.state).is_reading = true;
    }

    fn _ignore_samples(&self) {
        lock(&self.state).drop_samples = true;
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<VariantRecord>> {
        let (handle, header, drop_samples, is_bcf, mut buffers) = {
            let mut state = lock(&self.state);
            let state = &mut *state;
            let (Some(handle), Some(header)) = (&state.handle, &state.header) else {
                return Err(closed());
            };
            let (handle, header) = (handle.clone_ref(py), header.clone_ref(py));
            let buffers = std::mem::take(&mut state.buffers);
            (handle, header, state.drop_samples, state.is_bcf, buffers)
        };
        let shared = header.get();
        let outcome = handle.get().read(py, |reader| {
            read_next(reader, shared, is_bcf, drop_samples, &mut buffers)
        });
        lock(&self.state).buffers = buffers;
        match outcome {
            Ok(Ok(Some(record))) => VariantRecord::checked(header, record).map(Some),
            Ok(Ok(None)) => Ok(None),
            Ok(Err(0)) => Err(PyOSError::new_err("truncated file")),
            Ok(Err(_)) => Err(PyOSError::new_err("unable to parse next record")),
            Err(_) => Err(read_error(py, handle.get())),
        }
    }

    /// Writes the header, unless it is done.
    fn _write_header(&self, py: Python<'_>) -> PyResult<()> {
        let (handle, header, _) = self.open_state(py)?;
        if std::mem::replace(&mut lock(&self.state).header_written, true) {
            return Ok(());
        }
        let is_bcf = matches!(handle.get().format().kind, Kind::Binary | Kind::Bcf);
        let kind = if is_bcf { Kind::Bcf } else { Kind::Vcf };
        handle.get().set_format(Category::Variants, kind);
        lock(&self.state).is_bcf = is_bcf;
        let shared = header.get();
        let written = handle.get().write(py, |writer| {
            let mut txt = Vec::new();
            let mut header = shared.lock_detached();
            header.linked = true;
            header.write(&mut txt, is_bcf);
            drop(header);
            vcf_io::write_header(writer, txt, is_bcf)
        });
        written.map_err(|e| write_error(py, "Can't write headers", &e, &lock(&self.state)))
    }

    /// write a single :class:`pysam.VariantRecord` to disk.
    ///
    /// returns the number of bytes written.
    fn write(&self, py: Python<'_>, record: &Bound<'_, PyAny>) -> PyResult<i32> {
        let record = typed_argument::<VariantRecord>("record", record)?
            .ok_or_else(|| PyValueError::new_err("record must not be None"))?;
        let (handle, header, _) = self.open_state(py)?;
        if !handle.get().is_write {
            return Err(PyValueError::new_err(
                "cannot write to a Variantfile opened for reading",
            ));
        }
        if !self.header_written() {
            self._write_header(py)?;
        }
        let is_bcf = lock(&self.state).is_bcf;
        let given = record.try_borrow()?.record.n_sample;
        let samples = header.get().lock(py).samples().len();
        if given != samples {
            return Err(PyValueError::new_err(format!(
                "Invalid VariantRecord.  Number of samples does not match header ({given} vs {samples})"
            )));
        }
        VariantRecord::sync_end(record)?;
        let mut out = Vec::with_capacity(256);
        let encoded = {
            let mut record = record.try_borrow_mut()?;
            let header = header.get().lock(py);
            if is_bcf {
                record.record.write_bcf(&header, &mut out)
            } else {
                record.record.write_vcf(&header, &mut out)
            }
        };
        let written = match encoded {
            Ok(()) => handle.get().write(py, |writer| {
                writer.reserve(out.len())?;
                io::Write::write_all(writer, &out)
            }),
            Err(record::Refused) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Invalid argument",
            )),
        };
        written.map_err(|e| write_error(py, "Can't write record", &e, &lock(&self.state)))?;
        Ok(0)
    }
}

/// htslib does not tell a stream that fails from one that is cut.
fn read_error(py: Python<'_>, handle: &HtsHandle) -> PyErr {
    raised(if handle.closed(py) {
        closed()
    } else {
        PyOSError::new_err("truncated file")
    })
}

/// How the lines of a table are read, and the numbers of its names.
pub(crate) type Table = (Conf, HashMap<Vec<u8>, i32>);

/// The index of a variant file.
#[pyclass(module = "rubam._rubam", frozen)]
pub(crate) struct VariantIndex {
    pub(crate) index: Arc<Index>,
    /// `None` for BCF.
    pub(crate) table: Option<Arc<Table>>,
    names: Vec<Vec<u8>>,
}

impl VariantIndex {
    fn wrap(index: Index, is_table: bool) -> Option<Self> {
        let mut names = Vec::new();
        let mut table = None;
        if is_table {
            let (conf, found) = Conf::from_meta(&index.meta)?;
            let ids = found.iter().cloned().zip(0..).collect();
            table = Some(Arc::new((conf, ids)));
            names = found;
        }
        Some(Self {
            index: Arc::new(index),
            table,
            names,
        })
    }
}

#[pymethods]
impl VariantIndex {
    /// Loads the index of a file, or None if there is none that can be used.
    /// Its place is found from the one of the file if it is not given.
    #[staticmethod]
    #[pyo3(signature = (path, index_path, is_table))]
    fn load(
        py: Python<'_>,
        path: PathBuf,
        index_path: Option<PathBuf>,
        is_table: bool,
    ) -> Option<Self> {
        let index = py.detach(|| {
            let extensions: &[&str] = if is_table { &["csi", "tbi"] } else { &["csi"] };
            let found = index_path.or_else(|| vcf_io::find_index(&path, extensions));
            let Some(found) = found else {
                error!(
                    "idx_find_and_load",
                    "Could not retrieve index file for '{}'",
                    path.display()
                );
                return None;
            };
            let modified = |path: &PathBuf| {
                let time = path.metadata().ok()?.modified().ok()?;
                Some(time.duration_since(UNIX_EPOCH).ok()?.as_secs())
            };
            if let (Some(data), Some(index)) = (modified(&path), modified(&found)) {
                if index < data {
                    warning!(
                        "hts_idx_load3",
                        "The index file is older than the data file: {}",
                        found.display()
                    );
                }
            }
            match Index::load(&found) {
                Ok(index) => Some(index),
                Err(e) => {
                    let path = found.display();
                    let reason = e.to_string();
                    let reason = reason.split(" (os error").next().unwrap_or_default();
                    error!(
                        "hts_idx_load3",
                        "Could not load local index file '{path}' : {reason}"
                    );
                    None
                }
            }
        })?;
        Self::wrap(index, is_table)
    }

    /// Reads an index from its content.
    #[staticmethod]
    fn read(py: Python<'_>, content: Vec<u8>, is_table: bool) -> Option<Self> {
        let index = py.detach(|| {
            let input = Input::new(Box::new(io::Cursor::new(content)));
            let (mut reader, _) = HtsReader::new(input, None, 1).ok()?;
            Index::read(&mut reader).ok()
        })?;
        Self::wrap(index, is_table)
    }

    /// Names of the sequences that the index knows.
    fn names<'py>(
        &self,
        py: Python<'py>,
        header: Option<&Bound<'py, VariantHeader>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let names: Vec<Option<Vec<u8>>> = match header {
            None => self.names.iter().cloned().map(Some).collect(),
            Some(header) => {
                let header = header.get().lock(py);
                // The number of a name is its place, so those without a name count.
                let ids = 0..self.index.len() as i32;
                ids.map(|id| header.contigs.get(id).map(|e| e.name.to_vec()))
                    .collect()
            }
        };
        let names = names.iter().map(|name| {
            let name = name.as_deref();
            name.map(|name| super::text(py, name)).transpose()
        });
        PyTuple::new(py, names.collect::<PyResult<Vec<_>>>()?)
    }
}

/// A search that goes on.
struct Search {
    handle: Py<HtsHandle>,
    header: Py<VariantHeader>,
    drop_samples: bool,
    query: Query,
    table: Option<Arc<Table>>,
    buffers: Buffers,
}

/// Records of a region.
#[pyclass(module = "rubam._rubam", subclass, frozen)]
pub(crate) struct VariantIterator {
    search: Mutex<Option<Box<Search>>>,
}

#[pymethods]
impl VariantIterator {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self {
            search: Mutex::default(),
        }
    }

    /// Prepares the search. It returns false if the region cannot be searched.
    fn _query(
        &self,
        py: Python<'_>,
        file: &Bound<'_, VariantStream>,
        index: &Bound<'_, VariantIndex>,
        tid: i32,
        start: i64,
        stop: i64,
    ) -> PyResult<bool> {
        let (handle, header, drop_samples) = file.get().open_state(py)?;
        let index = index.get();
        let query = index.index.query(tid, start, stop);
        let found = query.is_some();
        let search = query.map(|query| Search {
            handle,
            header,
            drop_samples,
            query,
            table: index.table.clone(),
            buffers: Buffers::default(),
        });
        let search = search.map(Box::new);
        let old = std::mem::replace(&mut *lock(&self.search), search);
        drop(old);
        Ok(found)
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<VariantRecord>> {
        // Another thread finds nothing, rather than the same record.
        let Some(mut search) = lock(&self.search).take() else {
            return Ok(None);
        };
        let handle = search.handle.clone_ref(py);
        let shared = search.header.get();
        let (query, table) = (&mut search.query, search.table.as_deref());
        let buffers = &mut search.buffers;
        let drop_samples = search.drop_samples;
        let outcome = handle.get().read(py, |reader| {
            next_in_region(reader, shared, query, table, drop_samples, buffers)
        });
        match outcome {
            Ok(Ok(Some(record))) => {
                let header = search.header.clone_ref(py);
                *lock(&self.search) = Some(search);
                VariantRecord::checked(header, record).map(Some)
            }
            Ok(Ok(None)) => Ok(None),
            Ok(Err(_)) if search.table.is_some() => {
                *lock(&self.search) = Some(search);
                Err(PyValueError::new_err("error in vcf_parse"))
            }
            Ok(Err(_)) => Err(PyOSError::new_err("truncated file")),
            Err(_) => Err(read_error(py, handle.get())),
        }
    }
}

fn next_in_region(
    reader: &mut HtsReader,
    header: &VariantHeader,
    query: &mut Query,
    table: Option<&Table>,
    drop_samples: bool,
    buffers: &mut Buffers,
) -> Outcome {
    let Some((conf, ids)) = table else {
        let mut found = Ok(None);
        let more = query.next(reader, |reader| {
            found = read_next(reader, header, true, drop_samples, buffers)?;
            Ok(match &found {
                Ok(Some(record)) => Some(Span {
                    tid: record.rid,
                    start: record.pos,
                    end: record.end(),
                }),
                _ => None,
            })
        })?;
        return Ok(match found {
            Ok(_) if !more => Ok(None),
            found => found,
        });
    };
    let line = &mut buffers.line;
    let more = query.next(reader, |reader| {
        loop {
            if !reader.line(line)? {
                return Ok(None);
            }
            if line.first().map(|c| i32::from(*c)) != Some(conf.comment) {
                break;
            }
        }
        let span = tbx::parse(conf, line).and_then(|interval| {
            Some(Span {
                tid: *ids.get(&line[interval.name])?,
                start: interval.start,
                end: interval.end,
            })
        });
        span.map(Some)
            .ok_or_else(|| io::ErrorKind::InvalidData.into())
    })?;
    if !more {
        return Ok(Ok(None));
    }
    let header = &mut header.lock_detached();
    let parts = parts(drop_samples);
    Ok(parse::parse(line, header, parts, &mut buffers.scratch).map(Some))
}

/// Reads the header of a file; `None` if it is not valid. `path` gives the
/// index whose contigs complete the header of a VCF file.
#[pyfunction]
#[pyo3(signature = (handle, path = None))]
fn read_variant_header(
    py: Python<'_>,
    handle: &Bound<'_, HtsHandle>,
    path: Option<PathBuf>,
) -> PyResult<Option<VariantHeader>> {
    let is_bcf = handle.get().format().kind == Kind::Bcf;
    let header = handle.get().read(py, |reader| {
        Ok(vcf_io::read_header(reader, is_bcf, path.as_deref()).ok())
    });
    let header = header.map_err(|e| os_error(&e))?;
    Ok(header.map(VariantHeader::wrap))
}

/// Writes the index of a BCF file, or of a VCF file compressed by BGZF. The
/// index is a TBI if `min_shift` is 0, which BCF files do not support.
#[pyfunction]
#[pyo3(signature = (filename, filename_index, min_shift, threads = 0))]
fn bcf_index_build(
    py: Python<'_>,
    filename: PathBuf,
    filename_index: PathBuf,
    min_shift: u32,
    threads: usize,
) -> PyResult<()> {
    py.detach(|| vcf_io::build_index(&filename, &filename_index, min_shift, threads))
        .map_err(|e| os_error(&e))
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<VariantStream>()?;
    m.add_class::<VariantIndex>()?;
    m.add_class::<VariantIterator>()?;
    m.add_function(wrap_pyfunction!(read_variant_header, m)?)?;
    m.add_function(wrap_pyfunction!(bcf_index_build, m)?)
}
