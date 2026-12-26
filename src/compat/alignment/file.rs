//! Alignment files, and the iterators over their records.

use super::{AlignedSegment, AlignmentHeader};
use crate::{
    compat::{convert::CInt, handle::closed, interruption, os_error, raised, HtsHandle, Stream},
    hts::{
        aln::{AlnReader, AlnWriter},
        bam::{consumes, error_code, Header, Record},
        cram::{self, Crai, Detail, Options, Range, Refusal},
        expr::Filter,
        format::{Category, Compression, Kind},
        index::{Index, Query, NOCOOR, START},
    },
};
use pyo3::{
    exceptions::{PyIndexError, PyOSError, PyTypeError, PyValueError},
    prelude::*,
    types::{PyBytes, PyDict, PyTuple},
};
use std::{
    collections::HashMap,
    io,
    path::PathBuf,
    sync::{Arc, Mutex, MutexGuard, PoisonError},
};

/// Records read between two looks at the signals of the process.
const SLICE: usize = 1 << 16;

pub(super) fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

fn closed_file() -> PyErr {
    PyValueError::new_err("I/O operation on closed file")
}

/// The `IOError` of a failed read, with what has happened as its cause.
fn read_failure(py: Python<'_>, error: &io::Error, message: Option<String>) -> PyErr {
    if let Some(interruption) = interruption() {
        return interruption;
    }
    match error.kind() {
        io::ErrorKind::InvalidInput => return PyValueError::new_err(error.to_string()),
        // Both an `OSError`, as in pysam, and a `ValueError`.
        io::ErrorKind::Unsupported => {
            let kind = py
                .import("io")
                .and_then(|io| io.getattr("UnsupportedOperation"));
            return match kind.and_then(|kind| kind.call1((error.to_string(),))) {
                Ok(failure) => PyErr::from_value(failure),
                Err(failure) => failure,
            };
        }
        _ => {}
    }
    let code = error_code(error);
    let failure = PyOSError::new_err(match message {
        _ if code == -2 => "truncated file".to_owned(),
        Some(message) => format!("{message}: {code}"),
        None => format!("error {code} while reading file"),
    });
    failure.set_cause(py, Some(os_error(error)));
    failure
}

impl HtsHandle {
    /// Runs `f` on the alignment reader. The caller has released the interpreter.
    pub(crate) fn alignments<T>(
        &self,
        f: impl FnOnce(&mut AlnReader) -> io::Result<T>,
    ) -> io::Result<T> {
        match self.lock().as_mut() {
            Some(Stream::Alignments(reader)) => f(reader),
            Some(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "file is not open for reading",
            )),
            None => Err(closed()),
        }
    }
}

/// Runs one read. The interpreter is only released when the bytes are not there
/// yet: `read` then fails with `WouldBlock`, and is called again to wait.
fn advance(
    py: Python<'_>,
    handle: &HtsHandle,
    mut read: impl FnMut(&mut AlnReader, bool) -> io::Result<bool> + Send,
) -> io::Result<bool> {
    if let Some(mut stream) = handle.try_lock() {
        if let Some(Stream::Alignments(reader)) = stream.as_mut() {
            match read(reader, false) {
                Err(e) if e.kind() == io::ErrorKind::WouldBlock => {}
                other => return other,
            }
        }
    }
    py.detach(|| handle.alignments(|reader| read(reader, true)))
}

/// The index of an alignment file, shared with its iterators.
#[derive(Clone)]
pub(crate) enum AlignmentIndex {
    Bgzf(Arc<Index>),
    Cram(Arc<Crai>),
}

impl AlignmentIndex {
    /// Mapped then unmapped records of a reference, 0 if they are not known.
    pub(crate) fn counts(&self, tid: usize) -> (u64, u64) {
        match self {
            Self::Bgzf(index) => {
                let counts = index.counts(tid).unwrap_or_default();
                (counts.mapped, counts.unmapped)
            }
            Self::Cram(_) => (0, 0),
        }
    }

    pub(crate) fn unplaced(&self) -> u64 {
        match self {
            Self::Bgzf(index) => index.unplaced,
            Self::Cram(_) => 0,
        }
    }

    pub(crate) fn region(&self, tid: i32, start: i64, end: i64) -> Region {
        match self {
            Self::Bgzf(index) => Region::Bgzf(index.query(tid, start, end)),
            Self::Cram(index) => {
                let range = match tid {
                    NOCOOR => Range::Of {
                        tid: -1,
                        start: 0,
                        end: 0,
                    },
                    START => Range::All,
                    _ => Range::Of {
                        tid,
                        start: start + 1,
                        end,
                    },
                };
                Region::Cram(index.clone(), Some(range))
            }
        }
    }
}

/// Records that overlap a region. Reading moves the file they come from.
pub(crate) enum Region {
    Bgzf(Option<Query>),
    /// The file only moves to its range at the first record.
    Cram(Arc<Crai>, Option<Range>),
}

impl Region {
    /// Next record. Without `wait`, fails with `WouldBlock` if it is not at hand.
    pub(crate) fn read(
        &mut self,
        reader: &mut AlnReader,
        wait: bool,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<bool> {
        match self {
            Self::Bgzf(None) => Ok(false),
            Self::Bgzf(Some(query)) => reader.read_query(query, wait, header, record),
            Self::Cram(index, range) => {
                if let Some(next) = *range {
                    if !wait {
                        return Err(io::ErrorKind::WouldBlock.into());
                    }
                    if let Some(reader) = reader.cram() {
                        reader.query(index, next)?;
                    }
                    *range = None;
                }
                reader.read_next(wait, header, record)
            }
        }
    }
}

pub(super) enum Mode {
    /// The abstract class of pysam.
    Nothing,
    All,
    Head(i64),
    Region(Region),
    /// One region per reference. Damage in one does not hide the next ones if
    /// the caller has accepted a truncated file.
    References {
        index: AlignmentIndex,
        next: i32,
        region: Option<Region>,
        lenient: bool,
    },
    Offsets {
        offsets: Vec<u64>,
        next: usize,
    },
}

/// What an iterator reads, without its Python side.
pub(crate) struct Rows {
    header: Arc<Header>,
    mode: Mode,
}

impl Rows {
    /// Next record. Without `wait`, fails with `WouldBlock` if it is not at hand.
    pub(crate) fn read(
        &mut self,
        reader: &mut AlnReader,
        wait: bool,
        record: &mut Record,
    ) -> io::Result<bool> {
        let header = &self.header;
        match &mut self.mode {
            Mode::Nothing => Ok(false),
            Mode::All => reader.read_next(wait, header, record),
            Mode::Head(left) => {
                let found = *left > 0 && reader.read_next(wait, header, record)?;
                *left -= i64::from(found);
                Ok(found)
            }
            Mode::Region(region) => region.read(reader, wait, header, record),
            Mode::References {
                index,
                next,
                region,
                lenient,
            } => loop {
                if let Some(current) = region {
                    match current.read(reader, wait, header, record) {
                        Ok(true) => return Ok(true),
                        Ok(false) => {}
                        Err(e) if e.kind() == io::ErrorKind::WouldBlock || !*lenient => {
                            return Err(e)
                        }
                        Err(_) => {}
                    }
                    *region = None;
                }
                if *next as usize >= header.names.len() {
                    return Ok(false);
                }
                *region = Some(index.region(*next, 0, i64::from(i32::MAX)));
                *next += 1;
            },
            Mode::Offsets { offsets, next } => {
                let Some(&offset) = offsets.get(*next) else {
                    return Ok(false);
                };
                if !wait {
                    return Err(io::ErrorKind::WouldBlock.into());
                }
                *next += 1;
                reader.seek(offset)?;
                reader.read(header, record)
            }
        }
    }
}

#[derive(Default)]
struct State {
    handle: Option<Py<HtsHandle>>,
    header: Option<Py<AlignmentHeader>>,
    index: Option<AlignmentIndex>,
}

/// The part of `AlignmentFile` that is called for every record.
#[pyclass(module = "rubam._rubam", subclass, frozen)]
pub(crate) struct AlignmentCore {
    state: Mutex<State>,
}

impl AlignmentCore {
    fn open_parts(&self, py: Python<'_>) -> PyResult<(Py<HtsHandle>, Py<AlignmentHeader>)> {
        let state = lock(&self.state);
        match (&state.handle, &state.header) {
            (Some(handle), Some(header)) => Ok((handle.clone_ref(py), header.clone_ref(py))),
            _ => Err(closed_file()),
        }
    }

    pub(crate) fn index(&self) -> Option<AlignmentIndex> {
        lock(&self.state).index.clone()
    }

    pub(super) fn open_index(&self) -> PyResult<AlignmentIndex> {
        self.index()
            .ok_or_else(|| PyValueError::new_err("no index available for iteration"))
    }
}

#[pymethods]
impl AlignmentCore {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self {
            state: Mutex::default(),
        }
    }

    #[getter]
    fn htsfile(&self, py: Python<'_>) -> Option<Py<HtsHandle>> {
        lock(&self.state).handle.as_ref().map(|h| h.clone_ref(py))
    }

    /// Without a file, there is no header and no index either.
    #[setter]
    fn set_htsfile(&self, handle: Option<Py<HtsHandle>>) {
        let previous = std::mem::take(&mut *lock(&self.state));
        lock(&self.state).handle = handle;
        drop(previous);
    }

    #[getter]
    fn header(&self, py: Python<'_>) -> Option<Py<AlignmentHeader>> {
        lock(&self.state).header.as_ref().map(|h| h.clone_ref(py))
    }

    fn _set_header(&self, header: Py<AlignmentHeader>) {
        lock(&self.state).header = Some(header);
    }

    /// Reads the header of the file that was just opened.
    fn _read_header(&self, py: Python<'_>) -> PyResult<()> {
        let handle = self.htsfile(py).ok_or_else(closed_file)?;
        let header = handle
            .get()
            .start_alignments(py, true)
            .map_err(|e| os_error(&e))?;
        let header = Py::new(py, AlignmentHeader::new(Arc::new(header)))?;
        self._set_header(header);
        Ok(())
    }

    /// Gives a header to a file that starts with its records.
    fn _skip_header(&self, py: Python<'_>, header: Py<AlignmentHeader>) -> PyResult<()> {
        let handle = self.htsfile(py).ok_or_else(closed_file)?;
        handle
            .get()
            .start_alignments(py, false)
            .map_err(|e| os_error(&e))?;
        self._set_header(header);
        Ok(())
    }

    /// Starts a file open for writing. `text` writes the header.
    fn _write_header(&self, py: Python<'_>, text: bool) -> PyResult<()> {
        let (handle, header) = self.open_parts(py)?;
        let (handle, header) = (handle.get(), &header.get().core);
        py.detach(|| handle.start_writing(text.then_some(&**header)))
            .map_err(|e| os_error(&e))
    }

    fn _load_index(&self, py: Python<'_>, path: PathBuf) -> PyResult<()> {
        let (handle, header) = self.open_parts(py)?;
        let (cram, references) = (
            handle.get().format().kind == Kind::Cram,
            header.get().core.names.len(),
        );
        let index = py.detach(|| -> io::Result<_> {
            Ok(if cram {
                AlignmentIndex::Cram(Arc::new(Crai::open(&path, references)?))
            } else {
                AlignmentIndex::Bgzf(Arc::new(Index::load(&path)?))
            })
        });
        lock(&self.state).index = Some(index.map_err(|e| os_error(&e))?);
        Ok(())
    }

    /// return true if htsfile has an existing (and opened) index.
    fn has_index(&self) -> bool {
        lock(&self.state).index.is_some()
    }

    /// Mapped and unmapped records of every reference, and those without one.
    fn _index_counts(&self, references: usize) -> PyResult<(Vec<(u64, u64)>, u64)> {
        let index = self.open_index()?;
        let counts = (0..references).map(|tid| index.counts(tid)).collect();
        Ok((counts, index.unplaced()))
    }

    /// write a single :class:`pysam.AlignedSegment` to disk.
    ///
    /// Raises:
    ///     ValueError
    ///         if the writing failed
    ///
    /// Returns:
    ///     int :
    ///         the number of bytes written. If the file is closed,
    ///         this will be 0.
    fn write(&self, py: Python<'_>, read: Option<PyRef<'_, AlignedSegment>>) -> PyResult<usize> {
        let Ok((handle, header)) = self.open_parts(py) else {
            return Ok(0);
        };
        let read = read.ok_or_else(|| PyTypeError::new_err("a read is expected, not None"))?;
        let (handle, header, record) = (handle.get(), &header.get().core, &read.record);
        let count = header.names.len();
        if i64::from(record.tid) >= count as i64 {
            return Err(PyValueError::new_err(format!(
                "AlignedSegment refers to reference number {} that is larger than the number of references ({count}) in the header",
                record.tid
            )));
        }
        py.detach(|| match handle.lock().as_mut() {
            Some(Stream::AlignmentsOut(writer)) => writer.write(header, record),
            Some(_) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "file is not open for writing",
            )),
            None => Ok(0),
        })
        .map_err(|e| {
            let failure = PyOSError::new_err("sam_write1 failed with error code -1");
            // Before `os_error`, which would take the interruption as well.
            match interruption() {
                Some(interruption) => interruption,
                None => {
                    failure.set_cause(py, Some(os_error(&e)));
                    failure
                }
            }
        })
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<AlignedSegment>> {
        let (handle, header) = self.open_parts(py)?;
        let mut record = Record::default();
        let core = &header.get().core;
        let found = advance(py, handle.get(), |reader, wait| {
            reader.read_next(wait, core, &mut record)
        })
        .map_err(|e| read_failure(py, &e, None))?;
        Ok(found.then(|| AlignedSegment::from_record(record, Some(header.clone_ref(py)))))
    }
}

impl HtsHandle {
    /// Turns a stream that was just opened into a reader of alignments.
    fn start_alignments(&self, py: Python<'_>, with_header: bool) -> io::Result<Header> {
        let format = self.format();
        py.detach(|| {
            let mut slot = self.lock();
            let Some(Stream::Read(reader)) = slot.take_if(|s| matches!(s, Stream::Read(_))) else {
                return Err(closed());
            };
            let setup = self.setup();
            let filter = setup.options.filter.as_deref().map(Filter::new);
            let (mut reader, header) = if with_header {
                AlnReader::new(reader, format, setup)?
            } else {
                (
                    AlnReader::without_header(reader, format)?,
                    Header::default(),
                )
            };
            reader.set_filter(filter);
            *slot = Some(Stream::Alignments(Box::new(reader)));
            Ok(header)
        })
    }

    fn start_writing(&self, header: Option<&Header>) -> io::Result<()> {
        let mut slot = self.lock();
        let Some(Stream::Write(writer)) = slot.take_if(|s| matches!(s, Stream::Write(_))) else {
            return Err(closed());
        };
        let mut writer = AlnWriter::new(writer, self.format(), self.setup())?;
        self.set_format(Category::Alignments, writer.kind());
        let done = header.map_or(Ok(()), |header| writer.write_header(header));
        *slot = Some(Stream::AlignmentsOut(Box::new(writer)));
        done
    }
}

#[pymethods]
impl HtsHandle {
    /// Applies `key=value` options. If a key is unknown, gives its place in the
    /// list and changes nothing.
    fn _set_options(&self, py: Python<'_>, options: Vec<String>) -> PyResult<Option<usize>> {
        let failure = || {
            PyValueError::new_err("An error occurred while applying the requested format options")
        };
        let kind = self.format().kind;
        let cram = kind == Kind::Cram;
        let mut settings = self.setup().options;
        let mut refused = false;
        for (i, option) in options.iter().enumerate() {
            match settings.set(option) {
                Ok(()) => {}
                Err(Refusal::UnknownKey) => return Ok(Some(i)),
                Err(Refusal::BadValue) => refused |= cram,
            }
            // What these take from the names is not read: better no records than
            // records without it.
            refused |= matches!(kind, Kind::Fasta | Kind::Fastq)
                && option.to_ascii_lowercase().starts_with("fastq_")
                && !option.to_ascii_lowercase().starts_with("fastq_rnum");
        }
        if let Some(name) = settings.reference.as_ref().filter(|_| cram) {
            let checked = py.detach(|| cram::check_reference(name));
            refused |= checked.is_err();
        }
        let is_bgzf = self.format().compression == Compression::Bgzf;
        let twice = settings.threads.is_some() && self.setup().threads > 1;
        refused |= match kind {
            Kind::Cram => twice,
            // Text is not BGZF, even compressed.
            Kind::Sam => twice && !settings.lacks_threads(),
            _ => is_bgzf && (settings.lacks_threads() || twice),
        };
        let level = settings.bgzf_level().unwrap_or_else(|_| {
            refused |= self.is_write && (is_bgzf || cram);
            None
        });
        if refused {
            return Err(failure());
        }
        py.detach(|| match self.lock().as_mut() {
            Some(Stream::Alignments(reader)) => {
                reader.set_filter(settings.filter.as_deref().map(Filter::new));
                let options = settings.clone();
                reader
                    .cram()
                    .map_or(Ok(()), |cram| cram.set_options(options))
            }
            Some(Stream::Write(writer)) => {
                if let Some(level) = level {
                    writer.set_level(level);
                }
                Ok(())
            }
            _ => Ok(()),
        })
        .map_err(|_| raised(failure()))?;
        self.set_options(settings);
        Ok(None)
    }

    /// Opens the same alignments again, at `start`: `stream` has just been
    /// opened on the same file. As in pysam, of the options it only takes the
    /// reference.
    fn _again(&self, py: Python<'_>, stream: &Self, start: u64) -> PyResult<()> {
        py.detach(|| {
            let Some(Stream::Read(reader)) = stream.lock().take() else {
                return Err(closed());
            };
            // The standard input, which has already been read.
            if stream.format().kind == Kind::Empty && self.format().kind != Kind::Empty {
                return Err(io::Error::other("unable to read header information"));
            }
            let mut reader =
                self.alignments(|first| first.again(reader, stream.format(), start))?;
            if let Some(cram) = reader.cram() {
                cram.set_options(Options {
                    reference: self.setup().options.reference,
                    ..stream.setup().options
                })?;
            }
            *stream.lock() = Some(Stream::Alignments(Box::new(reader)));
            Ok(())
        })
        .map_err(|e| os_error(&e))
    }
}

/// Coverage of a region by A, C, G and T.
#[pyclass(module = "rubam._rubam")]
pub(crate) struct Coverage {
    start: i64,
    threshold: i32,
    counts: [Vec<u64>; 4],
}

impl Coverage {
    fn count(&mut self, record: &Record) -> PyResult<()> {
        let qualities = record.qual();
        // Without qualities, no base reaches a threshold.
        if qualities.is_empty() || (self.threshold != 0 && qualities[0] == 0xff) {
            return Ok(());
        }
        let stop = self.start + self.counts[0].len() as i64;
        let (mut query, mut reference) = (0usize, record.pos);
        for op in record.cigar() {
            let n = i64::from(op >> 4);
            let (in_query, in_reference) = consumes(op);
            // Padding takes bases of the read, as in `get_aligned_pairs`.
            let in_query = in_query || op & 15 == 6;
            if in_query && in_reference {
                let from = (self.start - reference).clamp(0, n);
                let to = (stop - reference).clamp(from, n);
                for i in from..to {
                    let at = query + i as usize;
                    // Padding may count for more bases than there are.
                    let quality = match qualities.get(at) {
                        Some(quality) => *quality,
                        None if self.threshold == 0 => break,
                        None => return Err(PyIndexError::new_err("array index out of range")),
                    };
                    let base = match record.base(at) {
                        1 => 0,
                        2 => 1,
                        4 => 2,
                        8 => 3,
                        _ => continue,
                    };
                    if self.threshold == 0 || i32::from(quality) >= self.threshold {
                        self.counts[base][(reference + i - self.start) as usize] += 1;
                    }
                }
            }
            query += if in_query { n as usize } else { 0 };
            reference += if in_reference { n } else { 0 };
        }
        Ok(())
    }
}

#[pymethods]
impl Coverage {
    #[new]
    fn new(start: i64, length: usize, threshold: CInt<i32>) -> Self {
        Self {
            start,
            threshold: threshold.0,
            counts: std::array::from_fn(|_| vec![0; length]),
        }
    }

    fn add(&mut self, read: PyRef<'_, AlignedSegment>) -> PyResult<()> {
        self.count(&read.record)
    }

    /// Adds every record without any of these flags.
    fn add_rows(&mut self, py: Python<'_>, rows: &IteratorRow, skipped: u16) -> PyResult<()> {
        let mut failure = None;
        rows.visit(py, false, |record, _| {
            if record.flag & skipped == 0 && failure.is_none() {
                failure = self.count(record).err();
            }
        })?;
        failure.map_or(Ok(()), Err)
    }

    /// The counts as the content of four arrays of integers of `size` bytes.
    fn arrays<'py>(&self, py: Python<'py>, size: usize) -> PyResult<Vec<Bound<'py, PyBytes>>> {
        let content = |counts: &Vec<u64>| {
            PyBytes::new_with(py, counts.len() * size, |out| {
                for (out, count) in out.chunks_exact_mut(size).zip(counts) {
                    match size {
                        4 => out.copy_from_slice(&(*count as u32).to_ne_bytes()),
                        _ => out.copy_from_slice(&count.to_ne_bytes()),
                    }
                }
                Ok(())
            })
        };
        self.counts.iter().map(content).collect()
    }
}

/// Introns of a record: the `N` operations of its CIGAR.
fn introns(record: &Record) -> impl Iterator<Item = (u32, u32)> + '_ {
    let mut position = record.pos as u32;
    record.cigar().filter_map(move |op| {
        let n = op >> 4;
        let start = position;
        match op & 0xf {
            0 | 2 | 7 | 8 => position = position.wrapping_add(n),
            3 => {
                position = position.wrapping_add(n);
                return Some((start, position));
            }
            _ => {}
        }
        None
    })
}

/// abstract base class for iterators over mapped reads.
///
/// Various iterators implement different behaviours for wrapping around
/// contig boundaries. Examples include:
///
/// :class:`pysam.IteratorRowRegion`
///     iterate within a single contig and a defined region.
///
/// :class:`pysam.IteratorRowAll`
///     iterate until EOF. This iterator will also include unmapped reads.
///
/// :class:`pysam.IteratorRowAllRefs`
///     iterate over all reads in all reference sequences.
///
/// The method :meth:`AlignmentFile.fetch` returns an IteratorRow.
///
/// .. note::
///
///     It is usually not necessary to create an object of this class
///     explicitly. It is returned as a result of call to a
///     :meth:`AlignmentFile.fetch`.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", subclass, frozen)]
pub(crate) struct IteratorRow {
    /// Keeps the file open as long as its iterator is there.
    samfile: Py<AlignmentCore>,
    handle: Py<HtsHandle>,
    header: Py<AlignmentHeader>,
    rows: Mutex<Rows>,
}

impl IteratorRow {
    pub(super) fn with(
        samfile: &Bound<'_, AlignmentCore>,
        multiple_iterators: bool,
        mode: impl FnOnce() -> PyResult<Mode>,
    ) -> PyResult<Self> {
        let py = samfile.py();
        let (mut handle, header) = samfile.get().open_parts(py)?;
        let mode = mode()?;
        if multiple_iterators {
            handle = samfile.call_method0("_reopen")?.extract()?;
        }
        let rows = Mutex::new(Rows {
            header: header.get().core.clone(),
            mode,
        });
        Ok(Self {
            samfile: samfile.clone().unbind(),
            handle,
            header,
            rows,
        })
    }

    pub(super) fn header(&self, py: Python<'_>) -> Py<AlignmentHeader> {
        self.header.clone_ref(py)
    }

    /// Next record. Without `wait`, fails with `WouldBlock` if it is not at
    /// hand; with it, the caller has released the interpreter.
    pub(super) fn read(&self, wait: bool, record: &mut Record) -> io::Result<bool> {
        let handle = self.handle.get();
        if wait {
            return handle.alignments(|reader| lock(&self.rows).read(reader, wait, record));
        }
        match handle.try_lock().as_deref_mut() {
            Some(Some(Stream::Alignments(reader))) => lock(&self.rows).read(reader, wait, record),
            _ => Err(io::ErrorKind::WouldBlock.into()),
        }
    }

    /// Goes on with another region.
    pub(super) fn restart(&self, region: Region) {
        lock(&self.rows).mode = Mode::Region(region);
    }

    pub(crate) fn failure(&self, py: Python<'_>, error: &io::Error) -> PyErr {
        // Another thread may hold the rows while it waits for the interpreter.
        let region = py.detach(|| matches!(lock(&self.rows).mode, Mode::Region(_)));
        let name = region
            .then(|| self.samfile.bind(py).getattr("filename").ok())
            .flatten()
            .map(|name| format!("error while reading file {name}"));
        read_failure(py, error, name)
    }

    /// Reads to the end, with the interpreter released. `on_record` gets the
    /// position in the file from which each record was read. If `brief`, it only
    /// uses the flags and CIGARs of the records.
    fn visit(
        &self,
        py: Python<'_>,
        brief: bool,
        mut on_record: impl FnMut(&Record, u64) + Send,
    ) -> PyResult<()> {
        let mut record = Record::default();
        loop {
            let more = py
                .detach(|| {
                    self.handle.get().alignments(|reader| {
                        let mut rows = lock(&self.rows);
                        // A head iterator can stop halfway through a CRAM slice. Its
                        // remaining records are still readable through the original file.
                        let positions_only = brief && !matches!(rows.mode, Mode::Head(_));
                        reader.set_detail(if positions_only {
                            Detail::CheckedPlaces
                        } else {
                            Detail::All
                        });
                        let more = (0..SLICE).try_fold(true, |_, _| {
                            let offset = reader.tell();
                            let more = rows.read(reader, true, &mut record)?;
                            if more {
                                on_record(&record, offset);
                            }
                            more.then_some(true).ok_or(None)
                        });
                        reader.set_detail(Detail::All);
                        more.or_else(|stop: Option<io::Error>| stop.map_or(Ok(false), Err))
                    })
                })
                .map_err(|e| self.failure(py, &e))?;
            if !more {
                return Ok(());
            }
            py.check_signals()?;
        }
    }
}

#[pymethods]
impl IteratorRow {
    #[new]
    #[pyo3(signature = (samfile, multiple_iterators = CInt(0)))]
    fn new(samfile: &Bound<'_, AlignmentCore>, multiple_iterators: CInt<i32>) -> PyResult<Self> {
        Self::with(samfile, multiple_iterators.0 != 0, || Ok(Mode::Nothing))
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<AlignedSegment>> {
        let mut record = Record::default();
        let found = advance(py, self.handle.get(), |reader, wait| {
            lock(&self.rows).read(reader, wait, &mut record)
        })
        .map_err(|e| self.failure(py, &e))?;
        Ok(found.then(|| AlignedSegment::from_record(record, Some(self.header.clone_ref(py)))))
    }

    /// Counts the records without any of these flags.
    fn _count(&self, py: Python<'_>, skipped: u16) -> PyResult<u64> {
        let mut count = 0;
        self.visit(py, true, |record, _| {
            count += u64::from(record.flag & skipped == 0)
        })?;
        Ok(count)
    }

    /// Adds the introns of the records to a counter.
    fn _introns(&self, py: Python<'_>, counter: &Bound<'_, PyDict>) -> PyResult<()> {
        let mut order = Vec::new();
        let mut counts: HashMap<(u32, u32), u64> = HashMap::new();
        self.visit(py, true, |record, _| {
            for intron in introns(record) {
                *counts.entry(intron).or_insert_with(|| {
                    order.push(intron);
                    0
                }) += 1;
            }
        })?;
        for intron in order {
            counter.set_item(intron, counts[&intron])?;
        }
        Ok(())
    }

    /// Offsets of the records, in lists by name.
    fn _names(&self, py: Python<'_>, index: &Bound<'_, PyDict>) -> PyResult<()> {
        let mut order: Vec<Vec<u8>> = Vec::new();
        let mut offsets: HashMap<Vec<u8>, Vec<u64>> = HashMap::new();
        self.visit(py, false, |record, offset| {
            if let Some(list) = offsets.get_mut(record.qname()) {
                list.push(offset);
            } else {
                order.push(record.qname().to_vec());
                offsets.insert(record.qname().to_vec(), vec![offset]);
            }
        })?;
        for name in order {
            let text = PyBytes::new(py, &name).call_method1("decode", ("utf-8",))?;
            index.set_item(text, &offsets[&name])?;
        }
        Ok(())
    }
}

/// *(AlignmentFile samfile, int tid, int beg, int stop,
/// int multiple_iterators=False)*
///
/// iterate over mapped reads in a region.
///
/// .. note::
///
///     It is usually not necessary to create an object of this class
///     explicitly. It is returned as a result of call to a
///     :meth:`AlignmentFile.fetch`.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorRow, subclass, frozen)]
pub(crate) struct IteratorRowRegion;

#[pymethods]
impl IteratorRowRegion {
    #[new]
    #[pyo3(signature = (samfile, tid, beg, stop, multiple_iterators = CInt(0)))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        tid: CInt<i32>,
        beg: CInt<i32>,
        stop: CInt<i32>,
        multiple_iterators: CInt<i32>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let index = samfile.get().open_index()?;
        let base = IteratorRow::with(samfile, multiple_iterators.0 != 0, || {
            Ok(Mode::Region(index.region(
                tid.0,
                beg.0.into(),
                stop.0.into(),
            )))
        })?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }
}

/// *(AlignmentFile samfile, n, int multiple_iterators=False)*
///
/// iterate over first n reads in `samfile`
///
/// .. note::
///     It is usually not necessary to create an object of this class
///     explicitly. It is returned as a result of call to a
///     :meth:`AlignmentFile.head`.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorRow, subclass, frozen)]
pub(crate) struct IteratorRowHead;

#[pymethods]
impl IteratorRowHead {
    #[new]
    #[pyo3(signature = (samfile, n, multiple_iterators = CInt(0)))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        n: CInt<i32>,
        multiple_iterators: CInt<i32>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let base = IteratorRow::with(samfile, multiple_iterators.0 != 0, || {
            Ok(Mode::Head(n.0.into()))
        })?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }
}

/// *(AlignmentFile samfile, int multiple_iterators=False)*
///
/// iterate over all reads in `samfile`
///
/// .. note::
///
///     It is usually not necessary to create an object of this class
///     explicitly. It is returned as a result of call to a
///     :meth:`AlignmentFile.fetch`.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorRow, subclass, frozen)]
pub(crate) struct IteratorRowAll;

#[pymethods]
impl IteratorRowAll {
    #[new]
    #[pyo3(signature = (samfile, multiple_iterators = CInt(0)))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        multiple_iterators: CInt<i32>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let base = IteratorRow::with(samfile, multiple_iterators.0 != 0, || Ok(Mode::All))?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }
}

/// iterates over all mapped reads by chaining iterators over each
/// reference
///
/// .. note::
///     It is usually not necessary to create an object of this class
///     explicitly. It is returned as a result of call to a
///     :meth:`AlignmentFile.fetch`.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorRow, subclass, frozen)]
pub(crate) struct IteratorRowAllRefs;

#[pymethods]
impl IteratorRowAllRefs {
    #[new]
    #[pyo3(signature = (samfile, multiple_iterators = CInt(0)))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        multiple_iterators: CInt<i32>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let again = multiple_iterators.0 != 0;
        let base = IteratorRow::with(samfile, again, || {
            let index = samfile
                .get()
                .index()
                .ok_or_else(|| PyValueError::new_err("no index available for fetch"))?;
            // As in pysam, a CRAM file opened again also gives its last records,
            // which have no reference, unless it has no others.
            samfile.get().open_parts(samfile.py())?;
            if again && matches!(&index, AlignmentIndex::Cram(index) if index.has_placed()) {
                return Ok(Mode::All);
            }
            Ok(Mode::References {
                index,
                next: 0,
                region: None,
                lenient: samfile.getattr("_ignore_truncation")?.is_truthy()?,
            })
        })?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }

    /// get a new iterator for the current reference. The file will not be
    /// re-opened.
    fn nextiter(slf: &Bound<'_, Self>) {
        let rows = &slf.as_super().get().rows;
        slf.py().detach(|| {
            if let Mode::References {
                index,
                next,
                region: region @ Some(_),
                ..
            } = &mut lock(rows).mode
            {
                *region = Some(index.region(*next - 1, 0, i64::from(i32::MAX)));
            }
        });
    }
}

/// *(AlignmentFile samfile)*
///
/// iterate over reads in `samfile` at a given list of file positions.
///
/// .. note::
///     It is usually not necessary to create an object of this class
///     explicitly. It is returned as a result of call to a :meth:`AlignmentFile.fetch`.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorRow, subclass, frozen)]
pub(crate) struct IteratorRowSelection;

#[pymethods]
impl IteratorRowSelection {
    #[new]
    #[pyo3(signature = (samfile, positions, multiple_iterators = CInt(1)))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        positions: Vec<u64>,
        multiple_iterators: CInt<i32>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let base = IteratorRow::with(samfile, multiple_iterators.0 != 0, || {
            Ok(Mode::Offsets {
                offsets: positions,
                next: 0,
            })
        })?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }
}

/// Introns of one segment, for the counter of `find_introns`.
#[pyfunction]
fn _segment_introns(read: PyRef<'_, AlignedSegment>) -> Vec<(u32, u32)> {
    introns(&read.record).collect()
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<AlignmentCore>()?;
    m.add_class::<Coverage>()?;
    m.add_class::<IteratorRow>()?;
    m.add_class::<IteratorRowRegion>()?;
    m.add_class::<IteratorRowHead>()?;
    m.add_class::<IteratorRowAll>()?;
    m.add_class::<IteratorRowAllRefs>()?;
    m.add_class::<IteratorRowSelection>()?;
    m.add_function(wrap_pyfunction!(_segment_introns, m)?)
}
