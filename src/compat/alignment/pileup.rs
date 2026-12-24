//! Pileup columns and their iterators.
//!
//! `AlignmentFile.pileup` makes an `IteratorColumnRegion(samfile, tid=, start=,
//! stop=, **kwargs)`, or an `IteratorColumnAllRefs(samfile, **kwargs)` or
//! `IteratorColumnAll(samfile, **kwargs)`, with its own keyword arguments. The
//! columns only borrow the buffer of their iterator, as in pysam: they show the
//! reads of the last column, and nothing once the iterator is gone.

use super::{
    file::{lock, AlignmentCore, AlignmentIndex, IteratorRow, Mode},
    segment::Read,
    AlignedSegment, AlignmentHeader,
};
use crate::{
    compat::{
        convert::{c_int, to_text, CInt, Truth},
        interruption, os_error,
    },
    hts::{
        bam::Record,
        baq::{self, Aligner},
        pileup::{Column, Disorder, Entry, Pileup},
        sam::{push_int, BASES, BASE_CODES},
    },
};
use pyo3::{
    exceptions::{PyKeyError, PyStopIteration, PyTypeError, PyUserWarning, PyValueError},
    intern,
    prelude::*,
    sync::PyOnceLock,
    types::{PyDict, PyInt, PyList, PyString, PyTuple},
};
use std::{
    io, mem,
    sync::{
        atomic::{AtomicI32, AtomicU32, Ordering::Relaxed},
        Arc, Mutex, TryLockError, Weak,
    },
};

const MAX_POS: i32 = i32::MAX;
const FPAIRED: u16 = 1;
const FPROPER_PAIR: u16 = 2;
const FREVERSE: u16 = 16;
/// `BAM_FUNMAP`, `BAM_FSECONDARY`, `BAM_FQCFAIL` and `BAM_FDUP`.
const SKIPPED: i32 = 0x704;
/// Limit of htslib, for a limit of 0.
const DEFAULT_DEPTH: i32 = 8000;

/// Why the next column is not there.
enum Stop {
    /// It would take time: call again with the interpreter released.
    Wait,
    /// The sequence of this reference is needed first.
    Reference(i32),
    Failed(Option<io::Error>),
}

impl From<Disorder> for Stop {
    fn from(_: Disorder) -> Self {
        Self::Failed(None)
    }
}

impl From<io::Error> for Stop {
    fn from(error: io::Error) -> Self {
        match error.kind() {
            io::ErrorKind::WouldBlock => Self::Wait,
            _ => Self::Failed(Some(error)),
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Stepper {
    NoFilter,
    All,
    Samtools,
}

/// Which reads take part, and what is done to their qualities.
struct Filter {
    stepper: Stepper,
    flag_filter: i32,
    flag_require: i32,
    min_mapping_quality: i32,
    ignore_orphans: bool,
    adjust_capq_threshold: i32,
    compute_baq: bool,
    redo_baq: bool,
    has_reference: bool,
    /// Reference of the sequence, -1 before the first one.
    tid: i32,
    sequence: Option<Arc<Vec<u8>>>,
    /// The one before, for the columns that the reads are ahead of.
    previous: Option<(i32, Arc<Vec<u8>>)>,
    sequence_length: i32,
    aligner: Aligner,
    /// The last record read has not been looked at yet.
    pending: bool,
}

impl Filter {
    fn set_sequence(&mut self, tid: i32, sequence: Option<Arc<Vec<u8>>>) {
        self.sequence_length = sequence.as_ref().map_or(0, |s| s.len() as i32);
        if let Some(sequence) = mem::replace(&mut self.sequence, sequence) {
            self.previous = Some((self.tid, sequence));
        }
        self.tid = tid;
    }

    fn forget_sequences(&mut self) {
        self.tid = -1;
        self.sequence = None;
        self.previous = None;
    }

    fn sequence_of(&mut self, tid: i32) -> Option<Arc<Vec<u8>>> {
        if tid == self.tid {
            self.previous = None;
            return self.sequence.clone();
        }
        let (previous, sequence) = self.previous.as_ref()?;
        (*previous == tid).then(|| sequence.clone())
    }

    fn next(
        &mut self,
        wait: bool,
        record: &mut Record,
        mut read: impl FnMut(&mut Record) -> io::Result<bool>,
    ) -> Result<bool, Stop> {
        loop {
            if !mem::take(&mut self.pending) && !read(record)? {
                return Ok(false);
            }
            if self.keeps(wait, record)? {
                return Ok(true);
            }
        }
    }

    fn keeps(&mut self, wait: bool, record: &mut Record) -> Result<bool, Stop> {
        if self.stepper == Stepper::NoFilter {
            return Ok(true);
        }
        let flag = i32::from(record.flag);
        if flag & self.flag_filter != 0 {
            return Ok(false);
        }
        if self.stepper == Stepper::All {
            return Ok(true);
        }
        if self.flag_require != 0 && flag & self.flag_require == 0 {
            return Ok(false);
        }
        if self.has_reference && record.tid != self.tid && record.tid >= 0 {
            self.pending = true;
            return Err(Stop::Reference(record.tid));
        }
        if let Some(sequence) = &self.sequence {
            if self.compute_baq {
                if !wait {
                    self.pending = true;
                    return Err(Stop::Wait);
                }
                baq::realign(record, sequence, self.redo_baq, &mut self.aligner);
            }
            if self.adjust_capq_threshold > 10 {
                let threshold = self.adjust_capq_threshold;
                match baq::cap_mapping_quality(record, sequence, threshold) {
                    None => return Ok(false),
                    Some(cap) => record.mapq = i32::from(record.mapq).min(cap) as u8,
                }
            }
        }
        let orphan = record.flag & (FPAIRED | FPROPER_PAIR) == FPAIRED;
        Ok(i32::from(record.mapq) >= self.min_mapping_quality && !(self.ignore_orphans && orphan))
    }
}

/// The references that are still to come.
struct References {
    index: AlignmentIndex,
    next: i32,
    count: i32,
}

struct Engine {
    pileup: Pileup<Read>,
    max_depth: i32,
    ignore_overlaps: bool,
    filter: Filter,
    /// None for the abstract class.
    rows: Option<IteratorRow>,
    references: Option<References>,
    /// Columns before this one are not wanted.
    start: i32,
}

/// A column, with the sequence of its reference.
type Step = Result<Option<(Column, Option<Arc<Vec<u8>>>)>, Stop>;

impl Engine {
    /// Next column if that takes no time.
    fn step_at_once(&mut self) -> Step {
        let step = self.step(false);
        if matches!(step, Err(Stop::Wait)) {
            // The interpreter will be released: no Python object may be dropped then.
            self.pileup.slots_mut().for_each(Read::forget_objects);
        }
        step
    }

    fn step(&mut self, wait: bool) -> Step {
        let Some(rows) = &self.rows else {
            return Ok(None);
        };
        loop {
            let filter = &mut self.filter;
            let column = self
                .pileup
                .advance(|record| filter.next(wait, record, |record| rows.read(wait, record)));
            match column {
                Ok(Some(column)) if column.pos < self.start => {}
                Ok(Some(column)) => {
                    return Ok(Some((column, self.filter.sequence_of(column.tid))));
                }
                Ok(None) => {
                    let Some(references) = &mut self.references else {
                        return Ok(None);
                    };
                    if references.next >= references.count {
                        return Ok(None);
                    }
                    let region = references.index.region(references.next, 0, MAX_POS.into());
                    rows.restart(region);
                    references.next += 1;
                    self.filter.forget_sequences();
                    self.pileup = Pileup::new(self.max_depth, self.ignore_overlaps);
                }
                Err(stop) => {
                    if matches!(stop, Stop::Failed(_)) {
                        self.pileup.fail();
                    }
                    return Err(stop);
                }
            }
        }
    }
}

/// An option of `AlignmentFile.pileup`.
fn option<'py, T>(
    options: Option<&Bound<'py, PyDict>>,
    name: &str,
    default: T,
    convert: impl FnOnce(&Bound<'py, PyAny>) -> PyResult<T>,
) -> PyResult<T> {
    match options.map(|options| options.get_item(name)).transpose()? {
        Some(Some(value)) => convert(&value),
        _ => Ok(default),
    }
}

fn is_fasta_file(file: &Bound<'_, PyAny>) -> PyResult<bool> {
    let module = file.py().import("rubam.compat.pysam.libcfaidx")?;
    file.is_instance(&module.getattr("FastaFile")?)
}

/// abstract base class for iterators over columns.
///
/// IteratorColumn objects wrap the pileup functionality of samtools.
///
/// For reasons of efficiency, the iterator points to the current
/// pileup buffer. The pileup buffer is updated at every iteration.
/// This might cause some unexpected behaviour. For example,
/// consider the conversion to a list::
///
///    f = AlignmentFile("file.bam", "rb")
///    result = list(f.pileup())
///
/// Here, ``result`` will contain ``n`` objects of type
/// :class:`~pysam.PileupColumn` for ``n`` columns, but each object in
/// ``result`` will contain the same information.
///
/// The desired behaviour can be achieved by list comprehension::
///
///    result = [x.pileups() for x in f.pileup()]
///
/// ``result`` will be a list of ``n`` lists of objects of type
/// :class:`~pysam.PileupRead`.
///
/// If the iterator is associated with a :class:`~pysam.Fastafile`
/// using the :meth:`add_reference` method, then the iterator will
/// export the current sequence via the methods :meth:`get_sequence`
/// and :meth:`seq_len`.
///
/// See :class:`~AlignmentFile.pileup` for kwargs to the iterator.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", subclass, frozen)]
struct IteratorColumn {
    /// None for the abstract class.
    header: Option<Py<AlignmentHeader>>,
    fastafile: Mutex<Option<Py<PyAny>>>,
    min_base_quality: u32,
    engine: Arc<Mutex<Engine>>,
}

impl IteratorColumn {
    /// Reads the options, then opens the rows. `start` is the first column
    /// wanted.
    fn open(
        py: Python<'_>,
        options: Option<&Bound<'_, PyDict>>,
        rows: Option<impl FnOnce() -> PyResult<IteratorRow>>,
        start: i32,
        references: Option<References>,
    ) -> PyResult<Self> {
        let int = |name, default| option(options, name, default, |v| c_int(v, "int"));
        let truth = |name, default| option(options, name, default, |v| v.is_truthy());

        let fastafile = option(options, "fastafile", None, |file| Ok(Some(file.clone())))?;
        let fastafile = fastafile.filter(|file| !file.is_none());
        if let Some(file) = fastafile.as_ref() {
            if !is_fasta_file(file)? {
                return Err(PyTypeError::new_err(format!(
                    "Cannot convert {} to pysam.libcfaidx.FastaFile",
                    file.get_type().name()?
                )));
            }
        }
        let samtools = Some("samtools".to_owned());
        let stepper = option(options, "stepper", samtools, |name| {
            let name = (!name.is_none()).then(|| name.str());
            Ok(name.transpose()?.map(|name| name.to_string()))
        })?;
        let max_depth = int("max_depth", DEFAULT_DEPTH)?;
        let max_depth = if max_depth == 0 {
            DEFAULT_DEPTH
        } else {
            max_depth
        };
        let ignore_overlaps = truth("ignore_overlaps", true)?;
        let min_base_quality = option(options, "min_base_quality", 13, |v| c_int(v, "uint32_t"))?;
        let mut filter = Filter {
            stepper: Stepper::Samtools,
            min_mapping_quality: int("min_mapping_quality", 0)?,
            flag_require: int("flag_require", 0)?,
            flag_filter: int("flag_filter", SKIPPED)?,
            adjust_capq_threshold: int("adjust_capq_threshold", 0)?,
            compute_baq: truth("compute_baq", true)?,
            redo_baq: truth("redo_baq", false)?,
            ignore_orphans: truth("ignore_orphans", true)?,
            has_reference: fastafile.is_some(),
            tid: -1,
            sequence: None,
            previous: None,
            sequence_length: 0,
            aligner: Aligner::default(),
            pending: false,
        };

        let rows = rows.map(|open| open()).transpose()?;
        filter.stepper = match stepper.as_deref() {
            None | Some("all") => Stepper::All,
            Some("nofilter") => Stepper::NoFilter,
            Some("samtools") => Stepper::Samtools,
            Some(_) if rows.is_none() => Stepper::Samtools,
            Some(name) => {
                return Err(PyValueError::new_err(format!(
                    "unknown stepper option `{name}` in IteratorColumn"
                )))
            }
        };
        Ok(Self {
            header: rows.as_ref().map(|rows| rows.header(py)),
            fastafile: Mutex::new(fastafile.map(Bound::unbind)),
            min_base_quality,
            engine: Arc::new(Mutex::new(Engine {
                pileup: Pileup::new(max_depth, ignore_overlaps),
                max_depth,
                ignore_overlaps,
                filter,
                rows,
                references,
                start,
            })),
        })
    }

    /// Fetches the sequence of a reference for the engine.
    fn load_reference(&self, py: Python<'_>, tid: i32) -> PyResult<()> {
        let file = lock(&self.fastafile)
            .as_ref()
            .map(|file| file.clone_ref(py));
        let (Some(file), Some(header)) = (file, &self.header) else {
            return Ok(());
        };
        let name = header.get().name(py, tid)?;
        let sequence = file.call_method1(py, intern!(py, "fetch"), (&name,));
        let sequence = match sequence {
            Ok(sequence) => {
                let sequence = sequence.extract::<String>(py)?.into_bytes();
                Some(Arc::new(sequence))
            }
            Err(e) if e.is_instance_of::<PyKeyError>(py) => None,
            Err(e) => return Err(e),
        };
        let found = sequence.is_some();
        py.detach(|| {
            let mut engine = lock(&self.engine);
            engine.filter.set_sequence(tid, sequence);
            if !found {
                engine.pileup.finish();
            }
        });
        if found {
            return Ok(());
        }
        Err(PyValueError::new_err(format!(
            "reference sequence for 'b'{name}'' (tid={tid}) not found"
        )))
    }

    fn next(&self, py: Python<'_>) -> PyResult<Option<PileupColumn>> {
        loop {
            let step = match self.engine.try_lock() {
                Ok(mut engine) => engine.step_at_once(),
                Err(TryLockError::Poisoned(engine)) => engine.into_inner().step_at_once(),
                Err(TryLockError::WouldBlock) => {
                    py.detach(|| drop(lock(&self.engine)));
                    continue;
                }
            };
            let step = match step {
                Err(Stop::Wait) => py.detach(|| lock(&self.engine).step(true)),
                step => step,
            };
            let (column, reference) = match step {
                Ok(Some(found)) => found,
                Ok(None) => return Ok(None),
                Err(Stop::Wait) => continue,
                Err(Stop::Reference(tid)) => {
                    self.load_reference(py, tid)?;
                    continue;
                }
                Err(Stop::Failed(error)) => return Err(failure(py, error)),
            };
            return Ok(Some(PileupColumn {
                engine: Arc::downgrade(&self.engine),
                header: self.header.as_ref().map(|header| header.clone_ref(py)),
                reference,
                tid: column.tid,
                pos: column.pos,
                depth: AtomicI32::new(column.depth as i32),
                min_base_quality: AtomicU32::new(self.min_base_quality),
            }));
        }
    }
}

fn failure(py: Python<'_>, error: Option<io::Error>) -> PyErr {
    if let Some(interruption) = interruption() {
        return interruption;
    }
    let failure = PyValueError::new_err("error during iteration");
    failure.set_cause(py, error.map(|error| os_error(&error)));
    failure
}

#[pymethods]
impl IteratorColumn {
    #[new]
    #[pyo3(signature = (samfile, **kwargs))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let rows = None::<fn() -> PyResult<IteratorRow>>;
        Self::open(samfile.py(), kwargs, rows, 0, None)
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    /// current sequence length.
    #[getter]
    fn seq_len(&self, py: Python<'_>) -> i32 {
        py.detach(|| lock(&self.engine).filter.sequence_length)
    }

    /// add reference sequences in `fastafile` to iterator.
    fn add_reference(&self, py: Python<'_>, fastafile: &Bound<'_, PyAny>) -> PyResult<()> {
        let file = (!fastafile.is_none()).then(|| fastafile.clone().unbind());
        if file.is_some() && !is_fasta_file(fastafile)? {
            return Err(PyTypeError::new_err(format!(
                "Argument 'fastafile' has incorrect type (expected pysam.libcfaidx.FastaFile, got {})",
                fastafile.get_type().name()?
            )));
        }
        let has_reference = file.is_some();
        let previous = mem::replace(&mut *lock(&self.fastafile), file);
        drop(previous);
        py.detach(|| {
            let filter = &mut lock(&self.engine).filter;
            filter.has_reference = has_reference;
            filter.forget_sequences();
        });
        Ok(())
    }

    /// return true if iterator is associated with a reference
    fn has_reference(&self, py: Python<'_>) -> Option<Py<PyAny>> {
        lock(&self.fastafile)
            .as_ref()
            .map(|file| file.clone_ref(py))
    }

    #[pyo3(name = "hasReference")]
    fn has_reference_before(&self, py: Python<'_>) -> Option<Py<PyAny>> {
        self.has_reference(py)
    }

    #[pyo3(name = "addReference")]
    fn add_reference_before(&self, py: Python<'_>, fastafile: &Bound<'_, PyAny>) -> PyResult<()> {
        self.add_reference(py, fastafile)
    }
}

/// iterates over a region only.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorColumn, subclass, frozen)]
struct IteratorColumnRegion {
    /// First column that is not wanted.
    end: Option<i32>,
}

#[pymethods]
impl IteratorColumnRegion {
    #[new]
    #[pyo3(signature = (samfile, *, tid=CInt(0), start=CInt(0), stop=CInt(MAX_POS), truncate=CInt(0), multiple_iterators=CInt(1), **kwargs))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        tid: CInt<i32>,
        start: CInt<i32>,
        stop: CInt<i32>,
        truncate: CInt<i32>,
        multiple_iterators: CInt<i32>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let py = samfile.py();
        let (tid, start, stop) = (tid.0, start.0, stop.0);
        let truncate = truncate.0 != 0;
        let mut multiple_iterators = multiple_iterators.0 != 0;
        let rows = || {
            if multiple_iterators && samfile.getattr("is_cram")?.is_truthy()? {
                let category = py.get_type::<PyUserWarning>();
                let message = c"multiple_iterators not implemented for CRAM";
                let helpers = py.import("rubam.compat.pysam.libcutils")?;
                let level = helpers.call_method0("outside")?.extract()?;
                PyErr::warn(py, &category, message, level)?;
                multiple_iterators = false;
            }
            let index = samfile.get().open_index()?;
            IteratorRow::with(samfile, multiple_iterators, || {
                Ok(Mode::Region(index.region(tid, start.into(), stop.into())))
            })
        };
        let first = if truncate { start } else { 0 };
        let base = IteratorColumn::open(py, kwargs, Some(rows), first, None)?;
        let end = truncate.then_some(stop);
        Ok(PyClassInitializer::from(base).add_subclass(Self { end }))
    }

    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<PileupColumn>> {
        let column = slf.as_super().get().next(slf.py())?;
        let end = slf.get().end;
        Ok(column.filter(|column| end.is_none_or(|end| column.pos < end)))
    }
}

/// iterates over all columns by chaining iterators over each reference
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorColumn, subclass, frozen)]
struct IteratorColumnAllRefs;

#[pymethods]
impl IteratorColumnAllRefs {
    #[new]
    #[pyo3(signature = (samfile, **kwargs))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let count = samfile.getattr("nreferences")?.extract()?;
        if count == 0 {
            return Err(PyStopIteration::new_err(()));
        }
        let index = samfile.get().open_index()?;
        let references = References {
            index: index.clone(),
            next: 1,
            count,
        };
        let rows = || {
            IteratorRow::with(samfile, true, || {
                Ok(Mode::Region(index.region(0, 0, MAX_POS.into())))
            })
        };
        let base = IteratorColumn::open(samfile.py(), kwargs, Some(rows), 0, Some(references))?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }

    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<PileupColumn>> {
        slf.as_super().get().next(slf.py())
    }
}

/// iterates over all columns, without using an index
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", extends = IteratorColumn, subclass, frozen)]
struct IteratorColumnAll;

#[pymethods]
impl IteratorColumnAll {
    #[new]
    #[pyo3(signature = (samfile, **kwargs))]
    fn new(
        samfile: &Bound<'_, AlignmentCore>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let rows = || IteratorRow::with(samfile, false, || Ok(Mode::All));
        let base = IteratorColumn::open(samfile.py(), kwargs, Some(rows), 0, None)?;
        Ok(PyClassInitializer::from(base).add_subclass(Self))
    }

    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<PileupColumn>> {
        slf.as_super().get().next(slf.py())
    }
}

/// A pileup of reads at a particular reference sequence position
/// (:term:`column`). A pileup column contains all the reads that map
/// to a certain target base.
///
/// This class is a proxy for results returned by the samtools pileup
/// engine.  If the underlying engine iterator advances, the results
/// of this column will change.
#[pyclass(module = "rubam.compat.pysam.libcalignedsegment", frozen)]
pub(super) struct PileupColumn {
    engine: Weak<Mutex<Engine>>,
    header: Option<Py<AlignmentHeader>>,
    reference: Option<Arc<Vec<u8>>>,
    tid: i32,
    pos: i32,
    depth: AtomicI32,
    min_base_quality: AtomicU32,
}

/// Quality of the base, 0 past the end of the read.
fn quality(entry: &Entry, record: &Record) -> u8 {
    let quality = record.qual().get(entry.qpos as usize);
    quality.copied().unwrap_or(0)
}

/// 4-bit code of the base `i`, which a wrong CIGAR can put after the sequence.
fn base_code(record: &Record, i: usize) -> usize {
    let pair = record.seq_onwards().get(i / 2).copied().unwrap_or(0);
    usize::from(if i.is_multiple_of(2) {
        pair >> 4
    } else {
        pair & 0xf
    })
}

impl PileupColumn {
    /// Runs `f` on the buffer, without a wait that keeps the interpreter.
    fn read<T: Send>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&Pileup<Read>) -> T + Send,
    ) -> PyResult<T> {
        let Some(engine) = self.engine.upgrade() else {
            return Err(PyValueError::new_err(
                "PileupColumn accessed after iterator finished",
            ));
        };
        if let Ok(engine) = engine.try_lock() {
            return Ok(f(&engine.pileup));
        }
        Ok(py.detach(|| f(&lock(&engine).pileup)))
    }

    /// Values of the reads whose base has the wanted quality.
    fn values<T: Send>(
        &self,
        py: Python<'_>,
        value: impl Fn(&Entry, &Arc<Read>) -> T + Send + Sync,
    ) -> PyResult<Vec<T>> {
        let depth = self.nsegments().max(0) as usize;
        let lowest = self.min_base_quality.load(Relaxed);
        self.read(py, |pileup| {
            let entries = pileup.entries(depth);
            let mut out = Vec::with_capacity(entries.len());
            out.extend(
                entries
                    .filter(|(entry, record)| u32::from(quality(entry, record)) >= lowest)
                    .map(|(entry, record)| value(entry, record)),
            );
            out
        })
    }

    /// Adds what `samtools mpileup` prints for a read.
    fn push_sequence(&self, entry: &Entry, record: &Record, style: Style, out: &mut Vec<u8>) {
        let reverse = record.flag & FREVERSE != 0;
        let marked = |base: u8| match (base, reverse) {
            (b'=', true) => b',',
            (b'=', false) => b'.',
            (base, true) => base.to_ascii_lowercase(),
            (base, false) => base.to_ascii_uppercase(),
        };
        let reference = |i: i64| -> Option<u8> {
            let sequence = self.reference.as_ref()?;
            let base = usize::try_from(i).ok().and_then(|i| sequence.get(i));
            Some(base.copied().unwrap_or(0))
        };
        let qpos = entry.qpos as usize;
        let pos = i64::from(self.pos);
        if style.ends && entry.is_head {
            out.extend([b'^', record.mapq.min(93) + 33]);
        }
        if !entry.is_del {
            let mut base = b'N';
            if qpos < record.l_seq as usize {
                base = BASES[base_code(record, qpos)];
            }
            if let Some(expected) = reference(pos).filter(|_| style.matches) {
                if BASE_CODES[usize::from(base)] == BASE_CODES[usize::from(expected)] {
                    base = b'=';
                }
            }
            out.push(marked(base));
        } else if style.indels {
            out.push(match (entry.is_refskip, reverse) {
                (true, true) => b'<',
                (true, false) => b'>',
                (false, _) => b'*',
            });
        }
        if style.indels && entry.indel != 0 {
            out.push(if entry.indel > 0 { b'+' } else { b'-' });
            let length = entry.indel.unsigned_abs() as usize;
            push_int(out, length as i64);
            for i in 1..=length {
                out.push(marked(if entry.indel > 0 {
                    BASES[base_code(record, qpos + i)]
                } else {
                    reference(pos + i as i64).unwrap_or(b'N')
                }));
            }
        }
        if style.ends && entry.is_tail {
            out.push(b'$');
        }
        out.push(b':');
    }
}

/// What to add to the bases.
#[derive(Clone, Copy)]
struct Style {
    matches: bool,
    ends: bool,
    indels: bool,
}

#[pymethods]
impl PileupColumn {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        Err(PyTypeError::new_err(
            "this class cannot be instantiated from Python",
        ))
    }

    fn __str__(slf: &Bound<'_, Self>) -> PyResult<String> {
        let column = slf.get();
        let mut out = format!("{}\t{}\t{}\n", column.tid, column.pos, column.nsegments());
        for (i, read) in column.pileups(slf.py())?.iter().enumerate() {
            if i > 0 {
                out.push('\n');
            }
            out.push_str(&read.str()?.to_cow()?);
        }
        Ok(out)
    }

    /// return number of reads aligned to this column.
    ///
    /// see :meth:`get_num_aligned`
    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        self.get_num_aligned(py)
    }

    /// set the minimum base quality for this pileup column.
    fn set_min_base_quality(&self, min_base_quality: &Bound<'_, PyAny>) -> PyResult<()> {
        let lowest = c_int(min_base_quality, "uint32_t")?;
        self.min_base_quality.store(lowest, Relaxed);
        Ok(())
    }

    /// the reference sequence number as defined in the header
    #[getter]
    fn reference_id(&self) -> i32 {
        self.tid
    }

    /// :term:`reference` name (None if no AlignmentFile is associated)
    #[getter]
    fn reference_name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let header = self.header.as_ref();
        header
            .map(|header| header.get().name(py, self.tid))
            .transpose()
    }

    /// number of reads mapping to this column.
    ///
    /// Note that this number ignores the base quality filter.
    #[getter]
    fn nsegments(&self) -> i32 {
        self.depth.load(Relaxed)
    }

    #[setter]
    fn set_nsegments(&self, n: &Bound<'_, PyAny>) -> PyResult<()> {
        self.depth.store(c_int(n, "int")?, Relaxed);
        Ok(())
    }

    /// the position in the reference sequence (0-based).
    #[getter]
    fn reference_pos(&self) -> i32 {
        self.pos
    }

    /// list of reads (:class:`pysam.PileupRead`) aligned to this column
    #[getter]
    fn pileups<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let reads = self.values(py, |entry, record| (*entry, record.clone()))?;
        let none = py.None();
        let truth = [PyInt::new(py, 0).unbind(), PyInt::new(py, 1).unbind()];
        let truth = |value: bool| truth[usize::from(value)].clone_ref(py);
        let reads = reads.into_iter().map(|(entry, record)| {
            let read = PileupRead {
                query_position: match entry.is_del {
                    true => none.clone_ref(py),
                    false => entry.qpos.into_pyobject(py)?.into_any().unbind(),
                },
                is_del: truth(entry.is_del),
                is_refskip: truth(entry.is_refskip),
                entry,
                record,
                header: self.header.as_ref().map(|header| header.clone_ref(py)),
                alignment: PyOnceLock::new(),
            };
            Py::new(py, read)
        });
        PyList::new(py, reads.collect::<PyResult<Vec<_>>>()?)
    }

    /// deprecated, use :attr:`reference_pos` instead.
    #[getter(pos)]
    fn old_pos(&self) -> i32 {
        self.pos
    }

    #[setter(pos)]
    fn set_old_pos(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        slf.setattr("reference_pos", value)
    }

    /// deprecated, use :attr:`reference_id` instead.
    #[getter(tid)]
    fn old_tid(&self) -> i32 {
        self.tid
    }

    #[setter(tid)]
    fn set_old_tid(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        slf.setattr("reference_id", value)
    }

    /// deprecated, use :attr:`nsegments` instead.
    #[getter(n)]
    fn old_n(&self) -> i32 {
        self.nsegments()
    }

    #[setter(n)]
    fn set_old_n(&self, n: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_nsegments(n)
    }

    /// return number of aligned bases at pileup column position.
    ///
    /// This method applies a base quality filter and the number is
    /// equal to the size of :meth:`get_query_sequences`,
    /// :meth:`get_mapping_qualities`, etc.
    fn get_num_aligned(&self, py: Python<'_>) -> PyResult<usize> {
        Ok(self.values(py, |_, _| ())?.len())
    }

    /// query bases/sequences at pileup column position.
    ///
    /// Optionally, the bases/sequences can be annotated according to the samtools
    /// mpileup format. This is the format description from the samtools mpileup tool::
    ///
    ///    Information on match, mismatch, indel, strand, mapping
    ///    quality and start and end of a read are all encoded at the
    ///    read base column. At this column, a dot stands for a match
    ///    to the reference base on the forward strand, a comma for a
    ///    match on the reverse strand, a '>' or '<' for a reference
    ///    skip, `ACGTN' for a mismatch on the forward strand and
    ///    `acgtn' for a mismatch on the reverse strand. A pattern
    ///    `\+[0-9]+[ACGTNacgtn]+' indicates there is an insertion
    ///    between this reference position and the next reference
    ///    position. The length of the insertion is given by the
    ///    integer in the pattern, followed by the inserted
    ///    sequence. Similarly, a pattern `-[0-9]+[ACGTNacgtn]+'
    ///    represents a deletion from the reference. The deleted bases
    ///    will be presented as `*' in the following lines. Also at
    ///    the read base column, a symbol `^' marks the start of a
    ///    read. The ASCII of the character following `^' minus 33
    ///    gives the mapping quality. A symbol `$' marks the end of a
    ///    read segment
    ///
    /// To reproduce samtools mpileup format, set all of mark_matches,
    /// mark_ends and add_indels to True.
    ///
    /// Parameters
    /// ----------
    ///
    /// mark_matches: bool
    ///
    ///   If True, output bases matching the reference as "." or ","
    ///   for forward and reverse strand, respectively. This mark
    ///   requires the reference sequence. If no reference is
    ///   present, this option is ignored.
    ///
    /// mark_ends : bool
    ///
    ///   If True, add markers "^" and "$" for read start and end, respectively.
    ///
    /// add_indels : bool
    ///
    ///   If True, add bases for bases inserted into or skipped from the
    ///   reference. The latter requires a reference sequence file to have
    ///   been given, e.g. via `pileup(fastafile = ...)`. If no reference
    ///   sequence is available, skipped bases are represented as 'N's.
    ///
    /// Returns
    /// -------
    ///
    /// a list of bases/sequences per read at pileup column position. : list
    #[pyo3(signature = (mark_matches=Truth(false), mark_ends=Truth(false), add_indels=Truth(false)), text_signature = "($self, mark_matches=False, mark_ends=False, add_indels=False)")]
    fn get_query_sequences<'py>(
        &self,
        py: Python<'py>,
        mark_matches: Truth,
        mark_ends: Truth,
        add_indels: Truth,
    ) -> PyResult<Bound<'py, PyAny>> {
        let style = Style {
            matches: mark_matches.0,
            ends: mark_ends.0,
            indels: add_indels.0,
        };
        let depth = self.nsegments().max(0) as usize;
        let lowest = self.min_base_quality.load(Relaxed);
        let mut text = self.read(py, |pileup| {
            let entries = pileup.entries(depth);
            let mut out = Vec::with_capacity(entries.len() * 2);
            for (entry, record) in entries {
                if u32::from(quality(entry, record)) >= lowest {
                    self.push_sequence(entry, record, style, &mut out);
                }
            }
            out
        })?;
        // Each read ends with a colon.
        let no_read = text.pop().is_none();
        let text = to_text(py, &text)?.into_any();
        if no_read {
            return Ok(text);
        }
        text.call_method1(intern!(py, "split"), (intern!(py, ":"),))
    }

    /// query base quality scores at pileup column position.
    ///
    /// Returns
    /// -------
    ///
    /// a list of quality scores : list
    fn get_query_qualities<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        PyList::new(py, self.values(py, |entry, record| quality(entry, record))?)
    }

    /// query mapping quality scores at pileup column position.
    ///
    /// Returns
    /// -------
    ///
    /// a list of quality scores : list
    fn get_mapping_qualities<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        PyList::new(py, self.values(py, |_, record| record.mapq)?)
    }

    /// positions in read at pileup column position.
    ///
    /// Returns
    /// -------
    ///
    /// a list of read positions : list
    fn get_query_positions<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        PyList::new(py, self.values(py, |entry, _| entry.qpos)?)
    }

    /// query/read names aligned at pileup column position.
    ///
    /// Returns
    /// -------
    ///
    /// a list of query names at pileup column position. : list
    fn get_query_names<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let records = self.values(py, |_, record| record.clone())?;
        let names = records.iter().map(|record| to_text(py, record.qname()));
        PyList::new(py, names.collect::<PyResult<Vec<_>>>()?)
    }
}

/// Representation of a read aligned to a particular position in the
/// reference sequence.
#[pyclass(module = "rubam.compat.pysam.libcalignedsegment", frozen)]
pub(super) struct PileupRead {
    // The values that most loops read are kept as objects: Python then takes
    // them without a call.
    /// position of the read base at the pileup site, 0-based.
    /// None if :attr:`is_del` or :attr:`is_refskip` is set.
    #[pyo3(get)]
    query_position: Py<PyAny>,
    /// 1 iff the base on the padded read is a deletion
    #[pyo3(get)]
    is_del: Py<PyInt>,
    /// 1 iff the base on the padded read is part of CIGAR N op.
    #[pyo3(get)]
    is_refskip: Py<PyInt>,
    entry: Entry,
    record: Arc<Read>,
    header: Option<Py<AlignmentHeader>>,
    alignment: PyOnceLock<Py<AlignedSegment>>,
}

#[pymethods]
impl PileupRead {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        Err(PyTypeError::new_err(
            "this class cannot be instantiated from Python",
        ))
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let alignment = self.alignment(py)?.bind(py).str()?;
        Ok(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            alignment.to_cow()?,
            self.query_position,
            self.indel(),
            self.level(),
            self.is_del,
            self.is_head(),
            self.is_tail(),
            self.is_refskip
        ))
    }

    /// a :class:`pysam.AlignedSegment` object of the aligned read
    #[getter]
    fn alignment(&self, py: Python<'_>) -> PyResult<&Py<AlignedSegment>> {
        self.alignment.get_or_try_init(py, || {
            let header = self.header.as_ref().map(|header| header.clone_ref(py));
            Py::new(py, AlignedSegment::shared(self.record.clone(), header))
        })
    }

    /// position of the read base at the pileup site, 0-based.
    ///
    /// If the current position is a deletion, returns the next
    /// aligned base.
    #[getter]
    fn query_position_or_next(&self) -> i32 {
        self.entry.qpos
    }

    /// indel length for the position following the current pileup site.
    ///
    /// This quantity peeks ahead to the next cigar operation in this
    /// alignment. If the next operation is an insertion, indel will
    /// be positive. If the next operation is a deletion, it will be
    /// negation. 0 if the next operation is not an indel.
    #[getter]
    fn indel(&self) -> i32 {
        self.entry.indel
    }

    /// the level of the read in the "viewer" mode. Note that this value
    /// is currently not computed.
    #[getter]
    fn level(&self) -> i32 {
        0
    }

    /// 1 iff the base on the padded read is the left-most base.
    #[getter]
    fn is_head(&self) -> u8 {
        self.entry.is_head.into()
    }

    /// 1 iff the base on the padded read is the right-most base.
    #[getter]
    fn is_tail(&self) -> u8 {
        self.entry.is_tail.into()
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PileupColumn>()?;
    m.add_class::<PileupRead>()?;
    m.add_class::<IteratorColumn>()?;
    m.add_class::<IteratorColumnRegion>()?;
    m.add_class::<IteratorColumnAllRefs>()?;
    m.add_class::<IteratorColumnAll>()
}
