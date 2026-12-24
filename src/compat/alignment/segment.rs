//! `AlignedSegment`: fields, flags, sequence and qualities. The methods on the
//! CIGAR are in `cigar.rs` and the tags in `tags.rs`.

use super::AlignmentHeader;
use crate::{
    compat::convert::{array, array_type, ascii, c_int, c_text, force_bytes, to_text},
    hts::{
        bam::{consumes, Record, FUNMAP},
        mods::base_mods,
        sam,
    },
};
use pyo3::{
    exceptions::{PyNotImplementedError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    sync::PyOnceLock,
    types::{PyBytes, PyDict, PyList, PyString, PyTuple, PyType},
};
use std::{
    borrow::{Borrow, BorrowMut},
    ops::Deref,
    sync::{Arc, LazyLock},
};

pub(super) const FREVERSE: u16 = 16;
const SOFT_CLIP: u32 = 4;
const HARD_CLIP: u32 = 5;

/// Keys of `to_dict`, but for the tags.
const KEYS: [&str; 11] = [
    "name",
    "flag",
    "ref_name",
    "ref_pos",
    "map_quality",
    "cigar",
    "next_ref_name",
    "next_ref_pos",
    "length",
    "seq",
    "qual",
];

/// A record and what was made from it for Python: a pileup shows the same read
/// in many columns.
pub(crate) struct Read {
    record: Record,
    sequence: PyOnceLock<Py<PyString>>,
    /// Never given to a caller, who could change it.
    qualities: PyOnceLock<Py<PyAny>>,
}

impl Read {
    pub(super) fn forget_objects(&mut self) {
        self.sequence.take();
        self.qualities.take();
    }
}

impl From<Record> for Read {
    fn from(record: Record) -> Self {
        Self {
            record,
            sequence: PyOnceLock::new(),
            qualities: PyOnceLock::new(),
        }
    }
}

impl Default for Read {
    fn default() -> Self {
        Record::default().into()
    }
}

impl Clone for Read {
    fn clone(&self) -> Self {
        self.record.clone().into()
    }
}

impl Deref for Read {
    type Target = Record;

    fn deref(&self) -> &Record {
        &self.record
    }
}

impl Borrow<Record> for Read {
    fn borrow(&self) -> &Record {
        &self.record
    }
}

impl BorrowMut<Record> for Read {
    fn borrow_mut(&mut self) -> &mut Record {
        self.forget_objects();
        &mut self.record
    }
}

/// Values already given to Python. The same object is returned each time, as
/// pysam does: a caller may have changed the array.
#[derive(Default)]
struct Cache {
    aligned_sequence: Option<Py<PyAny>>,
    qualities: Option<Py<PyAny>>,
    qualities_text: Option<Py<PyAny>>,
    aligned_qualities: Option<Py<PyAny>>,
    aligned_qualities_text: Option<Py<PyAny>>,
}

impl Cache {
    fn clear_qualities(&mut self) {
        self.qualities = None;
        self.qualities_text = None;
        self.aligned_qualities = None;
        self.aligned_qualities_text = None;
    }
}

/// AlignedSegment(header=None)
/// --
///
/// Class representing an aligned segment.
///
/// One issue to look out for is that the sequence should always
/// be set *before* the quality scores. Setting the sequence will
/// also erase any quality scores that were set previously.
///
/// Parameters
/// ----------
///
/// header:
///      :class:`~pysam.AlignmentHeader` object to map numerical
///      identifiers to chromosome names. If not given, an empty
///      header is created.
#[pyclass(module = "rubam.compat.pysam.libcalignedsegment", subclass)]
pub(crate) struct AlignedSegment {
    /// Shared with the pileup and the copies until one of them changes it.
    pub(crate) record: Arc<Read>,
    #[pyo3(get)]
    pub(crate) header: Option<Py<AlignmentHeader>>,
    cache: Cache,
}

impl AlignedSegment {
    pub(crate) fn from_record(record: Record, header: Option<Py<AlignmentHeader>>) -> Self {
        Self::shared(Arc::new(record.into()), header)
    }

    /// A segment without anything. Nothing is allocated before its first change.
    fn empty(header: Option<Py<AlignmentHeader>>) -> Self {
        static EMPTY: LazyLock<Arc<Read>> = LazyLock::new(Arc::default);
        Self::shared(Arc::clone(&EMPTY), header)
    }

    pub(crate) fn shared(record: Arc<Read>, header: Option<Py<AlignmentHeader>>) -> Self {
        Self {
            record,
            header,
            cache: Cache::default(),
        }
    }

    /// The record, to be changed by its owner alone, but for its sequence.
    pub(crate) fn edit(&mut self) -> &mut Record {
        let read = Arc::make_mut(&mut self.record);
        read.qualities.take();
        &mut read.record
    }

    pub(super) fn on_reverse(&self) -> bool {
        self.record.flag & FREVERSE != 0
    }

    fn set_flag_bit(&mut self, bit: u16, on: bool) {
        let flag = &mut self.edit().flag;
        *flag = if on { *flag | bit } else { *flag & !bit };
    }

    /// First base that is not soft clipped.
    pub(super) fn query_start(&self) -> PyResult<u32> {
        let mut start = 0u32;
        for op in self.record.cigar() {
            match op & 0xf {
                HARD_CLIP if start != 0 && start != self.record.l_seq as u32 => {
                    return Err(invalid_clipping());
                }
                HARD_CLIP => {}
                SOFT_CLIP => start = start.wrapping_add(op >> 4),
                _ => break,
            }
        }
        Ok(start)
    }

    pub(super) fn query_end(&self) -> PyResult<u32> {
        let length = self.record.l_seq as u32;
        let mut end = length;
        if length == 0 {
            // Without a sequence, only the first clip starts the count.
            for op in self.record.cigar() {
                let kind = op & 0xf;
                if consumes(kind).0 && (kind != SOFT_CLIP || end == 0) {
                    end = end.wrapping_add(op >> 4);
                }
            }
            return Ok(end);
        }
        for op in self.record.cigar().skip(1).rev() {
            match op & 0xf {
                HARD_CLIP if end != length => return Err(invalid_clipping()),
                HARD_CLIP => {}
                SOFT_CLIP => end = end.wrapping_sub(op >> 4),
                _ => break,
            }
        }
        Ok(end)
    }

    /// The letters, or None without a sequence.
    pub(super) fn bases(&self) -> Option<Vec<u8>> {
        let length = self.record.l_seq as usize;
        if length == 0 {
            return None;
        }
        let mut letters = Vec::with_capacity(length + 1);
        sam::unpack_bases(self.record.packed_seq(), length, &mut letters);
        Some(letters)
    }

    /// The qualities, or None if they are missing.
    fn scores(&self) -> Option<&[u8]> {
        let qualities = self.record.qual();
        qualities
            .first()
            .is_some_and(|&q| q != 0xff)
            .then_some(qualities)
    }

    /// Forgets the qualities or checks the length of new ones.
    fn set_scores(&mut self, new: Option<(usize, &[u8])>) -> PyResult<()> {
        let length = self.record.l_seq as usize;
        match new {
            None | Some((0, _)) => {
                if length > 0 {
                    self.edit().qual_mut().fill(0xff);
                }
            }
            Some((n, _)) if n != length => {
                return Err(PyValueError::new_err(format!(
                    "quality ({n}) and sequence ({length}) length mismatch"
                )));
            }
            Some((_, new)) => {
                let n = new.len().min(length);
                self.edit().qual_mut()[..n].copy_from_slice(&new[..n]);
            }
        }
        self.cache.clear_qualities();
        Ok(())
    }

    fn reference_of<'py>(
        &self,
        py: Python<'py>,
        tid: i32,
        what: &str,
    ) -> PyResult<Option<Bound<'py, PyString>>> {
        if tid == -1 {
            return Ok(None);
        }
        match &self.header {
            Some(header) => header.get().name(py, tid).map(Some),
            None => Err(PyValueError::new_err(format!(
                "{what} unknown if no header associated with record"
            ))),
        }
    }

    fn tid_of(&self, reference: &Bound<'_, PyAny>, what: &str) -> PyResult<i32> {
        if reference.is_none() || reference.eq(intern!(reference.py(), "*"))? {
            return Ok(-1);
        }
        let Some(header) = &self.header else {
            return Err(PyValueError::new_err(format!(
                "{what} can not be set if no header associated with record"
            )));
        };
        match header.get().tid(reference)? {
            tid @ 0.. => Ok(tid),
            _ => Err(PyValueError::new_err(format!(
                "reference {} does not exist in header",
                reference.str()?
            ))),
        }
    }

    fn checked_tid(&self, value: &Bound<'_, PyAny>) -> PyResult<i32> {
        let tid: i32 = c_int(value, "int")?;
        if let Some(header) = &self.header {
            if tid != -1 && !header.get().has_tid(tid) {
                return Err(PyValueError::new_err(format!(
                    "reference id {tid} does not exist in header"
                )));
            }
        }
        Ok(tid)
    }

    /// The name shown by `str`, whatever the header.
    fn shown_reference(&self, py: Python<'_>, tid: i32) -> PyResult<String> {
        Ok(match &self.header {
            _ if tid == -1 => "*".to_owned(),
            Some(header) => header.get().name(py, tid)?.to_cow()?.into_owned(),
            None => format!("#{tid}"),
        })
    }

    fn sam_line(&self) -> PyResult<Vec<u8>> {
        let header = self
            .header
            .as_ref()
            .ok_or_else(|| PyNotImplementedError::new_err("todo"))?;
        let mut line = Vec::new();
        sam::format_line(&self.record, &header.get().core, &mut line)
            .map_err(|_| PyValueError::new_err("sam_format failed"))?;
        Ok(line)
    }

    /// The fixed part of a record in memory (`bam1_core_t`), which orders and
    /// hashes the records.
    fn core_bytes(&self) -> [u8; 48] {
        let r = &*self.record;
        let padding = self.padding();
        let mut out = [0; 48];
        let mut at = 0;
        let mut put = |bytes: &[u8]| {
            out[at..at + bytes.len()].copy_from_slice(bytes);
            at += bytes.len();
        };
        put(&r.pos.to_le_bytes());
        put(&r.tid.to_le_bytes());
        put(&r.bin.to_le_bytes());
        put(&[r.mapq, padding as u8]);
        put(&r.flag.to_le_bytes());
        put(&(u16::from(r.l_qname) + padding as u16).to_le_bytes());
        put(&r.n_cigar.to_le_bytes());
        put(&r.l_seq.to_le_bytes());
        put(&r.mtid.to_le_bytes());
        put(&r.mpos.to_le_bytes());
        put(&r.isize.to_le_bytes());
        out
    }

    /// In memory, the name is completed with zeros to a multiple of 4.
    fn padding(&self) -> usize {
        usize::from(self.record.l_qname).wrapping_neg() % 4
    }

    fn compared_to(&self, other: &Self) -> i32 {
        if Arc::ptr_eq(&self.record, &other.record) {
            return 0;
        }
        let first_difference = |a: &[u8], b: &[u8]| {
            let pair = a.iter().zip(b).find(|(a, b)| a != b);
            pair.map(|(a, b)| i32::from(*a) - i32::from(*b))
        };
        let (a, b) = (&self.record.data, &other.record.data);
        first_difference(&self.core_bytes(), &other.core_bytes())
            .or_else(|| Some(a.len().cmp(&b.len()) as i32).filter(|&order| order != 0))
            .or_else(|| first_difference(a, b))
            .unwrap_or(0)
    }

    /// Reads a SAM line into a new object of that class.
    fn parse(
        cls: &Bound<'_, PyType>,
        line: &[u8],
        header: Option<Bound<'_, AlignmentHeader>>,
    ) -> PyResult<Py<PyAny>> {
        let py = cls.py();
        let header = header.ok_or_else(|| PyValueError::new_err("a header is needed"))?;
        let mut record = Record::default();
        sam::parse_line(line, &header.get().core, &mut record).map_err(|_| {
            PyValueError::new_err("parsing SAM record string failed (error code -2)")
        })?;
        let segment = Self::from_record(record, Some(header.unbind()));
        if cls.is(py.get_type::<Self>()) {
            return Ok(Py::new(py, segment)?.into_any());
        }
        let object = cls.call_method1("__new__", (cls,))?.cast_into::<Self>()?;
        *object.try_borrow_mut()? = segment;
        Ok(object.into_any().unbind())
    }
}

fn invalid_clipping() -> PyErr {
    PyValueError::new_err("Invalid clipping in CIGAR string")
}

/// The other operand of a comparison, None for Python's None.
fn operand<'a, 'py>(
    other: &'a Bound<'py, PyAny>,
) -> PyResult<Option<&'a Bound<'py, AlignedSegment>>> {
    if other.is_none() {
        return Ok(None);
    }
    other.cast::<AlignedSegment>().map(Some).map_err(|_| {
        let kind = other.get_type();
        let kind = kind.name().map(|name| name.to_string());
        PyTypeError::new_err(format!(
            "Argument 'other' has incorrect type (expected pysam.libcalignedsegment.AlignedSegment, got {})",
            kind.unwrap_or_default()
        ))
    })
}

/// The value of a cache entry, computed on first use.
macro_rules! cached {
    ($segment:ident . $entry:ident, $py:ident, $value:expr) => {{
        if $segment.cache.$entry.is_none() {
            let value: Option<Bound<'_, PyAny>> = $value;
            $segment.cache.$entry = Some(value.into_pyobject($py)?.unbind());
        }
        Ok($segment.cache.$entry.as_ref().map(|v| v.clone_ref($py)))
    }};
}

#[pymethods]
impl AlignedSegment {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn py_new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self::empty(None)
    }

    #[pyo3(signature = (header=None))]
    fn __init__(&mut self, header: Option<Py<AlignmentHeader>>) {
        *self = Self::empty(header);
    }

    /// return string representation of alignment.
    ///
    /// The representation is an approximate :term:`SAM` format, because
    /// an aligned read might not be associated with a :term:`AlignmentFile`.
    /// Hence when the read does not have an associated :class:`AlignedHeader`,
    /// :term:`tid` is shown instead of the reference name.
    /// Similarly, the tags field is returned in its parsed state.
    ///
    /// To get a valid SAM record, use :meth:`to_string`.
    fn __str__(&mut self, py: Python<'_>) -> PyResult<String> {
        let show = |value: Bound<'_, PyAny>| -> PyResult<String> {
            Ok(value.str()?.to_cow()?.into_owned())
        };
        let r = Arc::clone(&self.record);
        let fields = [
            show(self.query_name(py)?.into_pyobject(py)?)?,
            r.flag.to_string(),
            self.shown_reference(py, r.tid)?,
            (r.pos + 1).to_string(),
            r.mapq.to_string(),
            show(self.cigarstring(py)?.into_pyobject(py)?)?,
            self.shown_reference(py, r.mtid)?,
            (r.mpos + 1).to_string(),
            r.isize.to_string(),
            show(self.query_sequence(py)?.into_pyobject(py)?)?,
            show(self.query_qualities(py)?.into_pyobject(py)?)?,
            show(self.tag_list(py, false)?.into_any())?,
        ];
        Ok(fields.join("\t"))
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        let py = slf.py();
        let this = slf.borrow();
        let show = |value: Bound<'_, PyAny>| -> PyResult<String> {
            Ok(value.repr()?.to_cow()?.into_owned())
        };
        let r = &this.record;
        let reference = match &this.header {
            Some(_) => this.reference_name(py)?.into_pyobject(py)?,
            None => r.tid.into_pyobject(py)?.into_any(),
        };
        Ok(format!(
            "<{}({}, flags={}={:#x}, ref={}, zpos={}, mapq={}, cigar={}, ...)>",
            slf.get_type().name()?,
            show(this.query_name(py)?.into_pyobject(py)?)?,
            r.flag,
            r.flag,
            show(reference)?,
            r.pos,
            r.mapq,
            show(this.cigarstring(py)?.into_pyobject(py)?)?,
        ))
    }

    fn __copy__(&self, py: Python<'_>) -> Self {
        let header = self.header.as_ref().map(|h| h.clone_ref(py));
        Self::shared(Arc::clone(&self.record), header)
    }

    fn __deepcopy__(&self, py: Python<'_>, _memo: &Bound<'_, PyAny>) -> Self {
        self.__copy__(py)
    }

    /// return -1,0,1, if contents in this are binary
    /// <,=,> to *other*
    fn compare(&self, other: &Bound<'_, PyAny>) -> PyResult<i32> {
        Ok(match operand(other)? {
            None => -1,
            // The same object cannot be borrowed twice while it is changed.
            Some(other) => self.compared_to(&*other.try_borrow()?),
        })
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> PyResult<bool> {
        Ok(self.compare(other)? == 0)
    }

    fn __ne__(&self, other: &Bound<'_, PyAny>) -> PyResult<bool> {
        Ok(self.compare(other)? != 0)
    }

    fn __hash__(&self) -> u64 {
        let core = self.core_bytes();
        let step = |hash: u32, &byte: &u8| hash.wrapping_mul(1_000_003) ^ u32::from(byte);
        let hash = core[1..].iter().fold(u32::from(core[0]), step);
        let (name, rest) = self.record.data.split_at(usize::from(self.record.l_qname));
        let hash = name.iter().fold(hash, step);
        let hash = [0; 4][..self.padding()].iter().fold(hash, step);
        u64::from(rest.iter().fold(hash, step))
    }

    /// returns a string representation of the aligned segment.
    ///
    /// The output format is valid SAM format if a header is associated
    /// with the AlignedSegment.
    fn to_string<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        to_text(py, &self.sam_line()?)
    }

    /// parses a string representation of the aligned segment.
    ///
    /// The input format should be valid SAM format.
    ///
    /// Parameters
    /// ----------
    /// sam:
    ///     :term:`SAM` formatted string
    #[classmethod]
    fn fromstring(
        cls: &Bound<'_, PyType>,
        sam: &Bound<'_, PyAny>,
        header: Option<Bound<'_, AlignmentHeader>>,
    ) -> PyResult<Py<PyAny>> {
        let line = force_bytes(sam)?
            .ok_or_else(|| PyTypeError::new_err("object of type 'NoneType' has no len()"))?;
        Self::parse(cls, line.as_bytes(), header)
    }

    /// deprecated, use :meth:`to_string()` instead.
    ///
    /// Parameters
    /// ----------
    ///
    /// htsfile:
    ///     (deprecated) AlignmentFile object to map numerical
    ///     identifiers to chromosome names. This parameter is present
    ///     for backwards compatibility and ignored.
    #[pyo3(signature = (htsfile=None))]
    fn tostring<'py>(
        &self,
        py: Python<'py>,
        htsfile: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyString>> {
        let _ = htsfile;
        self.to_string(py)
    }

    /// returns a dictionary representation of the aligned segment.
    ///
    /// Field names are abbreviated versions of the class attributes.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let line = self.sam_line()?;
        let mut fields = line.split(|&c| c == b'\t');
        let dict = PyDict::new(py);
        for (key, field) in KEYS.iter().zip(&mut fields) {
            dict.set_item(PyString::intern(py, key), to_text(py, field)?)?;
        }
        let tags: PyResult<Vec<_>> = fields.map(|tag| to_text(py, tag)).collect();
        dict.set_item(pyo3::intern!(py, "tags"), PyList::new(py, tags?)?)?;
        Ok(dict)
    }

    /// parses a dictionary representation of the aligned segment.
    ///
    /// Parameters
    /// ----------
    /// sam_dict:
    ///     dictionary of alignment values, keys corresponding to output from
    ///     :meth:`todict()`.
    #[classmethod]
    fn from_dict(
        cls: &Bound<'_, PyType>,
        sam_dict: &Bound<'_, PyAny>,
        header: Option<Bound<'_, AlignmentHeader>>,
    ) -> PyResult<Py<PyAny>> {
        let tab = PyString::intern(cls.py(), "\t");
        let fields: PyResult<Vec<_>> = KEYS.iter().map(|key| sam_dict.get_item(key)).collect();
        let line = tab.call_method1("join", (fields?,))?;
        let tags = sam_dict.call_method1("get", ("tags", PyList::empty(cls.py())))?;
        let tags = tab.call_method1("join", (tags,))?;
        Self::fromstring(cls, &line.add(tab)?.add(tags)?, header)
    }

    /// the query template name (None if not present)
    #[getter]
    fn query_name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        if self.record.l_qname == 0 {
            return Ok(None);
        }
        to_text(py, c_text(self.record.qname())).map(Some)
    }

    #[setter]
    fn set_query_name(&mut self, qname: &Bound<'_, PyAny>) -> PyResult<()> {
        if qname.is_none() || qname.len()? == 0 {
            return Ok(());
        }
        let name = force_bytes(qname)?;
        let name = name.as_ref().map_or(&[][..], |name| name.as_bytes());
        let length = qname.len()?.max(name.len());
        if length > 254 {
            return Err(PyValueError::new_err(format!(
                "query length out of range {length} > 254"
            )));
        }
        let size = name.iter().position(|&c| c == 0).unwrap_or(name.len());
        self.edit().set_qname(&name[..size])?;
        Ok(())
    }

    /// properties flag
    #[getter]
    fn flag(&self) -> u16 {
        self.record.flag
    }

    #[setter]
    fn set_flag(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().flag = c_int(value, "uint16_t")?;
        Ok(())
    }

    /// :term:`reference` name
    #[getter]
    fn reference_name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        self.reference_of(py, self.record.tid, "reference_name")
    }

    #[setter]
    fn set_reference_name(&mut self, reference: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().tid = self.tid_of(reference, "reference_name")?;
        Ok(())
    }

    /// :term:`reference` ID
    ///
    /// .. note::
    ///
    ///     This field contains the index of the reference sequence in
    ///     the sequence dictionary. To obtain the name of the
    ///     reference sequence, use :meth:`get_reference_name()`
    #[getter]
    fn reference_id(&self) -> i32 {
        self.record.tid
    }

    #[setter]
    fn set_reference_id(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().tid = self.checked_tid(value)?;
        Ok(())
    }

    /// 0-based leftmost coordinate
    #[getter]
    fn reference_start(&self) -> i64 {
        self.record.pos
    }

    #[setter]
    fn set_reference_start(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let pos = c_int(value, "hts_pos_t")?;
        let record = self.edit();
        record.pos = pos;
        record.update_bin();
        Ok(())
    }

    /// mapping quality
    #[getter]
    fn mapping_quality(&self) -> u8 {
        self.record.mapq
    }

    #[setter]
    fn set_mapping_quality(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().mapq = c_int(value, "uint8_t")?;
        Ok(())
    }

    /// the :term:`reference` id of the mate/next read.
    #[getter]
    fn next_reference_id(&self) -> i32 {
        self.record.mtid
    }

    #[setter]
    fn set_next_reference_id(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().mtid = self.checked_tid(value)?;
        Ok(())
    }

    /// :term:`reference` name of the mate/next read (None if no
    /// AlignmentFile is associated)
    #[getter]
    fn next_reference_name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        self.reference_of(py, self.record.mtid, "next_reference_name")
    }

    #[setter]
    fn set_next_reference_name(&mut self, reference: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().mtid = if reference.eq(intern!(reference.py(), "="))? {
            self.record.tid
        } else {
            self.tid_of(reference, "next_reference_name")?
        };
        Ok(())
    }

    /// the position of the mate/next read.
    #[getter]
    fn next_reference_start(&self) -> i64 {
        self.record.mpos
    }

    #[setter]
    fn set_next_reference_start(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().mpos = c_int(value, "hts_pos_t")?;
        Ok(())
    }

    /// the length of the query/read.
    ///
    /// This value corresponds to the length of the sequence supplied
    /// in the BAM/SAM file. The length of a query is 0 if there is no
    /// sequence in the BAM/SAM file. In those cases, the read length
    /// can be inferred from the CIGAR alignment, see
    /// :meth:`pysam.AlignedSegment.infer_query_length`.
    ///
    /// The length includes soft-clipped bases and is equal to
    /// ``len(query_sequence)``.
    ///
    /// This property is read-only but is updated when a new query
    /// sequence is assigned to this AlignedSegment.
    ///
    /// Returns 0 if not available.
    #[getter]
    fn query_length(&self) -> i32 {
        self.record.l_seq
    }

    /// the observed query template length
    #[getter]
    fn template_length(&self) -> i64 {
        self.record.isize
    }

    #[setter]
    fn set_template_length(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().isize = c_int(value, "hts_pos_t")?;
        Ok(())
    }

    /// read sequence bases, including :term:`soft clipped` bases
    /// (None if not present).
    ///
    /// Assigning to this attribute will invalidate any quality scores.
    /// Thus, to in-place edit the sequence and quality scores, copies of
    /// the quality scores need to be taken. Consider trimming for example::
    ///
    ///    q = read.query_qualities
    ///    read.query_sequence = read.query_sequence[5:10]
    ///    read.query_qualities = q[5:10]
    ///
    /// The sequence is returned as it is stored in the BAM file. (This will
    /// be the reverse complement of the original read sequence if the mapper
    /// has aligned the read to the reverse strand.)
    #[getter]
    fn query_sequence(&self, py: Python<'_>) -> PyResult<Option<Py<PyString>>> {
        if self.record.l_seq == 0 {
            return Ok(None);
        }
        let text = self.record.sequence.get_or_try_init(py, || {
            let letters = self.bases().unwrap_or_default();
            to_text(py, &letters).map(Bound::unbind)
        })?;
        Ok(Some(text.clone_ref(py)))
    }

    #[setter]
    fn set_query_sequence(&mut self, seq: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut bytes = None;
        if !seq.is_none() && seq.len()? > 0 && !seq.eq(intern!(seq.py(), "*"))? {
            bytes = force_bytes(seq)?;
        }
        let mut letters = bytes.as_ref().map_or(&[][..], |bytes| bytes.as_bytes());
        if !letters.is_empty() {
            // The length is the one of the text: extra bytes are ignored.
            letters = &letters[..letters.len().min(seq.len()?)];
        }
        let mut packed = Vec::with_capacity(letters.len().div_ceil(2));
        sam::pack_bases(letters, &mut packed);
        let record: &mut Record = Arc::make_mut(&mut self.record).borrow_mut();
        record.set_packed_seq(&packed, letters.len())?;
        self.cache = Cache::default();
        Ok(())
    }

    /// read sequence base qualities, including :term:`soft clipped` bases
    /// (None if not present).
    ///
    /// Quality scores are returned as a python array of unsigned
    /// chars. Note that this is not the ASCII-encoded value typically
    /// seen in FASTQ or SAM formatted files. Thus, no offset of 33
    /// needs to be subtracted.
    ///
    /// Note that to set quality scores the sequence has to be set
    /// beforehand as this will determine the expected length of the
    /// quality score array. Setting will raise a ValueError if the
    /// length of the new quality scores is not the same as the
    /// length of the existing sequence.
    ///
    /// Quality scores to be set may be specified as a Python array
    /// or other iterable of ints, or as a string of ASCII-encooded
    /// FASTQ/SAM-style base quality characters.
    #[getter]
    fn query_qualities(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        cached!(self.qualities, py, {
            match self.scores() {
                None => None,
                Some(scores) if Arc::strong_count(&self.record) == 1 => {
                    Some(array(py, b'B', scores)?)
                }
                Some(scores) => {
                    let model = || array(py, b'B', scores).map(Bound::unbind);
                    let model = self.record.qualities.get_or_try_init(py, model)?;
                    Some(model.bind(py).call_method0(intern!(py, "__copy__"))?)
                }
            }
        })
    }

    #[setter]
    fn set_query_qualities(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = slf.py();
        if value.is_instance_of::<PyString>() {
            return slf.try_borrow_mut()?.set_query_qualities_str(value);
        }
        if value.is_none() {
            return slf.try_borrow_mut()?.set_scores(None);
        }
        let count = value.len()?;
        if value.is_instance(array_type(py)?)?
            && value
                .getattr(intern!(py, "typecode"))?
                .eq(intern!(py, "B"))?
        {
            let bytes = value.call_method0(intern!(py, "tobytes"))?;
            let bytes = bytes.cast::<PyBytes>()?.as_bytes();
            return slf.try_borrow_mut()?.set_scores(Some((count, bytes)));
        }
        let mut scores = Vec::new();
        if count == slf.borrow().record.l_seq as usize {
            let numbers = match whole_buffer(value)? {
                Some(numbers) => match numbers.cast::<PyBytes>() {
                    Ok(bytes) => {
                        let scores = Some((count, bytes.as_bytes()));
                        return slf.try_borrow_mut()?.set_scores(scores);
                    }
                    Err(_) => numbers,
                },
                None => value.clone(),
            };
            for score in numbers.try_iter()? {
                scores.push(c_int(&score?, "uint8_t")?);
            }
        }
        slf.try_borrow_mut()?.set_scores(Some((count, &scores)))
    }

    /// read sequence base qualities, including :term:`soft clipped` bases,
    /// returned as an ASCII-encoded string similar to that in FASTQ or SAM files,
    /// or None if base qualities are not present.
    ///
    /// Note that to set quality scores the sequence has to be set beforehand
    /// as this will determine the expected length of the quality score string.
    /// Setting will raise a ValueError if the length of the new quality scores
    /// is not the same as the length of the existing sequence.
    #[getter]
    fn query_qualities_str(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        cached!(self.qualities_text, py, {
            let text = self.scores().map(|scores| {
                let text: Vec<u8> = scores.iter().map(|q| q.wrapping_add(33)).collect();
                ascii(py, &text)
            });
            text.transpose()?.map(Bound::into_any)
        })
    }

    #[setter]
    fn set_query_qualities_str(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = value.py();
        if value.is_none() || value.len()? == 0 || value.eq(intern!(py, "*"))? {
            return self.set_scores(None);
        }
        let count = value.len()?;
        let mut scores = Vec::new();
        if count == self.record.l_seq as usize {
            let bytes = value.call_method1(intern!(py, "encode"), (intern!(py, "ascii"),))?;
            let bytes = bytes.cast::<PyBytes>()?.as_bytes();
            scores.extend(bytes.iter().map(|c| c.wrapping_sub(33)));
        }
        self.set_scores(Some((count, &scores)))
    }

    /// properties bin
    #[getter]
    fn bin(&self) -> u16 {
        self.record.bin
    }

    #[setter]
    fn set_bin(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.edit().bin = c_int(value, "uint16_t")?;
        Ok(())
    }

    /// true if read itself is unmapped
    #[getter]
    fn is_unmapped(&self) -> bool {
        self.record.flag & FUNMAP != 0
    }

    #[setter]
    fn set_is_unmapped(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let on = c_int::<u16>(value, "uint16_t")? != 0;
        self.set_flag_bit(FUNMAP, on);
        // An unmapped read covers one base, whatever its CIGAR.
        self.edit().update_bin();
        Ok(())
    }

    /// true if read itself is mapped
    /// (implemented in terms of :attr:`is_unmapped`)
    #[getter]
    fn is_mapped(&self) -> bool {
        !self.is_unmapped()
    }

    #[setter]
    fn set_is_mapped(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let on = !value.is_truthy()?;
        self.set_flag_bit(FUNMAP, on);
        self.edit().update_bin();
        Ok(())
    }

    /// aligned portion of the read.
    ///
    /// This is a substring of :attr:`query_sequence` that excludes flanking
    /// bases that were :term:`soft clipped` (None if not present). It
    /// is equal to ``query_sequence[query_alignment_start:query_alignment_end]``.
    ///
    /// SAM/BAM files may include extra flanking bases that are not
    /// part of the alignment.  These bases may be the result of the
    /// Smith-Waterman or other algorithms, which may not require
    /// alignments that begin at the first residue or end at the last.
    /// In addition, extra sequencing adapters, multiplex identifiers,
    /// and low-quality bases that were not considered for alignment
    /// may have been retained.
    #[getter]
    fn query_alignment_sequence(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        cached!(self.aligned_sequence, py, {
            match self.bases() {
                None => None,
                Some(letters) => {
                    let end = (self.query_end()? as usize).min(letters.len());
                    let start = (self.query_start()? as usize).min(end);
                    Some(to_text(py, &letters[start..end])?.into_any())
                }
            }
        })
    }

    /// aligned query sequence quality values (None if not present). These
    /// are the quality values that correspond to
    /// :attr:`query_alignment_sequence`, that is, they exclude qualities of
    /// :term:`soft clipped` bases. This is equal to
    /// ``query_qualities[query_alignment_start:query_alignment_end]``.
    ///
    /// Quality scores are returned as a python array of unsigned
    /// chars. Note that this is not the ASCII-encoded value typically
    /// seen in FASTQ or SAM formatted files. Thus, no offset of 33
    /// needs to be subtracted.
    ///
    /// This property is read-only.
    #[getter]
    fn query_alignment_qualities(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        cached!(self.aligned_qualities, py, {
            let full = self.query_qualities(py)?;
            self.aligned_part(py, full)?
        })
    }

    /// aligned query sequence quality values, returned as an ASCII-encoded string
    /// similar to that in FASTQ or SAM files, or None if base qualities are not present.
    /// These are the quality values that correspond to :attr:`query_alignment_sequence`,
    /// i.e., excluding qualities corresponding to soft-clipped bases.
    ///
    /// This property is read-only.
    #[getter]
    fn query_alignment_qualities_str(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        cached!(self.aligned_qualities_text, py, {
            let full = self.query_qualities_str(py)?;
            self.aligned_part(py, full)?
        })
    }

    /// start index of the aligned query portion of the sequence (0-based,
    /// inclusive).
    ///
    /// This the index of the first base in :attr:`query_sequence` that is not
    /// soft-clipped. (For unmapped reads and when CIGAR is unavailable, this
    /// will be zero.)
    #[getter]
    fn query_alignment_start(&self) -> PyResult<i32> {
        self.query_start().map(|n| n as i32)
    }

    /// end index of the aligned query portion of the sequence (0-based,
    /// exclusive).
    ///
    /// This the index just past the last base in :attr:`query_sequence`
    /// that is not soft-clipped. (For unmapped reads and when CIGAR is
    /// unavailable, this will be the length of the query/read.)
    #[getter]
    fn query_alignment_end(&self) -> PyResult<i32> {
        self.query_end().map(|n| n as i32)
    }

    /// length of the aligned query sequence.
    ///
    /// This is the number of bases in :attr:`query_sequence` that are not
    /// soft-clipped. (For unmapped reads and when CIGAR is unavailable, this
    /// will equal the length of the query/read.)
    #[getter]
    fn query_alignment_length(&self) -> PyResult<i32> {
        let end = self.query_end()?;
        Ok(end.wrapping_sub(self.query_start()?) as i32)
    }

    /// Modified bases annotations from MM/ML tags. The output is
    /// Dict[(canonical base, strand, modification)] -> [ (pos,qual), ...]
    /// with qual being (256*probability), or -1 if unknown.
    /// Strand==0 for forward and 1 for reverse strand modification
    #[getter]
    fn modified_bases<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        self.modifications(py, false)
    }

    /// Modified bases annotations from MM/ML tags. The output is
    /// Dict[(canonical base, strand, modification)] -> [ (pos,qual), ...]
    /// with qual being (256*probability), or -1 if unknown.
    /// Strand==0 for forward and 1 for reverse strand modification.
    /// The positions are with respect to the original sequence from get_forward_sequence()
    #[getter]
    fn modified_bases_forward<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        self.modifications(py, self.on_reverse())
    }

    /// return the original read sequence.
    ///
    /// Reads mapped to the reverse strand are stored reverse complemented in
    /// the BAM file. This method returns such reads reverse complemented back
    /// to their original orientation.
    ///
    /// Returns None if the record has no query sequence.
    fn get_forward_sequence(&self, py: Python<'_>) -> PyResult<Option<Py<PyString>>> {
        let length = self.record.l_seq as usize;
        if length == 0 || !self.on_reverse() {
            return self.query_sequence(py);
        }
        let mut letters = Vec::with_capacity(length + 1);
        sam::unpack_complement(self.record.packed_seq(), length, &mut letters);
        Ok(Some(to_text(py, &letters)?.unbind()))
    }

    /// return the original base qualities of the read sequence,
    /// in the same format as the :attr:`query_qualities` property.
    ///
    /// Reads mapped to the reverse strand have their base qualities stored
    /// reversed in the BAM file. This method returns such reads' base qualities
    /// reversed back to their original orientation.
    fn get_forward_qualities(&mut self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        let qualities = self.query_qualities(py)?;
        if !self.on_reverse() {
            return Ok(qualities);
        }
        let backwards = py.import("builtins")?.getattr("slice")?;
        let backwards = backwards.call1((py.None(), py.None(), -1))?;
        let qualities = qualities.into_pyobject(py)?;
        Ok(Some(qualities.get_item(backwards)?.unbind()))
    }
}

impl AlignedSegment {
    fn aligned_part<'py>(
        &self,
        py: Python<'py>,
        full: Option<Py<PyAny>>,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        let Some(full) = full.map(|f| f.into_bound(py)).filter(|f| !f.is_none()) else {
            return Ok(None);
        };
        let slice = pyo3::types::PySlice::new(
            py,
            self.query_start()? as isize,
            self.query_end()? as isize,
            1,
        );
        full.get_item(slice).map(Some)
    }

    fn modifications<'py>(
        &self,
        py: Python<'py>,
        from_the_end: bool,
    ) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some((kinds, found)) = base_mods(&self.record) else {
            return Ok(None);
        };
        let reverse = self.on_reverse();
        let length = self.record.l_seq as usize;
        let mut lists: Vec<Option<Bound<'py, PyList>>> = kinds.iter().map(|_| None).collect();
        let result = PyDict::new(py);
        for item in found {
            let list = match &lists[item.kind] {
                Some(list) => list,
                None => {
                    let kind = &kinds[item.kind];
                    let strand = u8::from(kind.opposite != (reverse && !from_the_end));
                    let letter = char::from(kind.canonical);
                    let code = if kind.code > 0 {
                        char::from(kind.code as u8).into_pyobject(py)?.into_any()
                    } else {
                        (-kind.code).into_pyobject(py)?.into_any()
                    };
                    let key = (letter, strand, code).into_pyobject(py)?;
                    let list = match result.get_item(&key)? {
                        Some(list) => list.cast_into::<PyList>()?,
                        None => {
                            let list = PyList::empty(py);
                            result.set_item(key, &list)?;
                            list
                        }
                    };
                    lists[item.kind].insert(list)
                }
            };
            let position = if from_the_end {
                length - 1 - item.position
            } else {
                item.position
            };
            list.append((position, item.quality.map_or(-1, i32::from)))?;
        }
        Ok(Some(result))
    }
}

/// `pysam_seq_comp_table`: other characters are left unchanged.
fn complement(letter: u8) -> u8 {
    const FROM: &[u8; 17] = b"ABCDGHKMNRSTUVWY=";
    const TO: &[u8; 17] = b"TVGHCDMKNYSAABWR=";
    const TABLE: [u8; 256] = {
        let mut table = [0; 256];
        let mut i = 0;
        while i < 256 {
            table[i] = i as u8;
            i += 1;
        }
        i = 0;
        while i < 16 {
            table[FROM[i] as usize] = TO[i];
            table[FROM[i].to_ascii_lowercase() as usize] = TO[i].to_ascii_lowercase();
            i += 1;
        }
        table
    };
    TABLE[usize::from(letter)]
}

pub(super) fn reverse_complement(letters: &mut [u8]) {
    letters.reverse();
    for letter in letters {
        *letter = complement(*letter);
    }
}

/// `reverse_complement` of the module, for each type it accepts.
pub(super) fn reverse_complement_of<'py>(seq: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    let py = seq.py();
    if let Ok(text) = seq.cast::<PyString>() {
        let text = text.to_cow()?;
        let out: String = if text.is_ascii() {
            text.bytes()
                .rev()
                .map(|c| char::from(complement(c)))
                .collect()
        } else {
            let letter = |c: char| u8::try_from(c).map_or(c, |c| char::from(complement(c)));
            text.chars().rev().map(letter).collect()
        };
        return Ok(PyString::new(py, &out).into_any());
    }
    if seq.is_instance_of::<pyo3::types::PyInt>() {
        let base: i32 = c_int(seq, "int")?;
        let out = (base & 1) << 3 | (base & 2) << 1 | (base & 4) >> 1 | (base & 8) >> 3;
        return Ok(out.into_pyobject(py)?.into_any());
    }
    let mut bytes = match seq.cast::<PyBytes>() {
        Ok(bytes) => bytes.as_bytes().to_vec(),
        Err(_) => bytes_view(seq, false)
            .and_then(|view| view.call_method0("tobytes")?.extract())
            .map_err(|e| {
                type_error(py, e, "Can only reverse complement str, bytes-like, or int")
            })?,
    };
    reverse_complement(&mut bytes);
    if seq.is_instance_of::<pyo3::types::PyByteArray>() {
        return Ok(pyo3::types::PyByteArray::new(py, &bytes).into_any());
    }
    Ok(PyBytes::new(py, &bytes).into_any())
}

pub(super) fn reverse_complement_inplace(seq: &Bound<'_, PyAny>) -> PyResult<()> {
    let message = "Can only reverse complement writable bytearray-like in place";
    let view = bytes_view(seq, true).map_err(|e| type_error(seq.py(), e, message))?;
    let mut bytes: Vec<u8> = view.call_method0("tobytes")?.extract()?;
    reverse_complement(&mut bytes);
    let all = pyo3::types::PySlice::full(seq.py());
    view.set_item(all, PyBytes::new(seq.py(), &bytes))
}

/// The integers of a one-dimensional buffer (`bytes`, a numpy array...) taken at
/// once: `bytes` when they are unsigned bytes, else a list. `None` for any other
/// type: a subclass, such as a masked array, can give other values one by one.
fn whole_buffer<'py>(value: &Bound<'py, PyAny>) -> PyResult<Option<Bound<'py, PyAny>>> {
    let py = value.py();
    if value.is_exact_instance_of::<PyList>() || value.is_exact_instance_of::<PyTuple>() {
        return Ok(None);
    }
    let kind = value.get_type().fully_qualified_name()?;
    if !matches!(
        &*kind.to_cow()?,
        "bytes" | "bytearray" | "memoryview" | "array.array" | "numpy.ndarray"
    ) {
        return Ok(None);
    }
    let memoryview = py.import(intern!(py, "builtins"))?;
    let Ok(view) = memoryview.call_method1(intern!(py, "memoryview"), (value,)) else {
        return Ok(None);
    };
    let format = view.getattr(intern!(py, "format"))?;
    let format = format.cast::<PyString>()?.to_cow()?;
    if view.getattr(intern!(py, "ndim"))?.extract::<usize>()? != 1 {
        return Ok(None);
    }
    match &*format {
        "B" => view.call_method0(intern!(py, "tobytes")).map(Some),
        "b" | "h" | "H" | "i" | "I" | "l" | "L" | "q" | "Q" => {
            view.call_method0(intern!(py, "tolist")).map(Some)
        }
        _ => Ok(None),
    }
}

/// A `memoryview` of unsigned bytes.
fn bytes_view<'py>(seq: &Bound<'py, PyAny>, writable: bool) -> PyResult<Bound<'py, PyAny>> {
    let view = seq
        .py()
        .import("builtins")?
        .getattr("memoryview")?
        .call1((seq,))?;
    if writable && view.getattr("readonly")?.is_truthy()? {
        return Err(PyTypeError::new_err("not writable"));
    }
    if !view.getattr("format")?.eq("B")? {
        return Err(PyValueError::new_err(
            "Buffer dtype mismatch, expected 'unsigned char'",
        ));
    }
    Ok(view)
}

fn type_error(py: Python<'_>, error: PyErr, message: &'static str) -> PyErr {
    if error.is_instance_of::<PyTypeError>(py) {
        PyTypeError::new_err(message)
    } else {
        error
    }
}

macro_rules! flags {
    ($($get:ident $set:ident $bit:literal $doc:literal;)*) => {
        #[pymethods]
        impl AlignedSegment {
            $(
                #[doc = $doc]
                #[getter($get)]
                fn $get(&self) -> bool {
                    self.record.flag & $bit != 0
                }

                #[setter($get)]
                fn $set(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
                    let on = c_int::<u16>(value, "uint16_t")? != 0;
                    self.set_flag_bit($bit, on);
                    Ok(())
                }
            )*
        }
    };
}

flags! {
    is_paired set_is_paired 0x1 "true if read is paired in sequencing";
    is_proper_pair set_is_proper_pair 0x2 "true if read is mapped in a proper pair";
    mate_is_unmapped set_mate_is_unmapped 0x8 "true if the mate is unmapped";
    is_reverse set_is_reverse 0x10 "true if read is mapped to reverse strand";
    mate_is_reverse set_mate_is_reverse 0x20 "true if the mate is mapped to reverse strand";
    is_read1 set_is_read1 0x40 "true if this is read1";
    is_read2 set_is_read2 0x80 "true if this is read2";
    is_secondary set_is_secondary 0x100 "true if not primary alignment";
    is_qcfail set_is_qcfail 0x200 "true if QC failure";
    is_duplicate set_is_duplicate 0x400 "true if optical or PCR duplicate";
    is_supplementary set_is_supplementary 0x800 "true if this is a supplementary alignment";
}

macro_rules! opposite_flags {
    ($($get:ident $set:ident $bit:literal $doc:literal;)*) => {
        #[pymethods]
        impl AlignedSegment {
            $(
                #[doc = $doc]
                #[getter($get)]
                fn $get(&self) -> bool {
                    self.record.flag & $bit == 0
                }

                #[setter($get)]
                fn $set(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
                    let on = !value.is_truthy()?;
                    self.set_flag_bit($bit, on);
                    Ok(())
                }
            )*
        }
    };
}

opposite_flags! {
    mate_is_mapped set_mate_is_mapped 0x8 "true if the mate is mapped\n(implemented in terms of :attr:`mate_is_unmapped`)";
    is_forward set_is_forward 0x10 "true if read is mapped to forward strand\n(implemented in terms of :attr:`is_reverse`)";
    mate_is_forward set_mate_is_forward 0x20 "true if the mate is mapped to forward strand\n(implemented in terms of :attr:`mate_is_reverse`)";
}
