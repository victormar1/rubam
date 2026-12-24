//! A record and the views of its FILTER, INFO and FORMAT columns.

use super::{
    bytes_of, c_int, copies,
    header::{VariantHeader, VariantMetadata},
    mapping, name, no_deleter, not_from_python, reversible, same_type,
    sample::VariantRecordSamples,
    text, typed_argument, unhashable, unknown_key, update,
    values::{self, Count, Field},
    Default, Items, Name,
};
use crate::hts::vcf::{
    record::{self, Info, Values, Variant},
    typed::FLOAT_MISSING,
    Header, Record, ERR_CHAR, ERR_CTG_INVALID, ERR_LIMITS, ERR_NCOLS, ERR_TAG_INVALID, FILTER,
    FORMAT, HT_FLAG, INFO,
};
use pyo3::{
    basic::CompareOp,
    exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    types::{PyDict, PyInt, PyList, PyString, PyTuple},
};

/// Variant record (containing data for one entry in a VCF file).
#[pyclass(module = "rubam.compat.pysam.libcbcf")]
pub(crate) struct VariantRecord {
    #[pyo3(get)]
    pub(super) header: Py<VariantHeader>,
    pub(super) record: Record,
}

/// Symbolic alleles (`<DEL>`) keep the length of the record.
fn has_symbolic_allele(record: &Record) -> bool {
    let mut alts = record.alleles().skip(1);
    alts.any(|alt| alt.first() == Some(&b'<') && alt.last() == Some(&b'>'))
}

/// `INFO/END`, which only follows the position and the length.
const END: &[u8] = b"END";

impl VariantRecord {
    pub(super) fn wrap(header: Py<VariantHeader>, record: Record) -> Self {
        Self { header, record }
    }

    /// A record that was read, unless it is not valid (`makeVariantRecord`).
    pub(super) fn checked(header: Py<VariantHeader>, record: Record) -> PyResult<Self> {
        const MESSAGES: [(u32, &str); 5] = [
            (ERR_NCOLS, "invalid number of columns"),
            (ERR_LIMITS, "limits violated"),
            (ERR_CHAR, "invalid character found"),
            (ERR_CTG_INVALID, "invalid contig"),
            (ERR_TAG_INVALID, "invalid tag"),
        ];
        if record.errors != 0 {
            let found = MESSAGES.iter().filter(|(bit, _)| record.errors & bit != 0);
            let found: Vec<&str> = found.map(|(_, message)| *message).collect();
            if !found.is_empty() {
                return Err(PyValueError::new_err(format!(
                    "Error(s) reading record: {}",
                    found.join(", ")
                )));
            }
        }
        Ok(Self { header, record })
    }

    /// Borrows the record with some parts decoded.
    pub(super) fn read<'py>(slf: &Bound<'py, Self>, parts: u8) -> PyResult<PyRef<'py, Self>> {
        let this = slf.try_borrow()?;
        if this.record.is_unpacked(parts) {
            return Ok(this);
        }
        drop(this);
        slf.try_borrow_mut()?.record.unpack(parts);
        Ok(slf.try_borrow()?)
    }

    /// Brings `INFO/END` up to date (`bcf_sync_end`).
    pub(super) fn sync_end(slf: &Bound<'_, Self>) -> PyResult<()> {
        let py = slf.py();
        let end = {
            let mut this = slf.try_borrow_mut()?;
            let this = &mut *this;
            let record = &mut this.record;
            record.unpack(record::STR);
            let length = match std::str::from_utf8(record.allele(0)) {
                Ok(reference) => reference.chars().count(),
                Err(_) => text(py, record.allele(0))?.len()?,
            };
            let mut header = this.header.get().lock(py);
            let declared = header.ids.find(END).filter(|e| e.has(INFO));
            if !has_symbolic_allele(record)
                && (record.n_allele() == 0 || record.rlen == length as i64)
            {
                let Some(id) = declared.map(|e| e.id as i32) else {
                    return Ok(());
                };
                record.unpack(record::INF);
                if record
                    .find_info(id)
                    .is_some_and(|i| record.info()[i].present)
                {
                    record
                        .set_info(&header, END, Values::None)
                        .map_err(|_| PyValueError::new_err("Unable to delete END"))?;
                }
                return Ok(());
            }
            if declared.is_none() {
                let line = b"##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">";
                let _ = header.append(line);
            }
            record.end()
        };
        let key = PyString::new(py, "END");
        set_info(slf, key.as_any(), PyInt::new(py, end).as_any())
    }

    fn set_alleles(slf: &Bound<'_, Self>, alleles: &[Option<Vec<u8>>]) -> PyResult<()> {
        if alleles.len() < 2 {
            return Err(PyValueError::new_err("Must set at least 2 alleles"));
        }
        if has_empty(alleles) {
            return Err(PyValueError::new_err("Cannot set allele to null"));
        }
        let alleles = alleles.iter().enumerate().map(|(i, allele)| {
            allele.as_deref().ok_or_else(|| {
                PyTypeError::new_err(format!(
                    "sequence item {i}: expected a bytes-like object, NoneType found"
                ))
            })
        });
        let alleles = alleles.collect::<PyResult<Vec<_>>>()?;
        {
            let mut this = slf.try_borrow_mut()?;
            let this = &mut *this;
            let header = this.header.get().lock(slf.py());
            let record = &mut this.record;
            let rlen = record.rlen;
            // A comma separates alleles, here too.
            let joined = alleles.join(&b',');
            let split: Vec<&[u8]> = joined.split(|c| *c == b',').collect();
            record.set_alleles(&header, &split);
            // The length of a symbolic allele cannot be told from its name.
            record.rlen = if has_symbolic_allele(record) {
                rlen
            } else {
                alleles[0].len() as i64
            };
        }
        Self::sync_end(slf)
    }

    fn own_alleles(slf: &Bound<'_, Self>) -> PyResult<Vec<Option<Vec<u8>>>> {
        let this = Self::read(slf, record::STR)?;
        let alleles = this.record.alleles().map(|a| Some(a.to_vec())).collect();
        Ok(alleles)
    }

    pub(super) fn set_contig(&mut self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let id = self.header.get().lock(py).contigs.id(&bytes_of(value)?);
        if id < 0 {
            return Err(PyValueError::new_err("Invalid chromosome/contig"));
        }
        self.record.rid = id;
        Ok(())
    }
}

/// A coordinate given by Python; `name` starts the message.
pub(super) fn coordinate(name: &str, value: &Bound<'_, PyAny>) -> PyResult<i64> {
    let value: i32 = c_int(value, "int")?;
    if value < 0 {
        return Err(PyValueError::new_err(format!(
            "{name} coordinate must be non-negative"
        )));
    }
    Ok(i64::from(value))
}

fn list_of_bytes(values: &Bound<'_, PyAny>) -> PyResult<Vec<Option<Vec<u8>>>> {
    let bytes = |value: Bound<'_, PyAny>| match value.is_none() {
        true => Ok(None),
        false => Ok(Some(bytes_of(&value)?.to_vec())),
    };
    values.try_iter()?.map(|value| bytes(value?)).collect()
}

fn has_empty(alleles: &[Option<Vec<u8>>]) -> bool {
    alleles
        .iter()
        .any(|a| a.as_ref().is_some_and(Vec::is_empty))
}

/// `dict` of a view, for comparisons.
pub(super) fn to_dict<'py>(view: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyDict>> {
    let out = PyDict::new(view.py());
    for key in view.call_method0("keys")?.try_iter()? {
        let key = key?;
        out.set_item(&key, view.get_item(&key)?)?;
    }
    Ok(out)
}

no_deleter!(VariantRecord {
    rid => delete_rid,
    chrom => delete_chrom,
    contig => delete_contig,
    pos => delete_pos,
    start => delete_start,
    stop => delete_stop,
    rlen => delete_rlen,
    qual => delete_qual,
    id => delete_id,
    r#ref => delete_ref,
    alleles => delete_alleles,
    alts => delete_alts,
});

#[pymethods]
impl VariantRecord {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    /// Return a copy of this :class:`VariantRecord` object.
    fn copy(&mut self, py: Python<'_>) -> Self {
        Self::wrap(self.header.clone_ref(py), self.record.duplicate())
    }

    /// Set the header for this :class:`VariantRecord` to a different
    /// :class:`VariantHeader`, with the same number of samples.
    fn translate(&mut self, py: Python<'_>, dst_header: &Bound<'_, PyAny>) -> PyResult<()> {
        let target = typed_argument::<VariantHeader>("dst_header", dst_header)?
            .ok_or_else(|| PyValueError::new_err("dst_header must not be None"))?;
        if self.header.is(target) {
            return Ok(());
        }
        let samples = target.get().lock(py).samples().len();
        if self.record.n_sample != samples {
            return Err(PyValueError::new_err(format!(
                "Cannot translate record.  Number of samples does not match header ({} vs {samples})",
                self.record.n_sample
            )));
        }
        let record = &mut self.record;
        // A record with errors is left as it was, after a message.
        let _ = self
            .header
            .get()
            .with_other(py, target.get(), |from, to| record.translate(from, to));
        self.header = target.clone().unbind();
        Ok(())
    }

    /// The internal reference ID number for :attr:`chrom`.
    #[getter]
    fn rid(&self) -> i32 {
        self.record.rid
    }

    #[setter]
    fn set_rid(&mut self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value: i32 = c_int(value, "int")?;
        if self.header.get().lock(py).contigs.get(value).is_none() {
            return Err(PyValueError::new_err("Invalid reference ID"));
        }
        self.record.rid = value;
        Ok(())
    }

    /// The chromosome/contig name (same as :attr:`contig`).
    #[getter]
    fn chrom<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let header = self.header.get().lock(py);
        match self.record.contig(&header) {
            Some(contig) => name(py, contig),
            None => Err(PyValueError::new_err("Invalid header")),
        }
    }

    #[setter]
    fn set_chrom(&mut self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_contig(py, value)
    }

    /// The chromosome/contig name (same as :attr:`chrom`).
    #[getter]
    fn contig<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        self.chrom(py)
    }

    #[setter(contig)]
    fn contig_setter(&mut self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_contig(py, value)
    }

    /// The record start position on :attr:`chrom` (1-based inclusive).
    #[getter]
    fn pos(&self) -> i64 {
        self.record.pos + 1
    }

    #[setter]
    fn set_pos(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value: i32 = c_int(value, "int")?;
        if value < 1 {
            return Err(PyValueError::new_err("Position must be positive"));
        }
        slf.try_borrow_mut()?.record.pos = i64::from(value) - 1;
        Self::sync_end(slf)
    }

    /// The record start position on :attr:`chrom` (0-based inclusive).
    #[getter]
    fn start(&self) -> i64 {
        self.record.pos
    }

    #[setter]
    fn set_start(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value = coordinate("Start", value)?;
        slf.try_borrow_mut()?.record.pos = value;
        Self::sync_end(slf)
    }

    /// The record stop position on :attr:`chrom` (0-based exclusive).
    #[getter]
    fn stop(&self) -> i64 {
        self.record.end()
    }

    #[setter]
    fn set_stop(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value = coordinate("Stop", value)?;
        {
            let mut this = slf.try_borrow_mut()?;
            this.record.rlen = value - this.record.pos;
        }
        Self::sync_end(slf)
    }

    /// The record length on the reference (:attr:`stop` - :attr:`start`).
    #[getter]
    fn rlen(&self) -> i64 {
        self.record.rlen
    }

    #[setter]
    fn set_rlen(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value: i32 = c_int(value, "int")?;
        slf.try_borrow_mut()?.record.rlen = i64::from(value);
        Self::sync_end(slf)
    }

    /// The Phred-scaled quality score, or None if not available.
    #[getter]
    fn qual(&self) -> Option<f64> {
        let qual = self.record.qual;
        (qual.to_bits() != FLOAT_MISSING).then_some(f64::from(qual))
    }

    #[setter]
    pub(super) fn set_qual(&mut self, value: Option<f64>) {
        self.record.qual = value.map_or(f32::from_bits(FLOAT_MISSING), |v| v as f32);
    }

    /// The variant record identifier, or None if not available.
    #[getter]
    fn id<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyString>>> {
        let this = Self::read(slf, record::STR)?;
        match this.record.id() {
            b"." => Ok(None),
            id => text(slf.py(), id).map(Some),
        }
    }

    #[setter]
    pub(super) fn set_id(&mut self, value: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let id = value.map(bytes_of).transpose()?;
        self.record.set_id(id.as_deref());
        Ok(())
    }

    /// The reference allele.
    #[getter]
    fn r#ref<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyString>>> {
        let this = Self::read(slf, record::STR)?;
        if this.record.n_allele() == 0 {
            return Ok(None);
        }
        text(slf.py(), this.record.allele(0)).map(Some)
    }

    #[setter(r#ref)]
    fn set_ref(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        if !value.is_truthy()? {
            return Err(PyValueError::new_err(
                "The reference allele must not be null",
            ));
        }
        let value = Some(bytes_of(value)?.to_vec());
        let mut alleles = Self::own_alleles(slf)?;
        if alleles.is_empty() {
            alleles = vec![value, Some(b"<NON_REF>".to_vec())];
        } else {
            alleles[0] = value;
        }
        Self::set_alleles(slf, &alleles)?;
        // Writing END made the record as long as its new reference: END follows.
        Self::sync_end(slf)
    }

    /// The reference allele followed by all alternate alleles, or None if not present.
    #[getter]
    fn alleles<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyTuple>>> {
        let py = slf.py();
        let this = Self::read(slf, record::STR)?;
        if this.record.n_allele() == 0 {
            return Ok(None);
        }
        let alleles = this.record.alleles().map(|a| text(py, a));
        PyTuple::new(py, alleles.collect::<PyResult<Vec<_>>>()?).map(Some)
    }

    #[setter(alleles)]
    pub(super) fn alleles_setter(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        Self::set_alleles(slf, &list_of_bytes(value)?)
    }

    /// The alternate alleles, or None if not present.
    #[getter]
    fn alts<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyTuple>>> {
        let py = slf.py();
        let this = Self::read(slf, record::STR)?;
        if this.record.n_allele() < 2 {
            return Ok(None);
        }
        let alts = this.record.alleles().skip(1).map(|a| text(py, a));
        PyTuple::new(py, alts.collect::<PyResult<Vec<_>>>()?).map(Some)
    }

    #[setter]
    fn set_alts(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let alts = list_of_bytes(value)?;
        if has_empty(&alts) {
            return Err(PyValueError::new_err("Cannot set alternate allele to null"));
        }
        let mut alleles = Self::own_alleles(slf)?;
        alleles.resize(1, Some(b".".to_vec()));
        alleles.extend(alts);
        Self::set_alleles(slf, &alleles)
    }

    /// VariantRecordFilter : The FILTER column, as a mapping of the names of
    /// the filters (or their indices) to :class:`VariantMetadata`.
    #[getter]
    fn filter(slf: &Bound<'_, Self>) -> PyResult<VariantRecordFilter> {
        drop(Self::read(slf, record::FLT)?);
        Ok(VariantRecordFilter {
            record: slf.clone().unbind(),
        })
    }

    /// VariantRecordInfo : The INFO column, as a mapping of the names of the
    /// fields to their values.
    #[getter]
    fn info(slf: Py<Self>) -> VariantRecordInfo {
        VariantRecordInfo { record: slf }
    }

    /// VariantRecordFormat : The FORMAT column, as a mapping of the names of
    /// the fields to :class:`VariantMetadata`.
    #[getter]
    fn format(slf: Py<Self>) -> VariantRecordFormat {
        VariantRecordFormat { record: slf }
    }

    /// VariantRecordSamples : The genotype columns, as a mapping of the names
    /// of the samples (or their indices) to :class:`VariantRecordSample`.
    #[getter]
    fn samples(slf: Py<Self>) -> VariantRecordSamples {
        VariantRecordSamples { record: slf }
    }

    /// A tuple of variant types corresponding to the :attr:`alleles` attribute.
    ///
    /// Types are one of: "REF", "SNP", "MNP", "INDEL", "BND", "OVERLAP", and "OTHER".
    #[getter]
    fn alleles_variant_types<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyTuple>> {
        let this = Self::read(slf, record::STR)?;
        let types = this.record.variants().map(|variant| match variant {
            Variant::Ref => "REF",
            Variant::Snp => "SNP",
            Variant::Mnp => "MNP",
            Variant::Indel => "INDEL",
            Variant::Breakend => "BND",
            Variant::Overlap => "OVERLAP",
            Variant::Other => "OTHER",
        });
        PyTuple::new(slf.py(), types.collect::<Vec<_>>())
    }

    fn __richcmp__<'py>(
        slf: &Bound<'py, Self>,
        other: &Bound<'py, PyAny>,
        op: CompareOp,
    ) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let other = same_type::<Self>(other)?;
        let equal = match op {
            CompareOp::Eq => true,
            CompareOp::Ne => false,
            _ => return Ok(py.NotImplemented()),
        };
        let same = slf.is(other) || {
            let same = {
                let a = Self::read(slf, record::STR)?;
                let b = Self::read(other, record::STR)?;
                let (a, b) = (&a.record, &b.record);
                a.pos == b.pos
                    && a.rlen == b.rlen
                    && (a.qual == b.qual
                        || a.qual.to_bits() == FLOAT_MISSING && b.qual.to_bits() == FLOAT_MISSING)
                    && a.n_sample == b.n_sample
                    && a.n_allele() == b.n_allele()
            };
            let mut same = same;
            for attribute in ["contig", "alleles", "id", "info", "filter", "samples"] {
                same = same && slf.getattr(attribute)?.eq(other.getattr(attribute)?)?;
            }
            same
        };
        Ok(pyo3::types::PyBool::new(py, same == equal)
            .to_owned()
            .into_any()
            .unbind())
    }

    fn __str__<'py>(&mut self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let mut out = Vec::new();
        let written = {
            let header = self.header.get().lock(py);
            self.record.write_line(&header, &mut out)
        };
        written.map_err(|_| PyValueError::new_err("vcf_format failed"))?;
        text(py, &out)
    }
}

/// FILTER column data for a :class:`VariantRecord` object, as a mapping of the
/// names of the filters (or their indices) to :class:`VariantMetadata`.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantRecordFilter {
    record: Py<VariantRecord>,
}

impl VariantRecordFilter {
    fn read<'py>(&self, py: Python<'py>) -> PyResult<PyRef<'py, VariantRecord>> {
        VariantRecord::read(self.record.bind(py), record::FLT)
    }

    fn names(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let this = self.read(py)?;
        let header = this.header.get().lock(py);
        let filters = this.record.filters().iter();
        filters
            .map(|id| match header.ids.get(*id) {
                Some(e) => Ok(name(py, &e.name)?.into_any().unbind()),
                None => Ok(py.None()),
            })
            .collect()
    }

    /// Number of a filter of the record, given by name or index.
    fn find(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<i32> {
        let this = self.read(py)?;
        if key.is_instance_of::<PyInt>() {
            let index: i32 = c_int(key, "int")?;
            let id = usize::try_from(index)
                .ok()
                .and_then(|i| this.record.filters().get(i));
            return id
                .copied()
                .ok_or_else(|| PyIndexError::new_err("Invalid filter index"));
        }
        let key = passed(key);
        let bytes = bytes_of(&key)?;
        let header = this.header.get().lock(py);
        let id = record::filter_id(&header, &bytes);
        let found = id.filter(|id| has_filter(&this.record, *id));
        drop(header);
        found.ok_or_else(|| unknown_key("Invalid filter", &key))
    }
}

/// `.` stands for `PASS`.
fn passed<'py>(key: &Bound<'py, PyAny>) -> Bound<'py, PyAny> {
    if key.eq(".").unwrap_or(false) {
        PyString::new(key.py(), "PASS").into_any()
    } else {
        key.clone()
    }
}

/// `bcf_has_filter`: a record without any filter has `PASS`.
fn has_filter(record: &Record, id: i32) -> bool {
    let filters = record.filters();
    filters.contains(&id) || (id == 0 && filters.is_empty())
}

#[pymethods]
impl VariantRecordFilter {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        Ok(self.read(py)?.record.filters().len())
    }

    fn __bool__(&self, py: Python<'_>) -> PyResult<bool> {
        Ok(self.__len__(py)? != 0)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<VariantMetadata> {
        let id = self.find(py, key)?;
        let header = self.record.bind(py).try_borrow()?.header.clone_ref(py);
        if id < 0 || id as usize >= header.get().lock(py).ids.len() {
            return Err(PyValueError::new_err("Invalid metadata ID"));
        }
        Ok(VariantMetadata::wrap(header, FILTER, id))
    }

    /// Add a filter, that the header must declare. "." stands for "PASS".
    fn add(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let key = passed(key);
        let bytes = bytes_of(&key)?;
        let mut this = self.record.bind(py).try_borrow_mut()?;
        let id = record::filter_id(&this.header.get().lock(py), &bytes);
        let id = id.ok_or_else(|| unknown_key("Invalid filter", &key))?;
        this.record.add_filter(id);
        Ok(())
    }

    fn __delitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let id = self.find(py, key)?;
        let mut this = self.record.bind(py).try_borrow_mut()?;
        this.record.remove_filter(id);
        Ok(())
    }

    /// Clear all FILTER column data for this record.
    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        let mut this = self.record.bind(py).try_borrow_mut()?;
        this.record.set_filters(&[]);
        Ok(())
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        let mut bytes = bytes_of(key)?;
        if *bytes == *b"." {
            bytes = Name::Own(b"PASS".to_vec());
        }
        let this = self.read(py)?;
        let header = this.header.get().lock(py);
        let id = record::filter_id(&header, &bytes);
        Ok(id.is_some_and(|id| has_filter(&this.record, id)))
    }

    fn __richcmp__<'py>(
        slf: &Bound<'py, Self>,
        other: &Bound<'py, PyAny>,
        op: CompareOp,
    ) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let other = same_type::<Self>(other)?;
        let equal = match op {
            CompareOp::Eq => true,
            CompareOp::Ne => false,
            _ => return Ok(py.NotImplemented()),
        };
        let a = PyList::new(py, slf.get().names(py)?)?;
        let b = PyList::new(py, other.get().names(py)?)?;
        bool_object(py, a.eq(b)? == equal)
    }
}
mapping!(
    VariantRecordFilter,
    "filters of this record",
    ":class:`VariantMetadata` objects of the filters",
    "(filter, :class:`VariantMetadata`)"
);
reversible!(VariantRecordFilter);
unhashable!(VariantRecordFilter);

pub(super) fn bool_object(py: Python<'_>, value: bool) -> PyResult<Py<PyAny>> {
    Ok(pyo3::types::PyBool::new(py, value)
        .to_owned()
        .into_any()
        .unbind())
}

/// FORMAT fields of a :class:`VariantRecord` object, as a mapping of their
/// names to :class:`VariantMetadata`.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantRecordFormat {
    record: Py<VariantRecord>,
}

/// Names of the FORMAT fields of a record.
pub(super) fn format_names(py: Python<'_>, record: &Py<VariantRecord>) -> PyResult<Vec<Py<PyAny>>> {
    let this = VariantRecord::read(record.bind(py), record::FMT)?;
    let header = this.header.get().lock(py);
    let formats = this.record.formats().iter().filter(|f| f.present);
    formats
        .map(|f| match header.ids.get(f.id) {
            Some(e) => Ok(name(py, &e.name)?.into_any().unbind()),
            None => Ok(py.None()),
        })
        .collect()
}

/// Place of a FORMAT field in the record, if it is there.
pub(super) fn find_format(record: &Record, header: &Header, name: &[u8]) -> Option<usize> {
    let entry = header.ids.find(name).filter(|e| e.has(FORMAT))?;
    let found = record.find_format(entry.id as i32)?;
    Some(found).filter(|i| record.formats()[*i].present)
}

impl VariantRecordFormat {
    fn names(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        format_names(py, &self.record)
    }

    fn find(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Option<i32>> {
        let bytes = bytes_of(key)?;
        let this = VariantRecord::read(self.record.bind(py), record::FMT)?;
        let header = this.header.get().lock(py);
        let found = find_format(&this.record, &header, &bytes);
        Ok(found.map(|i| this.record.formats()[i].id))
    }

    fn remove(&self, py: Python<'_>, ids: &[i32]) -> PyResult<()> {
        let mut this = self.record.bind(py).try_borrow_mut()?;
        let this = &mut *this;
        let header = this.header.get().lock(py);
        for id in ids {
            this.record.remove_format(&header, *id);
        }
        Ok(())
    }
}

#[pymethods]
impl VariantRecordFormat {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let this = VariantRecord::read(self.record.bind(py), record::FMT)?;
        Ok(this.record.formats().iter().filter(|f| f.present).count())
    }

    fn __bool__(&self, py: Python<'_>) -> PyResult<bool> {
        Ok(self.__len__(py)? != 0)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<VariantMetadata> {
        let id = self.find(py, key)?;
        let id = id.ok_or_else(|| unknown_key("Unknown format", key))?;
        let header = self.record.bind(py).try_borrow()?.header.clone_ref(py);
        Ok(VariantMetadata::wrap(header, FORMAT, id))
    }

    fn __delitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let id = self.find(py, key)?;
        let id = id.ok_or_else(|| unknown_key("Unknown format", key))?;
        self.remove(py, &[id])
    }

    /// Clear the FORMAT fields of all samples.
    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        let ids: Vec<i32> = {
            let this = VariantRecord::read(self.record.bind(py), record::FMT)?;
            this.record.formats().iter().map(|f| f.id).collect()
        };
        self.remove(py, &ids)
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        Ok(self.find(py, key)?.is_some())
    }
}
mapping!(
    VariantRecordFormat,
    "names of the FORMAT fields",
    ":class:`VariantMetadata` objects of the FORMAT fields",
    "(name, :class:`VariantMetadata`)"
);

/// INFO column data of a :class:`VariantRecord` object, as a mapping of the
/// names of the fields to their values.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantRecordInfo {
    pub(super) record: Py<VariantRecord>,
}

/// An INFO field found by name.
struct Found {
    field: Field,
    /// Place in the record, the removed fields included.
    at: Option<usize>,
    count: PyResult<Count>,
}

impl Found {
    fn present<'a>(&self, record: &'a Record) -> Option<&'a Info> {
        self.at.map(|i| &record.info()[i]).filter(|i| i.present)
    }
}

fn reserved() -> PyErr {
    PyKeyError::new_err("END is a reserved attribute; access is via record.stop")
}

impl VariantRecordInfo {
    fn read<'py>(&self, py: Python<'py>) -> PyResult<PyRef<'py, VariantRecord>> {
        VariantRecord::read(self.record.bind(py), record::INF)
    }

    /// `None` if the header does not declare the field.
    fn find(this: &VariantRecord, py: Python<'_>, name: &[u8]) -> Option<Found> {
        let header = this.header.get().lock(py);
        let entry = header.ids.find(name).filter(|e| e.has(INFO))?;
        let field = Field::new(entry, INFO);
        Some(Found {
            field,
            at: this.record.find_info(field.id),
            count: Count::of(field, &this.record, &header, None),
        })
    }

    /// Fields to list: `END` is an attribute of the record.
    fn listed(&self, py: Python<'_>) -> PyResult<Vec<usize>> {
        let this = self.read(py)?;
        let header = this.header.get().lock(py);
        let fields = this.record.info().iter().enumerate();
        let is_end = |info: &Info| header.ids.get(info.key).is_some_and(|e| *e.name == *END);
        Ok(fields
            .filter(|(_, info)| info.present && !is_end(info))
            .map(|(i, _)| i)
            .collect())
    }

    fn each<F>(&self, py: Python<'_>, f: F) -> PyResult<Items>
    where
        F: Fn(Python<'_>, &VariantRecord, usize) -> PyResult<Py<PyAny>> + Send + Sync + 'static,
    {
        let fields = self.listed(py)?;
        let record = self.record.clone_ref(py);
        Ok(Items::new(fields.len(), move |py, i| {
            let this = VariantRecord::read(record.bind(py), record::INF)?;
            // Fields may have been removed since the start.
            if this
                .record
                .info()
                .get(fields[i])
                .is_none_or(|info| !info.present)
            {
                return Ok(None);
            }
            f(py, &this, fields[i]).map(Some)
        }))
    }

    /// `update`, which ignores `END`.
    pub(super) fn update_from<'py>(
        &self,
        items: Option<Bound<'py, PyAny>>,
        kwargs: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<()> {
        update(items, kwargs, |key, value| {
            let end = intern!(key.py(), "END");
            if key.is(end) || key.eq(end).unwrap_or(false) {
                return Ok(());
            }
            set_info(self.record.bind(key.py()), key, value)
        })
    }

    fn remove(&self, py: Python<'_>, name: &[u8]) -> PyResult<()> {
        let mut this = self.record.bind(py).try_borrow_mut()?;
        let this = &mut *this;
        let header = this.header.get().lock(py);
        this.record
            .set_info(&header, name, Values::None)
            .map_err(|_| PyValueError::new_err("Unable to delete INFO"))
    }
}

fn key_at(py: Python<'_>, this: &VariantRecord, i: usize) -> PyResult<Py<PyAny>> {
    let header = this.header.get().lock(py);
    match header.ids.get(this.record.info()[i].key) {
        Some(e) => Ok(name(py, &e.name)?.into_any().unbind()),
        None => Ok(py.None()),
    }
}

fn value_at(py: Python<'_>, this: &VariantRecord, i: usize) -> PyResult<Py<PyAny>> {
    let info = &this.record.info()[i];
    let (field, count) = {
        let header = this.header.get().lock(py);
        let field = Field::get(&header, INFO, info.key)?;
        (field, Count::of(field, &this.record, &header, None)?)
    };
    values::info_value(py, &this.record, info, field, count)
}

fn pair_at(py: Python<'_>, this: &VariantRecord, i: usize) -> PyResult<Py<PyAny>> {
    let value = value_at(py, this, i)?;
    let pair = (key_at(py, this, i)?, value);
    Ok(pair.into_pyobject(py)?.into_any().unbind())
}

#[pymethods]
impl VariantRecordInfo {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        Ok(self.listed(py)?.len())
    }

    fn __bool__(&self, py: Python<'_>) -> PyResult<bool> {
        Ok(self.__len__(py)? != 0)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        let bytes = bytes_of(key)?;
        if *bytes == *END {
            return Err(reserved());
        }
        let this = self.read(py)?;
        let found =
            Self::find(&this, py, &bytes).ok_or_else(|| unknown_key("Unknown INFO field", key))?;
        let info = found.present(&this.record);
        // A flag that is absent is False.
        if found.field.kind == HT_FLAG {
            return bool_object(py, info.is_some());
        }
        let info = info.ok_or_else(|| unknown_key("Invalid INFO field", key))?;
        values::info_value(py, &this.record, info, found.field, found.count?)
    }

    fn __setitem__(&self, key: &Bound<'_, PyAny>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        if *bytes_of(key)? == *END {
            return Err(reserved());
        }
        set_info(self.record.bind(key.py()), key, value)
    }

    fn __delitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let bytes = bytes_of(key)?;
        if *bytes == *END {
            return Err(reserved());
        }
        let present = {
            let this = self.read(py)?;
            let found = Self::find(&this, py, &bytes);
            let found = found.ok_or_else(|| unknown_key("Unknown INFO field", key))?;
            let present = found.present(&this.record).is_some();
            if !present && found.field.kind != HT_FLAG {
                return Err(unknown_key("Unknown INFO field", key));
            }
            present
        };
        if present {
            self.remove(py, &bytes)?;
        }
        Ok(())
    }

    /// Clear all INFO column data for this record.
    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        let fields = self.listed(py)?;
        let names: Vec<Box<[u8]>> = {
            let this = self.read(py)?;
            let header = this.header.get().lock(py);
            let ids = fields.iter().map(|i| this.record.info()[*i].key);
            ids.filter_map(|id| header.ids.get(id).map(|e| e.name.clone()))
                .collect()
        };
        names.iter().try_for_each(|name| self.remove(py, name))
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Items> {
        self.each(py, key_at)
    }

    /// Return the value of the field `key`, or `default` if it is not present.
    #[pyo3(signature = (key, default = None))]
    fn get(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Option<Py<PyAny>>> {
        let bytes = bytes_of(key)?;
        if *bytes == *END {
            return Ok(default);
        }
        let this = self.read(py)?;
        let found = Self::find(&this, py, &bytes);
        let found = found.ok_or_else(|| PyValueError::new_err("Invalid header"))?;
        match found.present(&this.record) {
            info if found.field.kind == HT_FLAG => bool_object(py, info.is_some()).map(Some),
            None => Ok(default),
            Some(info) => {
                values::info_value(py, &this.record, info, found.field, found.count?).map(Some)
            }
        }
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        let bytes = bytes_of(key)?;
        if *bytes == *END {
            return Ok(false);
        }
        let this = self.read(py)?;
        let found = Self::find(&this, py, &bytes);
        Ok(found.is_some_and(|found| found.present(&this.record).is_some()))
    }

    /// Return an iterator over the names of the fields.
    fn iterkeys(&self, py: Python<'_>) -> PyResult<Items> {
        self.each(py, key_at)
    }

    /// Return an iterator over the values of the fields.
    fn itervalues(&self, py: Python<'_>) -> PyResult<Items> {
        self.each(py, value_at)
    }

    /// Return an iterator over the (name, value) pairs.
    fn iteritems(&self, py: Python<'_>) -> PyResult<Items> {
        self.each(py, pair_at)
    }

    /// Return a list of the names of the fields.
    fn keys(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.each(py, key_at)?.list(py)
    }

    /// Return a list of the values of the fields.
    fn values(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.each(py, value_at)?.list(py)
    }

    /// Return a list of the (name, value) pairs.
    fn items(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.each(py, pair_at)?.list(py)
    }

    /// Update the fields from a mapping or from `(name, value)` pairs, then
    /// from the keyword arguments. ``END`` is ignored.
    #[pyo3(
        signature = (items = Default::Nothing, **kwargs),
        text_signature = "($self, items=None, **kwargs)"
    )]
    fn update(
        slf: &Bound<'_, Self>,
        items: Default,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        slf.get().update_from(items.given(slf.py()), kwargs)
    }

    /// Remove the field `key` and return its value. Without it, return
    /// `default` if it is given, or raise KeyError.
    #[pyo3(signature = (key, default = Default::Nothing))]
    fn pop(&self, py: Python<'_>, key: &Bound<'_, PyAny>, default: Default) -> PyResult<Py<PyAny>> {
        let bytes = bytes_of(key)?;
        let value = {
            let this = self.read(py)?;
            let unknown = || unknown_key("Unknown INFO field", key);
            let Some(found) = Self::find(&this, py, &bytes) else {
                return default.or(unknown());
            };
            match found.present(&this.record) {
                None if found.field.kind == HT_FLAG => return Ok(py.None()),
                None => return default.or(unknown()),
                Some(info) => {
                    values::info_value(py, &this.record, info, found.field, found.count?)?
                }
            }
        };
        self.remove(py, &bytes)?;
        Ok(value)
    }

    fn __richcmp__<'py>(
        slf: &Bound<'py, Self>,
        other: &Bound<'py, PyAny>,
        op: CompareOp,
    ) -> PyResult<Py<PyAny>> {
        let other = same_type::<Self>(other)?;
        let equal = match op {
            CompareOp::Eq => true,
            CompareOp::Ne => false,
            _ => return Ok(slf.py().NotImplemented()),
        };
        let same = to_dict(slf.as_any())?.eq(to_dict(other.as_any())?)?;
        bool_object(slf.py(), same == equal)
    }

    #[classattr]
    #[pyo3(name = "__hash__")]
    fn hash() -> Option<i32> {
        None
    }
}

/// `bcf_info_set_value`
fn set_info(
    slf: &Bound<'_, VariantRecord>,
    key: &Bound<'_, PyAny>,
    value: &Bound<'_, PyAny>,
) -> PyResult<()> {
    let py = slf.py();
    let bytes = bytes_of(key)?;
    let found = VariantRecordInfo::find(&*VariantRecord::read(slf, record::INF)?, py, &bytes);
    let found = found.ok_or_else(|| unknown_key("unknown INFO", key))?;
    let checked = values::check(value, found.field, found.count?)?;
    let mut this = slf.try_borrow_mut()?;
    let this = &mut *this;
    let info = this.record.find_info(found.field.id);
    let array = values::info_array(checked, info.map(|i| &this.record.info()[i]));
    let header = this.header.get().lock(py);
    this.record
        .set_info(&header, &bytes, array.values())
        .map_err(|_| PyValueError::new_err("Unable to update INFO values"))
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<VariantRecord>()?;
    m.add_class::<VariantRecordFilter>()?;
    m.add_class::<VariantRecordFormat>()?;
    m.add_class::<VariantRecordInfo>()
}

copies!(VariantRecordFilter { record | });
copies!(VariantRecordFormat { record | });
copies!(VariantRecordInfo { record | });
