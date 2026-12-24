//! Headers and the views of their lines.

use super::{
    bytes_of, c_int, contains, copies, mapping, mutable, name, not_from_python,
    record::{coordinate, VariantRecord, VariantRecordInfo},
    reversible,
    sample::VariantRecordSamples,
    text, typed_argument, unknown_key, unpack_pair, update as update_from, Default, Items,
};
use crate::hts::vcf::{
    header::{Entry, Field},
    Header, Hrec, Record, CONTIG, FILTER, FORMAT, GENERIC, INFO, VL_FIXED, VL_VAR,
};
use pyo3::{
    exceptions::{PyAssertionError, PyIndexError, PyKeyError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    sync::{MutexExt, PyOnceLock},
    types::{PyBytes, PyDict, PyInt, PyString, PyTuple, PyType},
};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

const KINDS: [&str; 6] = [
    "FILTER",
    "INFO",
    "FORMAT",
    "CONTIG",
    "STRUCTURED",
    "GENERIC",
];
const VALUE_TYPES: [&str; 4] = ["Flag", "Integer", "Float", "String"];

/// Header information for a :class:`VariantFile` object.
///
/// The VCF header contains metadata lines that define the structure of the
/// file: the format version, the FILTER, INFO, ALT and FORMAT definitions, the
/// contigs and the names of the samples.
#[pyclass(module = "rubam.compat.pysam.libcbcf", subclass, frozen)]
pub(crate) struct VariantHeader {
    inner: Mutex<Header>,
}

impl VariantHeader {
    pub(super) fn wrap(header: Header) -> Self {
        Self {
            inner: Mutex::new(header),
        }
    }

    /// Locks the header. No Python code may run until it is released.
    pub(super) fn lock<'a>(&'a self, py: Python<'a>) -> MutexGuard<'a, Header> {
        self.inner
            .lock_py_attached(py)
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// The same, from a thread that has released the interpreter.
    pub(super) fn lock_detached(&self) -> MutexGuard<'_, Header> {
        self.inner.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Runs `f` on two different headers, always locked in the same order.
    pub(super) fn with_other<T>(
        &self,
        py: Python<'_>,
        other: &Self,
        f: impl FnOnce(&mut Header, &mut Header) -> T,
    ) -> T {
        if std::ptr::from_ref(self) < std::ptr::from_ref(other) {
            let mut a = self.lock(py);
            f(&mut a, &mut other.lock(py))
        } else {
            let mut b = other.lock(py);
            f(&mut self.lock(py), &mut b)
        }
    }
}

/// Class of the values that are written without quotes.
fn unquoted(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    static CLASS: PyOnceLock<Py<PyType>> = PyOnceLock::new();
    CLASS.import(py, "rubam.compat.pysam.utils", "unquoted_str")
}

/// A pair of `add_meta`, `(key, value)`.
fn field_of(pair: &Bound<'_, PyAny>) -> PyResult<(Vec<u8>, Vec<u8>, bool)> {
    let (key, value) = unpack_pair(pair)?;
    let plain = ["ID", "Number", "Type"];
    let mut quote = !value.is_instance(unquoted(pair.py())?)?;
    for name in plain {
        quote = quote && !key.eq(name)?;
    }
    let key = bytes_of(&key)?.to_vec();
    let value = bytes_of(value.str()?.as_any())?.to_vec();
    Ok((key, value, quote))
}

impl VariantHeader {
    /// Adds a line. One that cannot be added is dropped, as by pysam.
    fn add(&self, py: Python<'_>, line: Hrec) {
        let mut header = self.lock(py);
        let _ = header.add(line);
        header.linked = true;
    }
}

#[pymethods]
impl VariantHeader {
    // Subclasses may have arguments of their own.
    #[new]
    #[classmethod]
    #[pyo3(signature = (*args, **kwargs), text_signature = "()")]
    fn new(
        class: &Bound<'_, PyType>,
        args: &Bound<'_, PyTuple>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let given = args.len() + kwargs.map_or(0, |kwargs| kwargs.len());
        if given > 0 && class.is(class.py().get_type::<Self>()) {
            return Err(PyTypeError::new_err(format!(
                "VariantHeader() takes no arguments ({given} given)"
            )));
        }
        Ok(Self::wrap(Header::new()))
    }

    fn __bool__(&self) -> bool {
        true
    }

    /// Return a copy of this :class:`VariantHeader` object.
    pub(super) fn copy(&self, py: Python<'_>) -> PyResult<Self> {
        let copy = self.lock(py).duplicate();
        copy.map(Self::wrap)
            .map_err(|_| PyValueError::new_err("Cannot create VariantHeader"))
    }

    /// Merge another :class:`VariantHeader` into this header.
    #[pyo3(signature = (header))]
    fn merge(slf: &Bound<'_, Self>, header: &Bound<'_, PyAny>) -> PyResult<()> {
        let header = typed_argument::<Self>("header", header)?
            .ok_or_else(|| PyValueError::new_err("Header must not be None"))?;
        if !slf.is(header) {
            // As in pysam, a line that cannot be added stops the merge in silence.
            let _ = slf
                .get()
                .with_other(slf.py(), header.get(), |this, other| this.merge(other));
        }
        Ok(())
    }

    /// Count of the numbers given to contigs, some of which may have no name.
    fn _contig_count(&self, py: Python<'_>) -> usize {
        self.lock(py).contigs.len()
    }

    fn _contig_name<'py>(
        &self,
        py: Python<'py>,
        id: i32,
    ) -> PyResult<Option<Bound<'py, PyString>>> {
        let header = self.lock(py);
        let contig = header.contigs.get(id);
        contig.map(|contig| text(py, &contig.name)).transpose()
    }

    /// str or None : The content of the ``##fileformat`` line (e.g., "VCFv4.5").
    #[getter]
    fn version<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        text(py, self.lock(py).version_text())
    }

    /// VariantHeaderSamples : The names of the samples, as a sequence.
    #[getter]
    fn samples(slf: Py<Self>) -> VariantHeaderSamples {
        VariantHeaderSamples { header: slf }
    }

    /// VariantHeaderRecords : All the header's metadata lines, as a sequence
    /// of :class:`VariantHeaderRecord`.
    #[getter]
    fn records(slf: Py<Self>) -> VariantHeaderRecords {
        VariantHeaderRecords { header: slf }
    }

    /// VariantHeaderContigs : The ``##contig`` lines, as a mapping of their
    /// names or indices to :class:`VariantContig`.
    #[getter]
    fn contigs(slf: Py<Self>) -> VariantHeaderContigs {
        VariantHeaderContigs { header: slf }
    }

    /// VariantHeaderMetadata : The ``##FILTER`` lines, as a mapping of their
    /// names to :class:`VariantMetadata`.
    #[getter]
    fn filters(slf: Py<Self>) -> VariantHeaderMetadata {
        VariantHeaderMetadata {
            header: slf,
            column: FILTER,
        }
    }

    /// VariantHeaderMetadata : The ``##INFO`` lines, as a mapping of their
    /// names to :class:`VariantMetadata`.
    #[getter]
    fn info(slf: Py<Self>) -> VariantHeaderMetadata {
        VariantHeaderMetadata {
            header: slf,
            column: INFO,
        }
    }

    /// VariantHeaderMetadata : The ``##FORMAT`` lines, as a mapping of their
    /// names to :class:`VariantMetadata`.
    #[getter]
    fn formats(slf: Py<Self>) -> VariantHeaderMetadata {
        VariantHeaderMetadata {
            header: slf,
            column: FORMAT,
        }
    }

    /// dict[str, VariantHeaderRecord] : The ``##ALT`` lines by ID. It is a
    /// copy: changing it does not change the header.
    #[getter]
    fn alts<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyDict>> {
        let py = slf.py();
        let lines = slf.get().lock(py).lines().to_vec();
        let out = PyDict::new(py);
        for line in lines {
            if text(py, &line.key)?.to_cow()?.eq_ignore_ascii_case("ALT") {
                let id = line.fields.iter().find(|(k, _)| k == b"ID");
                let id = id.ok_or_else(|| PyKeyError::new_err("Cannot find metadata key"))?;
                let id = text(py, &id.1)?;
                out.set_item(id, VariantHeaderRecord::wrap(slf, line.clone()))?;
            }
        }
        Ok(out)
    }

    fn _subset_samples(&self, py: Python<'_>, include_samples: &Bound<'_, PyAny>) -> PyResult<()> {
        let wanted = pyo3::types::PySet::empty(py)?;
        for sample in include_samples.try_iter()? {
            wanted.add(sample?)?;
        }
        let mut found = Vec::new();
        for sample in self.lock(py).samples() {
            found.push(sample.to_vec());
        }
        let mut kept = Vec::new();
        for sample in found {
            if wanted.contains(text(py, &sample)?)? {
                kept.push(sample);
            }
        }
        if kept.len() < wanted.len() {
            return Err(PyValueError::new_err(format!(
                "Missing {} requested samples",
                wanted.len() - kept.len()
            )));
        }
        self.lock(py).select_samples(&kept);
        Ok(())
    }

    fn __str__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let mut out = Vec::new();
        self.lock(py).write(&mut out, false);
        text(py, &out)
    }

    /// Create a new empty :class:`VariantRecord`.
    ///
    /// Parameters
    /// ----------
    /// contig : str, optional
    ///     The contig name for the new record.
    /// start : int
    ///     The 0-based start position of the variant.
    /// stop : int
    ///     The 0-based exclusive end position of the variant.
    /// alleles : tuple, optional
    ///     The alleles for the new record (reference allele first).
    /// id : str, optional
    ///     The variant ID.
    /// qual : float, optional
    ///     The variant quality score.
    /// filter : str or list, optional
    ///     A filter name or list of filter names to apply to the record.
    /// info : dict, optional
    ///     A mapping of INFO field names to values.
    /// samples : list of dict, optional
    ///     A list of mappings of FORMAT field names to values, one per sample.
    #[pyo3(signature = (contig=None, start=Default::Nothing, stop=Default::Nothing, alleles=None, id=None, qual=None, filter=None, info=None, samples=None, **kwargs))]
    #[pyo3(
        text_signature = "($self, contig=None, start=0, stop=0, alleles=None, id=None, qual=None, filter=None, info=None, samples=None, **kwargs)"
    )]
    #[allow(clippy::too_many_arguments)]
    fn new_record<'py>(
        slf: &Bound<'py, Self>,
        contig: Option<&Bound<'py, PyAny>>,
        start: Default,
        stop: Default,
        alleles: Option<&Bound<'py, PyAny>>,
        id: Option<&Bound<'py, PyAny>>,
        qual: Option<&Bound<'py, PyAny>>,
        filter: Option<&Bound<'py, PyAny>>,
        info: Option<&Bound<'py, PyAny>>,
        samples: Option<&Bound<'py, PyAny>>,
        kwargs: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Bound<'py, VariantRecord>> {
        let py = slf.py();
        let count = slf.get().lock(py).samples().len();
        let record = Bound::new(
            py,
            VariantRecord::wrap(slf.clone().unbind(), Record::new(count)),
        )?;
        let any = record.as_any();
        if let Some(contig) = contig {
            record.try_borrow_mut()?.set_contig(py, contig)?;
        }
        // Without alleles nor INFO, there is no END to keep up to date.
        let start = start
            .given(py)
            .map_or(Ok(0), |start| coordinate("Start", &start))?;
        let stop = stop
            .given(py)
            .map_or(Ok(0), |stop| coordinate("Stop", &stop))?;
        {
            let mut this = record.try_borrow_mut()?;
            this.record.pos = start;
            this.record.rlen = stop - start;
            this.set_id(id)?;
            this.set_qual(qual.map(|qual| qual.extract()).transpose()?);
        }
        if let Some(alleles) = alleles {
            VariantRecord::alleles_setter(&record, alleles)?;
        }
        if let Some(filter) = filter {
            let filters = any.getattr(intern!(py, "filter"))?;
            let several = filter.is_instance_of::<pyo3::types::PyList>()
                || filter.is_instance_of::<PyTuple>()
                || filter.is_instance_of::<super::record::VariantRecordFilter>();
            if several {
                for filter in filter.try_iter()? {
                    filters.call_method1(intern!(py, "add"), (filter?,))?;
                }
            } else {
                filters.call_method1(intern!(py, "add"), (filter,))?;
            }
        }
        if let Some(info) = info {
            if info.is_truthy()? {
                let fields = VariantRecordInfo {
                    record: record.clone().unbind(),
                };
                fields.update_from(Some(info.clone()), None)?;
            }
        }
        let update = |i: usize, values: &Bound<'py, PyAny>| -> PyResult<()> {
            let samples = VariantRecordSamples {
                record: record.clone().unbind(),
            };
            let sample = samples.get_at(py, i as i32)?;
            update_from(Some(values.clone()), None, |key, value| {
                sample.__setitem__(key, value)
            })
        };
        if let Some(kwargs) = kwargs.filter(|kwargs| !kwargs.is_empty()) {
            update(0, kwargs)?;
        }
        if let Some(samples) = samples {
            if samples.is_truthy()? {
                for (i, sample) in samples.try_iter()?.enumerate() {
                    update(i, &sample?)?;
                }
            }
        }
        Ok(record)
    }

    /// Add an existing :class:`VariantHeaderRecord` to this header.
    #[pyo3(signature = (record))]
    fn add_record(&self, py: Python<'_>, record: &Bound<'_, PyAny>) -> PyResult<()> {
        let record = typed_argument::<VariantHeaderRecord>("record", record)?;
        let line = record.and_then(|record| record.get().line(py));
        let line = line.ok_or_else(|| PyValueError::new_err("Record must not be None"))?;
        self.add(py, line.duplicate());
        Ok(())
    }

    /// Add a metadata line to this VCF header.
    fn add_line(&self, py: Python<'_>, line: &Bound<'_, PyAny>) -> PyResult<()> {
        let line = bytes_of(line)?;
        let mut header = self.lock(py);
        header
            .append(&line)
            .map_err(|_| PyValueError::new_err("Invalid header line"))?;
        header.linked = true;
        Ok(())
    }

    /// Add a metadata line to this VCF header.
    ///
    /// Parameters
    /// ----------
    /// key : str
    ///     The header line key (e.g. ``"INFO"``, ``"contig"``, ``"custom_key"``).
    /// value : str, optional
    ///     The value for generic (unstructured) ``##custom_key=value`` lines.
    /// items : list of (str, str) pairs, optional
    ///     The key/value pairs of a structured line. Either `value` or `items`
    ///     must be specified, but not both.
    #[pyo3(signature = (key, value = None, items = None))]
    fn add_meta(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
        value: Option<&Bound<'_, PyAny>>,
        items: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        if value.is_some() == items.is_some() {
            return Err(PyValueError::new_err(
                "Either value or items must be specified",
            ));
        }
        let mut line = new_line(&bytes_of(key)?);
        line.value = value.map(|v| bytes_of(v).map(|v| v.to_vec())).transpose()?;
        if let Some(items) = items {
            for pair in items.try_iter()? {
                let (key, value, quote) = field_of(&pair?)?;
                line.push(&key, &value, quote);
            }
        }
        self.add(py, line);
        Ok(())
    }

    /// Add a new sample to this header.
    fn add_sample(&self, py: Python<'_>, name: &Bound<'_, PyAny>) -> PyResult<()> {
        let sample = bytes_of(name)?;
        let added = self.lock(py).add_sample(&sample);
        match (added, name.str()) {
            (Ok(()), _) => Ok(()),
            (_, Ok(name)) => Err(PyValueError::new_err(format!(
                "Duplicated sample name: {name}"
            ))),
            (_, Err(e)) => Err(e),
        }
    }

    /// Add several new samples to this header: each argument is a name, or an
    /// iterable of names.
    #[pyo3(signature = (*args))]
    fn add_samples(&self, py: Python<'_>, args: &Bound<'_, PyTuple>) -> PyResult<()> {
        for arg in args {
            if arg.is_instance_of::<PyString>() {
                self.add_sample(py, &arg)?;
            } else {
                for name in arg.try_iter()? {
                    self.add_sample(py, &name?)?;
                }
            }
        }
        self.lock(py).linked = true;
        Ok(())
    }
}

fn new_line(key: &[u8]) -> Hrec {
    Hrec {
        kind: GENERIC,
        key: key.to_vec(),
        value: None,
        fields: Vec::new(),
    }
}

/// A mapping-like interface to the attributes of a single VCF header line.
///
/// Prefer :class:`VariantMetadata` for the standard fields of FILTER, INFO and
/// FORMAT lines. Use this class for generic (``##key=value``) lines and for the
/// other fields of structured lines.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantHeaderRecord {
    #[pyo3(get)]
    header: Py<VariantHeader>,
    /// `None` once removed.
    line: Mutex<Option<Arc<Hrec>>>,
}

impl VariantHeaderRecord {
    fn wrap(header: &Bound<'_, VariantHeader>, line: Arc<Hrec>) -> Self {
        Self {
            header: header.clone().unbind(),
            line: Mutex::new(Some(line)),
        }
    }

    fn line(&self, _: Python<'_>) -> Option<Arc<Hrec>> {
        self.line
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .clone()
    }

    fn fields(slf: &Bound<'_, Self>, f: fn(Python<'_>, &Field) -> PyResult<Py<PyAny>>) -> Items {
        let line = slf.get().line(slf.py());
        let count = line.as_ref().map_or(0, |line| line.fields.len());
        Items::new(count, move |py, i| {
            line.as_ref().map(|line| f(py, &line.fields[i])).transpose()
        })
    }
}

fn field_key(py: Python<'_>, field: &Field) -> PyResult<Py<PyAny>> {
    Ok(name(py, &field.0)?.into_any().unbind())
}

fn field_value(py: Python<'_>, field: &Field) -> PyResult<Py<PyAny>> {
    Ok(text(py, &field.1)?.into_any().unbind())
}

fn field_pair(py: Python<'_>, field: &Field) -> PyResult<Py<PyAny>> {
    let pair = (name(py, &field.0)?, text(py, &field.1)?);
    Ok(pair.into_pyobject(py)?.into_any().unbind())
}

#[pymethods]
impl VariantHeaderRecord {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    /// str or None : The header type. One of ``FILTER``, ``INFO``, ``FORMAT``,
    /// ``CONTIG``, ``STRUCTURED``, or ``GENERIC``, or None once removed.
    #[getter]
    fn r#type(&self, py: Python<'_>) -> Option<&'static str> {
        self.line(py).map(|line| KINDS[line.kind])
    }

    /// str or None : The part before '=' (e.g., ``FILTER``, ``fileformat``).
    #[getter]
    fn key<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        self.line(py).map(|line| name(py, &line.key)).transpose()
    }

    /// str or None : The value of a generic line, None for structured ones.
    #[getter]
    fn value<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let line = self.line(py);
        let value = line.as_ref().and_then(|line| line.value.as_deref());
        value.map(|value| text(py, value)).transpose()
    }

    /// tuple of 2-tuple of str or None : The (name, value) pairs of this line.
    #[getter]
    fn attrs<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(slf.py(), Self::fields(slf, field_pair).list(slf.py())?)
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        self.line(py).map_or(0, |line| line.fields.len())
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) != 0
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyString>> {
        let line = self.line(py);
        if let Some(line) = line.as_ref().filter(|_| !key.is_none()) {
            let key = bytes_of(key)?;
            if let Some((_, value)) = line.fields.iter().find(|(k, _)| *k == *key) {
                return text(py, value);
            }
        }
        Err(PyKeyError::new_err("Cannot find metadata key"))
    }

    fn __iter__(slf: &Bound<'_, Self>) -> Items {
        Self::fields(slf, field_key)
    }

    /// Return the value of the attribute `key`, or `default` if it is not present.
    #[pyo3(signature = (key, default = None))]
    fn get<'py>(
        &self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
        default: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        match self.__getitem__(py, key) {
            Ok(value) => Ok(Some(value.into_any())),
            Err(e) if e.is_instance_of::<PyKeyError>(py) => Ok(default),
            Err(e) => Err(e),
        }
    }

    /// Return an iterator over the names of the attributes.
    fn iterkeys(slf: &Bound<'_, Self>) -> Items {
        Self::fields(slf, field_key)
    }

    /// Return an iterator over the values of the attributes.
    fn itervalues(slf: &Bound<'_, Self>) -> Items {
        Self::fields(slf, field_value)
    }

    /// Return an iterator over the ``(name, value)`` pairs.
    fn iteritems(slf: &Bound<'_, Self>) -> Items {
        Self::fields(slf, field_pair)
    }

    /// Return a list of the names of the attributes.
    fn keys(slf: &Bound<'_, Self>) -> PyResult<Vec<Py<PyAny>>> {
        Self::fields(slf, field_key).list(slf.py())
    }

    /// Return a list of the ``(name, value)`` pairs.
    fn items(slf: &Bound<'_, Self>) -> PyResult<Vec<Py<PyAny>>> {
        Self::fields(slf, field_pair).list(slf.py())
    }

    /// Return a list of the values of the attributes.
    fn values(slf: &Bound<'_, Self>) -> PyResult<Vec<Py<PyAny>>> {
        Self::fields(slf, field_value).list(slf.py())
    }

    fn __str__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let line = self
            .line(py)
            .ok_or_else(|| PyValueError::new_err("Cannot convert deleted record to str"))?;
        let mut out = Vec::new();
        line.write(&mut out, false);
        text(py, &out)
    }

    /// Remove this record from the VCF header.
    ///
    /// Warning:
    ///   Generic lines are removed with those before them that have the same key,
    ///   and the other lines with all those of the same type.
    fn remove(&self, py: Python<'_>) {
        let line = self
            .line
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .take();
        if let Some(line) = line {
            let mut header = self.header.get().lock(py);
            if line.kind == GENERIC {
                header.remove_generic(&line);
            } else {
                header.remove(line.kind, None);
            }
        }
    }
}
contains!(VariantHeaderRecord);
mutable!(VariantHeaderRecord);

/// A sequence of :class:`VariantHeaderRecord` objects from a
/// :class:`VariantHeader` object.
#[pyclass(module = "rubam.compat.pysam.libcbcf", frozen)]
pub(crate) struct VariantHeaderRecords {
    #[pyo3(get)]
    header: Py<VariantHeader>,
}

#[pymethods]
impl VariantHeaderRecords {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        self.header.get().lock(py).lines().len()
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) != 0
    }

    fn __getitem__(&self, py: Python<'_>, index: i32) -> PyResult<VariantHeaderRecord> {
        let i = usize::try_from(index).ok();
        let line = i.and_then(|i| self.header.get().lock(py).lines().get(i).cloned());
        line.map(|line| VariantHeaderRecord::wrap(self.header.bind(py), line))
            .ok_or_else(|| PyIndexError::new_err("Invalid header record index"))
    }

    fn __iter__(&self, py: Python<'_>) -> Items {
        let lines = self.header.get().lock(py).lines().to_vec();
        let header = self.header.clone_ref(py);
        Items::new(lines.len(), move |py, i| {
            let record = VariantHeaderRecord::wrap(header.bind(py), lines[i].clone());
            Ok(Some(Py::new(py, record)?.into_any()))
        })
    }
}

/// A FILTER, INFO or FORMAT metadata line from a :class:`VariantHeader` object.
///
/// Many of these properties will raise :exc:`ValueError` when the record is
/// invalid, usually due to an invalid header ID number.
#[pyclass(module = "rubam.compat.pysam.libcbcf", frozen)]
pub(crate) struct VariantMetadata {
    #[pyo3(get)]
    header: Py<VariantHeader>,
    column: usize,
    /// int : The metadata **internal** header ID number.
    #[pyo3(get)]
    id: i32,
}

impl VariantMetadata {
    pub(super) fn wrap(header: Py<VariantHeader>, column: usize, id: i32) -> Self {
        Self { header, column, id }
    }

    fn with<T>(&self, py: Python<'_>, f: impl FnOnce(&Entry) -> T) -> PyResult<T> {
        let header = self.header.get().lock(py);
        let entry = header.ids.get(self.id).filter(|e| e.has(self.column));
        entry
            .map(f)
            .ok_or_else(|| PyValueError::new_err("Invalid header ID"))
    }
}

#[pymethods]
impl VariantMetadata {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    /// str : The metadata field name (e.g., "AD").
    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let header = self.header.get().lock(py);
        header
            .ids
            .get(self.id)
            .map(|e| name(py, &e.name))
            .transpose()
    }

    /// int or str or None : The number of values of this field: a number,
    /// ``A``, ``R``, ``G`` or ``.``; None for a FILTER.
    #[getter]
    fn number(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        const LENGTHS: [&str; 5] = ["FIXED", "VARIABLE", "A", "G", "R"];
        let (length, number) = self.with(py, |e| (e.length(self.column), e.number(self.column)))?;
        if self.column == FILTER {
            return Ok(None);
        }
        let value = match length {
            VL_FIXED => return Ok(Some(number.into_pyobject(py)?.into_any().unbind())),
            VL_VAR => ".",
            length => LENGTHS
                .get(length as usize)
                .ok_or_else(|| PyIndexError::new_err("tuple index out of range"))?,
        };
        Ok(Some(PyString::new(py, value).into_any().unbind()))
    }

    /// str or None : One of ``Flag``, ``Integer``, ``Float``, or ``String``,
    /// or None for a FILTER.
    #[getter]
    fn r#type(&self, py: Python<'_>) -> PyResult<Option<&'static str>> {
        let kind = self.with(py, |e| e.value_type(self.column))?;
        if self.column == FILTER {
            return Ok(None);
        }
        let kind = VALUE_TYPES.get(kind as usize).copied();
        kind.map(Some)
            .ok_or_else(|| PyIndexError::new_err("tuple index out of range"))
    }

    /// str or None : The metadata description, or None if the field is not present.
    #[getter]
    fn description<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let line = self.with(py, |e| e.lines[self.column].clone())?;
        let line = line.ok_or_else(|| {
            pyo3::exceptions::PyAttributeError::new_err("'NoneType' object has no attribute 'get'")
        })?;
        let found = line.fields.iter().find(|(k, _)| k == b"Description");
        let strip = |value: &[u8]| {
            let value = text(py, value)?.call_method1("strip", ("\"",))?;
            Ok(value.cast_into()?)
        };
        found.map(|(_, value)| strip(value)).transpose()
    }

    /// VariantHeaderRecord or None : The line of this object in the header.
    #[getter]
    fn record(&self, py: Python<'_>) -> PyResult<Option<VariantHeaderRecord>> {
        let line = self.with(py, |e| e.lines[self.column].clone())?;
        Ok(line.map(|line| VariantHeaderRecord::wrap(self.header.bind(py), line)))
    }

    /// Remove the line of this object from the header.
    fn remove_header(&self, py: Python<'_>) {
        let mut header = self.header.get().lock(py);
        if let Some(name) = header.ids.get(self.id).map(|e| e.name.clone()) {
            header.remove(self.column, Some(&name));
        }
    }
}

/// A mapping from FILTER, INFO, or FORMAT field names to
/// :class:`VariantMetadata` objects.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantHeaderMetadata {
    #[pyo3(get)]
    header: Py<VariantHeader>,
    column: usize,
}

impl VariantHeaderMetadata {
    fn listed<'a>(&'a self, header: &'a Header) -> impl Iterator<Item = &'a Entry> {
        let end = if header.linked { header.ids.len() } else { 0 };
        (0..end as i32).filter_map(|id| header.ids.get(id).filter(|e| e.has(self.column)))
    }

    fn names(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let header = self.header.get().lock(py);
        self.listed(&header)
            .map(|e| Ok(name(py, &e.name)?.into_any().unbind()))
            .collect()
    }

    fn find(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<(i32, Box<[u8]>)> {
        let bytes = bytes_of(key)?;
        let header = self.header.get().lock(py);
        let entry = header.ids.find(&bytes).filter(|e| e.has(self.column));
        let found = entry.map(|e| (e.id as i32, e.name.clone()));
        drop(header);
        found.ok_or_else(|| unknown_key("Invalid key", key))
    }
}

#[pymethods]
impl VariantHeaderMetadata {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    /// Add a new FILTER, INFO, or FORMAT metadata line to the VCF header.
    ///
    /// Parameters
    /// ----------
    /// id : str
    ///     The metadata field name.
    /// number : int or str or None
    ///     The number of values for this field, or one of ``.``, ``A``, ``R``
    ///     and ``G``. None for FILTER fields.
    /// type : str
    ///     One of ``Flag``, ``Integer``, ``Float``, or ``String``. None for
    ///     FILTER fields.
    /// description : str
    ///     A human-readable description of the metadata field.
    /// kwargs
    ///     Additional non-standard optional fields.
    #[pyo3(signature = (id, number, r#type, description, **kwargs))]
    fn add(
        slf: &Bound<'_, Self>,
        id: &Bound<'_, PyAny>,
        number: &Bound<'_, PyAny>,
        r#type: &Bound<'_, PyAny>,
        description: &Bound<'_, PyAny>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        let py = slf.py();
        if slf.contains(id)? {
            return Err(PyValueError::new_err(format!(
                "Header already exists for id={}",
                id.str()?
            )));
        }
        let this = slf.get();
        let mut line = new_line(KINDS[this.column].as_bytes());
        let mut push = |key: &str, value: &Bound<'_, PyAny>, quote| -> PyResult<()> {
            line.push(key.as_bytes(), &bytes_of(value.str()?.as_any())?, quote);
            Ok(())
        };
        push("ID", id, false)?;
        if this.column == FILTER {
            for (value, what) in [(number, "Number"), (r#type, "Type")] {
                if !value.is_none() {
                    return Err(PyValueError::new_err(format!(
                        "{what} must be None when adding a filter"
                    )));
                }
            }
        } else {
            if !VALUE_TYPES.iter().any(|t| r#type.eq(t).unwrap_or(false)) {
                return Err(PyValueError::new_err(format!(
                    "Unknown type specified: {}",
                    r#type.str()?
                )));
            }
            if number.is_none() {
                push("Number", PyString::new(py, ".").as_any(), false)?;
            } else {
                push("Number", number, false)?;
            }
            push("Type", r#type, false)?;
        }
        let quote = !description.is_instance(unquoted(py)?)?;
        push("Description", description, quote)?;
        for pair in kwargs.map(|kwargs| kwargs.items()).into_iter().flatten() {
            let (key, value, quote) = field_of(&pair)?;
            line.push(&key, &value, quote);
        }
        this.header.get().add(py, line);
        Ok(())
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        let header = self.header.get().lock(py);
        self.listed(&header).count()
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) != 0
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<VariantMetadata> {
        let (id, _) = self.find(py, key)?;
        Ok(VariantMetadata::wrap(
            self.header.clone_ref(py),
            self.column,
            id,
        ))
    }

    /// Remove a FILTER, INFO, or FORMAT metadata line from the VCF header.
    fn remove_header(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let (_, name) = self.find(py, key)?;
        self.header.get().lock(py).remove(self.column, Some(&name));
        Ok(())
    }

    /// Remove all metadata lines of this type from the VCF header.
    fn clear_header(&self, py: Python<'_>) {
        self.header.get().lock(py).remove(self.column, None);
    }
}
mapping!(
    VariantHeaderMetadata,
    "names of the fields",
    ":class:`VariantMetadata` objects",
    "(name, :class:`VariantMetadata`)"
);
contains!(VariantHeaderMetadata);
copies!(VariantHeaderMetadata { header | column });
copies!(VariantHeaderRecords { header | });
copies!(VariantHeaderSamples { header | });
copies!(VariantHeaderContigs { header | });
copies!(VariantMetadata { header | column, id });
copies!(VariantContig { header | id });

/// Contig metadata from a :class:`VariantHeader` metadata header line.
#[pyclass(module = "rubam.compat.pysam.libcbcf", frozen)]
pub(crate) struct VariantContig {
    #[pyo3(get)]
    header: Py<VariantHeader>,
    /// int : The contig internal ID number.
    #[pyo3(get)]
    id: i32,
}

#[pymethods]
impl VariantContig {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    /// str : The contig name.
    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let header = self.header.get().lock(py);
        let entry = header.contigs.get(self.id);
        entry.map(|e| name(py, &e.name)).transpose()
    }

    /// int or None : The contig length, or None if not available.
    #[getter]
    fn length(&self, py: Python<'_>) -> Option<u32> {
        let header = self.header.get().lock(py);
        let length = header.contigs.get(self.id)?.info[0] as u32;
        (length != 0).then_some(length)
    }

    /// VariantHeaderRecord : The line of this contig in the header.
    #[getter]
    fn header_record(&self, py: Python<'_>) -> Option<VariantHeaderRecord> {
        let header = self.header.get().lock(py);
        let line = header.contigs.get(self.id)?.lines[0].clone();
        drop(header);
        line.map(|line| VariantHeaderRecord::wrap(self.header.bind(py), line))
    }

    /// Remove the line of this contig from the header.
    fn remove_header(&self, py: Python<'_>) {
        let mut header = self.header.get().lock(py);
        if let Some(name) = header.contigs.get(self.id).map(|e| e.name.clone()) {
            header.remove(CONTIG, Some(&name));
        }
    }
}

/// A mapping from contig name or integer index to a :class:`VariantContig`
/// object.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantHeaderContigs {
    #[pyo3(get)]
    header: Py<VariantHeader>,
}

impl VariantHeaderContigs {
    fn names(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.__len__(py)?;
        let header = self.header.get().lock(py);
        (0..header.contigs.len() as i32)
            .map(|id| match header.contigs.get(id) {
                Some(e) => Ok(name(py, &e.name)?.into_any().unbind()),
                None => Ok(py.None()),
            })
            .collect()
    }

    fn find(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<i32> {
        if key.is_instance_of::<PyInt>() {
            let index: i32 = c_int(key, "int")?;
            if index < 0 || index as usize >= self.header.get().lock(py).contigs.len() {
                return Err(PyIndexError::new_err("Invalid contig index"));
            }
            return Ok(index);
        }
        let bytes = bytes_of(key)?;
        let id = self.header.get().lock(py).contigs.id(&bytes);
        if id < 0 {
            return Err(unknown_key("Invalid contig", key));
        }
        Ok(id)
    }
}

#[pymethods]
impl VariantHeaderContigs {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let header = self.header.get().lock(py);
        if header.contigs.entries().len() != header.contigs.len() {
            return Err(PyAssertionError::new_err(()));
        }
        Ok(header.contigs.len())
    }

    fn __bool__(&self, py: Python<'_>) -> PyResult<bool> {
        Ok(self.__len__(py)? != 0)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<VariantContig> {
        let id = self.find(py, key)?;
        Ok(VariantContig {
            header: self.header.clone_ref(py),
            id,
        })
    }

    /// Remove a ``##contig`` metadata line, given its name or its index.
    fn remove_header(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let id = self.find(py, key).map_err(|e| {
            // pysam shows the encoded name here.
            match bytes_of(key) {
                Ok(name) if e.is_instance_of::<PyKeyError>(py) => {
                    unknown_key("Invalid contig", PyBytes::new(py, &name).as_any())
                }
                _ => e,
            }
        })?;
        let mut header = self.header.get().lock(py);
        if let Some(name) = header.contigs.get(id).map(|e| e.name.clone()) {
            header.remove(CONTIG, Some(&name));
        }
        Ok(())
    }

    /// Remove all ``##contig`` metadata lines from the VCF header.
    fn clear_header(&self, py: Python<'_>) {
        self.header.get().lock(py).remove(CONTIG, None);
    }

    /// Add a new ``##contig`` metadata line to the VCF header.
    ///
    /// Parameters
    /// ----------
    /// id : str
    ///     The contig name.
    /// length : int, optional
    ///     The contig length.
    /// kwargs
    ///     Additional non-standard optional fields.
    #[pyo3(signature = (id, length = None, **kwargs))]
    fn add(
        slf: &Bound<'_, Self>,
        id: &Bound<'_, PyAny>,
        length: Option<&Bound<'_, PyAny>>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        if slf.contains(id)? {
            return Err(PyValueError::new_err(format!(
                "Header already exists for contig {}",
                id.str()?
            )));
        }
        let mut line = new_line(b"contig");
        line.push(b"ID", &bytes_of(id.str()?.as_any())?, false);
        if let Some(length) = length {
            line.push(b"length", &bytes_of(length.str()?.as_any())?, false);
        }
        for pair in kwargs.map(|kwargs| kwargs.items()).into_iter().flatten() {
            let (key, value, quote) = field_of(&pair)?;
            line.push(&key, &value, quote);
        }
        let _ = slf.get().header.get().lock(slf.py()).add(line);
        Ok(())
    }
}
mapping!(
    VariantHeaderContigs,
    "names of the contigs",
    ":class:`VariantContig` objects",
    "(name, :class:`VariantContig`)"
);
contains!(VariantHeaderContigs);
reversible!(VariantHeaderContigs VariantHeaderSamples VariantHeaderRecords);

/// A sequence of sample names from a :class:`VariantHeader` object.
#[pyclass(module = "rubam.compat.pysam.libcbcf", frozen)]
pub(crate) struct VariantHeaderSamples {
    #[pyo3(get)]
    header: Py<VariantHeader>,
}

#[pymethods]
impl VariantHeaderSamples {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        self.header.get().lock(py).samples().len()
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) != 0
    }

    fn __getitem__<'py>(&self, index: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyString>> {
        let py = index.py();
        let index: i32 = c_int(index, "int32_t")?;
        let header = self.header.get().lock(py);
        let sample = usize::try_from(index)
            .ok()
            .and_then(|i| header.samples().get(i));
        match sample {
            Some(sample) => text(py, sample),
            None => Err(PyIndexError::new_err("Invalid sample index")),
        }
    }

    fn __iter__(&self, py: Python<'_>) -> Items {
        let samples = self.header.get().lock(py).samples().to_vec();
        Items::new(samples.len(), move |py, i| {
            Ok(Some(text(py, &samples[i])?.into_any().unbind()))
        })
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        let name = bytes_of(key)?;
        Ok(self.header.get().lock(py).sample_id(&name).is_some())
    }

    /// Add a new sample to the VCF header.
    fn add(&self, py: Python<'_>, name: &Bound<'_, PyAny>) -> PyResult<()> {
        self.header.get().add_sample(py, name)
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<VariantHeader>()?;
    m.add_class::<VariantHeaderRecord>()?;
    m.add_class::<VariantHeaderRecords>()?;
    m.add_class::<VariantMetadata>()?;
    m.add_class::<VariantHeaderMetadata>()?;
    m.add_class::<VariantContig>()?;
    m.add_class::<VariantHeaderContigs>()?;
    m.add_class::<VariantHeaderSamples>()
}
