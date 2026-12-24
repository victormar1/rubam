use crate::{
    compat::convert::{c_int, to_bytes, to_text, Truth},
    hts::bam::Header,
};
use pyo3::{
    exceptions::{PyKeyError, PyTypeError, PyValueError},
    prelude::*,
    sync::PyOnceLock,
    types::{PyDict, PyString, PyTuple, PyType},
};
use std::sync::Arc;

/// AlignmentHeader()
/// --
///
/// header information for a :class:`AlignmentFile` object
///
/// Headers are created by :meth:`from_text`, :meth:`from_dict` and
/// :meth:`from_references`. They cannot be modified.
#[pyclass(module = "rubam.compat.pysam.libcalignmentfile", subclass, frozen)]
pub(crate) struct AlignmentHeader {
    pub(crate) core: Arc<Header>,
    /// All the names, if they can be decoded.
    names: PyOnceLock<Option<Py<PyTuple>>>,
}

/// Python part of the class: what reads and makes dictionaries.
fn helper<'py>(py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyAny>> {
    py.import("rubam.compat.pysam._header")?.getattr(name)
}

impl AlignmentHeader {
    pub(crate) fn new(core: Arc<Header>) -> Self {
        Self {
            core,
            names: PyOnceLock::new(),
        }
    }

    fn from_parts(parts: &Bound<'_, PyAny>) -> PyResult<Self> {
        let (text, names, lengths) =
            parts.extract::<(Bound<'_, PyAny>, Bound<'_, PyAny>, Bound<'_, PyAny>)>()?;
        Self::build(&text, &names, &lengths)
    }

    fn build(
        text: &Bound<'_, PyAny>,
        names: &Bound<'_, PyAny>,
        lengths: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        let text = to_bytes(text)?;
        let mut references = Vec::new();
        let mut sizes = Vec::new();
        if names.is_truthy()? && lengths.is_truthy()? {
            for name in names.try_iter()? {
                let mut name = to_bytes(&name?)?.ok_or_else(|| {
                    PyTypeError::new_err("object of type 'NoneType' has no len()")
                })?;
                name.truncate(name.iter().position(|&c| c == 0).unwrap_or(name.len()));
                references.push(name);
            }
            for i in 0..references.len() {
                let length: u32 = c_int(&lengths.get_item(i)?, "uint32_t")?;
                sizes.push(i64::from(length));
            }
        }
        let bare = text.is_none();
        let mut header = Header::new(text.unwrap_or_default(), references, sizes);
        header.bare = bare;
        Ok(Self::new(Arc::new(header)))
    }

    fn names<'py>(&self, py: Python<'py>) -> Option<&Bound<'py, PyTuple>> {
        self.names
            .get_or_init(py, || {
                let names = self.core.names.iter();
                let names: PyResult<Vec<_>> = names.map(|name| to_text(py, name)).collect();
                Some(PyTuple::new(py, names.ok()?).ok()?.unbind())
            })
            .as_ref()
            .map(|names| names.bind(py))
    }

    /// Name of a reference that exists.
    pub(crate) fn name<'py>(&self, py: Python<'py>, tid: i32) -> PyResult<Bound<'py, PyString>> {
        let count = self.core.names.len();
        let index = usize::try_from(tid).unwrap_or(usize::MAX);
        if index >= count {
            return Err(PyValueError::new_err(format!(
                "reference_id {tid} out of range 0<=tid<{count}"
            )));
        }
        match self.names(py) {
            Some(names) => Ok(names.get_item(index)?.cast_into()?),
            None => to_text(py, &self.core.names[index]),
        }
    }

    pub(crate) fn tid(&self, reference: &Bound<'_, PyAny>) -> PyResult<i32> {
        let name = to_bytes(reference)?
            .ok_or_else(|| PyTypeError::new_err("expected bytes, NoneType found"))?;
        self.core
            .tid(&name)
            .map(|tid| tid.unwrap_or(-1))
            .map_err(|_| PyValueError::new_err("could not parse header"))
    }
}

#[pymethods]
impl AlignmentHeader {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn py_new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self::new(Arc::default())
    }

    #[pyo3(signature = ())]
    fn __init__(&self) {}

    #[classmethod]
    fn _from_text_and_lengths(
        _cls: &Bound<'_, PyType>,
        text: &Bound<'_, PyAny>,
        reference_names: &Bound<'_, PyAny>,
        reference_lengths: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        Self::build(text, reference_names, reference_lengths)
    }

    /// header of a text, with the references of its ``@SQ`` lines
    #[classmethod]
    fn from_text(cls: &Bound<'_, PyType>, text: &Bound<'_, PyAny>) -> PyResult<Self> {
        Self::from_parts(&helper(cls.py(), "parts_of_text")?.call1((text,))?)
    }

    /// header of a two-level dictionary, such as :meth:`to_dict` returns
    #[classmethod]
    fn from_dict(cls: &Bound<'_, PyType>, header_dict: &Bound<'_, PyAny>) -> PyResult<Self> {
        Self::from_parts(&helper(cls.py(), "parts_of_dict")?.call1((header_dict,))?)
    }

    /// header with these references. Without `text`, ``@SQ`` lines are written
    /// unless `add_sq_text` is False.
    #[classmethod]
    #[pyo3(signature = (reference_names, reference_lengths, text=None, add_sq_text=Truth(true)), text_signature = "($cls, reference_names, reference_lengths, text=None, add_sq_text=True)")]
    fn from_references(
        cls: &Bound<'_, PyType>,
        reference_names: &Bound<'_, PyAny>,
        reference_lengths: &Bound<'_, PyAny>,
        text: Option<&Bound<'_, PyAny>>,
        add_sq_text: Truth,
    ) -> PyResult<Self> {
        let arguments = (reference_names, reference_lengths, text, add_sq_text.0);
        Self::from_parts(&helper(cls.py(), "parts_of_references")?.call1(arguments)?)
    }

    fn __bool__(&self) -> bool {
        true
    }

    fn copy(&self) -> Self {
        let mut core = Arc::clone(&self.core);
        if core.bare {
            Arc::make_mut(&mut core).bare = false;
        }
        Self::new(core)
    }

    /// int with the number of :term:`reference` sequences in the file.
    ///
    /// This is a read-only attribute.
    #[getter]
    fn nreferences(&self) -> usize {
        self.core.names.len()
    }

    /// tuple with the names of :term:`reference` sequences. This is a
    /// read-only attribute
    #[getter]
    fn references<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        if let Some(names) = self.names(py) {
            return Ok(names.clone());
        }
        let names = self.core.names.iter();
        let names: PyResult<Vec<_>> = names.map(|name| to_text(py, name)).collect();
        PyTuple::new(py, names?)
    }

    /// tuple of the lengths of the :term:`reference` sequences. This is a
    /// read-only attribute. The lengths are in the same order as
    /// :attr:`pysam.AlignmentFile.references`
    #[getter]
    fn lengths<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, &self.core.lengths)
    }

    /// return sequence section of header.
    ///
    /// The sequence section is built from the list of reference names and
    /// lengths stored in the BAM-file and not from any @SQ entries that
    /// are part of the header's text section.
    fn _build_sequence_section<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let mut text = Vec::new();
        for (name, length) in self.core.names.iter().zip(&self.core.lengths) {
            text.extend_from_slice(b"@SQ\tSN:");
            text.extend_from_slice(name);
            text.extend_from_slice(format!("\tLN:{length}\n").as_bytes());
        }
        to_text(py, &text)
    }

    /// return two-level dictionary with header information from the file.
    ///
    /// The first level contains the record (``HD``, ``SQ``, etc) and
    /// the second level contains the fields (``VN``, ``LN``, etc).
    ///
    /// The parser is validating and will raise an AssertionError if
    /// if encounters any record or field tags that are not part of
    /// the SAM specification. Use the
    /// :attr:`pysam.AlignmentFile.text` attribute to get the unparsed
    /// header.
    ///
    /// The parsing follows the SAM format specification with the
    /// exception of the ``CL`` field. This option will consume the
    /// rest of a header line irrespective of any additional fields.
    /// This behaviour has been added to accommodate command line
    /// options that contain characters that are not valid field
    /// separators.
    ///
    /// If no @SQ entries are within the text section of the header,
    /// this will be automatically added from the reference names and
    /// lengths stored in the binary part of the header.
    fn to_dict<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        helper(slf.py(), "to_dict")?.call1((slf,))
    }

    /// deprecated, use :meth:`to_dict()` instead
    fn as_dict<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        Self::to_dict(slf)
    }

    fn get_reference_name<'py>(
        &self,
        tid: &Bound<'py, PyAny>,
    ) -> PyResult<Option<Bound<'py, PyString>>> {
        let py = tid.py();
        let count = self.core.names.len();
        if tid.eq(-1)? {
            return Ok(None);
        }
        if tid.lt(0)? || tid.ge(count)? {
            return Err(PyValueError::new_err(format!(
                "reference_id {} out of range 0<=tid<{count}",
                tid.str()?
            )));
        }
        self.name(py, tid.extract()?).map(Some)
    }

    fn get_reference_length(&self, reference: &Bound<'_, PyAny>) -> PyResult<i64> {
        match self.tid(reference)? {
            tid @ 0.. => Ok(self.core.lengths[tid as usize]),
            _ => Err(PyKeyError::new_err(format!(
                "unknown reference {}",
                reference.str()?
            ))),
        }
    }

    /// return True if the numerical :term:`tid` is valid; False otherwise.
    ///
    /// Note that the unmapped tid code (-1) counts as an invalid.
    fn is_valid_tid(&self, tid: &Bound<'_, PyAny>) -> PyResult<bool> {
        let tid: i32 = c_int(tid, "int")?;
        Ok(self.has_tid(tid))
    }

    /// return the numerical :term:`tid` corresponding to
    /// :term:`reference`
    ///
    /// returns -1 if reference is not known.
    fn get_tid(&self, reference: &Bound<'_, PyAny>) -> PyResult<i32> {
        self.tid(reference)
    }

    /// string with the full contents of the :term:`sam file` header as a
    /// string.
    ///
    /// If no @SQ entries are within the text section of the header,
    /// this will be automatically added from the reference names and
    /// lengths stored in the binary part of the header.
    ///
    /// See :attr:`pysam.AlignmentFile.header.to_dict()` to get a parsed
    /// representation of the header.
    fn __str__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let text = to_text(py, &self.core.text)?;
        if self.core.text.windows(3).any(|word| word == b"@SQ") {
            return Ok(text.into_any());
        }
        text.add("\n")?.add(self._build_sequence_section(py)?)
    }

    fn __setitem__(&self, _key: &Bound<'_, PyAny>, _value: &Bound<'_, PyAny>) -> PyResult<()> {
        Err(PyTypeError::new_err(
            "AlignmentHeader does not support item assignment (use header.to_dict()",
        ))
    }

    fn __getitem__<'py>(
        slf: &Bound<'py, Self>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        Self::to_dict(slf)?.get_item(key)
    }

    fn items<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        Self::to_dict(slf)?.call_method0("items")
    }

    fn iteritems<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        Self::items(slf)
    }

    fn keys<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        Self::to_dict(slf)?.call_method0("keys")
    }

    fn values<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        Self::to_dict(slf)?.call_method0("values")
    }

    #[pyo3(signature = (*args))]
    fn get<'py>(slf: &Bound<'py, Self>, args: &Bound<'py, PyTuple>) -> PyResult<Bound<'py, PyAny>> {
        Self::to_dict(slf)?.call_method1("get", args)
    }

    fn __len__(slf: &Bound<'_, Self>) -> PyResult<usize> {
        Self::to_dict(slf)?.len()
    }

    fn __contains__(slf: &Bound<'_, Self>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        Self::to_dict(slf)?.contains(key)
    }
}

impl AlignmentHeader {
    pub(crate) fn has_tid(&self, tid: i32) -> bool {
        usize::try_from(tid).is_ok_and(|tid| tid < self.core.names.len())
    }
}
