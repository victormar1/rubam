//! The samples of a record, and the values of one of them.

use super::{
    bytes_of, c_int, copies, mapping, mutable, no_deleter, not_from_python,
    record::{bool_object, find_format, format_names, to_dict, VariantRecord},
    reversible, same_type, text, unhashable, unknown_key,
    values::{self, Alleles, Checked, Count, Field},
    Items, Name,
};
use crate::hts::vcf::{record, typed, FORMAT, HT_FLAG};
use pyo3::{
    basic::CompareOp,
    exceptions::{PyIndexError, PyKeyError, PyValueError},
    prelude::*,
    types::{PyBytes, PyDict, PyInt, PyList, PyString, PyTuple},
};

/// Samples of a :class:`VariantRecord` object, as a mapping from their names
/// (or their indices) to :class:`VariantRecordSample`.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantRecordSamples {
    pub(super) record: Py<VariantRecord>,
}

impl VariantRecordSamples {
    fn names(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let this = self.record.bind(py).try_borrow()?;
        let header = this.header.get().lock(py);
        let names = header.samples();
        // A BCF record can have more samples than its header.
        (0..this.record.n_sample)
            .map(|i| match names.get(i) {
                Some(name) => Ok(text(py, name)?.into_any().unbind()),
                None => Ok(py.None()),
            })
            .collect()
    }

    fn index(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<i32> {
        if key.is_instance_of::<PyInt>() {
            return c_int(key, "int");
        }
        let name = bytes_of(key)?;
        let this = self.record.bind(py).try_borrow()?;
        let id = this.header.get().lock(py).sample_id(&name);
        id.map(|id| id as i32)
            .ok_or_else(|| unknown_key("Invalid sample name", key))
    }

    fn sample(&self, py: Python<'_>, index: usize) -> VariantRecordSample {
        VariantRecordSample {
            record: self.record.clone_ref(py),
            index: index as i32,
        }
    }

    pub(super) fn get_at(&self, py: Python<'_>, index: i32) -> PyResult<VariantRecordSample> {
        let index = self.at(py, index)?;
        index
            .map(|index| self.sample(py, index))
            .ok_or_else(|| PyIndexError::new_err("Invalid sample index"))
    }

    fn at(&self, py: Python<'_>, index: i32) -> PyResult<Option<usize>> {
        let samples = self.__len__(py)?;
        Ok(usize::try_from(index).ok().filter(|i| *i < samples))
    }

    /// By position: two samples cannot be confused, nor a name looked up.
    fn each(&self, py: Python<'_>, named: bool) -> PyResult<Items> {
        let names = if named { self.names(py)? } else { Vec::new() };
        let view = Self {
            record: self.record.clone_ref(py),
        };
        Ok(Items::new(self.__len__(py)?, move |py, i| {
            let sample = Py::new(py, view.sample(py, i))?;
            Ok(Some(match names.get(i) {
                Some(name) => (name, sample).into_pyobject(py)?.into_any().unbind(),
                None => sample.into_any(),
            }))
        }))
    }
}

#[pymethods]
impl VariantRecordSamples {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        Ok(self.record.bind(py).try_borrow()?.record.n_sample)
    }

    fn __bool__(&self, py: Python<'_>) -> PyResult<bool> {
        Ok(self.__len__(py)? != 0)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<VariantRecordSample> {
        self.get_at(py, self.index(py, key)?)
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        let index = self.index(py, key)?;
        Ok(self.at(py, index)?.is_some())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Items> {
        let names = self.names(py)?;
        Ok(Items::new(names.len(), move |py, i| {
            Ok(Some(names[i].clone_ref(py)))
        }))
    }

    /// Return the sample `key`, or `default` if it is not present.
    #[pyo3(signature = (key, default = None))]
    fn get<'py>(
        slf: &Bound<'py, Self>,
        key: &Bound<'py, PyAny>,
        default: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        match slf.as_any().get_item(key) {
            Ok(value) => Ok(Some(value)),
            Err(e) if e.is_instance_of::<PyKeyError>(slf.py()) => Ok(default),
            Err(e) => Err(e),
        }
    }

    /// Return an iterator over the names of the samples.
    fn iterkeys(&self, py: Python<'_>) -> PyResult<Items> {
        self.__iter__(py)
    }

    /// Return an iterator over the :class:`VariantRecordSample` objects.
    fn itervalues(&self, py: Python<'_>) -> PyResult<Items> {
        self.each(py, false)
    }

    /// Return an iterator over the (name, :class:`VariantRecordSample`) pairs.
    fn iteritems(&self, py: Python<'_>) -> PyResult<Items> {
        self.each(py, true)
    }

    /// Return a list of the names of the samples.
    fn keys(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.names(py)
    }

    /// Return a list of the :class:`VariantRecordSample` objects.
    fn values(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.each(py, false)?.list(py)
    }

    /// Return a list of the (name, :class:`VariantRecordSample`) pairs.
    fn items(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.each(py, true)?.list(py)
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
        let a = PyList::new(py, slf.get().values(py)?)?;
        let b = PyList::new(py, other.get().values(py)?)?;
        bool_object(py, a.eq(b)? == equal)
    }

    #[classattr]
    #[pyo3(name = "__hash__")]
    fn hash() -> Option<i32> {
        None
    }
}
mutable!(VariantRecordSamples);
reversible!(VariantRecordSamples);

/// Data for a single sample from a :class:`VariantRecord` object: a mapping
/// from FORMAT fields to values, with :attr:`alleles`, :attr:`allele_indices`
/// and :attr:`phased` for the genotype.
///
/// Note:
///   The "GT" value must be provided as a tuple ``(0, 1)`` and not a string
///   ``"0/1"``.
#[pyclass(module = "rubam.compat.pysam.libcbcf", mapping, frozen)]
pub(crate) struct VariantRecordSample {
    record: Py<VariantRecord>,
    #[pyo3(get)]
    index: i32,
}

/// Reads or clears a value: what is known of the field.
struct Known {
    field: Field,
    at: Option<usize>,
    count: PyResult<Count>,
}

impl VariantRecordSample {
    fn names(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        format_names(py, &self.record)
    }

    fn read<'py>(&self, py: Python<'py>, parts: u8) -> PyResult<PyRef<'py, VariantRecord>> {
        VariantRecord::read(self.record.bind(py), parts)
    }

    fn sample(&self) -> usize {
        self.index as usize
    }

    /// The field `name`; `None` if the header does not declare it.
    fn find(&self, this: &VariantRecord, py: Python<'_>, name: &[u8]) -> Option<Known> {
        let header = this.header.get().lock(py);
        let entry = header.ids.find(name).filter(|e| e.has(FORMAT))?;
        let field = Field::new(entry, FORMAT);
        let record = &this.record;
        let at = record.find_format(field.id);
        Some(Known {
            field,
            at: at.filter(|i| record.formats()[*i].present),
            count: Count::of(field, record, &header, Some(self.sample())),
        })
    }

    /// Allele numbers and phases of a new genotype (`bcf_encode_alleles`).
    fn encode_genotype(&self, value: &Bound<'_, PyAny>) -> PyResult<Checked> {
        let py = value.py();
        if value.is_none() {
            return Ok(Checked::Ints(Vec::new()));
        }
        let values = if value.is_instance_of::<PyList>() || value.is_instance_of::<PyTuple>() {
            value.clone()
        } else {
            PyTuple::new(py, [value])?.into_any()
        };
        let this = self.read(py, record::STR)?;
        let mut out = Vec::new();
        for value in values.try_iter()? {
            let value = value?;
            let allele = if value.is_none() {
                None
            } else if value.is_instance_of::<PyString>() || value.is_instance_of::<PyBytes>() {
                let name = bytes_of(&value)?;
                // pysam takes the first allele with another name.
                let found = this.record.alleles().position(|allele| *allele != *name);
                Some(found.ok_or_else(|| PyValueError::new_err("Unknown allele"))? as i32)
            } else {
                let allele: i32 = c_int(&value, "int")?;
                if allele < 0 || allele as usize >= this.record.n_allele() {
                    return Err(PyValueError::new_err("Invalid allele index"));
                }
                Some(allele)
            };
            out.push(Some(allele.map_or(0, |allele| (allele + 1) << 1)));
        }
        Ok(Checked::Ints(out))
    }

    /// `bcf_format_set_value`
    fn set(&self, key: &Bound<'_, PyAny>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = key.py();
        let name = bytes_of(key)?;
        if *name == *b"phased" && !key.is_instance_of::<PyBytes>() {
            return self.set_phased(py, value);
        }
        let known = self.find(&*self.read(py, record::FMT)?, py, &name);
        let known = known.ok_or_else(|| unknown_key("unknown format", key))?;
        if known.field.kind == HT_FLAG {
            return Err(PyValueError::new_err(
                "Flag types are not allowed on FORMATs",
            ));
        }
        let genotype = match known.field.is_genotype {
            true => Some(self.encode_genotype(value)?),
            false => None,
        };
        let count = known.count?;
        let checked = match genotype {
            Some(values) => values,
            None => values::check(value, known.field, count)?,
        };

        let mut this = self.record.bind(py).try_borrow_mut()?;
        let this = &mut *this;
        let format = known.at.map(|i| &this.record.formats()[i]);
        if let (Some(at), Some(format)) = (known.at, format) {
            if let Some(bytes) = values::in_place(&checked, format.n, format.kind)? {
                this.record.samples_dirty = true;
                let target = this.record.format_values_mut(at, self.sample());
                if target.len() == bytes.len() {
                    target.copy_from_slice(&bytes);
                }
                return Ok(());
            }
        }
        let vlen = known.field.is_genotype || count.count < 0;
        let (array, width) =
            values::format_array(checked, &this.record, format, self.sample(), vlen)?;
        let header = this.header.get().lock(py);
        this.record
            .set_format(&header, &name, array.values(), width)
            .map_err(|_| PyValueError::new_err("Unable to update format values"))
    }

    fn delete(&self, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = key.py();
        let name = bytes_of(key)?;
        let known = self.find(&*self.read(py, record::FMT)?, py, &name);
        match known {
            Some(Known {
                at: Some(_), count, ..
            }) => self.set(key, count?.null(py)?.bind(py)),
            _ => Err(PyKeyError::new_err(key.clone().unbind())),
        }
    }

    fn set_genotype(&self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set(PyString::new(py, "GT").as_any(), value)
    }
}

no_deleter!(VariantRecordSample {
    phased => delete_phased,
});

#[pymethods]
impl VariantRecordSample {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        not_from_python()
    }

    /// The sample name.
    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let this = self.record.bind(py).try_borrow()?;
        if self.sample() >= this.record.n_sample {
            return Err(PyValueError::new_err("Invalid sample index"));
        }
        let header = this.header.get().lock(py);
        let name = header.samples().get(self.sample());
        name.map(|name| text(py, name)).transpose()
    }

    /// Allele indices (e.g. ``(0, 1)``) of the genotype.
    #[getter]
    fn allele_indices<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let this = self.read(py, record::FMT)?;
        let alleles = Alleles::of(&this.record, &this.header.get().lock(py), self.sample());
        PyTuple::new(py, alleles)
    }

    #[setter]
    fn set_allele_indices(&self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_genotype(py, value)
    }

    #[deleter]
    fn delete_allele_indices(&self, py: Python<'_>) -> PyResult<()> {
        self.set_genotype(py, PyTuple::empty(py).as_any())
    }

    /// Alleles (e.g. ``("CT", "C")``) of the genotype.
    #[getter]
    fn alleles<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let this = self.read(py, record::FMT | record::STR)?;
        let alleles = Alleles::of(&this.record, &this.header.get().lock(py), self.sample());
        let alleles = alleles.map(|allele| {
            let allele = allele.map(|i| text(py, this.record.allele(i)));
            allele.transpose()
        });
        PyTuple::new(py, alleles.collect::<PyResult<Vec<_>>>()?)
    }

    /// The alleles must be those of the record. The genotype is cleared by
    /// None, an empty tuple or ``(None,)``.
    #[setter]
    fn set_alleles(&self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let empty = PyTuple::empty(py).into_any();
        let missing = PyTuple::new(py, [py.None()])?;
        if value.is_none() || value.eq(&missing)? || value.eq(&empty)? {
            return self.set_genotype(py, &empty);
        }
        let int = py.get_type::<PyInt>();
        let mut wanted = Vec::new();
        for allele in value.try_iter()? {
            let allele = allele?;
            if allele.get_type().is(&int) {
                return Err(PyValueError::new_err(
                    "Use .allele_indices to set integer allele indices",
                ));
            }
            wanted.push(allele);
        }
        let set = || {
            let alleles = self.record.bind(py).getattr("alleles")?;
            let indices = wanted.iter().map(|a| alleles.call_method1("index", (a,)));
            let indices = PyTuple::new(py, indices.collect::<PyResult<Vec<_>>>()?)?;
            self.set_genotype(py, indices.as_any())
        };
        match set() {
            Err(e) if e.is_instance_of::<PyValueError>(py) => Err(PyValueError::new_err(
                "One or more of the supplied sample alleles are not defined as alleles of the corresponding pysam.libcbcf.VariantRecord.\
                 First set the .alleles of this record to define the alleles",
            )),
            result => result,
        }
    }

    #[deleter]
    fn delete_alleles(&self, py: Python<'_>) -> PyResult<()> {
        self.set_genotype(py, PyTuple::empty(py).as_any())
    }

    /// False if the genotype is missing or any allele is unphased, otherwise True.
    #[getter]
    fn phased(&self, py: Python<'_>) -> PyResult<bool> {
        let this = self.read(py, record::FMT)?;
        let header = this.header.get().lock(py);
        let Some((format, data)) = values::genotype(&this.record, &header, self.sample()) else {
            return Ok(false);
        };
        let mut phased = false;
        let ints = data.chunks_exact(1 << typed::shift(format.kind));
        for (i, bytes) in ints.enumerate() {
            match typed::int_at(bytes, format.kind) {
                typed::VECTOR_END => break,
                typed::MISSING => {}
                value if i > 0 && value & 1 == 0 => return Ok(false),
                _ => phased = true,
            }
        }
        Ok(phased)
    }

    #[setter]
    fn set_phased(&self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let phased = u8::from(value.is_truthy()?);
        drop(self.read(py, record::FMT)?);
        let mut this = self.record.bind(py).try_borrow_mut()?;
        let this = &mut *this;
        let kind = {
            let header = this.header.get().lock(py);
            if self.sample() >= this.record.n_sample || this.record.formats().is_empty() {
                return Ok(());
            }
            let genotype = values::genotype(&this.record, &header, self.sample());
            genotype.map(|(format, _)| format.kind)
        };
        let kind =
            kind.ok_or_else(|| PyValueError::new_err("Cannot set phased before genotype is set"))?;
        let data = this.record.format_values_mut(0, self.sample());
        for bytes in data.chunks_exact_mut(1 << typed::shift(kind)).enumerate() {
            match (typed::int_at(bytes.1, kind), bytes.0) {
                (typed::VECTOR_END, _) => break,
                (typed::MISSING, _) | (_, 0) => {}
                // The phase is the lowest bit, thus in the first byte.
                _ => bytes.1[0] = bytes.1[0] & 0xfe | phased,
            }
        }
        Ok(())
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let this = self.read(py, record::FMT)?;
        Ok(this.record.formats().iter().filter(|f| f.present).count())
    }

    fn __bool__(&self, py: Python<'_>) -> PyResult<bool> {
        Ok(self.__len__(py)? != 0)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        let name = bytes_of(key)?;
        let this = self.read(py, record::FMT)?;
        if let Name::Genotype = name {
            let alleles = Alleles::find(&this.record, &this.header.get().lock(py), self.sample());
            if let Some(alleles) = alleles {
                return Ok(PyTuple::new(py, alleles)?.into_any().unbind());
            }
        }
        let known = self.find(&this, py, &name);
        let Some(Known {
            field,
            at: Some(at),
            count,
        }) = known
        else {
            return Err(unknown_key("invalid FORMAT", key));
        };
        if field.is_genotype {
            drop(this);
            return Ok(self.allele_indices(py)?.into_any().unbind());
        }
        let format = &this.record.formats()[at];
        values::format_value(py, &this.record, format, self.sample(), count?)
    }

    pub(super) fn __setitem__(
        &self,
        key: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        self.set(key, value)
    }

    fn __delitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<()> {
        self.delete(key)
    }

    /// Clear all FORMAT fields (including GT) for this sample.
    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        for name in self.names(py)? {
            self.delete(name.bind(py))?;
        }
        Ok(())
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
        let name = bytes_of(key)?;
        let this = self.read(py, record::FMT)?;
        let header = this.header.get().lock(py);
        Ok(find_format(&this.record, &header, &name).is_some())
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
}
mapping!(
    VariantRecordSample,
    "names of the FORMAT fields",
    "values of the FORMAT fields",
    "(name, value)"
);
mutable!(VariantRecordSample);
unhashable!(VariantRecordSample);

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<VariantRecordSamples>()?;
    m.add_class::<VariantRecordSample>()
}

copies!(VariantRecordSamples { record | });
copies!(VariantRecordSample { record | index });
