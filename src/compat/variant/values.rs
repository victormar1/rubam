//! Values of INFO and FORMAT fields, between their typed form and Python.

use super::{bytes_of, c_int, text};
use crate::hts::vcf::{
    header::Entry,
    record::{Format, Info, Values},
    typed::{
        self, Cursor, CHAR, FLOAT, FLOAT_MISSING, FLOAT_VECTOR_END, INT16, INT32, INT8, MISSING,
        VECTOR_END,
    },
    Header, Record, FORMAT, HT_FLAG, HT_INT, HT_REAL, HT_STR, VL_A, VL_FIXED, VL_G, VL_LA, VL_LG,
    VL_LR, VL_M, VL_P, VL_R, VL_VAR,
};
use pyo3::{
    exceptions::{PyOverflowError, PyTypeError, PyValueError},
    prelude::*,
    types::{PyBool, PyFloat, PyInt, PyList, PyTuple},
};

/// What fills a missing character when the length is fixed.
const CHAR_MISSING: u8 = 7;

/// A field as its header declares it.
#[derive(Clone, Copy)]
pub(super) struct Field {
    pub id: i32,
    length: u32,
    number: u32,
    pub kind: u32,
    pub is_genotype: bool,
}

impl Field {
    pub fn new(entry: &Entry, column: usize) -> Self {
        Self {
            id: entry.id as i32,
            length: entry.length(column),
            number: entry.number(column),
            kind: entry.value_type(column),
            is_genotype: column == FORMAT && *entry.name == *b"GT",
        }
    }

    /// The field with this number, declared for this column.
    pub fn get(header: &Header, column: usize, id: i32) -> PyResult<Self> {
        let entry = header.ids.get(id).filter(|e| e.has(column));
        entry
            .map(|e| Self::new(e, column))
            .ok_or_else(|| PyValueError::new_err("Invalid header"))
    }
}

/// How many values a field should have; -1 if there is no rule.
#[derive(Clone, Copy)]
pub(super) struct Count {
    pub count: i64,
    pub scalar: bool,
}

/// `n` choose `k`, as pysam computes it.
fn combinations(n: i64, mut k: i64) -> PyResult<i64> {
    if k > n {
        return Ok(0);
    }
    if k == n {
        return Ok(1);
    }
    if k > n / 2 {
        k = n - k;
    }
    let mut d = i128::from(n - k + 1);
    let mut result = d;
    for i in 2..=i128::from(k) {
        d += 1;
        let next = result.checked_mul(d);
        result = next.ok_or_else(|| PyOverflowError::new_err("Python int too large"))? / i;
    }
    i32::try_from(result)
        .map(i64::from)
        .map_err(|_| PyOverflowError::new_err("value too large to convert to int"))
}

fn genotypes(ploidy: i64, alleles: i64) -> PyResult<i64> {
    combinations(alleles + ploidy - 1, ploidy)
}

/// `record` must be decoded.
fn ploidy(record: &Record, header: &Header, sample: usize) -> i64 {
    let format = header
        .ids
        .find(b"GT")
        .filter(|e| e.has(FORMAT))
        .and_then(|e| record.find_format(e.id as i32))
        .map(|i| &record.formats()[i])
        .filter(|f| f.present && typed::is_integer(f.kind));
    let Some(format) = format else { return 0 };
    let values = record.format_values(format, sample);
    let ends = |value: &[u8]| typed::int_at(value, format.kind) == VECTOR_END;
    let mut values = values.chunks_exact(1 << typed::shift(format.kind));
    let length = values.len();
    values.position(ends).unwrap_or(length) as i64
}

/// Count of the alleles listed by `LAA`.
fn local_alleles(record: &Record, header: &Header, sample: usize) -> PyResult<i64> {
    let absent = || PyValueError::new_err("Record does not contain a LAA field");
    let entry = header.ids.find(b"LAA").filter(|e| e.has(FORMAT));
    let entry = entry.ok_or_else(absent)?;
    if entry.value_type(FORMAT) != HT_INT {
        return Err(PyValueError::new_err("LAA field is not Type=Integer"));
    }
    let format = record
        .find_format(entry.id as i32)
        .map(|i| &record.formats()[i])
        .filter(|f| f.present)
        .ok_or_else(absent)?;
    let values = record.format_values(format, sample);
    let mut values = values.chunks_exact(1 << typed::shift(format.kind));
    let length = values.len();
    let ends = |value: &[u8]| matches!(typed::int_at(value, format.kind), VECTOR_END | MISSING);
    Ok(values.position(ends).unwrap_or(length) as i64)
}

impl Count {
    /// `sample` is `None` for INFO. The record must be decoded.
    pub fn of(
        field: Field,
        record: &Record,
        header: &Header,
        sample: Option<usize>,
    ) -> PyResult<Self> {
        let alleles = record.n_allele() as i64;
        let sample_of = |what: &str| {
            sample.ok_or_else(|| {
                PyValueError::new_err(format!("Number={what} is only valid as a FORMAT field"))
            })
        };
        let number = i64::from(field.number);
        let count = match field.length {
            _ if field.is_genotype => number,
            VL_FIXED => number,
            VL_R => alleles,
            VL_A => alleles - 1,
            VL_G => genotypes(ploidy(record, header, sample_of("G")?), alleles)?,
            VL_P => ploidy(record, header, sample_of("P")?),
            VL_LR => local_alleles(record, header, sample_of("LR")?)? + 1,
            VL_LA => local_alleles(record, header, sample_of("LA")?)?,
            VL_LG => {
                let sample = sample_of("LG")?;
                let alleles = local_alleles(record, header, sample)? + 1;
                genotypes(ploidy(record, header, sample), alleles)?
            }
            VL_VAR | VL_M => -1,
            _ => return Err(PyValueError::new_err("Unknown format length")),
        };
        Ok(Self {
            count,
            scalar: !field.is_genotype && field.length == VL_FIXED && field.number == 1,
        })
    }

    /// Value given when there is none.
    pub fn empty(self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        if self.scalar {
            return Ok(py.None());
        }
        let count = self.count.max(0) as usize;
        Ok(PyTuple::new(py, (0..count).map(|_| py.None()))?
            .into_any()
            .unbind())
    }

    /// Value that clears a field.
    pub fn null(self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        if self.count <= 0 {
            return Ok(PyTuple::empty(py).into_any().unbind());
        }
        self.empty(py)
    }
}

fn unsupported<T>() -> PyResult<T> {
    Err(PyTypeError::new_err("unsupported info type code"))
}

fn int(py: Python<'_>, value: i64) -> Py<PyAny> {
    PyInt::new(py, value).into_any().unbind()
}

fn float(py: Python<'_>, bits: u32) -> Py<PyAny> {
    if bits == FLOAT_MISSING {
        return py.None();
    }
    PyFloat::new(py, f64::from(f32::from_bits(bits)))
        .into_any()
        .unbind()
}

/// `bcf_array_to_object`
fn decode(py: Python<'_>, data: &[u8], kind: u8, count: Count) -> PyResult<Py<PyAny>> {
    if data.is_empty() {
        return Ok(py.None());
    }
    let mut values: Vec<Py<PyAny>> = Vec::new();
    match kind {
        kind if typed::is_integer(kind) => {
            let size = 1 << typed::shift(kind);
            let ends = |value: &[u8]| typed::int_at(value, kind) == VECTOR_END;
            let n = data.chunks_exact(size).position(ends);
            let data = n.map_or(data, |n| &data[..n * size]);
            let mut ints = data
                .chunks_exact(size)
                .map(|x| match typed::int_at(x, kind) {
                    MISSING => py.None(),
                    value => int(py, i64::from(value)),
                });
            return match (ints.len(), count.scalar) {
                (0, _) => count.empty(py),
                (1, true) => Ok(ints.next().unwrap_or_else(|| py.None())),
                _ => Ok(PyTuple::new(py, ints)?.into_any().unbind()),
            };
        }
        CHAR => {
            let end = match data.last() {
                Some(0) => data.iter().position(|c| *c == 0).unwrap_or(data.len()),
                _ => data.len(),
            };
            for value in data[..end].split(|c| *c == b',') {
                values.push(if value.is_empty() {
                    py.None()
                } else {
                    text(py, value)?.into_any().unbind()
                });
            }
        }
        FLOAT => {
            let words = data.chunks_exact(4).map(typed::bits_at);
            values.extend(
                words
                    .take_while(|bits| *bits != FLOAT_VECTOR_END)
                    .map(|bits| float(py, bits)),
            );
        }
        _ => return unsupported(),
    }
    if values.is_empty() {
        return count.empty(py);
    }
    if count.scalar && values.len() == 1 {
        return Ok(values.swap_remove(0));
    }
    Ok(PyTuple::new(py, values)?.into_any().unbind())
}

/// `bcf_info_get_value`
pub(super) fn info_value(
    py: Python<'_>,
    record: &Record,
    info: &Info,
    field: Field,
    count: Count,
) -> PyResult<Py<PyAny>> {
    match info.len {
        0 if field.kind == HT_FLAG => Ok(PyBool::new(py, true).to_owned().into_any().unbind()),
        0 if count.scalar => Ok(py.None()),
        0 => Ok(PyTuple::empty(py).into_any().unbind()),
        1 => {
            let missing = match info.kind {
                INT8 => i64::from(i8::MIN),
                INT16 => i64::from(i16::MIN),
                _ => i64::from(i32::MIN),
            };
            let value = match info.kind {
                FLOAT => float(py, info.bits),
                CHAR => match u8::try_from(info.int) {
                    Ok(c) => text(py, &[c])?.into_any().unbind(),
                    Err(_) => {
                        return Err(PyValueError::new_err("chr() arg not in range(0x110000)"))
                    }
                },
                kind if !typed::is_integer(kind) => return unsupported(),
                _ if info.int == missing => py.None(),
                _ => int(py, info.int),
            };
            if count.scalar {
                return Ok(value);
            }
            Ok(PyTuple::new(py, [value])?.into_any().unbind())
        }
        _ => decode(py, record.info_values(info), info.kind, count),
    }
}

/// `bcf_format_get_value`, but for genotypes.
pub(super) fn format_value(
    py: Python<'_>,
    record: &Record,
    format: &Format,
    sample: usize,
    count: Count,
) -> PyResult<Py<PyAny>> {
    if format.n == 0 || format.size == 0 {
        return count.empty(py);
    }
    decode(py, record.format_values(format, sample), format.kind, count)
}

/// Values that were checked, before they are encoded.
pub(super) enum Checked {
    Flag(bool),
    Ints(Vec<Option<i32>>),
    Floats(Vec<Option<f32>>),
    Chars(Vec<u8>),
}

impl Checked {
    fn len(&self) -> usize {
        match self {
            Self::Flag(_) => 1,
            Self::Ints(values) => values.len(),
            Self::Floats(values) => values.len(),
            Self::Chars(values) => values.len(),
        }
    }
}

fn is_number(value: &Bound<'_, PyAny>) -> bool {
    value.is_instance_of::<PyFloat>() || value.is_instance_of::<PyInt>()
}

fn check_int(value: &Bound<'_, PyAny>) -> PyResult<()> {
    if value.is_exact_instance_of::<PyInt>() {
        return Ok(());
    }
    let int_type = value.py().get_type::<PyInt>();
    if value.is_none() || is_number(value) && int_type.call1((value,))?.eq(value)? {
        return Ok(());
    }
    Err(PyTypeError::new_err("invalid value for Integer format"))
}

fn to_int(value: &Bound<'_, PyAny>) -> PyResult<Option<i32>> {
    if value.is_none() {
        return Ok(None);
    }
    if value.is_exact_instance_of::<PyInt>() {
        if let Ok(n @ -0x7fff_ffff..=0x7fff_ffff) = value.extract::<i64>() {
            return Ok(Some(n as i32));
        }
    }
    let in_range = value.gt(i32::MIN)? && value.le(i32::MAX)?;
    if !in_range {
        return Err(PyValueError::new_err(
            "Integer value too small/large to store in VCF/BCF",
        ));
    }
    c_int(value, "int32_t").map(Some)
}

/// `bcf_check_values`, but for the choice of the storage.
pub(super) fn check(value: &Bound<'_, PyAny>, field: Field, count: Count) -> PyResult<Checked> {
    let values: Vec<Bound<'_, PyAny>> = if let Ok(list) = value.cast::<PyList>() {
        list.iter().collect()
    } else if let Ok(tuple) = value.cast::<PyTuple>() {
        tuple.iter().collect()
    } else {
        vec![value.clone()]
    };
    let wanted = match field.kind {
        HT_FLAG => 1,
        _ if field.is_genotype => -1,
        _ => count.count,
    };
    let given = values.len();
    if wanted != -1 && wanted != given as i64 {
        return Err(PyTypeError::new_err(if count.scalar {
            format!("value expected to be scalar, given len={given}")
        } else {
            format!("values expected to be {wanted}-tuple, given len={given}")
        }));
    }
    match field.kind {
        HT_REAL => {
            if !values.iter().all(|v| v.is_none() || is_number(v)) {
                return Err(PyTypeError::new_err("invalid value for Float format"));
            }
            let values = values.iter().map(|v| {
                let value: Option<f64> = v.extract()?;
                Ok(value.map(|v| v as f32))
            });
            Ok(Checked::Floats(values.collect::<PyResult<_>>()?))
        }
        HT_INT => {
            values.iter().try_for_each(check_int)?;
            Ok(Checked::Ints(
                values.iter().map(to_int).collect::<PyResult<_>>()?,
            ))
        }
        HT_STR => {
            let mut out = Vec::new();
            for (i, value) in values.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                if !value.is_none() {
                    out.extend_from_slice(&bytes_of(value)?);
                }
            }
            Ok(Checked::Chars(out))
        }
        HT_FLAG => {
            let value = &values[0];
            if value.is_none() {
                return Ok(Checked::Flag(false));
            }
            if !(value.eq(true)? || value.eq(false)?) {
                return Err(PyValueError::new_err(
                    "Flag values must be: True, False, None, 1, 0",
                ));
            }
            Ok(Checked::Flag(value.is_truthy()?))
        }
        _ => Err(PyTypeError::new_err("unsupported type")),
    }
}

/// Values of every sample, or of an INFO field, ready to be encoded.
pub(super) enum Array {
    Flag(bool),
    Ints(Vec<i32>),
    Floats(Vec<u32>),
    Chars(Vec<u8>),
}

impl Array {
    pub fn values(&self) -> Values<'_> {
        match self {
            Self::Flag(true) => Values::Flag,
            Self::Flag(false) => Values::None,
            Self::Ints(values) => Values::Ints(values),
            Self::Floats(bits) => Values::Floats(bits),
            Self::Chars(chars) => Values::Chars(chars),
        }
    }
}

/// Values of an INFO field. A field never becomes shorter: what is left of it
/// is marked as its end.
pub(super) fn info_array(values: Checked, info: Option<&Info>) -> Array {
    let width = values.len().max(1).max(info.map_or(0, |info| info.len));
    match values {
        Checked::Flag(value) => Array::Flag(value),
        Checked::Ints(values) => {
            let mut out: Vec<i32> = values.iter().map(|v| v.unwrap_or(MISSING)).collect();
            out.resize(width, VECTOR_END);
            Array::Ints(out)
        }
        Checked::Floats(values) => {
            let mut out: Vec<u32> = values.iter().map(|v| float_bits(*v)).collect();
            out.resize(width, FLOAT_VECTOR_END);
            Array::Floats(out)
        }
        Checked::Chars(mut chars) => {
            let end = chars.iter().position(|c| *c == 0);
            chars.truncate(end.unwrap_or(chars.len()));
            Array::Chars(chars)
        }
    }
}

fn float_bits(value: Option<f32>) -> u32 {
    value.map_or(FLOAT_MISSING, f32::to_bits)
}

/// Bytes that replace the values of one sample, or `None` if they do not fit.
/// `n` and `kind` are those of the field.
pub(super) fn in_place(values: &Checked, n: usize, kind: u8) -> PyResult<Option<Vec<u8>>> {
    if values.len() > n {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(n << typed::shift(kind));
    match (values, kind) {
        (Checked::Chars(chars), CHAR) => {
            out.extend_from_slice(chars);
            out.resize(n, 0);
        }
        (Checked::Ints(values), INT8 | INT16 | INT32) => {
            let (min, max) = match kind {
                INT8 => (i32::from(i8::MIN), i32::from(i8::MAX)),
                INT16 => (i32::from(i16::MIN), i32::from(i16::MAX)),
                _ => (i32::MIN, i32::MAX),
            };
            let fits = |v: &i32| *v > min && *v <= max;
            if !values.iter().flatten().all(fits) {
                return Ok(None);
            }
            let mut put = |value: i32| {
                let size = 1 << typed::shift(kind);
                out.extend_from_slice(&value.to_le_bytes()[..size]);
            };
            values.iter().for_each(|v| put(v.unwrap_or(min)));
            (values.len()..n).for_each(|_| put(min + 1));
        }
        (Checked::Floats(values), FLOAT) => {
            let ends = (values.len()..n).map(|_| FLOAT_VECTOR_END);
            let bits = values.iter().map(|v| float_bits(*v)).chain(ends);
            out.extend(bits.flat_map(u32::to_le_bytes));
        }
        _ => return Err(PyTypeError::new_err("unsupported type")),
    }
    Ok(Some(out))
}

/// Values of every sample, once those of `sample` are changed. The others keep
/// theirs, padded to the new width, which is returned.
pub(super) fn format_array(
    values: Checked,
    record: &Record,
    format: Option<&Format>,
    sample: usize,
    vlen: bool,
) -> PyResult<(Array, usize)> {
    let samples = record.n_sample;
    let width = values.len().max(1).max(format.map_or(0, |f| f.n));
    let old = format.filter(|_| samples > 1);
    let rows = || (0..samples).filter_map(|i| Some((i * width, record.format_values(old?, i))));
    let mismatch = || PyTypeError::new_err("unsupported types");
    let own = sample * width;
    let array = match values {
        Checked::Ints(values) => {
            let fill = if vlen { VECTOR_END } else { MISSING };
            let mut out = vec![fill; samples * width];
            if old.is_some_and(|f| !typed::is_integer(f.kind)) {
                return Err(mismatch());
            }
            let kind = old.map_or(INT32, |f| f.kind);
            for (at, row) in rows() {
                for (out, value) in out[at..]
                    .iter_mut()
                    .zip(row.chunks_exact(1 << typed::shift(kind)))
                {
                    *out = typed::int_at(value, kind);
                }
            }
            let end = values.len();
            for (i, out) in out[own..own + width].iter_mut().enumerate() {
                *out = if i < end {
                    values[i].unwrap_or(MISSING)
                } else {
                    VECTOR_END
                };
            }
            Array::Ints(out)
        }
        Checked::Floats(values) => {
            let fill = if vlen {
                FLOAT_VECTOR_END
            } else {
                FLOAT_MISSING
            };
            let mut out = vec![fill; samples * width];
            if old.is_some_and(|f| f.kind != FLOAT) {
                return Err(mismatch());
            }
            for (at, row) in rows() {
                for (out, value) in out[at..].iter_mut().zip(row.chunks_exact(4)) {
                    *out = typed::bits_at(value);
                }
            }
            let end = values.len();
            for (i, out) in out[own..own + width].iter_mut().enumerate() {
                *out = if i < end {
                    float_bits(values[i])
                } else {
                    FLOAT_VECTOR_END
                };
            }
            Array::Floats(out)
        }
        Checked::Chars(chars) => {
            let fill = if vlen { 0 } else { CHAR_MISSING };
            let mut out = vec![fill; samples * width];
            if old.is_some_and(|f| f.kind != CHAR) {
                return Err(mismatch());
            }
            for (at, row) in rows() {
                out[at..at + row.len()].copy_from_slice(row);
                out[at + row.len()..at + width].fill(0);
            }
            out[own..own + width].fill(0);
            out[own..own + chars.len()].copy_from_slice(&chars);
            Array::Chars(out)
        }
        Checked::Flag(_) => return Err(PyValueError::new_err("Unsupported FORMAT type")),
    };
    Ok((array, width))
}

/// Alleles of a genotype, by number; `None` for those that are missing or out
/// of range. There are none if the record has no genotype.
pub(super) struct Alleles<'a> {
    values: &'a [u8],
    kind: u8,
    n_allele: usize,
}

impl<'a> Alleles<'a> {
    /// The record must be decoded.
    pub fn of(record: &'a Record, header: &Header, sample: usize) -> Self {
        Self::find(record, header, sample).unwrap_or(Self {
            values: &[],
            kind: INT8,
            n_allele: 0,
        })
    }

    pub fn find(record: &'a Record, header: &Header, sample: usize) -> Option<Self> {
        let (format, values) = genotype(record, header, sample)?;
        let kind = format.kind;
        let size = 1 << typed::shift(kind);
        let ends = |value: &[u8]| typed::int_at(value, kind) == VECTOR_END;
        let n = values.chunks_exact(size).position(ends);
        Some(Self {
            values: n.map_or(values, |n| &values[..n * size]),
            kind,
            n_allele: record.n_allele(),
        })
    }
}

impl Iterator for Alleles<'_> {
    type Item = Option<usize>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut c = Cursor::new(self.values, 0);
        let value = c.raw_int(self.kind)?;
        self.values = &self.values[c.at..];
        let allele = usize::try_from((value >> 1) - 1).ok();
        Some(allele.filter(|a| *a < self.n_allele))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let n = self.values.len() >> typed::shift(self.kind);
        (n, Some(n))
    }
}

impl ExactSizeIterator for Alleles<'_> {}

/// The genotype is only looked for in the first field.
pub(super) fn genotype<'a>(
    record: &'a Record,
    header: &Header,
    sample: usize,
) -> Option<(&'a Format, &'a [u8])> {
    let format = record.formats().first()?;
    let is_genotype = header.ids.get(format.id).is_some_and(|e| *e.name == *b"GT");
    (is_genotype && format.present && sample < record.n_sample)
        .then(|| (format, record.format_values(format, sample)))
        .filter(|(format, _)| typed::is_integer(format.kind) && format.n > 0)
}
