//! Rows of tables whose fields are converted when they are asked for.

use super::text::Encoding;
use crate::{
    compat::convert::{c_int, to_bytes},
    hts::tbx::parse_integer,
};
use pyo3::{
    exceptions::{
        PyAssertionError, PyIndexError, PyKeyError, PyNotImplementedError, PyTypeError,
        PyValueError,
    },
    prelude::*,
    pyclass::CompareOp,
    sync::PyOnceLock,
    types::{PyBytes, PyDict, PyFloat, PyInt, PyList, PyString, PyType},
};
use std::sync::OnceLock;

/// Kind of row, which sets how many fields it may have.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) enum Kind {
    #[default]
    Tuple,
    Named,
    Gtf,
    Gff3,
    Bed,
    Vcf,
}

impl Kind {
    /// Fewest and most fields; 0 is no limit.
    fn limits(self) -> (usize, usize) {
        match self {
            Self::Gtf | Self::Gff3 => (9, 9),
            Self::Bed => (3, 12),
            _ => (1, 0),
        }
    }

    /// Fields that indexes skip: those before the genotypes.
    fn offset(self) -> usize {
        match self {
            Self::Vcf => 9,
            _ => 0,
        }
    }
}

enum Field {
    /// A part of the line.
    At(u32, u32),
    Given(Box<[u8]>),
    Unset,
}

/// Proxy class for access to parsed row as a tuple.
///
/// This class represents a table row for fast read-access.
///
/// Access to individual fields is via the [] operator.
///
/// Only read-only access is implemented.
///
#[pyclass(module = "rubam.compat.pysam.libctabixproxies", subclass)]
#[derive(Default)]
pub(super) struct TupleProxy {
    pub(super) kind: Kind,
    /// The row without its end.
    line: Vec<u8>,
    size: usize,
    /// Found when one is asked for.
    fields: OnceLock<Vec<Field>>,
    pub(super) encoding: Encoding,
    pub(super) modified: bool,
}

fn out_of_range() -> PyErr {
    PyIndexError::new_err("list index out of range")
}

/// `%s` of a C string: the row up to the end of its first field.
fn show<'py>(py: Python<'py>, line: &[u8]) -> PyResult<Bound<'py, PyString>> {
    let first = line.split(|&c| c == b'\t').next().unwrap_or_default();
    PyBytes::new(py, first).repr()
}

/// Checks that there is a row of this class on the other side of a comparison.
fn operand<'a, 'py>(
    other: &'a Bound<'py, PyAny>,
    class: &str,
) -> PyResult<&'a Bound<'py, TupleProxy>> {
    other.cast::<TupleProxy>().map_err(|_| {
        let name = other
            .get_type()
            .name()
            .map_or_else(|_| "?".to_owned(), |name| name.to_string());
        PyTypeError::new_err(format!(
            "Argument 'other' has incorrect type (expected \
             pysam.libctabixproxies.{class}, got {name})"
        ))
    })
}

impl TupleProxy {
    pub(super) fn new(kind: Kind, encoding: Encoding) -> Self {
        Self {
            kind,
            encoding,
            ..Self::default()
        }
    }

    /// Presents a row, with or without its end.
    pub(super) fn load(&mut self, py: Python<'_>, line: &[u8]) -> PyResult<()> {
        if line.contains(&0) {
            let size = line.iter().take_while(|c| **c != 0).count();
            return Err(PyAssertionError::new_err(format!(
                "length of buffer ({size}) != number of bytes ({})",
                line.len()
            )));
        }
        let tabs = line.iter().filter(|c| **c == b'\t').count();
        let mut size = line.len();
        while size > 1 && matches!(line[size - 1], b'\n' | b'\r') {
            size -= 1;
        }
        let (fewest, most) = self.kind.limits();
        let found = tabs + 1;
        let problem = match found {
            n if most > 0 && n > most => Some(("more", most)),
            n if n < fewest => Some(("fewer", fewest)),
            _ => None,
        };
        if let Some((problem, limit)) = problem {
            let line = show(py, line)?;
            return Err(PyValueError::new_err(format!(
                "parsing error: {problem} than {limit} fields in line: {line}"
            )));
        }
        self.line.clear();
        self.line.extend_from_slice(&line[..size]);
        self.size = found;
        self.fields.take();
        self.modified = false;
        Ok(())
    }

    pub(super) fn len(&self) -> usize {
        self.size
    }

    fn fields(&self) -> &[Field] {
        self.fields.get_or_init(|| {
            let mut fields = Vec::with_capacity(self.size);
            let mut start = 0;
            // A row that was not loaded has no field, not an empty one.
            for field in self.line.split(|&c| c == b'\t').take(self.size) {
                let end = start + field.len();
                fields.push(Field::At(start as u32, end as u32));
                start = end + 1;
            }
            fields
        })
    }

    /// Bytes of a field, or None if it was unset.
    pub(super) fn field(&self, i: usize) -> Option<&[u8]> {
        match self.fields().get(i)? {
            Field::At(start, end) => self.line.get(*start as usize..*end as usize),
            Field::Given(bytes) => Some(bytes),
            Field::Unset => None,
        }
    }

    fn at<'py>(&self, py: Python<'py>, i: usize) -> PyResult<Option<Bound<'py, PyString>>> {
        self.field(i)
            .map(|field| self.encoding.decode(py, field))
            .transpose()
    }

    /// Item at an index that may count from the end.
    fn item<'py>(&self, py: Python<'py>, index: i32) -> PyResult<Option<Bound<'py, PyString>>> {
        let size = self.len() as i64;
        let mut i = i64::from(index);
        if i < 0 {
            i += size;
        }
        if i < 0 {
            return Err(out_of_range());
        }
        i += self.kind.offset() as i64;
        if i >= size {
            return Err(PyIndexError::new_err(format!(
                "list index out of range {i} >= {size}"
            )));
        }
        self.at(py, i as usize)
    }

    /// Gives a value to a field, as text or bytes.
    pub(super) fn put(&mut self, i: i64, value: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        self.fields();
        let fields = self.fields.get_mut();
        let field = usize::try_from(i)
            .ok()
            .and_then(|i| fields?.get_mut(i))
            .ok_or_else(out_of_range)?;
        self.modified = true;
        let bytes = value.map(to_bytes).transpose()?.flatten();
        *field = match bytes {
            None => Field::Unset,
            Some(mut bytes) => {
                // It is kept as a C string.
                let end = bytes.iter().position(|&c| c == 0);
                bytes.truncate(end.unwrap_or(bytes.len()));
                Field::Given(bytes.into())
            }
        };
        Ok(())
    }

    /// The row with its new fields.
    fn text(&self) -> Vec<u8> {
        let fields: Vec<_> = (0..self.len())
            .map(|i| self.field(i).unwrap_or_default())
            .collect();
        fields.join(&b'\t')
    }

    pub(super) fn show<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        match self.modified {
            true => self.encoding.decode_strictly(py, &self.text()),
            false => self.encoding.decode_strictly(py, &self.line),
        }
    }

    fn same_as(&self, other: &Self) -> PyResult<i32> {
        if self.modified || other.modified {
            return Err(PyNotImplementedError::new_err(
                "comparison of modified TupleProxies is not implemented",
            ));
        }
        if self.line.len() != other.line.len() {
            return Ok(if self.line.len() < other.line.len() {
                -1
            } else {
                1
            });
        }
        // Fields end with a null character there.
        let byte = |c: u8| if c == b'\t' { 0 } else { i32::from(c) };
        let differs = self.line.iter().zip(&other.line).find(|(a, b)| a != b);
        Ok(differs.map_or(0, |(&a, &b)| byte(a) - byte(b)))
    }
}

/// Compares two rows, of which `slf` may be the only one.
pub(super) fn compare(slf: &Bound<'_, PyAny>, other: &Bound<'_, PyAny>) -> PyResult<i32> {
    if slf.is(other) && !slf.cast::<TupleProxy>()?.borrow().modified {
        return Ok(0);
    }
    let row = slf.cast::<TupleProxy>()?.borrow();
    let result = row.same_as(&operand(other, "TupleProxy")?.borrow());
    result
}

pub(super) fn equality(
    slf: &Bound<'_, PyAny>,
    other: &Bound<'_, PyAny>,
    op: CompareOp,
) -> PyResult<bool> {
    let number = match op {
        CompareOp::Eq => return Ok(compare(slf, other)? == 0),
        CompareOp::Ne => return Ok(compare(slf, other)? != 0),
        CompareOp::Lt => 0,
        CompareOp::Le => 1,
        CompareOp::Gt => 4,
        CompareOp::Ge => 5,
    };
    Err(PyNotImplementedError::new_err(format!(
        "op {number} isn't implemented yet"
    )))
}

#[pymethods]
impl TupleProxy {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn py_new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        Ok(Self::new(Kind::Tuple, Encoding::given(encoding)?))
    }

    fn __copy__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        let row = slf.borrow();
        if row.modified {
            return Err(PyNotImplementedError::new_err(
                "copying modified tuples is not implemented",
            ));
        }
        let copy = slf.get_type().call0()?;
        load(&copy, &row.line)?;
        Ok(copy)
    }

    /// return -1,0,1, if contents in this are binary
    /// <,=,> to *other*
    ///
    fn compare(slf: &Bound<'_, Self>, other: &Bound<'_, PyAny>) -> PyResult<i32> {
        compare(slf.as_any(), other)
    }

    fn __richcmp__(
        slf: &Bound<'_, Self>,
        other: &Bound<'_, PyAny>,
        op: CompareOp,
    ) -> PyResult<bool> {
        operand(other, "TupleProxy")?;
        equality(slf.as_any(), other, op)
    }

    /// return minimum number of fields.
    #[pyo3(name = "getMinFields")]
    fn fewest_fields(&self) -> usize {
        self.kind.limits().0
    }

    /// return maximum number of fields. Return
    /// 0 for unknown length.
    #[pyo3(name = "getMaxFields")]
    fn most_fields(&self) -> usize {
        self.kind.limits().1
    }

    /// return item at idx index
    fn _getindex<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Option<Bound<'py, PyString>>> {
        self.item(py, c_int(index, "int")?)
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        if key.is_exact_instance_of::<PyInt>() {
            return self
                .item(py, c_int(key, "int")?)?
                .into_pyobject(py)
                .map_err(Into::into);
        }
        let (start, end, step): (i64, i64, i64) =
            key.call_method1("indices", (self.len(),))?.extract()?;
        let list = PyList::empty(py);
        let mut i = start;
        while (step > 0 && i < end) || (step < 0 && i > end) {
            list.append(self.item(py, i as i32)?)?;
            i += step;
        }
        Ok(list.into_any())
    }

    /// set item at idx index.
    fn _setindex(
        &mut self,
        index: &Bound<'_, PyAny>,
        value: Option<Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        self.put(i64::from(c_int::<i32>(index, "int")?), value.as_ref())
    }

    fn __setitem__(
        &mut self,
        index: &Bound<'_, PyAny>,
        value: Option<Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        let mut i = i64::from(c_int::<i32>(index, "int")?);
        if i < 0 {
            i += self.len() as i64;
        }
        self.put(i + self.kind.offset() as i64, value.as_ref())
    }

    fn __len__(&self) -> usize {
        self.len() - self.len().min(self.kind.offset())
    }

    fn __iter__(slf: Py<Self>) -> TupleProxyIterator {
        TupleProxyIterator {
            proxy: slf,
            index: 0,
        }
    }

    /// return original data
    fn __str__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.show(py)
    }
}

/// Presents a row through an object of any of the classes.
pub(super) fn load(object: &Bound<'_, PyAny>, line: &[u8]) -> PyResult<()> {
    let row = object.cast::<TupleProxy>()?;
    row.try_borrow_mut()?.load(object.py(), line)?;
    if let Ok(vcf) = object.cast::<VCFProxy>() {
        let pos = read_pos(&row.borrow());
        vcf.try_borrow_mut()?.pos = pos;
    }
    Ok(())
}

#[pyclass(module = "rubam.compat.pysam.libctabixproxies")]
pub(super) struct TupleProxyIterator {
    proxy: Py<TupleProxy>,
    index: usize,
}

#[pymethods]
impl TupleProxyIterator {
    #[new]
    fn new(proxy: Py<TupleProxy>) -> Self {
        Self { proxy, index: 0 }
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Option<Bound<'py, PyString>>>> {
        let row = self.proxy.borrow(py);
        if self.index >= row.len() {
            return Ok(None);
        }
        self.index += 1;
        row.at(py, self.index - 1).map(Some)
    }
}

/// How a field is converted.
#[derive(Clone, Copy)]
enum As {
    Text,
    Integer,
    Real,
}

/// Names and types of the first fields of a row.
pub(super) struct Columns {
    names: &'static [&'static str],
    kinds: &'static [As],
    interned: PyOnceLock<Vec<Py<PyString>>>,
}

impl Columns {
    pub(super) const fn of(names: &'static [&'static str]) -> Self {
        Self::new(names, &[])
    }

    const fn new(names: &'static [&'static str], kinds: &'static [As]) -> Self {
        Self {
            names,
            kinds,
            interned: PyOnceLock::new(),
        }
    }

    pub(super) fn find(&self, key: &Bound<'_, PyAny>) -> Option<usize> {
        let py = key.py();
        let names = self.interned.get_or_init(py, || {
            let intern = |name: &&str| PyString::intern(py, name).unbind();
            self.names.iter().map(intern).collect()
        });
        // The names in a program are interned.
        names
            .iter()
            .position(|name| name.is(key))
            .or_else(|| names.iter().position(|name| key.eq(name).unwrap_or(false)))
    }

    /// The map as the classes show it.
    fn map(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let map = PyDict::new(py);
        for (i, (name, kind)) in self.names.iter().zip(self.kinds).enumerate() {
            let kind = match kind {
                As::Text => py.get_type::<PyString>(),
                As::Integer => py.get_type::<PyInt>(),
                As::Real => py.get_type::<PyFloat>(),
            };
            map.set_item(name, (i, kind))?;
        }
        Ok(map.unbind())
    }
}

static BED: Columns = Columns::new(
    &[
        "contig",
        "start",
        "end",
        "name",
        "score",
        "strand",
        "thickStart",
        "thickEnd",
        "itemRGB",
        "blockCount",
        "blockSizes",
        "blockStarts",
    ],
    &[
        As::Text,
        As::Integer,
        As::Integer,
        As::Text,
        As::Real,
        As::Text,
        As::Integer,
        As::Integer,
        As::Text,
        As::Integer,
        As::Text,
        As::Text,
    ],
);

static VCF: Columns = Columns::new(
    &[
        "contig", "pos", "id", "ref", "alt", "qual", "filter", "info", "format",
    ],
    &[
        As::Text,
        As::Integer,
        As::Text,
        As::Text,
        As::Text,
        As::Text,
        As::Text,
        As::Text,
        As::Text,
    ],
);

/// `int(b"...")`
pub(super) fn integer<'py>(py: Python<'py>, text: &[u8]) -> PyResult<Bound<'py, PyAny>> {
    let digits = text.strip_prefix(b"-").unwrap_or(text);
    if !digits.is_empty() && digits.len() < 19 && digits.iter().all(u8::is_ascii_digit) {
        let (value, _) = parse_integer(text, 10);
        return Ok(value.into_pyobject(py)?.into_any());
    }
    py.get_type::<PyInt>().call1((PyBytes::new(py, text),))
}

/// `float(b"...")`
pub(super) fn real<'py>(py: Python<'py>, text: &[u8]) -> PyResult<Bound<'py, PyAny>> {
    let plain = text.iter().all(|c| c.is_ascii_digit() || *c == b'.');
    let value = std::str::from_utf8(text).ok().filter(|_| plain);
    match value.and_then(|text| text.parse::<f64>().ok()) {
        Some(value) => Ok(PyFloat::new(py, value).into_any()),
        None => py.get_type::<PyFloat>().call1((PyBytes::new(py, text),)),
    }
}

/// `atoi`
pub(super) fn atoi(text: &[u8]) -> i32 {
    parse_integer(text, 10).0 as i32
}

fn not_set(name: &str) -> PyErr {
    PyKeyError::new_err(format!("field {name} not set"))
}

/// Value of a named field.
fn named<'py>(
    row: &TupleProxy,
    py: Python<'py>,
    columns: &Columns,
    i: usize,
) -> PyResult<Bound<'py, PyAny>> {
    if i >= row.len() {
        return Err(not_set(columns.names[i]));
    }
    let field = row.field(i).unwrap_or_default();
    match columns.kinds[i] {
        As::Text => Ok(row.encoding.decode(py, field)?.into_any()),
        As::Integer => integer(py, field),
        As::Real => real(py, field),
    }
}

#[pyclass(module = "rubam.compat.pysam.libctabixproxies", extends = TupleProxy, subclass)]
pub(super) struct NamedTupleProxy;

/// Number and type of a field, in the map of a class.
fn look_up<'py>(
    slf: &Bound<'py, PyAny>,
    key: &Bound<'py, PyAny>,
) -> PyResult<(i32, Bound<'py, PyAny>)> {
    slf.get_type()
        .getattr("map_key2field")?
        .get_item(key)?
        .extract()
}

#[pymethods]
impl NamedTupleProxy {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn py_new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<PyClassInitializer<Self>> {
        let row = TupleProxy::new(Kind::Named, Encoding::given(encoding)?);
        Ok(PyClassInitializer::from(row).add_subclass(Self))
    }

    #[classattr]
    fn map_key2field(py: Python<'_>) -> Py<PyDict> {
        PyDict::new(py).unbind()
    }

    fn __getattr__<'py>(
        slf: &Bound<'py, Self>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let py = slf.py();
        let (i, kind) = look_up(slf.as_any(), key)?;
        let row = slf.as_super().borrow();
        let i = i as usize;
        if i >= row.len() {
            return Err(not_set(&key.str()?.to_cow()?));
        }
        let field = row.field(i).unwrap_or_default();
        if kind.is(py.get_type::<PyString>()) {
            return Ok(row.encoding.decode(py, field)?.into_any());
        }
        kind.call1((PyBytes::new(py, field),))
    }

    /// set attribute.
    fn __setattr__(
        slf: &Bound<'_, Self>,
        key: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let (i, _) = look_up(slf.as_any(), key)?;
        let mut row = slf.as_super().try_borrow_mut()?;
        if i64::from(i) >= row.len() as i64 {
            return Err(not_set(&key.str()?.to_cow()?));
        }
        let i = i64::from(i) + row.kind.offset() as i64;
        row.put(i, Some(value.str()?.as_any()))
    }
}

/// Proxy class for access to Bed fields.
///
/// This class represents a BED entry for fast read-access.
#[pyclass(module = "rubam.compat.pysam.libctabixproxies", extends = NamedTupleProxy, subclass)]
pub(super) struct BedProxy;

/// Properties for the fields: `__getattr__` is only called after a failure,
/// which is slow.
macro_rules! properties {
    ($class:ident, $get:path, $($name:ident $method:ident $i:literal,)*) => {
        $(#[pymethods]
        impl $class {
            #[getter($name)]
            fn $method<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
                $get(slf, $i)
            }
        })*
    };
}
pub(super) use properties;

fn bed_field<'py>(slf: &Bound<'py, BedProxy>, i: usize) -> PyResult<Bound<'py, PyAny>> {
    named(&slf.as_super().as_super().borrow(), slf.py(), &BED, i)
}

properties! { BedProxy, bed_field,
    contig contig 0,
    start start 1,
    end end 2,
    name name 3,
    score score 4,
    strand strand 5,
    thickStart thick_start 6,
    thickEnd thick_end 7,
    itemRGB item_rgb 8,
    blockCount block_count 9,
    blockSizes block_sizes 10,
    blockStarts block_starts 11,
}

#[pymethods]
impl BedProxy {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn py_new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<PyClassInitializer<Self>> {
        Ok(Self::create(Encoding::given(encoding)?))
    }

    #[classattr]
    fn map_key2field(py: Python<'_>) -> PyResult<Py<PyDict>> {
        BED.map(py)
    }

    /// set attribute.
    fn __setattr__(
        slf: &Bound<'_, Self>,
        key: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let column = BED.find(key);
        if matches!(column, Some(1 | 2)) {
            c_int::<u32>(value, "uint32_t")?;
        }
        let i = match column {
            Some(i) => i as i64,
            None => i64::from(look_up(slf.as_any(), key)?.0),
        };
        let text = value.str()?;
        let mut row = slf.as_super().as_super().try_borrow_mut()?;
        row.put(i, Some(text.as_any()))
    }
}

impl BedProxy {
    pub(super) fn create(encoding: Encoding) -> PyClassInitializer<Self> {
        PyClassInitializer::from(TupleProxy::new(Kind::Bed, encoding))
            .add_subclass(NamedTupleProxy)
            .add_subclass(Self)
    }
}

/// Proxy class for access to VCF fields.
///
/// The genotypes are accessed via a numeric index.
/// Sample headers are not available.
#[pyclass(module = "rubam.compat.pysam.libctabixproxies", extends = NamedTupleProxy, subclass)]
pub(super) struct VCFProxy {
    pos: u32,
}

/// VCF counts from 1.
fn read_pos(row: &TupleProxy) -> u32 {
    atoi(row.field(1).unwrap_or_default()).wrapping_sub(1) as u32
}

fn vcf_field<'py>(slf: &Bound<'py, VCFProxy>, i: usize) -> PyResult<Bound<'py, PyAny>> {
    named(&slf.as_super().as_super().borrow(), slf.py(), &VCF, i)
}

properties! { VCFProxy, vcf_field,
    contig contig 0,
    id id 2,
    r#ref reference 3,
    alt alt 4,
    qual qual 5,
    filter filter 6,
    info info 7,
    format format 8,
}

#[pymethods]
impl VCFProxy {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn py_new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<PyClassInitializer<Self>> {
        Ok(Self::create(Encoding::given(encoding)?))
    }

    #[classattr]
    fn map_key2field(py: Python<'_>) -> PyResult<Py<PyDict>> {
        VCF.map(py)
    }

    /// feature end (in 0-based open/closed coordinates).
    #[getter]
    fn pos(&self) -> u32 {
        self.pos
    }

    /// set attribute.
    fn __setattr__(
        slf: &Bound<'_, Self>,
        key: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let column = VCF.find(key);
        let text = if column == Some(1) {
            slf.try_borrow_mut()?.pos = c_int(value, "uint32_t")?;
            value.add(1)?.str()?
        } else {
            value.str()?
        };
        let i = match column {
            Some(i) => i as i64,
            None => i64::from(look_up(slf.as_any(), key)?.0),
        };
        let mut row = slf.as_super().as_super().try_borrow_mut()?;
        row.put(i, Some(text.as_any()))
    }
}

impl VCFProxy {
    pub(super) fn create(encoding: Encoding) -> PyClassInitializer<Self> {
        PyClassInitializer::from(TupleProxy::new(Kind::Vcf, encoding))
            .add_subclass(NamedTupleProxy)
            .add_subclass(Self { pos: 0 })
    }
}

/// A row of VCF whose fields are read by a class in Python.
#[pyclass(module = "rubam._rubam", extends = TupleProxy, subclass)]
pub(super) struct GenotypesProxy;

#[pymethods]
impl GenotypesProxy {
    #[new]
    fn py_new(encoding: &Bound<'_, PyAny>) -> PyResult<PyClassInitializer<Self>> {
        let row = TupleProxy::new(Kind::Vcf, Encoding::new(encoding)?);
        Ok(PyClassInitializer::from(row).add_subclass(Self))
    }

    fn _load(slf: &Bound<'_, Self>, line: &[u8]) -> PyResult<()> {
        load(slf.as_any(), line)
    }

    #[getter]
    fn _line<'py>(slf: &Bound<'py, Self>) -> Bound<'py, PyBytes> {
        PyBytes::new(slf.py(), &slf.as_super().borrow().line)
    }

    #[getter]
    fn _pos(slf: &Bound<'_, Self>) -> u32 {
        read_pos(&slf.as_super().borrow())
    }

    fn _field<'py>(slf: &Bound<'py, Self>, i: usize) -> PyResult<Bound<'py, PyBytes>> {
        let row = slf.as_super().borrow();
        let field = row.field(i).ok_or_else(out_of_range)?;
        Ok(PyBytes::new(slf.py(), field))
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let classes: [Bound<'_, PyType>; 6] = [
        m.py().get_type::<TupleProxy>(),
        m.py().get_type::<TupleProxyIterator>(),
        m.py().get_type::<NamedTupleProxy>(),
        m.py().get_type::<BedProxy>(),
        m.py().get_type::<VCFProxy>(),
        m.py().get_type::<GenotypesProxy>(),
    ];
    for class in classes {
        m.add(class.name()?, class)?;
    }
    Ok(())
}
