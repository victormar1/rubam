//! GTF and GFF3 rows, whose last field holds named attributes.

use super::{
    proxy::{
        atoi, compare, integer, load, properties, real, Columns, Kind, NamedTupleProxy, TupleProxy,
    },
    text::Encoding,
};
use crate::compat::convert::{c_int, to_text};
use pyo3::{
    exceptions::{PyIndexError, PyKeyError, PyNotImplementedError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    pyclass::{CompareOp, PyClass},
    types::{PyBytes, PyDict, PyFloat, PyInt, PyIterator, PyList, PyString, PyTuple},
};

static COLUMNS: Columns = Columns::of(&[
    "contig",
    "source",
    "feature",
    "start",
    "end",
    "score",
    "strand",
    "frame",
    "attributes",
]);
const START: usize = 3;
const END: usize = 4;
const ATTRIBUTES: usize = 8;

/// Proxy class for access to GTF fields.
///
/// This class represents a GTF entry for fast read-access.
/// Write-access has been added as well, though some care must
/// be taken. If any of the string fields (contig, source, ...)
/// are set, the new value is tied to the lifetime of the
/// argument that was supplied.
///
/// The only exception is the attributes field when set from
/// a dictionary - this field will manage its own memory.
///
#[pyclass(module = "rubam.compat.pysam.libctabixproxies", extends = NamedTupleProxy, subclass)]
#[derive(Default)]
pub(super) struct GTFProxy {
    /// Attributes once they are parsed. Changes go there, and to the row when
    /// it is asked for.
    attributes: Option<Py<PyAny>>,
}

fn row<'a, 'py>(slf: &'a Bound<'py, GTFProxy>) -> &'a Bound<'py, TupleProxy> {
    slf.as_super().as_super()
}

/// White space of Python.
fn is_space(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

fn strip(text: &str) -> &str {
    text.trim_matches(is_space)
}

/// A number loses its decimals, as `int(float(text))` does. Other texts stay.
fn number<'py>(py: Python<'py>, text: &str) -> PyResult<Bound<'py, PyAny>> {
    if text.len() < 16 && !text.is_empty() && text.bytes().all(|c| c.is_ascii_digit()) {
        return integer(py, text.as_bytes());
    }
    let refused =
        |e: &PyErr| e.is_instance_of::<PyValueError>(py) || e.is_instance_of::<PyTypeError>(py);
    match py.get_type::<PyFloat>().call1((text,)) {
        Ok(value) => match py.get_type::<PyInt>().call1((&value,)) {
            Err(e) if refused(&e) => Ok(value),
            other => other,
        },
        Err(e) if refused(&e) => Ok(PyString::new(py, text).into_any()),
        Err(e) => Err(e),
    }
}

/// `text[0]`, with the error of Python.
fn quoted(text: &str) -> PyResult<Option<&str>> {
    if text.is_empty() {
        return Err(PyIndexError::new_err("string index out of range"));
    }
    let inside = text.strip_prefix('"').map(|rest| {
        rest.strip_suffix('"')
            .or_else(|| rest.is_empty().then_some(rest))
    });
    Ok(inside.flatten())
}

/// Text of a value, or a number that is not read yet.
enum Value<'a> {
    Text(&'a str),
    Number(&'a str),
}

impl Value<'_> {
    fn object<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        match self {
            Self::Text(text) => Ok(PyString::new(py, text).into_any()),
            Self::Number(text) => number(py, text),
        }
    }
}

/// Gives the names and values of `name "value"; ...`.
fn read_gtf<'a>(
    text: &'a str,
    mut found: impl FnMut(&'a str, Value<'a>) -> PyResult<()>,
) -> PyResult<()> {
    // Values may contain a semicolon, but not one before a space.
    for field in strip(text).split("; ") {
        let field = strip(field);
        let field = field.strip_suffix(';').unwrap_or(field);
        let Some((name, value)) = field.split_once(' ') else {
            return Err(PyIndexError::new_err("list index out of range"));
        };
        let value = strip(value);
        let value = quoted(value)?.map_or(Value::Number(value), Value::Text);
        found(strip(name), value)?;
    }
    Ok(())
}

/// Gives the names and values of `name=value;...`.
fn read_gff3<'a>(
    text: &'a str,
    mut found: impl FnMut(&'a str, Value<'a>) -> PyResult<()>,
) -> PyResult<()> {
    for field in text.split(';').map(strip).filter(|field| !field.is_empty()) {
        let Some((name, value)) = field.split_once('=') else {
            return Err(PyValueError::new_err(
                "not enough values to unpack (expected 2, got 1)",
            ));
        };
        found(strip(name), Value::Number(strip(value)))?;
    }
    Ok(())
}

/// Looks for an attribute without making a dictionary of all of them. `None`
/// if that cannot be done here.
fn find<'py>(slf: &Bound<'py, GTFProxy>, key: &str) -> Option<PyResult<Bound<'py, PyAny>>> {
    let py = slf.py();
    // Classes of users may read attributes their own way.
    let kind = slf.get_type();
    let is_gtf = kind.is(py.get_type::<GTFProxy>());
    if slf.borrow().attributes.is_some() || !(is_gtf || kind.is(py.get_type::<GFF3Proxy>())) {
        return None;
    }
    let row = row(slf).borrow();
    let text = row.field(ATTRIBUTES)?;
    if !(text.is_ascii() || row.encoding.is_utf8()) {
        return None;
    }
    let text = std::str::from_utf8(text).ok()?;
    let mut last = None;
    let keep = |name, value| {
        if name == key {
            last = Some(value);
        }
        Ok(())
    };
    let read = match is_gtf {
        true => read_gtf(text, keep),
        false => read_gff3(text, keep),
    };
    if let Err(e) = read {
        return Some(Err(e));
    }
    last.map(|value| value.object(py))
}

fn to_dot<'py>(value: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyString>> {
    match value.is_none() {
        true => Ok(intern!(value.py(), ".").clone()),
        false => value.str(),
    }
}

/// Value of one of the nine fields.
fn field<'py>(slf: &Bound<'py, GTFProxy>, i: usize) -> PyResult<Bound<'py, PyAny>> {
    let py = slf.py();
    if i == ATTRIBUTES && row(slf).borrow().modified {
        let changed = slf.borrow().attributes.as_ref().map(|d| d.clone_ref(py));
        if let Some(attributes) = changed {
            let text = slf.call_method1("dict2attribute_string", (attributes,))?;
            row(slf).try_borrow_mut()?.put(i as i64, Some(&text))?;
            slf.try_borrow_mut()?.attributes = None;
            return Ok(text);
        }
    }
    let row = row(slf).borrow();
    if i >= row.len() {
        return Err(PyKeyError::new_err("field not set"));
    }
    let text = row.field(i).unwrap_or_default();
    match i {
        0 | ATTRIBUTES => Ok(row.encoding.decode(py, text)?.into_any()),
        START => Ok(atoi(text).wrapping_sub(1).into_pyobject(py)?.into_any()),
        END => integer(py, text),
        _ if text == b"." => Ok(py.None().into_bound(py)),
        5 => match integer(py, text) {
            Err(e) if e.is_instance_of::<PyValueError>(py) => real(py, text),
            other => other,
        },
        7 => integer(py, text),
        _ => Ok(to_text(py, text)?.into_any()),
    }
}

properties! { GTFProxy, field,
    contig contig 0,
    source source 1,
    feature feature 2,
    start start 3,
    end end 4,
    score score 5,
    strand strand 6,
    frame frame 7,
    attributes attributes_field 8,
}

/// The dictionary of the attributes, parsed again if `parse` is true for it.
fn attributes<'py>(
    slf: &Bound<'py, GTFProxy>,
    parse: impl Fn(&Bound<'py, PyAny>) -> PyResult<bool>,
) -> PyResult<Bound<'py, PyAny>> {
    let py = slf.py();
    let known = slf.borrow().attributes.as_ref().map(|d| d.clone_ref(py));
    if let Some(known) = known {
        let known = known.into_bound(py);
        if !parse(&known)? {
            return Ok(known);
        }
    }
    let text = slf.getattr("attributes")?;
    let parsed = slf.call_method1("attribute_string2dict", (text,))?;
    slf.try_borrow_mut()?.attributes = Some(parsed.clone().unbind());
    Ok(parsed)
}

fn is_empty(value: &Bound<'_, PyAny>) -> PyResult<bool> {
    value.is_truthy().map(|full| !full)
}

/// `a < b` or `a <= b` for the places of two rows.
fn before(a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<bool> {
    let place = |row: &Bound<'_, PyAny>| -> PyResult<Py<PyTuple>> {
        let place = (
            row.getattr("contig")?,
            row.getattr("strand")?,
            row.getattr("start")?,
        );
        Ok(place.into_pyobject(row.py())?.unbind())
    };
    let py = a.py();
    let (a, b) = (place(a)?, place(b)?);
    a.bind(py).rich_compare(b.bind(py), op)?.is_truthy()
}

#[pymethods]
impl GTFProxy {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn py_new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<PyClassInitializer<Self>> {
        Ok(Self::create(Kind::Gtf, Encoding::given(encoding)?))
    }

    #[classattr]
    fn separator() -> &'static str {
        "; "
    }

    #[classattr]
    fn map_key2field(py: Python<'_>) -> PyResult<Py<PyDict>> {
        let map = PyDict::new(py);
        let (text, int) = (py.get_type::<PyString>(), py.get_type::<PyInt>());
        for (i, name) in [
            "contig",
            "source",
            "feature",
            "start",
            "end",
            "score",
            "strand",
            "frame",
            "attributes",
        ]
        .into_iter()
        .enumerate()
        {
            let kind = if matches!(i, START | END) {
                &int
            } else {
                &text
            };
            map.set_item(name, (i, (kind, kind)))?;
        }
        Ok(map.unbind())
    }

    /// parse attributes - return as dict
    ///
    /// The dictionary can be modified to update attributes.
    ///
    fn to_dict<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        let mut parsed = false;
        if let Some(known) = &slf.borrow().attributes {
            parsed = known.bind(slf.py()).is_truthy()?;
        }
        let attributes = attributes(slf, is_empty)?;
        if !parsed {
            row(slf).try_borrow_mut()?.modified = true;
        }
        Ok(attributes)
    }

    /// deprecated: use :meth:`to_dict`
    ///
    fn as_dict<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        slf.call_method0("to_dict")
    }

    #[pyo3(name = "asDict", signature = (*args, **kwargs))]
    fn as_dict_too<'py>(
        slf: &Bound<'py, Self>,
        args: &Bound<'py, PyTuple>,
        kwargs: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        slf.call_method("to_dict", args, kwargs)
    }

    /// set attributes from a dictionary.
    fn from_dict(slf: &Bound<'_, Self>, d: &Bound<'_, PyAny>) -> PyResult<()> {
        slf.try_borrow_mut()?.attributes = None;
        let text = slf.call_method1("dict2attribute_string", (d,))?;
        row(slf)
            .try_borrow_mut()?
            .put(ATTRIBUTES as i64, Some(&text))
    }

    #[pyo3(name = "fromDict", signature = (*args, **kwargs))]
    fn from_dict_too<'py>(
        slf: &Bound<'py, Self>,
        args: &Bound<'py, PyTuple>,
        kwargs: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        slf.call_method("from_dict", args, kwargs)
    }

    fn __str__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        let py = slf.py();
        if !row(slf).borrow().modified {
            return row(slf).borrow().show(py);
        }
        let get = |name: &str| slf.getattr(name);
        let fields = PyList::empty(py);
        fields.append(get("contig")?)?;
        fields.append(to_dot(&get("source")?)?)?;
        fields.append(to_dot(&get("feature")?)?)?;
        fields.append(get("start")?.add(1)?.str()?)?;
        fields.append(get("end")?.str()?)?;
        for name in ["score", "strand", "frame"] {
            fields.append(to_dot(&get(name)?)?)?;
        }
        fields.append(get("attributes")?)?;
        intern!(py, "\t").call_method1("join", (fields,))
    }

    /// invert coordinates to negative strand coordinates
    ///
    /// This method will only act if the feature is on the
    /// negative strand.
    fn invert(slf: &Bound<'_, Self>, lcontig: &Bound<'_, PyAny>) -> PyResult<()> {
        let size: i32 = c_int(lcontig, "int")?;
        if slf.getattr("strand")?.get_item(0)?.eq("-")? {
            let (a, b): (i64, i64) = (
                slf.getattr("start")?.extract()?,
                slf.getattr("end")?.extract()?,
            );
            slf.setattr("start", i64::from(size) - a.max(b))?;
            slf.setattr("end", i64::from(size) - a.min(b))?;
        }
        Ok(())
    }

    /// return a list of attributes defined in this entry.
    fn keys<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        attributes(slf, is_empty)?.call_method0("keys")
    }

    fn __getitem__<'py>(
        slf: &Bound<'py, Self>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        Self::__getattr__(slf, key)
    }

    /// Generic lookup of attribute from GFF/GTF attributes
    ///
    fn __getattr__<'py>(
        slf: &Bound<'py, Self>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        if let Some(i) = COLUMNS.find(key) {
            return field(slf, i);
        }
        if let Ok(name) = key.cast::<PyString>() {
            if let Some(value) = find(slf, &name.to_cow()?) {
                return value;
            }
        }
        attributes(slf, |_| Ok(false))?.get_item(key)
    }

    /// convenience method to set an attribute.
    ///
    #[pyo3(name = "setAttribute")]
    fn set_attribute(
        slf: &Bound<'_, Self>,
        name: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        attributes(slf, is_empty)?.set_item(name, value)?;
        row(slf).try_borrow_mut()?.modified = true;
        Ok(())
    }

    /// set attribute.
    fn __setattr__(
        slf: &Bound<'_, Self>,
        key: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let py = slf.py();
        let Some(i) = COLUMNS.find(key) else {
            attributes(slf, |_| Ok(false))?.set_item(key, value)?;
            row(slf).try_borrow_mut()?.modified = true;
            return Ok(());
        };
        let value = match i {
            _ if value.is_none() => PyString::new(py, ".").into_any(),
            START => {
                let start: i32 = c_int(value, "int")?;
                PyString::new(py, &start.wrapping_add(1).to_string()).into_any()
            }
            END => py.get_type::<PyInt>().call1((value,))?.str()?.into_any(),
            5 | 7 => value.str()?.into_any(),
            _ => {
                let encoding = row(slf).borrow().encoding.object(py);
                py.import("rubam.compat.pysam.libcutils")?
                    .call_method1("force_bytes", (value, encoding))?
            }
        };
        row(slf).try_borrow_mut()?.put(i as i64, Some(&value))
    }

    fn __cmp__(slf: &Bound<'_, Self>, other: &Bound<'_, PyAny>) -> PyResult<bool> {
        before(slf.as_any(), other, CompareOp::Lt)
    }

    fn __richcmp__(
        slf: &Bound<'_, Self>,
        other: &Bound<'_, PyAny>,
        op: CompareOp,
    ) -> PyResult<bool> {
        if !other.is_none() && other.cast::<Self>().is_err() {
            return Err(PyTypeError::new_err(format!(
                "Argument 'other' has incorrect type (expected \
                 pysam.libctabixproxies.GTFProxy, got {})",
                other.get_type().name()?
            )));
        }
        let number = match op {
            CompareOp::Lt | CompareOp::Le => return before(slf.as_any(), other, op),
            CompareOp::Eq | CompareOp::Ne if other.is_none() => {
                return Ok(matches!(op, CompareOp::Ne))
            }
            CompareOp::Eq => return Ok(compare(slf.as_any(), other)? == 0),
            CompareOp::Ne => return Ok(compare(slf.as_any(), other)? != 0),
            CompareOp::Gt => 4,
            CompareOp::Ge => 5,
        };
        Err(PyNotImplementedError::new_err(format!(
            "op {number} isn't implemented yet"
        )))
    }

    /// convert dictionary to attribute string in GTF format.
    ///
    fn dict2attribute_string<'py>(
        slf: &Bound<'py, Self>,
        d: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let fields = PyList::empty(slf.py());
        for item in d.call_method0("items")?.try_iter()? {
            let (name, value): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item?.extract()?;
            let (name, text) = (name.str()?, value.str()?);
            let (name, text) = (name.to_cow()?, text.to_cow()?);
            fields.append(match value.is_instance_of::<PyString>() {
                true => format!("{name} \"{text}\""),
                false => format!("{name} {text}"),
            })?;
        }
        let joined = slf.getattr("separator")?.call_method1("join", (fields,))?;
        joined.add(";")
    }

    fn attribute_string2dict<'py>(
        slf: &Bound<'py, Self>,
        s: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let items = slf.call_method1("attribute_string2iterator", (s,))?;
        slf.py()
            .import("collections")?
            .call_method1("OrderedDict", (items,))
    }

    /// convert attribute string in GTF format to records
    /// and iterate over key, value pairs.
    ///
    fn attribute_string2iterator<'py>(
        slf: &Bound<'py, Self>,
        s: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyIterator>> {
        let text = match s.cast::<PyBytes>() {
            Ok(bytes) => row(slf)
                .borrow()
                .encoding
                .decode(slf.py(), bytes.as_bytes())?,
            Err(_) => s.cast::<PyString>()?.clone(),
        };
        let items = PyList::empty(slf.py());
        read_gtf(&text.to_cow()?, |name, value| {
            items.append((name, value.object(slf.py())?))
        })?;
        items.try_iter()
    }
}

impl GTFProxy {
    pub(super) fn create(kind: Kind, encoding: Encoding) -> PyClassInitializer<Self> {
        PyClassInitializer::from(TupleProxy::new(kind, encoding))
            .add_subclass(NamedTupleProxy)
            .add_subclass(Self::default())
    }
}

#[pyclass(module = "rubam.compat.pysam.libctabixproxies", extends = GTFProxy, subclass)]
pub(super) struct GFF3Proxy;

#[pymethods]
impl GFF3Proxy {
    #[new]
    #[pyo3(signature = (encoding=None))]
    fn py_new(encoding: Option<&Bound<'_, PyAny>>) -> PyResult<PyClassInitializer<Self>> {
        Ok(Self::create(Encoding::given(encoding)?))
    }

    /// convert dictionary to attribute string.
    fn dict2attribute_string<'py>(
        slf: &Bound<'py, Self>,
        d: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let fields = PyList::empty(slf.py());
        for item in d.call_method0("items")?.try_iter()? {
            let (name, value): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item?.extract()?;
            let (name, value) = (name.str()?, value.str()?);
            fields.append(format!("{}={}", name.to_cow()?, value.to_cow()?))?;
        }
        intern!(slf.py(), ";").call_method1("join", (fields,))
    }

    /// convert attribute string in GFF3 format to records
    /// and iterate over key, value pairs.
    ///
    fn attribute_string2iterator<'py>(
        slf: &Bound<'py, Self>,
        s: &Bound<'py, PyString>,
    ) -> PyResult<Bound<'py, PyIterator>> {
        let items = PyList::empty(slf.py());
        read_gff3(&s.to_cow()?, |name, value| {
            items.append((name, value.object(slf.py())?))
        })?;
        items.try_iter()
    }
}

impl GFF3Proxy {
    pub(super) fn create(encoding: Encoding) -> PyClassInitializer<Self> {
        GTFProxy::create(Kind::Gff3, encoding).add_subclass(Self)
    }
}

/// A new row of any of the classes.
pub(super) fn present<T: PyClass>(
    py: Python<'_>,
    row: impl Into<PyClassInitializer<T>>,
    line: &[u8],
) -> PyResult<Py<PyAny>> {
    let row = Bound::new(py, row)?.into_any();
    load(&row, line)?;
    Ok(row.unbind())
}
