//! Conversions between Python and C values, with the errors of Cython.

use pyo3::{
    exceptions::{PyOverflowError, PyTypeError, PyUnicodeDecodeError},
    intern,
    prelude::*,
    sync::PyOnceLock,
    types::{PyBytes, PyInt, PyString, PyType},
};

/// The integer as C stores it. `name` is the C type, for the messages.
pub(crate) fn c_int<T: TryFrom<i64>>(value: &Bound<'_, PyAny>, name: &str) -> PyResult<T> {
    let converted;
    let value = if value.is_instance_of::<PyInt>() {
        value
    } else {
        converted = to_int(value)?;
        &converted
    };
    let signed = T::try_from(-1).is_ok();
    let error = match value.extract::<i64>() {
        Ok(n) => match T::try_from(n) {
            Ok(n) => return Ok(n),
            Err(_) if n < 0 && !signed => format!("can't convert negative value to {name}"),
            Err(_) => format!("value too large to convert to {name}"),
        },
        Err(_) if signed => "Python int too large to convert to C long".to_owned(),
        Err(_) if value.lt(0)? => format!("can't convert negative value to {name}"),
        Err(_) => "Python int too large to convert to C unsigned long".to_owned(),
    };
    Err(PyOverflowError::new_err(error))
}

/// An integer of C, as an argument.
pub(crate) struct CInt<T>(pub(crate) T);

impl<'py, T: TryFrom<i64>> FromPyObject<'_, 'py> for CInt<T> {
    type Error = PyErr;

    fn extract(value: Borrowed<'_, 'py, PyAny>) -> PyResult<Self> {
        let name = if size_of::<T>() == 4 {
            "int"
        } else {
            "int64_t"
        };
        c_int(&value, name).map(Self)
    }
}

/// An argument of which only the truth value matters.
pub(crate) struct Truth(pub(crate) bool);

impl<'py> FromPyObject<'_, 'py> for Truth {
    type Error = PyErr;

    fn extract(value: Borrowed<'_, 'py, PyAny>) -> PyResult<Self> {
        value.is_truthy().map(Self)
    }
}

fn to_int<'py>(value: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    if !value.get_type().hasattr("__int__")? {
        return Err(PyTypeError::new_err("an integer is required"));
    }
    let number = value.call_method0("__int__")?;
    if number.is_instance_of::<PyInt>() {
        return Ok(number);
    }
    Err(PyTypeError::new_err(format!(
        "__int__ returned non-int (type {})",
        number.get_type().name()?
    )))
}

fn helper<'py>(py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyAny>> {
    py.import("rubam.compat.pysam.libcutils")?.getattr(name)
}

/// Text of a file, decoded with the error handler the user chose.
/// What C code sees of a text: it ends at the first zero.
pub(crate) fn c_text(bytes: &[u8]) -> &[u8] {
    // `contains` is much faster than `split`.
    match bytes.contains(&0) {
        true => bytes.split(|&c| c == 0).next().unwrap_or_default(),
        false => bytes,
    }
}

pub(crate) fn to_text<'py>(py: Python<'py>, bytes: &[u8]) -> PyResult<Bound<'py, PyString>> {
    if let Ok(text) = PyString::from_bytes(py, bytes) {
        return Ok(text);
    }
    let text = helper(py, "force_str")?.call1((PyBytes::new(py, bytes),))?;
    Ok(text.cast_into()?)
}

pub(crate) fn ascii<'py>(py: Python<'py>, bytes: &[u8]) -> PyResult<Bound<'py, PyString>> {
    if bytes.is_ascii() {
        return to_text(py, bytes);
    }
    let at = bytes.iter().take_while(|c| c.is_ascii()).count();
    Err(PyUnicodeDecodeError::new_err((
        "ascii",
        PyBytes::new(py, bytes).unbind(),
        at,
        at + 1,
        "ordinal not in range(128)",
    )))
}

/// `force_bytes`: None stays None.
pub(crate) fn force_bytes<'py>(value: &Bound<'py, PyAny>) -> PyResult<Option<Bound<'py, PyBytes>>> {
    if let Ok(text) = value.cast::<PyString>() {
        if let Ok(bytes) = text.encode_utf8() {
            return Ok(Some(bytes));
        }
    } else if let Ok(bytes) = value.cast::<PyBytes>() {
        return Ok(Some(bytes.clone()));
    }
    let bytes = helper(value.py(), "force_bytes")?.call1((value,))?;
    if bytes.is_none() {
        return Ok(None);
    }
    Ok(Some(bytes.cast_into()?))
}

pub(crate) fn to_bytes(value: &Bound<'_, PyAny>) -> PyResult<Option<Vec<u8>>> {
    Ok(force_bytes(value)?.map(|bytes| bytes.as_bytes().to_vec()))
}

pub(crate) fn array_type(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    static ARRAY: PyOnceLock<Py<PyType>> = PyOnceLock::new();
    ARRAY.import(py, "array", "array")
}

/// `array.array` of that type code, from its bytes.
pub(crate) fn array<'py>(py: Python<'py>, code: u8, data: &[u8]) -> PyResult<Bound<'py, PyAny>> {
    let code = match code {
        b'B' => intern!(py, "B").clone(),
        _ => char::from(code).into_pyobject(py)?,
    };
    array_type(py)?.call1((code, PyBytes::new(py, data)))
}
