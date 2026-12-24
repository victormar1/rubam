//! Variants: headers, records and files.
//!
//! Locks are taken in the order stream, then header. Under a header lock only
//! strings are created: other objects may start the garbage collector, thus a
//! finalizer that would wait for the same lock.

use pyo3::{
    exceptions::{PyKeyError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    types::{PyBytes, PyDict, PyString, PyTuple},
    PyClass,
};
use std::{
    cell::RefCell,
    ops::Deref,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};

use super::convert::{c_int, to_bytes, to_text as text};

pub(super) mod file;
mod header;
mod record;
mod sample;
mod values;

/// A name given by Python.
enum Name<'py> {
    Genotype,
    Encoded(Bound<'py, PyBytes>),
    Own(Vec<u8>),
}

impl Deref for Name<'_> {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        match self {
            Self::Genotype => b"GT",
            Self::Encoded(bytes) => bytes.as_bytes(),
            Self::Own(bytes) => bytes,
        }
    }
}

/// A `str` and its bytes.
type Known = Option<(Py<PyAny>, Py<PyBytes>)>;

thread_local! {
    /// Programs look the same few names up for every record.
    static KNOWN: RefCell<[Known; 16]> = const { RefCell::new([const { None }; 16]) };
}

/// The bytes of a `str`.
fn encoded<'py>(object: &Bound<'py, PyAny>, s: &Bound<'py, PyString>) -> PyResult<Name<'py>> {
    const LONGEST: usize = 32;

    let py = object.py();
    let place = (object.as_ptr() as usize >> 4) % 16;
    // No Python code runs here: only `str` and `bytes` are released.
    let found = KNOWN.with_borrow(|known| match &known[place] {
        Some((name, bytes)) if name.is(object) => Some(bytes.bind(py).clone()),
        _ => None,
    });
    if let Some(bytes) = found {
        return Ok(Name::Encoded(bytes));
    }
    let Ok(bytes) = s.encode_utf8() else {
        // The error handler chosen by the user may accept it.
        return Ok(Name::Own(to_bytes(object)?.unwrap_or_default()));
    };
    if bytes.as_bytes().len() <= LONGEST && object.is_exact_instance_of::<PyString>() {
        let known = (object.clone().unbind(), bytes.clone().unbind());
        KNOWN.with_borrow_mut(|names| names[place] = Some(known));
    }
    Ok(Name::Encoded(bytes))
}

/// Text given as `str` or `bytes` (`force_bytes`).
fn bytes_of<'py>(object: &Bound<'py, PyAny>) -> PyResult<Name<'py>> {
    // Python keeps one copy of the names written in programs.
    if object.is(intern!(object.py(), "GT")) {
        return Ok(Name::Genotype);
    }
    if let Ok(s) = object.cast::<PyString>() {
        return encoded(object, s);
    }
    if let Ok(bytes) = object.cast::<PyBytes>() {
        return Ok(Name::Encoded(bytes.clone()));
    }
    Err(PyTypeError::new_err(if object.is_none() {
        "expected bytes, NoneType found"
    } else {
        "Argument must be string, bytes or unicode."
    }))
}

/// `str` of a name, that must be UTF-8.
fn name<'py>(py: Python<'py>, bytes: &[u8]) -> PyResult<Bound<'py, PyString>> {
    match std::str::from_utf8(bytes) {
        Ok(s) => Ok(PyString::new(py, s)),
        Err(_) => {
            let decoded = PyBytes::new(py, bytes).call_method0("decode")?;
            Ok(decoded.cast_into()?)
        }
    }
}

/// `KeyError("<message>: <key>")`
fn unknown_key(message: &str, key: &Bound<'_, PyAny>) -> PyErr {
    match key.str() {
        Ok(key) => PyKeyError::new_err(format!("{message}: {key}")),
        Err(e) => e,
    }
}

fn not_from_python<T>() -> PyResult<T> {
    Err(PyTypeError::new_err(
        "This class cannot be instantiated from Python",
    ))
}

fn wrong_type<T: PyClass>(argument: &str, given: &Bound<'_, PyAny>) -> PyErr {
    let name = |t: Bound<'_, pyo3::types::PyType>| t.name().map(|n| n.to_string());
    let wanted = name(given.py().get_type::<T>()).unwrap_or_default();
    let given = name(given.get_type()).unwrap_or_default();
    PyTypeError::new_err(format!(
        "Argument '{argument}' has incorrect type (expected pysam.libcbcf.{wanted}, got {given})"
    ))
}

/// An argument that must be an object of this type, or None.
fn typed_argument<'a, 'py, T: PyClass>(
    argument: &str,
    given: &'a Bound<'py, PyAny>,
) -> PyResult<Option<&'a Bound<'py, T>>> {
    match given.cast::<T>() {
        _ if given.is_none() => Ok(None),
        Ok(object) => Ok(Some(object)),
        Err(_) => Err(wrong_type::<T>(argument, given)),
    }
}

/// `other` of a comparison, that must have the type of `self`.
fn same_type<'a, 'py, T: PyClass>(other: &'a Bound<'py, PyAny>) -> PyResult<&'a Bound<'py, T>> {
    typed_argument("other", other)?.ok_or_else(|| wrong_type::<T>("other", other))
}

type Step = dyn Fn(Python<'_>, usize) -> PyResult<Option<Py<PyAny>>> + Send + Sync;

/// Gives items one by one: what comes after an error is not computed.
#[pyclass(module = "rubam._rubam", name = "generator", frozen)]
struct Items {
    at: AtomicUsize,
    end: usize,
    step: Box<Step>,
}

impl Items {
    /// Calls `step` with the numbers up to `end`. Those without an item are
    /// skipped.
    fn new<F>(end: usize, step: F) -> Self
    where
        F: Fn(Python<'_>, usize) -> PyResult<Option<Py<PyAny>>> + Send + Sync + 'static,
    {
        Self {
            at: AtomicUsize::new(0),
            end,
            step: Box::new(step),
        }
    }

    fn list(self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let mut out = Vec::with_capacity(self.end);
        while let Some(item) = self.__next__(py)? {
            out.push(item);
        }
        Ok(out)
    }
}

#[pymethods]
impl Items {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        loop {
            // Only the thread that holds the interpreter comes here.
            let at = self.at.load(Relaxed);
            if at >= self.end {
                return Ok(None);
            }
            self.at.store(at + 1, Relaxed);
            if let Some(item) = (self.step)(py, at)? {
                return Ok(Some(item));
            }
        }
    }
}

/// Methods of the mappings whose values are found by name: the class has
/// `names`, which lists the names, and `__getitem__`.
macro_rules! mapping {
    ($class:ident, $keys:literal, $values:literal, $items:literal) => {
        impl $class {
            fn each<F>(slf: &Bound<'_, Self>, f: F) -> PyResult<$crate::compat::variant::Items>
            where
                F: Fn(&Bound<'_, Self>, &Bound<'_, PyAny>) -> PyResult<Py<PyAny>>
                    + Send
                    + Sync
                    + 'static,
            {
                let names = slf.get().names(slf.py())?;
                let view = slf.clone().unbind();
                Ok($crate::compat::variant::Items::new(
                    names.len(),
                    move |py, i| f(view.bind(py), names[i].bind(py)).map(Some),
                ))
            }

            fn pair(slf: &Bound<'_, Self>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
                let pair = (key, slf.as_any().get_item(key)?);
                Ok(pair.into_pyobject(slf.py())?.into_any().unbind())
            }
        }

        #[pymethods]
        impl $class {
            fn __iter__(slf: &Bound<'_, Self>) -> PyResult<$crate::compat::variant::Items> {
                Self::each(slf, |_, key| Ok(key.clone().unbind()))
            }

            /// Return the value of `key`, or `default` if it is not present.
            #[pyo3(signature = (key, default = None))]
            fn get<'py>(
                slf: &Bound<'py, Self>,
                key: &Bound<'py, PyAny>,
                default: Option<Bound<'py, PyAny>>,
            ) -> PyResult<Option<Bound<'py, PyAny>>> {
                match slf.as_any().get_item(key) {
                    Ok(value) => Ok(Some(value)),
                    Err(e) if e.is_instance_of::<pyo3::exceptions::PyKeyError>(slf.py()) => {
                        Ok(default)
                    }
                    Err(e) => Err(e),
                }
            }

            #[doc = concat!("Return an iterator over the ", $keys, ".")]
            fn iterkeys(slf: &Bound<'_, Self>) -> PyResult<$crate::compat::variant::Items> {
                Self::__iter__(slf)
            }

            #[doc = concat!("Return an iterator over the ", $values, ".")]
            fn itervalues(slf: &Bound<'_, Self>) -> PyResult<$crate::compat::variant::Items> {
                Self::each(slf, |view, key| Ok(view.as_any().get_item(key)?.unbind()))
            }

            #[doc = concat!("Return an iterator over the ", $items, " pairs.")]
            fn iteritems(slf: &Bound<'_, Self>) -> PyResult<$crate::compat::variant::Items> {
                Self::each(slf, Self::pair)
            }

            #[doc = concat!("Return a list of the ", $keys, ".")]
            fn keys(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
                self.names(py)
            }

            #[doc = concat!("Return a list of the ", $values, ".")]
            fn values(slf: &Bound<'_, Self>) -> PyResult<Vec<Py<PyAny>>> {
                Self::itervalues(slf)?.list(slf.py())
            }

            #[doc = concat!("Return a list of the ", $items, " pairs.")]
            fn items(slf: &Bound<'_, Self>) -> PyResult<Vec<Py<PyAny>>> {
                Self::iteritems(slf)?.list(slf.py())
            }
        }
    };
}

/// For the objects that can change and are equal to others.
macro_rules! unhashable {
    ($($class:ident)*) => {
        $(#[pymethods]
        impl $class {
            #[classattr]
            #[pyo3(name = "__hash__")]
            fn hash() -> Option<i32> {
                None
            }
        })*
    };
}

/// `reversed`, by the numbers of the items.
macro_rules! reversible {
    ($($class:ident)*) => {
        $(#[pymethods]
        impl $class {
            fn __reversed__(slf: &Bound<'_, Self>) -> PyResult<$crate::compat::variant::Items> {
                let size = slf.len()?;
                let view = slf.clone().into_any().unbind();
                Ok($crate::compat::variant::Items::new(size, move |py, i| {
                    view.bind(py).get_item(size - 1 - i).map(|item| Some(item.unbind()))
                }))
            }
        })*
    };
}

/// `in` for the mappings that look the key up.
macro_rules! contains {
    ($class:ident) => {
        #[pymethods]
        impl $class {
            fn __contains__(slf: &Bound<'_, Self>, key: &Bound<'_, PyAny>) -> PyResult<bool> {
                match slf.as_any().get_item(key) {
                    Ok(_) => Ok(true),
                    Err(e) if e.is_instance_of::<pyo3::exceptions::PyKeyError>(slf.py()) => {
                        Ok(false)
                    }
                    Err(e) => Err(e),
                }
            }
        }
    };
}

/// `update` and `pop`, on top of item assignment and deletion.
macro_rules! mutable {
    ($class:ident) => {
        #[pymethods]
        impl $class {
            /// Update the values from a mapping or from `(key, value)` pairs,
            /// then from the keyword arguments.
            #[pyo3(
                        signature = (items = $crate::compat::variant::Default::Nothing, **kwargs),
                        text_signature = "($self, items=None, **kwargs)"
                    )]
            fn update(
                slf: &Bound<'_, Self>,
                items: $crate::compat::variant::Default,
                kwargs: Option<&Bound<'_, pyo3::types::PyDict>>,
            ) -> PyResult<()> {
                let items = items.given(slf.py());
                $crate::compat::variant::update(items, kwargs, |key, value| {
                    slf.set_item(key, value)
                })
            }

            /// Remove `key` and return its value. Without it, return
            /// `default` if it is given, or raise KeyError.
            #[pyo3(signature = (key, default = $crate::compat::variant::Default::Nothing))]
            fn pop(
                slf: &Bound<'_, Self>,
                key: &Bound<'_, PyAny>,
                default: $crate::compat::variant::Default,
            ) -> PyResult<Py<PyAny>> {
                let slf = slf.as_any();
                let value = slf.get_item(key).and_then(|value| {
                    slf.del_item(key)?;
                    Ok(value.unbind())
                });
                match value {
                    Err(e) if e.is_instance_of::<pyo3::exceptions::PyKeyError>(slf.py()) => {
                        default.or(e)
                    }
                    value => value,
                }
            }
        }
    };
}

/// Deletion of the properties that can only be set.
macro_rules! no_deleter {
    ($class:ident { $($property:ident => $function:ident,)* }) => {
        #[pymethods]
        impl $class {
            $(#[deleter($property)]
            fn $function(&self) -> PyResult<()> {
                Err(pyo3::exceptions::PyNotImplementedError::new_err("__del__"))
            })*
        }
    };
}
/// `copy.copy` of a view: another view of the same object.
macro_rules! copies {
    ($class:ident { $object:ident | $($field:ident),* }) => {
        #[pymethods]
        impl $class {
            fn __copy__(&self, py: Python<'_>) -> Self {
                Self {
                    $object: self.$object.clone_ref(py),
                    $($field: self.$field,)*
                }
            }
        }
    };
}
use {contains, copies, mapping, mutable, no_deleter, reversible, unhashable};

/// An optional argument for which `None` is a value like another one.
enum Default {
    Nothing,
    Value(Py<PyAny>),
}

impl Default {
    fn given(self, py: Python<'_>) -> Option<Bound<'_, PyAny>> {
        match self {
            Self::Nothing => None,
            Self::Value(value) => Some(value.into_bound(py)),
        }
    }

    fn or(self, error: PyErr) -> PyResult<Py<PyAny>> {
        match self {
            Self::Nothing => Err(error),
            Self::Value(value) => Ok(value),
        }
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for Default {
    type Error = PyErr;

    fn extract(object: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        Ok(Self::Value(object.to_owned().unbind()))
    }
}

/// `key, value = pair`
fn unpack_pair<'py>(pair: &Bound<'py, PyAny>) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyAny>)> {
    if let Ok(pair) = pair.cast_exact::<PyTuple>() {
        if pair.len() == 2 {
            return Ok((pair.get_item(0)?, pair.get_item(1)?));
        }
    }
    let mut items = pair.try_iter()?;
    let mut next = |i: usize| {
        items.next().unwrap_or_else(|| {
            Err(PyValueError::new_err(format!(
                "need more than {i} value{} to unpack",
                if i == 1 { "" } else { "s" }
            )))
        })
    };
    let pair = (next(0)?, next(1)?);
    match items.next() {
        None => Ok(pair),
        Some(extra) => extra.and(Err(PyValueError::new_err(
            "too many values to unpack (expected 2)",
        ))),
    }
}

/// `dict.update`, for an object whose items are given to `set`.
fn update<'py>(
    items: Option<Bound<'py, PyAny>>,
    kwargs: Option<&Bound<'py, PyDict>>,
    set: impl Fn(&Bound<'py, PyAny>, &Bound<'py, PyAny>) -> PyResult<()>,
) -> PyResult<()> {
    if let Some(items) = items {
        let pairs = if let Ok(items) = items.cast_exact::<PyDict>() {
            items.items().into_any()
        } else if items.hasattr("items")? {
            items.call_method0("items")?
        } else {
            items
        };
        for pair in pairs.try_iter()? {
            let (key, value) = unpack_pair(&pair?)?;
            set(&key, &value)?;
        }
    }
    if let Some(kwargs) = kwargs {
        for pair in kwargs.items() {
            let (key, value) = unpack_pair(&pair)?;
            set(&key, &value)?;
        }
    }
    Ok(())
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    header::register(m)?;
    record::register(m)?;
    sample::register(m)?;
    file::register(m)
}
