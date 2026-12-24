//! Encoding of the text of a table.

use crate::compat::convert::to_text;
use pyo3::{
    exceptions::PyTypeError,
    intern,
    prelude::*,
    types::{PyBytes, PyString},
};

/// What a user gave as the encoding of a file. The usual ones need no codec.
#[derive(Default)]
pub(super) enum Encoding {
    #[default]
    Ascii,
    Utf8,
    /// The default of the package, which is UTF-8.
    Missing,
    Other(Py<PyAny>),
}

impl Encoding {
    pub(super) fn new(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        if value.is_none() {
            return Ok(Self::Missing);
        }
        let Ok(name) = value.cast::<PyString>() else {
            return Ok(Self::Other(value.clone().unbind()));
        };
        Ok(match &*name.to_cow()? {
            "ascii" => Self::Ascii,
            "utf-8" => Self::Utf8,
            "" => Self::Missing,
            _ => Self::Other(value.clone().unbind()),
        })
    }

    /// The encoding of an argument, `ascii` if it is not given.
    pub(super) fn given(value: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        value.map_or(Ok(Self::Ascii), Self::new)
    }

    pub(super) fn copy(&self, py: Python<'_>) -> Self {
        match self {
            Self::Ascii => Self::Ascii,
            Self::Utf8 => Self::Utf8,
            Self::Missing => Self::Missing,
            Self::Other(value) => Self::Other(value.clone_ref(py)),
        }
    }

    pub(super) fn is_utf8(&self) -> bool {
        matches!(self, Self::Utf8 | Self::Missing)
    }

    pub(super) fn object(&self, py: Python<'_>) -> Py<PyAny> {
        match self {
            Self::Ascii => intern!(py, "ascii").clone().into_any().unbind(),
            Self::Utf8 => intern!(py, "utf-8").clone().into_any().unbind(),
            Self::Missing => py.None(),
            Self::Other(value) => value.clone_ref(py),
        }
    }

    /// `force_str`: errors are left to the handler the user chose.
    pub(super) fn decode<'py>(
        &self,
        py: Python<'py>,
        bytes: &[u8],
    ) -> PyResult<Bound<'py, PyString>> {
        match self {
            Self::Utf8 | Self::Missing => return to_text(py, bytes),
            Self::Ascii if bytes.is_ascii() => return to_text(py, bytes),
            _ => {}
        }
        let text = py
            .import("rubam.compat.pysam.libcutils")?
            .call_method1("force_str", (PyBytes::new(py, bytes), self.object(py)))?;
        Ok(text.cast_into()?)
    }

    /// `bytes.decode`
    pub(super) fn decode_strictly<'py>(
        &self,
        py: Python<'py>,
        bytes: &[u8],
    ) -> PyResult<Bound<'py, PyAny>> {
        match self {
            Self::Ascii if bytes.is_ascii() => return Ok(to_text(py, bytes)?.into_any()),
            Self::Missing => {
                return Err(PyTypeError::new_err(
                    "decode() argument 'encoding' must be str, not None",
                ))
            }
            _ => {}
        }
        PyBytes::new(py, bytes).call_method1("decode", (self.object(py),))
    }
}
