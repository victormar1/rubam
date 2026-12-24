//! Classes behind the Python package `rubam.compat.pysam`.
//!
//! Behaviour, messages and names are those of pysam and htslib, whose sources
//! this module follows. `rubam/compat/pysam/NOTICE` holds their licenses.

use pyo3::prelude::*;

mod alignment;
mod commands;
mod convert;
pub(crate) mod handle;
mod table;
mod variant;

pub(crate) use handle::{interruption, os_error, raised, HtsHandle, Stream};

/// Sets the level of the messages, and returns the previous one.
#[pyfunction]
fn set_verbosity(level: i32) -> i32 {
    crate::hts::log::set_level(level)
}

#[pyfunction]
fn get_verbosity() -> i32 {
    crate::hts::log::level()
}

/// A message about something that is not an error yet.
#[pyfunction]
fn warn(context: &str, message: &str) {
    crate::hts::log::warning!(context, "{message}");
}

pub(crate) fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "_pysam")?;
    m.add_class::<HtsHandle>()?;
    m.add_function(wrap_pyfunction!(set_verbosity, &m)?)?;
    m.add_function(wrap_pyfunction!(get_verbosity, &m)?)?;
    m.add_function(wrap_pyfunction!(warn, &m)?)?;
    alignment::register(&m)?;
    variant::register(&m)?;
    table::register(&m)?;
    commands::register(&m)?;
    parent.add_submodule(&m)
}
