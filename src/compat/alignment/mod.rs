//! Alignments: headers, records, files and pileups.

use pyo3::prelude::*;

mod aliases;
mod cigar;
mod file;
mod header;
mod pileup;
mod segment;
mod tags;

pub(crate) use file::{AlignmentIndex, Region};
pub(crate) use header::AlignmentHeader;
pub(crate) use segment::AlignedSegment;

#[pyfunction]
fn reverse_complement<'py>(seq: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    segment::reverse_complement_of(seq)
}

#[pyfunction]
fn reverse_complement_inplace(seq: &Bound<'_, PyAny>) -> PyResult<()> {
    segment::reverse_complement_inplace(seq)
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(reverse_complement, m)?)?;
    m.add_function(wrap_pyfunction!(reverse_complement_inplace, m)?)?;
    m.add_class::<AlignmentHeader>()?;
    m.add_class::<AlignedSegment>()?;
    pileup::register(m)?;
    file::register(m)
}
