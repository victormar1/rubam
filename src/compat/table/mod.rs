//! Tabix tables, FASTA, FASTQ and BGZF files.

use pyo3::{exceptions::PyValueError, prelude::*};
use std::{
    io::BufRead,
    sync::{Mutex, MutexGuard, PoisonError},
};

mod bgzf;
mod fasta;
pub(super) use fasta::open_remote;
mod gtf;
mod parser;
mod proxy;
mod rows;
mod tabix;
mod text;

fn file_is_closed() -> PyErr {
    PyValueError::new_err("I/O operation on closed file")
}

fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Whether a file is open, without waiting for its reader under the interpreter.
fn is_open<T: Send>(py: Python<'_>, file: &Mutex<Option<T>>) -> bool {
    match file.try_lock() {
        Ok(file) => file.is_some(),
        Err(_) => py.detach(|| lock(file).is_some()),
    }
}

/// The first line without its end, and what follows it. `None` if it has no end.
fn split_line(bytes: &[u8]) -> Option<(&[u8], &[u8])> {
    let mut rest = bytes;
    let size = rest.skip_until(b'\n').ok()?;
    let line = bytes.get(..size)?.strip_suffix(b"\n")?;
    Some((line, rest))
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<bgzf::BGZFile>()?;
    m.add_class::<fasta::FastaCore>()?;
    m.add_class::<fasta::FastqProxy>()?;
    m.add_class::<fasta::FastxCore>()?;
    m.add_class::<fasta::FastxRecord>()?;
    m.add_class::<gtf::GTFProxy>()?;
    m.add_class::<gtf::GFF3Proxy>()?;
    parser::register(m)?;
    proxy::register(m)?;
    rows::register(m)?;
    m.add_function(wrap_pyfunction!(tabix::tabix_compress, m)?)?;
    m.add_function(wrap_pyfunction!(tabix::tabix_index_build, m)?)?;
    Ok(())
}
