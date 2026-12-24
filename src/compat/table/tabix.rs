//! Tabix files: compression, indexes, iterators.

use crate::{
    compat::os_error,
    hts::{
        file::{HtsReader, HtsWriter},
        tbx::{self, Conf},
    },
};
use pyo3::prelude::*;
use std::{fs::File, io, path::PathBuf};

/// Copies a file into a new BGZF file.
#[pyfunction]
pub(super) fn tabix_compress(py: Python<'_>, source: PathBuf, target: PathBuf) -> PyResult<()> {
    py.detach(|| {
        let mut out = HtsWriter::bgzf(Box::new(File::create(target)?), 6, 1)?;
        io::copy(&mut File::open(source)?, &mut out)?;
        out.finish()
    })
    .map_err(|e| os_error(&e))
}

/// Writes the TBI (`min_shift` 0) or CSI index of a BGZF table. `conf` holds
/// the fields of `tbx_conf_t`.
#[pyfunction]
pub(super) fn tabix_index_build(
    py: Python<'_>,
    source: PathBuf,
    index: PathBuf,
    min_shift: u32,
    conf: (i32, i32, i32, i32, i32, i32),
) -> PyResult<()> {
    let conf = Conf {
        preset: conf.0,
        sequence: conf.1,
        start: conf.2,
        end: conf.3,
        comment: conf.4,
        skip: conf.5,
    };
    py.detach(|| {
        let (mut reader, _) = HtsReader::open(&source, 1)?;
        if !matches!(reader, HtsReader::Bgzf(_)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "not a BGZF file",
            ));
        }
        tbx::build(&mut reader, min_shift, &conf)?.save(&index)
    })
    .map_err(|e| os_error(&e))
}
