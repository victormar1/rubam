//! samtools faidx — build the .fai index and optionally extract a subsequence.

use std::path::Path;

use noodles::fasta;
#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;

/// `samtools faidx` equivalent. Without a region, rebuilds `<input>.fai`.
///
/// If `region` is given (`chr:start-end`, 1-based inclusive), returns the
/// subsequence, and builds the index only if it is missing. Otherwise returns
/// None and only writes the index file.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (input, *, region = None))]
pub fn faidx(input: &str, region: Option<&str>) -> PyResult<Option<String>> {
    let Some(r) = region else {
        faidx_index_only(input).map_err(|e| PyIOError::new_err(format!("faidx index: {e}")))?;
        return Ok(None);
    };
    let (header, seq) = faidx_subseq(input, r).map_err(|e| match e.kind() {
        std::io::ErrorKind::InvalidInput => PyValueError::new_err(e.to_string()),
        _ => PyIOError::new_err(format!("faidx: {e}")),
    })?;
    let _ = header;
    Ok(Some(seq))
}

/// Build the .fai. An existing one is replaced: it may describe an older FASTA.
pub fn faidx_index_only(input: &str) -> std::io::Result<()> {
    let fai_path = format!("{}.fai", input);
    let index = fasta::fs::index(input)?;
    super::index_output::write(Path::new(input), Path::new(&fai_path), true, |file| {
        fasta::fai::io::Writer::new(file).write_index(&index)
    })
}

/// Extract a subsequence given a `chr:start-end` 1-based-inclusive region.
/// Returns (display_header, sequence). `display_header` matches `samtools faidx`
/// output style: `chr:start-end`.
pub fn faidx_subseq(input: &str, region_str: &str) -> std::io::Result<(String, String)> {
    if !super::index_output::check(Path::new(input), Path::new(&format!("{input}.fai")))? {
        faidx_index_only(input)?;
    }
    let mut reader = fasta::io::indexed_reader::Builder::default().build_from_path(input)?;
    let index = reader.index().as_ref();
    let region = crate::common::parse_region(region_str, |name| {
        index
            .iter()
            .any(|r| AsRef::<[u8]>::as_ref(r.name()) == name)
    })?;
    let record = reader.query(&region)?;
    let bytes = record.sequence().as_ref();
    let seq = String::from_utf8_lossy(bytes).into_owned();
    Ok((region_str.to_string(), seq))
}
