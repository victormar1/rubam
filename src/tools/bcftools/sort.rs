//! `bcftools sort` — in-memory chrom+pos sort.

use std::collections::HashMap;
use std::io;
use std::path::Path;

use noodles::vcf::variant::RecordBuf;

pub use super::io::OutputFormat;
use super::io::{write_file, Input};
#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;

/// Native sort. Returns the number of records written.
pub fn sort_native(input: &str, output: &Path, format: OutputFormat) -> io::Result<usize> {
    let mut source = Input::open(input)?;
    // Contigs follow their declaration order, then their first appearance.
    let mut ranks: HashMap<String, usize> = source
        .header
        .contigs()
        .keys()
        .enumerate()
        .map(|(i, name)| (name.clone(), i))
        .collect();
    let mut rows: Vec<((usize, usize), RecordBuf)> = Vec::new();
    let mut record = RecordBuf::default();
    while source.read(&mut record)? {
        let name = record.reference_sequence_name();
        let rank = match ranks.get(name) {
            Some(&rank) => rank,
            None => {
                let rank = ranks.len();
                ranks.insert(name.to_owned(), rank);
                rank
            }
        };
        let pos = record.variant_start().map_or(0, usize::from);
        rows.push(((rank, pos), std::mem::take(&mut record)));
    }
    rows.sort_by_key(|(key, _)| *key);

    let header = &source.header;
    write_file(&[input], output, format, Some(header), |writer| {
        for (_, record) in &rows {
            writer.write_record(header, record)?;
        }
        Ok(rows.len())
    })
}

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_sort")]
#[pyo3(signature = (input, output, output_type = None))]
pub fn bcftools_sort(input: &str, output: &str, output_type: Option<&str>) -> PyResult<usize> {
    let format = super::io::output_format(output_type, output)?;
    sort_native(input, Path::new(output), format)
        .map_err(|e| PyIOError::new_err(format!("bcftools sort: {e}")))
}
