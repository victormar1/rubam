//! `bcftools concat` — glue multiple sorted VCFs / BCFs.

use std::collections::HashSet;
use std::io;
use std::path::Path;

use noodles::vcf::{
    self,
    header::record::value::map::{format, info},
};

pub use super::io::OutputFormat;
use super::io::{write_file, Input};
#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;

/// Add the definitions of `next` to `merged`. Records are copied as they are, so
/// a key cannot change type. A count that varies becomes unknown.
fn merge_header(merged: &mut vcf::Header, next: &vcf::Header) -> Result<(), String> {
    if merged.sample_names() != next.sample_names() {
        return Err("sample names differ".into());
    }
    if !merged.contigs().keys().eq(next.contigs().keys()) {
        return Err("contig list differs".into());
    }
    for (id, field) in next.infos() {
        let known = merged
            .infos_mut()
            .entry(id.clone())
            .or_insert(field.clone());
        if known.ty() != field.ty() {
            return Err(format!("INFO/{id} types differ"));
        }
        if known.number() != field.number() {
            *known.number_mut() = info::Number::Unknown;
        }
    }
    for (id, field) in next.formats() {
        let known = merged
            .formats_mut()
            .entry(id.clone())
            .or_insert(field.clone());
        if known.ty() != field.ty() {
            return Err(format!("FORMAT/{id} types differ"));
        }
        if known.number() != field.number() {
            *known.number_mut() = format::Number::Unknown;
        }
    }
    for (id, filter) in next.filters() {
        merged
            .filters_mut()
            .entry(id.clone())
            .or_insert(filter.clone());
    }
    for (id, alt) in next.alternative_alleles() {
        merged
            .alternative_alleles_mut()
            .entry(id.clone())
            .or_insert(alt.clone());
    }
    Ok(())
}

fn too_few() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "concat requires at least 2 input files",
    )
}

/// Native concat. Returns the total number of records written.
pub fn concat_native(inputs: &[String], output: &Path, format: OutputFormat) -> io::Result<usize> {
    let [first, others @ ..] = inputs else {
        return Err(too_few());
    };
    if others.is_empty() {
        return Err(too_few());
    }
    let mut header = Input::open(first)?.header;
    for (i, path) in others.iter().enumerate() {
        let next = Input::open(path)?.header;
        merge_header(&mut header, &next).map_err(|reason| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("input {} header incompatible with first: {reason}", i + 1),
            )
        })?;
    }

    let paths: Vec<_> = inputs.iter().map(String::as_str).collect();
    write_file(&paths, output, format, Some(&header), |writer| {
        let mut count = 0;
        let mut done = HashSet::new();
        let mut current = String::new();
        let mut record = vcf::variant::RecordBuf::default();
        for path in inputs {
            let mut source = Input::open(path)?;
            while source.read(&mut record)? {
                let name = record.reference_sequence_name();
                if name != current {
                    done.insert(std::mem::replace(&mut current, name.to_owned()));
                    if done.contains(name) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("records of {name} are not contiguous, sort the inputs first"),
                        ));
                    }
                }
                writer.write_record(&header, &record)?;
                count += 1;
            }
        }
        Ok(count)
    })
}

// ---------------------------------------------------------------------------
// Python-facing wrapper
// ---------------------------------------------------------------------------

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_concat")]
#[pyo3(signature = (inputs, output, output_type = None))]
pub fn bcftools_concat(
    inputs: Vec<String>,
    output: &str,
    output_type: Option<&str>,
) -> PyResult<usize> {
    let format = super::io::output_format(output_type, output)?;
    concat_native(&inputs, Path::new(output), format)
        .map_err(|e| PyIOError::new_err(format!("bcftools concat: {e}")))
}
