//! `bcftools view` — region/sample filter + output.

use std::collections::HashSet;
use std::io;
use std::path::Path;

use noodles::vcf;

pub use super::io::OutputFormat;
use super::io::{variant_end, write_file, Input};
#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;

// ---------------------------------------------------------------------------
// Regions
// ---------------------------------------------------------------------------

/// One `chr`, `chr:pos`, `chr:start-` or `chr:start-end`, 1-based inclusive.
struct Interval {
    name: String,
    start: usize,
    end: usize,
    found: bool,
}

/// Parse a comma-separated list. Contig declarations are optional in VCF, so an
/// undeclared name is only an error if no record uses it.
fn parse_regions(text: &str, header: &vcf::Header) -> io::Result<Vec<Interval>> {
    let declared = |name: &str| header.contigs().contains_key(name);
    let is_range = |s: &str| {
        s.starts_with(|c: char| c.is_ascii_digit())
            && s.bytes().all(|b| b.is_ascii_digit() || b == b'-')
    };
    let parse = |item: &str| {
        // Position 0, the telomere, belongs to the contig but not to a range
        let whole = (item, 0, usize::MAX);
        let (name, start, end) = match item.rsplit_once(':') {
            _ if declared(item) => whole,
            Some((name, range)) if is_range(range) => {
                let (start, end) = match range.split_once('-') {
                    None => (range, range),
                    Some((start, "")) => (start, "18446744073709551615"),
                    Some(bounds) => bounds,
                };
                let start = start.parse().ok().filter(|n| *n > 0)?;
                (name, start, end.parse().ok()?)
            }
            Some((name, _)) if declared(name) => return None,
            _ => whole,
        };
        (!name.is_empty() && start <= end).then(|| Interval {
            found: declared(name),
            name: name.into(),
            start,
            end,
        })
    };
    text.split(',')
        .map(|item| {
            parse(item).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid region {item:?}, expected chrom:start-end, 1-based"),
                )
            })
        })
        .collect()
}

/// Whether the reference span of a record overlaps one of the regions.
fn overlaps(
    regions: &mut [Interval],
    header: &vcf::Header,
    record: &vcf::variant::RecordBuf,
) -> io::Result<bool> {
    let name = record.reference_sequence_name();
    let start = record.variant_start().map_or(0, usize::from);
    let end = variant_end(header, record)?.map_or(start, usize::from);
    let mut keep = false;
    for region in regions.iter_mut().filter(|r| r.name == name) {
        region.found = true;
        keep |= start <= region.end && region.start <= end;
    }
    Ok(keep)
}

// ---------------------------------------------------------------------------
// Sample-subset helpers
// ---------------------------------------------------------------------------

/// A projection is tied to the exact input column order. Never apply it to a
/// reopened file with different labels, or silently drop a missing column.
#[derive(Clone)]
pub(crate) struct Projection {
    names: Vec<String>,
    columns: Vec<usize>,
}
impl Projection {
    pub(crate) fn new(header: &mut vcf::Header, keep: &[String]) -> io::Result<Self> {
        let set: HashSet<_> = keep.iter().collect();
        if set.len() != keep.len()
            || keep
                .iter()
                .any(|name| !header.sample_names().contains(name))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "duplicate or unknown sample",
            ));
        }
        let names: Vec<_> = header.sample_names().iter().cloned().collect();
        let columns = names
            .iter()
            .enumerate()
            .filter_map(|(i, n)| set.contains(n).then_some(i))
            .collect();
        header.sample_names_mut().retain(|n| set.contains(n));
        // Strip arbitrary provenance, SAMPLE, PEDIGREE and command lines.
        header.other_records_mut().clear();
        Ok(Self { names, columns })
    }
    #[cfg(feature = "python")]
    pub(crate) fn check(&self, h: &vcf::Header) -> io::Result<()> {
        if !self.names.iter().eq(h.sample_names().iter()) {
            return Err(io::Error::other("input sample order changed"));
        }
        Ok(())
    }
    pub(crate) fn apply(&self, r: &mut vcf::variant::RecordBuf) -> io::Result<()> {
        if r.samples().values().count() != self.names.len() {
            return Err(io::Error::other("sample column count differs from header"));
        }
        // Move selected columns without cloning the cohort. Also release
        // the outer vector so retained records only hold the chosen samples.
        if self.columns.is_empty() {
            *r.samples_mut() = Default::default();
        } else if self.columns.len() != self.names.len() {
            let (keys, mut rows): (_, Vec<_>) = std::mem::take(r.samples_mut()).into();
            let kept = self
                .columns
                .iter()
                .map(|&i| std::mem::take(&mut rows[i]))
                .collect();
            *r.samples_mut() = vcf::variant::record_buf::Samples::new(keys, kept);
        }
        // All other INFO, including cohort counts and arbitrary strings, is
        // discarded. END is needed to preserve structural variant spans.
        let end = r.info().get("END").flatten().cloned();
        r.info_mut().clear();
        if let Some(vcf::variant::record_buf::info::field::Value::Integer(end)) = end {
            r.info_mut().insert(
                "END".into(),
                Some(vcf::variant::record_buf::info::field::Value::Integer(end)),
            );
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Core native function
// ---------------------------------------------------------------------------

/// Native view. Returns the number of records written, excluding the header.
#[allow(clippy::too_many_arguments)]
pub fn view_native(
    input: &str,
    region: Option<&str>,
    samples: Option<&[String]>,
    output: Option<&Path>,
    format: OutputFormat,
    header_only: bool,
    no_header: bool,
) -> io::Result<usize> {
    let invalid = |message: String| io::Error::new(io::ErrorKind::InvalidInput, message);
    let output = output.ok_or_else(|| invalid("an output path is required".into()))?;
    if no_header && format == OutputFormat::Bcf {
        return Err(invalid("BCF needs its header".into()));
    }
    let mut source = Input::open(input)?;
    let mut header = source.header.clone();
    let mut regions = region.map(|r| parse_regions(r, &header)).transpose()?;
    let projection = samples
        .map(|keep| Projection::new(&mut header, keep))
        .transpose()?;

    write_file(
        &[input],
        output,
        format,
        (!no_header).then_some(&header),
        |writer| {
            let mut count = 0;
            let mut record = vcf::variant::RecordBuf::default();
            while !header_only && source.read(&mut record)? {
                if let Some(regions) = &mut regions {
                    if !overlaps(regions, &header, &record)? {
                        continue;
                    }
                }
                if let Some(p) = &projection {
                    p.apply(&mut record)?;
                }
                writer.write_record(&header, &record)?;
                count += 1;
            }
            if let Some(region) = regions.iter().flatten().find(|r| !r.found && !header_only) {
                return Err(invalid(format!("unknown contig {:?}", region.name)));
            }
            Ok(count)
        },
    )
}

// ---------------------------------------------------------------------------
// Python-facing wrapper
// ---------------------------------------------------------------------------

/// Python-facing wrapper.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_view")]
#[pyo3(signature = (
    input,
    region = None,
    samples = None,
    output = None,
    output_type = None,
    header_only = false,
    no_header = false,
))]
pub fn bcftools_view(
    input: &str,
    region: Option<&str>,
    samples: Option<Vec<String>>,
    output: Option<&str>,
    output_type: Option<&str>,
    header_only: bool,
    no_header: bool,
) -> PyResult<usize> {
    let format = super::io::output_format(output_type, output.unwrap_or_default())?;
    let out_path = output.map(Path::new);
    view_native(
        input,
        region,
        samples.as_deref(),
        out_path,
        format,
        header_only,
        no_header,
    )
    .map_err(|e| PyIOError::new_err(format!("bcftools view: {e}")))
}
