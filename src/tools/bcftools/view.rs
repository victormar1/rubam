//! `bcftools view` — region/sample filter + output.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use noodles::bcf;
use noodles::bgzf;
use noodles::vcf;

#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;

// ---------------------------------------------------------------------------
// Output format
// ---------------------------------------------------------------------------

/// Output format selector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Vcf,
    VcfGz,
    Bcf,
}

impl OutputFormat {
    pub fn from_str(s: &str) -> Option<Self> {
        match s {
            "v" | "vcf" => Some(Self::Vcf),
            "z" | "vcf.gz" => Some(Self::VcfGz),
            "b" | "bcf" => Some(Self::Bcf),
            _ => None,
        }
    }
}

// ---------------------------------------------------------------------------
// Region parsing
// ---------------------------------------------------------------------------

/// Parse `"chr:start-end"` (1-based inclusive) or `"chr"` (full contig).
fn parse_region(s: &str) -> io::Result<(String, Option<(usize, usize)>)> {
    if let Some((chrom, range)) = s.split_once(':') {
        let (start_str, end_str) = range.split_once('-').ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "region must be chr:start-end")
        })?;
        let start: usize = start_str.parse().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "region start not a number")
        })?;
        let end: usize = end_str
            .parse()
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "region end not a number"))?;
        Ok((chrom.to_string(), Some((start, end))))
    } else {
        Ok((s.to_string(), None))
    }
}

/// Returns `true` if the record overlaps the region.
fn record_in_region(
    rec: &vcf::variant::RecordBuf,
    chrom: &str,
    range: Option<(usize, usize)>,
) -> bool {
    if rec.reference_sequence_name() != chrom {
        return false;
    }
    if let Some((start, end)) = range {
        // VCF POS is 1-based.
        match rec.variant_start() {
            Some(pos) => {
                let p = pos.get();
                // The variant overlaps [start, end] when p <= end and p >= start.
                p >= start && p <= end
            }
            None => false,
        }
    } else {
        true
    }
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
        let rows: Vec<_> = r
            .samples()
            .values()
            .map(|sample| sample.values().to_vec())
            .collect();
        if rows.len() != self.names.len() {
            return Err(io::Error::other("sample column count differs from header"));
        }
        *r.samples_mut() = if self.columns.is_empty() {
            Default::default()
        } else {
            vcf::variant::record_buf::Samples::new(
                r.samples().keys().clone(),
                self.columns.iter().map(|&i| rows[i].clone()).collect(),
            )
        };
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
// Writer enum — avoids boxing and keeps try_finish() accessible
// ---------------------------------------------------------------------------

enum Writer {
    Plain(vcf::io::Writer<BufWriter<File>>),
    Bgzf(vcf::io::Writer<bgzf::io::Writer<BufWriter<File>>>),
    Bcf(bcf::io::Writer<bgzf::io::Writer<BufWriter<File>>>),
}

impl Writer {
    fn write_header(&mut self, header: &vcf::Header) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.write_header(header),
            Self::Bgzf(w) => w.write_header(header),
            Self::Bcf(w) => w.write_header(header),
        }
    }

    fn write_record(
        &mut self,
        header: &vcf::Header,
        record: &vcf::variant::RecordBuf,
    ) -> io::Result<()> {
        use noodles::vcf::variant::io::Write as _;
        match self {
            Self::Plain(w) => w.write_variant_record(header, record),
            Self::Bgzf(w) => w.write_variant_record(header, record),
            Self::Bcf(w) => w.write_variant_record(header, record),
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.get_mut().flush(),
            Self::Bgzf(w) => w.into_inner().finish()?.flush(),
            Self::Bcf(w) => w.into_inner().finish()?.flush(),
        }
    }
}

// ---------------------------------------------------------------------------
// Core native function
// ---------------------------------------------------------------------------

/// Native (Rust-side) view. Returns the number of records written
/// (excluding header). `output` must be provided in v0.3 (stdout is deferred).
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
    let (source, mut next): (
        _,
        Box<dyn FnMut(&vcf::Header, &mut vcf::variant::RecordBuf) -> io::Result<usize>>,
    ) = if input.to_ascii_lowercase().ends_with(".bcf") {
        let mut reader = bcf::io::Reader::new(super::repair::open_bcf(input)?);
        (
            reader.read_header()?,
            Box::new(move |h, r| reader.read_record_buf(h, r)),
        )
    } else {
        let mut reader = vcf::io::Reader::new(super::repair::open(std::path::Path::new(input))?);
        (
            super::repair::read_header(reader.header_reader())?,
            Box::new(move |h, r| reader.read_record_buf(h, r)),
        )
    };
    let mut header = source.clone();
    let source = if input.to_ascii_lowercase().ends_with(".bcf") {
        source
    } else {
        super::vcf_read_header(source)
    };
    // 2. Parse region filter.
    let region_filter: Option<(String, Option<(usize, usize)>)> =
        region.map(parse_region).transpose()?;

    // 3. Build sample-subset info (indices + modified header).
    let projection = samples
        .map(|keep| Projection::new(&mut header, keep))
        .transpose()?;

    // 4. Open output writer (requires header to be final before opening).
    let out_path = output.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "output path is required in v0.3",
        )
    })?;

    if out_path.try_exists()? && same_file::is_same_file(input, out_path)? {
        return Err(io::Error::other("output aliases input"));
    }
    let tmp = tempfile::NamedTempFile::new_in(out_path.parent().unwrap_or(Path::new(".")))?;
    let mut writer: Writer = {
        let f = tmp.reopen()?;
        let buf = BufWriter::new(f);
        match format {
            OutputFormat::Vcf => Writer::Plain(vcf::io::Writer::new(buf)),
            OutputFormat::VcfGz => Writer::Bgzf(vcf::io::Writer::new(bgzf::io::Writer::new(buf))),
            OutputFormat::Bcf => Writer::Bcf(bcf::io::Writer::new(buf)),
        }
    };

    // 5. Write header unless --no-header.
    if !no_header {
        writer.write_header(&header)?;
    }

    // 6. Return early if --header-only.
    if header_only {
        writer.finish()?;
        tmp.persist(out_path)?;
        return Ok(0);
    }

    // 7. Iterate records, apply filters, write.
    let mut count = 0usize;
    let mut rec = vcf::variant::RecordBuf::default();
    while next(&source, &mut rec)? != 0 {
        // Region filter.
        if let Some((ref chrom, range)) = region_filter {
            if !record_in_region(&rec, chrom, range) {
                continue;
            }
        }

        // Sample subset.
        if let Some(p) = &projection {
            p.apply(&mut rec)?;
        }

        writer.write_record(&header, &rec)?;
        count += 1;
    }

    writer.finish()?;
    tmp.persist(out_path)?;
    Ok(count)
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
    output_type = "v",
    header_only = false,
    no_header = false,
))]
pub fn bcftools_view(
    input: &str,
    region: Option<&str>,
    samples: Option<Vec<String>>,
    output: Option<&str>,
    output_type: &str,
    header_only: bool,
    no_header: bool,
) -> PyResult<usize> {
    let format = OutputFormat::from_str(output_type)
        .ok_or_else(|| PyValueError::new_err(format!("unknown output_type {output_type:?}")))?;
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
