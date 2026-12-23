//! samtools view: region, flag and MAPQ filter, with SAM or BAM output.

use std::io::{self, BufWriter, Write};
use std::path::Path;

use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};
#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;

use crate::common::{open_indexed, open_streaming, read_header_indexed, read_header_streaming};

/// samtools view equivalent.
///
/// If `count_only=True`, returns the matching record count and ignores `output`.
/// Otherwise, if `output` is set, writes a filtered BAM and still returns the count.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (input, *, region = None, output = None,
                    min_mapq = 0, flag_required = 0, flag_filtered = 0,
                    count_only = false))]
pub fn view(
    input: &str,
    region: Option<&str>,
    output: Option<&str>,
    min_mapq: u8,
    flag_required: u16,
    flag_filtered: u16,
    count_only: bool,
) -> PyResult<u64> {
    view_native(
        input,
        region,
        output,
        min_mapq,
        flag_required,
        flag_filtered,
        count_only,
    )
    .map_err(|e| match e.kind() {
        io::ErrorKind::InvalidInput => PyValueError::new_err(e.to_string()),
        _ => PyIOError::new_err(format!("view: {e}")),
    })
}

/// Record selection shared by every output.
#[derive(Clone, Copy, Debug, Default)]
pub struct Filter {
    pub min_mapq: u8,
    pub flag_required: u16,
    pub flag_filtered: u16,
}

impl Filter {
    fn pass(&self, r: &bam::Record) -> bool {
        let flags = r.flags().bits();
        flags & self.flag_required == self.flag_required
            && flags & self.flag_filtered == 0
            && crate::common::mapq(r.mapping_quality()) >= self.min_mapq
    }
}

/// What to write for the selected records.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Format {
    Bam,
    Sam { header: bool },
}

enum Sink<W: Write> {
    None,
    Bam(bam::io::Writer<noodles::bgzf::io::Writer<W>>),
    Sam(sam::io::Writer<W>),
}

/// Regions are read in order. As in samtools, a record overlapping two of them
/// is selected twice.
fn select<W: Write>(
    input: &str,
    regions: &[&str],
    filter: Filter,
    output: Option<(Format, W)>,
) -> io::Result<u64> {
    let start = |header: &sam::Header| {
        Ok::<_, io::Error>(match output {
            None => Sink::None,
            Some((Format::Bam, w)) => {
                let mut w = bam::io::Writer::new(w);
                crate::common::write_bam_header(w.get_mut(), header)?;
                Sink::Bam(w)
            }
            Some((Format::Sam { header: with }, w)) => {
                let mut w = sam::io::Writer::new(w);
                if with {
                    w.get_mut()
                        .write_all(&crate::common::header_text(header)?)?;
                }
                Sink::Sam(w)
            }
        })
    };
    let mut count = 0;
    let mut keep = |sink: &mut Sink<W>, header: &sam::Header, r: &bam::Record| {
        if !filter.pass(r) {
            return Ok(());
        }
        count += 1;
        match sink {
            Sink::None => Ok(()),
            Sink::Bam(w) => w.write_record(header, r),
            Sink::Sam(w) => w.write_alignment_record(header, r),
        }
    };
    let mut sink;
    if regions.is_empty() {
        let mut reader = open_streaming(input)?;
        let header = read_header_streaming(&mut reader)?;
        sink = start(&header)?;
        let mut record = bam::Record::default();
        while reader.read_record(&mut record)? != 0 {
            keep(&mut sink, &header, &record)?;
        }
    } else {
        let mut reader = open_indexed(input)?;
        let header = read_header_indexed(&mut reader)?;
        let regions = regions
            .iter()
            .map(|r| {
                crate::common::parse_region(r, |n| header.reference_sequences().contains_key(n))
                    .map(|region| crate::common::within_contig(region, &header))
            })
            .collect::<io::Result<Vec<_>>>()?;
        sink = start(&header)?;
        for region in &regions {
            for record in reader.query(&header, region)?.records() {
                keep(&mut sink, &header, &record?)?;
            }
        }
    }
    match sink {
        Sink::None => {}
        Sink::Bam(w) => w.into_inner().finish()?.flush()?,
        Sink::Sam(mut w) => w.get_mut().flush()?,
    }
    Ok(count)
}

/// Count the selected records.
pub fn count(input: &str, regions: &[&str], filter: Filter) -> io::Result<u64> {
    select(input, regions, filter, None::<(Format, io::Sink)>)
}

/// Write the selected records to a stream. Returns their number.
pub fn write_to<W: Write>(
    input: &str,
    regions: &[&str],
    filter: Filter,
    format: Format,
    out: W,
) -> io::Result<u64> {
    select(input, regions, filter, Some((format, BufWriter::new(out))))
}

/// Write the selected records to a new file, exposed only once complete.
pub fn write_file(
    input: &str,
    regions: &[&str],
    filter: Filter,
    format: Format,
    output: &str,
) -> io::Result<u64> {
    let target = Path::new(output);
    crate::common::check_alias(input, target)?;
    crate::common::publish(target, |file| {
        write_to(input, regions, filter, format, file)
    })
}

/// Count the selected records, and write them as BAM when `output` is set.
pub fn view_native(
    input: &str,
    region: Option<&str>,
    output: Option<&str>,
    min_mapq: u8,
    flag_required: u16,
    flag_filtered: u16,
    count_only: bool,
) -> io::Result<u64> {
    let filter = Filter {
        min_mapq,
        flag_required,
        flag_filtered,
    };
    match output.filter(|_| !count_only) {
        Some(out) => write_file(input, region.as_slice(), filter, Format::Bam, out),
        None => count(input, region.as_slice(), filter),
    }
}
