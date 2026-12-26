//! `bcftools index` — TBI for VCF.gz, CSI for BCF / VCF.gz.

use crate::tools::index_output;
use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};

use noodles::bam;
use noodles::bcf;
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi;
use noodles::tabix;
use noodles::vcf;
#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IndexKind {
    Tbi,
    Csi,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InputKind {
    VcfGz,
    Bcf,
}

fn detect_format(path: &Path) -> io::Result<InputKind> {
    // BCF by extension
    if let Some(ext) = path.extension() {
        if ext.eq_ignore_ascii_case("bcf") {
            return Ok(InputKind::Bcf);
        }
    }
    let name = path.to_string_lossy().to_ascii_lowercase();
    if name.ends_with(".vcf.gz") || name.ends_with(".vcf.bgz") {
        return Ok(InputKind::VcfGz);
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidInput,
        "input must be .vcf.gz, .vcf.bgz or .bcf for indexing",
    ))
}

pub(crate) fn index_path(input: &Path, kind: IndexKind) -> PathBuf {
    let mut s = input.as_os_str().to_owned();
    match kind {
        IndexKind::Tbi => s.push(".tbi"),
        IndexKind::Csi => s.push(".csi"),
    }
    PathBuf::from(s)
}

fn unsorted() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "input is not coordinate sorted")
}

/// Longest position a CSI index has to hold. Contigs can lack a length.
fn max_position(header: &vcf::Header) -> io::Result<Position> {
    let lengths: Option<Vec<usize>> = header.contigs().values().map(|c| c.length()).collect();
    let longest = lengths.and_then(|v| v.into_iter().max());
    crate::common::position(longest.unwrap_or(1 << 31).max(1))
}

/// Index both formats with the same span semantics as the VCF reader.
fn build_vcf_index(input: &Path, format: vcf::index::Format) -> io::Result<vcf::Index> {
    use csi::binning_index::index::reference_sequence::bin::Chunk;
    let mut file = File::open(input)?;
    if super::repair::compression(&mut file)? != super::repair::Compression::Bgzf {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "VCF index requires BGZF",
        ));
    }
    let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(BufReader::new(file)));
    let header = super::vcf_read_header(super::repair::read_header(reader.header_reader())?);
    let mut builder = vcf::index::Indexer::builder().set_format(format);
    if format == vcf::index::Format::Csi {
        builder = builder.set_max_position_hint(max_position(&header)?);
    } else if let Some(len) = header.contigs().values().filter_map(|c| c.length()).max() {
        builder = builder.set_max_position_hint(crate::common::position(len.max(1))?);
    }
    let mut indexer = builder.build().map_err(io::Error::other)?;
    let mut record = vcf::Record::default();
    let mut start = reader.get_ref().virtual_position();
    let (mut contigs, mut last) = (HashSet::new(), Position::MIN);
    let mut contig = String::new();
    while reader.read_record(&mut record)? != 0 {
        let stop = reader.get_ref().virtual_position();
        // Position 0, the telomere, is indexed with the first base
        let pos = record.variant_start().transpose()?.unwrap_or(Position::MIN);
        let new = record.reference_sequence_name() != contig;
        if new {
            contig = record.reference_sequence_name().to_owned();
        }
        if (new && !contigs.insert(contig.clone())) || (!new && pos < last) {
            return Err(unsorted());
        }
        last = pos;
        indexer
            .add_record(
                record.reference_sequence_name(),
                pos,
                super::io::indexed_end(&header, &record)?,
                Chunk::new(start, stop),
            )
            .map_err(io::Error::other)?;
        start = stop;
    }
    Ok(indexer.build())
}

/// Build a CSI index for a BCF file.
fn build_csi_bcf(input: &Path) -> io::Result<csi::Index> {
    use csi::binning_index::index::reference_sequence::bin::Chunk;
    let mut reader = bcf::io::Reader::new(super::repair::open_bcf(input)?);
    let header = reader.read_header()?;
    let mut indexer = bam::index::Indexer::builder()
        .set_format(bam::index::Format::Csi)
        .set_max_position_hint(max_position(&header)?)
        .build()
        .map_err(io::Error::other)?;
    let mut record = bcf::Record::default();
    let mut start = reader.get_ref().virtual_position();
    let mut last = (0, 0);
    while reader.read_record(&mut record)? != 0 {
        let stop = reader.get_ref().virtual_position();
        let id = record.reference_sequence_id()?;
        let pos = record.variant_start().transpose()?.unwrap_or(Position::MIN);
        if (id, usize::from(pos)) < last {
            return Err(unsorted());
        }
        last = (id, pos.into());
        let end = super::io::indexed_end(&header, &record)?;
        indexer
            .add_record(Some((id, pos, end, true)), Chunk::new(start, stop))
            .map_err(io::Error::other)?;
        start = stop;
    }
    match indexer.build(header.contigs().len()) {
        bam::Index::Csi(index) => Ok(index),
        bam::Index::Bai(_) => Err(io::Error::other("expected CSI")),
    }
}

/// Native indexer. Returns the path of the written index file.
pub fn index_native(input: &str, kind: IndexKind, force: bool) -> io::Result<PathBuf> {
    let path = Path::new(input);
    let fmt = detect_format(path)?;

    // Reject TBI on BCF
    if fmt == InputKind::Bcf && kind == IndexKind::Tbi {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "TBI index is not applicable to BCF files; use --csi",
        ));
    }

    let out_path = index_path(path, kind);

    // Guard: file already exists and force == false
    if out_path.exists() && !force {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "index file already exists: {}; use --force to overwrite",
                out_path.display()
            ),
        ));
    }

    match (fmt, kind) {
        (InputKind::VcfGz, IndexKind::Tbi) => {
            let vcf::Index::Tabix(idx) = build_vcf_index(path, vcf::index::Format::Tabix)? else {
                return Err(io::Error::other("expected TBI"));
            };
            index_output::write(path, &out_path, force, |file| {
                let mut writer = tabix::io::Writer::new(file);
                writer.write_index(&idx)?;
                writer.into_inner().finish()?;
                Ok(())
            })?;
        }
        (InputKind::VcfGz, IndexKind::Csi) => {
            let vcf::Index::Csi(idx) = build_vcf_index(path, vcf::index::Format::Csi)? else {
                return Err(io::Error::other("expected CSI"));
            };
            index_output::write(path, &out_path, force, |file| {
                let mut writer = csi::io::Writer::new(file);
                writer.write_index(&idx)?;
                writer.into_inner().finish()?;
                Ok(())
            })?;
        }
        (InputKind::Bcf, IndexKind::Csi) => {
            let idx = build_csi_bcf(path)?;
            index_output::write(path, &out_path, force, |file| {
                let mut writer = csi::io::Writer::new(file);
                writer.write_index(&idx)?;
                writer.into_inner().finish()?;
                Ok(())
            })?;
        }
        (InputKind::Bcf, IndexKind::Tbi) => {
            // Already rejected above, but keep exhaustive match
            unreachable!("BCF + TBI already rejected")
        }
    }

    Ok(out_path)
}

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_index")]
#[pyo3(signature = (input, csi = false, force = false))]
pub fn bcftools_index(input: &str, csi: bool, force: bool) -> PyResult<String> {
    let kind = if csi { IndexKind::Csi } else { IndexKind::Tbi };
    let written = index_native(input, kind, force).map_err(|e| match e.kind() {
        io::ErrorKind::InvalidInput | io::ErrorKind::AlreadyExists => {
            PyValueError::new_err(format!("bcftools index: {e}"))
        }
        _ => PyIOError::new_err(format!("bcftools index: {e}")),
    })?;
    Ok(written.to_string_lossy().into_owned())
}
