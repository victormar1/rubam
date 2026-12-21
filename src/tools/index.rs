//! samtools index — write a .bai (BAI) for a coordinate-sorted BAM.

use std::path::Path;

use noodles::bam;
#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;

/// Build the BAI index for a coordinate-sorted BAM. Equivalent to
/// `samtools index INPUT`, writing alongside as `INPUT.bai`.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (input, *, csi = false))]
pub fn index(input: &str, csi: bool) -> PyResult<()> {
    if csi {
        return index_csi(input).map_err(|e| PyIOError::new_err(e.to_string()));
    }
    index_native(input).map_err(|e| PyIOError::new_err(format!("index: {e}")))
}

/// Pure-Rust entry point used by the rubam-samtools shadow CLI in Phase C.
pub fn index_native(input: &str) -> std::io::Result<()> {
    let bam::Index::Bai(index) = bam::fs::index(input)? else {
        return Err(std::io::Error::other("reference too long for BAI, use CSI"));
    };
    let bai_path = format!("{}.bai", input);
    super::index_output::write(Path::new(input), Path::new(&bai_path), true, |file| {
        bam::bai::io::Writer::new(file).write_index(&index)
    })
}

pub fn index_csi(input: &str) -> std::io::Result<()> {
    use csi::binning_index::index::reference_sequence::bin::Chunk;
    use noodles::{csi, sam::alignment::Record as _};
    let mut reader = crate::common::open_streaming(input)?;
    let h = reader.read_header()?;
    let mut idx = bam::index::Indexer::builder()
        .set_format(bam::index::Format::Csi)
        .build()
        .map_err(std::io::Error::other)?;
    let mut row = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    while reader.read_record(&mut row)? != 0 {
        let end = reader.get_ref().virtual_position();
        let loc = match (
            row.reference_sequence_id().transpose()?,
            row.alignment_start().transpose()?,
            row.alignment_end().transpose()?,
        ) {
            (Some(id), Some(s), Some(e)) => Some((id, s, e, !row.flags().is_unmapped())),
            _ => None,
        };
        idx.add_record(loc, Chunk::new(start, end))
            .map_err(std::io::Error::other)?;
        start = end;
    }
    let bam::Index::Csi(index) = idx.build(h.reference_sequences().len()) else {
        return Err(std::io::Error::other("expected CSI"));
    };
    super::index_output::write(
        Path::new(input),
        Path::new(&format!("{input}.csi")),
        true,
        |file| {
            let mut writer = csi::io::Writer::new(file);
            writer.write_index(&index)?;
            writer.into_inner().finish()?;
            Ok(())
        },
    )
}
