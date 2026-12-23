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
    let bam::Index::Bai(index) = build(input, false)? else {
        return Err(std::io::Error::other("reference too long for BAI, use CSI"));
    };
    let bai_path = format!("{}.bai", input);
    super::index_output::write(Path::new(input), Path::new(&bai_path), true, |file| {
        bam::bai::io::Writer::new(file).write_index(&index)
    })
}

/// Positions beyond this limit do not fit the fixed BAI geometry.
const BAI_MAX: usize = 1 << 29;

fn build(input: &str, csi: bool) -> std::io::Result<bam::Index> {
    use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
    use noodles::sam::alignment::Record as _;
    let mut reader = crate::common::open_streaming(input)?;
    let h = crate::common::read_header_streaming(&mut reader)?;
    let refs = h.reference_sequences();
    let longest = refs.values().map(|r| r.length().get()).max().unwrap_or(0);
    if !csi && longest > BAI_MAX {
        return Err(std::io::Error::other("reference too long for BAI, use CSI"));
    }
    let format = if csi {
        bam::index::Format::Csi
    } else {
        bam::index::Format::Bai
    };
    let mut builder = bam::index::Indexer::builder().set_format(format);
    if csi {
        builder = builder.set_max_position_hint(crate::common::position(longest.max(1))?);
    }
    let mut idx = builder.build().map_err(std::io::Error::other)?;
    let mut row = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    let mut last = (0, 0);
    while reader.read_record(&mut row)? != 0 {
        let end = reader.get_ref().virtual_position();
        let key = (
            row.reference_sequence_id()
                .transpose()?
                .unwrap_or(usize::MAX),
            row.alignment_start().transpose()?.map_or(0, usize::from),
        );
        if key < last {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "input is not coordinate sorted",
            ));
        }
        last = key;
        let loc = match (
            row.reference_sequence_id().transpose()?,
            row.alignment_start().transpose()?,
            row.alignment_end().transpose()?,
        ) {
            (Some(id), Some(s), Some(e)) => {
                if id >= refs.len() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "record outside the reference dictionary",
                    ));
                }
                Some((id, s, e, !row.flags().is_unmapped()))
            }
            _ => None,
        };
        idx.add_record(loc, Chunk::new(start, end))
            .map_err(std::io::Error::other)?;
        start = end;
    }
    Ok(idx.build(refs.len()))
}

pub fn index_csi(input: &str) -> std::io::Result<()> {
    use noodles::csi;
    let bam::Index::Csi(index) = build(input, true)? else {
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
