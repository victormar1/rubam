//! Derive MD and NM from the reference, with a bounded window cache.
use noodles::{core::Position, fasta, sam};
#[cfg(feature = "python")]
use std::fs::File;
use std::io;
#[cfg(feature = "python")]
use std::io::BufWriter;

use noodles::bam;
use noodles::bgzf;
use noodles::sam::{
    alignment::io::Write as _, alignment::record::cigar::op::Kind,
    alignment::record::data::field::Tag, alignment::record_buf::data::field::Value,
    alignment::RecordBuf,
};
#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;

use crate::common::{open_streaming, read_header_streaming};

#[cfg(feature = "python")]
type BamWriter = bam::io::Writer<bgzf::io::Writer<BufWriter<File>>>;

/// Recalculate NM and MD and atomically replace the output.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (input, reference, *, output))]
pub fn calmd(input: &str, reference: &str, output: &str) -> PyResult<()> {
    let target = std::path::Path::new(output);
    if target.try_exists()? && same_file::is_same_file(input, output)? {
        return Err(PyIOError::new_err("output aliases input"));
    }
    let tmp =
        tempfile::NamedTempFile::new_in(target.parent().unwrap_or(std::path::Path::new(".")))?;
    let mut writer: BamWriter = bam::io::Writer::new(BufWriter::new(tmp.reopen()?));
    calmd_native_to(input, reference, &mut writer)?;
    use std::io::Write;
    writer.into_inner().finish()?.flush()?;
    tmp.persist(target)
        .map_err(|e| PyIOError::new_err(e.to_string()))?;
    Ok(())
}

/// Pure-Rust entry point used by the rubam-samtools shadow CLI in Phase C.
/// Accepts an open BAM writer so the CLI can route output to stdout.
pub fn calmd_native_to<W: std::io::Write>(
    input: &str,
    reference: &str,
    writer: &mut bam::io::Writer<bgzf::io::Writer<W>>,
) -> std::io::Result<()> {
    let indexed = fasta::io::indexed_reader::Builder::default().build_from_path(reference)?;
    let mut cache = ReferenceWindow::new(fasta::Repository::new(
        fasta::repository::adapters::IndexedReader::new(indexed),
    ));
    let mut reader = open_streaming(input)?;
    let header = read_header_streaming(&mut reader)?;
    writer.write_header(&header)?;

    let mut buf = RecordBuf::default();
    while reader.read_record_buf(&header, &mut buf)? != 0 {
        cache.annotate(&header, &mut buf, false)?;
        writer.write_alignment_record(&header, &buf)?;
    }
    Ok(())
}

pub(crate) struct ReferenceWindow {
    repo: fasta::Repository,
    current: Option<(usize, usize, fasta::repository::Sequence)>,
}
impl ReferenceWindow {
    pub(crate) fn new(repo: fasta::Repository) -> Self {
        Self {
            repo,
            current: None,
        }
    }
    pub(crate) fn annotate(
        &mut self,
        header: &sam::Header,
        r: &mut RecordBuf,
        missing_only: bool,
    ) -> io::Result<()> {
        if r.flags().is_unmapped() || r.sequence().is_empty() {
            return Ok(());
        }
        let invalid = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "inconsistent CIGAR, query or reference",
            )
        };
        let id = r.reference_sequence_id().ok_or_else(invalid)?;
        let (name, rs) = header
            .reference_sequences()
            .get_index(id)
            .ok_or_else(invalid)?;
        let mut cursor = r.alignment_start().ok_or_else(invalid)?.get() - 1;
        let mut q = 0usize;
        let seq: &[u8] = r.sequence().as_ref();
        let mut matches = 0usize;
        let mut md = String::new();
        let mut nm = 0u32;
        for op in r.cigar().as_ref() {
            let len = op.len();
            match op.kind() {
                Kind::Insertion | Kind::SoftClip => {
                    if op.kind() == Kind::Insertion {
                        nm += len as u32;
                    }
                    q += len;
                }
                Kind::Skip => cursor += len,
                Kind::HardClip | Kind::Pad => {}
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion => {
                    let end = cursor.checked_add(len).ok_or_else(invalid)?;
                    if end > rs.length().get() {
                        return Err(invalid());
                    }
                    if !self.current.as_ref().is_some_and(|(rid, start, buf)| {
                        *rid == id && *start <= cursor && end <= start + buf.len()
                    }) {
                        let start = cursor.saturating_sub(1024);
                        let stop = (end + 65536).min(rs.length().get());
                        let data = self
                            .repo
                            .get_interval(
                                name.as_ref(),
                                Position::new(start + 1).ok_or_else(invalid)?
                                    ..=Position::new(stop).ok_or_else(invalid)?,
                            )?
                            .ok_or_else(invalid)?;
                        self.current = Some((id, start, data));
                    }
                    let (_, start, data) = self.current.as_ref().ok_or_else(invalid)?;
                    let reference = data
                        .as_ref()
                        .get(cursor - start..end - start)
                        .ok_or_else(invalid)?;
                    if op.kind() == Kind::Deletion {
                        md.push_str(&matches.to_string());
                        md.push('^');
                        matches = 0;
                        md.extend(reference.iter().map(|b| b.to_ascii_uppercase() as char));
                        nm += len as u32;
                    } else {
                        for &base in reference {
                            let b = base.to_ascii_uppercase();
                            let read = seq.get(q).ok_or_else(invalid)?.to_ascii_uppercase();
                            if read == b'=' || (b == read && matches!(b, b'A' | b'C' | b'G' | b'T'))
                            {
                                matches += 1;
                            } else {
                                md.push_str(&matches.to_string());
                                md.push(b as char);
                                matches = 0;
                                nm += 1;
                            }
                            q += 1;
                        }
                    }
                    cursor = end;
                }
            }
        }
        if q != seq.len() {
            return Err(invalid());
        }
        md.push_str(&matches.to_string());
        for (tag, value) in [
            (Tag::EDIT_DISTANCE, Value::from(nm)),
            (Tag::MISMATCHED_POSITIONS, Value::String(md.into())),
        ] {
            if !missing_only || r.data().get(&tag).is_none() {
                r.data_mut().insert(tag, value);
            }
        }
        Ok(())
    }
}
