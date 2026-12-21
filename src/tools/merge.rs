//! Stable k-way merge of coordinate-sorted BAMs. Never reinterpret numeric reference IDs.
use noodles::sam::{alignment::io::Write as _, alignment::RecordBuf};
use noodles::{bam, sam};
#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::Path;

use crate::common::open_streaming;

/// Concatenate multiple coordinate-sorted BAMs into a single output BAM.
/// Equivalent to `samtools merge -f OUTPUT INPUTS...` (force=true by default).
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (inputs, output, *, force = true))]
pub fn merge(inputs: Vec<String>, output: &str, force: bool) -> PyResult<()> {
    if inputs.is_empty() {
        return Err(PyValueError::new_err("merge needs at least one input"));
    }
    let inputs_ref: Vec<&str> = inputs.iter().map(|s| s.as_str()).collect();
    merge_native(&inputs_ref, output, force).map_err(|e| PyIOError::new_err(format!("merge: {e}")))
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

pub(crate) fn check_input(input: &str, output: &Path) -> io::Result<()> {
    if output.try_exists()? && same_file::is_same_file(input, output)? {
        return Err(invalid("output aliases an input file"));
    }
    check_eof(input)
}

pub(super) fn check_eof(input: impl AsRef<Path>) -> io::Result<()> {
    check_eof_file(&mut File::open(input)?)
}

pub(crate) fn check_eof_file(f: &mut File) -> io::Result<()> {
    // A block-aligned truncation can otherwise look like a normal end of stream.
    const EOF: [u8; 28] = [
        31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    if f.metadata()?.len() < EOF.len() as u64 {
        return Err(invalid("missing BGZF EOF marker"));
    }
    f.seek(SeekFrom::End(-28))?;
    let mut end = [0; 28];
    f.read_exact(&mut end)?;
    if end != EOF {
        return Err(invalid("missing BGZF EOF marker"));
    }
    Ok(())
}

fn compatible(a: &sam::Header, b: &sam::Header) -> io::Result<()> {
    if !a
        .reference_sequences()
        .iter()
        .eq(b.reference_sequences().iter())
    {
        return Err(invalid(
            "incompatible BAM reference dictionary (name, order, length or metadata)",
        ));
    }
    // Do not guess a renaming policy for conflicting sample or provenance IDs.
    if a.read_groups() != b.read_groups() || a.programs() != b.programs() {
        return Err(invalid("incompatible BAM RG or PG definitions"));
    }
    Ok(())
}

pub(crate) fn validate_record(r: &RecordBuf, header: &sam::Header) -> io::Result<()> {
    let n = header.reference_sequences().len();
    if [r.reference_sequence_id(), r.mate_reference_sequence_id()]
        .into_iter()
        .flatten()
        .any(|id| id >= n)
    {
        return Err(invalid("record or mate outside reference dictionary"));
    }
    use sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};
    for tag in [Tag::READ_GROUP, Tag::PROGRAM] {
        if let Some(value) = r.data().get(&tag) {
            let Value::String(id) = value else {
                return Err(invalid("invalid RG or PG tag"));
            };
            if !(if tag == Tag::READ_GROUP {
                header.read_groups().contains_key(id)
            } else {
                header.programs().as_ref().contains_key(id)
            }) {
                return Err(invalid("undeclared RG or PG identifier"));
            }
        }
    }
    Ok(())
}

pub(crate) fn key(r: &RecordBuf) -> (usize, usize) {
    (
        r.reference_sequence_id().unwrap_or(usize::MAX),
        r.alignment_start().map(|p| p.get()).unwrap_or(0),
    )
}

pub fn merge_native(inputs: &[&str], output: &str, force: bool) -> io::Result<()> {
    merge_sorted(inputs, output, force, true)
}

/// Sorted runs from a single input already share the same metadata.
pub(super) fn merge_sorted(
    inputs: &[&str],
    output: &str,
    force: bool,
    check_tags: bool,
) -> io::Result<()> {
    let target = Path::new(output);
    if !force && target.try_exists()? {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "output already exists",
        ));
    }
    let mut readers = Vec::new();
    let mut common = None;
    for input in inputs {
        check_input(input, target)?;
        let mut reader = open_streaming(input)?;
        let h = reader.read_header()?;
        if let Some(first) = &common {
            compatible(first, &h)?;
        } else {
            common = Some(h);
        }
        readers.push(reader);
    }
    let header = common.ok_or_else(|| invalid("merge needs at least one input"))?;
    let mut tmp = tempfile::NamedTempFile::new_in(target.parent().unwrap_or(Path::new(".")))?;
    let mut writer = bam::io::Writer::new(tmp.as_file_mut());
    writer.write_header(&header)?;
    let mut records = vec![RecordBuf::default(); readers.len()];
    let mut queue = BinaryHeap::new();
    for (i, reader) in readers.iter_mut().enumerate() {
        if reader.read_record_buf(&header, &mut records[i])? != 0 {
            queue.push(Reverse((key(&records[i]), i)));
        }
    }
    while let Some(Reverse((prev, i))) = queue.pop() {
        let r = &mut records[i];
        if check_tags {
            validate_record(r, &header)?;
        }
        writer.write_alignment_record(&header, r)?;
        if readers[i].read_record_buf(&header, r)? != 0 {
            let k = key(r);
            if k < prev {
                return Err(invalid("input is not coordinate sorted"));
            }
            queue.push(Reverse((k, i)));
        }
    }
    writer.into_inner().finish()?.flush()?;
    tmp.as_file().sync_all()?;
    if force {
        tmp.persist(target)?;
    } else {
        tmp.persist_noclobber(target)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn header_order_length_and_metadata_are_significant() -> Result<(), Box<dyn std::error::Error>>
    {
        let header = "@SQ\tSN:a\tLN:5\n@SQ\tSN:b\tLN:6\n@RG\tID:r\tSM:s\n@PG\tID:p\tPN:app\n";
        let a = header.parse()?;
        for other in [
            header.replace("LN:5", "LN:7"),
            header.replace(
                "@SQ\tSN:a\tLN:5\n@SQ\tSN:b\tLN:6",
                "@SQ\tSN:b\tLN:6\n@SQ\tSN:a\tLN:5",
            ),
            header.replace("SM:s", "SM:t"),
            header.replace("PN:app", "PN:other"),
        ] {
            assert!(compatible(&a, &other.parse()?).is_err());
        }
        let bad = RecordBuf::builder()
            .set_mate_reference_sequence_id(2)
            .build();
        assert!(validate_record(&bad, &a).is_err());
        Ok(())
    }
}
