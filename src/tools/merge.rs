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
use std::io::{self, Write};
use std::path::Path;

use crate::common::{open_streaming, read_header_streaming};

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
    crate::common::check_alias(input, output)?;
    check_eof(input)
}

pub(super) fn check_eof(input: impl AsRef<Path>) -> io::Result<()> {
    check_eof_file(&mut File::open(input)?)
}

pub(crate) fn check_eof_file(f: &mut File) -> io::Result<()> {
    // A block-aligned truncation can otherwise look like a normal end of stream.
    if !crate::common::has_bgzf_eof(f)? {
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
        let h = read_header_streaming(&mut reader)?;
        if let Some(first) = &common {
            compatible(first, &h)?;
        } else {
            common = Some(h);
        }
        readers.push(reader);
    }
    let header = common.ok_or_else(|| invalid("merge needs at least one input"))?;
    let mut encode = |file: &mut File| write_merged(&mut readers, &header, check_tags, file);
    if force {
        return crate::common::publish(target, encode);
    }
    let mut tmp = crate::common::staged(target)?;
    encode(tmp.as_file_mut())?;
    tmp.persist_noclobber(target)?;
    Ok(())
}

fn write_merged(
    readers: &mut [crate::common::StreamingBamReader],
    header: &sam::Header,
    check_tags: bool,
    file: &mut File,
) -> io::Result<()> {
    let mut writer = bam::io::Writer::new(&mut *file);
    crate::common::write_bam_header(writer.get_mut(), header)?;
    let mut records = vec![RecordBuf::default(); readers.len()];
    let mut queue = BinaryHeap::new();
    for (i, reader) in readers.iter_mut().enumerate() {
        if reader.read_record_buf(header, &mut records[i])? != 0 {
            queue.push(Reverse((key(&records[i]), i)));
        }
    }
    while let Some(Reverse((prev, i))) = queue.pop() {
        let r = &mut records[i];
        if check_tags {
            validate_record(r, header)?;
        }
        writer.write_alignment_record(header, r)?;
        if readers[i].read_record_buf(header, r)? != 0 {
            let k = key(r);
            if k < prev {
                return Err(invalid("input is not coordinate sorted"));
            }
            queue.push(Reverse((k, i)));
        }
    }
    writer.into_inner().finish()?.flush()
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
