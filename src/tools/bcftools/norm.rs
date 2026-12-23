//! `bcftools norm` — split multi-allelic sites and left-align indels.
//!
//!   - `-m -`: one ALT per record, with `Number=A/R/G` values split as well.
//!   - `-f/--reference ref.fa`: check REF, then trim and left-align alleles.

use std::io;
use std::path::Path;

use noodles::core::{Position, Region};
use noodles::fasta;
use noodles::vcf::{
    self,
    header::record::value::map::{format, info},
    variant::{
        record_buf::{
            info::field::{value::Array as InfoArray, Value as InfoValue},
            samples::sample::value::{
                genotype::Allele, Array as SampleArray, Genotype, Value as SampleValue,
            },
            Samples,
        },
        RecordBuf,
    },
};
#[cfg(feature = "python")]
use pyo3::exceptions::{PyIOError, PyValueError};
#[cfg(feature = "python")]
use pyo3::prelude::*;

pub use super::io::OutputFormat;
use super::io::{write_file, Input};

fn invalid(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

// ---------------------------------------------------------------------------
// Multi-allelic split
// ---------------------------------------------------------------------------

/// How many values a field holds.
#[derive(Clone, Copy)]
enum Per {
    Alt,
    Allele,
    Genotype,
}

/// Values kept for allele `allele` (1-based) of a site with `alts` ALT alleles.
/// `None` if the number of values does not match the site.
fn kept(per: Per, allele: usize, alts: usize, len: usize) -> Option<Vec<usize>> {
    let alleles = alts + 1;
    match per {
        Per::Alt if len == alts => Some(vec![allele - 1]),
        Per::Allele if len == alleles => Some(vec![0, allele]),
        Per::Genotype if len == alleles * (alleles + 1) / 2 => {
            let first = allele * (allele + 1) / 2;
            Some(vec![0, first, first + allele])
        }
        // Haploid sample
        Per::Genotype if len == alleles => Some(vec![0, allele]),
        _ => None,
    }
}

macro_rules! split_array {
    ($array:ident, $value:expr, $per:expr, $allele:expr, $alts:expr) => {{
        macro_rules! pick {
            ($v:expr) => {
                kept($per, $allele, $alts, $v.len())
                    .map(|keep| keep.into_iter().map(|i| $v[i].clone()).collect())
            };
        }
        match $value {
            $array::Integer(v) => pick!(v).map($array::Integer),
            $array::Float(v) => pick!(v).map($array::Float),
            $array::Character(v) => pick!(v).map($array::Character),
            $array::String(v) => pick!(v).map($array::String),
        }
    }};
}

/// One record for each ALT allele. Values that do not match the number of
/// alleles are set to missing, since they cannot be attributed.
fn split(record: &RecordBuf, header: &vcf::Header, allele: usize) -> RecordBuf {
    let alts = record.alternate_bases().as_ref().len();
    let mut out = record.clone();
    let alt = record.alternate_bases().as_ref()[allele - 1].clone();
    *out.alternate_bases_mut() = vec![alt].into();

    for (key, value) in out.info_mut().as_mut() {
        let per = match header.infos().get(key).map(|d| d.number()) {
            Some(info::Number::AlternateBases) => Per::Alt,
            Some(info::Number::ReferenceAlternateBases) => Per::Allele,
            Some(info::Number::Samples) => Per::Genotype,
            _ => continue,
        };
        if let Some(InfoValue::Array(array)) = value {
            *value = split_array!(InfoArray, array, per, allele, alts).map(InfoValue::Array);
        }
    }

    let (keys, mut rows): (_, Vec<Vec<Option<SampleValue>>>) =
        std::mem::take(out.samples_mut()).into();
    for row in &mut rows {
        for (key, value) in keys.as_ref().iter().zip(row) {
            if let Some(SampleValue::Genotype(gt)) = value {
                let alleles = gt.as_ref().iter().map(|a| {
                    // The other ALT alleles become the reference
                    let position = a.position().map(|p| usize::from(p == allele));
                    Allele::new(position, a.phasing())
                });
                *value = Some(SampleValue::Genotype(alleles.collect::<Genotype>()));
                continue;
            }
            let per = match header.formats().get(key).map(|d| d.number()) {
                Some(format::Number::AlternateBases) => Per::Alt,
                Some(format::Number::ReferenceAlternateBases) => Per::Allele,
                Some(format::Number::Samples) => Per::Genotype,
                _ => continue,
            };
            if let Some(SampleValue::Array(array)) = value {
                *value =
                    split_array!(SampleArray, array, per, allele, alts).map(SampleValue::Array);
            }
        }
    }
    *out.samples_mut() = Samples::new(keys, rows);
    out
}

// ---------------------------------------------------------------------------
// Alignment on the reference
// ---------------------------------------------------------------------------

/// Bases read at once. Sites are usually close to each other.
const WINDOW: usize = 1 << 16;

/// Uppercase reference bases, read by windows.
struct Reference {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<std::fs::File>>,
    name: String,
    length: usize,
    /// 1-based position of the first base in `bases`.
    start: usize,
    bases: Vec<u8>,
}

impl Reference {
    fn open(path: &Path) -> io::Result<Self> {
        let mut fai = path.as_os_str().to_owned();
        fai.push(".fai");
        if !Path::new(&fai).try_exists()? {
            crate::tools::faidx::faidx_index_only(&path.to_string_lossy())?;
        }
        Ok(Self {
            reader: fasta::io::indexed_reader::Builder::default().build_from_path(path)?,
            name: String::new(),
            length: 0,
            start: 1,
            bases: Vec::new(),
        })
    }

    fn select(&mut self, name: &str) -> io::Result<()> {
        if self.name != name {
            let index: &[_] = self.reader.index().as_ref();
            let entry = index
                .iter()
                .find(|entry| entry.name() == name.as_bytes())
                .ok_or_else(|| invalid(format!("contig {name:?} is not in the reference")))?;
            self.length = entry.length() as usize;
            self.name = name.to_owned();
            self.bases.clear();
        }
        Ok(())
    }

    /// Base at a 1-based position of the selected contig, if it exists.
    fn base(&mut self, position: usize) -> io::Result<Option<u8>> {
        if position == 0 || position > self.length {
            return Ok(None);
        }
        if position < self.start || position >= self.start + self.bases.len() {
            // Alignment moves to the left: keep some room on that side
            let start = position.saturating_sub(WINDOW / 4).max(1);
            let end = (start + WINDOW).min(self.length);
            let interval = crate::common::position(start)?..=crate::common::position(end)?;
            let record = self
                .reader
                .query(&Region::new(self.name.as_bytes(), interval))?;
            self.bases = record.sequence().as_ref().to_ascii_uppercase();
            self.start = start;
        }
        Ok(self.bases.get(position - self.start).copied())
    }
}

/// Trim and left-align the alleles of a record, REF first, as bcftools does.
/// Returns whether it changed. Symbolic, spanning and breakend alleles have no
/// alignment, and only their REF is checked.
fn align(record: &mut RecordBuf, reference: &mut Reference) -> io::Result<bool> {
    let Some(start) = record.variant_start().map(usize::from) else {
        return Ok(false);
    };
    reference.select(record.reference_sequence_name())?;
    let ref_bases = record.reference_bases().to_ascii_uppercase();
    for (i, base) in ref_bases.bytes().enumerate() {
        let expected = reference.base(start + i)?;
        let known = |b: u8| matches!(b, b'A' | b'C' | b'G' | b'T');
        if expected.is_none_or(|e| e != base && known(e) && known(base)) {
            return Err(invalid(format!(
                "REF does not match the reference at {}:{}",
                record.reference_sequence_name(),
                start + i
            )));
        }
    }

    let alts = record.alternate_bases().as_ref();
    if alts.is_empty() {
        if ref_bases.len() < 2 {
            return Ok(false);
        }
        record.reference_bases_mut().truncate(1);
        return Ok(true);
    }
    let mut alleles = vec![record.reference_bases().as_bytes().to_vec()];
    for alt in alts {
        match alt {
            Some(alt) if alt.bytes().all(|b| b.is_ascii_alphabetic()) => {
                alleles.push(alt.as_bytes().to_vec());
            }
            _ => return Ok(false),
        }
    }
    if alleles.iter().all(|a| a.len() == 1) || alleles.iter().all(|a| *a == alleles[0]) {
        return Ok(false);
    }

    let mut position = start;
    let last = |a: &Vec<u8>| a.last().map(u8::to_ascii_uppercase);
    while alleles.iter().all(|a| last(a) == last(&alleles[0])) {
        // An allele cannot be left empty, except by moving to the left
        if alleles.iter().any(|a| a.len() == 1) {
            let previous = if position > 1 {
                reference.base(position - 1)?
            } else {
                None
            };
            let Some(base) = previous else {
                break;
            };
            position -= 1;
            alleles.iter_mut().for_each(|a| a.insert(0, base));
        }
        alleles.iter_mut().for_each(|a| a.truncate(a.len() - 1));
    }
    let mut trimmed = 0;
    while alleles
        .iter()
        .all(|a| a.len() > trimmed + 1 && a[trimmed].eq_ignore_ascii_case(&alleles[0][trimmed]))
    {
        trimmed += 1;
    }
    position += trimmed;

    let mut texts = alleles
        .iter()
        .map(|a| String::from_utf8_lossy(&a[trimmed..]).into_owned());
    let new_ref = texts.next().unwrap_or_default();
    if position == start && new_ref == record.reference_bases() {
        return Ok(false);
    }
    *record.variant_start_mut() = Position::new(position);
    *record.reference_bases_mut() = new_ref;
    *record.alternate_bases_mut() = texts.map(Some).collect::<Vec<_>>().into();
    // The span now follows REF. A split site keeps the END of a symbolic allele
    let end = position + record.reference_bases().len() - 1;
    if let Some(Some(InfoValue::Integer(n))) = record.info_mut().as_mut().get_mut("END") {
        *n = i32::try_from(end).map_err(|e| invalid(e.to_string()))?;
    }
    Ok(true)
}

// ---------------------------------------------------------------------------
// Core native function
// ---------------------------------------------------------------------------

/// Sites are held until the input is this far, since alignment moves them to
/// the left. bcftools holds 1000 bases.
const MAX_SHIFT: usize = 100_000;

/// Native norm. Returns (records_in, records_out, left_aligned_count).
pub fn norm_native(
    input: &str,
    output: &Path,
    format: OutputFormat,
    split_multiallelic: bool,
    reference: Option<&Path>,
) -> io::Result<(usize, usize, usize)> {
    if let Some(path) = reference {
        crate::common::check_alias(&path.to_string_lossy(), output)?;
    }
    let mut source = Input::open(input)?;
    let header = source.header.clone();
    let mut reference = reference.map(Reference::open).transpose()?;

    write_file(&[input], output, format, Some(&header), |writer| {
        let (mut total, mut written, mut aligned) = (0, 0, 0);
        // Alignment can reorder close sites
        let mut block: Vec<RecordBuf> = Vec::new();
        let mut record = RecordBuf::default();
        let start = |r: &RecordBuf| r.variant_start().map_or(0, usize::from);
        loop {
            let more = source.read(&mut record)?;
            let done = !more
                || reference.is_none()
                || block.first().is_some_and(|r| {
                    r.reference_sequence_name() != record.reference_sequence_name()
                });
            let limit = if done {
                usize::MAX
            } else {
                start(&record).saturating_sub(MAX_SHIFT)
            };
            if done || block.first().is_some_and(|r| start(r) + MAX_SHIFT < limit) {
                block.sort_by_key(start);
                let ready = block.partition_point(|r| start(r) < limit);
                for r in block.drain(..ready) {
                    writer.write_record(&header, &r)?;
                    written += 1;
                }
            }
            if !more {
                return Ok((total, written, aligned));
            }
            total += 1;
            let first = block.len();
            let alts = record.alternate_bases().as_ref().len();
            if split_multiallelic && alts > 1 {
                block.extend((1..=alts).map(|i| split(&record, &header, i)));
            } else {
                block.push(std::mem::take(&mut record));
            }
            if let Some(reference) = &mut reference {
                for r in &mut block[first..] {
                    aligned += usize::from(align(r, reference)?);
                }
            }
        }
    })
}

// ---------------------------------------------------------------------------
// Python-facing wrapper
// ---------------------------------------------------------------------------

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_norm")]
#[pyo3(signature = (
    input,
    output,
    *,
    output_type = None,
    multiallelic = "",
    reference = None,
))]
pub fn bcftools_norm(
    input: &str,
    output: &str,
    output_type: Option<&str>,
    multiallelic: &str,
    reference: Option<&str>,
) -> PyResult<Py<PyAny>> {
    let format = super::io::output_format(output_type, output)?;
    let split = match multiallelic {
        "" => false,
        "-" => true,
        "+" => {
            return Err(PyValueError::new_err(
                "-m + (join) is not supported, use -m -",
            ))
        }
        other => return Err(PyValueError::new_err(format!("unknown -m {other:?}"))),
    };
    let ref_path = reference.map(Path::new);
    let (in_n, out_n, la_n) = norm_native(input, Path::new(output), format, split, ref_path)
        .map_err(|e| PyIOError::new_err(format!("bcftools norm: {e}")))?;
    Python::attach(|py| {
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("records_in", in_n)?;
        dict.set_item("records_out", out_n)?;
        dict.set_item("left_aligned", la_n)?;
        Ok(dict.into())
    })
}
