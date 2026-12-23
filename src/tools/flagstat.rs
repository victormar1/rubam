//! samtools flagstat: per-category counts, split by the QC-fail flag.

use std::io::{self, Write};

#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;

use crate::common::{open_streaming, read_header_streaming};

const FLAG_PAIRED: u16 = 0x1;
const FLAG_PROPER: u16 = 0x2;
const FLAG_UNMAP: u16 = 0x4;
const FLAG_MUNMAP: u16 = 0x8;
const FLAG_READ1: u16 = 0x40;
const FLAG_READ2: u16 = 0x80;
const FLAG_SECONDARY: u16 = 0x100;
const FLAG_QCFAIL: u16 = 0x200;
const FLAG_DUP: u16 = 0x400;
const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// QC-passed then QC-failed records.
type Pair = [u64; 2];

#[derive(Default)]
pub(crate) struct Counts {
    pub total: Pair,
    pub primary: Pair,
    pub secondary: Pair,
    pub supplementary: Pair,
    pub duplicates: Pair,
    pub primary_duplicates: Pair,
    pub mapped: Pair,
    pub primary_mapped: Pair,
    pub paired: Pair,
    pub read_1: Pair,
    pub read_2: Pair,
    pub properly_paired: Pair,
    pub with_mate_mapped: Pair,
    pub singletons: Pair,
    pub mate_diff_chr: Pair,
    pub mate_diff_chr_mapq5: Pair,
}

/// pysam-compatible `flagstat`: returns the samtools-style multi-line
/// flagstat report as a Python `str` (drop-in for `pysam.flagstat(bam)`).
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "flagstat", signature = (input))]
pub fn flagstat_py(input: &str) -> PyResult<String> {
    let mut buf: Vec<u8> = Vec::new();
    flagstat_native(input, &mut buf).map_err(|e| PyIOError::new_err(format!("flagstat: {e}")))?;
    String::from_utf8(buf)
        .map_err(|e| PyIOError::new_err(format!("flagstat: non-UTF-8 output: {e}")))
}

/// Pure-Rust entry point used by the rubam-samtools shadow CLI in Phase C.
/// Writes the 16 lines of samtools flagstat to `out`.
pub fn flagstat_native<W: Write>(input: &str, out: &mut W) -> io::Result<()> {
    let c = count(input)?;
    let rate = |n: Pair, of: Pair| {
        let one = |i: usize| match of[i] {
            0 => "N/A".to_owned(),
            total => format!("{:.2}%", n[i] as f64 / total as f64 * 100.0),
        };
        format!(" ({} : {})", one(0), one(1))
    };
    let lines = [
        (
            c.total,
            "in total (QC-passed reads + QC-failed reads)",
            String::new(),
        ),
        (c.primary, "primary", String::new()),
        (c.secondary, "secondary", String::new()),
        (c.supplementary, "supplementary", String::new()),
        (c.duplicates, "duplicates", String::new()),
        (c.primary_duplicates, "primary duplicates", String::new()),
        (c.mapped, "mapped", rate(c.mapped, c.total)),
        (
            c.primary_mapped,
            "primary mapped",
            rate(c.primary_mapped, c.primary),
        ),
        (c.paired, "paired in sequencing", String::new()),
        (c.read_1, "read1", String::new()),
        (c.read_2, "read2", String::new()),
        (
            c.properly_paired,
            "properly paired",
            rate(c.properly_paired, c.paired),
        ),
        (
            c.with_mate_mapped,
            "with itself and mate mapped",
            String::new(),
        ),
        (c.singletons, "singletons", rate(c.singletons, c.paired)),
        (
            c.mate_diff_chr,
            "with mate mapped to a different chr",
            String::new(),
        ),
        (
            c.mate_diff_chr_mapq5,
            "with mate mapped to a different chr (mapQ>=5)",
            String::new(),
        ),
    ];
    for ([pass, fail], label, rate) in lines {
        writeln!(out, "{pass} + {fail} {label}{rate}")?;
    }
    Ok(())
}

pub(crate) fn count(input: &str) -> io::Result<Counts> {
    let mut reader = open_streaming(input)?;
    read_header_streaming(&mut reader)?;
    let mut c = Counts::default();
    let mut record = noodles::bam::Record::default();
    while reader.read_record(&mut record)? != 0 {
        let flags = record.flags().bits();
        let has = |bit: u16| flags & bit != 0;
        let qc = usize::from(has(FLAG_QCFAIL));
        let mapped = !has(FLAG_UNMAP);
        let add = |counter: &mut Pair, hit: bool| counter[qc] += u64::from(hit);
        add(&mut c.total, true);
        add(&mut c.duplicates, has(FLAG_DUP));
        add(&mut c.mapped, mapped);
        if has(FLAG_SECONDARY) {
            add(&mut c.secondary, true);
            continue;
        }
        if has(FLAG_SUPPLEMENTARY) {
            add(&mut c.supplementary, true);
            continue;
        }
        add(&mut c.primary, true);
        add(&mut c.primary_duplicates, has(FLAG_DUP));
        add(&mut c.primary_mapped, mapped);
        if !has(FLAG_PAIRED) {
            continue;
        }
        add(&mut c.paired, true);
        add(&mut c.read_1, has(FLAG_READ1));
        add(&mut c.read_2, has(FLAG_READ2));
        add(&mut c.properly_paired, has(FLAG_PROPER) && mapped);
        add(&mut c.singletons, mapped && has(FLAG_MUNMAP));
        if mapped && !has(FLAG_MUNMAP) {
            add(&mut c.with_mate_mapped, true);
            let other = record.reference_sequence_id().transpose()?
                != record.mate_reference_sequence_id().transpose()?;
            add(&mut c.mate_diff_chr, other);
            add(
                &mut c.mate_diff_chr_mapq5,
                other && crate::common::mapq(record.mapping_quality()) >= 5,
            );
        }
    }
    Ok(c)
}
