//! BAM-level statistics: `count_reads` (region) and `flag_stats` (whole file).

use noodles::core::{Position, Region};

use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::common::{open_indexed, read_header_indexed, validate_chrom};

/// Count records in a region matching the given filters.
///
/// `start`/`end` are **1-based and inclusive** (like all free `rubam.*`
/// functions); `AlignmentFile.count()` takes **0-based half-open** coordinates
/// (pysam convention), so `count_reads(.., 101, 120)` covers `af.count(.., 100, 120)`.
///
/// `flag_required` and `flag_filtered` follow the standard SAM convention:
/// a record is kept iff `(record.flags & flag_required) == flag_required`
/// and `(record.flags & flag_filtered) == 0`.
///
/// **Default semantics differ from `AlignmentFile.count()` -- read this.**
/// This free function defaults to `flag_filtered=0x704`, i.e. it *excludes*
/// unmapped (0x4), secondary (0x100), QC-fail (0x200) and duplicate (0x400)
/// records (supplementary records are still counted). That is the
/// `samtools`-style mask. `AlignmentFile.count()`, by contrast, defaults to
/// pysam's `read_callback='nofilter'` and counts *every* record in the
/// region. The two therefore return different totals on the same region by
/// default -- e.g. 7 here vs 8 from the method when a secondary alignment is
/// present. For pysam-equivalent counting, call `count_reads(..., flag_filtered=0)`;
/// for the samtools-style total from the method, pass `read_callback='all'`.
#[pyfunction]
#[pyo3(signature = (
    bam_path,
    chromosome,
    start,
    end,
    min_mapq = 0,
    flag_required = 0,
    flag_filtered = 0x704,
    *, reference_filename=None,
))]
#[allow(clippy::too_many_arguments)]
pub fn count_reads(
    bam_path: &str,
    chromosome: &str,
    start: u64,
    end: u64,
    min_mapq: u8,
    flag_required: u16,
    flag_filtered: u16,
    reference_filename: Option<&str>,
) -> PyResult<u64> {
    if start == 0 || end < start {
        return Err(PyValueError::new_err(format!(
            "invalid interval: start={start}, end={end} (require 1<=start<=end)"
        )));
    }

    if crate::cram::is_cram(bam_path) {
        let mut n = 0;
        crate::cram::visit(
            bam_path,
            reference_filename,
            chromosome,
            start,
            end,
            |_, r| {
                let flags = r.flags().bits();
                if flags & flag_required == flag_required
                    && flags & flag_filtered == 0
                    && crate::common::mapq(r.mapping_quality()) >= min_mapq
                {
                    n += 1;
                }
                Ok(())
            },
        )?;
        return Ok(n);
    }
    let mut reader = open_indexed(bam_path)?;
    let header = read_header_indexed(&mut reader)?;
    validate_chrom(&header, chromosome)?;

    let region = Region::new(
        chromosome.as_bytes().to_vec(),
        Position::new(start as usize).ok_or_else(|| PyValueError::new_err("start must be >= 1"))?
            ..=Position::new(end as usize)
                .ok_or_else(|| PyValueError::new_err("end must be >= 1"))?,
    );
    let region = crate::common::within_contig(region, &header);

    let query = reader
        .query(&header, &region)
        .map_err(|e| PyIOError::new_err(format!("query failed: {e}")))?;

    let mut count: u64 = 0;
    for result in query.records() {
        let record = result.map_err(|e| PyIOError::new_err(format!("record read failed: {e}")))?;
        let flags = record.flags().bits();
        if (flags & flag_required) != flag_required {
            continue;
        }
        if (flags & flag_filtered) != 0 {
            continue;
        }
        let mapq_val = crate::common::mapq(record.mapping_quality());
        if mapq_val < min_mapq {
            continue;
        }
        count += 1;
    }
    Ok(count)
}

/// `samtools flagstat` equivalent: returns a `dict` with the per-category counts
/// (QC-passed only; QC-failed reads are reported separately under `qcfail`).
#[pyfunction]
pub fn flag_stats(py: Python<'_>, bam_path: &str) -> PyResult<Py<PyDict>> {
    let c = crate::tools::flagstat::count(bam_path)
        .map_err(|e| PyIOError::new_err(format!("flag_stats: {e}")))?;
    let dict = PyDict::new(py);
    dict.set_item("total", c.total[0])?;
    dict.set_item("qcfail", c.total[1])?;
    for (key, [passed, _]) in [
        ("primary", c.primary),
        ("secondary", c.secondary),
        ("supplementary", c.supplementary),
        ("duplicates", c.duplicates),
        ("primary_duplicates", c.primary_duplicates),
        ("mapped", c.mapped),
        ("primary_mapped", c.primary_mapped),
        ("paired", c.paired),
        ("read_1", c.read_1),
        ("read_2", c.read_2),
        ("properly_paired", c.properly_paired),
        ("with_itself_and_mate_mapped", c.with_mate_mapped),
        ("singletons", c.singletons),
        ("mate_mapped_to_different_chr", c.mate_diff_chr),
        ("mate_mapped_to_different_chr_mapq_5", c.mate_diff_chr_mapq5),
    ] {
        dict.set_item(key, passed)?;
    }
    Ok(dict.into())
}
