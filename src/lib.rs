#![forbid(unsafe_code)]
#![deny(clippy::unwrap_used)]
//! Read BAM alignments, calculate depth and work with indexed variant files.
//!
//! The default Rust build includes the BAM reader in [`api`], coverage routines
//! in [`depth`] and file operations in [`tools`]. It requires Rust 1.91 or later.
//! The optional `python` feature builds the extension used by the
//! [Python package](https://pypi.org/project/rubam/).
//!
//! # Count alignments in an indexed BAM
//!
//! [`api::AlignmentFile::fetch`] takes a zero-based, half-open interval.
//! This example counts all records overlapping the first 1,000 bases of `chr1`
//! in the small indexed BAM shipped in the source archive.
//!
//! ```
//! use rubam::api::AlignmentFile;
//!
//! # fn main() -> rubam::api::Result<()> {
//! let file = AlignmentFile::open("tests/fixtures/smoke.bam")?;
//! let mut count = 0;
//! for record in file.fetch("chr1", 0, 1_000)? {
//!     record?;
//!     count += 1;
//! }
//! assert_eq!(count, 50);
//! # Ok(())
//! # }
//! ```
//!
//! For an unindexed BAM use [`api::AlignmentFile::records`]. For per-base
//! coverage, [`depth::compute_depths_native`] takes **one-based inclusive**
//! coordinates. See the [user guides](https://github.com/victormar1/rubam/tree/main/docs)
//! for file formats, filters and command-line examples.

#[cfg(feature = "python")]
use pyo3::prelude::*;

#[cfg(feature = "python")]
pub mod alignment;
pub mod api;
#[cfg(feature = "python")]
pub mod bgzf_file;
pub mod common;
#[cfg(feature = "python")]
mod compat;
pub mod cram;
pub mod depth;
#[cfg(feature = "python")]
pub mod fasta_file;
#[cfg(feature = "python")]
pub mod fastx_file;
#[cfg(any(feature = "python", test))]
#[cfg_attr(not(feature = "python"), allow(dead_code, unused_imports))]
mod hts;
#[cfg(feature = "python")]
pub mod pileup;
#[cfg(feature = "python")]
pub mod pileup_iter;
#[cfg(feature = "python")]
pub mod stats;
#[cfg(feature = "python")]
pub mod tabix_file;
pub mod tools;
#[cfg(feature = "python")]
pub mod variant;

/// Python module: `rubam._rubam`.
#[cfg(feature = "python")]
#[pymodule(gil_used = true)]
fn _rubam(m: &Bound<'_, PyModule>) -> PyResult<()> {
    #[cfg(unix)]
    variant::register_fork_hook(m)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(depth::get_depths, m)?)?;
    m.add_function(wrap_pyfunction!(depth::get_depths_numpy, m)?)?;
    m.add_function(wrap_pyfunction!(depth::get_depths_regions, m)?)?;
    m.add_function(wrap_pyfunction!(pileup::pileup_bases, m)?)?;
    m.add_function(wrap_pyfunction!(pileup::pileup_bases_numpy, m)?)?;
    m.add_function(wrap_pyfunction!(stats::count_reads, m)?)?;
    m.add_function(wrap_pyfunction!(stats::flag_stats, m)?)?;
    m.add_function(wrap_pyfunction!(tools::transforms::fastq, m)?)?;
    m.add_function(wrap_pyfunction!(tools::transforms::fasta, m)?)?;
    m.add_function(wrap_pyfunction!(tools::transforms::split, m)?)?;
    m.add_function(wrap_pyfunction!(tools::transforms::reheader, m)?)?;
    m.add_function(wrap_pyfunction!(tools::transforms::quickcheck, m)?)?;
    m.add_function(wrap_pyfunction!(tools::sort::sort, m)?)?;
    m.add_function(wrap_pyfunction!(tools::index::index, m)?)?;
    m.add_function(wrap_pyfunction!(tools::view::view, m)?)?;
    m.add_function(wrap_pyfunction!(tools::merge::merge, m)?)?;
    m.add_function(wrap_pyfunction!(tools::idxstats::idxstats, m)?)?;
    m.add_function(wrap_pyfunction!(tools::flagstat::flagstat_py, m)?)?;
    m.add_function(wrap_pyfunction!(tools::faidx::faidx, m)?)?;
    m.add_function(wrap_pyfunction!(tools::calmd::calmd, m)?)?;
    m.add_function(wrap_pyfunction!(tools::bcftools::view::bcftools_view, m)?)?;
    m.add_function(wrap_pyfunction!(tools::bcftools::sort::bcftools_sort, m)?)?;
    m.add_function(wrap_pyfunction!(tools::bcftools::index::bcftools_index, m)?)?;
    m.add_function(wrap_pyfunction!(
        tools::bcftools::concat::bcftools_concat,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(tools::bcftools::query::bcftools_query, m)?)?;
    m.add_function(wrap_pyfunction!(tools::bcftools::stats::bcftools_stats, m)?)?;
    m.add_function(wrap_pyfunction!(tools::bcftools::norm::bcftools_norm, m)?)?;
    compat::register(m)?;
    m.add_class::<alignment::AlignmentFile>()?;
    m.add_class::<alignment::AlignedSegment>()?;
    m.add_class::<alignment::AlignmentFileIter>()?;
    m.add_class::<alignment::AlignmentFileStreamIter>()?;
    m.add_class::<alignment::AlignmentFileFetchIter>()?;
    m.add_class::<alignment::Header>()?;
    m.add_class::<fasta_file::FastaFile>()?;
    m.add_class::<bgzf_file::BGZFile>()?;
    m.add_class::<fastx_file::FastxFile>()?;
    m.add_class::<fastx_file::FastxRecord>()?;
    m.add_class::<tabix_file::TabixFile>()?;
    m.add_class::<tabix_file::TabixFileIter>()?;
    m.add_class::<pileup_iter::PileupColumn>()?;
    m.add_class::<pileup_iter::PileupIter>()?;
    m.add_function(wrap_pyfunction!(tools::bcftools::repair::repair_vcf, m)?)?;
    m.add_class::<variant::VariantFile>()?;
    m.add_class::<variant::VariantFileIter>()?;
    m.add_class::<variant::VariantFileFetchIter>()?;
    m.add_class::<variant::VariantRecord>()?;
    m.add_class::<variant::VariantSamples>()?;
    m.add_class::<variant::VariantSamplesIter>()?;
    m.add_class::<variant::VariantSample>()?;
    m.add_class::<variant::VariantHeader>()?;
    m.add_class::<variant::VariantContigs>()?;
    m.add_class::<variant::VariantContigsIter>()?;
    m.add_class::<variant::VariantContig>()?;
    m.add_class::<variant::VariantInfoDefs>()?;
    m.add_class::<variant::VariantInfoDefsIter>()?;
    m.add_class::<variant::VariantFormatDefs>()?;
    m.add_class::<variant::VariantFormatDefsIter>()?;
    m.add_class::<variant::VariantFieldDef>()?;
    Ok(())
}
