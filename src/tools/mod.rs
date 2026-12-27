//! Alignment, reference and variant file operations.
//!
//! Use [`sort`], [`index`] and [`view`] for BAM. [`bcftools`] contains
//! the VCF and BCF operations. The standalone programs expose subsets
//! of these functions as `rubam-samtools` and `rubam-bcftools`.

pub mod bcftools;
pub mod calmd;
pub mod faidx;
pub mod flagstat;
pub mod idxstats;
pub mod index;
mod index_output;
pub mod merge;
pub mod sort;
pub mod transforms;
pub mod view;
