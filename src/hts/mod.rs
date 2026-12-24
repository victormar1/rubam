//! File layer with htslib semantics: byte streams, BGZF virtual offsets, format
//! detection and the BAI, CSI and TBI indexes. `rubam.compat.pysam` is built on it.

mod ahead;
pub mod aln;
pub mod bam;
pub mod baq;
mod batch;
pub mod bgzf;
mod bins;
pub mod cram;
pub mod expr;
pub mod fai;
pub mod file;
pub mod format;
pub mod index;
pub mod input;
pub mod lines;
pub(crate) mod log;
pub mod mods;
pub mod pileup;
mod regex;
pub mod sam;
pub mod tbx;
pub mod vcf;
