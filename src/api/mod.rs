//! Read BAM files with [`AlignmentFile`] and inspect each [`AlignedSegment`].
//!
//! [`AlignmentFile::records`] advances the file cursor. [`AlignmentFile::fetch`]
//! opens an independent indexed reader. Both yield a [`Result`] for each record.
//! Propagate errors to avoid silently accepting a partial stream.
//!
//! ```
//! use rubam::api::{AlignmentFile, Result};
//!
//! fn count_reverse(path: &str) -> Result<usize> {
//!     let mut file = AlignmentFile::open(path)?;
//!     let mut count = 0;
//!     for row in file.records() {
//!         if row?.is_reverse() {
//!             count += 1;
//!         }
//!     }
//!     Ok(count)
//! }
//! # count_reverse("tests/fixtures/smoke.bam")?;
//! # Ok::<(), rubam::api::Error>(())
//! ```
//!
//! [`Header`] maps reference IDs to names and lengths. Use [`Cigar`] to
//! interpret operations, or [`AlignedSegment::aux`] to read a typed [`Aux`] tag.

pub mod aligned_segment;
pub mod alignment_file;
pub mod aux_data;
pub mod cigar;
pub mod error;
pub mod header;

pub use aligned_segment::AlignedSegment;
pub use alignment_file::AlignmentFile;
pub use aux_data::{Aux, AuxError};
pub use cigar::Cigar;
pub use error::{Error, Result};
pub use header::Header;
