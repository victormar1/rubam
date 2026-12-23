//! Pure-Rust public API, usable without pyo3.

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
