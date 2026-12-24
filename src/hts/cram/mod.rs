//! CRAM files, versions 1 to 3.1.

mod block;
mod codec;
mod crai;
mod decode;
mod encode;
mod md5;
mod options;
mod pack;
mod rans;
mod read;
mod refs;
mod tok3;
mod write;

pub use crai::Crai;
pub use decode::Detail;
pub use options::{Options, Refusal};
pub use read::{CramReader, Range};
pub use refs::{check_reference, Fetch};
pub use write::CramWriter;

/// How to open a CRAM file.
#[derive(Clone, Default)]
pub struct Setup {
    pub options: Options,
    pub threads: usize,
    /// Reads the URLs of the references.
    pub fetch: Option<Fetch>,
}
