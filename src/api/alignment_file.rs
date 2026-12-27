//! AlignmentFile — opens a BAM and iterates records.
//!
//! Indexed queries open an independent stream and accept BAI and CSI indexes.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use noodles::bam;

use super::aligned_segment::AlignedSegment;
use super::error::{Error, Result};
use super::header::Header;

/// Streaming BAM reader. `records()` yields `AlignedSegment`s in file order.
pub struct AlignmentFile {
    reader: bam::io::Reader<noodles::bgzf::io::Reader<Box<dyn BufRead + Send>>>,
    header: Header,
    path: std::path::PathBuf,
}

impl AlignmentFile {
    /// Open a BAM and read its header. Sequential access works without an index.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref().to_owned();
        crate::common::warn_if_truncated(&path);
        let f: Box<dyn BufRead + Send> = Box::new(BufReader::new(File::open(&path)?));
        // bam::io::Reader::new wraps the inner reader in bgzf::io::Reader internally.
        let mut reader = bam::io::Reader::new(f);
        let h = crate::common::read_bam_header_tolerant(reader.get_mut()).map_err(Error::Io)?;
        Ok(Self {
            path,
            reader,
            header: Header::from_noodles(h),
        })
    }

    /// Fetch overlaps in a zero-based half-open interval. No effect on records().
    pub fn fetch(
        &self,
        contig: &str,
        start: usize,
        end: usize,
    ) -> Result<impl Iterator<Item = Result<AlignedSegment>>> {
        self.fetch_with_index(contig, start, end, None)
    }

    /// Query the zero-based interval `[start, end)` using a specific index.
    ///
    /// Pass `Some(path)` for a custom index or `None` for automatic discovery.
    /// Use the `.csi` extension for CSI. Other explicit paths are read as BAI.
    /// The iterator owns a separate reader and may report later decoding errors.
    pub fn fetch_with_index(
        &self,
        contig: &str,
        start: usize,
        end: usize,
        index: Option<&Path>,
    ) -> Result<impl Iterator<Item = Result<AlignedSegment>>> {
        let mut builder = bam::io::indexed_reader::Builder::default();
        if let Some(idx) = index {
            let index = if idx.extension().is_some_and(|s| s == "csi") {
                bam::Index::Csi(noodles::csi::fs::read(idx)?)
            } else {
                bam::Index::Bai(bam::bai::fs::read(idx)?)
            };
            builder = builder.set_index(index);
        }
        let mut reader = builder.build_from_path(&self.path)?;
        let h = crate::common::read_header_indexed(&mut reader)?;
        let (id, _, rs) = h
            .reference_sequences()
            .get_full(contig.as_bytes())
            .ok_or_else(|| Error::UnknownReference(contig.into()))?;
        if end < start {
            return Err(
                std::io::Error::new(std::io::ErrorKind::InvalidInput, "reversed interval").into(),
            );
        }
        let mut query = crate::common::BamQuery::new(
            reader,
            id,
            start.min(rs.length().get()),
            end.min(rs.length().get()),
        )?;
        let header = Header::from_noodles(h);
        let mut done = false;
        Ok(std::iter::from_fn(move || {
            if done {
                return None;
            }
            match query.read() {
                Ok(Some(r)) => Some(Ok(AlignedSegment::new(r, header.clone()))),
                Ok(None) => {
                    done = true;
                    None
                }
                Err(e) => {
                    done = true;
                    Some(Err(e.into()))
                }
            }
        }))
    }

    /// The parsed header. Exposes `tid2name`, `target_count`, etc.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Iterator over alignment records. A read error is returned once and ends
    /// the iteration. Propagate it with `?`. Calling `.flatten()` would silently
    /// discard the error and hide a truncated input.
    pub fn records(&mut self) -> Records<'_> {
        Records {
            reader: &mut self.reader,
            header: &self.header,
            done: false,
        }
    }
}

/// Iterator returned by [`AlignmentFile::records`].
pub struct Records<'a> {
    reader: &'a mut bam::io::Reader<noodles::bgzf::io::Reader<Box<dyn BufRead + Send>>>,
    header: &'a Header,
    done: bool,
}

impl<'a> Iterator for Records<'a> {
    type Item = Result<AlignedSegment>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = bam::Record::default();
        match self.reader.read_record(&mut record) {
            Ok(0) => {
                self.done = true;
                None
            }
            Ok(_) => Some(Ok(AlignedSegment::new(record, self.header.clone()))),
            Err(e) => {
                self.done = true;
                Some(Err(Error::Io(e)))
            }
        }
    }
}
