//! Shared helpers: BAM opening, header parsing, default flag mask.
//!
//! Pure-Rust: returns `std::io::Result<_>`. The pyo3 wrappers translate
//! to `PyIOError` / `PyValueError` at the FFI boundary.

use std::fs::File;
use std::io::{self, Read};
use std::num::NonZero;

use noodles::bam;
use noodles::bgzf;
use noodles::sam::header::{
    record::value::{map::ReferenceSequence, Map},
    Parser, ReferenceSequences,
};

/// Default SAM-flag mask: `UNMAP (0x4) | SECONDARY (0x100) | QCFAIL (0x200) | DUP (0x400)`.
pub const FLAG_FILTER_DEFAULT: u16 = 0x4 | 0x100 | 0x200 | 0x400;

pub(crate) fn position(p: usize) -> io::Result<noodles::core::Position> {
    noodles::core::Position::new(p)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "position must be positive"))
}

#[cfg(feature = "python")]
pub(crate) fn check_budget(
    start: u64,
    end: u64,
    step: u64,
    bytes: u64,
    max_memory: Option<u64>,
) -> pyo3::PyResult<()> {
    if let Some(limit) = max_memory {
        if start > 0 && end >= start && step > 0 && (end - start) / step + 1 > limit / bytes {
            return Err(pyo3::exceptions::PyMemoryError::new_err(
                "numeric buffers exceed max_memory, use analytics.batches()",
            ));
        }
    }
    Ok(())
}

/// BAM magic number (`BAM\1`).
const BAM_MAGIC: &[u8; 4] = b"BAM\x01";

pub type IndexedBamReader = bam::io::IndexedReader<bgzf::io::Reader<File>>;
pub type StreamingBamReader = bam::io::Reader<bgzf::io::Reader<File>>;

pub fn open_indexed(path: &str) -> io::Result<IndexedBamReader> {
    bam::io::indexed_reader::Builder::default()
        .build_from_path(path)
        .map_err(|e| {
            io::Error::new(
                io::ErrorKind::Other,
                format!("failed to open indexed BAM at {path}: {e}"),
            )
        })
}

pub fn open_streaming(path: &str) -> io::Result<StreamingBamReader> {
    bam::io::reader::Builder.build_from_path(path).map_err(|e| {
        io::Error::new(
            io::ErrorKind::Other,
            format!("failed to open BAM at {path}: {e}"),
        )
    })
}

pub fn read_header_indexed(reader: &mut IndexedBamReader) -> io::Result<noodles::sam::Header> {
    read_bam_header_tolerant(reader.get_mut())
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("failed to read header: {e}")))
}

pub fn read_header_streaming(reader: &mut StreamingBamReader) -> io::Result<noodles::sam::Header> {
    read_bam_header_tolerant(reader.get_mut())
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("failed to read header: {e}")))
}

fn read_i32_le<R: Read>(r: &mut R) -> io::Result<i32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(i32::from_le_bytes(buf))
}

/// Coerce an arbitrary `@HD` `VN` value into the strict `MAJOR.MINOR` form
/// that noodles requires. `1.6.0` → `1.6`, `1` → `1.0`, garbage → `1.6`.
fn coerce_version(v: &str) -> String {
    let parts: Vec<&str> = v.split('.').collect();
    if parts.len() >= 2 && parts[0].parse::<u32>().is_ok() && parts[1].parse::<u32>().is_ok() {
        format!("{}.{}", parts[0], parts[1])
    } else if parts.len() == 1 && !parts[0].is_empty() && parts[0].parse::<u32>().is_ok() {
        format!("{}.0", parts[0])
    } else {
        "1.6".to_string()
    }
}

/// Rewrite an `@HD` line so it always carries a strict `VN:MAJOR.MINOR` field
/// (htslib/pysam tolerate a missing or malformed version; noodles does not).
fn sanitize_hd_line(line: &[u8]) -> Vec<u8> {
    let s = String::from_utf8_lossy(line);
    let mut fields: Vec<String> = s.split('\t').map(|f| f.to_string()).collect();
    match fields.iter().position(|f| f.starts_with("VN:")) {
        Some(i) => {
            let coerced = coerce_version(&fields[i][3..]);
            fields[i] = format!("VN:{coerced}");
        }
        None => {
            // Insert a default version right after the `@HD` tag.
            let at = fields.len().min(1);
            fields.insert(at, "VN:1.6".to_string());
        }
    }
    fields.join("\t").into_bytes()
}

/// Iterate the SAM-text header lines: split on `\n`, strip a trailing `\r`,
/// and drop anything that is not a real header record (`@`-prefixed). This
/// also transparently skips any NUL padding htslib appends to the text block.
fn header_lines(text: &[u8]) -> impl Iterator<Item = &[u8]> {
    text.split(|&b| b == b'\n').filter_map(|line| {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.first() == Some(&b'@') {
            Some(line)
        } else {
            None
        }
    })
}

/// Tolerant BAM header reader.
///
/// Reads the raw BAM header structure (magic, SAM text, binary reference
/// dictionary) directly from `reader`, leaving the stream positioned at the
/// first alignment record — exactly like `noodles`' own `read_header`, but
/// without its strict SAM-header parsing.
///
/// htslib/pysam accept real-world headers that noodles' strict parser rejects
/// with `invalid record`: an `@HD` line with no `VN` field or a multi-part
/// version (`VN:1.6.0`), duplicate `@PG`/`@RG`/`@SQ` IDs (common in re-run
/// GATK/Picard pipelines), etc. To replace pysam on full hg38 BAMs we must be
/// equally tolerant.
///
/// Strategy: try the strict parser first (zero behaviour change for
/// well-formed files, preserving every `@SQ`/`@RG`/`@PG` tag); on failure,
/// fall back to a best-effort parse that sanitizes `@HD`, skips unparseable
/// lines, and rebuilds the reference dictionary from the authoritative binary
/// list that BAM always carries.
pub fn read_bam_header_tolerant<R: Read>(reader: &mut R) -> io::Result<noodles::sam::Header> {
    // ---- magic ----
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;
    if &magic != BAM_MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM magic number",
        ));
    }

    // ---- SAM text header ----
    let l_text = read_i32_le(reader)?;
    let mut text = vec![0u8; l_text.max(0) as usize];
    reader.read_exact(&mut text)?;

    // ---- binary reference dictionary (authoritative) ----
    let n_ref = read_i32_le(reader)?;
    let mut bin_refs = ReferenceSequences::default();
    for _ in 0..n_ref.max(0) {
        let l_name = read_i32_le(reader)?.max(0) as usize;
        let mut name = vec![0u8; l_name];
        reader.read_exact(&mut name)?;
        while name.last() == Some(&0) {
            name.pop();
        }
        let l_ref = read_i32_le(reader)?;
        let len = NonZero::new(l_ref.max(1) as usize).unwrap_or(NonZero::<usize>::MIN);
        bin_refs.insert(name.into(), Map::<ReferenceSequence>::new(len));
    }

    // ---- fast path: strict parse (no regression for valid files) ----
    let mut strict = Parser::default();
    let mut strict_ok = true;
    for line in header_lines(&text) {
        if strict.parse_partial(line).is_err() {
            strict_ok = false;
            break;
        }
    }
    if strict_ok {
        let mut header = strict.finish();
        if header.reference_sequences().is_empty() {
            *header.reference_sequences_mut() = bin_refs;
        }
        return Ok(header);
    }

    // ---- tolerant fallback ----
    let mut parser = Parser::default();
    for line in header_lines(&text) {
        if parser.parse_partial(line).is_err() && line.starts_with(b"@HD") {
            // The only structurally recoverable failure is a bad/missing @HD
            // version; everything else (dup IDs, exotic lines) is simply
            // dropped — htslib keeps such records but we only need a usable,
            // non-crashing header.
            let _ = parser.parse_partial(&sanitize_hd_line(line));
        }
    }
    let mut header = parser.finish();
    // The binary dictionary is the source of truth for contig names/lengths.
    *header.reference_sequences_mut() = bin_refs;
    Ok(header)
}

pub fn validate_chrom(header: &noodles::sam::Header, chrom: &str) -> io::Result<()> {
    if header.reference_sequences().contains_key(chrom.as_bytes()) {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("chromosome {chrom} not found in BAM header"),
        ))
    }
}

/// Translate zero-based, half-open coordinates to a nonempty one-based interval.
#[cfg(feature = "python")]
pub(crate) fn interval(
    start: usize,
    end: usize,
    length: Option<usize>,
) -> pyo3::PyResult<Option<(usize, usize)>> {
    if start > end {
        return Err(pyo3::exceptions::PyValueError::new_err("start exceeds end"));
    }
    let stop = length.map_or(end, |len| end.min(len));
    if start >= stop {
        Ok(None)
    } else {
        Ok(Some((start + 1, stop)))
    }
}

/// Own the pending BGZF chunks so a Python iterator can outlive a query call.
pub(crate) struct Chunks {
    pending: std::vec::IntoIter<noodles::csi::binning_index::index::reference_sequence::bin::Chunk>,
    end: bgzf::VirtualPosition,
}
impl Chunks {
    pub(crate) fn new(
        chunks: Vec<noodles::csi::binning_index::index::reference_sequence::bin::Chunk>,
    ) -> Self {
        Self {
            pending: chunks.into_iter(),
            end: bgzf::VirtualPosition::default(),
        }
    }
    pub(crate) fn ready(&mut self, reader: &mut bgzf::io::Reader<File>) -> io::Result<bool> {
        while reader.virtual_position() >= self.end {
            let Some(chunk) = self.pending.next() else {
                return Ok(false);
            };
            reader.seek(chunk.start())?;
            self.end = chunk.end();
        }
        Ok(true)
    }
}

/// An indexed BAM stream owns its BGZF reader, so queries are independent.
pub(crate) struct BamQuery {
    reader: StreamingBamReader,
    chunks: Chunks,
    id: usize,
    start: usize,
    end: usize,
}
impl BamQuery {
    pub(crate) fn new(
        reader: IndexedBamReader,
        id: usize,
        start: usize,
        end: usize,
    ) -> io::Result<Self> {
        if start > end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "reversed interval",
            ));
        }
        let chunks = if start == end {
            Vec::new()
        } else {
            reader
                .index()
                .query(id, (position(start + 1)?..=position(end)?).into())?
        };
        Ok(Self {
            reader: bam::io::Reader::from(reader.into_inner()),
            chunks: Chunks::new(chunks),
            id,
            start,
            end,
        })
    }
    pub(crate) fn read(&mut self) -> io::Result<Option<bam::Record>> {
        use noodles::sam::alignment::Record as _;
        let mut r = bam::Record::default();
        while self.chunks.ready(self.reader.get_mut())? {
            if self.reader.read_record(&mut r)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "incomplete BAM index chunk",
                ));
            }
            if r.reference_sequence_id().transpose()? != Some(self.id) {
                continue;
            }
            if let Some(pos) = r.alignment_start().transpose()? {
                let last = r.alignment_end().transpose()?.unwrap_or(pos);
                if pos.get() <= self.end && last.get() > self.start {
                    return Ok(Some(r));
                }
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Assemble the raw (uncompressed) BAM header structure for the given SAM
    /// text and `(name, length)` reference list.
    fn raw_bam_header(sam_text: &str, refs: &[(&str, i32)]) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(BAM_MAGIC);
        out.extend_from_slice(&(sam_text.len() as i32).to_le_bytes());
        out.extend_from_slice(sam_text.as_bytes());
        out.extend_from_slice(&(refs.len() as i32).to_le_bytes());
        for (name, len) in refs {
            let mut nm = name.as_bytes().to_vec();
            nm.push(0);
            out.extend_from_slice(&(nm.len() as i32).to_le_bytes());
            out.extend_from_slice(&nm);
            out.extend_from_slice(&len.to_le_bytes());
        }
        out
    }

    const REFS: &[(&str, i32)] = &[
        ("chr1", 248_956_422),
        ("chr2", 242_193_529),
        ("chrM", 16_569),
    ];

    fn sq_block() -> String {
        REFS.iter()
            .map(|(n, l)| format!("@SQ\tSN:{n}\tLN:{l}\n"))
            .collect()
    }

    fn assert_refs_ok(sam_text: &str) {
        let bytes = raw_bam_header(sam_text, REFS);
        let header = read_bam_header_tolerant(&mut &bytes[..]).expect("tolerant header parse");
        let names: Vec<String> = header
            .reference_sequences()
            .keys()
            .map(|k| String::from_utf8_lossy(k).into_owned())
            .collect();
        assert_eq!(names, vec!["chr1", "chr2", "chrM"]);
    }

    #[test]
    fn tolerant_hd_without_version() {
        assert_refs_ok(&format!("@HD\tSO:coordinate\n{}", sq_block()));
    }

    #[test]
    fn tolerant_multipart_version() {
        assert_refs_ok(&format!("@HD\tVN:1.6.0\tSO:coordinate\n{}", sq_block()));
    }

    #[test]
    fn tolerant_duplicate_program_id() {
        let txt = format!(
            "@HD\tVN:1.6\n{}@PG\tID:bwa\tCL:a\n@PG\tID:bwa\tCL:b\n",
            sq_block()
        );
        assert_refs_ok(&txt);
    }

    #[test]
    fn well_formed_header_preserves_metadata() -> io::Result<()> {
        let txt = format!(
            "@HD\tVN:1.6\tSO:coordinate\n{}@RG\tID:s1\tSM:NA12878\n@PG\tID:bwa\tPN:bwa\n",
            sq_block()
        );
        let bytes = raw_bam_header(&txt, REFS);
        let header = read_bam_header_tolerant(&mut &bytes[..])?;
        // The strict fast path must run for valid headers, keeping @RG/@PG.
        assert_eq!(header.read_groups().len(), 1);
        assert_eq!(header.programs().as_ref().len(), 1);
        assert!(header.header().is_some());
        Ok(())
    }

    #[test]
    fn coerce_version_cases() {
        assert_eq!(coerce_version("1.6"), "1.6");
        assert_eq!(coerce_version("1.6.0"), "1.6");
        assert_eq!(coerce_version("1"), "1.0");
        assert_eq!(coerce_version("garbage"), "1.6");
        assert_eq!(coerce_version(""), "1.6");
    }
}

/// Streaming FASTQ reader supporting wrapped sequences and qualities.
/// Each record is returned only after checking the number of quality scores.
pub struct FastqReader<R> {
    inner: R,
    line: Vec<u8>,
}

impl<R: io::BufRead> FastqReader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            line: Vec::new(),
        }
    }

    fn next_line(&mut self) -> io::Result<bool> {
        self.line.clear();
        let n = self.inner.read_until(b'\n', &mut self.line)?;
        if self.line.last() == Some(&b'\n') {
            self.line.pop();
            if self.line.last() == Some(&b'\r') {
                self.line.pop();
            }
        }
        Ok(n != 0)
    }

    /// Returns false only at a clean record boundary.
    pub fn read_record(&mut self, rec: &mut noodles::fastq::Record) -> io::Result<bool> {
        use io::ErrorKind::{InvalidData, UnexpectedEof};
        if !self.next_line()? {
            return Ok(false);
        }
        let header = self
            .line
            .strip_prefix(b"@")
            .ok_or_else(|| io::Error::new(InvalidData, "expected FASTQ header"))?;
        let mut parts = header.splitn(2, |b| matches!(b, b' ' | b'\t'));
        let name = parts.next().unwrap_or_default();
        if name.is_empty() {
            return Err(io::Error::new(InvalidData, "empty FASTQ name"));
        }
        rec.name_mut().clear();
        rec.name_mut().extend_from_slice(name);
        rec.description_mut().clear();
        rec.description_mut()
            .extend_from_slice(parts.next().unwrap_or_default());
        rec.sequence_mut().clear();
        rec.quality_scores_mut().clear();

        let mut have_sequence_line = false;
        loop {
            if !self.next_line()? {
                return Err(io::Error::new(UnexpectedEof, "missing FASTQ separator"));
            }
            if self.line.starts_with(b"+") && have_sequence_line {
                break;
            }
            if self.line.starts_with(b"@") || self.line.starts_with(b"+") {
                return Err(io::Error::new(
                    InvalidData,
                    "invalid FASTQ sequence or separator",
                ));
            }
            rec.sequence_mut().extend_from_slice(&self.line);
            have_sequence_line = true;
        }

        // A quality line may start with '@' or '+'. Length determines the boundary.
        loop {
            if !self.next_line()? {
                return Err(io::Error::new(UnexpectedEof, "incomplete FASTQ qualities"));
            }
            if self.line.iter().any(|b| !(33..=126).contains(b)) {
                return Err(io::Error::new(InvalidData, "invalid FASTQ quality score"));
            }
            rec.quality_scores_mut().extend_from_slice(&self.line);
            match rec.quality_scores().len().cmp(&rec.sequence().len()) {
                std::cmp::Ordering::Less => continue,
                std::cmp::Ordering::Equal => return Ok(true),
                std::cmp::Ordering::Greater => {
                    return Err(io::Error::new(InvalidData, "excess FASTQ qualities"))
                }
            }
        }
    }
}
