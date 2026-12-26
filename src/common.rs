//! Shared helpers: BAM opening, header parsing, default flag mask.
//!
//! Pure-Rust: returns `std::io::Result<_>`. The pyo3 wrappers translate
//! to `PyIOError` / `PyValueError` at the FFI boundary.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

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

/// `chr`, `chr:start`, `chr:start-` or `chr:start-end`, 1-based inclusive, with
/// optional thousands separators. Contig names may hold colons (HLA alleles),
/// so a string that is entirely a known name is never split.
#[doc(hidden)]
pub fn parse_region(
    text: &str,
    known: impl Fn(&[u8]) -> bool,
) -> io::Result<noodles::core::Region> {
    use noodles::core::Region;
    let invalid = |why: &str| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid region {text:?}: {why}"),
        )
    };
    if known(text.as_bytes()) {
        return Ok(Region::new(text, ..));
    }
    let (name, range) = text
        .rsplit_once(':')
        .ok_or_else(|| invalid("unknown reference"))?;
    if !known(name.as_bytes()) {
        return Err(invalid("unknown reference"));
    }
    let range = range.replace(',', "");
    let (start, end) = range.split_once('-').unwrap_or((&range, ""));
    let bound = |s: &str, default: usize| {
        if s.is_empty() {
            return Ok(default);
        }
        s.parse()
            .map_err(|_| invalid("expected chrom:start-end, 1-based"))
    };
    let (start, end) = (bound(start, 1)?, bound(end, usize::MAX)?);
    if start == 0 || end < start {
        return Err(invalid("expected 1 <= start <= end"));
    }
    Ok(Region::new(name, position(start)?..=position(end)?))
}

/// Region ending at the end of its contig at the latest: an index query refuses
/// a bound that the index cannot represent.
pub(crate) fn within_contig(
    region: noodles::core::Region,
    header: &noodles::sam::Header,
) -> noodles::core::Region {
    use noodles::core::Position;
    let interval = region.interval();
    let length = header.reference_sequences().get(region.name());
    let Some(last) = length.and_then(|r| Position::new(r.length().get())) else {
        return region;
    };
    let start = interval.start().unwrap_or(Position::MIN);
    let end = interval.end().map_or(last, |end| end.min(last.max(start)));
    noodles::core::Region::new(region.name().to_vec(), start..=end)
}

/// Raw MAPQ byte. noodles reports 255 (unavailable) as `None`, but samtools and
/// htslib compare the stored value, and STAR writes 255 for unique alignments.
pub(crate) fn mapq(q: Option<noodles::sam::alignment::record::MappingQuality>) -> u8 {
    q.map_or(u8::MAX, |q| q.get())
}

/// Base-quality threshold. Missing qualities are stored as 0xff and pass in
/// samtools, while pysam `count_coverage` drops them once a threshold is set.
#[derive(Clone, Copy)]
pub(crate) struct BaseFilter {
    pub min: u8,
    pub keep_missing: bool,
}

impl BaseFilter {
    pub(crate) fn samtools(min: u8) -> Self {
        Self {
            min,
            keep_missing: true,
        }
    }

    /// A read without bases (`*`) has no quality to keep either.
    pub(crate) fn for_bases(self, bases: usize) -> Self {
        Self {
            keep_missing: self.keep_missing && bases != 0,
            ..self
        }
    }

    pub(crate) fn pass(self, quality: Option<&u8>) -> bool {
        quality.map_or(self.keep_missing || self.min == 0, |&q| q >= self.min)
    }
}

/// Temporary file next to its destination. `tempfile` creates private files
/// (0600), which must not leak into published outputs. The umask still applies.
#[doc(hidden)]
pub fn staged(target: &Path) -> io::Result<tempfile::NamedTempFile> {
    let dir = target
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    #[cfg_attr(not(unix), allow(unused_mut))]
    let mut builder = tempfile::Builder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(std::fs::Permissions::from_mode(0o666));
    }
    builder.tempfile_in(dir)
}

/// Write a complete file, then expose it under its final name. A link keeps
/// pointing to the file it names. Devices and pipes are written in place, since
/// a rename would replace them.
#[doc(hidden)]
pub fn publish<T>(target: &Path, write: impl FnOnce(&mut File) -> io::Result<T>) -> io::Result<T> {
    use io::ErrorKind::{NotFound, PermissionDenied};
    // `/dev/stdout` can lead to a file that the shell keeps writing to, while
    // `/dev/shm` is a folder like another
    let device = cfg!(unix) && target.starts_with("/dev") && !target.starts_with("/dev/shm");
    let current = match std::fs::metadata(target) {
        Ok(m) if m.is_file() && !device => Some(m),
        Err(e) if e.kind() == NotFound && !target.is_symlink() => None,
        // Includes the Windows device names, which have no metadata
        _ => return write(&mut File::create(target)?),
    };
    let mut real = target.to_owned();
    if current.is_some() {
        // A rename would also replace a write-protected file
        File::options().write(true).open(target)?;
        if target.is_symlink() {
            real = std::fs::canonicalize(target)?;
        }
    }
    let mut tmp = match staged(&real) {
        // An existing file can be writable in a read-only directory.
        Err(e) if current.is_some() && e.kind() == PermissionDenied => {
            return write(&mut File::create(real)?);
        }
        result => result?,
    };
    let value = write(tmp.as_file_mut())?;
    if let Some(m) = &current {
        #[cfg(unix)]
        tmp.as_file().set_permissions(m.permissions())?;
        #[cfg(not(unix))]
        let _ = m;
        // The previous content is lost once the name moves
        tmp.as_file().sync_all()?;
    }
    match tmp.persist(&real) {
        // Windows cannot rename over a file that another handle keeps open.
        Err(e) if current.is_some() && e.error.kind() == PermissionDenied => {
            let mut complete = e.file.reopen()?;
            complete.rewind()?;
            io::copy(&mut complete, &mut File::create(real)?)?;
        }
        result => {
            result?;
        }
    }
    Ok(value)
}

/// Whether two existing paths lead to the same file.
///
/// Reads no content on Unix: an output may be write-only, and macOS refuses to
/// open a redirected `/dev/stdout` for reading.
pub fn is_same_file(a: &Path, b: &Path) -> io::Result<bool> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let (a, b) = (std::fs::metadata(a)?, std::fs::metadata(b)?);
        Ok((a.dev(), a.ino()) == (b.dev(), b.ino()))
    }
    #[cfg(not(unix))]
    same_file::is_same_file(a, b)
}

/// Refuse to write over an input, including through a link or another spelling.
pub(crate) fn check_alias(input: &str, target: &Path) -> io::Result<()> {
    let regular = |path: &Path| std::fs::metadata(path).is_ok_and(|m| m.is_file());
    if regular(target) && regular(Path::new(input)) && is_same_file(Path::new(input), target)? {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "output aliases an input file",
        ));
    }
    Ok(())
}

/// Terminal empty block of every complete BGZF file.
pub(crate) const BGZF_EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

pub(crate) fn has_bgzf_eof(file: &mut File) -> io::Result<bool> {
    let mut end = [0; BGZF_EOF.len()];
    if file.metadata()?.len() < end.len() as u64 {
        return Ok(false);
    }
    file.seek(SeekFrom::End(-(end.len() as i64)))?;
    file.read_exact(&mut end)?;
    Ok(end == BGZF_EOF)
}

/// A BAM cut on a block boundary reads like a complete one. Warn like samtools,
/// once per file, since parallel queries open the same path many times.
pub(crate) fn warn_if_truncated(path: &Path) {
    static SEEN: Mutex<Vec<(PathBuf, u64)>> = Mutex::new(Vec::new());
    // Opening a named pipe here would take the data away from the reader
    if !std::fs::metadata(path).is_ok_and(|m| m.is_file()) {
        return;
    }
    let Ok(mut file) = File::open(path) else {
        return;
    };
    let Ok(len) = file.metadata().map(|m| m.len()) else {
        return;
    };
    if !matches!(has_bgzf_eof(&mut file), Ok(false)) {
        return;
    }
    let Ok(mut seen) = SEEN.lock() else {
        return;
    };
    if !seen.iter().any(|(p, n)| p == path && *n == len) {
        seen.push((path.to_owned(), len));
        let _ = writeln!(
            io::stderr(),
            "rubam: BGZF EOF marker is absent, the input is probably truncated"
        );
    }
}

pub fn open_indexed(path: &str) -> io::Result<IndexedBamReader> {
    warn_if_truncated(Path::new(path));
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
    warn_if_truncated(Path::new(path));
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

    Ok(bind_references(parse_header_text(&text), bin_refs))
}

/// SAM header lines, strictly, or with the repairs described above.
pub(crate) fn parse_header_text(text: &[u8]) -> noodles::sam::Header {
    let mut strict = Parser::default();
    if header_lines(text).all(|line| strict.parse_partial(line).is_ok()) {
        return strict.finish();
    }

    let ids = header_lines(text).flat_map(|line| line.split(|&b| b == b'\t'));
    let mut ids: HashSet<Vec<u8>> = ids
        .filter(|field| field.starts_with(b"ID:"))
        .map(<[u8]>::to_vec)
        .collect();
    let mut parser = Parser::default();
    let mut dropped = 0;
    for line in header_lines(text) {
        if parser.parse_partial(line).is_ok() {
            continue;
        }
        // Keep what the line does say: a coerced @HD version, or the
        // well-formed fields of a record broken by literal tabs.
        let line = if line.starts_with(b"@HD") {
            sanitize_hd_line(line)
        } else {
            sanitize_fields(line)
        };
        if parser.parse_partial(&line).is_ok() {
            continue;
        }
        // IDs are unique here. A repeated program takes a new one, as in
        // `samtools merge`, since dropping it would lose a processing step.
        let renamed = line
            .starts_with(b"@PG\t")
            .then(|| free_id(&line, &mut ids))
            .flatten()
            .is_some_and(|line| parser.parse_partial(&line).is_ok());
        dropped += usize::from(!renamed);
    }
    if dropped != 0 {
        let _ = writeln!(
            io::stderr(),
            "rubam: ignored {dropped} header line(s), repeated or malformed"
        );
    }
    parser.finish()
}

/// Record IDs index the binary dictionary, whatever the order of the `@SQ`
/// lines. Text metadata is kept for the contigs both lists agree on.
fn bind_references(
    mut header: noodles::sam::Header,
    mut binary: ReferenceSequences,
) -> noodles::sam::Header {
    let text = header.reference_sequences_mut();
    let same = text.len() == binary.len()
        && text
            .iter()
            .zip(&binary)
            .all(|((a, x), (b, y))| a == b && x.length() == y.length());
    if !same {
        for (name, entry) in &mut binary {
            if let Some(known) = text.get(name).filter(|r| r.length() == entry.length()) {
                *entry = known.clone();
            }
        }
        *text = binary;
    }
    header
}

/// The same line with the first numbered `ID` that the header does not use.
fn free_id(line: &[u8], ids: &mut HashSet<Vec<u8>>) -> Option<Vec<u8>> {
    let mut fields: Vec<_> = line.split(|&b| b == b'\t').collect();
    let i = fields.iter().position(|field| field.starts_with(b"ID:"))?;
    let id = (1..)
        .map(|n| [fields[i], format!("-{n}").as_bytes()].concat())
        .find(|id| !ids.contains(id))?;
    ids.insert(id.clone());
    fields[i] = &id;
    Some(fields.join(&b'\t'))
}

/// SAM text of a header. noodles refuses the UTF-8 values that samtools keeps,
/// so the lines are written here.
pub(crate) fn header_text(header: &noodles::sam::Header) -> io::Result<Vec<u8>> {
    // A separator would forge a field or a line, a NUL would end the text
    fn field(out: &mut Vec<u8>, tag: &[u8], value: &[u8]) -> io::Result<()> {
        if value.is_empty() || value.iter().any(|b| b"\t\n\r\0".contains(b)) {
            let tag = String::from_utf8_lossy(tag);
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid header value for {tag}"),
            ));
        }
        out.push(b'\t');
        out.extend_from_slice(tag);
        out.push(b':');
        out.extend_from_slice(value);
        Ok(())
    }
    let mut out = Vec::new();
    if let Some(hd) = header.header() {
        let version = hd.version();
        out.extend_from_slice(b"@HD");
        let version = format!("{}.{}", version.major(), version.minor());
        field(&mut out, b"VN", version.as_bytes())?;
        for (tag, value) in hd.other_fields() {
            field(&mut out, tag.as_ref(), value)?;
        }
        out.push(b'\n');
    }
    for (name, sq) in header.reference_sequences() {
        out.extend_from_slice(b"@SQ");
        field(&mut out, b"SN", name)?;
        field(&mut out, b"LN", sq.length().to_string().as_bytes())?;
        for (tag, value) in sq.other_fields() {
            field(&mut out, tag.as_ref(), value)?;
        }
        out.push(b'\n');
    }
    for (id, rg) in header.read_groups() {
        out.extend_from_slice(b"@RG");
        field(&mut out, b"ID", id)?;
        for (tag, value) in rg.other_fields() {
            field(&mut out, tag.as_ref(), value)?;
        }
        out.push(b'\n');
    }
    for (id, pg) in header.programs().as_ref() {
        out.extend_from_slice(b"@PG");
        field(&mut out, b"ID", id)?;
        for (tag, value) in pg.other_fields() {
            field(&mut out, tag.as_ref(), value)?;
        }
        out.push(b'\n');
    }
    for comment in header.comments() {
        out.extend_from_slice(b"@CO\t");
        out.extend_from_slice(comment);
        out.push(b'\n');
    }
    Ok(out)
}

/// BAM header: magic, SAM text, then the binary reference dictionary.
#[doc(hidden)]
pub fn write_bam_header<W: Write>(out: &mut W, header: &noodles::sam::Header) -> io::Result<()> {
    let size = |n: usize| {
        i32::try_from(n)
            .map(i32::to_le_bytes)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))
    };
    let text = header_text(header)?;
    let references = header.reference_sequences();
    out.write_all(BAM_MAGIC)?;
    out.write_all(&size(text.len())?)?;
    out.write_all(&text)?;
    out.write_all(&size(references.len())?)?;
    for (name, sq) in references {
        out.write_all(&size(name.len() + 1)?)?;
        out.write_all(name)?;
        out.write_all(&[0])?;
        out.write_all(&size(sq.length().get())?)?;
    }
    Ok(())
}

/// First occurrence of every well-formed `XX:value` field.
fn sanitize_fields(line: &[u8]) -> Vec<u8> {
    let mut fields = line.split(|&b| b == b'\t');
    let mut out = fields.next().unwrap_or_default().to_vec();
    let mut seen: Vec<&[u8]> = Vec::new();
    for field in fields {
        let valid = field.len() > 3
            && field[2] == b':'
            && field[0].is_ascii_alphabetic()
            && field[1].is_ascii_alphanumeric();
        if valid && !seen.contains(&&field[..2]) {
            seen.push(&field[..2]);
            out.push(b'\t');
            out.extend_from_slice(field);
        }
    }
    out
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
    #[cfg(feature = "python")]
    pub(crate) fn end(&self) -> bgzf::VirtualPosition {
        self.end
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
    fn binary_dictionary_order_wins_over_text() -> io::Result<()> {
        let txt = "@SQ\tSN:chr2\tLN:242193529\tM5:0123456789abcdef0123456789abcdef\n\
                   @SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chrM\tLN:16569\n";
        let bytes = raw_bam_header(txt, REFS);
        let header = read_bam_header_tolerant(&mut &bytes[..])?;
        let names: Vec<_> = header.reference_sequences().keys().collect();
        assert_eq!(names, ["chr1", "chr2", "chrM"]);
        // Metadata follows its contig rather than its line number.
        assert!(!header.reference_sequences()[&b"chr2"[..]]
            .other_fields()
            .is_empty());
        assert!(header.reference_sequences()[&b"chr1"[..]]
            .other_fields()
            .is_empty());
        Ok(())
    }

    #[test]
    fn literal_tabs_in_command_line_keep_the_program() -> io::Result<()> {
        let txt = format!(
            "@HD\tVN:1.6\n{}@PG\tID:bwa\tPN:bwa\tCL:bwa mem -R @RG\tID:x\tSM:y ref.fa\n",
            sq_block()
        );
        let bytes = raw_bam_header(&txt, REFS);
        let header = read_bam_header_tolerant(&mut &bytes[..])?;
        assert!(header.programs().as_ref().contains_key(&b"bwa"[..]));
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
