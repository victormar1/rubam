//! BAM header and records, kept in the layout of the file.

use super::{
    file::{HtsReader, HtsWriter},
    index::{reg2bin, Span},
};
use std::{
    collections::HashMap,
    ffi::CStr,
    io::{self, Read, Write},
    ops::Range,
    sync::OnceLock,
};

pub const FUNMAP: u16 = 4;

const FIXED: usize = 32;
const MAX_CIGAR: usize = 0xffff;
/// Room left after a record that was read, for a few more tags.
const SPARE: usize = 64;
/// Longest reference span of the `N` operation that stands for a long CIGAR.
const MAX_SPAN: i64 = 1 << 28;

fn invalid(reason: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason.into())
}

/// A failed read, with the code `sam_read1` returns for it.
#[derive(Debug)]
struct ReadError {
    code: i32,
    reason: String,
}

impl std::fmt::Display for ReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.reason)
    }
}

impl std::error::Error for ReadError {}

pub fn read_error(code: i32, reason: impl ToString) -> io::Error {
    let reason = reason.to_string();
    io::Error::new(io::ErrorKind::InvalidData, ReadError { code, reason })
}

/// Code of `sam_read1` for an error: -2, a truncated file, unless it has one.
pub fn error_code(error: &io::Error) -> i32 {
    error
        .get_ref()
        .and_then(|e| e.downcast_ref::<ReadError>())
        .map_or(-2, |e| e.code)
}

/// Header text with the reference table of the BAM header.
#[derive(Clone, Debug, Default)]
pub struct Header {
    pub text: Vec<u8>,
    pub names: Vec<Vec<u8>>,
    pub lengths: Vec<i64>,
    /// Made without a text, not even an empty one. SAM files then get no line.
    pub bare: bool,
    /// Filled by the first search of a name. None if the text is malformed.
    tids: OnceLock<Option<HashMap<Vec<u8>, i32>>>,
}

impl Header {
    pub fn new(text: Vec<u8>, names: Vec<Vec<u8>>, lengths: Vec<i64>) -> Self {
        Self {
            text,
            names,
            lengths,
            bare: false,
            tids: OnceLock::new(),
        }
    }

    /// Number of a reference, also found by the alternative names (`AN`) of the
    /// text. Fails if the text cannot be parsed, as `sam_hdr_name2tid`.
    pub fn tid(&self, name: &[u8]) -> io::Result<Option<i32>> {
        self.tids
            .get_or_init(|| self.index_names())
            .as_ref()
            .map(|tids| tids.get(name).copied())
            .ok_or_else(|| invalid("failed to parse header"))
    }

    /// Header of a text file: the references are those of the `@SQ` lines.
    pub fn from_text(text: Vec<u8>) -> io::Result<Self> {
        let malformed = || invalid("failed to parse header");
        let mut header = Self::default();
        for (name, length, _) in sequences(&text).ok_or_else(malformed)? {
            header.names.push(name.to_vec());
            header.lengths.push(length);
        }
        header.text = text;
        match header.tid(b"") {
            Ok(_) => Ok(header),
            Err(_) => Err(malformed()),
        }
    }

    fn index_names(&self) -> Option<HashMap<Vec<u8>, i32>> {
        let mut tids = HashMap::with_capacity(self.names.len());
        for (tid, name) in (0..).zip(&self.names) {
            if tids.insert(name.clone(), tid).is_some() {
                return None;
            }
        }
        let mut described = vec![false; self.names.len()];
        for (name, _, others) in sequences(&self.text)? {
            // A sequence that is only in the text has no number.
            let Some(&tid) = tids.get(name) else {
                continue;
            };
            if self.names[tid as usize] != name {
                continue;
            }
            if std::mem::replace(&mut described[tid as usize], true) {
                return None;
            }
            for other in others.split(|&c| c == b',').filter(|n| !n.is_empty()) {
                tids.entry(other.to_vec()).or_insert(tid);
            }
        }
        Some(tids)
    }

    /// Reads a BAM header, magic number included.
    pub fn read(reader: &mut HtsReader) -> io::Result<Self> {
        let truncated = |e: io::Error| match e.kind() {
            io::ErrorKind::UnexpectedEof => invalid("Truncated BAM header"),
            _ => e,
        };
        let mut number = || -> io::Result<i32> {
            let mut b = [0; 4];
            reader.read_exact(&mut b).map_err(truncated)?;
            Ok(i32::from_le_bytes(b))
        };
        if number()? != i32::from_le_bytes(*b"BAM\x01") {
            return Err(invalid("Invalid BAM binary header"));
        }
        let size = number()? as u32;
        let mut header = Self {
            text: take(reader, size as usize)?,
            ..Self::default()
        };
        let mut b = [0; 4];
        reader.read_exact(&mut b).map_err(truncated)?;
        let count = i32::from_le_bytes(b);
        if count < 0 {
            return Err(invalid("Invalid BAM binary header"));
        }
        for _ in 0..count {
            reader.read_exact(&mut b).map_err(truncated)?;
            let size = usize::try_from(i32::from_le_bytes(b)).unwrap_or(0);
            if size == 0 {
                return Err(invalid("Invalid BAM binary header"));
            }
            let mut name = take(reader, size)?;
            name.truncate(name.iter().position(|&c| c == 0).unwrap_or(size));
            reader.read_exact(&mut b).map_err(truncated)?;
            header.names.push(name);
            header.lengths.push(i64::from(u32::from_le_bytes(b)));
        }
        Ok(header)
    }

    pub fn write(&self, out: &mut HtsWriter) -> io::Result<()> {
        let size = |n: usize| {
            u32::try_from(n)
                .map(u32::to_le_bytes)
                .map_err(|_| invalid("Header too long for BAM format"))
        };
        out.write_all(b"BAM\x01")?;
        out.write_all(&size(self.text.len())?)?;
        out.write_all(&self.text)?;
        out.write_all(&size(self.names.len())?)?;
        for (name, &length) in self.names.iter().zip(&self.lengths) {
            out.write_all(&size(name.len() + 1)?)?;
            out.write_all(name)?;
            out.write_all(&[0])?;
            // A length over 32 bits is only in the text, as htslib does.
            let length = u32::try_from(length).unwrap_or(u32::MAX);
            out.write_all(&length.to_le_bytes())?;
        }
        out.flush()
    }
}

/// Name, length and alternative names of a `@SQ` line.
type Sequence<'a> = (&'a [u8], i64, &'a [u8]);

/// The `@SQ` lines. None if a line of the text is malformed, with the checks of
/// `sam_hdr_parse`.
fn sequences(text: &[u8]) -> Option<Vec<Sequence<'_>>> {
    let mut out = Vec::new();
    let mut rest = text;
    if (1..3).contains(&rest.len()) && rest[0] != 0 {
        return None;
    }
    while rest.len() > 3 && rest[0] != 0 {
        let size = rest.iter().position(|c| matches!(c, b'\n' | 0));
        let line = &rest[..size.unwrap_or(rest.len())];
        rest = &rest[(line.len() + 1).min(rest.len())..];
        let &[b'@', a, b, b'\t', ref fields @ ..] = line else {
            return None;
        };
        if !a.is_ascii_alphabetic() || !b.is_ascii_alphabetic() {
            return None;
        }
        if [a, b] == *b"CO" {
            continue;
        }
        let fields = fields.split(|&c| c == b'\t');
        if fields.clone().any(|f| f.get(2) != Some(&b':')) {
            return None;
        }
        let values = |key: [u8; 2]| {
            let fields = fields.clone();
            fields.filter_map(move |f| f.strip_prefix(&key)?.strip_prefix(b":"))
        };
        match &[a, b] {
            b"RG" | b"PG" => {
                values(*b"ID").next()?;
            }
            b"SQ" => {
                let name = values(*b"SN").next_back()?;
                let mut lengths = values(*b"LN").map(leading_integer);
                let length = lengths.next().filter(|&n| n > 0)?;
                if lengths.any(|n| n != length) {
                    return None;
                }
                out.push((name, length, values(*b"AN").next_back().unwrap_or_default()));
            }
            _ => {}
        }
    }
    Some(out)
}

/// `strtoll`: the integer a text starts with, 0 if none.
fn leading_integer(text: &[u8]) -> i64 {
    let text = text.trim_ascii_start();
    let digits = usize::from(matches!(text.first(), Some(b'+' | b'-')));
    let size = text[digits..]
        .iter()
        .take_while(|c| c.is_ascii_digit())
        .count();
    let number = std::str::from_utf8(&text[..digits + size]).unwrap_or_default();
    number.parse().unwrap_or(0)
}

fn take(reader: &mut HtsReader, n: usize) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    reader.take(n as u64).read_to_end(&mut out)?;
    if out.len() == n {
        Ok(out)
    } else {
        Err(invalid("Truncated BAM header"))
    }
}

/// An alignment. `data` holds, as in the file: the name and its final zero, the
/// CIGAR, the packed sequence, the qualities and the tags.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Record {
    pub tid: i32,
    pub pos: i64,
    pub bin: u16,
    pub mapq: u8,
    pub flag: u16,
    /// Size of the name, final zero included.
    pub l_qname: u8,
    pub n_cigar: u32,
    pub l_seq: i32,
    pub mtid: i32,
    pub mpos: i64,
    pub isize: i64,
    pub data: Vec<u8>,
}

impl Default for Record {
    fn default() -> Self {
        Self {
            tid: -1,
            pos: -1,
            bin: 0,
            mapq: 0,
            flag: 0,
            l_qname: 0,
            n_cigar: 0,
            l_seq: 0,
            mtid: -1,
            mpos: -1,
            isize: 0,
            data: Vec::new(),
        }
    }
}

/// Whether an operation consumes the query, then the reference.
pub fn consumes(op: u32) -> (bool, bool) {
    // BAM_CIGAR_TYPE: two bits per operation of MIDNSHP=XB.
    let kind = (0x3C1A7u32 >> ((op & 0xf) << 1)) & 3;
    (kind & 1 != 0, kind & 2 != 0)
}

impl Record {
    fn cigar_start(&self) -> usize {
        usize::from(self.l_qname)
    }

    fn seq_start(&self) -> usize {
        self.cigar_start() + 4 * self.n_cigar as usize
    }

    fn qual_start(&self) -> usize {
        self.seq_start() + (self.l_seq as usize).div_ceil(2)
    }

    fn aux_start(&self) -> usize {
        self.qual_start() + self.l_seq as usize
    }

    pub fn qname(&self) -> &[u8] {
        &self.data[..usize::from(self.l_qname).saturating_sub(1)]
    }

    pub fn cigar_bytes(&self) -> &[u8] {
        &self.data[self.cigar_start()..self.seq_start()]
    }

    /// Operations as BAM stores them: `length << 4 | operation`.
    pub fn cigar(&self) -> impl ExactSizeIterator<Item = u32> + DoubleEndedIterator + Clone + '_ {
        self.cigar_bytes()
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]))
    }

    /// Two bases per byte.
    pub fn packed_seq(&self) -> &[u8] {
        &self.data[self.seq_start()..self.qual_start()]
    }

    /// The sequence and what follows it, for a CIGAR longer than the sequence.
    pub fn seq_onwards(&self) -> &[u8] {
        &self.data[self.seq_start()..]
    }

    /// 4-bit code of the base at `i`.
    pub fn base(&self, i: usize) -> u8 {
        let pair = self.data[self.seq_start() + i / 2];
        if i.is_multiple_of(2) {
            pair >> 4
        } else {
            pair & 0xf
        }
    }

    pub fn qual(&self) -> &[u8] {
        &self.data[self.qual_start()..self.aux_start()]
    }

    pub fn qual_mut(&mut self) -> &mut [u8] {
        let range = self.qual_start()..self.aux_start();
        &mut self.data[range]
    }

    pub fn aux(&self) -> &[u8] {
        &self.data[self.aux_start()..]
    }

    /// Makes one part of `data` that long, and returns it to be filled.
    fn resize_part(&mut self, part: Range<usize>, size: usize) -> &mut [u8] {
        let length = self.data.len();
        let end = part.start + size;
        if end > part.end {
            self.data.resize(length + end - part.end, 0);
        }
        self.data.copy_within(part.end..length, end);
        self.data.truncate(end + length - part.end);
        &mut self.data[part.start..end]
    }

    pub fn set_qname(&mut self, name: &[u8]) -> io::Result<()> {
        let size = u8::try_from(name.len() + 1).map_err(|_| invalid("query name too long"))?;
        let part = self.resize_part(0..self.cigar_start(), name.len() + 1);
        part[..name.len()].copy_from_slice(name);
        part[name.len()] = 0;
        self.l_qname = size;
        Ok(())
    }

    pub fn set_cigar(&mut self, cigar: &[u32]) -> io::Result<()> {
        let n = u32::try_from(cigar.len()).map_err(|_| invalid("CIGAR too long"))?;
        let part = self.resize_part(self.cigar_start()..self.seq_start(), 4 * cigar.len());
        for (bytes, op) in part.chunks_exact_mut(4).zip(cigar) {
            bytes.copy_from_slice(&op.to_le_bytes());
        }
        self.n_cigar = n;
        Ok(())
    }

    /// Replaces the sequence. The qualities become missing.
    pub fn set_packed_seq(&mut self, packed: &[u8], length: usize) -> io::Result<()> {
        let n = i32::try_from(length).map_err(|_| invalid("sequence too long"))?;
        if packed.len() != length.div_ceil(2) {
            return Err(invalid("packed sequence of the wrong size"));
        }
        let part = self.seq_start()..self.aux_start();
        let part = self.resize_part(part, packed.len() + length);
        let (bases, qualities) = part.split_at_mut(packed.len());
        bases.copy_from_slice(packed);
        qualities.fill(0xff);
        self.l_seq = n;
        Ok(())
    }

    pub fn set_aux(&mut self, aux: &[u8]) {
        let start = self.aux_start();
        self.data.truncate(start);
        self.data.extend_from_slice(aux);
    }

    /// Bases of the query and of the reference the CIGAR covers.
    pub fn cigar_lengths(&self) -> (i64, i64) {
        self.cigar().fold((0, 0), |(query, reference), op| {
            let (in_query, in_reference) = consumes(op);
            let n = i64::from(op >> 4);
            (
                query + if in_query { n } else { 0 },
                reference + if in_reference { n } else { 0 },
            )
        })
    }

    /// `bam_endpos`: one base after the last one covered.
    pub fn end(&self) -> i64 {
        let length = if self.flag & FUNMAP != 0 {
            0
        } else {
            self.cigar_lengths().1
        };
        self.pos + length.max(1)
    }

    pub fn span(&self) -> Span {
        Span {
            tid: self.tid,
            start: self.pos,
            end: self.end(),
        }
    }

    pub fn update_bin(&mut self) {
        self.bin = reg2bin(self.pos, self.end(), 14, 5) as u16;
    }

    /// Reads the next record in place. False at the end of the file. Errors have
    /// the codes of `bam_read1`.
    pub fn read(&mut self, reader: &mut HtsReader) -> io::Result<bool> {
        let mut head = [0; 4 + FIXED];
        match reader.read_full(&mut head[..4])? {
            0 => return Ok(false),
            4 => {}
            _ => return Err(read_error(-2, "truncated file")),
        }
        let size = i32::from_le_bytes([head[0], head[1], head[2], head[3]]);
        let size = usize::try_from(size)
            .ok()
            .filter(|&n| n >= FIXED)
            .ok_or_else(|| read_error(-4, "invalid BAM record size"))?;
        let fixed = reader.read_full(&mut head[4..]);
        if fixed.map_err(|e| read_error(-3, e))? != FIXED {
            return Err(read_error(-3, "truncated BAM record"));
        }
        let size = size - FIXED;
        // Grow with the bytes that exist, not with what the size claims.
        self.data.clear();
        let done = if size <= 1 << 20 {
            self.data.reserve(size + SPARE);
            self.data.resize(size, 0);
            reader.read_full(&mut self.data)
        } else {
            reader.take(size as u64).read_to_end(&mut self.data)
        };
        if done.map_err(|e| read_error(-4, e))? != size {
            return Err(read_error(-4, "truncated BAM record"));
        }
        self.decode_fixed(&head[4..])
            .and_then(|()| self.check())
            .map_err(|e| read_error(-4, e))?;
        Ok(true)
    }

    fn decode_fixed(&mut self, b: &[u8]) -> io::Result<()> {
        let i32_at = |i: usize| i32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]);
        let u16_at = |i: usize| u16::from_le_bytes([b[i], b[i + 1]]);
        self.tid = i32_at(0);
        self.pos = i64::from(i32_at(4));
        self.l_qname = b[8];
        self.mapq = b[9];
        self.bin = u16_at(10);
        self.n_cigar = u32::from(u16_at(12));
        self.flag = u16_at(14);
        self.l_seq = i32_at(16);
        self.mtid = i32_at(20);
        self.mpos = i64::from(i32_at(24));
        self.isize = i64::from(i32_at(28));
        if self.l_seq < 0 || self.l_qname < 1 || self.aux_start() > self.data.len() {
            return Err(invalid("invalid BAM record"));
        }
        Ok(())
    }

    /// The checks and repairs of `bam_read1`.
    fn check(&mut self) -> io::Result<()> {
        let end = usize::from(self.l_qname);
        if self.data[end - 1] != 0 {
            self.l_qname = self
                .l_qname
                .checked_add(1)
                .ok_or_else(|| invalid("invalid BAM record name"))?;
            self.data.insert(end, 0);
        }
        self.restore_long_cigar()?;
        if self.n_cigar > 0 {
            let (query, _) = self.cigar_lengths();
            self.update_bin();
            if self.l_seq > 0 && self.flag & FUNMAP == 0 && query != i64::from(self.l_seq) {
                return Err(invalid(format!(
                    "CIGAR and query sequence lengths differ for {}",
                    String::from_utf8_lossy(self.qname())
                )));
            }
        }
        Ok(())
    }

    /// Moves the CIGAR of the `CG` tag to its place (`bam_tag2cigar`). False if
    /// there is none.
    pub(super) fn restore_long_cigar(&mut self) -> io::Result<bool> {
        let first = self.cigar().next();
        if self.tid < 0 || self.pos < 0 || first != Some((self.l_seq as u32) << 4 | 4) {
            return Ok(false);
        }
        let Some((start, end)) = find_aux(self.aux(), *b"CG") else {
            return Ok(false);
        };
        let field = &self.aux()[start..end];
        if field.len() < 8 || field[2] != b'B' || !matches!(field[3], b'I' | b'i') {
            return Ok(false);
        }
        let count = u32::from_le_bytes([field[4], field[5], field[6], field[7]]);
        if count < self.n_cigar || count >= 1 << 29 {
            return Ok(false);
        }
        let cigar = field[8..].to_vec();
        let (from, base) = (self.cigar_start()..self.seq_start(), self.aux_start());
        self.data.drain(base + start..base + end);
        self.data.splice(from, cigar);
        self.n_cigar = count;
        Ok(true)
    }

    /// Writes the record and returns its size in the file.
    pub fn write(&self, out: &mut HtsWriter) -> io::Result<usize> {
        let small = |v: i64| i32::try_from(v);
        let (Ok(pos), Ok(mpos), Ok(isize)) = (small(self.pos), small(self.mpos), small(self.isize))
        else {
            return Err(invalid("Positional data is too large for BAM format"));
        };
        let long = self.n_cigar as usize > MAX_CIGAR;
        let total = 4 + FIXED + self.data.len() + if long { 16 } else { 0 };
        let size = u32::try_from(total - 4).map_err(|_| invalid("BAM record too large"))?;
        let mut head = [0u8; 4 + FIXED];
        head[..4].copy_from_slice(&size.to_le_bytes());
        head[4..8].copy_from_slice(&self.tid.to_le_bytes());
        head[8..12].copy_from_slice(&pos.to_le_bytes());
        head[12] = self.l_qname;
        head[13] = self.mapq;
        head[14..16].copy_from_slice(&self.bin.to_le_bytes());
        let n_cigar = if long { 2 } else { self.n_cigar as u16 };
        head[16..18].copy_from_slice(&n_cigar.to_le_bytes());
        head[18..20].copy_from_slice(&self.flag.to_le_bytes());
        head[20..24].copy_from_slice(&self.l_seq.to_le_bytes());
        head[24..28].copy_from_slice(&self.mtid.to_le_bytes());
        head[28..32].copy_from_slice(&mpos.to_le_bytes());
        head[32..36].copy_from_slice(&isize.to_le_bytes());
        out.reserve(total)?;
        out.write_all(&head)?;
        if !long {
            return out.write_all(&self.data).map(|()| total);
        }
        // A CIGAR over 65535 operations goes to the CG tag.
        let span = self.cigar_lengths().1;
        if span >= MAX_SPAN {
            return Err(invalid(format!(
                "Record {} with {} CIGAR ops and ref length {span} cannot be written in BAM. Try writing SAM or CRAM instead.",
                String::from_utf8_lossy(self.qname()),
                self.n_cigar
            )));
        }
        out.write_all(&self.data[..self.cigar_start()])?;
        out.write_all(&((self.l_seq as u32) << 4 | 4).to_le_bytes())?;
        out.write_all(&((span as u32) << 4 | 3).to_le_bytes())?;
        out.write_all(&self.data[self.seq_start()..])?;
        out.write_all(b"CGBI")?;
        out.write_all(&self.n_cigar.to_le_bytes())?;
        out.write_all(self.cigar_bytes()).map(|()| total)
    }
}

/// Size of a tag value of that type, given the bytes that follow the type.
pub fn aux_size(kind: u8, value: &[u8]) -> Option<usize> {
    let element = |kind: u8| -> Option<usize> {
        match kind {
            b'A' | b'c' | b'C' => Some(1),
            b's' | b'S' => Some(2),
            b'i' | b'I' | b'f' => Some(4),
            b'd' => Some(8),
            _ => None,
        }
    };
    let size = match kind {
        b'Z' | b'H' => CStr::from_bytes_until_nul(value).ok()?.count_bytes() + 1,
        b'B' => {
            let head = value.get(..5)?;
            let n = u32::from_le_bytes([head[1], head[2], head[3], head[4]]) as usize;
            element(head[0])?.checked_mul(n)?.checked_add(5)?
        }
        _ => element(kind)?,
    };
    (size <= value.len()).then_some(size)
}

/// Start and end, in `aux`, of a tag with its name and type.
pub fn find_aux(aux: &[u8], tag: [u8; 2]) -> Option<(usize, usize)> {
    let mut at = 0;
    while at + 3 <= aux.len() {
        let end = at + 3 + aux_size(aux[at + 2], &aux[at + 3..])?;
        if aux[at..at + 2] == tag {
            return Some((at, end));
        }
        at = end;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::file::HtsReader;
    use std::path::Path;

    #[test]
    fn a_file_is_copied_unchanged() -> io::Result<()> {
        let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pysam_parity.bam");
        let folder = tempfile::tempdir()?;
        let copy = folder.path().join("copy.bam");
        let (mut reader, _) = HtsReader::open(&source, 1)?;
        let header = Header::read(&mut reader)?;
        let mut writer = HtsWriter::bgzf(Box::new(std::fs::File::create(&copy)?), 6, 2)?;
        header.write(&mut writer)?;
        let mut record = Record::default();
        let mut count = 0;
        while record.read(&mut reader)? {
            record.write(&mut writer)?;
            count += 1;
        }
        writer.finish()?;
        assert!(count > 0);
        let content = |path: &Path| -> io::Result<Vec<u8>> {
            let mut out = Vec::new();
            HtsReader::open(path, 1)?.0.read_to_end(&mut out)?;
            Ok(out)
        };
        assert!(content(&source)? == content(&copy)?);
        Ok(())
    }

    #[test]
    fn references_are_found_by_any_of_their_names() -> io::Result<()> {
        let text = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10\tAN:1,one\n@SQ\tSN:chr2\tLN:20\n";
        let header = Header::from_text(text.to_vec())?;
        assert_eq!(header.lengths, [10, 20]);
        for (name, tid) in [("chr2", Some(1)), ("one", Some(0)), ("2", None)] {
            assert_eq!(header.tid(name.as_bytes())?, tid);
        }
        for text in [
            "x\ty\n",
            "@SQ\tSN:a\n",
            "@SQ\tSN:a\tLN:1\n@SQ\tSN:a\tLN:1\n",
        ] {
            assert!(Header::from_text(text.into()).is_err(), "{text}");
        }
        Ok(())
    }

    #[test]
    fn a_long_cigar_goes_through_the_cg_tag() -> io::Result<()> {
        let mut record = Record {
            tid: 0,
            pos: 10,
            mapq: 60,
            ..Record::default()
        };
        record.set_qname(b"long")?;
        let n = 70_000usize;
        let cigar: Vec<u32> = (0..n)
            .map(|i| 1 << 4 | if i % 2 == 0 { 0 } else { 1 })
            .collect();
        record.set_packed_seq(&vec![0x11; n / 2], n)?;
        record.set_cigar(&cigar)?;
        record.set_aux(b"NMC\x05");
        record.update_bin();
        let folder = tempfile::tempdir()?;
        let path = folder.path().join("long.bam");
        let mut writer = HtsWriter::bgzf(Box::new(std::fs::File::create(&path)?), 6, 1)?;
        record.write(&mut writer)?;
        writer.finish()?;
        let mut back = Record::default();
        let (mut reader, _) = HtsReader::open(&path, 1)?;
        assert!(back.read(&mut reader)?);
        assert!(back == record);
        assert!(!back.read(&mut reader)?);
        Ok(())
    }
}
