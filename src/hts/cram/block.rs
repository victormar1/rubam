//! Integers, blocks and container headers.

use super::{rans, tok3};
use crate::hts::file::HtsReader;
use flate2::{Crc, Decompress, FlushDecompress, Status};
use std::{
    borrow::Cow,
    io::{self, Read},
};

pub fn invalid(reason: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason.into())
}

fn short() -> io::Error {
    invalid("truncated CRAM data")
}

/// Makes room for `n` more values, or fails if the memory has none: the sizes
/// come from the file.
pub fn room<T>(out: &mut Vec<T>, n: usize) -> io::Result<()> {
    let done = out.try_reserve(n);
    done.map_err(|_| invalid("CRAM data too large for the memory"))
}

/// The integer at the start of `src`, with its size.
#[inline]
pub fn peek_itf8(src: &[u8]) -> Option<(i32, usize)> {
    let first = *src.first()?;
    if first < 0x80 {
        return Some((i32::from(first), 1));
    }
    let size = (first.leading_ones() as usize).min(4) + 1;
    let tail = src.get(1..size)?;
    let value = if size == 5 {
        let high = u32::from(first & 0x0f) << 28;
        let middle = u32::from_be_bytes([0, tail[0], tail[1], tail[2]]) << 4;
        high | middle | u32::from(tail[3] & 0x0f)
    } else {
        let start = u32::from(first) & (0x7f >> (size - 1));
        tail.iter().fold(start, |n, &b| n << 8 | u32::from(b))
    };
    Some((value as i32, size))
}

/// Reads of the start of a slice, which moves past them.
pub trait Take<'a> {
    fn cut(&mut self, n: usize) -> io::Result<&'a [u8]>;

    fn byte(&mut self) -> io::Result<u8> {
        self.cut(1).map(|b| b[0])
    }

    fn itf8(&mut self) -> io::Result<i32>;

    fn size(&mut self) -> io::Result<usize> {
        usize::try_from(self.itf8()?).map_err(|_| invalid("negative size in CRAM data"))
    }

    fn u32(&mut self) -> io::Result<u32> {
        let b = self.cut(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn ltf8(&mut self) -> io::Result<i64> {
        let first = self.byte()?;
        let n = first.leading_ones() as usize;
        let start = if n >= 7 {
            0
        } else {
            u64::from(first & (0x7f >> n))
        };
        let tail = self.cut(n)?;
        Ok(tail.iter().fold(start, |v, &b| v << 8 | u64::from(b)) as i64)
    }

    /// The integers of the CRAM 3.1 codecs: seven bits per byte, high ones first.
    fn uint7(&mut self) -> io::Result<u32> {
        let mut value = 0u32;
        for _ in 0..6 {
            let b = self.byte()?;
            value = value << 7 | u32::from(b & 0x7f);
            if b < 0x80 {
                break;
            }
        }
        Ok(value)
    }

    /// Integers preceded by their number.
    fn array(&mut self) -> io::Result<Vec<i32>> {
        (0..self.size()?).map(|_| self.itf8()).collect()
    }
}

impl<'a> Take<'a> for &'a [u8] {
    fn cut(&mut self, n: usize) -> io::Result<&'a [u8]> {
        self.split_off(..n).ok_or_else(short)
    }

    fn itf8(&mut self) -> io::Result<i32> {
        let (value, size) = peek_itf8(self).ok_or_else(short)?;
        *self = &self[size..];
        Ok(value)
    }
}

pub fn push_itf8(out: &mut Vec<u8>, value: i32) {
    let n = value as u32;
    let b = n.to_be_bytes();
    match n {
        0..=0x7f => out.push(b[3]),
        0x80..=0x3fff => out.extend([b[2] | 0x80, b[3]]),
        0x4000..=0x1f_ffff => out.extend([b[1] | 0xc0, b[2], b[3]]),
        0x20_0000..=0xfff_ffff => out.extend([b[0] | 0xe0, b[1], b[2], b[3]]),
        _ => out.extend([
            0xf0 | (n >> 28) as u8,
            (n >> 20) as u8,
            (n >> 12) as u8,
            (n >> 4) as u8,
            n as u8 & 0x0f,
        ]),
    }
}

pub fn push_ltf8(out: &mut Vec<u8>, value: i64) {
    let bits = 64 - (value as u64).leading_zeros() as usize;
    // Every byte after the first adds eight bits and takes one from the first.
    let tail = (0..8).find(|n| bits <= 7 * (n + 1)).unwrap_or(8);
    let bytes = value.to_be_bytes();
    let mark = !(0xffu32 >> tail) as u8;
    let high = if tail < 7 { bytes[7 - tail] } else { 0 };
    out.push(mark | high);
    out.extend_from_slice(&bytes[8 - tail..]);
}

pub fn push_uint7(out: &mut Vec<u8>, value: u32) {
    let groups = (32 - value.leading_zeros()).div_ceil(7).max(1);
    for i in (0..groups).rev() {
        let more = if i > 0 { 0x80 } else { 0 };
        out.push((value >> (7 * i)) as u8 & 0x7f | more);
    }
}

pub fn crc32(data: &[u8]) -> u32 {
    let mut crc = Crc::new();
    crc.update(data);
    crc.sum()
}

/// What a block holds.
pub mod content {
    pub const FILE_HEADER: u8 = 0;
    pub const COMPRESSION_HEADER: u8 = 1;
    pub const SLICE_HEADER: u8 = 2;
    pub const EXTERNAL: u8 = 4;
    pub const CORE: u8 = 5;
}

pub mod method {
    pub const RAW: u8 = 0;
    pub const GZIP: u8 = 1;
    pub const BZIP2: u8 = 2;
    pub const LZMA: u8 = 3;
    pub const RANS_4X8: u8 = 4;
    pub const RANS_NX16: u8 = 5;
    pub const ARITHMETIC: u8 = 6;
    pub const FQZCOMP: u8 = 7;
    pub const TOK3: u8 = 8;
}

/// A block, still compressed.
pub struct Block<'a> {
    pub method: u8,
    pub content: u8,
    pub id: i32,
    pub size: usize,
    pub data: &'a [u8],
    /// Whether a checksum told that the data is right.
    pub checked: bool,
    /// The bytes and the checksum to compare before the data is used.
    unchecked: Option<(&'a [u8], u32)>,
}

impl<'a> Block<'a> {
    /// `check` is whether its checksum must be right.
    pub fn read(src: &mut &'a [u8], major: u8, check: bool) -> io::Result<Self> {
        let mut block = Self::read_later(src, major, check)?;
        block.verify()?;
        block.unchecked = None;
        Ok(block)
    }

    fn verify(&self) -> io::Result<()> {
        match self.unchecked {
            Some((bytes, sum)) if crc32(bytes) != sum => {
                Err(invalid("CRAM block with a wrong checksum"))
            }
            _ => Ok(()),
        }
    }

    /// The same, but the checksum is only compared if the data is used.
    pub fn read_later(src: &mut &'a [u8], major: u8, check: bool) -> io::Result<Self> {
        let start = *src;
        let mut method = src.byte()?;
        let content = src.byte()?;
        let id = src.itf8()?;
        let compressed = src.size()?;
        let size = src.size()?;
        let data = src.cut(compressed)?;
        let mut unchecked = None;
        if major >= 3 {
            let bytes = &start[..start.len() - src.len()];
            unchecked = Some((bytes, src.u32()?)).filter(|_| check);
        }
        if method == method::RAW && compressed != size {
            return Err(invalid("CRAM block of the wrong size"));
        }
        if size == 0 {
            method = method::RAW;
        }
        Ok(Self {
            method,
            content,
            id,
            size,
            data: if size == 0 { &[] } else { data },
            checked: major >= 3 && check,
            unchecked,
        })
    }

    /// Size of the block at the start of `src`, whose data may be missing.
    pub fn extent(src: &[u8], major: u8) -> io::Result<usize> {
        let mut rest = src;
        rest.cut(2)?;
        rest.itf8()?;
        let data = rest.size()?;
        rest.size()?;
        Ok(src.len() - rest.len() + data + if major >= 3 { 4 } else { 0 })
    }

    pub fn inflate(&self) -> io::Result<Cow<'a, [u8]>> {
        self.verify()?;
        let data = match self.method {
            method::RAW => return Ok(Cow::Borrowed(self.data)),
            method::GZIP => gunzip(self.data, self.size)?,
            method::RANS_4X8 => rans::decode_4x8(self.data, self.size)?,
            method::RANS_NX16 => rans::decode_nx16(self.data, Some(self.size))?,
            method::TOK3 => tok3::decode(self.data)?,
            method::ARITHMETIC => arithmetic(self.data, self.size)?,
            method::FQZCOMP => {
                let mut start = self.data;
                if start.uint7()? as usize != self.size {
                    return Err(invalid("CRAM block of the wrong size"));
                }
                foreign(self.method, self.data, self.size)?
            }
            method::BZIP2 | method::LZMA => {
                if !self.checked {
                    check_end(self.method, self.data, self.size)?;
                }
                foreign(self.method, self.data, self.size)?
            }
            _ => return Err(invalid("unknown CRAM compression method")),
        };
        if data.len() == self.size {
            Ok(Cow::Owned(data))
        } else {
            Err(invalid("CRAM block of the wrong size"))
        }
    }
}

thread_local! {
    static INFLATE: std::cell::RefCell<Decompress> =
        std::cell::RefCell::new(Decompress::new(false));
}

/// Size of the header of a gzip member.
fn gzip_header(data: &[u8]) -> Option<usize> {
    let &[0x1f, 0x8b, 8, flags, ..] = data else {
        return None;
    };
    let mut size = 10;
    if flags & 4 != 0 {
        let extra = data.get(size..size + 2)?;
        size += 2 + usize::from(u16::from_le_bytes([extra[0], extra[1]]));
    }
    for text in [8, 16] {
        if flags & text != 0 {
            size += data.get(size..)?.iter().position(|&c| c == 0)? + 1;
        }
    }
    Some(if flags & 2 != 0 { size + 2 } else { size })
}

/// Most bytes one compressed byte can stand for.
const MAX_GAIN: usize = 1032;

fn gunzip(data: &[u8], size: usize) -> io::Result<Vec<u8>> {
    let failed = || invalid("CRAM block with bad gzip data");
    let body = gzip_header(data).and_then(|n| data.get(n..));
    let body = body.ok_or_else(failed)?;
    if size / MAX_GAIN > body.len() {
        return Err(failed());
    }
    let mut out = vec![0; size];
    let used = INFLATE.with_borrow_mut(|inflate| {
        inflate.reset(false);
        let status = inflate.decompress(body, &mut out, FlushDecompress::Finish);
        let done = matches!(status, Ok(Status::StreamEnd)) && inflate.total_out() == size as u64;
        done.then(|| inflate.total_in() as usize)
    });
    let mut sum = &body[used.ok_or_else(failed)?..];
    if sum.u32()? == crc32(&out) {
        Ok(out)
    } else {
        Err(failed())
    }
}

/// Decompresses the data of the arithmetic coder.
pub fn arithmetic(data: &[u8], size: usize) -> io::Result<Vec<u8>> {
    check_arithmetic(data, size, true)?;
    foreign(method::ARITHMETIC, data, size)
}

/// Checks the sizes in the data, since noodles allocates them as they are.
fn check_arithmetic(mut src: &[u8], size: usize, stripes: bool) -> io::Result<()> {
    let bad = || invalid("bad CRAM block data");
    let flags = src.byte()?;
    if flags & rans::NO_SIZE == 0 && src.uint7()? as usize != size {
        return Err(bad());
    }
    if flags & rans::STRIPE != 0 {
        let count = usize::from(src.byte()?);
        if !stripes || count == 0 {
            return Err(bad());
        }
        let packed: Vec<_> = (0..count).map(|_| src.uint7()).collect::<io::Result<_>>()?;
        for (i, packed) in packed.into_iter().enumerate() {
            let part = size / count + usize::from(size % count > i);
            check_arithmetic(src.cut(packed as usize)?, part, false)?;
        }
    } else if flags & rans::PACK != 0 {
        let count = src.byte()?;
        src.cut(count.into())?;
        if src.uint7()? as usize > size {
            return Err(bad());
        }
    }
    Ok(())
}

/// Checks the sum at the end of a stream. It is not read by who only wants the data
/// before it, so ask for more: nothing else than a lack of data must happen.
fn check_end(method: u8, data: &[u8], size: usize) -> io::Result<()> {
    match foreign(method, data, size.saturating_add(1)) {
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(()),
        Err(e) => Err(e),
        Ok(_) => Err(invalid("CRAM block of the wrong size")),
    }
}

/// Decompresses a block with noodles, which only gives the blocks of a slice:
/// this one is put in a slice of its own.
fn foreign(method: u8, data: &[u8], size: usize) -> io::Result<Vec<u8>> {
    use noodles::cram::io::{reader::Container, Reader};

    // noodles stops the process if there is no room for the data and its copies.
    room(&mut Vec::<u8>::new(), size.saturating_mul(3))?;
    let mut body = Vec::with_capacity(data.len() + 64);
    // One external block after an empty core block, and no reference.
    let mut slice = Vec::new();
    for n in [-1, 0, 0, 0, 0, 2, 1, 1, -1] {
        push_itf8(&mut slice, n);
    }
    slice.extend([0; 16]);
    push_block(&mut body, 3, content::SLICE_HEADER, 0, &Packed::raw(&slice));
    push_block(&mut body, 3, content::CORE, 0, &Packed::raw(&[]));
    let packed = Packed {
        method,
        size,
        data: Cow::Borrowed(data),
    };
    push_block(&mut body, 3, content::EXTERNAL, 1, &packed);
    let head = ContainerHeader {
        size: body.len(),
        tid: -1,
        blocks: 3,
        landmarks: vec![0],
        ..ContainerHeader::default()
    };
    let mut file = head.to_bytes(3);
    file.append(&mut body);
    let decode = || {
        let mut container = Container::default();
        Reader::new(&file[..]).read_container(&mut container)?;
        let slice = container.slices().next().ok_or_else(short)??;
        let (_, mut blocks) = slice.decode_blocks()?;
        Ok(blocks.pop().ok_or_else(short)?.1.into_owned())
    };
    let bad = |_| invalid("bad CRAM block data");
    let done = std::panic::catch_unwind(decode).unwrap_or_else(|_| Err(bad(())));
    // Some decoders say that bad data is a wrong argument.
    done.map_err(|e: io::Error| match e.kind() {
        io::ErrorKind::InvalidInput => bad(()),
        _ => e,
    })
}

/// The data of a block to write, compressed.
pub struct Packed<'a> {
    pub method: u8,
    pub size: usize,
    pub data: Cow<'a, [u8]>,
}

impl<'a> Packed<'a> {
    pub fn raw(data: &'a [u8]) -> Self {
        Self {
            method: method::RAW,
            size: data.len(),
            data: Cow::Borrowed(data),
        }
    }
}

/// Appends a block, with its checksum since version 3.
pub fn push_block(out: &mut Vec<u8>, major: u8, content: u8, id: i32, packed: &Packed) {
    let start = out.len();
    out.extend([packed.method, content]);
    push_itf8(out, id);
    push_itf8(out, packed.data.len() as i32);
    push_itf8(out, packed.size as i32);
    out.extend_from_slice(&packed.data);
    if major >= 3 {
        let sum = crc32(&out[start..]);
        out.extend(sum.to_le_bytes());
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ContainerHeader {
    /// Size of the blocks.
    pub size: usize,
    /// -1 for unmapped records, -2 for several references.
    pub tid: i32,
    pub start: i32,
    pub span: i32,
    pub records: i32,
    pub counter: i64,
    pub bases: i64,
    pub blocks: i32,
    /// Offsets of the slices in the blocks.
    pub landmarks: Vec<i32>,
}

impl ContainerHeader {
    /// Whether it is that of the empty container which ends a file.
    pub fn is_marker(&self) -> bool {
        self.records == 0 && self.tid == -1 && self.start == 0x45_4f46
    }

    /// Reads the header of a container. None at the end of the file, and
    /// `UnexpectedEof` when it stops inside of the header.
    pub fn read(input: &mut HtsReader, major: u8) -> io::Result<Option<Self>> {
        let mut bytes = Vec::with_capacity(64);
        let short = || io::Error::new(io::ErrorKind::UnexpectedEof, "truncated CRAM container");
        let read = |input: &mut HtsReader, bytes: &mut Vec<u8>, n: usize| -> io::Result<()> {
            let start = bytes.len();
            bytes.resize(start + n, 0);
            let read = input.read_full(&mut bytes[start..])?;
            (read == n).then_some(()).ok_or_else(short)
        };
        let itf8 = |input: &mut HtsReader, bytes: &mut Vec<u8>| -> io::Result<i32> {
            let start = bytes.len();
            read(input, bytes, 1)?;
            let more = (bytes[start].leading_ones() as usize).min(4);
            read(input, bytes, more)?;
            peek_itf8(&bytes[start..]).map(|(n, _)| n).ok_or_else(short)
        };
        let ltf8 = |input: &mut HtsReader, bytes: &mut Vec<u8>| -> io::Result<i64> {
            let start = bytes.len();
            read(input, bytes, 1)?;
            let more = bytes[start].leading_ones() as usize;
            read(input, bytes, more)?;
            (&bytes[start..]).ltf8()
        };
        let size = if major == 1 {
            itf8(input, &mut bytes)
        } else {
            read(input, &mut bytes, 4)
                .map(|()| i32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]))
        };
        let size = match size {
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Ok(None),
            size => size?,
        };
        let tid = itf8(input, &mut bytes)?;
        let start = itf8(input, &mut bytes)?;
        let span = itf8(input, &mut bytes)?;
        let records = itf8(input, &mut bytes)?;
        let (mut counter, mut bases) = (0, 0);
        if major >= 3 {
            counter = ltf8(input, &mut bytes)?;
            bases = ltf8(input, &mut bytes)?;
        } else if major == 2 {
            counter = i64::from(itf8(input, &mut bytes)?);
            bases = i64::from(itf8(input, &mut bytes)?);
        }
        let blocks = itf8(input, &mut bytes)?;
        let count = itf8(input, &mut bytes)?;
        let size = usize::try_from(size).map_err(|_| invalid("bad CRAM container size"))?;
        let count = usize::try_from(count).map_err(|_| invalid("bad CRAM container"))?;
        let mut landmarks = Vec::new();
        for _ in 0..count {
            landmarks.push(itf8(input, &mut bytes)?);
        }
        if major >= 3 {
            let sum = crc32(&bytes);
            let mut stored = [0; 4];
            if input.read_full(&mut stored)? != 4 {
                return Err(short());
            }
            if u32::from_le_bytes(stored) != sum {
                return Err(invalid("CRAM container header with a wrong checksum"));
            }
        }
        Ok(Some(Self {
            size,
            tid,
            start,
            span,
            records,
            counter,
            bases,
            blocks,
            landmarks,
        }))
    }

    /// The header as versions 2 and 3 write it.
    pub fn to_bytes(&self, major: u8) -> Vec<u8> {
        let mut out = (self.size as i32).to_le_bytes().to_vec();
        for n in [self.tid, self.start, self.span, self.records] {
            push_itf8(&mut out, n);
        }
        push_counter(&mut out, major, self.counter);
        push_counter(&mut out, major, self.bases);
        push_itf8(&mut out, self.blocks);
        push_itf8(&mut out, self.landmarks.len() as i32);
        for &n in &self.landmarks {
            push_itf8(&mut out, n);
        }
        if major >= 3 {
            let sum = crc32(&out);
            out.extend(sum.to_le_bytes());
        }
        out
    }
}

/// Counters have 64 bits since version 3.
pub fn push_counter(out: &mut Vec<u8>, major: u8, n: i64) {
    if major >= 3 {
        push_ltf8(out, n);
    } else {
        push_itf8(out, n as i32);
    }
}

/// Reads the blocks of a container, growing with the bytes that exist.
pub fn read_body(input: &mut HtsReader, size: usize) -> io::Result<Vec<u8>> {
    let mut body = Vec::with_capacity(size.min(1 << 24));
    input.take(size as u64).read_to_end(&mut body)?;
    if body.len() == size {
        Ok(body)
    } else {
        Err(short())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integers_survive_a_round_trip() -> io::Result<()> {
        for shift in 0..64 {
            for near in [-1, 0, 1] {
                let n = (1i64.wrapping_shl(shift)).wrapping_add(near);
                let mut out = Vec::new();
                push_ltf8(&mut out, n);
                push_itf8(&mut out, n as i32);
                push_uint7(&mut out, n as u32);
                let mut src = &out[..];
                assert_eq!(src.ltf8()?, n);
                assert_eq!(src.itf8()?, n as i32);
                assert_eq!(src.uint7()?, n as u32);
                assert!(src.is_empty());
            }
        }
        Ok(())
    }

    #[test]
    fn foreign_codecs_are_reached() -> io::Result<()> {
        // `printf 'aaaaaaaaaa' | bzip2`
        let data = [
            0x42, 0x5a, 0x68, 0x39, 0x31, 0x41, 0x59, 0x26, 0x53, 0x59, 0x59, 0x78, 0xd1, 0x8b,
            0x00, 0x00, 0x02, 0x41, 0x00, 0x01, 0x00, 0x20, 0x00, 0x20, 0x00, 0x21, 0x00, 0x82,
            0x0b, 0x17, 0x72, 0x45, 0x38, 0x50, 0x90, 0x59, 0x78, 0xd1, 0x8b,
        ];
        let block = Block {
            method: 2,
            content: content::EXTERNAL,
            id: 7,
            size: 10,
            data: &data,
            checked: false,
            unchecked: None,
        };
        assert_eq!(block.inflate()?, &b"aaaaaaaaaa"[..]);
        // Neither the sum of the data nor that of the stream is right.
        for place in [12, 35] {
            let mut bad = data;
            bad[place] ^= 1;
            let kind = Block {
                data: &bad,
                ..block
            };
            let kind = kind.inflate().map_err(|e| e.kind());
            assert_eq!(kind, Err(io::ErrorKind::InvalidData), "{place}");
        }
        Ok(())
    }

    /// The streams are those of the tests of noodles.
    #[test]
    fn announced_sizes_are_checked() -> io::Result<()> {
        let whole = [
            0x00, 0x07, 0x74, 0x00, 0xf4, 0xe5, 0xb7, 0x4e, 0x50, 0x0f, 0x2e, 0x97, 0x00,
        ];
        let striped = [
            0x08, 0x07, 0x04, 0x09, 0x09, 0x09, 0x08, 0x00, 0x02, 0x6f, 0x00, 0xff, 0xa7, 0xab,
            0x62, 0x00, 0x00, 0x02, 0x70, 0x00, 0xff, 0x84, 0x92, 0x1b, 0x00, 0x00, 0x02, 0x74,
            0x00, 0xf7, 0x27, 0xdb, 0x24, 0x00, 0x00, 0x01, 0x65, 0x00, 0xfd, 0x77, 0x20, 0xb0,
            0x00, 0x00,
        ];
        let packed = [
            0x80, 0x07, 0x06, 0x64, 0x65, 0x6c, 0x6e, 0x6f, 0x73, 0x04, 0x44, 0x00, 0xfc, 0x6e,
            0x0c, 0xbf, 0x01, 0xf8, 0x00,
        ];
        let huge = [0xff, 0xff, 0xff, 0x7f];
        // Where each stream has sizes.
        for (data, places) in [
            (&whole[..], &[1][..]),
            (&striped, &[1, 8]),
            (&packed, &[1, 9]),
        ] {
            assert_eq!(arithmetic(data, 7)?, b"noodles");
            for &place in places {
                let mut wrong = data.to_vec();
                wrong.splice(place..=place, huge);
                assert!(arithmetic(&wrong, 7).is_err());
            }
        }
        Ok(())
    }
}
