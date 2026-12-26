//! How the values of a slice are laid out in its blocks.

use super::block::{invalid, peek_itf8, room, Block, Take};
use std::{
    borrow::Cow,
    io::{self, BufRead},
};

fn end() -> io::Error {
    invalid("CRAM block shorter than its values")
}

/// The core block, read bit by bit, high bits first.
#[derive(Default)]
struct Bits<'a> {
    data: Cow<'a, [u8]>,
    next: usize,
}

impl Bits<'_> {
    #[inline]
    fn bit(&mut self) -> io::Result<u32> {
        let byte = *self.data.get(self.next / 8).ok_or_else(end)?;
        let bit = byte >> (7 - self.next % 8) & 1;
        self.next += 1;
        Ok(u32::from(bit))
    }

    #[inline]
    fn bits(&mut self, n: u32) -> io::Result<u32> {
        if n == 0 {
            return Ok(0);
        }
        // Codes are at most 32 bits. One unaligned word covers the code
        // even at bit 7. Near the end read only the bytes that are present.
        let bytes = self.data.get(self.next / 8..).ok_or_else(end)?;
        let shift = self.next % 8;
        if let Some(word) = bytes.first_chunk::<8>() {
            self.next += n as usize;
            return Ok(((u64::from_be_bytes(*word) << shift) >> (64 - n)) as u32);
        }
        (0..n).try_fold(0, |value, _| Ok(value << 1 | self.bit()?))
    }

    /// Number of zeros before a one.
    fn zeros(&mut self) -> io::Result<u32> {
        let mut n = 0;
        while self.bit()? == 0 {
            n += 1;
        }
        Ok(n)
    }

    fn ones(&mut self) -> io::Result<u32> {
        let mut n = 0;
        while self.bit()? == 1 {
            n += 1;
        }
        Ok(n)
    }
}

#[derive(Default)]
struct Stream<'a> {
    data: Cow<'a, [u8]>,
    next: usize,
    /// Where the data are, until they are needed.
    packed: Option<Block<'a>>,
}

impl<'a> Stream<'a> {
    fn rest(&self) -> &[u8] {
        self.data.get(self.next..).unwrap_or_default()
    }

    /// Called when there are not enough data: decompresses them if they are
    /// still to be.
    #[cold]
    fn load(&mut self) -> io::Result<()> {
        self.data = self.packed.take().ok_or_else(end)?.inflate()?;
        Ok(())
    }
}

/// The decompressed blocks of a slice, by the numbers of `Slots`.
pub struct Streams<'a> {
    core: Bits<'a>,
    external: Vec<Stream<'a>>,
}

impl<'a> Streams<'a> {
    pub fn new(slots: &Slots) -> Self {
        Self {
            core: Bits::default(),
            external: slots.ids.iter().map(|_| Stream::default()).collect(),
        }
    }

    pub fn set_core(&mut self, data: Cow<'a, [u8]>) {
        self.core = Bits { data, next: 0 };
    }

    pub fn set_external(&mut self, slot: usize, block: Block<'a>) {
        self.external[slot].packed = Some(block);
    }

    /// Number of external blocks that the encodings use.
    pub fn len(&self) -> usize {
        self.external.len()
    }

    /// Whether the slice has an external block, if none is read yet.
    pub fn has(&self, slot: usize) -> bool {
        self.external[slot].packed.is_some()
    }
}

/// Identifiers of the external blocks that the encodings use.
#[derive(Debug, Default)]
pub struct Slots {
    ids: Vec<i32>,
}

impl Slots {
    fn add(&mut self, id: i32) -> usize {
        self.find(id).unwrap_or_else(|| {
            self.ids.push(id);
            self.ids.len() - 1
        })
    }

    pub fn find(&self, id: i32) -> Option<usize> {
        self.ids.iter().position(|&other| other == id)
    }
}

#[derive(Debug)]
pub enum Codec {
    External(usize),
    /// The only value of a Huffman code.
    Constant(i32),
    Huffman(Vec<Code>),
    Beta {
        offset: i32,
        bits: u32,
    },
    Subexp {
        offset: i32,
        k: u32,
    },
    Gamma {
        offset: i32,
    },
    Sized(Box<Codec>, Box<Codec>),
    Ended {
        by: u8,
        slot: usize,
    },
}

/// Codes of one size, which follow each other.
#[derive(Debug)]
pub struct Code {
    size: u32,
    first: u32,
    symbols: Vec<i32>,
}

/// What an encoding gives.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Values {
    Integers,
    Bytes,
    Arrays,
}

impl Codec {
    /// Calls `found` with the slots of the blocks it reads, None for the core one.
    pub fn sources(&self, found: &mut impl FnMut(Option<usize>)) {
        match self {
            Self::Constant(_) => {}
            Self::External(slot) | Self::Ended { slot, .. } => found(Some(*slot)),
            Self::Sized(sizes, bytes) => {
                sizes.sources(found);
                bytes.sources(found);
            }
            _ => found(None),
        }
    }

    /// Reads an encoding of a compression header.
    pub fn read(src: &mut &[u8], major: u8, values: Values, slots: &mut Slots) -> io::Result<Self> {
        let kind = src.itf8()?;
        let size = src.size()?;
        let mut src = src.cut(size)?;
        let src = &mut src;
        let unsuited = || invalid("CRAM encoding that does not suit its values");
        if (values == Values::Arrays) != matches!(kind, 4 | 5) {
            return Err(unsuited());
        }
        let small = |n: i32| u32::try_from(n).ok().filter(|n| *n <= 32);
        Ok(match kind {
            1 => Self::External(slots.add(src.itf8()?)),
            3 => huffman(src.array()?, src.array()?)?,
            4 => {
                let sizes = Self::read(src, major, Values::Integers, slots)?;
                let bytes = Self::read(src, major, Values::Bytes, slots)?;
                Self::Sized(Box::new(sizes), Box::new(bytes))
            }
            5 => {
                let by = src.byte()?;
                let id = if major == 1 {
                    src.u32()? as i32
                } else {
                    src.itf8()?
                };
                Self::Ended {
                    by,
                    slot: slots.add(id),
                }
            }
            6 => Self::Beta {
                offset: src.itf8()?,
                bits: small(src.itf8()?).ok_or_else(unsuited)?,
            },
            7 => Self::Subexp {
                offset: src.itf8()?,
                k: small(src.itf8()?).ok_or_else(unsuited)?,
            },
            9 => Self::Gamma {
                offset: src.itf8()?,
            },
            _ => return Err(unsuited()),
        })
    }

    #[inline]
    pub fn integer(&self, streams: &mut Streams) -> io::Result<i32> {
        match *self {
            Self::Constant(value) => Ok(value),
            Self::External(slot) => {
                let stream = &mut streams.external[slot];
                loop {
                    if let Some((value, size)) = peek_itf8(stream.rest()) {
                        stream.next += size;
                        return Ok(value);
                    }
                    stream.load()?;
                }
            }
            _ => self.take_bits(&mut streams.core),
        }
    }

    #[inline]
    pub fn byte(&self, streams: &mut Streams) -> io::Result<u8> {
        match *self {
            Self::Constant(value) => Ok(value as u8),
            Self::External(slot) => {
                let stream = &mut streams.external[slot];
                loop {
                    if let Some(&byte) = stream.data.get(stream.next) {
                        stream.next += 1;
                        return Ok(byte);
                    }
                    stream.load()?;
                }
            }
            _ => self.take_bits(&mut streams.core).map(|value| value as u8),
        }
    }

    /// Appends `n` values.
    pub fn bytes(&self, streams: &mut Streams, n: usize, out: &mut Vec<u8>) -> io::Result<()> {
        match *self {
            Self::External(slot) => {
                let stream = &mut streams.external[slot];
                if stream.rest().len() < n {
                    stream.load()?;
                }
                out.extend_from_slice(stream.rest().get(..n).ok_or_else(end)?);
                stream.next += n;
            }
            Self::Constant(value) => {
                room(out, n)?;
                out.resize(out.len() + n, value as u8);
            }
            _ => {
                for _ in 0..n {
                    out.push(self.byte(streams)?);
                }
            }
        }
        Ok(())
    }

    /// Appends a value that is an array of bytes.
    pub fn array(&self, streams: &mut Streams, out: &mut Vec<u8>) -> io::Result<()> {
        match self {
            Self::Sized(sizes, bytes) => {
                let n = usize::try_from(sizes.integer(streams)?).map_err(|_| end())?;
                bytes.bytes(streams, n, out)
            }
            Self::Ended { by, slot } => {
                let stream = &mut streams.external[*slot];
                if stream.rest().is_empty() {
                    stream.load()?;
                }
                stream.next += stream.rest().read_until(*by, out)?;
                // The mark was copied too.
                match out.pop() {
                    Some(last) if last == *by => Ok(()),
                    _ => Err(end()),
                }
            }
            _ => Err(end()),
        }
    }

    fn take_bits(&self, core: &mut Bits) -> io::Result<i32> {
        match self {
            Self::Huffman(codes) => {
                let (mut code, mut size) = (0, 0);
                for group in codes {
                    code = code << (group.size - size) | core.bits(group.size - size)?;
                    size = group.size;
                    let place = code.wrapping_sub(group.first) as usize;
                    if let Some(&symbol) = group.symbols.get(place) {
                        return Ok(symbol);
                    }
                }
                Err(invalid("unknown code in a CRAM block"))
            }
            Self::Beta { offset, bits } => Ok((core.bits(*bits)? as i32).wrapping_sub(*offset)),
            Self::Subexp { offset, k } => {
                let ones = core.ones()?;
                let bits = if ones == 0 { *k } else { *k + ones - 1 };
                if bits >= 32 {
                    return Err(invalid("integer too large in a CRAM block"));
                }
                let value = core.bits(bits)? | if ones == 0 { 0 } else { 1 << bits };
                Ok((value as i32).wrapping_sub(*offset))
            }
            Self::Gamma { offset } => {
                let bits = core.zeros()?;
                if bits >= 32 {
                    return Err(invalid("integer too large in a CRAM block"));
                }
                let value = 1 << bits | core.bits(bits)?;
                Ok((value as i32).wrapping_sub(*offset))
            }
            _ => Err(end()),
        }
    }
}

/// The canonical code of symbols from the sizes of their codes.
fn huffman(symbols: Vec<i32>, sizes: Vec<i32>) -> io::Result<Codec> {
    let wrong = || invalid("bad Huffman code in a CRAM header");
    if symbols.len() != sizes.len() || sizes.iter().any(|n| !(0..=31).contains(n)) {
        return Err(wrong());
    }
    let mut pairs: Vec<_> = sizes.into_iter().zip(symbols).collect();
    pairs.sort_unstable();
    match pairs[..] {
        [] => return Ok(Codec::Huffman(Vec::new())),
        [(0, symbol), ..] => return Ok(Codec::Constant(symbol)),
        _ => {}
    }
    let mut groups: Vec<Code> = Vec::new();
    let mut next = 0u32;
    for (size, symbol) in pairs {
        let size = size as u32;
        match groups.last_mut() {
            Some(group) if group.size == size => group.symbols.push(symbol),
            last => {
                next <<= size - last.map_or(size, |group| group.size);
                groups.push(Code {
                    size,
                    first: next,
                    symbols: vec![symbol],
                });
            }
        }
        next += 1;
        if next > 1 << size {
            return Err(wrong());
        }
    }
    Ok(Codec::Huffman(groups))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn codec(bytes: &[u8]) -> io::Result<Codec> {
        Codec::read(&mut &*bytes, 3, Values::Integers, &mut Slots::default())
    }

    fn values(codec: &Codec, bits: &[u8], n: usize) -> io::Result<Vec<i32>> {
        let mut streams = Streams::new(&Slots::default());
        streams.set_core(Cow::Borrowed(bits));
        (0..n).map(|_| codec.integer(&mut streams)).collect()
    }

    #[test]
    fn core_fields_at_each_bit_offset() {
        let data = [0xff, 0x02, 0x7d, 0xa5, 0x30, 0xbc, 0x00, 0xe7, 0x9c];
        for next in 0..=data.len() * 8 {
            for n in 0..=32 {
                let reader = || Bits {
                    data: Cow::Borrowed(&data),
                    next,
                };
                let (mut fast, mut single) = (reader(), reader());
                let expected = (0..n).try_fold(0, |v, _| single.bit().map(|b| v << 1 | b));
                assert_eq!(fast.bits(n).ok(), expected.ok());
                assert_eq!(fast.next, single.next);
            }
        }
    }

    #[test]
    fn bit_codes_match_the_specification() -> io::Result<()> {
        // Symbols 5, 6, 7, 8 with codes 0, 10, 110, 111.
        let huffman = codec(&[3, 10, 4, 5, 6, 7, 8, 4, 1, 2, 3, 3])?;
        assert_eq!(
            values(&huffman, &[0b0101_1011, 0b1000_0000], 5)?,
            [5, 6, 7, 8, 5]
        );
        let constant = codec(&[3, 4, 1, 9, 1, 0])?;
        assert_eq!(values(&constant, &[], 2)?, [9, 9]);
        let beta = codec(&[6, 2, 1, 3])?;
        assert_eq!(values(&beta, &[0b0011_1100], 2)?, [0, 6]);
        let gamma = codec(&[9, 1, 0])?;
        assert_eq!(
            values(&gamma, &[0b1010_0110, 0b0100_0000], 4)?,
            [1, 2, 3, 4]
        );
        let subexp = codec(&[7, 2, 0, 2])?;
        assert_eq!(values(&subexp, &[0b0111_0011, 0b1000_0000], 3)?, [3, 5, 8]);
        assert!(values(&subexp, &[0xff], 1).is_err());
        Ok(())
    }
}
