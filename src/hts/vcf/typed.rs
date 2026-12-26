//! Typed values of BCF: a byte with the type and the length, then the values.

use super::number::{write_float, write_int};

/// Types (`BCF_BT_*`).
pub const NULL: u8 = 0;
pub const INT8: u8 = 1;
pub const INT16: u8 = 2;
pub const INT32: u8 = 3;
pub const FLOAT: u8 = 5;
pub const CHAR: u8 = 7;

pub const MISSING: i32 = i32::MIN;
pub const VECTOR_END: i32 = i32::MIN + 1;
pub const FLOAT_MISSING: u32 = 0x7F80_0001;
pub const FLOAT_VECTOR_END: u32 = 0x7F80_0002;

/// Smallest value of each integer type; eight values below are reserved.
pub const MIN_INT8: i32 = -120;
pub const MIN_INT16: i32 = -32_760;
pub const MIN_INT32: i32 = -2_147_483_640;

const SHIFT: [u32; 16] = [0, 0, 1, 2, 3, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

/// Size in bytes of a value, as a power of two.
pub fn shift(kind: u8) -> u32 {
    SHIFT[usize::from(kind & 15)]
}

pub fn is_integer(kind: u8) -> bool {
    matches!(kind, INT8 | INT16 | INT32)
}

fn is_int8(low: i32, high: i32) -> bool {
    low >= MIN_INT8 && high <= i32::from(i8::MAX)
}

fn is_int16(low: i32, high: i32) -> bool {
    low >= MIN_INT16 && high <= i32::from(i16::MAX)
}

pub fn put_size(out: &mut Vec<u8>, size: usize, kind: u8) {
    if size < 15 {
        out.push((size as u8) << 4 | kind);
        return;
    }
    out.push(15 << 4 | kind);
    if size < 128 {
        out.extend_from_slice(&[1 << 4 | INT8, size as u8]);
    } else if size < 32_768 {
        out.push(1 << 4 | INT16);
        out.extend_from_slice(&(size as i16).to_le_bytes());
    } else {
        out.push(1 << 4 | INT32);
        out.extend_from_slice(&(size as i32).to_le_bytes());
    }
}

pub fn put_int(out: &mut Vec<u8>, x: i32) {
    if x == VECTOR_END {
        out.extend_from_slice(&[1 << 4 | INT8, (i8::MIN + 1) as u8]);
    } else if x == MISSING {
        out.extend_from_slice(&[1 << 4 | INT8, i8::MIN as u8]);
    } else if is_int8(x, x) {
        out.extend_from_slice(&[1 << 4 | INT8, x as u8]);
    } else if is_int16(x, x) {
        out.push(1 << 4 | INT16);
        out.extend_from_slice(&(x as i16).to_le_bytes());
    } else {
        out.push(1 << 4 | INT32);
        out.extend_from_slice(&x.to_le_bytes());
    }
}

/// Smallest type able to hold every value.
pub fn integer_type(values: &[i32]) -> u8 {
    let (mut low, mut high) = (i32::MAX, i32::MIN);
    for &x in values {
        high = high.max(x);
        low = low.min(if x > VECTOR_END { x } else { i32::MAX });
    }
    if is_int8(low, high) {
        INT8
    } else if is_int16(low, high) {
        INT16
    } else {
        INT32
    }
}

/// Integers in the type `kind`, with its own sentinels.
pub fn put_raw_ints(out: &mut Vec<u8>, values: &[i32], kind: u8) {
    match kind {
        INT8 => out.extend(values.iter().map(|&x| match x {
            VECTOR_END => (i8::MIN + 1) as u8,
            MISSING => i8::MIN as u8,
            x => x as u8,
        })),
        INT16 => {
            out.reserve(values.len() * 2);
            for &x in values {
                let x = match x {
                    VECTOR_END => i16::MIN + 1,
                    MISSING => i16::MIN,
                    x => x as i16,
                };
                out.extend_from_slice(&x.to_le_bytes());
            }
        }
        _ => {
            out.reserve(values.len() * 4);
            for x in values {
                out.extend_from_slice(&x.to_le_bytes());
            }
        }
    }
}

/// Vectors of `width` integers.
pub fn put_ints(out: &mut Vec<u8>, values: &[i32], width: usize) {
    match values {
        [] => put_size(out, 0, NULL),
        [x] => put_int(out, *x),
        _ => {
            let kind = integer_type(values);
            put_size(out, width, kind);
            put_raw_ints(out, values, kind);
        }
    }
}

/// One vector of floats, given by their bits.
pub fn put_floats(out: &mut Vec<u8>, bits: &[u32]) {
    put_size(out, bits.len(), FLOAT);
    for x in bits {
        out.extend_from_slice(&x.to_le_bytes());
    }
}

pub fn put_chars(out: &mut Vec<u8>, s: &[u8]) {
    put_size(out, s.len(), CHAR);
    out.extend_from_slice(s);
}

/// Integer at the start of `data`, its sentinels turned into those of 32 bits.
pub fn int_at(data: &[u8], kind: u8) -> i32 {
    match (kind, data) {
        (INT8, [a, ..]) => match *a as i8 {
            i8::MIN => MISSING,
            -127 => VECTOR_END,
            x => i32::from(x),
        },
        (INT16, [a, b, ..]) => match i16::from_le_bytes([*a, *b]) {
            i16::MIN => MISSING,
            -32_767 => VECTOR_END,
            x => i32::from(x),
        },
        (INT32, [a, b, c, d, ..]) => i32::from_le_bytes([*a, *b, *c, *d]),
        _ => 0,
    }
}

pub fn bits_at(data: &[u8]) -> u32 {
    match data {
        [a, b, c, d, ..] => u32::from_le_bytes([*a, *b, *c, *d]),
        _ => 0,
    }
}

/// Integer without any reading of its sentinels.
fn plain_int(data: &[u8], kind: u8) -> Option<(i32, usize)> {
    match (kind, data) {
        (INT8, [a, ..]) => Some((i32::from(*a as i8), 1)),
        (INT16, [a, b, ..]) => Some((i32::from(i16::from_le_bytes([*a, *b])), 2)),
        (INT32, [a, b, c, d, ..]) => Some((i32::from_le_bytes([*a, *b, *c, *d]), 4)),
        _ => None,
    }
}

/// Walks typed values. `None` means that they are malformed or cut.
#[derive(Clone, Copy)]
pub struct Cursor<'a> {
    pub data: &'a [u8],
    pub at: usize,
}

impl<'a> Cursor<'a> {
    pub fn new(data: &'a [u8], at: usize) -> Self {
        Self { data, at }
    }

    /// A typed integer.
    pub fn int(&mut self) -> Option<i32> {
        let rest = self.data.get(self.at..)?;
        let kind = rest.first()? & 15;
        let (value, size) = plain_int(&rest[1..], kind)?;
        self.at += 1 + size;
        Some(value)
    }

    /// An integer of a known type, in a vector.
    pub fn raw_int(&mut self, kind: u8) -> Option<i32> {
        let (value, size) = plain_int(self.data.get(self.at..)?, kind)?;
        self.at += size;
        Some(value)
    }

    /// Length and type of the values that follow.
    pub fn size(&mut self) -> Option<(usize, u8)> {
        let byte = *self.data.get(self.at)?;
        self.at += 1;
        let size = match byte >> 4 {
            15 => usize::try_from(self.int()?).ok()?,
            n => usize::from(n),
        };
        Some((size, byte & 15))
    }

    pub fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let out = self.data.get(self.at..self.at.checked_add(n)?)?;
        self.at += n;
        Some(out)
    }

    /// Bytes of `n` values.
    pub fn values(&mut self, n: usize, kind: u8) -> Option<&'a [u8]> {
        self.take(n.checked_mul(1 << shift(kind))?)
    }

    /// Length, type and bytes of a typed vector.
    pub fn vector(&mut self) -> Option<(usize, u8, &'a [u8])> {
        let (n, kind) = self.size()?;
        Some((n, kind, self.values(n, kind)?))
    }
}

/// `bcf_fmt_array1`: text of the only value of a sample.
pub fn format_one(out: &mut Vec<u8>, kind: u8, data: &[u8]) {
    match kind {
        CHAR => {
            let c = data.first().copied().unwrap_or(0);
            // Zero terminates a BCF string, even in a one-byte field.
            if c != 0 {
                out.push(if c == CHAR { b'.' } else { c });
            }
        }
        FLOAT => match bits_at(data) {
            FLOAT_VECTOR_END => {}
            FLOAT_MISSING => out.push(b'.'),
            bits => write_float(out, f32::from_bits(bits)),
        },
        _ => match int_at(data, kind) {
            VECTOR_END => {}
            MISSING => out.push(b'.'),
            x => write_int(out, i64::from(x)),
        },
    }
}

/// `bcf_fmt_array`: text of `n` values.
pub fn format_many(out: &mut Vec<u8>, n: usize, kind: u8, data: &[u8]) {
    if n == 0 {
        out.push(b'.');
        return;
    }
    match kind {
        CHAR => {
            let end = data.iter().position(|c| *c == 0).unwrap_or(data.len());
            out.extend_from_slice(&data[..end]);
        }
        FLOAT => {
            for (i, value) in data.chunks_exact(4).take(n).enumerate() {
                let bits = bits_at(value);
                if bits == FLOAT_VECTOR_END {
                    break;
                }
                if i > 0 {
                    out.push(b',');
                }
                if bits == FLOAT_MISSING {
                    out.push(b'.');
                } else {
                    write_float(out, f32::from_bits(bits));
                }
            }
        }
        // One loop for each size.
        INT8 => format_ints(out, data.chunks_exact(1).take(n).map(|x| int_at(x, INT8))),
        INT16 => format_ints(out, data.chunks_exact(2).take(n).map(|x| int_at(x, INT16))),
        _ => {
            let values = data.chunks_exact(1 << shift(kind)).take(n);
            format_ints(out, values.map(|x| int_at(x, kind)));
        }
    }
}

fn format_ints(out: &mut Vec<u8>, values: impl Iterator<Item = i32>) {
    let values = values.take_while(|x| *x != VECTOR_END);
    for (i, x) in values.enumerate() {
        if i > 0 {
            out.push(b',');
        }
        if x == MISSING {
            out.push(b'.');
        } else {
            write_int(out, i64::from(x));
        }
    }
}
