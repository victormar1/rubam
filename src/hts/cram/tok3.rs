//! The read name codec of CRAM 3.1: each name is a list of tokens, most of them
//! the same as in an earlier name.

use super::{
    block::{arithmetic, invalid, push_uint7, Take},
    rans,
};
use std::{collections::HashMap, io};

mod kind {
    pub const ALPHA: u8 = 1;
    pub const CHAR: u8 = 2;
    pub const DIGITS_0: u8 = 3;
    pub const WIDTH: u8 = 4;
    pub const SAME_NAME: u8 = 5;
    pub const OTHER_NAME: u8 = 6;
    pub const DIGITS: u8 = 7;
    pub const DELTA: u8 = 8;
    pub const DELTA_0: u8 = 9;
    pub const MATCH: u8 = 10;
    pub const NOTHING: u8 = 11;
    pub const END: u8 = 12;
}

const NEW_TOKEN: u8 = 128;
const COPY: u8 = 64;
const MAX_TOKENS: usize = 128;
const MAX_NAMES: usize = 10_000_000;

fn bad() -> io::Error {
    invalid("bad read name data")
}

/// `number` is a value, a character, or where a text starts. `size` is the size
/// of the text, or of a number with leading zeros.
#[derive(Clone, Copy)]
struct Token {
    kind: u8,
    number: u32,
    size: u32,
}

/// A name already seen: its text, and its tokens.
#[derive(Clone, Copy, Default)]
struct Name {
    text: (usize, usize),
    tokens: (usize, usize),
}

#[derive(Clone, Default)]
struct Stream {
    data: Vec<u8>,
    next: usize,
}

impl Stream {
    #[inline]
    fn byte(&mut self) -> io::Result<u8> {
        let byte = self.data.get(self.next).copied().ok_or_else(bad)?;
        self.next += 1;
        Ok(byte)
    }

    fn number(&mut self) -> io::Result<u32> {
        let bytes = self.data.get(self.next..).and_then(|d| d.first_chunk());
        self.next += 4;
        bytes.map(|b| u32::from_le_bytes(*b)).ok_or_else(bad)
    }
}

type Streams = [Stream; 16];

/// Appends a number, with zeros up to `width`.
fn push_number(out: &mut Vec<u8>, mut number: u32, width: usize) {
    let mut digits = [b'0'; 10];
    let mut start = digits.len();
    while number > 0 || start == digits.len() {
        start -= 1;
        digits[start] = b'0' + (number % 10) as u8;
        number /= 10;
    }
    let size = digits.len() - start;
    out.resize(out.len() + width.saturating_sub(size), b'0');
    out.extend_from_slice(&digits[start..]);
}

/// Decodes a stream of the arithmetic coder, of `most` bytes at most.
fn read_arithmetic(data: &[u8], most: usize) -> io::Result<Vec<u8>> {
    let mut start = data;
    let sized = start.byte()? & rans::NO_SIZE == 0;
    let size = start.uint7()? as usize;
    if !sized || size > most {
        return Err(bad());
    }
    arithmetic(data, size)
}

/// `size` is that of all the names.
fn read_streams(
    mut src: &[u8],
    names: usize,
    size: usize,
    arithmetic: bool,
) -> io::Result<Vec<Streams>> {
    let mut tokens: Vec<Streams> = Vec::new();
    while !src.is_empty() {
        let head = src.byte()?;
        let kind = usize::from(head & 15);
        if head & NEW_TOKEN != 0 {
            if tokens.len() == MAX_TOKENS {
                return Err(bad());
            }
            let mut streams = Streams::default();
            if kind != 0 {
                // The types are left out when all the names match the first.
                let mut types = vec![kind::MATCH; names];
                types[0] = kind as u8;
                streams[0].data = types;
            }
            tokens.push(streams);
        }
        let data = if head & COPY != 0 {
            let token = usize::from(src.byte()?);
            let kind = usize::from(src.byte()? & 15);
            tokens.get(token).ok_or_else(bad)?[kind].data.clone()
        } else {
            let packed = src.uint7()? as usize;
            let data = src.cut(packed)?;
            if arithmetic {
                // Numbers take four bytes.
                read_arithmetic(data, size.max(names * 4))?
            } else {
                rans::decode_nx16(data, None)?
            }
        };
        tokens.last_mut().ok_or_else(bad)?[kind].data = data;
    }
    Ok(tokens)
}

/// Decodes names, each one followed by a zero.
pub fn decode(mut src: &[u8]) -> io::Result<Vec<u8>> {
    let size = src.u32()? as usize;
    let count = src.u32()? as usize;
    let arithmetic = src.byte()? != 0;
    if !(1..=MAX_NAMES).contains(&count) {
        return Err(bad());
    }
    let mut streams = read_streams(src, count, size, arithmetic)?;
    let (first, streams) = streams.split_first_mut().ok_or_else(bad)?;
    let mut out: Vec<u8> = Vec::with_capacity(size.min(1 << 26));
    let mut names: Vec<Name> = Vec::with_capacity(count.min(1 << 20));
    let mut tokens: Vec<Token> = Vec::new();
    while let Ok(kind) = first[0].byte() {
        let distance = first[usize::from(kind & 15)].number()? as usize;
        let same = kind == kind::SAME_NAME;
        let other = names.len().checked_sub(distance).ok_or_else(bad)?;
        let other = match names.get(other) {
            Some(name) => *name,
            None if same => return Err(bad()),
            None => Name::default(),
        };
        if same {
            out.extend_from_within(other.text.0..other.text.1 + 1);
            names.push(Name {
                text: (out.len() - 1 - (other.text.1 - other.text.0), out.len() - 1),
                ..other
            });
        } else {
            let (text, start) = (out.len(), tokens.len());
            for (i, streams) in streams.iter_mut().enumerate() {
                let place = other.tokens.0 + i;
                let before = (place < other.tokens.1).then(|| tokens[place]);
                match read_token(streams, before, &mut out)? {
                    Some(token) => tokens.push(token),
                    None => break,
                }
            }
            names.push(Name {
                text: (text, out.len()),
                tokens: (start, tokens.len()),
            });
            out.push(0);
        }
        if out.len() > size {
            return Err(bad());
        }
    }
    Ok(out)
}

/// Appends a token to the name. None at its end.
#[inline]
fn read_token(
    streams: &mut Streams,
    before: Option<Token>,
    out: &mut Vec<u8>,
) -> io::Result<Option<Token>> {
    let kind = streams[0].byte().unwrap_or(kind::END);
    let token = match kind {
        kind::MATCH => before.ok_or_else(bad)?,
        kind::DELTA | kind::DELTA_0 => {
            let before = before.ok_or_else(bad)?;
            let delta = u32::from(streams[usize::from(kind)].byte()?);
            let kind = if kind == kind::DELTA {
                kind::DIGITS
            } else {
                kind::DIGITS_0
            };
            Token {
                kind,
                number: before.number.wrapping_add(delta),
                ..before
            }
        }
        kind::CHAR => Token {
            kind,
            number: u32::from(streams[usize::from(kind)].byte()?),
            size: 1,
        },
        kind::ALPHA => {
            let stream = &mut streams[usize::from(kind)];
            let rest = stream.data.get(stream.next..).ok_or_else(bad)?;
            let size = rest.iter().position(|&c| c == 0).ok_or_else(bad)?;
            let start = out.len() as u32;
            out.extend_from_slice(&rest[..size]);
            stream.next += size + 1;
            return Ok(Some(Token {
                kind,
                number: start,
                size: size as u32,
            }));
        }
        kind::DIGITS => Token {
            kind,
            number: streams[usize::from(kind)].number()?,
            size: 0,
        },
        kind::DIGITS_0 => Token {
            kind,
            size: u32::from(streams[usize::from(kind::WIDTH)].byte()?),
            number: streams[usize::from(kind)].number()?,
        },
        kind::NOTHING => {
            return Ok(Some(Token {
                kind,
                number: 0,
                size: 0,
            }))
        }
        _ => return Ok(None),
    };
    match token.kind {
        kind::CHAR => out.push(token.number as u8),
        kind::ALPHA => {
            let start = token.number as usize;
            let end = start + token.size as usize;
            let copy = out.len() as u32;
            out.extend_from_within(start..end);
            return Ok(Some(Token {
                number: copy,
                ..token
            }));
        }
        kind::DIGITS => push_number(out, token.number, 0),
        kind::DIGITS_0 => push_number(out, token.number, token.size as usize),
        _ => return Err(bad()),
    }
    Ok(Some(token))
}

/// Encodes names that are each followed by a zero. None if they do not suit
/// this codec.
pub fn encode(names: &[u8]) -> Option<Vec<u8>> {
    let mut streams: Vec<Streams> = vec![Streams::default()];
    let mut seen: HashMap<&[u8], usize> = HashMap::new();
    let mut before: Vec<Token> = Vec::new();
    let mut last: &[u8] = &[];
    let mut count = 0;
    for name in names.strip_suffix(&[0])?.split(|&c| c == 0) {
        if name.iter().any(|c| !(b' '..0x7f).contains(c)) {
            return None;
        }
        let first = &mut streams[0];
        if let Some(place) = seen.insert(name, count) {
            first[0].data.push(kind::SAME_NAME);
            let distance = (count - place) as u32;
            first[usize::from(kind::SAME_NAME)]
                .data
                .extend(distance.to_le_bytes());
            before = tokenize(name, &[]);
        } else {
            first[0].data.push(kind::OTHER_NAME);
            first[usize::from(kind::OTHER_NAME)]
                .data
                .extend(u32::from(count > 0).to_le_bytes());
            let tokens = tokenize(name, &before);
            if tokens.len() + 2 > MAX_TOKENS {
                return None;
            }
            if streams.len() < tokens.len() + 2 {
                streams.resize(tokens.len() + 2, Streams::default());
            }
            for (i, token) in tokens.iter().enumerate() {
                let streams = &mut streams[i + 1];
                write_token(streams, token, name, before.get(i), last);
            }
            streams[tokens.len() + 1][0].data.push(kind::END);
            before = tokens;
        }
        last = name;
        count += 1;
    }
    let mut out = Vec::new();
    out.extend((names.len() as u32).to_le_bytes());
    out.extend((count as u32).to_le_bytes());
    out.push(0);
    for streams in &mut streams {
        let types = &streams[0].data;
        let implied = types.iter().skip(1).all(|&t| t == kind::MATCH);
        if implied && streams[1..].iter().any(|s| !s.data.is_empty()) {
            streams[0].data.clear();
        }
        let mut mark = NEW_TOKEN;
        let used = (0u8..).zip(streams).filter(|(_, s)| !s.data.is_empty());
        for (kind, stream) in used {
            let wide = matches!(kind, kind::DIGITS_0 | kind::DIGITS | 5 | 6);
            let packed = if wide {
                rans::encode_stripes(&stream.data, 4)
            } else {
                rans::encode_nx16(&stream.data)
            };
            out.push(kind | mark);
            push_uint7(&mut out, packed.len() as u32);
            out.extend(packed);
            mark = 0;
        }
    }
    Some(out)
}

fn write_token(
    streams: &mut Streams,
    token: &Token,
    name: &[u8],
    before: Option<&Token>,
    last: &[u8],
) {
    let text = |name: &[u8], token: &Token| {
        let start = token.number as usize;
        name[start..start + token.size as usize].to_vec()
    };
    let before = before.filter(|b| b.kind == token.kind);
    let delta = before
        .filter(|b| b.size == token.size && token.kind != kind::ALPHA)
        .and_then(|b| token.number.checked_sub(b.number));
    let alike = match token.kind {
        kind::ALPHA => before.is_some_and(|b| text(last, b) == text(name, token)),
        _ => delta == Some(0),
    };
    let small = delta.and_then(|d| u8::try_from(d).ok());
    let kind = match (token.kind, small) {
        _ if alike => kind::MATCH,
        (kind::DIGITS, Some(_)) => kind::DELTA,
        (kind::DIGITS_0, Some(_)) => kind::DELTA_0,
        (kind, _) => kind,
    };
    streams[0].data.push(kind);
    let stream = usize::from(kind);
    match (kind, small) {
        (kind::ALPHA, _) => {
            streams[stream].data.extend(text(name, token));
            streams[stream].data.push(0);
        }
        (kind::CHAR, _) => streams[stream].data.push(token.number as u8),
        (kind::DELTA | kind::DELTA_0, Some(delta)) => streams[stream].data.push(delta),
        (kind::DIGITS | kind::DIGITS_0, _) => {
            streams[stream].data.extend(token.number.to_le_bytes());
            if kind == kind::DIGITS_0 {
                streams[usize::from(kind::WIDTH)]
                    .data
                    .push(token.size as u8);
            }
        }
        _ => {}
    }
}

/// Splits a name. A number counts as padded if it is as wide as a padded one
/// that it is compared with.
fn tokenize(name: &[u8], before: &[Token]) -> Vec<Token> {
    let mut tokens = Vec::with_capacity(before.len());
    let mut start = 0;
    while let Some(&c) = name.get(start) {
        let rest = &name[start..];
        let run = |test: fn(&u8) -> bool| rest.iter().take_while(|c| test(c)).count();
        let token = if c.is_ascii_digit() {
            let size = run(u8::is_ascii_digit).min(9);
            let digits = rest[..size].iter();
            let number = digits.fold(0, |n, d| n * 10 + u32::from(d - b'0'));
            let padded = before
                .get(tokens.len())
                .is_some_and(|b| b.kind == kind::DIGITS_0 && b.size as usize == size);
            let fixed = c == b'0' || padded;
            start += size;
            Token {
                kind: if fixed { kind::DIGITS_0 } else { kind::DIGITS },
                number,
                size: if fixed { size as u32 } else { 0 },
            }
        } else {
            let size = if c.is_ascii_alphabetic() {
                run(|c| c.is_ascii_alphabetic() || c.is_ascii_punctuation())
            } else {
                1
            };
            let token = if size == 1 {
                Token {
                    kind: kind::CHAR,
                    number: u32::from(c),
                    size: 1,
                }
            } else {
                Token {
                    kind: kind::ALPHA,
                    number: start as u32,
                    size: size as u32,
                }
            };
            start += size;
            token
        };
        tokens.push(token);
    }
    tokens
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_survive_a_round_trip() -> io::Result<()> {
        let mut names = Vec::new();
        for i in 0..3_000u32 {
            let name = match i % 7 {
                0 => format!("A0:{}:HX:{:04}:{}", i / 100, i, i * 7919 % 100_003),
                1 | 2 => format!("A0:{}:HX:{:04}:{}", i / 90, i - i % 7, i % 11),
                3 => format!("{:09}00{i}", i * 31),
                4 => "*".into(),
                5 => String::new(),
                _ => format!("read/{i}/ccs_{}..{}", i % 13, 4_294_967_295u32 - i),
            };
            names.extend(name.bytes());
            names.push(0);
        }
        let packed = encode(&names).ok_or_else(bad)?;
        assert!(decode(&packed)? == names);
        for i in 0..packed.len().min(300) {
            let mut damaged = packed.clone();
            damaged[i] ^= 0x55;
            let _ = decode(&damaged);
            let _ = decode(&packed[..i]);
        }
        Ok(())
    }
}
