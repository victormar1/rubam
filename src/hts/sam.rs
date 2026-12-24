//! SAM text: one line to a record and back, as `sam_parse1` and `sam_format1`.

use super::{
    bam::{consumes, Header, Record, FUNMAP},
    index::reg2bin,
    log::{error, warning},
    vcf::quoted_within,
};
use std::io;

pub const CIGAR_CHARS: &[u8; 16] = b"MIDNSHP=XB??????";
pub const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// 4-bit code of each letter (`seq_nt16_table`).
pub const BASE_CODES: [u8; 256] = base_codes();
/// The two letters of each packed byte.
const BASE_PAIRS: [[u8; 2]; 256] = base_pairs();

/// `HTS_POS_MAX`.
const POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

const fn base_codes() -> [u8; 256] {
    let mut table = [15; 256];
    let mut code = 0;
    while code < 16 {
        let letter = BASES[code as usize];
        table[letter as usize] = code;
        table[letter.to_ascii_lowercase() as usize] = code;
        code += 1;
    }
    let mut i = 0;
    while i < 4 {
        table[b'0' as usize + i] = 1 << i;
        i += 1;
    }
    table[b'U' as usize] = 8;
    table[b'u' as usize] = 8;
    table
}

const fn base_pairs() -> [[u8; 2]; 256] {
    let mut table = [[0; 2]; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = [BASES[i >> 4], BASES[i & 15]];
        i += 1;
    }
    table
}

fn invalid(reason: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason.into())
}

fn malformed() -> io::Error {
    invalid("malformed SAM line")
}

/// Appends the letters of a packed sequence.
pub fn unpack_bases(packed: &[u8], length: usize, out: &mut Vec<u8>) {
    let start = out.len();
    out.resize(start + length.next_multiple_of(2), 0);
    for (pair, &byte) in out[start..].chunks_exact_mut(2).zip(packed) {
        pair.copy_from_slice(&BASE_PAIRS[usize::from(byte)]);
    }
    out.truncate(start + length);
}

/// Appends the letters of the reverse complement. The code of a base is that of
/// its complement with the bits in the other order.
pub fn unpack_complement(packed: &[u8], length: usize, out: &mut Vec<u8>) {
    let start = out.len();
    out.resize(start + 2 * packed.len(), 0);
    let pairs = out[start..].chunks_exact_mut(2);
    for (pair, byte) in pairs.zip(packed.iter().rev()) {
        pair.copy_from_slice(&BASE_PAIRS[usize::from(byte.reverse_bits())]);
    }
    // The second half of the last byte is not a base.
    out.drain(start..start + length % 2);
}

/// The packed byte of each pair of letters. Only a few lines of this table are
/// in use for real sequences.
static PACKED_PAIRS: [u8; 1 << 16] = {
    let mut table = [0; 1 << 16];
    let mut i = 0;
    while i < table.len() {
        let [first, second] = (i as u16).to_le_bytes();
        table[i] = BASE_CODES[first as usize] << 4 | BASE_CODES[second as usize];
        i += 1;
    }
    table
};

/// Appends the letters, two bases per byte.
pub fn pack_bases(letters: &[u8], out: &mut Vec<u8>) {
    let (pairs, last) = letters.as_chunks::<2>();
    out.extend(
        pairs
            .iter()
            .map(|pair| PACKED_PAIRS[usize::from(u16::from_le_bytes(*pair))]),
    );
    out.extend(last.iter().map(|&c| BASE_CODES[usize::from(c)] << 4));
}

pub fn cigar_code(letter: u8) -> Option<u32> {
    let code = CIGAR_CHARS[..10].iter().position(|&c| c == letter)?;
    Some(code as u32)
}

/// Size of the field at the start of `text`: up to a tab, or to a zero as in a C
/// string. Fields are short: eight bytes at a time are faster than a general
/// search.
fn field_size(text: &[u8]) -> usize {
    const ONES: u64 = u64::from_le_bytes([1; 8]);
    // The lowest bit that is set is that of the first zero byte.
    let zeros = |word: u64| word.wrapping_sub(ONES) & !word & (ONES << 7);
    let (words, rest) = text.as_chunks::<8>();
    for (i, word) in words.iter().enumerate() {
        let word = u64::from_le_bytes(*word);
        let ends = zeros(word) | zeros(word ^ (ONES * b'\t' as u64));
        if ends != 0 {
            return 8 * i + ends.trailing_zeros() as usize / 8;
        }
    }
    let at = rest.iter().position(|&c| matches!(c, 0 | b'\t'));
    8 * words.len() + at.unwrap_or(rest.len())
}

/// Position in a line. Reads past the end give zero, like a C string.
struct Cursor<'a> {
    line: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn peek(&self) -> u8 {
        self.line.get(self.at).copied().unwrap_or(0)
    }

    /// Text up to the next tab, which must exist and is consumed.
    fn token(&mut self) -> io::Result<&'a [u8]> {
        let rest = self.line.get(self.at..).unwrap_or_default();
        let size = field_size(rest);
        if rest.get(size) != Some(&b'\t') {
            return Err(malformed());
        }
        self.at += size + 1;
        Ok(&rest[..size])
    }

    fn tab(&mut self) -> io::Result<()> {
        if self.peek() != b'\t' {
            return Err(malformed());
        }
        self.at += 1;
        Ok(())
    }

    /// `hts_str2uint` with that largest value.
    fn unsigned(&mut self, limit: u64, overflow: &mut bool) -> u64 {
        if self.peek() == b'+' {
            self.at += 1;
        }
        self.digits(limit, overflow)
    }

    /// `hts_str2int` for a number of that many bits.
    fn signed(&mut self, bits: u32, overflow: &mut bool) -> i64 {
        let limit = (1u64 << (bits - 1)) - 1;
        match self.peek() {
            b'-' => {
                self.at += 1;
                (self.digits(limit + 1, overflow) as i64).wrapping_neg()
            }
            b'+' => {
                self.at += 1;
                self.digits(limit, overflow) as i64
            }
            _ => self.digits(limit, overflow) as i64,
        }
    }

    fn digits(&mut self, limit: u64, overflow: &mut bool) -> u64 {
        let start = self.at;
        let mut n = 0u64;
        while let digit @ b'0'..=b'9' = self.peek() {
            n = n.wrapping_mul(10).wrapping_add(u64::from(digit - b'0'));
            self.at += 1;
        }
        // No number of that size is over 64 bits.
        if self.at - start < 20 && n <= limit {
            return n;
        }
        self.at = start;
        n = 0;
        while let digit @ b'0'..=b'9' = self.peek() {
            let next = n
                .checked_mul(10)
                .and_then(|n| n.checked_add(u64::from(digit - b'0')))
                .filter(|&n| n <= limit);
            self.at += 1;
            match next {
                Some(next) => n = next,
                None => {
                    *overflow = true;
                    while self.peek().is_ascii_digit() {
                        self.at += 1;
                    }
                    return limit;
                }
            }
        }
        n
    }

    /// `strtod`, without hexadecimal numbers.
    fn float(&mut self) -> f64 {
        let rest = self.line.get(self.at..).unwrap_or_default();
        let (value, size) = parse_float(rest);
        self.at += size;
        value
    }

    /// C compares signed characters: a byte over 127 is below a tab.
    fn over_tab(&self) -> bool {
        self.peek() as i8 > b'\t' as i8
    }
}

/// Number at the start of a text and the bytes it takes, 0 if there is none.
fn parse_float(text: &[u8]) -> (f64, usize) {
    let space = |c: &u8| c.is_ascii_whitespace() || *c == 0x0b;
    let start = text.iter().take_while(|c| space(c)).count();
    let mut at = start;
    let negative = text.get(at) == Some(&b'-');
    if matches!(text.get(at), Some(b'+' | b'-')) {
        at += 1;
    }
    let starts = |at: usize, word: &[u8]| {
        text.get(at..at + word.len())
            .is_some_and(|t| t.eq_ignore_ascii_case(word))
    };
    let sign = |v: f64| if negative { -v } else { v };
    for (word, value) in [
        (&b"infinity"[..], f64::INFINITY),
        (b"inf", f64::INFINITY),
        (b"nan", f64::NAN),
    ] {
        if starts(at, word) {
            return (sign(value), at + word.len());
        }
    }
    let digits = |at: usize| {
        text[at.min(text.len())..]
            .iter()
            .take_while(|c| c.is_ascii_digit())
            .count()
    };
    let whole = digits(at);
    let mut end = at + whole;
    let mut count = whole;
    if text.get(end) == Some(&b'.') {
        let fraction = digits(end + 1);
        count += fraction;
        if count > 0 {
            end += 1 + fraction;
        }
    }
    if count == 0 {
        return (0.0, 0);
    }
    if matches!(text.get(end), Some(b'e' | b'E')) {
        let sign = usize::from(matches!(text.get(end + 1), Some(b'+' | b'-')));
        let exponent = digits(end + 1 + sign);
        if exponent > 0 {
            end += 1 + sign + exponent;
        }
    }
    let number = std::str::from_utf8(&text[start..end]).unwrap_or_default();
    (number.parse().unwrap_or(0.0), end)
}

/// Flags in decimal, in hexadecimal after `0x` or in octal after `0`.
fn parse_flag(p: &mut Cursor<'_>, overflow: &mut bool) -> u16 {
    let limit = u64::from(u16::MAX);
    match p.peek() {
        b'1'..=b'9' => p.unsigned(limit, overflow) as u16,
        b'0' => {
            let rest = &p.line[p.at..];
            let hexadecimal = matches!(rest.get(1), Some(b'x' | b'X'))
                && rest.get(2).is_some_and(u8::is_ascii_hexdigit);
            let (prefix, base) = if hexadecimal { (2, 16) } else { (0, 8) };
            let mut value = 0u64;
            let mut size = prefix;
            for digit in rest[prefix..]
                .iter()
                .map_while(|&c| char::from(c).to_digit(base))
            {
                value = value
                    .saturating_mul(u64::from(base))
                    .saturating_add(u64::from(digit));
                size += 1;
            }
            p.at += size;
            if value > limit {
                *overflow = true;
            }
            value.min(limit) as u16
        }
        _ => 0,
    }
}

/// Functions of htslib that report wrong lines.
const LINE: &str = "sam_parse1";
const AUX: &str = "aux_parse";
const ARRAY: &str = "sam_parse_B_vals_r";

/// An error, once it is reported.
fn refused(context: &str, reason: impl Into<String>) -> io::Error {
    let reason = reason.into();
    error!(context, "{reason}");
    invalid(reason)
}

/// Number of a reference, or -1.
fn find_reference(header: &Header, name: &[u8], what: &str) -> io::Result<i32> {
    if let Some(tid) = header.tid(name)? {
        return Ok(tid);
    }
    let name = quoted_within(40, name, '"');
    warning!(LINE, "unrecognized {what} name {name}; treated as unmapped");
    Ok(-1)
}

/// Reports an operation, at the start of `text`, whose length has `digits`.
#[cold]
fn wrong_cigar(text: &[u8], digits: usize, long: bool, before: u32) -> io::Error {
    let end = text.iter().position(|c| *c == b'\t').unwrap_or(text.len());
    let is_letter = |c: &u8| !c.is_ascii_digit();
    if before == 0 && !text[..end].iter().any(is_letter) {
        return refused("read_ncigar", "No CIGAR operations");
    }
    let (at, context) = (before + 1, "parse_cigar");
    if digits == 0 {
        let text = String::from_utf8_lossy(text);
        return refused(
            context,
            format!("CIGAR length invalid at position {at} ({text})"),
        );
    }
    if long {
        let text = String::from_utf8_lossy(&text[..text.len().min(digits + 1)]);
        return refused(
            context,
            format!("CIGAR length too long at position {at} ({text})"),
        );
    }
    refused(context, "Unrecognized CIGAR operator")
}

/// Reads a line, without its end of line, in place of the record.
///
/// As htslib, an unknown reference name leaves the read unmapped. The name is
/// found faster if it is that of the reference the record already has.
pub fn parse_line(line: &[u8], header: &Header, record: &mut Record) -> io::Result<()> {
    // The end of a text in C, which can only be there once.
    let line = match line {
        [.., b'\t' | 0, 0] => return Err(refused(AUX, "Incomplete aux field")),
        [text @ .., 0] => text,
        line => line,
    };
    let mut p = Cursor { line, at: 0 };
    let mut overflow = false;
    let last = record.tid;
    let mut data = std::mem::take(&mut record.data);
    data.clear();
    data.reserve(line.len());
    *record = Record {
        data,
        ..Record::default()
    };

    let name = p.token()?;
    if name.is_empty() {
        warning!(LINE, "empty query name");
    }
    let size = u8::try_from(name.len() + 1);
    record.l_qname = size.map_err(|_| refused(LINE, "query name too long"))?;
    record.data.extend_from_slice(name);
    record.data.push(0);

    record.flag = parse_flag(&mut p, &mut overflow);
    p.tab()?;

    let name = p.token()?;
    if name != b"*" {
        if header.names.is_empty() {
            return Err(refused(LINE, "no SQ lines present in the header"));
        }
        let same = usize::try_from(last).is_ok_and(|tid| {
            let last = header.names.get(tid);
            last.is_some_and(|last| last == name)
        });
        record.tid = if same {
            last
        } else {
            find_reference(header, name, "reference")?
        };
    }
    let position = (1 << 62) - 1;
    record.pos = p.unsigned(position, &mut overflow) as i64 - 1;
    p.tab()?;
    if record.pos < 0 && record.tid >= 0 {
        warning!(
            LINE,
            "mapped query cannot have zero coordinate; treated as unmapped"
        );
        record.tid = -1;
    }
    if record.tid < 0 {
        record.flag |= FUNMAP;
    }
    record.mapq = p.unsigned(u64::from(u8::MAX), &mut overflow) as u8;
    p.tab()?;

    let mut query = 0;
    let mut reference = 0;
    if p.peek() == b'*' {
        if record.flag & FUNMAP == 0 {
            warning!(LINE, "mapped query must have a CIGAR; treated as unmapped");
        }
        record.flag |= FUNMAP;
        p.token()?;
    } else {
        loop {
            let from = p.at;
            let mut long = false;
            let length = p.digits((1 << 28) - 1, &mut long) as u32;
            let op = cigar_code(p.peek());
            let (Some(op), true, false) = (op, p.at > from, long) else {
                return Err(wrong_cigar(
                    &p.line[from..],
                    p.at - from,
                    long,
                    record.n_cigar,
                ));
            };
            p.at += 1;
            let (in_query, in_reference) = consumes(op);
            query += if in_query { i64::from(length) } else { 0 };
            reference += if in_reference { i64::from(length) } else { 0 };
            record
                .data
                .extend_from_slice(&(length << 4 | op).to_le_bytes());
            record.n_cigar += 1;
            if matches!(p.peek(), b'\t' | 0) {
                break;
            }
        }
        p.tab()?;
    }
    let span = if record.flag & FUNMAP == 0 {
        reference.max(1)
    } else {
        1
    };
    if POS_MAX - span <= record.pos {
        return Err(refused(LINE, "read ends beyond highest supported position"));
    }
    record.bin = reg2bin(record.pos, record.pos + span, 14, 5) as u16;

    record.mtid = match p.token()? {
        b"=" => record.tid,
        b"*" => -1,
        name => find_reference(header, name, "mate reference")?,
    };
    record.mpos = p.unsigned(position, &mut overflow) as i64 - 1;
    p.tab()?;
    if record.mpos < 0 && record.mtid >= 0 {
        warning!(
            LINE,
            "mapped mate cannot have zero coordinate; treated as unmapped"
        );
        record.mtid = -1;
    }
    record.isize = p.signed(63, &mut overflow);
    p.tab()?;
    if overflow {
        return Err(refused(LINE, "number outside allowed range"));
    }

    let bases = p.token()?;
    let bases = if bases == b"*" { b"" } else { bases };
    let size = i32::try_from(bases.len());
    record.l_seq = size.map_err(|_| refused(LINE, "read sequence is too long"))?;
    if p.line[..p.at - 1].last() != Some(&b'*')
        && record.n_cigar > 0
        && query != i64::from(record.l_seq)
    {
        let reason = "CIGAR and query sequence are of different length";
        return Err(refused(LINE, reason));
    }
    pack_bases(bases, &mut record.data);

    let rest = line.get(p.at..).unwrap_or_default();
    if rest.first() == Some(&b'*') && matches!(rest.get(1), None | Some(b'\t')) {
        record.data.extend(std::iter::repeat_n(0xff, bases.len()));
        p.at += 2;
    } else {
        let qualities = rest
            .get(..bases.len())
            .filter(|_| matches!(rest.get(bases.len()), None | Some(b'\t')))
            .ok_or_else(|| refused(LINE, "SEQ and QUAL are of different length"))?;
        let start = record.data.len();
        record
            .data
            .extend(qualities.iter().map(|q| q.wrapping_sub(33)));
        if record.data[start..].iter().fold(0, |all, q| all | q) & 0x80 != 0 {
            return Err(refused(LINE, "invalid QUAL character"));
        }
        p.at += bases.len() + 1;
    }
    parse_aux(&mut p, &mut record.data)?;
    if record.restore_long_cigar()? {
        record.update_bin();
    }
    Ok(())
}

fn parse_aux(p: &mut Cursor<'_>, out: &mut Vec<u8>) -> io::Result<()> {
    let mut overflow = false;
    while p.at < p.line.len() {
        let rest = &p.line[p.at..];
        if rest.len() < 5 {
            return Err(refused(AUX, "Incomplete aux field"));
        }
        if rest[..2].iter().any(|&c| (c as i8) < b'!' as i8) {
            return Err(refused(AUX, "invalid aux tag id"));
        }
        out.extend_from_slice(&rest[..2]);
        let kind = rest[3];
        p.at += 5;
        if !matches!(kind, b'Z' | b'H') && !p.over_tab() {
            return Err(refused(AUX, "incomplete aux field"));
        }
        match kind {
            b'A' | b'a' | b'c' | b'C' => {
                out.extend_from_slice(&[b'A', p.peek()]);
                p.at += 1;
            }
            b'i' | b'I' if p.peek() == b'-' => match p.signed(32, &mut overflow) {
                // The sign alone chooses the type.
                0 => out.extend_from_slice(&[b'c', 0]),
                value => push_int_tag(value, out),
            },
            b'i' | b'I' => {
                let value = p.unsigned(u64::from(u32::MAX), &mut overflow);
                push_int_tag(value as i64, out);
            }
            b'f' => {
                out.push(b'f');
                out.extend_from_slice(&(p.float() as f32).to_le_bytes());
            }
            b'd' => {
                out.push(b'd');
                out.extend(p.float().to_le_bytes());
            }
            b'Z' | b'H' => {
                let text = p.line.get(p.at..).unwrap_or_default();
                let size = field_size(text);
                if kind == b'H' && !size.is_multiple_of(2) {
                    return Err(refused(
                        AUX,
                        "hex field does not have an even number of digits",
                    ));
                }
                out.push(kind);
                out.extend_from_slice(&text[..size]);
                out.push(0);
                p.at += size;
            }
            b'B' => {
                let kind = p.peek();
                p.at += 1;
                if !matches!(p.peek(), 0 | b',' | b'\t') {
                    return Err(refused(AUX, "B aux field type not followed by ','"));
                }
                parse_array(kind, p, out)?;
            }
            _ => {
                return Err(refused(
                    AUX,
                    format!("unrecognized type '{}'", char::from(kind)),
                ));
            }
        }
        while p.over_tab() {
            p.at += 1;
        }
        p.at += 1;
    }
    if overflow {
        return Err(refused(AUX, "numeric value out of allowed range"));
    }
    Ok(())
}

/// Type and value of an integer tag, in the smallest type that holds it.
pub fn push_int_tag(value: i64, out: &mut Vec<u8>) {
    if let Ok(v) = u8::try_from(value) {
        out.extend_from_slice(&[b'C', v]);
    } else if let Ok(v) = u16::try_from(value) {
        out.push(b'S');
        out.extend_from_slice(&v.to_le_bytes());
    } else if value > 0 {
        out.push(b'I');
        out.extend_from_slice(&(value as u32).to_le_bytes());
    } else if let Ok(v) = i8::try_from(value) {
        out.extend_from_slice(&[b'c', v as u8]);
    } else if let Ok(v) = i16::try_from(value) {
        out.push(b's');
        out.extend_from_slice(&v.to_le_bytes());
    } else {
        out.push(b'i');
        out.extend_from_slice(&(value as i32).to_le_bytes());
    }
}

/// Values of a `B` tag. When one is out of the range of the declared type, all
/// are read again in the smallest type that holds them.
fn parse_array(mut kind: u8, p: &mut Cursor<'_>, out: &mut Vec<u8>) -> io::Result<()> {
    let first = p.at;
    let start = out.len();
    for _ in 0..2 {
        p.at = first;
        out.truncate(start);
        if !matches!(kind, b'A' | b'c' | b'C' | b's' | b'S' | b'i' | b'I' | b'f') {
            return Err(refused(
                ARRAY,
                format!("Unrecognized type B:{}", char::from(kind)),
            ));
        }
        out.extend([b'B', kind, 0, 0, 0, 0]);
        let mut overflow = false;
        let mut count = 0u32;
        while kind != b'A' && p.peek() == b',' {
            p.at += 1;
            count += 1;
            match kind {
                b'c' => out.push(p.signed(8, &mut overflow) as u8),
                b's' => out.extend((p.signed(16, &mut overflow) as i16).to_le_bytes()),
                b'i' => out.extend((p.signed(32, &mut overflow) as i32).to_le_bytes()),
                b'f' => out.extend((p.float() as f32).to_le_bytes()),
                _ if p.peek() == b'-' => {
                    overflow = true;
                    skip_to_comma(p);
                }
                b'C' => out.push(p.unsigned(0xff, &mut overflow) as u8),
                b'S' => out.extend((p.unsigned(0xffff, &mut overflow) as u16).to_le_bytes()),
                _ => {
                    let value = p.unsigned(u64::from(u32::MAX), &mut overflow);
                    out.extend((value as u32).to_le_bytes());
                }
            }
        }
        if !matches!(p.peek(), b'\t' | 0) {
            return Err(refused(ARRAY, format!("Malformed B:{}", char::from(kind))));
        }
        out[start + 2..start + 6].copy_from_slice(&count.to_le_bytes());
        if !overflow {
            return Ok(());
        }
        let end = p.at;
        p.at = first;
        overflow = false;
        let (mut low, mut high) = (0i64, 0i64);
        while p.at < end {
            p.at += 1;
            let value = p.signed(64, &mut overflow);
            low = low.min(value);
            high = high.max(value);
            skip_to_comma(p);
        }
        kind = match (low, high) {
            _ if overflow => return Err(out_of_range()),
            (-128..=-1, ..=127) => b'c',
            (-32768..=-1, ..=32767) => b's',
            (-0x8000_0000..=-1, ..=0x7fff_ffff) => b'i',
            (0, ..=0xfe) => b'C',
            (0, ..=0xffff) => b'S',
            (0, ..=0xffff_ffff) => b'I',
            _ => return Err(out_of_range()),
        };
    }
    Err(refused(
        ARRAY,
        format!("Malformed data in B:{} array", char::from(kind)),
    ))
}

fn out_of_range() -> io::Error {
    refused(ARRAY, "Numeric value in B array out of allowed range")
}

fn skip_to_comma(p: &mut Cursor<'_>) {
    while p.over_tab() && p.peek() != b',' {
        p.at += 1;
    }
}

/// Appends a record as a SAM line, without the end of line.
pub fn format_line(record: &Record, header: &Header, out: &mut Vec<u8>) -> io::Result<()> {
    if record.l_qname == 0 {
        return Err(invalid("record without a name"));
    }
    let reference = |tid: i32| -> io::Result<&[u8]> {
        header
            .names
            .get(tid as usize)
            .map(Vec::as_slice)
            .ok_or_else(|| invalid(format!("reference {tid} is not in the header")))
    };
    let length = record.l_seq as usize;
    out.reserve(record.data.len() * 2 + 64);
    out.extend_from_slice(record.qname());
    out.push(b'\t');
    push_int(out, i64::from(record.flag));
    out.push(b'\t');
    if record.tid >= 0 {
        out.extend_from_slice(reference(record.tid)?);
    } else {
        out.push(b'*');
    }
    out.push(b'\t');
    push_int(out, record.pos.wrapping_add(1));
    out.push(b'\t');
    push_int(out, i64::from(record.mapq));
    out.push(b'\t');
    push_cigar(out, record);
    out.push(b'\t');
    if record.mtid < 0 {
        out.push(b'*');
    } else if record.mtid == record.tid {
        out.push(b'=');
    } else {
        out.extend_from_slice(reference(record.mtid)?);
    }
    out.push(b'\t');
    push_int(out, record.mpos.wrapping_add(1));
    out.push(b'\t');
    push_int(out, record.isize);
    out.push(b'\t');
    if length == 0 {
        out.extend_from_slice(b"*\t*");
    } else {
        unpack_bases(record.packed_seq(), length, out);
        out.push(b'\t');
        let qualities = record.qual();
        if qualities[0] == 0xff {
            out.push(b'*');
        } else {
            out.extend(qualities.iter().map(|q| q.wrapping_add(33)));
        }
    }
    let mut aux = record.aux();
    while aux.len() >= 4 {
        out.push(b'\t');
        let size = format_tag(aux, out).ok_or_else(|| {
            invalid(format!(
                "Corrupted aux data for read {} flag {}",
                String::from_utf8_lossy(record.qname()),
                record.flag
            ))
        })?;
        aux = &aux[size..];
    }
    Ok(())
}

/// The CIGAR as text, `*` if there is none.
pub fn push_cigar(out: &mut Vec<u8>, record: &Record) {
    if record.n_cigar == 0 {
        out.push(b'*');
    }
    for op in record.cigar() {
        push_int(out, i64::from(op >> 4));
        out.push(CIGAR_CHARS[(op & 0xf) as usize]);
    }
}

/// Appends the first tag of `aux` as `NM:i:5` and gives its size. None if its
/// value does not fit in `aux` or its type is unknown.
pub fn format_tag(aux: &[u8], out: &mut Vec<u8>) -> Option<usize> {
    let kind = *aux.get(2)?;
    let value = &aux[3..];
    let size = 3 + super::bam::aux_size(kind, value)?;
    out.extend_from_slice(&aux[..2]);
    out.push(b':');
    match kind {
        b'A' => out.extend([b'A', b':', value[0]]),
        b'f' => {
            out.extend_from_slice(b"f:");
            let v = f32::from_le_bytes([value[0], value[1], value[2], value[3]]);
            push_g(out, f64::from(v));
        }
        b'd' => {
            out.extend_from_slice(b"d:");
            push_g(out, f64::from_le_bytes(value[..8].try_into().ok()?));
        }
        b'Z' | b'H' => {
            out.extend([kind, b':']);
            out.extend_from_slice(&aux[3..size - 1]);
        }
        b'B' => {
            let element = value[0];
            let width = match element {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            out.extend([b'B', b':', element]);
            for item in aux[8..size].chunks_exact(width) {
                out.push(b',');
                if element == b'f' {
                    let v = f32::from_le_bytes([item[0], item[1], item[2], item[3]]);
                    push_float(out, f64::from(v));
                } else {
                    push_int(out, int_value(element, item)?);
                }
            }
        }
        _ => {
            out.extend_from_slice(b"i:");
            push_int(out, int_value(kind, value)?);
        }
    }
    Some(size)
}

/// Value of an integer of that type at the start of `value`.
pub fn int_value(kind: u8, value: &[u8]) -> Option<i64> {
    Some(match (kind, value) {
        (b'c', [a, ..]) => i64::from(*a as i8),
        (b'C', [a, ..]) => i64::from(*a),
        (b's', [a, b, ..]) => i64::from(i16::from_le_bytes([*a, *b])),
        (b'S', [a, b, ..]) => i64::from(u16::from_le_bytes([*a, *b])),
        (b'i', [a, b, c, d, ..]) => i64::from(i32::from_le_bytes([*a, *b, *c, *d])),
        (b'I', [a, b, c, d, ..]) => i64::from(u32::from_le_bytes([*a, *b, *c, *d])),
        _ => return None,
    })
}

pub fn push_int(out: &mut Vec<u8>, value: i64) {
    let mut buffer = [0u8; 20];
    let mut at = buffer.len();
    let mut rest = value.unsigned_abs();
    loop {
        at -= 1;
        buffer[at] = b'0' + (rest % 10) as u8;
        rest /= 10;
        if rest == 0 {
            break;
        }
    }
    if value < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&buffer[at..]);
}

/// `%g`: six significant digits.
pub fn push_g(out: &mut Vec<u8>, value: f64) {
    if value.is_sign_negative() {
        out.push(b'-');
    }
    let value = value.abs();
    if value == 0.0 || !value.is_finite() {
        let word: &[u8] = if value == 0.0 {
            b"0"
        } else if value.is_nan() {
            b"nan"
        } else {
            b"inf"
        };
        return out.extend_from_slice(word);
    }
    let text = format!("{value:.5e}");
    let (mantissa, exponent) = text.split_once('e').unwrap_or((&text, "0"));
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let digits: Vec<u8> = mantissa.bytes().filter(|&c| c != b'.').collect();
    let kept = digits.iter().rposition(|&c| c != b'0').map_or(1, |i| i + 1);
    let digits = &digits[..kept];
    if (-4..6).contains(&exponent) {
        push_fixed(out, digits, exponent);
        return;
    }
    out.push(digits[0]);
    if digits.len() > 1 {
        out.push(b'.');
        out.extend_from_slice(&digits[1..]);
    }
    out.push(b'e');
    out.push(if exponent < 0 { b'-' } else { b'+' });
    if exponent.abs() < 10 {
        out.push(b'0');
    }
    push_int(out, i64::from(exponent.abs()));
}

/// Digits without their trailing zeros, the first one worth `10^exponent`.
fn push_fixed(out: &mut Vec<u8>, digits: &[u8], exponent: i32) {
    if exponent < 0 {
        out.extend_from_slice(b"0.");
        out.extend(std::iter::repeat_n(b'0', (-exponent - 1) as usize));
        out.extend_from_slice(digits);
        return;
    }
    let whole = exponent as usize + 1;
    if digits.len() <= whole {
        out.extend_from_slice(digits);
        out.extend(std::iter::repeat_n(b'0', whole - digits.len()));
    } else {
        out.extend_from_slice(&digits[..whole]);
        out.push(b'.');
        out.extend_from_slice(&digits[whole..]);
    }
}

/// `kputd`: as `%g`, with the rounding of a product by a power of ten.
pub fn push_float(out: &mut Vec<u8>, value: f64) {
    let size = value.abs();
    if !(0.0001..=999_999.0).contains(&size) {
        return push_g(out, value);
    }
    if value < 0.0 {
        out.push(b'-');
    }
    let mut exponent = 5;
    for (limit, below) in [
        (0.001, -4),
        (0.01, -3),
        (0.1, -2),
        (1.0, -1),
        (10.0, 0),
        (100.0, 1),
        (1000.0, 2),
        (10_000.0, 3),
        (100_000.0, 4),
    ] {
        if size < limit {
            exponent = below;
            break;
        }
    }
    let scale = 10f64.powi(5 - exponent);
    let mut scaled = (size * scale).round_ties_even() as u32;
    if scaled >= 1_000_000 {
        scaled /= 10;
        exponent += 1;
    }
    let mut digits = Vec::with_capacity(6);
    push_int(&mut digits, i64::from(scaled));
    while digits.len() > 1 && digits.last() == Some(&b'0') {
        digits.pop();
    }
    push_fixed(out, &digits, exponent);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header() -> Header {
        Header::new(
            b"@SQ\tSN:chr1\tLN:1000\tAN:one,un\n@SQ\tSN:chr2\tLN:2000\n".to_vec(),
            vec![b"chr1".to_vec(), b"chr2".to_vec()],
            vec![1000, 2000],
        )
    }

    fn round_trip(line: &str) -> Result<String, String> {
        let mut record = Record::default();
        let mut out = Vec::new();
        parse_line(line.as_bytes(), &header(), &mut record).map_err(|e| e.to_string())?;
        format_line(&record, &header(), &mut out).map_err(|e| e.to_string())?;
        Ok(String::from_utf8_lossy(&out).into_owned())
    }

    #[test]
    fn a_line_is_read_and_written_back() {
        for line in [
            "r1\t99\tchr1\t100\t60\t2S3M1D1I\t=\t200\t106\tACGTNA\tIIIII!\tNM:i:-2\tXF:f:0.5\tXB:B:s,-3,4\tXZ:Z:a b\tXH:H:1F\tXA:A:q",
            "r2\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
            "r3\t1\tchr2\t5\t0\t1M\tchr1\t1\t-5\tA\t*\tXI:i:4000000000\tXe:B:I\tXd:d:1e-10",
        ] {
            assert_eq!(round_trip(line).as_deref(), Ok(line));
        }
    }

    #[test]
    fn the_reverse_complement_leaves_out_the_padding() {
        for (letters, expected) in [("ACGTN", "NACGT"), ("RYKMBVDHSW=A", "T=WSDHBVKMRY")] {
            let (mut packed, mut out) = (Vec::new(), Vec::new());
            pack_bases(letters.as_bytes(), &mut packed);
            unpack_complement(&packed, letters.len(), &mut out);
            assert_eq!(String::from_utf8_lossy(&out), expected);
        }
    }

    #[test]
    fn integers_take_the_smallest_type() -> io::Result<()> {
        for (value, kind) in [
            ("0", b'C'),
            ("-0", b'c'),
            ("256", b'S'),
            ("-129", b's'),
            ("65536", b'I'),
            ("-32769", b'i'),
        ] {
            let mut record = Record::default();
            let line = format!("r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXI:i:{value}");
            parse_line(line.as_bytes(), &header(), &mut record)?;
            assert_eq!(record.aux()[2], kind, "{value}");
        }
        Ok(())
    }

    #[test]
    fn values_are_adjusted_as_htslib_does() {
        let line = |tail: &str| format!("r\t0x10\tone\t7\t0\t1M\t*\t0\t0\ta\tI{tail}");
        let expected = |tail: &str| Ok(format!("r\t16\tchr1\t7\t0\t1M\t*\t0\t0\tA\tI{tail}"));
        assert_eq!(round_trip(&line("")), expected(""));
        assert_eq!(
            round_trip(&line("\tXB:B:c,200,-1")),
            expected("\tXB:B:s,200,-1")
        );
        assert_eq!(
            round_trip(&line("\tXB:B:C,255,256")),
            expected("\tXB:B:S,255,256")
        );
        assert_eq!(
            round_trip("r\t0\tchr9\t7\t0\t1M\t*\t0\t0\tA\tI"),
            Ok("r\t4\t*\t7\t0\t1M\t*\t0\t0\tA\tI".into())
        );
        for tail in [
            "\tXI:i:4294967296",
            "\tXB:B:C,x",
            "\tXH:H:123",
            "\tNM:i:",
            "\tN",
        ] {
            assert!(round_trip(&line(tail)).is_err(), "{tail}");
        }
    }

    #[test]
    fn numbers_print_as_c_does() {
        let text = |f: fn(&mut Vec<u8>, f64), v: f64| {
            let mut out = Vec::new();
            f(&mut out, v);
            String::from_utf8_lossy(&out).into_owned()
        };
        for (value, expected) in [
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (100_000.0, "100000"),
            (1_000_000.0, "1e+06"),
            (123_456.7, "123457"),
            (0.0001, "0.0001"),
            (0.000_012_345_67, "1.23457e-05"),
            (-3.25, "-3.25"),
            (9.999_999_9, "10"),
            (1e300, "1e+300"),
            (f64::INFINITY, "inf"),
        ] {
            assert_eq!(text(push_g, value), expected);
            assert_eq!(text(push_float, value), expected);
        }
    }
}
