//! Coordinates of tab-separated records, and their TBI or CSI index.

use super::{
    file::HtsReader,
    index::{csi_settings, Index, IndexKind},
    log::error,
};
use std::{collections::HashMap, io, ops::Range};

pub const GENERIC: i32 = 0;
pub const SAM: i32 = 1;
pub const VCF: i32 = 2;
pub const GAF: i32 = 3;
/// Set when coordinates are 0-based and half-open, as in BED.
pub const UCSC: i32 = 0x10000;

/// Columns are numbered from 1; 0 means that there is none.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Conf {
    pub preset: i32,
    pub sequence: i32,
    pub start: i32,
    pub end: i32,
    pub comment: i32,
    pub skip: i32,
}

impl Conf {
    const fn of(preset: i32, sequence: i32, start: i32, end: i32, comment: u8) -> Self {
        Self {
            preset,
            sequence,
            start,
            end,
            comment: comment as i32,
            skip: 0,
        }
    }

    pub const VCF: Self = Self::of(VCF, 1, 2, 0, b'#');

    /// Configuration and sequence names stored in an index.
    pub fn from_meta(meta: &[u8]) -> Option<(Self, Vec<Vec<u8>>)> {
        let field = |i: usize| -> Option<i32> {
            Some(i32::from_le_bytes(
                meta.get(i * 4..i * 4 + 4)?.try_into().ok()?,
            ))
        };
        let conf = Self {
            preset: field(0)?,
            sequence: field(1)?,
            start: field(2)?,
            end: field(3)?,
            comment: field(4)?,
            skip: field(5)?,
        };
        let size = usize::try_from(field(6)?).ok()?;
        let names = meta.get(28..28 + size)?;
        let mut names: Vec<Vec<u8>> = names.split(|&c| c == 0).map(<[u8]>::to_vec).collect();
        names.pop();
        Some((conf, names))
    }

    pub fn to_meta(self, names: &[Vec<u8>]) -> Vec<u8> {
        let size: usize = names.iter().map(|n| n.len() + 1).sum();
        let mut meta = Vec::with_capacity(28 + size);
        for value in [
            self.preset,
            self.sequence,
            self.start,
            self.end,
            self.comment,
            self.skip,
            size as i32,
        ] {
            meta.extend(value.to_le_bytes());
        }
        for name in names {
            meta.extend_from_slice(name);
            meta.push(0);
        }
        meta
    }
}

/// C `strtoll`: the value and the length read, 0 if there is no number.
pub fn parse_integer(s: &[u8], base: u32) -> (i64, usize) {
    let (value, size, _) = parse_long(s, base);
    (value, size)
}

/// The same, and whether the number is out of range (`ERANGE`).
pub fn parse_long(s: &[u8], base: u32) -> (i64, usize, bool) {
    let mut i = s
        .iter()
        .take_while(|c| c.is_ascii_whitespace() || **c == 0x0b)
        .count();
    let negative = s.get(i) == Some(&b'-');
    if matches!(s.get(i), Some(b'-' | b'+')) {
        i += 1;
    }
    let hexadecimal =
        s.len() > i + 2 && s[i] == b'0' && s[i + 1] | 0x20 == b'x' && s[i + 2].is_ascii_hexdigit();
    let base = match base {
        0 if hexadecimal => {
            i += 2;
            16
        }
        0 if s.get(i) == Some(&b'0') => 8,
        0 => 10,
        base => base,
    };
    let digits = s[i..]
        .iter()
        .take_while(|&&c| (c as char).is_digit(base))
        .count();
    if digits == 0 {
        return (0, 0, false);
    }
    let mut value = Some(0i64);
    for &c in &s[i..i + digits] {
        let digit = i64::from((c as char).to_digit(base).unwrap_or(0));
        value = value.and_then(|value| {
            let value = value.checked_mul(i64::from(base))?;
            if negative {
                value.checked_sub(digit)
            } else {
                value.checked_add(digit)
            }
        });
    }
    let limit = if negative { i64::MIN } else { i64::MAX };
    (value.unwrap_or(limit), i + digits, value.is_none())
}

fn atoll(s: &[u8]) -> i64 {
    parse_integer(s, 10).0
}

/// Whether `SVLEN` measures this symbolic allele on the reference.
pub fn length_on_reference(alt: &[u8]) -> bool {
    alt.len() >= 5
        && matches!(alt[4], b'>' | b':')
        && [&b"<CNV"[..], b"<DEL", b"<DUP", b"<INV"].contains(&&alt[..4])
        && alt.last() == Some(&b'>')
}

fn value_of<'a>(info: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    info.split(|&c| c == b';')
        .find_map(|field| field.strip_prefix(key))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Interval {
    /// Place of the sequence name in the line.
    pub name: Range<usize>,
    pub start: i64,
    pub end: i64,
}

/// Interval of a line, or `None` if it has none, as `tbx_parse1`.
pub fn parse(conf: &Conf, line: &[u8]) -> Option<Interval> {
    let preset = conf.preset & 0xffff;
    let mut name = None;
    let (mut start, mut end) = (-1i64, -1i64);
    let (mut reference, mut structural, mut block) = (0i64, 0i64, 0i64);
    let mut measured = Vec::new();
    let mut gvcf = false;
    let mut length_field = None;
    let mut at = 0;
    for (i, field) in line.split(|&c| c == b'\t').enumerate() {
        let id = i as i32 + 1;
        if preset == GENERIC && id > conf.sequence.max(conf.start).max(conf.end) {
            break;
        }
        let place = at..at + field.len();
        at = place.end + 1;
        if id == conf.sequence {
            name = Some(place);
        } else if id == conf.start {
            if preset == GAF {
                for node in field
                    .get(1..)
                    .unwrap_or_default()
                    .split(|c| b"<>".contains(c))
                {
                    let node = parse_integer(node, 0).0;
                    (start, end) = if start == -1 {
                        (node, node)
                    } else {
                        (start.min(node), end.max(node))
                    };
                }
                continue;
            }
            let (value, read) = parse_integer(field, 0);
            if read == 0 {
                return None;
            }
            start = value;
            if conf.start <= conf.end {
                end = value;
            }
            if conf.preset & UCSC == 0 {
                start -= 1;
            } else if conf.start <= conf.end {
                end += 1;
            }
            start = start.max(0);
            end = end.max(1);
        } else if preset == GENERIC && id == conf.end {
            let (value, read) = parse_integer(field, 0);
            if read == 0 {
                return None;
            }
            end = value;
        } else if preset == SAM && id == 6 {
            let mut length = 0;
            let mut rest = field;
            while !rest.is_empty() {
                let (n, read) = parse_integer(rest, 10);
                let op = rest.get(read).map(u8::to_ascii_uppercase);
                if matches!(op, Some(b'M' | b'D' | b'N')) {
                    length += n;
                }
                rest = rest.get(read + 1..).unwrap_or_default();
            }
            end = start + if length == 0 { 1 } else { length };
        } else if preset == VCF {
            match id {
                4 => {
                    reference = field.len() as i64;
                    if reference > 0 {
                        end = start + reference;
                    }
                }
                5 => {
                    for alt in field.split(|&c| c == b',') {
                        measured.push(length_on_reference(alt));
                        gvcf |= !length_on_reference(alt) && matches!(alt, b"<*>" | b"<NON_REF>");
                    }
                }
                8 => {
                    if let Some(value) =
                        value_of(field, b"END=").filter(|v| v.first() != Some(&b'.'))
                    {
                        let value = parse_integer(value, 0).0;
                        if value > start {
                            end = value;
                        }
                    }
                    if let Some(values) = value_of(field, b"SVLEN=") {
                        for (value, &counts) in values.split(|&c| c == b',').zip(&measured) {
                            structural =
                                structural.max(if counts { atoll(value).abs() } else { 1 });
                        }
                    }
                }
                9 if gvcf => {
                    length_field = field.split(|&c| c == b':').position(|key| key == b"LEN");
                    if length_field.is_none() {
                        break;
                    }
                }
                _ if id > 9 => {
                    if let Some(value) =
                        length_field.and_then(|n| field.split(|&c| c == b':').nth(n))
                    {
                        block = block.max(atoll(value));
                    }
                }
                _ => {}
            }
        }
    }
    if preset == VCF {
        end = end.max(start + reference.max(structural).max(block));
    }
    let name = name?;
    (start >= 0 && end >= 0).then_some(Interval { name, start, end })
}

/// Reports a line that `parse` refuses.
pub fn report(conf: &Conf, line: &[u8]) {
    let preset = match conf.preset & 0xffff {
        SAM => "TBX_SAM",
        VCF => "TBX_VCF",
        GAF => "TBX_GAF",
        _ => "TBX_GENERIC",
    };
    if matches!(line, [0xfe, 0xff, ..] | [0xff, 0xfe, ..]) {
        let problem = "offending line appears to be encoded as UTF-16";
        error!("get_intv", "Failed to parse {preset}: {problem}");
        return;
    }
    let line = String::from_utf8_lossy(line);
    error!(
        "get_intv",
        "Failed to parse {preset}: was wrong -p [type] used?\nThe offending line was: \"{line}\""
    );
}

/// Index of a sorted BGZF table. A `min_shift` of 0 asks for a TBI.
pub fn build(reader: &mut HtsReader, min_shift: u32, conf: &Conf) -> io::Result<Index> {
    const CSI_REACH: u32 = 31;
    let mut names: Vec<Vec<u8>> = Vec::new();
    let mut ids: HashMap<Vec<u8>, i32> = HashMap::new();
    let mut index: Option<Index> = None;
    let mut longest = 0i64;
    let mut line = Vec::new();
    let mut lines = 0i64;
    let mut before = 0;
    let comment = u8::try_from(conf.comment).ok();
    let levels = CSI_REACH.saturating_sub(min_shift).div_ceil(3);
    let create = |offset: u64, longest: i64| {
        if min_shift == 0 {
            return Index::new(IndexKind::Tbi, offset, 14, 5);
        }
        let (shift, levels) = if longest > 0 {
            csi_settings(longest, min_shift, levels)
        } else {
            (
                min_shift,
                match min_shift {
                    0..=9 => 9,
                    10..=24 => 9 - (min_shift - 10) / 3,
                    _ => 4,
                },
            )
        };
        Index::new(IndexKind::Csi, offset, shift, levels)
    };
    while reader.line(&mut line)? {
        lines += 1;
        // An empty line starts with the string terminator in C.
        let commented = line.first().copied().unwrap_or(0) == comment.unwrap_or(0);
        if commented && min_shift > 0 {
            longest = longest.max(declared_length(conf.preset, &line));
        }
        if lines <= i64::from(conf.skip) || commented {
            before = reader.tell();
            continue;
        }
        let index = index.get_or_insert_with(|| create(before, longest));
        let interval = parse(conf, &line).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Failed to parse line {lines}: {}",
                    String::from_utf8_lossy(&line)
                ),
            )
        })?;
        let name = &line[interval.name];
        let tid = match ids.get(name) {
            Some(&tid) => tid,
            None => {
                let tid = names.len() as i32;
                names.push(name.to_vec());
                ids.insert(name.to_vec(), tid);
                tid
            }
        };
        index.push(tid, interval.start, interval.end, reader.tell(), true)?;
    }
    let mut index = index.unwrap_or_else(|| match min_shift {
        0 => create(before, 0),
        _ => Index::new(IndexKind::Csi, before, min_shift, levels),
    });
    index.finish(reader.tell());
    index.meta = conf.to_meta(&names);
    Ok(index)
}

fn declared_length(preset: i32, line: &[u8]) -> i64 {
    let after = |key: &[u8]| {
        line.windows(key.len())
            .position(|w| w == key)
            .map(|i| &line[i + key.len()..])
    };
    match preset {
        SAM if line.starts_with(b"@SQ") => after(b"\tLN:").map_or(0, atoll),
        VCF if line.starts_with(b"##contig") => after(b"length").map_or(0, |rest| {
            let n = rest.iter().take_while(|c| b" =".contains(c)).count();
            atoll(&rest[n..])
        }),
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn span(conf: &Conf, line: &str) -> Option<(i64, i64)> {
        parse(conf, line.as_bytes()).map(|i| (i.start, i.end))
    }

    #[test]
    fn intervals_follow_each_preset() {
        let bed = Conf::of(UCSC, 1, 2, 3, b'#');
        let gff = Conf::of(GENERIC, 1, 4, 5, b'#');
        assert_eq!(span(&bed, "chr1\t10\t20"), Some((10, 20)));
        assert_eq!(span(&bed, "chr1\t10"), Some((10, 11)));
        assert_eq!(span(&gff, "chr1\ta\tb\t10\t20"), Some((9, 20)));
        assert_eq!(span(&bed, "chr1\tx\t20"), None);
        let vcf = |rest: &str| span(&Conf::VCF, &format!("1\t100\t.\t{rest}"));
        assert_eq!(vcf("ACG\tA\t.\t.\tDP=3"), Some((99, 102)));
        assert_eq!(vcf("A\t<DEL>\t.\t.\tEND=200"), Some((99, 200)));
        assert_eq!(vcf("A\tC,<DEL>\t.\t.\tSVLEN=5,-50"), Some((99, 149)));
        assert_eq!(vcf("A\t<*>\t.\t.\t.\tGT:LEN\t0/0:30"), Some((99, 129)));
        assert_eq!(vcf("A\tC\t.\t.\tXEND=200"), Some((99, 100)));
    }

    #[test]
    fn numbers_are_read_like_strtoll() {
        assert_eq!(parse_integer(b" -12x", 0), (-12, 4));
        assert_eq!(parse_integer(b"0x1f", 0), (31, 4));
        assert_eq!(parse_integer(b"010", 0), (8, 3));
        assert_eq!(parse_integer(b"x", 0), (0, 0));
        for (text, value, over) in [
            (&b"9223372036854775807"[..], i64::MAX, false),
            (b"9223372036854775808", i64::MAX, true),
            (b"-9223372036854775808", i64::MIN, false),
            (b"-9223372036854775809", i64::MIN, true),
        ] {
            assert_eq!(parse_long(text, 10), (value, text.len(), over));
        }
    }
}
