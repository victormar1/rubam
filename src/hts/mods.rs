//! Modified bases of the `MM` and `ML` tags, as `bam_next_basemod` gives them.

use super::{
    bam::{find_aux, Record},
    sam::{int_value, BASE_CODES},
};

const FREVERSE: u16 = 16;
const MAX_KINDS: usize = 256;
/// Largest number of 31 bits.
const LIMIT: u64 = i32::MAX as u64;
/// 4-bit code of the complement of each base.
const COMPLEMENT: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];
const ANY: u8 = 15;

/// One modification of one base on one strand.
pub struct Kind {
    pub canonical: u8,
    /// On the strand opposite to the original read.
    pub opposite: bool,
    /// Letter, or minus the ChEBI number.
    pub code: i32,
}

pub struct BaseMod {
    /// Position in the sequence as stored.
    pub position: usize,
    /// Index of its `Kind`.
    pub kind: usize,
    /// None without an `ML` tag.
    pub quality: Option<u8>,
}

/// The modifications that share a list of positions, such as `C+mh,5,1;`.
struct Group {
    /// Code of the base to count in the stored sequence.
    base: u8,
    kinds: std::ops::Range<usize>,
    /// Bases to skip before each modified one, in the order of the sequence.
    skips: std::vec::IntoIter<i64>,
    left: Option<i64>,
    /// First quality of the next modified base, and the step to the one after.
    quality: Option<(usize, isize)>,
}

fn number(text: &[u8], at: &mut usize) -> Option<i64> {
    let mut n = 0u64;
    while let Some(digit) = text.get(*at).filter(|c| c.is_ascii_digit()) {
        n = n * 10 + u64::from(digit - b'0');
        if n > LIMIT {
            return None;
        }
        *at += 1;
    }
    Some(n as i64)
}

/// Kinds in the order of the tag and modifications from left to right. None if
/// the tags are malformed or do not fit the sequence.
pub fn base_mods(record: &Record) -> Option<(Vec<Kind>, Vec<BaseMod>)> {
    let aux = record.aux();
    let tag = |name: [u8; 2]| find_aux(aux, name).map(|(start, end)| &aux[start + 2..end]);
    let Some(list) = tag(*b"MM").or_else(|| tag(*b"Mm")) else {
        return Some((Vec::new(), Vec::new()));
    };
    let list = list.strip_prefix(b"Z")?.strip_suffix(b"\0")?;
    let length = record.l_seq as usize;
    if let Some(expected) = tag(*b"MN") {
        let expected = int_value(expected[0], &expected[1..]).unwrap_or(0);
        if length != 0 && expected != length as i64 {
            return None;
        }
    }
    let qualities = match tag(*b"ML").or_else(|| tag(*b"Ml")) {
        Some(ml) => Some(ml.strip_prefix(b"BC")?.get(4..)?),
        None => None,
    };
    let reverse = record.flag & FREVERSE != 0;
    let count = |code: u8| {
        if code == ANY {
            length
        } else {
            (0..length).filter(|&i| record.base(i) == code).count()
        }
    };

    let mut kinds = Vec::new();
    let mut groups = Vec::new();
    let mut used = 0usize;
    let mut at = 0;
    let peek = |at: usize| list.get(at).copied().unwrap_or(0);
    while at < list.len() {
        let canonical = match peek(at) {
            b'U' => b'T',
            c @ (b'A' | b'C' | b'G' | b'T' | b'N') => c,
            _ => return None,
        };
        let opposite = match peek(at + 1) {
            b'+' => false,
            b'-' => true,
            _ => return None,
        };
        at += 2;
        let first = kinds.len();
        let mut resume = None;
        if peek(at).is_ascii_digit() {
            let number = number(list, &mut at)?;
            let last = i32::from(list[at - 1]);
            let code = if number == 0 { last } else { -(number as i32) };
            kinds.push((canonical, opposite, code));
            resume = Some(at);
        } else {
            while peek(at).is_ascii_alphabetic() {
                kinds.push((canonical, opposite, i32::from(list[at])));
                at += 1;
            }
            if at == list.len() {
                return None;
            }
        }
        let stride = kinds.len() - first;
        match peek(at) {
            b'.' | b'?' => at += 1,
            b',' | b';' => {}
            _ => return None,
        }

        let code = BASE_CODES[usize::from(canonical)];
        let base = if reverse {
            COMPLEMENT[usize::from(code)]
        } else {
            code
        };
        let mut skips = Vec::new();
        let step;
        if reverse {
            // The list goes from the right end: the skips on the left are the
            // bases it does not count.
            loop {
                if peek(at) == b',' {
                    at += 1;
                }
                if matches!(peek(at), 0 | b';') {
                    break;
                }
                let from = at;
                skips.push(number(list, &mut at)?);
                if at == from {
                    return None;
                }
                resume = Some(at);
            }
            let total: i64 = skips.iter().map(|n| n + 1).sum();
            let rest = count(base) as i64 - total;
            if stride > 0 && rest < 0 {
                return None;
            }
            if !skips.is_empty() {
                skips.push(rest);
                skips.remove(0);
                skips.reverse();
            }
            step = -(stride as isize);
            if qualities.is_none() {
                at = resume.unwrap_or(at);
            }
        } else {
            while peek(at) == b',' && (length > 0 || skips.is_empty()) {
                at += 1;
                let from = at;
                skips.push(number(list, &mut at)?);
                if at == from && skips.len() == 1 {
                    return None;
                }
            }
            if length == 0 {
                // Without a sequence, only the first number is read.
                while !matches!(peek(at), 0 | b';') {
                    if peek(at) == b',' {
                        skips.push(0);
                    }
                    at += 1;
                }
            }
            if peek(at) != b';' {
                return None;
            }
            step = stride as isize;
        }
        if peek(at) == 0 {
            return None;
        }
        let entries = skips.len() * stride;
        let start = if reverse {
            used + entries.saturating_sub(stride)
        } else {
            used
        };
        used += entries;
        if qualities.is_some_and(|q| used > q.len()) || kinds.len() >= MAX_KINDS {
            return None;
        }
        let mut skips = skips.into_iter();
        groups.push(Group {
            base,
            kinds: first..kinds.len(),
            left: skips.next(),
            skips,
            quality: qualities.map(|_| (start, step)),
        });
        at += 1;
    }
    if qualities.is_some_and(|q| q.len() != used) {
        return None;
    }

    groups.retain(|group| !group.kinds.is_empty());
    let mut found = Vec::new();
    for position in 0..length {
        let base = record.base(position);
        let mut active = false;
        for group in &mut groups {
            let Some(left) = &mut group.left else {
                continue;
            };
            active = true;
            if group.base != base && group.base != ANY {
                continue;
            }
            if *left > 0 {
                *left -= 1;
                continue;
            }
            group.left = group.skips.next();
            let quality = group.quality.map(|(first, step)| {
                group.quality = Some((first.wrapping_add_signed(step), step));
                first
            });
            for (i, kind) in group.kinds.clone().enumerate() {
                let quality = quality.and_then(|first| qualities?.get(first + i).copied());
                found.push(BaseMod {
                    position,
                    kind,
                    quality,
                });
            }
        }
        if !active {
            break;
        }
    }
    // A forward list must stop within the sequence.
    if !reverse && length > 0 && groups.iter().any(|group| group.left.is_some()) {
        return None;
    }
    let kinds = kinds.into_iter().map(|(canonical, opposite, code)| Kind {
        canonical,
        opposite,
        code,
    });
    Some((kinds.collect(), found))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::{bam::Header, sam::parse_line};

    fn found(flag: u16, tags: &str) -> Option<Vec<(usize, i32, Option<u8>)>> {
        let mut record = Record::default();
        let line = format!("r\t{flag}\t*\t0\t0\t*\t*\t0\t0\tACCGTCGC\t*\t{tags}");
        parse_line(line.as_bytes(), &Header::default(), &mut record).ok()?;
        let (kinds, mods) = base_mods(&record)?;
        let entry = |m: BaseMod| (m.position, kinds[m.kind].code, m.quality);
        Some(mods.into_iter().map(entry).collect())
    }

    #[test]
    fn modifications_follow_the_strand() {
        let (m, h) = (i32::from(b'm'), i32::from(b'h'));
        assert_eq!(
            found(4, "MM:Z:C+mh,1,1;\tML:B:C,1,2,3,4"),
            Some(vec![
                (2, m, Some(1)),
                (2, h, Some(2)),
                (7, m, Some(3)),
                (7, h, Some(4)),
            ])
        );
        assert_eq!(
            found(20, "MM:Z:C+m,0,0;\tML:B:C,1,2"),
            Some(vec![(3, m, Some(2)), (6, m, Some(1))])
        );
        assert_eq!(found(4, "MM:Z:C+76792,3;"), Some(vec![(7, -76792, None)]));
        assert_eq!(found(4, "MM:Z:C+m,4;"), None);
        assert_eq!(found(4, "MM:Z:C+m,1;\tML:B:C,1,2"), None);
    }
}
