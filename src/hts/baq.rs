//! Base alignment qualities, as `sam_prob_realn` and `sam_cap_mapq` give them.

use super::{
    bam::{find_aux, Record, FUNMAP},
    sam::BASE_CODES,
};
use std::sync::LazyLock;

/// A, C, G and T as 0 to 3, other 4-bit codes as 4.
const RESIDUES: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
/// Reads that are longer are taken for long reads, with fewer gaps.
const SHORT: usize = 1000;
const NO_QUALITY: u8 = 0xff;

/// `M`, `=` and `X`.
fn is_match(op: u32) -> bool {
    matches!(op & 0xf, 0 | 7 | 8)
}

fn remove_tag(read: &mut Record, name: [u8; 2]) {
    if let Some((start, end)) = find_aux(read.aux(), name) {
        let base = read.data.len() - read.aux().len();
        read.data.drain(base + start..base + end);
    }
}

/// Offsets lowered by the most likely alignments, one per base. The `ZQ` tag
/// then tells the original qualities. With `redo`, an existing `BQ` tag is
/// computed again. Reads that cannot be realigned stay as they are.
pub fn realign(read: &mut Record, reference: &[u8], redo: bool, aligner: &mut Aligner) {
    let length = read.l_seq as usize;
    if read.flag & FUNMAP != 0 || read.qual().first().is_none_or(|&q| q == NO_QUALITY) {
        return;
    }
    let aux = read.aux();
    let tag = |name| find_aux(aux, name).map(|(start, end)| &aux[start + 2..end]);
    let fits = |tag: &[u8]| tag[0] == b'Z' && tag.len() == length + 2;
    let applied = tag(*b"ZQ");
    if applied.is_some_and(|tag| !fits(tag)) {
        return;
    }
    let known = tag(*b"BQ");
    if let Some(offsets) = known.filter(|_| !redo) {
        let valid = fits(offsets);
        let offsets = offsets[1..].to_vec();
        remove_tag(read, *b"ZQ");
        if valid {
            for (quality, offset) in read.qual_mut().iter_mut().zip(offsets) {
                let raised = i32::from(*quality) + 64;
                *quality = (raised - i32::from(offset)).max(0) as u8;
            }
            let base = read.data.len() - read.aux().len();
            if let Some((start, _)) = find_aux(read.aux(), *b"BQ") {
                read.data[base + start] = b'Z';
            }
            return;
        }
        remove_tag(read, *b"BQ");
    } else {
        let done = applied.is_some();
        remove_tag(read, *b"BQ");
        if done {
            return;
        }
    }

    let Some(offsets) = offsets(read, reference, aligner) else {
        return;
    };
    for (quality, offset) in read.qual_mut().iter_mut().zip(&offsets) {
        *quality -= offset - 64;
    }
    read.data.extend(b"ZQZ");
    read.data.extend(offsets);
    read.data.push(0);
}

/// What to take from each quality, plus 64.
fn offsets(read: &Record, reference: &[u8], aligner: &mut Aligner) -> Option<Vec<u8>> {
    let length = read.l_seq as usize;
    // First and last match on the read and on the reference.
    let (mut query, mut target) = (0i64, read.pos);
    let mut span = None;
    for op in read.cigar() {
        let n = i64::from(op >> 4);
        match op & 0xf {
            0 | 7 | 8 => {
                let (start, _) = span.unwrap_or(((query, target), (0, 0)));
                query += n;
                target += n;
                span = Some((start, (query, target)));
            }
            1 | 4 => query += n,
            2 => target += n,
            3 => return None,
            _ => {}
        }
    }
    let ((query_start, mut start), (query_end, mut end)) = span?;
    let drift = ((end - start) - (query_end - query_start)).abs();
    let band = if drift > 7 { drift + 3 } else { 7 };
    let total = length as i64;
    start = (start - (query_start + band / 2)).max(0);
    end += total - query_end + band / 2;
    if end - start - total > band {
        start += (end - start - total - band) / 2;
        end -= (end - start - total - band) / 2;
    }
    if end < start {
        return None;
    }
    let bases: Vec<u8> = (0..length)
        .map(|i| RESIDUES[usize::from(read.base(i))])
        .collect();
    let from = (start as usize).min(reference.len());
    let to = (end as usize).min(reference.len());
    let target: Vec<u8> = reference[from..to]
        .iter()
        .map(|&c| RESIDUES[usize::from(BASE_CODES[usize::from(c)])])
        .collect();
    let gaps = if length > SHORT {
        (1e-7, 0.1)
    } else {
        (0.001, 0.1)
    };
    aligner.align(&target, &bases, read.qual(), gaps, band as usize)?;
    let aligned = &aligner.states;

    // Each base gets the best quality of the lowest side of its match.
    let mut offsets = read.qual().to_vec();
    let (mut at, mut position) = (0usize, read.pos);
    let mut cigar = read.cigar().peekable();
    let mut merged = 0;
    while let Some(op) = cigar.next() {
        let mut n = (op >> 4) as usize;
        if is_match(op) {
            if cigar.peek().is_some_and(|&next| is_match(next)) {
                merged += n;
                continue;
            }
            n = (n + merged).min(length - at);
            merged = 0;
            let block = &mut offsets[at..at + n];
            for (i, (quality, &(state, best))) in block.iter_mut().zip(&aligned[at..]).enumerate() {
                let expected = position - start + i as i64;
                let as_mapped = state & 3 == 0 && i64::from(state >> 2) == expected;
                *quality = if as_mapped { best } else { 0 };
            }
            let running = |best: &mut u8, &quality: &u8| {
                *best = (*best).max(quality);
                Some(*best)
            };
            let left: Vec<u8> = block.iter().scan(0, running).collect();
            let right: Vec<u8> = block.iter().rev().scan(0, running).collect();
            for ((quality, left), right) in block.iter_mut().zip(left).zip(right.iter().rev()) {
                *quality = left.min(*right);
            }
            at += n;
            position += n as i64;
        } else if matches!(op & 0xf, 1 | 4) {
            at += n.min(length - at);
        } else if op & 0xf == 2 {
            position += n as i64;
        }
    }
    for (offset, &quality) in offsets.iter_mut().zip(read.qual()) {
        *offset = 64 + quality.saturating_sub(*offset);
    }
    Some(offsets)
}

/// Probability of an error for each quality, rounded to `f32` as in htslib.
static ERRORS: LazyLock<[f64; 256]> = LazyLock::new(|| {
    std::array::from_fn(|quality| f64::from(10f64.powf(-(quality as f64) / 10.0) as f32))
});

/// Scores of a match, an insertion and a deletion.
type Cell = [f64; 3];

/// Work space, kept from one read to the next.
#[derive(Default)]
pub struct Aligner {
    forward: Vec<Cell>,
    backward: Vec<Cell>,
    scales: Vec<f64>,
    /// State and quality of each base. A state is the position on the target
    /// times 4, plus 1 for an insertion.
    states: Vec<(i32, u8)>,
}

impl Aligner {
    /// Finds the most likely state of each base, by a banded alignment of the
    /// whole `query` to a part of `target` (`probaln_glocal`). None if that
    /// takes too much memory.
    ///
    /// The order of the operations and the mix of `f32` and `f64` are those of
    /// htslib: other roundings would give other qualities.
    fn align(
        &mut self,
        target: &[u8],
        query: &[u8],
        qualities: &[u8],
        (open, extend): (f32, f32),
        band: usize,
    ) -> Option<()> {
        const EI: f64 = 0.25;
        const EM: f64 = 0.33333333333;
        const NONE: Cell = [0.0; 3];
        let (width, length) = (target.len(), query.len());
        self.states.clear();
        if width == 0 || length == 0 {
            self.states.resize(length, (0, 0));
            return Some(());
        }
        let band = band.min(width.max(length)).max(width.abs_diff(length));
        // One more cell than in htslib, so that all of them have neighbours.
        let row = (band * 2 + 1).min(width) + 3;
        // Place in the row of a base of a position of the target, from 1.
        let cell = |i: usize, k: usize| k + 1 - i.saturating_sub(band);
        let limits = |i: usize| (i.saturating_sub(band).max(1), width.min(i + band));
        let error = |i: usize| ERRORS[usize::from(qualities[i - 1])];
        // By whether a base is ambiguous, then whether it matches.
        let emissions = |i: usize| [error(i) * EM, 1.0 - error(i), 1.0, 1.0];
        let kind = |base: u8, other: u8| {
            usize::from(base > 3 || other > 3) * 2 + usize::from(base == other)
        };

        let end = 1.0 / (2.0 * length as f64 + 2.0);
        let (open64, extend64) = (f64::from(open), f64::from(extend));
        let to_match = [
            f64::from(1.0 - open - open) * (1.0 - end),
            f64::from(1.0 - extend) * (1.0 - end),
            f64::from(1.0 - extend),
        ];
        let to_insertion = [open64 * (1.0 - end), extend64 * (1.0 - end)];
        let to_deletion = [open64 * (1.0 - end), extend64];
        let start_match = f64::from((1.0 - open) / width as f32);
        let start_insertion = f64::from(open / width as f32);

        let Self {
            forward,
            backward,
            scales,
            states,
        } = self;
        let size = (length + 1).checked_mul(row)?;
        for matrix in [&mut *forward, &mut *backward] {
            if let Some(missing) = size.checked_sub(matrix.len()) {
                matrix.try_reserve_exact(missing).ok()?;
                matrix.resize(size, NONE);
            }
            matrix[length * row..size].fill(NONE);
        }
        scales.clear();
        scales.resize(length + 2, 1.0);

        // Forward. The cells next to the band are read by the next row.
        let first_row = &mut forward[row..2 * row];
        first_row.fill(NONE);
        let mut sum = 0.0;
        for (k, now) in first_row[cell(1, 1)..].iter_mut().enumerate() {
            if k >= width.min(band + 1) {
                break;
            }
            now[0] = emissions(1)[kind(target[k], query[0])] * start_match;
            now[1] = EI * start_insertion;
            sum += now[0] + now[1];
        }
        scales[1] = sum;
        for i in 2..=length {
            let (first, last) = limits(i);
            let scale = 1.0 / scales[i - 1];
            let factors = [
                scale * to_match[0],
                scale * to_match[1],
                scale * to_match[2],
                EI * scale * to_insertion[0],
                EI * scale * to_insertion[1],
            ];
            let emissions = emissions(i);
            let base = query[i - 1];
            let (before, now) = forward.split_at_mut(i * row);
            let before = &before[(i - 1) * row + cell(i - 1, first - 1)..];
            let now = &mut now[..row];
            let (from, to) = (cell(i, first), cell(i, last));
            now[from - 1] = NONE;
            now[to + 1] = NONE;
            let (mut from_match, mut from_deletion) = (0.0, 0.0);
            let mut sum = 0.0;
            let cells = now[from..=to].iter_mut().zip(before.windows(2));
            for (&other, (now, before)) in target[first - 1..last].iter().zip(cells) {
                let ([m, i, d], [above_m, above_i, _]) = (before[0], before[1]);
                let matched = factors[0] * m + factors[1] * i + factors[2] * d;
                let matched = emissions[kind(other, base)] * matched;
                let inserted = factors[3] * above_m + factors[4] * above_i;
                let deleted = from_match + from_deletion;
                *now = [matched, inserted, deleted];
                sum += matched + inserted + deleted;
                from_match = to_deletion[0] * matched;
                from_deletion = to_deletion[1] * deleted;
            }
            scales[i] = sum;
        }
        let scale = 1.0 / scales[length];
        let skipped = length.saturating_sub(band);
        let last_cells = |k: usize| (1..row - 1).contains(&(k + 1).saturating_sub(skipped));
        let last_cells = (1..=width).filter(|&k| last_cells(k));
        let last_cells = last_cells.map(|k| length * row + cell(length, k));
        let mut sum = 0.0;
        for at in last_cells.clone() {
            sum += scale * forward[at][0] * end + scale * forward[at][1] * end;
        }
        scales[length + 1] = sum;

        // Backward.
        for at in last_cells {
            let score = end / scales[length] / scales[length + 1];
            backward[at] = [score, score, 0.0];
        }
        for i in (1..length).rev() {
            let (first, last) = limits(i);
            let scale = 1.0 / scales[i];
            let not_first = f64::from(u8::from(i > 1));
            let insertion = [EI * to_insertion[0], EI * to_insertion[1]];
            let emissions = emissions(i + 1);
            let base = query[i];
            let (now, after) = backward.split_at_mut((i + 1) * row);
            let now = &mut now[i * row..];
            let (from, to) = (cell(i, first), cell(i, last));
            now[from - 1] = NONE;
            now[to + 1] = NONE;
            let after = &after[cell(i + 1, first)..][..to - from + 2];
            let mut from_deletion = 0.0;
            let cells = now[from..=to].iter_mut().zip(after.windows(2));
            for (k, (now, after)) in (first..last + 1).zip(cells).rev() {
                let matched = match target.get(k) {
                    Some(&other) => emissions[kind(other, base)] * after[1][0],
                    None => 0.0,
                };
                let inserted = after[0][1];
                let deleted = (matched * to_match[2] + to_deletion[1] * from_deletion) * not_first;
                *now = [
                    (matched * to_match[0]
                        + insertion[0] * inserted
                        + to_deletion[0] * from_deletion)
                        * scale,
                    (matched * to_match[1] + insertion[1] * inserted) * scale,
                    deleted * scale,
                ];
                from_deletion = deleted;
            }
        }

        states.extend((1..=length).map(|i| {
            let (first, last) = limits(i);
            let scale = 1.0 / scales[i];
            let cells = i * row + cell(i, first)..=i * row + cell(i, last);
            let cells = forward[cells.clone()].iter().zip(&backward[cells]);
            let (mut sum, mut max, mut state) = (0.0, 0.0, -1);
            for (k, (forward, backward)) in (first as i32..).zip(cells) {
                let matched = scale * forward[0] * backward[0];
                let inserted = scale * forward[1] * backward[1];
                let is_insertion = inserted > matched;
                let best = if is_insertion { inserted } else { matched };
                if best > max {
                    max = best;
                    state = ((k - 1) << 2) | i32::from(is_insertion);
                }
                sum += matched + inserted;
            }
            max /= sum;
            let quality = -4.343 * (1.0 - max).ln() + 0.499;
            // Out of range values become the lowest integer on x86.
            let quality = if quality < f64::from(i32::MAX) {
                quality as i32
            } else {
                i32::MIN
            };
            (state, if quality > 100 { 99 } else { quality as u8 })
        }));
        Some(())
    }
}

/// Mapping quality that the mismatches of a read allow, None if they are too
/// many. `threshold` is the quality of a read without any.
pub fn cap_mapping_quality(read: &Record, reference: &[u8], threshold: i32) -> Option<i32> {
    let (mut query, mut target) = (0usize, read.pos);
    let (mut mismatches, mut penalty, mut length) = (0, 0i32, 0i64);
    let mut clipped = 0i32;
    let quality = |i: usize| read.qual().get(i).copied().unwrap_or(0);
    let left = |target: i64| (reference.len() as i64 - target).max(0);
    for op in read.cigar() {
        let n = op >> 4;
        match op & 0xf {
            0 | 7 | 8 => {
                for i in 0..i64::from(n).min(left(target)) as usize {
                    let at = query + i;
                    if at >= read.l_seq as usize {
                        break;
                    }
                    let base = read.base(at);
                    let expected = BASE_CODES[usize::from(reference[target as usize + i])];
                    if expected != 15 && base != 15 && quality(at) >= 13 {
                        length += 1;
                        if base != 0 && base != expected {
                            mismatches += 1;
                            penalty += i32::from(quality(at).min(33));
                        }
                    }
                }
                if i64::from(n) > left(target) {
                    break;
                }
                target += i64::from(n);
                query += n as usize;
                length += i64::from(n);
            }
            2 => {
                if i64::from(n) > left(target) {
                    break;
                }
                target += i64::from(n);
            }
            4 => {
                let end = query + n as usize;
                clipped += (query..end).map(|i| i32::from(quality(i))).sum::<i32>();
                query = end;
            }
            5 => clipped = clipped.wrapping_add((n as i32).wrapping_mul(13)),
            1 => query += n as usize,
            3 => target += i64::from(n),
            _ => {}
        }
    }
    let ways = (0..mismatches).fold(1.0, |ways, i| ways * (length as f64 / f64::from(i + 1)));
    let loss = f64::from(penalty) - 4.343 * f64::ln(ways) + f64::from(clipped) / 5.0;
    let threshold = f64::from(threshold);
    if loss > threshold {
        return None;
    }
    let left = (threshold - loss.max(0.0)) / threshold;
    Some((left.sqrt() * threshold + 0.499) as i32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::sam::pack_bases;
    use std::io;

    const REFERENCE: &[u8] = b"ACGGTCATTGCAAGCTTAGGCTAACCGTATGCCATGGATCGTTAGCAAC";

    fn read(cigar: &[u32], bases: &[u8]) -> io::Result<Record> {
        let mut read = Record {
            pos: 5,
            ..Record::default()
        };
        let mut packed = Vec::new();
        pack_bases(bases, &mut packed);
        read.set_qname(b"r")?;
        read.set_packed_seq(&packed, bases.len())?;
        read.set_cigar(cigar)?;
        read.qual_mut().fill(30);
        Ok(read)
    }

    // The values of these tests are those of pysam.

    #[test]
    fn bases_next_to_a_gap_lose_quality() -> io::Result<()> {
        let bases = b"CATTGCAAGCTTGCTAACCGTATG";
        let mut with_gap = [30; 24];
        with_gap[12] = 20;
        let mut without_gap = [30; 24];
        without_gap[12..].fill(0);
        for (cigar, expected) in [
            (&[12 << 4, 2 << 4 | 2, 12 << 4][..], with_gap),
            (&[24 << 4], without_gap),
        ] {
            let mut read = read(cigar, bases)?;
            let mut aligner = Aligner::default();
            realign(&mut read, REFERENCE, false, &mut aligner);
            assert_eq!(read.qual(), expected);
            let once = read.clone();
            realign(&mut read, REFERENCE, false, &mut aligner);
            assert!(read == once);
        }
        Ok(())
    }

    #[test]
    fn mismatches_limit_the_mapping_quality() -> io::Result<()> {
        for (bases, expected) in [
            (b"CATTGCAAGCTTAGGCTAACCGTA", 50),
            (b"CATTGCAAGCTTAGGCTAACAGTA", 43),
            (b"TTTTGCAAGCTTAGGCTAACAGTA", 12),
        ] {
            let read = read(&[24 << 4], bases)?;
            assert_eq!(cap_mapping_quality(&read, REFERENCE, 50), Some(expected));
        }
        Ok(())
    }
}
