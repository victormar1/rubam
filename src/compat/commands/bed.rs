//! Intervals of a BED file, or of a list of positions.

use super::{open_reader, text, Console};
use crate::hts::tbx::parse_integer;
use std::{collections::HashMap, io};

/// Sorted intervals of each reference, merged where they touch.
#[derive(Default)]
pub(super) struct Bed {
    pub regions: HashMap<Vec<u8>, Vec<(i64, i64)>>,
}

/// Sorts intervals and joins those that touch.
fn merge(intervals: &mut Vec<(i64, i64)>) {
    intervals.sort_unstable();
    intervals.dedup_by(|next, last| {
        let touch = last.1 >= next.0;
        if touch {
            last.1 = last.1.max(next.1);
        }
        touch
    });
}

impl Bed {
    pub fn add(&mut self, name: &[u8], start: i64, end: i64) {
        if let Some(intervals) = self.regions.get_mut(name) {
            intervals.push((start, end));
        } else {
            self.regions.insert(name.to_vec(), vec![(start, end)]);
        }
    }

    pub fn finish(&mut self) {
        self.regions.values_mut().for_each(merge);
    }

    /// `bed_read`. A bad line is reported here, and gives no error to add.
    pub fn read(console: &mut Console, name: &[u8]) -> Result<Self, Option<io::Error>> {
        let (mut reader, _) = open_reader(name, 0).map_err(Some)?;
        let mut this = Self::default();
        let mut line = Vec::new();
        let mut number = 0;
        while reader.line(&mut line).map_err(Some)? {
            number += usize::from(!line.is_empty());
            let words = line.trim_ascii_start();
            if words.is_empty() || words[0] == b'#' {
                continue;
            }
            let end = words.iter().position(u8::is_ascii_whitespace);
            let (name_of, rest) = words.split_at(end.unwrap_or(words.len()));
            let (first, read) = parse_integer(rest, 10);
            let (second, read_second) = parse_integer(&rest[read..], 10);
            let (start, end) = match (read, read_second) {
                (0, _) => (0, 0),
                (_, 0) => (first - 1, first),
                _ => (first, second),
            };
            if read > 0 && end >= start {
                this.add(name_of, start, end);
                continue;
            }
            if matches!(name_of, b"browser" | b"track") {
                continue;
            }
            let mut message = format!(
                "[bed_read] Parse error reading \"{}\" at line {number}",
                text(name)
            );
            if read > 0 {
                message += &format!(" : end ({end}) must not be less than start ({start})");
            }
            console.message(&message);
            return Err(None);
        }
        this.finish();
        Ok(this)
    }

    pub fn overlaps(&self, name: &[u8], start: i64, end: i64) -> bool {
        self.regions.get(name).is_some_and(|intervals| {
            let next = intervals.partition_point(|i| i.1 <= start);
            intervals.get(next).is_some_and(|i| i.0 < end)
        })
    }

    /// The parts of an interval that this file covers.
    pub fn cut(&self, name: &[u8], start: i64, end: i64) -> impl Iterator<Item = (i64, i64)> + '_ {
        let intervals = self.regions.get(name).map_or(&[][..], Vec::as_slice);
        let next = intervals.partition_point(|i| i.1 <= start);
        let covered = intervals[next..].iter().take_while(move |i| i.0 < end);
        covered.map(move |i| (i.0.max(start), i.1.min(end)))
    }

    /// Keeps what `other` has too, and only the references it names.
    pub fn intersect(&mut self, other: &Self) {
        self.regions.retain(|name, intervals| {
            let Some(others) = other.regions.get(name) else {
                return false;
            };
            let mut common = Vec::new();
            for &(start, end) in others {
                let overlaps = |i: &&(i64, i64)| i.1 > start && i.0 < end;
                let cut = |i: &(i64, i64)| (i.0.max(start), i.1.min(end));
                common.extend(intervals.iter().filter(overlaps).map(cut));
            }
            *intervals = common;
            !intervals.is_empty()
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn intervals_are_joined_and_searched() {
        let mut bed = Bed::default();
        for (start, end) in [(50, 60), (10, 20), (20, 30), (12, 14)] {
            bed.add(b"chr1", start, end);
        }
        bed.finish();
        assert_eq!(bed.regions[&b"chr1"[..]], [(10, 30), (50, 60)]);
        assert!(bed.overlaps(b"chr1", 29, 31));
        assert!(!bed.overlaps(b"chr1", 30, 50));
        assert!(!bed.overlaps(b"chr2", 0, 100));
        let mut other = Bed::default();
        other.add(b"chr1", 25, 55);
        bed.intersect(&other);
        assert_eq!(bed.regions[&b"chr1"[..]], [(25, 30), (50, 55)]);
    }
}
