//! The orders that `samtools sort` gives to a file, and `merge` expects.

use super::{flags, header::Lines, Record};
use crate::hts::{bam::find_aux, bgzf, sam};
use rayon::prelude::*;
use std::{
    cmp::Ordering,
    collections::{BTreeSet, HashMap},
    ops::Range,
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum By {
    Coordinate,
    Name,
    /// Then by name, or else by coordinate.
    Tag([u8; 2], bool),
    Template,
}

pub(super) struct Order {
    pub by: By,
    /// Numbers inside of the names are compared as numbers.
    pub natural: bool,
    /// Rank of the library of each read group.
    libraries: HashMap<Vec<u8>, u32>,
}

/// The value of a tag, by the letter of its type.
#[derive(Debug)]
enum Value {
    Int(i64),
    Float(f64),
    Char(u8),
    Text(Range<usize>),
    Other(u8),
}

impl Value {
    fn rank(&self) -> u8 {
        match self {
            Self::Int(_) => b'c',
            Self::Float(_) => b'f',
            Self::Char(_) => b'A',
            Self::Text(_) => b'H',
            Self::Other(kind) => *kind,
        }
    }
}

#[derive(Debug, Default)]
struct Template {
    /// Unclipped start of the template, then its end.
    tids: (i32, i32),
    places: (i64, i64),
    reverse: (bool, bool),
    library: u32,
    cell: Range<usize>,
    molecule: Range<usize>,
    is_upper: bool,
}

/// What a record is compared by, when it is not in its own fields.
#[derive(Debug, Default)]
enum Key {
    #[default]
    None,
    Value(Value),
    Template(Box<Template>),
}

#[derive(Default)]
pub(super) struct Item {
    pub record: Record,
    key: Key,
}

/// `strnum_cmp`: numbers inside of the names are compared as numbers.
fn natural(a: &[u8], b: &[u8]) -> Ordering {
    let (mut i, mut j) = (0, 0);
    let peek = |s: &[u8], at: usize| s.get(at).copied().unwrap_or(0);
    while i < a.len() && j < b.len() {
        if !a[i].is_ascii_digit() || !b[j].is_ascii_digit() {
            if a[i] != b[j] {
                return a[i].cmp(&b[j]);
            }
            (i, j) = (i + 1, j + 1);
            continue;
        }
        while peek(a, i) == b'0' {
            i += 1;
        }
        while peek(b, j) == b'0' {
            j += 1;
        }
        while peek(a, i).is_ascii_digit() && peek(a, i) == peek(b, j) {
            (i, j) = (i + 1, j + 1);
        }
        let first = peek(a, i).cmp(&peek(b, j));
        while peek(a, i).is_ascii_digit() && peek(b, j).is_ascii_digit() {
            (i, j) = (i + 1, j + 1);
        }
        // The longest number is the largest.
        if peek(a, i).is_ascii_digit() {
            return Ordering::Greater;
        }
        if peek(b, j).is_ascii_digit() {
            return Ordering::Less;
        }
        if first.is_ne() {
            return first;
        }
    }
    (i < a.len()).cmp(&(j < b.len()))
}

/// Reference, position and strand. Records without a reference come last.
fn place(record: &Record) -> (u32, u64) {
    let reverse = u64::from(record.flag & flags::REVERSE != 0);
    (record.tid as u32, ((record.pos + 1) as u64) << 1 | reverse)
}

/// Read 1 before read 2, then primary, supplementary and secondary.
fn part(record: &Record) -> u32 {
    let flag = u32::from(record.flag);
    (flag & 0xc0) << 8 | (flag & 0x100) << 3 | (flag & 0x800) >> 3
}

/// Molecular identifier, without the strand that follows a slash.
fn without_strand(id: &[u8]) -> &[u8] {
    match id {
        [rest @ .., b'/', _] => rest,
        _ => id,
    }
}

/// Text of a tag, up to its final zero.
fn text(value: &[u8]) -> &[u8] {
    value.split(|&c| c == 0).next().unwrap_or_default()
}

/// Operations of the text of a CIGAR. One without a number counts for 1.
fn operations(cigar: &[u8]) -> impl Iterator<Item = (i64, u8)> + '_ {
    let mut at = 0;
    std::iter::from_fn(move || {
        let digits = cigar[at..].iter().take_while(|c| c.is_ascii_digit());
        let digits = digits.count();
        let number = std::str::from_utf8(&cigar[at..at + digits]).ok()?;
        at += digits + 1;
        let op = *cigar.get(at - 1).filter(|&&op| op != b'*')?;
        Some((if digits == 0 { 1 } else { number.parse().ok()? }, op))
    })
}

/// Position of the 5' end with its soft clips, for the text of a CIGAR.
fn unclipped(pos: i64, reverse: bool, cigar: &[u8]) -> i64 {
    if !reverse {
        let clips = operations(cigar).take_while(|(_, op)| matches!(op, b'S' | b'H'));
        let clipped: i64 = clips.filter(|(_, op)| *op == b'S').map(|(n, _)| n).sum();
        return pos - clipped + 1;
    }
    let (mut end, mut started) = (pos, false);
    for (n, op) in operations(cigar) {
        match op {
            b'M' | b'D' | b'N' | b'=' | b'X' => (end, started) = (end + n, true),
            b'S' if started => end += n,
            _ => {}
        }
    }
    end
}

/// The same for a record.
fn unclipped_of(record: &Record) -> i64 {
    let clipped = |ops: &mut dyn Iterator<Item = u32>| -> i64 {
        ops.take_while(|op| matches!(op & 15, 4 | 5))
            .filter(|op| op & 15 == 4)
            .map(|op| i64::from(op >> 4))
            .sum()
    };
    if record.flag & flags::REVERSE == 0 {
        record.pos - clipped(&mut record.cigar()) + 1
    } else {
        record.end() + clipped(&mut record.cigar().rev())
    }
}

impl Order {
    pub fn new(by: By, natural: bool, header: &Lines) -> Self {
        let mut libraries = HashMap::new();
        if by == By::Template {
            let groups = header.of(b"RG");
            let groups = groups.filter_map(|line| Some((line.get(b"ID")?, line.get(b"LB")?)));
            let groups: Vec<_> = groups.collect();
            let names: BTreeSet<&[u8]> = groups.iter().map(|group| group.1).collect();
            let names = names.into_iter().filter(|name| !name.is_empty());
            let ranks: HashMap<&[u8], u32> = names.zip(1..).collect();
            for (id, library) in groups {
                let rank = ranks.get(library).copied().unwrap_or_default();
                libraries.entry(id.to_vec()).or_insert(rank);
            }
        }
        Self {
            by,
            natural,
            libraries,
        }
    }

    /// Sets the key of an item from its record.
    pub fn prepare(&self, item: &mut Item) -> Result<(), &'static str> {
        item.key = match self.by {
            By::Coordinate | By::Name => return Ok(()),
            By::Tag(tag, _) => Self::value(&item.record, tag).map_or(Key::None, Key::Value),
            By::Template => Key::Template(Box::new(self.template(&item.record)?)),
        };
        Ok(())
    }

    fn value(record: &Record, tag: [u8; 2]) -> Option<Value> {
        let aux = record.aux();
        let (start, _) = find_aux(aux, tag)?;
        let (kind, value) = (aux[start + 2], &aux[start + 3..]);
        if let Some(n) = sam::int_value(kind, value) {
            return Some(Value::Int(n));
        }
        Some(match kind {
            b'A' => Value::Char(value[0]),
            b'f' => Value::Float(f32::from_le_bytes(*value.first_chunk()?).into()),
            b'd' => Value::Float(f64::from_le_bytes(*value.first_chunk()?)),
            b'Z' | b'H' => {
                let start = record.data.len() - value.len();
                Value::Text(start..start + text(value).len())
            }
            kind => Value::Other(kind),
        })
    }

    fn template(&self, record: &Record) -> Result<Template, &'static str> {
        let aux = record.aux();
        // None without the tag, and Some(None) if it is not a text.
        let string = |tag: &[u8; 2]| {
            let (at, _) = find_aux(aux, *tag)?;
            let value = &aux[at + 3..];
            let start = record.data.len() - value.len();
            let range = start..start + text(value).len();
            Some(matches!(aux[at + 2], b'Z' | b'H').then_some(range))
        };
        let mut first = (i32::MAX, i64::MAX, false);
        let mut second = first;
        if record.flag & flags::UNMAP == 0 {
            let reverse = record.flag & flags::REVERSE != 0;
            first = (record.tid, unclipped_of(record), reverse);
        }
        if record.flag & flags::PAIRED != 0 && record.flag & flags::MUNMAP == 0 {
            let cigar = string(b"MC")
                .ok_or("[bam_sort] error: no MC tag. Please run samtools fixmate on file first.")?;
            let cigar = cigar.ok_or(
                "[bam_sort] error: MC tag wrong type. Please use the MC tag provided by \
                 samtools fixmate.",
            )?;
            let reverse = record.flag & flags::MREVERSE != 0;
            let place = unclipped(record.mpos, reverse, &record.data[cigar]);
            second = (record.mtid, place, reverse);
        }
        let cell = string(b"CB").unwrap_or(Some(0..0));
        let cell = cell.ok_or("[bam_sort] error: CB tag wrong type (not a string).")?;
        let molecule = string(b"MI").unwrap_or(Some(0..0));
        let molecule = molecule.ok_or("[bam_sort] error: MI tag wrong type (not a string).")?;
        let group = find_aux(aux, *b"RG").filter(|(start, _)| aux[start + 2] == b'Z');
        let library = group.and_then(|(start, _)| self.libraries.get(text(&aux[start + 3..])));
        let is_upper = match (first.0, first.1).cmp(&(second.0, second.1)) {
            Ordering::Less => false,
            Ordering::Equal => first.2,
            Ordering::Greater => true,
        };
        if is_upper {
            (first, second) = (second, first);
        }
        Ok(Template {
            tids: (first.0, second.0),
            places: (first.1, second.1),
            reverse: (first.2, second.2),
            library: library.copied().unwrap_or_default(),
            cell,
            molecule,
            is_upper,
        })
    }

    fn names(&self, a: &Record, b: &Record) -> Ordering {
        let names = if self.natural {
            natural(a.qname(), b.qname())
        } else {
            a.qname().cmp(b.qname())
        };
        names.then_with(|| part(a).cmp(&part(b)))
    }

    /// Order of the values of a tag. Records without the tag come first.
    fn values(a: &Item, b: &Item) -> Ordering {
        let (x, y) = match (&a.key, &b.key) {
            (Key::Value(x), Key::Value(y)) => (x, y),
            (Key::Value(_), _) => return Ordering::Greater,
            (_, Key::Value(_)) => return Ordering::Less,
            _ => return Ordering::Equal,
        };
        let floats = |x: f64, y: f64| {
            x.partial_cmp(&y)
                .unwrap_or_else(|| x.is_nan().cmp(&y.is_nan()))
        };
        match (x, y) {
            (Value::Int(x), Value::Int(y)) => x.cmp(y),
            (Value::Float(x), Value::Float(y)) => floats(*x, *y),
            (Value::Int(x), Value::Float(y)) => floats(*x as f64, *y),
            (Value::Float(x), Value::Int(y)) => floats(*x, *y as f64),
            (Value::Char(x), Value::Char(y)) => x.cmp(y),
            (Value::Text(x), Value::Text(y)) => {
                a.record.data[x.clone()].cmp(&b.record.data[y.clone()])
            }
            _ => x.rank().cmp(&y.rank()),
        }
    }

    fn templates(a: &Item, b: &Item) -> Ordering {
        let (Key::Template(x), Key::Template(y)) = (&a.key, &b.key) else {
            return Ordering::Equal;
        };
        let key = |t: &Template| (t.tids, t.places, !t.reverse.0, !t.reverse.1, t.library);
        let (a, b) = (&a.record, &b.record);
        key(x)
            .cmp(&key(y))
            .then_with(|| a.data[x.cell.clone()].cmp(&b.data[y.cell.clone()]))
            .then_with(|| {
                let x = without_strand(&a.data[x.molecule.clone()]);
                x.cmp(without_strand(&b.data[y.molecule.clone()]))
            })
            .then_with(|| a.qname().cmp(b.qname()))
            .then_with(|| x.is_upper.cmp(&y.is_upper))
    }

    fn compare(&self, a: &Item, b: &Item) -> Ordering {
        let places = || place(&a.record).cmp(&place(&b.record));
        match self.by {
            By::Coordinate => places(),
            By::Name => self.names(&a.record, &b.record),
            By::Tag(_, by_name) => Self::values(a, b).then_with(|| {
                if by_name {
                    self.names(&a.record, &b.record)
                } else {
                    places()
                }
            }),
            By::Template => Self::templates(a, b),
        }
    }

    /// Indexes of fewer than 2^32 items in order. Equal ones keep their places.
    pub fn sort(&self, items: &[Item], threads: usize) -> Vec<u32> {
        let sorted = || -> Vec<u32> {
            if self.by == By::Coordinate {
                let key = |(i, item): (usize, &Item)| {
                    let (tid, place) = place(&item.record);
                    u128::from(tid) << 96 | u128::from(place) << 32 | i as u128
                };
                let mut keys: Vec<u128> = items.iter().enumerate().map(key).collect();
                if threads > 1 {
                    keys.par_sort_unstable();
                } else {
                    keys.sort_unstable();
                }
                return keys.into_iter().map(|key| key as u32).collect();
            }
            let compare = |a: &u32, b: &u32| self.compare(&items[*a as usize], &items[*b as usize]);
            let mut indexes: Vec<u32> = (0..items.len() as u32).collect();
            if threads > 1 {
                indexes.par_sort_by(compare);
            } else {
                indexes.sort_by(compare);
            }
            indexes
        };
        match bgzf::pool(threads) {
            Some(pool) => pool.install(sorted),
            None => sorted(),
        }
    }
}

struct Head {
    item: Item,
    source: usize,
    rank: u64,
}

/// Merges sources that are already in order.
pub(super) struct Merger<'a> {
    order: &'a Order,
    /// A heap whose root is the next item.
    heads: Vec<Head>,
    rank: u64,
}

impl<'a> Merger<'a> {
    /// Takes the first item of each source. `next` changes the item it is
    /// given to the next one of a source, or tells that there is none.
    pub fn new<E>(
        order: &'a Order,
        sources: usize,
        mut next: impl FnMut(usize, &mut Item) -> Result<bool, E>,
    ) -> Result<Self, E> {
        let mut this = Self {
            order,
            heads: Vec::with_capacity(sources),
            rank: 0,
        };
        for source in 0..sources {
            let mut item = Item::default();
            if next(source, &mut item)? {
                this.rank += 1;
                this.heads.push(Head {
                    item,
                    source,
                    rank: this.rank,
                });
            }
        }
        (0..this.heads.len() / 2).rev().for_each(|i| this.sink(i));
        Ok(this)
    }

    fn precedes(&self, a: usize, b: usize) -> bool {
        let (a, b) = (&self.heads[a], &self.heads[b]);
        let order = self.order.compare(&a.item, &b.item);
        order
            .then_with(|| (a.source, a.rank).cmp(&(b.source, b.rank)))
            .is_lt()
    }

    fn sink(&mut self, mut at: usize) {
        loop {
            let mut child = 2 * at + 1;
            if child + 1 < self.heads.len() && self.precedes(child + 1, child) {
                child += 1;
            }
            if child >= self.heads.len() || self.precedes(at, child) {
                return;
            }
            self.heads.swap(at, child);
            at = child;
        }
    }

    /// Gives every item in order, with the number of its source.
    pub fn run<E>(
        mut self,
        mut next: impl FnMut(usize, &mut Item) -> Result<bool, E>,
        mut give: impl FnMut(usize, &mut Record) -> Result<(), E>,
    ) -> Result<(), E> {
        while let Some(head) = self.heads.first_mut() {
            give(head.source, &mut head.item.record)?;
            if next(head.source, &mut head.item)? {
                self.rank += 1;
                head.rank = self.rank;
            } else {
                self.heads.swap_remove(0);
            }
            self.sink(0);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_in_names_are_compared_as_numbers() {
        let sorted = ["a", "a1", "a2b", "a2c", "a10", "a10b", "b"];
        for pair in sorted.windows(2) {
            assert!(natural(pair[0].as_bytes(), pair[1].as_bytes()).is_lt());
            assert!(natural(pair[1].as_bytes(), pair[0].as_bytes()).is_gt());
        }
        assert!(natural(b"a01", b"a1").is_eq());
    }

    #[test]
    fn clips_are_part_of_a_template() {
        assert_eq!(unclipped(100, false, b"5H3S10M2S"), 98);
        assert_eq!(unclipped(100, true, b"5H3S10M2S4H"), 112);
        assert_eq!(unclipped(100, false, b"*"), 101);
    }
}
