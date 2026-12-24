//! Columns of the reads over a reference, as `bam_plp_auto` gives them.

use super::{
    bam::{Record, FUNMAP},
    log::error,
};
use std::{borrow::BorrowMut, collections::HashMap, mem, sync::Arc};

const FPAIRED: u16 = 1;
const FPROPER_PAIR: u16 = 2;
const FMUNMAP: u16 = 8;

const INS: u32 = 1;
const DEL: u32 = 2;
const REF_SKIP: u32 = 3;
const SOFT_CLIP: u32 = 4;
const PAD: u32 = 6;

/// The reads are not sorted, or cannot be compared to their mate.
#[derive(Debug)]
pub struct Disorder;

/// `M`, `=` and `X`.
fn is_match(op: u32) -> bool {
    matches!(op & 0xf, 0 | 7 | 8)
}

fn consumes_reference(op: u32) -> bool {
    is_match(op) || matches!(op & 0xf, DEL | REF_SKIP)
}

/// One read in a column.
#[derive(Clone, Copy, Default)]
pub struct Entry {
    slot: u32,
    /// Position in the read, that of the next base in a deletion.
    pub qpos: i32,
    /// Bases inserted, or minus the bases deleted, after this position.
    pub indel: i32,
    /// Also set in a reference skip.
    pub is_del: bool,
    pub is_head: bool,
    pub is_tail: bool,
    pub is_refskip: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Column {
    pub tid: i32,
    pub pos: i32,
    /// Number of reads.
    pub depth: usize,
}

/// A read of the buffer, at the operation of its CIGAR that was last used.
struct Node {
    slot: u32,
    tid: i32,
    start: i64,
    end: i64,
    /// Index of the operation, None before the first column.
    op: Option<usize>,
    /// First and last position of the operation on the reference. The last one
    /// is `i64::MIN` before the first column.
    first: i64,
    last: i64,
    /// Its start in the read.
    query: i64,
    is_match: bool,
    is_refskip: bool,
}

impl Node {
    fn entry(&mut self, record: &Record, pos: i64) -> Entry {
        let bytes = record.cigar_bytes();
        let cigar = |i: usize| {
            let op = bytes.get(i * 4..i * 4 + 4)?;
            Some(u32::from_le_bytes([op[0], op[1], op[2], op[3]]))
        };
        let next = match self.op {
            None => Some(0),
            Some(op) => (pos > self.last).then(|| {
                let length = self.last + 1 - self.first;
                if self.is_match {
                    self.query += length;
                }
                self.first += length;
                op + 1
            }),
        };
        if let Some(mut next) = next {
            let op = loop {
                match cigar(next) {
                    Some(op) if consumes_reference(op) => break op,
                    Some(op) if matches!(op & 0xf, INS | SOFT_CLIP) => {
                        self.query += i64::from(op >> 4);
                    }
                    Some(_) => {}
                    None => break 0,
                }
                next += 1;
            };
            self.op = Some(next);
            self.last = self.first + i64::from(op >> 4) - 1;
            self.is_match = is_match(op);
            self.is_refskip = op & 0xf == REF_SKIP;
        }
        let mut entry = self.within(pos);
        entry.is_head = pos == self.start;
        entry.is_tail = pos == self.end - 1;
        if pos == self.last {
            let after = self.op.unwrap_or(0) + 1;
            let in_deletion = !self.is_match && !self.is_refskip;
            entry.indel = indel((after..).map_while(cigar), in_deletion);
        }
        entry
    }

    /// Entry of a position before the last one of the operation.
    fn within(&self, pos: i64) -> Entry {
        let offset = (pos - self.first) * i64::from(self.is_match);
        Entry {
            slot: self.slot,
            qpos: (self.query + offset) as i32,
            is_del: !self.is_match,
            is_refskip: self.is_refskip,
            ..Entry::default()
        }
    }
}

/// Bases inserted, or minus the bases deleted, at the start of `cigar`.
fn indel(mut cigar: impl Iterator<Item = u32>, in_deletion: bool) -> i32 {
    let Some(first) = cigar.next() else {
        return 0;
    };
    let mut length = (first >> 4) as i32;
    match first & 0xf {
        // The rest of a deletion written in several operations is not a new one.
        DEL if in_deletion => 0,
        DEL => {
            let rest = cigar.take_while(|op| op & 0xf == DEL);
            -rest.fold(length, |sum, op| sum.wrapping_add((op >> 4) as i32))
        }
        INS | PAD => {
            if first & 0xf == PAD {
                length = 0;
            }
            for op in cigar {
                match op & 0xf {
                    INS => length = length.wrapping_add((op >> 4) as i32),
                    PAD => {}
                    _ if first & 0xf == PAD && !consumes_reference(op) => {}
                    _ => break,
                }
            }
            length
        }
        _ => 0,
    }
}

/// Sorted reads go in, columns come out. Memory is that of the reads that
/// overlap the current position.
pub struct Pileup<R = Record> {
    /// Reads, in places that are used again once a read is over. A column that
    /// is older than the last one then shows the new reads, as in htslib.
    slots: Vec<Arc<R>>,
    free: Vec<u32>,
    /// Place of the next read.
    tail: u32,
    /// The read being filled by the source.
    incoming: Record,
    active: Vec<Node>,
    entries: Vec<Entry>,
    tid: i32,
    pos: i64,
    max_tid: i32,
    max_pos: i64,
    max_depth: i64,
    /// First read of the pairs whose second one is awaited, by name.
    mates: Option<HashMap<Vec<u8>, u32>>,
    at_end: bool,
    failed: bool,
}

impl<R: BorrowMut<Record> + From<Record> + Default + Clone> Pileup<R> {
    /// With `overlaps`, only one read of a pair keeps its quality where both
    /// cover the same base.
    pub fn new(max_depth: i32, overlaps: bool) -> Self {
        Self {
            slots: vec![Arc::default()],
            free: Vec::new(),
            tail: 0,
            incoming: Record::default(),
            active: Vec::new(),
            entries: Vec::new(),
            tid: 0,
            pos: 0,
            max_tid: -1,
            max_pos: -1,
            max_depth: max_depth.into(),
            mates: overlaps.then(HashMap::new),
            at_end: false,
            failed: false,
        }
    }

    /// Next column. `read` fills a record, or returns false at the end. After
    /// an error of `read`, it can be called again.
    pub fn advance<E: From<Disorder>>(
        &mut self,
        mut read: impl FnMut(&mut Record) -> Result<bool, E>,
    ) -> Result<Option<Column>, E> {
        loop {
            if self.failed {
                return Err(Disorder.into());
            }
            if let Some(column) = self.next_column() {
                if column.pos == i32::MAX {
                    self.failed = true;
                    continue;
                }
                return Ok(Some(column));
            }
            if self.at_end {
                return Ok(None);
            }
            if !read(&mut self.incoming)? {
                self.at_end = true;
            } else if let Err(e) = self.push() {
                self.failed = true;
                return Err(e.into());
            }
        }
    }

    /// Reads no more records.
    pub fn finish(&mut self) {
        self.at_end = true;
    }

    /// Every later call to `advance` will fail.
    pub fn fail(&mut self) {
        self.failed = true;
    }

    /// Reads of the last column. More than its depth can be asked for: the
    /// next ones are left from deeper columns.
    pub fn entries(&self, depth: usize) -> impl ExactSizeIterator<Item = (&Entry, &Arc<R>)> {
        let entries = &self.entries[..depth.min(self.entries.len())];
        entries
            .iter()
            .map(|entry| (entry, &self.slots[entry.slot as usize]))
    }

    /// The places of the reads that no one else holds.
    pub fn slots_mut(&mut self) -> impl Iterator<Item = &mut R> {
        self.slots.iter_mut().filter_map(Arc::get_mut)
    }

    fn next_column(&mut self) -> Option<Column> {
        while self.at_end || (self.max_tid, self.max_pos) > (self.tid, self.pos) {
            if self.at_end && self.active.is_empty() {
                return None;
            }
            let (tid, pos) = (self.tid, self.pos);
            let mut depth = 0;
            let mut kept = 0;
            for i in 0..self.active.len() {
                let node = &mut self.active[i];
                let entry = if node.tid == tid && pos < node.last {
                    Some(node.within(pos))
                } else {
                    let record = (*self.slots[node.slot as usize]).borrow();
                    if node.tid < tid || (node.tid == tid && node.end <= pos) {
                        self.free.push(node.slot);
                        forget_mate(&mut self.mates, record);
                        continue;
                    }
                    (node.tid == tid && node.start <= pos).then(|| node.entry(record, pos))
                };
                if let Some(entry) = entry {
                    match self.entries.get_mut(depth) {
                        Some(place) => *place = entry,
                        None => self.entries.push(entry),
                    }
                    depth += 1;
                }
                if kept < i {
                    self.active.swap(kept, i);
                }
                kept += 1;
            }
            self.active.truncate(kept);

            self.pos += 1;
            if let Some(head) = self.active.first() {
                if tid < head.tid {
                    (self.tid, self.pos) = (head.tid, head.start);
                } else if pos < head.start {
                    self.pos = head.start;
                }
            }
            if depth > 0 {
                let pos = i32::try_from(pos).unwrap_or(i32::MAX);
                return Some(Column { tid, pos, depth });
            }
        }
        None
    }

    /// Takes the incoming read.
    fn push(&mut self) -> Result<(), Disorder> {
        let read = &self.incoming;
        let too_deep = (self.tid, self.pos) == (read.tid, read.pos)
            && self.active.len() as i64 + 1 > self.max_depth;
        if read.tid < 0 || read.flag & FUNMAP != 0 || too_deep {
            forget_mate(&mut self.mates, read);
            return Ok(());
        }
        let node = Node {
            slot: self.tail,
            tid: read.tid,
            start: read.pos,
            end: read.pos + read.cigar_lengths().1,
            op: None,
            first: read.pos,
            last: i64::MIN,
            query: 0,
            is_match: false,
            is_refskip: false,
        };
        let place = &mut self.slots[self.tail as usize];
        match Arc::get_mut(place) {
            Some(read) => mem::swap(read.borrow_mut(), &mut self.incoming),
            None => *place = Arc::new(mem::take(&mut self.incoming).into()),
        }
        if (node.tid, node.start) < (self.max_tid, self.max_pos) {
            let what = match node.tid < self.max_tid {
                true => "chromosomes",
                false => "reads",
            };
            error!(
                "bam_plp_push",
                "The input is not sorted ({what} out of order)"
            );
            return Err(Disorder);
        }
        (self.max_tid, self.max_pos) = (node.tid, node.start);
        if node.end > self.pos || node.tid > self.tid {
            self.join_mate(&node)?;
            self.active.push(node);
            self.tail = self.free.pop().unwrap_or_else(|| {
                self.slots.push(Arc::default());
                self.slots.len() as u32 - 1
            });
        }
        Ok(())
    }

    /// Keeps the read until its mate comes, or lowers the qualities of one of
    /// them if it is already there.
    fn join_mate(&mut self, node: &Node) -> Result<(), Disorder> {
        let Some(mates) = &mut self.mates else {
            return Ok(());
        };
        let read: &Record = (*self.slots[node.slot as usize]).borrow();
        if read.flag & FMUNMAP != 0
            || read.flag & FPROPER_PAIR == 0
            || (read.mtid >= 0 && read.tid != read.mtid)
            || (read.isize.abs() >= 2 * i64::from(read.l_seq) && read.mpos >= node.end)
        {
            return Ok(());
        }
        if let Some(first) = mates.remove(read.qname()) {
            let pair = [first as usize, node.slot as usize];
            let Ok([first, second]) = self.slots.get_disjoint_mut(pair) else {
                return Ok(());
            };
            let (first, second) = (Arc::make_mut(first), Arc::make_mut(second));
            return tweak_overlap(first.borrow_mut(), second.borrow_mut());
        }
        if read.mpos >= read.pos || (read.flag & FPAIRED != 0 && read.mpos == -1) {
            mates.insert(read.qname().to_vec(), node.slot);
        }
        Ok(())
    }
}

fn forget_mate(mates: &mut Option<HashMap<Vec<u8>, u32>>, read: &Record) {
    if let Some(mates) = mates {
        if !mates.is_empty() && read.flag & (FUNMAP | FPROPER_PAIR) == FPROPER_PAIR {
            mates.remove(read.qname());
        }
    }
}

/// The matches of a read, from one to the next.
struct Matches {
    cigar: Vec<u32>,
    start: i64,
    /// Index of the operation.
    op: usize,
    /// Position in the operation.
    within: i64,
    /// Position in the read.
    query: i64,
    /// Position from the start of the read on the reference.
    offset: i64,
}

impl Matches {
    fn new(read: &Record) -> Self {
        Self {
            cigar: read.cigar().collect(),
            start: read.pos,
            op: 0,
            within: 0,
            query: 0,
            offset: 0,
        }
    }

    fn position(&self) -> i64 {
        self.start + self.offset
    }

    /// Goes to the first match at `position` or after it. False if there is none.
    fn seek(&mut self, position: i64) -> Result<bool, Disorder> {
        let mut left = position - self.start;
        if left < 0 {
            return Ok(false);
        }
        while let Some(&op) = self.cigar.get(self.op) {
            let length = i64::from(op >> 4);
            match op & 0xf {
                0 | 7 | 8 => {
                    left -= length;
                    if left < 0 {
                        self.within = length + left;
                        self.query += self.within;
                        self.offset += self.within;
                        return Ok(true);
                    }
                    self.query += length;
                    self.offset += length;
                }
                INS | SOFT_CLIP => self.query += length,
                DEL | REF_SKIP => {
                    left = (left - length).max(0);
                    self.offset += length;
                }
                5 | PAD => {}
                _ => return Err(Disorder),
            }
            self.op += 1;
        }
        Ok(false)
    }

    fn advance(&mut self) -> Result<bool, Disorder> {
        while let Some(&op) = self.cigar.get(self.op) {
            let length = i64::from(op >> 4);
            match op & 0xf {
                0 | 7 | 8 => {
                    if self.within < length - 1 {
                        self.query += 1;
                        self.within += 1;
                        self.offset += 1;
                        return Ok(true);
                    }
                }
                INS | SOFT_CLIP => self.query += length,
                DEL | REF_SKIP => self.offset += length,
                5 | PAD => {}
                _ => return Err(Disorder),
            }
            self.within = -1;
            self.op += 1;
        }
        Ok(false)
    }

    /// Advances to `position` or after it.
    fn advance_to(&mut self, position: i64) -> Result<bool, Disorder> {
        while self.position() < position {
            if !self.advance()? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn after_deletion(&self) -> bool {
        self.op > 0 && self.cigar[self.op - 1] & 0xf == DEL
    }
}

/// Which read of a pair keeps its quality depends on their name only.
fn first_wins(name: &[u8]) -> bool {
    let hash = |h: u32, c: &u8| (h << 5).wrapping_sub(h).wrapping_add(*c as i8 as u32);
    let mut key = name.iter().fold(0, hash);
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key & 1 == 1
}

/// Where two reads of a pair cover the same base, gives the quality of both to
/// one of them (`tweak_overlap_quality`).
fn tweak_overlap(a: &mut Record, b: &mut Record) -> Result<(), Disorder> {
    let (mut at_a, mut at_b) = (Matches::new(a), Matches::new(b));
    let mut position = b.pos;
    if !at_a.seek(position)? || !at_b.seek(position)? {
        return Ok(());
    }
    let keep_a = first_wins(a.qname());
    let base = |read: &Record, i: usize| {
        let pair = read.seq_onwards().get(i / 2).copied().unwrap_or(0);
        pair >> (4 * (1 - i % 2)) & 0xf
    };
    let less = |quality: u8| (f64::from(quality) * 0.8) as u8;
    let lower = |read: &mut Record, i: i64, keep: bool| {
        if let Some(quality) = read.qual_mut().get_mut(i as usize) {
            *quality = if keep { less(*quality) } else { 0 };
        }
    };
    while at_a.advance_to(position)? && at_b.advance_to(position)? {
        position = position.max(at_a.position()).max(at_b.position()) + 1;
        // The bases that face a deletion count as mismatches.
        if at_a.position() < at_b.position() && at_b.after_deletion() {
            while at_a.position() < at_b.position() {
                lower(a, at_a.query, keep_a);
                if !at_a.advance()? {
                    return Ok(());
                }
            }
        } else if at_a.position() != at_b.position() {
            if !at_a.after_deletion() {
                continue;
            }
            loop {
                lower(b, at_b.query, !keep_a);
                if !at_b.advance()? {
                    return Ok(());
                }
                if at_b.position() >= at_a.position() {
                    break;
                }
            }
        }
        let (i, j) = (at_a.query as usize, at_b.query as usize);
        if i > a.l_seq as usize || j > b.l_seq as usize {
            return Err(Disorder);
        }
        let same = base(a, i) == base(b, j);
        let (Some(qa), Some(qb)) = (a.qual_mut().get_mut(i), b.qual_mut().get_mut(j)) else {
            continue;
        };
        (*qa, *qb) = if same {
            let sum = (u16::from(*qa) + u16::from(*qb)).min(200) as u8;
            if keep_a {
                (sum, 0)
            } else {
                (0, sum)
            }
        } else if *qa > *qb || (*qa == *qb && keep_a) {
            (less(*qa), 0)
        } else {
            (0, less(*qb))
        };
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::sam::pack_bases;
    use std::io;

    fn read(name: &[u8], pos: i64, cigar: &[u32], bases: &[u8]) -> io::Result<Record> {
        let mut read = Record {
            tid: 0,
            pos,
            ..Record::default()
        };
        let mut packed = Vec::new();
        pack_bases(bases, &mut packed);
        read.set_qname(name)?;
        read.set_packed_seq(&packed, bases.len())?;
        read.set_cigar(cigar)?;
        read.qual_mut().fill(30);
        Ok(read)
    }

    /// Position of each column, with what `show` gives for its reads.
    fn columns<T>(
        reads: Vec<Record>,
        show: impl Fn(&Entry, &Record) -> T,
    ) -> Result<Vec<(i32, Vec<T>)>, Disorder> {
        let mut reads = reads.into_iter();
        let mut pileup = Pileup::<Record>::new(100, true);
        let mut out = Vec::new();
        while let Some(column) = pileup.advance(|record| {
            let read = reads.next();
            Ok::<_, Disorder>(read.map(|read| *record = read).is_some())
        })? {
            let entries = pileup.entries(column.depth);
            out.push((column.pos, entries.map(|(e, read)| show(e, read)).collect()));
        }
        Ok(out)
    }

    #[test]
    fn a_column_tells_the_gaps_that_follow_it() -> io::Result<()> {
        // 1S2M1I1M2D1M
        let cigar = [1 << 4 | 4, 2 << 4, 1 << 4 | 1, 1 << 4, 2 << 4 | 2, 1 << 4];
        let reads = vec![read(b"a", 10, &cigar, b"ACGTAC")?];
        let shown = columns(reads, |e, _| {
            (e.qpos, e.indel, e.is_del, e.is_head, e.is_tail)
        });
        let expected = [
            (10, (1, 0, false, true, false)),
            (11, (2, 1, false, false, false)),
            (12, (4, -2, false, false, false)),
            (13, (5, 0, true, false, false)),
            (14, (5, 0, true, false, false)),
            (15, (5, 0, false, false, true)),
        ];
        let expected = expected.map(|(pos, entry)| (pos, vec![entry]));
        assert_eq!(shown.ok().as_deref(), Some(&expected[..]));
        Ok(())
    }

    #[test]
    fn one_read_of_a_pair_keeps_its_quality() -> io::Result<()> {
        let mut first = read(b"a", 5, &[8 << 4], b"CATTGCAA")?;
        (first.flag, first.mtid, first.mpos, first.isize) = (99, 0, 9, 12);
        let mut second = read(b"a", 9, &[8 << 4], b"ACAAGCTT")?;
        (second.flag, second.mtid, second.mpos, second.isize) = (147, 0, 5, -12);
        second.qual_mut().fill(20);
        let quality = |e: &Entry, read: &Record| read.qual()[e.qpos as usize];
        let shown = columns(vec![first, second], quality).unwrap_or_default();
        let shown: Vec<_> = shown.into_iter().map(|(_, column)| column).collect();
        let mut expected = vec![vec![30]; 4];
        expected.push(vec![24, 0]);
        expected.extend(vec![vec![0, 50]; 3]);
        expected.extend(vec![vec![20]; 4]);
        assert_eq!(shown, expected);
        Ok(())
    }

    #[test]
    fn unsorted_reads_are_refused() -> io::Result<()> {
        let at = |pos| read(b"a", pos, &[2 << 4], b"AC");
        assert!(columns(vec![at(5)?, at(4)?], |_, _| ()).is_err());
        Ok(())
    }
}
