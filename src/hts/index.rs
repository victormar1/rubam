//! BAI, CSI and TBI indexes: reading, querying, building and writing.

use super::{
    bins::{Bin, Bins},
    file::{HtsReader, HtsWriter},
    tbx,
};
use std::{
    fs::File,
    io::{self, Read, Write},
    path::Path,
};

/// Special targets of a query, with htslib's values.
pub const NOCOOR: i32 = -2;
pub const START: i32 = -3;
pub const NONE: i32 = -5;

pub const MAX_POS: i64 = i64::MAX >> 1;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexKind {
    Bai,
    Csi,
    Tbi,
}

impl IndexKind {
    pub fn extension(self) -> &'static str {
        match self {
            Self::Bai => "bai",
            Self::Csi => "csi",
            Self::Tbi => "tbi",
        }
    }
}

#[derive(Clone, Debug, Default)]
struct Reference {
    seen: bool,
    bins: Bins,
    linear: Vec<u64>,
}

/// Counts htslib keeps for one reference.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub mapped: u64,
    pub unmapped: u64,
}

#[derive(Clone, Debug)]
pub struct Index {
    pub kind: IndexKind,
    min_shift: u32,
    levels: u32,
    references: Vec<Reference>,
    /// Records without coordinate, at the end of the file.
    pub unplaced: u64,
    /// Tabix configuration and sequence names, or any CSI auxiliary data.
    pub meta: Vec<u8>,
    build: Build,
}

#[derive(Clone, Debug)]
struct Build {
    last_bin: u32,
    save_bin: u32,
    last_tid: i32,
    save_tid: i32,
    last_position: i64,
    last_offset: u64,
    save_offset: u64,
    first_offset: u64,
    mapped: u64,
    unmapped: u64,
}

const NO_BIN: u32 = u32::MAX;
const UNSET: u64 = u64::MAX;
// Bins smaller than this many bytes are merged into their parent.
const SMALL_BIN: u64 = 0x10000;

fn invalid(reason: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason.into())
}

fn first_bin(level: u32) -> u32 {
    ((1u32 << (3 * level)) - 1) / 7
}

fn parent(bin: u32) -> u32 {
    (bin - 1) >> 3
}

fn level_of(mut bin: u32) -> u32 {
    let mut level = 0;
    while bin > 0 {
        level += 1;
        bin = parent(bin);
    }
    level
}

/// Leftmost bin of the lowest level under `bin`, as a window number.
fn bottom(bin: u32, levels: u32) -> u64 {
    let level = level_of(bin);
    u64::from(bin - first_bin(level)) << ((levels - level) * 3)
}

/// Smallest bin that contains `[start, end)`.
pub fn reg2bin(start: i64, end: i64, min_shift: u32, levels: u32) -> u32 {
    let end = end - 1;
    let mut shift = min_shift;
    let mut offset = first_bin(levels);
    let mut level = levels;
    while level > 0 {
        if start >> shift == end >> shift {
            return (i64::from(offset) + (start >> shift)) as u32;
        }
        level -= 1;
        shift += 3;
        offset -= 1 << (level * 3);
    }
    0
}

/// Shift and depth of a CSI index able to hold a reference of that length.
pub fn csi_settings(longest: i64, min_shift: u32, levels: u32) -> (u32, u32) {
    const MAX_LEVELS: u32 = 9;
    let longest_reach = 1i64 << 62;
    let needed = longest.saturating_add(256).min(longest_reach);
    let reach = |shift: u32, levels: u32| 1i64 << (shift + levels * 3).min(62);
    let (mut shift, mut depth) = (min_shift, levels.min(MAX_LEVELS));
    if needed <= reach(min_shift, MAX_LEVELS) {
        while needed > reach(shift, depth) {
            depth += 1;
        }
    } else {
        depth = MAX_LEVELS;
        while needed > reach(shift, depth) {
            shift += 1;
        }
    }
    (shift, depth)
}

struct Fields<'a, R>(&'a mut R);

impl<R: Read> Fields<'_, R> {
    fn u32(&mut self) -> io::Result<u32> {
        let mut b = [0; 4];
        self.0.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }

    fn u64(&mut self) -> io::Result<u64> {
        let mut b = [0; 8];
        self.0.read_exact(&mut b)?;
        Ok(u64::from_le_bytes(b))
    }

    fn count(&mut self) -> io::Result<usize> {
        usize::try_from(self.u32()? as i32).map_err(|_| invalid("invalid index"))
    }

    fn bytes(&mut self, n: usize) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        (&mut *self.0).take(n as u64).read_to_end(&mut out)?;
        if out.len() == n {
            Ok(out)
        } else {
            Err(invalid("truncated index"))
        }
    }
}

impl Index {
    pub fn new(kind: IndexKind, first_offset: u64, min_shift: u32, levels: u32) -> Self {
        Self {
            kind,
            min_shift,
            levels,
            references: Vec::new(),
            unplaced: 0,
            meta: Vec::new(),
            build: Build {
                last_bin: NO_BIN,
                save_bin: NO_BIN,
                last_tid: -1,
                save_tid: -1,
                last_position: i64::from(u32::MAX),
                last_offset: first_offset,
                save_offset: first_offset,
                first_offset,
                mapped: 0,
                unmapped: 0,
            },
        }
    }

    /// Gives the index at least `n` references.
    pub fn with_references(mut self, n: usize) -> Self {
        if self.references.len() < n {
            self.references.resize_with(n, Reference::default);
        }
        self
    }

    pub fn len(&self) -> usize {
        self.references.len()
    }

    fn bin_count(&self) -> u32 {
        first_bin(self.levels + 1)
    }

    fn meta_bin(&self) -> u32 {
        self.bin_count() + 1
    }

    /// Largest position the index can hold.
    pub fn max_position(&self) -> i64 {
        1i64 << (self.min_shift + 3 * self.levels).min(62)
    }

    /// Mapped and unmapped records of a reference, when the index has them.
    pub fn counts(&self, tid: usize) -> Option<Counts> {
        let bin = self.references.get(tid)?.bins.get(self.meta_bin())?;
        let &(mapped, unmapped) = bin.chunks.get(1)?;
        Some(Counts { mapped, unmapped })
    }

    pub fn load(path: &Path) -> io::Result<Self> {
        Self::read(&mut HtsReader::open(path, 1)?.0)
    }

    pub fn read(reader: &mut impl Read) -> io::Result<Self> {
        let mut r = Fields(reader);
        let magic = r.bytes(4)?;
        let (mut index, n) = match &magic[..] {
            b"BAI\x01" => {
                let n = r.count()?;
                (Self::new(IndexKind::Bai, 0, 14, 5), n)
            }
            b"TBI\x01" => {
                let n = r.count()?;
                let mut meta = r.bytes(28)?;
                let size = u32::from_le_bytes([meta[24], meta[25], meta[26], meta[27]]);
                meta.extend(r.bytes(size as usize)?);
                let mut index = Self::new(IndexKind::Tbi, 0, 14, 5);
                index.meta = meta;
                (index, n)
            }
            b"CSI\x01" => {
                let (min_shift, levels, size) = (r.u32()?, r.u32()?, r.u32()?);
                if levels > 9 || min_shift > 62 {
                    return Err(invalid("invalid CSI index"));
                }
                let meta = r.bytes(size as usize)?;
                let mut index = Self::new(IndexKind::Csi, 0, min_shift, levels);
                index.meta = meta;
                let n = r.count()?;
                (index, n)
            }
            _ => return Err(invalid("not a BAI, CSI or TBI index")),
        };
        for _ in 0..n {
            let reference = index.read_reference(&mut r)?;
            index.references.push(reference);
        }
        index.unplaced = match r.u64() {
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => 0,
            Err(e) => return Err(e),
        };
        Ok(index)
    }

    fn read_reference<R: Read>(&self, r: &mut Fields<'_, R>) -> io::Result<Reference> {
        let mut reference = Reference {
            seen: true,
            ..Reference::default()
        };
        for _ in 0..r.count()? {
            let key = r.u32()?;
            let mut bin = Bin::default();
            if self.kind == IndexKind::Csi {
                bin.first_offset = r.u64()?;
            }
            for _ in 0..r.count()? {
                bin.chunks.push((r.u64()?, r.u64()?));
            }
            if reference.bins.contains(key) {
                return Err(invalid("duplicate bin in index"));
            }
            *reference.bins.entry(key) = bin;
        }
        if self.kind != IndexKind::Csi {
            for _ in 0..r.count()? {
                reference.linear.push(r.u64()?);
            }
            // Old tools leave holes: everything after the first entry is filled.
            if let Some(first) = reference.linear.iter().position(|&v| v != 0) {
                for i in (first + 1..reference.linear.len()).rev() {
                    if reference.linear[i - 1] == 0 {
                        reference.linear[i - 1] = reference.linear[i];
                    }
                }
            }
            self.first_offsets(&mut reference);
        }
        Ok(reference)
    }

    fn first_offsets(&self, reference: &mut Reference) {
        let n = self.bin_count();
        for i in (1..reference.linear.len()).rev() {
            if reference.linear[i - 1] == UNSET {
                reference.linear[i - 1] = reference.linear[i];
            }
        }
        for (key, bin) in reference.bins.iter_mut() {
            bin.first_offset = if key < n {
                usize::try_from(bottom(key, self.levels))
                    .ok()
                    .and_then(|i| reference.linear.get(i).copied())
                    .unwrap_or(0)
            } else {
                0
            };
        }
    }

    fn insert(&mut self, tid: i32, bin: u32, chunk: (u64, u64)) {
        if let Some(reference) = usize::try_from(tid)
            .ok()
            .and_then(|i| self.references.get_mut(i))
        {
            reference.seen = true;
            reference.bins.entry(bin).chunks.push(chunk);
        }
    }

    /// Adds the record `[start, end)` that ends at `offset` in the file.
    pub fn push(
        &mut self,
        tid: i32,
        mut start: i64,
        mut end: i64,
        offset: u64,
        mapped: bool,
    ) -> io::Result<()> {
        if tid < 0 {
            (start, end) = (-1, 0);
        }
        let limit = self.max_position();
        if tid >= 0 && (start > limit || end > limit) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                if self.kind == IndexKind::Csi {
                    format!("Region {start}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth")
                } else {
                    format!("Region {start}..{end} cannot be stored in a {} index. Try using a csi index", self.kind.extension())
                },
            ));
        }
        if let Ok(i) = usize::try_from(tid) {
            if self.references.len() <= i {
                self.references.resize_with(i + 1, Reference::default);
            }
        }
        if self.build.last_tid != tid {
            if tid >= 0 && self.unplaced > 0 {
                return Err(invalid(format!(
                    "NO_COOR reads not in a single block at the end {tid} {}",
                    self.build.last_tid
                )));
            }
            if usize::try_from(tid).is_ok_and(|i| self.references[i].seen) {
                return Err(invalid("Chromosome blocks not continuous"));
            }
            self.build.last_tid = tid;
            self.build.last_bin = NO_BIN;
        } else if tid >= 0 && self.build.last_position > start {
            return Err(invalid(format!(
                "Unsorted positions on sequence #{}: {} followed by {}",
                tid + 1,
                self.build.last_position + 1,
                start + 1
            )));
        }
        if end < start {
            return Err(invalid(format!(
                "Invalid record on sequence #{}: end {end} < begin {}",
                tid + 1,
                start + 1
            )));
        }
        if let Ok(i) = usize::try_from(tid) {
            start = start.max(0);
            end = end.max(1);
            let reference = &mut self.references[i];
            reference.seen = true;
            let first = (start >> self.min_shift) as usize;
            let last = ((end - 1) >> self.min_shift) as usize;
            if reference.linear.len() <= last {
                reference.linear.resize(last + 1, UNSET);
            }
            // An empty record at a window edge covers no window.
            for slot in reference.linear.iter_mut().take(last + 1).skip(first) {
                if *slot == UNSET {
                    *slot = self.build.last_offset;
                }
            }
        } else {
            self.unplaced += 1;
        }
        let bin = reg2bin(start, end, self.min_shift, self.levels);
        if self.build.last_bin != bin {
            let (save_tid, meta) = (self.build.save_tid, self.meta_bin());
            if self.build.save_bin != NO_BIN {
                let chunk = (self.build.save_offset, self.build.last_offset);
                self.insert(save_tid, self.build.save_bin, chunk);
                if self.build.last_bin == NO_BIN {
                    let span = (self.build.first_offset, self.build.last_offset);
                    let counts = (self.build.mapped, self.build.unmapped);
                    self.insert(save_tid, meta, span);
                    self.insert(save_tid, meta, counts);
                    self.build.mapped = 0;
                    self.build.unmapped = 0;
                    self.build.first_offset = self.build.last_offset;
                }
            }
            self.build.save_offset = self.build.last_offset;
            self.build.save_bin = bin;
            self.build.last_bin = bin;
            self.build.save_tid = tid;
        }
        if mapped {
            self.build.mapped += 1;
        } else {
            self.build.unmapped += 1;
        }
        self.build.last_offset = offset;
        self.build.last_position = start;
        Ok(())
    }

    /// Ends the construction. `end` is the offset after the last record.
    pub fn finish(&mut self, end: u64) {
        if self.build.save_tid >= 0 {
            let (tid, meta) = (self.build.save_tid, self.meta_bin());
            self.insert(tid, self.build.save_bin, (self.build.save_offset, end));
            self.insert(tid, meta, (self.build.first_offset, end));
            self.insert(tid, meta, (self.build.mapped, self.build.unmapped));
        }
        let mut references = std::mem::take(&mut self.references);
        for reference in &mut references {
            self.first_offsets(reference);
            if self.kind == IndexKind::Csi {
                reference.linear.clear();
            }
            self.compress(reference);
        }
        self.references = references;
    }

    fn compress(&self, reference: &mut Reference) {
        let n = self.bin_count();
        for level in (1..=self.levels).rev() {
            let first = first_bin(level);
            let keys: Vec<u32> = reference
                .bins
                .iter()
                .map(|(key, _)| key)
                .filter(|&k| k >= first && k < n)
                .collect();
            for key in keys {
                let Some(bin) = reference.bins.get_mut(key) else {
                    continue;
                };
                if level < self.levels {
                    bin.chunks.sort_unstable();
                }
                let (Some(head), Some(tail)) = (bin.chunks.first(), bin.chunks.last()) else {
                    continue;
                };
                if (tail.1 >> 16) - (head.0 >> 16) < SMALL_BIN
                    && reference.bins.contains(parent(key))
                {
                    let chunks = reference.bins.remove(key).unwrap_or_default().chunks;
                    if let Some(up) = reference.bins.get_mut(parent(key)) {
                        up.chunks.extend(chunks);
                    }
                }
            }
        }
        for (key, bin) in reference.bins.iter_mut() {
            if key >= n {
                continue;
            }
            if key == 0 {
                bin.chunks.sort_unstable();
            }
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(bin.chunks.len());
            for &(start, end) in &bin.chunks {
                match merged.last_mut() {
                    Some(last) if last.1 >> 16 >= start >> 16 => last.1 = last.1.max(end),
                    _ => merged.push((start, end)),
                }
            }
            bin.chunks = merged;
        }
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let file = Box::new(File::create(path)?);
        let mut out = if self.kind == IndexKind::Bai {
            HtsWriter::plain(file)
        } else {
            HtsWriter::bgzf(file, 6, 1)?
        };
        self.write(&mut out)?;
        out.finish()
    }

    pub fn write(&self, out: &mut impl Write) -> io::Result<()> {
        let count = |n: usize| -> io::Result<[u8; 4]> {
            i32::try_from(n)
                .map(i32::to_le_bytes)
                .map_err(|_| invalid("index too large"))
        };
        match self.kind {
            IndexKind::Bai => out.write_all(b"BAI\x01")?,
            IndexKind::Tbi => out.write_all(b"TBI\x01")?,
            IndexKind::Csi => {
                out.write_all(b"CSI\x01")?;
                out.write_all(&self.min_shift.to_le_bytes())?;
                out.write_all(&self.levels.to_le_bytes())?;
                out.write_all(&count(self.meta.len())?)?;
                out.write_all(&self.meta)?;
            }
        }
        // A VCF index only names the sequences that have records.
        let vcf = self.meta.len() >= 4 && self.meta[..4] == tbx::VCF.to_le_bytes();
        let written = |r: &&Reference| !vcf || r.seen;
        out.write_all(&count(self.references.iter().filter(written).count())?)?;
        if self.kind == IndexKind::Tbi {
            out.write_all(&self.meta)?;
        }
        for reference in self.references.iter().filter(written) {
            out.write_all(&count(reference.bins.len())?)?;
            for (key, bin) in reference.bins.iter() {
                out.write_all(&key.to_le_bytes())?;
                if self.kind == IndexKind::Csi {
                    out.write_all(&bin.first_offset.to_le_bytes())?;
                }
                out.write_all(&count(bin.chunks.len())?)?;
                for (start, end) in &bin.chunks {
                    out.write_all(&start.to_le_bytes())?;
                    out.write_all(&end.to_le_bytes())?;
                }
            }
            if self.kind != IndexKind::Csi {
                out.write_all(&count(reference.linear.len())?)?;
                for offset in &reference.linear {
                    out.write_all(&offset.to_le_bytes())?;
                }
            }
        }
        out.write_all(&self.unplaced.to_le_bytes())
    }

    fn special_offset(&self, tid: i32) -> Option<u64> {
        let spans = self
            .references
            .iter()
            .filter_map(|r| r.bins.get(self.meta_bin())?.chunks.first().copied());
        match tid {
            START => spans.map(|c| c.0).min(),
            NOCOOR => spans.map(|c| c.1).max(),
            _ => return Some(0),
        }
        .or((self.unplaced > 0).then_some(0))
    }

    /// Records that may overlap `[start, end)`. `None` when the target cannot
    /// be located, which is how htslib reports a file without such records.
    pub fn query(&self, tid: i32, start: i64, end: i64) -> Option<Query> {
        let mut query = Query {
            tid,
            start: start.max(0),
            end,
            chunks: Vec::new(),
            current: None,
            offset: 0,
            rest: None,
            finished: false,
        };
        if tid < 0 {
            query.rest = Some(self.special_offset(tid)?);
            query.finished = tid == NONE;
            return Some(query);
        }
        if end < query.start {
            return None;
        }
        query.chunks = self
            .references
            .get(tid as usize)
            .filter(|r| r.seen && query.start < self.max_position())
            .map(|r| self.chunks(r, query.start, end))
            .unwrap_or_default();
        query.finished = query.chunks.is_empty();
        Some(query)
    }

    fn chunks(&self, reference: &Reference, start: i64, end: i64) -> Vec<(u64, u64)> {
        let bins = &reference.bins;
        let window = (start >> self.min_shift) as usize;
        let unmapped = bins
            .get(self.meta_bin())
            .and_then(|b| b.chunks.get(1))
            .map_or(1, |c| c.1)
            > 0;
        // Offset before which no record can overlap.
        let mut bin = first_bin(self.levels) + window as u32;
        while bin > 0 && !bins.contains(bin) {
            let up = parent(bin);
            bin = if bin > (up << 3) + 1 { bin - 1 } else { up };
        }
        let found = bins.get(bin);
        let mut low = found.map_or(0, |b| b.first_offset);
        if let Some(&linear) = reference.linear.get(window) {
            low = low.max(linear);
            if unmapped {
                let before = reference.linear[..window]
                    .iter()
                    .rev()
                    .copied()
                    .find(|&v| v < low);
                low = before.unwrap_or(low);
                if let Some(b) = found {
                    if before.is_none() || low < b.first_offset {
                        low = b.first_offset;
                    }
                }
            }
        }
        // Offset after which records start to the right of the region.
        let mut high = u64::MAX;
        if end <= self.max_position() {
            let mut bin = first_bin(self.levels) + ((end - 1).max(0) >> self.min_shift) as u32 + 1;
            if bin >= self.bin_count() {
                bin = 0;
            }
            loop {
                while bin % 8 == 1 {
                    bin = parent(bin);
                }
                if bin == 0 {
                    break;
                }
                if let Some(chunk) = bins.get(bin).and_then(|b| b.chunks.first()) {
                    high = chunk.0;
                    break;
                }
                bin += 1;
            }
        }
        let end = end.min(self.max_position());
        if start >= end {
            return Vec::new();
        }
        let mut found = Vec::new();
        for (key, bin) in bins.iter().filter(|(k, _)| *k < self.bin_count()) {
            let level = level_of(key);
            let shift = self.min_shift + 3 * (self.levels - level);
            let at = i64::from(key - first_bin(level));
            if at < start >> shift || at > (end - 1) >> shift {
                continue;
            }
            found.extend(
                bin.chunks
                    .iter()
                    .filter(|c| c.1 > low && c.0 < high)
                    .map(|c| (c.0.max(low), c.1.min(high))),
            );
        }
        found.sort_unstable();
        // Contained, then overlapping, then adjacent chunks become one.
        let mut kept: Vec<(u64, u64)> = Vec::with_capacity(found.len());
        for chunk in found {
            if kept.last().is_none_or(|last| last.1 < chunk.1) {
                kept.push(chunk);
            }
        }
        for i in 1..kept.len() {
            if kept[i - 1].1 >= kept[i].0 {
                kept[i - 1].1 = kept[i].0;
            }
        }
        let mut merged: Vec<(u64, u64)> = Vec::with_capacity(kept.len());
        for chunk in kept {
            match merged.last_mut() {
                Some(last) if last.1 >> 16 == chunk.0 >> 16 => last.1 = chunk.1,
                _ => merged.push(chunk),
            }
        }
        merged
    }
}

/// Reference and half-open span of a record that was just read.
#[derive(Clone, Copy, Debug)]
pub struct Span {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
}

/// Position of a query in the file. Another reader may be used at every call.
#[derive(Clone, Debug)]
pub struct Query {
    pub tid: i32,
    pub start: i64,
    pub end: i64,
    chunks: Vec<(u64, u64)>,
    current: Option<usize>,
    offset: u64,
    rest: Option<u64>,
    finished: bool,
}

impl Query {
    /// Reads until a record overlaps the region. `read` returns `None` at the
    /// end of the file; the record itself stays wherever `read` has put it.
    pub fn next(
        &mut self,
        reader: &mut HtsReader,
        read: impl FnMut(&mut HtsReader) -> io::Result<Option<Span>>,
    ) -> io::Result<bool> {
        self.advance(reader, true, read)
    }

    /// Like `next`, but without `wait` it fails with `WouldBlock` instead of
    /// seeking. `read` may do the same, and the query can then be resumed.
    pub fn advance(
        &mut self,
        reader: &mut HtsReader,
        wait: bool,
        mut read: impl FnMut(&mut HtsReader) -> io::Result<Option<Span>>,
    ) -> io::Result<bool> {
        if self.finished {
            return Ok(false);
        }
        if let Some(offset) = self.rest {
            if offset != 0 {
                if !wait {
                    return Err(io::ErrorKind::WouldBlock.into());
                }
                reader.seek(offset)?;
                self.rest = Some(0);
            }
            self.finished = read(reader)?.is_none();
            return Ok(!self.finished);
        }
        loop {
            if self.current.is_none_or(|i| self.offset >= self.chunks[i].1) {
                let next = self.current.map_or(0, |i| i + 1);
                let Some(chunk) = self.chunks.get(next) else {
                    break;
                };
                if self.current.is_none_or(|i| self.chunks[i].1 != chunk.0) {
                    if !wait {
                        return Err(io::ErrorKind::WouldBlock.into());
                    }
                    reader.seek(chunk.0)?;
                    self.offset = reader.tell();
                }
                self.current = Some(next);
            }
            let Some(span) = read(reader)? else {
                break;
            };
            self.offset = reader.tell();
            if span.tid != self.tid || span.start >= self.end {
                break;
            }
            if span.end > self.start {
                return Ok(true);
            }
        }
        self.finished = true;
        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_match_the_specification() {
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(16383, 16385, 14, 5), 585);
        assert_eq!(reg2bin(-1, 0, 14, 5), 4680);
        assert_eq!(first_bin(6), 37449);
        assert_eq!(bottom(585, 5), 0);
        assert_eq!(bottom(4682, 5), 1);
        assert_eq!(csi_settings(249_000_000, 14, 5), (14, 5));
        assert_eq!(csi_settings(3_000_000_000, 14, 5), (14, 6));
        assert_eq!(csi_settings(1000, 2, 10), (2, 9));
        assert_eq!(csi_settings(i64::MAX, 14, 5), (35, 9));
    }
}
