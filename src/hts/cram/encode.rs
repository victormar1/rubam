//! Alignment records, encoded into the containers of a CRAM file.

use super::{
    block::{content, invalid, push_block, push_counter, push_itf8, ContainerHeader, Packed},
    codec::Values,
    decode::{
        base_index, op, template_lengths, Differences, Line, Series, Window, CF_DETACHED,
        CF_MATE_DOWNSTREAM, CF_NO_SEQ, CF_QUALITIES, FMREVERSE, FMUNMAP, FPAIRED, FREAD1, FREVERSE,
        MATE_REVERSE, MATE_UNMAPPED, SERIES, SUBSTITUTIONS,
    },
    md5,
    options::{Embed, Options},
    pack::{Kind, Packer},
    refs::References,
};
use crate::hts::{
    bam::{aux_size, find_aux, Record, FUNMAP},
    log::{error, warning},
    sam,
};
use std::{
    collections::{hash_map::Entry, HashMap},
    io,
    sync::{Arc, Mutex, PoisonError},
};

const FREAD2: u16 = 128;
const FSECONDARY: u16 = 256;
const FSUPPLEMENTARY: u16 = 2048;

/// Block of the embedded reference.
const EMBEDDED: i32 = 10;
/// Block of the sizes of the values of BB.
const SIZES: i32 = 42;
/// Longest sequence implied by the CIGAR of a read without one.
const MAX_IMPLIED: i64 = 100_000_000;
/// Longest reference made from the reads.
const MAX_OWN: i64 = 1 << 24;
/// What ends the texts of tags.
const TAG_END: u8 = b'\t';

/// Records of a container, whose order is that of the file.
#[derive(Default)]
pub struct Batch {
    /// Only the first `len` are used: the others keep their memory.
    pub records: Vec<Record>,
    pub len: usize,
    /// Where the slices end.
    pub ends: Vec<usize>,
    /// Whether the records can be on several references.
    pub several: bool,
    /// Number of records before this container.
    pub counter: i64,
}

/// What encoding needs besides the records.
pub struct Encoding {
    pub options: Options,
    pub groups: HashMap<Vec<u8>, i32>,
    pub refs: Arc<References>,
    /// Whether references are missing, and made from the reads instead.
    pub without_refs: bool,
    /// References that were looked for, and whether they can be used.
    pub usable: Mutex<HashMap<i32, bool>>,
}

/// Where the bases that are not written come from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Plan {
    /// They are all written.
    Nowhere,
    /// From the references of the header.
    Given,
    /// The same, which are written too.
    Embedded,
    /// From a consensus of the reads, which is written.
    Consensus,
}

/// How a record is tied to its mate.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Tie {
    Detached,
    /// The mate comes after that many records.
    Before(i32),
    After,
}

/// Whether readers will find the mate fields of two records from the other one.
fn are_mates(first: &Record, second: &Record) -> bool {
    let agree = |one: &Record, other: &Record| {
        let same = |mine: u16, its: u16| (one.flag & mine != 0) == (other.flag & its != 0);
        one.mtid == other.tid
            && one.mpos == other.pos
            && same(FMUNMAP, FUNMAP)
            && same(FMREVERSE, FREVERSE)
    };
    let both = first.flag & second.flag;
    let any = first.flag | second.flag;
    if first.tid != second.tid
        || any & (FSUPPLEMENTARY | FUNMAP) != 0
        || both & (FREAD1 | FREAD2) != 0
        || !agree(first, second)
        || !agree(second, first)
    {
        return false;
    }
    let line = |record: &Record| {
        let end = record.pos + record.cigar_lengths().1.max(1);
        Line::placed(record.flag, record.tid, record.pos + 1, end)
    };
    let mut lines = [line(first), line(second)];
    lines[0].mate_line = Some(1);
    template_lengths(&mut lines, 0).is_ok()
        && lines[0].length == Some(first.isize)
        && lines[1].length == Some(second.isize)
}

/// Finds the mates of a slice. If names are not kept, records whose template
/// may have others elsewhere stay detached.
fn ties(records: &[Record], lossy: bool) -> Vec<Tie> {
    let mut ties = vec![Tie::Detached; records.len()];
    let mut waiting = [HashMap::new(), HashMap::new()];
    for (i, record) in records.iter().enumerate() {
        if record.flag & FPAIRED == 0 {
            continue;
        }
        let waiting = &mut waiting[usize::from(record.flag & FSECONDARY != 0)];
        match waiting.entry(record.qname()) {
            Entry::Vacant(place) => {
                place.insert(i);
            }
            Entry::Occupied(place) => {
                let first = *place.get();
                if ties[first] == Tie::Detached && are_mates(&records[first], record) {
                    ties[first] = Tie::Before((i - first - 1) as i32);
                    ties[i] = Tie::After;
                }
            }
        }
    }
    if lossy {
        let mut counts = HashMap::new();
        for record in records {
            let split = find_aux(record.aux(), *b"SA").is_some();
            *counts.entry(record.qname()).or_insert(0) += if split { 3 } else { 1 };
        }
        for (tie, record) in ties.iter_mut().zip(records) {
            if counts[record.qname()] > 2 {
                *tie = Tie::Detached;
            }
        }
    }
    ties
}

/// Bases of the reference under an alignment, from its MD. Those that it does
/// not tell are 0. None if MD and the CIGAR disagree.
fn told_by_md(record: &Record, read: &[u8]) -> Option<Vec<u8>> {
    let (start, end) = find_aux(record.aux(), *b"MD")?;
    let mut md = record.aux()[start + 2..end]
        .strip_prefix(b"Z")?
        .strip_suffix(b"\0")?;
    let mut told = Vec::new();
    let (mut next, mut matches) = (0, 0);
    let count = |md: &mut &[u8]| {
        let digits = md.iter().take_while(|c| c.is_ascii_digit()).count();
        let (number, rest) = md.split_at(digits);
        *md = rest;
        number.iter().try_fold(0usize, |n, c| {
            n.checked_mul(10)?.checked_add(usize::from(c - b'0'))
        })
    };
    for op in record.cigar() {
        let n = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                let mut left = n;
                while left > 0 {
                    matches += count(&mut md)?;
                    let same = matches.min(left);
                    if same == 0 {
                        let (&base, rest) = md.split_first()?;
                        if !base.is_ascii_alphabetic() {
                            return None;
                        }
                        md = rest;
                        told.push(base.to_ascii_uppercase());
                        next += 1;
                        left -= 1;
                        continue;
                    }
                    let known = |&base: &u8| if base == b'=' { 0 } else { base };
                    told.extend(read.get(next..next + same)?.iter().map(known));
                    (next, left, matches) = (next + same, left - same, matches - same);
                }
            }
            op::DEL => {
                matches += count(&mut md)?;
                let bases = md.strip_prefix(b"^").filter(|_| matches == 0)?;
                let (bases, rest) = bases.split_at_checked(n)?;
                if !bases.iter().all(u8::is_ascii_alphabetic) {
                    return None;
                }
                told.extend(bases.iter().map(u8::to_ascii_uppercase));
                md = rest;
            }
            op::SKIP => told.resize(told.len() + n, 0),
            op::INS | op::SOFT => next += n,
            _ => {}
        }
    }
    matches += count(&mut md)?;
    (matches == 0 && md.is_empty()).then_some(told)
}

/// The reference on `[start, end)`: what the MD of the records tell, or the
/// most frequent base.
fn consensus(records: &[Record], start: i64, end: i64) -> Vec<u8> {
    let mut reference = vec![0; (end - start) as usize];
    let mut counts = Vec::new();
    let mut read = Vec::new();
    for record in records
        .iter()
        .filter(|r| r.flag & FUNMAP == 0 && r.l_seq > 0)
    {
        read.clear();
        sam::unpack_bases(record.packed_seq(), record.l_seq as usize, &mut read);
        let (mut next, mut at) = (0, (record.pos - start) as usize);
        if let Some(told) = told_by_md(record, &read) {
            for (base, told) in reference[at..].iter_mut().zip(told) {
                if told != 0 {
                    *base = told;
                }
            }
            continue;
        }
        counts.resize(reference.len(), [0u32; 4]);
        for op in record.cigar() {
            let n = (op >> 4) as usize;
            match op & 0xf {
                0 | 7 | 8 => {
                    let read = read.get(next..next + n).unwrap_or_default();
                    for (counts, &base) in counts[at..].iter_mut().zip(read) {
                        if let Some(count) = counts.get_mut(base_index(base)) {
                            *count += 1;
                        }
                    }
                    (next, at) = (next + n, at + n);
                }
                op::INS | op::SOFT => next += n,
                op::DEL | op::SKIP => at += n,
                _ => {}
            }
        }
    }
    counts.resize(reference.len(), [0; 4]);
    for (base, counts) in reference.iter_mut().zip(counts) {
        if *base == 0 {
            let most = counts.into_iter().max().unwrap_or(0);
            let place = counts.iter().position(|&n| n == most && n > 0);
            *base = b"ACGTN"[place.unwrap_or(4)];
        }
    }
    reference
}

/// The values of a series in a slice.
#[derive(Clone, Default)]
struct Column {
    data: Vec<u8>,
    count: usize,
    first: i32,
    varied: bool,
}

impl Column {
    #[inline]
    fn note(&mut self, value: i32) {
        if self.count == 0 {
            self.first = value;
        }
        self.varied |= value != self.first;
        self.count += 1;
    }

    #[inline]
    fn integer(&mut self, value: i32) {
        self.note(value);
        push_itf8(&mut self.data, value);
    }

    #[inline]
    fn byte(&mut self, value: u8) {
        self.note(value.into());
        self.data.push(value);
    }

    fn bytes(&mut self, values: &[u8]) {
        self.count += values.len();
        self.varied = true;
        self.data.extend_from_slice(values);
    }

    fn text(&mut self, value: &[u8]) {
        self.bytes(value);
        self.byte(0);
    }
}

/// A slice, before its values are compressed.
struct Part {
    columns: Vec<Column>,
    tags: Vec<Vec<u8>>,
    records: usize,
    bases: i64,
    first: i64,
    last: i64,
    embedded: Option<Vec<u8>>,
    md5: [u8; 16],
}

impl Default for Part {
    fn default() -> Self {
        Self {
            // The last one has the sizes of BB.
            columns: vec![Column::default(); SERIES.len() + 1],
            tags: Vec::new(),
            records: 0,
            bases: 0,
            first: i64::MAX,
            last: i64::MIN,
            embedded: None,
            md5: [0; 16],
        }
    }
}

/// What the CIGAR of a record gives.
struct Aligned {
    /// Bases of the read.
    size: usize,
    end: i64,
    mismatches: u32,
    /// Whether tools disagree on the MD and NM of the record.
    disputed: bool,
}

struct Encoder<'a> {
    encoding: &'a Encoding,
    plan: Plan,
    sorted: bool,
    several: bool,
    /// Whether the texts of tags have a size instead of an end.
    sized_texts: bool,
    /// Numbers of the tag lines, and all of them as they are written.
    lines: HashMap<Vec<u8>, i32>,
    dictionary: Vec<u8>,
    tags: Vec<[u8; 3]>,
    part: Part,
    // For the current record: names of the tags, bases, and MD.
    line: Vec<u8>,
    bases: Vec<u8>,
    md: Vec<u8>,
}

impl Encoding {
    /// Whether the bases of a reference can be had. Their MD5 must be right.
    fn is_usable(&self, tid: i32) -> io::Result<bool> {
        let mut usable = self.usable.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(&known) = usable.get(&tid) {
            return Ok(known);
        }
        let found = match self.refs.get(tid, 0, 1) {
            Ok(_) => true,
            Err(_) => {
                warning!("cram_encode_container", "Failed to load reference #{tid}");
                false
            }
        };
        let md5 = self.refs.md5(tid)?.filter(|_| found);
        if let Some(md5) = md5.filter(|_| !self.options.ignore_md5) {
            if md5::hex(md5::digest(&self.refs.get(tid, 0, i64::MAX)?)) != md5 {
                let name = self.refs.name(tid);
                let reason = format!("SQ header M5 tag discrepancy for reference '{name}'");
                error!("validate_md5", "{reason}");
                return Err(invalid(reason));
            }
        }
        usable.insert(tid, found);
        Ok(found)
    }

    /// Which reference the slices contain, unless the option decides otherwise.
    pub fn embed(&self) -> Embed {
        match self.options.embed_ref {
            Embed::No | Embed::Consensus => self.options.embed_ref,
            _ if self.without_refs => Embed::Consensus,
            embed => embed,
        }
    }

    fn plan(&self, batch: &Batch, sorted: bool) -> io::Result<Plan> {
        let records = &batch.records[..batch.len];
        if self.options.no_ref {
            return Ok(Plan::Nowhere);
        }
        let embed = self.embed();
        if batch.several {
            let mut last = -1;
            for record in records.iter().filter(|r| r.tid >= 0) {
                if record.tid != last
                    && (embed == Embed::Consensus || !self.is_usable(record.tid)?)
                {
                    return Ok(Plan::Nowhere);
                }
                last = record.tid;
            }
            return Ok(Plan::Given);
        }
        let tid = records.first().map_or(-1, |record| record.tid);
        if tid < 0 {
            return Ok(Plan::Given);
        }
        if embed != Embed::Consensus && self.is_usable(tid)? {
            return Ok(match embed {
                Embed::Given => Plan::Embedded,
                _ => Plan::Given,
            });
        }
        if embed == Embed::No {
            return Err(invalid(format!("Failed to load reference #{tid}")));
        }
        Ok(if sorted {
            Plan::Consensus
        } else {
            Plan::Nowhere
        })
    }

    /// The bytes of a container.
    pub fn container(&self, batch: &Batch) -> io::Result<Vec<u8>> {
        // Texts usually end with a mark, unless one of them has it.
        for sized_texts in [false, true] {
            if let Some(bytes) = self.encode(batch, sized_texts)? {
                return Ok(bytes);
            }
        }
        Err(invalid("tags that cannot be written"))
    }

    fn encode(&self, batch: &Batch, sized_texts: bool) -> io::Result<Option<Vec<u8>>> {
        let records = &batch.records[..batch.len];
        let tid = match records.first() {
            _ if batch.several => -2,
            Some(record) => record.tid,
            None => return Ok(Some(Vec::new())),
        };
        let mut sorted = !batch.several && records.is_sorted_by_key(|record| record.pos);
        let mut plan = self.plan(batch, sorted)?;
        let mut window = None;
        if tid >= 0 && plan != Plan::Nowhere {
            let start = records.iter().map(|r| r.pos).min().unwrap_or(0).max(0);
            let end = records
                .iter()
                .map(Record::end)
                .max()
                .unwrap_or(0)
                .max(start);
            let length = self.refs.length(tid)?;
            let bases = if plan != Plan::Consensus {
                self.refs.get(tid, start, end)?
            } else if end - start <= MAX_OWN && records[0].pos >= 0 {
                consensus(records, start, end).into()
            } else {
                plan = Plan::Nowhere;
                Vec::new().into()
            };
            let length = match plan {
                Plan::Consensus if length <= 0 => end,
                Plan::Consensus => length.min(end),
                _ => length,
            };
            window = (plan != Plan::Nowhere).then_some(Window {
                bases,
                start,
                length,
                more: None,
            });
        }
        // Positions that go back cannot be written as differences.
        sorted &= !batch.several;
        let mut encoder = Encoder {
            encoding: self,
            plan,
            sorted,
            several: batch.several,
            sized_texts,
            lines: HashMap::new(),
            dictionary: Vec::new(),
            tags: Vec::new(),
            part: Part::default(),
            line: Vec::new(),
            bases: Vec::new(),
            md: Vec::new(),
        };
        let mut parts = Vec::with_capacity(batch.ends.len());
        let mut current = tid;
        let mut start = 0;
        for &end in &batch.ends {
            let records = &records[start..end];
            start = end;
            let ties = ties(records, self.options.lossy_names);
            let mut last = match records.first() {
                Some(first) if self.starts(tid) => first.pos + 1,
                _ => 0,
            };
            for (record, tie) in records.iter().zip(ties) {
                if batch.several && record.tid != current {
                    current = record.tid;
                    window = None;
                    if current >= 0 && plan != Plan::Nowhere {
                        window = Some(Window {
                            bases: Vec::new().into(),
                            start: 0,
                            length: self.refs.length(current)?,
                            more: Some((&*self.refs, current, false)),
                        });
                    }
                }
                if !encoder.record(record, tie, &mut last, window.as_mut())? {
                    return Ok(None);
                }
            }
            let mut part = std::mem::take(&mut encoder.part);
            if let Some(window) = window.as_mut().filter(|_| tid >= 0) {
                let start = (part.first - 1).max(0);
                let size = part.last.min(window.length) - start;
                let bases = window.get(start, size.max(0))?;
                part.md5 = md5::digest(bases);
                if plan != Plan::Given && size > 0 {
                    // A read without a position comes before the first base.
                    let before = (start + 1 - part.first) as usize;
                    part.embedded = Some([&vec![b'N'; before], bases].concat());
                }
            }
            parts.push(part);
        }
        encoder.assemble(tid, batch.counter, &parts).map(Some)
    }

    /// Whether the slices of a reference tell where they start.
    fn starts(&self, tid: i32) -> bool {
        tid >= 0 || tid == -1 && self.options.version < (3, 1)
    }
}

fn small(value: i64) -> io::Result<i32> {
    i32::try_from(value).map_err(|_| invalid("position too large for a CRAM file"))
}

impl Encoder<'_> {
    fn column(&mut self, series: Series) -> &mut Column {
        &mut self.part.columns[series as usize]
    }

    /// Adds a record. False if the tags must be written another way.
    fn record(
        &mut self,
        record: &Record,
        tie: Tie,
        last: &mut i64,
        window: Option<&mut Window>,
    ) -> io::Result<bool> {
        let version = self.encoding.options.version;
        let mapped = record.flag & FUNMAP == 0;
        let start = small(record.pos + 1)?;
        if start < 0 || mapped && start == 0 {
            return Err(invalid("Mapped read with position <= 0 is disallowed"));
        }
        self.column(Series::BF)
            .integer((record.flag & 0xfff).into());
        if self.several {
            self.column(Series::RI).integer(record.tid);
        }
        let shift = if self.sorted { *last } else { 0 };
        self.column(Series::AP)
            .integer(small(i64::from(start) - shift)?);
        *last = start.into();
        self.bases.clear();
        let size = record.l_seq as usize;
        sam::unpack_bases(record.packed_seq(), size, &mut self.bases);
        let has_reference = window.is_some() && mapped;
        let mut aligned = Aligned {
            size,
            end: start.into(),
            mismatches: 0,
            disputed: false,
        };
        if mapped {
            aligned = self.features(record, window)?;
            self.column(Series::MQ).integer(record.mapq.into());
        } else {
            aligned.end = window.map_or(aligned.end, |window| aligned.end.min(window.length));
            let bases = std::mem::take(&mut self.bases);
            self.column(Series::BA).bytes(&bases);
            self.bases = bases;
        }
        self.column(Series::RL).integer(aligned.size as i32);
        if record.l_seq > 0 {
            self.column(Series::QS).bytes(record.qual());
        } else {
            let column = self.column(Series::QS);
            let end = column.data.len() + aligned.size;
            column.data.resize(end, 0xff);
            column.count += aligned.size;
            column.varied = true;
        }
        if !self.tags(record, has_reference, &aligned)? {
            return Ok(false);
        }
        let mut flags = CF_QUALITIES;
        if size == 0 && version.0 >= 3 {
            flags |= CF_NO_SEQ;
        }
        match tie {
            Tie::Detached => {
                flags |= CF_DETACHED;
                self.detached(record)?;
            }
            Tie::Before(distance) => {
                flags |= CF_MATE_DOWNSTREAM;
                self.column(Series::NF).integer(distance);
            }
            Tie::After => {}
        }
        if tie == Tie::Detached || !self.encoding.options.lossy_names {
            self.column(Series::RN).text(record.qname());
        }
        self.column(Series::CF).integer(flags);
        let part = &mut self.part;
        part.records += 1;
        part.bases += i64::from(record.l_seq);
        part.first = part.first.min(start.into());
        part.last = part.last.max(aligned.end);
        Ok(true)
    }

    fn detached(&mut self, record: &Record) -> io::Result<()> {
        // Readers take reads with these marks for paired ones.
        let paired = record.flag & FPAIRED != 0;
        let mark = |flag, mark| {
            if paired && record.flag & flag != 0 {
                mark
            } else {
                0
            }
        };
        let marks = mark(FMREVERSE, MATE_REVERSE) | mark(FMUNMAP, MATE_UNMAPPED);
        self.column(Series::MF).integer(marks);
        self.column(Series::NS).integer(record.mtid);
        self.column(Series::NP)
            .integer(small(record.mpos + 1)?.max(0));
        self.column(Series::TS).integer(small(record.isize)?);
        Ok(())
    }

    /// Writes the CIGAR, and what the read has that its reference does not.
    /// Leaves the text of MD in `self.md`.
    fn features(
        &mut self,
        record: &Record,
        mut window: Option<&mut Window>,
    ) -> io::Result<Aligned> {
        let major = self.encoding.options.version.0;
        let bases = std::mem::take(&mut self.bases);
        let mut text = std::mem::take(&mut self.md);
        text.clear();
        let mut md = Differences {
            text: &mut text,
            matches: Some(0),
            count: 0,
        };
        let columns = &mut self.part.columns;
        let mut count = 0;
        let mut position = 0;
        let mut feature = |columns: &mut Vec<Column>, code: u8, place: usize| {
            let place = place as i32 + 1;
            columns[Series::FC as usize].byte(code);
            columns[Series::FP as usize].integer(place - position);
            position = place;
            count += 1;
        };
        let mismatched = || invalid("CIGAR and query sequence are of different length");
        let has_bases = !bases.is_empty();
        if !has_bases && record.cigar_lengths().0 > MAX_IMPLIED {
            return Err(invalid("CIGAR query length is too long"));
        }
        let mut disputed = !has_bases;
        // The next base of the read, and of the reference, from 0.
        let mut next = 0;
        let mut at = record.pos;
        for op in record.cigar() {
            let n = (op >> 4) as usize;
            // The bases of this operation, or as many N.
            let read = |next: usize| bases.get(next..next + n).ok_or_else(mismatched);
            let size = n as i64;
            match op & 0xf {
                op::MATCH | 7 | 8 => {
                    let mut done = 0;
                    if has_bases {
                        let read = read(next)?;
                        let qualities = &record.qual()[next..next + n];
                        if let Some(window) = &mut window {
                            let inside = (window.length - at).clamp(0, size);
                            let known = window.get(at, inside)?;
                            done = known.len();
                            if known == &read[..done] && !known.contains(&b'N') {
                                md.add_matches(done);
                            } else {
                                for (i, (&base, &other)) in read.iter().zip(known).enumerate() {
                                    if base == other {
                                        // N is a mismatch to some tools only.
                                        disputed |= base == b'N';
                                        md.add_matches(1);
                                        continue;
                                    }
                                    md.mismatch(other);
                                    let row = base_index(other);
                                    let code = SUBSTITUTIONS[row].iter().position(|&b| b == base);
                                    if let Some(code) = code {
                                        feature(columns, b'X', next + i);
                                        columns[Series::BS as usize].byte(code as u8);
                                    } else {
                                        feature(columns, b'B', next + i);
                                        columns[Series::BA as usize].bytes(&[base]);
                                        columns[Series::QS as usize].bytes(&[qualities[i]]);
                                    }
                                }
                            }
                            disputed |= done < n;
                        }
                        if done < n && window.is_none() && major >= 3 {
                            feature(columns, b'b', next + done);
                            columns[SERIES.len()].integer((n - done) as i32);
                            columns[Series::BB as usize].bytes(&read[done..]);
                        } else {
                            for i in done..n {
                                feature(columns, b'B', next + i);
                                columns[Series::BA as usize].bytes(&[read[i]]);
                                columns[Series::QS as usize].bytes(&[qualities[i]]);
                            }
                        }
                    }
                    next += n;
                    at += size;
                }
                kind @ (op::INS | op::SOFT) => {
                    let unknown;
                    let read = if has_bases {
                        read(next)?
                    } else {
                        unknown = vec![b'N'; n];
                        &unknown
                    };
                    match (kind, read) {
                        (op::INS, &[base]) => {
                            feature(columns, b'i', next);
                            columns[Series::BA as usize].bytes(&[base]);
                        }
                        (op::INS, _) => {
                            feature(columns, b'I', next);
                            columns[Series::IN as usize].text(read);
                        }
                        _ => {
                            feature(columns, b'S', next);
                            columns[Series::SC as usize].text(read);
                        }
                    }
                    md.count += if kind == op::INS { n as u32 } else { 0 };
                    next += n;
                }
                op::DEL => {
                    if let Some(window) = &mut window {
                        let inside = (window.length - at).clamp(0, size);
                        md.end_matches();
                        md.text.push(b'^');
                        md.text.extend_from_slice(window.get(at, inside)?);
                        md.matches = Some(0);
                        disputed |= inside < size;
                    }
                    md.count += n as u32;
                    feature(columns, b'D', next);
                    columns[Series::DL as usize].integer(n as i32);
                    at += size;
                }
                op::SKIP => {
                    feature(columns, b'N', next);
                    columns[Series::RS as usize].integer(n as i32);
                    at += size;
                }
                op::HARD => {
                    feature(columns, b'H', next);
                    columns[Series::HC as usize].integer(n as i32);
                }
                op::PAD => {
                    feature(columns, b'P', next);
                    columns[Series::PD as usize].integer(n as i32);
                }
                other => return Err(invalid(format!("Unknown CIGAR op code {other}"))),
            }
        }
        if has_bases && next != bases.len() {
            return Err(mismatched());
        }
        columns[Series::FN as usize].integer(count);
        md.end_matches();
        let mismatches = md.count;
        // Match Record::end even when the entire read is clipped or inserted.
        // Its position must remain inside both the slice and container spans.
        let at = at.max(record.pos + 1);
        let end = window.map_or(at, |window| at.min(window.length));
        self.bases = bases;
        self.md = text;
        Ok(Aligned {
            size: next,
            end,
            mismatches,
            disputed,
        })
    }

    /// Writes the tags, but for those that readers find by themselves. False if
    /// a text has the mark that ends the others.
    fn tags(
        &mut self,
        record: &Record,
        has_reference: bool,
        aligned: &Aligned,
    ) -> io::Result<bool> {
        let options = &self.encoding.options;
        let computed = has_reference && record.l_seq > 0 && !aligned.disputed;
        let mut line = std::mem::take(&mut self.line);
        line.clear();
        let mut group = -1;
        let mut place = 0;
        let mut absent = 3;
        let mut aux = record.aux();
        while let [a, b, kind, rest @ ..] = aux {
            if *a == 0 {
                break;
            }
            let size = aux_size(*kind, rest).filter(|_| *kind != b'd');
            let size = size.ok_or_else(|| {
                let name = String::from_utf8_lossy(record.qname());
                invalid(format!("Unsupported tag in read \"{name}\""))
            })?;
            let (value, others) = rest.split_at(size);
            aux = others;
            match (&[*a, *b], kind) {
                (b"RG", b'Z') => {
                    let name = &value[..size - 1];
                    if let Some(&known) = self.encoding.groups.get(name) {
                        group = known;
                        continue;
                    }
                    let name = String::from_utf8_lossy(name);
                    warning!("cram_encode_aux", "Missing @RG header for RG \"{name}\"");
                }
                (b"MD", _) => {
                    absent &= !1;
                    if *kind == b'Z'
                        && computed
                        && !options.store_md
                        && value[..size - 1] == self.md[..]
                    {
                        continue;
                    }
                }
                (b"NM", _) => {
                    absent &= !2;
                    let number = sam::int_value(*kind, value);
                    if computed
                        && !options.store_nm
                        && number == Some(i64::from(aligned.mismatches))
                    {
                        continue;
                    }
                }
                _ => {}
            }
            place = self.tag([*a, *b, *kind], place);
            line.extend([*a, *b, *kind]);
            let column = &mut self.part.tags[place];
            match kind {
                b'Z' | b'H' if !self.sized_texts => {
                    if value.contains(&TAG_END) {
                        return Ok(false);
                    }
                    column.extend_from_slice(value);
                    column.push(TAG_END);
                }
                b'Z' | b'H' | b'B' => {
                    push_itf8(column, size as i32);
                    column.extend_from_slice(value);
                }
                _ => column.extend_from_slice(value),
            }
            place += 1;
        }
        if self.plan == Plan::Consensus && absent != 0 {
            // Readers must not add to the read what it does not have.
            place = self.tag(*b"cFC", place);
            line.extend(b"cFC");
            self.part.tags[place].push(absent);
        }
        let number = match self.lines.get(&line) {
            Some(&number) => number,
            None => {
                let number = self.lines.len() as i32;
                self.dictionary.extend_from_slice(&line);
                self.dictionary.push(0);
                self.lines.insert(line.clone(), number);
                number
            }
        };
        self.line = line;
        self.column(Series::TL).integer(number);
        self.column(Series::RG).integer(group);
        Ok(true)
    }

    /// Place of a tag, which is often the one that follows the last.
    fn tag(&mut self, name: [u8; 3], guess: usize) -> usize {
        let place = if self.tags.get(guess) == Some(&name) {
            guess
        } else {
            let known = self.tags.iter().position(|other| *other == name);
            known.unwrap_or_else(|| {
                self.tags.push(name);
                self.tags.len() - 1
            })
        };
        if self.part.tags.len() <= place {
            self.part.tags.resize(place + 1, Vec::new());
        }
        place
    }

    /// Compresses the slices, and puts them after what describes them.
    fn assemble(&self, tid: i32, counter: i64, parts: &[Part]) -> io::Result<Vec<u8>> {
        let options = &self.encoding.options;
        let major = options.version.0;
        let packer = Packer::new(options);
        let mut body = Vec::new();
        let (head, external) = self.compression(parts);
        push_block(
            &mut body,
            major,
            content::COMPRESSION_HEADER,
            0,
            &Packed::raw(&head),
        );
        let mut container = ContainerHeader {
            tid,
            counter,
            blocks: 1,
            ..ContainerHeader::default()
        };
        let mut span: Option<(i64, i64)> = None;
        for part in parts {
            let mut blocks: Vec<(i32, Packed)> = Vec::new();
            if let Some(bases) = &part.embedded {
                blocks.push((EMBEDDED, packer.pack(bases, Kind::Letters)));
            }
            let columns = part.columns.iter().zip(&external);
            for (column, (id, kind)) in columns.filter_map(|(c, e)| Some((c, (*e)?))) {
                if !column.data.is_empty() {
                    blocks.push((id, packer.pack(&column.data, kind)));
                }
            }
            for (data, name) in part.tags.iter().zip(&self.tags) {
                if !data.is_empty() {
                    let kind = fixed_size(name[2]).map_or(Kind::Other, Kind::Numbers);
                    blocks.push((tag_id(*name), packer.pack(data, kind)));
                }
            }
            let (mut start, mut size) = (0, 0);
            if self.encoding.starts(tid) {
                (start, size) = (part.first, (part.last - part.first + 1).max(0));
                let (first, last) = span.unwrap_or((start, start));
                span = Some((first.min(start), last.max(start + size)));
            }
            let mut head = Vec::new();
            push_itf8(&mut head, tid);
            push_itf8(&mut head, small(start)?);
            push_itf8(&mut head, small(size)?);
            push_itf8(&mut head, part.records as i32);
            let counter = container.counter + i64::from(container.records);
            push_counter(&mut head, major, counter);
            push_itf8(&mut head, blocks.len() as i32 + 1);
            push_itf8(&mut head, blocks.len() as i32);
            blocks.iter().for_each(|(id, _)| push_itf8(&mut head, *id));
            push_itf8(&mut head, part.embedded.as_ref().map_or(-1, |_| EMBEDDED));
            head.extend(part.md5);
            container.landmarks.push(body.len() as i32);
            container.blocks += blocks.len() as i32 + 2;
            container.records += part.records as i32;
            container.bases += part.bases;
            push_block(
                &mut body,
                major,
                content::SLICE_HEADER,
                0,
                &Packed::raw(&head),
            );
            push_block(&mut body, major, content::CORE, 0, &Packed::raw(&[]));
            for (id, packed) in &blocks {
                push_block(&mut body, major, content::EXTERNAL, *id, packed);
            }
        }
        if let Some((start, end)) = span {
            container.start = small(start)?;
            container.span = small(end - start)?;
        }
        container.size = body.len();
        let mut out = container.to_bytes(major);
        out.append(&mut body);
        Ok(out)
    }

    /// The compression header, and the blocks of the series that have some.
    fn compression(&self, parts: &[Part]) -> (Vec<u8>, Vec<Option<(i32, Kind)>>) {
        let options = &self.encoding.options;
        let mut out = Vec::new();
        let mut section = |count: usize, content: &[u8]| {
            let mut map = Vec::new();
            push_itf8(&mut map, count as i32);
            map.extend_from_slice(content);
            push_itf8(&mut out, map.len() as i32);
            out.append(&mut map);
        };
        let mut map = Vec::new();
        for (key, set) in [
            (b"RN", !options.lossy_names),
            (b"AP", self.sorted),
            (b"RR", self.plan == Plan::Given),
        ] {
            map.extend_from_slice(key);
            map.push(set.into());
        }
        map.extend_from_slice(b"SM");
        // The bases of `SUBSTITUTIONS`, in their order.
        map.extend([0b00_01_10_11; 5]);
        map.extend_from_slice(b"TD");
        push_itf8(&mut map, self.dictionary.len() as i32);
        map.extend_from_slice(&self.dictionary);
        section(5, &map);

        map.clear();
        let mut count = 0;
        let mut external = vec![None; SERIES.len() + 1];
        for &(series, key, values, id) in SERIES {
            let columns = || parts.iter().map(|part| &part.columns[series as usize]);
            let mut used = columns().filter(|column| column.count > 0);
            let first = used.next();
            // Readers expect the qualities, even if no record has a sequence.
            if first.is_none() && key != b"QS" {
                continue;
            }
            let constant = first.filter(|first| {
                !first.varied && used.all(|column| !column.varied && column.first == first.first)
            });
            map.extend_from_slice(key);
            count += 1;
            match (series, values) {
                (Series::BB, _) => {
                    external[SERIES.len()] = Some((SIZES, Kind::Other));
                    push_sized(&mut map, SIZES, id);
                }
                (_, Values::Arrays) => push_ended(&mut map, 0, id),
                _ => match constant {
                    Some(column) => {
                        push_constant(&mut map, column.first);
                        continue;
                    }
                    None => push_external(&mut map, id),
                },
            }
            let kind = match series {
                Series::RN => Kind::Names,
                Series::QS | Series::BA => Kind::Letters,
                _ => Kind::Other,
            };
            external[series as usize] = Some((id, kind));
        }
        section(count, &map);

        map.clear();
        for &name in &self.tags {
            let id = tag_id(name);
            push_itf8(&mut map, id);
            match (name[2], fixed_size(name[2])) {
                (_, Some(size)) => {
                    let mut codec = Vec::new();
                    push_constant(&mut codec, size as i32);
                    push_external(&mut codec, id);
                    push_codec(&mut map, 4, &codec);
                }
                (b'Z' | b'H', _) if !self.sized_texts => push_ended(&mut map, TAG_END, id),
                _ => push_sized(&mut map, id, id),
            }
        }
        section(self.tags.len(), &map);
        (out, external)
    }
}

fn tag_id([a, b, kind]: [u8; 3]) -> i32 {
    i32::from_be_bytes([0, a, b, kind])
}

/// Size of the values of a type, if they all have the same.
fn fixed_size(kind: u8) -> Option<usize> {
    match kind {
        b'Z' | b'H' | b'B' => None,
        _ => aux_size(kind, &[0; 8]),
    }
}

fn push_codec(out: &mut Vec<u8>, codec: u8, content: &[u8]) {
    out.push(codec);
    push_itf8(out, content.len() as i32);
    out.extend_from_slice(content);
}

fn push_external(out: &mut Vec<u8>, id: i32) {
    let mut content = Vec::new();
    push_itf8(&mut content, id);
    push_codec(out, 1, &content);
}

/// A Huffman code with one symbol, which takes no room.
fn push_constant(out: &mut Vec<u8>, value: i32) {
    let mut content = vec![1];
    push_itf8(&mut content, value);
    content.extend([1, 0]);
    push_codec(out, 3, &content);
}

/// Arrays that come after their size.
fn push_sized(out: &mut Vec<u8>, sizes: i32, values: i32) {
    let mut content = Vec::new();
    push_external(&mut content, sizes);
    push_external(&mut content, values);
    push_codec(out, 4, &content);
}

/// Arrays that come before a mark.
fn push_ended(out: &mut Vec<u8>, mark: u8, id: i32) {
    let mut content = vec![mark];
    push_itf8(&mut content, id);
    push_codec(out, 5, &content);
}
