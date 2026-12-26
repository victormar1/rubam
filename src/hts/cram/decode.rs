//! Slices of a container, decoded into alignment records.

use super::{
    block::{content, invalid, room, Block, Take},
    codec::{Codec, Slots, Streams, Values},
    md5,
    refs::{Bases, References},
};
use crate::hts::{
    bam::{consumes, Record, FUNMAP},
    sam,
};
use std::{io, ops::Range, sync::Arc};

pub const FPAIRED: u16 = 1;
pub const FMUNMAP: u16 = 8;
pub const FREVERSE: u16 = 16;
pub const FMREVERSE: u16 = 32;
pub const FREAD1: u16 = 64;

pub const CF_QUALITIES: i32 = 1;
pub const CF_DETACHED: i32 = 2;
pub const CF_MATE_DOWNSTREAM: i32 = 4;
pub const CF_NO_SEQ: i32 = 8;
const CF_TLEN: i32 = 16;

pub const MATE_REVERSE: i32 = 1;
pub const MATE_UNMAPPED: i32 = 2;

const MAX_NAME: usize = 254;
/// Bases taken at once when a slice has several references.
const AHEAD: i64 = 1 << 18;
/// Quality of the bases that have none when others do.
const FILLER: u8 = 30;

pub mod op {
    pub const MATCH: u32 = 0;
    pub const INS: u32 = 1;
    pub const DEL: u32 = 2;
    pub const SKIP: u32 = 3;
    pub const SOFT: u32 = 4;
    pub const HARD: u32 = 5;
    pub const PAD: u32 = 6;
}

macro_rules! series {
    ($($name:ident $key:literal $values:ident $id:literal,)*) => {
        /// The data series of a record.
        #[allow(clippy::upper_case_acronyms)]
        #[derive(Clone, Copy)]
        pub enum Series { $($name,)* }

        /// With their names, what they hold, and the blocks they are written to.
        pub const SERIES: &[(Series, &[u8; 2], Values, i32)] =
            &[$((Series::$name, $key, Values::$values, $id),)*];
    };
}

series! {
    BF b"BF" Integers 15, CF b"CF" Integers 16, RI b"RI" Integers 33,
    RL b"RL" Integers 25, AP b"AP" Integers 17, RG b"RG" Integers 18,
    RN b"RN" Arrays 11, MF b"MF" Integers 21, NS b"NS" Integers 20,
    NP b"NP" Integers 23, TS b"TS" Integers 22, NF b"NF" Integers 24,
    TL b"TL" Integers 32, FN b"FN" Integers 26, FC b"FC" Bytes 27,
    FP b"FP" Integers 28, DL b"DL" Integers 29, BA b"BA" Bytes 30,
    QS b"QS" Bytes 12, BS b"BS" Bytes 31, IN b"IN" Arrays 13, SC b"SC" Arrays 14,
    BB b"BB" Arrays 37, QQ b"QQ" Arrays 38, RS b"RS" Integers 34,
    PD b"PD" Integers 35, HC b"HC" Integers 36, MQ b"MQ" Integers 19,
    TC b"TC" Bytes 44, TN b"TN" Integers 39,
}

/// Data series, one bit each.
type Set = u32;

/// The tags, which are not in `SERIES`.
const TAGS: Set = 1 << 31;

const fn set(series: &[Series]) -> Set {
    let (mut all, mut i) = (0, 0);
    while i < series.len() {
        all |= 1 << series[i] as u32;
        i += 1;
    }
    all
}

/// Fields of a record, as the option `required_fields` numbers them.
mod field {
    pub const QNAME: u32 = 0x1;
    pub const POS: u32 = 0x8;
    pub const RNEXT: u32 = 0x40;
    pub const PNEXT: u32 = 0x80;
    pub const TLEN: u32 = 0x100;
    pub const SEQ: u32 = 0x200;
    pub const QUAL: u32 = 0x400;
    pub const AUX: u32 = 0x800;
}

/// The series that give each field, from the first one.
const FIELDS: [Set; 13] = {
    use Series::*;
    let cigar = set(&[FN, FP, FC, DL, IN, SC, HC, PD, RS, RL, BF]);
    [
        set(&[RN]),
        set(&[BF]),
        set(&[RI, BF]),
        set(&[AP, BF]),
        set(&[MQ]),
        cigar,
        set(&[CF, NF, RI, NS, BF]),
        set(&[CF, NF, AP, NP, BF]),
        cigar | set(&[CF, NF, AP, TS, MF, RI]),
        cigar | set(&[BA, BS, AP, BB]),
        cigar | set(&[AP, QS, QQ]),
        TAGS | set(&[RG, TL]),
        set(&[RG, BF]),
    ]
};

/// Series without which others cannot be read: each one of the first set needs
/// all of the second.
const NEEDS: [(Set, Set); 10] = {
    use Series::*;
    let features = set(&[RS, PD, HC, QS, IN, SC, BS, DL, BA, BB, QQ]);
    [
        (features, set(&[FC, FP])),
        (FIELDS[9], set(&[RL])),
        (set(&[FP]), set(&[FC])),
        (set(&[FC]), set(&[FN])),
        (TAGS, set(&[TL])),
        (set(&[MF, NS, NP, TS, NF]), set(&[CF])),
        (set(&[MQ]), set(&[BF])),
        (set(&[BS]), set(&[RI])),
        (set(&[BA, QS, BB, QQ]), set(&[BF, CF, RL])),
        (set(&[FN]), set(&[SC, IN, BB])),
    ]
};

/// For each reference base, the other ones.
pub const SUBSTITUTIONS: [[u8; 4]; 5] = [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"];

/// A tag of a tag line, with the place of its encoding.
#[derive(Clone, Copy)]
struct Tag {
    name: [u8; 3],
    codec: Option<usize>,
}

pub struct Compression {
    has_names: bool,
    has_deltas: bool,
    needs_reference: bool,
    /// Whether the qualities are in the order of the stored sequence.
    ordered_qualities: bool,
    /// For each reference base, the read base of each code.
    substitutions: [[u8; 4]; 5],
    lines: Vec<Vec<Tag>>,
    series: Vec<Option<Codec>>,
    tags: Vec<(i32, Codec)>,
    slots: Slots,
    /// Whether the names, bases, qualities and tags can be left out: their
    /// blocks have nothing else.
    separate: bool,
}

impl Compression {
    pub fn read(mut src: &[u8], major: u8) -> io::Result<Self> {
        let mut this = Self {
            has_names: false,
            has_deltas: true,
            needs_reference: true,
            ordered_qualities: true,
            substitutions: SUBSTITUTIONS,
            lines: Vec::new(),
            series: SERIES.iter().map(|_| None).collect(),
            tags: Vec::new(),
            slots: Slots::default(),
            separate: false,
        };
        let src = &mut src;
        let mut dictionary: &[u8] = &[];
        let mut map = section(src)?;
        for _ in 0..map.size()? {
            let key = map.cut(2)?;
            match key {
                b"SM" => {
                    let codes = map.cut(5)?;
                    for (bases, code) in this.substitutions.iter_mut().zip(codes) {
                        let others = *bases;
                        for (i, base) in others.into_iter().enumerate() {
                            bases[usize::from(code >> (6 - 2 * i) & 3)] = base;
                        }
                    }
                }
                b"TD" => {
                    let size = map.size()?;
                    dictionary = map.cut(size)?;
                }
                _ => {
                    let set = map.byte()? != 0;
                    match key {
                        b"RN" => this.has_names = set,
                        b"AP" => this.has_deltas = set,
                        b"RR" => this.needs_reference = set,
                        b"QO" => this.ordered_qualities = set,
                        _ => {}
                    }
                }
            }
        }
        let mut map = section(src)?;
        for _ in 0..map.size()? {
            let key = map.cut(2)?;
            match SERIES.iter().find(|(_, name, ..)| *name == key) {
                Some(&(series, _, values, _)) => {
                    // Some writers use the encoding of single bytes for TC.
                    let codec = Codec::read(&mut map, major, values, &mut this.slots)?;
                    this.series[series as usize] = Some(codec);
                }
                None => {
                    map.itf8()?;
                    section(&mut map)?;
                }
            }
        }
        let mut map = section(src)?;
        for _ in 0..map.size()? {
            let key = map.itf8()?;
            let codec = Codec::read(&mut map, major, Values::Arrays, &mut this.slots)?;
            this.tags.push((key, codec));
        }
        if let Some(dictionary) = dictionary.strip_suffix(&[0]) {
            this.lines = dictionary
                .split(|&c| c == 0)
                .map(|line| {
                    let names = line.chunks_exact(3);
                    names.map(|n| this.tag([n[0], n[1], n[2]])).collect()
                })
                .collect();
        }
        this.separate = this.is_separate();
        Ok(this)
    }

    fn is_separate(&self) -> bool {
        let is_extra = |i: usize| {
            [Series::RN, Series::BA, Series::QS]
                .iter()
                .any(|&series| series as usize == i)
        };
        let mut needed = Vec::new();
        let series = || self.series.iter().enumerate();
        for (_, codec) in series().filter(|(i, _)| !is_extra(*i)) {
            codec
                .iter()
                .for_each(|c| c.sources(&mut |slot| needed.push(slot)));
        }
        let extra = series()
            .filter(|(i, _)| is_extra(*i))
            .filter_map(|(_, codec)| codec.as_ref());
        let mut separate = true;
        for codec in extra.chain(self.tags.iter().map(|(_, codec)| codec)) {
            codec.sources(&mut |slot| separate &= slot.is_some() && !needed.contains(&slot));
        }
        separate
    }

    /// The series to read for some fields. Those that share a block with them are
    /// read too, or the values could not be told apart.
    fn series_of(&self, fields: u32, streams: &Streams) -> Set {
        if fields == 0 {
            return Set::MAX;
        }
        let bits = FIELDS.iter().enumerate();
        let mut wanted = bits
            .filter(|(i, _)| fields >> i & 1 != 0)
            .fold(0, |all, (_, series)| all | series);
        let mut used = vec![false; streams.len()];
        let mut core_used = false;
        let codecs = || self.series.iter().zip(SERIES);
        // Tags have their own series in the first version of the format.
        let codecs = || codecs().filter(|(_, (series, ..))| (*series as u32) < Series::TC as u32);
        loop {
            for (some, needed) in NEEDS {
                if wanted & some != 0 {
                    wanted |= needed;
                }
            }
            if !self.has_names && wanted & set(&[Series::RN]) != 0 {
                wanted |= set(&[Series::CF, Series::NF]);
            }
            let before = wanted;
            let mut mark = |slot: Option<usize>| match slot {
                Some(slot) => used[slot] = streams.has(slot),
                None => core_used = true,
            };
            for (codec, (series, ..)) in codecs() {
                if let Some(codec) = codec.as_ref().filter(|_| wanted & set(&[*series]) != 0) {
                    codec.sources(&mut mark);
                }
            }
            if wanted & TAGS != 0 {
                self.tags
                    .iter()
                    .for_each(|(_, codec)| codec.sources(&mut mark));
            }
            for (codec, (series, ..)) in codecs() {
                if let Some(codec) = codec {
                    codec.sources(&mut |slot| {
                        if slot.map_or(core_used, |slot| used[slot]) {
                            wanted |= set(&[*series]);
                        }
                    });
                }
            }
            for (_, codec) in &self.tags {
                codec.sources(&mut |slot| {
                    if slot.is_none_or(|slot| used[slot]) {
                        wanted |= TAGS;
                    }
                });
            }
            if wanted == before {
                return wanted;
            }
        }
    }

    fn tag(&self, name: [u8; 3]) -> Tag {
        let key = i32::from_be_bytes([0, name[0], name[1], name[2]]);
        Tag {
            name,
            codec: self.tags.iter().position(|(other, _)| *other == key),
        }
    }
}

/// Bytes preceded by their number.
fn section<'a>(src: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let size = src.size()?;
    src.cut(size)
}

/// The header of a slice.
struct Head {
    tid: i32,
    start: i32,
    span: i32,
    records: usize,
    counter: i64,
    blocks: usize,
    /// Block of the embedded reference, negative if none.
    reference: i32,
    md5: [u8; 16],
}

impl Head {
    fn read(mut src: &[u8], major: u8) -> io::Result<Self> {
        let src = &mut src;
        let (tid, start, span) = (src.itf8()?, src.itf8()?, src.itf8()?);
        let records = src.size()?;
        let counter = match major {
            1 => 0,
            2 => i64::from(src.itf8()?),
            _ => src.ltf8()?,
        };
        let blocks = src.size()?;
        src.array()?;
        let reference = src.itf8()?;
        let mut md5 = [0; 16];
        if major > 1 {
            md5.copy_from_slice(src.cut(16)?);
        }
        Ok(Self {
            tid,
            start,
            span,
            records,
            counter,
            blocks,
            reference,
            md5,
        })
    }
}

/// What is wanted of the next records. The other fields can be missing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum Detail {
    #[default]
    All,
    /// No base nor quality, which spares the reference sequences.
    NoBases,
    /// Positions for a Python iterator. Validate references as for a full read.
    CheckedPlaces,
    /// Only the flags, places, CIGARs and mates.
    Places,
}

/// What decoding needs besides the container.
#[derive(Clone)]
pub struct Context {
    pub major: u8,
    /// Whether the checksums must be right.
    pub check: bool,
    /// Whether MD and NM are computed when absent.
    pub add_md: bool,
    pub detail: Detail,
    /// The only fields to give, if they are not all wanted. The others take the
    /// values that htslib gives them.
    pub fields: Option<u32>,
    /// Start of the names of the reads that have none.
    pub prefix: Vec<u8>,
    pub groups: Vec<Vec<u8>>,
    pub refs: Arc<References>,
}

impl Context {
    /// Whether one of some fields is wanted.
    fn wants(&self, fields: u32) -> bool {
        self.fields.is_none_or(|wanted| wanted & fields != 0)
    }

    /// Adds the position to the fields, which finding a range needs.
    pub fn want_places(&mut self) {
        self.fields = self.fields.map(|fields| fields | field::POS);
    }
}

/// A record whose arrays are in the slice.
#[derive(Default)]
pub struct Line {
    pub flag: u16,
    pub tid: i32,
    /// Positions count from 1.
    pub start: i64,
    pub end: i64,
    mapq: u8,
    group: i32,
    mate_flags: i32,
    pub mate_line: Option<usize>,
    mate_tid: i32,
    mate_start: i64,
    pub length: Option<i64>,
    stored_length: Option<i64>,
    size: usize,
    /// Value of NM.
    mismatches: u32,
    name: Range<usize>,
    cigar: Range<usize>,
    bases: Range<usize>,
    qualities: usize,
    tags: Range<usize>,
}

impl Line {
    /// A record that only has its place, from 1 to `end`.
    pub fn placed(flag: u16, tid: i32, start: i64, end: i64) -> Self {
        Self {
            flag,
            tid,
            start,
            end,
            ..Self::default()
        }
    }
}

/// Records of a slice, ready to be copied.
#[derive(Default)]
pub struct Slice {
    lines: Vec<Line>,
    counter: i64,
    names: Vec<u8>,
    cigars: Vec<u32>,
    /// Two bases per byte.
    bases: Vec<u8>,
    qualities: Vec<u8>,
    tags: Vec<u8>,
}

/// Bases of a reference sequence that a slice covers.
pub struct Window<'a> {
    pub bases: Bases,
    /// Position of the first base, from 0.
    pub start: i64,
    /// Length of the sequence.
    pub length: i64,
    /// Where the bases outside the window are, if they can be used: the number
    /// of the sequence, and whether the records are sorted.
    pub more: Option<(&'a References, i32, bool)>,
}

impl Window<'_> {
    pub fn get(&mut self, start: i64, size: i64) -> io::Result<&[u8]> {
        if size == 0 {
            return Ok(&[]);
        }
        let covered = start >= self.start && start + size <= self.start + self.bases.len() as i64;
        if !covered {
            let (refs, tid, sorted) = self
                .more
                .filter(|_| start >= 0 && start + size <= self.length)
                .ok_or_else(|| invalid("CRAM CIGAR extends beyond slice reference extents"))?;
            (self.start, self.bases) = if sorted {
                (start, refs.get(tid, start, start + size.max(AHEAD))?)
            } else {
                (0, refs.get_all(tid)?)
            };
        }
        let from = (start - self.start) as usize;
        self.bases
            .get(from..from + size as usize)
            .ok_or_else(|| invalid("reference shorter than in the header"))
    }
}

pub fn base_index(base: u8) -> usize {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Place of a tag that is computed.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Computed {
    /// Absent: it goes last if MD and NM are asked for.
    Missing,
    /// Stored, or not wanted.
    Settled,
    /// Announced: its value goes there.
    At(usize),
}

/// Reference, first position and size of the slice at the start of `src`.
pub fn extent(context: &Context, mut src: &[u8]) -> io::Result<(i32, i64, i64)> {
    let block = Block::read(&mut src, context.major, context.check)?;
    let head = Head::read(&block.inflate()?, context.major)?;
    Ok((head.tid, i64::from(head.start), i64::from(head.span)))
}

/// Decodes the slice at the start of `src`, in a container that starts at
/// `place`. Only the reference `only` is loaded if there are several.
pub fn decode(
    context: &Context,
    compression: &Compression,
    mut src: &[u8],
    only: Option<i32>,
    place: i64,
    mut out: Slice,
) -> io::Result<Slice> {
    let major = context.major;
    let block = Block::read(&mut src, major, context.check)?;
    if block.content != content::SLICE_HEADER {
        return Err(invalid("CRAM slice without a header"));
    }
    let head = Head::read(&block.inflate()?, major)?;
    let mut streams = Streams::new(&compression.slots);
    let mut embedded = None;
    let read = match context.fields {
        Some(_) => Block::read_later,
        None => Block::read,
    };
    for _ in 0..head.blocks {
        let block = read(&mut src, major, context.check)?;
        if block.content == content::CORE {
            streams.set_core(block.inflate()?);
            continue;
        }
        if head.reference >= 0 && block.id == head.reference {
            embedded = Some(block.inflate()?);
        }
        if let Some(slot) = compression.slots.find(block.id) {
            streams.set_external(slot, block);
        }
    }
    let first = i64::from(head.start) - 1;
    let mut window = None;
    let check_reference = matches!(context.detail, Detail::All | Detail::CheckedPlaces);
    if head.tid >= 0 && check_reference {
        let length = context.refs.length(head.tid)?;
        if head.reference >= 0 {
            let bases = embedded.as_deref();
            let bases = bases.and_then(|bases| bases.get(..head.span.max(0) as usize));
            let bases = bases.ok_or_else(|| invalid("embedded reference is too small"))?;
            window = Some(Window {
                bases: bases.to_vec().into(),
                start: first,
                length,
                more: None,
            });
        } else if compression.needs_reference && context.wants(field::SEQ) {
            let end = first + i64::from(head.span);
            window = Some(Window {
                bases: context.refs.get(head.tid, first.max(0), end)?,
                start: first.max(0),
                length,
                more: None,
            });
        }
    }
    if let Some(window) = &mut window {
        if major > 1 && context.check && context.wants(field::SEQ) && head.md5 != [0; 16] {
            let start = first.max(window.start);
            let end = (first + i64::from(head.span)).min(window.start + window.bases.len() as i64);
            let bases = window.get(start, (end - start).max(0))?;
            if md5::digest(bases) != head.md5 && compression.needs_reference {
                return Err(invalid(format!(
                    "MD5 checksum reference mismatch at {}:{}-{}",
                    context.refs.name(head.tid),
                    first + 1,
                    end
                )));
            }
        }
    }
    let mut wanted = context
        .fields
        .map_or(Set::MAX, |fields| compression.series_of(fields, &streams));
    // A single-reference slice has now had the same reference and checksum
    // checks as a full read. A multi-reference slice instead loads bases on
    // demand while decoding its records, so keep its normal decoding path.
    let checked = context.detail == Detail::CheckedPlaces && head.tid != -2;
    if checked {
        window = None;
    }
    if (context.detail == Detail::Places || checked) && compression.separate {
        wanted &= !(TAGS | set(&[Series::RN, Series::BA, Series::QS]));
    }
    out.clear(head.counter);
    let mut decoder = Decoder {
        context,
        compression,
        wanted,
        place,
        streams,
        out,
        bases: Vec::new(),
        md: Vec::new(),
        array: Vec::new(),
    };
    room(&mut decoder.out.lines, head.records)?;
    let mut current = head.tid;
    let mut last = i64::from(head.start);
    for i in 0..head.records {
        let mut line = Line {
            mate_tid: -1,
            ..Line::default()
        };
        let flags = decoder.start(&head, &mut line, &mut last)?;
        if head.tid == -2 && line.tid >= 0 && current != line.tid {
            current = line.tid;
            let wanted = compression.needs_reference
                && check_reference
                && context.wants(field::SEQ | field::TLEN)
                && only.is_none_or(|tid| tid == line.tid);
            let length = context.refs.length(line.tid)?;
            window = wanted.then(|| Window {
                bases: Vec::new().into(),
                start: 0,
                length,
                more: Some((&*context.refs, line.tid, compression.has_deltas)),
            });
        }
        decoder.mates(i, flags, &mut line)?;
        decoder.record(flags, window.as_mut(), &mut line)?;
        decoder.out.lines.push(line);
    }
    let mut slice = decoder.out;
    if context.wants(field::RNEXT | field::PNEXT | field::TLEN) {
        slice.link_mates()?;
    } else {
        for line in &mut slice.lines {
            (line.mate_tid, line.mate_start) = (-1, 0);
            (line.length, line.stored_length) = (None, None);
        }
    }
    Ok(slice)
}

struct Decoder<'a> {
    context: &'a Context,
    compression: &'a Compression,
    /// The series to read. The others stay where they are.
    wanted: Set,
    /// Where the container starts, which is the place of the records if theirs
    /// is not read.
    place: i64,
    streams: Streams<'a>,
    out: Slice,
    /// Bases of the current record, as letters.
    bases: Vec<u8>,
    md: Vec<u8>,
    array: Vec<u8>,
}

/// The CIGAR of a record under construction.
struct Cigar<'a> {
    ops: &'a mut Vec<u32>,
    op: u32,
    size: u32,
}

impl Cigar<'_> {
    #[inline]
    fn add(&mut self, op: u32, size: usize) {
        if op != self.op {
            self.close();
            self.op = op;
        }
        self.size = self.size.wrapping_add(size as u32);
    }

    fn close(&mut self) {
        if self.size > 0 {
            self.ops.push(self.size << 4 | self.op);
            self.size = 0;
        }
    }
}

/// The MD and NM tags under construction.
pub struct Differences<'a> {
    pub text: &'a mut Vec<u8>,
    /// Matches since the last difference. None past the end of the reference.
    pub matches: Option<u32>,
    pub count: u32,
}

impl Differences<'_> {
    pub fn end_matches(&mut self) {
        if let Some(n) = self.matches {
            sam::push_int(self.text, i64::from(n));
        }
    }

    pub fn matched(&mut self, bases: &[u8]) {
        if !bases.contains(&b'N') {
            return self.add_matches(bases.len());
        }
        for run in bases.split_inclusive(|&base| base == b'N') {
            let unknown = run.last() == Some(&b'N');
            self.add_matches(run.len() - usize::from(unknown));
            if unknown {
                self.mismatch(b'N');
            }
        }
    }

    pub fn add_matches(&mut self, n: usize) {
        self.matches = self.matches.map(|m| m.wrapping_add(n as u32));
    }

    pub fn mismatch(&mut self, base: u8) {
        self.end_matches();
        self.text.push(base);
        self.matches = Some(0);
        self.count += 1;
    }
}

impl Compression {
    fn codec(&self, series: Series) -> io::Result<&Codec> {
        self.series[series as usize]
            .as_ref()
            .ok_or_else(|| invalid("CRAM data series without an encoding"))
    }
}

impl<'a> Decoder<'a> {
    #[inline]
    fn has(&self, series: Series) -> bool {
        self.wanted >> series as u32 & 1 != 0
    }

    #[inline]
    fn integer(&mut self, series: Series) -> io::Result<i32> {
        let compression = self.compression;
        compression.codec(series)?.integer(&mut self.streams)
    }

    #[inline]
    fn byte(&mut self, series: Series) -> io::Result<u8> {
        let compression = self.compression;
        compression.codec(series)?.byte(&mut self.streams)
    }

    /// Flags, which are single bytes in the first version of the format.
    fn flags(&mut self, series: Series) -> io::Result<i32> {
        if self.context.major == 1 {
            self.byte(series).map(i32::from)
        } else {
            self.integer(series)
        }
    }

    fn size(&mut self, series: Series) -> io::Result<usize> {
        let n = self.integer(series)?;
        usize::try_from(n).map_err(|_| invalid("negative size in a CRAM record"))
    }

    /// A value that is an array, in `self.array`.
    fn array(&mut self, series: Series) -> io::Result<()> {
        let compression = self.compression;
        self.array.clear();
        let codec = compression.codec(series)?;
        codec.array(&mut self.streams, &mut self.array)
    }

    fn reference(&self, tid: i32) -> io::Result<i32> {
        if tid >= -1 && tid < self.context.refs.len() as i32 {
            Ok(tid)
        } else {
            Err(invalid(format!(
                "unknown reference number {tid} in a CRAM record"
            )))
        }
    }

    /// Reads what comes before the mates, and returns the CRAM flags.
    fn start(&mut self, head: &Head, line: &mut Line, last: &mut i64) -> io::Result<i32> {
        let flag = match self.has(Series::BF) {
            true => self.integer(Series::BF)?,
            false => i32::from(FUNMAP),
        };
        if !(0..0x1000).contains(&flag) {
            return Err(invalid("bad flag in a CRAM record"));
        }
        line.flag = flag as u16;
        if self.context.major == 1 && self.has(Series::BF) {
            // The bits are in the other order, but for the strand of the mate.
            let paired_to_duplicate = [8, 7, 6, 5, 4, 3, 2, 1, 0];
            let meanings = [0x1, 0x2, 0x4, 0x10, 0x40, 0x80, 0x100, 0x200, 0x400];
            line.flag = paired_to_duplicate
                .iter()
                .zip(meanings)
                .filter(|(bit, _)| flag >> *bit & 1 != 0)
                .fold(0, |flag, (_, meaning)| flag | meaning);
        }
        let flags = match self.has(Series::CF) {
            true => self.flags(Series::CF)?,
            false => 0,
        };
        let tid = match self.context.major > 1 && head.tid == -2 {
            true if self.has(Series::RI) => self.integer(Series::RI)?,
            true => -1,
            false => head.tid,
        };
        line.tid = self.reference(tid)?;
        if self.has(Series::RL) {
            line.size = self.size(Series::RL)?;
        }
        if self.has(Series::AP) {
            line.start = i64::from(self.integer(Series::AP)?);
            if self.compression.has_deltas {
                line.start += *last;
            }
            *last = line.start;
            if head.tid >= 0 && line.start < i64::from(head.start) {
                return Err(invalid("CRAM record before the start of its slice"));
            }
        } else {
            line.start = self.place;
        }
        line.group = match self.has(Series::RG) {
            true => self.integer(Series::RG)?,
            false => -1,
        };
        if self.compression.has_names {
            self.name(line)?;
        }
        Ok(flags)
    }

    fn name(&mut self, line: &mut Line) -> io::Result<()> {
        if !self.has(Series::RN) {
            return Ok(());
        }
        let start = self.out.names.len();
        let compression = self.compression;
        let codec = compression.codec(Series::RN)?;
        codec.array(&mut self.streams, &mut self.out.names)?;
        line.name = start..self.out.names.len();
        if line.name.len() > MAX_NAME {
            return Err(invalid("read name too long"));
        }
        Ok(())
    }

    fn mates(&mut self, i: usize, flags: i32, line: &mut Line) -> io::Result<()> {
        if flags & CF_DETACHED != 0 {
            if self.has(Series::MF) {
                line.mate_flags = self.flags(Series::MF)?;
            }
            if !self.compression.has_names {
                self.name(line)?;
            }
            if self.has(Series::NS) {
                let tid = self.integer(Series::NS)?;
                line.mate_tid = self.reference(tid)?;
            }
            if self.has(Series::NP) {
                line.mate_start = i64::from(self.integer(Series::NP)?);
            }
            if self.has(Series::TS) {
                line.length = Some(i64::from(self.integer(Series::TS)?));
            }
            return Ok(());
        }
        if flags & CF_MATE_DOWNSTREAM != 0 && self.has(Series::NF) {
            line.mate_line = Some(i + 1 + self.size(Series::NF)?);
        }
        if flags & CF_TLEN != 0 && self.has(Series::TS) {
            line.stored_length = Some(i64::from(self.integer(Series::TS)?));
        }
        Ok(())
    }

    /// Reads the tags, and tells where MD and NM go.
    fn tags(&mut self, line: &mut Line) -> io::Result<[Computed; 2]> {
        let start = self.out.tags.len();
        line.tags = start..start;
        let mut computed = [Computed::Missing; 2];
        let compression = self.compression;
        if self.context.major == 1 {
            for _ in 0..self.byte(Series::TC)? {
                let [_, name @ ..] = self.integer(Series::TN)?.to_be_bytes();
                self.tag(compression.tag(name))?;
            }
            return Ok([Computed::Settled; 2]);
        }
        if !self.has(Series::TL) {
            return Ok(computed);
        }
        let place = self.size(Series::TL)?;
        let tags = compression.lines.get(place);
        let tags = tags.ok_or_else(|| invalid("unknown tag line in a CRAM record"))?;
        if self.wanted & TAGS == 0 {
            return Ok(computed);
        }
        for &tag in tags {
            let at = self.out.tags.len();
            self.tag(tag)?;
            let which = match &tag.name[..2] {
                b"MD" => 0,
                b"NM" => 1,
                b"cF" if tag.name[2] == b'C' && self.out.tags.len() == at + 4 => {
                    // Marks the records where MD (1) or NM (2) are left out.
                    let marks = self.out.tags[at + 3];
                    self.out.tags.truncate(at);
                    for (i, one) in computed.iter_mut().enumerate() {
                        if marks >> i & 1 != 0 && *one == Computed::Missing {
                            *one = Computed::Settled;
                        }
                    }
                    continue;
                }
                _ => continue,
            };
            computed[which] = Computed::Settled;
            if tag.name[2] == b'*' {
                self.out.tags.truncate(at);
                computed[which] = Computed::At(at);
            }
        }
        Ok(computed)
    }

    fn tag(&mut self, tag: Tag) -> io::Result<()> {
        let compression = self.compression;
        let codec = tag.codec.and_then(|i| compression.tags.get(i));
        let (_, codec) = codec.ok_or_else(|| invalid("CRAM tag without an encoding"))?;
        self.out.tags.extend_from_slice(&tag.name);
        codec.array(&mut self.streams, &mut self.out.tags)
    }

    /// Reads the tags, the bases, the CIGAR and the qualities.
    fn record(
        &mut self,
        flags: i32,
        mut window: Option<&mut Window>,
        line: &mut Line,
    ) -> io::Result<()> {
        let computed = self.tags(line)?;
        let size = line.size;
        self.bases.clear();
        room(&mut self.bases, size)?;
        self.bases.resize(size, b'=');
        line.qualities = self.out.qualities.len();
        line.cigar = self.out.cigars.len()..self.out.cigars.len();
        line.end = line.start;
        let all_qualities = flags & CF_QUALITIES != 0 && size > 0 && self.has(Series::QS);
        if !all_qualities {
            room(&mut self.out.qualities, size)?;
            self.out.qualities.resize(line.qualities + size, 0xff);
        }
        let compression = self.compression;
        if line.flag & FUNMAP != 0 {
            if size > 0 && self.has(Series::BA) {
                self.bases.clear();
                let codec = compression.codec(Series::BA)?;
                codec.bytes(&mut self.streams, size, &mut self.bases)?;
            }
        } else {
            if line.start <= 0 && self.has(Series::AP) {
                return Err(invalid("mapped CRAM record without a position"));
            }
            window = window.filter(|_| line.tid >= 0);
            let known = window.is_some() && flags & CF_NO_SEQ == 0;
            // MD and NM are not computed alone.
            let adds = self.context.add_md
                && (self.context.fields == Some(0) || self.context.wants(field::AUX));
            let wanted = computed.map(|tag| match tag {
                Computed::Missing if known && adds => Some(None),
                Computed::At(at) if known => Some(Some(at)),
                _ => None,
            });
            self.features(window, wanted.map(|tag| tag.is_some()), line)?;
            line.mapq = match self.has(Series::MQ) {
                true => self.integer(Series::MQ)? as u8,
                false => 40,
            };
            if wanted != [None; 2] {
                self.differences(line, wanted);
            }
        }
        if all_qualities {
            let codec = compression.codec(Series::QS)?;
            codec.bytes(&mut self.streams, size, &mut self.out.qualities)?;
        }
        if !compression.ordered_qualities && line.flag & FREVERSE != 0 {
            self.out.qualities[line.qualities..].reverse();
        }
        if !self.context.wants(field::QUAL) && self.has(Series::QS) {
            self.out.qualities[line.qualities..].fill(0xff);
        }
        let hidden = flags & CF_NO_SEQ != 0 && line.flag & FUNMAP == 0;
        let hidden = hidden || !self.context.wants(field::SEQ | field::QUAL);
        if self.context.detail != Detail::All || hidden {
            line.size = 0;
            self.out.qualities.truncate(line.qualities);
            self.bases.clear();
        }
        let start = self.out.bases.len();
        room(&mut self.out.bases, self.bases.len().div_ceil(2))?;
        sam::pack_bases(&self.bases, &mut self.out.bases);
        line.bases = start..self.out.bases.len();
        line.tags.end = self.out.tags.len();
        Ok(())
    }

    /// The base of a feature, in `self.array`.
    fn base(&mut self) -> io::Result<()> {
        let base = match self.has(Series::BA) {
            true => self.byte(Series::BA)?,
            false => b'=',
        };
        self.array.clear();
        self.array.push(base);
        Ok(())
    }

    /// Sets a quality, unless the record has all of them elsewhere.
    fn set_qualities(&mut self, line: &Line, at: usize, values: &[u8]) -> io::Result<()> {
        let qualities = &mut self.out.qualities[line.qualities..];
        if qualities.first() == Some(&0xff) {
            qualities.fill(FILLER);
        }
        put(qualities, at, values)
    }

    /// Rebuilds the bases and the CIGAR from the differences with the reference.
    /// Leaves the text of MD in `self.md`. The bases of the reference must be
    /// there if they are those of the read, or if MD or NM need them.
    fn features(
        &mut self,
        mut window: Option<&mut Window>,
        [with_md, with_nm]: [bool; 2],
        line: &mut Line,
    ) -> io::Result<()> {
        let size = line.size;
        let length = match line.tid {
            0.. => self.context.refs.length(line.tid)?,
            _ => 0,
        };
        let compares = with_md || with_nm;
        let mut ops = std::mem::take(&mut self.out.cigars);
        let mut text = std::mem::take(&mut self.md);
        text.clear();
        let mut cigar = Cigar {
            ops: &mut ops,
            op: op::MATCH,
            size: 0,
        };
        let mut md = Differences {
            text: &mut text,
            matches: Some(0),
            count: 0,
        };
        let count = match self.has(Series::FN) {
            true => self.integer(Series::FN)?,
            false => 0,
        };
        // The next base of the read, and of the reference, from 0.
        let mut next = 0;
        let mut at = line.start - 1;
        let mut position = 0i64;
        let steps = self.has(Series::FC) || self.has(Series::FP);
        for _ in (0..count).filter(|_| steps) {
            let kind = self.byte(Series::FC)?;
            if !self.has(Series::FP) {
                continue;
            }
            position += i64::from(self.integer(Series::FP)?);
            let last = size + usize::from(matches!(kind, b'N' | b'P' | b'H' | b'D'));
            let place = usize::try_from(position - 1).ok();
            let place = place.filter(|&place| size == 0 || place < last);
            let place = place.ok_or_else(|| invalid("CRAM feature outside its read"))?;
            if place > next {
                let n = place - next;
                let md = compares.then_some(&mut md);
                self.matches(window.as_deref_mut(), length, at, next, n, md)?;
                cigar.add(op::MATCH, n);
                at += n as i64;
                next = place;
            }
            match kind {
                b'S' => {
                    self.array(if self.context.major == 1 {
                        Series::IN
                    } else {
                        Series::SC
                    })?;
                    let n = self.array.len();
                    put(&mut self.bases, place, &self.array)?;
                    cigar.close();
                    cigar.ops.push((n as u32) << 4 | op::SOFT);
                    cigar.op = op::SOFT;
                    next += n;
                }
                b'X' if !self.has(Series::BS) => {
                    md.count += 1;
                    cigar.add(op::MATCH, 1);
                    next += 1;
                    at += 1;
                }
                b'X' => {
                    let code = usize::from(self.byte(Series::BS)?);
                    let known = window.as_mut().filter(|_| at < length);
                    let base = known.map(|w| w.get(at, 1).map_or(b'N', |b| b[0]));
                    let row = self.compression.substitutions[base.map_or(4, base_index)];
                    let read = *row
                        .get(code)
                        .ok_or_else(|| invalid("bad substitution in a CRAM record"))?;
                    put(&mut self.bases, place, &[read])?;
                    match base {
                        _ if !compares => {}
                        Some(base) => md.mismatch(base),
                        None => {
                            md.end_matches();
                            md.matches = None;
                        }
                    }
                    cigar.add(op::MATCH, 1);
                    next += 1;
                    at += 1;
                }
                b'D' if self.has(Series::DL) => {
                    let n = self.size(Series::DL)?;
                    if let Some(window) = window.as_mut().filter(|_| compares) {
                        let bases = window.get(at, n as i64)?;
                        md.end_matches();
                        md.text.push(b'^');
                        md.text.extend_from_slice(bases);
                        md.matches = Some(0);
                        md.count += n as u32;
                    }
                    cigar.add(op::DEL, n);
                    at += n as i64;
                }
                b'I' | b'i' => {
                    if kind == b'I' {
                        self.array(Series::IN)?;
                    } else {
                        self.base()?;
                    }
                    let n = self.array.len();
                    put(&mut self.bases, place, &self.array)?;
                    cigar.add(op::INS, n);
                    md.count += n as u32;
                    next += n;
                }
                b'b' | b'B' => {
                    if kind == b'b' {
                        self.array(Series::BB)?;
                    } else {
                        self.base()?;
                    }
                    let n = self.array.len();
                    put(&mut self.bases, place, &self.array)?;
                    if compares && window.is_some() && (kind == b'b' || self.has(Series::BA)) {
                        md.end_matches();
                        md.matches = Some(0);
                        let inside = (length - at).clamp(0, n as i64);
                        md.count += inside as u32;
                        if inside == 0 && kind == b'B' {
                            md.matches = None;
                        }
                        if let Some(window) = window.as_mut().filter(|_| with_md) {
                            for (i, &base) in window.get(at, inside)?.iter().enumerate() {
                                if i > 0 {
                                    md.text.push(b'0');
                                }
                                md.text.push(base);
                            }
                        }
                    }
                    if kind == b'B' && self.has(Series::QS) {
                        let quality = self.byte(Series::QS)?;
                        self.set_qualities(line, place, &[quality])?;
                    }
                    cigar.add(op::MATCH, n);
                    next += n;
                    at += n as i64;
                }
                b'q' => {
                    if self.has(Series::QQ) {
                        self.array(Series::QQ)?;
                        let values = std::mem::take(&mut self.array);
                        self.set_qualities(line, place, &values)?;
                        self.array = values;
                    }
                    cigar.add(op::MATCH, 0);
                }
                b'Q' if self.has(Series::QS) => {
                    let quality = self.byte(Series::QS)?;
                    self.set_qualities(line, place, &[quality])?;
                }
                b'H' if self.has(Series::HC) => cigar.add(op::HARD, self.size(Series::HC)?),
                b'P' if self.has(Series::PD) => cigar.add(op::PAD, self.size(Series::PD)?),
                b'N' if self.has(Series::RS) => {
                    let n = self.size(Series::RS)?;
                    cigar.add(op::SKIP, n);
                    at += n as i64;
                }
                // Their size is unknown.
                b'D' | b'H' | b'P' | b'N' => cigar.close(),
                b'Q' => {}
                _ => return Err(invalid("unknown feature in a CRAM record")),
            }
        }
        if size > next && self.has(Series::FC) {
            let n = size - next;
            let md = compares.then_some(&mut md);
            self.matches(window, length, at, next, n, md)?;
            cigar.add(op::MATCH, n);
            if line.tid >= 0 {
                at += n as i64;
            }
        }
        cigar.close();
        if self.has(Series::FN) {
            md.end_matches();
        }
        line.mismatches = md.count;
        line.end = at.max(line.start);
        line.cigar.end = ops.len();
        self.out.cigars = ops;
        self.md = text;
        Ok(())
    }

    /// Copies bases that are those of the reference.
    fn matches(
        &mut self,
        window: Option<&mut Window>,
        length: i64,
        at: i64,
        next: usize,
        n: usize,
        md: Option<&mut Differences>,
    ) -> io::Result<()> {
        let Some(window) = window else {
            return Ok(());
        };
        let inside = (length - at).clamp(0, n as i64);
        let bases = window.get(at, inside)?;
        if bases.len() == n {
            md.into_iter().for_each(|md| md.matched(bases));
        } else {
            md.into_iter().for_each(|md| md.add_matches(n));
            if !self.bases.is_empty() {
                self.bases[next..next + n].fill(b'N');
            }
        }
        put(&mut self.bases, next, bases)
    }

    /// Adds MD and NM: at the end, or at their place if they have one.
    fn differences(&mut self, line: &Line, [md, nm]: [Option<Option<usize>>; 2]) {
        let tags = &mut self.out.tags;
        // Most files omit both fields, so no insertion or temporary tag is needed.
        let n = line.mismatches;
        if md == Some(None) && nm == Some(None) && n <= 0xff {
            tags.extend_from_slice(b"MDZ");
            tags.extend_from_slice(&self.md);
            tags.extend_from_slice(&[0, b'N', b'M', b'C', n as u8]);
            return;
        }
        let mut insert = |at: Option<Option<usize>>, tag: &[u8]| match at {
            Some(None) => tags.extend_from_slice(tag),
            Some(Some(at)) => drop(tags.splice(at..at, tag.iter().copied())),
            None => {}
        };
        self.array.clear();
        self.array.extend_from_slice(b"MDZ");
        self.array.extend_from_slice(&self.md);
        self.array.push(0);
        let bytes = n.to_le_bytes();
        let count = match n {
            0..=0xff => &[b'N', b'M', b'C', bytes[0]][..],
            0x100..=0xffff => &[b'N', b'M', b'S', bytes[0], bytes[1]],
            _ => &[b'N', b'M', b'I', bytes[0], bytes[1], bytes[2], bytes[3]],
        };
        // The first insertion must not move the place of the second.
        if matches!((md, nm), (Some(Some(md)), Some(Some(nm))) if nm > md) {
            insert(nm, count);
            insert(md, &self.array);
        } else {
            insert(md, &self.array);
            insert(nm, count);
        }
    }
}

/// Overwrites a part of `out`, unless the read has no sequence.
fn put(out: &mut [u8], at: usize, values: &[u8]) -> io::Result<()> {
    if out.is_empty() {
        return Ok(());
    }
    let place = at..at + values.len();
    let place = out.get_mut(place);
    place
        .ok_or_else(|| invalid("CRAM feature outside its read"))?
        .copy_from_slice(values);
    Ok(())
}

impl Slice {
    /// Keep the storage of a consumed slice for the next one. Drop unusually
    /// large allocations so a single outlier cannot pin them for a whole file.
    fn clear(&mut self, counter: i64) {
        fn reuse<T>(buffer: &mut Vec<T>) {
            if buffer.capacity() * std::mem::size_of::<T>() > 8 * 1024 * 1024 {
                *buffer = Vec::new();
            } else {
                buffer.clear();
            }
        }
        self.counter = counter;
        reuse(&mut self.lines);
        reuse(&mut self.names);
        reuse(&mut self.cigars);
        reuse(&mut self.bases);
        reuse(&mut self.qualities);
        reuse(&mut self.tags);
    }

    pub fn len(&self) -> usize {
        self.lines.len()
    }

    /// About the size of the data of its records.
    pub fn size(&self) -> usize {
        let cigars = 4 * self.cigars.len();
        let texts = self.names.len() + self.tags.len() + 16 * self.lines.len();
        cigars + texts + self.bases.len() + self.qualities.len()
    }

    /// Reference and span of a record: positions count from 1, `end` included.
    pub fn span(&self, i: usize) -> (i32, i64, i64) {
        let line = &self.lines[i];
        (line.tid, line.start, line.end)
    }

    /// Fills the mate fields of the records whose mates are in the slice.
    fn link_mates(&mut self) -> io::Result<()> {
        let lines = &mut self.lines;
        for i in 0..lines.len() {
            if let Some(mate) = lines[i].mate_line {
                if mate >= lines.len() {
                    continue;
                }
                if lines[i].length.is_none() {
                    template_lengths(lines, i)?;
                }
                let mate = lines[i].mate_line.unwrap_or(mate);
                let (start, tid, flag) = (lines[mate].start, lines[mate].tid, lines[mate].flag);
                let line = &mut lines[i];
                line.mate_start = start;
                line.mate_tid = tid;
                line.flag |= FPAIRED;
                if flag & FUNMAP != 0 {
                    line.flag |= FMUNMAP;
                }
                if (flag | line.flag) & FUNMAP != 0 {
                    line.length = Some(0);
                }
                if flag & FREVERSE != 0 {
                    line.flag |= FMREVERSE;
                }
            } else {
                let line = &mut lines[i];
                if line.mate_flags & MATE_REVERSE != 0 {
                    line.flag |= FPAIRED | FMREVERSE;
                }
                if line.mate_flags & MATE_UNMAPPED != 0 {
                    line.flag |= FMUNMAP;
                }
                if line.flag & FPAIRED == 0 {
                    line.mate_tid = -1;
                }
            }
        }
        Ok(())
    }

    /// Copies a record.
    pub fn write_to(&self, i: usize, context: &Context, record: &mut Record) -> io::Result<()> {
        let line = &self.lines[i];
        let group = match line.group {
            -1 => None,
            group => {
                let group = usize::try_from(group).ok();
                let group = group.and_then(|group| context.groups.get(group));
                let group = group.ok_or_else(|| invalid("unknown read group in a CRAM record"))?;
                // Some writers add this group for the reads that have none.
                let last = std::ptr::eq(group, &context.groups[context.groups.len() - 1]);
                Some(group).filter(|group| !last || *group != b"UNKNOWN")
            }
        };
        let cigar = &self.cigars[line.cigar.clone()];
        let bases = &self.bases[line.bases.clone()];
        let tags = &self.tags[line.tags.clone()];
        let data = &mut record.data;
        data.clear();
        let group_size = group.map_or(0, |group| group.len() + 4);
        data.reserve(256 + 4 * cigar.len() + bases.len() + line.size + tags.len() + group_size);
        let mate = line.mate_line.and_then(|mate| self.lines.get(mate));
        if !context.wants(field::QNAME) {
            data.push(b'?');
        } else if !line.name.is_empty() {
            data.extend_from_slice(&self.names[line.name.clone()]);
        } else if let Some(mate) = mate.filter(|mate| !mate.name.is_empty()) {
            data.extend_from_slice(&self.names[mate.name.clone()]);
        } else {
            let first = line.mate_line.filter(|&mate| mate < i).unwrap_or(i);
            let prefix = &context.prefix[..context.prefix.len().min(MAX_NAME - 21)];
            data.extend_from_slice(prefix);
            data.push(b':');
            sam::push_int(data, self.counter + first as i64 + 1);
        }
        data.push(0);
        record.l_qname = data.len() as u8;
        for op in cigar {
            data.extend_from_slice(&op.to_le_bytes());
        }
        data.extend_from_slice(bases);
        data.extend_from_slice(&self.qualities[line.qualities..line.qualities + line.size]);
        data.extend_from_slice(tags);
        if let Some(group) = group {
            data.extend_from_slice(b"RGZ");
            data.extend_from_slice(group);
            data.push(0);
        }
        record.tid = line.tid;
        record.pos = line.start - 1;
        record.mapq = line.mapq;
        record.flag = line.flag;
        record.n_cigar = cigar.len() as u32;
        record.l_seq = line.size as i32;
        record.mtid = line.mate_tid;
        record.mpos = line.mate_start - 1;
        record.isize = line.stored_length.or(line.length).unwrap_or(0);
        if line.flag & FUNMAP == 0 && line.size > 0 {
            let in_read = cigar.iter().filter(|&&op| consumes(op).0);
            let bases: u64 = in_read.map(|op| u64::from(op >> 4)).sum();
            if bases != line.size as u64 {
                return Err(invalid("CIGAR and query sequence are of different length"));
            }
        }
        if !cigar.is_empty() {
            record.restore_long_cigar()?;
        }
        record.update_bin();
        Ok(())
    }
}

/// Sets the lengths of a template from its first record.
pub fn template_lengths(lines: &mut [Line], first: usize) -> io::Result<()> {
    let (mut left, mut right) = (lines[first].start, lines[first].end);
    let (mut left_count, mut right_count) = (0, 0);
    let mut same_reference = lines[first].tid != -1;
    let mut i = first;
    loop {
        let line = &lines[i];
        if line.start < left {
            (left, left_count) = (line.start, 1);
        } else if line.start == left {
            left_count += 1;
        }
        if line.end > right {
            (right, right_count) = (line.end, 1);
        } else if line.end == right {
            right_count += 1;
        }
        let Some(mate) = line.mate_line else {
            // The last record of a template points to the first.
            lines[i].mate_line = Some(first);
            break;
        };
        if mate <= i || mate >= lines.len() {
            return Err(invalid("bad mate in a CRAM record"));
        }
        i = mate;
        same_reference &= lines[i].tid == lines[first].tid;
    }
    let length = right - left + 1;
    let (one, others) = if !same_reference {
        (0, 0)
    } else {
        let line = &lines[first];
        let leftmost = line.start == left && (line.end < right || left_count <= 1);
        let tie = line.start == left && line.end == right && left_count > 1 && right_count > 1;
        // Two ends that cover the same bases are told apart by their flags.
        if leftmost || tie && line.flag & FREAD1 != 0 {
            (length, -length)
        } else {
            (-length, length)
        }
    };
    lines[first].length = Some(one);
    let mut i = first;
    while let Some(mate) = lines[i].mate_line.filter(|&mate| mate != first) {
        lines[mate].length = Some(others);
        i = mate;
    }
    Ok(())
}
