//! `samtools mpileup`, without the modified bases of `--output-mods`.

use super::*;
use crate::{
    compat::table::open_remote,
    hts::{
        bam::find_aux,
        baq::{self, Aligner},
        fai::Sequences,
        index::MAX_POS,
        pileup::{Column, Disorder, Entry, Pileup},
        sam::{int_value, push_float, push_int, BASE_CODES},
        tbx::parse_integer,
    },
};
use bed::Bed;
use getopt::{INPUT_FMT_OPTION, REFERENCE, VERBOSITY};
use std::collections::{BTreeSet, HashSet};

/// Columns to add, in the order they are written.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Field {
    MapqLetter,
    Position,
    Name,
    Flag,
    Reference,
    Start,
    Mapq,
    MateReference,
    MateStart,
    Length,
    PositionFromFive,
}

struct Settings {
    min_mapq: i32,
    min_quality: i32,
    max_depth: i32,
    cap: i32,
    require: i32,
    exclude: i32,
    orphans: bool,
    overlaps: bool,
    realign: bool,
    redo: bool,
    illumina: bool,
    ignore_groups: bool,
    /// Read groups to leave out.
    groups: Option<HashSet<Vec<u8>>>,
    bed: Option<Bed>,
    every: u32,
    fields: BTreeSet<Field>,
    tags: Vec<[u8; 2]>,
    separator: u8,
    empty: u8,
    /// How many times insertions, or deletions, were asked to be left out.
    no_insertions: u32,
    no_deletions: u32,
    no_ends: bool,
    mark_reverse: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            min_mapq: 0,
            min_quality: 13,
            max_depth: 8000,
            cap: 0,
            require: 0,
            exclude: i32::from(flags::UNMAP | flags::SECONDARY | flags::QCFAIL | flags::DUP),
            orphans: false,
            overlaps: true,
            realign: true,
            redo: false,
            illumina: false,
            ignore_groups: false,
            groups: None,
            bed: None,
            every: 0,
            fields: BTreeSet::new(),
            tags: Vec::new(),
            separator: b',',
            empty: b'*',
            no_insertions: 0,
            no_deletions: 0,
            no_ends: false,
            mark_reverse: false,
        }
    }
}

impl Settings {
    /// `build_auxlist`: names of fields and tags, separated by commas.
    fn set_extra(&mut self, console: &mut Console, names: &[u8]) {
        self.tags.clear();
        for name in names.split(|&c| c == b',').filter(|name| !name.is_empty()) {
            self.fields.insert(match name {
                b"QNAME" => Field::Name,
                b"FLAG" => Field::Flag,
                b"RNAME" => Field::Reference,
                b"POS" => Field::Start,
                b"MAPQ" => Field::Mapq,
                b"RNEXT" => Field::MateReference,
                b"PNEXT" => Field::MateStart,
                b"RLEN" => Field::Length,
                &[a, b] => {
                    self.tags.push([a, b]);
                    continue;
                }
                _ => {
                    let name = text(name);
                    console.message(&format!(
                        "[build_auxlist] tag '{name}' has more than two characters or not supported"
                    ));
                    continue;
                }
            });
        }
    }

    /// Whether the position is one of those asked for.
    fn covers(&self, name: &[u8], pos: i64) -> bool {
        let bed = self.bed.as_ref();
        bed.is_none_or(|bed| bed.overlaps(name, pos, pos + 1))
    }

    /// Prepares a read. False if it takes no part.
    fn accept(
        &self,
        console: &mut Console,
        references: &mut References,
        header: &Header,
        record: &mut Record,
        aligner: &mut Aligner,
    ) -> bool {
        let flag = i32::from(record.flag);
        if record.tid < 0
            || record.flag & flags::UNMAP != 0
            || (self.require != 0 && flag & self.require == 0)
            || flag & self.exclude != 0
        {
            return false;
        }
        if let (Some(bed), 0) = (&self.bed, self.every) {
            if !bed.overlaps(name_of(header, record.tid), record.pos, record.end()) {
                return false;
            }
        }
        if let Some(groups) = &self.groups {
            let group = tag(record, *b"RG").and_then(|value| value[1..].split(|&c| c == 0).next());
            if group.is_some_and(|group| groups.contains(group)) {
                return false;
            }
        }
        if self.illumina {
            for quality in record.qual_mut() {
                *quality = quality.saturating_sub(31);
            }
        }
        if let Some(sequence) = references.get(header, record.tid) {
            let length = sequence.len() as i64;
            if length <= record.pos {
                let (pos, tid) = (record.pos, record.tid);
                console.message(&format!(
                    "[mplp_func] Skipping because {pos} is outside of {length} [ref:{tid}]"
                ));
                return false;
            }
            if self.realign {
                baq::realign(record, &sequence, self.redo, aligner);
            }
            if self.cap > 10 {
                match baq::cap_mapping_quality(record, &sequence, self.cap) {
                    None => return false,
                    Some(cap) => record.mapq = i32::from(record.mapq).min(cap) as u8,
                }
            }
        }
        let is_orphan = record.flag & (flags::PAIRED | flags::PROPER_PAIR) == flags::PAIRED;
        i32::from(record.mapq) >= self.min_mapq && (self.orphans || !is_orphan)
    }

    /// `pileup_seq`: what the read has at this position.
    fn push_bases(
        &self,
        out: &mut Vec<u8>,
        entry: &Entry,
        read: &Record,
        pos: i64,
        sequence: Option<&[u8]>,
    ) {
        let reverse = read.flag & flags::REVERSE != 0;
        let with_case = |letter: u8| match reverse {
            true => letter.to_ascii_lowercase(),
            false => letter.to_ascii_uppercase(),
        };
        let gap = if reverse && self.mark_reverse {
            b'#'
        } else {
            b'*'
        };
        if !self.no_ends && entry.is_head {
            out.extend([b'^', letter_of(read.mapq)]);
        }
        if !entry.is_del {
            let mut code = base(read, entry.qpos);
            if sequence.is_some_and(|s| code == s.get(pos as usize).map_or(15, reference_code)) {
                code = 0;
            }
            out.push(if reverse {
                b",acmgrsvtwyhkdbn"[usize::from(code)]
            } else {
                b".ACMGRSVTWYHKDBN"[usize::from(code)]
            });
        } else if entry.is_refskip {
            out.push(if reverse { b'<' } else { b'>' });
        } else {
            out.push(gap);
        }

        let mut deleted = i64::from(-entry.indel);
        if entry.indel > 0 {
            let inserted = Inserted::after(read, pos);
            deleted = inserted.deleted;
            if self.no_insertions < 2 {
                out.push(b'+');
                push_int(out, inserted.length);
            }
            if self.no_insertions == 0 {
                let mut at = entry.qpos + 1 - i32::from(entry.is_del);
                for (is_pad, length) in inserted.parts {
                    for _ in 0..length {
                        if is_pad {
                            out.push(gap);
                            continue;
                        }
                        out.push(with_case(LETTERS[usize::from(base(read, at))]));
                        at += 1;
                    }
                }
            }
        }
        if deleted > 0 {
            if self.no_deletions < 2 {
                push_int(out, -deleted);
            }
            if self.no_deletions == 0 {
                out.extend((1..=deleted).map(|j| {
                    let letter = sequence.and_then(|s| s.get((pos + j) as usize));
                    with_case(letter.copied().unwrap_or(b'N'))
                }));
            }
        }
        if !self.no_ends && entry.is_tail {
            out.push(b'$');
        }
    }

    fn push_field(out: &mut Vec<u8>, field: Field, entry: &Entry, read: &Record, header: &Header) {
        let name = |tid: i32| match tid {
            0.. => name_of(header, tid),
            _ => b"*",
        };
        let number = match field {
            Field::MapqLetter => return out.push(letter_of(read.mapq)),
            Field::Name => return out.extend_from_slice(read.qname()),
            Field::Reference => return out.extend_from_slice(name(read.tid)),
            Field::MateReference => return out.extend_from_slice(name(read.mtid)),
            Field::Position => i64::from(entry.qpos) + 1,
            Field::PositionFromFive if read.flag & flags::REVERSE != 0 => {
                i64::from(read.l_seq) - i64::from(entry.qpos) + i64::from(entry.is_del)
            }
            Field::PositionFromFive => i64::from(entry.qpos) + 1,
            Field::Flag => i64::from(read.flag),
            Field::Start => read.pos + 1,
            Field::Mapq => i64::from(read.mapq),
            Field::MateStart => read.mpos + 1,
            Field::Length => i64::from(read.l_seq),
        };
        push_int(out, number);
    }

    fn push_tag(&self, out: &mut Vec<u8>, name: [u8; 2], read: &Record) {
        let Some((&kind, value)) = tag(read, name).and_then(<[u8]>::split_first) else {
            return out.push(self.empty);
        };
        match (kind, value) {
            (b'Z' | b'H', _) => out.extend(value.iter().take_while(|&&c| c != 0)),
            (b'A', [letter, ..]) => out.push(*letter),
            (b'f', &[a, b, c, d, ..]) => {
                push_float(out, f64::from(f32::from_le_bytes([a, b, c, d])));
            }
            (b'd', &[a, b, c, d, e, f, g, h, ..]) => {
                push_float(out, f64::from_le_bytes([a, b, c, d, e, f, g, h]));
            }
            _ => match int_value(kind, value) {
                Some(number) => push_int(out, number),
                None => out.push(b'*'),
            },
        }
    }

    /// Adds the columns of a file that has no read at the position.
    fn push_nothing(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(b"\t0\t*\t*");
        for _ in 0..self.fields.len() + self.tags.len() {
            out.extend_from_slice(b"\t*");
        }
    }

    /// Adds the columns of a file.
    fn push_reads<'a>(
        &self,
        out: &mut Vec<u8>,
        reads: impl Iterator<Item = (&'a Entry, &'a Record)>,
        pos: i64,
        sequence: Option<&[u8]>,
        header: &Header,
    ) {
        let quality = |entry: &Entry, read: &Record| {
            let inside = entry.qpos < read.l_seq;
            let quality = inside.then(|| read.qual().get(entry.qpos as usize));
            quality.flatten().copied().unwrap_or(0)
        };
        let kept: Vec<_> = reads
            .map(|(entry, read)| (entry, read, quality(entry, read)))
            .filter(|(.., quality)| i32::from(*quality) >= self.min_quality)
            .collect();
        out.push(b'\t');
        push_int(out, kept.len() as i64);
        let mut column = |separator: Option<u8>, push: &dyn Fn(&mut Vec<u8>, usize)| {
            out.push(b'\t');
            for i in 0..kept.len() {
                if let (Some(separator), 1..) = (separator, i) {
                    out.push(separator);
                }
                push(out, i);
            }
            if kept.is_empty() {
                out.push(b'*');
            }
        };
        column(None, &|out, i| {
            self.push_bases(out, kept[i].0, kept[i].1, pos, sequence);
        });
        column(None, &|out, i| out.push(letter_of(kept[i].2)));
        for &field in &self.fields {
            let separator = (field != Field::MapqLetter).then_some(b',');
            column(separator, &|out, i| {
                Self::push_field(out, field, kept[i].0, kept[i].1, header);
            });
        }
        for &name in &self.tags {
            column(Some(self.separator), &|out, i| {
                self.push_tag(out, name, kept[i].1);
            });
        }
    }
}

const LETTERS: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn reference_code(letter: &u8) -> u8 {
    BASE_CODES[usize::from(*letter)]
}

/// Code of a base, that of `N` past the end of the read.
fn base(read: &Record, at: i32) -> u8 {
    if (0..read.l_seq).contains(&at) {
        read.base(at as usize)
    } else {
        15
    }
}

/// Quality as a letter, which stays printable.
fn letter_of(quality: u8) -> u8 {
    quality.saturating_add(33).min(126)
}

/// Type and value of a tag.
fn tag(read: &Record, name: [u8; 2]) -> Option<&[u8]> {
    let aux = read.aux();
    find_aux(aux, name).map(|(start, end)| &aux[start + 2..end])
}

fn name_of(header: &Header, tid: i32) -> &[u8] {
    let name = usize::try_from(tid).ok().and_then(|i| header.names.get(i));
    name.map_or(b"*", Vec::as_slice)
}

/// Bases and pads between two positions of the reference.
struct Inserted {
    parts: Vec<(bool, u32)>,
    length: i64,
    /// Size of the deletion that follows.
    deleted: i64,
}

impl Inserted {
    /// `bam_plp_insertion_mod`: from the end of the operation that covers `pos`.
    fn after(read: &Record, pos: i64) -> Self {
        let mut this = Self {
            parts: Vec::new(),
            length: 0,
            deleted: 0,
        };
        let mut next = read.pos;
        for op in read.cigar() {
            let length = op >> 4;
            let kind = op & 15;
            if next <= pos {
                if matches!(kind, 0 | 2 | 3 | 7 | 8) {
                    next += i64::from(length);
                }
                continue;
            }
            match kind {
                1 | 6 => {
                    this.parts.push((kind == 6, length));
                    this.length += i64::from(length);
                }
                2 => {
                    this.deleted = i64::from(length);
                    break;
                }
                _ => break,
            }
        }
        this
    }
}

/// Sequences of the last references.
struct References {
    file: Option<Sequences>,
    last: Vec<(i32, Option<Arc<Vec<u8>>>)>,
}

impl References {
    fn get(&mut self, header: &Header, tid: i32) -> Option<Arc<Vec<u8>>> {
        let file = self.file.as_mut()?;
        if let Some(at) = self.last.iter().position(|(held, _)| *held == tid) {
            self.last[..=at].rotate_right(1);
            return self.last[0].1.clone();
        }
        let name = name_of(header, tid);
        let sequence = match file.fetch(name, 0, MAX_POS, false) {
            Ok(Some(sequence)) => Some(Arc::new(sequence)),
            Ok(None) => {
                let name = text(name);
                log::error!(
                    "faidx_adjust_position",
                    "The sequence \"{name}\" was not found"
                );
                None
            }
            Err(_) => None,
        };
        let tid = if sequence.is_some() { tid } else { -1 };
        self.last.truncate(2);
        self.last.insert(0, (tid, sequence.clone()));
        sequence
    }
}

/// Names of the samples of the files (`bam_smpl_add`).
#[derive(Default)]
struct Samples {
    groups: HashSet<Vec<u8>>,
    names: HashSet<Vec<u8>>,
}

impl Samples {
    fn add_pair(&mut self, group: Vec<u8>, name: &[u8]) {
        if self.groups.insert(group) {
            self.names.insert(name.to_vec());
        }
    }

    fn add(&mut self, file: &[u8], header: Option<&[u8]>) {
        let Some(header) = header else {
            return self.add_pair(file.to_vec(), file);
        };
        let find = |from: usize, word: &[u8]| {
            let at = header[from..].windows(word.len()).position(|w| w == word)?;
            Some(from + at + word.len())
        };
        let value = |from: usize| {
            let end = header[from..].iter().position(|c| b"\t\n".contains(c));
            &header[from..end.map_or(header.len(), |end| from + end)]
        };
        let (mut at, mut count, mut first) = (0, 0, None);
        while let Some(line) = find(at, b"@RG") {
            let (Some(id), Some(sample)) = (find(line, b"\tID:"), find(line, b"\tSM:")) else {
                break;
            };
            self.add_pair([file, b"/", value(id)].concat(), value(sample));
            first.get_or_insert(value(sample));
            at = id.max(sample);
            count += 1;
        }
        match (count, first) {
            (0, _) => self.add_pair(file.to_vec(), file),
            (1, Some(sample)) => self.add_pair(file.to_vec(), sample),
            _ => {}
        }
    }
}

struct Source {
    reader: AlnReader,
    /// With the header of the file, in which its index counts the references.
    region: Option<(Region, Arc<Header>)>,
    pileup: Pileup<Record>,
    column: Option<Column>,
    aligner: Aligner,
}

/// The reads cannot be read, or are not sorted.
struct Unusable;

impl From<Disorder> for Unusable {
    fn from(_: Disorder) -> Self {
        Self
    }
}

impl Source {
    fn advance(
        &mut self,
        console: &mut Console,
        settings: &Settings,
        references: &mut References,
        header: &Header,
    ) -> Result<(), Unusable> {
        let (reader, region, aligner) = (&mut self.reader, &mut self.region, &mut self.aligner);
        self.column = self.pileup.advance::<Unusable>(|record| loop {
            let found = match region {
                Some((region, own)) => region.read(reader, true, own, record),
                None => reader.read(header, record),
            };
            if !found.map_err(|_| Unusable)? {
                return Ok(false);
            }
            if settings.accept(console, references, header, record, aligner) {
                return Ok(true);
            }
        })?;
        Ok(())
    }
}

/// Writes the lines of positions.
struct Lines<'a> {
    settings: &'a Settings,
    header: &'a Header,
    files: usize,
    text: Vec<u8>,
    out: Box<dyn Write + Send>,
}

impl Lines<'_> {
    fn start(
        &mut self,
        tid: i32,
        pos: i64,
        sequence: Option<&[u8]>,
        is_empty: bool,
    ) -> Result<(), Failure> {
        let name = usize::try_from(tid)
            .ok()
            .and_then(|i| self.header.names.get(i));
        let name = name.ok_or(Failure::Nameless(is_empty.then_some((tid, pos))))?;
        self.text.extend_from_slice(name);
        self.text.push(b'\t');
        push_int(&mut self.text, pos + 1);
        self.text.push(b'\t');
        let letter = sequence.and_then(|s| s.get(pos as usize));
        self.text.push(letter.copied().unwrap_or(b'N'));
        Ok(())
    }

    fn end(&mut self) -> io::Result<()> {
        self.text.push(b'\n');
        self.write(1 << 16)
    }

    /// Writes the text once it has a size.
    fn write(&mut self, size: usize) -> io::Result<()> {
        if self.text.len() >= size {
            self.out.write_all(&self.text)?;
            self.text.clear();
        }
        Ok(())
    }

    /// Positions without reads, among those asked for.
    fn write_empty(
        &mut self,
        tid: i32,
        range: std::ops::Range<i64>,
        sequence: Option<&[u8]>,
    ) -> Result<(), Failure> {
        for pos in range {
            if self.settings.covers(name_of(self.header, tid), pos) {
                self.start(tid, pos, sequence, true)?;
                for _ in 0..self.files {
                    self.settings.push_nothing(&mut self.text);
                }
                self.end()?;
            }
        }
        Ok(())
    }
}

enum Failure {
    Read,
    Write,
    /// The first file lacks a reference of another one. With the position, if it
    /// has no reads.
    Nameless(Option<(i32, i64)>),
}

impl From<Unusable> for Failure {
    fn from(_: Unusable) -> Self {
        Self::Read
    }
}

impl From<io::Error> for Failure {
    fn from(_: io::Error) -> Self {
        Self::Write
    }
}

fn length_of(header: &Header, tid: i32) -> i64 {
    let length = usize::try_from(tid)
        .ok()
        .and_then(|i| header.lengths.get(i));
    length.copied().unwrap_or(0)
}

fn write_columns(
    console: &mut Console,
    sources: &mut [Source],
    references: &mut References,
    lines: &mut Lines<'_>,
    region: Option<(i32, i64, i64)>,
) -> Result<(), Failure> {
    let (settings, header) = (lines.settings, lines.header);
    let place = |source: &Source| source.column.map(|column| (column.tid, column.pos));
    let (first, start, limit) = region.unwrap_or((0, 0, MAX_POS));
    // Reference and position of the last line.
    let (mut last, mut last_pos) = (-1, -1);
    let mut sequence = None;
    let mut is_empty = true;
    for source in &mut *sources {
        source.advance(console, settings, references, header)?;
    }
    while let Some(here) = sources.iter().filter_map(place).min() {
        let (tid, pos) = (here.0, i64::from(here.1));
        is_empty = false;
        let is_wanted = region.is_none() || (start..limit).contains(&pos);
        if is_wanted {
            if settings.every > 0 {
                while tid > last {
                    if last >= 0 && region.is_none() {
                        let rest = last_pos + 1..length_of(header, last);
                        lines.write_empty(last, rest, sequence.as_deref().map(Vec::as_slice))?;
                    }
                    last += 1;
                    last_pos = -1;
                    if settings.every < 2 {
                        break;
                    }
                    if tid > last {
                        sequence = references.get(header, last);
                    }
                }
            }
            last = tid;
            sequence = references.get(header, tid);
            let bases = sequence.as_deref().map(Vec::as_slice);
            if settings.every > 0 {
                let missing = (last_pos + 1).max(start)..pos;
                lines.write_empty(tid, missing, bases)?;
                last_pos = pos;
            }
            if settings.covers(name_of(header, tid), pos) {
                lines.start(tid, pos, bases, false)?;
                for source in &*sources {
                    match source.column.filter(|_| place(source) == Some(here)) {
                        Some(column) => {
                            let reads = source.pileup.entries(column.depth);
                            let reads = reads.map(|(entry, read)| (entry, &**read));
                            settings.push_reads(&mut lines.text, reads, pos, bases, header);
                        }
                        None => settings.push_nothing(&mut lines.text),
                    }
                }
                lines.end()?;
            }
        }
        for source in &mut *sources {
            if place(source) == Some(here) {
                source.advance(console, settings, references, header)?;
            }
        }
    }

    if settings.every == 0 {
        return Ok(());
    }
    if last < 0 && settings.every > 1 {
        if region.is_some() {
            (last, last_pos) = (first, start - 1);
        } else if is_empty {
            last = 0;
        }
    }
    while last >= 0 && (last as usize) < header.names.len() {
        let sequence = references.get(header, last);
        let rest = last_pos + 1..length_of(header, last).min(limit);
        lines.write_empty(last, rest, sequence.as_deref().map(Vec::as_slice))?;
        last += 1;
        last_pos = -1;
        if settings.every < 2 || region.is_some() {
            break;
        }
    }
    Ok(())
}

fn open_sequences(name: &[u8]) -> io::Result<Sequences> {
    let (path, stream) = match is_url(name) {
        true => find_url(name)?,
        false => (path(name), None),
    };
    match stream {
        Some(stream) => open_remote(&text(name), None, None, false, stream),
        None => Sequences::open(&path, None, None, true, false),
    }
}

pub(super) fn mpileup(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [
        INPUT_FMT_OPTION,
        REFERENCE,
        VERBOSITY,
        ("rf", true, "rf"),
        ("ff", true, "ff"),
        ("incl-flags", true, "rf"),
        ("excl-flags", true, "ff"),
        ("output", true, "o"),
        ("output-QNAME", false, "output-QNAME"),
        ("output-qname", false, "output-QNAME"),
        ("illumina1.3+", false, "6"),
        ("count-orphans", false, "A"),
        ("bam-list", true, "b"),
        ("no-BAQ", false, "B"),
        ("no-baq", false, "B"),
        ("adjust-MQ", true, "C"),
        ("adjust-mq", true, "C"),
        ("max-depth", true, "d"),
        ("redo-BAQ", false, "E"),
        ("redo-baq", false, "E"),
        ("fasta-ref", true, "f"),
        ("exclude-RG", true, "G"),
        ("exclude-rg", true, "G"),
        ("positions", true, "l"),
        ("region", true, "r"),
        ("ignore-RG", false, "R"),
        ("ignore-rg", false, "R"),
        ("min-MQ", true, "q"),
        ("min-mq", true, "q"),
        ("min-BQ", true, "Q"),
        ("min-bq", true, "Q"),
        ("ignore-overlaps-removal", false, "x"),
        ("disable-overlap-removal", false, "x"),
        ("output-mods", false, "M"),
        ("output-BP", false, "O"),
        ("output-bp", false, "O"),
        ("output-BP-5", false, "output-BP-5"),
        ("output-bp-5", false, "output-BP-5"),
        ("output-MQ", false, "s"),
        ("output-mq", false, "s"),
        ("customized-index", false, "X"),
        ("reverse-del", false, "reverse-del"),
        ("output-extra", true, "output-extra"),
        ("output-sep", true, "output-sep"),
        ("output-empty", true, "output-empty"),
        ("no-output-ins", false, "no-output-ins"),
        ("no-output-ins-mods", false, "no-output-ins-mods"),
        ("no-output-del", false, "no-output-del"),
        ("no-output-ends", false, "no-output-ends"),
    ];
    if args.is_empty() {
        return console.usage("mpileup", 1);
    }
    let parsed = getopt::parse(args, "Af:r:l:q:Q:RC:Bd:b:o:EG:6OsxXaM", &longs);
    if parsed.options.iter().any(|(key, _)| *key == "M") {
        return Err(Stop::Unsupported);
    }
    let mut global = Global::default();
    let mut settings = Settings::default();
    let (mut region, mut list, mut output, mut fasta) = (None, None, None, None);
    let mut with_index = false;
    let number = |value: &[u8]| parse_integer(value, 10).0 as i32;
    let letter = |value: &[u8]| value.first().copied().unwrap_or(0);
    for (key, value) in &parsed.options {
        match *key {
            "rf" | "ff" => {
                let Some(flag) = flags::parse(value) else {
                    let value = text(value);
                    console.message(&format!("Could not parse --{key} {value}"));
                    return Ok(1);
                };
                match *key {
                    "rf" => settings.require = flag,
                    _ => settings.exclude = flag,
                }
            }
            "o" => output = Some(value),
            "6" => settings.illumina = true,
            "A" => settings.orphans = true,
            "b" => list = Some(value),
            "B" => settings.realign = false,
            "C" => settings.cap = number(value),
            "d" => settings.max_depth = number(value),
            "E" => settings.redo = true,
            "f" => fasta = Some(value.clone()),
            "G" => {
                let groups = settings.groups.get_or_insert_with(HashSet::new);
                match std::fs::read(path(value)) {
                    Ok(data) => {
                        let words = data.split(u8::is_ascii_whitespace);
                        groups.extend(words.filter(|w| !w.is_empty()).map(<[u8]>::to_vec));
                    }
                    Err(_) => {
                        let value = text(value);
                        console.message(&format!(
                            "[bam_mpileup] Fail to open file {value}. Continue anyway."
                        ));
                    }
                }
            }
            "l" => match Bed::read(console, value) {
                Ok(read) => settings.bed = Some(read),
                Err(error) => {
                    let message = format!("Could not read file \"{}\"", text(value));
                    match error {
                        Some(error) => console.os_error("mpileup", &message, &error),
                        None => console.error("mpileup", &message),
                    }
                    return Ok(1);
                }
            },
            "r" => region = Some(value),
            "R" => settings.ignore_groups = true,
            "q" => settings.min_mapq = number(value),
            "Q" => settings.min_quality = number(value),
            "x" => settings.overlaps = false,
            "X" => with_index = true,
            "a" => settings.every += 1,
            "O" => drop(settings.fields.insert(Field::Position)),
            "s" => drop(settings.fields.insert(Field::MapqLetter)),
            "output-QNAME" => drop(settings.fields.insert(Field::Name)),
            "output-BP-5" => drop(settings.fields.insert(Field::PositionFromFive)),
            "output-extra" => settings.set_extra(console, value),
            "output-sep" => settings.separator = letter(value),
            "output-empty" => settings.empty = letter(value),
            "reverse-del" => settings.mark_reverse = true,
            "no-output-ins" => settings.no_insertions += 1,
            "no-output-ins-mods" => {}
            "no-output-del" => settings.no_deletions += 1,
            "no-output-ends" => settings.no_ends = true,
            getopt::BAD => return console.usage("mpileup", 1),
            key => global.apply(console, "mpileup", key, value)?,
        }
    }
    let fasta = fasta.or_else(|| global.reference.clone());
    if settings.redo && !settings.realign {
        console.message("Error: The -B option cannot be combined with -E");
        return Ok(1);
    }
    let read;
    let mut files = &parsed.operands[..];
    let mut indexes = &[][..];
    if let Some(list) = list {
        if with_index {
            console.message("Error: The -b option cannot be combined with -X");
            return Ok(1);
        }
        read = depth::read_files(console, list)?;
        files = &read;
    } else if with_index {
        if !files.len().is_multiple_of(2) {
            console.message(
                "Odd number of filenames detected! Each BAM file should have an index file",
            );
            return Ok(1);
        }
        (files, indexes) = files.split_at(files.len() / 2);
    }
    if files.is_empty() {
        console.message("[mpileup] no input file/data given");
        return Ok(1);
    }

    let mut references = References {
        file: None,
        last: Vec::new(),
    };
    let mut reading = global.reading.clone();
    reading.decode_md = false;
    if let Some(name) = &fasta {
        reading.reference = Some(text(name).into_owned());
    }
    let global = Global { reading, ..global };
    let max_depth = match settings.max_depth {
        0 => i32::MAX,
        depth => depth,
    };
    let mut sources = Vec::new();
    let mut samples = Samples::default();
    let mut place = None;
    let mut header: Option<Arc<Header>> = None;
    for (i, name) in files.iter().enumerate() {
        let shown = text(name);
        let input = match open(name, &global)? {
            Ok(input) => input,
            Err(Unread::File(error)) => {
                let reason = strerror(&error);
                console.message(&format!("[mpileup] failed to open {shown}{reason}"));
                return Ok(1);
            }
            Err(Unread::Header(_)) => {
                console.message(&format!("[mpileup] fail to read the header of {shown}"));
                return Ok(1);
            }
        };
        let own = Arc::new(input.header);
        if own.lengths.iter().any(|&length| length > i32::MAX.into()) {
            return Err(Stop::Unsupported);
        }
        samples.add(name, (!settings.ignore_groups).then_some(&own.text));
        let mut query = None;
        if let Some(region) = region {
            let (kind, references) = (input.format.kind, own.names.len());
            let index = match indexes.get(i) {
                Some(index) => load_index(&path(index), kind, references),
                None => find_index(name, kind, references),
            };
            let Some(index) = index else {
                console.message(&format!("[mpileup] fail to load index for {shown}"));
                return Ok(1);
            };
            let Some((tid, start, end)) = region::parse(region, &own) else {
                let region = text(region);
                console.message(&format!(
                    "[E::mpileup] fail to parse region '{region}' with {shown}"
                ));
                return Ok(1);
            };
            if tid < 0 {
                return Err(Stop::Unsupported);
            }
            query = Some((index.region(tid, start, end), own.clone()));
            place.get_or_insert((tid, start, end));
        }
        sources.push(Source {
            reader: input.reader,
            region: query,
            pileup: Pileup::new(max_depth, settings.overlaps),
            column: None,
            aligner: Aligner::default(),
        });
        header.get_or_insert(own);
    }
    // Loading a reference can build its index. Defer that side effect
    // until the input formats and regions have been accepted.
    if let Some(name) = &fasta {
        match open_sequences(name) {
            Ok(file) => references.file = Some(file),
            Err(_) => return Ok(1),
        }
    }
    let header = header.unwrap_or_default();
    let (names, count) = (samples.names.len(), files.len());
    console.message(&format!("[mpileup] {names} samples in {count} input files"));
    let target = output.map_or_else(|| console.stdout.clone(), |name| path(name));
    let out = match (output, create_file(&target, output.is_some())) {
        (_, Ok(out)) => out,
        (name, Err(error)) => {
            let name = text(name.map_or(b"-", Vec::as_slice));
            let reason = strerror(&error);
            console.message(&format!("[mpileup] failed to write to {name}{reason}"));
            return Ok(1);
        }
    };
    if settings.max_depth == 0 {
        console.message(&format!(
            "[mpileup] Max depth set to maximum value ({max_depth})"
        ));
    } else if max_depth.wrapping_mul(count as i32) > 1 << 20 {
        console.message("[mpileup] Combined max depth is above 1M. Potential memory hog!");
    }

    let mut lines = Lines {
        settings: &settings,
        header: &header,
        files: count,
        text: Vec::new(),
        out,
    };
    let written = write_columns(console, &mut sources, &mut references, &mut lines, place);
    let closed = lines.write(0).and_then(|()| lines.out.flush());
    match (written, closed) {
        (Err(Failure::Read), _) => {
            console.error("mpileup", "error reading from input file");
            Ok(1)
        }
        (Err(Failure::Nameless(place)), _) => {
            if let Some((tid, pos)) = place {
                console.message(&format!(
                    "Failed to make empty pileup, tid {tid}, pos {pos}."
                ));
            }
            Ok(1)
        }
        (Err(Failure::Write), _) | (_, Err(_)) => {
            console.message("Failed to write pileup data.");
            Ok(1)
        }
        _ => Ok(0),
    }
}

/// Opens the output. A dash given as a name is a file like another.
fn create_file(target: &Path, is_named: bool) -> io::Result<Box<dyn Write + Send>> {
    if is_named {
        Ok(Box::new(File::create(target)?))
    } else {
        create(target)
    }
}
