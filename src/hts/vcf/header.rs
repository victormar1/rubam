//! Header lines and the dictionaries that number them.

use super::{
    number::write_int, quoted, text, CONTIG, FILTER, FORMAT, GENERIC, HT_FLAG, HT_INT, HT_REAL,
    HT_STR, INFO, STRUCTURED, V4_2, V4_4, V4_5, VL_A, VL_FIXED, VL_G, VL_LA, VL_LG, VL_LR, VL_M,
    VL_P, VL_R, VL_VAR,
};
use crate::hts::{
    log::{error, warning},
    tbx::parse_integer,
};
use std::{
    collections::{HashMap, HashSet},
    hash::{BuildHasherDefault, Hasher},
    sync::{
        atomic::{AtomicU64, Ordering},
        Arc, Mutex, PoisonError,
    },
};

/// Fast hash for the short names that every record looks up.
#[derive(Default)]
pub struct NameHasher(u64);

impl Hasher for NameHasher {
    fn write(&mut self, bytes: &[u8]) {
        let mut add = |x: u64| {
            self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x517c_c1b7_2722_0a95);
        };
        let (words, rest) = bytes.as_chunks::<8>();
        for word in words {
            add(u64::from_le_bytes(*word));
        }
        let mut last = [0u8; 8];
        last[..rest.len()].copy_from_slice(rest);
        add(u64::from_le_bytes(last));
    }

    fn finish(&self) -> u64 {
        self.0 ^ self.0 >> 32
    }
}

/// Largest number given to a name: a header must not take all the memory.
const MAX_ID: usize = 1 << 24;

type Names = HashMap<Box<[u8]>, u32, BuildHasherDefault<NameHasher>>;

/// Key and value; the quotes of the value are kept.
pub type Field = (Vec<u8>, Vec<u8>);

/// A header line. `value` is set in generic lines only.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Hrec {
    pub kind: usize,
    pub key: Vec<u8>,
    pub value: Option<Vec<u8>>,
    pub fields: Vec<Field>,
}

impl Hrec {
    /// Value of the first field with this name, in any case.
    pub fn find(&self, key: &[u8]) -> Option<&[u8]> {
        let found = self
            .fields
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(key));
        found.map(|(_, v)| v.as_slice())
    }

    /// Adds a field, between quotes if asked.
    pub fn push(&mut self, key: &[u8], value: &[u8], quote: bool) {
        let value = if quote {
            [b"\"", value, b"\""].concat()
        } else {
            value.to_vec()
        };
        self.fields.push((key.to_vec(), value));
    }

    fn set_kind(&mut self) {
        self.kind = match self.key.as_slice() {
            b"contig" => CONTIG,
            b"INFO" => INFO,
            b"FILTER" => FILTER,
            b"FORMAT" => FORMAT,
            _ if !self.fields.is_empty() => STRUCTURED,
            _ => GENERIC,
        };
    }

    /// The same line without `IDX`, which belongs to its header.
    pub fn duplicate(&self) -> Self {
        let mut out = self.clone();
        out.fields.retain(|(k, _)| k != b"IDX");
        out
    }

    /// Text of the line, with `IDX` in BCF only.
    pub fn write(&self, out: &mut Vec<u8>, is_bcf: bool) {
        out.extend_from_slice(b"##");
        out.extend_from_slice(&self.key);
        out.push(b'=');
        if let Some(value) = &self.value {
            out.extend_from_slice(value);
            out.push(b'\n');
            return;
        }
        out.push(b'<');
        let mut first = true;
        for (key, value) in &self.fields {
            if !is_bcf && key == b"IDX" {
                continue;
            }
            if !first {
                out.push(b',');
            }
            first = false;
            out.extend_from_slice(key);
            out.push(b'=');
            out.extend_from_slice(value);
        }
        out.extend_from_slice(b">\n");
    }

    /// Key of the lines that are unique by their whole value or by their ID.
    fn unique_key(&self) -> Option<Vec<u8>> {
        match self.kind {
            GENERIC => {
                let value = self.value.as_deref().unwrap_or_default();
                Some([b"##", self.key.as_slice(), b"=", value].concat())
            }
            STRUCTURED => {
                let id = self.find(b"ID")?;
                Some([b"##", self.key.as_slice(), b"=<ID=", id, b">"].concat())
            }
            _ => None,
        }
    }

    /// Warns about names that the specification forbids.
    fn check(&self) {
        let context = "bcf_hrec_check";
        if self.kind > CONTIG || self.kind == FILTER {
            return;
        }
        let Some(id) = self.find(b"ID") else {
            warning!(context, "Missing ID attribute in one or more header lines");
            return;
        };
        let first = id.first().copied().unwrap_or(0);
        if self.kind == CONTIG {
            let valid = |c: &u8| c.is_ascii_graphic() && !b"\"'(),<>[\\]`{}".contains(c);
            if first == b'*' || first == b'=' || id.is_empty() || !id.iter().all(valid) {
                warning!(context, "Invalid contig name: \"{}\"", text(id));
            }
            return;
        }
        let valid = |c: &u8| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'.');
        let start = first == b'.' || first.is_ascii_digit() || id.is_empty();
        if (start || !id.iter().all(valid)) && !(self.kind == INFO && id == b"1000G") {
            warning!(context, "Invalid tag name: \"{}\"", text(id));
        }
    }
}

/// Outcome of the reading of one header line.
pub enum Line {
    Record(Hrec),
    /// Not a `##` line.
    Other,
    /// Skipped, after a message.
    Malformed,
    Failed,
}

/// Reads the `##` line at the start of `s`, and returns what it used of it.
pub fn parse_line(s: &[u8]) -> (Line, usize) {
    let context = "bcf_hdr_parse_line";
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let ends = |c: u8| c == 0 || c == b'\n';
    if at(0) != b'#' || at(1) != b'#' {
        return (Line::Other, 0);
    }
    // Length of the line, its end included.
    let whole = |from: usize| {
        let mut q = from;
        while !ends(at(q)) {
            q += 1;
        }
        (q, q + usize::from(at(q) != 0))
    };
    let malformed = |from: usize| {
        let (end, used) = whole(from);
        let line = quoted(&s[..end], '"');
        error!(context, "Could not parse the header line: {line}");
        (Line::Malformed, used)
    };

    let mut q = 2;
    while !ends(at(q)) && at(q) != b'=' {
        q += 1;
    }
    if at(q) != b'=' || q == 2 {
        return malformed(q);
    }
    let mut out = Hrec {
        kind: GENERIC,
        key: s[2..q].to_vec(),
        value: None,
        fields: Vec::new(),
    };
    q += 1;
    if at(q) != b'<' {
        let (end, used) = whole(q);
        out.value = Some(s[q..end].to_vec());
        return (Line::Record(out), used);
    }

    let mut open = 1;
    while !ends(at(q)) && open > 0 {
        q += 1;
        while at(q) == b' ' {
            q += 1;
        }
        let start = q;
        if at(q).is_ascii_alphabetic() || at(q) == b'_' {
            q += 1;
            while at(q).is_ascii_alphanumeric() || matches!(at(q), b'_' | b'.') {
                q += 1;
            }
        }
        let key = start..q;
        while at(q) == b' ' {
            q += 1;
        }
        if at(q) != b'=' || key.is_empty() {
            return malformed(q);
        }
        q += 1;
        while at(q) == b' ' {
            q += 1;
        }

        let mut start = q;
        let ending = match at(q) {
            b'"' => {
                start += 1;
                Some(b'"')
            }
            b'[' => Some(b']'),
            _ => None,
        };
        if ending.is_some() {
            q += 1;
        }
        while !ends(at(q)) {
            if let Some(ending) = ending {
                let escapes = s[start..q].iter().rev().take_while(|c| **c == b'\\');
                if at(q) == ending && escapes.count() % 2 == 0 {
                    break;
                }
            } else {
                match at(q) {
                    b'<' => open += 1,
                    b'>' => open -= 1,
                    _ => {}
                }
                if open == 0 || (at(q) == b',' && open == 1) {
                    break;
                }
            }
            q += 1;
        }
        let mut end = q;
        if ending == Some(b']') {
            if at(q) != b']' {
                let line = quoted(&s[..q], '"');
                error!(context, "Missing ']' in header line {line}");
                return (Line::Failed, 0);
            }
            q += 1;
            end = q;
        }
        while end > start && s[end - 1] == b' ' {
            end -= 1;
        }
        let quote = ending == Some(b'"');
        out.push(&s[key], &s[start..end], quote);
        if quote && at(q) == b'"' {
            q += 1;
        }
        if at(q) == b'>' {
            open -= i32::from(open != 0);
            q += 1;
        }
    }
    if open != 0 {
        warning!(
            context,
            "Incomplete header line, trying to proceed anyway:\n\t[{}]\n\t[{}]",
            text(s),
            at(q)
        );
    }
    let (end, used) = whole(q);
    if !s[q..end]
        .iter()
        .all(|c| c.is_ascii_whitespace() || *c == 0x0b)
    {
        let line = quoted(&s[..end], '"');
        warning!(context, "Dropped trailing junk from header line '{line}'");
    }
    (Line::Record(out), used)
}

/// What a dictionary knows of a name.
#[derive(Clone, Debug)]
pub struct Entry {
    pub name: Box<[u8]>,
    pub id: usize,
    /// Number, kind of number, type and column type of each use of an ID
    /// ([`FILTER`], [`INFO`], [`FORMAT`]); length of a contig in the first.
    pub info: [u64; 3],
    pub lines: [Option<Arc<Hrec>>; 3],
}

impl Entry {
    /// Whether the ID was declared for this column.
    pub fn has(&self, column: usize) -> bool {
        self.info[column] & 0xf != 0xf
    }

    pub fn length(&self, column: usize) -> u32 {
        (self.info[column] >> 8 & 0xf) as u32
    }

    pub fn number(&self, column: usize) -> u32 {
        (self.info[column] >> 12) as u32
    }

    pub fn value_type(&self, column: usize) -> u32 {
        (self.info[column] >> 4 & 0xf) as u32
    }
}

/// Names in the order of their numbers. A number may have no name, and a
/// contig that was removed then added again has two.
#[derive(Clone, Debug, Default)]
pub struct Dictionary {
    entries: Vec<Entry>,
    slots: Vec<Option<u32>>,
    names: Names,
}

impl Dictionary {
    /// Count of the numbers in use, the unnamed ones included.
    pub fn len(&self) -> usize {
        self.slots.len()
    }

    pub fn get(&self, id: i32) -> Option<&Entry> {
        let slot = (*self.slots.get(usize::try_from(id).ok()?)?)?;
        self.entries.get(slot as usize)
    }

    pub fn find(&self, name: &[u8]) -> Option<&Entry> {
        self.entries.get(*self.names.get(name)? as usize)
    }

    /// Number of a name, or -1.
    pub fn id(&self, name: &[u8]) -> i32 {
        self.find(name).map_or(-1, |e| e.id as i32)
    }

    pub fn entries(&self) -> &[Entry] {
        &self.entries
    }

    fn position(&self, name: &[u8]) -> Option<usize> {
        self.names.get(name).map(|i| *i as usize)
    }

    /// Gives a number to a name, which may be known already.
    fn set(&mut self, name: &[u8], id: Option<usize>) -> Option<usize> {
        let id = id.unwrap_or(self.slots.len());
        if id > MAX_ID {
            error!("bcf_hdr_set_idx", "IDX={id} is too large");
            return None;
        }
        if self.slots.get(id).is_some_and(Option::is_some) {
            error!(
                "bcf_hdr_set_idx",
                "Conflicting IDX={id} lines in the header dictionary, the new tag is {}",
                text(name)
            );
            return None;
        }
        let entry = Entry {
            name: name.into(),
            id,
            info: [15; 3],
            lines: [None, None, None],
        };
        let position = match self.position(name) {
            Some(position) => {
                self.entries[position] = entry;
                position
            }
            None => {
                self.entries.push(entry);
                self.names
                    .insert(name.into(), self.entries.len() as u32 - 1);
                self.entries.len() - 1
            }
        };
        if self.slots.len() <= id {
            self.slots.resize(id + 1, None);
        }
        self.slots[id] = Some(position as u32);
        Some(position)
    }
}

/// Fields often come in the same order: the one that followed the last time is
/// tried before any search.
#[derive(Default)]
pub struct Order {
    after: Vec<u32>,
    last: usize,
}

impl Order {
    pub fn restart(&mut self) {
        self.last = 0;
    }

    pub fn find<'a>(&mut self, names: &'a Dictionary, name: &[u8]) -> Option<&'a Entry> {
        let guess = self.after.get(self.last).map_or(0, |i| *i as usize);
        let place = match names.entries.get(guess) {
            Some(entry) if *entry.name == *name => guess,
            _ => {
                let place = names.position(name)?;
                if self.after.len() <= self.last {
                    self.after.resize(self.last + 1, 0);
                }
                self.after[self.last] = place as u32;
                place
            }
        };
        self.last = place + 1;
        names.entries.get(place)
    }
}

/// Numbers of one header in another one.
struct Translation {
    /// Which headers it was made for, and at which state.
    target: (u64, u64),
    source: u64,
    /// `None` if every shared name has the same number.
    ids: Option<[Vec<i32>; 2]>,
}

/// Place given to a new line in the dictionaries.
enum Place {
    Refused,
    Free,
    Entry {
        contig: bool,
        position: usize,
        column: usize,
    },
}

pub struct Header {
    /// Identity, never shared by two headers.
    uid: u64,
    /// Changes with the dictionaries.
    generation: u64,
    pub ids: Dictionary,
    pub contigs: Dictionary,
    sample_ids: Names,
    samples: Vec<Box<[u8]>>,
    lines: Vec<Arc<Hrec>>,
    unique: HashMap<Vec<u8>, Arc<Hrec>>,
    /// Version read from `##fileformat`, 0 if unknown.
    version: i64,
    /// Whether fields can be listed: htslib links their numbers to their names
    /// after a change, not when it creates a header.
    pub linked: bool,
    /// Samples of the file that are kept, once a choice was made.
    pub keep: Option<Vec<bool>>,
    translation: Mutex<Option<Translation>>,
}

impl Default for Header {
    fn default() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        Self {
            uid: NEXT.fetch_add(1, Ordering::Relaxed),
            generation: 0,
            ids: Dictionary::default(),
            contigs: Dictionary::default(),
            sample_ids: Names::default(),
            samples: Vec::new(),
            lines: Vec::new(),
            unique: HashMap::new(),
            version: 0,
            linked: true,
            keep: None,
            translation: Mutex::new(None),
        }
    }
}

/// An error that was already reported.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Invalid;

fn read_version(value: &[u8]) -> i64 {
    let parse = || {
        let start = value.windows(4).position(|w| w == b"VCFv")? + 4;
        let point = start + value[start..].iter().position(|c| *c == b'.')?;
        let major = parse_integer(&value[start..], 10).0;
        let minor = parse_integer(&value[point + 1..], 10).0;
        major
            .checked_mul(1_000_000)?
            .checked_add(minor.checked_mul(1000)?)
    };
    parse().unwrap_or_else(|| {
        warning!(
            "bcf_get_version",
            "Couldn't get VCF version, considering as 4.2"
        );
        V4_2
    })
}

impl Header {
    /// `bcf_hdr_init("w")`: a header with its version and the filter `PASS`.
    pub fn new() -> Self {
        let mut out = Self::default();
        for line in [
            &b"##fileformat=VCFv4.2"[..],
            b"##FILTER=<ID=PASS,Description=\"All filters passed\">",
        ] {
            // Both are valid, and new in an empty header.
            let _ = out.append(line);
        }
        out.version = V4_2;
        out.linked = false;
        out
    }

    /// `bcf_hdr_parse`
    pub fn parse(&mut self, txt: &[u8]) -> Result<(), Invalid> {
        let context = "bcf_hdr_parse";
        let txt = &txt[..txt.iter().position(|c| *c == 0).unwrap_or(txt.len())];
        let first = match parse_line(txt).0 {
            Line::Record(line) => Some(line),
            _ => None,
        };
        if !first
            .as_ref()
            .is_some_and(|l| l.key.eq_ignore_ascii_case(b"fileformat"))
        {
            warning!(
                context,
                "The first line should be ##fileformat; is the VCF/BCF header broken?"
            );
        }
        if let Some(line) = first {
            self.add(line)?;
        }
        self.append(b"##FILTER=<ID=PASS,Description=\"All filters passed\">")?;

        let mut p = 0;
        loop {
            let rest = &txt[p..];
            let (line, used) = parse_line(rest);
            p += used;
            match line {
                Line::Record(line) => {
                    self.add(line)?;
                    continue;
                }
                Line::Malformed => continue,
                Line::Failed => {
                    error!(context, "Could not parse header line: Success");
                    return Err(Invalid);
                }
                Line::Other => {}
            }
            if rest.starts_with(b"#CHROM\t") || rest.starts_with(b"#CHROM ") {
                break;
            }
            let end = rest.iter().position(|c| *c == b'\n');
            if !rest.is_empty() {
                let line = quoted(&rest[..end.unwrap_or(rest.len())], '"');
                warning!(context, "Could not parse header line: {line}");
            }
            match end {
                Some(end) => p += end + 1,
                None => {
                    error!(context, "Could not parse the header, sample line not found");
                    return Err(Invalid);
                }
            }
        }
        self.parse_samples(&txt[p..])?;
        self.check_sanity();
        Ok(())
    }

    /// Reads the `#CHROM` line.
    pub fn parse_samples(&mut self, line: &[u8]) -> Result<(), Invalid> {
        let context = "bcf_hdr_parse_sample_line";
        let message = "either the fields are incorrect or spaces are present instead of tabs";
        let Some(rest) = line.strip_prefix(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO") else {
            error!(
                context,
                "Could not parse the \"#CHROM..\" line, {message}:\n\t{}",
                text(line)
            );
            return Err(Invalid);
        };
        if matches!(rest.first(), None | Some(b'\n')) {
            return Ok(());
        }
        let Some(rest) = rest.strip_prefix(b"\tFORMAT\t") else {
            let message = "either FORMAT is missing or spaces are present instead of tabs";
            error!(
                context,
                "Could not parse the \"#CHROM..\" line, {message}:\n\t{}",
                text(line)
            );
            return Err(Invalid);
        };
        let end = rest.iter().position(|c| *c == b'\n').unwrap_or(rest.len());
        let ended = end < rest.len();
        let mut names = rest[..end].split(|c| *c == b'\t').peekable();
        while let Some(name) = names.next() {
            // A tab at the very end of the text is not followed by a name.
            if name.is_empty() && names.peek().is_none() && !ended {
                break;
            }
            self.add_sample(name)?;
        }
        Ok(())
    }

    pub fn add_sample(&mut self, name: &[u8]) -> Result<(), Invalid> {
        let context = "bcf_hdr_add_sample_len";
        if name.iter().all(|c| c.is_ascii_whitespace() || *c == 0x0b) {
            error!(
                context,
                "Empty sample name: trailing spaces/tabs in the header line?"
            );
            return Err(Invalid);
        }
        if self.sample_ids.contains_key(name) {
            error!(context, "Duplicated sample name '{}'", text(name));
            return Err(Invalid);
        }
        let id = self.sample_ids.len() as u32;
        self.sample_ids.insert(name.into(), id);
        self.samples.truncate(id as usize);
        self.samples.push(name.into());
        self.linked = true;
        Ok(())
    }

    pub fn samples(&self) -> &[Box<[u8]>] {
        &self.samples
    }

    pub fn sample_id(&self, name: &[u8]) -> Option<usize> {
        self.sample_ids.get(name).map(|i| *i as usize)
    }

    pub fn lines(&self) -> &[Arc<Hrec>] {
        &self.lines
    }

    /// Adds a line given as text.
    pub fn append(&mut self, line: &[u8]) -> Result<(), Invalid> {
        match parse_line(line).0 {
            Line::Record(line) => self.add(line).map(drop),
            _ => Err(Invalid),
        }
    }

    /// `bcf_hdr_add_hrec`: whether the line was added. It is not if it repeats
    /// another one, or if it is not usable.
    pub fn add(&mut self, mut line: Hrec) -> Result<bool, Invalid> {
        line.set_kind();
        line.check();
        let place = self.register(&mut line)?;
        let unique = line.unique_key();
        if matches!(place, Place::Refused)
            || unique.as_ref().is_some_and(|k| self.unique.contains_key(k))
        {
            return Ok(false);
        }
        if line.kind == GENERIC && line.key == b"fileformat" {
            self.version = read_version(line.value.as_deref().unwrap_or_default());
        }
        self.linked |= line.kind != GENERIC;
        let line = Arc::new(line);
        if let Place::Entry {
            contig,
            position,
            column,
        } = place
        {
            let dictionary = if contig {
                &mut self.contigs
            } else {
                &mut self.ids
            };
            dictionary.entries[position].lines[column] = Some(line.clone());
            self.generation += 1;
        }
        if let Some(key) = unique {
            self.unique.insert(key, line.clone());
        }
        self.lines.push(line);
        Ok(true)
    }

    fn register(&mut self, line: &mut Hrec) -> Result<Place, Invalid> {
        match line.kind {
            CONTIG => self.register_contig(line),
            FILTER | INFO | FORMAT => self.register_id(line),
            _ => Ok(Place::Free),
        }
    }

    /// Number written in the line. `Err` if it is not valid.
    fn read_idx(value: &[u8]) -> Result<usize, Invalid> {
        let (idx, used) = parse_integer(value, 10);
        if used < value.len() || !(0..i64::from(i32::MAX) - 1).contains(&idx) {
            warning!(
                "bcf_hdr_register_hrec",
                "Error parsing the IDX tag, skipping"
            );
            return Err(Invalid);
        }
        Ok(idx as usize)
    }

    fn register_contig(&mut self, line: &mut Hrec) -> Result<Place, Invalid> {
        let mut length = 0;
        if let Some(value) = line.find(b"length") {
            let (value, used) = parse_integer(value, 10);
            if used == 0 || value < 0 {
                return Ok(Place::Refused);
            }
            length = value as u64;
        }
        let Some(name) = line.find(b"ID").map(<[u8]>::to_vec) else {
            return Ok(Place::Refused);
        };
        if self
            .contigs
            .find(&name)
            .is_some_and(|e| e.lines[0].is_some())
        {
            return Ok(Place::Refused);
        }
        let idx = match line.find(b"IDX").map(Self::read_idx) {
            Some(Err(Invalid)) => return Ok(Place::Refused),
            Some(Ok(idx)) => Some(idx),
            None => None,
        };
        let position = self.contigs.set(&name, idx).ok_or(Invalid)?;
        let entry = &mut self.contigs.entries[position];
        entry.info[0] = length;
        if idx.is_none() {
            add_idx(line, entry.id);
        }
        Ok(Place::Entry {
            contig: true,
            position,
            column: 0,
        })
    }

    fn register_id(&mut self, line: &mut Hrec) -> Result<Place, Invalid> {
        let context = "bcf_hdr_register_hrec";
        let is_format = line.kind == FORMAT;
        let (mut id, mut idx, mut kind, mut var, mut number) = (None, None, None, None, -1i64);
        for (key, value) in &line.fields {
            match key.as_slice() {
                b"ID" => id = Some(value.clone()),
                b"IDX" => match Self::read_idx(value) {
                    Ok(value) => idx = Some(value),
                    Err(Invalid) => return Ok(Place::Refused),
                },
                b"Type" => {
                    kind = Some(match value.as_slice() {
                        b"Integer" => HT_INT,
                        b"Float" => HT_REAL,
                        b"String" | b"Character" => HT_STR,
                        b"Flag" => HT_FLAG,
                        _ => {
                            warning!(
                                context,
                                "The type \"{}\" is not supported, assuming \"String\"",
                                text(value)
                            );
                            HT_STR
                        }
                    });
                }
                b"Number" => {
                    let known = match value.as_slice() {
                        b"A" => Some(VL_A),
                        b"R" => Some(VL_R),
                        b"G" => Some(VL_G),
                        b"." => Some(VL_VAR),
                        b"P" if is_format => Some(VL_P),
                        b"LA" if is_format => Some(VL_LA),
                        b"LR" if is_format => Some(VL_LR),
                        b"LG" if is_format => Some(VL_LG),
                        b"M" if is_format => Some(VL_M),
                        _ => None,
                    };
                    if known.is_some() {
                        var = known;
                    } else {
                        let (value, used) = parse_integer(value, 10);
                        if used > 0 {
                            number = i64::from(value as i32);
                            var = Some(VL_FIXED);
                        }
                    }
                    if var != Some(VL_FIXED) {
                        number = 0xfffff;
                    }
                }
                _ => {}
            }
        }
        if line.kind != FILTER {
            let article = if is_format { "A" } else { "An" };
            let key = text(&line.key);
            if kind.is_none() {
                warning!(
                    context,
                    "{article} {key} field has no Type defined. Assuming String"
                );
                kind = Some(HT_STR);
            }
            if var.is_none() {
                warning!(
                    context,
                    "{article} {key} field has no Number defined. Assuming '.'"
                );
                var = Some(VL_VAR);
            }
            if kind == Some(HT_FLAG) && (var != Some(VL_FIXED) || number != 0) {
                warning!(
                    context,
                    "The definition of Flag \"{key}/{}\" is invalid, forcing Number=0",
                    id.as_deref().map_or("(null)".into(), text)
                );
                var = Some(VL_FIXED);
                number = 0;
            }
        }
        let column = line.kind;
        let info = (number as u32 & 0xfffff) << 12
            | (var.unwrap_or(0xf) & 0xf) << 8
            | (kind.unwrap_or(0xf) & 0xf) << 4
            | column as u32;
        let Some(name) = id else {
            return Ok(Place::Refused);
        };
        let position = match self.ids.position(&name) {
            Some(position) if self.ids.entries[position].lines[column].is_some() => {
                return Ok(Place::Refused)
            }
            Some(position) => position,
            None => self.ids.set(&name, idx).ok_or(Invalid)?,
        };
        let entry = &mut self.ids.entries[position];
        entry.info[column] = u64::from(info);
        if idx.is_none() {
            add_idx(line, entry.id);
        }
        Ok(Place::Entry {
            contig: false,
            position,
            column,
        })
    }

    /// `bcf_hdr_get_hrec`. `class` is the key of structured lines.
    pub fn line(
        &self,
        kind: usize,
        key: &[u8],
        value: Option<&[u8]>,
        class: Option<&[u8]>,
    ) -> Option<&Arc<Hrec>> {
        match kind {
            GENERIC => match value {
                Some(value) => self.unique.get(&[b"##", key, b"=", value].concat()),
                None => self
                    .lines
                    .iter()
                    .find(|l| l.kind == GENERIC && l.key == key),
            },
            STRUCTURED => {
                let (class, value) = (class?, value?);
                if key == b"ID" {
                    let key = [b"##", class, b"=<ID=", value, b">"].concat();
                    return self.unique.get(&key);
                }
                self.lines
                    .iter()
                    .find(|l| l.kind == STRUCTURED && l.key == class && l.find(key) == Some(value))
            }
            CONTIG => self.contigs.find(value?)?.lines[0].as_ref(),
            _ => self.ids.find(value?)?.lines.get(kind)?.as_ref(),
        }
    }

    fn forget(&mut self, i: usize) {
        let line = self.lines.remove(i);
        if let Some(key) = line.unique_key() {
            if self.unique.get(&key).is_some_and(|l| Arc::ptr_eq(l, &line)) {
                self.unique.remove(&key);
            }
        }
        if line.kind <= CONTIG {
            let Some(id) = line.find(b"ID") else { return };
            let (dictionary, column) = if line.kind == CONTIG {
                (&mut self.contigs, 0)
            } else {
                (&mut self.ids, line.kind)
            };
            if let Some(position) = dictionary.position(id) {
                dictionary.entries[position].lines[column] = None;
            }
        }
        self.generation += 1;
    }

    /// `bcf_hdr_remove`: removes the lines of a kind, or those with this name.
    /// Their numbers stay taken.
    pub fn remove(&mut self, kind: usize, name: Option<&[u8]>) {
        loop {
            let found = match name {
                None => self.lines.iter().position(|l| l.kind == kind),
                Some(name) if kind <= CONTIG => {
                    let line = self.line(kind, b"ID", Some(name), None).cloned();
                    line.and_then(|line| self.lines.iter().position(|l| Arc::ptr_eq(l, &line)))
                }
                Some(name) => self.lines.iter().position(|l| {
                    l.kind == kind
                        && if kind == GENERIC {
                            l.key == name
                        } else {
                            l.find(b"ID") == Some(name)
                        }
                }),
            };
            match found {
                Some(i) => self.forget(i),
                None => return,
            }
        }
    }

    /// Removes a generic line, and those with the same key before it.
    pub fn remove_generic(&mut self, last: &Arc<Hrec>) {
        let is_it = |line: &Arc<Hrec>| line.kind == GENERIC && line.key == last.key;
        while let Some(i) = self.lines.iter().position(is_it) {
            let done = Arc::ptr_eq(&self.lines[i], last);
            self.forget(i);
            if done {
                return;
            }
        }
    }

    /// Text of the version, from the header line.
    pub fn version_text(&self) -> &[u8] {
        match self.line(GENERIC, b"fileformat", None, None) {
            Some(line) => line.value.as_deref().unwrap_or_default(),
            None => {
                warning!(
                    "bcf_hdr_get_version",
                    "No version string found, assuming VCFv4.2"
                );
                b"VCFv4.2"
            }
        }
    }

    pub fn version(&self) -> i64 {
        match self.version {
            0 => read_version(self.version_text()),
            version => version,
        }
    }

    /// Whether the phase of a first allele is written explicitly.
    pub(super) fn explicit_phase(&self) -> bool {
        self.version >= V4_4
    }

    pub fn set_version(&mut self, version: &[u8]) {
        self.version = read_version(version);
        let old = self
            .lines
            .iter()
            .position(|l| l.kind == GENERIC && l.key == b"fileformat");
        if let Some(i) = old {
            let mut line = Hrec::clone(&self.lines[i]);
            if let Some(key) = line.unique_key() {
                self.unique.remove(&key);
            }
            line.value = Some(version.to_vec());
            let key = line.unique_key();
            let line = Arc::new(line);
            if let Some(key) = key {
                self.unique.insert(key, line.clone());
            }
            self.lines[i] = line;
        }
    }

    /// `bcf_hdr_format`
    pub fn write(&self, out: &mut Vec<u8>, is_bcf: bool) {
        for line in &self.lines {
            line.write(out, is_bcf);
        }
        out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if !self.samples.is_empty() {
            out.extend_from_slice(b"\tFORMAT");
            for name in &self.samples {
                out.push(b'\t');
                out.extend_from_slice(name);
            }
        }
        out.push(b'\n');
    }

    /// `bcf_hdr_dup`: a copy where each name keeps its number.
    pub fn duplicate(&self) -> Result<Self, Invalid> {
        let mut txt = Vec::new();
        self.write(&mut txt, true);
        let mut out = Self::default();
        out.parse(&txt)?;
        Ok(out)
    }

    /// `bcf_hdr_merge`: adds the lines of `other` that are missing here.
    pub fn merge(&mut self, other: &Self) -> Result<(), Invalid> {
        let context = "bcf_hdr_merge";
        let before = self.lines.len();
        for line in &other.lines {
            if line.kind == GENERIC {
                let same = self.lines[..before.min(self.lines.len())]
                    .iter()
                    .position(|l| l.kind == GENERIC && l.key == line.key);
                match same {
                    None => {
                        self.add(line.duplicate())?;
                    }
                    Some(_) if line.key == b"fileformat" => {
                        if other.version() > self.version() {
                            let version = line.value.clone().unwrap_or_default();
                            self.set_version(&version);
                            self.linked = true;
                        }
                    }
                    Some(_) => {}
                }
                continue;
            }
            let Some(id) = line.find(b"ID") else { continue };
            let class = Some(line.key.as_slice());
            if self.line(line.kind, b"ID", Some(id), class).is_none() {
                self.add(line.duplicate())?;
            } else if matches!(line.kind, INFO | FORMAT) {
                let (Some(a), Some(b)) = (other.ids.find(id), self.ids.find(id)) else {
                    continue;
                };
                if a.length(line.kind) != b.length(line.kind) {
                    warning!(
                        context,
                        "Trying to combine \"{}\" tag definitions of different lengths",
                        text(id)
                    );
                }
                if a.value_type(line.kind) != b.value_type(line.kind) {
                    warning!(
                        context,
                        "Trying to combine \"{}\" tag definitions of different types",
                        text(id)
                    );
                }
            }
        }
        Ok(())
    }

    /// `bcf_hdr_set_samples`: keeps some samples of the file, or none.
    pub fn select_samples(&mut self, names: &[Vec<u8>]) {
        let mut keep = vec![false; self.samples.len()];
        for name in names {
            if let Some(id) = self.sample_id(name) {
                keep[id] = true;
            }
        }
        let mut flags = keep.iter();
        self.samples.retain(|_| flags.next() == Some(&true));
        self.sample_ids = self
            .samples
            .iter()
            .enumerate()
            .map(|(i, name)| (name.clone(), i as u32))
            .collect();
        self.keep = Some(keep);
    }

    /// Runs `f` with the numbers that change from this header to `target`:
    /// IDs, then contigs. It is not run if none does.
    pub(super) fn translate<T>(
        &self,
        target: &Self,
        f: impl FnOnce(&[Vec<i32>; 2]) -> T,
    ) -> Option<T> {
        let mut cache = self
            .translation
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        let wanted = (target.uid, target.generation);
        if !cache
            .as_ref()
            .is_some_and(|t| t.target == wanted && t.source == self.generation)
        {
            let map = |from: &Dictionary, to: &Dictionary| -> Vec<i32> {
                let ids = 0..from.len() as i32;
                ids.map(|id| from.get(id).map_or(-1, |e| to.id(&e.name)))
                    .collect()
            };
            let ids = [
                map(&self.ids, &target.ids),
                map(&self.contigs, &target.contigs),
            ];
            let changes = |ids: &Vec<i32>| {
                let mut pairs = ids.iter().enumerate();
                pairs.any(|(from, to)| *to >= 0 && *to as usize != from)
            };
            *cache = Some(Translation {
                target: wanted,
                source: self.generation,
                ids: ids.iter().any(changes).then_some(ids),
            });
        }
        cache.as_ref()?.ids.as_ref().map(f)
    }

    /// Warns, once per name, about reserved names with another definition.
    fn check_sanity(&self) {
        type Tag = (&'static str, &'static str, u32, i64, u32);
        const INFO_TAGS: [Tag; 21] = [
            ("AD", "R", VL_R, V4_2, HT_INT),
            ("ADF", "R", VL_R, V4_2, HT_INT),
            ("ADR", "R", VL_R, V4_2, HT_INT),
            ("AC", "A", VL_A, V4_2, HT_INT),
            ("AF", "A", VL_A, V4_2, HT_REAL),
            ("CIGAR", "A", VL_A, V4_2, HT_STR),
            ("AA", "1", VL_FIXED, V4_2, HT_STR),
            ("AN", "1", VL_FIXED, V4_2, HT_INT),
            ("BQ", "1", VL_FIXED, V4_2, HT_REAL),
            ("DB", "0", VL_FIXED, V4_2, HT_FLAG),
            ("DP", "1", VL_FIXED, V4_2, HT_INT),
            ("END", "1", VL_FIXED, V4_2, HT_INT),
            ("H2", "0", VL_FIXED, V4_2, HT_FLAG),
            ("H3", "0", VL_FIXED, V4_2, HT_FLAG),
            ("MQ", "1", VL_FIXED, V4_2, HT_REAL),
            ("MQ0", "1", VL_FIXED, V4_2, HT_INT),
            ("NS", "1", VL_FIXED, V4_2, HT_INT),
            ("SB", "4", VL_FIXED, V4_2, HT_INT),
            ("SOMATIC", "0", VL_FIXED, V4_2, HT_FLAG),
            ("VALIDATED", "0", VL_FIXED, V4_2, HT_FLAG),
            ("1000G", "0", VL_FIXED, V4_2, HT_FLAG),
        ];
        const FORMAT_TAGS: [Tag; 28] = [
            ("AD", "R", VL_R, V4_2, HT_INT),
            ("ADF", "R", VL_R, V4_2, HT_INT),
            ("ADR", "R", VL_R, V4_2, HT_INT),
            ("EC", "A", VL_A, V4_2, HT_INT),
            ("GL", "G", VL_G, V4_2, HT_REAL),
            ("GP", "G", VL_G, V4_2, HT_REAL),
            ("PL", "G", VL_G, V4_2, HT_INT),
            ("PP", "G", VL_G, V4_2, HT_INT),
            ("DP", "1", VL_FIXED, V4_2, HT_INT),
            ("LEN", "1", VL_FIXED, V4_2, HT_INT),
            ("FT", "1", VL_FIXED, V4_2, HT_STR),
            ("GQ", "1", VL_FIXED, V4_2, HT_INT),
            ("GT", "1", VL_FIXED, V4_2, HT_STR),
            ("HQ", "2", VL_FIXED, V4_2, HT_INT),
            ("MQ", "1", VL_FIXED, V4_2, HT_INT),
            ("PQ", "1", VL_FIXED, V4_2, HT_INT),
            ("PS", "1", VL_FIXED, V4_2, HT_INT),
            ("PSL", "P", VL_P, V4_4, HT_STR),
            ("PSO", "P", VL_P, V4_4, HT_INT),
            ("PSQ", "P", VL_P, V4_4, HT_INT),
            ("LGL", "LG", VL_LG, V4_5, HT_INT),
            ("LGP", "LG", VL_LG, V4_5, HT_INT),
            ("LPL", "LG", VL_LG, V4_5, HT_INT),
            ("LPP", "LG", VL_LG, V4_5, HT_INT),
            ("LEC", "LA", VL_LA, V4_5, HT_INT),
            ("LAD", "LR", VL_LR, V4_5, HT_INT),
            ("LADF", "LR", VL_LR, V4_5, HT_INT),
            ("LADR", "LR", VL_LR, V4_5, HT_INT),
        ];
        const TYPES: [&str; 4] = ["Flag", "Integer", "Float", "String"];
        static WARNED: Mutex<Option<HashSet<(usize, &'static str)>>> = Mutex::new(None);

        let context = "bcf_hdr_check_sanity";
        let version = self.version();
        let mut warned = WARNED.lock().unwrap_or_else(PoisonError::into_inner);
        let warned = warned.get_or_insert_with(HashSet::new);
        for (column, tags) in [(INFO, &INFO_TAGS[..]), (FORMAT, &FORMAT_TAGS[..])] {
            for &(name, wanted, length, since, kind) in tags {
                let Some(entry) = self.ids.find(name.as_bytes()) else {
                    continue;
                };
                if !entry.has(column) || warned.contains(&(column, name)) {
                    continue;
                }
                let found = entry.length(column);
                let wrong = if found != length {
                    if column == INFO || version < V4_4 {
                        found != VL_VAR
                    } else {
                        version >= since
                    }
                } else {
                    found == VL_FIXED && entry.number(column).to_string() != wanted
                };
                if wrong {
                    warning!(context, "{name} should be declared as Number={wanted}");
                }
                let wrong_type = entry.value_type(column) != kind;
                if wrong_type {
                    let kind = TYPES[kind as usize];
                    warning!(context, "{name} should be declared as Type={kind}");
                }
                if wrong || wrong_type {
                    warned.insert((column, name));
                }
            }
        }
    }
}

fn add_idx(line: &mut Hrec, id: usize) {
    let mut value = Vec::new();
    write_int(&mut value, id as i64);
    line.fields.push((b"IDX".to_vec(), value));
}
