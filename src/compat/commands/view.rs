//! `samtools view` and `head`.

use super::*;
use crate::hts::{
    bam::{aux_size, find_aux},
    fai,
    index::{MAX_POS, NOCOOR},
    sam,
};
use bed::Bed;
use getopt::{
    INPUT_FMT_OPTION, NO_PG, OUTPUT_FMT, OUTPUT_FMT_OPTION, REFERENCE, THREADS, VERBOSITY,
    WRITE_INDEX,
};
use header::Lines;
use std::collections::{HashMap, HashSet};

/// Values to keep, or to drop if the option started with `^`.
#[derive(Default)]
struct Names {
    set: HashSet<Vec<u8>>,
    discard: bool,
}

impl Names {
    /// Adds the words of a file. False once the reason is reported.
    fn read(&mut self, console: &mut Console, name: &[u8]) -> bool {
        match std::fs::read(path(name)) {
            Ok(words) => {
                let words = words.split(u8::is_ascii_whitespace);
                self.set
                    .extend(words.filter(|w| !w.is_empty()).map(<[u8]>::to_vec));
                true
            }
            Err(error) => {
                let message = format!("failed to open \"{}\" for reading", text(name));
                console.os_error("view", &message, &error);
                false
            }
        }
    }

    fn rejects(&self, value: &[u8]) -> bool {
        self.set.contains(value) == self.discard
    }
}

/// What a record must be to be selected.
#[derive(Default)]
struct Selection {
    on: i32,
    off: i32,
    any: i32,
    not_all: i32,
    mapq: i32,
    length: i32,
    names: Option<Names>,
    groups: Option<Names>,
    needs_group: bool,
    tag: Option<[u8; 2]>,
    values: Option<Names>,
    library: Option<Vec<u8>>,
    /// Library of each read group.
    libraries: HashMap<Vec<u8>, Vec<u8>>,
    bed: Option<Bed>,
    fraction: f64,
    seed: u32,
    expression: Option<Filter>,
}

/// The number that decides whether a template is sampled.
fn sampling_hash(name: &[u8], seed: u32) -> u32 {
    let mut key = name.iter().fold(0u32, |hash, &c| {
        hash.wrapping_mul(31)
            .wrapping_add(i32::from(c as i8) as u32)
    }) ^ seed;
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^ (key >> 16)
}

/// First number that `rand` of the GNU C library gives after `srand(seed)`.
fn first_random(seed: u32) -> u32 {
    let mut state = vec![if seed == 0 { 1 } else { seed as i32 }];
    for i in 1..31 {
        let word = i64::from(state[i - 1]);
        let word = 16807 * (word % 127_773) - 2836 * (word / 127_773);
        state.push(if word < 0 { word + 0x7fff_ffff } else { word } as i32);
    }
    for i in 31..=344 {
        let previous = if i < 34 { 0 } else { state[i - 3] };
        state.push(state[i - 31].wrapping_add(previous));
    }
    state[344] as u32 >> 1
}

/// Text of a tag up to the first NUL.
fn string(value: &[u8]) -> &[u8] {
    let end = value.iter().position(|&c| c == 0);
    &value[..end.unwrap_or(value.len())]
}

impl Selection {
    /// What it needs of the records.
    fn detail(&self) -> Detail {
        // These tags may have to be computed.
        let computed = self.tag.is_some_and(|tag| [*b"MD", *b"NM"].contains(&tag));
        let by_name = self.names.is_some() || self.fraction > 0.0;
        let by_group = self.groups.is_some() || self.needs_group || self.library.is_some();
        if computed || self.expression.is_some() {
            Detail::All
        } else if by_name || by_group || self.tag.is_some() {
            Detail::NoBases
        } else {
            Detail::Places
        }
    }

    fn accepts(&self, header: &Header, record: &Record) -> io::Result<bool> {
        if let Some(expression) = &self.expression {
            if !expression.accepts(header, record)? {
                return Ok(false);
            }
        }
        Ok(self.has_fields(header, record))
    }

    fn has_fields(&self, header: &Header, record: &Record) -> bool {
        let flag = i32::from(record.flag);
        if self.length > 0 {
            let counted = |op: &u32| matches!(op & 15, 0 | 1 | 4 | 5 | 7 | 8);
            let length: u32 = record.cigar().filter(counted).map(|op| op >> 4).sum();
            if i64::from(length) < i64::from(self.length) {
                return false;
            }
        }
        if i32::from(record.mapq) < self.mapq
            || flag & self.on != self.on
            || flag & self.off != 0
            || (self.not_all != 0 && flag & self.not_all == self.not_all)
            || (self.any != 0 && flag & self.any == 0)
        {
            return false;
        }
        if let Some(bed) = &self.bed {
            let name = usize::try_from(record.tid).ok();
            let name = name.and_then(|tid| header.names.get(tid));
            if !name.is_some_and(|name| bed.overlaps(name, record.pos, record.end())) {
                return false;
            }
        }
        if self.fraction > 0.0 {
            let hash = sampling_hash(record.qname(), self.seed) & 0xff_ffff;
            if f64::from(hash) / f64::from(0x100_0000) >= self.fraction {
                return false;
            }
        }
        let aux = record.aux();
        // Position of the type of a tag, and of what follows its value.
        let find = |tag| find_aux(aux, tag).map(|(at, _)| (aux[at + 2], &aux[at + 3..]));
        if self.groups.is_some() || self.needs_group {
            match (find(*b"RG"), &self.groups) {
                (Some((_, value)), Some(groups)) if groups.rejects(string(value)) => return false,
                (None, _) if self.needs_group => return false,
                _ => {}
            }
        }
        if let Some(tag) = self.tag {
            let Some((kind, value)) = find(tag) else {
                return false;
            };
            if let Some(values) = &self.values {
                let rejected = match sam::int_value(kind, value) {
                    Some(n) => values.rejects(n.to_string().as_bytes()),
                    None if kind == b'A' => values.rejects(string(&value[..1])),
                    None => values.rejects(string(value)),
                };
                if rejected {
                    return false;
                }
            }
        }
        if self
            .names
            .as_ref()
            .is_some_and(|names| names.rejects(record.qname()))
        {
            return false;
        }
        if let Some(library) = &self.library {
            let group = find(*b"RG").map(|(_, value)| string(value));
            if group.and_then(|group| self.libraries.get(group)) != Some(library) {
                return false;
            }
        }
        true
    }
}

/// Changes to the records that are selected.
#[derive(Default)]
struct Edit {
    add_flags: i32,
    remove_flags: i32,
    keep_tags: Option<HashSet<[u8; 2]>>,
    remove_tags: Option<HashSet<[u8; 2]>>,
}

/// `parse_aux_list`.
fn add_tags(tags: &mut Option<HashSet<[u8; 2]>>, mut list: &[u8]) -> bool {
    let tags = tags.get_or_insert_default();
    while let Some((&tag, rest)) = list.split_first_chunk() {
        tags.insert(tag);
        match rest.split_first() {
            Some((b',', rest)) => list = rest,
            None => return true,
            Some(_) => return false,
        }
    }
    list.is_empty()
}

impl Edit {
    /// False if the tags of the record are malformed.
    fn apply(&self, record: &mut Record) -> bool {
        record.flag = ((i32::from(record.flag) | self.add_flags) & !self.remove_flags) as u16;
        let (tags, keep) = match (&self.keep_tags, &self.remove_tags) {
            (Some(tags), _) => (tags, true),
            (None, Some(tags)) => (tags, false),
            (None, None) => return true,
        };
        let aux = record.aux();
        let mut kept = Vec::with_capacity(aux.len());
        let mut at = 0;
        while at < aux.len() {
            let size = aux
                .get(at + 2)
                .and_then(|&kind| aux_size(kind, &aux[at + 3..]));
            let Some(tag) = size.and_then(|size| aux.get(at..at + 3 + size)) else {
                return false;
            };
            if tags.contains(&tag[..2]) == keep {
                kept.extend_from_slice(tag);
            }
            at += tag.len();
        }
        if kept.len() < aux.len() {
            record.set_aux(&kept);
        }
        true
    }
}

/// Everything a run needs once its files are open.
struct Run<'a> {
    filter: Selection,
    edit: Edit,
    unmap: bool,
    header: Header,
    output: Option<Output<'a>>,
    rejected: Option<Output<'a>>,
    output_name: Option<&'a [u8]>,
    rejected_name: Option<&'a [u8]>,
    processed: i64,
    count: i64,
}

impl Run<'_> {
    fn emit(&mut self, console: &mut Console, record: &Record, selected: bool) -> Result<(), Stop> {
        let (output, name) = if selected {
            (&mut self.output, self.output_name)
        } else {
            (&mut self.rejected, self.rejected_name)
        };
        let Some(output) = output else {
            return Ok(());
        };
        output.writer.write(&self.header, record).map_err(|error| {
            let name = name.map_or("standard output".into(), |n| format!("\"{}\"", text(n)));
            console.os_error("view", &format!("writing to {name} failed"), &error);
            Stop::Status(1)
        })?;
        Ok(())
    }

    /// Writes a record where it belongs. Gives the error of a wrong expression.
    fn process(
        &mut self,
        console: &mut Console,
        record: &mut Record,
    ) -> Result<io::Result<()>, Stop> {
        self.processed += 1;
        let accepted = match self.filter.accepts(&self.header, record) {
            Ok(accepted) => accepted,
            Err(error) => return Ok(Err(error)),
        };
        if accepted {
            self.count += 1;
            if self.output.is_none() {
                return Ok(Ok(()));
            }
            if !self.edit.apply(record) {
                let name = text(record.qname()).into_owned();
                console.error("view", &format!("malformed aux data for record \"{name}\""));
                return Err(Stop::Status(1));
            }
            self.emit(console, record, true)?;
        } else if self.unmap {
            record.flag |= flags::UNMAP;
            record.mapq = 0;
            record.isize = 0;
            if record.set_cigar(&[]).is_err() {
                return Err(Stop::Status(1));
            }
            self.emit(console, record, true)?;
        } else {
            self.emit(console, record, false)?;
        }
        Ok(Ok(()))
    }
}

/// A reference and a half-open interval of it.
type Place = (i32, i64, i64);

/// The intervals of a set of regions, in the order of the file.
fn sorted_places(
    console: &mut Console,
    filter: &mut Selection,
    regions: &[Vec<u8>],
    header: &Header,
) -> Result<Vec<Place>, Stop> {
    let mut unplaced = false;
    if !regions.is_empty() {
        let mut named = Bed::default();
        for region in regions {
            match region::parse(region, header) {
                Some((tid, start, end)) if tid >= 0 => {
                    named.add(&header.names[tid as usize], start, end);
                }
                Some(_) => unplaced = true,
                None => named.add(region, 0, i64::from(i32::MAX)),
            }
        }
        named.finish();
        match &mut filter.bed {
            Some(bed) => bed.intersect(&named),
            None => filter.bed = Some(named),
        }
    }
    let Some(bed) = filter.bed.take() else {
        console.error(
            "view",
            "No regions or BED file have been provided. Aborting.",
        );
        return Err(Stop::Status(1));
    };
    if bed.regions.is_empty() && !unplaced {
        console.error(
            "view",
            "Region list is empty or could not be created. Aborting.",
        );
        return Err(Stop::Status(1));
    }
    let mut spans = Vec::new();
    for (name, intervals) in &bed.regions {
        match header.tid(name).ok().flatten() {
            Some(tid) => spans.extend(intervals.iter().map(|&(start, end)| (tid, start, end))),
            None => log::warning!(
                "hts_itr_regions",
                "Region '{}' specifies an unknown reference name. Continue anyway",
                text(name)
            ),
        }
    }
    spans.sort_unstable();
    if unplaced {
        spans.push((NOCOOR, 0, MAX_POS));
    }
    Ok(spans)
}

/// Lines of a reference index, as the description of its sequences.
fn header_from_fai(input: &mut Input, name: &[u8]) -> io::Result<()> {
    let mut header = input.header.text.clone();
    for line in std::fs::read(path(name))?.split(|&c| c == b'\n') {
        if let Some(tab) = line.iter().position(|&c| c == b'\t') {
            let (length, _) = crate::hts::tbx::parse_integer(&line[tab..], 10);
            header.extend_from_slice(b"@SQ\tSN:");
            header.extend_from_slice(&line[..tab]);
            header.extend_from_slice(format!("\tLN:{length}\n").as_bytes());
        }
    }
    input.header = Header::from_text(header)?;
    Ok(())
}

fn number(value: &[u8]) -> Option<f64> {
    std::str::from_utf8(value).ok()?.trim_start().parse().ok()
}

pub(super) fn view(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [
        INPUT_FMT_OPTION,
        OUTPUT_FMT,
        OUTPUT_FMT_OPTION,
        REFERENCE,
        THREADS,
        WRITE_INDEX,
        VERBOSITY,
        NO_PG,
        ("add-flags", true, "add-flags"),
        ("bam", false, "b"),
        ("count", false, "c"),
        ("cram", false, "C"),
        ("customised-index", false, "X"),
        ("customized-index", false, "X"),
        ("excl-flags", true, "F"),
        ("exclude-flags", true, "F"),
        ("excl-no-read-group", false, "n"),
        ("excl-no-readgroup", false, "n"),
        ("exclude-no-read-group", false, "n"),
        ("exclude-no-readgroup", false, "n"),
        ("expr", true, "e"),
        ("expression", true, "e"),
        ("fai-reference", true, "t"),
        ("fast", false, "1"),
        ("fetch-pairs", false, "P"),
        ("header-only", false, "H"),
        ("help", false, "help"),
        ("incl-flags", true, "rf"),
        ("include-flags", true, "rf"),
        ("rf", true, "rf"),
        ("keep-tag", true, "keep-tag"),
        ("library", true, "l"),
        ("min-mapq", true, "q"),
        ("min-MQ", true, "q"),
        ("min-mq", true, "q"),
        ("min-qlen", true, "m"),
        ("no-header", false, "no-header"),
        ("output", true, "o"),
        ("output-unselected", true, "U"),
        ("QNAME-file", true, "N"),
        ("qname-file", true, "N"),
        ("read-group", true, "r"),
        ("read-group-file", true, "R"),
        ("readgroup", true, "r"),
        ("readgroup-file", true, "R"),
        ("region-file", true, "region-file"),
        ("regions-file", true, "region-file"),
        ("remove-B", false, "B"),
        ("remove-flags", true, "remove-flags"),
        ("remove-tag", true, "x"),
        ("require-flags", true, "f"),
        ("save-counts", true, "save-counts"),
        ("subsample", true, "subsample"),
        ("subsample-seed", true, "subsample-seed"),
        ("tag", true, "d"),
        ("tag-file", true, "D"),
        ("target-file", true, "L"),
        ("targets-file", true, "L"),
        ("uncompressed", false, "u"),
        ("unmap", false, "p"),
        ("unoutput", true, "U"),
        ("use-index", false, "M"),
        ("with-header", false, "h"),
        ("sanitize", true, "z"),
    ];
    let shorts = "SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n";
    let parsed = getopt::parse(args, shorts, &longs);
    let unsupported = |o: &(&str, Vec<u8>)| matches!(o.0, "B" | "P" | "z");
    if parsed.options.iter().any(unsupported) {
        return Err(Stop::Unsupported);
    }

    let mut global = Global::default();
    let mut filter = Selection::default();
    let mut edit = Edit::default();
    let (mut with_header, mut only_header, mut count) = (false, false, false);
    let (mut kind, mut unmap, mut no_program) = (None, false, false);
    let (mut multi_region, mut with_index) = (false, false);
    // `None` is the seed made from the header.
    let mut seed = None;
    let mut level = None;
    let (mut output_name, mut rejected_name, mut counts_name, mut fai) = (None, None, None, None);
    for (key, value) in &parsed.options {
        let shown = text(value);
        let fail = |console: &mut Console, message: &str, status: i32| {
            console.error("view", message);
            Err(Stop::Status(status))
        };
        match *key {
            "s" | "subsample" => {
                let whole = *key == "subsample";
                let auto = value
                    .get(..5)
                    .is_some_and(|v| v.eq_ignore_ascii_case(b"auto."));
                let (kept, fraction) = if whole {
                    (seed, number(value).filter(|n| (0.0..=1.0).contains(n)))
                } else if auto {
                    (None, number(&value[4..]))
                } else {
                    let (n, read) = crate::hts::tbx::parse_integer(value, 10);
                    let fraction = value[read..].starts_with(b".").then(|| &value[read..]);
                    (Some(n as u32), fraction.and_then(number))
                };
                let Some(fraction) = fraction else {
                    // A bad --subsample ends the command without an error status.
                    let message = format!("Incorrect sampling argument \"{shown}\"");
                    return fail(console, &message, i32::from(!whole));
                };
                (seed, filter.fraction) = (kept, fraction);
            }
            "subsample-seed" if value.eq_ignore_ascii_case(b"auto") => seed = None,
            "subsample-seed" => match long(value, 0) {
                Some(n) => seed = Some(n as u32),
                None => return fail(console, &format!("Incorrect seed argument \"{shown}\""), 0),
            },
            "m" | "q" => {
                let Some(n) = integer(value) else {
                    let name = if *key == "m" { "min_qlen" } else { "min_mapQ" };
                    return fail(console, &format!("Incorrect {name} \"{shown}\""), 0);
                };
                *(if *key == "m" {
                    &mut filter.length
                } else {
                    &mut filter.mapq
                }) = n;
            }
            "c" => count = true,
            "save-counts" => counts_name = Some(&value[..]),
            "S" => {}
            "b" => kind = Some("b"),
            "C" => kind = Some("c"),
            "e" => {
                if filter.expression.is_some() {
                    // samtools keeps the first one and then reads its own memory.
                    return Err(Stop::Unsupported);
                }
                filter.expression = Some(Filter::new(&shown));
            }
            "t" => fai = Some(value.clone()),
            "h" => with_header = true,
            "H" => only_header = true,
            "no-header" => (with_header, only_header) = (false, false),
            "o" => output_name = Some(&value[..]),
            "U" => rejected_name = Some(&value[..]),
            "X" => with_index = true,
            "f" | "F" | "rf" | "G" | "add-flags" | "remove-flags" => {
                let Some(flag) = flags::parse(value) else {
                    return fail(console, &format!("Unknown flag '{shown}'"), 1);
                };
                let place = match *key {
                    "f" => &mut filter.on,
                    "F" => &mut filter.off,
                    "rf" => &mut filter.any,
                    "G" => &mut filter.not_all,
                    "add-flags" => &mut edit.add_flags,
                    _ => &mut edit.remove_flags,
                };
                *place |= flag;
            }
            "u" => level = Some(0),
            "1" => level = Some(1),
            "l" => filter.library = Some(value.clone()),
            "p" => unmap = true,
            "L" | "region-file" => {
                multi_region |= *key == "region-file";
                match Bed::read(console, value) {
                    Ok(bed) => filter.bed = Some(bed),
                    Err(error) => {
                        let message = format!("Could not read file \"{shown}\"");
                        if let Some(error) = error {
                            console.os_error("view", &message, &error);
                            return Ok(1);
                        }
                        return fail(console, &message, 1);
                    }
                }
            }
            "r" => {
                let groups = filter.groups.get_or_insert_default();
                if groups.discard {
                    let message =
                        "cannot mix include and exclude read-group files in the same command line";
                    return fail(console, message, 1);
                }
                groups.set.insert(value.clone());
            }
            "R" | "N" => {
                let (place, kind) = if *key == "R" {
                    (&mut filter.groups, "group")
                } else {
                    (&mut filter.names, "name")
                };
                let discard = value.starts_with(b"^");
                if place.as_ref().is_some_and(|names| names.discard != discard) {
                    let message = format!(
                        "cannot mix include and exclude read-{kind} files in the same command line"
                    );
                    return fail(console, &message, 1);
                }
                let names = place.get_or_insert_default();
                names.discard = discard;
                if !names.read(console, value.strip_prefix(b"^").unwrap_or(value)) {
                    return Ok(1);
                }
            }
            "n" => filter.needs_group = true,
            "d" | "D" => {
                let separated = value
                    .get(2)
                    .is_none_or(|&c| c == b':' || (*key == "D" && c == b';'));
                let long_enough = value.len() >= if *key == "d" { 2 } else { 4 };
                let (Some(&tag), true, true) = (value.first_chunk(), separated, long_enough) else {
                    let what = if *key == "d" { "value" } else { "file" };
                    return fail(
                        console,
                        &format!("Invalid \"tag:{what}\" option: \"{shown}\""),
                        1,
                    );
                };
                if let Some(other) = filter.tag.filter(|&other| other != tag) {
                    let message = format!(
                        "Different tag \"{}\" was specified before: \"{shown}\"",
                        text(&other)
                    );
                    return fail(console, &message, 1);
                }
                filter.tag = Some(tag);
                let value = value.get(3..).unwrap_or_default();
                if *key == "D" {
                    if !filter.values.get_or_insert_default().read(console, value) {
                        return Ok(1);
                    }
                } else if !value.is_empty() {
                    filter
                        .values
                        .get_or_insert_default()
                        .set
                        .insert(value.to_vec());
                }
            }
            "M" => multi_region = true,
            "no-PG" => no_program = true,
            "x" | "keep-tag" => {
                let (place, list) = match value.strip_prefix(b"^") {
                    Some(list) if *key == "x" => (&mut edit.keep_tags, list),
                    _ if *key == "x" => (&mut edit.remove_tags, &value[..]),
                    _ => (&mut edit.keep_tags, &value[..]),
                };
                if !add_tags(place, list) {
                    console.message(
                        "main_samview: Error parsing option, auxiliary tags should be exactly \
                         two characters long.",
                    );
                    return console.usage("view", 1);
                }
            }
            "help" => return console.usage("view --help", 0),
            getopt::BAD if value == b"?" => return console.usage("view --help", 0),
            getopt::BAD if value.is_empty() => return console.usage("view", 1),
            getopt::BAD => {
                let message = if value.starts_with(b"--") {
                    format!("unrecognised option '{shown}'")
                } else {
                    format!("invalid option -- '{shown}'")
                };
                console.error("view", &message);
                return console.usage("view", 1);
            }
            key => global.apply(console, "view", key, value)?,
        }
    }

    if let Some(fai) = &fai {
        let reference = text(fai.strip_suffix(b".fai").unwrap_or(fai));
        for options in [&mut global.reading, &mut global.writing] {
            options.reference = Some(reference.clone().into_owned());
        }
    }
    with_header |= only_header;
    let mode = |name| Ok(mode_of(name)?.unwrap_or_default());
    let mut modes = [mode(output_name)?, mode(rejected_name)?];
    if let Some(kind) = kind {
        modes = [kind, kind];
    } else if level.is_some() {
        if level == Some(0) && modes.contains(&"z") {
            console.message("[view] Warning option -u ignored due to filename suffix");
        }
        for (mode, name) in modes.iter_mut().zip([output_name, rejected_name]) {
            let sam = name.is_some_and(|n| n.to_ascii_lowercase().ends_with(b".sam"));
            if mode.is_empty() && !sam {
                *mode = "b";
            }
        }
    }
    let (name, mut regions) = match parsed.operands.split_first() {
        Some((name, rest)) => (&name[..], rest),
        None if console.has_input() => (&b"-"[..], &[][..]),
        None if args.is_empty() => return console.usage("view", 0),
        None => {
            let message = "No input provided or missing option argument.";
            console.error("view", message);
            return console.usage("view", 1);
        }
    };
    if unmap && rejected_name.is_some() {
        console.error(
            "view",
            "Options --unoutput and --unmap are mutually exclusive.",
        );
        return Ok(1);
    }

    let shown = text(name);
    let unreadable = format!("[main_samview] fail to read the header from \"{shown}\".");
    let mut input = match open(name, &global)? {
        Ok(input) => input,
        Err(Unread::File(error)) => {
            console.os_error(
                "view",
                &format!("failed to open \"{shown}\" for reading"),
                &error,
            );
            return Ok(1);
        }
        Err(Unread::Header(..)) => {
            console.message(&unreadable);
            return Ok(1);
        }
    };
    // The whole-file marker is the only unsupported region. It does not
    // require a reference dictionary to recognize.
    if multi_region
        && !only_header
        && regions
            .iter()
            .skip(usize::from(with_index))
            .any(|r| r == b".")
    {
        return Err(Stop::Unsupported);
    }

    let changed = filter.groups.is_some() || filter.fraction > 0.0 || !(count || no_program);
    let mut parsed_lines = if changed || filter.library.is_some() {
        Some(Lines::parse(&input.header).map_err(|_| Stop::Unsupported)?)
    } else {
        None
    };
    // Only build the reference index after native command acceptance.
    if let (None, Some(reference)) = (&fai, &global.reference) {
        let index = [&reference[..], b".fai"].concat();
        let name = path(reference);
        if path(&index).exists() || fai::index_file(&name, None, None).is_ok() {
            fai = Some(index);
        } else {
            log::error!(
                "fai_path",
                "Failed to build index file for reference file '{}'",
                text(reference)
            );
        }
    }
    if let (Some(fai), Kind::Sam, true) = (&fai, input.format.kind, input.header.names.is_empty()) {
        if header_from_fai(&mut input, fai).is_err() {
            console.message(&unreadable);
            return Ok(1);
        }
        if parsed_lines.is_some() {
            parsed_lines = Some(Lines::parse(&input.header).map_err(|_| {
                console.message(&unreadable);
                Stop::Status(1)
            })?);
        }
    }

    if let Some(mut lines) = parsed_lines {
        if let Some(groups) = &filter.groups {
            lines.lines.retain(|line| {
                line.kind != *b"RG" || line.get(b"ID").is_none_or(|id| groups.set.contains(id))
            });
        }
        if filter.fraction > 0.0 {
            let seed = *seed.get_or_insert_with(|| {
                let text = if filter.groups.is_some() {
                    lines.text()
                } else {
                    input.header.text.clone()
                };
                string(&text).iter().fold(2_166_136_261u32, |hash, &c| {
                    (hash ^ u32::from(c)).wrapping_mul(16_777_619)
                })
            });
            let mut fraction = Vec::new();
            sam::push_g(&mut fraction, filter.fraction);
            let fraction = text(&fraction);
            lines.add_comment(format!("Sub-sampled fraction={fraction} seed={seed}"));
        }
        for line in lines.of(b"RG") {
            if let (Some(id), Some(library)) = (line.get(b"ID"), line.get(b"LB")) {
                filter.libraries.insert(id.to_vec(), library.to_vec());
            }
        }
        if !(count || no_program) {
            lines.add_program(&command_line("view", &parsed));
        }
        if changed {
            input.header.text = lines.text();
        }
    }
    filter.seed = match seed {
        Some(seed) if seed != 0 => first_random(seed),
        _ => 0,
    };

    let mut run = Run {
        filter,
        edit,
        unmap: unmap && !count,
        header: input.header,
        output: None,
        rejected: None,
        output_name,
        rejected_name,
        processed: 0,
        count: 0,
    };
    if count && rejected_name.is_none() {
        input.reader.set_detail(run.filter.detail());
    }
    let inputs = &parsed.operands[..parsed.operands.len().min(1)];
    let open_output = |console: &mut Console, name: Option<&[u8]>, mode: &str| {
        let format = output_format(&global, mode);
        let path = console.target(name);
        console.check_output("view", &path, inputs)?;
        let opened = Output::create(path, format, level, &global);
        let mut output = opened.map_err(|error| {
            let name = name.map_or("standard output".into(), text);
            console.os_error(
                "view",
                &format!("failed to open \"{name}\" for writing"),
                &error,
            );
            Stop::Status(1)
        })?;
        let explicit = global.output.is_some_and(|format| format.kind != Kind::Sam);
        if global.write_index || with_header || matches!(mode, "b" | "c") || explicit {
            output.writer.write_header(&run.header).map_err(|_| {
                console.message("[main_samview] failed to write the SAM header");
                Stop::Status(1)
            })?;
        }
        if global.write_index && !output.with_index(console, name.unwrap_or_default()) {
            return Err(Stop::Status(1));
        }
        Ok(output)
    };
    let mut counts_file = None;
    if count {
        if let Some(name) = output_name {
            match File::create(path(name)) {
                Ok(file) => counts_file = Some(file),
                Err(error) => {
                    let message = format!("can't create \"{}\"", text(name));
                    console.os_error("view", &message, &error);
                    return Ok(1);
                }
            }
        }
    } else {
        let output = open_output(console, output_name, modes[0])?;
        if rejected_name.is_some() {
            run.rejected = Some(open_output(console, rejected_name, modes[1])?);
        }
        run.output = Some(output);
    }

    let mut status = 0;
    if !only_header {
        let mut index_name = None;
        if with_index {
            let Some((first, rest)) = regions.split_first() else {
                let message = "Incorrect number of arguments for -X option. Aborting.";
                console.error("view", message);
                return Ok(1);
            };
            (index_name, regions) = (Some(first), rest);
        }
        let indexed = index_name.is_some() || !regions.is_empty() || multi_region;
        let (kind, references) = (input.format.kind, run.header.names.len());
        let index = match index_name {
            Some(name) => load_index(&path(name), kind, references),
            None if indexed => find_index(name, kind, references),
            None => None,
        };
        let usable =
            input.format.kind == Kind::Cram || input.format.compression == Compression::Bgzf;
        if indexed && (index.is_none() || !usable) {
            let message =
                "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.";
            console.error("view", message);
            return Ok(1);
        }
        status = match read(
            console,
            &mut run,
            &mut input.reader,
            index,
            regions,
            multi_region,
        ) {
            Ok(Some((region, error))) => {
                match region {
                    Some(tid) => {
                        let message = format!("retrieval of region #{tid} failed");
                        console.error("view", &message);
                    }
                    None => {
                        let message = format!("error reading file \"{shown}\"");
                        console.os_error("view", &message, &error);
                    }
                }
                1
            }
            Ok(None) => 0,
            Err(Stop::Status(status)) => status,
            Err(stop) => return Err(stop),
        };
    }

    if status == 0 && count {
        let line = format!("{}\n", run.count);
        match &mut counts_file {
            Some(file) => status = i32::from(file.write_all(line.as_bytes()).is_err()),
            None => console.print(line.as_bytes()),
        }
    }
    if let (0, Some(name)) = (status, counts_name) {
        let report = format!(
            "{{\n    \"records_processed\" : {},\n    \"records_filter_accepted\" : {},\n    \
             \"records_filter_rejected\" : {}\n}}\n",
            run.processed,
            run.count,
            run.processed - run.count
        );
        if let Err(error) = std::fs::write(path(name), report) {
            console.os_error(
                "view",
                &format!("failed to open \"{}\"", text(name)),
                &error,
            );
            status = 1;
        }
    }
    let null = [Some("standard output"), Some("file")];
    for ((output, name), null) in [(run.output, output_name), (run.rejected, rejected_name)]
        .into_iter()
        .zip(null)
    {
        if output.is_some_and(|output| output.finish().is_err()) {
            let name = name.map(|n| format!("\"{}\"", text(n)));
            let name = name.or(null.map(str::to_owned)).unwrap_or_default();
            console.error("view", &format!("error closing {name}: -1"));
            status = 1;
        }
    }
    Ok(status)
}

/// Reads the records of the file or of its regions. Gives the error that
/// stopped it, with the number of the reference if it was in a region.
fn read(
    console: &mut Console,
    run: &mut Run<'_>,
    reader: &mut AlnReader,
    index: Option<AlignmentIndex>,
    regions: &[Vec<u8>],
    multi_region: bool,
) -> Result<Option<(Option<i32>, io::Error)>, Stop> {
    let mut record = Record::default();
    let whole = !multi_region && regions.is_empty();
    let Some(index) = index.filter(|_| !whole) else {
        return loop {
            match reader.read(&run.header, &mut record) {
                Ok(true) => {
                    if let Err(error) = run.process(console, &mut record)? {
                        break Ok(Some((None, error)));
                    }
                }
                Ok(false) => break Ok(None),
                Err(error) => break Ok(Some((None, error))),
            }
        };
    };
    let places: Vec<Option<Place>> = if multi_region {
        let places = sorted_places(console, &mut run.filter, regions, &run.header)?;
        places.into_iter().map(Some).collect()
    } else {
        let place = |region: &Vec<u8>| region::parse(region, &run.header);
        regions.iter().map(place).collect()
    };
    // Where the previous interval ended: its records were given with it.
    let mut previous = (NOCOOR, 0);
    for (i, place) in places.into_iter().enumerate() {
        let query = place.map(|place| (place, index.region(place.0, place.1, place.2)));
        let query = query.filter(|(_, region)| !matches!(region, Region::Bgzf(None)));
        let Some(((tid, _, end), mut region)) = query else {
            if multi_region {
                continue;
            }
            let region = text(&regions[i]);
            console.message(&format!(
                "[main_samview] region \"{region}\" specifies an invalid region or unknown \
                 reference. Continue anyway."
            ));
            continue;
        };
        let given = if previous.0 == tid && multi_region {
            previous.1
        } else {
            i64::MIN
        };
        loop {
            match region.read(reader, true, &run.header, &mut record) {
                Ok(true) if tid >= 0 && record.pos < given => {}
                Ok(true) => {
                    let processed = run.process(console, &mut record)?;
                    processed.map_err(|_| Stop::Status(1))?;
                }
                Ok(false) => break,
                Err(error) => return Ok(Some((Some(tid), error))),
            }
        }
        previous = (tid, end);
    }
    Ok(None)
}

pub(super) fn head(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [
        INPUT_FMT_OPTION,
        REFERENCE,
        THREADS,
        VERBOSITY,
        ("headers", true, "h"),
        ("records", true, "n"),
    ];
    let parsed = getopt::parse(args, "h:n:T:@:", &longs);
    let mut global = Global::default();
    let (mut headers, mut records) = (None, 0);
    for (key, value) in &parsed.options {
        let n = || crate::hts::tbx::parse_integer(value, 0).0 as u64;
        match *key {
            "h" => headers = Some(n()),
            "n" => records = n(),
            getopt::BAD => return console.usage("head", 1),
            key => global.apply(console, "head", key, value)?,
        }
    }
    let name = match &parsed.operands[..] {
        [name] => name,
        [] if console.has_input() => &b"-"[..],
        [] => return console.usage("head", 0),
        _ => return console.usage("head", 1),
    };
    let shown = text(name);
    let mut input = match open(name, &global)? {
        Ok(input) => input,
        Err(Unread::File(error)) => {
            console.os_error(
                "head",
                &format!("failed to open \"{shown}\" for reading"),
                &error,
            );
            return Ok(1);
        }
        Err(Unread::Header(..)) => {
            console.error(
                "head",
                &format!("failed to read the header from \"{shown}\""),
            );
            return Ok(1);
        }
    };
    let header = string(&input.header.text);
    let lines = header.split_inclusive(|&c| c == b'\n');
    let shown_lines = usize::try_from(headers.unwrap_or(u64::MAX)).unwrap_or(usize::MAX);
    let size = lines.take(shown_lines).map(<[u8]>::len).sum::<usize>();
    console.print(&header[..size]);
    let mut record = Record::default();
    let mut line = Vec::new();
    for _ in 0..records {
        match input.reader.read(&input.header, &mut record) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                console.error("head", &format!("\"{shown}\" is truncated"));
                return Ok(1);
            }
        }
        line.clear();
        if let Err(error) = sam::format_line(&record, &input.header, &mut line) {
            console.os_error("head", "couldn't format record", &error);
            return Ok(1);
        }
        line.push(b'\n');
        console.print(&line);
    }
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sampling_draws_the_numbers_of_the_c_library() {
        assert_eq!(first_random(1), 1_804_289_383);
        assert_eq!(first_random(42), 71_876_166);
    }

    #[test]
    fn tags_are_two_characters() {
        let mut tags = None;
        assert!(add_tags(&mut tags, b"NM,MD"));
        assert!(add_tags(&mut tags, b"RG,"));
        assert_eq!(tags.as_ref().map(HashSet::len), Some(3));
        assert!(!add_tags(&mut tags, b"NMX"));
        assert!(!add_tags(&mut tags, b"NM,M"));
    }
}
