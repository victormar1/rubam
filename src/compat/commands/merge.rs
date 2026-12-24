//! `samtools merge`.

use super::*;
use crate::hts::bam::find_aux;
use getopt::{
    INPUT_FMT_OPTION, NO_PG, OUTPUT_FMT, OUTPUT_FMT_OPTION, REFERENCE, THREADS, VERBOSITY,
    WRITE_INDEX,
};
use header::{Line, Lines};
use order::{By, Item, Merger, Order};
use std::collections::{HashMap, HashSet};

/// `lrand48` of the C library.
struct Random(u64);

impl Random {
    fn new(seed: i64) -> Self {
        Self(u64::from(seed as u32) << 16 | 0x330e)
    }

    fn next(&mut self) -> u64 {
        self.0 = (self.0.wrapping_mul(0x5_deec_e66d) + 0xb) & 0xffff_ffff_ffff;
        self.0 >> 17
    }
}

/// Identifiers of a file that others may have too, and their new values.
/// `None` is one the header of the file does not have.
type Names = HashMap<Vec<u8>, Option<Vec<u8>>>;

/// What a file calls its references, read groups and programs.
#[derive(Default)]
struct Translation {
    tids: Vec<i32>,
    groups: Names,
    programs: Names,
}

/// The header made of those of all files.
struct Merged {
    lines: Lines,
    tids: HashMap<Vec<u8>, i32>,
    groups: Vec<Line>,
    programs: Vec<Line>,
    comments: Vec<Line>,
    group_ids: HashSet<Vec<u8>>,
    program_ids: HashSet<Vec<u8>>,
    random: Random,
    combine_groups: bool,
    combine_programs: bool,
}

fn unique(name: &[u8], known: &HashSet<Vec<u8>>, random: &mut Random) -> Vec<u8> {
    loop {
        let id = [name, format!("-{:08X}", random.next()).as_bytes()].concat();
        if !known.contains(&id) {
            return id;
        }
    }
}

/// Adds the lines whose identifier is new, or made new. `name` replaces the
/// identifiers of all lines.
fn add_ids(
    lines: impl Iterator<Item = Line>,
    combine: bool,
    known: &mut HashSet<Vec<u8>>,
    random: &mut Random,
    name: Option<&[u8]>,
) -> Option<(Vec<Line>, Names)> {
    let (mut added, mut names) = (Vec::new(), Names::new());
    for mut line in lines {
        let id = line.get(b"ID")?.to_vec();
        let new = match name {
            Some(name) => name.to_vec(),
            None if combine || !known.contains(&id) => id.clone(),
            None => unique(&id, known, random),
        };
        if known.insert(new.clone()) {
            line.set(b"ID", Some(&new));
            added.push(line);
        }
        names.insert(id, Some(new));
    }
    if let (Some(name), true) = (name, added.is_empty()) {
        let new = if known.contains(name) {
            unique(name, known, random)
        } else {
            name.to_vec()
        };
        known.insert(new.clone());
        added.push(Line::new(b"RG", &[("ID", &new)]));
        names.insert(Vec::new(), Some(new));
    }
    Some((added, names))
}

impl Merged {
    /// Adds the header of a file. Tells how to translate its records, and
    /// whether its references are still in order. `None` if it is malformed.
    fn add(
        &mut self,
        console: &mut Console,
        header: &Header,
        name: Option<&[u8]>,
    ) -> Option<(Translation, bool)> {
        let lines = Lines::parse(header).ok()?;
        let has_first = |lines: &Lines| lines.of(b"HD").next().is_some();
        if !has_first(&self.lines) {
            if let Some(first) = lines.of(b"HD").next() {
                self.lines.add(first.clone());
            }
        }
        let mut tids = Vec::new();
        for reference in &header.names {
            let known = self.tids.len() as i32;
            if !self.tids.contains_key(reference) {
                let mut described = lines.of(b"SQ");
                let line = described.find(|l| l.get(b"SN") == Some(reference))?;
                self.lines.add(line.clone());
                self.tids.insert(reference.clone(), known);
            }
            tids.push(self.tids[reference]);
        }
        let in_order = tids.windows(2).all(|pair| pair[0] < pair[1]);
        let (mut added, groups) = add_ids(
            lines.of(b"RG").cloned(),
            self.combine_groups,
            &mut self.group_ids,
            &mut self.random,
            name,
        )?;
        let (mut added_programs, programs) = add_ids(
            lines.of(b"PG").cloned(),
            self.combine_programs,
            &mut self.program_ids,
            &mut self.random,
            None,
        )?;
        let mut link = |line: &mut Line, key: &[u8; 2]| {
            let Some(id) = line.get(key).map(<[u8]>::to_vec) else {
                return;
            };
            match programs.get(&id) {
                Some(new) => line.set(key, new.as_deref()),
                None => console.message(&format!(
                    "[W::finish_rg_pg] Tag {}:{} not found in @PG records",
                    text(key),
                    text(&id)
                )),
            }
        };
        added.iter_mut().for_each(|line| link(line, b"PG"));
        added_programs.iter_mut().for_each(|line| link(line, b"PP"));
        self.groups.append(&mut added);
        self.programs.append(&mut added_programs);
        self.comments.extend(lines.of(b"CO").cloned());
        let translation = Translation {
            tids,
            groups,
            programs,
        };
        Some((translation, in_order))
    }

    /// The lines in their final order.
    fn finish(mut self, is_unsorted: bool) -> Lines {
        if is_unsorted && self.lines.of(b"HD").next().is_some() {
            let first = self.lines.first_line();
            first.set(b"SS", None);
            first.set(b"GO", None);
            first.set(b"SO", Some(b"unsorted"));
        }
        for line in [self.groups, self.programs, self.comments].concat() {
            self.lines.add(line);
        }
        self.lines
    }
}

/// Replaces a tag, whose new value goes after the others.
fn replace_tag(record: &mut Record, tag: [u8; 2], value: Option<&[u8]>) {
    let start = record.data.len() - record.aux().len();
    if let Some((from, to)) = find_aux(record.aux(), tag) {
        record.data.drain(start + from..start + to);
    }
    if let Some(value) = value {
        record.data.extend(tag);
        record.data.push(b'Z');
        record.data.extend_from_slice(value);
        record.data.push(0);
    }
}

impl Translation {
    /// `bam_translate`.
    fn apply(&mut self, console: &mut Console, record: &mut Record) {
        for tid in [&mut record.tid, &mut record.mtid] {
            if let Some(new) = usize::try_from(*tid).ok().and_then(|i| self.tids.get(i)) {
                *tid = *new;
            }
        }
        for (tag, names) in [(b"RG", &mut self.groups), (b"PG", &mut self.programs)] {
            let aux = record.aux();
            let Some((at, _)) = find_aux(aux, *tag) else {
                continue;
            };
            let id = aux[at + 3..].split(|&c| c == 0).next().unwrap_or_default();
            if let Some(new) = names.get(id) {
                replace_tag(record, *tag, new.as_deref());
                continue;
            }
            console.message(&format!(
                "[bam_translate] {} tag \"{}\" on read \"{}\" encountered with no corresponding \
                 entry in header, tag lost. Unknown tags are only reported once per input file \
                 for each tag ID.",
                text(tag),
                text(id),
                text(record.qname())
            ));
            names.insert(id.to_vec(), None);
            replace_tag(record, *tag, None);
        }
    }
}

/// Read group of a file: its name, without folders and extension.
fn group_of(name: &[u8]) -> Vec<u8> {
    let mut stem = name;
    for (suffix, shortest) in [(".bam", 4), (".sam", 4), (".cram", 5)] {
        let suffix = suffix.as_bytes();
        if name.len() > shortest && name.ends_with(suffix) {
            stem = &name[..name.len() - suffix.len()];
        }
    }
    let base = stem.rsplit(|&c| c == b'/').next();
    base.unwrap_or_default().to_vec()
}

struct Source {
    reader: AlnReader,
    header: Header,
    translation: Translation,
    region: Option<Region>,
}

pub(super) fn merge(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [
        INPUT_FMT_OPTION,
        OUTPUT_FMT,
        OUTPUT_FMT_OPTION,
        REFERENCE,
        THREADS,
        WRITE_INDEX,
        VERBOSITY,
        NO_PG,
        ("template-coordinate", false, "template-coordinate"),
    ];
    if args.is_empty() {
        return console.usage("merge", 0);
    }
    let parsed = getopt::parse(args, "h:nNru1R:o:f@:l:cps:b:O:t:XL:", &longs);
    let mut global = Global::default();
    let (mut by, mut natural, mut tag, mut no_program) = (By::Coordinate, true, None, false);
    let (mut force, mut with_groups, mut with_index) = (false, false, false);
    let (mut output_name, mut region, mut header_name) = (None, None, None);
    let (mut level, mut status) = (None, 0);
    let mut files: Vec<Vec<u8>> = Vec::new();
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH);
    let mut seed = now.map_or(0, |now| now.as_secs() as i64);
    let (mut combine_groups, mut combine_programs) = (false, false);
    for (key, value) in &parsed.options {
        match *key {
            "r" => with_groups = true,
            "f" => force = true,
            "h" => header_name = Some(value),
            "n" => by = By::Name,
            "N" => (by, natural) = (By::Name, false),
            "template-coordinate" => by = By::Template,
            "t" => tag = Some(value),
            "o" => output_name = Some(value),
            "1" => level = Some(1),
            "u" => level = Some(0),
            "R" => region = Some(value),
            "l" => match integer(value) {
                Some(n) => level = u32::try_from(n).ok(),
                None => {
                    console.message("Invalid compression level");
                    return Ok(1);
                }
            },
            "c" => combine_groups = true,
            "p" => combine_programs = true,
            "s" => {
                let Some(number) = long(value, 10) else {
                    console.message("Invalid random seed");
                    return Ok(1);
                };
                seed = number;
            }
            "X" => with_index = true,
            "L" => return Err(Stop::Unsupported),
            "b" => {
                if with_index {
                    console.message("Error: The -b option cannot be combined with -X");
                    return Ok(1);
                }
                match read_lines(value) {
                    Some(names) => files.extend(names),
                    None => {
                        let message = format!("Invalid file list \"{}\"", text(value));
                        console.error("merge", &message);
                        status = 1;
                    }
                }
            }
            "no-PG" => no_program = true,
            getopt::BAD => return console.usage("merge", 1),
            key => global.apply(console, "merge", key, value)?,
        }
    }
    if let Some(tag) = tag {
        let letter = |i: usize| tag.get(i).copied().unwrap_or_default();
        by = By::Tag([letter(0), letter(1)], by == By::Name);
    }
    let mut operands = &parsed.operands[..];
    if output_name.is_none() {
        let Some((first, rest)) = operands.split_first() else {
            console.error("merge", "You must at least specify the output file");
            return console.usage("merge", 1);
        };
        (output_name, operands) = (Some(first), rest);
    }
    let output_name = &output_name.map(Vec::as_slice).unwrap_or_default();
    let shown = text(output_name);
    if !force && output_name != b"-" && path(output_name).is_file() {
        console.message(&format!(
            "[bam_merge] File '{shown}' exists. Please apply '-f' to overwrite. Abort."
        ));
        return Ok(1);
    }
    let mut indexes = &[][..];
    if with_index {
        if !operands.len().is_multiple_of(2) {
            console.message(
                "Odd number of filenames detected! Each BAM file should have an index file",
            );
            return Ok(1);
        }
        (operands, indexes) = operands.split_at(operands.len() / 2);
    }
    files.extend_from_slice(operands);
    if files.is_empty() {
        let message = "You must specify at least one (and usually two or more) input files";
        console.error("merge", message);
        return console.usage("merge", 1);
    }
    let format = output_format(&global, mode_of(Some(output_name))?.unwrap_or("b"));
    let target = console.target(Some(output_name));
    console.check_output("merge", &target, &files)?;

    let mut merged = Merged {
        lines: Lines::default(),
        tids: HashMap::new(),
        groups: Vec::new(),
        programs: Vec::new(),
        comments: Vec::new(),
        group_ids: HashSet::new(),
        program_ids: HashSet::new(),
        random: Random::new(seed),
        combine_groups,
        combine_programs,
    };
    if let Some(name) = header_name {
        let shown = text(name);
        let header = match open(name, &Global::default())? {
            Ok(input) => input.header,
            Err(Unread::File(error)) => {
                console.os_error("merge", &format!("cannot open \"{shown}\""), &error);
                return Ok(1);
            }
            Err(Unread::Header(_)) => {
                console.error("merge", &format!("couldn't read headers from \"{shown}\""));
                return Ok(1);
            }
        };
        if merged.add(console, &header, None).is_none() {
            return Ok(1);
        }
    }
    let mut sources = Vec::new();
    let mut kinds = Vec::new();
    let mut is_unsorted = false;
    for name in &files {
        let shown = text(name);
        let input = match open(name, &global)? {
            Ok(input) => input,
            Err(Unread::File(error)) => {
                console.os_error("merge", &format!("fail to open \"{shown}\""), &error);
                return Ok(1);
            }
            Err(Unread::Header(_)) => {
                console.error("merge", &format!("failed to read header from \"{shown}\""));
                return Ok(1);
            }
        };
        let group = with_groups.then(|| group_of(name));
        let Some((translation, in_order)) = merged.add(console, &input.header, group.as_deref())
        else {
            return Ok(1);
        };
        if !in_order && by == By::Coordinate {
            console.message(&format!(
                "[bam_merge_core] Order of targets in file {shown} caused coordinate sort to be lost"
            ));
            is_unsorted = true;
        }
        kinds.push(input.format.kind);
        sources.push(Source {
            reader: input.reader,
            header: input.header,
            translation,
            region: None,
        });
    }
    if merged.lines.of(b"HD").next().is_none() {
        console.message("[W::bam_merge_core2] No @HD tag found.");
    }
    let mut lines = merged.finish(is_unsorted);
    let Ok(mut header) = Header::from_text(lines.text()) else {
        return Ok(1);
    };
    let order = Order::new(by, natural, &lines);

    if let Some(region) = region {
        let shown = text(region);
        let place = region::parse(region, &header);
        let Some((tid, start, end)) = place else {
            console.message(&format!(
                "[bam_merge_core2] Badly formatted region or unknown reference name: \"{shown}\""
            ));
            return Ok(1);
        };
        if tid < 0 {
            // samtools reads outside of its table.
            return Err(Stop::Unsupported);
        }
        for (i, (source, name)) in sources.iter_mut().zip(&files).enumerate() {
            let references = source.header.names.len();
            let index = match indexes.get(i) {
                Some(index) => load_index(&path(index), kinds[i], references),
                None => find_index(name, kinds[i], references),
            };
            let Some(index) = index else {
                console.message(&format!(
                    "[bam_merge_core2] failed to load index for {}. Random alignment retrieval \
                     only works for indexed BAM or CRAM files.",
                    text(name)
                ));
                return Ok(1);
            };
            let mine = source.translation.tids.iter().position(|&t| t == tid);
            source.region = Some(match mine {
                Some(tid) => index.region(tid as i32, start, end),
                None => Region::Bgzf(None),
            });
        }
    }

    // One for the messages of the records, while the other calls use it too.
    let messages = std::cell::RefCell::new(console);
    let read = |source: &mut Source, item: &mut Item| -> io::Result<Result<bool, Stop>> {
        let record = &mut item.record;
        let found = match &mut source.region {
            Some(Region::Bgzf(None)) => false,
            Some(region) => region.read(&mut source.reader, true, &source.header, record)?,
            None => source.reader.read(&source.header, record)?,
        };
        if found {
            let console = &mut messages.borrow_mut();
            source.translation.apply(console, record);
            if let Err(message) = order.prepare(item) {
                console.message(message);
                return Ok(Err(Stop::Status(1)));
            }
        }
        Ok(Ok(found))
    };
    let merger = Merger::new(&order, files.len(), |i, item| {
        read(&mut sources[i], item).map_err(|_| {
            let message = format!("failed to read first record from \"{}\"", text(&files[i]));
            messages.borrow_mut().error("merge", &message);
            Stop::Status(1)
        })?
    })?;
    if !no_program {
        lines.add_program(&command_line("merge", &parsed));
        header.text = lines.text();
    }
    let failed = |message: &str, error: &io::Error| {
        let message = format!("{message} \"{shown}\"");
        messages.borrow_mut().os_error("merge", &message, error);
        Stop::Status(1)
    };
    let mut output = Output::create(target, format, level, &global)
        .map_err(|error| failed("failed to create", &error))?;
    output
        .writer
        .write_header(&header)
        .map_err(|error| failed("failed to write header to", &error))?;
    if global.write_index && !output.with_index(&mut messages.borrow_mut(), output_name) {
        return Ok(1);
    }
    let groups: Vec<Vec<u8>> = files.iter().map(|name| group_of(name)).collect();
    merger.run(
        |i, item| {
            read(&mut sources[i], item).map_err(|_| {
                let message = format!("\"{}\" is truncated", text(&files[i]));
                messages.borrow_mut().error("merge", &message);
                Stop::Status(1)
            })?
        },
        |i, record| {
            if with_groups {
                replace_tag(record, *b"RG", Some(&groups[i]));
            }
            let written = output.writer.write(&header, record);
            written.map_err(|error| failed("failed writing to", &error))?;
            Ok(())
        },
    )?;
    output
        .finish()
        .map_err(|error| failed("error closing output file", &error))?;
    Ok(status)
}
