//! `samtools depth`.

use super::*;
use crate::hts::{sam::push_int, tbx::parse_integer};
use bed::Bed;
use getopt::{INPUT_FMT_OPTION, REFERENCE, THREADS, VERBOSITY};
use std::collections::HashMap;

struct Filters {
    any_off: i32,
    any_on: i32,
    all_on: i32,
    mapq: i32,
    length: i32,
}

impl Filters {
    fn accept(&self, record: &Record) -> bool {
        let flag = i32::from(record.flag);
        record.tid >= 0
            && flag & self.any_off == 0
            && (self.any_on == 0 || flag & self.any_on != 0)
            && flag & self.all_on == self.all_on
            && i32::from(record.mapq) >= self.mapq
            && (self.length == 0 || aligned_length(record) >= i64::from(self.length))
    }
}

/// Bases of a record that are aligned, or inserted.
fn aligned_length(record: &Record) -> i64 {
    let cigar = record.cigar();
    let size = |op: u32| i64::from(op >> 4);
    if record.l_seq == 0 {
        let used = cigar.filter(|op| matches!(op & 15, 0 | 1 | 7 | 8));
        return used.map(size).sum();
    }
    let is_clip = |op: &u32| op & 15 == 4;
    let left = cigar.clone().take_while(is_clip).count();
    let right = cigar.clone().skip(left).rev().take_while(is_clip).count();
    let right = right.min(cigar.len().saturating_sub(left + 1));
    let clipped: i64 = cigar.clone().take(left).map(size).sum();
    let clipped = clipped + cigar.rev().take(right).map(size).sum::<i64>();
    i64::from(record.l_seq) - clipped
}

/// Depths of the last positions, for each file. A position is kept at the
/// remainder of its division by the size, which is a power of 2.
struct Depths {
    counts: Vec<Vec<u32>>,
    size: usize,
    /// Position after the last one of each file.
    ends: Vec<i64>,
    next: i64,
    reference: Option<i32>,
    name: Vec<u8>,
    /// Limits of the positions to write.
    region: Option<(i32, i64, i64)>,
    every: u32,
    bed: Option<Bed>,
    min_quality: i32,
    with_deletions: bool,
    text: Vec<u8>,
    out: Box<dyn Write + Send>,
}

impl Depths {
    /// The parts of an interval to write.
    fn parts(&self, name: &[u8], start: i64, end: i64) -> Vec<(i64, i64)> {
        match &self.bed {
            Some(bed) => bed.cut(name, start, end).collect(),
            None => vec![(start, end)],
        }
    }

    /// Writes the positions that have reads before a limit. Tells where it
    /// stopped.
    fn write_depths(&mut self, limit: i64) -> io::Result<i64> {
        let end = self.ends.iter().copied().max().unwrap_or_default();
        let end = end.min(limit).max(self.next);
        for (start, end) in self.parts(&self.name, self.next, end) {
            for at in start..end {
                self.text.extend_from_slice(&self.name);
                self.text.push(b'\t');
                push_int(&mut self.text, at + 1);
                let slot = at as usize & (self.size - 1);
                for (counts, end) in self.counts.iter().zip(&self.ends) {
                    self.text.push(b'\t');
                    let count = if at < *end { counts[slot] } else { 0 };
                    push_int(&mut self.text, i64::from(count));
                }
                self.text.push(b'\n');
                self.write_text(1 << 16)?;
            }
        }
        Ok(end)
    }

    /// Writes positions without reads, up to the end of the reference if
    /// there is no limit. Does nothing for a reference the file lacks.
    fn write_zeros(
        &mut self,
        header: &Header,
        tid: i32,
        start: i64,
        end: Option<i64>,
    ) -> io::Result<()> {
        let tid = tid as usize;
        let (Some(name), Some(&length)) = (header.names.get(tid), header.lengths.get(tid)) else {
            return Ok(());
        };
        self.write_zeros_of(name, start, end.unwrap_or(length))
    }

    fn write_zeros_of(&mut self, name: &[u8], start: i64, end: i64) -> io::Result<()> {
        let (start, end) = match self.region {
            Some((_, first, last)) => (start.max(first), end.min(last)),
            None => (start, end),
        };
        for (start, end) in self.parts(name, start, end) {
            for at in start..end {
                self.text.extend_from_slice(name);
                self.text.push(b'\t');
                push_int(&mut self.text, at + 1);
                for _ in &self.ends {
                    self.text.extend_from_slice(b"\t0");
                }
                self.text.push(b'\n');
                self.write_text(1 << 16)?;
            }
        }
        Ok(())
    }

    /// Writes the text once it has a size.
    fn write_text(&mut self, size: usize) -> io::Result<()> {
        if self.text.len() >= size {
            self.out.write_all(&self.text)?;
            self.text.clear();
        }
        Ok(())
    }

    /// Ends the current reference, before a record of another one if any. The
    /// header is that of the file of the record.
    fn change(&mut self, header: &Header, record: Option<&Record>) -> io::Result<()> {
        let references = header.names.len() as i32;
        if let Some(tid) = self.reference {
            let stopped = self.write_depths(i64::MAX)?;
            if self.every > 0 {
                self.write_zeros(header, tid, stopped, None)?;
            }
        }
        if self.every > 1 && self.region.is_none() {
            let first = self.reference.map_or(0, |tid| tid + 1);
            for tid in first..record.map_or(references, |r| r.tid) {
                self.write_zeros(header, tid, 0, None)?;
            }
        }
        let Some(record) = record else {
            if let (Some((tid, start, end)), None, 1..) = (self.region, self.reference, self.every)
            {
                let length = header.lengths.get(tid as usize).copied();
                self.write_zeros(header, tid, start, length.map(|n| n.min(end)))?;
            }
            return Ok(());
        };
        self.ends.fill(0);
        self.next = self.region.map_or(0, |region| region.1).max(record.pos);
        self.reference = Some(record.tid);
        self.name.clone_from(&header.names[record.tid as usize]);
        if self.every > 0 {
            self.write_zeros(header, record.tid, 0, Some(record.pos))?;
        }
        Ok(())
    }

    fn grow(&mut self, length: usize) {
        let old = self.size;
        while length >= self.size {
            self.size = (2 * self.size).max(2048);
        }
        for counts in &mut self.counts {
            let mut larger = vec![0; self.size];
            for at in self.next as usize..self.next as usize + old {
                larger[at & (self.size - 1)] = counts[at & (old - 1)];
            }
            *counts = larger;
        }
    }

    /// Adds a record. The positions before `seen` were counted for its mate.
    fn add(&mut self, header: &Header, record: &Record, seen: i64, file: usize) -> io::Result<()> {
        if self.reference != Some(record.tid) {
            self.change(header, Some(record))?;
        } else if self.next < record.pos {
            let stopped = self.write_depths(record.pos)?;
            if self.every > 0 && stopped < record.pos {
                // Not by its number, which may be another one in this file.
                let name = std::mem::take(&mut self.name);
                self.write_zeros_of(&name, stopped, record.pos)?;
                self.name = name;
            }
            self.next = record.pos;
        }
        let mut end = record.end();
        if end < self.next {
            return Err(io::Error::other("Data is not position sorted"));
        }
        let length = (end + 1 - record.pos) as usize;
        if length >= self.size {
            self.grow(length);
        }
        let mask = self.size - 1;
        let counts = &mut self.counts[file];
        for at in self.ends[file].max(record.pos)..end {
            counts[at as usize & mask] = 0;
        }

        let quality = record.qual();
        let passes = |i: usize| {
            let quality = quality.get(i).copied().unwrap_or(u8::MAX);
            u32::from(i32::from(quality) >= self.min_quality)
        };
        let (mut at, mut i) = (record.pos, 0);
        for op in record.cigar() {
            let n = i64::from(op >> 4);
            // Positions of the operation that were counted for the mate.
            let skipped = (seen - at).clamp(0, n);
            match op & 15 {
                2 if self.with_deletions => {
                    let passes = if (i as i64) < i64::from(record.l_seq) {
                        passes(i)
                    } else {
                        1
                    };
                    for at in at + skipped..at + n {
                        counts[at as usize & mask] += passes;
                    }
                    at += n;
                }
                2 | 3 => at += n,
                0 | 7 | 8 => {
                    i += skipped as usize;
                    let start = (at + skipped) as usize & mask;
                    let left = (n - skipped) as usize;
                    let (wrapped, straight) = counts.split_at_mut(start);
                    let straight = straight.iter_mut().chain(wrapped).take(left);
                    if self.min_quality <= 0 {
                        straight.for_each(|count| *count += 1);
                    } else {
                        straight.zip(i..).for_each(|(count, i)| *count += passes(i));
                    }
                    i += left;
                    at += n;
                }
                1 | 4 => i += n as usize,
                5 | 6 => {}
                op => {
                    let message = format!("Unsupported cigar op '{op}'");
                    return Err(io::Error::other(message));
                }
            }
        }
        if let Some((_, _, last)) = self.region {
            end = end.min(last);
        }
        self.ends[file] = self.ends[file].max(end);
        Ok(())
    }
}

struct Source {
    reader: AlnReader,
    header: Header,
    region: Option<Region>,
    record: Record,
    is_done: bool,
    /// End of the reads whose mate is still to come.
    mates: HashMap<Vec<u8>, i64>,
}

impl Source {
    fn advance(&mut self, filters: &Filters) -> io::Result<()> {
        loop {
            let found = match &mut self.region {
                Some(region) => {
                    region.read(&mut self.reader, true, &self.header, &mut self.record)?
                }
                None => self.reader.read(&self.header, &mut self.record)?,
            };
            if !found || filters.accept(&self.record) {
                self.is_done = !found;
                return Ok(());
            }
        }
    }

    /// End of the mate of the record, if it was seen before.
    fn overlap(&mut self) -> i64 {
        let record = &self.record;
        if record.flag & flags::PAIRED == 0 || record.flag & flags::MUNMAP != 0 {
            return 0;
        }
        if let Some(end) = self.mates.remove(record.qname()) {
            return end;
        }
        let end = record.end();
        if record.mpos == -1 || (record.tid == record.mtid && record.mpos <= end) {
            self.mates.insert(record.qname().to_vec(), end);
        }
        0
    }
}

/// `read_file_list`: names of files that exist.
pub(super) fn read_files(console: &mut Console, name: &[u8]) -> Result<Vec<Vec<u8>>, Stop> {
    let shown = text(name);
    let data = std::fs::read(path(name)).map_err(|error| {
        console.message(&format!("{shown}{}", strerror(&error)));
        Stop::Status(1)
    })?;
    let mut names = Vec::new();
    for line in data.split(|&c| c == b'\n').map(<[u8]>::trim_ascii_end) {
        if line.is_empty() {
            continue;
        }
        if !line.windows(3).any(|w| w == b"://") && !path(line).exists() {
            let is_text = line.iter().all(|&c| (b' '..=b'~').contains(&c));
            console.message(&if is_text {
                let line = text(line);
                format!("The file list \"{shown}\" appears broken, could not locate: {line}")
            } else {
                format!(
                    "Does the file \"{shown}\" really contain a list of files and do all exist?"
                )
            });
            return Err(Stop::Status(1));
        }
        names.push(line.to_vec());
    }
    if names.is_empty() {
        console.message(&format!("No files read from {shown}"));
        return Err(Stop::Status(1));
    }
    Ok(names)
}

pub(super) fn depth(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [
        ("min-MQ", true, "Q"),
        ("min-mq", true, "Q"),
        ("min-BQ", true, "q"),
        ("min-bq", true, "q"),
        ("excl-flags", true, "G"),
        ("incl-flags", true, "incl-flags"),
        ("require-flags", true, "require-flags"),
        INPUT_FMT_OPTION,
        REFERENCE,
        THREADS,
        VERBOSITY,
    ];
    let parsed = getopt::parse(args, "@:q:Q:JHd:m:l:g:G:o:ar:Xf:b:s", &longs);
    let mut global = Global::default();
    let mut filters = Filters {
        any_off: i32::from(flags::UNMAP | flags::SECONDARY | flags::DUP | flags::QCFAIL),
        any_on: 0,
        all_on: 0,
        mapq: 0,
        length: 0,
    };
    let (mut region, mut bed, mut list, mut output) = (None, None, None, None);
    let (mut every, mut min_quality) = (0, 0);
    let (mut with_deletions, mut with_names) = (false, false);
    let (mut without_overlaps, mut with_index) = (false, false);
    let number = |value: &[u8]| parse_integer(value, 10).0 as i32;
    for (key, value) in &parsed.options {
        match *key {
            "a" => every += 1,
            "b" => match Bed::read(console, value) {
                Ok(read) => bed = Some(read),
                Err(error) => {
                    let message = format!("Could not read file \"{}\"", text(value));
                    match error {
                        Some(error) => console.os_error("depth", &message, &error),
                        None => console.error("depth", &message),
                    }
                    return Ok(1);
                }
            },
            "f" => list = Some(value),
            "d" | "m" => {}
            "g" | "G" | "incl-flags" | "require-flags" => {
                let Some(flag) = flags::parse(value) else {
                    console.error("depth", &format!("Unknown flag '{}'", text(value)));
                    return Ok(1);
                };
                match *key {
                    "g" => filters.any_off &= !flag,
                    "G" => filters.any_off |= flag,
                    "incl-flags" => filters.any_on |= flag,
                    _ => filters.all_on |= flag,
                }
            }
            "l" => filters.length = number(value),
            "H" => with_names = true,
            "q" => min_quality = number(value),
            "Q" => filters.mapq = number(value),
            "J" => with_deletions = true,
            "o" if output.is_some() => {}
            "o" => output = Some(value),
            "r" => region = Some(value),
            "s" => without_overlaps = true,
            "X" => with_index = true,
            getopt::BAD => return console.usage("depth", 1),
            key => global.apply(console, "depth", key, value)?,
        }
    }
    let read;
    let mut files = &parsed.operands[..];
    if let Some(list) = list {
        if with_index {
            console.error("depth", "The -f option cannot be combined with -X");
            return Ok(1);
        }
        read = read_files(console, list)?;
        files = &read;
    } else if files.is_empty() {
        return console.usage("depth", 0);
    }
    // With indexes samtools names their columns after them.
    let titles = if with_index {
        &files[files.len() - files.len() / 2..]
    } else {
        files
    };
    let mut indexes = &[][..];
    if with_index {
        (files, indexes) = files.split_at(files.len() / 2);
    }

    let detail = if min_quality > 0 || filters.length != 0 {
        Detail::All
    } else if without_overlaps {
        Detail::NoBases
    } else {
        Detail::Places
    };
    let mut sources = Vec::new();
    let mut place = None;
    for (i, name) in files.iter().enumerate() {
        let shown = text(name);
        let input = match open(name, &global)? {
            Ok(input) => input,
            Err(Unread::File(error)) => {
                let message = format!("Cannot open input file \"{shown}\"");
                console.os_error("depth", &message, &error);
                return Ok(1);
            }
            Err(Unread::Header(_)) => {
                console.message(&format!("Failed to read header for \"{shown}\""));
                return Ok(1);
            }
        };
        let mut source = Source {
            reader: input.reader,
            header: input.header,
            region: None,
            record: Record::default(),
            is_done: false,
            mates: HashMap::new(),
        };
        source.reader.set_detail(detail);
        if let Some(region) = region {
            let (kind, references) = (input.format.kind, source.header.names.len());
            let index = match indexes.get(i) {
                Some(index) => load_index(&path(index), kind, references),
                None => find_index(name, kind, references),
            };
            let Some(index) = index else {
                console.error("depth", &format!("cannot load index for \"{shown}\""));
                return Ok(1);
            };
            let Some((tid, start, end)) = region::parse(region, &source.header) else {
                let region = text(region);
                console.error("depth", &format!("cannot parse region \"{region}\""));
                return Ok(1);
            };
            if tid < 0 {
                return Err(Stop::Unsupported);
            }
            source.region = Some(index.region(tid, start, end));
            place.get_or_insert((tid, start, end));
        }
        sources.push(source);
    }
    if sources.is_empty() {
        return Ok(0);
    }
    let mut output_name = "stdout".into();
    let out: Box<dyn Write + Send> = match output {
        Some(name) => {
            let target = path(name);
            console.check_output("depth", &target, files)?;
            output_name = text(name);
            match File::create(target) {
                Ok(file) => Box::new(file),
                Err(error) => {
                    let message = format!("Cannot open \"{output_name}\" for writing.");
                    console.os_error("depth", &message, &error);
                    return Ok(1);
                }
            }
        }
        None => create(&console.stdout).map_err(|_| Stop::Status(1))?,
    };
    let mut depths = Depths {
        counts: vec![Vec::new(); sources.len()],
        size: 0,
        ends: vec![0; sources.len()],
        next: 0,
        reference: None,
        name: Vec::new(),
        region: place,
        every,
        bed,
        min_quality,
        with_deletions,
        text: Vec::new(),
        out,
    };
    if with_names {
        depths.text.extend_from_slice(b"#CHROM\tPOS");
        for title in titles {
            depths.text.push(b'\t');
            depths.text.extend_from_slice(title);
        }
        depths.text.push(b'\n');
    }

    let mut status = 0;
    let first = sources.iter_mut().try_for_each(|s| s.advance(&filters));
    if first.is_err() {
        status = 1;
    }
    while status == 0 {
        let waiting = sources.iter().enumerate().filter(|(_, s)| !s.is_done);
        let next = waiting.min_by_key(|(i, s)| (s.record.tid, s.record.pos, *i));
        let added = match next {
            Some((i, _)) => {
                let source = &mut sources[i];
                let seen = if without_overlaps {
                    source.overlap()
                } else {
                    0
                };
                let added = depths.add(&source.header, &source.record, seen, i);
                if added.is_ok() && source.advance(&filters).is_err() {
                    status = 1;
                }
                added.and_then(|()| depths.write_text(1 << 16))
            }
            None => {
                if let Err(error) = depths.change(&sources[0].header, None) {
                    console.error("depth", &error.to_string());
                    status = 1;
                }
                break;
            }
        };
        if let Err(error) = added {
            console.error("depth", &error.to_string());
            status = 1;
        }
    }
    let closed = depths.write_text(0).and_then(|()| depths.out.flush());
    if let (Err(error), 0) = (closed, status) {
        let message = format!("error on closing \"{output_name}\"");
        console.os_error("depth", &message, &error);
        status = 1;
    }
    Ok(status)
}
