//! `samtools idxstats`, `flagstat` and `quickcheck`.

use super::*;
use getopt::{INPUT_FMT_OPTION, THREADS, VERBOSITY};
use std::{fmt::Write as _, io::Read};

/// Mapped and unmapped records of each reference, then those without one.
type Counts = (Vec<[u64; 2]>, [u64; 2]);

/// Counts read record by record, for a file without a usable index.
fn count_records(console: &mut Console, input: &mut Input) -> io::Result<Option<Counts>> {
    let mut placed = vec![[0u64; 2]; input.header.names.len()];
    let mut unplaced = [0u64; 2];
    let mut last = -2;
    let mut record = Record::default();
    input.reader.set_detail(Detail::Places);
    while input.reader.read(&input.header, &mut record)? {
        let counts = match usize::try_from(record.tid) {
            Ok(tid) => &mut placed[tid],
            Err(_) => &mut unplaced,
        };
        if record.tid != last {
            if last >= -1 && counts[0] + counts[1] > 0 {
                console.error("idxstats", "file is not position sorted");
                return Ok(None);
            }
            last = record.tid;
        }
        counts[usize::from(record.flag & flags::UNMAP != 0)] += 1;
    }
    Ok(Some((placed, unplaced)))
}

pub(super) fn idxstats(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let parsed = getopt::parse(args, "@:X", &[INPUT_FMT_OPTION, VERBOSITY, THREADS]);
    let mut global = Global::default();
    let mut with_index = false;
    for (key, value) in &parsed.options {
        match *key {
            "X" => with_index = true,
            getopt::BAD => return console.usage("idxstats", 1),
            key => global.apply(console, "idxstats", key, value)?,
        }
    }
    let (name, index_name) = match (&parsed.operands[..], with_index) {
        ([name], false) => (name, None),
        ([name, index], true) => (name, Some(index)),
        ([], _) => return console.usage("idxstats", 0),
        _ => return console.usage("idxstats", 1),
    };
    let shown = text(name);
    let mut input = match open(name, &global)? {
        Ok(input) => input,
        Err(Unread::File(error)) => {
            console.os_error("idxstats", &format!("failed to open \"{shown}\""), &error);
            return Ok(1);
        }
        Err(Unread::Header(..)) => {
            console.error(
                "idxstats",
                &format!("failed to read header for \"{shown}\""),
            );
            return Ok(1);
        }
    };
    let mut index = None;
    if input.format.kind == Kind::Bam {
        let references = input.header.names.len();
        index = match index_name {
            Some(index) => load_index(&path(index), Kind::Bam, references),
            None => find_index(name, Kind::Bam, references),
        };
        if index.is_none() {
            let message = format!("fail to load index for \"{shown}\", reverting to slow method");
            console.error("idxstats", &message);
        }
    }
    let (placed, unplaced) = match index {
        Some(index) => {
            let counts = |i| index.counts(i).into();
            let placed = (0..input.header.names.len()).map(counts).collect();
            (placed, [0, index.unplaced()])
        }
        None => match count_records(console, &mut input) {
            Ok(Some(counts)) => counts,
            _ => {
                console.error("idxstats", &format!("failed to process \"{shown}\""));
                return Ok(1);
            }
        },
    };
    let mut out = Vec::new();
    let references = input.header.names.iter().zip(&input.header.lengths);
    for ((name, length), [mapped, unmapped]) in references.zip(placed) {
        out.extend_from_slice(name);
        out.extend_from_slice(format!("\t{length}\t{mapped}\t{unmapped}\n").as_bytes());
    }
    out.extend_from_slice(format!("*\t0\t{}\t{}\n", unplaced[0], unplaced[1]).as_bytes());
    console.print(&out);
    Ok(0)
}

/// Counts of the reads that passed and failed quality checks.
type Pair = [i64; 2];

#[derive(Default)]
struct FlagStat {
    reads: Pair,
    primary: Pair,
    secondary: Pair,
    supplementary: Pair,
    duplicates: Pair,
    primary_duplicates: Pair,
    mapped: Pair,
    primary_mapped: Pair,
    paired: Pair,
    read1: Pair,
    read2: Pair,
    proper: Pair,
    both_mapped: Pair,
    singletons: Pair,
    other_reference: Pair,
    other_reference_high: Pair,
}

impl FlagStat {
    fn add(&mut self, record: &Record) {
        let flag = record.flag;
        let has = |bits: u16| flag & bits != 0;
        let w = usize::from(has(flags::QCFAIL));
        let mapped = !has(flags::UNMAP);
        self.reads[w] += 1;
        if has(flags::SECONDARY) {
            self.secondary[w] += 1;
        } else if has(flags::SUPPLEMENTARY) {
            self.supplementary[w] += 1;
        } else {
            self.primary[w] += 1;
            if has(flags::PAIRED) {
                self.paired[w] += 1;
                self.proper[w] += i64::from(has(flags::PROPER_PAIR) && mapped);
                self.read1[w] += i64::from(has(flags::READ1));
                self.read2[w] += i64::from(has(flags::READ2));
                if mapped && has(flags::MUNMAP) {
                    self.singletons[w] += 1;
                } else if mapped {
                    self.both_mapped[w] += 1;
                    if record.mtid != record.tid {
                        self.other_reference[w] += 1;
                        self.other_reference_high[w] += i64::from(record.mapq >= 5);
                    }
                }
            }
            self.primary_mapped[w] += i64::from(mapped);
            self.primary_duplicates[w] += i64::from(has(flags::DUP));
        }
        self.mapped[w] += i64::from(mapped);
        self.duplicates[w] += i64::from(has(flags::DUP));
    }

    /// Rows with their name, and the total their percentage is of.
    fn rows(&self) -> [(&'static str, Pair, Option<Pair>); 16] {
        [
            ("in total", self.reads, None),
            ("primary", self.primary, None),
            ("secondary", self.secondary, None),
            ("supplementary", self.supplementary, None),
            ("duplicates", self.duplicates, None),
            ("primary duplicates", self.primary_duplicates, None),
            ("mapped", self.mapped, Some(self.reads)),
            ("primary mapped", self.primary_mapped, Some(self.primary)),
            ("paired in sequencing", self.paired, None),
            ("read1", self.read1, None),
            ("read2", self.read2, None),
            ("properly paired", self.proper, Some(self.paired)),
            ("with itself and mate mapped", self.both_mapped, None),
            ("singletons", self.singletons, Some(self.paired)),
            (
                "with mate mapped to a different chr",
                self.other_reference,
                None,
            ),
            (
                "with mate mapped to a different chr",
                self.other_reference_high,
                None,
            ),
        ]
    }

    fn json(&self) -> String {
        let mut out = String::from("{\n");
        for (w, title) in ["QC-passed reads", "QC-failed reads"].iter().enumerate() {
            let _ = writeln!(out, " \"{title}\": {{ ");
            for (i, (name, counts, total)) in self.rows().iter().enumerate() {
                let name = if i == 0 { "total" } else { name };
                let (quality, end) = if i == 15 {
                    (" (mapQ >= 5)", "")
                } else {
                    ("", ",")
                };
                let _ = writeln!(out, "  \"{name}{quality}\": {}{end} ", counts[w]);
                if let Some(total) = total {
                    let share = percent(counts[w], total[w]);
                    let share = share.unwrap_or_else(|| "null".into());
                    let _ = writeln!(out, "  \"{name} %\": {share}, ");
                }
            }
            out.push_str(if w == 0 { " },\n" } else { " }\n" });
        }
        out + "}\n"
    }

    fn table(&self, tabs: bool) -> String {
        let mut out = String::new();
        for (i, (name, [passed, failed], total)) in self.rows().iter().enumerate() {
            let suffix = match (i, tabs) {
                (0, _) => " (QC-passed reads + QC-failed reads)",
                (15, _) => " (mapQ>=5)",
                _ => "",
            };
            let shares = total.map(|total| {
                let share = |w: usize, n: i64| {
                    percent(n, total[w]).map_or("N/A".into(), |share| share + "%")
                };
                (share(0, *passed), share(1, *failed))
            });
            if tabs {
                let name = if i == 0 { "total" } else { name };
                let _ = writeln!(out, "{passed}\t{failed}\t{name}{suffix}");
                if let Some((passed, failed)) = shares {
                    let _ = writeln!(out, "{passed}\t{failed}\t{name} %");
                }
            } else {
                let _ = write!(out, "{passed} + {failed} {name}{suffix}");
                if let Some((passed, failed)) = shares {
                    let _ = write!(out, " ({passed} : {failed})");
                }
                out.push('\n');
            }
        }
        out
    }
}

/// Samtools divides in single precision.
fn percent(n: i64, total: i64) -> Option<String> {
    (total != 0).then(|| format!("{:.2}", f64::from(n as f32 / total as f32) * 100.0))
}

pub(super) fn flagstat(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [INPUT_FMT_OPTION, getopt::OUTPUT_FMT, VERBOSITY, THREADS];
    let parsed = getopt::parse(args, "@:O:", &longs);
    let mut global = Global::default();
    let mut layout = &b"default"[..];
    for (key, value) in &parsed.options {
        match *key {
            "O" => layout = value,
            getopt::BAD => return console.usage("flagstat", 1),
            key => global.apply(console, "flagstat", key, value)?,
        }
    }
    let name = match &parsed.operands[..] {
        [name] => name,
        [] => return console.usage("flagstat", 0),
        _ => return console.usage("flagstat", 1),
    };
    let shown = text(name);
    let mut input = match open(name, &global)? {
        Ok(input) => input,
        Err(Unread::File(error)) => {
            let message = format!("Cannot open input file \"{shown}\"");
            console.os_error("flagstat", &message, &error);
            return Ok(1);
        }
        Err(Unread::Header(..)) => {
            console.message(&format!("Failed to read header for \"{shown}\""));
            return Ok(1);
        }
    };
    let mut stats = FlagStat::default();
    input.reader.set_detail(Detail::Places);
    let mut record = Record::default();
    loop {
        match input.reader.read(&input.header, &mut record) {
            Ok(true) => stats.add(&record),
            Ok(false) => break,
            Err(_) => {
                console.error("flagstat", &format!("error reading from \"{shown}\""));
                return Ok(1);
            }
        }
    }
    let report = match layout {
        b"json" | b"JSON" => stats.json(),
        b"tsv" | b"TSV" => stats.table(true),
        _ => stats.table(false),
    };
    console.print(report.as_bytes());
    Ok(0)
}

/// Whether a CRAM file ends as it should, as `HtsReader` tells it for BGZF:
/// 0 or 1, 2 if this cannot be read, 3 for versions without a marker.
fn cram_marker(name: &[u8], format: Format) -> io::Result<i32> {
    const V2: &[u8] =
        b"\x0b\0\0\0\xff\xff\xff\xff\x0f\xe0\x45\x4f\x46\0\0\0\0\x01\0\0\x01\0\x06\x06\x01\0\
        \x01\0\x01\0";
    const V3: &[u8] =
        b"\x0f\0\0\0\xff\xff\xff\xff\x0f\xe0\x45\x4f\x46\0\0\0\0\x01\0\x05\xbd\xd9\x4f\0\
        \x01\0\x06\x06\x01\0\x01\0\x01\0\xee\x63\x01\x4b";
    let marker = match (format.major, format.minor) {
        (..2, _) | (2, 0) => return Ok(3),
        (2, _) => V2,
        _ => V3,
    };
    let mut file = open_source(name)?;
    file.seek_to(io::SeekFrom::End(-(marker.len() as i64)))?;
    let mut end = Vec::new();
    file.read_to_end(&mut end)?;
    // Writers do not agree on the high bits of the fifth byte of a number.
    if let Some(byte) = end.get_mut(8) {
        *byte &= 0x0f;
    }
    Ok(i32::from(end == marker))
}

pub(super) fn quickcheck(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    const FAIL_OPEN: i32 = 2;
    const NOT_SEQUENCE: i32 = 4;
    const BAD_HEADER: i32 = 8;
    const NO_EOF_BLOCK: i32 = 16;
    let parsed = getopt::parse(args, "vqu", &[]);
    let (mut verbose, mut quiet, mut unmapped) = (0, false, false);
    for (key, _) in &parsed.options {
        match *key {
            "v" => verbose += 1,
            "q" => quiet = true,
            "u" => unmapped = true,
            _ => return console.usage("quickcheck", 1),
        }
    }
    if parsed.operands.is_empty() {
        return console.usage("quickcheck", 0).map(|_| 1);
    }
    if verbose >= 2 {
        console.message(&format!("verbosity set to {verbose}"));
    }
    log::set_level(if verbose >= 4 { log::WARNING } else { 0 });
    let mut status = 0;
    for name in &parsed.operands {
        let shown = text(name);
        let mut state = 0;
        let mut fail = |console: &mut Console, bit: i32, message: &str| {
            state |= bit;
            if !quiet || verbose >= 2 {
                console.message(&format!("{shown} {message}"));
            }
        };
        let tell = |console: &mut Console, message: &str| {
            if verbose >= 3 {
                console.message(message);
            }
        };
        tell(console, &format!("checking {shown}"));
        let opened = open_reader(name, 0).and_then(|(reader, format)| {
            // The header of a CRAM file is read when it is opened.
            if format.kind == Kind::Cram {
                let (reader, _) = open_reader(name, 0)?;
                AlnReader::new(reader, format, Setup::default())?;
            }
            Ok((reader, format))
        });
        match opened {
            Err(_) => fail(console, FAIL_OPEN, "could not be opened for reading."),
            Ok((mut reader, format)) => {
                tell(console, &format!("opened {shown}"));
                // First, because reading the header takes the reader.
                let marker = match &mut reader {
                    HtsReader::Bgzf(reader) => match reader.ends_with_marker() {
                        Ok(Some(marked)) => i32::from(marked),
                        Ok(None) => 2,
                        Err(_) => -1,
                    },
                    _ if format.kind == Kind::Cram => cram_marker(name, format).unwrap_or(-1),
                    _ => 3,
                };
                if format.category == Category::Alignments {
                    tell(console, &format!("{shown} is sequence data"));
                    match AlnReader::new(reader, format, Setup::default()) {
                        Err(_) => {
                            let message = "caused an error whilst reading its header.";
                            fail(console, BAD_HEADER, message);
                        }
                        Ok((_, header)) if header.names.is_empty() && !unmapped => {
                            fail(console, BAD_HEADER, "had no targets in header.");
                        }
                        Ok((_, header)) => {
                            let n = header.names.len();
                            tell(console, &format!("{shown} has {n} targets in header."));
                        }
                    }
                } else {
                    fail(
                        console,
                        NOT_SEQUENCE,
                        "was not identified as sequence data.",
                    );
                }
                match marker {
                    -1 => {
                        let message = "caused an error whilst checking for EOF block.";
                        fail(console, NO_EOF_BLOCK, message);
                    }
                    0 => {
                        let message = "was missing EOF block when one should be present.";
                        fail(console, NO_EOF_BLOCK, message);
                    }
                    1 => tell(console, &format!("{shown} has good EOF block.")),
                    2 => {
                        let why = "it is not seekable";
                        let message = format!("cannot be checked for EOF block as {why}.");
                        tell(console, &format!("{shown} {message}"));
                    }
                    _ => {
                        let why = "its filetype does not contain one";
                        let message = format!("cannot be checked for EOF block because {why}.");
                        tell(console, &format!("{shown} {message}"));
                    }
                }
            }
        }
        if state > 0 && verbose >= 1 {
            console.print(&[&name[..], b"\n"].concat());
        }
        status |= state;
    }
    Ok(status)
}
