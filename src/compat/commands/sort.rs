//! `samtools sort`.

use super::*;
use crate::hts::tbx::parse_integer;
use getopt::{
    INPUT_FMT_OPTION, NO_PG, OUTPUT_FMT, OUTPUT_FMT_OPTION, REFERENCE, THREADS, VERBOSITY,
    WRITE_INDEX,
};
use header::Lines;
use order::{By, Item, Merger, Order};

/// Temporary files that are open at the same time.
const MAX_FILES: usize = 64;

/// More memory than a process can have.
const ADDRESSES: u64 = 1 << 47;

/// Memory samtools counts for a record: its structure, and the data with a
/// name padded to a multiple of 4.
fn memory_of(record: &Record) -> u64 {
    let padding = (4 - usize::from(record.l_qname) % 4) % 4;
    (80 + record.data.len() + padding) as u64
}

/// Parts of the input, sorted, in the order of the input.
struct Parts<'a> {
    prefix: Vec<u8>,
    order: &'a Order,
    header: &'a Header,
    global: &'a Global,
    format: Format,
    files: Vec<PathBuf>,
    /// The first files that are made of others.
    merged: usize,
    created: usize,
    items: Vec<Item>,
}

impl Drop for Parts<'_> {
    fn drop(&mut self) {
        for file in &self.files {
            let _ = std::fs::remove_file(file);
        }
    }
}

impl Parts<'_> {
    fn create(&mut self) -> (PathBuf, io::Result<File>) {
        let mut attempt = 0;
        loop {
            let suffix = match attempt {
                0 => format!(".{:04}.bam", self.created),
                n => format!(".{:04}-{n:03}.bam", self.created),
            };
            let name = path(&[&self.prefix[..], suffix.as_bytes()].concat());
            match File::create_new(&name) {
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists && attempt < 1000 => {
                    attempt += 1;
                }
                created => return (name, created),
            }
        }
    }

    /// Writes the records of the last files and of the memory in order. The
    /// output is made once every source has given its first record.
    fn merge<'b>(
        &mut self,
        console: &mut Console,
        first: usize,
        name: &str,
        create: impl FnOnce(&mut Console) -> io::Result<Output<'b>>,
    ) -> Result<(), Stop> {
        let sorted = self.order.sort(&self.items, self.global.threads);
        let mut sorted = sorted.into_iter();
        let mut readers = Vec::new();
        let failed = |console: &mut Console, message: &str, error: &io::Error| {
            console.os_error("sort", &format!("{message} \"{name}\""), error);
            Stop::Status(1)
        };
        for file in &self.files[first..] {
            let opened = HtsReader::open(file, 0)
                .and_then(|(reader, format)| AlnReader::new(reader, format, Setup::default()));
            let (reader, _) = opened.map_err(|error| {
                let message = format!("fail to open \"{}\"", file.display());
                console.os_error("sort", &message, &error);
                Stop::Status(1)
            })?;
            readers.push(reader);
        }
        let (items, header, order) = (&mut self.items, self.header, self.order);
        let sources = readers.len() + 1;
        let mut next = |source: usize, item: &mut Item| {
            let Some(reader) = readers.get_mut(source) else {
                let Some(at) = sorted.next() else {
                    return Ok(false);
                };
                std::mem::swap(item, &mut items[at as usize]);
                return Ok(true);
            };
            let found = reader.read(header, &mut item.record)?;
            if found {
                order.prepare(item).map_err(io::Error::other)?;
            }
            Ok(found)
        };
        let merger = Merger::new(order, sources, &mut next)
            .map_err(|error| failed(console, "failed to read the parts of", &error))?;
        let mut output =
            create(console).map_err(|error| failed(console, "failed to create", &error))?;
        merger
            .run(next, |_, record| {
                output.writer.write(header, record).map(|_| ())
            })
            .map_err(|error| failed(console, "failed writing to", &error))?;
        output
            .finish()
            .map_err(|error| failed(console, "error closing output file", &error))
    }

    /// Moves the records to a new file.
    fn spill(&mut self, console: &mut Console) -> Result<(), Stop> {
        let first = if self.files.len() - self.merged >= MAX_FILES / 2 {
            self.merged
        } else if self.files.len() >= MAX_FILES {
            0
        } else {
            self.files.len()
        };
        let (name, file) = self.create();
        let created = file.is_ok();
        let (header, global, format) = (self.header, self.global, self.format);
        let written = self.merge(console, first, &name.to_string_lossy(), |_| {
            let writer = HtsWriter::bgzf(Box::new(file?), 1, global.threads)?;
            let mut writer = AlnWriter::new(writer, format, Setup::default())?;
            writer.write_header(header)?;
            Ok(Output {
                writer,
                path: PathBuf::new(),
                format,
                global,
                index: None,
            })
        });
        if written.is_err() {
            if created {
                let _ = std::fs::remove_file(&name);
            }
            return written;
        }
        self.items.clear();
        self.created += 1;
        if first < self.files.len() {
            for file in self.files.drain(first..) {
                let _ = std::fs::remove_file(file);
            }
            self.merged = first + 1;
        }
        self.files.push(name);
        Ok(())
    }
}

/// `set_sort_order`.
fn set_order(header: &mut Lines, order: &Order) {
    let names = match order.natural {
        true => "queryname:natural",
        false => "queryname:lexicographical",
    };
    let (sorted, grouped, detail) = match order.by {
        By::Coordinate => ("coordinate", None, None),
        By::Name => ("queryname", None, Some(names.as_bytes().to_vec())),
        By::Tag(tag, by_name) => {
            let end = tag.iter().position(|&c| c == 0).unwrap_or(2);
            let then = if by_name { names } else { "coordinate" };
            let then = if end < 2 { "" } else { then };
            let colon: &[u8] = if end < 2 { b"" } else { b":" };
            let detail = [b"unsorted:", &tag[..end], colon, then.as_bytes()].concat();
            ("unsorted", None, Some(detail))
        }
        By::Template => (
            "unsorted",
            Some(&b"query"[..]),
            Some(b"unsorted:template-coordinate".to_vec()),
        ),
    };
    let line = header.first_line();
    line.set(b"SO", Some(sorted.as_bytes()));
    line.set(b"GO", grouped);
    line.set(b"SS", detail.as_deref());
}

fn complain_about_memory(console: &mut Console, memory: u64) {
    let (mut memory, mut suffix) = (memory, "");
    for larger in ["K", "M"] {
        if memory > 9 << 10 {
            (memory, suffix) = (memory >> 10, larger);
        }
    }
    console.message(&format!(
        "[bam_sort] -m setting ({memory}{suffix} bytes) is less than the minimum required (1M).\n\n\
         Trying to run with -m too small can lead to the creation of a very large number\n\
         of temporary files.  This may make sort fail due to it exceeding limits on the\n\
         number of files it can have open at the same time.\n\n\
         Please check your -m parameter.  It should be an integer followed by one of the\n\
         letters K (for kilobytes), M (megabytes) or G (gigabytes).  You should ensure it\n\
         is at least the minimum above, and much higher if you are sorting a large file."
    ));
}

pub(super) fn sort(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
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
    let parsed = getopt::parse(args, "l:m:nNo:O:T:@:t:MI:K:uRw:H", &longs);
    let mut global = Global::default();
    let (mut memory, mut level, mut tag) = (768 << 20, None, None);
    let (mut by, mut natural, mut no_program) = (By::Coordinate, true, false);
    let (mut output_name, mut prefix) = (&b"-"[..], Vec::new());
    for (key, value) in &parsed.options {
        match *key {
            "o" => output_name = value,
            "n" => by = By::Name,
            "N" => (by, natural) = (By::Name, false),
            "template-coordinate" => by = By::Template,
            "t" => tag = Some(value),
            "m" => {
                let (number, read) = parse_integer(value, 0);
                let shift = match value.get(read) {
                    Some(b'k' | b'K') => 10,
                    Some(b'm' | b'M') => 20,
                    Some(b'g' | b'G') => 30,
                    _ => 0,
                };
                memory = (number as u64) << shift;
            }
            "T" => prefix.extend_from_slice(value),
            "l" => match integer(value) {
                Some(n) => level = u32::try_from(n).ok(),
                None => {
                    console.message("Invalid compression level");
                    return console.usage("sort", 1);
                }
            },
            "u" => level = Some(0),
            "no-PG" => no_program = true,
            getopt::BAD => return console.usage("sort", 1),
            key => global.apply(console, "sort", key, value)?,
        }
    }
    if let Some(tag) = tag {
        let letter = |i: usize| tag.get(i).copied().unwrap_or_default();
        by = By::Tag([letter(0), letter(1)], by == By::Name);
    }
    let name = match &parsed.operands[..] {
        [] if console.has_input() => &b"-"[..],
        [] => return console.usage("sort", 0),
        [name] => name,
        names => {
            if names.len() == 2 {
                console.message(
                    "[bam_sort] Use -T PREFIX / -o FILE to specify temporary and final output \
                     files",
                );
            }
            return console.usage("sort", 1);
        }
    };
    if global.write_index && by != By::Coordinate {
        console.message(
            "[W::bam_sort] Ignoring --write-index as it only works for position sorted files.",
        );
        global.write_index = false;
    }
    if memory < 1 << 20 {
        complain_about_memory(console, memory);
        return Ok(1);
    }
    let format = output_format(&global, mode_of(Some(output_name))?.unwrap_or("b"));
    if prefix.is_empty() {
        if output_name == b"-" {
            prefix = b".".to_vec();
        } else {
            prefix = [output_name, b".tmp"].concat();
        }
    }
    if path(&prefix).is_dir() {
        if !prefix.ends_with(b"/") {
            prefix.push(b'/');
        }
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH);
        let now = now.map_or(0, |now| now.subsec_nanos()) % 10_000;
        prefix.extend(format!("samtools.{}.{now}.tmp", std::process::id()).bytes());
    }

    let shown = text(name);
    let Input {
        mut reader, header, ..
    } = match open(name, &global)? {
        Ok(input) => input,
        Err(Unread::File(error)) => {
            console.os_error("sort", &format!("can't open \"{shown}\""), &error);
            return Ok(1);
        }
        Err(Unread::Header(_)) => {
            console.error("sort", &format!("failed to read header from \"{shown}\""));
            return Ok(1);
        }
    };
    let is_long = header.lengths.iter().any(|&n| n > i64::from(i32::MAX));
    if is_long && format.kind != Kind::Sam {
        let message = "output format is not compatible with very large references";
        console.error("sort", message);
        return Ok(1);
    }
    let Ok(mut lines) = Lines::parse(&header) else {
        return Ok(1);
    };
    let order = Order::new(by, natural, &lines);
    let memory = memory.wrapping_mul(global.threads.max(1) as u64);
    if memory >= ADDRESSES {
        console.error("sort", "couldn't allocate memory for bam_mem");
        return Ok(1);
    }

    let mut parts = Parts {
        prefix,
        order: &order,
        header: &header,
        global: &global,
        // BAM has no room for the positions of long references.
        format: Format::new(
            Category::Alignments,
            if is_long { Kind::Sam } else { Kind::Bam },
            Compression::Bgzf,
        ),
        files: Vec::new(),
        merged: 0,
        created: 0,
        items: Vec::new(),
    };
    let mut used = 0;
    loop {
        let mut item = Item::default();
        match reader.read(&header, &mut item.record) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                console.error("sort", "truncated file. Aborting");
                return Ok(1);
            }
        }
        if let Err(message) = order.prepare(&mut item) {
            console.message(message);
            return Ok(1);
        }
        let size = memory_of(&item.record);
        parts.items.push(item);
        if used + size >= memory || parts.items.len() == u32::MAX as usize {
            parts.spill(console)?;
            used = 0;
        } else {
            used = (used + size).next_multiple_of(8);
        }
    }
    drop(reader);
    set_order(&mut lines, &order);
    if !no_program {
        lines.add_program(&command_line("sort", &parsed));
    }
    // samtools sorts one block of records per thread, if they are enough.
    let blocks = match parts.items.len() {
        0 => 0,
        n if n < global.threads * 64 => 1,
        _ => global.threads.max(1),
    };
    if (!parts.files.is_empty() || blocks > 1) && log::level() >= 2 {
        console.message(&format!(
            "[bam_sort_core] merging from {} files and {blocks} in-memory blocks...",
            parts.files.len()
        ));
    }
    let mut finished = header.clone();
    finished.text = lines.text();
    let target = console.target(Some(output_name));
    let shown = text(output_name);
    parts.merge(console, 0, &shown, |console| {
        let mut output = Output::create(target, format, level, &global)?;
        output.writer.write_header(&finished)?;
        if global.write_index && !output.with_index(console, output_name) {
            return Err(io::Error::other("no index"));
        }
        Ok(output)
    })?;
    Ok(0)
}
