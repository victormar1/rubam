//! The records of a SAM file, which other threads can parse ahead.

use super::{
    ahead::{Ahead, Pieces},
    bam::{Header, Record},
    batch::Batch,
    bgzf,
    file::HtsReader,
    log::warning,
    sam,
};
use std::{
    io::{self, BufRead},
    sync::{
        mpsc::{channel, Receiver},
        Arc,
    },
};

/// Text that a thread parses at once.
const BATCH: usize = 256 * 1024;

/// Text to read in order before threads start: short reads and jumps would only
/// be slowed down.
const WARM_UP: usize = 256 * 1024;

/// Size of the first line of a buffer, end of line included.
fn line_size(bytes: &[u8]) -> Option<usize> {
    let mut rest = bytes;
    let size = rest.skip_until(b'\n').ok()?;
    (size > 0 && bytes[size - 1] == b'\n').then_some(size)
}

fn trim(line: &[u8]) -> &[u8] {
    let line = line.strip_suffix(b"\n").unwrap_or(line);
    line.strip_suffix(b"\r").unwrap_or(line)
}

/// Whole lines of a file.
#[derive(Default)]
struct Text {
    bytes: Vec<u8>,
    /// Places in the text and their offsets in the file, in order: the offsets
    /// follow each other up to the next place.
    places: Vec<(usize, u64)>,
}

impl Text {
    fn offset(&self, at: usize) -> u64 {
        let next = self.places.partition_point(|place| place.0 <= at);
        let (start, offset) = self.places[..next].last().copied().unwrap_or_default();
        offset + (at - start) as u64
    }

    /// Leaves out what follows the last whole line, and returns it.
    fn split(&mut self, at: usize) -> Self {
        let mut places = vec![(0, self.offset(at))];
        let after = self.places.iter().filter(|place| place.0 > at);
        places.extend(after.map(|place| (place.0 - at, place.1)));
        Self {
            bytes: self.bytes.split_off(at),
            places,
        }
    }

    /// Reads enough lines for a batch. False at the end of the file, which can be
    /// in the middle of a line.
    fn fill(&mut self, reader: &mut HtsReader) -> io::Result<bool> {
        loop {
            let bytes = reader.fill_buf()?;
            let size = bytes.len();
            let whole = bytes.contains(&b'\n');
            self.bytes.extend_from_slice(bytes);
            reader.consume(size);
            self.places.push((self.bytes.len(), reader.tell()));
            if size == 0 || whole && self.bytes.len() >= BATCH {
                return Ok(size > 0);
            }
        }
    }
}

/// The records of some lines.
#[derive(Default)]
struct Parsed {
    /// Each with the end of its line.
    records: Batch<usize>,
    text: Text,
    /// End of the last line that was given.
    at: usize,
    /// What stopped the reading after these lines.
    failure: Option<io::Error>,
}

impl Parsed {
    fn new(text: Text, header: &Header, failure: Option<io::Error>) -> Self {
        let mut records = Batch::with_capacity(BATCH / 512, text.bytes.len());
        let mut record = Record::default();
        let mut end = 0;
        while end < text.bytes.len() {
            let rest = &text.bytes[end..];
            let size = line_size(rest).unwrap_or(rest.len());
            let done = sam::parse_line(trim(&rest[..size]), header, &mut record);
            end += size;
            records.push(end, &record, done);
        }
        Self {
            records,
            text,
            at: 0,
            failure,
        }
    }
}

/// The lines of a file, which other threads parse.
struct Lines {
    reader: HtsReader,
    text: Text,
    pool: Arc<rayon::ThreadPool>,
    header: Arc<Header>,
    ended: bool,
}

impl Pieces for Lines {
    type Output = Parsed;

    fn next(&mut self) -> Option<Receiver<Parsed>> {
        if self.ended {
            return None;
        }
        let filled = self.text.fill(&mut self.reader);
        self.ended = !matches!(filled, Ok(true));
        let mut rest = Text::default();
        if !matches!(filled, Ok(false)) {
            let end = self.text.bytes.iter().rposition(|&c| c == b'\n');
            rest = self.text.split(end.map_or(0, |end| end + 1));
        }
        let lines = std::mem::replace(&mut self.text, rest);
        let (sender, batch) = channel();
        let header = self.header.clone();
        self.pool.spawn(move || {
            // Nobody waits for the lines after a jump.
            let _ = sender.send(Parsed::new(lines, &header, filled.err()));
        });
        Some(batch)
    }

    fn seekable(&mut self) -> bool {
        self.reader.seekable()
    }
}

/// The records of the lines, up to the last one that was given.
struct Records {
    ahead: Ahead<Lines>,
    current: Parsed,
}

impl Records {
    fn start(reader: HtsReader, pool: Arc<rayon::ThreadPool>, header: Arc<Header>) -> Self {
        let text = || Text {
            bytes: Vec::new(),
            places: vec![(0, reader.tell())],
        };
        let current = Parsed {
            text: text(),
            ..Parsed::default()
        };
        let (limit, by_caller) = (2 * pool.current_num_threads(), reader.by_caller());
        let lines = Lines {
            text: text(),
            reader,
            pool,
            header,
            ended: false,
        };
        Self {
            ahead: Ahead::start(lines, limit, by_caller),
            current,
        }
    }

    fn read(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            if let Some((end, done)) = self.current.records.next(record) {
                self.current.at = end;
                return done.map(|()| true);
            }
            if let Some(failure) = self.current.failure.take() {
                return Err(failure);
            }
            match self.ahead.next()? {
                Some(batch) => self.current = batch,
                None => return Ok(false),
            }
        }
    }

    fn tell(&self) -> u64 {
        self.current.text.offset(self.current.at)
    }
}

enum Feed {
    Direct(HtsReader),
    Ahead(Box<Records>),
    Lost,
}

pub struct SamReader {
    feed: Feed,
    threads: usize,
    /// Text read since the last jump.
    in_order: usize,
    /// Size of the first line of the buffer, 0 before it is known.
    size: usize,
    /// The last line, when it was not whole in the buffer.
    line: Vec<u8>,
    /// Reference of the last record.
    tid: i32,
    /// Lines read since the file was opened, wherever they are.
    lines: u64,
    /// With threads, what stopped the reading until a jump.
    failure: Option<(io::ErrorKind, String)>,
}

fn lost() -> io::Error {
    io::Error::other("SAM input was lost after a failure")
}

impl SamReader {
    /// For a file at its first record.
    pub fn new(reader: HtsReader, threads: usize) -> Self {
        Self {
            feed: Feed::Direct(reader),
            threads,
            in_order: 0,
            size: 0,
            line: Vec::new(),
            tid: -1,
            lines: 0,
            failure: None,
        }
    }

    /// Counts the lines of the header.
    pub fn start_after(&mut self, lines: u64) {
        self.lines = lines;
    }

    pub fn threads(&self) -> usize {
        self.threads
    }

    /// Whether the next record can be read without waiting for the file.
    pub fn ready(&mut self) -> bool {
        match &self.feed {
            Feed::Direct(reader) => {
                self.size = line_size(reader.buffered()).unwrap_or(0);
                self.size > 0
            }
            Feed::Ahead(ahead) => ahead.current.records.len() > 0,
            Feed::Lost => false,
        }
    }

    pub fn read(&mut self, header: &Header, record: &mut Record) -> io::Result<bool> {
        if let Some((kind, reason)) = &self.failure {
            return Err(io::Error::new(*kind, reason.clone()));
        }
        self.read_line(header, record).inspect_err(|error| {
            if self.threads > 1 {
                self.failure = Some((error.kind(), error.to_string()));
            }
        })
    }

    fn read_line(&mut self, header: &Header, record: &mut Record) -> io::Result<bool> {
        if self.threads > 1 && self.in_order >= WARM_UP {
            self.start(header)?;
        }
        let known = std::mem::take(&mut self.size);
        let reader = match &mut self.feed {
            Feed::Direct(reader) => reader,
            Feed::Ahead(ahead) => return ahead.read(record),
            Feed::Lost => return Err(lost()),
        };
        record.tid = self.tid;
        let size = match known {
            0 => line_size(reader.fill_buf()?),
            size => Some(size),
        };
        if let Some(size) = size {
            self.in_order += size;
            let done = sam::parse_line(trim(&reader.buffered()[..size]), header, record);
            reader.consume(size);
            self.tid = record.tid;
            return self.checked(done);
        }
        if !reader.line(&mut self.line)? {
            return Ok(false);
        }
        self.in_order += self.line.len();
        let done = sam::parse_line(&self.line, header, record);
        self.checked(done)
    }

    /// Reports a wrong line, unless threads read the file.
    fn checked(&mut self, done: io::Result<()>) -> io::Result<bool> {
        self.lines += 1;
        if done.is_err() && self.threads < 2 {
            warning!("sam_read1_sam", "Parse error at line {}", self.lines);
        }
        done.map(|()| true)
    }

    fn start(&mut self, header: &Header) -> io::Result<()> {
        self.in_order = 0;
        self.feed = match std::mem::replace(&mut self.feed, Feed::Lost) {
            Feed::Direct(reader) => {
                let pool = match reader.pool() {
                    Some(pool) => Some(pool.clone()),
                    None => bgzf::pool(self.threads),
                };
                match pool {
                    Some(pool) => {
                        let header = Arc::new(header.clone());
                        Feed::Ahead(Box::new(Records::start(reader, pool, header)))
                    }
                    None => Feed::Direct(reader),
                }
            }
            other => other,
        };
        Ok(())
    }

    pub fn tell(&self) -> u64 {
        match &self.feed {
            Feed::Direct(reader) => reader.tell(),
            Feed::Ahead(ahead) => ahead.tell(),
            Feed::Lost => 0,
        }
    }

    /// The file, after the last record that was read.
    pub fn stream(&mut self) -> io::Result<&mut HtsReader> {
        (self.in_order, self.size, self.failure) = (0, 0, None);
        if let Feed::Ahead(_) = self.feed {
            if let Feed::Ahead(records) = std::mem::replace(&mut self.feed, Feed::Lost) {
                let offset = records.tell();
                let mut reader = records.ahead.finish()?.reader;
                let moved = reader.seek(offset);
                self.feed = Feed::Direct(reader);
                moved?;
            }
        }
        match &mut self.feed {
            Feed::Direct(reader) => Ok(reader),
            _ => Err(lost()),
        }
    }

    /// Lets go of the file, once nothing reads it.
    pub fn stop(&mut self) -> io::Result<()> {
        match std::mem::replace(&mut self.feed, Feed::Lost) {
            Feed::Direct(mut reader) => reader.stop(),
            Feed::Ahead(records) if records.ahead.seekable => match records.ahead.finish() {
                Ok(mut lines) => lines.reader.stop(),
                Err(_) => Ok(()),
            },
            _ => Ok(()),
        }
    }

    /// The file with a line to read into.
    pub fn lines(&mut self) -> io::Result<(&mut HtsReader, &mut Vec<u8>)> {
        self.stream()?;
        match &mut self.feed {
            Feed::Direct(reader) => Ok((reader, &mut self.line)),
            _ => Err(lost()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::{file::HtsWriter, input::Input};
    use std::io::{Cursor, Read, Write};

    const RECORDS: usize = 20_000;

    /// Lines of many sizes, one of which may be wrong, and no end of line at the
    /// end.
    fn text(bad: Option<usize>) -> Vec<u8> {
        let line = |i: usize| match bad == Some(i) {
            true => "bad line".to_owned(),
            false => format!("r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t*", "ACGT".repeat(i % 97)),
        };
        let lines: Vec<_> = (0..RECORDS).map(line).collect();
        lines.join("\n").into_bytes()
    }

    fn reader(bytes: Vec<u8>, threads: usize) -> io::Result<SamReader> {
        let input = Input::new(Box::new(Cursor::new(bytes)));
        Ok(SamReader::new(
            HtsReader::new(input, None, threads)?.0,
            threads,
        ))
    }

    /// The offset and the data of all records, some read twice after a jump back.
    fn names(bytes: Vec<u8>, threads: usize) -> io::Result<Vec<(u64, String)>> {
        let mut reader = reader(bytes, threads)?;
        let (header, mut record) = (Header::default(), Record::default());
        let mut found = Vec::new();
        let mut back = Some((15_000, 9_000));
        loop {
            let offset = reader.tell();
            if !reader.read(&header, &mut record)? {
                break;
            }
            found.push((offset, String::from_utf8_lossy(&record.data).into_owned()));
            if let Some((_, to)) = back.filter(|plan| plan.0 == found.len()) {
                back = None;
                reader.stream()?.seek(found[to].0)?;
            }
        }
        reader.stop()?;
        Ok(found)
    }

    #[test]
    fn threads_change_neither_records_nor_offsets() -> io::Result<()> {
        let text = text(None);
        let mut packed = Vec::new();
        let file = tempfile::NamedTempFile::new()?;
        let mut writer = HtsWriter::bgzf(Box::new(file.reopen()?), 1, 1)?;
        writer.write_all(&text)?;
        writer.finish()?;
        file.reopen()?.read_to_end(&mut packed)?;
        for bytes in [text, packed] {
            let alone = names(bytes.clone(), 1)?;
            assert_eq!(alone.len(), RECORDS + 6_000);
            assert!(names(bytes, 3)? == alone);
        }
        Ok(())
    }

    #[test]
    fn a_wrong_line_stops_threads_until_a_jump() -> io::Result<()> {
        for (threads, stops) in [(1, false), (3, true)] {
            let mut reader = reader(text(Some(7_000)), threads)?;
            let (header, mut record) = (Header::default(), Record::default());
            for _ in 0..7_000 {
                assert!(reader.read(&header, &mut record)?);
            }
            let start = reader.tell();
            assert!(reader.read(&header, &mut record).is_err());
            assert_eq!(reader.read(&header, &mut record).is_err(), stops);
            reader.stream()?.seek(start + "bad line\n".len() as u64)?;
            assert!(reader.read(&header, &mut record)?);
            assert!(record.data.starts_with(b"r7001\0"));
        }
        Ok(())
    }
}
