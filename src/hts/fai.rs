//! Index of the sequences of a FASTA or FASTQ file (`.fai`, `.gzi`).

use super::{file::HtsReader, format::Compression, log, tbx::parse_integer};
use std::{
    collections::HashMap,
    io::{self, BufRead, Read, Write},
    path::Path,
};

fn invalid(reason: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason.into())
}

/// Where a sequence is in the uncompressed file.
#[derive(Clone, Debug, Default)]
pub struct Entry {
    pub name: Vec<u8>,
    pub length: u64,
    pub offset: u64,
    /// Bases of a line, and bytes with its end.
    pub bases: u64,
    pub width: u64,
    /// Start of the qualities, in a FASTQ file.
    pub qualities: u64,
}

#[derive(Default)]
pub struct Fai {
    pub entries: Vec<Entry>,
    pub fastq: bool,
    ids: HashMap<Vec<u8>, usize>,
}

/// Addresses of the BGZF blocks after the first one, compressed then not.
#[derive(Clone, Default)]
pub struct Gzi(pub Vec<(u64, u64)>);

impl Gzi {
    pub fn read(data: &[u8]) -> io::Result<Self> {
        let mut words = data.chunks_exact(8).map(|word| {
            let mut bytes = [0; 8];
            bytes.copy_from_slice(word);
            u64::from_le_bytes(bytes)
        });
        let n = words.next().ok_or_else(|| invalid("empty .gzi index"))?;
        let blocks: Vec<_> = std::iter::from_fn(|| Some((words.next()?, words.next()?)))
            .take(usize::try_from(n).unwrap_or(usize::MAX))
            .collect();
        if blocks.len() as u64 != n {
            return Err(invalid("truncated .gzi index"));
        }
        Ok(Self(blocks))
    }

    pub fn write(&self, out: &mut impl Write) -> io::Result<()> {
        out.write_all(&(self.0.len() as u64).to_le_bytes())?;
        for (compressed, plain) in &self.0 {
            out.write_all(&compressed.to_le_bytes())?;
            out.write_all(&plain.to_le_bytes())?;
        }
        Ok(())
    }

    /// Virtual offset of a place in the uncompressed data.
    fn address(&self, offset: u64) -> io::Result<u64> {
        let next = self.0.partition_point(|&(_, plain)| plain <= offset);
        let block = next.checked_sub(1).map_or((0, 0), |i| self.0[i]);
        let within = offset - block.1;
        if within > 0xffff {
            return Err(invalid("offset outside the .gzi index"));
        }
        Ok((block.0 << 16) | within)
    }

    /// Moves a reader to an offset in the uncompressed data.
    pub fn seek(&self, reader: &mut HtsReader, offset: u64) -> io::Result<()> {
        reader.seek(self.address(offset)?)
    }
}

/// Lines of a file with their offset, and the blocks they were in.
struct Lines<'a> {
    reader: &'a mut HtsReader,
    offset: u64,
    blocks: Gzi,
    line: Vec<u8>,
    /// Whether the line has an end.
    whole: bool,
}

impl Lines<'_> {
    /// Reads the next line, without its LF. False at the end of the file.
    fn next(&mut self) -> io::Result<bool> {
        self.line.clear();
        self.whole = false;
        while !self.whole {
            let bytes = self.reader.fill_buf()?;
            if bytes.is_empty() {
                return Ok(!self.line.is_empty());
            }
            let end = bytes.iter().position(|&c| c == b'\n');
            let size = end.map_or(bytes.len(), |end| end + 1);
            self.line
                .extend_from_slice(&bytes[..end.unwrap_or(bytes.len())]);
            let address = self.reader.tell();
            if matches!(self.reader, HtsReader::Bgzf(_)) && address & 0xffff == 0 && address > 0 {
                self.blocks.0.push((address >> 16, self.offset));
            }
            self.reader.consume(size);
            self.offset += size as u64;
            self.whole = end.is_some();
        }
        Ok(true)
    }
}

enum State {
    Outside,
    Sequence,
    /// After a line of bases that is shorter than the others.
    SequenceEnd,
    Qualities,
}

impl Fai {
    /// The first sequence of a name wins.
    fn add(&mut self, entry: Entry) -> io::Result<()> {
        if entry.width < entry.bases {
            return Err(invalid(format!(
                "Malformed line: width ({}) less than base count ({})",
                entry.width, entry.bases
            )));
        }
        if self.ids.contains_key(&entry.name) {
            log::warning!(
                "fai_insert_index",
                "Ignoring duplicate sequence \"{}\" at byte offset {}",
                String::from_utf8_lossy(&entry.name),
                entry.offset
            );
            return Ok(());
        }
        self.ids.insert(entry.name.clone(), self.entries.len());
        self.entries.push(entry);
        Ok(())
    }

    /// Reads a whole file, with the checks and the tolerances of htslib.
    pub fn build(reader: &mut HtsReader) -> io::Result<(Self, Gzi)> {
        let mut fai = Self::default();
        let mut format = None;
        let mut lines = Lines {
            reader,
            offset: 0,
            blocks: Gzi::default(),
            line: Vec::new(),
            whole: false,
        };
        let mut state = State::Outside;
        let mut entry = Entry::default();
        let (mut done, mut quality_length) = (false, 0);
        let mut number = 0;
        while lines.next()? {
            number += 1;
            let line = &lines.line[..];
            let first = line.first().copied().unwrap_or(b'\n');
            let name = String::from_utf8_lossy(&entry.name);
            let size = line.len() as u64 + 1;
            let bases = line.iter().filter(|c| (b'!'..=b'~').contains(c)).count() as u64;
            let mut starts = false;
            match state {
                State::Outside => match first {
                    b'>' if format == Some(true) => {
                        let reason = format!("Found '>' in a FASTQ file, error at line {number}");
                        return Err(invalid(reason));
                    }
                    b'@' if format == Some(false) => {
                        let reason = format!("Found '@' in a FASTA file, error at line {number}");
                        return Err(invalid(reason));
                    }
                    b'>' | b'@' => {
                        format = Some(first == b'@');
                        starts = true;
                    }
                    b'\n' => {}
                    b'\r' if line.len() == 1 && lines.whole => {}
                    b'\r' => {
                        return Err(invalid(format!(
                            "Format error, carriage return not followed by new line at line \
                             {number}"
                        )))
                    }
                    c => {
                        let what = if (b' '..=b'~').contains(&c) {
                            format!("\"{}\"", char::from(c))
                        } else {
                            "character".into()
                        };
                        let reason = format!("Format error, unexpected {what} at line {number}");
                        return Err(invalid(reason));
                    }
                },
                State::Sequence if first == b'\n' => {
                    if format == Some(true) {
                        return Err(invalid(format!(
                            "Inlined empty line is not allowed in sequence '{name}' at line \
                             {number}"
                        )));
                    }
                    state = State::Outside;
                }
                State::Sequence if first == b'>' && format == Some(false) => starts = true,
                State::Sequence | State::SequenceEnd if first == b'+' && format == Some(true) => {
                    state = State::Qualities;
                    entry.qualities = lines.offset;
                }
                State::SequenceEnd => {
                    return Err(invalid(format!(
                        "Format error, expecting '+', got '{}' at line {number}",
                        char::from(first)
                    )))
                }
                State::Sequence => {
                    done = format == Some(false);
                    entry.length += bases;
                    if entry.width == 0 {
                        (entry.width, entry.bases) = (size, bases);
                    } else if size < entry.width {
                        state = if done {
                            State::Outside
                        } else {
                            State::SequenceEnd
                        };
                    } else if size > entry.width {
                        return Err(invalid(format!(
                            "Different line length in sequence '{name}' at line {number}"
                        )));
                    }
                }
                State::Qualities if first == b'\n' => {
                    if !done {
                        return Err(invalid(format!(
                            "Inlined empty line is not allowed in quality of sequence '{name}' \
                             at line {number}"
                        )));
                    }
                    state = State::Outside;
                }
                State::Qualities if first == b'@' && done => starts = true,
                State::Qualities => {
                    quality_length += bases;
                    let problem = if size > entry.width {
                        "Quality line length too long in"
                    } else if quality_length == entry.length {
                        done = true;
                        ""
                    } else if quality_length > entry.length {
                        "Quality length longer than sequence in"
                    } else if size < entry.width {
                        "Quality line length too short in"
                    } else {
                        ""
                    };
                    if !problem.is_empty() {
                        return Err(invalid(format!("{problem} '{name}' at line {number}")));
                    }
                }
            }
            if starts {
                // A last line of one character starts nothing.
                if line.len() == 1 && !lines.whole {
                    break;
                }
                if done {
                    fai.add(std::mem::take(&mut entry))?;
                }
                let line = &lines.line[1..];
                let blank = |c: &u8| c.is_ascii_whitespace() || *c == 0x0b;
                let start = line.iter().position(|c| !blank(c)).unwrap_or(line.len());
                let end = line[start..].iter().position(blank);
                let end = end.map_or(line.len(), |end| start + end);
                entry = Entry {
                    name: line[start..end].to_vec(),
                    offset: lines.offset,
                    ..Entry::default()
                };
                if end == line.len() && !lines.whole {
                    return Err(invalid(format!(
                        "The last entry '{}' has no sequence at line {number}",
                        String::from_utf8_lossy(&entry.name)
                    )));
                }
                (done, quality_length) = (false, 0);
                state = State::Sequence;
            }
        }
        if !done {
            return Err(invalid(format!("File truncated at line {}", number + 1)));
        }
        fai.add(entry)?;
        fai.fastq = format == Some(true);
        Ok((fai, lines.blocks))
    }

    /// Reads a `.fai` file.
    pub fn read(text: &[u8], fastq: bool, name_of_index: &Path) -> io::Result<Self> {
        let mut fai = Self {
            fastq,
            ..Self::default()
        };
        for (i, line) in text.split_inclusive(|&c| c == b'\n').enumerate() {
            let end = line.iter().position(u8::is_ascii_whitespace);
            let (name, mut rest) = line.split_at(end.unwrap_or(line.len()));
            let mut fields = [0u64; 5];
            let wanted = if fastq { 5 } else { 4 };
            for (read, field) in fields[..wanted].iter_mut().enumerate() {
                let (value, size) = parse_integer(rest, 10);
                if size == 0 {
                    let kind = if fastq { "FASTQ" } else { "FASTA" };
                    let reason = if read == 4 {
                        "Possibly this is a FASTA index, try using faidx.  Problem in ".into()
                    } else {
                        format!("Could not understand {kind} index ")
                    };
                    let name = name_of_index.display();
                    log::error!("fai_read", "{reason}{name} line {}", i + 1);
                    return Err(invalid("invalid index"));
                }
                *field = value as u64;
                rest = &rest[size..];
            }
            let [length, offset, bases, width, qualities] = fields;
            fai.add(Entry {
                name: name.to_vec(),
                length,
                offset,
                bases,
                width,
                qualities,
            })?;
        }
        Ok(fai)
    }

    pub fn write(&self, out: &mut impl Write) -> io::Result<()> {
        for entry in &self.entries {
            out.write_all(&entry.name)?;
            write!(
                out,
                "\t{}\t{}\t{}\t{}",
                entry.length, entry.offset, entry.bases, entry.width
            )?;
            if self.fastq {
                write!(out, "\t{}", entry.qualities)?;
            }
            out.write_all(b"\n")?;
        }
        Ok(())
    }

    pub fn get(&self, name: &[u8]) -> Option<&Entry> {
        self.ids.get(name).map(|&id| &self.entries[id])
    }
}

/// Indexes a file next to it, or at the paths that are given.
pub fn index_file(path: &Path, fai: Option<&Path>, gzi: Option<&Path>) -> io::Result<()> {
    let beside = |suffix: &str| {
        let mut name = path.as_os_str().to_owned();
        name.push(suffix);
        std::path::PathBuf::from(name)
    };
    let (mut reader, format) = HtsReader::open(path, 1).inspect_err(|error| {
        let reason = log::strerror(error).unwrap_or_default();
        log::error!(
            "fai_build3_core",
            "Failed to open the file {} : {reason}",
            path.display()
        );
    })?;
    let built = Fai::build(&mut reader);
    let (index, blocks) = built.inspect_err(|error| log::error!("fai_build_core", "{error}"))?;
    if format.compression == Compression::Gzip {
        let reason = "Cannot index files compressed with gzip, please use bgzip";
        log::error!("fai_build3_core", "{reason}");
        return Err(invalid(reason));
    }
    if format.compression == Compression::Bgzf {
        let mut out = Vec::new();
        blocks.write(&mut out)?;
        std::fs::write(gzi.map_or_else(|| beside(".gzi"), Path::to_owned), out)?;
    }
    let mut out = Vec::new();
    index.write(&mut out)?;
    let fai = fai.map_or_else(|| beside(".fai"), Path::to_owned);
    std::fs::write(&fai, out).inspect_err(|error| {
        let kind = if index.fastq { "FASTQ" } else { "FASTA" };
        let reason = log::strerror(error).unwrap_or_default();
        log::error!(
            "fai_build3_core",
            "Failed to open {kind} index {} : {reason}",
            fai.display()
        );
    })
}

/// An open file with its index.
pub struct Sequences {
    pub index: Fai,
    reader: HtsReader,
    blocks: Option<Gzi>,
}

impl Sequences {
    pub fn new(index: Fai, reader: HtsReader, blocks: Option<Gzi>) -> Self {
        Self {
            index,
            reader,
            blocks,
        }
    }

    /// Opens a file, and with `create` builds the indexes that are missing.
    pub fn open(
        path: &Path,
        fai: Option<&Path>,
        gzi: Option<&Path>,
        create: bool,
        fastq: bool,
    ) -> io::Result<Self> {
        let or_beside = |given: Option<&Path>, suffix: &str| {
            given.map_or_else(
                || {
                    let mut name = path.as_os_str().to_owned();
                    name.push(suffix);
                    name.into()
                },
                Path::to_owned,
            )
        };
        let (fai, gzi) = (or_beside(fai, ".fai"), or_beside(gzi, ".gzi"));
        let kind = if fastq { "FASTQ" } else { "FASTA" };
        let (reader, format) = HtsReader::open(path, 1).inspect_err(|error| {
            let path = path.display();
            if fai.exists() {
                log::error!("fai_load3_core", "Failed to open {kind} file {path}");
            } else {
                let reason = log::strerror(error).unwrap_or_default();
                log::error!(
                    "fai_build3_core",
                    "Failed to open the file {path} : {reason}"
                );
            }
        })?;
        let blocked = format.compression == Compression::Bgzf;
        let missing = [Some(&fai), blocked.then_some(&gzi)]
            .into_iter()
            .flatten()
            .find(|path| !path.exists());
        if let Some(missing) = missing {
            if !create {
                let reason = format!("{}: No such file or directory", missing.display());
                log::error!("fai_load3_core", "Failed to open {kind} index {reason}");
                return Err(io::ErrorKind::NotFound.into());
            }
            index_file(path, Some(&fai), Some(&gzi))?;
        }
        let text = std::fs::read(&fai)?;
        let index = Fai::read(&text, fastq, &fai).inspect_err(|_| {
            log::error!(
                "fai_load3_core",
                "Failed to read {kind} index {}",
                fai.display()
            );
        })?;
        let blocks = if blocked {
            Some(Gzi::read(&std::fs::read(&gzi)?)?)
        } else {
            None
        };
        Ok(Self::new(index, reader, blocks))
    }

    /// Bases of a sequence, or its qualities, between two positions. They are
    /// brought back into the sequence. `None` if the name is not known.
    pub fn fetch(
        &mut self,
        name: &[u8],
        start: i64,
        end: i64,
        qualities: bool,
    ) -> io::Result<Option<Vec<u8>>> {
        let Some(entry) = self.index.get(name) else {
            return Ok(None);
        };
        let Some(range) = Range::new(entry, start, end, qualities)? else {
            return Ok(Some(Vec::new()));
        };
        match &self.blocks {
            Some(blocks) => blocks.seek(&mut self.reader, range.from)?,
            None => self.reader.seek(range.from)?,
        }
        // The size may be wrong, so memory follows what is read.
        let mut out = Vec::with_capacity(usize::try_from(range.size.min(1 << 26)).unwrap_or(0));
        let read = Read::take(&mut self.reader, range.size).read_to_end(&mut out)? as u64;
        if read < range.size {
            // htslib reads line by line.
            let first = range.first + range.skip as u64;
            let partial = match read.checked_sub(first) {
                Some(after) => after % (range.bases + range.skip) as u64,
                None => read,
            };
            let reason = match partial {
                0 => "unexpected end of file",
                _ => "error reading file",
            };
            log::error!("fai_retrieve", "Failed to retrieve block: {reason}");
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let mut kept = usize::try_from(range.first).map_or(out.len(), |n| n.min(out.len()));
        let mut at = kept + range.skip;
        while at < out.len() {
            let next = (at + range.bases).min(out.len());
            out.copy_within(at..next, kept);
            kept += next - at;
            at = next + range.skip;
        }
        out.truncate(kept);
        Ok(Some(out))
    }

    /// Bases between two positions, if they are already in memory.
    pub fn held(&self, name: &[u8], start: i64, end: i64) -> Option<Vec<u8>> {
        let entry = self.index.get(name)?;
        let range = Range::new(entry, start, end, false).ok()??;
        let from = match &self.blocks {
            Some(blocks) => blocks.address(range.from).ok()?,
            None => range.from,
        };
        let size = usize::try_from(range.size).ok()?;
        let bytes = self.reader.held(from)?.get(..size)?;
        let (line, mut rest) = bytes.split_at(size.min(range.first as usize));
        let mut out = Vec::with_capacity(size);
        out.extend_from_slice(line);
        while rest.len() > range.skip {
            let line = &rest[range.skip..];
            let (line, after) = line.split_at(line.len().min(range.bases));
            out.extend_from_slice(line);
            rest = after;
        }
        Some(out)
    }
}

/// Bytes of a file with a part of a sequence and the ends of its lines.
struct Range {
    from: u64,
    size: u64,
    /// Bases of the first line, if it is whole.
    first: u64,
    /// Bases of the other lines, and size of their ends.
    bases: usize,
    skip: usize,
}

impl Range {
    /// `None` if there is nothing between the two positions.
    fn new(entry: &Entry, start: i64, end: i64, qualities: bool) -> io::Result<Option<Self>> {
        let inside = |n: i64| u64::try_from(n).unwrap_or(0).min(entry.length);
        let (start, end) = (inside(start), inside(end));
        if start >= end {
            return Ok(None);
        }
        let (bases, width) = (entry.bases, entry.width);
        if bases == 0 {
            log::error!("fai_retrieve", "Invalid line length in index: {bases}");
            return Err(invalid("invalid line length in index"));
        }
        let origin = if qualities {
            entry.qualities
        } else {
            entry.offset
        };
        let place = |n: u64| {
            let lines = (n / bases).checked_mul(width)?;
            origin.checked_add(lines)?.checked_add(n % bases)
        };
        let range = place(start).zip(place(end - 1));
        let (from, last) = range.ok_or_else(|| invalid("offset out of range in index"))?;
        let size = |n: u64| usize::try_from(n).map_err(|_| invalid("line too long in index"));
        Ok(Some(Self {
            from,
            size: last + 1 - from,
            first: bases - start % bases,
            bases: size(bases)?,
            skip: size(width - bases)?,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::input::Input;
    use std::io::Cursor;

    fn reader(text: &str) -> io::Result<HtsReader> {
        let input = Input::new(Box::new(Cursor::new(text.as_bytes().to_vec())));
        Ok(HtsReader::new(input, None, 1)?.0)
    }

    fn index(text: &str) -> io::Result<String> {
        let mut out = Vec::new();
        Fai::build(&mut reader(text)?)?.0.write(&mut out)?;
        Ok(String::from_utf8_lossy(&out).into_owned())
    }

    #[test]
    fn sequences_are_indexed_like_htslib() -> io::Result<()> {
        let fasta = "\n>a x\r\nACGT\r\nAC\r\n\n> b\nAC GT\nAC\n>a\nA\n>c\nAAA";
        let expected = "a\t6\t7\t4\t6\nb\t6\t22\t4\t6\nc\t3\t39\t3\t4\n";
        assert_eq!(index(fasta)?, expected);
        let fastq = "@r1\nACGT\nAC\n+\n@@@@\n@@\n@r2\nA\n+r2\n!\n";
        let expected = "r1\t6\t4\t4\t5\t14\nr2\t1\t26\t1\t2\t32\n";
        assert_eq!(index(fastq)?, expected);
        for bad in [
            ">a",
            ">a\n",
            ">a\nAC\nACG\n",
            "x",
            "",
            "@a\nAC\n+\nA\n",
            "@a\nACA\nA\nA\n+\n",
            ">a\nA\n\n@b\nA\n+\nA\n",
        ] {
            assert!(index(bad).is_err(), "{bad:?}");
        }
        assert_eq!(index(">a\nA\n>")?, "a\t1\t3\t1\t2\n");
        Ok(())
    }

    #[test]
    fn lines_are_joined() -> io::Result<()> {
        let text = ">a\nACGTA\nCGTAC\nGT\n>b\nTTTT\n";
        let (index, _) = Fai::build(&mut reader(text)?)?;
        let mut file = Sequences::new(index, reader(text)?, None);
        let sequence = b"ACGTACGTACGT";
        for start in 0..12 {
            for end in start..14 {
                let got = file.fetch(b"a", start as i64, end as i64, false)?;
                assert_eq!(got.as_deref(), Some(&sequence[start..end.min(12)]));
            }
        }
        assert_eq!(
            file.fetch(b"b", -3, i64::MAX, false)?.as_deref(),
            Some(&b"TTTT"[..])
        );
        assert_eq!(file.fetch(b"c", 0, 1, false)?, None);
        Ok(())
    }
}
