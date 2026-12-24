//! Alignment files of any format, as one stream of records.

use super::{
    bam::{read_error, Header, Record, FUNMAP},
    cram::{CramReader, CramWriter, Detail, Setup},
    expr::Filter,
    file::{HtsReader, HtsWriter},
    format::{Format, Kind},
    index::{Query, Span},
    lines::SamReader,
    log::warning,
    sam,
};
use std::io::{self, BufRead, Write};

const FPAIRED: u16 = 1;
const FMUNMAP: u16 = 8;
const FREAD1: u16 = 64;
const FREAD2: u16 = 128;

fn invalid(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

fn unsupported(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::Unsupported, reason)
}

/// The records of a file, or those that pass its filter.
pub struct AlnReader {
    records: Records,
    filter: Option<Filter>,
}

enum Records {
    Bam(HtsReader),
    Sam(SamReader),
    Fastx(Box<Fastx>),
    Cram(Box<CramReader>),
}

/// Whether the next BAM record is whole in the buffer.
fn has_record(reader: &HtsReader) -> bool {
    let bytes = reader.buffered();
    bytes.first_chunk::<4>().is_some_and(|size| {
        usize::try_from(i32::from_le_bytes(*size)).is_ok_and(|size| bytes.len() - 4 >= size)
    })
}

impl Records {
    /// For a file which starts with its records.
    fn new(reader: HtsReader, format: Format, threads: usize) -> io::Result<Self> {
        match format.kind {
            Kind::Bam => Ok(Self::Bam(reader)),
            Kind::Sam => Ok(Self::Sam(SamReader::new(reader, threads))),
            Kind::Fasta | Kind::Fastq => Ok(Self::Fastx(Box::new(Fastx {
                reader,
                qualities: format.kind == Kind::Fastq,
                name: Vec::new(),
                line: Vec::new(),
                next: None,
                bases: Vec::new(),
                scores: Vec::new(),
            }))),
            Kind::Empty => Err(io::ErrorKind::BrokenPipe.into()),
            _ => Err(unsupported("not an alignment file")),
        }
    }

    /// Whether the next record can be read without waiting for the file.
    fn ready(&mut self) -> bool {
        match self {
            Self::Bam(reader) => has_record(reader),
            Self::Sam(reader) => reader.ready(),
            Self::Fastx(_) => false,
            Self::Cram(reader) => reader.ready(),
        }
    }

    fn read(&mut self, header: &Header, record: &mut Record) -> io::Result<bool> {
        match self {
            Self::Bam(reader) => {
                if !record.read(reader)? {
                    return Ok(false);
                }
                let valid = -1..header.names.len() as i64;
                if valid.contains(&i64::from(record.tid)) && valid.contains(&i64::from(record.mtid))
                {
                    Ok(true)
                } else {
                    Err(read_error(-3, "reference number out of range"))
                }
            }
            Self::Sam(reader) => reader.read(header, record),
            Self::Fastx(fastx) => fastx.read(record),
            Self::Cram(reader) => reader.read(record),
        }
    }

    fn read_query(
        &mut self,
        query: &mut Query,
        wait: bool,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<bool> {
        let blocked = || io::Error::from(io::ErrorKind::WouldBlock);
        match self {
            Self::Bam(reader) => query.advance(reader, wait, |reader| {
                if !wait && !has_record(reader) {
                    return Err(blocked());
                }
                Ok(record.read(reader)?.then(|| record.span()))
            }),
            Self::Sam(reader) => {
                if !wait {
                    return Err(blocked());
                }
                let (reader, line) = reader.lines()?;
                query.next(reader, |reader| -> io::Result<Option<Span>> {
                    if !reader.line(line)? {
                        return Ok(None);
                    }
                    sam::parse_line(line, header, record)?;
                    Ok(Some(record.span()))
                })
            }
            Self::Fastx(_) | Self::Cram(_) => Err(unsupported("this format has no BGZF index")),
        }
    }

    fn stream(&mut self) -> io::Result<&mut HtsReader> {
        match self {
            Self::Bam(reader) => Ok(reader),
            Self::Sam(reader) => reader.stream(),
            Self::Fastx(fastx) => Ok(&mut fastx.reader),
            Self::Cram(reader) => Ok(reader.stream()),
        }
    }

    fn tell(&self) -> u64 {
        match self {
            Self::Bam(reader) => reader.tell(),
            Self::Sam(reader) => reader.tell(),
            Self::Fastx(fastx) => fastx.reader.tell(),
            Self::Cram(reader) => reader.tell(),
        }
    }
}

/// Reports a BAM file without its last block.
fn check_end(reader: &mut HtsReader) {
    if let HtsReader::Bgzf(blocks) = reader {
        if let Ok(Some(false)) = blocks.ends_with_marker() {
            let reason = "EOF marker is absent. The input is probably truncated";
            warning!("bam_hdr_read", "{reason}");
        }
    }
}

impl AlnReader {
    /// Reads the header, which leaves the file at its first record.
    pub fn new(reader: HtsReader, format: Format, setup: Setup) -> io::Result<(Self, Header)> {
        if format.kind == Kind::Cram {
            let reader = CramReader::new(reader, setup)?;
            let header = reader.header().clone();
            return Ok((Records::Cram(Box::new(reader)).into(), header));
        }
        let mut records = Records::new(reader, format, setup.threads)?;
        let header = match &mut records {
            Records::Bam(reader) => {
                check_end(reader);
                let mut header = Header::read(reader)?;
                sanitize(&mut header.text)?;
                header
            }
            Records::Sam(records) => {
                let (reader, line) = records.lines()?;
                let mut text = Vec::new();
                let mut lines = 0;
                while reader.fill_buf()?.first() == Some(&b'@') {
                    reader.line(line)?;
                    lines += 1;
                    text.extend_from_slice(line);
                    if line == b"@CO" {
                        text.push(b'\t');
                    }
                    text.push(b'\n');
                }
                records.start_after(lines);
                Header::from_text(text)?
            }
            Records::Fastx(_) | Records::Cram(_) => Header::default(),
        };
        Ok((records.into(), header))
    }

    /// For a file whose header is known, and which starts with its records.
    pub fn without_header(reader: HtsReader, format: Format) -> io::Result<Self> {
        Ok(Records::new(reader, format, 0)?.into())
    }

    /// The same file opened again, without its filter. `reader` is at its start, and the first
    /// record at `start` if the format has virtual offsets.
    pub fn again(&self, mut reader: HtsReader, format: Format, start: u64) -> io::Result<Self> {
        let records = match &self.records {
            Records::Bam(_) => {
                check_end(&mut reader);
                reader.seek(start)?;
                Records::Bam(reader)
            }
            Records::Cram(first) => Records::Cram(Box::new(first.again(reader)?)),
            first => {
                let threads = match first {
                    Records::Sam(first) => first.threads(),
                    _ => 0,
                };
                let setup = Setup {
                    threads,
                    ..Setup::default()
                };
                Self::new(reader, format, setup)?.0.records
            }
        };
        Ok(records.into())
    }

    /// Only gives the records that verify an expression. FASTA and FASTQ files
    /// have no filter.
    pub fn set_filter(&mut self, filter: Option<Filter>) {
        self.filter = filter.filter(|_| !matches!(self.records, Records::Fastx(_)));
    }

    pub fn cram(&mut self) -> Option<&mut CramReader> {
        match &mut self.records {
            Records::Cram(reader) => Some(reader),
            _ => None,
        }
    }

    /// Chooses what is wanted of the next records. Less is faster to get in some
    /// formats.
    pub fn set_detail(&mut self, detail: Detail) {
        let detail = match self.filter {
            Some(_) => Detail::All,
            None => detail,
        };
        if let Some(reader) = self.cram() {
            reader.set_detail(detail);
        }
    }

    /// Whether the filter keeps a record.
    fn keeps(&self, header: &Header, record: &Record) -> io::Result<bool> {
        self.filter.as_ref().map_or(Ok(true), |filter| {
            filter
                .accepts(header, record)
                .map_err(|e| read_error(-2, e))
        })
    }

    /// Reads the next record in place. False at the end of the file. Errors
    /// have the codes of `sam_read1`.
    pub fn read(&mut self, header: &Header, record: &mut Record) -> io::Result<bool> {
        self.read_next(true, header, record)
    }

    /// `read` which, without `wait`, fails with `WouldBlock` if the next record is
    /// not at hand.
    pub fn read_next(
        &mut self,
        wait: bool,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<bool> {
        loop {
            if !wait && !self.records.ready() {
                return Err(io::ErrorKind::WouldBlock.into());
            }
            if !self.records.read(header, record)? {
                return Ok(false);
            }
            if self.keeps(header, record)? {
                return Ok(true);
            }
        }
    }

    /// `read_next` for a query on a BGZF index.
    pub fn read_query(
        &mut self,
        query: &mut Query,
        wait: bool,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<bool> {
        while self.records.read_query(query, wait, header, record)? {
            if self.keeps(header, record)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The BGZF or plain stream below.
    pub fn stream(&mut self) -> io::Result<&mut HtsReader> {
        self.records.stream()
    }

    pub fn tell(&self) -> u64 {
        self.records.tell()
    }

    /// Lets go of the file, once no thread reads it.
    pub fn stop(&mut self) -> io::Result<()> {
        match &mut self.records {
            Records::Bam(reader) => reader.stop(),
            Records::Sam(reader) => reader.stop(),
            Records::Fastx(fastx) => fastx.reader.stop(),
            Records::Cram(_) => Ok(()),
        }
    }

    pub fn seek(&mut self, offset: u64) -> io::Result<()> {
        self.stream()?.seek(offset)
    }
}

impl From<Records> for AlnReader {
    fn from(records: Records) -> Self {
        Self {
            records,
            filter: None,
        }
    }
}

/// The checks of `sam_hdr_sanitise`: every line starts with `@`, and ends.
fn sanitize(text: &mut Vec<u8>) -> io::Result<()> {
    let end = text.iter().position(|&c| c == 0).unwrap_or(text.len());
    let mut last = b'\n';
    for &c in &text[..end] {
        if last == b'\n' && c != b'@' {
            return Err(invalid("Malformed SAM header"));
        }
        last = c;
    }
    if last != b'\n' {
        match text.get_mut(end) {
            Some(padding) => *padding = b'\n',
            None => text.push(b'\n'),
        }
    }
    Ok(())
}

/// FASTA and FASTQ, read as unmapped records.
pub struct Fastx {
    reader: HtsReader,
    qualities: bool,
    name: Vec<u8>,
    line: Vec<u8>,
    /// The name line of the next FASTA sequence, once it has been read.
    next: Option<Vec<u8>>,
    bases: Vec<u8>,
    scores: Vec<u8>,
}

impl Fastx {
    fn read(&mut self, record: &mut Record) -> io::Result<bool> {
        let truncated = || read_error(-2, "truncated sequence");
        match self.next.take() {
            Some(name) if name.is_empty() => return Ok(false),
            Some(name) => self.name = name,
            None if !self.reader.line(&mut self.name)? => return Ok(false),
            None => {}
        }
        let (start, end) = if self.qualities {
            (b'@', b'+')
        } else {
            (b'>', b'>')
        };
        if self.name.first() != Some(&start) {
            return Err(truncated());
        }
        let name = &self.name[1..];
        let size = name.iter().position(u8::is_ascii_whitespace);
        let mut name = &name[..size.unwrap_or(name.len())];
        self.bases.clear();
        self.scores.clear();
        loop {
            if !self.reader.line(&mut self.line)? {
                if self.qualities {
                    return Err(truncated());
                }
                self.next = Some(Vec::new());
                break;
            }
            if self.line.first() == Some(&end) {
                if !self.qualities {
                    self.next = Some(std::mem::take(&mut self.line));
                }
                break;
            }
            self.bases.extend_from_slice(&self.line);
        }
        while self.qualities && (self.scores.len() < self.bases.len() || self.scores.is_empty()) {
            if !self.reader.line(&mut self.line)?
                || self.scores.len() + self.line.len() > self.bases.len()
            {
                return Err(truncated());
            }
            self.scores
                .extend(self.line.iter().map(|c| c.wrapping_sub(b'!')));
            if self.bases.is_empty() {
                break;
            }
        }
        let mut flag = FUNMAP;
        if let [first @ .., b'/', digit @ b'0'..=b'9'] = name {
            if !first.is_empty() {
                flag |= FMUNMAP
                    | FPAIRED
                    | match digit {
                        b'1' => FREAD1,
                        b'2' => FREAD2,
                        _ => FREAD1 | FREAD2,
                    };
                name = first;
            }
        }
        let mut data = std::mem::take(&mut record.data);
        data.clear();
        *record = Record {
            flag,
            data,
            ..Record::default()
        };
        record.set_qname(if name.is_empty() { b"*" } else { name })?;
        let mut packed = Vec::with_capacity(self.bases.len().div_ceil(2));
        sam::pack_bases(&self.bases, &mut packed);
        record.set_packed_seq(&packed, self.bases.len())?;
        if self.qualities {
            record.qual_mut().copy_from_slice(&self.scores);
        }
        record.update_bin();
        Ok(true)
    }
}

pub enum AlnWriter {
    Bam(HtsWriter),
    /// With the line being formatted.
    Sam(HtsWriter, Vec<u8>),
    Cram(Box<CramWriter>),
}

impl AlnWriter {
    pub fn new(writer: HtsWriter, format: Format, setup: Setup) -> io::Result<Self> {
        match format.kind {
            Kind::Binary | Kind::Bam => Ok(Self::Bam(writer)),
            Kind::Text | Kind::Sam => Ok(Self::Sam(writer, Vec::new())),
            Kind::Cram => Ok(Self::Cram(Box::new(CramWriter::new(writer, setup)?))),
            _ => Err(unsupported("not an alignment format")),
        }
    }

    pub fn kind(&self) -> Kind {
        match self {
            Self::Bam(_) => Kind::Bam,
            Self::Sam(..) => Kind::Sam,
            Self::Cram(_) => Kind::Cram,
        }
    }

    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        match self {
            Self::Bam(writer) => header.write(writer),
            Self::Cram(writer) => writer.write_header(header),
            Self::Sam(writer, line) => {
                writer.write_all(&header.text)?;
                let mut lines = header.text.split(|&c| c == b'\n');
                if !header.bare && !lines.any(|line| line.starts_with(b"@SQ\t")) {
                    for (name, &length) in header.names.iter().zip(&header.lengths) {
                        line.clear();
                        line.extend_from_slice(b"@SQ\tSN:");
                        line.extend_from_slice(name);
                        line.extend_from_slice(b"\tLN:");
                        sam::push_int(line, length);
                        line.push(b'\n');
                        writer.write_all(line)?;
                    }
                }
                writer.flush()
            }
        }
    }

    /// Writes a record and returns what `sam_write1` does: its size in the
    /// file, or 0 if the format has none.
    pub fn write(&mut self, header: &Header, record: &Record) -> io::Result<usize> {
        match self {
            Self::Bam(writer) => record.write(writer),
            Self::Cram(writer) => writer.write(record).map(|()| 0),
            Self::Sam(writer, line) => {
                line.clear();
                sam::format_line(record, header, line)?;
                line.push(b'\n');
                writer.write_all(line)?;
                Ok(line.len())
            }
        }
    }

    pub fn tell(&mut self) -> io::Result<u64> {
        match self {
            Self::Bam(writer) | Self::Sam(writer, _) => writer.tell(),
            Self::Cram(writer) => writer.tell(),
        }
    }

    pub fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Bam(writer) | Self::Sam(writer, _) => writer.flush(),
            Self::Cram(writer) => writer.flush(),
        }
    }

    /// Writes everything, with the end marker of the format.
    pub fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Bam(writer) | Self::Sam(writer, _) => writer.finish(),
            Self::Cram(writer) => writer.finish(),
        }
    }
}
