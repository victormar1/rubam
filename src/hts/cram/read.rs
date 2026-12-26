//! CRAM files read record by record.

use super::{
    block::{content, invalid, read_body, Block, ContainerHeader, Take},
    crai::Crai,
    decode::{self, Compression, Context, Detail, Slice},
    options::Options,
    refs::References,
    Setup,
};
use crate::hts::{
    bam::{Header, Record},
    batch::Batch,
    bgzf,
    file::HtsReader,
    log::{error, warning},
};
use std::{
    collections::VecDeque,
    io,
    panic::{catch_unwind, AssertUnwindSafe},
    sync::{mpsc, Arc},
};

/// Records to give.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Range {
    All,
    /// Those of a reference, or those without one if it is -1, that end at
    /// `start` or after and start at `end` or before. Positions count from 1.
    Of {
        tid: i32,
        start: i64,
        end: i64,
    },
}

impl Range {
    fn tid(self) -> Option<i32> {
        match self {
            Self::All => None,
            Self::Of { tid, .. } => Some(tid),
        }
    }
}

/// Where a slice or a record is with regard to a range.
#[derive(PartialEq, Eq)]
enum Side {
    Before,
    Inside,
    After,
}

impl Range {
    fn side(self, (tid, first, last): (i32, i64, i64)) -> Side {
        let Self::Of {
            tid: wanted,
            start,
            end,
        } = self
        else {
            return Side::Inside;
        };
        if tid != wanted {
            // Records without a reference come last.
            return if tid >= 0 && (tid < wanted || wanted < 0) {
                Side::Before
            } else {
                Side::After
            };
        }
        if wanted >= 0 && first > end {
            Side::After
        } else if wanted >= 0 && last < start {
            Side::Before
        } else {
            Side::Inside
        }
    }
}

/// A decoded slice, or its records if a thread could prepare them.
#[derive(Default)]
struct Decoded {
    slice: Slice,
    records: Batch<()>,
    detail: Detail,
    /// Whether the other slices are after the range.
    last: bool,
}

impl Decoded {
    fn prepared(slice: Slice, context: &Context, range: Range) -> io::Result<Self> {
        let mut records = Batch::default();
        records.reserve(slice.len(), slice.size())?;
        let mut record = Record::default();
        let mut last = false;
        for i in 0..slice.len() {
            match range.side(slice.span(i)) {
                Side::Before => continue,
                Side::Inside => {}
                Side::After => {
                    last = true;
                    break;
                }
            }
            let done = slice.write_to(i, context, &mut record);
            records.push((), &record, done);
        }
        Ok(Self {
            slice: Slice::default(),
            records,
            detail: context.detail,
            last,
        })
    }
}

type Job = mpsc::Receiver<io::Result<Decoded>>;

/// Slices of a container that are still to decode.
struct Container {
    compression: Arc<Compression>,
    body: Arc<Vec<u8>>,
    /// Position of its first record.
    start: i64,
    /// Offsets of the slices, last one first.
    slices: Vec<usize>,
}

/// What does not change while a file is read, and is shared by its readers.
#[derive(Clone)]
struct Shared {
    major: u8,
    /// Whether files of this version end with a marker.
    has_marker: bool,
    header: Arc<Header>,
    context: Arc<Context>,
    setup: Setup,
    pool: Option<Arc<rayon::ThreadPool>>,
    /// Offset of the first container of records.
    first: u64,
}

/// What has been read but not given.
#[derive(Default)]
struct Pending {
    container: Option<Container>,
    /// Slices being decoded, in order, and how many of them there can be.
    jobs: VecDeque<Job>,
    ahead: usize,
    current: Decoded,
    /// Number of the next record of the slice.
    next: usize,
    done: bool,
}

pub struct CramReader {
    input: HtsReader,
    shared: Shared,
    range: Range,
    pending: Pending,
    /// Whether the last container was the end marker, and its absence reported.
    ended: bool,
    warned: bool,
    /// Whether threads read some records of the file as it was opened first.
    begun: bool,
    again: bool,
}

const MAGIC: usize = 26;

/// Reads the file definition and the SAM header. Gives the version too.
fn read_header(input: &mut HtsReader) -> io::Result<((u8, u8), Header)> {
    let mut definition = [0; MAGIC];
    if input.read_full(&mut definition)? != MAGIC || !definition.starts_with(b"CRAM") {
        return Err(invalid("not a CRAM file"));
    }
    let major = definition[4];
    if !(1..=3).contains(&major) {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("CRAM version {major} is not supported"),
        ));
    }
    let text = if major == 1 {
        let mut size = [0; 4];
        input.read_full(&mut size)?;
        read_body(input, u32::from_le_bytes(size) as usize)?
    } else {
        let head = ContainerHeader::read(input, major)?;
        let head = head.ok_or_else(|| invalid("CRAM file without a header"))?;
        let mut body = read_body(input, head.size)?;
        // Some writers give the container less than the size of its blocks.
        let mut end = 0;
        for _ in 0..head.blocks {
            end += Block::extent(body.get(end..).unwrap_or_default(), major)?;
            if end > body.len() {
                body.append(&mut read_body(input, end - body.len())?);
            }
        }
        let block = Block::read(&mut &body[..], major, true)?;
        if block.content != content::FILE_HEADER {
            return Err(invalid("CRAM file without a header"));
        }
        let data = block.inflate()?;
        let mut data = &data[..];
        let size = data.u32()? as usize;
        data.cut(size)?.to_vec()
    };
    let size = text.iter().position(|&c| c == 0).unwrap_or(text.len());
    let mut text = text;
    text.truncate(size);
    if text.last().is_some_and(|&c| c != b'\n') {
        text.push(b'\n');
    }
    Ok(((major, definition[5]), Header::from_text(text)?))
}

pub fn read_groups(header: &Header) -> Vec<Vec<u8>> {
    let lines = header.text.split(|&c| c == b'\n');
    lines
        .filter_map(|line| line.strip_prefix(b"@RG\t"))
        .filter_map(|line| {
            let mut fields = line.split(|&c| c == b'\t');
            fields.find_map(|field| field.strip_prefix(b"ID:"))
        })
        .map(<[u8]>::to_vec)
        .collect()
}

impl CramReader {
    /// `input` is at the start of the file.
    pub fn new(mut input: HtsReader, setup: Setup) -> io::Result<Self> {
        let ((major, minor), header) = read_header(&mut input)?;
        let context = Context {
            major,
            check: true,
            add_md: true,
            detail: Detail::All,
            fields: None,
            prefix: Vec::new(),
            groups: read_groups(&header),
            refs: Arc::new(References::new(&header, setup.fetch.clone())),
        };
        let options = setup.options;
        let shared = Shared {
            major,
            has_marker: (major, minor) != (2, 0),
            header: Arc::new(header),
            context: Arc::new(context),
            setup: Setup {
                options: Options::default(),
                ..setup
            },
            pool: None,
            first: input.tell(),
        };
        let mut this = Self {
            input,
            shared,
            range: Range::All,
            pending: Pending::default(),
            ended: false,
            warned: false,
            begun: false,
            again: false,
        };
        this.set_options(options)?;
        Ok(this)
    }

    pub fn header(&self) -> &Header {
        &self.shared.header
    }

    /// Changes how the next slices are read.
    pub fn set_options(&mut self, options: Options) -> io::Result<()> {
        let shared = &mut self.shared;
        let mut refs = shared.context.refs.clone();
        if options.reference != shared.setup.options.reference {
            let new = References::new(&shared.header, shared.setup.fetch.clone());
            refs = Arc::new(match &options.reference {
                Some(name) => new.with_file(name)?,
                None => new,
            });
        }
        let context = Arc::make_mut(&mut shared.context);
        context.check = !options.ignore_md5;
        context.add_md = options.decode_md;
        context.fields = options.fields;
        context.prefix.clone_from(&options.prefix);
        context.refs = refs;
        if self.range != Range::All {
            context.want_places();
        }
        shared.setup.options = options;
        Ok(())
    }

    /// Chooses what is wanted of the next records. If an option has already chosen
    /// their fields, it changes nothing.
    pub fn set_detail(&mut self, detail: Detail) {
        let context = &mut self.shared.context;
        if context.detail != detail && context.fields.is_none() {
            Arc::make_mut(context).detail = detail;
        }
    }

    /// The same file opened again, at its first record. The references in memory
    /// are shared.
    pub fn again(&self, mut input: HtsReader) -> io::Result<Self> {
        input.seek(self.shared.first)?;
        Ok(Self {
            input,
            shared: self.shared.clone(),
            range: Range::All,
            pending: Pending::default(),
            ended: false,
            warned: false,
            begun: false,
            again: true,
        })
    }

    pub fn stream(&mut self) -> &mut HtsReader {
        &mut self.input
    }

    pub fn tell(&self) -> u64 {
        self.input.tell()
    }

    /// Goes to the first records of a range.
    pub fn query(&mut self, index: &Crai, range: Range) -> io::Result<()> {
        self.pending = Pending::default();
        self.range = range;
        if range != Range::All && self.shared.context.fields.is_some() {
            Arc::make_mut(&mut self.shared.context).want_places();
        }
        let offset = match range {
            Range::All => index.first(),
            Range::Of { tid, start, .. } => index.find(tid, start),
        };
        match offset {
            Some(offset) => self.input.seek(offset),
            None => {
                self.pending.done = true;
                Ok(())
            }
        }
    }

    /// Whether the next record can be read without waiting.
    pub fn ready(&self) -> bool {
        let current = &self.pending.current;
        self.pending.next < current.slice.len() || current.records.len() > 0
    }

    /// Forgets all that has been read, and reads no more.
    fn stop(&mut self) {
        self.pending = Pending {
            done: true,
            ..Pending::default()
        };
    }

    /// Reads the next record in place. False at the end.
    pub fn read(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            if self.pending.current.detail > self.shared.context.detail {
                self.stop();
                return Err(io::Error::other("records are being counted elsewhere"));
            }
            let pending = &mut self.pending;
            if let Some(((), done)) = pending.current.records.next(record) {
                return done.map(|()| true);
            }
            let slice = &pending.current.slice;
            while pending.next < slice.len() {
                let i = pending.next;
                pending.next += 1;
                match self.range.side(slice.span(i)) {
                    Side::Before => {}
                    Side::Inside => {
                        slice.write_to(i, &self.shared.context, record)?;
                        return Ok(true);
                    }
                    Side::After => {
                        self.stop();
                        return Ok(false);
                    }
                }
            }
            if pending.current.last {
                self.stop();
                return Ok(false);
            }
            match self.next_slice() {
                Ok(Some(slice)) => (self.pending.current, self.pending.next) = (slice, 0),
                Ok(None) => {
                    // A count may have decoded only positions. Once consumed,
                    // that slice must not make a subsequent full read fail.
                    self.stop();
                    return Ok(false);
                }
                Err(e) => {
                    if e.kind() != io::ErrorKind::UnexpectedEof {
                        error!("cram_next_slice", "{e}");
                    }
                    self.stop();
                    return Err(e);
                }
            }
        }
    }

    fn next_slice(&mut self) -> io::Result<Option<Decoded>> {
        if self.shared.pool.is_none() {
            self.shared.pool = bgzf::pool(self.shared.setup.threads);
        }
        let Some(pool) = self.shared.pool.clone() else {
            self.shared.setup.threads = 1;
            return self.next_job()?.map(|job| job()).transpose();
        };
        let threads = pool.current_num_threads();
        // A short query must not decode much more than it needs.
        let ahead = match self.range {
            Range::All => threads * 2,
            _ => self.pending.ahead * 2,
        };
        self.pending.ahead = ahead.clamp(1, threads * 2);
        while self.pending.jobs.len() < self.pending.ahead {
            let (sender, receiver) = mpsc::channel();
            match self.next_job() {
                Ok(Some(job)) => pool.spawn(move || {
                    // Nobody waits for the slices after the end of a range.
                    let _ = sender.send(job());
                }),
                Ok(None) => break,
                Err(e) => {
                    // The slices before the error are still good.
                    self.pending.done = true;
                    self.pending.container = None;
                    let _ = sender.send(Err(e));
                }
            }
            self.pending.jobs.push_back(receiver);
        }
        let stopped = |_| invalid("CRAM decoding thread stopped");
        let job = self.pending.jobs.pop_front();
        job.map(|job| job.recv().map_err(stopped)?).transpose()
    }

    /// Finds the next slice in the range, and tells how to decode it.
    fn next_job(&mut self) -> io::Result<Option<impl FnOnce() -> io::Result<Decoded>>> {
        loop {
            while let Some(container) = &mut self.pending.container {
                let Some(start) = container.slices.pop() else {
                    self.pending.container = None;
                    break;
                };
                let last = container.slices.is_empty();
                let src = container.body.get(start..);
                let src = src.ok_or_else(|| invalid("bad slice offset in a CRAM container"))?;
                if self.range != Range::All && !last {
                    let (tid, first, size) = decode::extent(&self.shared.context, src)?;
                    if tid != -2
                        && self.range.side((tid, first, first + size.max(1) - 1)) == Side::Before
                    {
                        continue;
                    }
                }
                let (body, compression) = (container.body.clone(), container.compression.clone());
                let (context, range) = (self.shared.context.clone(), self.range);
                let (alone, place) = (self.shared.setup.threads < 2, container.start);
                // Only the serial reader owns a fully consumed slice here.
                // Workers may still have queued records from the current batch.
                let storage = if alone {
                    std::mem::take(&mut self.pending.current.slice)
                } else {
                    Slice::default()
                };
                return Ok(Some(move || {
                    let decode = || {
                        let tid = range.tid();
                        let src = &body[start..];
                        let slice =
                            decode::decode(&context, &compression, src, tid, place, storage)?;
                        Ok(if alone {
                            Decoded {
                                slice,
                                detail: context.detail,
                                ..Decoded::default()
                            }
                        } else {
                            Decoded::prepared(slice, &context, range)?
                        })
                    };
                    catch_unwind(AssertUnwindSafe(decode))
                        .unwrap_or_else(|_| Err(invalid("malformed CRAM slice")))
                }));
            }
            if self.pending.done || !self.next_container()? {
                self.pending.done = true;
                return Ok(None);
            }
        }
    }

    /// Reads the header of the next container.
    fn next_head(&mut self) -> io::Result<Option<ContainerHeader>> {
        let head = ContainerHeader::read(&mut self.input, self.shared.major)?;
        match &head {
            Some(head) => self.ended = head.is_marker(),
            None if self.ended || self.warned || !self.shared.has_marker => {}
            // htslib does not see it when threads read the records.
            None if self.begun => {}
            None => {
                self.warned = true;
                let reason = "EOF marker is absent. The input is probably truncated";
                warning!("hts_close", "{reason}");
            }
        }
        Ok(head)
    }

    /// Reads the next container that can have records of the range.
    fn next_container(&mut self) -> io::Result<bool> {
        while let Some(head) = self.next_head()? {
            let (first, last) = (
                i64::from(head.start),
                i64::from(head.start) + i64::from(head.span.max(1)),
            );
            let side = match head.tid {
                -2 => Side::Inside,
                tid => self.range.side((tid, first, last - 1)),
            };
            if head.size == 0 {
                continue;
            }
            if head.records == 0 && head.landmarks.is_empty() {
                if self.range.tid().is_some_and(|tid| tid >= 0) && head.is_marker() {
                    // What follows the range does not matter.
                    if self.skip(head.size).is_err() {
                        return Ok(false);
                    }
                } else {
                    // Without records, but all the same it must be right: the header
                    // may be something else after a wrong size.
                    self.container(&head)?;
                }
                continue;
            }
            if side == Side::Before {
                self.skip(head.size)?;
                continue;
            }
            if side == Side::After {
                return Ok(false);
            }
            self.pending.container = Some(self.container(&head)?);
            self.begun = self.shared.setup.threads > 1 && !self.again;
            return Ok(true);
        }
        Ok(false)
    }

    /// Reads what follows the header of a container.
    fn container(&mut self, head: &ContainerHeader) -> io::Result<Container> {
        let body = read_body(&mut self.input, head.size)?;
        let mut src = &body[..];
        let block = Block::read(&mut src, self.shared.major, self.shared.context.check)?;
        if block.content != content::COMPRESSION_HEADER {
            return Err(invalid("CRAM container without a compression header"));
        }
        let compression = Compression::read(&block.inflate()?, self.shared.major)?;
        let after = body.len() - src.len();
        let slices = match head.landmarks[..] {
            [] if head.records == 0 => Vec::new(),
            [] => vec![after],
            _ => head.landmarks.iter().rev().map(|&n| n as usize).collect(),
        };
        Ok(Container {
            compression: Arc::new(compression),
            body: Arc::new(body),
            start: i64::from(head.start),
            slices,
        })
    }

    /// Makes the index of the file, whose first record is the next one. Gives the
    /// text of a CRAI file.
    pub fn index(&mut self) -> io::Result<String> {
        let unsorted = || {
            let reason = "CRAM file is not sorted by chromosome / position";
            error!("cram_index_build", "{reason}");
            invalid(reason)
        };
        self.set_detail(Detail::Places);
        let mut text = String::new();
        let mut last = (-9, 0);
        loop {
            let offset = self.input.tell();
            let head = match self.next_head() {
                Ok(Some(head)) => head,
                Ok(None) => return Ok(text),
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Ok(text),
                Err(e) => return Err(e),
            };
            if head.size == 0 {
                continue;
            }
            if head.records == 0 && head.landmarks.is_empty() {
                self.container(&head)?;
                continue;
            }
            if head.tid == last.0 && head.start < last.1 {
                return Err(unsorted());
            }
            last = (head.tid, head.start);
            let mut container = self.container(&head)?;
            while let Some(start) = container.slices.pop() {
                let end = container.slices.last().copied();
                let end = end.unwrap_or(container.body.len());
                let src = container.body.get(start..end);
                let src = src.ok_or_else(|| invalid("bad slice offset in a CRAM container"))?;
                let mut add = |(tid, first, size): (i32, i64, i64)| {
                    let line = [i64::from(tid), first, size, offset as i64, start as i64];
                    let line = line.map(|n| n.to_string()).join("\t");
                    text.push_str(&format!("{line}\t{}\n", src.len()));
                };
                let place = decode::extent(&self.shared.context, src)?;
                if place.0 != -2 {
                    add(place);
                    continue;
                }
                let (context, compression) = (&self.shared.context, &container.compression);
                let slice = decode::decode(
                    context,
                    compression,
                    src,
                    None,
                    container.start,
                    Slice::default(),
                )?;
                let mut current: Option<(i32, i64, i64)> = None;
                let mut last = 0;
                for (tid, start, end) in (0..slice.len()).map(|i| slice.span(i)) {
                    match &mut current {
                        Some(place) if place.0 == tid => {
                            if start < last {
                                return Err(unsorted());
                            }
                            place.2 = place.2.max(end);
                        }
                        _ => {
                            let done = current.replace((tid, start, end));
                            done.into_iter()
                                .for_each(|(tid, start, end)| add((tid, start, end - start + 1)));
                        }
                    }
                    last = start;
                }
                current
                    .into_iter()
                    .for_each(|(tid, start, end)| add((tid, start, end - start + 1)));
            }
        }
    }

    fn skip(&mut self, size: usize) -> io::Result<()> {
        let target = self.input.tell() + size as u64;
        let mut left = size as u64;
        // All but the last byte, since a file can be sought after its end.
        if self.input.buffered().len() < size && self.input.seek(target - 1).is_ok() {
            left = 1;
        }
        let skipped = io::copy(&mut io::Read::take(&mut self.input, left), &mut io::sink())?;
        if skipped != left {
            return Err(invalid("truncated CRAM container"));
        }
        Ok(())
    }
}
