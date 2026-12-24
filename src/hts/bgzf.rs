//! BGZF reading and writing with htslib's virtual offsets.

use super::{
    ahead::{Ahead, Pieces},
    input::Input,
    log::{error, warning},
};
use flate2::{Compress, Compression, Crc, Decompress, FlushCompress, FlushDecompress, Status};
use rayon::prelude::*;
use std::{
    io::{self, BufRead, Read, SeekFrom, Write},
    sync::{
        mpsc::{channel, Receiver},
        Arc,
    },
};

/// Largest payload htslib puts in a block.
pub const MAX_PAYLOAD: usize = 0xff00;
const MAX_BLOCK: usize = 0x10000;
const HEADER: usize = 18;
const TRAILER: usize = 8;
// Room for the worst expansion of a block: a compressor that runs out of
// output does not always return, some versions of zlib-rs panic.
const SCRATCH: usize = 80_000;

/// The empty block that ends every BGZF file.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];

// Blocks that a thread inflates at once.
const PIECE: usize = 16;
// Blocks deflated together.
const BATCH: usize = 64;
// Blocks read in order before the extra threads start: a short query must not
// pay for them.
const WARM_UP: usize = 4;

fn invalid(reason: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

struct Block {
    address: u64,
    next: u64,
    data: Vec<u8>,
}

struct RawBlock {
    address: u64,
    header: usize,
    bytes: Vec<u8>,
}

/// Next compressed block, or `None` at the end of the file.
fn read_raw(input: &mut Input) -> io::Result<Option<RawBlock>> {
    let address = input.tell();
    let mut head = [0u8; 12];
    match input.read_full(&mut head)? {
        0 => return Ok(None),
        12 => {}
        _ => return Err(invalid("truncated BGZF block header")),
    }
    if head[..3] != [0x1f, 0x8b, 8] || head[3] & 4 == 0 {
        return Err(invalid("invalid BGZF block header"));
    }
    let extra = usize::from(u16::from_le_bytes([head[10], head[11]]));
    let mut bytes = head.to_vec();
    bytes.resize(12 + extra, 0);
    if input.read_full(&mut bytes[12..])? != extra {
        return Err(invalid("truncated BGZF block header"));
    }
    let mut size = None;
    let mut rest = &bytes[12..];
    while rest.len() >= 4 {
        let n = usize::from(u16::from_le_bytes([rest[2], rest[3]]));
        if rest.len() < 4 + n {
            break;
        }
        if &rest[..2] == b"BC" && n == 2 {
            size = Some(usize::from(u16::from_le_bytes([rest[4], rest[5]])) + 1);
        }
        rest = &rest[4 + n..];
    }
    let header = bytes.len();
    let size = size
        .filter(|&n| n >= header + TRAILER)
        .ok_or_else(|| invalid("invalid BGZF block header"))?;
    bytes.resize(size, 0);
    if input.read_full(&mut bytes[header..])? != size - header {
        return Err(invalid("truncated BGZF block"));
    }
    Ok(Some(RawBlock {
        address,
        header,
        bytes,
    }))
}

thread_local! {
    static INFLATE: std::cell::RefCell<Decompress> =
        std::cell::RefCell::new(Decompress::new(false));
}

fn inflate(raw: &RawBlock) -> io::Result<Block> {
    let end = raw.bytes.len() - TRAILER;
    let word = |i: usize| {
        u32::from_le_bytes([
            raw.bytes[i],
            raw.bytes[i + 1],
            raw.bytes[i + 2],
            raw.bytes[i + 3],
        ])
    };
    let (crc, size) = (word(end), word(end + 4) as usize);
    let unpack = |size: usize| {
        let mut data = vec![0; size];
        let done = INFLATE.with_borrow_mut(|state| {
            state.reset(false);
            let body = &raw.bytes[raw.header..end];
            let status = state.decompress(body, &mut data, FlushDecompress::Finish);
            matches!(status, Ok(Status::StreamEnd)).then(|| state.total_out() as usize)
        });
        data.truncate(done?);
        Some(data)
    };
    // The size may be wrong: only the checksum tells whether the data is right.
    let data = unpack(size.min(MAX_BLOCK)).or_else(|| unpack(MAX_BLOCK));
    let data = data.ok_or_else(|| invalid("corrupt BGZF block"))?;
    let mut check = Crc::new();
    check.update(&data);
    if check.sum() != crc {
        return Err(invalid("BGZF block checksum mismatch"));
    }
    Ok(Block {
        address: raw.address,
        next: raw.address + raw.bytes.len() as u64,
        data,
    })
}

/// The blocks of a file, which other threads inflate.
struct Blocks {
    input: Input,
    pool: Arc<rayon::ThreadPool>,
    ended: bool,
}

impl Pieces for Blocks {
    type Output = Vec<io::Result<Block>>;

    fn next(&mut self) -> Option<Receiver<Self::Output>> {
        let mut raw = Vec::with_capacity(PIECE);
        let mut failure = None;
        while raw.len() < PIECE && !self.ended {
            match read_raw(&mut self.input) {
                Ok(Some(block)) => raw.push(block),
                Ok(None) => self.ended = true,
                Err(e) => {
                    self.ended = true;
                    failure = Some(Err(e));
                }
            }
        }
        if raw.is_empty() && failure.is_none() {
            return None;
        }
        let (sender, blocks) = channel();
        self.pool.spawn(move || {
            // Nobody waits for the blocks after a jump.
            let _ = sender.send(raw.iter().map(inflate).chain(failure).collect());
        });
        Some(blocks)
    }

    fn seekable(&mut self) -> bool {
        self.input.seekable()
    }
}

enum Feed {
    Direct(Input),
    /// With the blocks already received.
    Ahead(Ahead<Blocks>, std::vec::IntoIter<io::Result<Block>>),
    Lost,
}

pub struct BgzfReader {
    feed: Feed,
    pool: Option<Arc<rayon::ThreadPool>>,
    in_order: usize,
    data: Vec<u8>,
    pos: usize,
    /// Address of the block being read, and of the one after it.
    address: u64,
    next: u64,
    /// Where a seek went if nothing can be read there: only reading fails.
    astray: Option<u64>,
    /// What stopped the reading, until a seek.
    failure: Option<(io::ErrorKind, String)>,
    /// The last of these errors, for the closing of the file.
    spoiled: Option<(io::ErrorKind, String)>,
    /// Whether the last block was an empty one, like the end marker.
    ended: bool,
    /// Whether its absence was reported.
    warned: bool,
    by_caller: bool,
}

impl BgzfReader {
    pub fn new(input: Input, threads: usize) -> Self {
        let address = input.tell();
        Self {
            by_caller: input.by_caller,
            feed: Feed::Direct(input),
            pool: pool(threads),
            in_order: 0,
            data: Vec::new(),
            pos: 0,
            address,
            next: address,
            astray: None,
            failure: None,
            spoiled: None,
            ended: false,
            warned: false,
        }
    }

    pub fn pool(&self) -> Option<&Arc<rayon::ThreadPool>> {
        self.pool.as_ref()
    }

    pub fn by_caller(&self) -> bool {
        self.by_caller
    }

    pub fn seekable(&mut self) -> bool {
        match &mut self.feed {
            Feed::Direct(input) => input.seekable(),
            Feed::Ahead(ahead, _) => ahead.seekable,
            Feed::Lost => false,
        }
    }

    /// Lets go of the file. Fails if a block could not be read, as `bgzf_close`
    /// does, unless the caller made the failure.
    pub fn stop(&mut self) -> io::Result<()> {
        if matches!(&self.feed, Feed::Ahead(ahead, _) if ahead.seekable) {
            // What could not be read ahead does not matter any more.
            let _ = self.direct();
        }
        match self.spoiled.take() {
            Some((kind, reason)) if !self.by_caller => Err(io::Error::new(kind, reason)),
            _ => Ok(()),
        }
    }

    /// Virtual offset of the next byte, as `bgzf_tell` gives it.
    pub fn tell(&self) -> u64 {
        let offset = (self.address << 16) | self.pos as u64;
        self.astray.unwrap_or(offset)
    }

    fn direct(&mut self) -> io::Result<&mut Input> {
        if let Feed::Ahead(..) = self.feed {
            if let Feed::Ahead(ahead, _) = std::mem::replace(&mut self.feed, Feed::Lost) {
                self.feed = Feed::Direct(ahead.finish()?.input);
            }
        }
        match &mut self.feed {
            Feed::Direct(input) => Ok(input),
            _ => Err(io::Error::other("BGZF input was lost after a failure")),
        }
    }

    pub fn seek(&mut self, offset: u64) -> io::Result<()> {
        if offset == self.tell() && self.failure.is_none() {
            return Ok(());
        }
        if i64::try_from(offset).is_err() {
            return Err(invalid("no such BGZF offset"));
        }
        (self.astray, self.failure) = (None, None);
        let (address, within) = (offset >> 16, (offset & 0xffff) as usize);
        if address != self.address || self.data.is_empty() {
            self.direct()?.seek_to(SeekFrom::Start(address))?;
            self.in_order = 0;
            self.data.clear();
            self.pos = 0;
            self.address = address;
            self.next = address;
            if within > 0 && (self.load().is_err() || self.address != address) {
                self.data.clear();
            }
        }
        if within > self.data.len() {
            self.data.clear();
            self.pos = 0;
            self.astray = Some(offset);
        } else {
            self.pos = within;
        }
        Ok(())
    }

    fn next_block(&mut self) -> io::Result<Option<Block>> {
        if self.pool.is_some() && self.in_order >= WARM_UP {
            if let (Feed::Direct(_), Some(pool)) = (&self.feed, self.pool.clone()) {
                if let Feed::Direct(input) = std::mem::replace(&mut self.feed, Feed::Lost) {
                    let limit = 2 * pool.current_num_threads();
                    let blocks = Blocks {
                        input,
                        pool,
                        ended: false,
                    };
                    let ahead = Ahead::start(blocks, limit, self.by_caller);
                    self.feed = Feed::Ahead(ahead, Vec::new().into_iter());
                }
            }
        }
        self.in_order += 1;
        match &mut self.feed {
            Feed::Direct(input) => read_raw(input)?.map(|raw| inflate(&raw)).transpose(),
            Feed::Ahead(ahead, blocks) => loop {
                if let Some(block) = blocks.next() {
                    return block.map(Some);
                }
                match ahead.next()? {
                    Some(more) => *blocks = more.into_iter(),
                    None => return Ok(None),
                }
            },
            Feed::Lost => Err(io::Error::other("BGZF input was lost after a failure")),
        }
    }

    fn load(&mut self) -> io::Result<()> {
        if self.astray.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "no data at this BGZF offset",
            ));
        }
        if let Some((kind, reason)) = &self.failure {
            return Err(io::Error::new(*kind, reason.clone()));
        }
        self.data.clear();
        self.pos = 0;
        // At the end of the file the address stays before the end marker: it is
        // the last offset htslib writes to its indexes.
        loop {
            let block = match self.next_block() {
                Ok(Some(block)) => block,
                Ok(None) => {
                    if !self.ended && !self.warned {
                        self.warned = true;
                        let reason = "EOF marker is absent. The input may be truncated";
                        warning!("bgzf_read_block", "{reason}");
                    }
                    return Ok(());
                }
                Err(e) => {
                    if e.kind() == io::ErrorKind::InvalidData {
                        error!("bgzf_read_block", "{e} at offset {}", self.next);
                    }
                    self.failure = Some((e.kind(), e.to_string()));
                    self.spoiled.clone_from(&self.failure);
                    return Err(e);
                }
            };
            self.next = block.next;
            self.ended = block.data.is_empty();
            if !block.data.is_empty() {
                self.address = block.address;
                self.data = block.data;
                return Ok(());
            }
        }
    }

    /// Whether the file ends with the empty block. `None` if it cannot seek.
    pub fn ends_with_marker(&mut self) -> io::Result<Option<bool>> {
        let back = self.next;
        let input = self.direct()?;
        let mut end = [0u8; EOF_BLOCK.len()];
        let marked = match input.seek_to(SeekFrom::End(-(EOF_BLOCK.len() as i64))) {
            Err(e)
                if [io::ErrorKind::Unsupported, io::ErrorKind::NotSeekable].contains(&e.kind()) =>
            {
                return Ok(None)
            }
            Err(_) => false,
            Ok(_) => input.read_full(&mut end)? == end.len() && end == EOF_BLOCK,
        };
        input.seek_to(SeekFrom::Start(back))?;
        self.in_order = 0;
        self.warned |= !marked;
        Ok(Some(marked))
    }

    /// Bytes from an offset to the end of its block, if it is the current one.
    pub fn held(&self, offset: u64) -> Option<&[u8]> {
        let current = offset >> 16 == self.address && self.astray.is_none();
        let data = self.data.get((offset & 0xffff) as usize..)?;
        current.then_some(data)
    }

    /// Bytes that can be read without touching the source.
    pub fn buffered(&self) -> &[u8] {
        &self.data[self.pos..]
    }

    /// The compressed blocks after the current one.
    pub fn raw(&mut self) -> io::Result<&mut Input> {
        let next = self.next;
        let input = self.direct()?;
        if input.tell() != next {
            input.seek_to(SeekFrom::Start(next))?;
        }
        Ok(input)
    }
}

impl Read for BgzfReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let n = available.len().min(out.len());
        out[..n].copy_from_slice(&available[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for BgzfReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos == self.data.len() {
            self.load()?;
        }
        Ok(&self.data[self.pos..])
    }

    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.data.len());
        if self.pos == self.data.len() && !self.data.is_empty() {
            self.data.clear();
            self.pos = 0;
            self.address = self.next;
        }
    }
}

/// More threads than any computer uses, which would only take memory.
const MAX_THREADS: usize = 1024;

/// Threads to work with, unless one is enough or the system has no more.
pub(crate) fn pool(threads: usize) -> Option<Arc<rayon::ThreadPool>> {
    if threads < 2 {
        return None;
    }
    let builder = rayon::ThreadPoolBuilder::new().num_threads(threads.min(MAX_THREADS));
    builder.build().ok().map(Arc::new)
}

thread_local! {
    static DEFLATE: std::cell::RefCell<Option<(u32, Compress)>> =
        const { std::cell::RefCell::new(None) };
}

fn deflate(data: &[u8], level: u32) -> io::Result<Vec<u8>> {
    let mut out = vec![0; SCRATCH];
    out[..HEADER - 2].copy_from_slice(&EOF_BLOCK[..HEADER - 2]);
    let size = DEFLATE.with(|cell| {
        let mut slot = cell.borrow_mut();
        if slot.as_ref().map(|(l, _)| *l) != Some(level) {
            *slot = Some((level, Compress::new(Compression::new(level), false)));
        }
        let Some((_, state)) = slot.as_mut() else {
            return Err(io::Error::other("no compressor"));
        };
        state.reset();
        match state.compress(data, &mut out[HEADER..], FlushCompress::Finish) {
            Ok(Status::StreamEnd) => Ok(state.total_out() as usize),
            Ok(_) => Ok(usize::MAX),
            Err(e) => Err(io::Error::other(e)),
        }
    })?;
    let size = if size <= MAX_BLOCK - HEADER - TRAILER {
        size
    } else {
        // Data that does not compress is stored as it is.
        let n = u16::try_from(data.len()).map_err(|_| invalid("BGZF payload too large"))?;
        let body = &mut out[HEADER..];
        body[0] = 1;
        body[1..3].copy_from_slice(&n.to_le_bytes());
        body[3..5].copy_from_slice(&(!n).to_le_bytes());
        body[5..5 + data.len()].copy_from_slice(data);
        data.len() + 5
    };
    let mut crc = Crc::new();
    crc.update(data);
    let end = HEADER + size;
    out[end..end + 4].copy_from_slice(&crc.sum().to_le_bytes());
    out[end + 4..end + 8].copy_from_slice(&(data.len() as u32).to_le_bytes());
    let total = u16::try_from(end + TRAILER - 1).map_err(|_| invalid("BGZF block too large"))?;
    out[HEADER - 2..HEADER].copy_from_slice(&total.to_le_bytes());
    out.truncate(end + TRAILER);
    Ok(out)
}

pub struct BgzfWriter {
    out: Box<dyn Write + Send>,
    level: u32,
    pool: Option<Arc<rayon::ThreadPool>>,
    data: Vec<u8>,
    waiting: Vec<Vec<u8>>,
    address: u64,
    /// Compressed and plain addresses of the blocks, once they are wanted.
    starts: Option<Vec<(u64, u64)>>,
    plain: u64,
}

impl BgzfWriter {
    /// `level` is a zlib level; 6 is htslib's default.
    pub fn new(out: Box<dyn Write + Send>, level: u32, threads: usize) -> io::Result<Self> {
        Ok(Self {
            out,
            level: level.min(9),
            pool: pool(threads),
            data: Vec::with_capacity(MAX_PAYLOAD),
            waiting: Vec::new(),
            address: 0,
            starts: None,
            plain: 0,
        })
    }

    /// Remembers where the next blocks start.
    pub fn keep_starts(&mut self) {
        self.starts = Some(Vec::new());
    }

    /// Where the blocks started, but for the one being filled.
    pub fn starts(&self) -> &[(u64, u64)] {
        self.starts.as_deref().unwrap_or_default()
    }

    pub fn set_level(&mut self, level: u32) {
        self.level = level.min(9);
    }

    fn drain(&mut self) -> io::Result<()> {
        if self.waiting.is_empty() {
            return Ok(());
        }
        let level = self.level;
        let waiting = std::mem::take(&mut self.waiting);
        let blocks: Vec<io::Result<Vec<u8>>> = match &self.pool {
            Some(pool) => pool.install(|| waiting.par_iter().map(|d| deflate(d, level)).collect()),
            None => waiting.iter().map(|d| deflate(d, level)).collect(),
        };
        for (block, data) in blocks.into_iter().zip(&waiting) {
            let block = block?;
            self.out.write_all(&block)?;
            if let Some(starts) = &mut self.starts {
                starts.push((self.address, self.plain));
            }
            self.address += block.len() as u64;
            self.plain += data.len() as u64;
        }
        Ok(())
    }

    /// Ends the current block, so that the next byte starts a new one.
    pub fn end_block(&mut self) -> io::Result<()> {
        if !self.data.is_empty() {
            let data = std::mem::replace(&mut self.data, Vec::with_capacity(MAX_PAYLOAD));
            self.waiting.push(data);
        }
        if self.pool.is_none() || self.waiting.len() >= BATCH {
            self.drain()?;
        }
        Ok(())
    }

    /// Starts a new block unless `n` more bytes fit in the current one.
    pub fn reserve(&mut self, n: usize) -> io::Result<()> {
        if self.data.len() + n > MAX_PAYLOAD {
            self.end_block()?;
        }
        Ok(())
    }

    pub fn tell(&mut self) -> io::Result<u64> {
        self.drain()?;
        Ok((self.address << 16) | self.data.len() as u64)
    }

    /// Copies blocks that are already compressed.
    pub fn write_raw(&mut self, blocks: &[u8]) -> io::Result<()> {
        self.end_block()?;
        self.drain()?;
        self.out.write_all(blocks)?;
        self.address += blocks.len() as u64;
        Ok(())
    }

    /// Writes the last block and the end marker.
    pub fn finish(&mut self) -> io::Result<()> {
        self.flush()?;
        self.out.write_all(&EOF_BLOCK)?;
        self.out.flush()
    }
}

impl Write for BgzfWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let mut rest = data;
        while !rest.is_empty() {
            let n = rest.len().min(MAX_PAYLOAD - self.data.len());
            self.data.extend_from_slice(&rest[..n]);
            rest = &rest[n..];
            if self.data.len() == MAX_PAYLOAD {
                self.end_block()?;
            }
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.end_block()?;
        self.drain()?;
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{io::Cursor, sync::Mutex};

    #[derive(Clone, Default)]
    struct Shared(Arc<Mutex<Vec<u8>>>);

    impl Write for Shared {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            self.0
                .lock()
                .map_err(|_| io::ErrorKind::Other)?
                .extend(data);
            Ok(data.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn sample(n: usize) -> Vec<u8> {
        let mut x = 1u32;
        (0..n)
            .map(|i| {
                x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                if i % 200_000 < 100_000 {
                    b"ACGT"[(x >> 30) as usize]
                } else {
                    (x >> 24) as u8
                }
            })
            .collect()
    }

    #[test]
    fn data_and_offsets_do_not_depend_on_threads() -> io::Result<()> {
        let data = sample(9_000_000);
        for (level, threads) in [(6, 1), (6, 4), (0, 1), (1, 3)] {
            let out = Shared::default();
            let mut writer = BgzfWriter::new(Box::new(out.clone()), level, threads)?;
            writer.write_all(&data[..1000])?;
            let mark = writer.tell()?;
            writer.write_all(&data[1000..])?;
            writer.finish()?;
            let bytes = out.0.lock().map_err(|_| io::ErrorKind::Other)?.clone();
            assert!(bytes.ends_with(&EOF_BLOCK));
            for readers in [1, 4] {
                let input = Input::new(Box::new(Cursor::new(bytes.clone())));
                let mut reader = BgzfReader::new(input, readers);
                assert_eq!(reader.ends_with_marker()?, Some(true));
                let mut back = Vec::new();
                reader.read_to_end(&mut back)?;
                assert!(back == data);
                reader.seek(mark)?;
                assert_eq!(reader.tell(), mark);
                back.clear();
                reader.read_to_end(&mut back)?;
                assert!(back == data[1000..]);
            }
        }
        Ok(())
    }

    #[test]
    fn damage_is_reported() -> io::Result<()> {
        let out = Shared::default();
        let mut writer = BgzfWriter::new(Box::new(out.clone()), 6, 1)?;
        writer.write_all(&sample(100_000))?;
        writer.finish()?;
        let bytes = out.0.lock().map_err(|_| io::ErrorKind::Other)?.clone();
        let read = |bytes: Vec<u8>| {
            let mut reader = BgzfReader::new(Input::new(Box::new(Cursor::new(bytes))), 1);
            io::copy(&mut reader, &mut io::sink())
        };
        assert_eq!(read(bytes.clone())?, 100_000);
        assert!(read(bytes[..bytes.len() - 100].to_vec()).is_err());
        let mut flipped = bytes;
        flipped[5000] ^= 0xff;
        assert!(read(flipped).is_err());
        Ok(())
    }
}
