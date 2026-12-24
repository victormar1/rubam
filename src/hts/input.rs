//! Buffered input that can be peeked, whatever the bytes come from.

use std::io::{self, BufRead, Read, Seek, SeekFrom};

const CAPACITY: usize = 128 * 1024;
/// First read at a new place: most queries need little.
const FIRST: usize = 32 * 1024;

/// A source of bytes. Streams that cannot seek return an error from `seek`.
pub trait Source: Read + Seek + Send {}
impl<T: Read + Seek + Send> Source for T {}

/// Standard input, or any other reader without a position.
pub struct Unseekable<R>(pub R);

impl<R: Read> Read for Unseekable<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.0.read(buf)
    }
}

impl<R> Seek for Unseekable<R> {
    fn seek(&mut self, _: SeekFrom) -> io::Result<u64> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "stream is not seekable",
        ))
    }
}

pub struct Input {
    source: Box<dyn Source>,
    buf: Vec<u8>,
    pos: usize,
    len: usize,
    /// Position in the source of the first buffered byte.
    base: u64,
    /// Size of the next read, which grows as long as the source is read in order.
    step: usize,
    /// Whether no other thread than that of the caller may read the source.
    pub by_caller: bool,
}

impl Input {
    pub fn new(source: Box<dyn Source>) -> Self {
        Self {
            source,
            buf: vec![0; CAPACITY],
            pos: 0,
            len: 0,
            base: 0,
            step: FIRST,
            by_caller: false,
        }
    }

    pub fn open(path: &std::path::Path) -> io::Result<Self> {
        Ok(Self::new(Box::new(std::fs::File::open(path)?)))
    }

    fn read_source(&mut self) -> io::Result<usize> {
        let end = self.buf.len().min(self.len + self.step);
        self.step = CAPACITY.min(self.step * 2);
        loop {
            match self.source.read(&mut self.buf[self.len..end]) {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                other => return other,
            }
        }
    }

    /// Up to `n` bytes from the current position, without consuming them.
    pub fn peek(&mut self, n: usize) -> io::Result<&[u8]> {
        let n = n.min(self.buf.len());
        if self.len - self.pos < n {
            self.buf.copy_within(self.pos..self.len, 0);
            self.base += self.pos as u64;
            self.len -= self.pos;
            self.pos = 0;
            while self.len < n {
                match self.read_source()? {
                    0 => break,
                    got => self.len += got,
                }
            }
        }
        Ok(&self.buf[self.pos..self.len.min(self.pos + n)])
    }

    /// Bytes that can be read without touching the source.
    pub fn buffered(&self) -> &[u8] {
        &self.buf[self.pos..self.len]
    }

    /// Buffered bytes from an offset of the source, if it is in the buffer.
    pub fn held(&self, offset: u64) -> Option<&[u8]> {
        let start = usize::try_from(offset.checked_sub(self.base)?).ok()?;
        self.buf[..self.len].get(start..)
    }

    pub fn tell(&self) -> u64 {
        self.base + self.pos as u64
    }

    pub fn seek_to(&mut self, target: SeekFrom) -> io::Result<u64> {
        let absolute = match target {
            SeekFrom::Start(n) => Some(n),
            SeekFrom::Current(d) => Some(self.tell().checked_add_signed(d).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "seek before start of file")
            })?),
            SeekFrom::End(_) => None,
        };
        if let Some(n) = absolute {
            if n >= self.base && n <= self.base + self.len as u64 {
                self.pos = (n - self.base) as usize;
                return Ok(n);
            }
        }
        let n = self.source.seek(absolute.map_or(target, SeekFrom::Start))?;
        self.base = n;
        self.pos = 0;
        self.len = 0;
        self.step = FIRST;
        Ok(n)
    }

    pub fn seekable(&mut self) -> bool {
        self.source.stream_position().is_ok()
    }

    /// Reads until `out` is full or the input ends, and returns the size read.
    pub fn read_full(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let mut done = 0;
        while done < out.len() {
            match self.read(&mut out[done..]) {
                Ok(0) => break,
                Ok(n) => done += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        Ok(done)
    }
}

impl Read for Input {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.pos == self.len && out.len() >= self.buf.len() {
            let n = self.source.read(out)?;
            self.base += self.len as u64 + n as u64;
            self.pos = 0;
            self.len = 0;
            return Ok(n);
        }
        let available = self.fill_buf()?;
        let n = available.len().min(out.len());
        out[..n].copy_from_slice(&available[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for Input {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos == self.len {
            self.base += self.len as u64;
            self.pos = 0;
            self.len = 0;
            self.len = self.read_source()?;
        }
        Ok(&self.buf[self.pos..self.len])
    }

    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.len);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn positions_survive_peeks_and_seeks() -> io::Result<()> {
        let data: Vec<u8> = (0..300_000u32).map(|i| i as u8).collect();
        let mut input = Input::new(Box::new(Cursor::new(data.clone())));
        assert_eq!(input.peek(4)?, &data[..4]);
        assert_eq!(input.tell(), 0);
        let mut out = vec![0; 200_001];
        assert_eq!(input.read_full(&mut out)?, 200_001);
        assert_eq!(out, data[..200_001]);
        assert_eq!(input.tell(), 200_001);
        assert_eq!(input.peek(1024)?, &data[200_001..201_025]);
        input.seek_to(SeekFrom::Current(-1))?;
        assert_eq!(input.peek(1)?, &data[200_000..200_001]);
        assert_eq!(input.seek_to(SeekFrom::End(-2))?, 299_998);
        assert_eq!(input.read_full(&mut out)?, 2);
        assert_eq!(input.tell(), 300_000);
        Ok(())
    }
}
