//! One reader and one writer for plain, gzip and BGZF files.

use super::{
    bgzf::{BgzfReader, BgzfWriter},
    format::{self, Compression, Format},
    input::Input,
};
use std::{
    io::{self, BufRead, BufReader, Read, SeekFrom, Write},
    sync::Arc,
};

/// A gzip file that is not in blocks.
pub struct GzipReader {
    data: BufReader<flate2::read::MultiGzDecoder<Input>>,
    /// The last error, for the closing of the file.
    failure: Option<io::Error>,
}

impl GzipReader {
    fn new(input: Input) -> Self {
        let decoder = flate2::read::MultiGzDecoder::new(input);
        Self {
            data: BufReader::with_capacity(128 * 1024, decoder),
            failure: None,
        }
    }

    fn input(&self) -> &Input {
        self.data.get_ref().get_ref()
    }

    /// The decoder says that bad data is a wrong argument.
    fn fail(&mut self, error: io::Error) -> io::Error {
        let error = match error.kind() {
            io::ErrorKind::InvalidInput => {
                io::Error::new(io::ErrorKind::InvalidData, error.to_string())
            }
            _ => error,
        };
        self.failure = Some(copy(&error));
        error
    }

    /// Fails if some data could not be read, unless the caller made the failure.
    fn stop(&mut self) -> io::Result<()> {
        match self.failure.take() {
            Some(failure) if !self.input().by_caller => Err(failure),
            _ => Ok(()),
        }
    }
}

pub enum HtsReader {
    Plain(Input),
    Gzip(Box<GzipReader>, u64),
    Bgzf(Box<BgzfReader>),
}

impl HtsReader {
    /// Detects the format of the input, then reads its decompressed content.
    pub fn new(mut input: Input, name: Option<&str>, threads: usize) -> io::Result<(Self, Format)> {
        let format = format::detect(&mut input, name)?;
        if let Compression::Bzip2 | Compression::Razf | Compression::Xz | Compression::Zstd =
            format.compression
        {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("{} is not supported", format.description()),
            ));
        }
        Ok((
            Self::decompress(input, format.compression, threads)?,
            format,
        ))
    }

    /// Reads the content of BGZF and gzip files, and any other file as it is.
    pub fn decompress(input: Input, compression: Compression, threads: usize) -> io::Result<Self> {
        Ok(match compression {
            Compression::Bgzf => Self::Bgzf(Box::new(BgzfReader::new(input, threads))),
            Compression::Gzip => Self::Gzip(Box::new(GzipReader::new(input)), 0),
            _ => Self::Plain(input),
        })
    }

    pub fn open(path: &std::path::Path, threads: usize) -> io::Result<(Self, Format)> {
        Self::new(Input::open(path)?, path.to_str(), threads)
    }

    /// Virtual offset in a BGZF file, plain offset otherwise.
    pub fn tell(&self) -> u64 {
        match self {
            Self::Plain(input) => input.tell(),
            Self::Gzip(_, offset) => *offset,
            Self::Bgzf(reader) => reader.tell(),
        }
    }

    pub fn seek(&mut self, offset: u64) -> io::Result<()> {
        match self {
            Self::Plain(input) => input.seek_to(SeekFrom::Start(offset)).map(drop),
            Self::Bgzf(reader) => reader.seek(offset),
            Self::Gzip(..) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "gzip files cannot seek",
            )),
        }
    }

    pub fn seekable(&mut self) -> bool {
        match self {
            Self::Plain(input) => input.seekable(),
            Self::Gzip(reader, _) => reader.data.get_mut().get_mut().seekable(),
            Self::Bgzf(reader) => reader.seekable(),
        }
    }

    /// Whether no other thread than that of the caller may read the file.
    pub fn by_caller(&self) -> bool {
        match self {
            Self::Plain(input) => input.by_caller,
            Self::Gzip(reader, _) => reader.input().by_caller,
            Self::Bgzf(reader) => reader.by_caller(),
        }
    }

    /// Waits until no thread reads the file, unless it is a pipe: it may never
    /// have more to say.
    pub fn stop(&mut self) -> io::Result<()> {
        match self {
            Self::Bgzf(reader) => reader.stop(),
            Self::Gzip(reader, _) => reader.stop(),
            Self::Plain(_) => Ok(()),
        }
    }

    /// The threads which decompress the file.
    pub fn pool(&self) -> Option<&Arc<rayon::ThreadPool>> {
        match self {
            Self::Bgzf(reader) => reader.pool(),
            _ => None,
        }
    }

    /// Bytes from an offset, if they are in memory. The position does not move.
    pub fn held(&self, offset: u64) -> Option<&[u8]> {
        match self {
            Self::Plain(input) => input.held(offset),
            Self::Bgzf(reader) => reader.held(offset),
            Self::Gzip(..) => None,
        }
    }

    /// Bytes available without any input or decompression.
    pub fn buffered(&self) -> &[u8] {
        match self {
            Self::Bgzf(reader) => reader.buffered(),
            Self::Gzip(reader, _) => reader.data.buffer(),
            Self::Plain(input) => input.buffered(),
        }
    }

    /// Reads until `out` is full or the file ends, and returns the size read.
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

    /// Replaces `line` with the next one, without its end. False at the end.
    pub fn line(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        if self.read_until(b'\n', line)? == 0 {
            return Ok(false);
        }
        let ended = line.last() == Some(&b'\n');
        if ended {
            line.pop();
        }
        // htslib has two functions for lines, that differ on the last one.
        if line.last() == Some(&b'\r') && (ended || !matches!(self, Self::Plain(_))) {
            line.pop();
        }
        Ok(true)
    }
}

impl Read for HtsReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Plain(input) => input.read(out),
            Self::Bgzf(reader) => reader.read(out),
            Self::Gzip(reader, offset) => {
                let n = reader.data.read(out).map_err(|e| reader.fail(e))?;
                *offset += n as u64;
                Ok(n)
            }
        }
    }
}

impl BufRead for HtsReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::Plain(input) => input.fill_buf(),
            Self::Bgzf(reader) => reader.fill_buf(),
            Self::Gzip(reader, _) => {
                // Not in one call, whose result would keep the reader.
                if let Err(error) = reader.data.fill_buf() {
                    return Err(reader.fail(error));
                }
                Ok(reader.data.buffer())
            }
        }
    }

    fn consume(&mut self, n: usize) {
        match self {
            Self::Plain(input) => input.consume(n),
            Self::Bgzf(reader) => reader.consume(n),
            Self::Gzip(reader, offset) => {
                *offset += n as u64;
                reader.data.consume(n);
            }
        }
    }
}

type Out = Box<dyn Write + Send>;

/// Fails for good once a write has failed. What follows a hole in a file is of no
/// use, and the caller is told again when it closes the file.
pub struct Unbroken {
    out: Out,
    failure: Option<io::Error>,
}

impl Unbroken {
    fn new(out: Out) -> Self {
        Self { out, failure: None }
    }

    fn run<T>(&mut self, write: impl FnOnce(&mut Out) -> io::Result<T>) -> io::Result<T> {
        if let Some(failure) = &self.failure {
            return Err(copy(failure));
        }
        write(&mut self.out).inspect_err(|error| {
            if error.kind() != io::ErrorKind::Interrupted {
                self.failure = Some(copy(error));
            }
        })
    }
}

fn copy(error: &io::Error) -> io::Error {
    match error.raw_os_error() {
        Some(code) => io::Error::from_raw_os_error(code),
        None => io::Error::new(error.kind(), error.to_string()),
    }
}

impl Write for Unbroken {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.run(|out| match out.write(data)? {
            0 if !data.is_empty() => Err(io::ErrorKind::WriteZero.into()),
            n => Ok(n),
        })
    }

    fn flush(&mut self) -> io::Result<()> {
        self.run(|out| out.flush())
    }
}

pub enum HtsWriter {
    Plain(io::BufWriter<Unbroken>, u64),
    Gzip(Box<flate2::write::GzEncoder<io::BufWriter<Unbroken>>>, u64),
    Bgzf(Box<BgzfWriter>),
}

impl HtsWriter {
    pub fn plain(out: Out) -> Self {
        Self::Plain(
            io::BufWriter::with_capacity(64 * 1024, Unbroken::new(out)),
            0,
        )
    }

    pub fn gzip(out: Out, level: u32) -> Self {
        let encoder = flate2::write::GzEncoder::new(
            io::BufWriter::with_capacity(64 * 1024, Unbroken::new(out)),
            flate2::Compression::new(level.min(9)),
        );
        Self::Gzip(Box::new(encoder), 0)
    }

    pub fn bgzf(out: Out, level: u32, threads: usize) -> io::Result<Self> {
        let out = Box::new(Unbroken::new(out));
        Ok(Self::Bgzf(Box::new(BgzfWriter::new(out, level, threads)?)))
    }

    /// Virtual offset in a BGZF file, offset in the content otherwise.
    pub fn tell(&mut self) -> io::Result<u64> {
        match self {
            Self::Plain(_, offset) | Self::Gzip(_, offset) => Ok(*offset),
            Self::Bgzf(writer) => writer.tell(),
        }
    }

    /// Changes the compression of the next BGZF blocks.
    pub fn set_level(&mut self, level: u32) {
        if let Self::Bgzf(writer) = self {
            writer.set_level(level);
        }
    }

    /// Keeps the next `n` bytes in one BGZF block when they fit.
    pub fn reserve(&mut self, n: usize) -> io::Result<()> {
        match self {
            Self::Bgzf(writer) => writer.reserve(n),
            _ => Ok(()),
        }
    }

    /// Writes everything, with the end marker of the format.
    pub fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(out, _) => out.flush(),
            Self::Gzip(encoder, _) => {
                encoder.try_finish()?;
                encoder.get_mut().flush()
            }
            Self::Bgzf(writer) => writer.finish(),
        }
    }
}

impl Write for HtsWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(out, offset) => {
                out.write_all(data)?;
                *offset += data.len() as u64;
                Ok(data.len())
            }
            Self::Gzip(encoder, offset) => {
                encoder.write_all(data)?;
                *offset += data.len() as u64;
                Ok(data.len())
            }
            Self::Bgzf(writer) => writer.write(data),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(out, _) => out.flush(),
            Self::Gzip(encoder, _) => encoder.flush(),
            Self::Bgzf(writer) => writer.flush(),
        }
    }
}
