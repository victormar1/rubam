//! Frame complete VCF lines once, then decode independent blocks in order.
//! A contig may span any number of blocks. No index or per-worker file open.
use super::{
    parallel::{Batch, Recycle},
    Percent, Source,
};
use noodles::vcf;
use std::{
    collections::VecDeque,
    io::{self, BufRead},
    sync::{
        mpsc::{sync_channel, Receiver, SyncSender},
        Arc,
    },
    thread,
};
use vcf::variant::RecordBuf;

struct Block {
    bytes: Vec<u8>,
    ends: Vec<u64>,
}

struct Worker {
    input: Option<SyncSender<Block>>,
    output: Receiver<(Batch, Vec<u8>)>,
    buffer: Vec<u8>,
    recycle: Recycle,
    handle: Option<thread::JoinHandle<()>>,
}

impl Drop for Worker {
    fn drop(&mut self) {
        self.input.take();
        // One outstanding block, and always room for its reply.
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

impl Worker {
    fn new(header: Arc<vcf::Header>, size: usize) -> io::Result<Self> {
        let (input, blocks) = sync_channel::<Block>(1);
        let (results, output) = sync_channel(1);
        let (recycle, returned) = sync_channel::<RecordBuf>(size + 1);
        let handle = thread::Builder::new().spawn(move || {
            while let Ok(block) = blocks.recv() {
                let mut parser = vcf::io::Reader::new(Percent::new(&block.bytes[..]));
                let mut batch = Vec::with_capacity(block.ends.len());
                for end in block.ends {
                    let mut record = returned.try_recv().unwrap_or_default();
                    match parser.read_record_buf(&header, &mut record) {
                        Ok(0) => {
                            batch.push(Err(io::Error::from(io::ErrorKind::UnexpectedEof)));
                            break;
                        }
                        Ok(_) => batch.push(Ok((end, record))),
                        Err(e) => {
                            batch.push(Err(e));
                            break;
                        }
                    }
                }
                if results.send((batch, block.bytes)).is_err() {
                    break;
                }
            }
        })?;
        Ok(Self {
            input: Some(input),
            output,
            buffer: Vec::new(),
            recycle,
            handle: Some(handle),
        })
    }
}

pub(super) struct Text {
    idle: Vec<Worker>,
    pending: VecDeque<Worker>,
    current: Option<Worker>,
    size: usize,
    first: bool,
    offset: u64,
    eof: bool,
    error: Option<io::Error>,
}

// One or two rows per block makes handing records between threads more
// expensive than decoding them on wide VCFs. Keep at least four together
// when possible. Bound total read-ahead by sample count as well as bytes:
// a short GT string expands into several allocations per sample.
fn layout(samples: usize, threads: usize) -> (usize, usize) {
    let width = samples.max(1);
    let rows = super::parallel::row_budget(samples);
    let size = (2048 / width).clamp(4, 256).min(rows);
    (size, threads.min(rows / size))
}

impl Text {
    pub(super) fn new(header: Arc<vcf::Header>, threads: usize, offset: u64) -> io::Result<Self> {
        let (size, threads) = layout(header.sample_names().len(), threads);
        let idle = (0..threads)
            .map(|_| Worker::new(header.clone(), size))
            .collect::<io::Result<Vec<_>>>()?;
        Ok(Self {
            idle,
            pending: VecDeque::new(),
            current: None,
            size,
            first: true,
            offset,
            eof: false,
            error: None,
        })
    }

    pub(super) fn recycler(&self) -> Option<Recycle> {
        self.current.as_ref().map(|w| w.recycle.clone())
    }

    fn frame(&mut self, source: &mut Source, mut bytes: Vec<u8>, limit: usize) -> Block {
        bytes.clear();
        let mut ends = Vec::with_capacity(limit);
        while ends.len() < limit && bytes.len() < 1024 * 1024 {
            let before = bytes.len();
            let result = match source {
                Source::Bgzf(r) => {
                    let input = r.get_mut().get_mut();
                    input
                        .read_until(b'\n', &mut bytes)
                        .map(|n| (n, u64::from(input.virtual_position())))
                }
                Source::Gzip(r) => r
                    .get_mut()
                    .get_mut()
                    .read_until(b'\n', &mut bytes)
                    .map(|n| (n, self.offset + n as u64)),
                Source::Plain(r) => r
                    .get_mut()
                    .get_mut()
                    .read_until(b'\n', &mut bytes)
                    .map(|n| (n, self.offset + n as u64)),
                Source::Bcf(_) => Err(io::Error::other("expected a text VCF stream")),
            };
            match result {
                Ok((0, _)) => {
                    self.eof = true;
                    break;
                }
                Ok((_, end)) => {
                    ends.push(end);
                    self.offset = end;
                }
                Err(e) => {
                    // Preserve just the complete lines preceding a failed read.
                    bytes.truncate(before);
                    self.error = Some(e);
                    self.eof = true;
                    break;
                }
            }
        }
        Block { bytes, ends }
    }

    pub(super) fn batch(&mut self, source: &mut Source) -> io::Result<Batch> {
        if let Some(w) = self.current.take() {
            self.idle.push(w);
        }
        let failed = || io::Error::other("VCF worker stopped unexpectedly");
        // Deliver the first record without waiting for all workers to
        // fill their batches. A one-record preview needs no read-ahead.
        let first = std::mem::take(&mut self.first);
        let limit = if first { 1 } else { self.size };
        while !self.eof {
            let Some(mut w) = self.idle.pop() else {
                break;
            };
            let block = self.frame(source, std::mem::take(&mut w.buffer), limit);
            if block.ends.is_empty() {
                break;
            }
            w.input
                .as_ref()
                .ok_or_else(failed)?
                .send(block)
                .map_err(|_| failed())?;
            self.pending.push_back(w);
            if first {
                break;
            }
        }
        let Some(mut w) = self.pending.pop_front() else {
            return self.error.take().map_or_else(|| Ok(Vec::new()), Err);
        };
        let (batch, bytes) = w.output.recv().map_err(|_| failed())?;
        // Return the allocation to its producer. Do not retain oversized lines.
        if bytes.capacity() <= 2 * 1024 * 1024 {
            w.buffer = bytes;
        }
        self.current = Some(w);
        Ok(batch)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_text_layout_always_makes_progress() {
        assert_eq!(layout(0, 8), (256, 8));
        assert_eq!(layout(2100, 8), (4, 8));
        for n in [1, 2048, 2100, 16_384, 16_385, 100_000, 131_073, usize::MAX] {
            for threads in 1..=64 {
                let (size, workers) = layout(n, threads);
                assert!((1..=threads).contains(&workers));
                assert!((1..=256).contains(&size));
                assert!(size * workers <= crate::variant::parallel::row_budget(n));
            }
        }
    }
}
