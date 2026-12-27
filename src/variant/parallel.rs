//! Ordered variant decoding with bounded read-ahead. Indexed BCF streams are
//! partitioned at contig offsets, never at POS (which would repeat long SVs).
use super::{Source, VariantStream};
use noodles::{
    bcf,
    csi::{self, binning_index::ReferenceSequence},
    vcf,
};
use rayon::prelude::*;
use std::{
    collections::VecDeque,
    io,
    path::Path,
    sync::{
        mpsc::{sync_channel, Receiver},
        Arc,
    },
};
use vcf::variant::RecordBuf;

type Row = io::Result<(u64, RecordBuf)>;
pub(super) type Batch = Vec<Row>;
const MAX_BATCH: usize = 64;

// The count is a read-ahead budget, not an RSS estimate. Always allow a
// single record, even when it contains more than the entire sample budget.
pub(super) fn row_budget(samples: usize) -> usize {
    (131_072 / samples.max(1)).max(1)
}

fn shard_batch(rows: usize, active: usize) -> usize {
    // At most two queued batches, one being filled, one being consumed
    // and one in the recycle channel per active shard. If even one row
    // per batch would exceed the budget, use the shared BCF reader.
    (rows / active / 5).min(MAX_BATCH)
}
// Hand finished records back to the decoding thread. Cross-thread frees
// of thousands of FORMAT/INFO allocations otherwise dominate iteration.
pub(super) type Recycle = std::sync::mpsc::SyncSender<RecordBuf>;

struct Shard {
    rx: Receiver<Batch>,
    recycle: Recycle,
    handle: std::thread::JoinHandle<io::Result<()>>,
}

impl Shard {
    fn finish(self) -> io::Result<()> {
        drop(self.rx);
        self.handle
            .join()
            .map_err(|_| io::Error::other("variant worker failed"))?
    }
}

// Compare open handles rather than rechecking the path. A replacement can
// preserve the header, file size, mtime and even the CSI offsets.
#[cfg(unix)]
type FileId = (u64, u64);
#[cfg(not(unix))]
type FileId = same_file::Handle;

fn bcf_identity(source: &Source) -> io::Result<FileId> {
    let Source::Bcf(reader) = source else {
        return Err(io::Error::other("expected a BCF stream"));
    };
    let file = reader.get_ref().get_ref();
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let metadata = file.metadata()?;
        Ok((metadata.dev(), metadata.ino()))
    }
    #[cfg(not(unix))]
    same_file::Handle::from_file(file.try_clone()?)
}

struct Shards {
    path: String,
    identity: Arc<FileId>,
    batch_size: usize,
    ranges: VecDeque<(u64, Option<u64>)>,
    active: VecDeque<Shard>,
    header: Arc<vcf::Header>,
}
impl Drop for Shards {
    fn drop(&mut self) {
        for shard in self.active.drain(..) {
            let _ = shard.finish();
        }
    }
}

// tell() on the previous row can point to an empty BGZF block. A CSI
// may instead name the next nonempty block, for example after concatenation.
// Look ahead without consuming a record or changing the delivered cursor.
fn at_shard_end(reader: &mut Source, cursor: u64, stop: u64) -> io::Result<bool> {
    let mut pos = cursor;
    if pos < stop && pos & 0xffff == 0 {
        let Source::Bcf(bcf) = reader else {
            return Err(io::Error::other("expected a BCF stream"));
        };
        if io::BufRead::fill_buf(bcf.get_mut())?.is_empty() {
            return Err(io::Error::other("premature EOF before indexed contig"));
        }
        pos = reader.tell()?;
    }
    if pos > stop {
        // The index can also name an earlier empty block in the same gap.
        reader.seek(stop)?;
        if reader.tell()? != pos {
            return Err(io::Error::other("index boundary is not a record boundary"));
        }
    }
    Ok(pos >= stop)
}

impl Shards {
    fn schedule(&mut self) -> io::Result<()> {
        let Some((start, end)) = self.ranges.pop_front() else {
            return Ok(());
        };
        let path = self.path.clone();
        let identity = self.identity.clone();
        let header = self.header.clone();
        let size = self.batch_size;
        let (tx, rx) = sync_channel(2);
        let (recycle, returned) = sync_channel::<RecordBuf>(size);
        let handle = std::thread::Builder::new().spawn(move || {
            let (mut reader, source, _) = Source::open(&path)?;
            if bcf_identity(&reader)? != *identity {
                return Err(io::Error::other("BCF file changed during parallel read"));
            }
            if reader.record_types(source) != *header {
                return Err(io::Error::other(
                    "variant header changed during parallel read",
                ));
            }
            reader.seek(start)?;
            let mut cursor = reader.tell()?;
            let mut batch = Vec::with_capacity(size);
            loop {
                if let Some(stop) = end {
                    match at_shard_end(&mut reader, cursor, stop) {
                        Ok(true) => break,
                        Ok(false) => {}
                        Err(e) => {
                            batch.push(Err(e));
                            break;
                        }
                    }
                }
                let mut record = returned.try_recv().unwrap_or_default();
                match reader.read(&header, &mut record) {
                    Err(e) => {
                        batch.push(Err(e));
                        break;
                    }
                    Ok(0) => {
                        if end.is_some() {
                            batch
                                .push(Err(io::Error::other("premature EOF before indexed contig")));
                        }
                        break;
                    }
                    Ok(_) => {}
                }
                cursor = match reader.tell() {
                    Ok(end) => end,
                    Err(e) => {
                        batch.push(Err(e));
                        break;
                    }
                };
                if let Some(stop) = end.filter(|&stop| cursor > stop) {
                    // BGZF may represent the end of one block as the start
                    // of the next. Accept that alias only at this exact row.
                    match reader.seek(stop).and_then(|_| reader.tell()) {
                        Ok(pos) if pos == cursor => batch.push(Ok((cursor, record))),
                        Ok(_) => batch.push(Err(io::Error::other(
                            "index boundary is not a record boundary",
                        ))),
                        Err(e) => batch.push(Err(e)),
                    }
                    break;
                }
                batch.push(Ok((cursor, record)));
                if batch.len() == size {
                    if tx.send(batch).is_err() {
                        return Ok(());
                    }
                    batch = Vec::with_capacity(size);
                }
            }
            if !batch.is_empty() {
                let _ = tx.send(batch);
            }
            Ok(())
        })?;
        self.active.push_back(Shard {
            rx,
            handle,
            recycle,
        });
        Ok(())
    }

    fn batch(&mut self) -> io::Result<Batch> {
        while let Some(first) = self.active.front() {
            if let Ok(rows) = first.rx.recv() {
                return Ok(rows);
            }
            if let Some(done) = self.active.pop_front() {
                done.finish()?;
            }
            self.schedule()?;
        }
        Ok(vec![])
    }
}

enum Engine {
    Text(super::text::Text),
    Contigs(Shards),
    Records(rayon::ThreadPool),
}

pub(super) struct Parallel {
    engine: Engine,
    rows: std::vec::IntoIter<Row>,
    done: bool,
}

fn boundaries(path: &str, start: u64) -> io::Result<Vec<u64>> {
    let mut offsets = vec![start];
    if !Path::new(&format!("{path}.csi")).try_exists()? {
        return Ok(offsets);
    }
    let index = csi::fs::read(format!("{path}.csi"))?;
    for entry in index.reference_sequences() {
        if let Some(m) = entry.metadata() {
            let offset = u64::from(m.start_position());
            if offset > start {
                offsets.push(offset)
            }
        }
    }
    offsets.sort_unstable();
    offsets.dedup();
    Ok(offsets)
}

impl Parallel {
    pub(super) fn new(path: &str, stream: &mut VariantStream, threads: usize) -> io::Result<Self> {
        let cursor = stream.reader.tell()?;
        if !matches!(stream.reader, Source::Bcf(_)) {
            return Ok(Self {
                engine: Engine::Text(super::text::Text::new(
                    stream.source.clone(),
                    threads,
                    cursor,
                )?),
                rows: Vec::new().into_iter(),
                done: false,
            });
        }
        // A damaged index cannot block a sequential read.
        let starts = boundaries(path, cursor).unwrap_or_else(|_| vec![cursor]);
        let rows = row_budget(stream.source.sample_names().len());
        let active = threads.min(starts.len());
        let batch_size = shard_batch(rows, active);
        let engine = if active > 1 && batch_size != 0 {
            let mut shards = Shards {
                path: path.into(),
                batch_size,
                identity: Arc::new(bcf_identity(&stream.reader)?),
                header: stream.source.clone(),
                active: VecDeque::new(),
                ranges: starts
                    .iter()
                    .enumerate()
                    .map(|(i, &s)| (s, starts.get(i + 1).copied()))
                    .collect(),
            };
            for _ in 0..active {
                shards.schedule()?;
            }
            Engine::Contigs(shards)
        } else {
            Engine::Records(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads.min(rows))
                    .build()
                    .map_err(io::Error::other)?,
            )
        };
        Ok(Self {
            engine,
            rows: Vec::new().into_iter(),
            done: false,
        })
    }

    // Also guard the blocking worker boundary for forks outside Python.
    pub(super) fn needs_batch(&self) -> bool {
        self.rows.len() == 0
    }

    pub(super) fn recycler(&self) -> Option<Recycle> {
        match &self.engine {
            Engine::Contigs(shards) => shards.active.front().map(|shard| shard.recycle.clone()),
            Engine::Records(_) => None,
            Engine::Text(t) => t.recycler(),
        }
    }

    pub(super) fn next(
        &mut self,
        py: pyo3::Python<'_>,
        reader: &mut Source,
        source: &vcf::Header,
    ) -> io::Result<Option<(u64, RecordBuf)>> {
        if self.done {
            return Ok(None);
        }
        self.done = true; // terminate after a failed worker rather than skipping a shard
        if self.rows.len() == 0 {
            let engine = &mut self.engine;
            self.rows = py
                .detach(|| match engine {
                    Engine::Contigs(s) => s.batch(),
                    Engine::Text(t) => t.batch(reader),
                    Engine::Records(pool) => decode_batch(pool, reader, source),
                })?
                .into_iter();
        }
        let Some((cursor, record)) = self.rows.next().transpose()? else {
            return Ok(None);
        };
        self.done = false;
        Ok(Some((cursor, record)))
    }
}

// Single-contig and unindexed BCF. Frame binary records before parsing.
fn decode_batch(
    pool: &rayon::ThreadPool,
    reader: &mut Source,
    header: &vcf::Header,
) -> io::Result<Batch> {
    let Source::Bcf(r) = reader else {
        return Err(io::Error::other("expected a BCF stream"));
    };
    let size = row_budget(header.sample_names().len()).min(MAX_BATCH);
    let mut raw = Vec::with_capacity(size);
    let mut error = None;
    for _ in 0..size {
        let mut record = bcf::Record::default();
        match r.read_record(&mut record) {
            Ok(0) => break,
            Ok(_) => {}
            Err(e) => {
                error = Some(e);
                break;
            }
        }
        raw.push((u64::from(r.get_ref().virtual_position()), record));
    }
    let mut rows: Batch = pool.install(|| {
        raw.into_par_iter()
            .map(|(offset, record)| {
                RecordBuf::try_from_variant_record(header, &record).map(|r| (offset, r))
            })
            .collect()
    });
    if let Some(e) = error {
        rows.push(Err(e));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_ahead_respects_cohort_width() {
        for width in [0, 1, 512, 2048, 2100, 16_385, 100_000, 131_073, usize::MAX] {
            let rows = row_budget(width);
            assert!(rows > 0);
            for workers in 1..=64 {
                let size = shard_batch(rows, workers);
                assert!(5 * size * workers <= rows);
            }
        }
        assert_eq!(shard_batch(row_budget(1), 8), 64);
        assert_eq!(shard_batch(row_budget(100_000), 8), 0);
        assert_eq!(row_budget(100_000), 1);
    }
}
