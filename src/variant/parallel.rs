//! Ordered variant decoding with bounded read-ahead. Indexed streams are
//! partitioned at contig offsets, never at POS (which would repeat long SVs).
use super::{Source, VariantStream};
use noodles::{
    bcf,
    csi::{self, BinningIndex},
    tabix, vcf,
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
type Batch = Vec<Row>;
const BATCH: usize = 64;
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

struct Shards {
    path: String,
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

impl Shards {
    fn schedule(&mut self) -> io::Result<()> {
        let Some((start, end)) = self.ranges.pop_front() else {
            return Ok(());
        };
        let path = self.path.clone();
        let header = self.header.clone();
        let (tx, rx) = sync_channel(2);
        let (recycle, returned) = sync_channel::<RecordBuf>(2 * BATCH);
        let handle = std::thread::Builder::new().spawn(move || {
            let (mut reader, source) = Source::open(&path)?;
            let source = if matches!(reader, Source::Bcf(_)) {
                source
            } else {
                crate::tools::bcftools::vcf_read_header(source)
            };
            if source != *header {
                return Err(io::Error::other(
                    "variant header changed during parallel read",
                ));
            }
            reader.seek(start)?;
            let mut cursor = start;
            let mut batch = Vec::with_capacity(BATCH);
            loop {
                if Some(cursor) == end {
                    break;
                }
                let mut record = returned.try_recv().unwrap_or_default();
                if reader.read(&header, &mut record)? == 0 {
                    if end.is_some() {
                        return Err(io::Error::other("premature EOF before indexed contig"));
                    }
                    break;
                }
                cursor = reader.tell()?;
                if end.is_some_and(|stop| cursor > stop) {
                    return Err(io::Error::other("index boundary is not a record boundary"));
                }
                batch.push(Ok((cursor, record)));
                if batch.len() == BATCH {
                    if tx.send(batch).is_err() {
                        return Ok(());
                    }
                    batch = Vec::with_capacity(BATCH);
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
    Contigs(Shards),
    Records(rayon::ThreadPool),
}

pub(super) struct Parallel {
    engine: Engine,
    rows: std::vec::IntoIter<Row>,
    pub(super) cursor: u64,
    done: bool,
}

fn boundaries(path: &str, start: u64) -> io::Result<Vec<u64>> {
    let mut offsets = vec![start];
    let index: Box<dyn BinningIndex> = if Path::new(&format!("{path}.csi")).try_exists()? {
        Box::new(csi::fs::read(format!("{path}.csi"))?)
    } else if Path::new(&format!("{path}.tbi")).try_exists()? {
        Box::new(tabix::fs::read(format!("{path}.tbi"))?)
    } else {
        return Ok(offsets);
    };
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
        let starts = if matches!(stream.reader, Source::Plain(_)) {
            vec![cursor]
        } else {
            // The index is only an optimization for a sequential scan.
            // A damaged or unreadable sidecar must not block reading the
            // stream. Indexed fetch() still requires a valid sidecar.
            boundaries(path, cursor).unwrap_or_else(|_| vec![cursor])
        };
        let engine = if starts.len() > 1 {
            let mut shards = Shards {
                path: path.into(),
                header: Arc::new(stream.source.clone()),
                active: VecDeque::new(),
                ranges: starts
                    .iter()
                    .enumerate()
                    .map(|(i, &s)| (s, starts.get(i + 1).copied()))
                    .collect(),
            };
            for _ in 0..threads.min(starts.len()) {
                shards.schedule()?;
            }
            Engine::Contigs(shards)
        } else {
            Engine::Records(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(io::Error::other)?,
            )
        };
        Ok(Self {
            engine,
            rows: Vec::new().into_iter(),
            cursor,
            done: false,
        })
    }

    pub(super) fn recycler(&self) -> Option<Recycle> {
        match &self.engine {
            Engine::Contigs(shards) => shards.active.front().map(|shard| shard.recycle.clone()),
            Engine::Records(_) => None,
        }
    }

    pub(super) fn next(
        &mut self,
        reader: &mut Source,
        source: &vcf::Header,
    ) -> io::Result<Option<RecordBuf>> {
        if self.done {
            return Ok(None);
        }
        self.done = true; // terminate after a failed worker rather than skipping a shard
        if self.rows.len() == 0 {
            self.rows = match &mut self.engine {
                Engine::Contigs(s) => s.batch()?,
                Engine::Records(pool) => decode_batch(pool, reader, source)?,
            }
            .into_iter();
        }
        let Some((cursor, record)) = self.rows.next().transpose()? else {
            return Ok(None);
        };
        self.cursor = cursor;
        self.done = false;
        Ok(Some(record))
    }
}

// Plain VCF, unindexed streams and single-contig files: frame the raw
// records serially, parse their typed fields concurrently, retain file order.
fn decode_batch(
    pool: &rayon::ThreadPool,
    reader: &mut Source,
    header: &vcf::Header,
) -> io::Result<Batch> {
    macro_rules! read {
        ($r:expr,$fmt:ident,$offset:expr) => {{
            let mut raw = Vec::with_capacity(BATCH);
            for _ in 0..BATCH {
                let mut record = $fmt::Record::default();
                if $r.read_record(&mut record)? == 0 {
                    break;
                }
                let offset: u64 = $offset;
                raw.push((offset, record));
            }
            pool.install(|| {
                raw.into_par_iter()
                    .map(|(offset, record)| {
                        RecordBuf::try_from_variant_record(header, &record).map(|r| (offset, r))
                    })
                    .collect()
            })
        }};
    }
    Ok(match reader {
        Source::Plain(r) => {
            use std::io::Seek;
            read!(r, vcf, r.get_mut().stream_position()?)
        }
        Source::Bgzf(r) => read!(r, vcf, r.get_ref().virtual_position().into()),
        Source::Bcf(r) => read!(r, bcf, r.get_ref().virtual_position().into()),
    })
}
