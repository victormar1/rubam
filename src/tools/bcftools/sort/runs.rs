//! Private runs contain uncompressed output records prefixed by three
//! little-endian u64s: contig rank, position and byte count. Only the keys
//! enter the heap, even if a single record is larger than the batch budget.
use super::{Batch, Check, Key};
use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    path::Path,
};
use tempfile::{NamedTempFile, TempPath};

const FAN_IN: usize = 16;

struct Run {
    path: TempPath,
    count: usize,
}

fn prefix(w: &mut dyn Write, (rank, pos): Key, len: u64) -> io::Result<()> {
    w.write_all(&rank.to_le_bytes())?;
    w.write_all(&pos.to_le_bytes())?;
    w.write_all(&len.to_le_bytes())
}

fn create(dir: &Path, write: impl FnOnce(&mut dyn Write) -> io::Result<usize>) -> io::Result<Run> {
    let mut tmp = NamedTempFile::new_in(dir)?;
    let count = {
        let mut out = BufWriter::with_capacity(64 << 10, tmp.as_file_mut());
        let count = write(&mut out)?;
        out.flush()?;
        count
    };
    Ok(Run {
        path: tmp.into_temp_path(),
        count,
    })
}

struct Cursor {
    input: BufReader<File>,
    remaining: usize,
}

impl Cursor {
    fn next(&mut self) -> io::Result<Option<(Key, u64)>> {
        if self.remaining == 0 {
            return match self.input.read_exact(&mut [0]) {
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(None),
                Err(e) => Err(e),
                Ok(()) => Err(io::Error::other("unexpected data at end of sort run")),
            };
        }
        let mut word = [0; 8];
        let mut read = || -> io::Result<u64> {
            self.input.read_exact(&mut word)?;
            Ok(u64::from_le_bytes(word))
        };
        let key = (read()?, read()?);
        let len = read()?;
        if len == 0 {
            return Err(io::Error::other("empty record in sort run"));
        }
        self.remaining -= 1;
        Ok(Some((key, len)))
    }

    fn copy(&mut self, mut len: u64, out: &mut dyn Write, check: &mut Check<'_>) -> io::Result<()> {
        let mut copied = 0;
        while len != 0 {
            let buf = match self.input.fill_buf() {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {
                    check()?;
                    continue;
                }
                result => result?,
            };
            if buf.is_empty() {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            let n = len.min(buf.len() as u64) as usize;
            out.write_all(&buf[..n])?;
            self.input.consume(n);
            len -= n as u64;
            copied += n;
            if copied >= 1 << 20 {
                check()?;
                copied = 0;
            }
        }
        Ok(())
    }
}

fn merge(
    runs: &[Run],
    out: &mut dyn Write,
    intermediate: bool,
    check: &mut Check<'_>,
) -> io::Result<usize> {
    debug_assert!(runs.len() <= FAN_IN);
    let mut sources = Vec::with_capacity(runs.len());
    let mut heap = BinaryHeap::new();
    for (i, run) in runs.iter().enumerate() {
        let mut source = Cursor {
            input: BufReader::with_capacity(64 << 10, File::open(&run.path)?),
            remaining: run.count,
        };
        if let Some((key, len)) = source.next()? {
            heap.push(Reverse((key, i, len)));
        }
        sources.push(source);
    }

    // Runs cover contiguous ranges of the input. The older run wins ties.
    let mut count = 0;
    while let Some(Reverse((key, i, len))) = heap.pop() {
        if count % 1024 == 0 {
            check()?;
        }
        if intermediate {
            prefix(out, key, len)?;
        }
        let source = &mut sources[i];
        source.copy(len, out, check)?;
        count += 1;
        if let Some((key, len)) = source.next()? {
            heap.push(Reverse((key, i, len)));
        }
    }
    Ok(count)
}

/// Compact as we go. At most FAN_IN - 1 closed files survive per level,
/// even with a byte limit that forces a separate run for every record.
#[derive(Default)]
pub(super) struct Runs {
    levels: Vec<Vec<Run>>,
}

impl Runs {
    pub(super) fn spill(
        &mut self,
        dir: &Path,
        batch: &mut Batch,
        check: &mut Check<'_>,
    ) -> io::Result<()> {
        let run = create(dir, |out| {
            batch.emit(check, |key, bytes| {
                prefix(out, key, bytes.len() as u64)?;
                out.write_all(bytes)
            })
        })?;
        *batch = Batch::default();
        self.push(dir, run, check)
    }

    pub(super) fn single(
        &mut self,
        dir: &Path,
        key: Key,
        bytes: &[u8],
        check: &mut Check<'_>,
    ) -> io::Result<()> {
        let run = create(dir, |out| {
            prefix(out, key, bytes.len() as u64)?;
            out.write_all(bytes)?;
            Ok(1)
        })?;
        self.push(dir, run, check)
    }

    fn push(&mut self, dir: &Path, mut run: Run, check: &mut Check<'_>) -> io::Result<()> {
        for level in &mut self.levels {
            level.push(run);
            if level.len() < FAN_IN {
                return Ok(());
            }
            run = create(dir, |w| merge(level, w, true, check))?;
            level.clear();
        }
        self.levels.push(vec![run]);
        Ok(())
    }

    pub(super) fn finish(
        self,
        dir: &Path,
        out: &mut dyn Write,
        check: &mut Check<'_>,
    ) -> io::Result<usize> {
        // Higher levels are older. Fold the newest, smaller runs first.
        let mut runs: Vec<_> = self.levels.into_iter().rev().flatten().collect();
        while runs.len() > FAN_IN {
            let group = runs.split_off(runs.len() - FAN_IN);
            runs.push(create(dir, |w| merge(&group, w, true, check))?);
        }
        merge(&runs, out, false, check)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn corrupt_frames_cannot_become_shorter_output() -> io::Result<()> {
        let dir = tempfile::tempdir()?;
        for (len, data) in [(0, "a"), (1, "ab"), (3, "a"), (u64::MAX, "abc")] {
            let run = create(dir.path(), |w| {
                prefix(w, (1, 9), len)?;
                w.write_all(data.as_bytes())?;
                Ok(1)
            })?;
            let result = merge(&[run], &mut io::sink(), false, &mut || Ok(()));
            assert!(result.is_err());
        }
        for len in 0..24 {
            let run = create(dir.path(), |w| {
                w.write_all(&[0; 24][..len])?;
                Ok(1)
            })?;
            let result = merge(&[run], &mut io::sink(), false, &mut || Ok(()));
            assert_eq!(
                result.err().map(|e| e.kind()),
                Some(io::ErrorKind::UnexpectedEof)
            );
        }
        Ok(())
    }

    #[test]
    fn full_disk_while_compacting_unwinds_every_file() -> io::Result<()> {
        struct Full;
        impl Write for Full {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::ErrorKind::StorageFull.into())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let dir = tempfile::tempdir()?;
        let group = (0..FAN_IN)
            .map(|i| {
                create(dir.path(), |w| {
                    prefix(w, (0, i as u64), 1)?;
                    w.write_all(b"a")?;
                    Ok(1)
                })
            })
            .collect::<io::Result<Vec<_>>>()?;
        let result = create(dir.path(), |w| {
            w.write_all(b"partial")?;
            merge(&group, &mut Full, true, &mut || Ok(()))
        });
        assert_eq!(
            result.err().map(|e| e.kind()),
            Some(io::ErrorKind::StorageFull)
        );
        drop(group);
        assert_eq!(std::fs::read_dir(dir.path())?.count(), 0);
        Ok(())
    }
}
