//! Stable external sorting for VCF and BCF.
mod output;
mod runs;

pub use super::io::OutputFormat;
use super::io::{Encoder, Input};
use noodles::vcf::variant::RecordBuf;
use runs::Runs;
use std::{
    collections::HashMap,
    fs, io,
    mem::{self, size_of},
    path::Path,
};

#[cfg(feature = "python")]
use pyo3::{
    exceptions::{PyIOError, PyValueError},
    prelude::*,
};

pub const DEFAULT_MEMORY_LIMIT: usize = 64 << 20;
type Key = (u64, u64);
type Check<'a> = dyn FnMut() -> io::Result<()> + 'a;

struct Row {
    key: Key,
    offset: usize,
    len: usize,
}

#[derive(Default)]
struct Batch {
    rows: Vec<Row>,
    bytes: Vec<u8>,
}

impl Batch {
    /// Count both allocations, including spare capacity. Grow geometrically
    /// up to the remaining budget without reserving the full limit up front.
    fn push(&mut self, key: Key, data: &[u8], limit: usize) -> io::Result<bool> {
        let n = self.rows.len() + 1;
        let end = self
            .bytes
            .len()
            .checked_add(data.len())
            .ok_or_else(|| io::Error::other("sort batch too large"))?;
        let bytes = end.max(self.bytes.capacity());
        if bytes > limit || n.max(self.rows.capacity()) > (limit - bytes) / size_of::<Row>() {
            return Ok(false);
        }
        if n > self.rows.capacity() {
            let capacity = n.saturating_mul(2).min((limit - bytes) / size_of::<Row>());
            self.rows
                .try_reserve_exact(capacity - self.rows.len())
                .map_err(io::Error::other)?;
        }
        if end > self.bytes.capacity() {
            let capacity = end
                .saturating_mul(2)
                .min(limit - self.rows.capacity() * size_of::<Row>());
            self.bytes
                .try_reserve_exact(capacity - self.bytes.len())
                .map_err(io::Error::other)?;
        }
        self.rows.push(Row {
            key,
            offset: self.bytes.len(),
            len: data.len(),
        });
        self.bytes.extend_from_slice(data);
        Ok(true)
    }

    fn emit(
        &mut self,
        check: &mut Check<'_>,
        mut write: impl FnMut(Key, &[u8]) -> io::Result<()>,
    ) -> io::Result<usize> {
        check()?;
        // Offsets break ties in input order without an auxiliary sort buffer.
        self.rows.sort_unstable_by_key(|row| (row.key, row.offset));
        for (i, row) in self.rows.iter().enumerate() {
            if i % 1024 == 0 {
                check()?;
            }
            write(row.key, &self.bytes[row.offset..row.offset + row.len])?;
        }
        Ok(self.rows.len())
    }
}

/// Keep the original three-argument Rust entry point.
pub fn sort_native(input: &str, output: &Path, format: OutputFormat) -> io::Result<usize> {
    sort_with_options(input, output, format, DEFAULT_MEMORY_LIMIT, None)
}

/// The byte limit covers encoded records and their sort keys. A record
/// larger than the limit is written directly to its own private run.
pub fn sort_with_options(
    input: &str,
    output: &Path,
    format: OutputFormat,
    memory_limit: usize,
    temp_dir: Option<&Path>,
) -> io::Result<usize> {
    sort_with_check(input, output, format, memory_limit, temp_dir, || Ok(()))
}

/// A caller may cancel the operation by returning an error from check.
pub fn sort_with_check(
    input: &str,
    output: &Path,
    format: OutputFormat,
    memory_limit: usize,
    temp_dir: Option<&Path>,
    mut check: impl FnMut() -> io::Result<()>,
) -> io::Result<usize> {
    if memory_limit == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "memory_limit must be positive",
        ));
    }
    check()?;
    let target = output::Destination::prepare(input, output)?;
    let dir = temp_dir.unwrap_or_else(|| target.spill_parent(input));
    if !fs::metadata(dir)?.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::NotADirectory,
            "temp_dir is not a directory",
        ));
    }

    let mut source = Input::open(input)?;
    let mut ranks: HashMap<String, usize> = source
        .header
        .contigs()
        .keys()
        .enumerate()
        .map(|(i, name)| (name.clone(), i))
        .collect();
    let mut encoder = Encoder::new(Vec::new(), format);
    encoder.write_header(&source.header)?;
    let header = mem::take(encoder.get_mut());
    let mut workspace = None;
    let mut runs = Runs::default();
    let mut batch = Batch::default();
    let mut count = 0;
    let mut record = RecordBuf::default();
    while source.read(&mut record)? {
        if count % 1024 == 0 {
            check()?;
        }
        if record.samples().values().count() != source.header.sample_names().len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "sample column count differs from header",
            ));
        }
        let name = record.reference_sequence_name();
        let rank = match ranks.get(name) {
            Some(&rank) => rank,
            None => {
                let rank = ranks.len();
                ranks.insert(name.to_owned(), rank);
                rank
            }
        };
        let key = (
            rank as u64,
            record.variant_start().map_or(0, usize::from) as u64,
        );
        encoder.get_mut().clear();
        encoder.write_record(&source.header, &record)?;
        let data = encoder.get_mut();
        if !batch.push(key, data, memory_limit)? {
            let work = match &workspace {
                Some(work) => work,
                None => workspace.insert(private_dir(dir)?),
            };
            if !batch.rows.is_empty() {
                runs.spill(work.path(), &mut batch, &mut check)?;
            }
            if !batch.push(key, data, memory_limit)? {
                check()?;
                runs.single(work.path(), key, data, &mut check)?;
            }
        }
        if data.len() > 2 << 20 {
            record = RecordBuf::default();
            source = source.release_large_buffers();
            encoder.release_large_buffers();
        }
        count += 1;
    }
    drop((source, ranks, encoder, record));

    if let Some(work) = &workspace {
        if !batch.rows.is_empty() {
            runs.spill(work.path(), &mut batch, &mut check)?;
        }
    }

    target.publish(input, format, &mut check, |out, check| {
        out.write_all(&header)?;
        let n = if let Some(work) = workspace {
            let n = runs.finish(work.path(), out, check)?;
            work.close()?;
            n
        } else {
            batch.emit(check, |_, bytes| out.write_all(bytes))?
        };
        if n != count {
            return Err(io::Error::other("variant count changed during sort"));
        }
        Ok(())
    })?;
    Ok(count)
}

fn private_dir(root: &Path) -> io::Result<tempfile::TempDir> {
    let mut builder = tempfile::Builder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(fs::Permissions::from_mode(0o700));
    }
    builder.prefix("rubam-sort-").tempdir_in(root)
}

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_sort")]
#[pyo3(signature = (input, output, output_type = None, *, memory_limit=DEFAULT_MEMORY_LIMIT, temp_dir=None))]
pub fn bcftools_sort(
    py: Python<'_>,
    input: &str,
    output: &str,
    output_type: Option<&str>,
    memory_limit: usize,
    temp_dir: Option<std::path::PathBuf>,
) -> PyResult<usize> {
    let format = super::io::output_format(output_type, output)?;
    if memory_limit == 0 {
        return Err(PyValueError::new_err("memory_limit must be positive"));
    }
    let mut signal = None;
    let result = py.detach(|| {
        sort_with_check(
            input,
            Path::new(output),
            format,
            memory_limit,
            temp_dir.as_deref(),
            || {
                Python::attach(|py| py.check_signals()).map_err(|err| {
                    signal = Some(err);
                    io::ErrorKind::Interrupted.into()
                })
            },
        )
    });
    if let Some(err) = signal {
        return Err(err);
    }
    if result.is_err() {
        // A system call may have been interrupted between checkpoints.
        py.check_signals()?;
    }
    result.map_err(|e| PyIOError::new_err(format!("bcftools sort: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn allocation_capacity_stays_within_the_limit() -> io::Result<()> {
        for limit in [1, 33, 72, 513, 8192, 1 << 20] {
            let mut batch = Batch::default();
            for len in (1..=293).cycle().take(4000) {
                let bytes = vec![b'x'; len];
                if !batch.push((1, 2), &bytes, limit)? {
                    batch = Batch::default();
                    assert_eq!(
                        batch.push((1, 2), &bytes, limit)?,
                        len + size_of::<Row>() <= limit
                    );
                }
                let allocated = batch.bytes.capacity() + batch.rows.capacity() * size_of::<Row>();
                assert!(allocated <= limit);
            }
        }
        Ok(())
    }

    #[test]
    fn cancellation_cleans_runs_and_staging_file() -> io::Result<()> {
        let root = tempfile::tempdir()?;
        let temp = root.path().join("temp");
        let dest = root.path().join("dest");
        fs::create_dir(&temp)?;
        fs::create_dir(&dest)?;
        let input = root.path().join("source.vcf");
        let output = dest.join("sorted.vcf");
        let header = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let rows = "c\t1\ta\tA\tC\t.\tPASS\t.\n".repeat(33);
        fs::write(&input, header.to_owned() + &rows)?;
        fs::write(&output, "old")?;
        for phase in ["spilling", "merging", "publishing"] {
            let result = sort_with_check(
                &input.to_string_lossy(),
                &output,
                OutputFormat::VcfGz,
                1,
                Some(&temp),
                || {
                    let staged = fs::read_dir(&dest)?.count() > 1;
                    let spilling = fs::read_dir(&temp)?.next().is_some();
                    let current = match (spilling, staged) {
                        (true, false) => "spilling",
                        (true, true) => "merging",
                        (false, true) => "publishing",
                        _ => "starting",
                    };
                    if current == phase {
                        return Err(io::ErrorKind::Interrupted.into());
                    }
                    Ok(())
                },
            );
            assert_eq!(
                result.err().map(|e| e.kind()),
                Some(io::ErrorKind::Interrupted),
                "{phase}"
            );
            assert_eq!(fs::read_to_string(&output)?, "old");
            assert_eq!(fs::read_dir(&dest)?.count(), 1);
            assert_eq!(fs::read_dir(&temp)?.count(), 0);
        }
        Ok(())
    }
}
