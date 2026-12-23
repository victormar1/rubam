//! Stable external coordinate sort. Spill runs by decoded byte budget.
use super::merge::{check_input, merge_sorted};
use crate::common::{open_streaming, read_header_streaming};
use noodles::{
    bam,
    sam::{
        self,
        header::record::value::map::header::{sort_order::COORDINATE, tag::SORT_ORDER},
    },
};
#[cfg(feature = "python")]
use pyo3::prelude::*;
use std::{
    io::{self, Write},
    path::{Path, PathBuf},
};

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature=(input,output,*,threads=1,memory_limit=67108864,temp_dir=None))]
pub fn sort(
    input: &str,
    output: &str,
    threads: usize,
    memory_limit: usize,
    temp_dir: Option<PathBuf>,
) -> PyResult<()> {
    Ok(sort_with_options(
        input,
        output,
        threads,
        memory_limit,
        temp_dir.as_deref(),
    )?)
}

pub fn sort_native(input: &str, output: &str) -> io::Result<()> {
    sort_with_options(input, output, 1, 64 << 20, None)
}

type Row = ((usize, usize), bam::Record);

fn spill(
    path: &Path,
    h: &sam::Header,
    rows: &mut Vec<Row>,
    pool: &rayon::ThreadPool,
) -> io::Result<()> {
    use rayon::prelude::*;
    pool.install(|| rows.par_sort_by_key(|r| r.0));
    let mut writer = bam::io::Writer::new(std::fs::File::create(path)?);
    crate::common::write_bam_header(writer.get_mut(), h)?;
    for (_, r) in rows.drain(..) {
        writer.write_record(h, &r)?;
    }
    writer.into_inner().finish()?.flush()
}

fn run_merge(paths: &[PathBuf], target: &Path) -> io::Result<()> {
    let paths = paths
        .iter()
        .map(|p| {
            p.to_str()
                .ok_or_else(|| io::Error::other("invalid run path"))
        })
        .collect::<io::Result<Vec<_>>>()?;
    merge_sorted(
        &paths,
        target
            .to_str()
            .ok_or_else(|| io::Error::other("invalid target path"))?,
        true,
        false,
    )
}

pub fn sort_with_options(
    input: &str,
    output: &str,
    threads: usize,
    memory_limit: usize,
    temp_dir: Option<&Path>,
) -> io::Result<()> {
    if threads == 0 || memory_limit == 0 {
        return Err(io::Error::other(
            "threads and memory limit must be positive",
        ));
    }
    let target = Path::new(output);
    check_input(input, target)?;
    let parent = target.parent().filter(|p| !p.as_os_str().is_empty());
    let dir = tempfile::tempdir_in(temp_dir.or(parent).unwrap_or(Path::new(".")))?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;
    let mut reader = open_streaming(input)?;
    let mut h = read_header_streaming(&mut reader)?;
    h.header_mut()
        .get_or_insert_with(Default::default)
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());
    let mut runs = Vec::new();
    let mut rows = Vec::new();
    let mut bytes = 0;
    loop {
        let mut r = bam::Record::default();
        let size = reader.read_record(&mut r)?;
        if size != 0 {
            let id = r.reference_sequence_id().transpose()?.unwrap_or(usize::MAX);
            let pos = r.alignment_start().transpose()?.map_or(0, usize::from);
            rows.push(((id, pos), r));
            bytes += size + std::mem::size_of::<Row>();
        }
        if bytes >= memory_limit || (size == 0 && (!rows.is_empty() || runs.is_empty())) {
            let path = dir.path().join(format!("part-{}.bam", runs.len()));
            spill(&path, &h, &mut rows, &pool)?;
            runs.push(path);
            bytes = 0;
        }
        if size == 0 {
            break;
        }
    }
    let mut round = 0;
    while runs.len() > 32 {
        let mut next = Vec::new();
        for (i, chunk) in runs.chunks(32).enumerate() {
            let dest = dir.path().join(format!("pass-{round}-{i}.bam"));
            run_merge(chunk, &dest)?;
            next.push(dest);
            for p in chunk {
                std::fs::remove_file(p)?;
            }
        }
        runs = next;
        round += 1;
    }
    run_merge(&runs, target)
}
