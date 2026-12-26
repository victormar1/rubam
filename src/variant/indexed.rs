//! Indexed queries are separate from the sequential cursor. Only the BGZF
//! chunk plan is materialized; each call to next decodes up to one match.
use super::{process_changed, Projection, Source, VariantFile, VariantRecord};
use crate::{
    common,
    tools::bcftools::io::{check_new_output, indexed_end, OutputFormat, Writer},
};
use noodles::{
    core::Position,
    csi::{self, BinningIndex},
    tabix, vcf,
    vcf::variant::RecordBuf,
};
use pyo3::{
    exceptions::{PyIOError, PyRuntimeWarning, PyValueError},
    prelude::*,
};
use std::{
    io::{self, BufWriter},
    path::Path,
    sync::{atomic::Ordering, Arc, Mutex},
    time::SystemTime,
};

// An older sidecar is a warning sign, not proof of damage. Preserve read
// compatibility, but never publish an export from a visibly stale pair.
#[derive(PartialEq)]
struct Inputs {
    index: String,
    data: (u64, SystemTime),
    sidecar: (u64, SystemTime),
}

impl Inputs {
    fn inspect(file: &VariantFile) -> PyResult<Self> {
        fn stamp(path: &str) -> io::Result<(u64, SystemTime)> {
            let metadata = std::fs::metadata(path)?;
            Ok((metadata.len(), metadata.modified()?))
        }
        if file.compression != "BGZF" {
            return Err(PyIOError::new_err(
                "indexed fetch requires canonical BGZF, use repair_vcf and build an index",
            ));
        }
        let tbi = format!("{}.tbi", file.path);
        let index = if !file.is_bcf() && Path::new(&tbi).try_exists()? {
            tbi
        } else {
            format!("{}.csi", file.path)
        };
        Ok(Self {
            data: stamp(&file.path)?,
            sidecar: stamp(&index)?,
            index,
        })
    }

    fn stale(&self) -> bool {
        self.sidecar.1 < self.data.1
    }

    fn check(&self, file: &VariantFile) -> PyResult<()> {
        if *self != Self::inspect(file)? {
            return Err(PyIOError::new_err(
                "variant file or index changed during query",
            ));
        }
        Ok(())
    }
}

impl VariantFile {
    pub(super) fn query_interval(
        &self,
        py: Python<'_>,
        contig: &str,
        start: usize,
        end: usize,
    ) -> PyResult<VariantFileFetchIter> {
        let inputs = Inputs::inspect(self)?;
        let state = match self.indexed_query(&inputs, contig, start, end)? {
            Some(query) => State::Reading(Box::new(query)),
            None => State::Done,
        };
        inputs.check(self)?;
        if inputs.stale() {
            PyErr::warn(
                py,
                &py.get_type::<PyRuntimeWarning>(),
                c"variant index is older than its data; rebuild it before relying on query results",
                1,
            )?;
        }
        self.started.store(true, Ordering::Relaxed);
        Ok(VariantFileFetchIter {
            owner: std::process::id(),
            state: Mutex::new(state),
        })
    }

    fn indexed_query(
        &self,
        inputs: &Inputs,
        contig: &str,
        start: usize,
        end: usize,
    ) -> PyResult<Option<Query>> {
        let bcf = self.is_bcf();
        let index = if inputs.index.ends_with(".tbi") {
            vcf::Index::Tabix(tabix::fs::read(&inputs.index)?)
        } else {
            vcf::Index::Csi(csi::fs::read(&inputs.index)?)
        };
        // A VCF index can supply names missing from the header. BCF IDs
        // always refer to the header dictionary, including gaps in IDX.
        let id = if bcf {
            let vcf::Index::Csi(csi) = &index else {
                return Err(PyIOError::new_err("BCF requires a CSI index"));
            };
            if csi.header().is_some() {
                return Err(PyIOError::new_err("unexpected Tabix metadata for BCF"));
            }
            // CSI writers can omit trailing references with no records.
            self.header
                .string_maps()
                .contigs()
                .get_index_of(contig)
                .filter(|&id| id < csi.reference_sequences().len())
        } else {
            index
                .header()
                .ok_or_else(|| PyIOError::new_err("missing Tabix index metadata for VCF"))?
                .reference_sequence_names()
                .get_index_of(contig.as_bytes())
        };
        if !self.header.contigs().contains_key(contig) && (bcf || id.is_none()) {
            return Err(PyValueError::new_err("contig not in header or index"));
        }
        // Some records lie past the declared contig length. Clip only to
        // the range of the index, and still validate empty/reversed ranges.
        let bits = u32::from(index.min_shift()) + 3 * u32::from(index.depth());
        let limit = 1usize
            .checked_shl(bits)
            .ok_or_else(|| PyIOError::new_err("invalid variant index coordinate range"))?;
        let interval = common::interval(start, end, Some(limit))?;
        // A query owns its reader. Check even an empty interval so an
        // export cannot publish a stale header after a file replacement.
        let (reader, source, _) = Source::open(&self.path)?;
        let bgzf = match &reader {
            Source::Bgzf(r) => r.get_ref().get_ref(),
            Source::Bcf(r) => r.get_ref(),
            _ => return Err(PyIOError::new_err("indexed fetch requires BGZF")),
        };
        if let Some(p) = &self.projection {
            p.check(&source)?;
        } else if !source.sample_names().iter().eq(self.header.sample_names()) {
            return Err(PyIOError::new_err("input sample order changed"));
        }
        if !source.contigs().iter().eq(self.header.contigs())
            || (bcf && source.string_maps() != self.header.string_maps())
            || source.infos() != self.header.infos()
            || source.formats() != self.header.formats()
            || source.filters() != self.header.filters()
            || source.file_format() != self.header.file_format()
        {
            return Err(PyIOError::new_err(
                "variant header changed during indexed read",
            ));
        }
        let (Some(id), Some((a, b))) = (id, interval) else {
            return Ok(None);
        };
        let (first, last) = (common::position(a)?, common::position(b)?);
        let chunks = index.query(id, (first..=last).into())?;
        if chunks.is_empty() {
            return Ok(None);
        }
        drop(index);

        let data_start = bgzf.virtual_position();
        let size = bgzf.get_ref().metadata()?.len();
        if chunks.iter().any(|chunk| {
            let (lo, hi) = (chunk.start(), chunk.end());
            lo < data_start
                || lo >= hi
                || lo.compressed() >= size
                || hi.compressed() > size
                || (hi.compressed() == size && hi.uncompressed() != 0)
        }) {
            return Err(PyIOError::new_err("variant index chunk outside data"));
        }
        Ok(Some(Query {
            source: reader.record_types(source),
            reader,
            chunks: common::Chunks::new(chunks),
            contig: contig.into(),
            first,
            last,
            projection: self.projection.clone(),
            header: self.header.clone(),
        }))
    }
}

#[pymethods]
impl VariantFile {
    /// Export a zero-based, half-open region to a new .vcf, .vcf.gz, .vcf.bgz or .bcf.
    /// Return the record count. Do not publish a prefix on a late error.
    fn export_region(
        &self,
        py: Python<'_>,
        contig: &str,
        start: usize,
        end: usize,
        output: &str,
    ) -> PyResult<usize> {
        self.ensure_reader()?;
        let name = output.to_ascii_lowercase();
        if ![".vcf", ".vcf.gz", ".vcf.bgz", ".bcf"]
            .iter()
            .any(|suffix| name.ends_with(suffix))
        {
            return Err(PyValueError::new_err(
                "expected a .vcf, .vcf.gz, .vcf.bgz or .bcf destination",
            ));
        }
        let path = Path::new(output);
        check_new_output(path)?;
        let inputs = Inputs::inspect(self)?;
        if inputs.stale() {
            return Err(PyIOError::new_err(
                "variant index is older than its data; rebuild it before exporting",
            ));
        }
        let mut query = self.indexed_query(&inputs, contig, start, end)?;
        let header = &self.header;
        let (temp, count) = py.detach(|| -> PyResult<_> {
            let dir = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            // New region exports can contain sample information. Keep the
            // private permissions of the temporary file when publishing it.
            let mut temp = tempfile::NamedTempFile::new_in(dir)?;
            let mut writer = Writer::new(
                BufWriter::new(temp.as_file_mut()),
                OutputFormat::from_path(path),
            );
            writer.write_header(header)?;
            let mut count = 0;
            if let Some(query) = &mut query {
                while let Some(record) = query.read()? {
                    writer.write_record(header, &record)?;
                    count += 1;
                    if count % 1024 == 0 {
                        Python::attach(|py| py.check_signals())?;
                    }
                }
            }
            writer.finish()?;
            temp.as_file().sync_all()?;
            Ok((temp, count))
        })?;
        py.check_signals()?;
        inputs.check(self)?;
        check_new_output(path)?;
        temp.persist_noclobber(path).map_err(|e| e.error)?;
        self.started.store(true, Ordering::Relaxed);
        Ok(count)
    }
}

struct Query {
    reader: Source,
    chunks: common::Chunks,
    contig: String,
    first: Position,
    last: Position,
    source: vcf::Header,
    projection: Option<Arc<Projection>>,
    header: Arc<vcf::Header>,
}

impl Query {
    fn read(&mut self) -> io::Result<Option<RecordBuf>> {
        while self.reader.next_chunk(&mut self.chunks)? {
            let mut record = RecordBuf::default();
            if self.reader.read(&self.source, &mut record)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "incomplete variant index chunk",
                ));
            }
            let end = u64::from(self.chunks.end());
            let after = self.reader.tell()?;
            if after > end {
                // A block's last byte can be followed by two equivalent
                // offsets. Normalize the index offset only on overshoot.
                self.reader.seek(end)?;
                if self.reader.tell()? != after {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "variant index chunk does not end at a record boundary",
                    ));
                }
            }
            if record.reference_sequence_name() != self.contig {
                continue;
            }
            if record
                .variant_start()
                .is_some_and(|start| start > self.last)
            {
                break;
            }
            // Calculate overlap before sample selection removes INFO fields.
            if indexed_end(&self.source, &record)? < self.first {
                continue;
            }
            if let Some(p) = &self.projection {
                p.apply(&mut record)?;
            } else if record.samples().values().count() != self.header.sample_names().len() {
                return Err(io::Error::other("sample column count differs from header"));
            }
            return Ok(Some(record));
        }
        Ok(None)
    }
}

enum State {
    Reading(Box<Query>),
    Done,
    Failed(String),
}

/// An independent indexed VCF or BCF reader. Exhaust it to detect late
/// decoding errors, or close it to release the file after an early stop.
#[pyclass]
pub struct VariantFileFetchIter {
    owner: u32,
    state: Mutex<State>,
}

impl VariantFileFetchIter {
    fn lock(&self) -> PyResult<std::sync::MutexGuard<'_, State>> {
        self.state.try_lock().map_err(|_| {
            PyIOError::new_err("indexed iterator is busy; use a separate fetch for each consumer")
        })
    }
}

#[pymethods]
impl VariantFileFetchIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<VariantRecord>> {
        if process_changed(self.owner) {
            return Err(PyIOError::new_err("reopen VariantFile after fork"));
        }
        let mut state = self.lock()?;
        let query = match &mut *state {
            State::Reading(query) => query,
            State::Done => return Ok(None),
            State::Failed(reason) => return Err(PyIOError::new_err(reason.clone())),
        };
        match py.detach(|| query.read()) {
            Ok(Some(record)) => Ok(Some(VariantRecord {
                recycle: None,
                inner: Arc::new(record),
                header: query.header.clone(),
            })),
            Ok(None) => {
                *state = State::Done;
                Ok(None)
            }
            Err(error) => {
                // Release the reader immediately, even when Python retains
                // the iterator or traceback. A retry must never look like EOF.
                let reason = error.to_string();
                *state = State::Failed(reason.clone());
                Err(PyIOError::new_err(reason))
            }
        }
    }

    /// Release the query's file without consuming the remaining records.
    fn close(&self) -> PyResult<()> {
        let mut state = self.lock()?;
        if matches!(*state, State::Reading(_)) {
            *state = State::Done;
        }
        Ok(())
    }
}
