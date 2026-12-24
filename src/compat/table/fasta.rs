//! FASTA files read by region, and FASTA or FASTQ files read in order.

use super::{file_is_closed, is_open, lock, split_line};
use crate::{
    compat::{
        convert::{array, c_int, c_text, to_bytes, to_text},
        handle::{closed, fetch, input, raised},
        os_error,
    },
    hts::{
        fai::{Fai, Gzi, Sequences},
        file::HtsReader,
        log,
    },
};
use pyo3::{
    exceptions::{PyKeyError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    types::{PyDict, PyInt, PyList, PyString, PyTuple},
};
use std::{
    io::{self, BufRead},
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};

const MAX_POS: i64 = i32::MAX as i64;

/// Opens an URL, whose indexes are beside it unless their path is given.
pub(in crate::compat) fn open_remote(
    url: &str,
    fai: Option<&Path>,
    gzi: Option<&Path>,
    fastq: bool,
    stream: Py<PyAny>,
) -> io::Result<Sequences> {
    let index = |given: Option<&Path>, suffix: &str| {
        let beside = format!("{url}{suffix}");
        let data = match given {
            Some(path) => std::fs::read(path),
            None => fetch(&beside),
        };
        let name = given.map_or_else(|| PathBuf::from(beside), Path::to_owned);
        match data {
            Ok(data) => Ok((data, name)),
            Err(error) => {
                let kind = if fastq { "FASTQ" } else { "FASTA" };
                let reason = log::strerror(&error).unwrap_or_else(|| error.to_string());
                let name = name.display();
                log::error!(
                    "fai_load3_core",
                    "Failed to open {kind} index {name}: {reason}"
                );
                Err(error)
            }
        }
    };
    let (text, name) = index(fai, ".fai")?;
    let fai = Fai::read(&text, fastq, &name)?;
    let (reader, _) = HtsReader::new(input(Path::new(url), Some(stream))?, Some(url), 1)?;
    let blocks = match reader {
        HtsReader::Bgzf(_) => Some(Gzi::read(&index(gzi, ".gzi")?.0)?),
        _ => None,
    };
    Ok(Sequences::new(fai, reader, blocks))
}

/// What `FastaFile` reads.
#[pyclass(module = "rubam._rubam", subclass, frozen)]
pub(super) struct FastaCore {
    file: Mutex<Option<Sequences>>,
}

#[pymethods]
impl FastaCore {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self {
            file: Mutex::default(),
        }
    }

    /// Opens a file, and returns the names and the lengths of its sequences.
    /// Indexes are built when they are missing, unless their path is given.
    #[pyo3(signature = (path, fai, gzi, stream))]
    fn _load(
        &self,
        py: Python<'_>,
        path: PathBuf,
        fai: Option<PathBuf>,
        gzi: Option<PathBuf>,
        stream: Option<Py<PyAny>>,
    ) -> PyResult<(Vec<Py<PyString>>, Vec<i64>)> {
        let entries = py
            .detach(|| {
                let file = match stream {
                    Some(stream) => open_remote(
                        &path.to_string_lossy(),
                        fai.as_deref(),
                        gzi.as_deref(),
                        false,
                        stream,
                    )?,
                    None => Sequences::open(
                        &path,
                        fai.as_deref(),
                        gzi.as_deref(),
                        fai.is_none(),
                        false,
                    )?,
                };
                let sizes: Vec<_> = (file.index.entries.iter())
                    .map(|entry| (entry.name.clone(), (entry.length as i64).min(MAX_POS)))
                    .collect();
                *lock(&self.file) = Some(file);
                Ok(sizes)
            })
            .map_err(|e: io::Error| os_error(&e))?;
        let mut names = Vec::with_capacity(entries.len());
        let mut lengths = Vec::with_capacity(entries.len());
        for (name, length) in entries {
            names.push(to_text(py, &name)?.unbind());
            lengths.push(length);
        }
        Ok((names, lengths))
    }

    /// close the file.
    fn close(&self, py: Python<'_>) {
        py.detach(|| drop(lock(&self.file).take()));
    }

    /// return true if samfile has been opened.
    fn is_open(&self, py: Python<'_>) -> bool {
        is_open(py, &self.file)
    }

    /// fetch sequences in a :term:`region`.
    ///
    /// A region can
    /// either be specified by :term:`reference`, `start` and
    /// `end`. `start` and `end` denote 0-based, half-open
    /// intervals.
    ///
    /// Alternatively, a samtools :term:`region` string can be
    /// supplied.
    ///
    /// If any of the coordinates are missing they will be replaced by the
    /// minimum (`start`) or maximum (`end`) coordinate.
    ///
    /// Note that region strings are 1-based, while `start` and `end` denote
    /// an interval in python coordinates.
    /// The region is specified by :term:`reference`, `start` and `end`.
    ///
    /// Returns
    /// -------
    ///
    /// string : a string with the sequence specified by the region.
    ///
    /// Raises
    /// ------
    ///
    /// IndexError
    ///     if the coordinates are out of range
    ///
    /// ValueError
    ///     if the region is invalid
    ///
    #[pyo3(signature = (reference=None, start=None, end=None, region=None))]
    fn fetch<'py>(
        &self,
        py: Python<'py>,
        reference: Option<Bound<'py, PyAny>>,
        start: Option<Bound<'py, PyAny>>,
        end: Option<Bound<'py, PyAny>>,
        region: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyString>> {
        if !self.is_open(py) {
            return Err(file_is_closed());
        }
        // Regions that need no check of `parse_region`.
        let position = |value: &Option<Bound<'py, PyAny>>, missing| match value {
            None => Some(missing),
            Some(value) => (value.cast_exact::<PyInt>().ok()).and_then(|v| v.extract().ok()),
        };
        let plain = match (&reference, &region) {
            (Some(name), None) if name.is_instance_of::<PyString>() => {
                position(&start, 0).zip(position(&end, MAX_POS))
            }
            _ => None,
        };
        let plain = plain.filter(|&(start, end)| 0 <= start && start <= end && end <= MAX_POS);
        let (contig, start, end) = match (reference, plain) {
            (Some(name), Some((start, end))) if start < MAX_POS => (name, start, end),
            (name, _) => py
                .import("rubam.compat.pysam.libcutils")?
                .call_method1("parse_region", (name, start, end, region))?
                .extract::<(Bound<'py, PyAny>, i64, i64)>()?,
        };
        if contig.is_none() {
            return Err(PyValueError::new_err("no sequence/region supplied."));
        }
        if start == end {
            return Ok(PyString::new(py, ""));
        }
        let name = to_bytes(&contig)?.unwrap_or_default();
        if let Ok(file) = self.file.try_lock() {
            let held = file.as_ref().and_then(|f| f.held(&name, start, end));
            if let Some(sequence) = held {
                drop(file);
                return to_text(py, c_text(&sequence));
            }
        }
        let sequence = py.detach(|| {
            let mut file = lock(&self.file);
            file.as_mut()
                .ok_or_else(closed)?
                .fetch(&name, start, end, false)
        });
        match sequence {
            Ok(Some(sequence)) => to_text(py, c_text(&sequence)),
            Ok(None) => {
                let name = contig.str()?;
                let message = format!("sequence '{name}' not present");
                Err(PyKeyError::new_err(message))
            }
            Err(e) if e.raw_os_error().is_some() => Err(os_error(&e)),
            Err(_) => {
                let name = contig.str()?;
                let message = format!("failure when retrieving sequence on '{name}'");
                Err(raised(PyValueError::new_err(message)))
            }
        }
    }
}

#[derive(Default)]
struct Entry {
    name: Vec<u8>,
    comment: Vec<u8>,
    sequence: Vec<u8>,
    quality: Vec<u8>,
}

impl Entry {
    fn to_text(&self) -> Vec<u8> {
        let given = |text| Some(text).filter(|text: &&Vec<u8>| !text.is_empty());
        let (comment, quality) = (given(&self.comment), given(&self.quality));
        let mut out = Vec::new();
        for (before, text) in layout(&self.name, comment, &self.sequence, quality)
            .into_iter()
            .flatten()
        {
            out.extend_from_slice(before.as_bytes());
            out.extend_from_slice(c_text(text));
        }
        out
    }
}

/// Why there is no other entry. Numbers are those of `kseq_read`.
enum Stop {
    End,
    Truncated,
    Unreadable,
}

impl From<io::Error> for Stop {
    fn from(_: io::Error) -> Self {
        Self::Unreadable
    }
}

/// Reads the entries as `kseq.h` does: lines can be of any length, a file can
/// hold FASTA and FASTQ entries, and what is before the first one is skipped.
struct Parser {
    reader: HtsReader,
    /// Whether the character that starts the next entry has been read.
    started: bool,
    entry: Entry,
    /// Of a previous read, whose entry was complete.
    failed: bool,
}

/// Adds the rest of a line, without its end. False at the end of the file.
fn append_line(reader: &mut HtsReader, out: &mut Vec<u8>) -> io::Result<bool> {
    if reader.read_until(b'\n', out)? == 0 {
        return Ok(false);
    }
    if out.last() == Some(&b'\n') {
        out.pop();
    }
    if out.len() > 1 && out.last() == Some(&b'\r') {
        out.pop();
    }
    Ok(true)
}

fn peek(reader: &mut HtsReader) -> io::Result<Option<u8>> {
    Ok(reader.fill_buf()?.first().copied())
}

/// A FASTQ entry of four lines which are already in memory.
struct Held<'a> {
    name: &'a [u8],
    comment: &'a [u8],
    sequence: &'a [u8],
    quality: &'a [u8],
    size: usize,
}

fn without_return(line: &[u8]) -> &[u8] {
    match line {
        [line @ .., b'\r'] if !line.is_empty() => line,
        line => line,
    }
}

fn is_blank(c: &u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

impl<'a> Held<'a> {
    /// `None` for all that is not that simple.
    fn next(bytes: &'a [u8]) -> Option<Self> {
        let (title, rest) = split_line(bytes.strip_prefix(b"@")?)?;
        let (sequence, rest) = split_line(rest)?;
        let (_, rest) = split_line(rest.strip_prefix(b"+")?)?;
        let (quality, rest) = split_line(rest)?;
        if matches!(sequence, [] | [b'>' | b'@' | b'+', ..]) {
            return None;
        }
        let (sequence, quality) = (without_return(sequence), without_return(quality));
        if sequence.len() != quality.len() {
            return None;
        }
        let end = title.iter().position(is_blank);
        let (name, comment) = title.split_at(end.unwrap_or(title.len()));
        Some(Self {
            name,
            comment: without_return(comment.get(1..).unwrap_or_default()),
            sequence,
            quality,
            size: bytes.len() - rest.len(),
        })
    }

    fn copy_to(&self, entry: &mut Entry) {
        for (from, to) in [
            (self.name, &mut entry.name),
            (self.comment, &mut entry.comment),
            (self.sequence, &mut entry.sequence),
            (self.quality, &mut entry.quality),
        ] {
            to.clear();
            to.extend_from_slice(from);
        }
    }

    fn record(&self, py: Python<'_>) -> PyResult<FastxRecord> {
        FastxRecord::from_bytes(py, self.name, self.comment, self.sequence, self.quality)
    }
}

impl Parser {
    fn next(&mut self) -> Result<(), Stop> {
        let Self {
            reader,
            started,
            entry,
            failed,
        } = self;
        if *failed {
            return Err(Stop::Unreadable);
        }
        while !*started {
            let bytes = reader.fill_buf()?;
            if bytes.is_empty() {
                return Err(Stop::End);
            }
            let mark = bytes.iter().position(|c| matches!(c, b'>' | b'@'));
            let size = mark.map_or(bytes.len(), |at| at + 1);
            reader.consume(size);
            *started = mark.is_some();
        }
        let Entry {
            name,
            comment,
            sequence,
            quality,
        } = entry;
        for field in [&mut *name, comment, sequence, quality] {
            field.clear();
        }
        if reader.read_until(b'\n', name)? == 0 {
            return Err(Stop::End);
        }
        if name.last() == Some(&b'\n') {
            name.pop();
        }
        if let Some(at) = name.iter().position(is_blank) {
            comment.extend_from_slice(&name[at + 1..]);
            name.truncate(at);
            if comment.len() > 1 && comment.last() == Some(&b'\r') {
                comment.pop();
            }
        }
        let mark = loop {
            match peek(reader) {
                Ok(Some(c @ (b'>' | b'@' | b'+'))) => {
                    reader.consume(1);
                    break Some(c);
                }
                Ok(Some(b'\n')) => reader.consume(1),
                Ok(Some(_)) => {
                    if append_line(reader, sequence).is_err() {
                        *failed = true;
                        break None;
                    }
                }
                Ok(None) => break None,
                Err(_) => {
                    *failed = true;
                    break None;
                }
            }
        };
        if mark != Some(b'+') {
            // At the end of the file, the next call finds no name.
            return Ok(());
        }
        let mut skipped = Vec::new();
        reader.read_until(b'\n', &mut skipped)?;
        if skipped.last() != Some(&b'\n') {
            return Err(Stop::Truncated);
        }
        while append_line(reader, quality)? && quality.len() < sequence.len() {}
        *started = false;
        if quality.len() != sequence.len() {
            return Err(Stop::Truncated);
        }
        Ok(())
    }
}

/// The fields of an entry that has them, each after what separates it.
fn layout<T>(
    name: T,
    comment: Option<T>,
    sequence: T,
    quality: Option<T>,
) -> [Option<(&'static str, T)>; 4] {
    let start = if quality.is_some() { "@" } else { ">" };
    [
        Some((start, name)),
        comment.map(|text| (" ", text)),
        Some(("\n", sequence)),
        quality.map(|text| ("\n+\n", text)),
    ]
}

fn c_offset(value: &Bound<'_, PyAny>) -> PyResult<i32> {
    c_int(value, "int")
}

fn quality_array<'py>(py: Python<'py>, quality: &[u8], offset: i32) -> PyResult<Bound<'py, PyAny>> {
    let values: Option<Vec<u8>> = (quality.iter())
        .map(|&c| u8::try_from(i32::from(c).checked_sub(offset)?).ok())
        .collect();
    match values {
        Some(values) => array(py, b'B', &values),
        None => py
            .import("rubam.compat.pysam.libcutils")?
            .call_method1("qualitystring_to_array", (quality, offset)),
    }
}

/// A single entry in a fastq file.
#[pyclass(module = "rubam.compat.pysam.libcfaidx", frozen)]
pub(super) struct FastqProxy {
    /// The last entry that was read, for all the proxies of a file.
    entry: Arc<Mutex<Entry>>,
}

/// The text of a field. The lock is not held while Python code runs.
fn shared<'py>(
    py: Python<'py>,
    entry: &Mutex<Entry>,
    field: fn(&Entry) -> &Vec<u8>,
) -> PyResult<Bound<'py, PyString>> {
    let bytes = {
        let entry = lock(entry);
        let bytes = c_text(field(&entry));
        if let Ok(text) = PyString::from_bytes(py, bytes) {
            return Ok(text);
        }
        bytes.to_vec()
    };
    to_text(py, &bytes)
}

fn optional<'py>(py: Python<'py>, text: &[u8]) -> PyResult<Option<Bound<'py, PyString>>> {
    match text {
        [] => Ok(None),
        text => to_text(py, c_text(text)).map(Some),
    }
}

#[pymethods]
impl FastqProxy {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        Err(PyValueError::new_err(
            "do not instantiate FastqProxy directly",
        ))
    }

    /// The name of each entry in the fastq file.
    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        shared(py, &self.entry, |entry| &entry.name)
    }

    /// The sequence of each entry in the fastq file.
    #[getter]
    fn sequence<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        shared(py, &self.entry, |entry| &entry.sequence)
    }

    #[getter]
    fn comment<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let comment = shared(py, &self.entry, |entry| &entry.comment)?;
        Ok(Some(comment).filter(|text| !text.is_empty().unwrap_or(true)))
    }

    /// The quality score of each entry in the fastq file, represented as a string.
    #[getter]
    fn quality<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyString>>> {
        let quality = shared(py, &self.entry, |entry| &entry.quality)?;
        Ok(Some(quality).filter(|text| !text.is_empty().unwrap_or(true)))
    }

    fn __str__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let text = lock(&self.entry).to_text();
        to_text(py, &text)
    }

    /// return quality values as integer array after subtracting offset.
    #[pyo3(signature = (offset=33))]
    fn get_quality_array<'py>(
        &self,
        py: Python<'py>,
        #[pyo3(from_py_with = c_offset)] offset: i32,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        let quality = lock(&self.entry).quality.clone();
        if quality.is_empty() {
            return Ok(None);
        }
        quality_array(py, c_text(&quality), offset).map(Some)
    }
}

type Text = Option<Py<PyString>>;

/// A fasta/fastq record.
///
/// A record must contain a name and a sequence. If either of them are
/// None, a ValueError is raised on writing.
///
/// Parameters
/// ----------
/// name : str, optional
///     The name of the record.
///
/// comment : str, optional
///     An optional comment for the record.
///
/// sequence : str, optional
///     The sequence of the record.
///
/// quality : str, optional
///     Quality scores as an ASCII-encoded string.
///
/// proxy : FastqProxy, optional
///     If provided, initialize from an existing FastqProxy object.
///
/// Examples
/// --------
/// >>> record = pysam.FastxRecord(name="read1", sequence="ACGT")
/// >>> print(record)
/// >read1
/// ACGT
/// >>> record = pysam.FastxRecord(name="read1", sequence="ACGT", quality="IIII")
/// >>> print(record)
/// @read1
/// ACGT
/// +
/// IIII
#[pyclass(module = "rubam.compat.pysam.libcfaidx", subclass)]
#[derive(Default)]
pub(super) struct FastxRecord {
    /// str or None : An optional comment or description following the name.
    comment: Text,
    /// str or None : Quality scores as an ASCII-encoded string (for FASTQ records).
    /// None for FASTA records.
    quality: Text,
    /// str : The nucleotide or amino acid sequence.
    sequence: Text,
    /// str : The name (identifier) of the record.
    name: Text,
}

fn text(value: &Bound<'_, PyAny>) -> PyResult<Text> {
    if value.is_none() {
        return Ok(None);
    }
    match value.cast::<PyString>() {
        Ok(text) => Ok(Some(text.clone().unbind())),
        Err(_) => Err(PyTypeError::new_err(format!(
            "Expected str, got {}",
            value.get_type().name()?
        ))),
    }
}

impl FastxRecord {
    fn from_entry(py: Python<'_>, entry: &Entry) -> PyResult<Self> {
        let Entry {
            name,
            comment,
            sequence,
            quality,
        } = entry;
        Self::from_bytes(py, name, comment, sequence, quality)
    }

    fn from_bytes(
        py: Python<'_>,
        name: &[u8],
        comment: &[u8],
        sequence: &[u8],
        quality: &[u8],
    ) -> PyResult<Self> {
        Ok(Self {
            comment: optional(py, comment)?.map(Bound::unbind),
            quality: optional(py, quality)?.map(Bound::unbind),
            sequence: Some(to_text(py, c_text(sequence))?.unbind()),
            name: Some(to_text(py, c_text(name))?.unbind()),
        })
    }

    fn fields(&self, py: Python<'_>) -> [Text; 4] {
        [&self.name, &self.comment, &self.sequence, &self.quality]
            .map(|text| text.as_ref().map(|text| text.clone_ref(py)))
    }
}

#[pymethods]
impl FastxRecord {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self::default()
    }

    #[pyo3(signature = (name=None, comment=None, sequence=None, quality=None, proxy=None))]
    fn __init__(
        &mut self,
        py: Python<'_>,
        name: Option<Bound<'_, PyAny>>,
        comment: Option<Bound<'_, PyAny>>,
        sequence: Option<Bound<'_, PyAny>>,
        quality: Option<Bound<'_, PyAny>>,
        proxy: Option<Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        let given = |value: Option<Bound<'_, PyAny>>| value.map_or(Ok(None), |v| text(&v));
        *self = match proxy {
            Some(proxy) => match proxy.cast::<FastqProxy>() {
                Ok(proxy) => Self::from_entry(py, &lock(&proxy.get().entry))?,
                Err(_) => {
                    return Err(PyTypeError::new_err(format!(
                        "Argument 'proxy' has incorrect type (expected \
                         pysam.libcfaidx.FastqProxy, got {})",
                        proxy.get_type().name()?
                    )))
                }
            },
            None => Self {
                comment: given(comment)?,
                quality: given(quality)?,
                sequence: given(sequence)?,
                name: given(name)?,
            },
        };
        Ok(())
    }

    #[getter]
    fn comment(&self) -> &Text {
        &self.comment
    }

    #[setter(comment)]
    fn assign_comment(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.comment = text(value)?;
        Ok(())
    }

    #[getter]
    fn quality(&self) -> &Text {
        &self.quality
    }

    #[setter(quality)]
    fn assign_quality(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.quality = text(value)?;
        Ok(())
    }

    #[getter]
    fn sequence(&self) -> &Text {
        &self.sequence
    }

    #[setter(sequence)]
    fn assign_sequence(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.sequence = text(value)?;
        Ok(())
    }

    #[getter]
    fn name(&self) -> &Text {
        &self.name
    }

    #[setter(name)]
    fn assign_name(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.name = text(value)?;
        Ok(())
    }

    fn __copy__(&self, py: Python<'_>) -> Self {
        let [name, comment, sequence, quality] = self.fields(py);
        Self {
            comment,
            quality,
            sequence,
            name,
        }
    }

    fn __deepcopy__(&self, py: Python<'_>, _memo: &Bound<'_, PyAny>) -> Self {
        self.__copy__(py)
    }

    fn __getstate__(slf: &Bound<'_, Self>) -> PyResult<([Text; 4], Option<Py<PyAny>>)> {
        let own = slf.getattr("__dict__").ok().map(Bound::unbind);
        Ok((slf.borrow().fields(slf.py()), own))
    }

    fn __setstate__(
        slf: &Bound<'_, Self>,
        state: ([Text; 4], Option<Bound<'_, PyDict>>),
    ) -> PyResult<()> {
        let ([name, comment, sequence, quality], own) = state;
        *slf.try_borrow_mut()? = Self {
            comment,
            quality,
            sequence,
            name,
        };
        if let Some(own) = own {
            slf.getattr("__dict__")?.call_method1("update", (own,))?;
        }
        Ok(())
    }

    /// Set the record's name, which must not be None.
    fn set_name(slf: &Bound<'_, Self>, name: &Bound<'_, PyAny>) -> PyResult<()> {
        if name.is_none() {
            return Err(PyValueError::new_err(
                "FastxRecord must have a name and not None",
            ));
        }
        slf.try_borrow_mut()?.assign_name(name)
    }

    /// Set the record's optional comment.
    fn set_comment(&mut self, comment: &Bound<'_, PyAny>) -> PyResult<()> {
        self.assign_comment(comment)
    }

    /// Set the sequence and optionally the quality scores of this record.
    /// If `quality` is specified, it must be the same length as `sequence`.
    ///
    #[pyo3(signature = (sequence, quality=None))]
    fn set_sequence(
        &mut self,
        sequence: &Bound<'_, PyAny>,
        quality: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        self.assign_sequence(sequence)?;
        let Some(quality) = quality else {
            self.quality = None;
            return Ok(());
        };
        let sizes = (sequence.len()?, quality.len()?);
        if sizes.0 != sizes.1 {
            return Err(PyValueError::new_err(format!(
                "sequence and quality length do not match: {} vs {}",
                sizes.0, sizes.1
            )));
        }
        self.assign_quality(quality)
    }

    fn __str__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let Some(name) = &self.name else {
            return Err(PyValueError::new_err("can not write record without name"));
        };
        let Some(sequence) = &self.sequence else {
            return Err(PyValueError::new_err(
                "can not write record without a sequence",
            ));
        };
        let fields = layout(name, self.comment.as_ref(), sequence, self.quality.as_ref());
        let list = PyList::empty(py);
        for (before, text) in fields.into_iter().flatten() {
            list.append(before)?;
            list.append(text)?;
        }
        intern!(py, "").call_method1(intern!(py, "join"), (list,))
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        let py = slf.py();
        let [name, comment, sequence, quality] = slf.borrow().fields(py).map(|text| {
            text.map_or_else(
                || Ok("None".to_owned()),
                |text| text.bind(py).repr().map(|text| text.to_string()),
            )
        });
        Ok(format!(
            "<{}(name={}, comment={}, sequence={}, quality={})>",
            slf.get_type().name()?,
            name?,
            comment?,
            sequence?,
            quality?
        ))
    }

    /// return quality values as array after subtracting offset.
    #[pyo3(signature = (offset=33))]
    fn get_quality_array<'py>(
        &self,
        py: Python<'py>,
        #[pyo3(from_py_with = c_offset)] offset: i32,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        match &self.quality {
            None => Ok(None),
            Some(quality) => {
                let quality = to_bytes(quality.bind(py))?.unwrap_or_default();
                quality_array(py, &quality, offset).map(Some)
            }
        }
    }
}

struct Entries {
    parser: Parser,
    persist: bool,
}

/// What `FastxFile` reads.
#[pyclass(module = "rubam._rubam", subclass, frozen)]
pub(super) struct FastxCore {
    entries: Mutex<Option<Entries>>,
    /// Shown by the proxies.
    current: Arc<Mutex<Entry>>,
    /// The last proxies, which serve again once nobody else has them.
    proxies: Mutex<[Option<Py<FastqProxy>>; 2]>,
}

impl FastxCore {
    fn proxy(&self, py: Python<'_>) -> PyResult<Py<FastqProxy>> {
        let mut proxies = lock(&self.proxies);
        proxies.swap(0, 1);
        if let Some(proxy) = &proxies[0] {
            #[allow(deprecated)] // What replaces it is not safe.
            if proxy.get_refcnt(py) == 1 {
                return Ok(proxy.clone_ref(py));
            }
        }
        let entry = Arc::clone(&self.current);
        let proxy = Py::new(py, FastqProxy { entry })?;
        proxies[0] = Some(proxy.clone_ref(py));
        Ok(proxy)
    }
}

#[pymethods]
impl FastxCore {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self {
            entries: Mutex::default(),
            current: Arc::default(),
            proxies: Mutex::default(),
        }
    }

    fn _load(
        &self,
        py: Python<'_>,
        path: PathBuf,
        persist: bool,
        stream: Option<Py<PyAny>>,
    ) -> PyResult<()> {
        py.detach(|| {
            let (reader, _) = HtsReader::new(input(&path, stream)?, path.to_str(), 1)?;
            let parser = Parser {
                reader,
                started: false,
                entry: Entry::default(),
                failed: false,
            };
            *lock(&self.entries) = Some(Entries { parser, persist });
            Ok(())
        })
        .map_err(|e| os_error(&e))
    }

    /// close the file.
    fn close(&self, py: Python<'_>) {
        py.detach(|| drop(lock(&self.entries).take()));
    }

    /// return true if samfile has been opened.
    fn is_open(&self, py: Python<'_>) -> bool {
        is_open(py, &self.entries)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        match slf.is_open(slf.py()) {
            true => Ok(slf),
            false => Err(file_is_closed()),
        }
    }

    /// python version of next().
    fn __next__(slf: &Bound<'_, Self>) -> PyResult<Option<Py<PyAny>>> {
        let py = slf.py();
        let core = slf.get();
        if let Ok(mut entries) = core.entries.try_lock() {
            let Some(Entries { parser, persist }) = entries.as_mut() else {
                return Err(file_is_closed());
            };
            let held = match parser.started || parser.failed {
                true => None,
                false => Held::next(parser.reader.buffered()),
            };
            if let Some(entry) = held {
                let object = if *persist {
                    Py::new(py, entry.record(py)?)?.into_any()
                } else {
                    entry.copy_to(&mut lock(&core.current));
                    core.proxy(py)?.into_any()
                };
                let size = entry.size;
                parser.reader.consume(size);
                return Ok(Some(object));
            }
        }
        let read = py.detach(|| {
            let mut entries = lock(&core.entries);
            let Entries { parser, persist } = entries.as_mut()?;
            let entry = parser.next();
            Some((entry.map(|()| std::mem::take(&mut parser.entry)), *persist))
        });
        let Some((entry, persist)) = read else {
            return Err(file_is_closed());
        };
        let problem = match entry {
            Ok(entry) => {
                let (object, used) = if persist {
                    let record = FastxRecord::from_entry(py, &entry)?;
                    (Py::new(py, record)?.into_any(), entry)
                } else {
                    let used = std::mem::replace(&mut *lock(&core.current), entry);
                    (core.proxy(py)?.into_any(), used)
                };
                // Its memory serves again.
                if let Ok(mut entries) = core.entries.try_lock() {
                    if let Some(entries) = entries.as_mut() {
                        entries.parser.entry = used;
                    }
                }
                return Ok(Some(object));
            }
            Err(Stop::End) => return Ok(None),
            Err(Stop::Truncated) => "truncated quality string in",
            Err(Stop::Unreadable) => "unknown problem parsing",
        };
        let name = slf.getattr("filename")?;
        let failure = PyValueError::new_err(format!("{problem} {name}"));
        Err(raised(failure))
    }
}
