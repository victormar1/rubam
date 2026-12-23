//! Native BGZF line queries with TBI or CSI and half-open coordinates.
use crate::common::Chunks;
use noodles::{
    bgzf,
    csi::{
        self,
        binning_index::index::header::{format::CoordinateSystem, Format},
        BinningIndex,
    },
    tabix, vcf,
};
use pyo3::{
    exceptions::{PyIOError, PyValueError},
    prelude::*,
};
use std::{fs::File, io::BufRead, path::PathBuf};

#[pyclass(module = "rubam", unsendable)]
pub struct TabixFile {
    path: PathBuf,
    index: vcf::Index,
    header: csi::binning_index::index::Header,
}

#[pymethods]
impl TabixFile {
    #[new]
    fn new(path: PathBuf, index: PathBuf) -> PyResult<Self> {
        let index = if index.extension().is_some_and(|ext| ext == "csi") {
            vcf::Index::Csi(csi::fs::read(index)?)
        } else {
            vcf::Index::Tabix(tabix::fs::read(index)?)
        };
        let h = index
            .header()
            .ok_or_else(|| PyValueError::new_err("missing Tabix index metadata"))?;
        if h.format() == Format::Sam {
            return Err(pyo3::exceptions::PyNotImplementedError::new_err(
                "SAM Tabix indexes are unsupported",
            ));
        }
        Ok(Self {
            path,
            header: h.clone(),
            index,
        })
    }
    fn contigs(&self) -> Vec<String> {
        self.header
            .reference_sequence_names()
            .iter()
            .map(|n| n.to_string())
            .collect()
    }
    fn query(&self, name: &str, start: usize, end: usize) -> PyResult<TabixFileIter> {
        let h = &self.header;
        let id = h
            .reference_sequence_names()
            .get_index_of(name.as_bytes())
            .ok_or_else(|| PyValueError::new_err("unknown contig"))?;
        let limit = (1usize
            .checked_shl(u32::from(self.index.min_shift()) + 3 * u32::from(self.index.depth()))
            .unwrap_or(usize::MAX))
        .saturating_sub(1);
        let chunks = match crate::common::interval(start, end, Some(limit))? {
            Some((lo, hi)) => self.index.query(
                id,
                (crate::common::position(lo)?..=crate::common::position(hi)?).into(),
            )?,
            None => Vec::new(),
        };
        Ok(TabixFileIter {
            reader: bgzf::io::Reader::new(File::open(&self.path)?),
            chunks: Chunks::new(chunks),
            header: h.clone(),
            name: name.into(),
            start,
            end,
        })
    }
}

#[pyclass(module = "rubam", unsendable)]
pub struct TabixFileIter {
    reader: bgzf::io::Reader<File>,
    chunks: Chunks,
    header: csi::binning_index::index::Header,
    name: String,
    start: usize,
    end: usize,
}

#[pymethods]
impl TabixFileIter {
    fn __iter__(slf: PyRef<Self>) -> PyRef<Self> {
        slf
    }
    fn __next__(&mut self) -> PyResult<Option<String>> {
        let bad = || PyIOError::new_err("invalid Tabix record or mismatched index");
        let h = &self.header;
        let mut line = String::new();
        while self.chunks.ready(&mut self.reader)? {
            line.clear();
            if self.reader.read_line(&mut line)? == 0 {
                return Err(bad());
            }
            let text = line.trim_end_matches(['\r', '\n']);
            if text.as_bytes().first() == Some(&h.line_comment_prefix()) {
                continue;
            }
            let fields: Vec<_> = text.split('\t').collect();
            if *fields
                .get(h.reference_sequence_name_index())
                .ok_or_else(bad)?
                != self.name
            {
                continue;
            }
            let number = |i: usize| {
                fields
                    .get(i)
                    .ok_or_else(bad)?
                    .parse::<usize>()
                    .map_err(|_| bad())
            };
            let raw = number(h.start_position_index())?;
            let start = if h.format().coordinate_system() == CoordinateSystem::Bed {
                raw
            } else {
                // Position 0 is the telomere
                raw.saturating_sub(1)
            };
            let end = if h.format() == Format::Vcf {
                let span = fields.get(3).ok_or_else(bad)?.len();
                let info = fields.get(7).ok_or_else(bad)?;
                let declared = info.split(';').find_map(|s| s.strip_prefix("END="));
                match declared.and_then(|n| n.parse().ok()) {
                    Some(end) if end > start => end,
                    // Mate position or missing value: htslib ignores it too
                    _ => start.checked_add(span).ok_or_else(bad)?,
                }
            } else if let Some(i) = h.end_position_index() {
                number(i)?
            } else {
                start.saturating_add(1)
            };
            if start < self.end && self.start < end {
                return Ok(Some(text.to_owned()));
            }
        }
        Ok(None)
    }
}
