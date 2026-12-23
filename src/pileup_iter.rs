//! AlignmentFile.pileup() iterator (buffered; per-read PileupRead in v0.2.x).

use pyo3::prelude::*;

#[pyclass]
pub struct PileupColumn {
    #[pyo3(get)]
    pub reference_name: String,
    #[pyo3(get)]
    pub reference_pos: usize, // 0-based
    #[pyo3(get)]
    pub depth: u32,
    #[pyo3(get)]
    pub a: u32,
    #[pyo3(get)]
    pub c: u32,
    #[pyo3(get)]
    pub g: u32,
    #[pyo3(get)]
    pub t: u32,
    #[pyo3(get)]
    pub n: u32,
}

#[pymethods]
impl PileupColumn {
    #[getter]
    fn nsegments(&self) -> u32 {
        self.depth
    }
}

#[pyclass(unsendable)]
pub struct PileupIter {
    pub(crate) cols: std::cell::RefCell<std::vec::IntoIter<PileupColumn>>,
}

#[pymethods]
impl PileupIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    fn __next__(&self) -> Option<PileupColumn> {
        self.cols.borrow_mut().next()
    }
}

/// Only reads intersecting the original query contribute. Extending the query
/// itself would incorrectly include flanking reads. A sparse map skips introns.
#[allow(clippy::too_many_arguments)]
pub(crate) fn overlapping_columns(
    path: &str,
    reference: Option<&str>,
    contig: &str,
    id: usize,
    start: usize,
    end: usize,
    min_mapq: u8,
    min_bq: u8,
    max_depth: usize,
) -> PyResult<PileupIter> {
    use crate::common::{open_indexed, read_header_indexed, BamQuery, FLAG_FILTER_DEFAULT};
    use noodles::sam::alignment::record::cigar::op::Kind;
    let bq = crate::common::BaseFilter::samtools(min_bq);
    let mut cols = std::collections::BTreeMap::new();
    let mut add = |p: usize, base: u8| {
        let c = cols.entry(p).or_insert_with(|| PileupColumn {
            reference_name: contig.into(),
            reference_pos: p,
            depth: 0,
            a: 0,
            c: 0,
            g: 0,
            t: 0,
            n: 0,
        });
        if c.depth as usize >= max_depth {
            return;
        }
        match base.to_ascii_uppercase() {
            b'A' => c.a += 1,
            b'C' => c.c += 1,
            b'G' => c.g += 1,
            b'T' => c.t += 1,
            _ => c.n += 1,
        }
        c.depth += 1;
    };
    if crate::cram::is_cram(path) {
        crate::cram::bases(
            path,
            reference,
            contig,
            start as u64 + 1,
            end as u64,
            min_mapq,
            bq,
            FLAG_FILTER_DEFAULT,
            |p, b| add(p as usize - 1, b),
        )?;
    } else {
        let mut reader = open_indexed(path)?;
        read_header_indexed(&mut reader)?;
        let mut query = BamQuery::new(reader, id, start, end)?;

        while let Some(record) = query.read()? {
            if record.flags().bits() & FLAG_FILTER_DEFAULT != 0
                || crate::common::mapq(record.mapping_quality()) < min_mapq
            {
                continue;
            }
            let Some(pos) = record.alignment_start().transpose()? else {
                continue;
            };
            let mut r = pos.get() - 1;
            let mut q = 0;
            let qualities: Vec<_> = record.quality_scores().iter().collect();
            let sequence = record.sequence();
            let bq = bq.for_bases(sequence.len());
            for op in record.cigar().iter() {
                let op = op?;
                let n = op.len();
                match op.kind() {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        for i in 0..n {
                            if !bq.pass(qualities.get(q + i)) {
                                continue;
                            }
                            add(r + i, sequence.get(q + i).unwrap_or(b'N'));
                        }
                        r += n;
                        q += n;
                    }
                    Kind::Insertion | Kind::SoftClip => q += n,
                    Kind::Deletion | Kind::Skip => r += n,
                    Kind::HardClip | Kind::Pad => {}
                }
            }
        }
    }
    Ok(PileupIter {
        cols: std::cell::RefCell::new(cols.into_values().collect::<Vec<_>>().into_iter()),
    })
}
