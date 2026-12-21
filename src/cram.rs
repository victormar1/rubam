//! Indexed CRAM access shared by the Python bindings and the standalone CLI.
use noodles::{
    core::{Position, Region},
    cram, fasta,
    sam::{
        self,
        alignment::{record::cigar::op::Kind, RecordBuf},
    },
};
use std::{fs::File, io};

pub fn is_cram(path: &str) -> bool {
    path.to_ascii_lowercase().ends_with(".cram")
}

pub fn repository(reference: Option<&str>) -> io::Result<fasta::Repository> {
    let Some(path) = reference else {
        return Ok(fasta::Repository::default());
    };
    let reader = fasta::io::indexed_reader::Builder::default()
        .build_from_path(path)
        .map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("failed to open reference FASTA or its index: {e}"),
            )
        })?;
    Ok(fasta::Repository::new(
        fasta::repository::adapters::IndexedReader::new(reader),
    ))
}

pub fn open(path: &str, reference: Option<&str>) -> io::Result<cram::io::IndexedReader<File>> {
    cram::io::indexed_reader::Builder::default()
        .set_reference_sequence_repository(repository(reference)?)
        .build_from_path(path)
}

pub(crate) fn visit(
    path: &str,
    reference: Option<&str>,
    chrom: &str,
    start: u64,
    end: u64,
    mut on_record: impl FnMut(&sam::Header, RecordBuf) -> io::Result<()>,
) -> io::Result<()> {
    let pos = |p| {
        usize::try_from(p)
            .ok()
            .and_then(Position::new)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid CRAM position"))
    };
    let region = Region::new(chrom.as_bytes().to_vec(), pos(start)?..=pos(end)?);
    let mut reader = open(path, reference)?;
    let header = reader.read_header()?;
    let rid = header
        .reference_sequences()
        .get_index_of(chrom.as_bytes())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "unknown CRAM contig"))?;
    // CRAI contains one entry per slice (and possibly per reference).
    // noodles decodes the whole container for each selected entry. Filter
    // first so a query hitting only a later slice cannot lose its container.
    // Deduplicate physical offsets, never read names or alignment positions.
    let length = reader.get_ref().metadata()?.len();
    let mut containers = std::collections::BTreeMap::new();
    for entry in reader.index() {
        if entry.reference_sequence_id() != Some(rid) {
            continue;
        }
        // The reference ID was matched above. An unplaced record (-1)
        // is not queried, but a missing interval here can hide real reads.
        let first = entry.alignment_start().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "missing CRAI alignment start")
        })?;
        let delta = entry
            .alignment_span()
            .checked_sub(1)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid CRAI span"))?;
        let last = first
            .checked_add(delta)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid CRAI span"))?;
        if first.get() as u64 > end || (last.get() as u64) < start {
            continue;
        }
        if entry.offset() >= length
            || entry
                .offset()
                .checked_add(entry.landmark())
                .and_then(|n| n.checked_add(entry.slice_length()))
                .is_none_or(|n| n > length)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "CRAI slice outside file",
            ));
        }
        containers
            .entry(entry.offset())
            .or_insert_with(|| entry.clone());
    }
    let entries = containers.into_values().collect();
    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(reader.reference_sequence_repository().clone())
        .build_from_reader(reader.into_inner());
    // Guard the codec boundary. Never return partially decoded coverage.
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        for record in reader.query(&header, &entries, &region)?.records() {
            on_record(
                &header,
                record.map_err(|e| io::Error::new(e.kind(), format!("CRAM record: {e}")))?,
            )?;
        }
        Ok(())
    }))
    .map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "CRAM decoder rejected the record or codec",
        )
    })?
}

/// Emit aligned bases for reads intersecting the query. Consumers decide
/// whether to clip to the requested interval (truncate) and where to sample.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bases(
    path: &str,
    reference: Option<&str>,
    chrom: &str,
    start: u64,
    end: u64,
    min_mapq: u8,
    min_bq: u8,
    flag_filter: u16,
    mut emit: impl FnMut(u64, u8),
) -> io::Result<()> {
    visit(path, reference, chrom, start, end, |_, rec| {
        if rec.flags().bits() & flag_filter != 0
            || rec.mapping_quality().map_or(0, |v| v.get()) < min_mapq
        {
            return Ok(());
        }
        let Some(pos) = rec.alignment_start() else {
            return Ok(());
        };
        let mut r = pos.get() as u64;
        let mut q = 0;
        let seq: &[u8] = rec.sequence().as_ref();
        let qual: &[u8] = rec.quality_scores().as_ref();
        for op in rec.cigar().as_ref() {
            let len = op.len();
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for i in q..q + len {
                        if qual.get(i).copied().unwrap_or(0) >= min_bq {
                            emit(r, seq.get(i).copied().unwrap_or(b'N').to_ascii_uppercase());
                        }
                        r += 1;
                    }
                    q += len;
                }
                Kind::Deletion | Kind::Skip => r += len as u64,
                Kind::SoftClip | Kind::Insertion => q += len,
                Kind::HardClip | Kind::Pad => {}
            }
        }
        Ok(())
    })
}

#[allow(clippy::too_many_arguments)]
pub fn depths(
    path: &str,
    reference: Option<&str>,
    chrom: &str,
    start: u64,
    end: u64,
    step: u64,
    min_mapq: u8,
    min_bq: u8,
    max_depth: u32,
) -> io::Result<(Vec<u64>, Vec<u32>)> {
    if start == 0 || end < start || step == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid depth interval or step",
        ));
    }
    let positions: Vec<_> = (start..=end).step_by(step as usize).collect();
    let mut depths = vec![0; positions.len()];
    bases(
        path,
        reference,
        chrom,
        start,
        end,
        min_mapq,
        min_bq,
        crate::common::FLAG_FILTER_DEFAULT,
        |p, _| {
            if (start..=end).contains(&p) && (p - start).is_multiple_of(step) {
                let d = &mut depths[((p - start) / step) as usize];
                if *d < max_depth {
                    *d += 1;
                }
            }
        },
    )?;
    Ok((positions, depths))
}

#[cfg(feature = "python")]
pub(crate) fn normalize(
    header: &sam::Header,
    rec: &mut RecordBuf,
    window: &mut Option<crate::tools::calmd::ReferenceWindow>,
) -> io::Result<()> {
    if rec.flags().is_unmapped() && rec.mapping_quality().is_none() {
        *rec.mapping_quality_mut() = sam::alignment::record::MappingQuality::new(0);
    }
    let seq: &mut Vec<u8> = rec.sequence_mut().as_mut();
    seq.make_ascii_uppercase();
    if let Some(window) = window {
        window.annotate(header, rec, true)?;
    }
    Ok(())
}

/// A linear reader retains a single decoded container, regardless of file size.
/// The CRAI is only needed by indexed operations.
#[cfg(feature = "python")]
pub(crate) struct Stream {
    reader: cram::io::Reader<File>,
    repo: fasta::Repository,
    window: Option<crate::tools::calmd::ReferenceWindow>,
    rows: std::vec::IntoIter<RecordBuf>,
    done: bool,
}

#[cfg(feature = "python")]
impl Stream {
    pub(crate) fn open(path: &str, reference: Option<&str>) -> io::Result<(sam::Header, Self)> {
        let repo = repository(reference)?;
        let mut reader = cram::io::Reader::new(File::open(path)?);
        let header = reader.read_header()?;
        let window = reference.map(|_| crate::tools::calmd::ReferenceWindow::new(repo.clone()));
        Ok((
            header,
            Self {
                reader,
                repo,
                window,
                rows: Vec::new().into_iter(),
                done: false,
            },
        ))
    }

    fn fill(&mut self, header: &sam::Header) -> io::Result<bool> {
        let mut container = cram::io::reader::Container::default();
        if self.reader.read_container(&mut container)? == 0 {
            return Ok(false);
        }
        let compression = container.compression_header()?;
        let mut rows = Vec::new();
        for slice in container.slices() {
            let slice = slice?;
            let (core, blocks) = slice.decode_blocks()?;
            for raw in &slice.records(&self.repo, header, &compression, &core, &blocks)? {
                rows.push(RecordBuf::try_from_alignment_record(header, &raw)?);
            }
        }
        self.rows = rows.into_iter();
        Ok(true)
    }

    pub(crate) fn next(&mut self, header: &sam::Header) -> io::Result<Option<RecordBuf>> {
        if self.done {
            return Ok(None);
        }
        self.done = true;
        while self.rows.len() == 0 {
            let more = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| self.fill(header)))
                .map_err(|_| io::Error::other("CRAM decoder rejected the record or codec"))??;
            if !more {
                return Ok(None);
            }
        }
        let mut record = self.rows.next();
        if let Some(rec) = record.as_mut() {
            normalize(header, rec, &mut self.window)?;
        }
        self.done = false;
        Ok(record)
    }
}
