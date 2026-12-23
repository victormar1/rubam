//! Indexed CRAM access shared by the Python bindings and the standalone CLI.
use noodles::{
    core::Position,
    cram, fasta,
    sam::{
        self,
        alignment::{record::cigar::op::Kind, RecordBuf},
    },
};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, Read, Seek, SeekFrom},
};

fn invalid(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

// CRAM v3 EOF container (CRAM specification, section 9).
const CRAM_EOF: [u8; 38] = [
    15, 0, 0, 0, 255, 255, 255, 255, 15, 224, 69, 79, 70, 0, 0, 0, 0, 1, 0, 5, 189, 217, 79, 0, 1,
    0, 6, 6, 1, 0, 1, 0, 1, 0, 238, 99, 1, 75,
];

pub(crate) fn check_file(file: &mut File, require_eof: bool) -> io::Result<()> {
    file.rewind()?;
    let mut definition = [0; 6];
    file.read_exact(&mut definition)?;
    if &definition[..4] != b"CRAM" {
        return Err(invalid("invalid CRAM signature"));
    }
    if !matches!(&definition[4..], [3, 0] | [3, 1]) {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!(
                "unsupported CRAM version {}.{} (expected 3.0 or 3.1)",
                definition[4], definition[5]
            ),
        ));
    }
    if require_eof {
        file.seek(SeekFrom::End(-(CRAM_EOF.len() as i64)))?;
        let mut end = [0; CRAM_EOF.len()];
        file.read_exact(&mut end)?;
        if end != CRAM_EOF {
            return Err(invalid("missing CRAM EOF"));
        }
    }
    file.rewind()
}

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

/// Header of a CRAM read from its start, as tolerant as for a BAM. The names of
/// the references are only in the text, so none of them can be lost.
#[doc(hidden)]
pub fn read_header<R: Read>(input: &mut R) -> io::Result<sam::Header> {
    let mut reader = cram::io::Reader::new(input);
    reader.read_file_definition()?;
    let mut reader = reader.header_reader();
    let mut container = reader.container_reader()?;
    let mut text = Vec::new();
    container.raw_sam_header_reader()?.read_to_end(&mut text)?;
    container.discard_to_end()?;
    let header = crate::common::parse_header_text(&text);
    let mut lines = text.split(|&b| b == b'\n');
    let declared = lines.by_ref().filter(|l| l.starts_with(b"@SQ")).count();
    if declared != header.reference_sequences().len() {
        return Err(invalid("invalid or repeated @SQ line in the CRAM header"));
    }
    Ok(header)
}

pub fn open(path: &str, reference: Option<&str>) -> io::Result<cram::io::IndexedReader<File>> {
    let mut reader = cram::io::indexed_reader::Builder::default()
        .set_reference_sequence_repository(repository(reference)?)
        .build_from_path(path)?;
    check_file(reader.get_mut(), true)?;
    Ok(reader)
}

pub(crate) fn visit(
    path: &str,
    reference: Option<&str>,
    chrom: &str,
    start: u64,
    end: u64,
    mut on_record: impl FnMut(&sam::Header, RecordBuf) -> io::Result<()>,
) -> io::Result<()> {
    let (header, mut stream) = Stream::indexed(path, reference, chrom, start, end)?;
    while let Some(record) = stream.next(&header)? {
        on_record(&header, record)?;
    }
    Ok(())
}

#[derive(Default)]
struct Plan {
    rid: usize,
    start: usize,
    end: usize,
    // A single physical container can have multiple overlapping slice entries.
    containers: BTreeMap<u64, Vec<(u64, u64)>>,
}

impl Plan {
    fn new(
        reader: &mut cram::io::IndexedReader<File>,
        header: &sam::Header,
        chrom: &str,
        start: u64,
        end: u64,
    ) -> io::Result<Self> {
        let rid = header
            .reference_sequences()
            .get_index_of(chrom.as_bytes())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "unknown CRAM contig"))?;
        let pos = |p| {
            usize::try_from(p)
                .ok()
                .and_then(Position::new)
                .map(usize::from)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid CRAM position"))
        };
        let mut plan = Self {
            rid,
            start: pos(start)?,
            end: pos(end)?,
            ..Self::default()
        };
        if start > end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "reversed CRAM interval",
            ));
        }
        let data_start = reader.get_mut().stream_position()?;
        let data_end = reader
            .get_ref()
            .metadata()?
            .len()
            .saturating_sub(CRAM_EOF.len() as u64);
        for entry in reader.index() {
            if entry.reference_sequence_id() != Some(rid) {
                continue;
            }
            let first = entry
                .alignment_start()
                .ok_or_else(|| invalid("missing CRAI alignment start"))?;
            let last = entry
                .alignment_span()
                .checked_sub(1)
                .and_then(|n| first.checked_add(n))
                .ok_or_else(|| invalid("invalid CRAI span"))?;
            // Some HTSJDK CRAIs understate a slice span by one base.
            // Keep that boundary as a candidate. overlaps() still tests
            // the exact interval on the decoded record.
            if first.get() > plan.end || last.get().saturating_add(1) < plan.start {
                continue;
            }
            if entry.offset() < data_start
                || entry.slice_length() == 0
                || entry
                    .offset()
                    .checked_add(entry.landmark())
                    .and_then(|n| n.checked_add(entry.slice_length()))
                    .is_none_or(|n| n > data_end)
            {
                return Err(invalid("CRAI slice outside file"));
            }
            plan.containers
                .entry(entry.offset())
                .or_default()
                .push((entry.landmark(), entry.slice_length()));
        }
        Ok(plan)
    }

    fn overlaps(&self, raw: &cram::Record<'_>) -> io::Result<bool> {
        use sam::alignment::Record as _;
        let first = raw.alignment_start().transpose()?;
        let last = raw.alignment_end().transpose()?;
        Ok(matches!((first,last), (Some(a),Some(b)) if a.get()<=self.end && b.get()>=self.start))
    }
}

// CRAI lengths are relative to the payload, after the variable-length
// container header. Check every selected entry against the physical slice.
fn check_slices(
    container: &cram::io::reader::Container,
    len: usize,
    entries: &[(u64, u64)],
) -> io::Result<()> {
    let offsets = container.header().landmarks();
    for &(offset, size) in entries {
        let i = usize::try_from(offset)
            .ok()
            .and_then(|n| offsets.binary_search(&n).ok())
            .ok_or_else(|| invalid("CRAI landmark does not match container"))?;
        let end = offsets.get(i + 1).copied().unwrap_or(len);
        if end > len || end.checked_sub(offsets[i]).map(|n| n as u64) != Some(size) {
            return Err(invalid("CRAI slice length does not match container"));
        }
    }
    Ok(())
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
    bq: crate::common::BaseFilter,
    flag_filter: u16,
    mut emit: impl FnMut(u64, u8),
) -> io::Result<()> {
    visit(path, reference, chrom, start, end, |_, rec| {
        if rec.flags().bits() & flag_filter != 0
            || crate::common::mapq(rec.mapping_quality()) < min_mapq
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
        let bq = bq.for_bases(seq.len());
        if !rec.flags().is_unmapped() && !rec.cigar().as_ref().is_empty() {
            let expected = rec.cigar().read_length();
            if (!seq.is_empty() && seq.len() != expected)
                || (!qual.is_empty() && qual.len() != expected)
            {
                return Err(invalid(
                    "CRAM sequence or quality length does not match CIGAR",
                ));
            }
        }
        for op in rec.cigar().as_ref() {
            let len = op.len();
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for i in q..q + len {
                        if bq.pass(qual.get(i)) {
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
        crate::common::BaseFilter::samtools(min_bq),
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
    let seq: &mut Vec<u8> = rec.sequence_mut().as_mut();
    seq.make_ascii_uppercase();
    if let Some(window) = window {
        window.annotate(header, rec, true)?;
    }
    Ok(())
}

/// Both modes retain at most one container of decoded records. Indexed
/// streams drop the full CRAI before returning the iterator to Python.
pub(crate) struct Stream {
    reader: cram::io::Reader<File>,
    repo: fasta::Repository,
    plan: Option<Plan>,
    #[cfg(feature = "python")]
    normalize_records: bool,
    #[cfg(feature = "python")]
    window: Option<crate::tools::calmd::ReferenceWindow>,
    rows: std::vec::IntoIter<RecordBuf>,
    done: bool,
    failed: Option<(io::ErrorKind, String)>,
}

impl Stream {
    fn new(reader: cram::io::Reader<File>, repo: fasta::Repository, plan: Option<Plan>) -> Self {
        Self {
            reader,
            repo,
            plan,
            #[cfg(feature = "python")]
            normalize_records: false,
            #[cfg(feature = "python")]
            window: None,
            rows: Vec::new().into_iter(),
            done: false,
            failed: None,
        }
    }

    #[cfg(feature = "python")]
    pub(crate) fn open(path: &str, reference: Option<&str>) -> io::Result<(sam::Header, Self)> {
        let mut file = File::open(path)?;
        check_file(&mut file, false)?;
        let header = read_header(&mut file)?;
        let reader = cram::io::Reader::new(file);
        let mut stream = Self::new(reader, repository(reference)?, None);
        stream.enable_tags(reference);
        Ok((header, stream))
    }

    pub(crate) fn indexed(
        path: &str,
        reference: Option<&str>,
        chrom: &str,
        start: u64,
        end: u64,
    ) -> io::Result<(sam::Header, Self)> {
        let mut reader = open(path, reference)?;
        let header = read_header(reader.get_mut())?;
        let plan = Plan::new(&mut reader, &header, chrom, start, end)?;
        let repo = reader.reference_sequence_repository().clone();
        let reader = cram::io::Reader::new(reader.into_inner());
        Ok((header, Self::new(reader, repo, Some(plan))))
    }

    #[cfg(feature = "python")]
    pub(crate) fn enable_tags(&mut self, reference: Option<&str>) {
        self.normalize_records = true;
        self.window =
            reference.map(|_| crate::tools::calmd::ReferenceWindow::new(self.repo.clone()));
    }

    fn fill(&mut self, header: &sam::Header) -> io::Result<bool> {
        let mut container = cram::io::reader::Container::default();
        let selected = if let Some(plan) = &mut self.plan {
            let Some((offset, slices)) = plan.containers.pop_first() else {
                return Ok(false);
            };
            self.reader.seek(SeekFrom::Start(offset))?;
            let len = self.reader.read_container(&mut container)?;
            if len == 0 {
                return Err(invalid("CRAI offset points to EOF"));
            }
            check_slices(&container, len, &slices)?;
            Some(slices)
        } else {
            let offset = self.reader.get_mut().stream_position()?;
            if self.reader.read_container(&mut container)? == 0 {
                if offset.checked_add(CRAM_EOF.len() as u64)
                    != Some(self.reader.get_ref().metadata()?.len())
                {
                    return Err(invalid("missing or premature CRAM EOF"));
                }
                check_file(self.reader.get_mut(), true)?;
                return Ok(false);
            }
            None
        };
        let compression = container.compression_header()?;
        let mut rows = Vec::new();
        for (i, slice) in container.slices().enumerate() {
            if let Some(entries) = &selected {
                let offset = container.header().landmarks()[i] as u64;
                if !entries.iter().any(|&(n, _)| n == offset) {
                    continue;
                }
            }
            let slice = slice?;
            let (core, blocks) = slice.decode_blocks()?;
            let mut matching_reference = false;
            for raw in &slice.records(&self.repo, header, &compression, &core, &blocks)? {
                if let Some(plan) = &self.plan {
                    use sam::alignment::Record as _;
                    if raw.reference_sequence_id(header).transpose()? != Some(plan.rid) {
                        continue;
                    }
                    matching_reference = true;
                    if !plan.overlaps(&raw)? {
                        continue;
                    }
                }
                rows.push(RecordBuf::try_from_alignment_record(header, &raw)?);
            }
            if self.plan.is_some() && !matching_reference {
                return Err(invalid("CRAI reference does not match slice"));
            }
        }
        self.rows = rows.into_iter();
        Ok(true)
    }

    fn read(&mut self, header: &sam::Header) -> io::Result<Option<RecordBuf>> {
        while self.rows.len() == 0 {
            if !self.fill(header)? {
                self.done = true;
                return Ok(None);
            }
        }
        let mut record = self.rows.next();
        if let Some(rec) = &mut record {
            // CRAM stores no MAPQ for unmapped reads, which means 0 and not 255
            if rec.flags().is_unmapped() && rec.mapping_quality().is_none() {
                *rec.mapping_quality_mut() = sam::alignment::record::MappingQuality::new(0);
            }
            #[cfg(feature = "python")]
            if self.normalize_records {
                normalize(header, rec, &mut self.window)?;
            }
        }
        Ok(record)
    }

    pub(crate) fn next(&mut self, header: &sam::Header) -> io::Result<Option<RecordBuf>> {
        if let Some((kind, message)) = &self.failed {
            return Err(io::Error::new(*kind, message.clone()));
        }
        if self.done {
            return Ok(None);
        }
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| self.read(header)))
            .unwrap_or_else(|_| Err(invalid("CRAM decoder rejected the record or codec")));
        if let Err(e) = &result {
            self.failed = Some((e.kind(), e.to_string()));
        }
        result
    }
}
