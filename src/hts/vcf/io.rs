//! Headers and records in files, and the index of BCF files.

use super::{
    header::{Header, Hrec, Invalid},
    record::{Counts, Refused},
    typed::{self, Cursor, CHAR, FLOAT, INT16, INT32, INT8, NULL},
    Record, CONTIG, ERR_CHAR, ERR_CTG_INVALID, ERR_TAG_INVALID, ERR_TAG_UNDEF, V4_4,
};
use crate::hts::{
    file::{HtsReader, HtsWriter},
    format::{Compression, Kind},
    index::{csi_settings, Index, IndexKind},
    log::{self, error, warning},
    tbx,
};
use std::{
    fmt::Display,
    io::{self, Read, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicBool, Ordering},
};

/// Reads `n` bytes. Sizes come from the file, so memory follows what it holds.
fn read_block(reader: &mut HtsReader, n: usize) -> io::Result<Option<Vec<u8>>> {
    const PLAIN: usize = 1 << 20;
    if n <= PLAIN {
        let mut out = vec![0; n];
        return Ok((reader.read_full(&mut out)? == n).then_some(out));
    }
    let mut out = Vec::with_capacity(PLAIN);
    reader.by_ref().take(n as u64).read_to_end(&mut out)?;
    Ok((out.len() == n).then_some(out))
}

/// Index of a file: `file.csi`, then `file.tbi`, with or without the extension
/// of the file.
pub fn find_index(path: &Path, extensions: &[&str]) -> Option<PathBuf> {
    extensions.iter().find_map(|extension| {
        let mut added = path.as_os_str().to_owned();
        added.push(".");
        added.push(extension);
        let replaced = path.with_extension(extension);
        [PathBuf::from(added), replaced]
            .into_iter()
            .find(|p| p.exists())
    })
}

/// Reads the header at the start of a file. The contigs of the index of
/// `path` that a VCF does not declare are added.
pub fn read_header(
    reader: &mut HtsReader,
    is_bcf: bool,
    path: Option<&Path>,
) -> Result<Header, Invalid> {
    let mut header = Header::default();
    if is_bcf {
        check_magic(reader)?;
        let txt = read_bcf_header(reader).unwrap_or_default().ok_or(Invalid);
        if txt.and_then(|txt| header.parse(&txt)).is_err() {
            error!("bcf_hdr_read", "Failed to read BCF header");
            return Err(Invalid);
        }
        return Ok(header);
    }

    let context = "vcf_hdr_read";
    let mut txt = Vec::new();
    let mut line = Vec::new();
    while reader.line(&mut line).map_err(|_| Invalid)? {
        if line.is_empty() {
            continue;
        }
        if line[0] != b'#' {
            error!(context, "No sample line");
            return Err(Invalid);
        }
        txt.extend_from_slice(&line);
        txt.push(b'\n');
        if line.get(1) != Some(&b'#') {
            break;
        }
    }
    if txt.is_empty() {
        error!(context, "Could not read the header");
        return Err(Invalid);
    }
    header.parse(&txt)?;

    let index = path.and_then(|path| find_index(path, &["csi", "tbi"]));
    let names = index
        .and_then(|index| Index::load(&index).ok())
        .and_then(|index| tbx::Conf::from_meta(&index.meta));
    for name in names.map(|(_, names)| names).unwrap_or_default() {
        if header.line(CONTIG, b"ID", Some(&name), None).is_none() {
            let mut line = Hrec {
                kind: CONTIG,
                key: b"contig".to_vec(),
                value: None,
                fields: Vec::new(),
            };
            line.push(b"ID", &name, false);
            header.add(line)?;
        }
    }
    Ok(header)
}

fn check_magic(reader: &mut HtsReader) -> Result<(), Invalid> {
    let context = "bcf_hdr_read";
    let mut magic = [0u8; 5];
    if reader.read_full(&mut magic).unwrap_or(0) < magic.len() {
        error!(
            context,
            "Failed to read the header (reading BCF in text mode?)"
        );
        return Err(Invalid);
    }
    if magic != *b"BCF\x02\x02" {
        error!(
            context,
            "Invalid BCF2 magic string: only BCFv2.2 is supported"
        );
        return Err(Invalid);
    }
    Ok(())
}

fn read_bcf_header(reader: &mut HtsReader) -> io::Result<Option<Vec<u8>>> {
    let mut size = [0u8; 4];
    if reader.read_full(&mut size)? < size.len() {
        return Ok(None);
    }
    read_block(reader, u32::from_le_bytes(size) as usize)
}

/// Writes the text of a header.
pub(crate) fn write_header_bytes(
    out: &mut dyn Write,
    mut txt: Vec<u8>,
    is_bcf: bool,
) -> io::Result<()> {
    if is_bcf {
        txt.push(0);
        out.write_all(b"BCF\x02\x02")?;
        out.write_all(&(txt.len() as u32).to_le_bytes())?;
    }
    out.write_all(&txt)
}

pub fn write_header(out: &mut HtsWriter, txt: Vec<u8>, is_bcf: bool) -> io::Result<()> {
    write_header_bytes(out, txt, is_bcf)?;
    match out {
        // The records start in a block of their own.
        HtsWriter::Plain(..) => Ok(()),
        out => out.flush(),
    }
}

/// Reads the next record of a BCF file, `None` at its end. It must then be
/// checked against the header.
pub fn read_bcf(reader: &mut HtsReader) -> io::Result<Option<Record>> {
    let cut = || io::Error::new(io::ErrorKind::UnexpectedEof, "truncated file");
    let mut fixed = [0u8; 32];
    match reader.read_full(&mut fixed)? {
        0 => return Ok(None),
        32 => {}
        _ => return Err(cut()),
    }
    let (words, _) = fixed.as_chunks::<4>();
    let word = |i: usize| u32::from_le_bytes(words[i]);
    let shared = word(0).checked_sub(24).ok_or_else(cut)?;
    let shared = read_block(reader, shared as usize)?.ok_or_else(cut)?;
    let samples = read_block(reader, word(1) as usize)?.ok_or_else(cut)?;
    let n_sample = (word(7) & 0xff_ffff) as usize;
    let mut counts = Counts {
        info: (word(6) & 0xffff) as usize,
        alleles: (word(6) >> 16) as usize,
        formats: (word(7) >> 24) as usize,
    };
    if samples.is_empty() || n_sample == 0 {
        counts.formats = 0;
    }
    let mut record = Record::from_blocks(shared, samples, &counts);
    record.rid = word(2) as i32;
    // -1 is the coordinate of a telomere.
    record.pos = match word(3) {
        u32::MAX => -1,
        pos => i64::from(pos),
    };
    record.rlen = i64::from(word(4) as i32);
    record.qual = f32::from_bits(word(5));
    record.n_sample = n_sample;
    Ok(Some(record))
}

/// Problems of one part of a record: only the first is told.
struct Report<'a> {
    context: &'a str,
    place: &'a str,
    part: &'a str,
    count: u32,
}

impl<'a> Report<'a> {
    fn new(place: &'a str, part: &'a str) -> Self {
        Self {
            context: "bcf_record_check",
            place,
            part,
            count: 0,
        }
    }

    fn kind(&mut self, kind: u8) {
        let name = match kind {
            NULL => "null",
            INT8 => "int (8-bit)",
            INT16 => "int (16 bit)",
            INT32 => "int (32 bit)",
            FLOAT => "float",
            CHAR => "char",
            _ => "unknown",
        };
        self.tell("type", format_args!("{kind} ({name})"));
    }

    fn tell(&mut self, what: &str, value: impl Display) {
        if self.count == 0 || log::level() >= log::DEBUG {
            warning!(
                self.context,
                "Bad BCF record at {}: Invalid {} {what} {value}",
                self.place,
                self.part
            );
        }
        self.count += 1;
    }
}

fn is_valid(kind: u8, n: usize) -> bool {
    typed::is_integer(kind) || matches!(kind, FLOAT | CHAR) || (kind == NULL && n == 0)
}

/// `bcf_record_check`: whether the record can be decoded with this header. The
/// phase of first alleles is made explicit for the versions that imply it.
pub fn check(record: &mut Record, header: &Header) -> Result<(), Refused> {
    let context = "bcf_record_check";
    let mut errors = 0;
    let genotype = if header.version() < V4_4 {
        header.ids.id(b"GT")
    } else {
        -1
    };
    if record.contig(header).is_none() {
        warning!(
            context,
            "Bad BCF record at {}: Invalid CONTIG id {}",
            record.pos + 1,
            record.rid
        );
        errors |= ERR_CTG_INVALID;
    }
    let place = record.place(header);
    let Some(found) = check_shared(record, header, &place) else {
        error!(
            context,
            "Bad BCF record at {place} - shared section malformed or too short"
        );
        return Err(Refused);
    };
    let found_samples = match check_samples(record, header, genotype, &place) {
        Ok(found) => found,
        Err(why) => {
            error!(
                context,
                "Bad BCF record at {place} - individuals section {why}"
            );
            return Err(Refused);
        }
    };
    errors |= found | found_samples;
    if errors == 0 && record.rlen < 0 {
        static WARNED: AtomicBool = AtomicBool::new(false);
        if !WARNED.swap(true, Ordering::Relaxed) {
            warning!(
                context,
                "BCF record at {place} has invalid RLEN ({}). Only one invalid RLEN will be reported.",
                record.rlen
            );
        }
        record.rlen = record.reference_length(header).max(0);
    }
    record.errors |= errors;
    if errors == 0 {
        Ok(())
    } else {
        Err(Refused)
    }
}

fn check_shared(record: &Record, header: &Header, place: &str) -> Option<u32> {
    let mut errors = 0;
    let known = |id: i32| header.ids.get(id).is_some();
    let mut c = Cursor::new(record.shared(), 0);
    let (n, kind) = c.size()?;
    if kind != CHAR {
        Report::new(place, "ID").kind(kind);
        errors |= ERR_TAG_INVALID;
    }
    c.values(n, kind)?;
    if record.n_allele() == 0 {
        warning!(
            "bcf_record_check",
            "Bad BCF record at {place}: No REF allele"
        );
        errors |= ERR_TAG_UNDEF;
    }
    let mut report = Report::new(place, "REF/ALT");
    for _ in 0..record.n_allele() {
        let (n, kind) = c.size()?;
        if kind != CHAR {
            report.kind(kind);
            errors |= ERR_CHAR;
        }
        c.values(n, kind)?;
    }
    let mut report = Report::new(place, "FILTER");
    let (n, kind) = c.size()?;
    if n > 0 && !typed::is_integer(kind) {
        report.kind(kind);
        errors |= ERR_TAG_INVALID;
        c.values(n, kind)?;
    } else if n > 0 {
        let mut values = Cursor::new(c.values(n, kind)?, 0);
        for _ in 0..n {
            let id = values.raw_int(kind)?;
            if !known(id) {
                report.tell("id", id);
                errors |= ERR_TAG_UNDEF;
            }
        }
    }
    let mut report = Report::new(place, "INFO");
    for _ in 0..record.n_info() {
        let id = c.int()?;
        if !known(id) {
            report.tell("id", id);
            errors |= ERR_TAG_UNDEF;
        }
        let (n, kind) = c.size()?;
        if !is_valid(kind, n) {
            report.kind(kind);
            errors |= ERR_TAG_INVALID;
        }
        c.values(n, kind)?;
    }
    Some(errors)
}

/// `genotype` is the number of the field whose first alleles get their phase,
/// or -1.
fn check_samples(
    record: &mut Record,
    header: &Header,
    genotype: i32,
    place: &str,
) -> Result<u32, &'static str> {
    let short = || "malformed or too short";
    let mut errors = 0;
    let n_format = record.n_format();
    let n_sample = record.n_sample;
    let mut report = Report::new(place, "FORMAT");
    report.context = "bcf_record_check_err";
    let mut at = 0;
    for _ in 0..n_format {
        let samples = record.samples_mut();
        let mut c = Cursor::new(samples, at);
        let id = c.int().ok_or_else(short)?;
        if header.ids.get(id).is_none() {
            report.tell("id", id);
            errors |= ERR_TAG_UNDEF;
        }
        let (n, kind) = c.size().ok_or_else(short)?;
        if !is_valid(kind, n) {
            report.tell("type", kind);
            errors |= ERR_TAG_INVALID;
        }
        let n_value = n as u64 * n_sample as u64;
        if n_value > (i32::MAX >> typed::shift(kind)) as u64 {
            return Err("data too large");
        }
        let start = c.at;
        c.values(n_value as usize, kind).ok_or_else(short)?;
        at = c.at;
        if id == genotype && id >= 0 && n > 0 {
            imply_phase(&mut samples[start..at], n, 1 << typed::shift(kind));
        }
    }
    Ok(errors)
}

/// Sets the phase of each first allele from the others. The lowest bit of a
/// value is in its first byte, whatever its size.
fn imply_phase(values: &mut [u8], ploidy: usize, size: usize) {
    for alleles in values.chunks_exact_mut(ploidy * size) {
        let phase = match ploidy {
            1 => u8::from(alleles[0] != 0),
            _ => {
                let others = alleles.chunks_exact(size).skip(1);
                others.fold(1, |phase, value| phase & value[0])
            }
        };
        alleles[0] |= phase;
    }
}

/// Reads the records of a BCF file into an index (`bcf_index`).
fn index_bcf(reader: &mut HtsReader, min_shift: u32) -> io::Result<Index> {
    let invalid = |message| io::Error::new(io::ErrorKind::InvalidData, message);
    let header = read_header(reader, true, None).map_err(|_| invalid("invalid BCF header"))?;
    let lengths = (0..header.contigs.len()).filter_map(|id| header.contigs.get(id as i32));
    let longest = lengths.clone().map(|e| e.info[0] as i64).max();
    let longest = longest.filter(|n| *n != 0).unwrap_or((1 << 31) - 1);
    let (min_shift, levels) = csi_settings(longest, min_shift, 0);
    let mut index = Index::new(IndexKind::Csi, reader.tell(), min_shift, levels)
        .with_references(lengths.count());
    while let Some(mut record) = read_bcf(reader)? {
        check(&mut record, &header).map_err(|_| invalid("invalid BCF record"))?;
        index.push(record.rid, record.pos, record.end(), reader.tell(), true)?;
    }
    index.finish(reader.tell());
    Ok(index)
}

/// `bcf_index_build3`: indexes a BCF file, or a VCF file compressed by BGZF. A
/// shift of 0 asks for a TBI index, which BCF files cannot have.
pub fn build_index(path: &Path, index: &Path, min_shift: u32, threads: usize) -> io::Result<()> {
    let (mut reader, format) = HtsReader::open(path, threads.max(1))?;
    if format.compression != Compression::Bgzf {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "only files compressed by BGZF can be indexed",
        ));
    }
    index_reader(&mut reader, format.kind, min_shift)?.save(index)
}

/// Build in memory so callers can stage the encoded index before publication.
pub(crate) fn index_reader(
    reader: &mut HtsReader,
    kind: Kind,
    min_shift: u32,
) -> io::Result<Index> {
    let refuse = |message| Err(io::Error::new(io::ErrorKind::InvalidInput, message));
    match kind {
        Kind::Bcf if min_shift == 0 => {
            error!(
                "bcf_index_build3",
                "TBI indices for BCF files are not supported"
            );
            refuse("TBI indices for BCF files are not supported")
        }
        Kind::Bcf => index_bcf(reader, min_shift),
        Kind::Vcf => tbx::build(reader, min_shift, &tbx::Conf::VCF),
        _ => refuse("not a VCF or BCF file"),
    }
}
