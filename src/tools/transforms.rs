//! File conversions for the Python and standalone samtools surfaces.
use super::merge::{check_eof, check_input, validate_record};
use crate::common::open_streaming;
use noodles::{bam, cram, sam};
#[cfg(feature = "python")]
use pyo3::prelude::*;
use sam::alignment::{
    io::Write as _, record::data::field::Tag, record_buf::data::field::Value, RecordBuf,
};
use std::{
    fs::File,
    io::{self, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};
use tempfile::NamedTempFile;

fn invalid(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

/// Verify header and format EOF marker only. No index or reference needed.
#[cfg_attr(feature="python", pyfunction(signature=(input, *, allow_unmapped=false)))]
pub fn quickcheck(input: &str, allow_unmapped: bool) -> bool {
    fn check(input: &str) -> io::Result<sam::Header> {
        let mut file = File::open(input)?;
        let mut magic = [0; 4];
        file.read_exact(&mut magic)?;
        if &magic == b"CRAM" {
            // CRAM v3 EOF container (CRAM specification, section 9).
            const EOF: [u8; 38] = [
                15, 0, 0, 0, 255, 255, 255, 255, 15, 224, 69, 79, 70, 0, 0, 0, 0, 1, 0, 5, 189,
                217, 79, 0, 1, 0, 6, 6, 1, 0, 1, 0, 1, 0, 238, 99, 1, 75,
            ];
            file.seek(SeekFrom::End(-38))?;
            let mut end = [0; 38];
            file.read_exact(&mut end)?;
            if end != EOF {
                return Err(invalid("missing CRAM EOF"));
            }
            file.rewind()?;
            cram::io::Reader::new(file).read_header()
        } else {
            check_eof(input)?;
            open_streaming(input)?.read_header()
        }
    }
    check(input).is_ok_and(|h| allow_unmapped || !h.reference_sequences().is_empty())
}

// Multi-file jobs stage every output beside its destination and never replace
// existing files. The file names in BAM metadata must not control directories.
struct Staged {
    path: PathBuf,
    file: NamedTempFile,
}
impl Staged {
    fn new(path: &Path) -> io::Result<Self> {
        if path.try_exists()? || path.is_symlink() {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                "destination exists",
            ));
        }
        Ok(Self {
            path: path.to_owned(),
            file: NamedTempFile::new_in(path.parent().unwrap_or(Path::new(".")))?,
        })
    }
    fn publish(self) -> io::Result<()> {
        self.file.as_file().sync_all()?;
        self.file.persist_noclobber(self.path)?;
        Ok(())
    }
}
fn publish_all(outputs: Vec<Staged>) -> io::Result<()> {
    let mut created = Vec::new();
    for file in outputs {
        let path = file.path.clone();
        if let Err(e) = file.publish() {
            for p in created {
                let _ = std::fs::remove_file(p);
            }
            return Err(e);
        }
        created.push(path);
    }
    Ok(())
}

#[cfg_attr(feature = "python", pyfunction)]
pub fn reheader(input: &str, header: &str, output: &str) -> io::Result<u64> {
    check_input(input, Path::new(output))?;
    let text = if header.starts_with('@') {
        header.to_owned()
    } else {
        std::fs::read_to_string(header)?
    };
    let replacement: sam::Header = text.parse().map_err(|_| invalid("invalid SAM header"))?;
    let mut reader = open_streaming(input)?;
    let old = reader.read_header()?;
    if !old
        .reference_sequences()
        .iter()
        .map(|(k, r)| (k, r.length()))
        .eq(replacement
            .reference_sequences()
            .iter()
            .map(|(k, r)| (k, r.length())))
    {
        return Err(invalid(
            "replacement reference dictionary changes names, order or lengths",
        ));
    }
    let file = Staged::new(Path::new(output))?;
    let mut writer = bam::io::Writer::new(file.file.reopen()?);
    writer.write_header(&replacement)?;
    let mut count = 0;
    let mut rec = RecordBuf::default();
    while reader.read_record_buf(&old, &mut rec)? != 0 {
        validate_record(&rec, &replacement)?;
        writer.write_alignment_record(&replacement, &rec)?;
        count += 1;
    }
    writer.into_inner().finish()?.flush()?;
    file.publish()?;
    Ok(count)
}

#[cfg_attr(feature="python", pyfunction(signature=(input,output_pattern,*,by="RG")))]
pub fn split(input: &str, output_pattern: &str, by: &str) -> io::Result<Vec<String>> {
    if by != "RG" {
        return Err(invalid("split supports by='RG' only"));
    }
    if !["%!", "%#", "{RG}", "{index}"]
        .iter()
        .any(|key| output_pattern.contains(key))
    {
        return Err(invalid(
            "output pattern must contain a group or index placeholder",
        ));
    }
    check_eof(input)?;
    let mut reader = open_streaming(input)?;
    let header = reader.read_header()?;
    if header.read_groups().is_empty() {
        return Err(invalid("no read groups declared"));
    }
    let mut files = Vec::new();
    let mut writers = Vec::new();
    let mut paths = Vec::new();
    let stem = Path::new(input)
        .file_stem()
        .and_then(|s| s.to_str())
        .ok_or_else(|| invalid("missing input stem"))?;
    for (i, key) in header.read_groups().keys().enumerate() {
        let id = std::str::from_utf8(key).map_err(|_| invalid("invalid group ID"))?;
        if (output_pattern.contains("%!") || output_pattern.contains("{RG}"))
            && (id.is_empty()
                || id == "."
                || id == ".."
                || !id
                    .bytes()
                    .all(|c| c.is_ascii_alphanumeric() || b"._-".contains(&c)))
        {
            return Err(invalid(
                "unsafe group ID for a path, use an index placeholder",
            ));
        }
        let path = output_pattern
            .replace("%#", &i.to_string())
            .replace("{index}", &i.to_string())
            .replace("%!", id)
            .replace("{RG}", id)
            .replace("%.", "bam")
            .replace("%*", stem);
        let stage = Staged::new(Path::new(&path))?;
        let mut h = header.clone();
        h.read_groups_mut().retain(|k, _| k == key);
        let mut w = bam::io::Writer::new(stage.file.reopen()?);
        w.write_header(&h)?;
        writers.push((w, h));
        paths.push(path);
        files.push(stage);
    }
    let mut rec = RecordBuf::default();
    while reader.read_record_buf(&header, &mut rec)? != 0 {
        let Some(Value::String(key)) = rec.data().get(&Tag::READ_GROUP) else {
            return Err(invalid("missing RG tag"));
        };
        let i = header
            .read_groups()
            .get_index_of(key)
            .ok_or_else(|| invalid("unknown RG tag"))?;
        let (w, h) = &mut writers[i];
        validate_record(&rec, h)?;
        w.write_alignment_record(h, &rec)?;
    }
    for (w, _) in writers {
        w.into_inner().finish()?.flush()?;
    }
    publish_all(files)?;
    Ok(paths)
}

pub(crate) fn complement(base: u8) -> u8 {
    let c = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'M' => b'K',
        b'K' => b'M',
        b'R' => b'Y',
        b'Y' => b'R',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    };
    if base.is_ascii_lowercase() {
        c.to_ascii_lowercase()
    } else {
        c
    }
}

fn emit(out: &mut dyn Write, rec: &RecordBuf, fastq: bool, suffix: bool) -> io::Result<()> {
    let name = rec.name().ok_or_else(|| invalid("missing read name"))?;
    let mut seq: Vec<u8> = rec.sequence().as_ref().to_vec();
    let mut qual: Vec<u8> = rec.quality_scores().as_ref().to_vec();
    if seq.is_empty() {
        return Err(invalid("missing read sequence"));
    }
    let flags = rec.flags().bits();
    if flags & 16 != 0 {
        seq.reverse();
        for b in &mut seq {
            *b = complement(*b)
        }
        qual.reverse();
    }
    out.write_all(if fastq { b"@" } else { b">" })?;
    out.write_all(name)?;
    if suffix {
        match flags & 0xc0 {
            64 => out.write_all(b"/1")?,
            128 => out.write_all(b"/2")?,
            _ => {}
        }
    }
    out.write_all(b"\n")?;
    out.write_all(&seq)?;
    out.write_all(b"\n")?;
    if fastq {
        if qual.is_empty() {
            qual.resize(seq.len(), 1);
        }
        if qual.len() != seq.len() || qual.iter().any(|&v| v > 93) {
            return Err(invalid("invalid FASTQ quality scores"));
        }
        for v in &mut qual {
            *v += 33
        }
        out.write_all(b"+\n")?;
        out.write_all(&qual)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

enum Sink {
    Plain(BufWriter<Box<dyn Write>>),
    Gzip(flate2::write::GzEncoder<BufWriter<File>>),
}
impl Sink {
    fn writer(&mut self) -> &mut dyn Write {
        match self {
            Self::Plain(w) => w,
            Self::Gzip(w) => w,
        }
    }
    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Gzip(w) => w.finish()?.flush(),
        }
    }
}

/// Export primary records in their original sequencing orientation. Singleton
/// routing requires name-collated reads. A single destination is interleaved.
pub fn export_reads(
    input: &str,
    first: Option<&str>,
    second: Option<&str>,
    single: Option<&str>,
    fastq: bool,
) -> io::Result<u64> {
    if first.is_none() && (second.is_some() || single.is_some()) {
        return Err(invalid("missing first output"));
    }
    check_eof(input)?;
    let mut reader = open_streaming(input)?;
    let header = reader.read_header()?;
    let mut files = vec![];
    let mut sinks = vec![];
    for path in [first, second, single].into_iter().flatten() {
        let stage = Staged::new(Path::new(path))?;
        let file = stage.file.reopen()?;
        sinks.push(if path.ends_with(".gz") {
            Sink::Gzip(flate2::write::GzEncoder::new(
                BufWriter::new(file),
                Default::default(),
            ))
        } else {
            Sink::Plain(BufWriter::new(Box::new(file)))
        });
        files.push(stage);
    }
    if sinks.is_empty() {
        sinks.push(Sink::Plain(BufWriter::new(Box::new(io::stdout()))));
    }
    let paired = second.is_some();
    let single_idx = sinks.len() - 1;
    let mut pending: Option<RecordBuf> = None;
    let mut rec = RecordBuf::default();
    let mut n = 0;
    while reader.read_record_buf(&header, &mut rec)? != 0 {
        let flags = rec.flags().bits();
        if flags & 0x900 != 0 {
            continue;
        }
        n += 1;
        if single.is_some() {
            if let Some(prev) = pending.take() {
                if prev.name() == rec.name()
                    && matches!(
                        (prev.flags().bits() & 0xc0, flags & 0xc0),
                        (64, 128) | (128, 64)
                    )
                {
                    let (r1, r2) = if flags & 64 == 0 {
                        (&prev, &rec)
                    } else {
                        (&rec, &prev)
                    };
                    emit(sinks[0].writer(), r1, fastq, !paired)?;
                    emit(sinks[usize::from(paired)].writer(), r2, fastq, !paired)?;
                    continue;
                }
                emit(sinks[single_idx].writer(), &prev, fastq, false)?;
            }
            pending = Some(std::mem::take(&mut rec));
        } else {
            let idx = usize::from(paired && flags & 0xc0 == 128);
            emit(sinks[idx].writer(), &rec, fastq, !paired)?;
        }
    }
    if let Some(r) = pending {
        emit(sinks[single_idx].writer(), &r, fastq, false)?;
    }
    for s in sinks {
        s.finish()?;
    }
    publish_all(files)?;
    Ok(n)
}

#[cfg(feature = "python")]
#[pyfunction(signature=(input,output_1=None,output_2=None,*,singleton=None))]
pub fn fastq(
    input: &str,
    output_1: Option<&str>,
    output_2: Option<&str>,
    singleton: Option<&str>,
) -> io::Result<u64> {
    export_reads(input, output_1, output_2, singleton, true)
}

#[cfg(feature = "python")]
#[pyfunction(signature=(input,output=None))]
pub fn fasta(input: &str, output: Option<&str>) -> io::Result<u64> {
    export_reads(input, output, None, None, false)
}
