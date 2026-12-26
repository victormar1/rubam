//! `samtools index`.

use super::*;
use crate::hts::index::{csi_settings, IndexKind};
use getopt::{INPUT_FMT_OPTION, THREADS, VERBOSITY};

/// Indexes alignments whose header was just read. Without `min_shift`, as a BAI.
fn build(reader: &mut AlnReader, header: &Header, min_shift: Option<u32>) -> io::Result<Index> {
    let (kind, min_shift, levels) = match min_shift {
        Some(min_shift) => {
            let longest = header.lengths.iter().copied().max().unwrap_or(0);
            let (min_shift, levels) = csi_settings(longest, min_shift, 0);
            (IndexKind::Csi, min_shift, levels)
        }
        None => (IndexKind::Bai, 14, 5),
    };
    let mut index =
        Index::new(kind, reader.tell(), min_shift, levels).with_references(header.names.len());
    let mut record = Record::default();
    while reader.read(header, &mut record)? {
        let mapped = record.flag & flags::UNMAP == 0;
        let done = index.push(record.tid, record.pos, record.end(), reader.tell(), mapped);
        if let Err(error) = done {
            log::error!("hts_idx_push", "{error}");
            let reference = usize::try_from(record.tid).ok();
            let name = reference.and_then(|i| header.names.get(i));
            log::error!(
                "sam_index",
                "Read '{}' with ref_name='{}', ref_length={}, flags={}, pos={} cannot be indexed",
                text(record.qname()),
                name.map_or("(null)".into(), |n| text(n)),
                reference.and_then(|i| header.lengths.get(i)).unwrap_or(&0),
                record.flag,
                record.pos + 1
            );
            return Err(error);
        }
    }
    index.finish(reader.tell());
    Ok(index)
}

/// An index of any format, before it is written.
pub(super) enum Built {
    Blocks(Index),
    Slices(String),
}

impl Built {
    pub fn new(
        reader: &mut AlnReader,
        header: &Header,
        min_shift: Option<u32>,
    ) -> io::Result<Self> {
        match reader.cram() {
            Some(cram) => cram.index().map(Self::Slices),
            None => build(reader, header, min_shift).map(Self::Blocks),
        }
    }

    /// Writes it at the path made from its extension.
    pub fn save(&self, target: impl FnOnce(&str) -> PathBuf) -> io::Result<()> {
        match self {
            Self::Blocks(index) => index.save(&target(index.kind.extension())),
            Self::Slices(text) => {
                let mut out = HtsWriter::gzip(create(&target("crai"))?, 6);
                out.write_all(text.as_bytes())?;
                out.finish()
            }
        }
    }
}

/// Whether a second operand names the index to write, not a file to index.
fn absent_or_index(name: &[u8]) -> bool {
    crate::hts::input::Input::open(&path(name)).map_or(true, |mut input| {
        crate::hts::format::detect(&mut input, name.is_ascii().then(|| text(name)).as_deref())
            .is_ok_and(|format| format.category == Category::Index)
    })
}

pub(super) fn index(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [
        INPUT_FMT_OPTION,
        VERBOSITY,
        THREADS,
        ("output", true, "o"),
        ("bai", false, "b"),
        ("csi", false, "c"),
        ("min-shift", true, "m"),
    ];
    let parsed = getopt::parse(args, "bcm:Mo:@:", &longs);
    let mut global = Global::default();
    let (mut csi, mut min_shift, mut multiple, mut output) = (false, 14, false, None);
    for (key, value) in &parsed.options {
        match *key {
            "b" => csi = false,
            "c" => csi = true,
            "m" => {
                csi = true;
                let Some(shift) = integer(value) else {
                    console.error("index", "invalid min_shift");
                    return console.usage("index", 1);
                };
                min_shift = shift;
            }
            "M" => multiple = true,
            "o" => output = Some(&value[..]),
            "@" => {
                let Some(n) = integer(value) else {
                    console.error("index", "invalid thread count");
                    return console.usage("index", 1);
                };
                global.threads = usize::try_from(n).unwrap_or(0);
            }
            getopt::BAD => return console.usage("index", 1),
            key => global.apply(console, "index", key, value)?,
        }
    }
    let mut names = &parsed.operands[..];
    if names.is_empty() {
        return console.usage("index", 0);
    }
    if let ([_, second], None) = (names, output) {
        if absent_or_index(second) {
            output = Some(second);
            names = &names[..1];
        }
    }
    if names.len() > 1 && !multiple {
        console.error(
            "index",
            "use -M to enable indexing more than one alignment file",
        );
        return Ok(1);
    }
    if names.len() > 1 && output.is_some() {
        console.error("index", "can't use -o with multiple input alignment files");
        return Ok(1);
    }
    let min_shift = u32::try_from(min_shift).ok().filter(|n| csi && *n > 0);
    let mut files = Vec::new();
    for name in names {
        let shown = text(name);
        let unusable = format!("\"{shown}\" is in a format that cannot be usefully indexed");
        let failed = format!("failed to create index for \"{shown}\"");
        let mut input = match open(name, &global)? {
            Ok(input) => input,
            Err(Unread::File(error)) => {
                console.os_error("index", &format!("failed to open \"{shown}\""), &error);
                return Ok(1);
            }
            Err(Unread::Header(format)) => {
                let known = matches!(format.kind, Kind::Sam | Kind::Bam | Kind::Cram);
                console.error("index", if known { &failed } else { &unusable });
                return Ok(1);
            }
        };
        let kind = match input.format.kind {
            Kind::Bam => "BAM",
            Kind::Sam => "SAM",
            Kind::Cram => "CRAM",
            _ => {
                console.error("index", &unusable);
                return Ok(1);
            }
        };
        if kind != "CRAM" && input.format.compression != Compression::Bgzf {
            log::error!(
                "sam_index_build3",
                "{kind} file \"{shown}\" not BGZF compressed"
            );
            console.error("index", &failed);
            return Ok(1);
        }
        let index = match Built::new(&mut input.reader, &input.header, min_shift) {
            Ok(index) => index,
            Err(_) => {
                console.error("index", &failed);
                return Ok(1);
            }
        };
        let target = |extension: &str| {
            let beside = || path(&[name, &b"."[..], extension.as_bytes()].concat());
            let target = output.map_or_else(beside, path);
            files.push(path(name));
            files.push(target.clone());
            target
        };
        if index.save(target).is_err() {
            let mut message = "failed to create or write index".to_owned();
            if let Some(output) = output {
                message += &format!(" \"{}\"", text(output));
            }
            console.error("index", &message);
            return Ok(1);
        }
    }
    console.empty_redirect(files.iter().map(PathBuf::as_path));
    Ok(0)
}
