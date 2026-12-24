//! `samtools faidx` and `fqidx`.

use super::*;
use crate::{
    compat::table::open_remote,
    hts::{
        fai::{index_file, Entry, Sequences},
        index::MAX_POS,
    },
};
use getopt::{OUTPUT_FMT_OPTION, THREADS, VERBOSITY, WRITE_INDEX};
use std::io::Read;

/// How the sequences are written.
struct Layout {
    /// Bases of a line: those of the file if negative, all of them if zero.
    width: i64,
    reverse: bool,
    suffix: Vec<u8>,
    ignore: bool,
    fastq: bool,
}

fn complement(base: u8) -> u8 {
    const FROM: &[u8] = b"ABCDGHKMRSTUVWXY";
    const TO: &[u8] = b"TVGHCDMKYSAABWXR";
    match FROM.iter().position(|c| *c == base.to_ascii_uppercase()) {
        Some(at) if base.is_ascii_lowercase() => TO[at].to_ascii_lowercase(),
        Some(at) => TO[at],
        None => base,
    }
}

/// Writes a sequence or its qualities. False if the command must stop.
fn write_lines(
    console: &mut Console,
    out: &mut HtsWriter,
    layout: &Layout,
    region: &[u8],
    wanted: Option<(&Entry, i64, i64)>,
    fetched: io::Result<Option<Vec<u8>>>,
) -> io::Result<bool> {
    let shown = text(region);
    let mut data = match fetched {
        Ok(Some(data)) => data,
        failed => {
            console.message(&format!("[faidx] Failed to fetch sequence in {shown}"));
            return Ok(layout.ignore && failed.is_ok());
        }
    };
    if data.is_empty() {
        console.message(&format!("[faidx] Zero length sequence: {shown}"));
    } else if wanted.is_some_and(|(_, start, end)| {
        end < MAX_POS && i64::try_from(data.len()) != Ok(end - start)
    }) {
        console.message(&format!("[faidx] Truncated sequence: {shown}"));
    }
    if layout.reverse {
        data.reverse();
    }
    let own = wanted.map_or(0, |(entry, ..)| entry.bases);
    let width = u64::try_from(layout.width).unwrap_or(own);
    let width = usize::try_from(width).ok().filter(|n| *n > 0);
    for line in data.chunks(width.unwrap_or(usize::MAX)) {
        out.write_all(line)?;
        out.write_all(b"\n")?;
    }
    Ok(true)
}

fn write_region(
    console: &mut Console,
    out: &mut HtsWriter,
    file: &mut Sequences,
    names: &Header,
    layout: &Layout,
    region: &[u8],
) -> io::Result<bool> {
    let locate = || {
        let place = region::parse(region, names).filter(|(tid, ..)| *tid >= 0);
        if place.is_none() {
            log::warning!(
                "fai_get_val",
                "Reference {} not found in FASTA file, returning empty sequence",
                text(region)
            );
        }
        // Position zero is behind the end for htslib, which compares it unsigned.
        let past = |start: i64| if start < 0 { MAX_POS } else { start };
        place.map(|(tid, start, end)| (names.names[tid as usize].clone(), past(start), end))
    };
    let mut place = if layout.width < 0 { locate() } else { None };
    let mut fetch = |qualities: bool| {
        place = locate();
        match &place {
            Some((name, start, end)) => file.fetch(name, *start, *end, qualities),
            None => Ok(None),
        }
    };
    let mut bases = fetch(false);
    if let (true, Ok(Some(bases))) = (layout.reverse, &mut bases) {
        bases.iter_mut().for_each(|c| *c = complement(*c));
    }
    let qualities = layout.fastq.then(|| fetch(true));
    let entry = place
        .as_ref()
        .and_then(|(name, start, end)| file.index.get(name).map(|entry| (entry, *start, *end)));
    out.write_all(if layout.fastq { b"@" } else { b">" })?;
    out.write_all(region)?;
    out.write_all(&layout.suffix)?;
    out.write_all(b"\n")?;
    if !write_lines(console, out, layout, region, entry, bases)? {
        return Ok(false);
    }
    if let Some(qualities) = qualities {
        out.write_all(b"+\n")?;
        return write_lines(console, out, layout, region, entry, qualities);
    }
    Ok(true)
}

pub(super) fn faidx(console: &mut Console, args: &[Vec<u8>], fastq: bool) -> Outcome {
    let command = if fastq { "fqidx" } else { "faidx" };
    let longs = [
        OUTPUT_FMT_OPTION,
        WRITE_INDEX,
        THREADS,
        VERBOSITY,
        ("output", true, "o"),
        ("help", false, "h"),
        ("length", true, "n"),
        ("continue", false, "c"),
        ("region-file", true, "r"),
        ("fastq", false, "f"),
        ("reverse-complement", false, "i"),
        ("mark-strand", true, "mark-strand"),
        ("fai-idx", true, "fai-idx"),
        ("gzi-idx", true, "gzi-idx"),
    ];
    let parsed = getopt::parse(args, "ho:n:cr:fi@:", &longs);
    let mut global = Global::default();
    let mut layout = Layout {
        width: -1,
        reverse: false,
        suffix: Vec::new(),
        ignore: false,
        fastq,
    };
    let (mut forward, mut backward) = (&b""[..], &b"/rc"[..]);
    let (mut output, mut regions, mut fai, mut gzi) = (None, None, None, None);
    for (key, value) in &parsed.options {
        match *key {
            "o" => output = Some(&value[..]),
            "h" => return console.usage(command, 0),
            "n" => {
                layout.width = crate::hts::tbx::parse_integer(value, 10).0;
                if layout.width < 0 {
                    let value = text(value);
                    let message = format!("[faidx] bad line length '{value}', using default:60");
                    console.message(&message);
                    layout.width = 60;
                }
            }
            "c" => layout.ignore = true,
            "r" => regions = Some(&value[..]),
            "f" => layout.fastq = true,
            "i" => layout.reverse = true,
            "mark-strand" => {
                let none = &b""[..];
                (forward, backward) = match &value[..] {
                    b"no" => (none, none),
                    b"sign" => (&b"(+)"[..], &b"(-)"[..]),
                    b"rc" => (none, &b"/rc"[..]),
                    custom => {
                        let Some(names) = custom.strip_prefix(b"custom,") else {
                            let value = text(value);
                            let message = "[faidx] Unknown --mark-strand option";
                            console.message(&format!("{message} \"{value}\""));
                            return console.usage(command, 1);
                        };
                        match names.iter().position(|&c| c == b',') {
                            Some(comma) => (&names[..comma], &names[comma + 1..]),
                            None => (names, none),
                        }
                    }
                };
            }
            "fai-idx" => fai = Some(path(value)),
            "gzi-idx" => gzi = Some(path(value)),
            getopt::BAD => return console.usage(command, 1),
            key => match global.accept(key, value)? {
                Ok(()) => {}
                Err(message) => {
                    console.message(&message);
                    console.message(&format!("[faidx] Invalid option \"{}\"", text(value)));
                    return Ok(1);
                }
            },
        }
    }
    layout.suffix = if layout.reverse { backward } else { forward }.to_vec();
    let Some((name, operands)) = parsed.operands.split_first() else {
        return console.usage(command, 0);
    };
    let shown = text(name);
    let failed = |fai: &Option<PathBuf>, verb: &str| {
        let fai = match fai {
            Some(fai) => fai.display().to_string(),
            None => format!("{shown}.fai"),
        };
        let gzi = gzi
            .as_ref()
            .map(|gzi| format!(" or compressed index {}", gzi.display()));
        format!(
            "[faidx] Could not {verb} fai index {fai}{}",
            gzi.unwrap_or_default()
        )
    };
    if operands.is_empty() && regions.is_none() {
        if is_url(name) {
            return Err(Stop::Unsupported);
        }
        fai = fai.or(output.map(path));
        if index_file(&path(name), fai.as_deref(), gzi.as_deref()).is_err() {
            console.message(&failed(&fai, "build"));
            return Ok(1);
        }
        return Ok(0);
    }
    let (fai_path, gzi_path) = (fai.as_deref(), gzi.as_deref());
    let found = match is_url(name) {
        true => find_url(name),
        false => Ok((path(name), None)),
    };
    let opened = found.and_then(|(path, stream)| match stream {
        Some(stream) => open_remote(&shown, fai_path, gzi_path, layout.fastq, stream),
        None => Sequences::open(&path, fai_path, gzi_path, true, layout.fastq),
    });
    let Ok(mut file) = opened else {
        console.message(&failed(&fai, "load"));
        return Ok(1);
    };
    if output == Some(&name[..]) {
        console.message(&format!("[faidx] Same input/output : {shown}"));
        return Ok(1);
    }
    let compressed = output.is_some_and(|name| {
        let extension = name.rsplit(|&c| c == b'.').next().unwrap_or_default();
        name.contains(&b'.') && [&b"gz"[..], b"bgz", b"bgzf"].contains(&extension)
    });
    let target = match output {
        None | Some(b"-") => console.dash.clone(),
        Some(name) => path(name),
    };
    let created = create(&target).and_then(|out| match compressed {
        true => HtsWriter::bgzf(
            out,
            block_level(&global.writing)?.unwrap_or(4),
            global.threads,
        ),
        false => Ok(HtsWriter::plain(out)),
    });
    let mut out = match created {
        Ok(out) => out,
        Err(error) => {
            let name = text(output.unwrap_or(b"-"));
            let reason = strerror(&error);
            let reason = reason.trim_start_matches(": ");
            console.message(&format!(
                "[faidx] Cannot open \"{name}\" for writing :{reason}."
            ));
            return Ok(1);
        }
    };
    let mut wanted = Vec::new();
    let mut status = 0;
    if let Some(list) = regions {
        let mut data = Vec::new();
        match open_source(list).and_then(|mut file| file.read_to_end(&mut data)) {
            Ok(_) => {
                status = i32::from(data.is_empty());
                let lines = data.strip_suffix(b"\n").unwrap_or(&data);
                let lines = lines
                    .split(|&c| c == b'\n')
                    .skip(usize::from(data.is_empty()));
                wanted.extend(lines.map(|line| line.strip_suffix(b"\r").unwrap_or(line).to_vec()));
            }
            Err(_) => {
                let list = text(list);
                console.message(&format!("[faidx] Failed to open \"{list}\" for reading."));
                status = 1;
            }
        }
    }
    let names = file.index.entries.iter().map(|entry| entry.name.clone());
    let names: Vec<_> = names.collect();
    let lengths = vec![MAX_POS; names.len()];
    let names = Header::new(Vec::new(), names, lengths);
    let regions = wanted
        .iter()
        .chain(operands)
        .take(if status == 0 { usize::MAX } else { 0 });
    for region in regions {
        match write_region(console, &mut out, &mut file, &names, &layout, region) {
            Ok(true) => {}
            Ok(false) => status = 1,
            Err(error) => {
                console.os_error("faidx", "failed to write output", &error);
                status = 1;
            }
        }
        if status != 0 {
            break;
        }
    }
    let mut done = out.finish();
    if let (Ok(()), true, Some(name)) = (&done, global.write_index, output) {
        done = index_file(&path(name), None, None);
    }
    if let Err(error) = done {
        console.os_error("faidx", "Failed to close output\n", &error);
        status = 1;
    }
    Ok(status)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bases_are_complemented_with_their_case() {
        let bases: Vec<u8> = b"ACGTUacgtnRYSWKMBDHVN-*"
            .iter()
            .map(|&c| complement(c))
            .collect();
        assert_eq!(bases, b"TGCAAtgcanYRSWMKVHDBN-*");
    }
}
