//! `samtools cat`, for BAM files.

use super::*;
use crate::hts::bgzf::{BgzfWriter, EOF_BLOCK};
use getopt::{NO_PG, VERBOSITY};
use header::Lines;
use std::io::Read;

/// The compressed blocks of a file, without the empty one that ends it.
fn copy_blocks(
    console: &mut Console,
    name: &str,
    blocks: &mut impl Read,
    out: &mut BgzfWriter,
) -> io::Result<bool> {
    const MARKER: usize = EOF_BLOCK.len();
    let mut data = vec![0; 1 << 20];
    let mut kept = 0;
    loop {
        let read = blocks.read(&mut data[kept..])?;
        kept += read;
        if read == 0 {
            break;
        }
        if kept > MARKER {
            out.write_raw(&data[..kept - MARKER])?;
            data.copy_within(kept - MARKER..kept, 0);
            kept = MARKER;
        }
    }
    let last = &data[..kept];
    if kept > 0 && kept < MARKER {
        console.message(&format!("[bam_cat] ERROR: truncated file?: '{name}'."));
        return Ok(false);
    }
    let is_empty = last.starts_with(&[0x1f, 0x8b]) && last.ends_with(&[0; 4]);
    if kept > 0 && !is_empty {
        console.message(&format!(
            "[bam_cat] WARNING: Unexpected block structure in file '{name}'. Possible output \
             corruption."
        ));
        out.write_raw(last)?;
    }
    Ok(true)
}

pub(super) fn cat(console: &mut Console, args: &[Vec<u8>]) -> Outcome {
    let longs = [getopt::OUTPUT_FMT_OPTION, VERBOSITY, NO_PG];
    let parsed = getopt::parse(args, "h:o:b:r:p:qf", &longs);
    let mut global = Global::default();
    let mut files: Vec<Vec<u8>> = Vec::new();
    let (mut header, mut output_name) = (None, None);
    let (mut no_program, mut status, mut is_wrong) = (false, 0, false);
    for (key, value) in &parsed.options {
        match *key {
            "h" => {
                let shown = text(value);
                match open(value, &global)? {
                    Ok(input) => header = Some(input.header),
                    Err(Unread::File(_)) => {
                        console.message(&format!(
                            "[main_cat] ERROR: fail to read the header from '{shown}'."
                        ));
                        return Ok(1);
                    }
                    Err(Unread::Header(_)) => {
                        console.message(&format!(
                            "[main_cat] ERROR: failed to read the header from '{shown}'."
                        ));
                        return Ok(1);
                    }
                }
            }
            "o" => output_name = Some(value),
            "b" => match read_lines(value) {
                Some(names) => files.extend(names),
                None => {
                    let message = format!("Invalid file list \"{}\"", text(value));
                    console.error("cat", &message);
                    status = 1;
                }
            },
            "no-PG" => no_program = true,
            // For CRAM files, which are left to other programs.
            "r" | "p" | "q" | "f" => {}
            getopt::BAD => is_wrong = true,
            key => global.apply(console, "cat", key, value)?,
        }
    }
    files.extend_from_slice(&parsed.operands);
    if files.is_empty() || is_wrong {
        return console.usage("cat", 1);
    }

    let mut lines = header.as_ref().map(Lines::parse).transpose();
    let mut inputs = Vec::new();
    let mut is_changed = !no_program;
    for (i, name) in files.iter().enumerate() {
        let shown = text(name);
        let mut input = match open(name, &global)? {
            Ok(input) => input,
            Err(Unread::File(error)) => {
                let verb = if i == 0 { "failed" } else { "fail" };
                console.os_error("cat", &format!("{verb} to open file '{shown}'"), &error);
                return Ok(1);
            }
            Err(Unread::Header(format)) if i == 0 && format.kind != Kind::Bam => {
                console.message("[main_cat] ERROR: input is not BAM or CRAM");
                return Ok(1);
            }
            Err(Unread::Header(format)) if format.kind != Kind::Bam => {
                console.error("cat", &format!("File {shown} is of different format!"));
                return Ok(1);
            }
            Err(Unread::Header(_)) => {
                console.message(&format!(
                    "[cat_check_merge_hdr] ERROR: header reading for file '{shown}' filed."
                ));
                return Ok(1);
            }
        };
        match input.format.kind {
            // Without compression there are no blocks to copy.
            Kind::Bam if input.format.compression != Compression::Bgzf => {
                return Err(Stop::Unsupported)
            }
            Kind::Bam => {}
            Kind::Cram if i == 0 => return Err(Stop::Unsupported),
            _ if i == 0 => {
                console.message("[main_cat] ERROR: input is not BAM or CRAM");
                return Ok(1);
            }
            _ => {
                console.error("cat", &format!("File {shown} is of different format!"));
                return Ok(1);
            }
        }
        let mine = Lines::parse(&input.header);
        match (&mut lines, mine) {
            (Ok(Some(lines)), Ok(mine)) => {
                for group in mine.of(b"RG") {
                    let id = group.get(b"ID");
                    if !lines.of(b"RG").any(|known| known.get(b"ID") == id) {
                        lines.lines.push(group.clone());
                        is_changed = true;
                    }
                }
            }
            (Ok(none), Ok(mine)) => {
                *none = Some(mine);
                header = Some(std::mem::take(&mut input.header));
            }
            _ => return Ok(1),
        }
        inputs.push(input);
    }
    let (Ok(Some(mut lines)), Some(mut header)) = (lines, header) else {
        return Ok(1);
    };
    if !no_program {
        lines.add_program(&command_line("cat", &parsed));
    }
    if is_changed {
        header.text = lines.text();
    }

    let shown = output_name.map_or("-".into(), |name| text(name));
    // The standard output is printed to, not opened.
    let target = match output_name.map(Vec::as_slice) {
        None | Some(b"-") => console.stdout.clone(),
        name => console.target(name),
    };
    console.check_output("cat", &target, &files)?;
    let created = create(&target).and_then(|out| HtsWriter::bgzf(out, 6, 0));
    let mut out = match created {
        Ok(out) => out,
        Err(error) => {
            console.os_error(
                "cat",
                &format!("fail to open output file '{shown}'"),
                &error,
            );
            return Ok(1);
        }
    };
    let mut copy = || -> io::Result<bool> {
        header.write(&mut out)?;
        let HtsWriter::Bgzf(out) = &mut out else {
            return Ok(false);
        };
        for (input, name) in inputs.iter_mut().zip(&files) {
            let HtsReader::Bgzf(reader) = input.reader.stream()? else {
                return Ok(false);
            };
            out.write_all(reader.buffered())?;
            if !copy_blocks(console, &text(name), reader.raw()?, out)? {
                return Ok(false);
            }
        }
        out.finish()?;
        Ok(true)
    };
    match copy() {
        Ok(true) => Ok(status),
        Ok(false) => Ok(1),
        Err(_) => {
            console.message(&format!("[bam_cat] Error writing to '{shown}'."));
            Ok(1)
        }
    }
}
