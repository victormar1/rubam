#![forbid(unsafe_code)]
#![deny(clippy::unwrap_used)]
//! `rubam samtools <subcommand>` shadow CLI.
//!
//! Mirrors a subset of the samtools CLI. Each subcommand dispatches to a
//! function in `rubam::tools::<subcmd>`. Unknown options and unreadable values
//! are errors: a filter that is dropped would silently change the result.

#[path = "support/args.rs"]
mod args;

use args::{exit_code, options, usage, Failure, Outcome};
use std::env;

fn print_top_help() {
    eprintln!(
        "rubam-samtools — drop-in samtools subcommand dispatcher\n\n\
         Usage: rubam-samtools <subcommand> [args...]\n\n\
         Subcommands:\n  \
           depth     Per-base depth, optionally filtered by BED or region\n  \
           sort      Coordinate-sort a BAM\n  \
           index     Write BAI or CSI (-c) for a sorted BAM\n  \
           view      Region/flag/MAPQ filter, SAM or BAM (-b) output\n  \
           merge     Merge multiple sorted BAMs into one\n  \
           flagstat  samtools flagstat\n  \
           idxstats  samtools idxstats\n  \
           calmd     Recompute NM and MD\n  \
           faidx     Build FASTA index / extract subsequence\n  \
           fastq     Export primary reads as FASTQ\n  \
           fasta     Export primary reads as FASTA\n  \
           reheader  Replace the header of a BAM\n  \
           quickcheck  Check header and EOF marker\n  \
           split     Split BAM by read group\n"
    );
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args[0] == "-h" || args[0] == "--help" {
        print_top_help();
        std::process::exit(if args.is_empty() { 2 } else { 0 });
    }
    let sub = &args[0];
    let rest = &args[1..];
    let outcome = match sub.as_str() {
        "fasta" | "fastq" | "reheader" | "quickcheck" | "split" => transform(sub, rest),
        "depth" => sub_depth(rest).map_err(|e| Failure::Usage(e.to_string())),
        "sort" => sub_sort(rest),
        "index" => sub_index(rest),
        "view" => sub_view(rest),
        "merge" => sub_merge(rest),
        "flagstat" => sub_flagstat(rest),
        "idxstats" => sub_idxstats(rest),
        "calmd" => sub_calmd(rest),
        "faidx" => sub_faidx(rest),
        other => {
            print_top_help();
            usage(format!("unknown subcommand {other:?}"))
        }
    };
    std::process::exit(exit_code(sub, outcome));
}

const COMMON: [(&str, char); 2] = [("output", 'o'), ("threads", '@')];

fn number<T: std::str::FromStr>(option: char, value: &str) -> Result<T, Failure> {
    value
        .parse()
        .or_else(|_| usage(format!("invalid value {value:?} for -{option}")))
}

fn file_output(value: &str) -> Result<String, Failure> {
    if value == "-" {
        return usage("standard output is not supported here, give a file name");
    }
    Ok(value.to_owned())
}

fn sub_sort(args: &[String]) -> Outcome {
    let (opts, files) = options(args, "", "o@", &COMMON)?;
    let (mut output, mut threads) = (None, 1usize);
    for (c, v) in opts {
        match c {
            'o' => output = Some(file_output(v)?),
            _ => threads = number::<usize>(c, v)?.max(1),
        }
    }
    let ([input], Some(output)) = (files.as_slice(), output) else {
        return usage("usage: sort [-@ N] -o OUTPUT INPUT");
    };
    rubam::tools::sort::sort_with_options(input, &output, threads, 64 << 20, None)?;
    Ok(())
}

fn sub_index(args: &[String]) -> Outcome {
    let (opts, files) = options(args, "bc", "@", &[("csi", 'c'), ("bai", 'b')])?;
    let [input] = files.as_slice() else {
        return usage("usage: index [-b | -c] INPUT");
    };
    if opts.iter().any(|(c, _)| *c == 'c') {
        rubam::tools::index::index_csi(input)?;
    } else {
        rubam::tools::index::index_native(input)?;
    }
    Ok(())
}

fn sub_view(args: &[String]) -> Outcome {
    use rubam::tools::view::{count, write_file, write_to, Filter, Format};
    let (opts, files) = options(
        args,
        "cbhS",
        "oqfF@",
        &[
            ("output", 'o'),
            ("threads", '@'),
            ("bam", 'b'),
            ("count", 'c'),
            ("with-header", 'h'),
            ("min-MQ", 'q'),
            ("require-flags", 'f'),
            ("excl-flags", 'F'),
            ("exclude-flags", 'F'),
        ],
    )?;
    let mut filter = Filter::default();
    let (mut output, mut count_only, mut bam, mut header) = (None, false, false, false);
    for (c, v) in opts {
        match c {
            'c' => count_only = true,
            'b' => bam = true,
            'h' => header = true,
            'o' => output = Some(v),
            'q' => filter.min_mapq = number(c, v)?,
            'f' => filter.flag_required |= parse_flag(c, v)?,
            'F' => filter.flag_filtered |= parse_flag(c, v)?,
            _ => {}
        }
    }
    let Some((input, regions)) = files.split_first() else {
        return usage(
            "usage: view [-c | -b | -h] [-q N] [-f FLAG] [-F FLAG] [-o OUT] INPUT [REGION ...]",
        );
    };
    if count_only {
        println!("{}", count(input, regions, filter)?);
        return Ok(());
    }
    let sam_name = output.is_some_and(|o| o.ends_with(".sam"));
    match output.filter(|o| *o != "-") {
        // A named output is BAM unless its extension says otherwise.
        Some(out) => {
            let format = if sam_name && !bam {
                Format::Sam { header }
            } else {
                Format::Bam
            };
            write_file(input, regions, filter, format, out)?;
        }
        None => {
            let format = if bam {
                Format::Bam
            } else {
                Format::Sam { header }
            };
            write_to(input, regions, filter, format, std::io::stdout().lock())?;
        }
    }
    Ok(())
}

/// Decimal, 0x hexadecimal, 0 octal, or comma-separated SAM flag names.
fn parse_flag(option: char, s: &str) -> Result<u16, Failure> {
    const NAMES: [&str; 12] = [
        "PAIRED",
        "PROPER_PAIR",
        "UNMAP",
        "MUNMAP",
        "REVERSE",
        "MREVERSE",
        "READ1",
        "READ2",
        "SECONDARY",
        "QCFAIL",
        "DUP",
        "SUPPLEMENTARY",
    ];
    let lower = s.to_ascii_lowercase();
    let number = if let Some(hex) = lower.strip_prefix("0x") {
        u16::from_str_radix(hex, 16).ok()
    } else if s.len() > 1 && s.starts_with('0') {
        u16::from_str_radix(s, 8).ok()
    } else {
        s.parse().ok()
    };
    if let Some(n) = number {
        return Ok(n);
    }
    s.split(',')
        .map(|name| {
            NAMES
                .iter()
                .position(|n| n.eq_ignore_ascii_case(name))
                .map(|i| 1 << i)
        })
        .try_fold(0, |all, bit| bit.map(|b: u16| all | b))
        .map_or_else(|| usage(format!("invalid value {s:?} for -{option}")), Ok)
}

fn sub_merge(args: &[String]) -> Outcome {
    let (opts, mut files) = options(args, "f", "o@", &COMMON)?;
    let force = opts.iter().any(|(c, _)| *c == 'f');
    let output = match opts.iter().rev().find(|(c, _)| *c == 'o') {
        Some((_, v)) => *v,
        None if files.is_empty() => "-",
        None => files.remove(0),
    };
    if files.is_empty() {
        return usage("usage: merge [-f] (-o OUTPUT | OUTPUT) INPUT [INPUT ...]");
    }
    let output = file_output(output)?;
    if !force && std::path::Path::new(&output).exists() {
        return Err(Failure::Run(format!(
            "{output} already exists, use -f to overwrite it"
        )));
    }
    rubam::tools::merge::merge_native(&files, &output, force)?;
    Ok(())
}

fn sub_flagstat(args: &[String]) -> Outcome {
    let (_, files) = options(args, "", "@", &COMMON[1..])?;
    let [input] = files.as_slice() else {
        return usage("usage: flagstat INPUT");
    };
    rubam::tools::flagstat::flagstat_native(input, &mut std::io::stdout().lock())?;
    Ok(())
}

fn sub_idxstats(args: &[String]) -> Outcome {
    let (_, files) = options(args, "", "@", &COMMON[1..])?;
    let [input] = files.as_slice() else {
        return usage("usage: idxstats INPUT");
    };
    rubam::tools::idxstats::idxstats_native(input, &mut std::io::stdout().lock())?;
    Ok(())
}

fn sub_calmd(args: &[String]) -> Outcome {
    let (_, files) = options(args, "b", "@", &COMMON[1..])?;
    let [input, reference] = files.as_slice() else {
        return usage("usage: calmd [-b] INPUT REFERENCE, writes BAM to standard output");
    };
    let mut writer = noodles::bam::io::Writer::new(std::io::stdout().lock());
    rubam::tools::calmd::calmd_native_to(input, reference, &mut writer)?;
    use std::io::Write;
    writer.into_inner().finish()?.flush()?;
    Ok(())
}

fn sub_faidx(args: &[String]) -> Outcome {
    let (_, files) = options(args, "", "", &[])?;
    let Some((fasta, regions)) = files.split_first() else {
        return usage("usage: faidx FASTA [REGION ...]");
    };
    if regions.is_empty() {
        rubam::tools::faidx::faidx_index_only(fasta)?;
    }
    for r in regions {
        let (header, seq) = rubam::tools::faidx::faidx_subseq(fasta, r)?;
        println!(">{header}");
        for line in seq.as_bytes().chunks(60) {
            println!("{}", String::from_utf8_lossy(line));
        }
    }
    Ok(())
}

fn sub_depth(args: &[String]) -> Result<(), Box<dyn std::error::Error>> {
    use std::{
        fs::File,
        io::{BufRead, BufReader, BufWriter, Write},
        path::Path,
    };
    let mut reference = None;
    let (mut region, mut bed, mut output, mut input) = (None, None, None, None);
    let (mut mapq, mut bq, mut max, mut threads, mut zero) = (0, 13, 8000, 4usize, false);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let mut value = || it.next().map(String::as_str).ok_or("missing argument");
        match arg.as_str() {
            "-r" => region = Some(value()?),
            "-b" => bed = Some(value()?),
            "-T" | "--reference" => reference = Some(value()?),
            "-o" => output = Some(value()?),
            "-q" => bq = value()?.parse()?,
            "-Q" => mapq = value()?.parse()?,
            "-d" => max = value()?.parse()?,
            "-@" | "-n" => threads = value()?.parse()?,
            "-a" | "-aa" => zero = true,
            "-h" | "--help" => {
                println!("depth [-a] [-q BQ] [-Q MAPQ] [-d MAX] [-@ N] [-r CHR:START-END | -b BED] [-o OUT] [-T REF.fa] BAM|CRAM");
                return Ok(());
            }
            s if !s.starts_with('-') && input.is_none() => input = Some(s),
            _ => return Err("unknown option or extra input".into()),
        }
    }
    if threads == 0 || (bed.is_some() && region.is_some()) {
        return Err("use positive threads and only one of -b and -r".into());
    }
    let input = input.ok_or("missing BAM")?;
    let cram = rubam::cram::is_cram(input);
    let h = if cram {
        rubam::cram::read_header(rubam::cram::open(input, reference)?.get_mut())?
    } else {
        rubam::common::read_header_indexed(&mut rubam::common::open_indexed(input)?)?
    };
    let refs = h.reference_sequences();
    let mut regions: Vec<(usize, u64, u64)> = Vec::new();
    let tid = |name: &str| {
        refs.get_index_of(name.as_bytes())
            .ok_or("unknown reference")
    };
    if let Some(b) = bed {
        for line in BufReader::new(File::open(b)?).lines() {
            let line = line?;
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track ")
                || line.starts_with("browser ")
            {
                continue;
            }
            let mut fields = line.split('\t');
            let id = tid(fields.next().ok_or("missing BED chromosome")?)?;
            let start: u64 = fields.next().ok_or("missing BED start")?.parse()?;
            let end: u64 = fields.next().ok_or("missing BED end")?.parse()?;
            if start > end {
                return Err("reversed BED interval".into());
            }
            if start < end {
                regions.push((id, start + 1, end));
            }
        }
    } else if let Some(r) = region {
        let r = rubam::common::parse_region(r, |n| refs.contains_key(n))?;
        let id = refs.get_index_of(r.name()).ok_or("unknown reference")?;
        let length = refs[id].length().get();
        let range = r.interval();
        regions.push((
            id,
            range.start().map_or(1, usize::from) as u64,
            range.end().map_or(length, |p| p.get().min(length)) as u64,
        ));
    } else {
        regions.extend(
            refs.values()
                .enumerate()
                .map(|(i, r)| (i, 1, r.length().get() as u64)),
        );
    }
    regions.sort_unstable();
    let mut merged: Vec<(usize, u64, u64)> = Vec::new();
    for (id, a, b) in regions {
        if a == 0 || b < a || b > refs[id].length().get() as u64 {
            return Err("invalid interval".into());
        }
        if let Some(last) = merged.last_mut() {
            if last.0 == id && a <= last.2 + 1 {
                last.2 = last.2.max(b);
                continue;
            }
        }
        merged.push((id, a, b));
    }
    let print = |sink: &mut dyn Write| -> std::io::Result<()> {
        let mut out = BufWriter::new(sink);
        for (id, start, end) in merged {
            let chrom = refs
                .get_index(id)
                .and_then(|(name, _)| std::str::from_utf8(name).ok())
                .ok_or_else(|| std::io::Error::other("invalid reference name"))?;
            for lo in (start..=end).step_by(1000000) {
                let (pos, depth) = if cram {
                    rubam::cram::depths(
                        input,
                        reference,
                        chrom,
                        lo,
                        (lo + 999999).min(end),
                        1,
                        mapq,
                        bq,
                        if max == 0 { u32::MAX } else { max },
                    )?
                } else {
                    rubam::depth::compute_depths_native(
                        input,
                        chrom,
                        lo,
                        (lo + 999999).min(end),
                        1,
                        mapq,
                        bq,
                        if max == 0 { u32::MAX } else { max },
                        threads,
                    )
                    .map_err(std::io::Error::other)?
                };
                for (p, d) in pos.into_iter().zip(depth) {
                    if zero || d > 0 {
                        writeln!(out, "{chrom}\t{p}\t{d}")?;
                    }
                }
            }
        }
        out.flush()
    };
    match output.filter(|p| *p != "-") {
        None => print(&mut std::io::stdout())?,
        Some(path) => {
            let path = Path::new(path);
            if path.try_exists()? {
                for p in [Some(input), bed, reference].into_iter().flatten() {
                    if rubam::common::is_same_file(path, Path::new(p))? {
                        return Err("output aliases input".into());
                    }
                }
            }
            rubam::common::publish(path, |file| print(file))?;
        }
    }
    Ok(())
}

fn transform(cmd: &str, args: &[String]) -> Outcome {
    use rubam::tools::transforms::*;
    const HELP:&str="fastq [-1 R1.fq [-2 R2.fq] [-s single.fq]] input.bam\nfasta [-o output.fa] input.bam\nreheader -o output.bam header.sam input.bam\nsplit -f pattern input.bam\nquickcheck [-u] input ...";
    if args.iter().any(|a| matches!(a.as_str(), "-h" | "--help")) {
        println!("{HELP}");
        return Ok(());
    }
    let mut files = vec![];
    let (mut output, mut second, mut single) = (None, None, None);
    let mut unmapped = false;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let mut value = || match it.next() {
            Some(v) => Ok(v.as_str()),
            None => usage(format!("option {arg} needs a value")),
        };
        match (cmd, arg.as_str()) {
            ("fastq", "-1") | ("fastq" | "fasta" | "reheader", "-o") | ("split", "-f") => {
                output = Some(value()?)
            }
            ("fastq", "-2") => second = Some(value()?),
            ("fastq", "-s") => single = Some(value()?),
            ("quickcheck", "-u") => unmapped = true,
            (_, s) if !s.starts_with('-') => files.push(s),
            _ => return usage(HELP),
        }
    }
    match (cmd, files.as_slice()) {
        ("quickcheck", [_, ..]) => {
            if files.iter().any(|p| !quickcheck(p, unmapped)) {
                return Err(Failure::Run("invalid or incomplete input".into()));
            }
        }
        ("fasta" | "fastq", [input]) => {
            export_reads(input, output, second, single, cmd == "fastq")?;
        }
        ("reheader", [header, input]) => {
            let Some(output) = output else {
                return usage(HELP);
            };
            reheader(input, header, output)?;
        }
        ("split", [input]) => {
            split(input, output.unwrap_or("%*_%#.bam"), "RG")?;
        }
        _ => return usage(HELP),
    }
    Ok(())
}
