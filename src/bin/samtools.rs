#![forbid(unsafe_code)]
#![deny(clippy::unwrap_used)]
//! `rubam samtools <subcommand>` shadow CLI.
//!
//! Mirrors a subset of the samtools CLI for drop-in replacement. Each
//! subcommand dispatches to a function in `rubam::tools::<subcmd>`.
//! The full subcommand wiring lands in tasks C2..C5; this skeleton
//! just sets up the dispatcher and `--help`.

use std::env;

fn print_top_help() {
    eprintln!(
        "rubam-samtools — drop-in samtools subcommand dispatcher\n\n\
         Usage: rubam-samtools <subcommand> [args...]\n\n\
         Subcommands:\n  \
           depth     Per-base depth, optionally filtered by BED or region\n  \
           sort      Coordinate-sort a BAM\n  \
           index     Write BAI or CSI (-c) for a sorted BAM\n  \
           view      Region/flag/MAPQ filter and BAM output\n  \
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
    let rc = match sub.as_str() {
        "fasta" | "fastq" | "reheader" | "quickcheck" | "split" => match transform(sub, rest) {
            Ok(()) => 0,
            Err(e) => {
                eprintln!("{sub}: {e}");
                1
            }
        },
        "depth" => match sub_depth(rest) {
            Ok(()) => 0,
            Err(e) => {
                eprintln!("depth: {e}");
                2
            }
        },
        "sort" => sub_sort(rest),
        "index" => sub_index(rest),
        "view" => sub_view(rest),
        "merge" => sub_merge(rest),
        "flagstat" => sub_flagstat(rest),
        "idxstats" => sub_idxstats(rest),
        "calmd" => sub_calmd(rest),
        "faidx" => sub_faidx(rest),
        other => {
            eprintln!("rubam-samtools: unknown subcommand {other:?}");
            print_top_help();
            2
        }
    };
    std::process::exit(rc);
}

// Each sub_* below parses its own argv and calls the corresponding
// rubam::tools::* function. Filled in by tasks C2-C5.

fn sub_sort(args: &[String]) -> i32 {
    // Accepted forms:  sort [-o OUT] [-@ N] IN
    let mut output: Option<String> = None;
    let mut threads: usize = 1;
    let mut input: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-o" => {
                output = args.get(i + 1).cloned();
                if output.is_none() {
                    eprintln!("sort: -o needs an argument");
                    return 2;
                }
                i += 2;
            }
            "-@" => {
                threads = args.get(i + 1).and_then(|s| s.parse().ok()).unwrap_or(1);
                i += 2;
            }
            x if !x.starts_with('-') => {
                input = Some(x.to_string());
                i += 1;
            }
            other => {
                eprintln!("sort: unknown arg {other}");
                return 2;
            }
        }
    }
    let Some(input) = input else {
        eprintln!("sort: missing INPUT");
        return 2;
    };
    let Some(output) = output else {
        eprintln!("sort: missing -o OUTPUT");
        return 2;
    };
    if let Err(e) = rubam::tools::sort::sort_with_options(&input, &output, threads, 64 << 20, None)
    {
        eprintln!("sort: {e}");
        return 1;
    }
    0
}

fn sub_index(args: &[String]) -> i32 {
    let mut input: Option<String> = None;
    let mut csi = false;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-c" | "--csi" => {
                csi = true;
                i += 1;
            }
            x if !x.starts_with('-') => {
                input = Some(x.to_string());
                i += 1;
            }
            other => {
                eprintln!("index: unknown arg {other}");
                return 2;
            }
        }
    }
    let Some(input) = input else {
        eprintln!("index: missing INPUT");
        return 2;
    };
    if let Err(e) = if csi {
        rubam::tools::index::index_csi(&input)
    } else {
        rubam::tools::index::index_native(&input)
    } {
        eprintln!("index: {e}");
        return 1;
    }
    0
}
fn sub_view(args: &[String]) -> i32 {
    let mut input: Option<String> = None;
    let mut output: Option<String> = None;
    let mut region: Option<String> = None;
    let mut count_only = false;
    let mut want_bam_out = false;
    let mut min_mapq: u8 = 0;
    let mut flag_required: u16 = 0;
    let mut flag_filtered: u16 = 0;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-c" => {
                count_only = true;
                i += 1;
            }
            "-b" => {
                want_bam_out = true;
                i += 1;
            }
            "-o" => {
                output = args.get(i + 1).cloned();
                if output.is_none() {
                    eprintln!("view: -o needs an argument");
                    return 2;
                }
                i += 2;
            }
            "-q" => {
                min_mapq = args.get(i + 1).and_then(|s| s.parse().ok()).unwrap_or(0);
                i += 2;
            }
            "-f" => {
                flag_required = args.get(i + 1).and_then(|s| parse_flag(s)).unwrap_or(0);
                i += 2;
            }
            "-F" => {
                flag_filtered = args.get(i + 1).and_then(|s| parse_flag(s)).unwrap_or(0);
                i += 2;
            }
            x if !x.starts_with('-') => {
                if input.is_none() {
                    input = Some(x.to_string());
                } else {
                    region = Some(x.to_string());
                }
                i += 1;
            }
            other => {
                eprintln!("view: unknown arg {other}");
                return 2;
            }
        }
    }
    let _ = want_bam_out; // we always emit BAM when output is given.
    let Some(input) = input else {
        eprintln!("view: missing INPUT");
        return 2;
    };
    match rubam::tools::view::view_native(
        &input,
        region.as_deref(),
        output.as_deref(),
        min_mapq,
        flag_required,
        flag_filtered,
        count_only,
    ) {
        Ok(n) => {
            if count_only {
                println!("{n}");
            }
            0
        }
        Err(e) => {
            eprintln!("view: {e}");
            1
        }
    }
}

/// Parse a SAM flag value: accepts decimal or 0x-prefixed hex.
fn parse_flag(s: &str) -> Option<u16> {
    if let Some(stripped) = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        u16::from_str_radix(stripped, 16).ok()
    } else {
        s.parse().ok()
    }
}

fn sub_merge(args: &[String]) -> i32 {
    if args.len() < 2 {
        eprintln!("merge: usage: merge OUTPUT INPUT [INPUT ...]");
        return 2;
    }
    let output = args[0].clone();
    let inputs: Vec<&str> = args[1..].iter().map(|s| s.as_str()).collect();
    if let Err(e) = rubam::tools::merge::merge_native(&inputs, &output, true) {
        eprintln!("merge: {e}");
        return 1;
    }
    0
}
fn sub_flagstat(args: &[String]) -> i32 {
    let Some(input) = args.first() else {
        eprintln!("flagstat: missing INPUT");
        return 2;
    };
    let stdout = std::io::stdout();
    let mut out = stdout.lock();
    if let Err(e) = rubam::tools::flagstat::flagstat_native(input, &mut out) {
        eprintln!("flagstat: {e}");
        return 1;
    }
    0
}

fn sub_idxstats(args: &[String]) -> i32 {
    let Some(input) = args.first() else {
        eprintln!("idxstats: missing INPUT");
        return 2;
    };
    let stdout = std::io::stdout();
    let mut out = stdout.lock();
    if let Err(e) = rubam::tools::idxstats::idxstats_native(input, &mut out) {
        eprintln!("idxstats: {e}");
        return 1;
    }
    0
}
fn sub_calmd(args: &[String]) -> i32 {
    // Accepted: calmd [-b] INPUT REFERENCE — output goes to stdout (BAM).
    let mut input: Option<String> = None;
    let mut reference: Option<String> = None;
    let mut emit_bam = false;
    for a in args {
        match a.as_str() {
            "-b" => emit_bam = true,
            x if !x.starts_with('-') => {
                if input.is_none() {
                    input = Some(x.to_string());
                } else if reference.is_none() {
                    reference = Some(x.to_string());
                } else {
                    eprintln!("calmd: unexpected positional arg {x:?}");
                    return 2;
                }
            }
            other => {
                eprintln!("calmd: unknown arg {other}");
                return 2;
            }
        }
    }
    let _ = emit_bam; // we always emit BAM in v0.2
    let Some(input) = input else {
        eprintln!("calmd: missing INPUT");
        return 2;
    };
    let Some(reference) = reference else {
        eprintln!("calmd: missing REFERENCE");
        return 2;
    };

    let stdout = std::io::stdout();
    let mut out = stdout.lock();
    let mut writer = noodles::bam::io::Writer::new(&mut out);
    if let Err(e) = rubam::tools::calmd::calmd_native_to(&input, &reference, &mut writer)
        .and_then(|_| writer.into_inner().finish().map(|_| ()))
    {
        eprintln!("calmd: {e}");
        return 1;
    }
    0
}

fn sub_faidx(args: &[String]) -> i32 {
    // Accepted: faidx FASTA [REGION ...]
    let Some(fasta) = args.first() else {
        eprintln!("faidx: missing FASTA");
        return 2;
    };
    let regions = &args[1..];
    if regions.is_empty() {
        if let Err(e) = rubam::tools::faidx::faidx_index_only(fasta) {
            eprintln!("faidx: {e}");
            return 1;
        }
        return 0;
    }
    for r in regions {
        match rubam::tools::faidx::faidx_subseq(fasta, r) {
            Ok((header, seq)) => {
                println!(">{header}");
                println!("{seq}");
            }
            Err(e) => {
                eprintln!("faidx: {e}");
                return 1;
            }
        }
    }
    0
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
        rubam::cram::open(input, reference)?.read_header()?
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
        let (name, range) = r.rsplit_once(':').unwrap_or((r, ""));
        let id = tid(name)?;
        if range.is_empty() {
            regions.push((id, 1, refs[id].length().get() as u64));
        } else {
            let (start, end) = range.split_once('-').ok_or("expected CHR:START-END")?;
            regions.push((id, start.parse()?, end.parse()?));
        }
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
    let mut temp = None;
    let sink: Box<dyn Write> = if let Some(path) = output.filter(|p| *p != "-") {
        let path = Path::new(path);
        if path.try_exists()? {
            for p in [Some(input), bed, reference].into_iter().flatten() {
                if same_file::is_same_file(path, p)? {
                    return Err("output aliases input".into());
                }
            }
        }
        let f = tempfile::NamedTempFile::new_in(path.parent().unwrap_or(Path::new(".")))?;
        let file = f.reopen()?;
        temp = Some((f, path));
        Box::new(file)
    } else {
        Box::new(std::io::stdout())
    };
    let mut out = BufWriter::new(sink);
    for (id, start, end) in merged {
        let chrom =
            std::str::from_utf8(refs.get_index(id).ok_or("invalid reference ID")?.0.as_ref())?;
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
                )?
            };
            for (p, d) in pos.into_iter().zip(depth) {
                if zero || d > 0 {
                    writeln!(out, "{chrom}\t{p}\t{d}")?;
                }
            }
        }
    }
    out.flush()?;
    drop(out);
    if let Some((f, path)) = temp {
        f.persist(path)?;
    }
    Ok(())
}

fn transform(cmd: &str, args: &[String]) -> Result<(), Box<dyn std::error::Error>> {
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
        let mut value = || it.next().map(String::as_str).ok_or("missing option value");
        match (cmd, arg.as_str()) {
            ("fastq", "-1") | ("fastq" | "fasta" | "reheader", "-o") | ("split", "-f") => {
                output = Some(value()?)
            }
            ("fastq", "-2") => second = Some(value()?),
            ("fastq", "-s") => single = Some(value()?),
            ("quickcheck", "-u") => unmapped = true,
            (_, s) if !s.starts_with('-') => files.push(s),
            _ => return Err(HELP.into()),
        }
    }
    match (cmd, files.as_slice()) {
        ("quickcheck", [_, ..]) => {
            if files.iter().any(|p| !quickcheck(p, unmapped)) {
                return Err("invalid or incomplete input".into());
            }
        }
        ("fasta" | "fastq", [input]) => {
            export_reads(input, output, second, single, cmd == "fastq")?;
        }
        ("reheader", [header, input]) => {
            reheader(input, header, output.ok_or(HELP)?)?;
        }
        ("split", [input]) => {
            split(input, output.unwrap_or("%*_%#.bam"), "RG")?;
        }
        _ => return Err(HELP.into()),
    }
    Ok(())
}
