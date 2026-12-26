#![forbid(unsafe_code)]
#![deny(clippy::unwrap_used)]
//! `rubam bcftools <subcommand>` shadow CLI.
//!
//! Mirrors a subset of the bcftools CLI. Each subcommand dispatches to a
//! function in `rubam::tools::bcftools::<subcmd>`. Unknown or incomplete
//! options are errors.

use std::env;
use std::path::Path;

#[path = "support/args.rs"]
mod args;

use args::{exit_code, options, usage, Failure, Outcome};
use rubam::tools::bcftools::{self, view::OutputFormat};

fn print_top_help() {
    eprintln!(
        "rubam-bcftools — drop-in bcftools subcommand dispatcher\n\n\
         Usage: rubam-bcftools <subcommand> [args...]\n\n\
         Subcommands:\n  \
           view      VCF/BCF region/sample/format filter\n  \
           norm      Split multi-allelic + left-align indels\n  \
           concat    Glue sorted VCFs/BCFs together\n  \
           query     Format-string field extraction\n  \
           index     Build TBI / CSI index\n  \
           sort      Coordinate-sort VCF/BCF [-m BYTES[K|M|G]] [-T DIR]\n  \
           stats     Per-sample summary (Ts/Tv, het/hom, totals)\n"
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
        "view" => sub_view(rest),
        "norm" => sub_norm(rest),
        "concat" => sub_concat(rest),
        "query" => sub_query(rest),
        "index" => sub_index(rest),
        "sort" => sub_sort(rest),
        "stats" => sub_stats(rest),
        other => {
            print_top_help();
            usage(format!("unknown subcommand {other:?}"))
        }
    };
    std::process::exit(exit_code(sub, outcome));
}

/// Destination given with `-o`, and its format from `-O` or its extension.
#[derive(Default)]
struct Output<'a> {
    path: Option<&'a str>,
    format: Option<OutputFormat>,
}

impl<'a> Output<'a> {
    const LONG: [(&'static str, char); 2] = [("output", 'o'), ("output-type", 'O')];

    fn set(&mut self, option: char, value: &'a str) -> Outcome {
        if option == 'o' {
            self.path = Some(value);
            return Ok(());
        }
        // Compression levels are accepted and ignored
        let kind = value.trim_end_matches(|c: char| c.is_ascii_digit());
        self.format = Some(match OutputFormat::from_str(kind) {
            Some(format) => format,
            None if kind == "u" => OutputFormat::Bcf,
            None => return usage(format!("unknown output type {value:?} (use v|z|b)")),
        });
        Ok(())
    }

    fn get(&self) -> Result<(&'a Path, OutputFormat), Failure> {
        let Some(path) = self.path.filter(|p| *p != "-").map(Path::new) else {
            return usage("an output file is required (-o OUTPUT)");
        };
        let format = self.format.unwrap_or_else(|| OutputFormat::from_path(path));
        Ok((path, format))
    }
}

fn with_output<'n>(names: &[(&'n str, char)]) -> Vec<(&'n str, char)> {
    names.iter().copied().chain(Output::LONG).collect()
}

fn one<'a>(files: &[&'a str]) -> Result<&'a str, Failure> {
    match files {
        [input] => Ok(input),
        [] => usage("missing INPUT"),
        _ => usage("expected a single INPUT"),
    }
}

fn sub_view(args: &[String]) -> Outcome {
    let long = with_output(&[
        ("region", 'r'),
        ("regions", 'r'),
        ("samples", 's'),
        ("header-only", 'h'),
        ("no-header", 'H'),
    ]);
    let (opts, files) = options(args, "hH", "rsoO", &long)?;
    let mut output = Output::default();
    let (mut region, mut samples) = (None, None);
    let (mut header_only, mut no_header) = (false, false);
    for (c, v) in opts {
        match c {
            'r' => region = Some(v),
            's' => samples = Some(v.split(',').map(String::from).collect::<Vec<_>>()),
            'h' => header_only = true,
            'H' => no_header = true,
            _ => output.set(c, v)?,
        }
    }
    let input = one(&files)?;
    let (path, format) = output.get()?;
    bcftools::view::view_native(
        input,
        region,
        samples.as_deref(),
        Some(path),
        format,
        header_only,
        no_header,
    )?;
    Ok(())
}

fn sub_norm(args: &[String]) -> Outcome {
    let long = with_output(&[
        ("multiallelics", 'm'),
        ("reference", 'f'),
        ("fasta-ref", 'f'),
    ]);
    let (opts, files) = options(args, "", "mfoO", &long)?;
    let mut output = Output::default();
    let (mut split, mut reference) = (false, None);
    for (c, v) in opts {
        match c {
            'm' if v == "-" => split = true,
            'm' if v == "+" => return usage("joining sites (-m +) is not supported"),
            'm' => return usage(format!("unknown value {v:?} for -m")),
            'f' => reference = Some(Path::new(v)),
            _ => output.set(c, v)?,
        }
    }
    let input = one(&files)?;
    let (path, format) = output.get()?;
    let (total, written, aligned) =
        bcftools::norm::norm_native(input, path, format, split, reference)?;
    eprintln!("norm: {total} in -> {written} out, {aligned} left-aligned");
    Ok(())
}

fn sub_concat(args: &[String]) -> Outcome {
    let (opts, files) = options(args, "", "oO", &Output::LONG)?;
    let mut output = Output::default();
    for (c, v) in opts {
        output.set(c, v)?;
    }
    if files.len() < 2 {
        return usage("needs at least 2 inputs");
    }
    let (path, format) = output.get()?;
    let inputs: Vec<String> = files.into_iter().map(String::from).collect();
    let n = bcftools::concat::concat_native(&inputs, path, format)?;
    eprintln!("concat: wrote {n} records");
    Ok(())
}

fn sub_query(args: &[String]) -> Outcome {
    let long = [("format", 'f'), ("output", 'o')];
    let (opts, files) = options(args, "", "fo", &long)?;
    let mut output = Output::default();
    let mut format = None;
    for (c, v) in opts {
        match c {
            'f' => format = Some(v),
            _ => output.set(c, v)?,
        }
    }
    let input = one(&files)?;
    let Some(format) = format else {
        return usage("-f FORMAT is required");
    };
    let n = bcftools::query::query_native(input, format, output.get()?.0)?;
    eprintln!("query: emitted {n} records");
    Ok(())
}

fn sub_index(args: &[String]) -> Outcome {
    let long = [("csi", 'c'), ("tbi", 't'), ("force", 'f')];
    let (opts, files) = options(args, "ctf", "", &long)?;
    let mut kind = bcftools::index::IndexKind::Tbi;
    let mut force = false;
    for (c, _) in opts {
        match c {
            'c' => kind = bcftools::index::IndexKind::Csi,
            't' => kind = bcftools::index::IndexKind::Tbi,
            _ => force = true,
        }
    }
    let path = bcftools::index::index_native(one(&files)?, kind, force)?;
    eprintln!("index: wrote {}", path.display());
    Ok(())
}

fn sort_memory(value: &str) -> Result<usize, Failure> {
    let (digits, scale) = match value.as_bytes().last() {
        Some(b'k' | b'K') => (&value[..value.len() - 1], 1 << 10),
        Some(b'm' | b'M') => (&value[..value.len() - 1], 1 << 20),
        Some(b'g' | b'G') => (&value[..value.len() - 1], 1 << 30),
        _ => (value, 1),
    };
    digits
        .parse::<usize>()
        .ok()
        .and_then(|n| n.checked_mul(scale))
        .filter(|&n| n > 0)
        .ok_or_else(|| {
            Failure::Usage("expected a positive -m size in bytes or with K, M or G".into())
        })
}

fn sub_sort(args: &[String]) -> Outcome {
    use std::sync::atomic::{AtomicBool, Ordering};
    static CANCELLED: AtomicBool = AtomicBool::new(false);

    let long = with_output(&[("max-mem", 'm'), ("temp-dir", 'T')]);
    let (opts, files) = options(args, "", "oOmT", &long)?;
    let mut output = Output::default();
    let mut limit = bcftools::sort::DEFAULT_MEMORY_LIMIT;
    let mut temp = None;
    for (c, v) in opts {
        match c {
            'm' => limit = sort_memory(v)?,
            'T' if v.is_empty() => return usage("expected a temporary directory after -T"),
            'T' => temp = Some(Path::new(v)),
            _ => output.set(c, v)?,
        }
    }
    let input = one(&files)?;
    let (path, format) = output.get()?;
    // Only the standalone command owns signal handling. Python and Rust
    // callers keep their own handlers and use the same cancellation points.
    ctrlc::set_handler(|| CANCELLED.store(true, Ordering::Relaxed))
        .map_err(|e| Failure::Run(e.to_string()))?;
    let result = bcftools::sort::sort_with_check(input, path, format, limit, temp, || {
        if CANCELLED.load(Ordering::Relaxed) {
            Err(std::io::Error::new(
                std::io::ErrorKind::Interrupted,
                "sort interrupted",
            ))
        } else {
            Ok(())
        }
    });
    if result.is_err() && CANCELLED.load(Ordering::Relaxed) {
        // All sort resources have been dropped before exiting.
        eprintln!("sort: interrupted");
        std::process::exit(130);
    }
    let n = result?;
    eprintln!("sort: wrote {n} records");
    Ok(())
}

fn sub_stats(args: &[String]) -> Outcome {
    let (_, files) = options(args, "", "", &[])?;
    let input = one(&files)?;
    let s = bcftools::stats::stats_native(input)?;
    println!("# rubam-bcftools stats");
    println!("# input: {input}");
    println!("total_records\t{}", s.total_records);
    println!("no_alts\t{}", s.no_alts);
    println!("snps\t{}", s.snps);
    println!("indels\t{}", s.indels);
    println!("mnps\t{}", s.mnps);
    println!("complex\t{}", s.complex);
    println!("transitions\t{}", s.transitions);
    println!("transversions\t{}", s.transversions);
    let ratio = if s.transversions == 0 {
        0.0
    } else {
        s.transitions as f64 / s.transversions as f64
    };
    println!("ts_tv_ratio\t{ratio:.4}");
    println!("# per-sample (sample, hom_ref, het, hom_alt, missing)");
    for (name, ss) in &s.samples {
        println!(
            "sample\t{name}\t{}\t{}\t{}\t{}",
            ss.hom_ref, ss.het, ss.hom_alt, ss.missing
        );
    }
    Ok(())
}
