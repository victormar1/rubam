//! Command lines of the shadow CLIs: an option that is not understood is an
//! error, never a filter that is silently dropped.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SAMTOOLS: &str = env!("CARGO_BIN_EXE_rubam-samtools");
const BCFTOOLS: &str = env!("CARGO_BIN_EXE_rubam-bcftools");

fn fixture(name: &str) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(name);
    path.to_str().unwrap().to_owned()
}

fn directory(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!("rubam_cli_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

fn run(program: &str, args: &[&str]) -> Output {
    Command::new(program).args(args).output().unwrap()
}

fn text(output: &Output) -> String {
    String::from_utf8_lossy(&output.stdout).trim().to_owned()
}

#[test]
fn unreadable_options_exit_with_2() {
    let (bam, vcf) = (
        fixture("example.bam"),
        fixture("data/validation_3sample_100rec.vcf.gz"),
    );
    for args in [
        &["view", "-c", "-z", &bam][..],
        &["view", "-c", "--expr", "mapq>3", &bam],
        &["view", "-c", "-q", "high", &bam],
        &["view", "-c", &bam, "-q"],
        &["flagstat", "-x", &bam],
        &["sort", &bam],
        &["fastq", "--bogus", &bam],
        &["split", &bam, "-f"],
        &["quickcheck"],
        &["nothing"],
    ] {
        let out = run(SAMTOOLS, args);
        assert_eq!(out.status.code(), Some(2), "{args:?}");
        assert!(out.stdout.is_empty(), "{args:?}");
    }
    for args in [
        &["view", "-i", "QUAL>30", "-o", "x.vcf", &vcf][..],
        &["view", "-O", "q", "-o", "x.vcf", &vcf],
        &["norm", "-m", "+any", "-o", "x.vcf", &vcf],
        &["query", "-f", "%POS", "-r", "chr1", "-o", "x.txt", &vcf],
        &["stats", &vcf, &vcf],
    ] {
        let out = run(BCFTOOLS, args);
        assert_eq!(out.status.code(), Some(2), "{args:?}");
    }
    assert!(!Path::new("x.vcf").exists() && !Path::new("x.txt").exists());
}

#[test]
fn short_grouped_and_long_options_agree() {
    let bam = fixture("example.bam");
    let expected = run(SAMTOOLS, &["view", "-c", "-q", "30", "-F", "16", &bam]);
    assert_eq!(expected.status.code(), Some(0));
    for args in [
        &["view", "-cq30", "-F0x10", &bam][..],
        &["view", "--count", "--min-MQ=30", "--excl-flags", "16", &bam],
    ] {
        let out = run(SAMTOOLS, args);
        assert_eq!(out.status.code(), Some(0), "{args:?}");
        assert_eq!(text(&out), text(&expected), "{args:?}");
    }
}

#[test]
fn the_format_follows_the_extension_unless_given() {
    let (dir, vcf) = (
        directory("format"),
        fixture("data/validation_3sample_100rec.vcf.gz"),
    );
    for (name, extra, magic) in [
        ("a.vcf", &[][..], &b"##"[..]),
        ("a.vcf.gz", &[][..], &[0x1f, 0x8b]),
        ("a.bcf", &[][..], &[0x1f, 0x8b]),
        ("a.txt", &["-O", "z"][..], &[0x1f, 0x8b]),
        ("b.bcf", &["-Ov"][..], &b"##"[..]),
    ] {
        let path = dir.join(name);
        let mut args = vec!["view", &vcf, "-o", path.to_str().unwrap()];
        args.extend(extra);
        assert_eq!(run(BCFTOOLS, &args).status.code(), Some(0), "{name}");
        assert!(std::fs::read(&path).unwrap().starts_with(magic), "{name}");
    }
}

#[test]
fn a_failed_run_exits_with_1_and_leaves_no_file() {
    let dir = directory("failure");
    let (input, output) = (dir.join("in.vcf"), dir.join("out.vcf"));
    let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let rows = "chr1\t1\t.\tA\tC\t.\t.\t.\nchr1\tbad\t.\tA\tC\t.\t.\t.\n";
    std::fs::write(&input, format!("{header}{rows}")).unwrap();
    let out = run(
        BCFTOOLS,
        &[
            "view",
            input.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
        ],
    );
    assert_eq!(out.status.code(), Some(1));
    assert!(!out.stderr.is_empty());
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
}

#[test]
fn a_truncated_bam_is_reported_by_every_reader() {
    let dir = directory("truncated");
    let path = dir.join("cut.bam");
    let data = std::fs::read(fixture("example.bam")).unwrap();
    std::fs::write(&path, &data[..data.len() - 28]).unwrap();
    std::fs::copy(fixture("example.bam.bai"), dir.join("cut.bam.bai")).unwrap();
    let path = path.to_str().unwrap();
    let depth = env!("CARGO_BIN_EXE_rubam-depth");
    let view = run(SAMTOOLS, &["view", "-c", path]);
    for out in [view, run(depth, &[path, "chr1", "1", "10"])] {
        assert!(String::from_utf8_lossy(&out.stderr).contains("truncated"));
    }
}
