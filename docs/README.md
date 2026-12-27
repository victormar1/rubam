# rubam 0.6.1 user guide

## First run

Install in a virtual environment and run the check outside the repository.

```sh
python -m pip install "rubam==0.6.1"
python -m rubam.smoke_test
rubam doctor
```

The smoke test needs no user files or external HTS executables. It checks a
bundled BAM and exercises three native bcftools commands on a temporary VCF.
[Wheel platforms and troubleshooting](wheel_smoke_test.md) covers missing
extensions, mixed versions and installing from a checkout.

## Choose a reader

| Task | Start with | What to provide |
|---|---|---|
| Measure coverage | [`rubam.get_depths` and analytics](alpha.md#analytics-and-memory-budgets) | Coordinate-sorted BAM with BAI or CSI, or CRAM with CRAI |
| Read or count alignments | [`rubam.AlignmentFile`](alpha.md#cram-reader-contracts) | BAM or CRAM. Sequential reads work without an index. Supply the matching indexed FASTA for external references |
| Work with code using pysam | [`rubam.compat.pysam`](pysam_compatibility_matrix.md) | Import the compatibility module for SAM, CRAM writing and pysam-style objects |
| Iterate, filter or export variants | [`rubam.VariantFile`](alpha.md#streaming-indexed-variants) | Plain or gzip VCF for sequential reads. Regional queries need BGZF VCF with TBI or CSI, or BCF with CSI |
| Sort a large variant file | [`rubam.tools.bcftools.sort`](alpha.md#sorting-vcf-and-bcf-on-disk) | An input, a distinct output and enough disk space for temporary runs |
| Investigate a malformed VCF | [`rubam.repair_vcf`](alpha.md#recovering-text-vcf) | The original text VCF and a new BGZF output name |
| Build a Rust application | [`rubam::api`](rust.md) | A Cargo project. The default Rust library works without Python |

## Coordinates and filters

To select bases 101 through 200 of `chr1`, use the arguments below.

| Interface | Example | End coordinate |
|---|---|---|
| Alignment and variant queries | `file.fetch("chr1", 100, 200)` | Excluded, zero-based |
| Counts on an alignment handle | `file.count("chr1", 100, 200)` | Excluded, zero-based |
| Variant export | `file.export_region("chr1", 100, 200, "out.bcf")` | Excluded, zero-based |
| Inclusive variant queries | `file.fetch_1based("chr1", 101, 200)` | Included, one-based |
| Coverage, pileup and read count functions | `rubam.get_depths("in.bam", "chr1", 101, 200)` | Included, one-based |
| BED row | `chr1`, `100`, `200` separated by tabs | Excluded, zero-based |
| Region string | `chr1:101-200` | Included, one-based |

Overlapping reads and long variants can appear in both adjacent windows.
A record's start can precede the requested window.

`AlignmentFile.count` defaults to `read_callback="nofilter"`. The free
`count_reads` function excludes unmapped, secondary, QC-failed and duplicate
records by default (mask `0x704`). To compare counts using those exclusions,
use the same bases and request the mask on the handle.

```python
import rubam

with rubam.AlignmentFile("sample.bam", "rb") as bam:
    selected = bam.count("chr1", 100, 200, read_callback="all")
assert selected == rubam.count_reads("sample.bam", "chr1", 101, 200)
```

## Choose a command interface

| Entry point | Installation | Execution |
|---|---|---|
| `rubam` | Python wheel | `depth`, `depth-bed`, `pileup`, `count`, `flagstat`, `panel`, `doctor` and `verify-export`. Use `rubam COMMAND --help` for flags |
| `rubam.tools` and `rubam.tools.bcftools` | Python wheel | Rust functions with Python arguments |
| `rubam.compat.pysam.samtools` and `rubam.compat.pysam.bcftools` | Python wheel | Supported options run in the extension. Other requests can use external tools |
| `rubam.samtools` and `rubam.bcftools` | Python wheel plus a matching executable | Legacy subprocess wrappers |
| `rubam-samtools`, `rubam-bcftools`, `rubam-depth`, `rubam-synth-bam` | [Cargo](rust.md#install-the-commands) | Standalone binaries with their own syntax |

For a single compatibility call, pass `native_only=True`. To reject external
commands throughout the process, set `RUBAM_NATIVE_ONLY=1`. Run `rubam doctor`
to check the policy and detected programs. Consult the
[samtools options](samtools_compatibility.md) and
[bcftools options](bcftools_compatibility.md) before substituting a command.

## Keeping results reliable

- [Read and write contracts](alpha.md) cover indexes, query lifetimes, reference
  checks, memory limits and errors that arrive during iteration.
- [Sample selection](alpha.md#selecting-and-checking-variants) explains which
  fields are removed and which identifying fields can remain.
- [Migration notes](regressions.md) list older results worth checking again.
- [VCF conformance](vcf_conformance_matrix.md), [Windows paths](windows_native_stress.md),
  [wheel tests](wheel_smoke_test.md) and [benchmarks](benchmarks.md) describe
  the test inputs, results and limits.
- [Contributing](https://github.com/victormar1/rubam/blob/main/CONTRIBUTING.md)
  explains how to build and run the suites. [Release notes](../CHANGELOG.md)
  list changes by version.
