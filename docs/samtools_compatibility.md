# Alignment commands in 0.6.1

[Guide index](README.md) · [Installing the standalone commands](rust.md#install-the-commands)

## Choose the interface

- `rubam-samtools` is the standalone Rust program. This page lists its
  options. It runs without a Python environment or an external samtools.
- `rubam.tools` exposes file operations as Python functions. Use
  `rubam.get_depths` for a dense depth vector.
- `rubam.compat.pysam.samtools` accepts pysam-style command arguments.
  Its in-process implementation handles selected options of `cat`,
  `depth`, `faidx`, `flagstat`, `fqidx`, `head`, `idxstats`, `index`,
  `merge`, `mpileup`, `quickcheck`, `sort` and `view`. Unsupported
  requests can invoke samtools on `PATH`. `RUBAM_SAMTOOLS` selects an
  explicit executable when external commands are allowed.
- `rubam.samtools` is a separate subprocess interface. Use the
  [native-only setting](bcftools_compatibility.md#running-without-external-tools)
  to prevent external execution.

To capture text in Python and require in-process execution, use

```python
from rubam.compat import pysam

report = pysam.samtools.flagstat("sample.bam", native_only=True)
print(report, end="")
```

## Standalone depth

An unknown option or value is an error with exit code 2.

`rubam-samtools depth` accepts a single indexed BAM or CRAM. It writes one row
per selected position with tab-separated reference, one-based position and
depth. See [reader and reference requirements](alpha.md#cram-reader-contracts).

```sh
rubam-samtools depth -q 13 -Q 0 -a -r chr1:1-100 in.bam
rubam-samtools depth -q 13 -Q 0 -b targets.bed -o out.tsv in.bam
```

| Option | Behavior |
| --- | --- |
| No region | Process references in header order, in blocks of up to one million positions |
| `-r` | One reference or `chrom:start-end`, one-based inclusive |
| `-b` | Tab-delimited BED, zero-based half-open. Merge overlapping and adjacent intervals. Cannot be combined with `-r` |
| `-a`, `-aa` | Emit zeros throughout the requested intervals. Both spellings behave identically, including unused references. Omit for positive depths only |
| `-q`, `-Q` | Minimum base and mapping quality, respectively. Defaults are 13 and 0 |
| `-d` | Per-position cap of 8000 by default. Zero disables the cap up to the maximum unsigned 32-bit count |
| `-@`, `-n` | Positive BAM worker count, default 4. CRAM decodes serially |
| `-T`, `--reference` | Indexed FASTA for externally referenced CRAM |
| `-o` | File replaced only after successful output, or `-` for stdout |

The read mask excludes unmapped, secondary, QC-failed and duplicate reads.
Both mates count in an overlap. Deletions and reference skips add no bases.
There is no custom mask, header output or multi-BAM mode. Check filters,
zero rows, mate handling and the depth cap before comparing to other tools.

`rubam-depth` remains a separate executable with positional arguments
`BAM CHROM START END` and dense output. Historical results from
`tests/samtools_depth_options/run_matrix.sh` concern that executable.
The current dispatcher has its own tests in `tests/test_cli_samtools.py`.

## Native file operations

All commands below run in Rust. Python callers use `rubam.tools`. The
generic `rubam.samtools` subprocess interface remains a separate API.

| Command | Behavior |
| --- | --- |
| `view -b -q 30 -F 0x904 -o out.bam in.bam chr1:1-100` | Filter by region, MAPQ and flags. SAM on stdout, or BAM with `-b` or a named output. `-c` counts, `-h` adds the header |
| `sort -o out.bam in.bam`, `index in.bam` | Coordinate sort, then BAI, or CSI with `-c` |
| `merge -o out.bam a.bam b.bam` | Merge sorted BAMs with the same references. `-f` replaces an output |
| `flagstat`, `idxstats` | Report flag totals or counts by reference in samtools format |
| `calmd in.bam ref.fa` | Recompute NM and MD |
| `faidx ref.fa chr1:1-20` | Index an uncompressed FASTA and retrieve a subsequence |
| `fastq -1 R1.fq.gz -2 R2.fq.gz -s single.fq in.bam` | Restore primary reads in sequencing orientation. Provide name-collated input for singleton detection |
| `fasta -o reads.fa in.bam` | Export primary sequences with mate suffixes |
| `reheader -o out.bam header.sam in.bam` | Validate reference names, lengths and order and check RG/PG tags against the replacement |
| `split -f 'part-%#.bam' in.bam` | Write one BAM per declared read group. Missing or unknown RG tags fail the job |
| `quickcheck in.bam in.cram` | Check header and BAM or CRAM 3 EOF. Use `-u` to allow empty reference dictionaries. This does not inspect the body |

Use new output paths for these conversions. The program stages files before
publishing them. FASTA and FASTQ default to stdout. Named FASTX files ending
in `.gz` are gzip-compressed. Unavailable qualities use Phred 1. Secondary
and supplementary records are excluded. Primary records are emitted in
input order without grouping duplicate names. A second destination routes
read 2 there. Without a singleton destination unpaired reads go to output 1.
Python `fastq(..., separate_singleton=True)` uses the first path followed
by `.singletons.fastq`, or supply `singleton=path`. Use name-collated inputs
with adjacent mates for paired output.

For split patterns, `%#` or `{index}` gives a zero-based group number. `%!`
or `{RG}` includes the group identifier and can disclose sample information.
Prefer numeric names for shared output. `%*` expands to the input stem
and `%.` to bam. Each output preserves records and metadata for its group.
Index outputs separately if required.
