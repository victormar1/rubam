# 🦀 rubam — fast, native, Windows-ready BAM/VCF toolkit

[![CI](https://github.com/victormar1/rubam/actions/workflows/integration.yaml/badge.svg)](https://github.com/victormar1/rubam/actions/workflows/integration.yaml)
[![Wheels](https://github.com/victormar1/rubam/actions/workflows/wheel-smoke-test.yml/badge.svg)](https://github.com/victormar1/rubam/actions/workflows/wheel-smoke-test.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/victormar1/rubam/blob/main/LICENSE)
![Python](https://img.shields.io/badge/python-3.8%20–%203.13-blue)
![Platforms](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS%20%7C%20Windows-informational)

`rubam` is a Rust BAM/VCF analysis library with Python bindings and native wheels for Windows, Linux and macOS. BAM depth and selected count and coverage operations are tested against samtools or pysam under the conditions below. Some compatibility wrappers require external tools. See the [API compatibility matrix](https://github.com/victormar1/rubam/blob/main/docs/pysam_compatibility_matrix.md) for limitations. CRAM supports sequential reading and indexed count, depth and pileup. Codec coverage is experimental.

> **Before sharing variant data**
>
> `AlignmentFile.fetch` and `VariantFile.fetch` use **zero-based, end-exclusive** coordinates since 0.4.0. For inclusive VCF positions use `fetch_1based(contig, first, last)`. Depth functions remain one-based inclusive. See [migration notes](https://github.com/victormar1/rubam/blob/main/docs/regressions.md).
>
> Released versions through 0.3.13 silently retain all samples when calling `VariantFile.subset_samples()` or `drop_samples()`. Version 0.4.0 implements selection before iteration and removes custom header records and INFO values other than END. Verify the header, sample columns and other identifying metadata independently before sharing any output.

> Originally forked from [`rustbam`](https://github.com/shahcompbio/rustbam) (Choi *et al.*). `rubam` is now an independent project: pure-Rust backend ([`noodles`](https://github.com/zaeleus/noodles)), expanded API, cross-platform CI and comparative benchmarks.

## Why rubam

| Capability | `pysam` | `samtools` CLI | `mosdepth` | **`rubam`** |
|---|:--:|:--:|:--:|:--:|
| Native Windows wheel | ❌ | ❌ | ❌ | ✅ |
| Multi-threaded depth | ❌ (GIL) | ⚠ partial | ❌ | ✅ |
| Python API | ✅ | ❌ | ❌ | ✅ |
| CRAM support | ✅ | ✅ | ✅ | ⚠ Read and coverage |
| Pure-Rust (no C dep) | ❌ | n/a | ❌ | ✅ |
| `pip install` "just works" on Windows | ❌ | n/a | ❌ | ✅ |

## Speed

### Synthetic 10 Mb chr20, 30× coverage, 3 reps best-of

| Tool | 1 thread | 8 threads | vs pysam @ 8t |
|---|---:|---:|---:|
| **rubam** | **4.14 s** | **1.51 s** | **6.0×** |
| samtools depth | 8.34 s | 5.79 s | 1.6× |
| pysam | 8.95 s | 9.11 s (GIL) | 1.0× |
| mosdepth | 15.32 s | 13.88 s | 0.66× |

### Real WGS — HG002 GIAB 2x250bp full chr20 (64.4 Mb, ~30× coverage)

Scaling sweep at threads {1, 2, 4, 8, 16}, 3 reps best-of (lower = better):

| Tool | 1t | 2t | 4t | 8t | 16t |
|---|---:|---:|---:|---:|---:|
| **rubam** | 60.4 s | 35.3 s | **21.8 s** | **17.1 s** | **17.1 s** |
| samtools depth | 89.7 s | 43.5 s | 44.1 s | 43.8 s | 45.2 s |
| pysam | 109.7 s | 110.7 s | 111.5 s | 109.4 s | 111.1 s (GIL) |
| mosdepth | 36.7 s | 36.8 s | 36.7 s | 36.3 s | 37.1 s |

rubam scales 3.5× from 1 → 8 threads, then **saturates at 8t** (I/O-bound). samtools scales only 1 → 2 threads. pysam and mosdepth are flat. **At 8 threads, rubam beats every competitor**: 6.4× pysam, 2.6× samtools, 2.1× mosdepth.

### PacBio HiFi long reads — HG002 chr20 1-10 Mb

| Tool | 1 thread | 8 threads | vs pysam @ 8t |
|---|---:|---:|---:|
| **rubam** | **5.3 s** | **1.9 s** | **5.6×** |
| samtools depth | 9.7 s | 5.8 s | 1.8× |
| pysam | 10.6 s | 10.5 s | 1.0× |
| mosdepth | 19.0 s | 19.0 s | 0.55× |

→ rubam handles long-read CIGAR (rich D/I/=) without slowdown.

### RNA-seq spliced reads — synthetic chr20 1-10 Mb, 5% reads with `aM bN cM` CIGAR (intron skip)

| Tool | 1 thread | 8 threads | vs pysam @ 8t |
|---|---:|---:|---:|
| **rubam** | **4.6 s** | **2.3 s** | **4.8×** |
| samtools depth | 8.3 s | 5.8 s | 1.9× |
| pysam | 11.0 s | 10.8 s | 1.0× |

→ rubam correctly skips reference-skip ops (`N`) without crashing; throughput is unchanged vs unspliced data. mosdepth not run on spliced data.

All numbers are best-of-3 wall-clock on the datasets named in each table heading.

## Rust API (for downstream crates)

`rubam` is also a [crate](https://crates.io/crates/rubam) (Rust 1.91 or later). Add it to your `Cargo.toml`:

```toml
[dependencies]
rubam = "0.6.0"
```

…and use the pure-Rust types directly (no Python, no pyo3):

```rust
use rubam::api::{AlignmentFile, Aux};

fn count_reverse_reads(bam_path: &str) -> rubam::api::Result<usize> {
    let mut bam = AlignmentFile::open(bam_path)?;
    let mut n = 0;
    for r in bam.records() {
        if r?.is_reverse() {
            n += 1;
        }
    }
    Ok(n)
}

fn extract_split_reads(bam_path: &str) -> rubam::api::Result<Vec<String>> {
    let mut bam = AlignmentFile::open(bam_path)?;
    let mut sa_tags = Vec::new();
    for r in bam.records() {
        let r = r?;
        if let Ok(Aux::String(s)) = r.aux(b"SA") {
            sa_tags.push(s.to_owned());
        }
    }
    Ok(sa_tags)
}
```

API surface:

| Type | Methods |
|---|---|
| `AlignmentFile` | `open(path)`, `header()`, `records()`, `fetch(contig, start, end)`, `fetch_with_index(contig, start, end, index)` |
| `Header` | `target_count`, `tid2name(tid)`, `target_len(tid)`, `target_names()` |
| `AlignedSegment` | `qname`, `tid`, `pos`, `mapq`, `seq`, `qual` (raw phred), `seq_len`, 12 flag accessors, `cigar()`, `aux(tag)` |
| `Cigar` | enum with `Match/Ins/Del/RefSkip/Equal/Diff/SoftClip/HardClip/Pad`, each `(u32)` |
| `Aux<'a>` | enum with 18 variants (`Char`, `I8`/`U8`/.../`U32`, `Float`/`Double`, `String`, `HexByteArray`, 8 `Array*`) |

Drop-in replacement for `rust_htslib::bam::Reader::from_path` for codebases that iterate linearly.

## Correctness

`rubam` is bit-exact against `samtools depth -a` over **5 × 10⁶ positions** across five datasets, including whole-chromosome chr1:

| Dataset | Positions | rubam vs samtools |
|---|---:|:---:|
| Synthetic chr20 30× WGS | 1 000 000 | **0 mismatches** ✅ |
| Synthetic chr20 spliced (5 % CIGAR `N`) | 1 000 000 | **0 mismatches** ✅ |
| HG002 GIAB 2×250bp chr20 | 1 000 000 | **0 mismatches** ✅ |
| HG002 PacBio HiFi chr20 | 1 000 000 | **0 mismatches** ✅ |
| HG002 GIAB 2×250bp **whole chr1** (249 Mb) | 1 000 000 | **0 mismatches** ✅ |
| **Total** | **5 000 000** | **0 / 5 M ✅** |

VCF-side correctness vs `pysam.VariantFile`: **319 349 / 319 349 = 100.00 %** on the GIAB HG002 truth chr1 (319 k records, 13 MB BGZF).

Cross-tool correctness vs system `bcftools`: **100 %** on `view`, `query`, `sort`.

## Install

```bash
pip install rubam
```

Pre-built wheels are published for Linux, macOS and Windows; a single
`abi3` wheel per OS covers CPython 3.8 → 3.13. No `htslib`, no compiler,
no WSL required — `pip install rubam` just works on Windows.

The NumPy return path (`get_depths_numpy`) needs NumPy at runtime:

```bash
pip install rubam[numpy]
```

## Quick start

```python
import rubam

positions, depths = rubam.get_depths(
    "sample.bam", "chr1", 1_000_000, 1_001_000,
    step=1, min_mapq=20, min_bq=20,
    max_depth=8000, num_threads=12,
)
```

CLI:

```bash
rubam depth sample.bam chr1 1000000 1001000 -n 12 -Q 20 -q 20 > depth.tsv
```

## Use it as pysam

Starting with 0.5.0, `rubam.compat.pysam` implements the Python interface of
pysam 0.24.1 on Linux, macOS and Windows. The rest of `rubam` keeps its own API.

```sh
pip install "rubam>=0.6.0"
```

```python
from rubam.compat import pysam                # instead of "import pysam"

from rubam.compat import install_as_pysam     # for the packages that import pysam
install_as_pysam()
```

| | |
|---|---|
| Files | SAM, BAM, CRAM, VCF, BCF, tabix, FASTA, FASTQ, BGZF, read and written. Reading from HTTP, S3 and GCS |
| samtools commands without samtools | `cat`, `depth`, `faidx`, `flagstat`, `fqidx`, `head`, `idxstats`, `index`, `merge`, `mpileup`, `quickcheck`, `sort`, `view` |
| bcftools commands in the Python extension | `index`, `query` and simple `view` calls on local files |
| Other commands and options | Use the external program on `PATH` or the configured `RUBAM_SAMTOOLS` or `RUBAM_BCFTOOLS`. Strict mode blocks this fallback. |
| `save_stdout=` | Also gets what `sort`, `view` or `faidx` write to `-`. pysam 0.24.1 leaves the file empty |
| Not covered | `cimport pysam` from Cython, writing to a remote file, writing CRAM 1 |

## Changes in 0.6.0

For wide VCF files, `rubam.VariantFile(path, threads=4)` groups several
rows per worker and limits read-ahead across workers. Sample selection
keeps the original column order. See [parallel variant reads](https://github.com/victormar1/rubam/blob/v0.6.0/docs/alpha.md#multi-threaded-variants)
for memory limits and cursor behavior.

For CRAM files backed by a FASTA, pass `reference_filename` to both Python
readers. The compatibility reader now checks the required reference during
`count()` and `find_introns()` as it does during iteration. A missing reference
or a mismatch with a stored slice checksum raises an error. See the
[CRAM checks and interface differences](https://github.com/victormar1/rubam/blob/v0.6.0/docs/alpha.md#cram-reader-contracts).

With `rubam.compat.pysam`, the wheel can index a BGZF file, list sample
names and extract fields without a separate bcftools installation.

```python
from rubam.compat import pysam

positions = pysam.bcftools.query("-f", r"%CHROM\t%POS\n", "input.vcf.gz", native_only=True)
```

Run `rubam doctor` to see the supported options and detected programs.
Set `RUBAM_NATIVE_ONLY=1` to disable external commands process-wide.
For `view`, use `-H` for records or `--no-version` to include a header.
Sample selection with `-s` still needs bcftools.
See [command dispatch and output handling](https://github.com/victormar1/rubam/blob/v0.6.0/docs/bcftools_compatibility.md#pysam-command-dispatch).

`rubam.tools.bcftools.sort` now spills sorted batches to disk. Set
`memory_limit` in bytes and choose an existing `temp_dir` for the runs.
Equal positions keep their input order. See [sorting VCF and BCF on disk](https://github.com/victormar1/rubam/blob/v0.6.0/docs/alpha.md#sorting-vcf-and-bcf-on-disk)
for the budget, extra memory and temporary space requirements.

Indexed VCF and BCF queries in
`rubam.VariantFile` stream records as you iterate. Catch errors around the
entire loop. To write a region to a new file, use `export_region`, which
publishes the output after a successful read and write.
See [streaming queries and regional exports](https://github.com/victormar1/rubam/blob/v0.6.0/docs/alpha.md#streaming-indexed-variants).

## Features

### Stable (v0.1)
- `get_depths(bam, chr, start, end, ...)` — per-base coverage over a 1-based, inclusive region.
- CLI `rubam depth …`.

### Shipped since v0.1.x
- `count_reads(bam, chr, start, end, ...)` — `pysam.AlignmentFile.count` replacement.
- `flag_stats(bam)` — `samtools flagstat` replacement, returning a Python dict.
- `pileup_bases(bam, chr, start, end, ...)` — A/C/G/T counts per position.
- `get_depths_regions(bam, regions)` — batch BED-style regions with shared thread pool.
- `get_depths_numpy(...)` — zero-copy `np.uint64` / `np.uint32` return path
  (~4.5× lower peak RSS than the list path; needs `pip install rubam[numpy]`).

### 0.4

Version 0.4.1 corrects results of 0.4.0 that could be wrong without an error,
such as reads with MAPQ 255 left out by a mapping quality filter. See
[what to check](https://github.com/victormar1/rubam/blob/main/docs/regressions.md#from-040-to-041).

If you used `BGZFile.write` in 0.3.12, 0.3.13 or 0.4 RC 1, compare the
decompressed output with its original input. A write crossing a block
boundary could be short. Regenerate affected files and indexes from the
original data with 0.4.0 or later. A valid EOF marker alone cannot
rule out missing bytes.

See [tested behavior and limits](https://github.com/victormar1/rubam/blob/main/docs/alpha.md) and [native commands](https://github.com/victormar1/rubam/blob/main/docs/samtools_compatibility.md).
Install the optional analytics dependencies with `pip install "rubam[analytics]"`.

```python
import rubam

# One-based, inclusive. Use kind="depth" to omit the five base columns.
rubam.analytics.export("in.bam", "chr1", 1, 100000, "coverage.parquet",
                       kind="pileup", max_memory=4 * 1024 * 1024)

with rubam.VariantFile("in.vcf.gz", threads=4) as variants:
    for variant in variants:
        print(variant.contig, variant.pos)
```

- Typed depth and pileup columns for NumPy, pandas, Arrow and Polars.
  Export Arrow IPC or Parquet in batches without Python integer lists.
- Parallel VCF/BCF decoding preserves file order and sample selection.
  VCF workers split at line boundaries within contigs. Read ordinary gzip
  sequentially or use [`rubam.repair_vcf`](https://github.com/victormar1/rubam/blob/main/docs/alpha.md#recovering-text-vcf)
  to stage and check a new BGZF copy before indexing.
- CRAM 3.0 and 3.1 support sequential iteration, streaming indexed fetch,
  depth, counts and pileup.
  Supply the matching indexed FASTA for externally referenced files.
- Native `fastq`, `fasta`, `reheader`, `split` and `quickcheck` join `faidx`.
  [`rubam.compat.pysam`](#use-it-as-pysam) writes CRAM.

### What's new in 0.2

- `rubam.AlignmentFile` and `rubam.AlignedSegment` — drop-in pysam-style
  read iteration and per-read property access (flags, cigar, sequence,
  qualities, tags, reference helpers).
- `AlignmentFile.fetch(chr, start, end)` — indexed region iterator.
- `AlignmentFile.pileup(chr, start, end)` — buffered per-position iterator
  yielding `PileupColumn` objects with `(reference_pos, depth, A/C/G/T/N)`.
- `rubam.tools.{sort, index, view, merge, flagstat, idxstats, calmd, faidx}`
  — pure-Rust ports of the eight most-used samtools subcommands.
- The standalone Rust binary `rubam-samtools` implements a subset of samtools commands.
  Build it separately with `cargo build --release --bins`.

### What's new in 0.2.1

- `rubam::api::{AlignmentFile, AlignedSegment, Header, Cigar, Aux, Error}`
  — pure-Rust public crate API. External Rust crates can
  import these types directly without pulling
  in pyo3 — a drop-in for `rust-htslib::bam::Reader` for codebases
  that iterate linearly. The public surface is pinned by
  `tests/api_smoke.rs` and `tests/integration_test.rs`.

### What's new in 0.3

- `rubam.VariantFile` and `rubam.VariantRecord` — pysam-style VCF / BCF /
  Tabix support. Read, write (modes `"w"` / `"wz"` / `"wb"` for plain /
  BGZF / BCF), iterate, indexed `fetch(contig, start, end)`, multi-sample
  genotype access via `record.samples["NA12878"]["GT"]`.
- `rubam.VariantHeader` — read-only metadata: samples, contigs (with
  lengths), INFO / FORMAT meta lines (id / number / type / description),
  FILTER ids, file format version.
- `rubam.VariantRecord(header=, …)` constructor — build records from
  scratch. Plus `set_position`, `set_quality`, `set_filter`, `add_filter`,
  `clear_filters`, `set_info` mutation APIs.
- `rubam.tools.bcftools.{view, norm, concat, query, index, sort, stats}`
  — pure-Rust ports of seven most-used bcftools subcommands.
- The standalone Rust binary `rubam-bcftools` implements a subset of bcftools commands.
  Neither standalone binary is bundled in the Python wheel.
- Cross-tool correctness: `(chrom, pos, ref, alt, ids, qual, filters)`
  extracted via both `rubam.VariantFile` and `pysam.VariantFile` agree on
  **0 / 100 records mismatch on a 3-sample synthetic VCF**.

### What's new in 0.3.12

pysam parity on real-world hg38 BAMs, verified base-for-base against
pysam 0.24.0 (`tests/test_pysam_parity_findings.py`):

- **Tolerant header parsing** — opens real hg38 / GATK / Picard BAMs that
  a strict SAM-header parser rejects (`@HD` with no `VN`, multi-part
  versions like `VN:1.6.0`, duplicate `@PG`/`@RG`/`@SQ` IDs from re-run
  pipelines). Valid headers still take the strict fast path unchanged.
- **`count` matches pysam defaults** — `read_callback='nofilter'` by
  default (counts every read in the region, including secondary /
  supplementary / duplicate / QC-fail); `read_callback='all'` applies the
  `0x704` mask.
- **`count_coverage` matches pysam defaults** — `quality_threshold=15`
  (base counted iff `qual >= threshold`), no depth cap, and a
  `read_callback` argument.

## Validation & benchmarks

`rubam` is validated against `pysam`, `samtools depth`, `samtools mpileup`, `mosdepth`, `bedtools genomecov` and the original `rustbam` on real WGS, RNA-seq, exome and PacBio HiFi datasets (HG002, NA12878, public ENA RNA-seq), with multi-threaded scaling and cross-platform parity. The numbers in the tables above are drawn from that campaign.

## License

MIT — see `LICENSE`.

## Citation

If you use `rubam` in academic work, please cite the bioRxiv preprint (link will be added once posted).
