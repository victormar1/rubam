# rubam

[![CI](https://github.com/victormar1/rubam/actions/workflows/integration.yaml/badge.svg)](https://github.com/victormar1/rubam/actions/workflows/integration.yaml)
[![Wheel tests](https://github.com/victormar1/rubam/actions/workflows/wheel-smoke-test.yml/badge.svg)](https://github.com/victormar1/rubam/actions/workflows/wheel-smoke-test.yml)
[![PyPI](https://img.shields.io/pypi/v/rubam)](https://pypi.org/project/rubam/)
[![crates.io](https://img.shields.io/crates/v/rubam)](https://crates.io/crates/rubam)

Use **rubam** to measure coverage in BAM or CRAM, stream variants from
indexed VCF or BCF, and sort files larger than memory. The Python package
ships native wheels for Windows, Linux and macOS. The Rust crate provides
a BAM reader, coverage functions and standalone tools.

[User guide](https://github.com/victormar1/rubam/tree/v0.6.1/docs) ·
[Rust API](https://docs.rs/rubam/0.6.1/rubam/) ·
[Compatibility](https://github.com/victormar1/rubam/blob/v0.6.1/docs/pysam_compatibility_matrix.md) ·
[Release notes](https://github.com/victormar1/rubam/blob/v0.6.1/CHANGELOG.md)

## Install Python and check the wheel

```sh
python -m pip install rubam
python -m rubam.smoke_test
rubam doctor
```

Run these commands outside a source checkout. The smoke test uses a bundled
BAM and a temporary VCF. It finishes with `smoke test OK`. The doctor command
checks the installed versions and reports available tools.

The [wheel matrix](https://github.com/victormar1/rubam/blob/v0.6.1/docs/wheel_smoke_test.md)
covers CPython 3.8–3.13 on Windows and Linux x86-64, and 3.9–3.13 on macOS
Apple Silicon. The macOS wheel also contains Intel code. For arrays or tables,
install `"rubam[numpy]"`, `"rubam[analytics]"` or `"rubam[polars]"`.

## Measure depth

For a coordinate-sorted `sample.bam` with a BAI or CSI index and a `chr1`
reference, calculate depth at 100 consecutive bases.

```python
import rubam

positions, depths = rubam.get_depths("sample.bam", "chr1", 101, 200)
print(len(positions), max(depths))
```

The equivalent command is `rubam depth sample.bam chr1 101 200`.
For an externally referenced CRAM, pass `reference_filename="reference.fa"`
to the Python function and provide the FASTA index and CRAI.
[CRAM support](https://github.com/victormar1/rubam/blob/v0.6.1/docs/alpha.md#cram-reader-contracts)
covers 3.0 and 3.1 with the tested codecs.

| To select bases 101 through 200 | Coordinates | Arguments |
|---|---|---|
| `get_depths`, `count_reads`, `fetch_1based` on variants | One-based, inclusive | `101, 200` |
| `AlignmentFile.fetch`, `VariantFile.fetch`, `export_region` | Zero-based, end excluded | `100, 200` |

## Query and export variants

Use a BGZF-compressed VCF with TBI or CSI, or a BCF with CSI.
Choose a new output name. The export returns the number of records written.

```python
import rubam

with rubam.VariantFile("input.vcf.gz") as variants:
    for record in variants.fetch("chr1", 100, 200):
        print(record.contig, record.pos)
    written = variants.export_region("chr1", 100, 200, "region.vcf.gz")
```

Queries stream records. Handle errors around the entire loop and close
a query if you stop early. Build the output index separately.
For large inputs see [parallel reads](https://github.com/victormar1/rubam/blob/v0.6.1/docs/alpha.md#multi-threaded-variants)
and [sorting on disk](https://github.com/victormar1/rubam/blob/v0.6.1/docs/alpha.md#sorting-vcf-and-bcf-on-disk).

**Before sharing data**, check the header, sample names, IDs and retained
fields. Sample selection alone cannot guarantee anonymity. Versions through
0.3.13 could silently retain every sample. [Check affected exports and other migration risks](https://github.com/victormar1/rubam/blob/v0.6.1/docs/regressions.md).

## Use it as pysam

```python
from rubam.compat import pysam

with pysam.AlignmentFile("sample.bam", "rb") as bam:
    print(bam.count("chr1", 100, 200))
```

This interface targets the pysam 0.24.1 Python API. It supports CRAM writing.
Some samtools and bcftools options require external executables. Use
`native_only=True` on a compatibility command or set `RUBAM_NATIVE_ONLY=1`
for the process to reject external calls. See the [command guides](https://github.com/victormar1/rubam/blob/v0.6.1/docs/README.md#choose-a-command-interface).

## Use Rust

With Rust 1.91 or later, start a project and add rubam as a dependency.

```sh
cargo new --bin coverage-demo
cd coverage-demo
cargo add rubam@0.6.1
```

For an existing project, run `cargo add rubam@0.6.1` in the directory
containing its `Cargo.toml`.
For the standalone executables, run the following from any directory.

```sh
cargo install rubam --version 0.6.1 --locked --bins
rubam-samtools --help
rubam-bcftools --help
```

[Run a Rust example](https://github.com/victormar1/rubam/blob/v0.6.1/docs/rust.md) ·
[Validation and historical benchmarks](https://github.com/victormar1/rubam/blob/v0.6.1/docs/benchmarks.md) ·
[Contribute](https://github.com/victormar1/rubam/blob/main/CONTRIBUTING.md) ·
[Report a security issue](https://github.com/victormar1/rubam/blob/main/SECURITY.md)

## License and citation

rubam is an independent fork of [rustbam](https://github.com/shahcompbio/rustbam)
by Choi et al. and uses [noodles](https://github.com/zaeleus/noodles).
See the [MIT license](https://github.com/victormar1/rubam/blob/main/LICENSE)
and [software citation](https://github.com/victormar1/rubam/blob/v0.6.1/CITATION.cff).
