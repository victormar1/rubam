# Choosing a Python API in rubam 0.6.1

[User guide](README.md) · [Reader contracts](alpha.md) · [Migration notes](regressions.md)

## Choose the import

| If you need to… | Use | Scope |
|---|---|---|
| Run code written for the pysam 0.24.1 Python API | `from rubam.compat import pysam` | File objects, records and command wrappers with pysam calling conventions |
| Calculate depth, stream indexed variants or export a region | `import rubam` | rubam's own readers and functions, with the defaults below |
| Compare the implementations | Import the upstream `pysam` package and `from rubam.compat import pysam as compat` | Keep the modules separate and use the same files, filters and intervals |

For a script you can edit, import the compatibility module directly.

```python
from rubam.compat import pysam

with pysam.AlignmentFile("sample.bam", "rb") as bam:
    for read in bam.fetch("chr1", 100, 200):
        print(read.reference_start, read.mapping_quality)
```

If a dependency imports `pysam` itself, install the alias at application
startup, before importing that dependency or pysam.

```python
from rubam.compat import install_as_pysam

install_as_pysam()
import pysam
```

The alias affects imports in the current Python process. Use a fresh
process to switch back. Cython `cimport pysam`, linking against the
pysam C libraries and upstream type stubs are outside the compatibility
contract.

## Files and commands

| Task | `rubam.compat.pysam` | Main `rubam` API |
|---|---|---|
| Alignment files | SAM, BAM and CRAM. CRAM writing supports 2.1, 3.0 and 3.1 | Read and write BAM. Read [CRAM 3.0 and 3.1](alpha.md#cram-reader-contracts) with the tested codecs |
| Sequential reads | Use `fetch(until_eof=True)` to consume the remaining alignment stream | Iterate the file or use `fetch(until_eof=True)`. Indexed queries have independent readers |
| Reference and text files | `FastaFile`, `FastxFile`, `TabixFile` and `BGZFile` | Use `TabixFile.fetch` for indexed intervals. Prefer the compatibility classes for existing pysam scripts |
| Variants | `VariantFile` and pysam-style headers, records and samples | `VariantFile` with [parallel iteration](alpha.md#multi-threaded-variants), `fetch_1based` and `export_region` |
| Remote files | Read supported URLs with a server and index suitable for the requested access. Write locally | Use local files for the indexed examples here |
| Commands | [samtools](samtools_compatibility.md) and [bcftools](bcftools_compatibility.md) wrappers, with optional external execution | `rubam.tools` functions take Python arguments. `rubam.samtools` and `rubam.bcftools` launch external programs |

Set `RUBAM_NATIVE_ONLY=1` to prevent external command execution. A
compatibility command also accepts `native_only=True` for one call.
The setting concerns command dispatch. It does not disable network
access by a remote reader.

## Alignment methods on the main API

For numeric arguments, `fetch("chr1", 100, 200)` includes bases 101
through 200. A read overlapping the interval can start before it. See
[coordinates and filters](README.md#coordinates-and-filters) for a
runnable comparison.

| Operation | Behavior to check |
|---|---|
| `AlignmentFile.count` | Takes a contig and defaults to `read_callback="nofilter"`. The free `count_reads` function takes one-based inclusive coordinates and excludes flags `0x704` by default |
| `count_coverage` | Returns A, C, G and T counts. The default base quality threshold is 15 and the default callback is `"all"` |
| `pileup` | Defaults to `min_bq=13`, `max_depth=8000` and `truncate=True`. Both mates can contribute in an overlap. Deletions and reference skips add no bases. For comparisons use the same filters and distinguish qualifying bases from pysam's `nsegments` |
| `find_introns(reads)` | Counts skipped regions in CIGAR strings. Keys include the reference ID, start and end |
| `tell`, `seek`, `reset` | BAM uses BGZF virtual offsets. The main CRAM reader has no virtual-offset seek or tell |
| `AlignedSegment` | `query_sequence` includes soft clips. `query_alignment_sequence` and `query_alignment_qualities` cover the aligned part. Use `get_forward_sequence()` for sequencing orientation |
| CIGAR and tags | `cigartuples`, `get_cigar_stats()`, `get_aligned_pairs()`, `get_tag()`, `has_tag()`, `modified_bases` and `modified_bases_forward` are available. Reference-derived fields depend on the input tags and reference |

## Variant methods on the main API

| Operation | Behavior to check |
|---|---|
| `fetch` and `fetch_1based` | Both stream overlapping records. Use BGZF VCF with TBI or CSI, or BCF with CSI. Handle exceptions around the entire loop. Close a query when stopping early |
| `VariantRecord` | `pos` is one-based. `start` is zero-based and `stop` is exclusive. Check `ref`, `alts`, `filter`, `info` and `samples` against the header declarations |
| Genotypes | Read `sample["GT"]` and `sample.phased` separately. See the [VCF conformance fixtures](vcf_conformance_matrix.md) for missing values and array fields |
| `subset_samples` | Select once, before reading. Check the resulting header order and retained metadata [before sharing](alpha.md#selecting-and-checking-variants) |
| `export_region` | Choose a new output name. The method returns a record count. Build a fresh index after [successful export](alpha.md#export-a-region-safely) |

## What the tests cover

The [upstream results](alpha.md#pysam-compatibility-checks) cover the
compatibility module under the `pysam` alias. They separate native tests,
external commands and Windows logging. They do not measure feature coverage
of the main API. For that API, see the [alignment tests](../tests/test_alignment_file.py),
[CRAM comparisons](../tests/test_cram_interfaces.py) and
[variant streaming tests](../tests/test_variant_streaming.py).
