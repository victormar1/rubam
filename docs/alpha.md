# rubam 0.4 alpha 2

This development build is intended for validation. Python package metadata
uses `0.4.0a2` and Rust uses the equivalent `0.4.0-alpha.2`. The extension
provides `rubam.__version__`. Use a separate environment for each build.

## Coordinates and file lifetime

See [0.3.14 migration](regressions.md). Numeric fetches are zero-based and
end-exclusive. Use `fetch_1based` for inclusive VCF positions. Sequential
iteration uses a cursor. Save positions with `tell()` and restore them with
`seek(offset)` on the same input, or use `reset()`. Offsets are BGZF virtual
positions for BAM, BCF and BGZF VCF, and byte offsets for plain VCF.
Indexed queries use separate streams. For VCF, an index can supply contig
names absent from the source header. The original header stays unchanged.
The VCF parser uses the reserved integer type for undeclared INFO/END
when decoding records and building indexes. Explicit definitions take
precedence. BCF still requires its header dictionary. Close writers explicitly or use `with`.

## Selecting and checking variants

```python
import rubam

with rubam.VariantFile("input.vcf.gz") as source:
    source.subset_samples(["sample_b", "sample_a"])
    with rubam.VariantFile("output.vcf.gz", "wz", header=source.header) as dest:
        for record in source:
            dest.write(record)

print(rubam.verify_export("output.vcf.gz", expected_samples=2))
```

Select once on the reader before the first record or indexed query. Header
order wins. Duplicate or unknown names raise an error. An empty list,
`drop_samples()` and `drop_samples=True` remove sample columns and FORMAT
values. Writers reject records whose sample names or counts disagree with
the output header. Use a new destination. A plain VariantFile writer opens
its path immediately. Only completed output should be shared.

Selection also removes custom header records, including SAMPLE, PEDIGREE
and command lines, and all INFO values except integer END. AC, AN and AF
are discarded, never recomputed. This policy also applies to the native
`rubam.tools.bcftools.view` sample filter. Other fields, including record IDs,
alleles, contig metadata, field definitions and retained FORMAT values, may
identify people. Projection and the aggregate report cannot certify anonymity.

```text
rubam verify-export output.vcf.gz --expected-samples 2
rubam doctor input.bam input.vcf.gz --reference reference.fa
rubam panel input.bam targets.bed --thresholds 10 20 30
```

Doctor reports version consistency, optional tools, index presence and age
and basic reference compatibility. It omits paths and sample names. It cannot
establish that an index belongs to a particular file. Panel output includes
BED labels and coordinates. Keep it private. Column 4 supplies the optional
gene label. Overlaps count once per gene. Coverage uses MAPQ 0, BQ 13,
the default read mask and both mates. Low intervals are below the smallest
threshold, in BED coordinates. Empty intervals have null summary statistics.

## Analytics and memory budgets

Use the `numpy` extra for arrays, `analytics` for pandas and PyArrow, or
`polars` for the Polars adapter. These packages are optional. The legacy
list-returning functions remain available at the top level.

```python
from rubam import analytics

batch = analytics.pileup_bases("in.bam", "chr1", 101, 200)
columns = batch.to_numpy()
frame = batch.to_pandas()
table = batch.to_arrow()
batch.to_parquet("one.parquet")
batch.to_ipc("one.arrow")

for chunk in analytics.batches("in.bam", "chr1", 1, 100000, step=3,
                               max_memory=1024 * 1024):
    print(chunk.to_numpy()["depth"].mean())

analytics.export("in.bam", "chr1", 1, 100000, "depth.arrow",
                 kind="depth", max_memory=1024 * 1024)
```

The position column uses uint64 and counts use uint32. A zero is an observed
absence of qualifying bases. Failed reads raise an error. Each result covers
one contig. Arrow schema metadata and pandas attributes carry the contig and
one-based coordinate convention. Keep the contig name separately when using
NumPy or Polars. NumPy, pandas and Arrow initially share numeric buffers.
Treat them as read-only when sharing. Later edits may trigger a copy.
`to_polars()` uses Arrow. File exports replace their destination only after
the writer closes. Each batch is one Arrow table or Parquet row group for
normal chunk sizes.

`max_memory` is a byte budget for the numeric result and chunk assembly
per batch. Depth reserves 16 bytes per row and pileup 56. This excludes
reference sequences, indexes, reader and compression state, Python lists
and previously retained batches. It does not bound process RSS.
Single-result calls reject an oversized result with `MemoryError`.
Use `analytics.batches`, `analytics.export` or `rubam.depth_chunks` for
long intervals. `step` keeps the same sampling origin across all chunks.

`analytics.pileup_at_positions` returns the requested one-based sites in
order. `coverage_summary` returns one row per BED interval. `callable_regions`
returns zero-based half-open intervals with both depth bounds inclusive.
It scans the reference dictionary and merges runs across batch boundaries.

## Multi-threaded variants

`VariantFile(path, threads=4)` enables parallel sequential decoding.
The default is one worker. Valid counts are 1 through 64. With a usable
TBI or CSI, work is partitioned at physical contig boundaries and emitted
in file order, including repeated positions. Without multiple boundaries,
typed fields are decoded in ordered batches of up to 64 records. A missing
or unreadable index does not prevent sequential decoding. Region queries
still require a valid index. Rebuild stale indexes before use.
The stream tracks the last delivered offset for `tell`. Seeking, resetting
or closing cancels read-ahead. Indexed fetch uses a separate reader.
Throughput depends on contig balance, storage and record complexity.

## Native tools and limits

- Install the standalone Windows, Linux or macOS executables from the source
  checkout using `cargo install --path . --locked --no-default-features --bins`.
  The Python wheel includes the Python CLI. The generic `samtools` and
  `bcftools` command shims still require a matching external executable.
- `rubam-samtools depth -a -b targets.bed -q 13 -Q 0 -o out.tsv in.bam`
  accepts a BED union or `-r chr1:1-100`, one indexed BAM or CRAM, `-@` BAM workers
  and `-d` cap. Defaults are 4 workers and cap 8000. Without `-a` only
  positive depths are emitted. This subset does not collapse overlapping mates.
- `rubam.tools.sort` uses stable temporary runs. `memory_limit` budgets
  decoded BAM record bytes per run, default 64 MiB. It excludes allocator,
  thread, index and merge overhead. Set `temp_dir` to a volume with enough
  space for runs. Final replacement happens beside the destination.
  The merge command requires sorted inputs and compatible dictionaries and
  metadata. Rebuild indexes after replacing data.
- `AlignmentFile.fetch` streams BAM via BAI or CSI. The Rust API also exposes
  `fetch_with_index`. Sequential CRAM reads use one container at a time.
  Iteration, `head`, `reset` and `fetch(until_eof=True)` work without CRAI.
  Indexed CRAM queries, count, count_coverage, pileup and depth require CRAI.
  Provide `reference_filename` for externally referenced CRAM. Free depth,
  pileup and count functions also accept that keyword. CRAM decoding uses a
  single reader per query. CRAM writing and virtual-offset seek/tell remain
  unsupported. Keep indexed CRAM and variant fetch windows small. They buffer
  returned records. Count and coverage consume records as they are decoded.
- `FastxFile` detects gzip and BGZF by content. FASTQ sequences and
  qualities may wrap onto multiple lines. Short or extra qualities raise
  an error. Memory use scales with the largest record.
- `TabixFile` reads UTF-8 BED, GFF and VCF lines using native TBI or CSI.
  It accepts custom index paths with the corresponding suffix. SAM Tabix
  indexes are unsupported.
- `get_cigar_stats()` returns bases then operation counts, including NM in
  the final base slot. Reference reconstruction requires MD. Array tags
  round-trip through `array.array`. Rust `Aux::Array*` now owns a `Vec`.
  MM positions use the original sequencing orientation. Both views keep
  BAM traversal order. Missing ML yields -1. Invalid deltas, incorrect ML
  lengths and an inconsistent MN raise errors.
- `pileup(truncate=False)` extends to the bases of overlapping reads only.
  Both modes count qualifying bases, excluding deletions and introns.
  This differs from pysam's raw segment counts and mate-overlap adjustments.

## Reproducible checks

Run `cargo test --locked --no-default-features`, build the standalone binaries,
then `maturin develop --release --locked` and `python -m pytest -q`.
For distribution, run `python .github/clean_wheel.py dist` on the unsigned
wheels before signing. It removes local Cargo URIs from CycloneDX metadata
and refreshes the wheel manifest. Also remap local source paths at compile
time and inspect the output archives before distributing them.

The optional comparison tests use pysam. Set `RUBAM_TEST_CRAM` and
`RUBAM_TEST_REF` locally to run indexed CRAM tests. Never commit real samples,
their paths, test logs or local validation databases.
