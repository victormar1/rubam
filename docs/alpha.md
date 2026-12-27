# Reading, writing and validating files in rubam 0.6.1

[Guide index](README.md) · [Coordinates](#coordinates-and-file-lifetime) ·
[CRAM](#cram-reader-contracts) · [VCF and BCF queries](#streaming-indexed-variants) ·
[Sample selection](#selecting-and-checking-variants) ·
[Analytics](#analytics-and-memory-budgets) · [VCF recovery](#recovering-text-vcf) ·
[Disk sorting](#sorting-vcf-and-bcf-on-disk) · [Parallel reads](#multi-threaded-variants)

This guide describes the main `rubam` API unless a compatibility class
is named explicitly. The filename `alpha.md` is retained for existing links.
The 0.6.1 documentation release preserves the behavior of 0.6.0.
Run `rubam doctor` to check the installed distribution, extension and tools.

## pysam compatibility checks

The [upstream workflow](../.github/workflows/pysam-compat.yml) verifies the
pysam 0.24.1 archive, builds its public test fixtures once on Linux and
tests a wheel from the current checkout on each platform. The tests import
`rubam.compat.pysam` using `install_as_pysam()` inside a fresh environment.
Cython compilation, linking and upstream type stubs are outside the Python
API checks.

The workflow first tests the installed wheel against rubam's CRAM and
parallel variant tests, then reports upstream API results separately.
The [0.6.0 validation run](https://github.com/victormar1/rubam/actions/runs/52097249347)
used Python 3.11 on all three platforms. Excluded Windows cases are
counted separately from skips issued by the upstream tests.

| Platform | Passed | Skipped | External cases excluded | Failed |
|---|---:|---:|---:|---:|
| Linux | 1018 | 5 | 0 | 0 |
| macOS | 1018 | 5 | 0 | 0 |
| Windows | 1006 | 3 | 14 | 0 |

The native group runs with `RUBAM_NATIVE_ONLY=1` and an empty tool
search path. The workflow checks the split of all 1023 cases and fails
if more than three native or two external cases are skipped. The 14
external cases run separately on Linux and macOS. Windows collects them
without requiring POSIX commands or third-party HTS executables.

On Windows the three `TestLogging` cases leave a file handler open at
teardown. Only that group loads [close_test_log.py](../.github/compat/close_test_log.py)
to close the handlers created by the tests. The package leaves application
logging alone. Linux uses Python stream capture to avoid interference
with tests that operate on file descriptors.

## CRAM reader contracts

`rubam.AlignmentFile` reads versions 3.0 and 3.1. The
`rubam.compat.pysam.AlignmentFile` interface also writes CRAM. Pass an
indexed FASTA as `reference_filename` when reading an external-reference
file. Self-contained files can use embedded bases or no reference.

- The main reader expects the caller to supply an external reference.
  The compatibility reader can also resolve it through the header URI
  or a local reference cache. For a multi-reference slice, the main reader
  can require all referenced contigs to decode the slice. An indexed
  compatibility query can restrict reference loading to the selected contig.
- With default fields, `count()` and `find_introns()` in the compatibility
  reader validate required references before returning a result. A stored
  MD5 mismatch raises `OSError` unless checking was explicitly disabled.
  Slices without a reference digest, including multi-reference slices,
  cannot establish that the supplied bases match the original reference.
- An indexed query includes a placed, fully clipped read at its position.
  Its overlap spans one position and it contributes no aligned bases to
  depth. The main reader rejects malformed CRAI entries with a missing
  start or a zero span. The compatibility reader searches a zero-span
  entry at its start, even if pysam would skip it.
- `count(until_eof=True)` on the compatibility handle consumes the
  remaining stream. A subsequent sequential read sees EOF. An indexed
  request can still seek. The main reader uses `fetch(until_eof=True)`
  for sequential access and takes a contig for `count()`.

The [cross-reader tests](../tests/test_cram_interfaces.py) exercise
single- and multi-slice containers, clipped and placed reads, long reads,
missing and incorrect references, and EOF after partial iteration.
Single-threaded performance depends on codecs, read lengths and reference
access. Measure the thread count on representative data.

### CRAI queries and reader lifetime

Sequential CRAM reads use one container at a time.
Iteration, `head`, `reset` and `fetch(until_eof=True)` work without CRAI.
Indexed CRAM queries, `count`, `count_coverage`, `pileup` and depth require CRAI.
Provide `reference_filename` for externally referenced CRAM. Free depth,
pileup and count functions also accept that keyword. CRAM decoding uses a
single reader per query. The test matrix covers CRAM 3.0 and 3.1,
embedded and external references, reference-free data, multiple slices
per container and mixed-reference slices. Indexed queries select each
matching physical container once. Only matching slices are decoded.
A selected offset, length or reference inconsistent with the container
raises an error. So does a missing start or zero span on the requested
reference. The reader allows a one-base margin for short CRAI spans
before applying the exact overlap filter to each record. An index that
omits entire slices can still miss records. Rebuild the CRAI whenever
the data changes.

Stored tags are returned as decoded. Supply the matching FASTA to derive missing MD and NM tags,
including for files with an embedded reference. Without a FASTA these
two derived tags may differ from htslib defaults.
Codec support outside these fixtures remains experimental.
The main reader does not support virtual-offset seek or tell on CRAM.

Indexed CRAM `fetch` owns an independent reader that remains usable after the parent file closes. It holds a
query plan and decodes one container at a time. A later damaged slice
can raise an error during iteration. Always consume the iterator before
treating its results as complete. Retained BAM and CRAM reads share an
immutable header within each iterator. Count and coverage consume records
as they are decoded.

## Coordinates and file lifetime

See the [coordinate examples and count filters](README.md#coordinates-and-filters) and
[migration notes](regressions.md). Numeric fetches are zero-based and
end-exclusive. Use `fetch_1based` for inclusive VCF positions. Sequential
iteration uses a cursor. Save positions with `tell()` and restore them with
`seek(offset)` on the same input, or use `reset()`. Offsets are BGZF virtual
positions for BAM, BCF and BGZF VCF. Plain and ordinary gzip VCF use
uncompressed byte offsets. Gzip seeks replay the stream from its start.
Only BGZF supports indexed VCF queries. Check `f.compression` before use.
Indexed queries use separate streams. For VCF, an index can supply contig
names absent from the source header. The original header stays unchanged.
The VCF parser uses the reserved integer type for undeclared INFO/END
when decoding records and building indexes. Explicit definitions take
precedence. BCF still requires its header dictionary. Close writers explicitly or use `with`.

## Streaming indexed variants

Since 0.6.0, `rubam.VariantFile.fetch` (zero-based, end-exclusive) and
`fetch_1based` (one-based, inclusive) return an independent streaming
iterator for BGZF VCF with TBI or CSI and for BCF with CSI. Calling either
method leaves the sequential cursor unchanged. Choose samples before the
first successful query or sequential iteration, even if the query is empty.

```python
import rubam

with rubam.VariantFile("input.vcf.gz") as source:
    query = source.fetch("chr1", 99, 200)

# The query owns its reader and survives the parent closing.
try:
    first = next(query, None)
finally:
    query.close()
```

The iterator releases its file on exhaustion, error or explicit close. Close
it when stopping early, especially before replacing files on Windows. Returned
records remain valid. Give each concurrent consumer a separate query and
reopen the source in child processes. Each active query retains the header,
the selected index chunks and decoding buffers. Memory also depends on the
size of a record and on any results the caller retains. `list(query)` still
accumulates all matches.

Argument and index setup errors are raised when calling the method.
**Decoding and sample selection can fail after valid records have been
delivered.** Consume the iterator to completion before treating the result
as complete. A failed iterator raises `OSError` on subsequent reads. Create a
new query to retry. An index older than its input triggers a `RuntimeWarning`.
Rebuild it before relying on the result. A chunk that ends partway through a
record raises an error when the reader reaches that record. Checks on
timestamps, sizes, headers and offsets cannot detect every missing or
mismatched index entry. Keep both files unchanged throughout the read.

### Export a region safely

Use an indexed input containing samples `sample_a` and `sample_b`. Choose
a fresh output path and keep the original file and its index unchanged.

```python
import rubam

with rubam.VariantFile("input.vcf.gz") as source:
    source.subset_samples(["sample_b", "sample_a"])
    count = source.export_region("chr1", 99, 200, "region.vcf.gz")
```

`export_region` uses the same overlap rules and coordinates as `fetch`.
It writes the selected header and records to a temporary file beside the
destination. It closes and syncs the output before publishing it under the
requested name. An empty result writes the header and returns zero. The
suffix selects plain VCF (`.vcf`), BGZF VCF (`.vcf.gz` or `.vcf.bgz`) or
BCF (`.bcf`). A BCF needs complete header dictionaries. Build the result's
index separately. A failed export leaves the option to select samples open
if no earlier read or query has started.

The method refuses an older input index, an existing destination or an
existing destination index. A late read or write error leaves no partial
export under the destination name. On Unix filesystems that enforce file
permissions, only the owner can read the newly exported file by default.
Sample selection alone does not anonymize the output.

The general-purpose `VariantFile` writer still opens its destination
immediately. A loop copying records to it can leave a partial file with a
valid BGZF end marker after an exception. Use `export_region` for direct
regional exports. For custom transformations, write to a temporary path
and publish only after iteration and writer finalization both succeed.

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
list-returning functions remain available at the top level. The following
example needs `python -m pip install "rubam[analytics]"` and an indexed BAM
whose `chr1` spans at least 100,000 bases. Choose fresh output names.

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

## Recovering text VCF

For VCF input the reader keeps the first matching INFO or FORMAT definition
when only the final plain description differs. Conflicting types, counts
or other attributes still fail. Legacy VCF 4.3 integer SVLEN declared with
`Number=1` is exposed as `Number=.` and yields a list. BCF dictionaries
are unchanged. On an open reader, `f.header_repairs` returns the number of
changes by category (`duplicate_definitions` and `info_svlen`). An unchanged
header returns an empty dictionary. Native bcftools commands report these
counts on standard error and use the adjusted header for their outputs.

`VariantFile` detects VCF compression from the file contents and retains
`compression` after close. Use a `.bcf` extension for compressed BCF.
Ordinary gzip and concatenated gzip members support sequential iteration.
Extended BGZF headers with extra subfields use the sequential `GZIP`
reader. For random access, run `repair_vcf` to produce canonical BGZF,
then build an index. Opening or indexing compressed BCF and BGZF VCF,
and recovering a BGZF VCF, require the final BGZF EOF block.
A missing complete gzip member or a plain text truncation
at a row boundary may be undetectable. A terminal marker alone cannot prove
that all data blocks are present.

For malformed data fields, create a separate BGZF file explicitly.

```python
import rubam

report = rubam.repair_vcf("input.vcf.gz", "recovered.vcf.gz")
print(report)
rubam.tools.bcftools.index("recovered.vcf.gz")
```

The report includes `records` and counts for changes made to the header
and rows. Data rows preserve sample order, nonempty field text and missing
array positions.
Line endings become LF. Empty elements in variable-length String INFO
fields become `.`. A missing leading GT before a colon becomes `.`
with no inferred ploidy. A scalar Float FORMAT/AF declaration becomes
variable-length only if a list occurs. This check can require a second pass.
Only use `latin1_metadata=True` for known legacy metadata. It decodes
invalid UTF-8 lines starting with `##` as Latin-1. It never recodes
sample labels or data rows. Windows-1252 is not detected. Bytes 0x80 through
0x9f have their Latin-1 control character meanings.

The function reparses the output, checks the row count and syncs the
temporary file before publishing it. It does not compare fields against
the input or guarantee directory durability after a power failure. Empty input, malformed numeric values, incompatible
declarations, missing BGZF EOF markers and existing destinations or
sidecars cause an error. Rebuild the index separately on sorted output.
Recovery retains identifying metadata. Keep recovered files private.
The temporary file uses owner-only permissions on Unix.
It cannot reconstruct missing sequence, calls or sections of a file.

## Sorting VCF and BCF on disk

Use `rubam.tools.bcftools.sort` for coordinate sorting. The function returns
the number of records written. Declared contigs follow the header order.
For VCF output, other contigs follow in order of first appearance. BCF
requires a complete contig dictionary. Equal positions within a
contig keep their input order, including across merge passes.

```python
from rubam.tools import bcftools

count = bcftools.sort(
    "input.vcf.gz", "sorted.bcf",
    memory_limit=32 << 20, temp_dir="scratch",
)
```

The example requires an existing writable `scratch` directory and a header
with the dictionaries needed for BCF output. The native CLI equivalent is
`rubam-bcftools sort -m 32M -T scratch -o sorted.bcf input.vcf.gz`.
The Rust entry point `sort_native` uses the defaults. Use `sort_with_options`
to supply a byte limit and a directory, or `sort_with_check` to cancel by
returning an error from a callback.

- **Memory.** The positive byte limit defaults to 64 MiB. It covers the
  allocated capacity of the encoded batch and its sort keys. A record too
  large to fit with its key is written directly to its own run. Process
  memory also includes the contig dictionary, headers, the current decoded
  and encoded record, parser and compression buffers, temporary copies
  during allocation, and up to sixteen 64 KiB merge readers. Very wide
  records can exceed the batch limit.
- **Disk space.** Runs use `temp_dir`, or the destination directory by
  default. For streams the default is the input directory. Allow space
  for overlapping merge passes, up to two copies of the uncompressed
  encoded records with 24 bytes of framing per record per copy.
  The staged result uses space beside the destination.
  The source and any previous output also remain on disk during the sort.
- **Privacy.** Runs contain unencrypted variant data. Choose a directory
  with appropriate access controls. On Unix the private run directory
  uses mode 0700 and the files use 0600, subject to the filesystem.
  Windows inherits permissions from the chosen directory.
- **Regular files.** The sorter flushes and syncs a staged result before
  replacing the destination. A lock that prevents replacement causes an
  error. On a handled failure or interruption before publication, the
  previous output stays intact and temporary files are removed.
  Creating a new file requires atomic no-replace rename or a hard link
  on Unix. Rebuild any output index separately after success.
- **Streams.** Standard output, pipes and character devices are written
  directly. Bytes already sent cannot be recalled after an error.
- **Cancellation.** The CLI handles Ctrl+C, and on Unix also SIGTERM and
  SIGHUP, at checkpoints and exits with status 130 on cancellation.
  A single decode, sort or sync can delay cancellation.
  Forced process termination or power loss can leave temporary files
  behind.

## Multi-threaded variants

`VariantFile(path, threads=4)` enables parallel sequential decoding.
The default is one thread. Valid requests are 1 through 64. Parallel text
VCF readers deliver complete lines in file order, including repeated
positions. The first request decodes one row before read-ahead starts.
Each worker accepts one block at a time, up to 256 rows. For
large cohorts the reader groups four rows when possible. It reduces the
number of workers and then the block size to limit scheduled blocks to
131,072 sample columns in total (rows × samples × workers), or one row
if it alone exceeds that limit. Above 16,384 samples a single worker
decodes text even when more were requested. The `threads` property
reports the request. A block also ends after 1 MiB of text. A single
line may exceed that target. Each text worker can also retain up to one
batch plus one record for reuse outside the read-ahead budget.

Indexed BCF uses physical contig boundaries from CSI. Parallel reads
accept empty BGZF blocks between contigs and reject index boundaries
inside a record. Batches contain up to 64 records. Their size decreases
with the number of samples and active contigs. When the same sample
budget cannot accommodate all queues, the reader shares one cursor and
decodes bounded batches in parallel, as for unindexed BCF. These limits govern read-ahead. Memory also depends on
FORMAT values, reusable buffers and records retained by the caller.

When reopening the input for another contig, the reader
checks the file identity and header. Equivalent offsets at the end of one
BGZF block and the start of the next are valid. An offset inside a record
raises an error. A missing or unreadable index does not prevent sequential
decoding. Region queries
still require a valid index. Rebuild stale indexes before use.
The stream tracks the last delivered offset for `tell`. Seeking, resetting
or closing cancels read-ahead. Indexed fetch uses a separate reader.
After a decoding or sample projection error, `tell()` still points to
the end of the last delivered record. This holds for all thread counts.
Both the current iterator and a new iteration over the same file raise
`OSError` until a successful `reset()` or `seek()`. Seeking to the saved
position retries the failing record. Gzip seeks replay the input from
the beginning. Keep the input unchanged.

Parallel readers release the GIL while fetching and decoding a batch.
Use one reader per consumer. Concurrent access to a busy stream raises
`OSError` instead of waiting for another Python thread.
Open a fresh reader in each process. Iteration and cursor operations on an
inherited reader raise `OSError` after `fork`. Prefer `spawn` or `forkserver`.
Closing an inherited reader avoids joining vanished workers. Any copied
worker state in the child is then reclaimed when the child exits.
Throughput depends on contig balance, storage and record complexity.

## Native tools and limits

- The wheel runs [selected bcftools commands](bcftools_compatibility.md#pysam-command-dispatch)
  through `rubam.compat.pysam`. Use `native_only=True` for one call or
  `RUBAM_NATIVE_ONLY=1` for the process. `rubam doctor` lists support for
  `index`, `query` and `view` alongside the samtools commands.

- [Install the standalone commands](rust.md#install-the-commands) from
  crates.io or build them in the source checkout. The Python wheel supplies
  `rubam`. The legacy `rubam.samtools` and
  `rubam.bcftools` subprocess wrappers still require a matching external executable.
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
- `AlignmentFile.fetch` streams BAM via BAI or CSI. The [Rust API](rust.md)
  also exposes `fetch_with_index`. For CRAM, see [CRAI queries and reader lifetime](#crai-queries-and-reader-lifetime).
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

Follow the [contributor instructions](https://github.com/victormar1/rubam/blob/main/CONTRIBUTING.md)
to run the Rust tests, build the binaries and install the extension.
Check the [installed wheel](wheel_smoke_test.md) from outside the repository.
For distribution, run `python .github/clean_wheel.py dist` on the unsigned
wheels before signing. It removes local Cargo URIs from CycloneDX metadata
and refreshes the wheel manifest. Also remap local source paths at compile
time and inspect the output archives before distributing them.

The optional comparison tests use pysam. Set `RUBAM_TEST_CRAM` and
`RUBAM_TEST_REF` locally to run indexed CRAM tests. Never commit real samples,
their paths, test logs or local validation databases.
