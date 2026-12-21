# Native depth commands in 0.4 alpha

`rubam-samtools depth` accepts a single indexed BAM. It writes one row
per selected position with tab-separated reference, one-based position and
depth. The native executable runs without an external samtools installation.
See [installation and API limits](alpha.md).

```sh
rubam-samtools depth -q 13 -Q 0 -a -r chr1:1-100 in.bam
rubam-samtools depth -q 13 -Q 0 -b targets.bed -o out.tsv in.bam
```

| Option | Behavior |
| --- | --- |
| No region | Process references in BAM header order, in blocks of up to one million positions |
| `-r` | One reference or `chrom:start-end`, one-based inclusive |
| `-b` | Tab-delimited BED, zero-based half-open. Merge overlapping and adjacent intervals. Cannot be combined with `-r` |
| `-a`, `-aa` | Emit zeros throughout the requested intervals. Both spellings behave identically, including unused references. Omit for positive depths only |
| `-q`, `-Q` | Minimum base and mapping quality, respectively. Defaults are 13 and 0 |
| `-d` | Per-position cap of 8000 by default. Zero disables the cap up to the maximum unsigned 32-bit count |
| `-@`, `-n` | Positive worker count, default 4 |
| `-o` | File replaced only after successful output, or `-` for stdout |

The read mask excludes unmapped, secondary, QC-failed and duplicate reads.
Both mates count in an overlap. Deletions and reference skips add no bases.
There is no custom mask, header output or multi-BAM mode. Check filters,
zero rows, mate handling and the depth cap before comparing to other tools.

`rubam-depth` remains a separate executable with positional arguments
`BAM CHROM START END` and dense output. Historical results from
`tests/samtools_depth_options/run_matrix.sh` concern that executable.
The current dispatcher has its own tests in `tests/test_cli_samtools.py`.
