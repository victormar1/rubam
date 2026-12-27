# Migration and regression register

## From 0.5.0 to 0.6.x

The 0.6.1 release updates the guides and examples. The behaviors below
were introduced in 0.6.0.

| If your application uses… | Check during the upgrade |
|---|---|
| Indexed `VariantFile.fetch` or `fetch_1based` | Catch errors around the entire loop. A valid prefix can be followed by a decoding error. Close the iterator after an early exit, especially before replacing files on Windows |
| Regional exports | `export_region` refuses stale input indexes, existing destinations and existing output indexes. It returns a record count. Index the new file separately |
| Large variant sorts | Budget disk space for [temporary runs](alpha.md#sorting-vcf-and-bcf-on-disk). The 64 MiB default applies to each encoded batch and its keys. Use `temp_dir` to select a working volume |
| Compatibility commands | Some local `bcftools` calls now run in the wheel. Check [capture and output rules](bcftools_compatibility.md#capture-and-errors). `RUBAM_NATIVE_ONLY=1` prohibits external calls |
| CRAM counts and introns | The compatibility reader checks required references with default fields. Supply the matching indexed FASTA when the file depends on external bases |

## From 0.4.x to 0.5.x

The [pysam compatibility module](pysam_compatibility_matrix.md) became
available in 0.5.0. Use `from rubam.compat import pysam` for that interface.
Existing `import rubam` callers retain the main API, including its count
filters, pileup semantics and separate coordinate conventions.

## From 0.4.0 to 0.4.1

For results produced with 0.4.0 or earlier, repeat the affected operations
with 0.4.1 or later.

| Result | When it was wrong |
| --- | --- |
| Depth, counts, pileup and filtered BAMs with a minimum MAPQ | Reads with MAPQ 255 were left out, including every unique STAR alignment |
| Depth and pileup with a minimum base quality | Reads without base qualities were left out |
| `query_alignment_*` on reads with hard clips | Positions were shifted by the clip |
| SAM text from `to_string`, records built with `from_dict` | Mate reference and tag types could change |
| BCF written from a BCF, unless its header lists INFO, FILTER then FORMAT | Filters, INFO and genotype keys could take the name of another one |
| `norm` output | Multi-allelic sites were not aligned, and split genotypes or PL could be wrong |
| `view -r` output on variants | Deletions and structural variants starting before the region were left out |
| `sort` output with undeclared contigs | Their records were mixed together |
| `faidx` with a contig named like another one followed by a colon | The sequence came from the other contig |
| `rubam-samtools view` with a `-q`, `-f` or `-F` value that is not a number | The filter was 0 |

`rubam.view` returned the text of Python objects instead of SAM lines. Use
`AlignmentFile.fetch` to get the records themselves.

## From 0.3.13 to 0.4.0

**Before sharing older exports**, verify sample names and metadata against
the source. Through 0.3.13, `subset_samples` and `drop_samples` could retain
all samples. See the [current projection rules](alpha.md#selecting-and-checking-variants).

For `BGZFile.write` in 0.3.12, 0.3.13 and 0.4.0-rc.1, compare decompressed
output with the original input. A write crossing a block boundary could be
short even with a valid EOF marker. Rebuild affected files and indexes from
the originals using 0.4.0 or later.

| Affected through 0.3.13 | Change in 0.4.0 | Regression test |
| --- | --- | --- |
| An incompatible BAM could move reads to another reference | Require identical ordered dictionaries, RG and PG definitions and sorted inputs. Reject invalid mate IDs, dangling tags and missing EOF. Preserve ties in input order. | `tests/test_stabilization.py`, `tests/test_tools_merge.py` and `tools::merge::tests` |
| Overwriting the input or a partial output | Stage the merged BAM next to the destination and atomically replace it only after successful finalization. Hard links count as aliases. | `test_merge_rejects_alias`, `test_truncated_merge_is_atomic` |
| Index creation could overwrite the data via a hard link | Reject aliases, stage BAI, TBI, CSI and FAI files and propagate write failures. Rebuild stale indexes from the matching data. | `test_index_never_overwrites_data_alias`, `test_variant_index_never_overwrites_data_alias` and `index_output::tests` |
| Whole-contig BAM query returned no reads | `fetch("chr1")` extends to the end. `fetch("chr1", 0, 0)` is empty. | `test_omitted_end_differs_from_zero` |
| Adjacent VCF windows repeated a SNV | `fetch("chr1", 9, 10)` selects base 10. Convert earlier one-based calls to `fetch_1based("chr1", 10, 10)`. A deletion can overlap multiple windows. BED, samtools region strings and depth functions retain their conventions. | `test_adjacent_variant_windows`, `test_variant_boundaries_and_deletion` |
| A closed handle could reopen a path, or lose a flush error | Use a context manager or explicit close. Independent iterators have their own handles. | `test_closed_means_closed`, `test_finalization_reports_io_error` |
| Sample filters silently retained all genotypes | Select samples before reading. Recheck old exports, including free text and metadata. | `tests/test_variant_file.py` |
| Short writes across BGZF block boundaries | Compare decompressed output with the original input and regenerate affected files and indexes. | `tests/test_bgzf_file.py` |

The merge command does not rename read groups or deduplicate query names.
Use an explicitly sorted input and rebuild indexes after replacing a BAM.
To roll back an installation, reinstall the previously pinned wheel into a separate
environment. Never rely on sample filtering in 0.3.13 or older versions.
