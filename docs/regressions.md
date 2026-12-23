# Migration and regression register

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
