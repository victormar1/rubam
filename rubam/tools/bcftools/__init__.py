"""Pure-Rust ports of bcftools subcommands.

Each function takes the same arguments as the corresponding bcftools
subcommand whenever possible. `output_type` is 'v' (VCF), 'z' (BGZF VCF.gz) or
'b' (BCF), and follows the extension of the output by default.
"""

from __future__ import annotations

from os import fspath

from rubam._rubam import bcftools_view as _view
from rubam._rubam import bcftools_sort as _sort_bcf
from rubam._rubam import bcftools_index as _bcftools_index
from rubam._rubam import bcftools_concat as _concat
from rubam._rubam import bcftools_query as _query
from rubam._rubam import bcftools_stats as _stats
from rubam._rubam import bcftools_norm as _norm


def view(
    input: str,
    *,
    region: str | None = None,
    samples: list[str] | None = None,
    output: str | None = None,
    output_type: str | None = None,
    header_only: bool = False,
    no_header: bool = False,
) -> int:
    """bcftools view equivalent. Returns the number of records written.

    region: comma-separated 'chr', 'chr:pos', 'chr:start-' or 'chr:start-end'
    (1-based inclusive). Records are kept when their reference span overlaps.
    """
    return _view(
        input,
        region=region,
        samples=samples,
        output=output,
        output_type=output_type,
        header_only=header_only,
        no_header=no_header,
    )


def sort(input: str, output: str, *, output_type: str | None = None,
         memory_limit: int = 64 << 20, temp_dir=None) -> int:
    """Stably sort variants by contig declaration order, then position.

    VCF output places undeclared contigs last in order of first appearance.
    BCF requires header declarations. Return the number of records written.
    memory_limit budgets the encoded batch and sort keys
    in bytes. A larger record gets its own run. Headers, codec and merge
    buffers are separate. Runs use temp_dir or the output directory
    (input directory for streams). Only regular files support rollback.
    """
    if isinstance(memory_limit, bool):
        raise TypeError("memory_limit must be an integer byte count")
    if memory_limit <= 0:
        raise ValueError("memory_limit must be positive")
    return _sort_bcf(fspath(input), fspath(output), output_type=output_type,
                     memory_limit=memory_limit, temp_dir=temp_dir)


def index(input: str, *, csi: bool = False, force: bool = False) -> str:
    """bcftools index equivalent. Returns the path of the written index."""
    return _bcftools_index(input, csi=csi, force=force)


def query(input: str, format: str, *, output: str) -> int:
    """bcftools query equivalent. Returns the number of records emitted.

    The format string supports the standard bcftools placeholders:
      %CHROM, %POS, %END, %ID, %REF, %ALT, %QUAL, %FILTER, %INFO/KEY or %KEY,
      and per-sample %SAMPLE, %GT, %TGT, %FORMATKEY inside [ ... ].
    %KEY{0} takes the first value of a list.
    A %INFO/KEY or FORMATKEY that a record does not have is written as '.'.
    Escape sequences \\t and \\n are recognized.
    """
    return _query(input, format, output)


def concat(inputs: list[str], output: str, *, output_type: str | None = None) -> int:
    """bcftools concat equivalent. Glue multiple sorted VCFs / BCFs.

    Headers must be compatible: same sample names, same contig list and same
    type for each key. The records of a contig must be contiguous.
    Returns the total number of records written.
    """
    return _concat(list(inputs), output, output_type=output_type)


def stats(input: str) -> dict:
    """bcftools stats equivalent (subset).

    Returns a dict with:
      total_records, no_alts, snps, indels, mnps, complex,
      transitions, transversions, ts_tv_ratio,
      samples: { name: {hom_ref, het, hom_alt, missing} }
    A multi-allelic record counts once in each class found among its alleles.
    """
    return _stats(input)


def norm(
    input: str,
    output: str,
    *,
    output_type: str | None = None,
    multiallelic: str = "",
    reference: str | None = None,
) -> dict:
    """bcftools norm equivalent.

    multiallelic='-' splits multi-allelic sites into one ALT per record.
    reference=path checks REF, trims and left-aligns alleles, and restores the
    order of positions (.fai auto-built).

    Returns a dict: {records_in, records_out, left_aligned}.
    """
    return _norm(
        input,
        output,
        output_type=output_type,
        multiallelic=multiallelic,
        reference=reference,
    )


__all__ = ["concat", "index", "norm", "query", "sort", "stats", "view"]
