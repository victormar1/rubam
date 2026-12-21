"""Typed depth and pileup results. Optional dependencies are imported on demand."""
from __future__ import annotations

import os
from pathlib import Path
import tempfile
from typing import NamedTuple

from . import _rubam
from ._rubam import count_reads, flag_stats, get_depths_regions
from .reports import panel_coverage


def _check_destination(path, sources):
    target = Path(path)
    for source in sources:
        if source is not None:
            src = Path(source)
            if src.resolve() == target.resolve() or (
                target.exists() and src.exists() and os.path.samefile(src, target)
            ):
                raise ValueError("output aliases an input or its index")
    return target


class Coverage:
    """One contig, one-based positions. Columns share the Rust-owned arrays."""

    def __init__(self, chromosome, arrays, sources):
        self.chromosome = chromosome
        self._sources = sources
        names = ("position", "depth") if len(arrays) == 2 else (
            "position", "a", "c", "g", "t", "n", "depth"
        )
        self._columns = dict(zip(names, arrays))

    def __len__(self):
        return len(self._columns["position"])

    def to_numpy(self):
        """Return a mapping of column names to arrays without dtype promotion."""
        return dict(self._columns)

    def to_pandas(self):
        import pandas as pd
        frame = pd.DataFrame(self._columns, copy=False)
        frame.attrs.update(contig=self.chromosome, coordinates="1-based")
        return frame

    def to_arrow(self):
        import pyarrow as pa
        return pa.table(self._columns).replace_schema_metadata(
            {b"contig": self.chromosome.encode(), b"coordinates": b"1-based"}
        )

    def to_polars(self):
        import polars as pl
        return pl.from_arrow(self.to_arrow())

    def to_parquet(self, path, **options):
        return _write(path, iter([self]), "parquet", **options)

    def to_ipc(self, path):
        return _write(path, iter([self]), "arrow")


def _sources(path, ref):
    src = Path(path)
    sources = [src]
    for suffix in (".bai", ".csi", ".crai"):
        sources.extend((str(src) + suffix, src.with_suffix(suffix)))
    if ref is not None:
        sources.extend((ref, str(ref) + ".fai", str(ref) + ".gzi"))
    return sources


def _capacity(kind, max_memory):
    if kind not in ("depth", "pileup"):
        raise ValueError("kind must be depth or pileup")
    # Numeric buffers, including chunk assembly. Arrow/Parquet codecs,
    # indexes, reader state and reference sequences are outside this budget.
    width = 16 if kind == "depth" else 56
    if max_memory is None:
        return None
    if not isinstance(max_memory, int) or max_memory < width:
        raise ValueError(f"max_memory must allow at least one row ({width} bytes)")
    return max_memory // width


def _result(kind, path, chrom, start, end, *, step=1, max_memory=None,
            reference_filename=None, **options):
    import numpy  # noqa: F401  check before entering the native array API
    if not 1 <= start <= end or step < 1:
        raise ValueError("expected 1 <= start <= end and step >= 1")
    rows = (end - start) // step + 1
    limit = _capacity(kind, max_memory)
    if limit is not None and rows > limit:
        raise MemoryError("result exceeds max_memory, use analytics.batches()")
    func = _rubam.get_depths_numpy if kind == "depth" else _rubam.pileup_bases_numpy
    ref = None if reference_filename is None else os.fspath(reference_filename)
    arrays = func(os.fspath(path), chrom, start, end, step=step,
                  reference_filename=ref, **options)
    return Coverage(chrom, arrays, _sources(path, ref))


def get_depths(path, chromosome, start, end, **options):
    """One typed depth result for an inclusive region."""
    return _result("depth", path, chromosome, start, end, **options)


def pileup_bases(path, chromosome, start, end, **options):
    """One typed result with A/C/G/T/N counts and depth."""
    return _result("pileup", path, chromosome, start, end, **options)


def batches(path, chromosome, start, end, *, kind="depth", step=1,
            chunk_size=1_000_000, max_memory=None, **options):
    """Stream results on a single sampling grid. chunk_size is a span in bases."""
    if not 1 <= start <= end or step < 1 or chunk_size < 1:
        raise ValueError("invalid interval, step or chunk_size")
    rows = (chunk_size - 1) // step + 1
    limit = _capacity(kind, max_memory)
    if limit is not None:
        rows = min(rows, limit)
    for first in range(start, end + 1, rows * step):
        last = min(end, first + (rows - 1) * step)
        yield _result(kind, path, chromosome, first, last, step=step,
                      max_memory=max_memory, **options)


def _write(path, stream, fmt, **options):
    import pyarrow as pa
    if fmt not in ("parquet", "arrow"):
        raise ValueError("format must be parquet or arrow")
    first = next(stream)
    target = _check_destination(path, first._sources)
    table = first.to_arrow()
    del first
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
        name = tmp.name
    try:
        with open(name, "wb") as file:
            if fmt == "parquet":
                import pyarrow.parquet as pq
                writer = pq.ParquetWriter(file, table.schema, **options)
            else:
                writer = pa.ipc.new_file(file, table.schema, **options)
            with writer:
                writer.write_table(table)
                count = len(table)
                del table
                for batch in stream:
                    writer.write_table(batch.to_arrow())
                    count += len(batch)
                    del batch
        os.replace(name, target)
        return count
    finally:
        if os.path.exists(name):
            os.unlink(name)


def export(path, chromosome, start, end, output, *, format=None, **options):
    """Atomically stream one interval to Arrow IPC or Parquet. Return rows written."""
    fmt = format or Path(output).suffix.lower().lstrip(".")
    return _write(output, batches(path, chromosome, start, end, **options), fmt)


def pileup_at_positions(path, positions, **options):
    """Preserve requested order and duplicates. Positions are one-based."""
    import pandas as pd
    rows = []
    for chrom, pos in positions:
        result = pileup_bases(path, chrom, pos, pos, **options)
        rows.append((chrom, *(a[0] for a in result.to_numpy().values())))
    return pd.DataFrame(rows, columns=["contig", "position", "a", "c", "g", "t", "n", "depth"])


def coverage_summary(path, bed, **options):
    """One row per BED interval with the panel coverage metrics."""
    import pandas as pd
    return pd.DataFrame(panel_coverage(path, bed, **options)["intervals"])


class BedInterval(NamedTuple):
    contig: str
    start: int
    end: int


def callable_regions(path, *, min_depth=10, max_depth=200, **options):
    """BED intervals with inclusive depth bounds. Over-depth bases are excluded."""
    import numpy as np
    if not 0 <= min_depth <= max_depth < 2**32 - 1 or options.get("step", 1) != 1:
        raise ValueError("invalid depth bounds or sampling step")
    with _rubam.AlignmentFile(path, reference_filename=options.get("reference_filename")) as f:
        refs = list(zip(f.references, f.lengths))
    out = []
    for chrom, length in refs:
        for batch in batches(path, chrom, 1, length, max_depth=max_depth + 1, **options):
            data = batch.to_numpy()
            ok = (data["depth"] >= min_depth) & (data["depth"] <= max_depth)
            edges = np.flatnonzero(np.diff(np.r_[False, ok, False])).reshape(-1, 2)
            offset = int(data["position"][0]) - 1
            for lo, hi in edges:
                a, b = offset + int(lo), offset + int(hi)
                if out and out[-1].contig == chrom and out[-1].end == a:
                    a = out.pop().start
                out.append(BedInterval(chrom, a, b))
    return out


__all__ = ["Coverage", "BedInterval", "get_depths", "get_depths_regions", "pileup_bases",
           "count_reads", "flag_stats", "batches", "export", "pileup_at_positions",
           "coverage_summary", "callable_regions"]
