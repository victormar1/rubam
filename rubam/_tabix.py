"""Native TBI/CSI reader. Each fetch owns an independent BGZF stream."""
import os
from pathlib import Path
from ._rubam import TabixFile as _Reader


class TabixFile:
    def __init__(self, filename, *, index=None, mode="r", encoding="utf-8"):
        self.filename = os.fspath(filename)
        if mode != "r" or encoding.lower().replace("-", "") != "utf8":
            raise ValueError("TabixFile supports UTF-8 read mode")
        path = Path(filename)
        if not path.is_file():
            raise FileNotFoundError("Tabix data file is missing")
        candidates = [Path(index)] if index is not None else [
            Path(str(path) + suffix) for suffix in (".tbi", ".csi")]
        idx = next((p for p in candidates if p.is_file()), None)
        if idx is None:
            raise FileNotFoundError("Tabix index is missing")
        if idx.stat().st_mtime_ns < path.stat().st_mtime_ns:
            raise OSError("Tabix index is older than its input")
        self._reader = _Reader(path, idx)
        self.contigs = tuple(self._reader.contigs())

    @property
    def is_open(self):
        return self._reader is not None

    def close(self):
        self._reader = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def fetch(self, reference=None, start=None, end=None, *, region=None,
              multiple_iterators=False, parser=None):
        if not self.is_open:
            raise OSError("TabixFile is closed")
        if region is not None:
            if any(x is not None for x in (reference, start, end)):
                raise ValueError("use either region or coordinates")
            if region in self.contigs:
                reference = region
            else:
                reference, _, coords = region.rpartition(":")
                first, _, last = coords.replace(",", "").partition("-")
                start, end = int(first) - 1, int(last) if last else None
        if not reference:
            raise ValueError("missing Tabix reference")
        begin = 0 if start is None else start
        stop = (1 << 63) - 1 if end is None else end
        if begin < 0 or stop < begin:
            raise ValueError("expected 0 <= start <= end")
        if begin == stop:
            return iter(())
        lines = self._reader.query(reference, begin, stop)
        return lines if parser is None else map(parser, lines)
