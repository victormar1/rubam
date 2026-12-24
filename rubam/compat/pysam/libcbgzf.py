"""Functions that read and write block gzipped files.

The user of the file doesn't have to worry about the compression
and random access is allowed if an index file is present."""

import io

from ..._rubam import _pysam

__all__ = ["BGZFile"]

BUFFER_SIZE = io.DEFAULT_BUFFER_SIZE

BGZFile = _pysam.BGZFile
