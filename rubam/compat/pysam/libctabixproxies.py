"""Rows of tables, whose fields are converted when they are asked for."""

from ..._rubam import _pysam
from .libcutils import force_bytes, force_str

BedProxy = _pysam.BedProxy
GFF3Proxy = _pysam.GFF3Proxy
GTFProxy = _pysam.GTFProxy
NamedTupleProxy = _pysam.NamedTupleProxy
TupleProxy = _pysam.TupleProxy
TupleProxyIterator = _pysam.TupleProxyIterator
VCFProxy = _pysam.VCFProxy


def toDot(v):
    """convert value to '.' if None"""
    return "." if v is None else str(v)


def quote(v):
    """return a quoted attribute."""
    return '"%s"' % v if isinstance(v, str) else str(v)


__all__ = [
    "TupleProxy",
    "NamedTupleProxy",
    "GTFProxy",
    "GFF3Proxy",
    "BedProxy",
    "VCFProxy",
]
