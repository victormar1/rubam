"""Aligned segments, and the constants of their CIGAR and flags."""

import re
from enum import IntEnum

from ..._rubam import _pysam

__all__ = [
    "AlignedSegment",
    "PileupColumn",
    "PileupRead",
    "CIGAR_OPS",
    "CMATCH",
    "CINS",
    "CDEL",
    "CREF_SKIP",
    "CSOFT_CLIP",
    "CHARD_CLIP",
    "CPAD",
    "CEQUAL",
    "CDIFF",
    "CBACK",
    "SAM_FLAGS",
    "FPAIRED",
    "FPROPER_PAIR",
    "FUNMAP",
    "FMUNMAP",
    "FREVERSE",
    "FMREVERSE",
    "FREAD1",
    "FREAD2",
    "FSECONDARY",
    "FQCFAIL",
    "FDUP",
    "FSUPPLEMENTARY",
    "KEY_NAMES",
    "reverse_complement",
    "reverse_complement_inplace",
]

AlignedSegment = _pysam.AlignedSegment
PileupColumn = _pysam.PileupColumn
PileupRead = _pysam.PileupRead
reverse_complement = _pysam.reverse_complement
reverse_complement_inplace = _pysam.reverse_complement_inplace


class _FlexibleEnum(IntEnum):
    """An enumeration that accepts any integer, as those of C."""

    @classmethod
    def _missing_(cls, value):
        value = int(value)
        member = int.__new__(cls, value)
        member._name_ = None
        member._value_ = value
        return member

    def __repr__(self):
        if self._name_ is None:
            return "<%s: %d>" % (type(self).__name__, self)
        return "<%s.%s: %d>" % (type(self).__name__, self._name_, self)


class CIGAR_OPS(_FlexibleEnum):
    """Operations of a CIGAR."""

    CMATCH = 0
    CINS = 1
    CDEL = 2
    CREF_SKIP = 3
    CSOFT_CLIP = 4
    CHARD_CLIP = 5
    CPAD = 6
    CEQUAL = 7
    CDIFF = 8
    CBACK = 9


class SAM_FLAGS(_FlexibleEnum):
    """Bits of the flag of an alignment."""

    FPAIRED = 1
    FPROPER_PAIR = 2
    FUNMAP = 4
    FMUNMAP = 8
    FREVERSE = 16
    FMREVERSE = 32
    FREAD1 = 64
    FREAD2 = 128
    FSECONDARY = 256
    FQCFAIL = 512
    FDUP = 1024
    FSUPPLEMENTARY = 2048


globals().update(CIGAR_OPS.__members__)
globals().update(SAM_FLAGS.__members__)

CIGAR2CODE = {code: op for op, code in enumerate(b"MIDNSHP=XB")}
CIGAR_REGEX = re.compile(r"(\d+)([MIDNSHP=XB])")

# names for keys in dictionary representation of an AlignedSegment
KEY_NAMES = [
    "name",
    "flag",
    "ref_name",
    "ref_pos",
    "map_quality",
    "cigar",
    "next_ref_name",
    "next_ref_pos",
    "length",
    "seq",
    "qual",
    "tags",
]

# type codes of tags to codes and sizes of the struct module
DATATYPE2FORMAT = {
    ord("c"): ("b", 1),
    ord("C"): ("B", 1),
    ord("s"): ("h", 2),
    ord("S"): ("H", 2),
    ord("i"): ("i", 4),
    ord("I"): ("I", 4),
    ord("f"): ("f", 4),
    ord("d"): ("d", 8),
    ord("A"): ("c", 1),
    ord("a"): ("c", 1),
}
