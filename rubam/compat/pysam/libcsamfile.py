"""Names of old releases for alignment files and reads."""

from .libcalignedsegment import AlignedSegment
from .libcalignmentfile import AlignmentFile

__all__ = ["Samfile", "AlignedRead"]


class Samfile(AlignmentFile):
    """Deprecated alternative for :class:`~pysam.AlignmentFile`

    Added for backwards compatibility with pysam <= 0.8.0
    """


class AlignedRead(AlignedSegment):
    """Deprecated alternative for :class:`~pysam.AlignedSegment`

    Added for backwards compatibility with pysam <= 0.8.0
    """
