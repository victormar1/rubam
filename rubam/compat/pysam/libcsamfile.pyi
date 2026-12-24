from .libcalignedsegment import AlignedSegment
from .libcalignmentfile import AlignmentFile

__all__ = ["Samfile", "AlignedRead"]

class AlignedRead(AlignedSegment): ...
class Samfile(AlignmentFile): ...
