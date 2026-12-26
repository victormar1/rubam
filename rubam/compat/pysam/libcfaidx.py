"""FASTA files read by region, and FASTA or FASTQ files read in order."""

import os

from ..._rubam import _pysam
from ._remote import is_url, open_url
from .libcutils import encode_filename

FastqProxy = _pysam.FastqProxy
FastxRecord = _pysam.FastxRecord

__all__ = [
    "FastaFile",
    "FastqFile",
    "FastxFile",
    "Fastafile",
    "FastxRecord",
    "FastqProxy",
]


def _find(filename):
    """Path of a file, and its stream if it is remote."""
    path = os.fsdecode(encode_filename(filename))
    if is_url(path):
        return path, open_url(path)
    if path != "-" and not os.path.exists(filename):
        raise IOError("file `%s` not found" % filename)
    return path, None


class FastaFile(_pysam.FastaCore):
    """Random access to fasta formatted files that
    have been indexed by :term:`faidx`.

    The file is automatically opened. The index file of file
    ``<filename>`` is expected to be called ``<filename>.fai``.

    Parameters
    ----------

    filename : string
        Filename of fasta file to be opened.

    filepath_index : string
        Optional, filename of the index. By default this is
        the filename + ".fai".

    filepath_index_compressed : string
        Optional, filename of the index if fasta file is. By default this is
        the filename + ".gzi".

    Raises
    ------

    ValueError
        if index file is missing

    IOError
        if file could not be opened

    """

    _filename = None
    _references = None
    _lengths = None

    def __new__(cls, *args, **kwargs):
        self = super().__new__(cls)
        try:
            self._open(*args, **kwargs)
        except BaseException:
            self.close()
            raise
        return self

    def __len__(self):
        if not self.is_open():
            raise ValueError("calling len() on closed file")
        return len(self._references)

    def _open(self, filename, filepath_index=None, filepath_index_compressed=None):
        """open an indexed fasta file.

        This method expects an indexed fasta file.
        """
        self.close()
        self._filename = encode_filename(filename)
        try:
            path, stream = _find(filename)
        except OSError as e:
            if e.errno is None:
                raise
            raise IOError("error when opening file `%s`" % filename) from None

        # A missing index is built only if its name is not given.
        indexes = [None, None]
        if filepath_index:
            for i, index in enumerate((filepath_index, filepath_index_compressed)):
                if index:
                    if not os.path.exists(index):
                        raise IOError("filename {} does not exist".format(index))
                    indexes[i] = os.fsdecode(index)
        try:
            self._references, self._lengths = self._load(path, *indexes, stream)
        except OSError:
            raise IOError("error when opening file `%s`" % filename) from None
        self.reference2length = dict(zip(self._references, self._lengths))

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
        return False

    @property
    def closed(self):
        """bool indicating the current state of the file object.
        This is a read-only attribute; the close() method changes the value.
        """
        return not self.is_open()

    @property
    def filename(self):
        """filename associated with this object. This is a read-only attribute."""
        return self._filename

    @property
    def references(self):
        """tuple with the names of :term:`reference` sequences."""
        return self._references

    @property
    def nreferences(self):
        """int with the number of :term:`reference` sequences in the file.
        This is a read-only attribute."""
        return len(self._references) if self.references else None

    @property
    def lengths(self):
        """tuple with the lengths of :term:`reference` sequences."""
        return self._lengths

    def get_reference_length(self, reference):
        """return the length of reference."""
        return self.reference2length[reference]

    def __getitem__(self, reference):
        return self.fetch(reference)

    def __contains__(self, reference):
        """return true if reference in fasta file."""
        return reference in self.reference2length


class FastxFile(_pysam.FastxCore):
    r"""Stream access to :term:`fasta` or :term:`fastq` formatted files.

    The file is automatically opened.

    Entries in the file can be both fastq or fasta formatted or even a
    mixture of the two.

    This file object permits iterating over all entries in the
    file. Random access is not implemented. The iteration returns
    objects of type :class:`FastxRecord` or :class:`FastqProxy`
    as determined by `persist`.

    Parameters
    ----------
    filename : str
        Filename of fasta/fastq file to be opened.

    persist : bool

        If True (default) make a copy of the entry in the file during
        iteration. If set to False, no copy will be made. This will
        permit much faster iteration, but an entry will not persist
        when the iteration continues and an entry is read-only.

    Notes
    -----
    Prior to version 0.8.2, this class was called FastqFile.

    Raises
    ------
    IOError
        if file could not be opened


    Examples
    --------
    >>> with pysam.FastxFile(filename) as fh:
    ...    for entry in fh:
    ...        print(entry.name)
    ...        print(entry.sequence)
    ...        print(entry.comment)
    ...        print(entry.quality)
    >>> with pysam.FastxFile(filename) as fin, open(out_filename, mode='w') as fout:
    ...    for entry in fin:
    ...        fout.write(str(entry) + '\n')

    """

    _filename = None

    def __new__(cls, *args, **kwargs):
        self = super().__new__(cls)
        try:
            self._open(*args, **kwargs)
        except BaseException:
            self.close()
            raise
        return self

    def _open(self, filename, persist=True):
        """open a fastq/fasta file in *filename*

        Paramentes
        ----------

        persist : bool

            if True return a copy of the underlying data (default
            True).  The copy will persist even if the iteration
            on the file continues.

        """
        self.close()
        self._filename = encode_filename(filename)
        path, stream = _find(filename)
        self._load(path, bool(persist), stream)
        self._filename = filename

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
        return False

    @property
    def closed(self):
        """bool indicating the current state of the file object.
        This is a read-only attribute; the close() method changes the value.
        """
        return not self.is_open()

    @property
    def filename(self):
        """string with the filename associated with this object."""
        return self._filename


# Compatibility Layer for pysam 0.8.1
class FastqFile(FastxFile):
    """FastqFile is deprecated: use FastxFile instead"""


# Compatibility Layer for pysam < 0.8
class Fastafile(FastaFile):
    """Fastafile is deprecated: use FastaFile instead"""
