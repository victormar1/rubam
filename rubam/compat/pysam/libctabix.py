"""Tabix files: compressed, indexed tables, and files read line by line."""

import os

from ..._rubam import _pysam
from ._remote import is_url
from .libchtslib import HTSFile, find_index, open_handle
from .libcutils import encode_filename, force_bytes, force_str

__all__ = [
    "tabix_index",
    "tabix_compress",
    "TabixFile",
    "Tabixfile",
    "asTuple",
    "asGTF",
    "asGFF3",
    "asVCF",
    "asBed",
    "GZIterator",
    "GZIteratorHead",
    "tabix_iterator",
    "tabix_generic_iterator",
    "tabix_file_iterator",
]

GZIterator = _pysam.GZIterator
GZIteratorHead = _pysam.GZIteratorHead
GZIteratorParsed = _pysam.GZIteratorParsed
Parser = _pysam.Parser
TabixIterator = _pysam.TabixIterator
TabixIteratorParsed = _pysam.TabixIteratorParsed
asBed = _pysam.asBed
asGFF3 = _pysam.asGFF3
asGTF = _pysam.asGTF
asTuple = _pysam.asTuple
asVCF = _pysam.asVCF
tabix_file_iterator = _pysam.tabix_file_iterator

# Preset, sequence, start and end columns, comment character, lines to skip.
TBX_GENERIC = 0
TBX_SAM = 1
TBX_VCF = 2
TBX_UCSC = 0x10000

PRESETS = {
    "gff": (TBX_GENERIC, 1, 4, 5, ord("#"), 0),
    "bed": (TBX_UCSC, 1, 2, 3, ord("#"), 0),
    "psltbl": (TBX_UCSC, 15, 17, 18, ord("#"), 0),
    "sam": (TBX_SAM, 3, 4, 0, ord("@"), 0),
    "vcf": (TBX_VCF, 1, 2, 0, ord("#"), 0),
}


def _path(filename):
    return os.fsdecode(encode_filename(filename))


def _load_index(filename, index):
    """Index of a table, or None. A remote one is copied to the working folder."""
    if is_url(index):
        try:
            index = find_index(index, ())
        except OSError:
            return None
    return _pysam.VariantIndex.load(os.fsdecode(filename), os.fsdecode(index), True)


class TabixFile(HTSFile):
    """Random access to bgzf formatted files that
    have been indexed by :term:`tabix`.

    The file is automatically opened. The index file of file
    ``<filename>`` is expected to be called ``<filename>.tbi``
    by default (see parameter `index`).

    Parameters
    ----------

    filename : string
        Filename of bgzf file to be opened.

    index : string
        The filename of the index. If not set, the default is to
        assume that the index is called ``filename.tbi``

    mode : char
        The file opening mode. Currently, only ``r`` is permitted.

    parser : :class:`pysam.Parser`

        sets the default parser for this tabix file. If `parser`
        is None, the results are returned as an unparsed string.
        Otherwise, `parser` is assumed to be a functor that will return
        parsed data (see for example :class:`~pysam.asTuple` and
        :class:`~pysam.asGTF`).

    encoding : string

        The encoding passed to the parser

    threads: integer
        Number of threads to use for decompressing Tabix files.
        (Default=1)


    Raises
    ------

    ValueError
        if index file is missing.

    IOError
        if file could not be opened
    """

    filename_index = None

    def __new__(cls, filename, mode="r", parser=None, index=None, encoding="ascii",
                threads=1, *args, **kwargs):
        if not (parser is None or isinstance(parser, Parser)):
            raise TypeError(
                "Cannot convert %s to pysam.libctabix.Parser" % type(parser).__name__
            )
        self = super().__new__(cls)
        self._parser = parser
        self._index = None
        self._encoding = encoding
        try:
            self._open(filename, mode, index, *(args or (threads,)), **kwargs)
        except BaseException:
            self._abort_open()
            raise
        return self

    def _open(self, filename, mode="r", index=None, threads=1):
        """open a :term:`tabix file` for reading."""
        if mode != "r":
            raise ValueError("invalid file opening mode `%s`" % mode)

        self.close()
        self.mode = mode
        self.threads = threads

        if hasattr(filename, "__fspath__"):
            filename = os.fspath(filename)
        suffix = b".tbi" if isinstance(filename, bytes) else ".tbi"
        filename_index = index or (filename + suffix)
        self.filename = encode_filename(filename)
        self.filename_index = encode_filename(filename_index)

        self.is_stream = self.filename == b"-"
        self.is_remote = is_url(self.filename)

        if not self.is_remote:
            if not os.path.exists(filename):
                raise IOError("file `%s` not found" % force_str(filename))

            if not (os.path.exists(filename_index) or is_url(self.filename_index)):
                raise IOError("index `%s` not found" % force_str(filename_index))

        try:
            self.htsfile = open_handle(self.filename, mode, threads)
        except OSError:
            raise IOError("could not open file `%s`" % force_str(filename)) from None

        self._index = _load_index(self.filename, self.filename_index)
        if self._index is None:
            raise IOError("could not open index for `%s`" % force_str(filename))

        if not self.is_stream:
            self.start_offset = self.tell()

    def _dup(self):
        """return a copy of this tabix file.

        The file is being re-opened.
        """
        return TabixFile(
            self.filename,
            mode="r",
            threads=self.threads,
            parser=self._parser,
            index=self.filename_index,
            encoding=self._encoding,
        )

    def fetch(self, reference=None, start=None, end=None, region=None, parser=None,
              multiple_iterators=False):
        """fetch one or more rows in a :term:`region` using 0-based
        indexing. The region is specified by :term:`reference`,
        *start* and *end*. Alternatively, a samtools :term:`region`
        string can be supplied.

        Without *reference* or *region* all entries will be fetched.

        If only *reference* is set, all reads matching on *reference*
        will be fetched.

        If *parser* is None, the default parser will be used for
        parsing.

        Set *multiple_iterators* to true if you will be using multiple
        iterators on the same file at the same time. The iterator
        returned will receive its own copy of a filehandle to the file
        effectively re-opening the file. Re-opening a file creates
        some overhead, so beware.

        """
        if self.htsfile is None:
            raise ValueError("I/O operation on closed file")

        # convert coordinates to region string, which is one-based
        if reference:
            if end is not None:
                if end < 0:
                    raise ValueError("end out of range (%i)" % end)
                if start is None:
                    start = 0
                if start < 0:
                    raise ValueError("start out of range (%i)" % start)
                if start > end:
                    raise ValueError("start (%i) >= end (%i)" % (start, end))
                if start == end:
                    return EmptyIterator()
                region = "%s:%i-%i" % (reference, start + 1, end)
            elif start is not None:
                if start < 0:
                    raise ValueError("start out of range (%i)" % start)
                region = "%s:%i" % (reference, start + 1)
            else:
                region = reference

        fileobj = self._dup() if multiple_iterators else self
        encoding = fileobj._encoding
        if parser is None:
            parser = fileobj._parser
        if parser is not None:
            parser.set_encoding(encoding)

        rows = _pysam.tabix_rows(
            fileobj,
            fileobj.htsfile,
            fileobj._index,
            None if region is None else force_bytes(region, encoding),
            encoding,
            parser,
        )
        if rows is not None:
            return rows
        if region is not None:
            raise ValueError("could not create iterator for region '%s'" % force_str(region))
        if self.contigs:
            # when accessing a tabix file created prior tabix 1.0
            # the full-file iterator is empty.
            raise ValueError("could not create iterator, possible tabix version mismatch")
        return EmptyIterator()

    @property
    def header(self):
        """the file header.

        The file header consists of the lines at the beginning of a
        file that are prefixed by the comment character ``#``.

        .. note::
            The header is returned as an iterator presenting lines
            without the newline character.
        """
        try:
            handle = open_handle(self.filename, "r")
        except OSError:
            raise OSError(
                "could not open {} for reading header".format(self.filename)
            ) from None
        try:
            index = self._index or _load_index(self.filename, self.filename_index)
            if index is None:
                raise OSError("could not load .tbi/.csi index of {}".format(self.filename))
            lines = _pysam.tabix_header(handle, index)
        finally:
            handle.close()
        return [force_str(line, self._encoding) for line in lines]

    @property
    def contigs(self):
        """list of chromosome names"""
        if self._index is None:
            raise ValueError("I/O operation on closed file")
        return list(self._index.names(None))

    def close(self):
        """
        closes the :class:`pysam.TabixFile`."""
        self._index = None
        try:
            super().close()
        except OSError:
            pass


class Tabixfile(TabixFile):
    """Tabixfile is deprecated: use TabixFile instead"""


class EmptyIterator:
    """empty iterator"""

    def __iter__(self):
        return self

    def __next__(self):
        raise StopIteration()


class tabix_generic_iterator(_pysam.TableIterator):
    """iterate over ``infile``.

    Permits the use of file-like objects for example from the gzip module.
    """


def tabix_iterator(infile, parser):
    """return an iterator over all entries in a file.

    Results are returned parsed as specified by the *parser*. If
    *parser* is None, the results are returned as an unparsed string.
    Otherwise, *parser* is assumed to be a functor that will return
    parsed data (see for example :class:`~pysam.asTuple` and
    :class:`~pysam.asGTF`).

    """
    return tabix_generic_iterator(infile, parser)


def tabix_compress(filename_in, filename_out, force=False):
    """compress *filename_in* writing the output to *filename_out*.

    Raise an IOError if *filename_out* already exists, unless *force*
    is set.
    """
    if not force and os.path.exists(filename_out):
        raise IOError("Filename '%s' already exists, use *force* to overwrite" % filename_out)
    try:
        out = open(_path(filename_out), "wb")
    except OSError as e:
        raise OSError(
            e.errno, "Could not open output: %s" % e.strerror, force_str(filename_out)
        ) from None
    out.close()
    try:
        open(_path(filename_in), "rb").close()
    except OSError as e:
        raise OSError(
            e.errno, "Could not open input: %s" % e.strerror, force_str(filename_in)
        ) from None
    _pysam.tabix_compress(_path(filename_in), _path(filename_out))


def _character(text):
    if len(text) != 1:
        raise ValueError(
            "only single character unicode strings can be converted to Py_UCS4, "
            "got length %d" % len(text)
        )
    return ord(text)


def tabix_index(
    filename,
    force=False,
    seq_col=None,
    start_col=None,
    end_col=None,
    preset=None,
    meta_char="#",
    line_skip=0,
    zerobased=False,
    min_shift=-1,
    index=None,
    keep_original=False,
    csi=False,
):
    """index tab-separated *filename* using tabix.

    An existing index will not be overwritten unless *force* is set.

    The index will be built from coordinates in columns *seq_col*,
    *start_col* and *end_col*.

    The contents of *filename* have to be sorted by contig and
    position - the method does not check if the file is sorted.

    Column indices are 0-based. Note that this is different from the
    tabix command line utility where column indices start at 1.

    Coordinates in the file are assumed to be 1-based unless
    *zerobased* is set.

    If *preset* is provided, the column coordinates are taken from a
    preset. Valid values for preset are "gff", "bed", "sam", "vcf",
    "psltbl", "bcf".

    Lines beginning with *meta_char* and the first *line_skip* lines
    will be skipped.

    If *filename* is not detected as a gzip file it will be automatically
    compressed. The original file will be removed and only the compressed
    file will be retained.

    By default or when *min_shift* is 0, creates a TBI index. If *min_shift*
    is greater than zero and/or *csi* is True, creates a CSI index with a
    minimal interval size of 1<<*min_shift* (1<<14 if only *csi* is set).

    *index* controls the filename which should be used for creating the index.
    If not set, the default is to append ``.tbi`` to *filename*.

    When automatically compressing files, if *keep_original* is set the
    uncompressed file will not be deleted.

    returns the filename of the compressed data

    """
    if preset is None and (seq_col is None or start_col is None or end_col is None):
        raise ValueError("neither preset nor seq_col,start_col and end_col given")

    try:
        handle = _pysam.HtsHandle(_path(filename), "r")
    except OSError as e:
        raise IOError("Could not open file '%s': %s" % (filename, e.strerror or e)) from None
    compression, is_bcf = handle.compression, handle.format == "BCF"
    handle.close()

    if compression == "NONE":
        tabix_compress(filename, filename + ".gz", force=force)
        if not keep_original:
            os.unlink(filename)
        filename += ".gz"

    conf = None
    if preset == "bcf" or is_bcf:
        csi = True
    elif preset:
        try:
            conf = PRESETS[preset]
        except KeyError:
            raise KeyError(
                "unknown preset '%s', valid presets are '%s'" % (preset, ",".join(PRESETS))
            )
    else:
        if end_col is None:
            end_col = -1
        conf = (
            TBX_UCSC if zerobased else TBX_GENERIC,
            seq_col + 1,
            start_col + 1,
            end_col + 1,
            _character(meta_char),
            line_skip,
        )

    if csi or min_shift > 0:
        suffix = ".csi"
        if min_shift <= 0:
            min_shift = 14
    else:
        suffix = ".tbi"
        min_shift = 0

    index = index or filename + suffix
    if not force and os.path.exists(index):
        raise IOError("filename '%s' already exists, use *force* to overwrite" % index)

    try:
        if is_bcf:
            _pysam.bcf_index_build(_path(filename), _path(index), min_shift)
        elif conf is None:
            raise ValueError("not a BCF file")
        else:
            _pysam.tabix_index_build(_path(filename), _path(index), min_shift, conf)
    except (OSError, ValueError) as e:
        raise OSError("building of index for {} failed".format(filename)) from e

    return filename
