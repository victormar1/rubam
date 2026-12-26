"""Variant files: VCF and BCF."""

import os

from ..._rubam import _pysam
from ._remote import is_url, open_url
from .libchtslib import INDEX_DELIMITER, HTSFile, _find
from .libcutils import MAX_POS, encode_filename, force_bytes

VariantContig = _pysam.VariantContig
VariantHeader = _pysam.VariantHeader
VariantHeaderContigs = _pysam.VariantHeaderContigs
VariantHeaderMetadata = _pysam.VariantHeaderMetadata
VariantHeaderRecord = _pysam.VariantHeaderRecord
VariantHeaderRecords = _pysam.VariantHeaderRecords
VariantHeaderSamples = _pysam.VariantHeaderSamples
VariantMetadata = _pysam.VariantMetadata
VariantRecord = _pysam.VariantRecord
VariantRecordFilter = _pysam.VariantRecordFilter
VariantRecordFormat = _pysam.VariantRecordFormat
VariantRecordInfo = _pysam.VariantRecordInfo
VariantRecordSample = _pysam.VariantRecordSample
VariantRecordSamples = _pysam.VariantRecordSamples

__all__ = [
    "VariantFile",
    "VariantHeader",
    "VariantHeaderRecord",
    "VariantHeaderRecords",
    "VariantMetadata",
    "VariantHeaderMetadata",
    "VariantContig",
    "VariantHeaderContigs",
    "VariantHeaderSamples",
    "VariantRecordFilter",
    "VariantRecordFormat",
    "VariantRecordInfo",
    "VariantRecordSamples",
    "VariantRecord",
    "VariantRecordSample",
    "BaseIndex",
    "BCFIndex",
    "TabixIndex",
    "BaseIterator",
    "BCFIterator",
    "TabixIterator",
    "VariantRecord",
]

_nothing = object()
_EPIPE = 32


class BaseIndex(object):
    """A mapping from the names of the sequences of an index to their numbers."""

    def __init__(self):
        self._refs = ()
        self._refmap = {}

    def __len__(self):
        return len(self._refs)

    def __bool__(self):
        return len(self._refs) != 0

    def __getitem__(self, key):
        if isinstance(key, int):
            return self._refs[key]
        else:
            return self._refmap[key]

    def __iter__(self):
        return iter(self._refs)

    def get(self, key, default=None):
        """Retrieve the integer index for the reference sequence named `key`, or `default` if not present."""
        try:
            return self[key]
        except KeyError:
            return default

    def __contains__(self, key):
        try:
            self[key]
        except KeyError:
            return False
        else:
            return True

    def iterkeys(self):
        """Return an iterator over the reference sequence names in this index."""
        return iter(self)

    def itervalues(self):
        """Return an iterator over the integer indices of reference sequences."""
        for key in self:
            yield self[key]

    def iteritems(self):
        """Return an iterator over (reference name, integer index) pairs."""
        for key in self:
            yield (key, self[key])

    def keys(self):
        """Return a list of reference sequence names in this index."""
        return list(self)

    def items(self):
        """Return a list of (reference name, integer index) pairs."""
        return list(self.iteritems())

    def values(self):
        """Return a list of integer indices of reference sequences."""
        return list(self.itervalues())

    def update(self, items=(), **kwargs):
        """D.update([E, ]**F) -> None.

        Update D from dict/iterable E and F.
        """
        if hasattr(items, "items"):
            for k, v in items.items():
                self[k] = v
        else:
            for k, v in items:
                self[k] = v

        for k, v in kwargs.items():
            self[k] = v

    def pop(self, key, default=_nothing):
        """Remove `key` and return its integer index, or `default` if it is not present."""
        try:
            value = self[key]
            del self[key]
            return value
        except KeyError:
            if default is not _nothing:
                return default
            raise

    # Mappings can be compared, thus not hashed by default.
    __hash__ = object.__hash__

    def _load(self, core, header=None):
        if core is None:
            raise ValueError("Invalid index object")
        self._core = core
        self._refs = core.names(header)
        self._refmap = {r: i for i, r in enumerate(self._refs)}


class BCFIndex(BaseIndex):
    """CSI index data structure for BCF files"""

    _header = None

    def __init__(self, _core=None, _header=None):
        self._header = _header
        self._load(_core, _header)

    @property
    def header(self):
        """VariantHeader : the header of the file."""
        return self._header

    def fetch(self, bcf, contig, start, stop, reopen):
        """Return an iterator over the records of a region of `bcf`."""
        return BCFIterator(bcf, contig, start, stop, reopen)


class TabixIndex(BaseIndex):
    """Tabix index data structure for VCF files"""

    def __init__(self, _core=None):
        self._load(_core)

    def fetch(self, bcf, contig, start, stop, reopen):
        """Return an iterator over the records of a region of `bcf`."""
        return TabixIterator(bcf, contig, start, stop, reopen)


class BaseIterator(_pysam.VariantIterator):
    """Records of a region, read by a :class:`VariantFile`."""

    def __iter__(self):
        return self

    def _search(self, bcf, contig, start, stop, reopen):
        index = bcf.index
        try:
            rid = index._refmap[contig]
        except KeyError:
            # A query for a non-existent contig yields an empty iterator, does not raise an error
            return
        # The copy is closed when it is forgotten.
        self._bcf = bcf.copy() if reopen else bcf
        first = start if start is not None else 0
        last = stop if stop is not None else MAX_POS
        if not self._query(self._bcf, index._core, rid, first, last):
            raise IOError("unable to fetch {}:{}-{}".format(contig, first + 1, stop))


class BCFIterator(BaseIterator):
    """Records of a region of a BCF file."""

    def __init__(self, bcf, contig=None, start=None, stop=None, reopen=True):
        if bcf is None:
            raise ValueError("bcf must not be None")

        if contig is None:
            raise ValueError("contig must be specified")

        if not isinstance(bcf.index, BCFIndex):
            raise ValueError("bcf index required")

        self._search(bcf, contig, start, stop, reopen)


class TabixIterator(BaseIterator):
    """Records of a region of a compressed VCF file."""

    def __init__(self, bcf, contig=None, start=None, stop=None, reopen=True):
        if bcf is None:
            raise ValueError("bcf must not be None")

        if not isinstance(bcf.index, TabixIndex):
            raise ValueError("tabix index required")

        self._search(bcf, contig, start, stop, reopen)


def _os_error(message, error, filename):
    return OSError(error.errno, "%s: %s" % (message, error.strerror), _display(filename))


def _display(filename):
    return os.fsdecode(filename) if isinstance(filename, bytes) else None


def _local(name):
    return _find(name)[0] if name is not None and name[:5].lower() == "file:" else name


def _load_index(filename, index_filename, is_table):
    """Index of a file. A remote one is read, not copied."""
    name, _, index = os.fsdecode(filename).partition(INDEX_DELIMITER)
    index = os.fsdecode(index_filename) if index_filename is not None else index or None
    try:
        name, index = _local(name), _local(index)
    except OSError:
        return None
    if index is None and is_url(name):
        candidates = [name + ".csi"] + ([name + ".tbi"] if is_table else [])
    elif index is not None and is_url(index):
        candidates = [index]
    else:
        return _pysam.VariantIndex.load(name, index, is_table)
    for candidate in candidates:
        try:
            with open_url(candidate) as stream:
                return _pysam.VariantIndex.read(stream.read(), is_table)
        except OSError:
            pass
    return None


class VariantFile(HTSFile, _pysam.VariantStream):
    """*(filename, mode=None, index_filename=None, header=None, drop_samples=False,
    duplicate_filehandle=True, ignore_truncation=False, threads=1)*

    A :term:`VCF`/:term:`BCF` formatted file. The file is automatically
    opened.

    If an index for a variant file exists (.csi or .tbi), it will be
    opened automatically.  Without an index random access to records
    via :meth:`fetch` is disabled.

    For writing, a :class:`VariantHeader` object must be provided,
    typically obtained from another :term:`VCF` file/:term:`BCF`
    file.

    Parameters
    ----------
    mode : string
        *mode* should be ``r`` for reading or ``w`` for writing. The default is
        text mode (:term:`VCF`).  For binary (:term:`BCF`) I/O you should append
        ``b`` for compressed or ``u`` for uncompressed :term:`BCF` output.

        If ``b`` is present, it must immediately follow ``r`` or ``w``.  Valid
        modes are ``r``, ``w``, ``wh``, ``rb``, ``wb``, ``wbu`` and ``wb0``.
        For instance, to open a :term:`BCF` formatted file for reading, type::

            f = pysam.VariantFile('ex1.bcf','r')

        If mode is not specified, we will try to auto-detect the file type.  All
        of the following should work::

            f1 = pysam.VariantFile('ex1.bcf')
            f2 = pysam.VariantFile('ex1.vcf')
            f3 = pysam.VariantFile('ex1.vcf.gz')

    index_filename : string
        Explicit path to an index file.

    header : VariantHeader
        :class:`VariantHeader` object required for writing.

    drop_samples: bool
        Ignore sample information when reading.

    duplicate_filehandle: bool
        By default, file handles passed either directly or through
        File-like objects will be duplicated before they are used, so that
        the original one stays open. Set to False to turn off duplication.

    ignore_truncation: bool
        Issue a warning, instead of raising an error if the current file
        appears to be truncated due to a missing EOF marker.  Only applies
        to bgzipped formats. (Default=False)

    threads: integer
        Number of threads to use for compressing/decompressing VCF/BCF files.
        Setting threads to > 1 cannot be combined with `ignore_truncation`.
        (Default=1)

    """

    _index = None

    def __init__(self, *args, **kwargs):
        self.start_offset = -1
        self.open(*args, **kwargs)

    @property
    def index(self):
        """BaseIndex : the index of the file, or None."""
        return self._index

    def close(self):
        """closes the :class:`pysam.VariantFile`."""
        if self.htsfile is None:
            return

        try:
            # Write header if no records were written
            if self.htsfile.is_write:
                try:
                    self._write_header()
                except OSError as e:
                    if e.errno != _EPIPE:
                        raise
        finally:
            htsfile, self.htsfile = self.htsfile, None
            self._index = None
            self._attach()
            try:
                htsfile.close()
            except OSError as e:
                if e.errno != _EPIPE:
                    raise _os_error("Closing failed", e, self.filename) from None

    def __iter__(self):
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        if self.htsfile.is_write:
            raise ValueError("cannot iterate over Variantfile opened for writing")

        self._start_reading()
        return self

    def copy(self):
        """Open the same file again. A BCF file stays at its position."""
        if not self.is_open:
            raise ValueError

        vars = VariantFile.__new__(VariantFile)
        for name in (
            "duplicate_filehandle", "filename", "mode", "threads", "index_filename",
            "is_stream", "is_remote", "start_offset", "_index",
        ):  # fmt: skip
            setattr(vars, name, getattr(self, name))

        try:
            vars.htsfile = self._open_htsfile()
        except OSError:
            raise ValueError("Cannot re-open htsfile") from None

        try:
            # minimize overhead by reusing header and index.
            vars._attach(
                vars.htsfile,
                self.header,
                _display(self.filename),
                self.drop_samples,
                self.is_reading,
                self.header_written,
            )

            if self.htsfile.format == "BCF":
                vars.seek(self.tell())
            elif _pysam.read_variant_header(vars.htsfile) is None:
                raise ValueError("Cannot create VariantHeader")
        except BaseException:
            vars._abort_open()
            raise
        return vars

    def open(self, filename, mode="r",
             index_filename=None,
             header=None,
             drop_samples=False,
             duplicate_filehandle=True,
             ignore_truncation=False,
             threads=1):  # fmt: skip
        """open a vcf/bcf file.

        If open is called on an existing VariantFile, the current file will be
        closed and a new file will be opened.
        """
        if not isinstance(header, (VariantHeader, type(None))):
            raise TypeError(
                "Argument 'header' has incorrect type (expected pysam.libcbcf.VariantHeader, got %s)"
                % type(header).__name__
            )

        if threads > 1 and ignore_truncation:
            raise ValueError('Cannot add extra threads when "ignore_truncation" is True')
        self.threads = threads

        # close a previously opened file
        if self.is_open:
            self.close()

        if not mode or mode[0] not in "rwa":
            raise ValueError("mode must begin with r, w or a")

        self.duplicate_filehandle = duplicate_filehandle

        format_modes = [m for m in mode[1:] if m in "bcguz"]
        if len(format_modes) > 1:
            raise ValueError(
                "mode contains conflicting format specifiers: {}".format("".join(format_modes))
            )

        invalid_modes = [m for m in mode[1:] if m not in "bcguz0123456789ex"]
        if invalid_modes:
            raise ValueError("invalid mode options: {}".format("".join(invalid_modes)))

        # Autodetect mode from filename
        if mode == "w" and isinstance(filename, str):
            if filename.endswith(".gz"):
                mode = "wz"
            elif filename.endswith(".bcf"):
                mode = "wb"

        if mode == "wbu":
            mode = "wb0"

        self.mode = mode = force_bytes(mode)
        try:
            filename = encode_filename(filename)
            self.is_remote = is_url(filename)
            self.is_stream = filename == b"-"
        except TypeError:
            self.is_remote = False
            self.is_stream = True

        self.filename = filename

        if index_filename is not None:
            index_filename = encode_filename(index_filename)
        self.index_filename = index_filename

        try:
            self._open_variant(filename, mode, index_filename, header, drop_samples, ignore_truncation)
        except BaseException:
            self._abort_open()
            raise

    def _abort_open(self):
        self._index = None
        self._attach()
        super()._abort_open()

    def _open_variant(self, filename, mode, index_filename, header, drop_samples, ignore_truncation):
        if mode.startswith(b"w"):
            # open file for writing
            if index_filename is not None:
                raise ValueError("Cannot specify an index filename when writing a VCF/BCF file")

            # header structure (used for writing)
            header = header.copy() if header else VariantHeader()

            # Header is not written until the first write or on close
            try:
                self.htsfile = self._open_htsfile()
            except OSError:
                raise ValueError(
                    "could not open file `{}` (mode='{}')".format(filename, mode)
                ) from None
            self._attach(self.htsfile, header, _display(filename), bool(drop_samples))

        elif mode.startswith(b"r"):
            # open file for reading
            try:
                self.htsfile = self._open_htsfile()
            except OSError as e:
                if e.errno is not None:
                    raise _os_error("Could not open variant file", e, filename) from None
                raise ValueError("could not open variant file `{}`".format(filename)) from None

            format = self.htsfile.format
            if format not in ("BCF", "VCF"):
                raise ValueError(
                    "invalid file `{}` (mode=`{}`) - is it VCF/BCF format?".format(filename, mode)
                )

            self.check_truncation(ignore_truncation)

            is_path = isinstance(filename, bytes)
            header = _pysam.read_variant_header(
                self.htsfile,
                None if not is_path or self.is_remote else _local(os.fsdecode(filename)),
            )
            if header is None:
                raise ValueError(
                    "file `{}` does not have valid header (mode=`{}`) - is it VCF/BCF format?".format(
                        filename, mode
                    )
                )
            self._attach(self.htsfile, header, _display(filename), bool(drop_samples))

            # check for index and open if present
            if format == "BCF" and is_path:
                core = _load_index(filename, index_filename, False)
                self._index = None if core is None else BCFIndex(core, header)

            elif self.htsfile.compression == "BGZF" and is_path:
                core = _load_index(filename, index_filename, True)
                self._index = None if core is None else TabixIndex(core)

            if not self.is_stream:
                self.start_offset = self.tell()
        else:
            raise ValueError("unknown mode {}".format(mode))

    def is_valid_tid(self, tid):
        """
        return True if the numerical :term:`tid` is valid; False otherwise.

        returns -1 if reference is not known.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        return 0 <= tid < self.header._contig_count()

    def get_tid(self, reference):
        """
        return the numerical :term:`tid` corresponding to
        :term:`reference`

        returns -1 if reference is not known.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        contig = self.header.contigs.get(force_bytes(reference))
        return -1 if contig is None else contig.id

    def get_reference_name(self, tid):
        """
        return :term:`reference` name corresponding to numerical :term:`tid`
        """
        if not self.is_valid_tid(tid):
            raise ValueError("Invalid tid")
        return self.header._contig_name(tid)

    def fetch(self, contig=None, start=None, stop=None, region=None, reopen=False, end=None, reference=None):
        """fetch records in a :term:`region`, specified either by
        :term:`contig`, *start*, and *end* (which are 0-based, half-open);
        or alternatively by a samtools :term:`region` string (which is
        1-based inclusive).

        Without *contig* or *region* all mapped records will be fetched.  The
        records will be returned ordered by contig, which will not necessarily
        be the order within the file.

        Set *reopen* to true if you will be using multiple iterators on the
        same file at the same time.  The iterator returned will receive its
        own copy of a filehandle to the file effectively re-opening the
        file.  Re-opening a file incurrs some overhead, so use with care.

        If only *contig* is set, all records on *contig* will be fetched.
        If both *region* and *contig* are given, an exception is raised.

        Note that a bgzipped :term:`VCF`.gz file without a tabix/CSI index
        (.tbi/.csi) or a :term:`BCF` file without a CSI index can only be
        read sequentially.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        if self.htsfile.is_write:
            raise ValueError("cannot fetch from Variantfile opened for writing")

        if contig is None and region is None:
            self._start_reading()
            bcf = self.copy() if reopen else self
            bcf.seek(self.start_offset)
            return iter(bcf)

        if self.index is None:
            raise ValueError("fetch requires an index")

        _, tid, start, stop = self.parse_region(
            contig, start, stop, region, None, end=end, reference=reference
        )

        if contig is None:
            contig = self.get_reference_name(tid)

        self._start_reading()
        return self.index.fetch(self, contig, start, stop, reopen)

    def new_record(self, *args, **kwargs):
        """Create a new empty :class:`VariantRecord`.

        See :meth:`VariantHeader.new_record`
        """
        return self.header.new_record(*args, **kwargs)

    def subset_samples(self, include_samples):
        """
        Read only a subset of samples to reduce processing time and memory.
        Must be called prior to retrieving records.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        if self.htsfile.is_write:
            raise ValueError("cannot subset samples from Variantfile opened for writing")

        if self.is_reading:
            raise ValueError("cannot subset samples after fetching records")

        self.header._subset_samples(include_samples)

        # potentially unnecessary optimization that also sets max_unpack
        if not include_samples:
            self._ignore_samples()
