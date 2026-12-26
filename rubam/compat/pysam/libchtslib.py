"""Files: what alignment and variant files have in common."""

import errno
import io
import os
import re
from base64 import b64decode
from urllib.parse import unquote_to_bytes
from warnings import warn

from ..._rubam import _pysam
from ._remote import copy_url, is_url, open_url
from .libcutils import (
    MAX_POS,
    check_coordinates,
    force_bytes,
    force_str,
    outside,
    split_region,
    to_int32,
)

__all__ = ["get_verbosity", "set_verbosity", "set_runtime_libraries", "HFile", "HTSFile"]

FORMAT_CATEGORIES = ("UNKNOWN", "ALIGNMENTS", "VARIANTS", "INDEX", "REGIONS")
FORMATS = (
    "UNKNOWN", "BINARY_FORMAT", "TEXT_FORMAT", "SAM", "BAM", "BAI", "CRAM", "CRAI",
    "VCF", "BCF", "CSI", "GZI", "TBI", "BED",
)  # fmt: skip
COMPRESSION = ("NONE", "GZIP", "BGZF", "CUSTOM")

HTS_IDX_NOCOOR = -2
HTS_IDX_START = -3
HTS_IDX_REST = -4
HTS_IDX_NONE = -5

_runtime_libraries = {}


def set_verbosity(verbosity):
    """Set the level of the messages written to stderr, and return the previous one."""
    return _pysam.set_verbosity(verbosity)


def get_verbosity():
    """Return the level of the messages written to stderr."""
    return _pysam.get_verbosity()


def set_runtime_libraries(**kwargs):
    """Accepted for compatibility: no library is loaded at run time."""
    for lib, soname in kwargs.items():
        _runtime_libraries[lib] = force_bytes(soname)


def _find(name):
    """Path of a file, or its name and a stream if it is not a local one."""
    kind = name[:5].lower()
    if kind == "data:":
        about, comma, data = name[5:].partition(",")
        if not comma:
            raise OSError(errno.EINVAL, os.strerror(errno.EINVAL), name)
        data = unquote_to_bytes(data)
        return name, io.BytesIO(b64decode(data) if about.endswith(";base64") else data)
    if kind == "file:":
        path = re.fullmatch(r"//(?:localhost)?(/.*)", name[5:], re.S)
        if path is None:
            number = errno.EPROTONOSUPPORT
            raise OSError(number, os.strerror(number), name)
        path = path.group(1)
        return path[1:] if re.match(r"/[A-Za-z]:", path) else path, None
    return name, open_url(name) if is_url(name) else None


class HFile(object):
    """A binary file, with the interface of Python's own files."""

    def __init__(self, name, mode="r", closefd=True):
        self._name, self._mode = name, mode
        flags = mode.replace("b", "") + "b"
        try:
            if isinstance(name, int):
                self._fp = os.fdopen(name, flags)
            else:
                path, stream = _find(os.fsdecode(name))
                self._fp = io.BufferedReader(stream) if stream else open(path, flags)
        except (OSError, ValueError) as e:
            raise OSError(getattr(e, "errno", None), "failed to open HFile", self.name) from None

    def __del__(self):
        if getattr(self, "_fp", None) is not None:
            self.close()

    @property
    def name(self):
        return self._name

    @property
    def mode(self):
        return self._mode

    @property
    def closed(self):
        return self._fp is None

    def _file(self):
        if self._fp is None:
            raise IOError("operation on closed HFile")
        return self._fp

    def close(self):
        fp, self._fp = self._fp, None
        if fp is not None:
            try:
                fp.close()
            except OSError as e:
                raise IOError(e.errno, "failed to close HFile", self.name) from None

    def fileno(self):
        self._file()
        if isinstance(self.name, int):
            return self.name
        raise AttributeError("fileno not available")

    def __enter__(self):
        return self

    def __exit__(self, type, value, tb):
        _close(self, type)

    def __iter__(self):
        return self

    def __next__(self):
        line = self.readline()
        if not line:
            raise StopIteration()
        return line

    def flush(self):
        try:
            self._file().flush()
        except OSError as e:
            if self._fp is None:
                raise
            raise IOError(e.errno, "failed to flush HFile", self.name) from None

    def isatty(self):
        self._file()
        return False

    def readable(self):
        return self._fp is not None and "r" in self.mode

    def read(self, size=-1):
        return self._file().read(size)

    def readall(self):
        return self.read()

    def readinto(self, buf):
        return self._file().readinto(buf)

    def readline(self, size=-1):
        return self._file().readline(size)

    def readlines(self):
        return list(self)

    def seek(self, offset, whence=io.SEEK_SET):
        fp = self._file()
        try:
            return fp.seek(offset, whence)
        except (OSError, ValueError) as e:
            raise IOError(getattr(e, "errno", None), "seek failed on HFile", self.name) from None

    def tell(self):
        return self._file().tell()

    def seekable(self):
        return self._fp is not None

    def truncate(self, size=None):
        raise NotImplementedError()

    def writable(self):
        return self._fp is not None and "w" in self.mode

    def write(self, b):
        fp = self._file()
        if not isinstance(b, bytes):
            raise TypeError(
                "Argument 'b' has incorrect type (expected bytes, got %s)" % type(b).__name__
            )
        try:
            return fp.write(b)
        except (OSError, ValueError) as e:
            raise IOError(getattr(e, "errno", None), "write failed on HFile", self.name) from None

    def writelines(self, lines):
        for line in lines:
            self.write(line)


class CallableValue(object):
    """A boolean property that can still be called, as in old releases."""

    def __init__(self, value):
        self.value = value

    def __call__(self):
        return self.value

    def __bool__(self):
        return self.value

    def __eq__(self, other):
        return self.value == other

    def __ne__(self, other):
        return self.value != other

    __hash__ = None


CTrue = CallableValue(True)
CFalse = CallableValue(False)


def _close(file, stopped):
    """Close a file at the end of a ``with`` that raised *stopped*, if anything."""
    try:
        file.close()
    except OSError:
        # Ctrl-C goes on: that what it interrupted is not complete is no news.
        if stopped is None or issubclass(stopped, Exception):
            raise


def _raw_stream(obj, mode, duplicate):
    """Unbuffered binary stream over a descriptor or a file object."""
    if not isinstance(obj, int):
        is_stream = hasattr(obj, "read" if mode == "r" else "write")
        if is_stream and not hasattr(obj, "fileno"):
            return obj
        try:
            obj = obj.fileno()
        except io.UnsupportedOperation:
            return obj
    return os.fdopen(os.dup(obj) if duplicate else obj, mode + "b", buffering=0)


# Between the name of a file and the name of its index.
INDEX_DELIMITER = "##idx##"


def open_handle(filename, mode, threads=1):
    """Open a file by its name. Raises OSError on failure."""
    name = os.fsdecode(filename).partition(INDEX_DELIMITER)[0]
    name, stream = _find(name)
    return _pysam.HtsHandle(name, mode, threads, stream)


def find_index(filename, extensions):
    """Path of the index of a file, or of an index if there is no extension.

    As htslib does, a remote index is copied to the working folder, unless a
    file with its name is already there.
    """
    name = os.fsdecode(filename)
    index = name.partition(INDEX_DELIMITER)[2]
    if index:
        name, extensions = index, ()
    if name[:5].lower() == "file:":
        name = _find(name)[0]

    def candidates(name):
        stem, dot, _ = name.rpartition(".")
        for extension in extensions or ("",):
            yield name + extension
            if extension and dot and stem:
                yield stem + extension

    if not is_url(name):
        for path in candidates(name):
            if os.path.exists(path):
                return path
        raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), name)

    url, _, query = name.partition("?")
    for path in candidates(url.rpartition("/")[2]):
        if os.path.exists(path):
            return path
    failure = None
    for path in candidates(url):
        local = path.rpartition("/")[2]
        if os.name == "nt" and re.search(r"[\\:]", local):
            raise OSError(errno.EINVAL, "this index would leave the working folder", path)
        try:
            copy_url(path + ("?" + query if query else ""), local)
            return local
        except OSError as e:
            failure = e
    raise failure


class HTSFile(object):
    """
    Base class for HTS file types
    """

    htsfile = None
    threads = 1
    duplicate_filehandle = True
    filename = None
    mode = None
    index_filename = None
    is_stream = False
    is_remote = False
    start_offset = 0

    def close(self):
        htsfile, self.htsfile = self.htsfile, None
        if htsfile is not None:
            htsfile.close()

    def _abort_open(self):
        # A saved traceback can keep self alive. Release the handle now, without
        # running subclass finalizers such as writing a pending VCF header.
        try:
            HTSFile.close(self)
        except OSError:
            pass

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass

    def flush(self):
        """Flush any buffered data to the underlying output stream."""
        if self.htsfile is not None:
            try:
                self.htsfile.flush()
            except OSError as e:
                raise OSError(
                    e.errno, f"Flushing {type(self).__name__} failed", force_str(self.filename)
                ) from None

    def check_truncation(self, ignore_truncation=False):
        """Check if file is truncated."""
        if self.htsfile is None or self.htsfile.is_write or self.htsfile.compression != "BGZF":
            return
        try:
            marked = self.htsfile.has_end_marker()
        except OSError as e:
            raise IOError(e.errno, "error checking for EOF marker") from None
        if marked is False:
            msg = "no BGZF EOF marker; file may be truncated"
            if ignore_truncation:
                warn(msg, stacklevel=outside())
            else:
                raise IOError(msg)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        _close(self, exc_type)
        return False

    def _open_file(self):
        if self.htsfile is None:
            raise ValueError("metadata not available on closed file")
        return self.htsfile

    @property
    def category(self):
        """General file format category.  One of UNKNOWN, ALIGNMENTS,
        VARIANTS, INDEX, REGIONS"""
        return self._open_file().category

    @property
    def format(self):
        """File format.

        One of UNKNOWN, BINARY_FORMAT, TEXT_FORMAT, SAM, BAM,
        BAI, CRAM, CRAI, VCF, BCF, CSI, GZI, TBI, BED.
        """
        return self._open_file().format

    @property
    def version(self):
        """Tuple of file format version numbers (major, minor)"""
        return self._open_file().version

    @property
    def compression(self):
        """File compression.

        One of NONE, GZIP, BGZF, CUSTOM."""
        return self._open_file().compression

    @property
    def description(self):
        """Vaguely human readable description of the file format"""
        return self._open_file().description

    @property
    def is_open(self):
        """return True if HTSFile is open and in a valid state."""
        return CTrue if self.htsfile is not None else CFalse

    @property
    def is_closed(self):
        """return True if HTSFile is closed."""
        return self.htsfile is None

    @property
    def closed(self):
        """return True if HTSFile is closed."""
        return self.htsfile is None

    @property
    def is_write(self):
        """return True if HTSFile is open for writing"""
        return self.htsfile is not None and self.htsfile.is_write

    @property
    def is_read(self):
        """return True if HTSFile is open for reading"""
        return self.htsfile is not None and not self.htsfile.is_write

    @property
    def is_sam(self):
        """return True if HTSFile is reading or writing a SAM alignment file"""
        return self.htsfile is not None and self.htsfile.format == "SAM"

    @property
    def is_bam(self):
        """return True if HTSFile is reading or writing a BAM alignment file"""
        return self.htsfile is not None and self.htsfile.format == "BAM"

    @property
    def is_cram(self):
        """return True if HTSFile is reading or writing a BAM alignment file"""
        return self.htsfile is not None and self.htsfile.format == "CRAM"

    @property
    def is_vcf(self):
        """return True if HTSFile is reading or writing a VCF variant file"""
        return self.htsfile is not None and self.htsfile.format == "VCF"

    @property
    def is_bcf(self):
        """return True if HTSFile is reading or writing a BCF variant file"""
        return self.htsfile is not None and self.htsfile.format == "BCF"

    def reset(self):
        """reset file position to beginning of file just after the header.

        Returns
        -------

        The file position after moving the file pointer. : pointer

        """
        return self.seek(self.start_offset)

    def seek(self, offset, whence=io.SEEK_SET):
        """move file pointer to position *offset*, see :meth:`pysam.HTSFile.tell`."""
        if not self.is_open:
            raise ValueError("I/O operation on closed file")
        if self.is_stream:
            raise IOError("seek not available in streams")
        compression = self.htsfile.compression
        if compression not in ("BGZF", "NONE"):
            raise NotImplementedError(
                "seek not implemented in files compressed by method %d"
                % COMPRESSION.index(compression)
            )
        try:
            self.htsfile.seek(int(offset), int(whence))
        except OSError:
            return -1
        return 0

    def tell(self):
        """return current file position, see :meth:`pysam.HTSFile.seek`."""
        if not self.is_open:
            raise ValueError("I/O operation on closed file")
        if self.is_stream:
            raise IOError("tell not available in streams")
        compression = self.htsfile.compression
        if compression not in ("BGZF", "NONE") and self.htsfile.format != "CRAM":
            raise NotImplementedError(
                "seek not implemented in files compressed by method %d"
                % COMPRESSION.index(compression)
            )
        return self.htsfile.tell()

    def _open_htsfile(self):
        """Open ``self.filename`` with ``self.mode``. Raises OSError on failure."""
        mode = force_str(self.mode)
        if not isinstance(self.filename, bytes):
            name = getattr(self.filename, "name", self.filename)
            name = f"<fd:{name}>" if isinstance(name, int) else str(name)
            stream = _raw_stream(self.filename, mode[0], self.duplicate_filehandle)
            try:
                return _pysam.HtsHandle(name, mode, self.threads, stream)
            except BaseException:
                if self.duplicate_filehandle and stream is not self.filename:
                    try:
                        stream.close()
                    except OSError:
                        pass
                raise
        return open_handle(self.filename, mode, self.threads)

    def add_hts_options(self, format_options):
        """Given a list of ``key=value`` format option strings (as accepted
        by `samtools's global fmt-options`_), add them to an open htsFile.
        """
        options = [force_str(option) for option in format_options]
        refused = self._open_file()._set_options(options)
        if refused is not None:
            raise ValueError(f"Invalid format option: {format_options[refused]!r}")

    def parse_region(self, contig=None, start=None, stop=None,
                     region=None, tid=None,
                     reference=None, end=None):
        """parse alternative ways to specify a genomic region. A region can
        either be specified by :term:`contig`, `start` and
        `stop`. `start` and `stop` denote 0-based, half-open
        intervals. :term:`reference` and `end` are also accepted for
        backward compatibility as synonyms for :term:`contig` and
        `stop`, respectively.

        Alternatively, a samtools :term:`region` string can be
        supplied.

        If any of the coordinates are missing they will be replaced by
        the minimum (`start`) or maximum (`stop`) coordinate.

        Note that region strings are 1-based inclusive, while `start`
        and `stop` denote an interval in 0-based, half-open
        coordinates (like BED files and Python slices).

        If `contig` or `region` or are ``*``, unmapped reads at the end
        of a BAM file will be returned. Setting either to ``.`` will
        iterate from the beginning of the file.

        Returns
        -------

        tuple :
            a tuple of `flag`, :term:`tid`, `start` and
            `stop`. The flag indicates whether no coordinates were
            supplied and the genomic region is the complete genomic space.

        Raises
        ------

        ValueError
           for invalid or out of bounds regions.

        """
        if reference is not None:
            if contig is not None:
                raise ValueError("contig and reference should not both be specified")
            contig = reference

        if end is not None:
            if stop is not None:
                raise ValueError("stop and end should not both be specified")
            stop = end

        if contig is None and tid is None and region is None:
            return 0, 0, 0, MAX_POS

        rstart = 0 if start is None else to_int32(start, "start")
        rstop = MAX_POS if stop is None else to_int32(stop, "stop")

        if region:
            region = force_str(region)
            # Names such as HLA-A*01:01 are looked for before their coordinates.
            if ":" in region and tid is None and self.get_tid(region) >= 0:
                contig = region
            else:
                contig, rstart, rstop = split_region(region, rstart, rstop)

        if tid is not None:
            tid = to_int32(tid, "tid")
            if not self.is_valid_tid(tid):
                raise IndexError("invalid tid")
            rtid = tid
        elif contig == "*":
            rtid = HTS_IDX_NOCOOR
        elif contig == ".":
            rtid = HTS_IDX_START
        else:
            rtid = self.get_tid(contig)
            if rtid < 0:
                raise ValueError("invalid contig `%s`" % contig)

        check_coordinates(rstart, rstop)
        return 1, rtid, rstart, rstop

    def is_valid_tid(self, tid):
        """
        return True if the numerical :term:`tid` is valid; False otherwise.

        returns -1 if contig is not known.
        """
        raise NotImplementedError()

    def is_valid_reference_name(self, contig):
        """
        return True if the contig name :term:`contig` is valid; False otherwise.
        """
        return self.get_tid(contig) != -1

    def get_tid(self, contig):
        """
        return the numerical :term:`tid` corresponding to
        :term:`contig`

        returns -1 if contig is not known.
        """
        raise NotImplementedError()

    def get_reference_name(self, tid):
        """
        return :term:`contig` name corresponding to numerical :term:`tid`
        """
        raise NotImplementedError()
