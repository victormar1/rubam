"""Alignment files."""

import array
import collections
import os
from collections.abc import Mapping
from io import StringIO

from ..._rubam import _pysam
from ._header import (  # noqa: F401
    KNOWN_HEADER_FIELDS,
    VALID_HEADER_ORDER,
    VALID_HEADER_TYPES,
    VALID_HEADERS,
    build_header_line,
)
from .libchtslib import HTSFile, find_index, open_handle
from .libcutils import encode_filename, force_bytes, force_str, outside, to_int32
from ._remote import is_url

__all__ = ["AlignmentFile", "AlignmentHeader", "IteratorRow", "IteratorColumn", "IndexedReads"]

IndexStats = collections.namedtuple("IndexStats", ("contig", "mapped", "unmapped", "total"))

BAM_FPAIRED = 1
BAM_FMUNMAP = 8
BAM_FREAD1 = 64
BAM_FREAD2 = 128
# BAM_FUNMAP, BAM_FSECONDARY, BAM_FQCFAIL and BAM_FDUP
SKIPPED_BY_ALL = 0x704

AlignedSegment = _pysam.AlignedSegment
AlignmentHeader = _pysam.AlignmentHeader
IteratorRow = _pysam.IteratorRow
IteratorRowRegion = _pysam.IteratorRowRegion
IteratorRowHead = _pysam.IteratorRowHead
IteratorRowAll = _pysam.IteratorRowAll
IteratorRowAllRefs = _pysam.IteratorRowAllRefs
IteratorRowSelection = _pysam.IteratorRowSelection
IteratorColumn = _pysam.IteratorColumn
IteratorColumnRegion = _pysam.IteratorColumnRegion
IteratorColumnAllRefs = _pysam.IteratorColumnAllRefs
IteratorColumnAll = _pysam.IteratorColumnAll


def _os_error(error, message, filename):
    """The error pysam makes from errno."""
    number = error.errno
    reason = error.strerror if number is None else os.strerror(number)
    if filename is not None:
        filename = os.fsdecode(filename)
    return OSError(number, f"{message}: {reason or error}", filename)


def read_failure_reason(code):
    """What a code of `sam_read1` means."""
    return "truncated file" if code == -2 else "error %s while reading file" % code


def _keeps(read_callback):
    """The flags a named filter of pysam rejects, or None for a function."""
    if isinstance(read_callback, str):
        return {"all": SKIPPED_BY_ALL, "nofilter": 0}.get(read_callback)
    return None


class AlignmentFile(_pysam.AlignmentCore, HTSFile):
    """AlignmentFile(filepath_or_object, mode=None, template=None,
    reference_names=None, reference_lengths=None, text=None, header=None,
    add_sq_text=True, add_sam_header=True, check_header=True, check_sq=True,
    reference_filename=None, filename=None, index_filename=None,
    filepath_index=None, require_index=False, duplicate_filehandle=True,
    ignore_truncation=False, format_options=None, threads=1)

    A :term:`SAM`/:term:`BAM`/:term:`CRAM` formatted file.

    If `filepath_or_object` is a string, the file is automatically
    opened. If `filepath_or_object` is a python File object, the
    already opened file will be used.

    If the file is opened for reading and an index exists (if file is BAM, a
    .bai file or if CRAM a .crai file), it will be opened automatically.
    `index_filename` may be specified explicitly. If the index is not named
    in the standard manner, not located in the same directory as the
    BAM/CRAM file, or is remote.  Without an index, random access via
    :meth:`~pysam.AlignmentFile.fetch` and :meth:`~pysam.AlignmentFile.pileup`
    is disabled.

    For writing, the header of a :term:`SAM` file/:term:`BAM` file can
    be constituted from several sources (see also the samtools format
    specification):

        1. If `template` is given, the header is copied from another
           `AlignmentFile` (`template` must be a
           :class:`~pysam.AlignmentFile`).

        2. If `header` is given, the header is built from a
           multi-level dictionary.

        3. If `text` is given, new header text is copied from raw
           text.

        4. The names (`reference_names`) and lengths
           (`reference_lengths`) are supplied directly as lists.

    When reading or writing a CRAM file, the filename of a FASTA-formatted
    reference can be specified with `reference_filename`.

    By default, if a file is opened in mode 'r', it is checked
    for a valid header (`check_header` = True) and a definition of
    chromosome names (`check_sq` = True).

    Parameters
    ----------
    mode : string
        `mode` should be ``r`` for reading or ``w`` for writing. The
        default is text mode (:term:`SAM`). For binary (:term:`BAM`)
        I/O you should append ``b`` for compressed or ``u`` for
        uncompressed :term:`BAM` output.  Use ``h`` to output header
        information in text (:term:`TAM`) mode. Use ``c`` for
        :term:`CRAM` formatted files.

        If ``b`` is present, it must immediately follow ``r`` or
        ``w``.  Valid modes are ``r``, ``w``, ``wh``, ``rb``, ``wb``,
        ``wbu``, ``wb0``, ``rc`` and ``wc``. For instance, to open a
        :term:`BAM` formatted file for reading, type::

           f = pysam.AlignmentFile('ex1.bam','rb')

        If mode is not specified, the method will try to auto-detect
        in the order 'rb', 'r', thus both the following should work::

            f1 = pysam.AlignmentFile('ex1.bam')
            f2 = pysam.AlignmentFile('ex1.sam')

    template : AlignmentFile
        when writing, copy header from file `template`.

    header :  dict or AlignmentHeader
        when writing, build header from a multi-level dictionary. The
        first level are the four types ('HD', 'SQ', ...). The second
        level are a list of lines, with each line being a list of
        tag-value pairs. The header is constructed first from all the
        defined fields, followed by user tags in alphabetical
        order. Alternatively, an :class:`~pysam.AlignmentHeader`
        object can be passed directly.

    text : string
        when writing, use the string provided as the header

    reference_names : list
        see reference_lengths

    reference_lengths : list
        when writing or opening a SAM file without header build header
        from list of chromosome names and lengths.  By default, 'SQ'
        and 'LN' tags will be added to the header text. This option
        can be changed by unsetting the flag `add_sq_text`.

    add_sq_text : bool
        do not add 'SQ' and 'LN' tags to header. This option permits
        construction :term:`SAM` formatted files without a header.

    add_sam_header : bool
        when outputting SAM the default is to output a header. This is
        equivalent to opening the file in 'wh' mode. If this option is
        set to False, no header will be output. To read such a file,
        set `check_header=False`.

    check_header : bool
        obsolete: when reading a SAM file, check if header is present
        (default=True)

    check_sq : bool
        when reading, check if SQ entries are present in header
        (default=True)

    reference_filename : string
        Path to a FASTA-formatted reference file. Valid only for CRAM files.
        When reading a CRAM file, this overrides both ``$REF_PATH`` and the URL
        specified in the header (``UR`` tag), which are normally used to find
        the reference.

    index_filename : string
        Explicit path to the index file.  Only needed if the index is not
        named in the standard manner, not located in the same directory as
        the BAM/CRAM file, or is remote.  An IOError is raised if the index
        cannot be found or is invalid.

    filepath_index : string
        Alias for `index_filename`.

    require_index : bool
        When reading, require that an index file is present and is valid or
        raise an IOError.  (default=False)

    filename : string
        Alternative to filepath_or_object. Filename of the file
        to be opened.

    duplicate_filehandle: bool
        By default, file handles passed either directly or through
        File-like objects will be duplicated before passing them to
        htslib. The duplication prevents issues where the same stream
        will be closed by htslib and through destruction of the
        high-level python object. Set to False to turn off
        duplication.

    ignore_truncation: bool
        Issue a warning, instead of raising an error if the current file
        appears to be truncated due to a missing EOF marker.  Only applies
        to bgzipped formats. (Default=False)

    format_options: list
        A list of ``key=value`` strings, as accepted by `samtools's global
        fmt-options`_.

    threads: integer
        Number of threads to use for compressing/decompressing BAM/CRAM files.
        Setting threads to > 1 cannot be combined with `ignore_truncation`.
        (Default=1)
    """

    reference_filename = None
    _ignore_truncation = False

    def __new__(cls, *args, **kwargs):
        self = super().__new__(cls)
        if "filename" in kwargs:
            args = [kwargs.pop("filename")]
        try:
            self._open(*args, **kwargs)
        except BaseException:
            self._abort_open()
            raise
        return self

    def check_index(self):
        """return True if index is present.

        Raises
        ------

        AttributeError
            if htsfile is :term:`SAM` formatted and thus has no index.

        ValueError
            if htsfile is closed or index could not be opened.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")
        if not self.is_bam and not self.is_cram:
            raise AttributeError("AlignmentFile.mapped only available in bam files")
        if not self.has_index():
            raise ValueError("mapping information not recorded in index or index not available")
        return True

    def _open(self, filepath_or_object, mode=None, template=None,
              reference_names=None, reference_lengths=None, reference_filename=None,
              text=None, header=None, port=None, add_sq_text=True, add_sam_header=True,
              check_header=True, check_sq=True, index_filename=None, filepath_index=None,
              require_index=False, referencenames=None, referencelengths=None,
              duplicate_filehandle=True, ignore_truncation=False, format_options=None,
              threads=1):
        """open a sam, bam or cram formatted file.

        If _open is called on an existing file, the current file
        will be closed and a new file will be opened.
        """
        if threads > 1 and ignore_truncation:
            raise ValueError('Cannot add extra threads when "ignore_truncation" is True')
        if template is not None and not isinstance(template, AlignmentFile):
            raise TypeError(
                "Argument 'template' has incorrect type (expected "
                f"pysam.libcalignmentfile.AlignmentFile, got {type(template).__name__})"
            )
        self.threads = max(1, to_int32(threads, "threads"))
        self._ignore_truncation = ignore_truncation

        # for backwards compatibility:
        if referencenames is not None:
            reference_names = referencenames
        if referencelengths is not None:
            reference_lengths = referencelengths

        # close a previously opened file
        if self.is_open:
            self.close()

        # autodetection for read
        if mode is None:
            mode = "r"

        if add_sam_header and mode == "w":
            mode = "wh"

        assert mode in ("r", "w", "rb", "wb", "wh", "wbu", "rU", "wb0", "rc", "wc"), (
            "invalid file opening mode `%s`" % mode
        )

        self.duplicate_filehandle = duplicate_filehandle

        if isinstance(filepath_or_object, StringIO):
            raise NotImplementedError("access from StringIO objects not supported")
        # reading from a file descriptor
        elif isinstance(filepath_or_object, int):
            self.filename = filepath_or_object
            filename = None
            self.is_remote = False
            self.is_stream = True
        # reading from a File object or other object with fileno
        elif hasattr(filepath_or_object, "fileno"):
            if getattr(filepath_or_object, "closed", False):
                raise ValueError("I/O operation on closed file")
            self.filename = filepath_or_object
            try:
                filename = encode_filename(str(filepath_or_object.name))
            except AttributeError:
                filename = None
            self.is_remote = False
            self.is_stream = True
        # what remains is a filename
        else:
            self.filename = filename = encode_filename(filepath_or_object)
            self.is_remote = is_url(filename)
            self.is_stream = filename == b"-"

        # for htslib, wbu seems to not work
        if mode == "wbu":
            mode = "wb0"

        self.mode = force_bytes(mode)
        self.reference_filename = encode_filename(reference_filename)
        self.start_offset = 0
        self.index_filename = None

        if mode[0] == "w":
            header = self._make_header(
                template, header, text, reference_names, reference_lengths, add_sq_text
            )
            self._open_file_or_fail(filename)
            self._set_header(header)
            if format_options:
                self.add_hts_options(format_options)
            if "c" in mode and self.reference_filename:
                self._set_reference(self.reference_filename)
            try:
                self._write_header(mode != "w")
            except OSError as e:
                raise _os_error(e, "Could not write headers", filename) from e
        else:
            self._open_file_or_fail(filename)
            if self.htsfile.category != "ALIGNMENTS":
                raise ValueError("file does not contain alignment data")
            if format_options:
                self.add_hts_options(format_options)
            self.check_truncation(ignore_truncation)
            if self.is_cram and self.reference_filename:
                self._set_reference(self.reference_filename)
            self._start_reading(mode, reference_names, reference_lengths, add_sq_text, text)

            if check_sq and self.header.nreferences == 0:
                raise ValueError(
                    ("file has no sequences defined (mode='%s') - "
                     "is it SAM/BAM format? Consider opening with "
                     "check_sq=False") % mode)

            if self.is_bam or self.is_cram:
                self.index_filename = index_filename or filepath_index
                self._open_index(filename, require_index)
                # save start of data section
                if not self.is_stream:
                    self.start_offset = self.tell()

    @staticmethod
    def _make_header(template, header, text, reference_names, reference_lengths, add_sq_text):
        if not (template or header or text or (reference_names and reference_lengths)):
            raise ValueError(
                "either supply options `template`, `header`, `text` or  both `reference_names` "
                "and `reference_lengths` for writing")
        if template:
            if template.header is None:
                raise ValueError("header not available in closed files")
            return template.header.copy()
        if isinstance(header, AlignmentHeader):
            return header.copy()
        if isinstance(header, Mapping):
            return AlignmentHeader.from_dict(header)
        if reference_names and reference_lengths:
            return AlignmentHeader.from_references(
                reference_names, reference_lengths, add_sq_text=add_sq_text, text=text)
        if text:
            return AlignmentHeader.from_text(text)
        raise ValueError("not enough information to construct header. Please provide template, "
                         "header, text or reference_names/reference_lengths")

    def _open_file_or_fail(self, filename):
        try:
            self.htsfile = self._open_htsfile()
        except OSError as e:
            raise _os_error(e, "Could not open alignment file", filename) from None

    def _label(self):
        name = self.filename
        return os.fsdecode(name) if isinstance(name, bytes) else name

    def _start_reading(self, mode, reference_names, reference_lengths, add_sq_text, text):
        if self.is_bam or self.is_cram:
            message = (
                "file does not have a valid header (mode='%s') - is it BAM/CRAM format?" % mode)
        elif reference_names and reference_lengths:
            self._skip_header(AlignmentHeader.from_references(
                reference_names=reference_names,
                reference_lengths=reference_lengths,
                add_sq_text=add_sq_text,
                text=text))
            return
        else:
            message = (
                "SAM? file does not have a valid header (mode='%s'), "
                "please provide reference_names and reference_lengths")
        try:
            self._read_header()
        except OSError as e:
            if self.is_cram:
                message = "could not open alignment file `%s`" % self._label()
            raise ValueError(message) from e

    def _open_index(self, filename, required):
        explicit = self.index_filename
        if explicit:
            path = encode_filename(explicit)
        elif filename:
            path = filename
        elif required:
            raise IOError("unable to open index file")
        else:
            return
        try:
            extensions = (".crai",) if self.is_cram else (".csi", ".bai")
            self._load_index(find_index(path, () if explicit else extensions))
        except OSError as e:
            if explicit or required:
                raise _os_error(e, "Could not open index file", explicit) from None

    def _reopen(self):
        """The same file with a position of its own."""
        if not isinstance(self.filename, bytes):
            raise TypeError("expected bytes, %s found" % type(self.filename).__name__)
        htsfile = open_handle(self.filename, "r")
        self.htsfile._again(htsfile, self.start_offset)
        return htsfile

    def _set_reference(self, filename):
        try:
            self.htsfile._set_options(["reference=" + os.fsdecode(filename)])
        except ValueError:
            # As in htslib, the header may still tell where the references are.
            pass

    def fetch(self, contig=None, start=None, stop=None, region=None, tid=None,
              until_eof=False, multiple_iterators=False, reference=None, end=None):
        """fetch reads aligned in a :term:`region`.

        See :meth:`~pysam.HTSFile.parse_region` for more information
        on how genomic regions can be specified. :term:`reference` and
        `end` are also accepted for backward compatibility as synonyms
        for :term:`contig` and `stop`, respectively.

        Without a `contig` or `region` all mapped reads in the file
        will be fetched. The reads will be returned ordered by reference
        sequence, which will not necessarily be the order within the
        file. This mode of iteration still requires an index. If there is
        no index, use `until_eof=True`.

        If only `contig` is set, all reads aligned to `contig`
        will be fetched.

        A :term:`SAM` file does not allow random access. If `region`
        or `contig` are given, an exception is raised.

        Parameters
        ----------

        until_eof : bool

           If `until_eof` is True, all reads from the current file
           position will be returned in order as they are within the
           file. Using this option will also fetch unmapped reads.

        multiple_iterators : bool

           If `multiple_iterators` is True, multiple
           iterators on the same file can be used at the same time. The
           iterator returned will receive its own copy of a filehandle to
           the file effectively re-opening the file. Re-opening a file
           creates some overhead, so beware.

        Returns
        -------

                An iterator over a collection of reads. : IteratorRow

        Raises
        ------

        ValueError
            if the genomic coordinates are out of range or invalid or the
            file does not permit random access to genomic coordinates.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        has_coord, rtid, rstart, rstop = self.parse_region(
            contig, start, stop, region, tid, end=end, reference=reference)

        # Turn of re-opening if htsfile is a stream
        if self.is_stream:
            multiple_iterators = False

        if self.is_bam or self.is_cram:
            if not until_eof and not self.is_remote:
                if not self.has_index():
                    raise ValueError("fetch called on bamfile without index")

            if has_coord:
                return IteratorRowRegion(
                    self, rtid, rstart, rstop, multiple_iterators=multiple_iterators)
            if until_eof:
                return IteratorRowAll(self, multiple_iterators=multiple_iterators)
            return IteratorRowAllRefs(self, multiple_iterators=multiple_iterators)

        if has_coord:
            raise ValueError("fetching by region is not available for SAM files")
        if multiple_iterators:
            raise ValueError("multiple iterators not implemented for SAM files")
        return IteratorRowAll(self, multiple_iterators=multiple_iterators)

    def head(self, n, multiple_iterators=True):
        """return an iterator over the first n alignments.

        This iterator is is useful for inspecting the bam-file.

        Parameters
        ----------

        multiple_iterators : bool

            is set to True by default in order to
            avoid changing the current file position.

        Returns
        -------

                an iterator over a collection of reads : IteratorRowHead
        """
        return IteratorRowHead(self, n, multiple_iterators=multiple_iterators)

    def mate(self, read):
        """return the mate of :class:`pysam.AlignedSegment` `read`.

        .. note::

            Calling this method will change the file position.
            This might interfere with any iterators that have
            not re-opened the file.

        .. note::

           This method is too slow for high-throughput processing.
           If a read needs to be processed with its mate, work
           from a read name sorted file or, better, cache reads.

        Returns
        -------

        the mate : AlignedSegment

        Raises
        ------

        ValueError
            if the read is unpaired or the mate is unmapped
        """
        if not isinstance(read, AlignedSegment):
            raise TypeError(
                "Argument 'read' has incorrect type (expected "
                f"pysam.libcalignedsegment.AlignedSegment, got {type(read).__name__})"
            )
        flag = read.flag
        if not flag & BAM_FPAIRED:
            raise ValueError("read %s: is unpaired" % read.query_name)
        if flag & BAM_FMUNMAP:
            raise ValueError("mate %s: is unmapped" % read.query_name)

        # xor flags to get the other mate
        both = BAM_FREAD1 | BAM_FREAD2
        flag = (flag ^ both) & both

        # Make sure to use a separate file to jump around
        # to mate as otherwise the original file position
        # will be lost
        position = read.next_reference_start
        for mate in self.fetch(position, position + 1, tid=read.next_reference_id,
                               multiple_iterators=True):
            if mate.flag & flag and mate.query_name == read.query_name:
                return mate
        raise ValueError("mate not found")

    def pileup(self, contig=None, start=None, stop=None, region=None,
               reference=None, end=None, **kwargs):
        """perform a :term:`pileup` within a :term:`region`. The region is
        specified by :term:`contig`, `start` and `stop` (using
        0-based indexing).  :term:`reference` and `end` are also accepted for
        backward compatibility as synonyms for :term:`contig` and `stop`,
        respectively.  Alternatively, a samtools 'region' string
        can be supplied.

        Without 'contig' or 'region' all reads will be used for the
        pileup. The reads will be returned ordered by
        :term:`contig` sequence, which will not necessarily be the
        order within the file.

        Note that :term:`SAM` formatted files do not allow random
        access.  In these files, if a 'region' or 'contig' are
        given an exception is raised.

        .. note::

            'all' reads which overlap the region are returned. The
            first base returned will be the first base of the first
            read 'not' necessarily the first base of the region used
            in the query.

        Parameters
        ----------

        truncate : bool

           By default, the samtools pileup engine outputs all reads
           overlapping a region. If truncate is True and a region is
           given, only columns in the exact region specified are
           returned.

        max_depth : int
           Maximum read depth permitted. The default limit is '8000'.

        stepper : string
           The stepper controls how the iterator advances.
           Possible options for the stepper are

           ``all``
              skip reads in which any of the following flags are set:
              BAM_FUNMAP, BAM_FSECONDARY, BAM_FQCFAIL, BAM_FDUP

           ``nofilter``
              uses every single read turning off any filtering.

           ``samtools``
              same filter and read processing as in samtools
              pileup. For full compatibility, this requires a
              'fastafile' to be given. The following options all pertain
              to filtering of the ``samtools`` stepper.

        fastafile : :class:`~pysam.FastaFile` object.

           This is required for some of the steppers.

        ignore_overlaps: bool

           If set to True, detect if read pairs overlap and only take
           the higher quality base. This is the default.

        flag_filter : int

           ignore reads where any of the bits in the flag are set. The default is
           BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP.

        flag_require : int

           only use reads where certain flags are set. The default is 0.

        ignore_orphans: bool

            ignore orphans (paired reads that are not in a proper pair).
            The default is to ignore orphans.

        min_base_quality: int

           Minimum base quality. Bases below the minimum quality will
           not be output. The default is 13.

        adjust_capq_threshold: int

           adjust mapping quality. The default is 0 for no
           adjustment. The recommended value for adjustment is 50.

        min_mapping_quality : int

           only use reads above a minimum mapping quality. The default is 0.

        compute_baq: bool

           re-alignment computing per-Base Alignment Qualities (BAQ). The
           default is to do re-alignment. Realignment requires a reference
           sequence. If none is present, no realignment will be performed.

        redo_baq: bool

           recompute per-Base Alignment Quality on the fly ignoring
           existing base qualities. The default is False (use existing
           base qualities).

        Returns
        -------

        an iterator over genomic positions. : IteratorColumn
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        has_coord, rtid, rstart, rstop = self.parse_region(
            contig, start, stop, region, reference=reference, end=end)

        if has_coord:
            if not self.has_index():
                raise ValueError("no index available for pileup")
            return IteratorColumnRegion(self, tid=rtid, start=rstart, stop=rstop, **kwargs)
        if self.has_index():
            return IteratorColumnAllRefs(self, **kwargs)
        return IteratorColumnAll(self, **kwargs)

    def count(self, contig=None, start=None, stop=None, region=None, until_eof=False,
              read_callback="nofilter", reference=None, end=None):
        """count the number of reads in :term:`region`

        The region is specified by :term:`contig`, `start` and `stop`.
        :term:`reference` and `end` are also accepted for backward
        compatibility as synonyms for :term:`contig` and `stop`,
        respectively.  Alternatively, a `samtools`_ :term:`region`
        string can be supplied.

        A :term:`SAM` file does not allow random access and if
        `region` or `contig` are given, an exception is raised.

        Parameters
        ----------

        contig : string
            reference_name of the genomic region (chromosome)

        start : int
            start of the genomic region (0-based inclusive)

        stop : int
            end of the genomic region (0-based exclusive)

        region : string
            a region string in samtools format.

        until_eof : bool
            count until the end of the file, possibly including
            unmapped reads as well.

        read_callback: string or function

            select a call-back to ignore reads when counting. It can
            be either a string with the following values:

            ``all``
                skip reads in which any of the following
                flags are set: BAM_FUNMAP, BAM_FSECONDARY, BAM_FQCFAIL,
                BAM_FDUP

            ``nofilter``
                uses every single read

            Alternatively, `read_callback` can be a function
            ``check_read(read)`` that should return True only for
            those reads that shall be included in the counting.

        reference : string
            backward compatible synonym for `contig`

        end : int
            backward compatible synonym for `stop`

        Raises
        ------

        ValueError
            if the genomic coordinates are out of range or invalid.
        """
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        reads = self.fetch(contig=contig, start=start, stop=stop, reference=reference,
                           end=end, region=region, until_eof=until_eof)
        skipped = _keeps(read_callback)
        if skipped is None:
            return sum(1 for read in reads if read_callback(read))
        if isinstance(reads, IteratorRow):
            return reads._count(skipped)
        return sum(1 for read in reads if not read.flag & skipped)

    def count_coverage(self, contig, start=None, stop=None, region=None,
                       quality_threshold=15, read_callback="all", reference=None, end=None):
        """count the coverage of genomic positions by reads in :term:`region`.

        The region is specified by :term:`contig`, `start` and `stop`.
        :term:`reference` and `end` are also accepted for backward
        compatibility as synonyms for :term:`contig` and `stop`,
        respectively.  Alternatively, a `samtools`_ :term:`region`
        string can be supplied.  The coverage is computed per-base [ACGT].

        Parameters
        ----------

        contig : string
            reference_name of the genomic region (chromosome)

        start : int
            start of the genomic region (0-based inclusive). If not
            given, count from the start of the chromosome.

        stop : int
            end of the genomic region (0-based exclusive). If not given,
            count to the end of the chromosome.

        region : string
            a region string.

        quality_threshold : int
            quality_threshold is the minimum quality score (in phred) a
            base has to reach to be counted.

        read_callback: string or function

            select a call-back to ignore reads when counting. It can
            be either a string with the following values:

            ``all``
                skip reads in which any of the following
                flags are set: BAM_FUNMAP, BAM_FSECONDARY, BAM_FQCFAIL,
                BAM_FDUP

            ``nofilter``
                uses every single read

            Alternatively, `read_callback` can be a function
            ``check_read(read)`` that should return True only for
            those reads that shall be included in the counting.

        reference : string
            backward compatible synonym for `contig`

        end : int
            backward compatible synonym for `stop`

        Raises
        ------

        ValueError
            if the genomic coordinates are out of range or invalid.

        Returns
        -------

        four array.arrays of the same length in order A C G T : tuple
        """
        contig_length = self.get_reference_length(contig)
        _start = to_int32(start, "start") if start is not None else 0
        _stop = to_int32(stop, "stop") if stop is not None else contig_length
        _stop = min(_stop, contig_length)

        if _stop == _start:
            raise ValueError("interval of size 0")
        if _stop < _start:
            raise ValueError("interval of size less than 0")

        coverage = _pysam.Coverage(_start, _stop - _start, quality_threshold or 0)
        reads = self.fetch(contig=contig, reference=reference, start=start, stop=stop,
                           end=end, region=region)
        skipped = _keeps(read_callback)
        if skipped is not None and isinstance(reads, IteratorRow):
            coverage.add_rows(reads, skipped)
        else:
            for read in reads:
                if read_callback(read) if skipped is None else not read.flag & skipped:
                    coverage.add(read)

        size = array.array("L").itemsize
        return tuple(array.array("L", counts) for counts in coverage.arrays(size))

    def find_introns_slow(self, read_iterator):
        """Return a dictionary {(start, stop): count}
        Listing the intronic sites in the reads (identified by 'N' in the cigar strings),
        and their support ( = number of reads ).

        read_iterator can be the result of a .fetch(...) call.
        Or it can be a generator filtering such reads. Example
        samfile.find_introns((read for read in samfile.fetch(...) if read.is_reverse)
        """
        res = collections.Counter()
        for r in read_iterator:
            if "N" in r.cigarstring:
                last_read_pos = False
                for read_loc, genome_loc in r.get_aligned_pairs():
                    if read_loc is None and last_read_pos:
                        start = genome_loc
                    elif read_loc and last_read_pos is None:
                        stop = genome_loc  # we are right exclusive ,so this is correct
                        res[(start, stop)] += 1
                        del start
                        del stop
                    last_read_pos = read_loc
        return res

    def find_introns(self, read_iterator):
        """Return a dictionary {(start, stop): count}
        Listing the intronic sites in the reads (identified by 'N' in the cigar strings),
        and their support ( = number of reads ).

        read_iterator can be the result of a .fetch(...) call.
        Or it can be a generator filtering such reads. Example
        samfile.find_introns((read for read in samfile.fetch(...) if read.is_reverse)
        """
        res = collections.Counter()
        if isinstance(read_iterator, IteratorRow):
            read_iterator._introns(res)
            return res
        for r in read_iterator:
            res.update(_pysam._segment_introns(r))
        return res

    def close(self):
        """closes the :class:`pysam.AlignmentFile`."""
        htsfile, self.htsfile = self.htsfile, None
        if htsfile is None:
            return
        try:
            htsfile.close()
        except BrokenPipeError:
            pass
        except OSError as e:
            filename = self.filename if isinstance(self.filename, (str, bytes)) else None
            raise _os_error(e, "Closing failed", filename) from None

    def _index_total(self, column):
        self.check_index()
        counts, _ = self._index_counts(self.header.nreferences)
        return sum(count[column] for count in counts)

    @property
    def mapped(self):
        """int with total number of mapped alignments according to the
        statistics recorded in the index. This is a read-only
        attribute.
        (This will be 0 for a CRAM file indexed by a .crai index, as that
        index format does not record these statistics.)
        """
        return self._index_total(0)

    @property
    def unmapped(self):
        """int with total number of unmapped reads according to the statistics
        recorded in the index. This number of reads includes the number of reads
        without coordinates. This is a read-only attribute.
        (This will be 0 for a CRAM file indexed by a .crai index, as that
        index format does not record these statistics.)
        """
        return self._index_total(1) + self.nocoordinate

    @property
    def nocoordinate(self):
        """int with total number of reads without coordinates according to the
        statistics recorded in the index, i.e., the statistic printed for "*"
        by the ``samtools idxstats`` command. This is a read-only attribute.
        (This will be 0 for a CRAM file indexed by a .crai index, as that
        index format does not record these statistics.)
        """
        self.check_index()
        return self._index_counts(0)[1]

    def get_index_statistics(self):
        """return statistics about mapped/unmapped reads per chromosome as
        they are stored in the index, similarly to the statistics printed
        by the ``samtools idxstats`` command.

        CRAI indexes do not record these statistics, so for a CRAM file
        with a .crai index the returned statistics will all be 0.

        Returns:
            list :
                a list of records for each chromosome. Each record has the
                attributes 'contig', 'mapped', 'unmapped' and 'total'.
        """
        self.check_index()
        counts, _ = self._index_counts(self.nreferences)
        return [
            IndexStats(contig, mapped, unmapped, mapped + unmapped)
            for contig, (mapped, unmapped) in zip(self.references, counts)
        ]

    ###############################################################
    ## file-object like iterator access
    ## note: concurrent access will cause errors (see IteratorRow
    ## and multiple_iterators)
    def __iter__(self):
        if not self.is_open:
            raise ValueError("I/O operation on closed file")

        if not self.is_bam and self.header.nreferences == 0:
            raise NotImplementedError("can not iterate over samfile without header")
        return self

    ###########################################
    # methods/properties referencing the header
    def _open_header(self):
        header = self.header
        if header is None:
            raise ValueError("header not available in closed files")
        return header

    def is_valid_tid(self, tid):
        """return True if the numerical :term:`tid` is valid; False otherwise.

        Note that the unmapped tid code (-1) counts as an invalid.
        """
        return self._open_header().is_valid_tid(tid)

    def get_tid(self, reference):
        """return the numerical :term:`tid` corresponding to
        :term:`reference`

        returns -1 if reference is not known.
        """
        return self._open_header().get_tid(reference)

    def get_reference_name(self, tid):
        """return :term:`reference` name corresponding to numerical :term:`tid`"""
        return self._open_header().get_reference_name(tid)

    def get_reference_length(self, reference):
        """return :term:`reference` length corresponding to numerical :term:`tid`"""
        return self._open_header().get_reference_length(reference)

    @property
    def nreferences(self):
        """int with the number of :term:`reference` sequences in the file.
        This is a read-only attribute.
        """
        return self._open_header().nreferences

    @property
    def references(self):
        """tuple with the names of :term:`reference` sequences. This is a
        read-only attribute
        """
        return self._open_header().references

    @property
    def lengths(self):
        """tuple of the lengths of the :term:`reference` sequences. This is a
        read-only attribute. The lengths are in the same order as
        :attr:`pysam.AlignmentFile.references`
        """
        return self._open_header().lengths

    # Compatibility functions for pysam < 0.14
    @property
    def text(self):
        """deprecated, use :attr:`references` and :attr:`lengths` instead"""
        return str(self._open_header())

    # Compatibility functions for pysam < 0.8.3
    def gettid(self, reference):
        """deprecated, use :meth:`get_tid` instead"""
        return self.get_tid(reference)

    def getrname(self, tid):
        """deprecated, use :meth:`get_reference_name` instead"""
        return self.get_reference_name(tid)


class SNPCall:
    """the results of a SNP call."""

    #: the chromosome ID as is defined in the header
    tid = property(lambda self: 0)
    #: nucleotide position of SNP.
    pos = property(lambda self: 0)
    #: reference base at pos. ``N`` if no reference sequence supplied.
    reference_base = property(lambda self: "\0")
    #: the genotype called.
    genotype = property(lambda self: "\0")
    #: the genotype quality (Phred-scaled).
    consensus_quality = property(lambda self: 0)
    #: the snp quality (Phred scaled) - probability of consensus being
    #: identical to reference sequence.
    snp_quality = property(lambda self: 0)
    #: the root mean square (rms) of the mapping quality of all reads
    #: involved in the call.
    mapping_quality = property(lambda self: 0)
    #: coverage or read depth - the number of reads involved in the call.
    coverage = property(lambda self: 0)

    def __str__(self):
        return "\t".join(map(str, (
            self.tid,
            self.pos,
            self.reference_base,
            self.genotype,
            self.consensus_quality,
            self.snp_quality,
            self.mapping_quality,
            self.coverage)))


class IndexedReads:
    """Index a Sam/BAM-file by query name while keeping the
    original sort order intact.

    The index is kept in memory and can be substantial.

    By default, the file is re-opened to avoid conflicts if multiple
    operators work on the same file. Set `multiple_iterators` = False
    to not re-open `samfile`.

    Parameters
    ----------

    samfile : AlignmentFile
        File to be indexed.

    multiple_iterators : bool
        Flag indicating whether the file should be reopened. Reopening prevents
        existing iterators being affected by the indexing.
    """

    def __init__(self, samfile, multiple_iterators=True):
        if not isinstance(samfile, AlignmentFile):
            raise TypeError(
                "Argument 'samfile' has incorrect type (expected "
                f"pysam.libcalignmentfile.AlignmentFile, got {type(samfile).__name__})"
            )
        assert samfile.is_bam, "can only apply IndexReads on bam files"
        self._samfile = samfile
        self._rows = IteratorRowAll(samfile, multiple_iterators=multiple_iterators)
        self._index = None

    def build(self):
        """build the index."""
        self._index = collections.defaultdict(list)
        self._rows._names(self._index)

    def find(self, query_name):
        """find `query_name` in index.

        Returns
        -------

        IteratorRowSelection
            Returns an iterator over all reads with query_name.

        Raises
        ------

        KeyError
            if the `query_name` is not in the index.
        """
        if query_name in self._index:
            return IteratorRowSelection(
                self._samfile, self._index[query_name], multiple_iterators=False)
        raise KeyError("read %s not found" % query_name)
