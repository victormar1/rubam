"""Text, quality and region helpers."""

import array as _array
import os
import sys
import tempfile
from codecs import register_error

from . import _commands

__all__ = [
    "qualitystring_to_array",
    "array_to_qualitystring",
    "qualities_to_qualitystring",
    "get_encoding_error_handler",
    "set_encoding_error_handler",
]

MAX_POS = (1 << 31) - 1
_INT32_MIN = -(1 << 31)

TEXT_ENCODING = "utf-8"
FILENAME_ENCODING = sys.getfilesystemencoding() or sys.getdefaultencoding() or "ascii"
ERROR_HANDLER = "strict"


def qualitystring_to_array(input_str, offset=33):
    """convert a qualitystring to an array of quality values."""
    if input_str is None:
        return None
    return _array.array("B", [i - offset for i in force_bytes(input_str)])


_C_NAMES = {
    "b": "signed char",
    "h": "short",
    "H": "unsigned short",
    "i": "int",
    "I": "unsigned int",
    "l": "long",
    "L": "unsigned long",
    "q": "long long",
    "Q": "unsigned long long",
    "f": "float",
    "d": "double",
}


def array_to_qualitystring(qualities, offset=33):
    """convert an array of quality values to a string."""
    if qualities is None:
        return None
    if not isinstance(qualities, _array.array):
        raise TypeError(
            "Argument 'qualities' has incorrect type (expected array.array, got %s)"
            % type(qualities).__name__
        )
    if qualities.typecode != "B":
        raise ValueError(
            "Buffer dtype mismatch, expected 'const unsigned char' but got '%s'"
            % _C_NAMES.get(qualities.typecode, "wchar_t")
        )
    return force_str(bytes([(q + offset) & 0xFF for q in qualities]))


def qualities_to_qualitystring(qualities, offset=33):
    """convert a list or array of quality scores to the string
    representation used in the SAM format.

    Parameters
    ----------
    offset : int
        offset to be added to the quality scores to arrive at
        the characters of the quality string (default=33).

    Returns
    -------
    string
         a quality string

    """
    if qualities is None:
        return None
    if isinstance(qualities, _array.array):
        return array_to_qualitystring(qualities, offset=offset)
    return "".join([chr(x + offset) for x in qualities])


# Codec error handler that just interprets each bad byte as ISO-8859-1.
def latin1_replace(exception):
    return (chr(exception.object[exception.start]), exception.end)


register_error("pysam.latin1replace", latin1_replace)


def get_encoding_error_handler():
    return ERROR_HANDLER


def set_encoding_error_handler(name):
    global ERROR_HANDLER
    previous = ERROR_HANDLER
    ERROR_HANDLER = name
    return previous


def encode_filename(filename):
    """Make sure a filename is 8-bit encoded (or None)."""
    return None if filename is None else os.fsencode(filename)


def force_bytes(s, encoding=None, errors=None):
    """convert string or unicode object to bytes, assuming
    utf8 encoding.
    """
    if s is None:
        return None
    if isinstance(s, bytes):
        return s
    if isinstance(s, str):
        return s.encode(encoding or TEXT_ENCODING, errors or ERROR_HANDLER)
    raise TypeError("Argument must be string, bytes or unicode.")


def force_str(s, encoding=None, errors=None):
    """Return s converted to str, decoding bytes."""
    if isinstance(s, bytes):
        return s.decode(encoding or TEXT_ENCODING, errors or ERROR_HANDLER)
    return s


def outside():
    """How many frames above its caller the code of the user is, for a warning."""
    level = 1
    frame = sys._getframe(1)
    while frame.f_back is not None and frame.f_globals.get("__package__") == __package__:
        frame = frame.f_back
        level += 1
    return level


def to_int32(value, what):
    """Give *value* as C does for an int32, or raise ValueError."""
    if not isinstance(value, int):
        if not hasattr(type(value), "__int__"):
            raise TypeError("an integer is required")
        value = int(value)
    if not _INT32_MIN <= value <= MAX_POS:
        raise ValueError("%s out of range (%i)" % (what, value))
    return value


def parse_region(contig=None, start=None, stop=None, region=None, reference=None, end=None):
    """parse alternative ways to specify a genomic region. A region can
    either be specified by :term:`reference`, `start` and
    `end`. `start` and `end` denote 0-based, half-open intervals.

    :term:`reference` and `end` are also accepted for backward
    compatibility as synonyms for :term:`contig` and `stop`,
    respectively.

    Alternatively, a samtools :term:`region` string can be supplied.

    If any of the coordinates are missing they will be replaced by the
    minimum (`start`) or maximum (`end`) coordinate.

    Note that region strings are 1-based, while `start` and `end`
    denote an interval in python coordinates.

    Returns
    -------

    tuple :  a tuple of `reference`, `start` and `end`.

    Raises
    ------

    ValueError
       for invalid or out of bounds regions.

    """
    if reference is not None:
        if contig is not None:
            raise ValueError("contig and reference should not both be specified")
        contig = reference

    if contig is not None and region is not None:
        raise ValueError("contig/reference and region should not both be specified")

    if end is not None:
        if stop is not None:
            raise ValueError("stop and end should not both be specified")
        stop = end

    if contig is None and region is None:
        raise ValueError("neither contig nor region are given")

    rstart = 0 if start is None else to_int32(start, "start")
    rstop = MAX_POS if stop is None else to_int32(stop, "stop")

    if region:
        contig, rstart, rstop = split_region(region, rstart, rstop)

    check_coordinates(rstart, rstop)
    return contig, rstart, rstop


def split_region(region, start, stop):
    """Read ``contig:start-stop`` over the given defaults.

    A start without stop goes to the end of the contig.
    """
    if ":" not in region:
        return region, start, stop
    contig, coord = region.split(":")
    parts = coord.split("-")
    start = int(parts[0]) - 1
    if len(parts) > 1:
        stop = int(parts[1])
    return contig, start, stop


def check_coordinates(start, stop):
    if start > stop:
        raise ValueError("invalid coordinates: start (%i) > stop (%i)" % (start, stop))
    if not 0 <= start < MAX_POS:
        raise ValueError("start out of range (%i)" % start)
    if not 0 <= stop <= MAX_POS:
        raise ValueError("stop out of range (%i)" % stop)


def _lists_samples(args):
    """Recognize query -l, including -Nl, without reading option values as flags."""
    skip = False
    for arg in args:
        if skip:
            skip = False
        elif arg == b"--":
            break
        elif arg == b"--list-samples":
            return True
        elif arg.startswith(b"--"):
            skip = arg in (b"--format", b"--output", b"--include", b"--exclude",
                           b"--regions", b"--regions-file", b"--samples", b"--samples-file",
                           b"--targets", b"--targets-file")
        elif arg.startswith(b"-"):
            for i, flag in enumerate(arg[1:], 1):
                if flag == ord("l"):
                    return True
                if flag in b"foierRsStT":
                    skip = i == len(arg) - 1
                    break
    return False


def _pysam_dispatch(
    collection, method, args=None, catch_stdout=True, is_usage=False, save_stdout=None,
    native_only=False,
):
    """call ``method`` in samtools/bcftools providing arguments in args.

    Returns the exit status, what was written to stderr, and to stdout.

    Catching of stdout can be turned off by setting *catch_stdout* to
    False. Alignments, variants and sequences are not caught when the command
    writes them to a file named ``-``, as ``sort`` does by default: they go to
    the standard output of the process.
    """
    strict = _commands.native_only(native_only)
    if method == "index" and args:
        # We make sure that at least the first specified input file exists,
        # and if it doesn't we raise an IOError.
        with_value = ("-m", "--min-shift", "-o", "--output", "--output-file", "-@", "--threads")
        skip_next = False
        for arg in args:
            if skip_next:
                skip_next = False
            elif os.fsdecode(arg).startswith("-"):
                skip_next = os.fsdecode(arg) in with_value
            elif not os.path.exists(arg):
                raise IOError("No such file or directory: '%s'" % arg)
            else:
                break

    args = [force_bytes(arg) for arg in args or ()]
    original = args.copy() if strict else ()
    caught = None
    dash = "-"
    if save_stdout:
        stdout = dash = os.fsdecode(save_stdout)
        # Open the destination only after selecting the implementation.
        # An unsupported command must leave the caller's file intact.
    elif catch_stdout:
        handle, caught = tempfile.mkstemp()
        os.close(handle)
        stdout = caught
        if collection == "bcftools":
            # query -l prints sample names, ignoring -o.
            listing = method == "query" and _lists_samples(args)
            has_output = not listing and method not in ("head", "index", "roh", "stats")
        else:
            has_output = method in ("mpileup", "depad") or (method == "view" and b"-c" not in args)
        if has_output and not is_usage:
            output = [b"-o", os.fsencode(caught)]
            # After "--", it would not be an option. An output that is given
            # before stays, and the name of a plugin comes first.
            at = len(args)
            if b"--" in args:
                at = 0 if collection == "samtools" else args.index(b"--")
            args[at:at] = output
            stdout = os.devnull
            if collection == "bcftools":
                dash = stdout
    elif catch_stdout is None or method == "calmd":
        stdout = "-"
    else:
        stdout = os.devnull

    handle, stderr = tempfile.mkstemp()
    os.close(handle)
    try:
        status = _commands.run(collection, method, args, stdout, dash, stderr, is_usage,
                               strict=strict, original=original)
    except BaseException:
        os.remove(stderr)
        if caught:
            os.remove(caught)
        raise
    return status, _commands.collect(stderr), _commands.collect(caught) if caught else None
