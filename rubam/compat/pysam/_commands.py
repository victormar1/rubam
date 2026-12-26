"""Runs samtools and bcftools commands, in rubam itself or in another program."""

import os
import subprocess

from ..._command_policy import native_only
from ..._rubam import _pysam

# Command families, not a promise that every flag is implemented.
NATIVE_COMMANDS = {
    "samtools": ("cat", "depth", "faidx", "flagstat", "fqidx", "head", "idxstats", "index",
                 "merge", "mpileup", "quickcheck", "sort", "view"),
    "bcftools": {
        "index": ("-c", "-t", "-f", "-o"),
        "query": ("-l", "-f", "-N", "-o"),
        "view": ("-H", "--no-version", "-h with --no-version", "-O v/z/b", "-o"),
    },
}


# Variables that name the programs to use instead of those of the PATH.
PROGRAMS = {"samtools": "RUBAM_SAMTOOLS", "bcftools": "RUBAM_BCFTOOLS"}

# Commands that do not print their main output: they open a file, "-" by default.
OPENED = {
    "samtools": {
        "addreplacerg", "ampliconclip", "bam2fq", "bamshuf", "collate", "depad", "faidx", "fasta",
        "fastq", "fixmate", "fqidx", "import", "markdup", "merge", "pad2unpad", "reset", "rmdup",
        "sort", "view",
    },
    "bcftools": {
        "annotate", "call", "concat", "convert", "csq", "filter", "gtcheck", "isec", "merge",
        "mpileup", "norm", "plugin", "reheader", "roh", "sort", "view",
    },
}  # fmt: skip


def _find(name):
    """Path of a program, never looked for in the working folder.

    Windows would run scripts too, whose arguments its shell reads again.
    """
    if os.name == "nt" and not name.lower().endswith(".exe"):
        name += ".exe"
    folders = [""]
    if not os.path.dirname(name):
        folders = os.environ.get("PATH", os.defpath).split(os.pathsep)
        folders = [folder for folder in folders if os.path.isabs(folder)]
    for folder in folders:
        path = os.path.join(folder, name)
        if os.path.isfile(path) and os.access(path, os.X_OK):
            return path
    return None


def program_name(name):
    """Apply the same overrides during execution and diagnosis."""
    return (os.environ.get(PROGRAMS[name]) or name) if name in PROGRAMS else name


def _program(collection, command):
    variable = PROGRAMS[collection]
    named = os.environ.get(variable)
    found = _find(program_name(collection))
    if found:
        return found
    from .utils import SamtoolsError

    raise SamtoolsError(
        "rubam cannot run '%s %s' with these arguments by itself, and %s. "
        "Install %s or set %s to its path."
        % (
            collection,
            command,
            "%s=%s is not a program" % (variable, named)
            if named
            else "there is no %s in the PATH" % collection,
            collection,
            variable,
        )
    )


def _is_cram(path):
    try:
        with open(path, "rb") as f:
            return f.read(4) == b"CRAM"
    except (OSError, ValueError):
        return False


def _opens_output(collection, command, args):
    if collection == "samtools":
        if command in ("cat", "reheader"):
            return any(map(_is_cram, args))
        if command == "view" and (b"-c" in args or b"--count" in args):
            return False
    return command in OPENED[collection]


def run(collection, command, args, stdout, dash, stderr, is_usage=False, *, strict=False, original=()):
    """Run a command and return its exit status.

    *stdout*, *dash* and *stderr* are paths: where the command prints, what it
    opens when a file is ``-``, and its messages. The first two can be ``-``,
    the standard output of this process.
    """
    if collection not in PROGRAMS:
        return 127
    strict = native_only(strict)
    argv = [command.encode()] + args
    # An explicit bcftools override predates the native implementation.
    if strict or collection != "bcftools" or not os.environ.get("RUBAM_BCFTOOLS"):
        status = _pysam.run_command(collection, argv, stdout, dash, stderr, is_usage)
        if status is not None:
            return status
    if strict:
        from .utils import SamtoolsError

        reason = ""
        if collection == "bcftools":
            with open(stderr, encoding="utf-8", errors="replace") as stream:
                reason = stream.read().strip()
        elif command in NATIVE_COMMANDS["samtools"]:
            options = [os.fsdecode(arg.split(b"=", 1)[0]) for arg in original
                       if arg.startswith(b"-") and arg not in (b"-", b"--")]
            reason = "arguments or input format " + " ".join(options)
        reason = reason or "command"
        raise SamtoolsError(
            f"{collection} {command}: unsupported native {reason.strip()} "
            "(native_only, external execution disabled)"
        )
    if _opens_output(collection, command, args) and not is_usage:
        stdout = dash
    argv = [_program(collection, command)] + [os.fsdecode(arg) for arg in argv]
    with open(stderr, "wb") as err:
        if stdout == "-":
            status = subprocess.call(argv, stderr=err)
        else:
            with open(stdout, "wb") as out:
                status = subprocess.call(argv, stdout=out, stderr=err)
    # What systems make of -1.
    return -1 if status in (0xFF, 0xFFFFFFFF) else status


def collect(path):
    """Read and remove a file: text if it can be, bytes otherwise."""
    try:
        with open(path, "rb") as f:
            data = f.read()
    finally:
        os.remove(path)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        return data
    return text.replace("\r\n", "\n").replace("\r", "\n") if "\r" in text else text
