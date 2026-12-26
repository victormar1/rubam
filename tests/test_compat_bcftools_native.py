"""bcftools commands of rubam.compat.pysam that rubam runs by itself.

No program is looked for: the PATH holds no bcftools nor samtools, and any
process started fails the test. Files are made here, a few records each.
"""
import gzip
import os
import subprocess
import sys

import pytest

from rubam.compat import pysam

bcftools = pysam.bcftools

HEADER = (
    "##fileformat=VCFv4.3\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##FILTER=<ID=q10,Description="Quality below 10">\n'
    "##contig=<ID=chr1,length=1000>\n"
    "##contig=<ID=chr2,length=500>\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
)
RECORDS = (
    "chr1\t10\trs1\tA\tG\t30\tPASS\tDP=14\tGT\t0/1\t1|1\t./.\n"
    "chr1\t20\t.\tC\tT,G\t12.5\tq10\t.\tGT\t1/2\t0|0\t0/1\n"
    "chr1\t30\trs3\tG\t.\t.\t.\tDP=3\tGT\t0/0\t0/0\t0/0\n"
    "chr2\t5\t.\tT\tTA\t99\tPASS\tDP=40\tGT\t1\t0/1\t1/1\n"
)
VCF = HEADER + RECORDS

# Escapes written as bcftools reads them on a command line: backslash, letter.
FIELDS = r"%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/DP\n"
FIELDS_OUT = (
    "chr1\t10\trs1\tA\tG\t30\tPASS\t14\n"
    "chr1\t20\t.\tC\tT,G\t12.5\tq10\t.\n"
    "chr1\t30\trs3\tG\t.\t.\t.\t3\n"
    "chr2\t5\t.\tT\tTA\t99\tPASS\t40\n"
)
SAMPLES = r"%CHROM:%POS[\t%SAMPLE=%GT]\n"
SAMPLES_OUT = (
    "chr1:10\tS1=0/1\tS2=1|1\tS3=./.\n"
    "chr1:20\tS1=1/2\tS2=0|0\tS3=0/1\n"
    "chr1:30\tS1=0/0\tS2=0/0\tS3=0/0\n"
    "chr2:5\tS1=1\tS2=0/1\tS3=1/1\n"
)
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


class ProgramStarted(AssertionError):
    pass


@pytest.fixture(autouse=True)
def no_program(monkeypatch, tmp_path):
    """A PATH without HTS, and no process may start."""
    empty = tmp_path / "empty bin"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))
    for name in ("RUBAM_BCFTOOLS", "RUBAM_SAMTOOLS", "RUBAM_NATIVE_ONLY"):
        monkeypatch.delenv(name, raising=False)

    def refuse(*args, **kwargs):
        raise ProgramStarted("a program was started: %r" % (args[:1],))

    monkeypatch.setattr(subprocess, "Popen", refuse)


@pytest.fixture
def folder(tmp_path):
    path = tmp_path / "with spaces"
    path.mkdir()
    return path


@pytest.fixture
def vcf(folder):
    path = folder / "in put.vcf"
    with open(path, "w", newline="") as out:
        out.write(VCF)
    return str(path)


@pytest.fixture
def vcf_gz(vcf):
    path = vcf + ".gz"
    pysam.tabix_compress(vcf, path)
    return path


@pytest.fixture
def bcf(vcf_gz, folder):
    path = str(folder / "in put.bcf")
    with pysam.VariantFile(vcf_gz) as file, pysam.VariantFile(path, "wb", header=file.header) as out:
        for record in file:
            out.write(record)
    return path


def index_magic(path):
    with gzip.open(path, "rb") as file:
        return file.read(4)


def fetched(path, contig, start, stop):
    with pysam.VariantFile(path) as file:
        return [(r.contig, r.pos) for r in file.fetch(contig, start, stop)]


def is_bgzf(data):
    return data[:4] == b"\x1f\x8b\x08\x04" and data[12:14] == b"BC" and data.endswith(BGZF_EOF)


def not_delegated(error):
    """A refusal of rubam itself, not the lack of a program to delegate to."""
    assert "RUBAM_BCFTOOLS" not in str(error)
    assert "PATH" not in str(error)


# index


@pytest.mark.parametrize("kind", ["vcf_gz", "bcf"])
def test_index_is_csi_by_default(request, kind, capfd):
    path = request.getfixturevalue(kind)
    assert bcftools.index(path) == ""
    assert os.path.exists(path + ".csi") and not os.path.exists(path + ".tbi")
    assert index_magic(path + ".csi") == b"CSI\x01"
    assert fetched(path, "chr1", 15, 35) == [("chr1", 20), ("chr1", 30)]
    assert fetched(path, "chr2", 0, 10) == [("chr2", 5)]
    assert capfd.readouterr().out == ""


@pytest.mark.parametrize("option", ["-c", "--csi"])
def test_index_csi_when_asked(vcf_gz, option):
    bcftools.index(option, vcf_gz)
    assert index_magic(vcf_gz + ".csi") == b"CSI\x01"
    assert not os.path.exists(vcf_gz + ".tbi")


@pytest.mark.parametrize("option", ["-t", "--tbi"])
def test_index_tbi(vcf_gz, option):
    bcftools.index(option, vcf_gz)
    assert index_magic(vcf_gz + ".tbi") == b"TBI\x01"
    assert not os.path.exists(vcf_gz + ".csi")
    assert fetched(vcf_gz, "chr1", 0, 15) == [("chr1", 10)]


def test_index_existing_needs_force(vcf_gz):
    bcftools.index(vcf_gz)
    with open(vcf_gz + ".csi", "r+b") as out:
        out.write(b"\0")  # spoilt: rewritten only when forced
    with pytest.raises(pysam.SamtoolsError) as error:
        bcftools.index(vcf_gz)
    not_delegated(error.value)
    with open(vcf_gz + ".csi", "rb") as file:
        assert file.read(1) == b"\0"
    for option in ("-f", "--force"):
        bcftools.index(option, vcf_gz)
        assert index_magic(vcf_gz + ".csi") == b"CSI\x01"
    bcftools.index("-f", "-t", vcf_gz)
    assert index_magic(vcf_gz + ".tbi") == b"TBI\x01"


def test_index_refuses_what_cannot_be_indexed(vcf, bcf, folder):
    for args in ([vcf], ["-t", bcf]):
        with pytest.raises(pysam.SamtoolsError) as error:
            bcftools.index(*args)
        not_delegated(error.value)
    assert not os.path.exists(vcf + ".csi")
    assert not os.path.exists(bcf + ".tbi")
    with pytest.raises(IOError):
        bcftools.index(str(folder / "absent.vcf.gz"))


# query


def test_query_lists_the_samples(vcf, vcf_gz, bcf):
    for path in (vcf, vcf_gz, bcf):
        assert bcftools.query("-l", path) == "S1\nS2\nS3\n"
        assert bcftools.query("--list-samples", path) == "S1\nS2\nS3\n"


@pytest.mark.parametrize("kind", ["vcf", "vcf_gz", "bcf"])
def test_query_fields(request, kind, capfd):
    path = request.getfixturevalue(kind)
    assert bcftools.query("-f", FIELDS, path) == FIELDS_OUT
    assert bcftools.query("--format", FIELDS, path) == FIELDS_OUT
    assert bcftools.query("-f", SAMPLES, path) == SAMPLES_OUT
    assert capfd.readouterr().out == ""


def test_query_takes_real_tabs_and_newlines(vcf):
    """What Python makes of "\\t" and "\\n" is read like the escapes."""
    real = FIELDS.replace(r"\t", "\t").replace(r"\n", "\n")
    assert bcftools.query("-f", real, vcf) == FIELDS_OUT


def test_query_lines_split(vcf):
    lines = bcftools.query("-f", SAMPLES, vcf, split_lines=True)
    assert lines == SAMPLES_OUT.splitlines()


def test_query_to_a_file(vcf_gz, folder, capfd):
    path = folder / "query out.tsv"
    assert bcftools.query("-f", FIELDS, "-o", str(path), vcf_gz, catch_stdout=False) is None
    assert path.read_bytes().decode() == FIELDS_OUT
    saved = folder / "saved out.tsv"
    bcftools.query("-f", SAMPLES, vcf_gz, save_stdout=str(saved))
    assert saved.read_bytes().decode() == SAMPLES_OUT
    assert capfd.readouterr().out == ""


def test_query_not_caught(vcf, capfd):
    assert bcftools.query("-f", FIELDS, vcf, catch_stdout=False) is None
    assert capfd.readouterr().out == ""


def test_query_refuses_what_is_wrong(vcf, folder):
    for args in (["-f", FIELDS, str(folder / "absent.vcf")], [vcf]):
        with pytest.raises(pysam.SamtoolsError) as error:
            bcftools.query(*args)
        not_delegated(error.value)


# view


@pytest.mark.parametrize("kind", ["vcf", "vcf_gz", "bcf"])
def test_view_records_without_header(request, kind):
    path = request.getfixturevalue(kind)
    for option in ("-H", "--no-header"):
        assert bcftools.view(option, path) == RECORDS


@pytest.mark.parametrize("kind", ["vcf", "vcf_gz"])
def test_view_without_version(request, kind):
    path = request.getfixturevalue(kind)
    assert bcftools.view("--no-version", path) == VCF
    for option in ("-h", "--header-only"):
        assert bcftools.view("--no-version", option, path) == HEADER


def test_view_of_a_bcf_keeps_the_header_lines(bcf):
    header = bcftools.view("--no-version", "-h", bcf)
    assert "bcftools_view" not in header
    assert "IDX=" not in header
    assert header.splitlines()[-1] == HEADER.splitlines()[-1]
    assert sorted(header.splitlines()) == sorted(HEADER.splitlines())


def test_view_bgzf_to_a_file(vcf, folder, capfd):
    path = folder / "out put.vcf.gz"
    assert bcftools.view("--no-version", "-Oz", "-o", str(path), vcf, catch_stdout=False) is None
    data = path.read_bytes()
    assert is_bgzf(data)
    assert gzip.decompress(data).decode() == VCF
    bcftools.index(str(path))
    assert fetched(str(path), "chr2", 0, 10) == [("chr2", 5)]
    assert capfd.readouterr().out == ""


def test_view_bgzf_caught(vcf):
    data = bcftools.view("--no-version", "-Oz", vcf)
    assert isinstance(data, bytes) and is_bgzf(data)
    assert gzip.decompress(data).decode() == VCF


def test_view_saved(vcf_gz, folder, capfd):
    path = folder / "saved view.vcf"
    bcftools.view("--no-version", vcf_gz, save_stdout=str(path))
    assert path.read_bytes().decode() == VCF
    path = folder / "saved view.vcf.gz"
    bcftools.view("--no-version", "-Oz", vcf_gz, save_stdout=str(path))
    assert gzip.decompress(path.read_bytes()).decode() == VCF
    assert capfd.readouterr().out == ""


def test_view_refuses_what_is_wrong(folder):
    broken = folder / "broken.vcf"
    with open(broken, "w", newline="") as out:
        out.write(HEADER + "chr1\t10\trs1\tA\n")
    for args in (["-H", str(broken)], ["-H", str(folder / "absent.vcf")]):
        with pytest.raises(pysam.SamtoolsError) as error:
            bcftools.view(*args)
        not_delegated(error.value)


def test_view_into_a_missing_folder(vcf, folder):
    path = folder / "absent" / "out.vcf.gz"
    with pytest.raises(pysam.SamtoolsError) as error:
        bcftools.view("--no-version", "-Oz", "-o", str(path), vcf, catch_stdout=False)
    not_delegated(error.value)
    assert not path.exists()


# Native only: what rubam cannot run is refused, before anything is opened.

STRICT = [
    pytest.param("view", ["-s", "S1", "{vcf}"], id="view-s"),
    pytest.param("view", ["--samples", "S1", "--no-version", "{vcf}"], id="view--samples"),
    pytest.param("query", ["-i", "QUAL>20", "-f", FIELDS, "{vcf}"], id="query-i"),
    pytest.param("query", ["--include", "QUAL>20", "-f", FIELDS, "{vcf}"], id="query--include"),
    pytest.param("gtcheck", ["{vcf}"], id="gtcheck"),
]


@pytest.fixture(params=["environment", "argument"])
def strict(request, monkeypatch):
    """Keyword arguments for one way to ask that only rubam runs commands."""
    # Even a program at hand is not run.
    monkeypatch.setenv("RUBAM_BCFTOOLS", sys.executable)
    if request.param == "environment":
        monkeypatch.setenv("RUBAM_NATIVE_ONLY", "1")
        return {}
    return {"native_only": True}


def _args(args, vcf):
    return [arg.format(vcf=vcf) for arg in args]


@pytest.mark.parametrize("command, args", STRICT)
def test_strict_refuses(strict, command, args, vcf, capfd):
    with pytest.raises(pysam.SamtoolsError):
        getattr(bcftools, command)(*_args(args, vcf), **strict)
    assert capfd.readouterr().out == ""


@pytest.mark.parametrize("command, args", STRICT)
def test_strict_leaves_save_stdout(strict, command, args, vcf, folder):
    kept = folder / "kept out.txt"
    kept.write_bytes(b"untouched\n")
    absent = folder / "absent out.txt"
    for path in (kept, absent):
        with pytest.raises(pysam.SamtoolsError):
            getattr(bcftools, command)(*_args(args, vcf), save_stdout=str(path), **strict)
    assert kept.read_bytes() == b"untouched\n"
    assert not absent.exists()


@pytest.mark.parametrize("command, args", [p for p in STRICT if p.id != "gtcheck"])
def test_strict_leaves_the_output(strict, command, args, vcf, folder):
    kept = folder / "kept -o.txt"
    kept.write_bytes(b"untouched\n")
    with pytest.raises(pysam.SamtoolsError):
        getattr(bcftools, command)("-o", str(kept), *_args(args, vcf), catch_stdout=False, **strict)
    assert kept.read_bytes() == b"untouched\n"


def test_strict_runs_what_rubam_runs(strict, vcf_gz, folder):
    assert bcftools.query("-f", FIELDS, vcf_gz, **strict) == FIELDS_OUT
    assert bcftools.query("-l", vcf_gz, **strict) == "S1\nS2\nS3\n"
    assert bcftools.view("-H", vcf_gz, **strict) == RECORDS
    path = folder / "strict out.vcf.gz"
    bcftools.view("--no-version", "-Oz", "-o", str(path), vcf_gz, catch_stdout=False, **strict)
    assert gzip.decompress(path.read_bytes()).decode() == VCF
    bcftools.index("-t", vcf_gz, **strict)
    assert index_magic(vcf_gz + ".tbi") == b"TBI\x01"


def test_strict_off_when_zero(monkeypatch, vcf):
    """RUBAM_NATIVE_ONLY=0 is the default: native commands still run."""
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "0")
    assert bcftools.view("-H", vcf) == RECORDS
