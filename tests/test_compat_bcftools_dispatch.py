"""Policy, redirection, diagnostics and comparisons with the real dispatcher."""
import gzip
import json
import locale
import os
from pathlib import Path
import subprocess
import sys

import pytest

import rubam
from rubam.cli import main
from rubam.compat import pysam
from rubam.compat.pysam import _commands
from rubam.compat.pysam.libcutils import _pysam_dispatch

bcf = pysam.bcftools
HEADER = (
    "##fileformat=VCFv4.3\n"
    "##contig=<ID=c,length=10000>\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
    '##INFO=<ID=VAL,Number=0,Type=Flag,Description="flag">\n'
    '##INFO=<ID=TAG,Number=1,Type=String,Description="label">\n'
    '##INFO=<ID=AF,Number=A,Type=Float,Description="frequency">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\tT\n"
)
ROWS = (
    "c\t1\ta\tA\tG\t31.345678\tPASS\tDP=2;VAL;TAG=one%3Btwo;AF=0.5\tGT:DP\t0|1:2\t./.:.\n"
    "c\t2\t.\tA\tG,T\t.\t.\tDP=4;AF=0.2,0.3\tGT:DP\t0/1:1\t1/2:3\n"
)
BAM = str(Path(__file__).parent / "fixtures" / "smoke.bam")


@pytest.fixture(autouse=True)
def policy(monkeypatch):
    for name in ("RUBAM_NATIVE_ONLY", "RUBAM_SAMTOOLS", "RUBAM_BCFTOOLS"):
        monkeypatch.delenv(name, raising=False)


@pytest.fixture
def source(tmp_path):
    p = tmp_path / "entrée test.vcf"
    p.write_bytes((HEADER + ROWS).encode())
    return str(p)


@pytest.mark.parametrize("command, args, reason", [
    ("query", ["-i", "QUAL>2", "-f", "%POS"], "-i"),
    ("view", ["--samples=T"], "--samples"),
    ("view", ["-H", "-r", "c"], "-r"),
    ("view", ["-h"], "--no-version"),
    ("query", ["-f", "%TYPE"], "%TYPE"),
    ("query", ["-f", "%ALT{1}"], "subscript"),
    ("query", ["-f", "%POS", "--print-header"], "--print-header"),
    ("query", ["-f", "%POS", "--for=x"], "--for"),
    ("query", ["-f", "%CHROM.%POS"], "dotted"),
    ("sort", [], "sort"),
])
def test_strict_explains_fallback_before_output(monkeypatch, tmp_path, source, command, args, reason):
    def fail(*args):
        pytest.fail("strict mode attempted program lookup")
    monkeypatch.setattr(_commands, "_program", fail)
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "true")
    saved = tmp_path / "saved.txt"
    with pytest.raises(pysam.SamtoolsError) as err:
        getattr(bcf, command)(*args, source, native_only=False, save_stdout=saved)
    assert reason in str(err.value)
    assert "native_only" in str(err.value)
    assert not saved.exists()


def test_explicit_external_and_ordinary_fallback(monkeypatch, tmp_path, source):
    calls = []

    def external(argv, stderr, stdout):
        calls.append(argv)
        stderr.write(b"external\n")
        return 0

    monkeypatch.setattr(subprocess, "call", external)
    monkeypatch.setattr(_commands, "_program", lambda *args: "bcftools")
    bcf.view("-s", "T", "--no-version", source)
    assert calls[-1][1:5] == ["view", "-s", "T", "--no-version"]
    assert bcf.view.get_messages() == "external\n"
    bcf.query("-f", "%TYPE", source)
    assert calls[-1][1:4] == ["query", "-f", "%TYPE"]
    bcf.view("-H", source)
    assert len(calls) == 2
    monkeypatch.setenv("RUBAM_BCFTOOLS", "custom")
    bcf.view("-H", source)
    assert len(calls) == 3
    assert bcf.view("-H", source, native_only=True).startswith("c\t1")
    assert len(calls) == 3


def test_native_error_does_not_retry_externally(monkeypatch, source, tmp_path):
    monkeypatch.setattr(_commands, "_program", lambda *a: pytest.fail("retried"))
    p = Path(source)
    p.write_bytes(p.read_bytes() + b"bad\n")
    target = tmp_path / "old.vcf"
    target.write_bytes(b"keep")
    for args in ({"save_stdout": str(target)}, {"catch_stdout": False}):
        with pytest.raises(pysam.SamtoolsError):
            bcf.view("-H", source, *(["-o", str(target)] if "catch_stdout" in args else []), **args)
        assert target.read_bytes() == b"keep"


@pytest.mark.parametrize("method, opts", [("view", ["-H"]), ("query", ["-f", "%POS"])])
def test_capture_takes_precedence_like_pysam(source, tmp_path, method, opts):
    path = tmp_path / "previous"
    path.write_bytes(b"old")
    # pysam appends its own -o on capture. Explicit -o needs catch_stdout=False.
    result = getattr(bcf, method)(*opts, "-o", str(path), source, native_only=True)
    assert result and path.read_bytes() == b"old"
    assert getattr(bcf, method)(*opts, "--output=" + str(path), "--", source,
                                catch_stdout=False, native_only=True) is None
    assert path.read_bytes() == result.encode()


def test_query_auto_newline_and_rendering(source):
    args = ("-f", r"%POS\t%QUAL\t%INFO/VAL\t%INFO/TAG[\t%SAMPLE=%GT:%DP]", source)
    assert bcf.query(*args, native_only=True) == (
        "1\t31.3457\t1\tone%3Btwo\tS=0|1:2\tT=./.:.\n"
        "2\t.\t.\t.\tS=0/1:1\tT=1/2:3\n"
    )
    assert bcf.query("-N", "-f%POS", source) == "12"
    assert bcf.query("--format=%POS", source) == "1\n2\n"


def test_stdout_paths(source, capfd):
    assert bcf.view("-H", source, catch_stdout=False, native_only=True) is None
    assert capfd.readouterr().out.startswith("c\t1")
    assert bcf.query("-f", "%POS", source, catch_stdout=None, native_only=True) is None
    assert capfd.readouterr().out == "1\n2\n"
    assert bcf.query("-l", source, catch_stdout=False, native_only=True) is None
    assert capfd.readouterr().out == ""


@pytest.mark.parametrize("kind", ["vcf.gz", "bcf"])
def test_explicit_index_and_alias_protection(source, tmp_path, kind):
    out = str(tmp_path / ("typed." + kind))
    bcf.view("--no-version", "-o", out, source, catch_stdout=False, native_only=True)
    previous = Path(out).read_bytes()
    target = str(tmp_path / "custom.csi")
    bcf.index("-o", target, out, native_only=True)
    with gzip.open(target, "rb") as f:
        assert f.read(4) == b"CSI\x01"
    with pysam.VariantFile(out, index_filename=target) as reader:
        assert [x.pos for x in reader.fetch("c", 1, 2)] == [2]
    with pytest.raises(pysam.SamtoolsError):
        bcf.index("-f", "-o", out, out, native_only=True)
    with pytest.raises(pysam.SamtoolsError):
        bcf.view("-H", out, save_stdout=out, native_only=True)
    assert Path(out).read_bytes() == previous


def test_doctor_reflects_policy_and_explicit_programs_without_paths(monkeypatch, capsys, tmp_path):
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr("platform.machine", lambda: pytest.fail("may launch cmd.exe"))
    monkeypatch.setattr(subprocess, "Popen", lambda *a, **k: pytest.fail("external program started"))
    monkeypatch.setenv("RUBAM_BCFTOOLS", sys.executable)
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "1")
    assert main(["doctor"]) == 0
    text = capsys.readouterr().out
    data = json.loads(text)
    assert data["native_only"]
    assert data["executables"]["bcftools"] and not data["executables"]["samtools"]
    assert set(data["native_commands"]["bcftools"]) == {"index", "query", "view"}
    assert "depth" in data["native_commands"]["samtools"]
    assert "no-version" in text
    assert sys.executable not in text and str(tmp_path) not in text


def test_global_policy_blocks_subprocess_wrappers_before_open(monkeypatch, tmp_path):
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "1")
    monkeypatch.setattr(subprocess, "Popen", lambda *a, **k: pytest.fail("external program started"))
    target = tmp_path / "x.gz"
    for func, args in [(rubam.bcftools, ("query",)), (rubam.samtools, ("depth",)),
                       (rubam.tabix_compress, ("x", str(target))), (rubam.tabix_index, ("x",))]:
        with pytest.raises(NotImplementedError, match="RUBAM_NATIVE_ONLY"):
            func(*args)
    assert not target.exists()


def test_policy_does_not_silently_accept_misspellings(monkeypatch, source):
    with pytest.raises(TypeError, match="native_only"):
        bcf.view("-H", source, native_only="no")
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "treu")
    with pytest.raises(ValueError, match="RUBAM_NATIVE_ONLY"):
        bcf.view("-H", source)


def test_strict_samtools_refusal_has_no_output(tmp_path, monkeypatch):
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "1")
    monkeypatch.setattr(_commands, "_program", lambda *a: pytest.fail("unexpected program"))
    assert int(pysam.view("-c", BAM)) > 0
    target = tmp_path / "old"
    target.write_bytes(b"old")
    with pytest.raises(pysam.SamtoolsError, match="markdup"):
        pysam.markdup(BAM, "-", save_stdout=target)
    with pytest.raises(pysam.SamtoolsError, match="--input-fmt-option"):
        pysam.depth("-o", str(target), "--input-fmt-option", "required_fields=1", BAM)
    assert target.read_bytes() == b"old"
    ref = tmp_path / "tiny.fa"
    ref.write_bytes(b">ctg\nAAA\n")
    with pytest.raises(pysam.SamtoolsError, match="native_only"):
        pysam.view("-T", str(ref), "-o", str(tmp_path / "x.fastq"), BAM, catch_stdout=False)
    assert not Path(str(ref) + ".fai").exists()


@pytest.mark.parametrize("kind", ["vcf", "vcf.gz", "bcf"])
def test_fields_status_and_headers_against_pysam(source, kind, tmp_path):
    real = pytest.importorskip("pysam")
    if real.__version__ != pysam.__version__:
        pytest.skip("reference pysam version does not match")
    pytest.importorskip("pysam.bcftools")
    from pysam.libcutils import _pysam_dispatch as reference
    if kind != "vcf":
        dest = str(tmp_path / ("real." + kind))
        with real.VariantFile(source) as src, real.VariantFile(
                dest, "wb" if kind == "bcf" else "wz", header=src.header) as out:
            for record in src:
                out.write(record)
        source = dest
    for cmd, args in [
        ("view", ["-H"]),
        ("view", ["--no-version", "-h"]),
        ("view", ["--no-version"]),
        ("query", ["-f", r"%CHROM:%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%END\n"]),
        ("query", ["-f", r"%INFO/DP\t%INFO/VAL\t%INFO/TAG\t%INFO/AF[\t%SAMPLE=%GT:%DP]"]),
        ("query", ["-f", "%POS", "-N"]),
        ("query", ["-f", "%REF/%ALT %INFO/DP/100 %INFO/DP µ"]),
        ("query", []),
    ]:
        argv = [*args, source]
        expected = reference("bcftools", cmd, argv.copy())
        actual = _pysam_dispatch("bcftools", cmd, argv, native_only=True)
        assert actual == expected, (cmd, args)

    # bcftools uses isalnum() on individual bytes. Some macOS locales
    # consume the UTF-8 bytes of µ as part of the INFO key. Compare the
    # same unseparated suffix against the ASCII grammar in the C locale,
    # then exercise rubam under the host locale. Restore it even on error.
    argv = ["-f", "%REF/%ALT %INFO/DP/100 %INFO/DPµ", source]
    previous = locale.setlocale(locale.LC_CTYPE)
    try:
        locale.setlocale(locale.LC_CTYPE, "C")
        status, errors, output = reference("bcftools", "query", argv.copy())
    finally:
        locale.setlocale(locale.LC_CTYPE, previous)
    # pysam can return bytes when the C locale cannot decode UTF-8.
    if isinstance(output, bytes):
        output = output.decode("utf-8")
    assert (status, errors, output) == (0, "", "A/G 2/100 2µ\nA/G,T 4/100 4µ\n")
    assert _pysam_dispatch("bcftools", "query", argv, native_only=True) == (status, errors, output)


def test_save_stdout_failure_propagates(tmp_path):
    with pytest.raises(OSError):
        pysam.flagstat(BAM, save_stdout=tmp_path / "absent" / "out", native_only=True)


def test_invalid_policy_is_diagnosed_without_echo(monkeypatch, capsys):
    monkeypatch.setenv("RUBAM_NATIVE_ONLY", "sensitive_value")
    assert main(["doctor"]) == 1
    text = capsys.readouterr().out
    assert "sensitive_value" not in text
    assert "RUBAM_NATIVE_ONLY" in json.loads(text)["configuration_error"]


def test_index_replaces_an_older_sidecar(source):
    src = source + ".gz"
    pysam.tabix_compress(source, src)
    index = Path(src + ".csi")
    index.write_bytes(b"old index")
    earlier = Path(src).stat().st_mtime - 60
    os.utime(index, (earlier, earlier))
    assert bcf.index(src, native_only=True) == ""
    with gzip.open(index, "rb") as file:
        assert file.read(4) == b"CSI\x01"


def test_cut_bgzf_does_not_publish_a_partial_result(source, tmp_path):
    src = source + ".gz"
    pysam.tabix_compress(source, src)
    path = Path(src)
    path.write_bytes(path.read_bytes()[:-28])
    target = tmp_path / "keep"
    target.write_bytes(b"old")
    with pytest.raises(pysam.SamtoolsError, match="truncated"):
        bcf.index(src, native_only=True)
    assert not Path(src + ".csi").exists()
    for cmd, args, expected in [("query", ["-f", "%POS"], -1), ("view", ["-H"], 6)]:
        code, err, out = _pysam_dispatch("bcftools", cmd, args + [src],
                                          native_only=True, save_stdout=str(target))
        assert code == expected and "truncated" in err and out is None
        assert target.read_bytes() == b"old"
    assert bcf.view("-h", "--no-version", src, native_only=True).startswith("##fileformat=")


def test_query_gzip_and_unnamed_input(tmp_path):
    data = (HEADER + ROWS).encode()
    src = tmp_path / "unnamed"
    for payload in (gzip.compress(data), data):
        src.write_bytes(payload)
        assert bcf.query("-f", r"%CHROM\n%POS", str(src), native_only=True) == "c\n1c\n2"


@pytest.mark.parametrize("suffix", ["vcf", "vcf.gz", "vcf.bgz", "bcf"])
def test_output_suffix_controls_format(tmp_path, source, suffix):
    out = str(tmp_path / ("typed." + suffix))
    option = "-Oz" if suffix == "vcf" else "-Ov"
    bcf.view("--no-version", option, "-o", out, source, catch_stdout=False, native_only=True)
    data = Path(out).read_bytes()
    if suffix != "vcf":
        data = gzip.decompress(data)
    assert data.startswith(b"BCF\x02\x02" if suffix == "bcf" else b"##fileformat=")
    assert bcf.query("-f", "%POS", out, native_only=True) == "1\n2\n"


@pytest.mark.parametrize("flag", ["-lN", "-Nl", "-l", "--list-samples"])
def test_query_list_sample_capture(source, flag):
    assert bcf.query(flag, source, native_only=True) == "S\nT\n"
    assert bcf.query("-f", "-l", source, native_only=True) == "-l\n-l\n"


def test_slash_and_unicode_are_literal_separators(source):
    assert bcf.query("-f", "%REF/%ALT %INFO/DP/100 %INFO/DPµ", source,
                     native_only=True) == "A/G 2/100 2µ\nA/G,T 4/100 4µ\n"


@pytest.mark.parametrize("as_bcf", [False, True])
def test_query_empty_format_and_reserved_sample_key(tmp_path, as_bcf):
    path = tmp_path / "fields.vcf"
    header = HEADER.replace(
        "#CHROM",
        '##FORMAT=<ID=END,Number=1,Type=Integer,Description="end">\n'
        '##FORMAT=<ID=TXT,Number=1,Type=String,Description="text">\n#CHROM',
    )
    path.write_bytes((header + (
        "c\t10\t.\tAAA\tG\t.\tPASS\tTAG=\tGT:TXT\t0/1:\t0/1:x\n"
        "c\t20\t.\tC\tT\t.\tPASS\tVAL\tGT:TXT:END\t1/1::26\t./.:a:30\n"
    )).encode())
    src = str(path)
    if as_bcf:
        src = str(path.with_suffix(".bcf"))
        bcf.view("--no-version", "-Ob", "-o", src, str(path),
                 native_only=True, catch_stdout=False)
    assert "\x00" not in bcf.view("-H", src, native_only=True)
    for fmt, expected in [
        (r"[%SAMPLE=%TXT\t]\n", "T=x\t\nT=a\t\n"),
        (r"[%SAMPLE=%END\n]", "S=.\nT=.\nS=26\nT=30\n"),
        (r"%INFO/VAL\t%INFO/TAG\n", ".\t1\n1\t.\n"),
    ]:
        assert bcf.query("-f", fmt, src, native_only=True) == expected


def test_silent_command_redirect_and_alias_protection(source, tmp_path):
    saved = tmp_path / "saved.txt"
    saved.write_bytes(b"old")
    src = source + ".gz"
    pysam.tabix_compress(source, src)
    original = Path(src).read_bytes()
    bcf.index(src, save_stdout=saved, native_only=True)
    assert saved.read_bytes() == b""
    bcf.index("-f", src, save_stdout=src, native_only=True)
    assert Path(src).read_bytes() == original
    target = src + ".csi"
    bcf.index("-f", src, save_stdout=target, native_only=True)
    assert gzip.decompress(Path(target).read_bytes()).startswith(b"CSI\x01")
    saved.unlink()
    out = str(tmp_path / "query.txt")
    bcf.query("-f", "%POS", "-o", out, src, save_stdout=saved, native_only=True)
    assert saved.read_bytes() == b"" and Path(out).read_bytes() == b"1\n2\n"
    saved.write_bytes(b"stale")
    pysam.index("-o", str(tmp_path / "saved.bai"), BAM, save_stdout=saved, native_only=True)
    assert saved.read_bytes() == b""


@pytest.mark.parametrize("suffix, option, sidecar", [
    ("vcf.gz", "-c", ".csi"),
    ("vcf.gz", "-t", ".tbi"),
    ("bcf", "-c", ".csi"),
])
def test_exchange_indexes_with_pysam(tmp_path, suffix, option, sidecar):
    real = pytest.importorskip("pysam")
    if real.__version__ != pysam.__version__:
        pytest.skip("reference pysam version does not match")
    pytest.importorskip("pysam.bcftools")
    from pysam.libcutils import _pysam_dispatch as reference

    plain = tmp_path / "source.vcf"
    with plain.open("w", encoding="ascii", newline="\n") as out:
        out.write("##fileformat=VCFv4.3\n##contig=<ID=c,length=1000000>\n"
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(1, 100001, 5):
            out.write(f"c\t{i}\ta{i}\tA\tG\t.\tPASS\t.\n")
    src = str(tmp_path / ("records." + suffix))
    idx = src + sidecar
    bcf.view("--no-version", "-o", src, str(plain), catch_stdout=False, native_only=True)
    bcf.index(option, src, native_only=True)

    def verify(module):
        with module.VariantFile(src, index_filename=idx) as reader:
            # Exercise an index bin boundary and the last record.
            assert [v.pos for v in reader.fetch("c", 65531, 65550)] == [65536, 65541, 65546]
            assert [v.pos for v in reader.fetch("c", 99994, 100000)] == [99996]

    verify(real)
    expected = reference("bcftools", "index", [option, src])
    assert expected[0] == 1
    assert _pysam_dispatch("bcftools", "index", [option, src], native_only=True) == expected
    Path(idx).unlink()
    assert reference("bcftools", "index", [option, src])[0] == 0
    verify(pysam)
