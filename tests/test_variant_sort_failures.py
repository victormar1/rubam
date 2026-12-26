"""Faults during external variant sorting must not replace the destination."""
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

import rubam
from rubam.tools import bcftools


def inputs(tmp_path, count=100):
    src = tmp_path / "source.vcf"
    out = tmp_path / "sorted.vcf"
    temp = tmp_path / "spills"
    temp.mkdir()
    with src.open("w", encoding="ascii", newline="\n") as f:
        f.write("##fileformat=VCFv4.3\n##contig=<ID=c,length=1000000>\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(count, 0, -1):
            f.write(f"c\t{i}\tr{i}\tA\tG\t.\tPASS\t.\n")
    out.write_bytes(b"keep")
    return src, out, temp


def unchanged(out, temp):
    assert out.read_bytes() == b"keep"
    assert not list(temp.iterdir())
    assert sorted(p.name for p in out.parent.iterdir()) == ["sorted.vcf", "source.vcf", "spills"]


@pytest.mark.skipif(sys.platform != "win32", reason="Windows delete sharing")
def test_locked_destination_never_falls_back_to_copy(tmp_path):
    src, out, temp = inputs(tmp_path)
    # A Python read handle allows writing but denies deleting or renaming.
    # A truncate-and-copy fallback could therefore destroy the old content.
    with out.open("rb") as held:
        with pytest.raises(OSError):
            bcftools.sort(str(src), str(out), memory_limit=128, temp_dir=temp)
        assert held.read() == b"keep"
    unchanged(out, temp)
    assert bcftools.sort(str(src), str(out), memory_limit=128, temp_dir=temp) == 100
    assert not list(temp.iterdir())


@pytest.mark.skipif(sys.platform != "linux", reason="POSIX file size limits")
@pytest.mark.parametrize("limit", [1, 1 << 20])
def test_full_file_during_merge_or_final_write(tmp_path, limit):
    # The per-file quota applies to this child only. Singleton runs fit,
    # their first 16-way merge and the final VCF both exceed the quota.
    src, out, temp = inputs(tmp_path)
    subprocess.run([sys.executable, "-B", "-c", """
import errno, resource, signal, sys
from rubam.tools import bcftools
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, (512, 512))
try:
    bcftools.sort(sys.argv[1], sys.argv[2], temp_dir=sys.argv[3], memory_limit=int(sys.argv[4]))
except OSError as e:
    assert e.errno == errno.EFBIG or 'os error 27' in str(e), repr(e)
else:
    raise AssertionError("file limit was ignored")
""", str(src), str(out), str(temp), str(limit)], check=True, timeout=20)
    unchanged(out, temp)


@pytest.mark.skipif(sys.platform != "linux", reason="POSIX interval timer")
def test_python_interrupt_after_a_spill(tmp_path):
    src, out, temp = inputs(tmp_path, 20000)
    subprocess.run([sys.executable, "-B", "-c", """
import os, signal, sys
from rubam.tools import bcftools
def interrupt(sig, frame):
    if os.listdir(sys.argv[3]):
        raise KeyboardInterrupt
signal.signal(signal.SIGALRM, interrupt)
signal.setitimer(signal.ITIMER_REAL, 0.005, 0.005)
try:
    bcftools.sort(sys.argv[1], sys.argv[2], memory_limit=2048, temp_dir=sys.argv[3])
except KeyboardInterrupt:
    pass
else:
    raise AssertionError("sort did not propagate the interrupt")
finally:
    signal.setitimer(signal.ITIMER_REAL, 0)
""", str(src), str(out), str(temp)], check=True, timeout=20)
    unchanged(out, temp)


@pytest.mark.skipif(sys.platform != "linux", reason="POSIX descriptor limits")
def test_merge_below_descriptor_limit(tmp_path):
    src, out, temp = inputs(tmp_path, 300)
    subprocess.run([sys.executable, "-B", "-c", """
import resource, sys
from rubam.tools import bcftools
soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
resource.setrlimit(resource.RLIMIT_NOFILE, (24, hard))
assert bcftools.sort(sys.argv[1], sys.argv[2], memory_limit=1, temp_dir=sys.argv[3]) == 300
""", str(src), str(out), str(temp)], check=True, timeout=20)
    assert not list(temp.iterdir())
    assert [int(r.split(b"\t")[1]) for r in out.read_bytes().splitlines()
            if not r.startswith(b"#")] == list(range(1, 301))


def test_hardlink_cannot_replace_the_input(tmp_path):
    src, out, temp = inputs(tmp_path)
    link = tmp_path / "alias.vcf"
    before = src.read_bytes()
    os.link(src, link)
    with pytest.raises(OSError):
        bcftools.sort(str(src), str(link), memory_limit=1, temp_dir=temp)
    assert os.path.samefile(link, src)
    assert src.read_bytes() == before
    assert not list(temp.iterdir())


@pytest.mark.skipif(sys.platform != "win32", reason="Windows interrupt while the GIL is released")
def test_windows_interrupt_during_spill(tmp_path):
    src, out, temp = inputs(tmp_path, 12000)
    subprocess.run([sys.executable, "-B", "-c", """
import _thread, os, sys, threading
from rubam.tools import bcftools
done = threading.Event()
def interrupt():
    while not done.wait(0.001):
        if os.listdir(sys.argv[3]):
            _thread.interrupt_main()
            return
worker = threading.Thread(target=interrupt, daemon=True)
worker.start()
try:
    bcftools.sort(sys.argv[1], sys.argv[2], memory_limit=2048, temp_dir=sys.argv[3])
except KeyboardInterrupt:
    pass
else:
    raise AssertionError("sort did not propagate the interrupt")
finally:
    done.set()
    worker.join(timeout=3)
""", str(src), str(out), str(temp)], check=True, timeout=30)
    unchanged(out, temp)


@pytest.mark.parametrize("kind", ["vcf", "vcf.gz", "bcf"])
def test_wide_record_buffer_release_preserves_the_next_record(tmp_path, kind):
    # Larger than the 2 MiB scratch buffer threshold, with another record
    # still buffered inside the same compressed input block.
    text = tmp_path / "input.vcf"
    header = ("##fileformat=VCFv4.3\n##contig=<ID=c,length=99>\n"
              '##INFO=<ID=X,Number=1,Type=String,Description="Text">\n'
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    wide = "A" * ((2 << 20) + 127)
    rows = ["c\t3\tfirst\tA\tC\t.\tPASS\tX=before\n",
            f"c\t3\twide\tA\tG\t.\tPASS\tX={wide}\n",
            "c\t3\tnext\tA\tT\t.\tPASS\tX=after\n",
            "c\t1\tend\tA\tG\t.\tPASS\tX=small\n"]
    text.write_bytes((header + "".join(rows)).encode())
    src = tmp_path / ("input." + kind)
    if src != text:
        bcftools.view(str(text), output=str(src))
    out = tmp_path / ("sorted." + kind)
    assert bcftools.sort(src, out, memory_limit=1024, temp_dir=tmp_path) == 4
    with rubam.VariantFile(str(out)) as f:
        assert [(r.id, r.info["X"]) for r in f] == [
            ("end", "small"), ("first", "before"), ("wide", wide), ("next", "after")
        ]


def test_bcf_needs_a_dictionary_even_after_spills(tmp_path):
    src, out, temp = inputs(tmp_path)
    with src.open("ab") as f:
        f.write(b"undeclared\t1\t.\tA\tG\t30\t.\t.\n")
    with pytest.raises(OSError):
        bcftools.sort(str(src), str(out), output_type="b", memory_limit=128, temp_dir=temp)
    unchanged(out, temp)


@pytest.mark.skipif(sys.platform != "linux", reason="Linux standard descriptors")
@pytest.mark.parametrize("redirect", [True, False])
def test_stdout_keeps_its_descriptor_and_offset(tmp_path, redirect):
    src, out, temp = inputs(tmp_path)
    script = """
import os, sys
from rubam.tools import bcftools
os.write(1, b'prefix\\n')
assert bcftools.sort(sys.argv[1], '/dev/stdout', memory_limit=1024, temp_dir=sys.argv[2]) == 100
os.write(1, b'suffix\\n')
"""
    args = [sys.executable, "-B", "-c", script, str(src), str(temp)]
    if redirect:
        with out.open("wb") as stream:
            subprocess.run(args, stdout=stream, timeout=20, check=True)
        data = out.read_bytes()
    else:
        data = subprocess.run(args, stdout=subprocess.PIPE, timeout=20, check=True).stdout
    assert data.startswith(b"prefix\n##fileformat=")
    assert data.endswith(b"\nsuffix\n")
    assert len([r for r in data.splitlines() if r.startswith(b"c\t")]) == 100
    assert not list(temp.iterdir())


def test_platform_null_device(tmp_path):
    src, out, temp = inputs(tmp_path)
    assert bcftools.sort(src, os.devnull, memory_limit=2048) == 100
    unchanged(out, temp)


@pytest.mark.skipif(os.name != "posix", reason="POSIX symlinks")
def test_relative_output_link_to_new_and_existing_file(tmp_path):
    src, out, temp = inputs(tmp_path)
    link = tmp_path / "link.vcf"
    real = tmp_path / "real.vcf"
    link.symlink_to(real.name)
    for _ in range(2):
        assert bcftools.sort(src, link, memory_limit=512, temp_dir=temp) == 100
        assert real.read_bytes().startswith(b"##fileformat=")
        assert link.is_symlink()
        assert not list(temp.iterdir())
        if _ == 0:
            real.chmod(0o600)
            if real.stat().st_mode & 0o077:
                pytest.skip("volume does not enforce Unix permissions")
    assert real.stat().st_mode & 0o077 == 0


def test_boolean_is_not_a_byte_budget(tmp_path):
    src, out, temp = inputs(tmp_path)
    with pytest.raises(TypeError):
        bcftools.sort(src, out, memory_limit=True)
    unchanged(out, temp)


@pytest.mark.skipif(sys.platform != "linux", reason="Linux named pipes")
def test_fifo_is_written_in_place(tmp_path):
    src, out, temp = inputs(tmp_path, count=12)
    fifo = tmp_path / "out.fifo"
    os.mkfifo(fifo)
    # Keep the entire output below PIPE_BUF so the child can finish before
    # the parent reads. A nonblocking reader and timeout bound failures.
    reader = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)
    try:
        subprocess.run([sys.executable, "-B", "-c", """
import sys
from rubam.tools import bcftools
assert bcftools.sort(sys.argv[1], sys.argv[2], memory_limit=1) == 12
""", str(src), str(fifo)], timeout=20, check=True)
        data = os.read(reader, 4096)
    finally:
        os.close(reader)
    assert fifo.is_fifo()
    assert [int(r.split(b"\t")[1]) for r in data.splitlines()
            if r.startswith(b"c\t")] == list(range(1, 13))
    assert not list(temp.iterdir())


@pytest.mark.parametrize("target", ["missing/out.vcf", "spills"])
def test_invalid_destination_precedes_parsing(tmp_path, target):
    src, out, temp = inputs(tmp_path)
    src.write_bytes(b"invalid")
    with pytest.raises(OSError) as exc:
        bcftools.sort(src, tmp_path / target, memory_limit=1, temp_dir=temp)
    # The same failure with a valid source confirms destination validation.
    src.write_bytes(b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with pytest.raises(OSError) as valid:
        bcftools.sort(src, tmp_path / target, memory_limit=1, temp_dir=temp)
    assert str(exc.value) == str(valid.value)
    unchanged(out, temp)


@pytest.mark.skipif(sys.platform != "linux", reason="Unix CLI signals")
@pytest.mark.parametrize("name", ["SIGINT", "SIGTERM", "SIGHUP"])
def test_cli_cancellation_during_spill(tmp_path, name):
    root = Path(__file__).resolve().parents[1]
    build = Path(os.environ.get("CARGO_TARGET_DIR", root / "target"))
    exe = Path(os.environ.get("RUBAM_BCFTOOLS_BIN", build / "release" / "rubam-bcftools"))
    if not exe.is_file():
        pytest.skip("set RUBAM_BCFTOOLS_BIN to test the native sort CLI")
    src, out, temp = inputs(tmp_path, count=20000)
    with subprocess.Popen([str(exe), "sort", str(src), "-m", "2K", "-T", str(temp),
                           "-o", str(out)], stderr=subprocess.PIPE) as proc:
        try:
            deadline = time.monotonic() + 10
            while not any(temp.iterdir()):
                assert proc.poll() is None, "sort finished before the first spill was observed"
                assert time.monotonic() < deadline, "timed out waiting for the first spill"
                time.sleep(0.001)
            proc.send_signal(getattr(signal, name))
            _, err = proc.communicate(timeout=10)
            assert proc.returncode == 130, err
            assert b"interrupted" in err
        finally:
            if proc.poll() is None:
                proc.kill()
    unchanged(out, temp)
