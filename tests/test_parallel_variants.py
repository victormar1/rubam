"""Parallel decoding must preserve file order, cursor position and projections."""
from pathlib import Path
import gzip
import subprocess
import sys
import pytest
import rubam

VCF = str(Path(__file__).parent / "data" / "validation_3sample_100rec.vcf.gz")


def rows(f):
    return [(r.contig, r.pos, r.ref, r.alts, r.qual, r.info,
             [(name, r.samples[name]["GT"]) for name in r.samples]) for r in f]


@pytest.mark.parametrize("mode,index", [("w", None), ("wz", False), ("wz", True), ("wb", True)])
@pytest.mark.parametrize("subset", [None, [], [1]])
def test_file_order_and_cursor(tmp_path, mode, index, subset):
    path = str(tmp_path / {"w": "x.vcf", "wz": "x.vcf.gz", "wb": "x.bcf"}[mode])
    with rubam.VariantFile(VCF) as src:
        with rubam.VariantFile(path, mode, header=src.header) as dest:
            for r in src:
                dest.write(r)
    if index is not None:
        rubam.tools.bcftools.index(path, csi=index)
    with rubam.VariantFile(path) as a, rubam.VariantFile(path, threads=3) as b:
        if subset is not None:
            names = [a.header.samples[i] for i in subset]
            a.subset_samples(names)
            b.subset_samples(names)
        expected = rows(a)
        assert len(expected) == 100
        assert rows(b) == expected
        assert not list(b)
        b.reset()
        it = iter(b)
        for _ in range(31):
            next(it)
        pos = b.tell()
        assert rows(b) == expected[31:]
        b.seek(pos)
        assert rows(b) == expected[31:]
        with b.copy() as c:
            assert c.threads == 3 and rows(c) == expected


def test_parallel_iteration_early_close_and_errors(tmp_path):
    for _ in range(8):
        with rubam.VariantFile.open(VCF, threads=2, drop_samples=True) as f:
            assert not list(next(iter(f)).samples)
    for n in (0, 65):
        with pytest.raises(ValueError):
            rubam.VariantFile(VCF, threads=n)
    path = tmp_path / "broken.vcf"
    path.write_text("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\tbad\t.\tA\tC\t.\tPASS\t.\n")
    with rubam.VariantFile(str(path), threads=2) as f, pytest.raises(OSError):
        list(f)


def test_multi_block_shards_and_live_iterators(tmp_path):
    # Physical contig order differs from declarations. Equal POS values and
    # large multi-block groups must remain in input order without duplicates.
    text = tmp_path / "source.vcf"
    text.write_text("##fileformat=VCFv4.3\n"
                    + "".join(f"##contig=<ID={name},length=5000>\n" for name in "ABCD")
                    + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    + "".join(f"{c}\t{i//2+1}\tid{i}\tA\tG\t.\tPASS\t.\n"
                              for c in "DACB" for i in range(3100)))
    path = str(tmp_path / "test.vcf.gz")
    with rubam.VariantFile(str(text)) as src:
        with rubam.VariantFile(path, "wz", header=src.header) as dest:
            for r in src:
                dest.write(r)
    rubam.tools.bcftools.index(path)
    with rubam.VariantFile(path, threads=2) as f:
        assert [(r.contig, r.id) for r in f] == [
            (c, f"id{i}") for c in "DACB" for i in range(3100)]
        f.reset()
        it = iter(f)
        next(it)
    with pytest.raises(ValueError, match="closed"):
        next(it)


@pytest.mark.parametrize("ext", [".tbi", ".csi"])
def test_unreadable_optional_index_does_not_break_stream(tmp_path, ext):
    import shutil
    path = str(tmp_path / "input.vcf.gz")
    shutil.copyfile(VCF, path)
    Path(path + ext).write_bytes(b"short")
    with rubam.VariantFile(path, threads=3) as f, rubam.VariantFile(path) as oracle:
        assert rows(f) == rows(oracle)
        with pytest.raises(OSError):
            list(f.fetch("chr1", 0, 1000000))


def test_repeated_typed_records_remain_independent(tmp_path):
    text = tmp_path / "long.vcf"
    text.write_text("##fileformat=VCFv4.3\n"
                    "##contig=<ID=A,length=5000>\n##contig=<ID=B,length=5000>\n"
                    '##INFO=<ID=X,Number=1,Type=Integer,Description="value">\n'
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfirst\tsecond\n"
                    + "".join(f"{c}\t{i}\t.\tA\tG\t.\tPASS\t{info}\tGT\t0/0\t1/1\n"
                              for c in "AB" for i in range(1, 2001)
                              for info in (f"X={i}" if i % 2 else ".",)))
    path = str(tmp_path / "long.vcf.gz")
    with rubam.VariantFile(str(text)) as src:
        with rubam.VariantFile(path, "wz", header=src.header) as dst:
            for r in src:
                dst.write(r)
    rubam.tools.bcftools.index(path)
    with rubam.VariantFile(path, threads=2) as f:
        keep = []
        for r in f:
            assert r.info == ({"X": r.pos} if r.pos % 2 else {})
            if r.pos == 1:
                keep.append(r)
            else:
                r.set_info("X", -1)
    assert [(r.contig, r.pos, r.info) for r in keep] == [("A", 1, {"X": 1}), ("B", 1, {"X": 1})]
    with rubam.VariantFile(path, threads=2) as f:
        f.subset_samples(["second"])
        for r in f:
            assert list(r.samples) == ["second"]
            assert r.samples["second"]["GT"] == (1, 1)
            assert not r.info


@pytest.mark.skipif(sys.platform != "linux", reason="Linux fork regression")
@pytest.mark.parametrize("mode,index", [("w", False), ("wb", False), ("wb", True)])
def test_fork_rejects_inherited_stream_and_preserves_parent(tmp_path, mode, index):
    path = str(tmp_path / ("fork.bcf" if mode == "wb" else "fork.vcf"))
    with rubam.VariantFile(VCF) as f, rubam.VariantFile(path, mode, header=f.header) as out:
        for record in f:
            for _ in range(50):
                out.write(record)
    if index:
        rubam.tools.bcftools.index(path, csi=True)
    # Isolate fork from pytest and time out both sides even on a native stall.
    subprocess.run([sys.executable, "-c", """
import os, signal, sys
import rubam
with rubam.VariantFile(sys.argv[1], threads=4) as f:
    it = iter(f)
    kept = next(it)
    pid = os.fork()
    if pid == 0:
        signal.alarm(5)
        for op in (lambda: next(it), lambda: iter(f), f.reset, lambda: f.seek(0), f.tell):
            try:
                op()
            except OSError as exc:
                if "fork" not in str(exc):
                    os._exit(2)
            else:
                os._exit(3)
        del kept
        f.close()
        os._exit(0)
    assert os.waitpid(pid, 0)[1] == 0
    assert sum(1 for _ in it) == 4999
""", path], check=True, timeout=20)


def test_wide_samples_and_records_retained_on_early_close(tmp_path):
    p = tmp_path / "wide.vcf"
    names = ["S%d" % i for i in range(2100)]
    p.write_text('##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
                 '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
                 + "\t".join(names) + "\n"
                 + "".join("c\t%d\t.\tA\tG\t.\tPASS\t.\tGT" % i + "\t0/1" * len(names)
                           + "\n" for i in range(1, 13)))
    for threads in (1, 4):
        with rubam.VariantFile(str(p), threads=threads) as f:
            assert [r.pos for r in f] == list(range(1, 13))
            f.reset()
            it = iter(f)
            kept = [next(it) for _ in range(3)]
        assert [r.samples[names[-1]]["GT"] for r in kept] == [(0, 1)] * 3


def _make_short_bcf(tmp_path):
    p = tmp_path / "variants.bcf"
    text = tmp_path / "variants.vcf"
    text.write_text("##fileformat=VCFv4.3\n"
                    "##contig=<ID=A,length=100>\n##contig=<ID=B,length=100>\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    + "".join(f"{c}\t{i}\t.\tA\tG\t.\tPASS\t.\n"
                              for c in "AB" for i in range(1, 9)))
    with rubam.VariantFile(str(text)) as src, rubam.VariantFile(str(p), "wb", header=src.header) as w:
        for record in src:
            w.write(record)
    return p


@pytest.mark.parametrize("indexed", [False, True])
def test_bcf_partial_block_keeps_records_before_error(tmp_path, indexed):
    p = _make_short_bcf(tmp_path)
    if indexed:
        rubam.tools.bcftools.index(str(p), csi=True)
    # The compressed envelope is complete. Only the last binary record is cut.
    payload = gzip.decompress(p.read_bytes())
    with rubam.BGZFile(p, "wb") as dst:
        dst.write(payload[:-3])
    for threads in (1, 4):
        with rubam.VariantFile(str(p), threads=threads) as f:
            it = iter(f)
            actual = [(r.contig, r.pos) for r in (next(it) for _ in range(15))]
            assert actual == [(c, i) for c in "AB" for i in range(1, 9)][:-1]
            pos = f.tell()
            with pytest.raises(OSError):
                next(it)
            assert f.tell() == pos
            with pytest.raises(OSError, match="reset"):
                list(it)
            with pytest.raises(OSError, match="seek"):
                list(f)
            f.reset()
            assert next(it).pos == 1


def test_bcf_without_eof_never_publishes_output(tmp_path):
    p = _make_short_bcf(tmp_path)
    p.write_bytes(p.read_bytes()[:-28])
    out = tmp_path / "converted.vcf"
    with pytest.raises(OSError, match="EOF"):
        rubam.VariantFile(str(p))
    with pytest.raises(OSError, match="EOF"):
        rubam.tools.bcftools.index(str(p), csi=True)
    with pytest.raises(OSError, match="EOF"):
        rubam.tools.bcftools.view(str(p), output=str(out))
    assert not out.exists() and not Path(str(p) + ".csi").exists()



def test_uppercase_bcf_index_and_view(tmp_path):
    p = _make_short_bcf(tmp_path).rename(tmp_path / "UPPER.BCF")
    rubam.tools.bcftools.index(str(p), csi=True)
    with rubam.VariantFile(str(p), threads=4) as f:
        assert len(list(f.fetch("B", 0, 8))) == 8
        f.seek(f.tell())
        assert len(list(f)) == 16
    assert f.compression == "BGZF"
    out = tmp_path / "upper.vcf"
    rubam.tools.bcftools.view(str(p), output=str(out))
    with rubam.VariantFile(str(out)) as f:
        assert len(list(f)) == 16


@pytest.mark.skipif(sys.platform != "linux", reason="Linux fork regression")
def test_fork_from_another_thread_during_decode(tmp_path):
    path = str(tmp_path / "busy.bcf")
    with rubam.VariantFile(str(_make_short_bcf(tmp_path))) as src, \
            rubam.VariantFile(path, "wb", header=src.header) as dst:
        for record in src:
            for _ in range(1024):
                dst.write(record)
    rubam.tools.bcftools.index(path, csi=True)
    subprocess.run([sys.executable, "-c", """
import os, signal, sys, threading
import rubam
ready = threading.Event()
result = []
def read():
    global f, it
    f = rubam.VariantFile(sys.argv[1], threads=4)
    it = iter(f)
    next(it)
    ready.set()
    result.append(sum(1 for _ in it))

worker = threading.Thread(target=read)
worker.start()
assert ready.wait(5)
pid = os.fork()
if pid == 0:
    signal.alarm(5)
    for op in (lambda: next(it), f.tell, f.reset, lambda: iter(f)):
        try:
            op()
        except OSError as exc:
            assert "fork" in str(exc)
        else:
            os._exit(3)
    try:
        f.close()
    except OSError as exc:
        assert "fork" in str(exc)
    os._exit(0)
assert os.waitpid(pid, 0)[1] == 0
worker.join()
assert result == [16383]
f.close()
""", path], check=True, timeout=20)


def test_bcf_shards_do_not_reopen_a_replacement(tmp_path):
    """The reopened file can have exactly the same header and valid offsets."""
    p = _make_short_bcf(tmp_path)
    rubam.tools.bcftools.index(str(p), csi=True)
    other = tmp_path / "replacement.bcf"
    with rubam.VariantFile(str(p), threads=4) as f:
        # Keep record lengths identical, but change the positions.
        with rubam.VariantFile(str(p)) as src, rubam.VariantFile(str(other), "wb", header=src.header) as out:
            for r in src:
                r.set_position(r.pos + 10)
                out.write(r)
        try:
            other.replace(p)
        except PermissionError:
            pytest.skip("platform locks open readers")
        mark = f.tell()
        with pytest.raises(OSError, match="changed"):
            next(iter(f))
        assert f.tell() == mark
        with pytest.raises(OSError):
            list(f)


@pytest.mark.parametrize("inside_record", [False, True])
def test_bcf_contig_boundary_at_end_of_bgzf_block(tmp_path, inside_record):
    """A CSI can name the same boundary by the end of the preceding block."""
    p = _make_short_bcf(tmp_path)
    with rubam.VariantFile(str(p)) as f:
        it = iter(f)
        for _ in range(8):
            assert next(it).contig == "A"
        split = f.tell()
    raw = gzip.decompress(p.read_bytes())
    assert 0 < split < len(raw) < 65536
    with rubam.BGZFile(p, "wb") as out:
        out.write(raw[:split])
        out.flush()
        out.write(raw[split:])
    with rubam.VariantFile(str(p)) as f:
        it = iter(f)
        for _ in range(8):
            next(it)
        canonical = f.tell()
        assert canonical > split and canonical & 0xffff == 0
    rubam.tools.bcftools.index(str(p), csi=True)
    index = Path(str(p) + ".csi")
    payload = gzip.decompress(index.read_bytes())
    encoded = canonical.to_bytes(8, "little")
    assert encoded in payload
    with rubam.BGZFile(index, "wb") as out:
        boundary = split - 1 if inside_record else split
        out.write(payload.replace(encoded, boundary.to_bytes(8, "little")))
    with rubam.VariantFile(str(p), threads=4) as f:
        it = iter(f)
        for pos in range(1, 8):
            r = next(it)
            assert (r.contig, r.pos) == ("A", pos)
        if inside_record:
            mark = f.tell()
            with pytest.raises(OSError, match="record boundary"):
                next(it)
            assert f.tell() == mark
            return
        assert next(it).pos == 8
        assert f.tell() == canonical
        assert [(r.contig, r.pos) for r in it] == [("B", i) for i in range(1, 9)]
        f.seek(canonical)
        assert next(it).contig == "B"


@pytest.mark.parametrize("empty_blocks,skip", [(1, 1), (2, 2), (2, 1)])
def test_bcf_contig_after_empty_bgzf_blocks(tmp_path, empty_blocks, skip):
    """A concatenated BCF can index the next data block after empty blocks."""
    p = _make_short_bcf(tmp_path)
    with rubam.VariantFile(str(p)) as f:
        it = iter(f)
        for _ in range(8):
            next(it)
        split = f.tell()
    raw = gzip.decompress(p.read_bytes())
    assert 0 < split < len(raw) < 65536
    with rubam.BGZFile(p, "wb") as out:
        out.write(raw[:split])
        out.flush()
        out.write(raw[split:])
    data = p.read_bytes()
    boundary = int.from_bytes(data[16:18], "little") + 1
    assert gzip.decompress(data[:boundary]) == raw[:split]
    empty = data[-28:]
    assert gzip.decompress(empty) == b""
    p.write_bytes(data[:boundary] + empty * empty_blocks + data[boundary:])
    rubam.tools.bcftools.index(str(p), csi=True)
    index = Path(str(p) + ".csi")
    payload = gzip.decompress(index.read_bytes())
    # The CSI can point inside the gap or directly to the next data block.
    after = boundary + len(empty) * skip
    offset = (after << 16).to_bytes(8, "little")
    payload = payload.replace((boundary << 16).to_bytes(8, "little"), offset)
    assert offset in payload
    with rubam.BGZFile(index, "wb") as out:
        out.write(payload)
    for threads in (1, 4):
        with rubam.VariantFile(str(p), threads=threads) as f:
            it = iter(f)
            assert [(r.contig, r.pos) for r in (next(it) for _ in range(8))] == [
                ("A", i) for i in range(1, 9)
            ]
            mark = f.tell()
            assert mark == boundary << 16
            assert [(r.contig, r.pos) for r in it] == [("B", i) for i in range(1, 9)]
            f.seek(mark)
            assert next(iter(f)).contig == "B"
