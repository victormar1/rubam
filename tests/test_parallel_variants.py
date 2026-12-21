"""Parallel decoding must preserve file order, cursor position and projections."""
from pathlib import Path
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
