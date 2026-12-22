"""Only synthetic VCF. Compare ordered rows, including missing values."""
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

import rubam

BASE = ('##fileformat=VCFv4.3\n##contig=<ID=c,length=9000>\n'
        '##INFO=<ID=X,Number=.,Type=String,Description="labels">\n')
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
GT = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
AF = '##FORMAT=<ID=AF,Number=1,Type=Float,Description="Fraction">\n'
ROW = "c\t1\t.\tA\tG\t40\tPASS\t."


@pytest.mark.parametrize("threads", [1, 4])
def test_gzip_members_and_uncompressed_offsets(tmp_path, threads):
    src = tmp_path / "input.vcf.gz"
    header = (BASE + COLUMNS + "\r\n").encode()
    records = "".join("c\t%d\t.\tA\tG\t.\tPASS\t.\r\n" % i for i in range(1, 1550)).encode()
    src.write_bytes(gzip.compress(header + records[:666]) + gzip.compress(records[666:]))
    Path(str(src) + ".tbi").write_bytes(b"stale")
    with rubam.VariantFile(str(src), threads=threads) as f:
        assert f.compression == "GZIP" and f.index_filename is None
        assert f.tell() == len(header)
        it = iter(f)
        assert [next(it).pos for _ in range(511)] == list(range(1, 512))
        offset = f.tell()
        assert [r.pos for r in f] == list(range(512, 1550))
        assert f.tell() == len(header) + len(records)
        f.seek(offset)
        assert next(iter(f)).pos == 512
        f.reset()
        assert next(iter(f)).pos == 1
        with pytest.raises(OSError, match="BGZF"):
            f.fetch("c", 0, 1)


def test_matching_definitions_and_legacy_cardinality(tmp_path):
    p = tmp_path / "legacy.vcf.gz"
    text = (BASE + '##INFO=<ID=X,Number=.,Type=String,Description="alternate label">\n'
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="length">\n'
            + GT + GT + COLUMNS + "\tFORMAT\ts\n"
            "c\t4\t.\tAT\tA\t30\tPASS\tSVLEN=-1;X=abc\tGT\t0/1\n")
    with rubam.BGZFile(str(p), "wb") as w:
        w.write(text.encode())
    rubam.tools.bcftools.index(str(p))
    with rubam.VariantFile(str(p), threads=3) as f:
        assert f.header_repairs == {"duplicate_definitions": 2, "info_svlen": 1}
        assert f.header.info["X"].description == "labels"
        assert f.header.info["SVLEN"].number == "."
        r = next(iter(f))
        assert tuple(r.info["SVLEN"]) == (-1,)
        assert list(f.fetch("c", 3, 4))[0].info == r.info
        assert r.samples["s"]["GT"] == (0, 1)
    out = tmp_path / "normalized.vcf.gz"
    assert rubam.repair_vcf(p, out) == {"records": 1, "duplicate_definitions": 2, "info_svlen": 1}
    assert gzip.open(out, "rb").read().count(b"##FORMAT=") == 1


def test_repair_keeps_missing_slots_and_allele_order(tmp_path):
    src, dst = tmp_path / "in.vcf", tmp_path / "out.vcf.gz"
    data = (BASE.replace("4.3", "4.2") + GT + AF + COLUMNS + "\tFORMAT\ts\tt\n"
            "c\t3\t.\tA\tG,T\t.\tPASS\tX=,abc,,\tGT:AF\t:0.1,0.2\t1|2:0.4,0.6\n"
            "c\t9\t.\tG\tC\t.\tPASS\tX=\tGT:AF\t0/1:0.5\t0/0:0\n").encode()
    src.write_bytes(data)
    with rubam.VariantFile(str(src)) as f, pytest.raises(OSError):
        list(f)
    assert rubam.repair_vcf(src, dst) == {
        "records": 2, "format_af": 1, "empty_info_items": 4, "empty_gt": 1,
    }
    assert src.read_bytes() == data
    assert gzip.open(dst, "rb").read() == (
        data.replace(b"AF,Number=1", b"AF,Number=.")
        .replace(b"X=,abc,,", b"X=.,abc,.,.")
        .replace(b"\t:0.1", b"\t.:0.1").replace(b"X=\t", b"X=.\t"))
    rubam.tools.bcftools.index(str(dst))
    with rubam.VariantFile(str(dst), threads=4) as f:
        r = next(iter(f))
        assert tuple(r.info["X"]) == (None, "abc", None, None)
        assert tuple(r.samples["s"]["AF"]) == pytest.approx((0.1, 0.2))
        assert r.samples["t"]["GT"] == (1, 2)
        assert r.samples["t"].phased
        assert next(f.fetch("c", 2, 3)).info == r.info
    copy = dst.read_bytes()
    with pytest.raises(FileExistsError):
        rubam.repair_vcf(src, dst)
    assert dst.read_bytes() == copy


@pytest.mark.parametrize("bad", [
    b"", b"bad", gzip.compress((BASE + COLUMNS + "\n" + ROW + "\n").encode())[:-4],
    (BASE + '##INFO=<ID=X,Number=1,Type=String,Description="conflict">\n' + COLUMNS + "\n").encode(),
    (BASE + COLUMNS + "\n" + ROW + "\n" + ROW.replace("\t1\t", "\tbad\t")).encode(),
    (BASE + GT + COLUMNS + "\tFORMAT\ts\n" + ROW + "\tGT\n").encode(),
    (BASE + GT + AF + COLUMNS + "\tFORMAT\ts\n" + ROW + "\tGT:AF\t0/0:abc\n").encode(),
])
def test_atomic_failure(tmp_path, bad):
    src, dst = tmp_path / "bad.vcf.gz", tmp_path / "out.vcf.gz"
    src.write_bytes(bad)
    with pytest.raises(OSError):
        rubam.repair_vcf(src, dst)
    assert src.read_bytes() == bad and list(tmp_path.iterdir()) == [src]
    with pytest.raises(FileExistsError):
        rubam.repair_vcf(src, src)


def test_legacy_metadata_requires_opt_in_and_does_not_change_sample_names(tmp_path):
    src, dst = tmp_path / "in.vcf", tmp_path / "out.vcf.gz"
    src.write_bytes((BASE + "##source=café\n" + COLUMNS + "\n" + ROW).encode("latin1"))
    with pytest.raises(OSError, match="UTF-8"):
        rubam.repair_vcf(src, dst)
    assert rubam.repair_vcf(src, dst, latin1_metadata=True) == {"records": 1, "latin1_metadata": 1}
    assert "café" in gzip.open(dst, "rt", encoding="utf-8").read()
    src.write_bytes((BASE + GT + COLUMNS + "\tFORMAT\té\n").encode("latin1"))
    with pytest.raises(OSError, match="UTF-8"):
        rubam.repair_vcf(src, tmp_path / "other.vcf.gz", latin1_metadata=True)


def test_missing_terminal_block_and_stale_index_are_rejected(tmp_path):
    src = tmp_path / "source.vcf.gz"
    dst = tmp_path / "repaired.vcf.gz"
    with rubam.BGZFile(str(src), "wb") as w:
        w.write((BASE + COLUMNS + "\n" + ROW + "\n").encode())
    raw = src.read_bytes()
    src.write_bytes(raw[:-28])
    with pytest.raises(OSError, match="EOF"):
        rubam.VariantFile(str(src))
    for csi in (False, True):
        with pytest.raises(OSError, match="EOF"):
            rubam.tools.bcftools.index(str(src), csi=csi)
    with pytest.raises(OSError, match="EOF"):
        rubam.tools.bcftools.view(str(src), output=str(dst))
    assert list(tmp_path.iterdir()) == [src]
    with pytest.raises(OSError, match="EOF"):
        rubam.repair_vcf(src, dst)
    src.write_bytes(raw)
    Path(str(dst) + ".csi").write_bytes(b"old index")
    with pytest.raises(FileExistsError):
        rubam.repair_vcf(src, dst)
    assert not dst.exists()


def test_ordered_parallel_error_and_long_line(tmp_path):
    src = tmp_path / "rows.vcf"
    long_row = ROW[:-1] + "X=" + "a" * 1050000
    src.write_bytes((BASE + COLUMNS + "\n" + (ROW + "\n") * 513 + long_row
                     + "\n" + ROW.replace("\t1\t", "\tbad\t") + "\n" + ROW).encode())
    with rubam.VariantFile(str(src), threads=4) as f:
        it = iter(f)
        assert all(next(it).pos == 1 for _ in range(513))
        assert len(next(it).info["X"][0]) == 1050000
        with pytest.raises(OSError):
            next(it)
        with pytest.raises(OSError, match="reset"):
            list(it)
        f.reset()
        assert next(iter(f)).pos == 1


def test_svlen_alone_and_tool_header_notice(tmp_path):
    # The native warning contains counts only, never paths or metadata.
    p, dest = tmp_path / "input.vcf", tmp_path / "view.vcf"
    extra = '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="private label">\n'
    p.write_text(BASE + extra + COLUMNS + "\n" + ROW + "\n")
    with rubam.VariantFile(str(p)) as f:
        assert f.header_repairs == {"info_svlen": 1}
        assert f.header.info["SVLEN"].number == "."
    notice = subprocess.run([
        sys.executable, "-c",
        "import rubam, sys; rubam.tools.bcftools.view(sys.argv[1], output=sys.argv[2])",
        str(p), str(dest),
    ], check=True, capture_output=True, text=True, timeout=30).stderr
    assert "info_svlen" in notice and "private label" not in notice and str(p) not in notice
    assert "ID=SVLEN,Number=." in dest.read_text()
    with rubam.VariantFile(str(dest)) as f:
        assert f.header_repairs == {}


def test_scalar_af_and_invalid_utf8_row(tmp_path):
    p, dest = tmp_path / "input.vcf", tmp_path / "output.vcf.gz"
    text = (BASE.replace("4.3", "4.2") + GT + AF + COLUMNS + "\tFORMAT\ts\n"
            + ROW + "\tGT:AF\t0/1:0.25\n")
    p.write_bytes(text.encode())
    assert rubam.repair_vcf(p, dest) == {"records": 1}
    assert AF in gzip.decompress(dest.read_bytes()).decode()
    for data in (text, BASE + COLUMNS + "\n" + ROW + "\n"):
        p.write_bytes(data.encode() + b"\xff\n")
        with pytest.raises(OSError, match="VCF row 2"):
            rubam.repair_vcf(p, tmp_path / "bad.vcf.gz", latin1_metadata=True)
        assert not (tmp_path / "bad.vcf.gz").exists()


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("kind", ["plain", "bgzf", "gzip"])
@pytest.mark.parametrize("blank", [False, True])
def test_read_error_and_cursor_contract(tmp_path, threads, kind, blank):
    p = tmp_path / ("fail.vcf" if kind == "plain" else "fail.vcf.gz")
    good = BASE + COLUMNS + "\n" + ROW + "\n"
    bad = ("" if blank else ROW.replace("\t1\t", "\tbad\t")) + "\n"
    text = (good + bad + ROW).replace("\n", "\r\n").encode()
    if kind == "bgzf":
        with rubam.BGZFile(p, "wb") as w:
            w.write(text)
    else:
        p.write_bytes(gzip.compress(text) if kind == "gzip" else text)
    with rubam.VariantFile(str(p), threads=threads) as f:
        it = iter(f)
        assert next(it).pos == 1
        with pytest.raises(OSError):
            next(it)
        assert f.tell() == len(good.replace("\n", "\r\n").encode())
        with pytest.raises(OSError, match="seek"):
            next(it)
        with pytest.raises(OSError, match="reset"):
            list(f)
        f.seek(f.tell())
        with pytest.raises(OSError):
            next(it)
        f.reset()
        assert next(it).pos == 1
        with pytest.raises(OSError):
            next(it)
        with pytest.raises(OSError, match="seek"):
            next(it)
        with pytest.raises(OSError, match="reset"):
            list(f)
        f.seek(f.tell())
        with pytest.raises(OSError):
            next(it)


@pytest.mark.skipif(sys.platform == "win32", reason="requires rename of an open file")
@pytest.mark.parametrize("threads", [1, 4])
def test_gzip_seek_keeps_original_file(tmp_path, threads):
    p = tmp_path / "input.vcf.gz"
    text = BASE + COLUMNS + "\n" + ROW + "\n"
    p.write_bytes(gzip.compress(text.encode()))
    with rubam.VariantFile(str(p), threads=threads) as f:
        assert next(iter(f)).pos == 1
        p.rename(tmp_path / "old.vcf.gz")
        p.write_bytes(gzip.compress(text.replace("\t1\t", "\t2\t").encode()))
        f.reset()
        assert next(iter(f)).pos == 1
    with rubam.VariantFile(str(p)) as f:
        assert next(iter(f)).pos == 2


@pytest.mark.parametrize("threads", [1, 4])
def test_truncated_gzip_member_keeps_valid_prefix(tmp_path, threads):
    p = tmp_path / "truncated.vcf.gz"
    prefix = (BASE + COLUMNS + "\n" + (ROW + "\n") * 513).encode()
    p.write_bytes(gzip.compress(prefix) + gzip.compress((ROW + "\n").encode())[:8])
    with rubam.VariantFile(str(p), threads=threads) as f:
        it = iter(f)
        assert all(next(it).pos == 1 for _ in range(513))
        assert f.tell() == len(prefix)
        with pytest.raises(OSError):
            next(it)
        assert f.tell() == len(prefix)


@pytest.mark.parametrize("threads", [1, 4])
def test_gzip_extra_before_bc_falls_back_to_sequential(tmp_path, threads):
    p = tmp_path / "extra.vcf.gz"
    text = (BASE + COLUMNS + "\n" + ROW + "\n").encode()
    with rubam.BGZFile(p, "wb") as w:
        w.write(text)
    raw = bytearray(p.read_bytes())
    # Add a second gzip subfield before BC and adjust XLEN and BSIZE.
    size = int.from_bytes(raw[16:18], "little")
    raw[10:12] = (12).to_bytes(2, "little")
    raw[16:18] = (size + 6).to_bytes(2, "little")
    raw[12:12] = b"XY\x02\x00ab"
    p.write_bytes(raw)
    assert gzip.decompress(raw) == text
    with rubam.VariantFile(str(p), threads=threads) as f:
        assert f.compression == "GZIP"
        assert [r.pos for r in f] == [1]
        f.reset()
        assert next(iter(f)).pos == 1
        with pytest.raises(OSError, match="BGZF"):
            f.fetch("c", 0, 1)
    p.write_bytes(raw[:-28])
    with pytest.raises(OSError, match="EOF"):
        rubam.VariantFile(str(p))


@pytest.mark.parametrize("threads", [1, 4])
def test_failed_seek_never_resumes_at_readahead(tmp_path, threads):
    p = tmp_path / "gzip.vcf"
    text = (BASE + COLUMNS + "\n" + (ROW + "\n") * 1200).encode()
    p.write_bytes(gzip.compress(text))
    with rubam.VariantFile(str(p), threads=threads) as f:
        assert f.compression == "GZIP"
        it = iter(f)
        next(it)
        pos = f.tell()
        with pytest.raises(OSError):
            f.seek(len(text) + 1)
        assert f.tell() == pos
        with pytest.raises(OSError, match="reset"):
            list(it)
        f.seek(pos)
        assert len(list(it)) == 1199


@pytest.mark.parametrize("kind", ["plain", "bgzf", "gzip"])
def test_compression_survives_close(tmp_path, kind):
    p = tmp_path / "input.vcf"
    data = (BASE + COLUMNS + "\n" + ROW + "\n").encode()
    if kind == "bgzf":
        with rubam.BGZFile(p, "wb") as w:
            w.write(data)
    else:
        p.write_bytes(gzip.compress(data) if kind == "gzip" else data)
    with rubam.VariantFile(str(p)) as f:
        assert next(iter(f)).pos == 1
    assert f.compression == {"plain": "NONE", "bgzf": "BGZF", "gzip": "GZIP"}[kind]
