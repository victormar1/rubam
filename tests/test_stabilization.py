"""Regression cases for data integrity and file lifetime."""
import os
import shutil
from pathlib import Path

import pytest
import rubam
import rubam.tools

ROOT = Path(__file__).parent
BAM = str(ROOT / "fixtures" / "smoke.bam")
VCF = str(ROOT / "data" / "validation_3sample_100rec.vcf.gz")


def test_merge_refuses_mismatched_dictionary(tmp_path):
    other = str(ROOT / "data" / "harmos_compat.bam")
    dest = tmp_path / "out.bam"
    for old in (None, b"preserved"):
        if old:
            dest.write_bytes(old)
        with pytest.raises(OSError, match="dictionary"):
            rubam.tools.merge([other, BAM], str(dest))
        assert dest.read_bytes() == old if old else not dest.exists()


def test_merge_rejects_alias(tmp_path):
    src, alias = tmp_path / "a.bam", tmp_path / "b.bam"
    shutil.copyfile(BAM, src)
    os.link(src, alias)
    with pytest.raises(OSError, match="input"):
        rubam.tools.merge([str(src)], str(alias))
    assert src.read_bytes() == Path(BAM).read_bytes()


def test_truncated_merge_is_atomic(tmp_path):
    src, dest = tmp_path / "short.bam", tmp_path / "out.bam"
    src.write_bytes(Path(BAM).read_bytes()[:-28])
    dest.write_bytes(b"old")
    with pytest.raises(OSError):
        rubam.tools.merge([BAM, str(src)], str(dest))
    assert dest.read_bytes() == b"old"
    assert set(tmp_path.iterdir()) == {src, dest}


def test_omitted_end_differs_from_zero():
    with rubam.AlignmentFile(BAM, "rb") as f:
        assert len(list(f.fetch("chr1"))) == f.count("chr1") == 50
        assert list(f.fetch("chr1", 0, 0)) == []
        assert f.count("chr1", 0, 0) == 0
        assert list(f.fetch("chr1", f.lengths[0])) == []
        with pytest.raises(ValueError):
            f.fetch("unknown")


def test_adjacent_variant_windows():
    with rubam.VariantFile(VCF) as f:
        assert [r.position for r in f.fetch("chr1", 410789, 410790)] == [410790]
        assert list(f.fetch("chr1", 410790, 410791)) == []
        assert list(f.fetch("chr1", 0, 1)) == []
        assert [r.position for r in f.fetch_1based("chr1", 410790, 410790)] == [410790]
        with pytest.raises(ValueError):
            f.fetch_1based("chr1", 0, 1)


@pytest.mark.parametrize("kind", ["bam", "vcf"])
def test_closed_means_closed(kind):
    f = rubam.AlignmentFile(BAM, "rb") if kind == "bam" else rubam.VariantFile(VCF)
    f.close()
    f.close()
    calls = [lambda: iter(f), lambda: f.fetch("chr1", 0, 100), f.flush, f.reset]
    if kind == "bam":
        calls.extend([lambda: f.count("chr1"), lambda: f.pileup("chr1", 0, 10),
                      lambda: f.count_coverage("chr1", 0, 10)])
    for call in calls:
        with pytest.raises((ValueError, OSError), match="closed"):
            call()


@pytest.mark.skipif(not Path("/dev/full").exists(), reason="Linux full-device test")
@pytest.mark.parametrize("mode", ["w", "wz", "wb"])
def test_finalization_reports_io_error(mode):
    with rubam.VariantFile(VCF) as f, pytest.raises(OSError):
        with rubam.VariantFile("/dev/full", mode, header=f.header) as dest:
            dest.write(next(iter(f)))

def test_merge_refuses_undeclared_group(tmp_path):
    with pytest.raises(OSError, match="undeclared RG"):
        rubam.tools.merge([str(ROOT / "example.bam")], str(tmp_path / "out.bam"))


def test_variant_boundaries_and_deletion(tmp_path):
    source, dest = tmp_path / "x.vcf", tmp_path / "x.vcf.gz"
    source.write_bytes(b"""##fileformat=VCFv4.3
##contig=<ID=c,length=10>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
c\t1\t.\tA\tT\t.\tPASS\t.
c\t3\t.\tACG\tA\t.\tPASS\t.
c\t10\t.\tA\tT\t.\tPASS\t.
""")
    with rubam.VariantFile(str(source)) as f:
        with rubam.VariantFile(str(dest), "wz", header=f.header) as w:
            for r in f:
                w.write(r)
            w.flush()
            assert dest.stat().st_size
    from rubam.tools import bcftools
    bcftools.index(str(dest))
    with rubam.VariantFile(str(dest)) as f:
        for a, b, expected in [(0, 1, [1]), (4, 5, [3]), (5, 6, []), (9, 10, [10]),
                               (10, 11, []), (0, 0, [])]:
            assert [r.position for r in f.fetch("c", a, b)] == expected
        with pytest.raises(ValueError):
            f.fetch("c", 2, 1)


def test_md_deletion_insertion_and_refskip():
    with rubam.AlignmentFile(BAM, "rb") as f:
        rec = rubam.AlignedSegment.fromstring(
            "a\t0\tchr1\t2\t60\t1S2M1I1D2N1M\t*\t0\t0\tTACGT\tIIIII\tMD:Z:1G0^A1\tNM:i:3",
            f.header)
        assert rec.get_reference_sequence() == "AgAT"
        assert rec.get_aligned_pairs(with_seq=True) == [
            (0, None, None), (1, 1, "A"), (2, 2, "g"), (3, None, None),
            (None, 3, "A"), (None, 4, None), (None, 5, None), (4, 6, "T")]
        assert rec.get_aligned_pairs(matches_only=True, with_seq=True)[-1] == (4, 6, "T")
        rec.set_tag("MD", "17")
        with pytest.raises(ValueError):
            rec.get_reference_sequence()


@pytest.mark.parametrize("code", list("bBhHiIf"))
def test_bam_array_roundtrip(tmp_path, code):
    from array import array
    path = str(tmp_path / "out.bam")
    values = array(code, [0, 3, 5])
    with rubam.AlignmentFile(BAM, "rb") as src:
        r = next(iter(src))
        r.set_tag("XA", values)
        assert r.get_tag("XA") == values
        with rubam.AlignmentFile(path, "wb", template=src) as w:
            w.write(r)
    with rubam.AlignmentFile(path, "rb") as f:
        saved = next(iter(f)).get_tag("XA")
        assert saved == values and saved.typecode == code
