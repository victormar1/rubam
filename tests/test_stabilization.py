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


def test_external_sort_spills_and_preserves_input(tmp_path):
    target = tmp_path / "sort.bam"
    with rubam.AlignmentFile(BAM, "rb") as f:
        names = [r.query_name for r in f]
    rubam.tools.sort(BAM, str(target), memory_limit=1024, temp_dir=str(tmp_path))
    with rubam.AlignmentFile(str(target), "rb") as f:
        assert [r.query_name for r in f] == names
    with pytest.raises(OSError):
        rubam.tools.sort(str(target), str(target))
    assert list(tmp_path.iterdir()) == [target]


def test_untruncated_pileup_uses_only_overlapping_reads():
    with rubam.AlignmentFile(BAM, "rb") as f:
        r = next(iter(f))
        pos = r.reference_start
        cols = list(f.pileup("chr1", pos, pos + 1, truncate=False, max_depth=1))
        assert cols[0].reference_pos == pos and cols[-1].reference_pos == r.reference_end - 1
        assert all(c.depth == 1 for c in cols)
        assert not list(f.pileup("chr1", 0, 0))


def test_doctor_and_panel_are_local_and_redacted(tmp_path, capsys):
    import json
    from rubam.cli import main
    path = tmp_path / "sensitive.bam"
    shutil.copyfile(BAM, path)
    assert main(["doctor", str(path)]) == 1
    text = capsys.readouterr().out
    assert "sensitive" not in text and str(tmp_path) not in text
    assert json.loads(text)["files"][0]["index"] == "missing"
    with rubam.AlignmentFile(BAM, "rb") as f:
        start = next(iter(f)).reference_start
    bed = tmp_path / "panel.bed"
    bed.write_text(f"chr1\t{start}\t{start+2}\tG\nchr1\t{start+1}\t{start+4}\tG\n"
                   "chr1\t0\t0\tZ\nchr1\t995\t999\tY\n")
    result = rubam.panel_coverage(BAM, bed, thresholds=(1, 200))
    assert result["genes"]["G"]["bases"] == 4
    assert result["genes"]["G"]["percent"]["1"] == 100
    assert result["genes"]["G"]["percent"]["200"] == 0
    assert result["genes"]["Z"]["median"] is None
    assert result["genes"]["Y"]["low"] == [["chr1", 995, 999]]


def test_export_report_validates_expected_columns():
    report = rubam.verify_export(VCF, expected_samples=3)
    assert report["records"] == 100 and report["samples"] == 3
    with pytest.raises(ValueError):
        rubam.verify_export(VCF, expected_samples=0)


@pytest.mark.parametrize("ext,mode", [(".vcf", "w"), (".vcf.gz", "wz"), (".bcf", "wb")])
def test_variant_cursor(tmp_path, ext, mode):
    path = str(tmp_path / ("records" + ext))
    with rubam.VariantFile(VCF) as f, rubam.VariantFile(path, mode, header=f.header) as w:
        stream = iter(f)
        w.write(next(stream))
        w.write(next(stream))
    with rubam.VariantFile(path, drop_samples=True) as f:
        start = f.tell()
        first = next(iter(f))
        second = f.tell()
        assert second > start and not list(first.samples)
        assert next(iter(f)).position != first.position
        f.seek(start)
        assert next(iter(f)).position == first.position
        f.reset()
        assert len(list(f)) == 2


@pytest.mark.parametrize("relative", ["fixtures/smoke.bam", "fixtures/pysam_parity.bam",
                                      "data/harmos_compat.bam", "example.bam"])
def test_bundled_indexes_agree_with_sequential_reads(relative):
    with rubam.AlignmentFile(ROOT / relative, "rb") as f:
        reads = list(f)
        for chrom in f.references:
            expected = [(r.query_name, r.reference_start) for r in reads if r.reference_name == chrom]
            assert [(r.query_name, r.reference_start) for r in f.fetch(chrom)] == expected


@pytest.mark.parametrize("ext", [".bai", ".csi"])
def test_index_never_overwrites_data_alias(tmp_path, ext):
    src = tmp_path / "input.bam"
    shutil.copyfile(BAM, src)
    os.link(src, str(src) + ext)
    with pytest.raises(OSError):
        rubam.tools.index(str(src), csi=ext == ".csi")
    assert src.read_bytes() == Path(BAM).read_bytes()


@pytest.mark.parametrize("ext", [".tbi", ".csi"])
def test_variant_index_never_overwrites_data_alias(tmp_path, ext):
    from rubam.tools import bcftools

    src = tmp_path / "input.vcf.gz"
    shutil.copyfile(VCF, src)
    os.link(src, str(src) + ext)
    with pytest.raises((OSError, ValueError), match="alias"):
        bcftools.index(str(src), csi=ext == ".csi", force=True)
    assert src.read_bytes() == Path(VCF).read_bytes()


def test_faidx_rejects_data_alias(tmp_path):
    src = tmp_path / "ref.fa"
    src.write_bytes(b">chr1\nACGT\n")
    os.link(src, str(src) + ".fai")
    with pytest.raises(OSError, match="alias"):
        rubam.tools.faidx(str(src))


def test_mate_lookup_does_not_consume_sequential_cursor():
    with rubam.AlignmentFile(ROOT / "example.bam") as f:
        seen = set()
        for row in f:
            if row.query_name in seen and row.is_paired:
                offset = f.tell()
                mate = f.mate(row)
                assert mate.query_name == row.query_name
                assert mate.is_read1 != row.is_read1
                assert mate.reference_start == row.mate_reference_start
                assert f.tell() == offset
                break
            seen.add(row.query_name)
        else:
            pytest.fail("fixture needs a mapped pair")


def test_synthetic_cram_parity(tmp_path):
    pysam = pytest.importorskip("pysam")
    ref = str(tmp_path / "ref.fa")
    cram = str(tmp_path / "in.cram")
    Path(ref).write_bytes(b">chr1\n" + b"ACGT" * 250 + b"\n")
    pysam.faidx(ref)
    with pysam.AlignmentFile(BAM, "rb") as src:
        with pysam.AlignmentFile(cram, "wc", template=src, reference_filename=ref) as writer:
            for r in src:
                writer.write(r)
    assert rubam.tools.quickcheck(cram)
    with rubam.AlignmentFile(cram, "rc", reference_filename=ref) as linear:
        assert not linear.has_index() and linear.is_cram and not linear.is_bam
        first = linear.head(2)
        assert [r.query_name for r in first] == [next(iter(linear)).query_name for _ in range(2)]
        assert len(list(linear.fetch(until_eof=True))) == 48
        linear.reset()
        assert len(list(linear)) == 50
        with pytest.raises(OSError):
            linear.fetch("chr1", 1, 200)
    pysam.index(cram)
    with rubam.AlignmentFile(cram, reference_filename=ref) as f:
        with pysam.AlignmentFile(cram, "rc", reference_filename=ref) as oracle:
            ours = list(f.fetch("chr1", 0, 1000))
            expected = list(oracle.fetch("chr1", 0, 1000))
        assert len(ours) == len(expected) == 50
        with rubam.AlignmentFile(BAM) as bam:
            assert f.count("chr1", 0, 1000) == bam.count("chr1", 0, 1000)
            assert f.count_coverage("chr1", 50, 900) == bam.count_coverage("chr1", 50, 900)
            for truncate in (True, False):
                def columns(handle):
                    return [(v.reference_pos, v.depth, v.a, v.c, v.g, v.t, v.n)
                            for v in handle.pileup("chr1", 201, 420, max_depth=2, truncate=truncate)]
                assert columns(f) == columns(bam)
        args = ("chr1", 51, 900)
        for func in (rubam.get_depths, rubam.pileup_bases):
            assert func(cram, *args, step=3, reference_filename=ref) == func(BAM, *args, step=3)
        assert rubam.get_depths_regions(cram, [args], reference_filename=ref) == rubam.get_depths_regions(BAM, [args])
        assert rubam.count_reads(cram, *args, reference_filename=ref) == rubam.count_reads(BAM, *args)
        for a, b in zip(ours, expected):
            assert (a.query_name, a.query_sequence, a.cigarstring, list(a.query_qualities)) == (
                b.query_name, b.query_sequence, b.cigarstring, list(b.query_qualities))
            assert (a.get_tag("MD"), a.get_tag("NM")) == (b.get_tag("MD"), b.get_tag("NM"))
        with pytest.raises(ValueError):
            f.fetch("missing")
    with pytest.raises(OSError):
        rubam.AlignmentFile(cram, reference_filename=str(tmp_path / "missing.fa"))
    wrong = str(tmp_path / "wrong.fa")
    Path(wrong).write_bytes(b">chr1\n" + b"T" * 1000 + b"\n")
    pysam.faidx(wrong)
    with rubam.AlignmentFile(cram, reference_filename=wrong) as f, pytest.raises(OSError):
        list(f.fetch("chr1", 0, 1000))


@pytest.mark.parametrize("reverse", [False, True])
def test_modified_bases_preserve_order_strand_and_likelihoods(reverse):
    from array import array
    with rubam.AlignmentFile(BAM, "rb") as f:
        r = rubam.AlignedSegment(f.header)
        r.flag = 16 if reverse else 0
        r.query_sequence = "AACTGCTCGGT" if reverse else "ACCGAGCAGTT"
        r.set_tag("MM", "C+mh?,0,1;A-h.,0;")
        r.set_tag("ML", array("B", [200, 45, 190, 17, 77]))
        expected = {("C", 0, "m"): [(1, 200), (6, 190)],
                    ("C", 0, "h"): [(1, 45), (6, 17)],
                    ("A", 1, "h"): [(0, 77)]}
        assert r.modified_bases_forward == (
            {k: v[::-1] for k, v in expected.items()} if reverse else expected)
        assert r.modified_bases == (
            {("C", 1, "m"): [(4, 190), (9, 200)],
             ("C", 1, "h"): [(4, 17), (9, 45)],
             ("A", 0, "h"): [(10, 77)]} if reverse else expected)


@pytest.mark.parametrize("reverse", [False, True])
def test_long_read_modified_bases_against_pysam(reverse):
    from array import array
    pysam = pytest.importorskip("pysam")
    with rubam.AlignmentFile(BAM, "rb") as f:
        r, oracle = rubam.AlignedSegment(f.header), pysam.AlignedSegment()
        for row in (r, oracle):
            row.flag = 16 if reverse else 0
            row.query_sequence = ("AACTGCTCGGT" if reverse else "ACCGAGCAGTT") * 2000
            row.set_tag("MM", "C+mh?,0,5998;A-h.,0;N+n,21899;")
            row.set_tag("ML", array("B", [200, 45, 190, 17, 77, 255]))
        assert r.modified_bases == oracle.modified_bases
        assert r.modified_bases_forward == oracle.modified_bases_forward


def test_modified_bases_missing_likelihood_and_invalid_tags():
    from array import array
    with rubam.AlignmentFile(BAM, "rb") as f:
        r = rubam.AlignedSegment(f.header)
        r.query_sequence = "ACCGAGCAGTT"
        r.set_tag("MM", "C+76792,0,1;N+n,1,1;G+m;")
        assert r.modified_bases == {("C", 0, 76792): [(1, -1), (6, -1)],
                                    ("N", 0, "n"): [(1, -1), (3, -1)]}
        r.set_tag("MM", "C+m,100;")
        with pytest.raises(ValueError):
            _ = r.modified_bases
        r.set_tag("MM", "C+m,0,1;")
        r.set_tag("ML", array("B", [50]))
        with pytest.raises(ValueError):
            _ = r.modified_bases


def test_count_boundaries():
    with rubam.AlignmentFile(BAM, "rb") as f:
        assert f.count("chr1", 5, 5) == 0
        with pytest.raises(ValueError):
            f.count("chr1", 7, 5)
        with pytest.raises(ValueError):
            f.count("missing", 0, 0)
        for start, end in [(0, 0), (5, 5), (7, 5)]:
            with pytest.raises(ValueError):
                f.count_coverage("chr1", start, end)


@pytest.mark.parametrize("filename", ["reads.fq", "reads.fastq.gz", "reads.fq.bgz", "reads"])
def test_wrapped_fastq_and_quality_prefixes(tmp_path, filename):
    import gzip
    path = tmp_path / filename
    data = b"@read info\r\nAC\r\nGT\r\n+read\r\n@+\r\n!!\r\n@two\nAC\n+\n##"
    path.write_bytes(data if filename.endswith(".fq") else gzip.compress(data))
    with rubam.FastxFile(path) as f:
        assert [(r.name, r.comment, r.sequence, r.quality) for r in f] == [
            ("read", "info", "ACGT", "@+!!"), ("two", None, "AC", "##")]


@pytest.mark.parametrize("data", [b"@r\nAC\n", b"@r\nAC\n+\n", b"@r\nAC\n+\n!",
                                  b"@r\nAC\n+\n!!!", b"@r\nAC\n@two\nAC\n+\n!!!!"])
def test_invalid_fastq_cannot_succeed(tmp_path, data):
    path = tmp_path / "reads.fastq"
    path.write_bytes(data)
    with pytest.raises(OSError):
        with rubam.FastxFile(path) as f:
            list(f)


@pytest.mark.parametrize("csi", [False, True])
def test_variant_fetch_contig_declared_only_in_index(tmp_path, csi):
    from rubam.tools import bcftools

    src = str(tmp_path / "input.vcf")
    dest = str(tmp_path / "input.vcf.gz")
    Path(src).write_bytes(b"""##fileformat=VCFv4.3
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
c\t1\t.\tA\tG\t.\tPASS\t.
d\t9\t.\tT\tC\t.\tPASS\t.
""")
    with rubam.VariantFile(src) as f, rubam.VariantFile(dest, "wz", header=f.header) as w:
        for record in f:
            w.write(record)
    bcftools.index(dest, csi=csi)
    with rubam.VariantFile(dest) as f:
        assert not f.header.contigs
        assert [r.position for r in f.fetch("c", 0, 1)] == [1]
        assert [r.position for r in f.fetch_1based("d", 9, 9)] == [9]
        assert not list(f.fetch("d", 8, 8))
        with pytest.raises(ValueError):
            f.fetch("absent", 0, 1)
        with pytest.raises(ValueError):
            f.fetch("absent", 0, 0)


@pytest.mark.parametrize("csi", [False, True])
def test_undeclared_reserved_end_is_numeric_for_read_index_and_fetch(tmp_path, csi):
    from rubam.tools import bcftools

    src = str(tmp_path / "input.vcf")
    dest = str(tmp_path / "input.vcf.gz")
    Path(src).write_bytes(b"""##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
c\t4\t.\tA\t<DEL>\t.\tPASS\tEND=40000
""")
    with rubam.VariantFile(src) as f, rubam.VariantFile(dest, "wz", header=f.header) as w:
        r = next(iter(f))
        assert r.stop == 40000
        assert r.info["END"] == 40000
        w.write(r)
    bcftools.index(dest, csi=csi)
    with rubam.VariantFile(dest, drop_samples=True) as f:
        assert [r.stop for r in f.fetch("c", 39999, 40000)] == [40000]
        assert not list(f.fetch("c", 40000, 40001))


def test_undeclared_end_cannot_hide_invalid_numbers(tmp_path):
    p = tmp_path / "input.vcf"
    p.write_bytes(b"""##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
c\t4\t.\tA\t<DEL>\t.\tPASS\tEND=bad
""")
    with rubam.VariantFile(str(p)) as f, pytest.raises(OSError):
        next(iter(f))


def test_installed_package_smoke_check():
    from rubam import smoke_test
    assert smoke_test.main() == 0


def test_doctor_release_versions():
    from rubam.reports import _version_key
    from importlib.metadata import version
    assert rubam.__version__ == "0.6.1"
    assert _version_key(rubam.__version__) == version("rubam") == "0.6.1"
    assert _version_key("0.6.0-rc.2") == "0.6.0rc2"
    assert _version_key("0.6.0-rc.1") == "0.6.0rc1"
    assert _version_key("0.6.0-alpha.3") == "0.6.0a3"
    assert _version_key("0.6.0-alpha.2") == "0.6.0a2"
    assert _version_key("0.6.0-alpha.1") == "0.6.0a1"
    assert _version_key("0.5.0") == "0.5.0"
    assert _version_key("0.5.0-rc.1") == "0.5.0rc1"
    assert _version_key("0.4.0-rc.2") == "0.4.0rc2"
    assert _version_key("0.4.0-rc.1") == "0.4.0rc1"
    assert _version_key("0.4.0-beta.2") == "0.4.0b2"
    assert _version_key("0.4.0") == "0.4.0"
