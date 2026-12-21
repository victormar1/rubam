"""Synthetic interoperability checks. Never use a network reference."""
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

import rubam

pysam = pytest.importorskip("pysam")


def make_cram(tmp_path, options):
    ref = str(tmp_path / "ref.fa")
    path = str(tmp_path / "tiny.cram")
    Path(ref).write_bytes(b">one\n" + b"ACGT" * 250 + b"\n>two\n" + b"GACT" * 250 + b"\n")
    pysam.faidx(ref)
    header = pysam.AlignmentHeader.from_references(["one", "two"], [1000, 1000])
    with pysam.AlignmentFile(path, "wc", header=header, reference_filename=ref,
                             format_options=options) as dest:
        for i in range(24):
            row = pysam.AlignedSegment(header)
            row.query_name = "read%d" % i
            row.query_sequence = "AACCGGTTACGT"
            row.query_qualities = [12, 13, 30, 30] * 3
            if i == 23:
                row.flag = 4
            else:
                row.flag = [0, 16, 1024, 256, 512][i % 5]
                row.reference_id = i // 12
                row.reference_start = (i % 12) * 20
                row.mapping_quality = 37
                row.cigarstring = ["12M", "2S4M1I5M", "4M3D8M", "3M15N9M"][i % 4]
            dest.write(row)
    pysam.index(path)
    return path, ref


def fields(row):
    def coord(v):
        return -1 if v is None else v

    return (row.query_name, row.flag, row.mapping_quality, row.cigarstring,
            row.query_sequence, list(row.query_qualities), row.reference_name,
            coord(row.reference_start), coord(row.next_reference_id),
            coord(row.next_reference_start), row.template_length, dict(row.get_tags()))


@pytest.mark.parametrize("options", [
    [b"version=3.0"],
    [b"version=3.1"],
    [b"version=3.0", b"no_ref=1"],
    [b"version=3.0", b"embed_ref=1"],
    [b"version=3.0", b"seqs_per_slice=3", b"slices_per_container=2"],
    [b"version=3.0", b"multi_seq_per_slice=1"],
])
def test_cram_matrix(tmp_path, monkeypatch, options):
    monkeypatch.setenv("REF_PATH", str(tmp_path / "absent"))
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "absent"))
    path, ref = make_cram(tmp_path, options)
    assert rubam.tools.quickcheck(path)
    external = None if b"no_ref=1" in options or b"embed_ref=1" in options else ref
    # Without a FASTA we expose stored tags only. htslib otherwise adds
    # derived MD/NM even when only the embedded reference is available.
    decode = [] if external else [b"decode_md=0"]
    with rubam.AlignmentFile(path, reference_filename=external) as f, \
            pysam.AlignmentFile(path, "rc", reference_filename=ref, format_options=decode) as oracle:
        assert [fields(r) for r in f] == [fields(r) for r in oracle]
        for chrom in ("one", "two"):
            for start, stop in ((0, 1), (12, 14), (19, 201), (200, 999), (999, 1000)):
                expected = list(oracle.fetch(chrom, start, stop))
                got = list(f.fetch(chrom, start, stop))
                assert [fields(r) for r in got] == [fields(r) for r in expected]
                assert f.count(chrom, start, stop) == len(expected)
                coverage = [0] * (stop - start)
                for r in expected:
                    if r.flag & 0x704:
                        continue
                    for q, pos in r.get_aligned_pairs(matches_only=True):
                        if start <= pos < stop and r.query_qualities[q] >= 13:
                            coverage[pos - start] += 1
                _, depths = rubam.get_depths(path, chrom, start + 1, stop,
                                             reference_filename=external)
                assert list(depths) == coverage
                pile = {v.reference_pos: v.depth for v in f.pileup(chrom, start, stop)}
                assert [pile.get(p, 0) for p in range(start, stop)] == coverage


def test_invalid_cram_index_never_looks_like_zero_depth(tmp_path):
    path, ref = make_cram(tmp_path, [b"version=3.0"])
    index = Path(path + ".crai")
    lines = gzip.decompress(index.read_bytes()).splitlines()
    fields = lines[0].split(b"\t")
    fields[3] = str(Path(path).stat().st_size + 100).encode()
    lines[0] = b"\t".join(fields)
    index.write_bytes(gzip.compress(b"\n".join(lines) + b"\n"))
    with rubam.AlignmentFile(path, reference_filename=ref) as f:
        with pytest.raises(OSError, match="CRAI slice outside file"):
            list(f.fetch("one", 0, 100))
    with pytest.raises((OSError, RuntimeError), match="CRAI slice outside file"):
        rubam.get_depths(path, "one", 1, 100, reference_filename=ref)
    data = Path(path)
    data.write_bytes(data.read_bytes()[:-38])
    assert not rubam.tools.quickcheck(path)
    with rubam.AlignmentFile(path, reference_filename=ref) as f, pytest.raises(OSError):
        list(f)


def test_wide_header_retained_after_close(tmp_path):
    """Retaining a read must not copy the full dictionary per alignment."""
    ref_names = ["c%d" % n for n in range(1024)]
    header = pysam.AlignmentHeader.from_references(ref_names, [10000] * len(ref_names))
    path = str(tmp_path / "wide.cram")
    with pysam.AlignmentFile(path, "wc", header=header,
                             format_options=[b"version=3.0", b"no_ref=1"]) as dest:
        for i in range(1024):
            row = pysam.AlignedSegment(header)
            row.query_name = "r%d" % i
            row.query_sequence = "AAAA"
            row.reference_id = 1023
            row.reference_start = i
            row.cigarstring = "4M"
            dest.write(row)
    pysam.index(path)
    with rubam.AlignmentFile(path) as f:
        rows = list(f.fetch("c1023", 0, 2048))
        first = f.head(2)
        streamed = next(iter(f))
    assert len(rows) == 1024
    for row in [rows[0], rows[-1], *first, streamed]:
        assert row.reference_name == "c1023"
        assert row.header.references[1023] == "c1023"
    rows[0].query_name = "changed"
    assert rows[-1].query_name == "r1023" and streamed.query_name == "r0"
    if sys.platform == "linux":
        # Measure a fresh interpreter, including retained Python header objects.
        # VmRSS is current usage in KiB, independent of earlier tests' peaks.
        subprocess.run([sys.executable, "-c", """
from pathlib import Path
import sys
import rubam

def rss():
    return int(next(line for line in Path("/proc/self/status").read_text().splitlines()
                    if line.startswith("VmRSS:")).split()[1])

before = rss()
with rubam.AlignmentFile(sys.argv[1]) as f:
    rows = list(f.fetch("c1023", 0, 2048))
    headers = [row.header for row in rows]
assert len(headers) == 1024 and headers[-1].nreferences == 1024
assert rss() - before < 96 * 1024
""", path], check=True, timeout=30)


@pytest.mark.parametrize("column", [1, 2])
def test_mapped_crai_requires_interval(tmp_path, column):
    path, ref = make_cram(tmp_path, [b"version=3.0", b"seqs_per_slice=3"])
    index = Path(path + ".crai")
    lines = gzip.decompress(index.read_bytes()).splitlines()
    entry = lines[0].split(b"\t")
    entry[column] = b"0"
    lines[0] = b"\t".join(entry)
    index.write_bytes(gzip.compress(b"\n".join(lines) + b"\n"))
    with rubam.AlignmentFile(path, reference_filename=ref) as f:
        with pytest.raises(OSError, match="CRAI"):
            list(f.fetch("one", 0, 10))
        with pytest.raises((OSError, RuntimeError), match="CRAI"):
            f.count("one", 0, 10)
        assert f.count("two", 0, 10) == 1
    with pytest.raises((OSError, RuntimeError), match="CRAI"):
        rubam.get_depths(path, "one", 1, 10, reference_filename=ref)


def test_later_slice_single_base_queries(tmp_path):
    path, ref = make_cram(tmp_path, [b"version=3.0", b"seqs_per_slice=3", b"slices_per_container=2"])
    with rubam.AlignmentFile(path, reference_filename=ref) as f, \
            pysam.AlignmentFile(path, "rc", reference_filename=ref) as oracle:
        for i in range(260):
            args = ("one", i, i + 1)
            assert [fields(r) for r in f.fetch(*args)] == [fields(r) for r in oracle.fetch(*args)]


def test_cram_mates_across_slices_and_placed_unmapped(tmp_path):
    path = str(tmp_path / "pairs.cram")
    header = pysam.AlignmentHeader.from_references(["one"], [1000])
    opts = [b"version=3.0", b"no_ref=1", b"seqs_per_slice=3", b"slices_per_container=2"]
    with pysam.AlignmentFile(path, "wc", header=header, format_options=opts) as dst:
        for name, flag, start, mate, length in [
            ("a", 99, 10, 70, 64), ("b", 99, 20, 50, 34), ("c", 73, 30, 30, 0),
            ("c", 133, 30, 30, 0), ("d", 99, 40, 80, 44), ("b", 147, 50, 20, -34),
            ("a", 147, 70, 10, -64), ("d", 147, 80, 40, -44),
        ]:
            row = pysam.AlignedSegment(header)
            row.query_name, row.flag, row.query_sequence = name, flag, "ACGT"
            row.query_qualities = [30] * 4
            row.reference_id = row.next_reference_id = 0
            row.reference_start, row.next_reference_start = start, mate
            row.template_length = length
            if not row.is_unmapped:
                row.cigarstring = "4M"
                row.mapping_quality = 40
            row.set_tag("ZX", "pair")
            dst.write(row)
    pysam.index(path)
    with rubam.AlignmentFile(path) as f, pysam.AlignmentFile(path, "rc") as oracle:
        assert [fields(r) for r in f] == [fields(r) for r in oracle]
        for start, stop in ((0, 90), (30, 31), (31, 32), (70, 71)):
            expected = [fields(r) for r in oracle.fetch("one", start, stop)]
            assert [fields(r) for r in f.fetch("one", start, stop)] == expected
            assert f.count("one", start, stop) == len(expected)


def test_external_cram_without_reference(tmp_path):
    path, _ = make_cram(tmp_path, [b"version=3.0"])
    with rubam.AlignmentFile(path) as f, pytest.raises(OSError):
        list(f.fetch("one", 0, 10))
    for op in (rubam.get_depths, rubam.count_reads):
        with pytest.raises((OSError, RuntimeError)):
            op(path, "one", 1, 10)


def test_embedded_reference_derived_tags_with_fasta(tmp_path):
    path, ref = make_cram(tmp_path, [b"version=3.0", b"embed_ref=1"])
    with rubam.AlignmentFile(path, reference_filename=ref) as f, \
            pysam.AlignmentFile(path, "rc", reference_filename=ref) as oracle:
        assert [fields(r) for r in f] == [fields(r) for r in oracle]
        assert [fields(r) for r in f.fetch("one", 0, 1000)] == [
            fields(r) for r in oracle.fetch("one", 0, 1000)]
