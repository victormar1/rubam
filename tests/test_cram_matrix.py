"""Synthetic interoperability checks. Never use a network reference."""
import gzip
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
    return (row.query_name, row.flag, row.mapping_quality, row.cigarstring,
            row.query_sequence, list(row.query_qualities))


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
    with rubam.AlignmentFile(path, reference_filename=external) as f, \
            pysam.AlignmentFile(path, "rc", reference_filename=ref) as oracle:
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
    import sys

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
    if sys.platform == "linux":
        import resource
        before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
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
        # Linux ru_maxrss is in KiB. A deep copy per read costs hundreds of MiB.
        assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - before < 96 * 1024
