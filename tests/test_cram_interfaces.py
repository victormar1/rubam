"""rubam.AlignmentFile and rubam.compat.pysam.AlignmentFile on the same CRAM.

Small synthetic CRAM 3.0 and 3.1 files with a CRAI are written by the compat
writer, so neither htslib, pysam nor an external program is needed. Every
expectation is computed from the records written here, never from either
reader, so both readers are held to the same answer.

Divergences between the two interfaces are asserted as such and named
``DIVERGENCE`` below, so that a change of behaviour fails loudly.
"""
import os
import shutil

import pytest

import rubam
from rubam.compat import pysam as cp

CONTIGS = (("one", 1000), ("two", 1000))
SEQUENCE = {"one": b"ACGT" * 250, "two": b"GACT" * 250}
READ = "ACGTACGTAC"
QUALS = [30] * len(READ)

# (name, flag, contig, pos, cigar). Coordinate sorted, unmapped last. With
# seqs_per_slice=3 the first slice ends on "soft", an entirely soft-clipped
# record placed after "long", whose span reaches further than "soft".
RECORDS = [
    ("a", 0, "one", 10, "10M"),
    ("long", 16, "one", 12, "5M40N5M"),
    ("soft", 0, "one", 30, "10S"),
    ("b", 1024, "one", 31, "4M2D6M"),
    ("soft2", 0, "one", 70, "10S"),
    ("c", 256, "one", 70, "2S8M"),
    ("d", 0, "one", 95, "10M"),
    ("placed", 4, "one", 120, None),
    ("e", 0, "one", 400, "10M"),
    ("f", 0, "two", 0, "10M"),
    ("softtwo", 0, "two", 5, "10S"),
    ("g", 512, "two", 500, "3M1I6M"),
    ("h", 0, "two", 990, "10M"),
    ("unmapped", 4, None, -1, None),
]

LAYOUTS = {
    "3.0": [b"version=3.0", b"seqs_per_slice=3", b"slices_per_container=2"],
    "3.1": [b"version=3.1", b"seqs_per_slice=3", b"slices_per_container=2"],
    "3.0-one-per-container": [b"version=3.0", b"seqs_per_slice=1", b"slices_per_container=1"],
    "3.1-one-per-container": [b"version=3.1", b"seqs_per_slice=1", b"slices_per_container=1"],
}


def ref_span(cigar):
    if cigar is None:
        return 0
    span, number = 0, ""
    for ch in cigar:
        if ch.isdigit():
            number += ch
            continue
        if ch in "MDN=X":
            span += int(number)
        number = ""
    return span


def end_of(record):
    """htslib bam_endpos: a placed record covers at least one base."""
    _, flag, _, pos, cigar = record
    return pos + max(1 if flag & 4 else ref_span(cigar), 1)


def expected_fetch(contig, start, stop):
    return [r[0] for r in RECORDS
            if r[2] == contig and r[3] < stop and end_of(r) > start]


def write_cram(directory, options, records=RECORDS):
    os.makedirs(directory, exist_ok=True)
    ref = os.path.join(directory, "ref.fa")
    with open(ref, "wb") as out:
        for name, _ in CONTIGS:
            out.write(b">" + name.encode() + b"\n" + SEQUENCE[name] + b"\n")
    cp.faidx(ref)
    header = cp.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in CONTIGS],
    })
    path = os.path.join(directory, "x.cram")
    with cp.AlignmentFile(path, "wc", header=header, reference_filename=ref,
                          format_options=options) as dest:
        for name, flag, contig, pos, cigar in records:
            row = cp.AlignedSegment(header)
            row.query_name = name
            row.flag = flag
            row.query_sequence = READ
            row.query_qualities = QUALS
            if contig is not None:
                row.reference_id = header.get_tid(contig)
                row.reference_start = pos
            if cigar is not None:
                row.mapping_quality = 40
                row.cigarstring = cigar
            row.set_tag("XI", len(name))
            dest.write(row)
    cp.index(path)
    return path, ref


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    # No REF_PATH or REF_CACHE of the machine may rescue a missing reference.
    monkeypatch.setenv("REF_PATH", str(tmp_path / "absent"))
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "absent"))
    return tmp_path


@pytest.fixture(params=sorted(LAYOUTS))
def cram(request, isolated):
    path, ref = write_cram(str(isolated / "c"), LAYOUTS[request.param])
    return request.param, path, ref


def coord(value):
    return -1 if value is None else value


def fields(row):
    return (row.query_name, row.flag, row.reference_name, coord(row.reference_start),
            coord(row.reference_end), row.cigarstring, row.query_sequence,
            list(row.query_qualities), row.mapping_quality, row.get_tag("XI"))


def test_written_file_is_the_requested_cram_version(cram):
    layout, path, ref = cram
    with open(path, "rb") as f:
        magic = f.read(6)
    assert magic[:4] == b"CRAM"
    assert magic[4:6] == bytes([3, int(layout[2])])
    assert os.path.exists(path + ".crai")
    with rubam.AlignmentFile(path, reference_filename=ref) as f:
        assert f.is_cram and f.has_index()
    with cp.AlignmentFile(path, "rc") as f:
        assert f.is_cram and f.has_index()


def test_both_interfaces_iterate_the_same_records(cram):
    _, path, ref = cram
    with rubam.AlignmentFile(path, reference_filename=ref) as native, \
            cp.AlignmentFile(path, "rc", reference_filename=ref) as compat:
        got_native = [fields(r) for r in native]
        got_compat = [fields(r) for r in compat]
    assert [f[0] for f in got_native] == [r[0] for r in RECORDS]
    assert got_native == got_compat
    by_name = {f[0]: f for f in got_native}
    # An entirely soft-clipped record keeps its position and covers one base.
    assert by_name["soft"][3:6] == (30, 31, "10S")
    assert by_name["softtwo"][3:6] == (5, 6, "10S")
    assert by_name["long"][3:5] == (12, 62)
    assert all(f[6] == READ for f in got_native)


def window_starts():
    edges = {0, 1, 9, 10, 11, 12, 29, 30, 31, 32, 50, 61, 62, 69, 70, 71, 72, 94, 95,
             104, 105, 119, 120, 121, 399, 400, 409, 410, 500, 989, 990, 999}
    return sorted(edges)


@pytest.mark.parametrize("width", [1, 2, 25])
def test_fetch_and_count_at_slice_and_container_edges(cram, width):
    _, path, ref = cram
    with rubam.AlignmentFile(path, reference_filename=ref) as native, \
            cp.AlignmentFile(path, "rc", reference_filename=ref) as compat:
        for contig, length in CONTIGS:
            for start in window_starts():
                stop = min(start + width, length)
                want = expected_fetch(contig, start, stop)
                where = (contig, start, stop)
                assert [r.query_name for r in native.fetch(contig, start, stop)] == want, where
                assert [r.query_name for r in compat.fetch(contig, start, stop)] == want, where
                assert native.count(contig, start, stop) == len(want), where
                assert compat.count(contig, start, stop) == len(want), where


def test_soft_clipped_record_ending_a_slice_after_a_longer_one(cram):
    """'long' spans 12..62; 'soft' ends its slice at 30 and covers only 30."""
    _, path, ref = cram
    cases = {(30, 31): ["long", "soft"], (29, 30): ["long"], (31, 32): ["long", "b"],
             (55, 62): ["long"], (62, 70): [], (70, 71): ["soft2", "c"]}
    for interface in ("native", "compat"):
        if interface == "native":
            f = rubam.AlignmentFile(path, reference_filename=ref)
        else:
            f = cp.AlignmentFile(path, "rc", reference_filename=ref)
        with f:
            for (start, stop), want in cases.items():
                assert expected_fetch("one", start, stop) == want
                got = [r.query_name for r in f.fetch("one", start, stop)]
                assert got == want, (interface, start, stop)


def test_whole_contig_and_region_strings(cram):
    _, path, ref = cram
    with rubam.AlignmentFile(path, reference_filename=ref) as native, \
            cp.AlignmentFile(path, "rc", reference_filename=ref) as compat:
        for contig, length in CONTIGS:
            want = expected_fetch(contig, 0, length)
            assert [r.query_name for r in native.fetch(contig)] == want
            assert [r.query_name for r in compat.fetch(contig)] == want
            assert native.count(contig) == len(want)
            assert compat.count(contig) == len(want)
        assert [r.query_name for r in compat.fetch(region="one:31-31")] == \
            expected_fetch("one", 30, 31)


@pytest.mark.parametrize("threads", [1, 3])
def test_count_until_eof_then_end_of_file_on_compat(cram, threads):
    """pysam semantics: until_eof reads on from the current position."""
    _, path, ref = cram
    with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads) as f:
        assert f.count(until_eof=True) == len(RECORDS)
        # The handle is now at end of file: everything sequential is empty.
        assert f.count(until_eof=True) == 0
        assert list(f) == []
        assert list(f.fetch(until_eof=True)) == []
        # An indexed query seeks and is unaffected.
        assert [r.query_name for r in f.fetch("two", 0, 1000)] == expected_fetch("two", 0, 1000)
        assert f.count("one", 30, 31) == 2
        # pysam refuses to seek a CRAM handle too (compression method 3).
        with pytest.raises(NotImplementedError):
            f.reset()
    with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads) as f:
        first = next(f)
        assert first.query_name == RECORDS[0][0]
        assert f.count(until_eof=True) == len(RECORDS) - 1
        with pytest.raises(StopIteration):
            next(f)


def test_native_until_eof_then_end_of_file(cram):
    """The native reader shares the compat semantics, as it does on BAM."""
    _, path, ref = cram
    with rubam.AlignmentFile(path, reference_filename=ref) as f:
        names = [r.query_name for r in f.fetch(until_eof=True)]
        assert names == [r[0] for r in RECORDS]
        assert list(f.fetch(until_eof=True)) == []
        assert list(f) == []
        assert [r.query_name for r in f.fetch("two", 0, 1000)] == expected_fetch("two", 0, 1000)
        assert f.count("one", 30, 31) == 2


def without_reference(ref, directory):
    """Move the FASTA away, so neither the UR tag nor a path can find it."""
    moved = os.path.join(directory, "moved")
    os.makedirs(moved, exist_ok=True)
    for name in (ref, ref + ".fai"):
        shutil.move(name, os.path.join(moved, os.path.basename(name)))
    return os.path.join(moved, os.path.basename(ref))


def test_missing_external_reference_is_refused_by_both(cram, isolated):
    _, path, ref = cram
    moved = without_reference(ref, str(isolated))
    # Opening needs no reference: the header is readable.
    with rubam.AlignmentFile(path) as f:
        assert f.references == ("one", "two")
    with cp.AlignmentFile(path, "rc") as f:
        assert f.references == ("one", "two")
    with pytest.raises(FileNotFoundError):
        list(rubam.AlignmentFile(path))
    with pytest.raises(FileNotFoundError):
        list(rubam.AlignmentFile(path).fetch("one", 0, 100))
    with pytest.raises(FileNotFoundError):
        rubam.AlignmentFile(path).count("one", 0, 100)
    with pytest.raises(OSError):
        list(cp.AlignmentFile(path, "rc"))
    with pytest.raises(OSError):
        list(cp.AlignmentFile(path, "rc").fetch("one", 0, 100))
    # The FASTA, named where it now is, restores both.
    with rubam.AlignmentFile(path, reference_filename=moved) as f:
        assert [r.query_sequence for r in f] == [READ] * len(RECORDS)
    with cp.AlignmentFile(path, "rc", reference_filename=moved) as f:
        assert [r.query_sequence for r in f] == [READ] * len(RECORDS)


def test_compat_count_without_reference_fails_like_its_fetch(cram, isolated):
    _, path, ref = cram
    without_reference(ref, str(isolated))
    with pytest.raises(OSError):
        cp.AlignmentFile(path, "rc").count("one", 0, 100)


def test_compat_count_until_eof_without_reference_fails_like_iteration(cram, isolated):
    _, path, ref = cram
    without_reference(ref, str(isolated))
    with pytest.raises(OSError):
        cp.AlignmentFile(path, "rc").count(until_eof=True)


@pytest.mark.parametrize("threads", [1, 3])
def test_compat_count_checks_reference_digest(cram, threads):
    _, path, ref = cram
    # Keep the offsets and lengths in the FASTA index unchanged.
    with open(ref, "r+b") as f:
        f.seek(len(b">one\n"))
        f.write(b"T" * 1000)
    for module in (rubam, cp):
        with module.AlignmentFile(path, reference_filename=ref) as f:
            assert f.count("two", 0, 1000) == len(expected_fetch("two", 0, 1000))
        with module.AlignmentFile(path, reference_filename=ref) as f, pytest.raises(OSError):
            list(f.fetch("one", 0, 100))
        with module.AlignmentFile(path, reference_filename=ref) as f, pytest.raises(OSError):
            f.count("one", 0, 100)
    with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads) as f:
        with pytest.raises(OSError):
            f.find_introns(f.fetch("one", 0, 100))
    for args, kwargs in [(("one", 0, 100), {}), ((), {"until_eof": True})]:
        with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads) as f:
            with pytest.raises(OSError):
                f.count(*args, **kwargs)
    with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads,
                          format_options=[b"ignore_md5=1"]) as f:
        assert f.count(until_eof=True) == len(RECORDS)


def test_divergence_header_ur_path_is_used_by_compat_only(cram):
    """DIVERGENCE: compat follows htslib and loads the FASTA named by @SQ UR;
    the native reader requires reference_filename."""
    _, path, _ = cram
    with cp.AlignmentFile(path, "rc") as f:
        assert [r.query_sequence for r in f] == [READ] * len(RECORDS)
    with pytest.raises(FileNotFoundError):
        list(rubam.AlignmentFile(path))


def test_divergence_wrong_explicit_reference_path(cram, isolated):
    """DIVERGENCE: a reference_filename that does not exist is an error for the
    native reader; compat ignores it and falls back on the @SQ UR path."""
    _, path, _ = cram
    absent = str(isolated / "absent.fa")
    with pytest.raises(FileNotFoundError):
        list(rubam.AlignmentFile(path, reference_filename=absent))
    with cp.AlignmentFile(path, "rc", reference_filename=absent) as f:
        assert len(list(f)) == len(RECORDS)


@pytest.mark.parametrize("version", ["3.0", "3.1"])
@pytest.mark.parametrize("mode", [b"no_ref=1", b"embed_ref=1"])
def test_self_contained_cram_needs_no_reference(isolated, version, mode):
    path, ref = write_cram(str(isolated / "c"), [("version=" + version).encode(), mode,
                                                  b"seqs_per_slice=3"])
    os.remove(ref)
    os.remove(ref + ".fai")
    with rubam.AlignmentFile(path) as native, cp.AlignmentFile(path, "rc") as compat:
        assert [fields(r) for r in native] == [fields(r) for r in compat]
        for reader in (native, compat):
            assert reader.count("one", 0, 1000) == len(expected_fetch("one", 0, 1000))
        for start in window_starts():
            want = expected_fetch("one", start, start + 1)
            assert [r.query_name for r in native.fetch("one", start, start + 1)] == want
            assert [r.query_name for r in compat.fetch("one", start, start + 1)] == want


@pytest.mark.parametrize("version", ["3.0", "3.1"])
def test_soft_clip_alone_in_last_slice_of_contig(isolated, version):
    """The last slice of a contig holds only an entirely soft-clipped record."""
    records = [("a", 0, "one", 10, "5M100N5M"), ("b", 0, "one", 12, "10M"),
               ("soft", 0, "one", 50, "10S"), ("next", 0, "two", 3, "10M")]
    path, ref = write_cram(str(isolated / "c"), [("version=" + version).encode(),
                                                  b"seqs_per_slice=2"], records)
    with rubam.AlignmentFile(path, reference_filename=ref) as native, \
            cp.AlignmentFile(path, "rc", reference_filename=ref) as compat:
        for f in (native, compat):
            assert [r.query_name for r in f.fetch("one", 50, 51)] == ["a", "soft"]
            assert [r.query_name for r in f.fetch("one", 51, 115)] == ["a"]
            assert [r.query_name for r in f.fetch("one", 115, 120)] == ["a"]
            assert [r.query_name for r in f.fetch("one", 120, 1000)] == []
            assert [r.query_name for r in f.fetch("two", 0, 5)] == ["next"]
            assert f.count("one", 50, 51) == 2


@pytest.mark.parametrize("version", ["3.0", "3.1"])
@pytest.mark.parametrize("threads", [1, 3])
def test_multi_reference_count_needs_external_bases(isolated, version, threads):
    opts = [("version=" + version).encode(), b"multi_seq_per_slice=1", b"seqs_per_slice=100"]
    path, ref = write_cram(str(isolated / "c"), opts)
    with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads) as f:
        assert f.count("two", 0, 1000) == len(expected_fetch("two", 0, 1000))
    without_reference(ref, str(isolated))
    for args, kwargs in [(("two", 0, 1000), {}), ((), {"until_eof": True})]:
        with cp.AlignmentFile(path, "rc", threads=threads) as f, pytest.raises(OSError):
            f.count(*args, **kwargs)

    # The compatibility reader resolves only the requested contig in a
    # multi-reference slice. The main reader decodes the whole slice.
    with open(ref, "wb") as out:
        out.write(b">two\n" + SEQUENCE["two"] + b"\n")
    cp.faidx(ref)
    with cp.AlignmentFile(path, "rc", reference_filename=ref, threads=threads) as f:
        assert f.count("two", 0, 1000) == len(expected_fetch("two", 0, 1000))
        with pytest.raises(OSError):
            f.count("one", 0, 1000)
    with rubam.AlignmentFile(path, reference_filename=ref) as f, pytest.raises(OSError):
        f.count("two", 0, 1000)


@pytest.mark.parametrize("version", ["3.0", "3.1"])
def test_long_read_spanning_the_slice_boundary(isolated, version):
    path = str(isolated / "long.cram")
    header = {"SQ": [{"SN": "long", "LN": 50000}], "HD": {"VN": "1.6", "SO": "coordinate"}}
    opts = [("version=" + version).encode(), b"no_ref=1",
            b"seqs_per_slice=2", b"slices_per_container=2"]
    sequence = "ACGT" * 4096
    cigar = "32S8000M32I100N8320M"
    positions = [0, 1000, 16383, 16384, 20000]
    with cp.AlignmentFile(path, "wc", header=header, format_options=opts) as f:
        for i, pos in enumerate(positions):
            row = cp.AlignedSegment(f.header)
            row.query_name = "long%d" % i
            row.query_sequence = sequence
            row.query_qualities = [35] * len(sequence)
            row.flag = 16 if i % 2 else 0
            row.reference_id = 0
            row.reference_start = pos
            row.cigarstring = cigar
            f.write(row)
    cp.index(path)
    with rubam.AlignmentFile(path) as native, cp.AlignmentFile(path, "rc", threads=3) as compat:
        for f in (native, compat):
            for start in [0, 8100, 16383, 16384, 16419, 16420, 36419, 36420]:
                expected = [pos for pos in positions if pos <= start < pos + 16420]
                rows = list(f.fetch("long", start, start + 1))
                assert [r.reference_start for r in rows] == expected
                assert f.count("long", start, start + 1) == len(expected)
                for row in rows:
                    assert row.cigarstring == cigar
                    assert row.query_sequence == sequence
                    assert bytes(row.query_qualities) == bytes([35]) * len(sequence)
