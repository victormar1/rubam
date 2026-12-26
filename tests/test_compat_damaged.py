"""Files that are damaged, or at the limits of their format, in `rubam.compat.pysam`."""
import gzip
import struct
import subprocess
import sys

import pytest

from rubam.compat import pysam

LENGTH = 2000
READS = 3000


def write(path, mode, reads, options=()):
    header = {"SQ": [{"SN": "chr1", "LN": LENGTH}]}
    with pysam.AlignmentFile(path, mode, header=header, format_options=list(options)) as out:
        for read in reads:
            out.write(pysam.AlignedSegment.fromstring(read, out.header))


def records(path, **options):
    with pysam.AlignmentFile(path, check_sq=False, **options) as file:
        return [read.to_string() for read in file]


@pytest.fixture
def blocks(tmp_path):
    """The BGZF blocks of a BAM file."""
    path = tmp_path / "whole.bam"
    line = "read%d\t0\tchr1\t%d\t60\t8M\t*\t0\t0\tACGTTGCA\tIIIIIIII"
    write(str(path), "wb", [line % (i, i % 1900 + 1) for i in range(READS)])
    data, found = path.read_bytes(), []
    while data:
        size = struct.unpack_from("<H", data, 16)[0] + 1
        found.append(bytearray(data[:size]))
        data = data[size:]
    assert len(found) > 3
    return found


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("size", [0, 12, 70_000])
def test_the_size_of_a_block_is_wrong(blocks, tmp_path, size, threads):
    blocks[1][-4:] = struct.pack("<I", size)
    path = tmp_path / "wrong.bam"
    path.write_bytes(b"".join(blocks))
    assert len(records(str(path), threads=threads)) == READS


@pytest.mark.parametrize("threads", [1, 4])
def test_closing_tells_that_a_block_was_lost(blocks, tmp_path, threads):
    blocks[1][60] ^= 0xFF
    path = tmp_path / "lost.bam"
    path.write_bytes(b"".join(blocks))
    file = pysam.AlignmentFile(str(path), threads=threads)
    with pytest.raises(OSError, match="truncated file"):
        for _ in file:
            pass
    with pytest.raises(OSError, match="Closing failed"):
        file.close()
    assert file.closed


@pytest.fixture
def messages(capfd):
    """What was written on the standard error, outside of Python."""
    return lambda: capfd.readouterr().err


@pytest.mark.filterwarnings("ignore:no BGZF EOF marker")
@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_the_end_is_missing(blocks, tmp_path, messages, kind):
    path = tmp_path / ("whole." + kind)
    if kind == "cram":
        write(str(path), "wc", records(str(tmp_path / "whole.bam")))
        # Readers look for it.
        pysam.index(str(path))
    size = {"bam": 28, "cram": 38}[kind]
    cut = tmp_path / ("cut." + kind)
    cut.write_bytes(path.read_bytes()[:-size])
    messages()
    assert len(records(str(path))) == READS
    assert messages() == ""
    assert len(records(str(cut), ignore_truncation=True)) == READS
    assert "EOF marker is absent" in messages()
    pysam.set_verbosity(0)
    try:
        assert len(records(str(cut), ignore_truncation=True)) == READS
    finally:
        pysam.set_verbosity(3)
    assert messages() == ""


@pytest.mark.filterwarnings("ignore:no BGZF EOF marker")
def test_the_end_is_looked_for_at_each_opening(blocks, tmp_path, messages):
    path = tmp_path / "cut.bam"
    path.write_bytes(b"".join(blocks)[:-28])
    messages()
    with pysam.AlignmentFile(str(path), ignore_truncation=True) as file:
        for _ in range(2):
            next(file.fetch(until_eof=True, multiple_iterators=True))
    assert messages().count("[W::bam_hdr_read] EOF marker is absent") == 3


@pytest.mark.parametrize("cut", [0, 28])
def test_the_standard_input_can_be_a_file(blocks, tmp_path, cut):
    path = tmp_path / "input.bam"
    data = b"".join(blocks)
    path.write_bytes(data[: len(data) - cut])
    code = """if 1:
        from rubam.compat import pysam
        try:
            print(sum(1 for _ in pysam.AlignmentFile("-")))
        except OSError as e:
            print(e)
    """
    with open(path, "rb") as source:
        out = subprocess.check_output([sys.executable, "-c", code], stdin=source, timeout=60)
    assert out.decode().strip() == ("no BGZF EOF marker; file may be truncated" if cut else str(READS))


@pytest.mark.parametrize("size", [0, 2, 4])
@pytest.mark.parametrize("version", ["2.1", "3.0"])
def test_the_size_of_a_cram_container_is_wrong(tmp_path, version, size):
    path = str(tmp_path / "a.cram")
    reads = ["read\t0\tchr1\t9\t60\t4M\t*\t0\t0\tACGT\tIIII"]
    write(path, "wc", reads, [b"version=" + version.encode()])
    assert records(path) == reads
    pysam.index(path)
    with gzip.open(path + ".crai") as index:
        start = int(index.readline().split()[3])
    with open(path, "r+b") as file:
        file.seek(start)
        file.write(struct.pack("<i", size))
    with pytest.raises(OSError):
        records(path)


@pytest.mark.parametrize("tag", ["", "\tNM:i:1", "\tXX:Z:"])
def test_a_null_byte_ends_a_sam_line(tmp_path, tag):
    path = tmp_path / "a.sam"
    read = "q\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII" + tag
    path.write_bytes(("@SQ\tSN:chr1\tLN:100\n" + read + "\0\n").encode())
    assert records(str(path)) == [read]
    path.write_bytes(("@SQ\tSN:chr1\tLN:100\n" + read + "\0\0\n").encode())
    with pytest.raises(OSError):
        records(str(path))


@pytest.mark.parametrize("wrong, reason", [
    ("0\tchr1\t1\t9\t3M\t*\t0\t0\tACGT\tIIII", "CIGAR and query sequence are of different length"),
    ("0\tchr1\t1\t9\t4M\t*\t0\t0\tACGT\tII", "SEQ and QUAL are of different length"),
    ("0\tchr1\t1\t9\t4\t*\t0\t0\tACGT\tIIII", "No CIGAR operations"),
    ("0\tchr1\t1\t9\t2MM\t*\t0\t0\tACGT\tIIII", "CIGAR length invalid at position 2"),
    ("0\tchr1\t1\t9\t4Y\t*\t0\t0\tACGT\tIIII", "Unrecognized CIGAR operator"),
    ("0\tchr1\t1\t9\t4M\t*\t0\t0\tACGT\tIIII\tNM:i", "Incomplete aux field"),
])
def test_what_is_wrong_in_a_line_is_told(tmp_path, messages, wrong, reason):
    path = tmp_path / "a.sam"
    right = "r\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
    path.write_text("@SQ\tSN:chr1\tLN:100\n" + right + "r\t" + wrong + "\n")
    with pytest.raises(OSError):
        records(str(path))
    errors = messages()
    assert reason in errors
    assert "[W::sam_read1_sam] Parse error at line 3" in errors


@pytest.mark.parametrize("line, warning", [
    ("0\tchr1\t1\t9\t*\t*\t0", "mapped query must have a CIGAR"),
    ("0\tchr1\t0\t9\t4M\t*\t0", "mapped query cannot have zero coordinate"),
    ("0\tchr1\t1\t9\t4M\t=\t0", "mapped mate cannot have zero coordinate"),
    ("0\tnone\t1\t9\t4M\t*\t0", 'unrecognized reference name "none"'),
    ("0\tchr1\t1\t9\t4M\tnone\t1", 'unrecognized mate reference name "none"'),
])
def test_what_is_changed_in_a_line_is_told(tmp_path, messages, line, warning):
    path = tmp_path / "a.sam"
    path.write_text("@SQ\tSN:chr1\tLN:100\nr\t" + line + "\t0\tACGT\tIIII\n")
    assert len(records(str(path))) == 1
    assert "[W::sam_parse1] %s; treated as unmapped" % warning in messages()


@pytest.mark.parametrize("version", ["2.1", "3.0", "3.1"])
def test_cram_records_without_a_sequence(tmp_path, version):
    path = str(tmp_path / "bare.cram")
    reads = ["read\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"]
    write(path, "wc", reads, [b"version=" + version.encode()])
    assert records(path) == reads
    # Other readers want the encoding of the qualities.
    with open(path, "rb") as file:
        assert b"QS" in file.read()


@pytest.mark.parametrize("cigar, start", [("10M5D", 1990), ("9M1D1M9D", 1990), ("10M100N", 1985)])
@pytest.mark.parametrize("tags", ["", "\tNM:i:5"])
def test_cram_reads_that_go_past_the_reference(tmp_path, cigar, start, tags):
    path = str(tmp_path / "past.cram")
    reads = ["read\t0\tchr1\t%d\t60\t%s\t*\t0\t0\tACGTTGCAAC\tIIIIIIIIII%s" % (start, cigar, tags)]
    write(path, "wc", reads)
    assert records(path) == reads


@pytest.mark.parametrize("threads", [1, 3])
def test_cram_partial_head_keeps_the_rest_of_the_slice(tmp_path, threads):
    path = str(tmp_path / "partial.cram")
    reads = ["r%d\t0\tchr1\t%d\t60\t4M\t*\t0\t0\tACGT\tIIII" % (i, i + 1) for i in range(10)]
    write(path, "wc", reads, [b"seqs_per_slice=5"])
    with pysam.AlignmentFile(path, threads=threads) as file:
        assert not file.find_introns(file.head(2, multiple_iterators=False))
        assert [read.to_string() for read in file] == reads[2:]
    with pysam.AlignmentFile(path, threads=threads) as file:
        assert file.count(until_eof=True) == len(reads)
        assert next(file, None) is None
        assert list(file) == []


@pytest.mark.parametrize("threads", [1, 3])
@pytest.mark.parametrize("per_slice, per_container", [(1, 1), (1, 2), (2, 1)])
def test_cram_fetch_at_a_zero_span_read(tmp_path, threads, per_slice, per_container):
    path = str(tmp_path / "placed.cram")
    reads = [
        "first\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
        "clip\t0\tchr1\t31\t60\t4S\t*\t0\t0\tACGT\tIIII",
        "next\t0\tchr1\t50\t60\t4M\t*\t0\t0\tACGT\tIIII",
    ]
    write(path, "wc", reads, [
        b"seqs_per_slice=%d" % per_slice,
        b"slices_per_container=%d" % per_container,
    ])
    pysam.index(path)
    with gzip.open(path + ".crai", "rt") as index:
        spans = [tuple(map(int, row.split()[1:3])) for row in index]
    assert any(first <= 31 < first + span for first, span in spans)
    with pysam.AlignmentFile(path, threads=threads) as file:
        assert [r.query_name for r in file.fetch("chr1", 30, 31)] == ["clip"]
        assert not list(file.fetch("chr1", 31, 32))


@pytest.mark.parametrize("field", range(1, 11))
def test_a_null_byte_ends_a_sam_field(tmp_path, field):
    fields = ["q", "0", "chr1", "10", "60", "4M", "*", "0", "0", "ACGT", "IIII"]
    fields[field] = fields[field][:1] + "\0" + fields[field][1:]
    path = tmp_path / "a.sam"
    path.write_bytes(("@SQ\tSN:chr1\tLN:100\n" + "\t".join(fields) + "\n").encode())
    with pysam.AlignmentFile(str(path)) as file, pytest.raises(OSError):
        list(file)


def test_a_null_byte_ends_a_sequence(tmp_path):
    path = tmp_path / "a.fq"
    path.write_bytes(b"@a\nAC\0GT\n+\nIIIII\n@b\nACGT\n+\nIIII\n")
    with pysam.FastxFile(str(path)) as file:
        assert [(read.name, read.sequence) for read in file] == [("a", "AC"), ("b", "ACGT")]
