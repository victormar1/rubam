"""Alignment results checked against samtools and pysam on hand-made BAMs."""
import os
import struct
import subprocess
import sys

import pytest
import rubam

SEQ16 = "=ACMGRSVTWYHKDBN"
REFS = [("chr1", 1000), ("HLA-A*01:01:01:01", 500), ("HLA:B", 300)]


STRUCT = {"c": "b", "C": "B", "s": "h", "S": "H", "i": "i", "I": "I", "f": "f"}


def _tag(name, code, value):
    out = name.encode() + code.encode()
    if code in "ZH":
        return out + value.encode() + b"\0"
    if code == "A":
        return out + value.encode()
    if code == "B":
        subtype, values = value
        return out + subtype.encode() + struct.pack(
            f"<i{len(values)}{STRUCT[subtype]}", len(values), *values)
    return out + struct.pack("<" + STRUCT[code], value)


def _record(name, *, flag=0, tid=0, pos=100, mapq=60, cigar=((0, 4),), seq="ACGT",
            qual=(30, 30, 30, 30), tags=(), mate=(-1, -1), tlen=0):
    qname = name.encode() + b"\0"
    packed = bytearray((len(seq) + 1) // 2)
    for i, base in enumerate(seq):
        packed[i // 2] |= SEQ16.index(base) << (0 if i % 2 else 4)
    quality = bytes([255] * len(seq)) if qual is None else bytes(qual)
    body = struct.pack("<iiBBHHHiiii", tid, pos, len(qname), mapq, 4680, len(cigar), flag,
                       len(seq), mate[0], mate[1], tlen)
    body += qname + b"".join(struct.pack("<I", n << 4 | op) for op, n in cigar)
    body += bytes(packed) + quality + b"".join(_tag(*t) for t in tags)
    return struct.pack("<i", len(body)) + body


def _bam(path, records, *, text=None, index=True, eof=True):
    text = text if text is not None else "@HD\tVN:1.6\tSO:coordinate\n" + "".join(
        f"@SQ\tSN:{n}\tLN:{l}\n" for n, l in REFS)
    text = text.encode()
    raw = b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", len(REFS))
    for name, length in REFS:
        raw += struct.pack("<i", len(name) + 1) + name.encode() + b"\0" + struct.pack("<i", length)
    with rubam.BGZFile(str(path), "wb") as out:
        out.write(raw + b"".join(records))
    if not eof:
        data = path.read_bytes()
        path.write_bytes(data[:-28])
    if index:
        rubam.tools.index(str(path))
    return str(path)


def _records(path, **kwargs):
    with rubam.AlignmentFile(str(path)) as bam:
        return list(bam.fetch(until_eof=True, **kwargs))


# MAPQ 255 is a value, not an absence ------------------------------------------

@pytest.fixture
def star_bam(tmp_path):
    """Unique STAR alignments carry MAPQ 255."""
    return _bam(tmp_path / "star.bam", [
        _record("unique", mapq=255), _record("multi", mapq=3), _record("zero", mapq=0)])


def test_mapq_255_passes_the_quality_filters(star_bam):
    assert rubam.count_reads(star_bam, "chr1", 1, 1000, min_mapq=30) == 1
    assert rubam.tools.view(star_bam, min_mapq=30, count_only=True) == 1
    assert rubam.get_depths(star_bam, "chr1", 101, 104, min_mapq=30)[1] == [1, 1, 1, 1]
    assert len(rubam.view(star_bam, min_mapq=30)) == 1


def test_mapq_255_reaches_the_pileup(star_bam):
    with rubam.AlignmentFile(star_bam) as bam:
        depths = [column.nsegments for column in bam.pileup("chr1", 100, 104, min_mapq=30)]
    assert depths == [1, 1, 1, 1]


def test_mapq_255_survives_a_round_trip(star_bam, tmp_path):
    assert [r.mapping_quality for r in _records(star_bam)] == [255, 3, 0]
    output = tmp_path / "copy.bam"
    rubam.tools.view(star_bam, output=str(output))
    assert [r.mapping_quality for r in _records(output)] == [255, 3, 0]


def test_reads_without_qualities_count_in_the_depth(tmp_path):
    path = _bam(tmp_path / "noqual.bam", [_record("a", qual=None), _record("b")])
    assert rubam.get_depths(path, "chr1", 101, 104)[1] == [2, 2, 2, 2]


def test_reads_without_bases_have_no_quality(tmp_path):
    path = _bam(tmp_path / "nobase.bam", [_record("a", seq="", qual=()), _record("b")])
    assert rubam.get_depths(path, "chr1", 101, 104, min_bq=0)[1] == [2, 2, 2, 2]
    assert rubam.get_depths(path, "chr1", 101, 104)[1] == [1, 1, 1, 1]


# Records ------------------------------------------------------------------------

def test_hard_clips_are_not_part_of_the_sequence(tmp_path):
    path = _bam(tmp_path / "clip.bam", [
        _record("a", cigar=((5, 7), (4, 1), (0, 2), (4, 1), (5, 3)))])
    read = _records(path)[0]
    assert (read.query_alignment_start, read.query_alignment_end) == (1, 3)
    assert read.query_alignment_sequence == "CG"
    assert read.infer_query_length() == 4
    assert read.infer_read_length() == 14
    assert read.get_aligned_pairs() == [(0, None), (1, 100), (2, 101), (3, None)]


def test_a_placed_unmapped_read_covers_nothing(tmp_path):
    path = _bam(tmp_path / "placed.bam", [_record("a", flag=4, cigar=())])
    read = _records(path)[0]
    assert (read.reference_start, read.reference_end, read.reference_length) == (100, None, None)


def test_tag_types_survive_a_dict_round_trip(tmp_path):
    tags = [("NM", "C", 3), ("XA", "A", "x"), ("XF", "f", 1.5), ("RG", "Z", "12"),
            ("XH", "H", "1AE3"), ("XB", "B", ("s", (-1, 2)))]
    path = _bam(tmp_path / "tags.bam", [_record("a", tags=tags)])
    with rubam.AlignmentFile(path) as bam:
        read = next(iter(bam))
        copy = rubam.AlignedSegment.from_dict(bam.header, read.to_dict())
    assert copy.to_string() == read.to_string()
    line = read.to_string().split("\t")[11:]
    assert line == ["NM:i:3", "XA:A:x", "XF:f:1.5", "RG:Z:12", "XH:H:1AE3", "XB:B:s,-1,2"]


def test_setting_a_tag_to_none_removes_it(tmp_path):
    path = _bam(tmp_path / "tags.bam", [_record("a", tags=[("NM", "C", 3)])])
    read = _records(path)[0]
    read.set_tag("NM", None)
    assert not read.has_tag("NM")


@pytest.mark.parametrize("line", [
    "read\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACG\tIIII",
    "read\t0\tchr1\t10\t60\t5M\t*\t0\t0\tACGT\tIIII",
    "read\t0\tmissing\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "read\tzero\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "read\t0\tchr1",
])
def test_invalid_sam_lines_are_refused(tmp_path, line):
    with rubam.AlignmentFile(_bam(tmp_path / "h.bam", [])) as bam:
        with pytest.raises(ValueError):
            rubam.AlignedSegment.fromstring(line, bam.header)


# Regions ------------------------------------------------------------------------

@pytest.fixture
def region_bam(tmp_path):
    return _bam(tmp_path / "regions.bam", [
        _record("a", pos=10), _record("b", pos=990),
        _record("hla", tid=1, pos=20), _record("colon", tid=2, pos=30)])


def test_view_returns_sam_lines_for_a_region(region_bam):
    lines = rubam.view(region_bam, region="chr1:1-50")
    assert [line.split("\t")[:6] for line in lines] == [["a", "0", "chr1", "11", "60", "4M"]]


def test_an_open_region_runs_to_the_end_of_the_contig(region_bam):
    rows = [line.split("\t") for line in rubam.depth(region_bam, region="chr1:900").splitlines()]
    assert [(p, d) for _, p, d in rows if d != "0"] == [(str(p), "1") for p in range(991, 995)]


@pytest.mark.parametrize("region, name", [
    ("HLA-A*01:01:01:01", "hla"), ("HLA-A*01:01:01:01:1-50", "hla"), ("HLA:B", "colon")])
def test_contig_names_may_contain_colons(region_bam, region, name):
    assert [line.split("\t")[0] for line in rubam.view(region_bam, region=region)] == [name]
    assert rubam.tools.view(region_bam, region=region, count_only=True) == 1


@pytest.mark.parametrize("region", ["chr1:900", "chr1:900-", "chr1:900-2000000000"])
def test_a_region_may_end_after_its_contig(region_bam, region):
    assert rubam.tools.view(region_bam, region=region, count_only=True) == 1
    assert [line.split("\t")[0] for line in rubam.view(region_bam, region=region)] == ["b"]
    assert rubam.count_reads(region_bam, "chr1", 900, 2_000_000_000) == 1


# Files --------------------------------------------------------------------------

def test_the_open_input_cannot_be_overwritten(star_bam):
    before = open(star_bam, "rb").read()
    with rubam.AlignmentFile(star_bam) as source:
        with pytest.raises((ValueError, OSError)):
            rubam.AlignmentFile(star_bam, "wb", template=source)
    assert open(star_bam, "rb").read() == before
    for action in (
        lambda: rubam.tools.view(star_bam, output=star_bam),
        lambda: rubam.tools.sort(star_bam, star_bam),
        lambda: rubam.tools.merge([star_bam, star_bam], star_bam),
    ):
        with pytest.raises((ValueError, OSError)):
            action()
        assert open(star_bam, "rb").read() == before


def test_an_unsorted_file_is_not_indexed(tmp_path):
    path = _bam(tmp_path / "unsorted.bam", [_record("a", pos=500), _record("b", pos=10)], index=False)
    with pytest.raises((ValueError, OSError)):
        rubam.tools.index(path)
    assert not (tmp_path / "unsorted.bam.bai").exists()


def test_a_truncated_file_is_reported(tmp_path):
    path = _bam(tmp_path / "cut.bam", [_record("a")], index=False, eof=False)
    result = subprocess.run(
        [sys.executable, "-c",
         f"import rubam; print(rubam.tools.view({path!r}, count_only=True))"],
        capture_output=True, text=True)
    assert result.stdout.strip() == "1"
    assert "EOF" in result.stderr


def test_indexing_a_fasta_again_replaces_the_index(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_bytes(b">chr1\nACGTACGT\n")
    rubam.tools.faidx(str(fasta))
    fasta.write_bytes(b">other\nGG\n>chr1\nTTTTCCCC\n")
    rubam.tools.faidx(str(fasta))
    assert rubam.tools.faidx(str(fasta), region="chr1:1-4") == "TTTT"


def test_calmd_builds_the_fasta_index(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_bytes(b"".join(b">%s\n%s\n" % (n.encode(), b"ACGT" * (l // 4)) for n, l in REFS))
    path = _bam(tmp_path / "in.bam", [_record("a", seq="ACTT")])
    rubam.tools.calmd(path, str(fasta), output=str(tmp_path / "out.bam"))
    assert dict(_records(tmp_path / "out.bam")[0].get_tags()) == {"NM": 1, "MD": "2G1"}


def test_header_text_is_kept_as_written(tmp_path):
    text = ("@HD\tVN:1.6\tSO:coordinate\n"
            + "".join(f"@SQ\tSN:{n}\tLN:{l}\tM5:abc\n" for n, l in REFS)
            + "@RG\tID:1\tSM:s\n@CO\tfree\ttext\n")
    path = _bam(tmp_path / "header.bam", [_record("a")], text=text)
    with rubam.AlignmentFile(path) as bam:
        assert str(bam.header) == text


def test_repeated_programs_are_kept_under_a_new_id(tmp_path):
    text = ("@HD\tVN:1.6\n" + "".join(f"@SQ\tSN:{n}\tLN:{l}\n" for n, l in REFS)
            + "@PG\tID:bwa\tCL:one\n@PG\tID:bwa\tCL:two\n"
            + "@PG\tID:bwa-1\tPP:bwa\n@CO\tnote\n")
    source = _bam(tmp_path / "in.bam", [_record("a")], text=text)
    output = str(tmp_path / "out.bam")
    rubam.tools.sort(source, output)
    with rubam.AlignmentFile(output) as bam:
        lines = str(bam.header).splitlines()
    assert lines[-4:] == ["@PG\tID:bwa\tCL:one", "@PG\tID:bwa-2\tCL:two",
                          "@PG\tID:bwa-1\tPP:bwa", "@CO\tnote"]


def test_header_values_may_hold_accents(tmp_path):
    text = ("@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{n}\tLN:{l}\n" for n, l in REFS)
            + "@RG\tID:a\tDS:prélevé à Évry\n@PG\tID:p\tCL:é\n")
    source = _bam(tmp_path / "in.bam", [_record("a")], text=text)
    output = str(tmp_path / "out.bam")
    rubam.tools.sort(source, output)
    for path in (source, output):
        with rubam.AlignmentFile(path) as bam:
            assert str(bam.header) == text


# Outputs ----------------------------------------------------------------------

def _names(path):
    return [read.query_name for read in _records(path)]


def test_a_link_keeps_its_target_when_the_run_fails(tmp_path, star_bam):
    target, link = tmp_path / "target.bam", tmp_path / "link.bam"
    broken = _bam(tmp_path / "broken.bam", [_record("a")], index=False, eof=False)
    target.write_bytes(b"previous")
    try:
        link.symlink_to(target)
    except OSError:
        pytest.skip("links need a privilege here")
    with pytest.raises(OSError):
        rubam.tools.sort(broken, str(link))
    assert target.read_bytes() == b"previous"
    rubam.tools.sort(star_bam, str(link))
    assert link.is_symlink() and _names(target) == ["unique", "multi", "zero"]


def test_a_write_protected_output_is_refused(tmp_path, star_bam):
    output = tmp_path / "out.bam"
    output.write_bytes(b"previous")
    output.chmod(0o444)
    if os.access(output, os.W_OK):
        pytest.skip("this user can write everywhere")
    with pytest.raises(OSError):
        rubam.tools.sort(star_bam, str(output))
    assert output.read_bytes() == b"previous"
    output.chmod(0o644)


def test_a_write_only_output_is_replaced(tmp_path, star_bam):
    output = tmp_path / "out.bam"
    output.write_bytes(b"previous")
    output.chmod(0o200)
    assert rubam.tools.view(star_bam, output=str(output)) == 3
    output.chmod(0o644)
    assert _names(output) == ["unique", "multi", "zero"]


def test_outputs_may_be_discarded_or_open_elsewhere(tmp_path, star_bam):
    assert rubam.tools.view(star_bam, output=os.devnull) == 3
    output = tmp_path / "out.bam"
    output.write_bytes(b"previous")
    with open(output, "rb"):
        rubam.tools.sort(star_bam, str(output))
    assert _names(output) == ["unique", "multi", "zero"]
    assert not list(tmp_path.glob(".tmp*"))


@pytest.mark.skipif(not os.path.exists("/dev/stdout"), reason="needs /dev/stdout")
def test_a_redirected_standard_output_is_not_replaced(tmp_path, star_bam):
    code = ("import rubam, sys; rubam.tools.view(sys.argv[1], output='/dev/stdout');"
            "print('end', flush=True)")
    log = tmp_path / "log"
    with open(log, "wb") as out:
        subprocess.run([sys.executable, "-c", code, star_bam], stdout=out, check=True)
    assert b"end" in log.read_bytes()


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs named pipes")
def test_a_named_pipe_can_be_read(tmp_path, star_bam):
    pipe = tmp_path / "pipe"
    os.mkfifo(pipe)
    code = "import rubam, sys; print(rubam.tools.view(sys.argv[1], count_only=True))"
    reader = subprocess.Popen([sys.executable, "-c", code, str(pipe)],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    feeder = subprocess.Popen(["sh", "-c", 'cat "$1" > "$2"', "sh", star_bam, str(pipe)])
    try:
        out, err = reader.communicate(timeout=60)
    finally:
        reader.kill()
        feeder.kill()
    assert (out.strip(), err) == (b"3", b"")


# FASTA regions ------------------------------------------------------------------

@pytest.mark.parametrize("region, expected", [
    ("HLA*01:01", "GGGGCCCC"), ("HLA*01:01:3-6", "GGCC"), ("HLA*01", "ACGTACGT"),
    ("HLA*01:01-2", "AC"), ("HLA*01:7-", "GT"), ("HLA*01:1-1,000", "ACGTACGT")])
def test_fasta_regions_follow_the_contig_names(tmp_path, region, expected):
    fasta = tmp_path / "hla.fa"
    fasta.write_bytes(b">HLA*01\nACGTACGT\n>HLA*01:01\nGGGGCCCC\n")
    assert rubam.tools.faidx(str(fasta), region=region) == expected
    with rubam.FastaFile(str(fasta)) as reference:
        assert reference.fetch(region=region) == expected


# Reads ------------------------------------------------------------------------

def test_a_read_without_a_name_is_written_with_a_star(tmp_path):
    path = _bam(tmp_path / "a.bam", [_record("*")])
    with rubam.AlignmentFile(path) as bam:
        read = next(iter(bam))
        copy = rubam.AlignedSegment.from_dict(bam.header, dict(read.to_dict(), name=""))
    assert copy.to_string() == read.to_string()
    assert copy.to_string().startswith("*\t0\t")


def test_a_refused_change_leaves_the_read(tmp_path):
    # 9 is the first CIGAR operation that does not exist
    path = _bam(tmp_path / "a.bam", [_record("a", cigar=((9, 4),))], index=False)
    read = _records(path)[0]
    with pytest.raises(OSError):
        read.mapping_quality = 1
    assert (read.query_name, read.mapping_quality, read.query_sequence) == ("a", 60, "ACGT")
