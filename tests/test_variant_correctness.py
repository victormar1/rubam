"""VCF and BCF results checked against bcftools on hand-made records."""
import gzip
import os
import pathlib
import struct
import tempfile

import pytest
import rubam
from rubam.tools import bcftools

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=LowQual,Description="Low quality">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate count">
##INFO=<ID=AD,Number=R,Type=Integer,Description="Allele depth">
##INFO=<ID=NOTE,Number=1,Type=String,Description="Text">
##INFO=<ID=FL,Number=0,Type=Flag,Description="Flag">
##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
"""
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
REFERENCE = b">chr1\nGCTACACACACATTT\n"


def _vcf(path, rows, *, samples=(), header=HEADER):
    columns = COLUMNS + ("\tFORMAT\t" + "\t".join(samples) if samples else "")
    lines = [row if isinstance(row, str) else "\t".join(map(str, row)) for row in rows]
    path.write_bytes((header + columns + "\n" + "".join(line + "\n" for line in lines)).encode())
    return str(path)


def _site(pos, ref, alt, info=".", *, chrom="chr1", name="."):
    return (chrom, pos, name, ref, alt, ".", ".", info)


def _body(path):
    if str(path).endswith((".gz", ".bcf")):
        plain = str(path) + ".txt.vcf"
        bcftools.view(str(path), output=plain, output_type="v")
        path = plain
    with open(path, encoding="utf-8", newline="") as text:
        return [line.rstrip("\n").split("\t") for line in text if not line.startswith("#")]


def _view(source, tmp_path, region):
    output = tmp_path / "view.vcf"
    bcftools.view(source, region=region, output=str(output))
    return [(row[0], int(row[1])) for row in _body(output)]


# Text ---------------------------------------------------------------------------

@pytest.mark.parametrize("extension", ["vcf", "vcf.gz", "bcf"])
def test_text_values_are_not_rewritten(tmp_path, extension):
    info = "NOTE=100%25_a%3Db,FL"
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C", "NOTE=100%25_a%3Db;FL")])
    output = tmp_path / f"out.{extension}"
    bcftools.view(source, output=str(output))
    assert _body(output)[0][7] == info.replace(",", ";")


def test_the_output_format_follows_the_extension(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C")])
    for name, magic in (("o.vcf", b"##"), ("o.vcf.gz", b"\x1f\x8b"), ("o.bcf", b"\x1f\x8b")):
        bcftools.view(source, output=str(tmp_path / name))
        assert (tmp_path / name).read_bytes()[:2] == magic
        with rubam.VariantFile(str(tmp_path / name)) as variants:
            assert [record.pos for record in variants] == [5]


@pytest.fixture(params=["disk", "memory"])
def folder(request, tmp_path):
    if request.param == "disk":
        yield tmp_path
    elif os.path.isdir("/dev/shm"):
        with tempfile.TemporaryDirectory(dir="/dev/shm") as path:
            yield pathlib.Path(path)
    else:
        pytest.skip("needs /dev/shm")


def test_a_failure_leaves_the_previous_output(folder):
    source = _vcf(folder / "in.vcf", [_site(5, "A", "C"), "chr1\tbad\t.\tA\tC\t.\t.\t."])
    output = folder / "out.vcf"
    output.write_text("previous")
    for action in (bcftools.view, bcftools.sort, bcftools.norm):
        with pytest.raises((ValueError, OSError)):
            action(source, output=str(output))
        assert output.read_text() == "previous"
    assert sorted(p.name for p in folder.iterdir()) == ["in.vcf", "out.vcf"]


def test_the_input_cannot_be_its_own_output(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C")])
    before = open(source, "rb").read()
    for action in (
        lambda: bcftools.view(source, output=source),
        lambda: bcftools.sort(source, source),
        lambda: bcftools.norm(source, source),
        lambda: bcftools.concat([source, source], source),
    ):
        with pytest.raises((ValueError, OSError)):
            action()
        assert open(source, "rb").read() == before


# view ---------------------------------------------------------------------------

@pytest.fixture
def spans(tmp_path):
    return _vcf(tmp_path / "spans.vcf", [
        _site(10, "ACGT", "A"), _site(50, "N", "<DEL>", "END=80"),
        _site(90, "A", "C", "END=5"), _site(7, "A", "C", chrom="chr2")])


@pytest.mark.parametrize("region, expected", [
    ("chr1:13", [("chr1", 10)]),
    ("chr1:14-49", []),
    ("chr1:80-85", [("chr1", 50)]),
    ("chr1:90", [("chr1", 90)]),
    ("chr1:85-", [("chr1", 90)]),
    ("chr1:12,chr2", [("chr1", 10), ("chr2", 7)]),
])
def test_view_keeps_overlapping_records(spans, tmp_path, region, expected):
    assert _view(spans, tmp_path, region) == expected


def test_view_refuses_an_unknown_contig(spans, tmp_path):
    with pytest.raises((ValueError, OSError)):
        _view(spans, tmp_path, "chr9")


# sort and concat ------------------------------------------------------------------

def test_sort_keeps_undeclared_contigs_grouped(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [
        _site(9, "A", "C", chrom="z"), _site(5, "A", "C", chrom="a"), _site(3, "A", "C", chrom="z"),
        _site(8, "A", "C", chrom="chr2"), _site(2, "A", "C")])
    output = tmp_path / "sorted.vcf"
    bcftools.sort(source, str(output))
    assert [(r[0], r[1]) for r in _body(output)] == [
        ("chr1", "2"), ("chr2", "8"), ("z", "3"), ("z", "9"), ("a", "5")]


def test_concat_merges_the_declarations(tmp_path):
    extra = HEADER.replace("##contig=<ID=chr1", '##INFO=<ID=NEW,Number=1,Type=Integer,Description="New">\n##contig=<ID=chr1')
    first = _vcf(tmp_path / "a.vcf", [_site(1, "A", "C", "AC=1")])
    second = _vcf(tmp_path / "b.vcf", [_site(1, "A", "C", "NEW=4", chrom="chr2")], header=extra)
    output = tmp_path / "all.bcf"
    assert bcftools.concat([first, second], str(output)) == 2
    assert [row[7] for row in _body(output)] == ["AC=1", "NEW=4"]


def test_concat_refuses_conflicts(tmp_path):
    first = _vcf(tmp_path / "a.vcf", [_site(1, "A", "C", "AC=1")])
    typed = _vcf(tmp_path / "b.vcf", [_site(1, "A", "C", chrom="chr2")],
                 header=HEADER.replace("ID=AC,Number=A,Type=Integer", "ID=AC,Number=A,Type=String"))
    with pytest.raises((ValueError, OSError)):
        bcftools.concat([first, typed], str(tmp_path / "o.vcf"))
    other = _vcf(tmp_path / "c.vcf", [_site(1, "A", "C", chrom="chr2")])
    again = _vcf(tmp_path / "d.vcf", [_site(9, "A", "C")])
    with pytest.raises((ValueError, OSError)):
        bcftools.concat([first, other, again], str(tmp_path / "o.vcf"))


# norm ---------------------------------------------------------------------------

@pytest.fixture
def reference(tmp_path):
    path = tmp_path / "ref.fa"
    path.write_bytes(REFERENCE)
    return str(path)


@pytest.mark.parametrize("site, expected", [
    ((5, "CA", "TA"), (5, "C", "T")),
    ((5, "CAC", "CTT"), (6, "AC", "TT")),
    ((1, "GCTA", "GCTACAA"), (3, "T", "TACA")),
    ((1, "GC", "C"), (1, "GC", "C")),
    ((11, "CA", "C,CACA"), (11, "CA", "C,CACA")),
    ((5, "CAC", "."), (5, "C", ".")),
    ((5, "CA", "<DEL>"), (5, "CA", "<DEL>")),
    ((5, "CA", "C,*"), (5, "CA", "C,*")),
])
def test_norm_matches_bcftools(tmp_path, reference, site, expected):
    source = _vcf(tmp_path / "in.vcf", [_site(*site)])
    output = tmp_path / "out.vcf"
    bcftools.norm(source, str(output), reference=reference)
    row = _body(output)[0]
    assert (int(row[1]), row[3], row[4]) == expected


def test_norm_splits_then_sorts(tmp_path, reference):
    source = _vcf(tmp_path / "in.vcf", [_site(11, "CA", "C,CACA,CT", "AC=1,2,3;AD=9,1,2,3")])
    output = tmp_path / "out.vcf"
    bcftools.norm(source, str(output), reference=reference, multiallelic="-")
    assert [(r[1], r[3], r[4], r[7]) for r in _body(output)] == [
        ("3", "T", "TAC", "AC=2;AD=9,2"), ("11", "CA", "C", "AC=1;AD=9,1"),
        ("12", "A", "T", "AC=3;AD=9,3")]


def test_norm_moves_the_end_with_the_site(tmp_path, reference):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "CAC", "<DEL>,C", "END=14")])
    output = tmp_path / "out.vcf"
    bcftools.norm(source, str(output), reference=reference, multiallelic="-")
    assert [(r[1], r[3], r[4], r[7]) for r in _body(output)] == [
        ("3", "TAC", "T", "END=5"), ("5", "CAC", "<DEL>", "END=14")]


def test_norm_without_a_reference_does_not_trim(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "CA", "TA,C")])
    output = tmp_path / "out.vcf"
    bcftools.norm(source, str(output), multiallelic="-")
    assert [(r[1], r[3], r[4]) for r in _body(output)] == [("5", "CA", "TA"), ("5", "CA", "C")]


def test_norm_splits_the_genotype_fields(tmp_path):
    row = _site(5, "A", "C,G") + ("GT:PL", "1/2:1,2,3,4,5,6", "0|2:.")
    source = _vcf(tmp_path / "in.vcf", [row], samples=("s1", "s2"))
    output = tmp_path / "out.vcf"
    bcftools.norm(source, str(output), multiallelic="-")
    assert [r[9:] for r in _body(output)] == [["1/0:1,2,3", "0|0:."], ["0/1:1,4,6", "0|1:."]]


def test_norm_refuses_a_wrong_reference(tmp_path, reference):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "G", "T")])
    with pytest.raises((ValueError, OSError)):
        bcftools.norm(source, str(tmp_path / "out.vcf"), reference=reference)


# query and stats ------------------------------------------------------------------

def _query(source, tmp_path, text):
    output = tmp_path / "query.txt"
    bcftools.query(source, text, output=str(output))
    return output.read_text()


def test_query_reads_sites_and_genotypes(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [
        _site(5, "T", "A", "NOTE=a%3Bb") + ("GT:DP", "0/1:7", "./.:."),
        _site(6, "N", "<DEL>", "END=9") + ("GT", "1|1", ".")], samples=("s1", "s2"))
    assert _query(source, tmp_path, r"%POS\t%END\t%NOTE[\t%TGT]\n") == (
        "5\t5\ta%3Bb\tT/A\t./.\n6\t9\t.\t<DEL>|<DEL>\t.\n")
    assert _query(source, tmp_path, r"[%CHROM:%POS %SAMPLE=%GT\n]").splitlines() == [
        "chr1:5 s1=0/1", "chr1:5 s2=./.", "chr1:6 s1=1|1", "chr1:6 s2=."]


def test_query_refuses_an_unclosed_loop(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C") + ("GT", "0/1")], samples=("s1",))
    with pytest.raises((ValueError, OSError)):
        _query(source, tmp_path, r"%POS[\t%GT\n")


def test_stats_classify_each_allele(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [
        _site(1, "A", "."), _site(2, "A", "G"), _site(3, "A", "G,AT"), _site(4, "AC", "GT"),
        _site(5, "AC", "A"), _site(6, "N", "<DEL>"), _site(7, "A", "C")])
    found = bcftools.stats(source)
    assert {key: found[key] for key in (
        "total_records", "no_alts", "snps", "mnps", "indels", "transitions", "transversions")} == {
        "total_records": 7, "no_alts": 1, "snps": 3, "mnps": 1, "indels": 2,
        "transitions": 2, "transversions": 1}


# VariantFile ----------------------------------------------------------------------

@pytest.mark.parametrize("extension", ["vcf.gz", "bcf"])
def test_an_end_before_the_position_is_ignored(tmp_path, extension):
    source = _vcf(tmp_path / "in.vcf", [
        _site(50, "N", "<DEL>", "END=80"), _site(90, "ACG", "A", "END=5"), _site(95, "A", "C")])
    output = tmp_path / f"out.{extension}"
    bcftools.view(source, output=str(output))
    bcftools.index(str(output), csi=extension == "bcf")
    with rubam.VariantFile(str(output)) as variants:
        assert [r.pos for r in variants.fetch("chr1", 91, 92)] == [90]
        assert [r.pos for r in variants.fetch("chr1", 78, 79)] == [50]
        assert [r.stop for r in variants.fetch("chr1", 0, 1000)] == [80, 92, 95]


def test_an_unsorted_file_is_not_indexed(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(50, "A", "C"), _site(5, "A", "C")])
    for name in ("out.vcf.gz", "out.bcf"):
        bcftools.view(source, output=str(tmp_path / name))
        with pytest.raises((ValueError, OSError)):
            bcftools.index(str(tmp_path / name), csi=name.endswith("bcf"))


def test_info_values_follow_the_declared_type(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C,G", "FL")])
    output = tmp_path / "out.vcf"
    with rubam.VariantFile(source) as variants:
        record = next(iter(variants))
        record.set_info("AC", [1, 2])
        record.set_info("AF", [0.5, 0.25])
        record.set_info("NOTE", "50% a;b=c")
        record.set_info("FL", False)
        for key, value, error in (
            ("END", [1, 2], ValueError), ("AC", ["x", "y"], TypeError), ("END", 2**31, ValueError)):
            with pytest.raises(error):
                record.set_info(key, value)
        with rubam.VariantFile(str(output), "w", header=variants.header) as out:
            out.write(record)
    info = dict(item.split("=", 1) for item in _body(output)[0][7].split(";"))
    assert info == {"AC": "1,2", "AF": "0.5,0.25", "NOTE": "50% a%3Bb=c"}
    with rubam.VariantFile(str(output)) as variants:
        assert next(iter(variants)).info["NOTE"] == "50% a;b=c"


def test_dropped_trailing_fields_are_missing(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C") + ("GT:DP", "0/1")], samples=("s1",))
    with rubam.VariantFile(source) as variants:
        assert next(iter(variants)).samples["s1"]["DP"] is None


def test_every_identifier_is_kept(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C", name="rs1;rs2")])
    with rubam.VariantFile(source) as variants:
        assert next(iter(variants)).id == "rs1;rs2"


def test_new_record_writes_its_end(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [])
    with rubam.VariantFile(source) as variants:
        record = variants.new_record(contig="chr1", start=9, stop=40, alleles=("N", "<DEL>"))
        assert (record.pos, record.stop) == (10, 40)
        assert record.info["END"] == 40


def test_tabix_uses_the_reference_length_when_end_is_before_the_position(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(90, "ACG", "A", "END=5")])
    bgzip = tmp_path / "in.vcf.gz"
    bcftools.view(source, output=str(bgzip))
    bcftools.index(str(bgzip))
    with rubam.TabixFile(str(bgzip)) as tabix:
        assert len(list(tabix.fetch("chr1", 91, 92))) == 1


def _bcf_info_lengths(path):
    """Number of stored elements of each INFO field of the first BCF record."""
    with rubam.BGZFile(str(path), "rb") as raw:
        data = bytes(raw.read())
    at = 9 + int.from_bytes(data[5:9], "little") + 8  # magic, header, record sizes
    n_info, n_allele = struct.unpack_from("<HH", data, at + 16)
    at += 24

    def typed():
        nonlocal at
        kind, length = data[at] & 15, data[at] >> 4
        at += 1 + length * {0: 0, 1: 1, 2: 2, 3: 4, 5: 4, 7: 1}[kind]
        return length if kind else 0

    for _ in range(1 + n_allele + 1):  # ID, alleles, FILTER
        typed()
    return [(typed(), typed())[1] for _ in range(n_info)]


def test_missing_info_values_are_not_stored_as_flags(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C", "AC=.;AF=.;NOTE=.;FL")])
    output = tmp_path / "out.bcf"
    bcftools.view(source, output=str(output))
    assert _bcf_info_lengths(output) == [1, 1, 1, 0]
    assert _body(output)[0][7] == "AC=.;AF=.;NOTE=.;FL"


@pytest.mark.parametrize("name", ["a.vcf", "a.vcf.gz"])
@pytest.mark.parametrize("threads", [1, 4])
def test_the_last_line_may_lack_its_newline(tmp_path, name, threads):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C"), _site(6, "A", "C")])
    with open(source, "rb") as text:
        data = text.read().rstrip(b"\n")
    path = tmp_path / name
    path.write_bytes(gzip.compress(data) if name.endswith(".gz") else data)
    with rubam.VariantFile(str(path), threads=threads) as variants:
        assert [record.pos for record in variants] == [5, 6]


# BCF dictionaries ---------------------------------------------------------------

def _htslib_bcf(path, filters, infos):
    """BCF whose dictionary numbers follow a header sorted unlike ours."""
    text = "##fileformat=VCFv4.2\n" + "".join(
        f'##FORMAT=<ID={key},Number=1,Type={kind},Description="f",IDX={i}>\n'
        for key, kind, i in (("GT", "String", 1), ("DP", "Integer", 2)))
    numbers = {}
    for key in infos:
        numbers[key] = 2 if key == "DP" else 3 + len(numbers)
        text += f'##INFO=<ID={key},Number=1,Type=Integer,Description="i",IDX={numbers[key]}>\n'
    for key in filters:
        numbers[key] = 3 + len(numbers)
        text += f'##FILTER=<ID={key},Description="q",IDX={numbers[key]}>\n'
    text += "##contig=<ID=chr2,length=1000,IDX=1>\n" + COLUMNS + "\tFORMAT\ts1\n"
    site = struct.pack("<iiifHHI", 1, 99, 1, 20.0, len(infos), 2, 2 << 24 | 1)
    site += b"\x07\x17C\x17T" + bytes([0x11, numbers[filters[0]]])
    for value, key in enumerate(infos, 7):
        site += bytes([0x11, numbers[key], 0x11, value])
    calls = bytes([0x11, 1, 0x21, 2, 4, 0x11, 2, 0x11, 9])
    header = text.encode() + b"\0"
    with rubam.BGZFile(str(path), "wb") as out:
        out.write(b"BCF\2\2" + struct.pack("<I", len(header)) + header
                  + struct.pack("<II", len(site), len(calls)) + site + calls)
    return str(path)


def test_a_bcf_copy_keeps_the_names(tmp_path):
    source = _htslib_bcf(tmp_path / "in.bcf", ["LowQual"], ["AC", "DP"])
    expected = ["chr2", "100", ".", "C", "T", "20", "LowQual", "AC=7;DP=8", "GT:DP", "0/1:9"]
    for command in (bcftools.view, bcftools.sort, bcftools.norm):
        output = tmp_path / f"{command.__name__}.bcf"
        command(source, output=str(output))
        assert _body(output) == [expected]
    output = tmp_path / "written.bcf"
    with rubam.VariantFile(source) as variants, \
            rubam.VariantFile(str(output), "wb", header=variants.header) as out:
        for record in variants:
            out.write(record)
    assert _body(output) == [expected]


def test_concat_accepts_bcf_with_other_declarations(tmp_path):
    first = _htslib_bcf(tmp_path / "a.bcf", ["LowQual"], ["AC", "DP"])
    second = _htslib_bcf(tmp_path / "b.bcf", ["q10"], ["X9"])
    output = tmp_path / "out.bcf"
    assert bcftools.concat([first, second], output=str(output)) == 2
    assert [row[6:8] for row in _body(output)] == [["LowQual", "AC=7;DP=8"], ["q10", "X9=7"]]


# Query lists --------------------------------------------------------------------

def test_query_takes_one_value_of_a_list(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [
        _site(5, "A", "C,G", "AC=1,2;AD=9,8,7") + ("GT:PL", "0/1:1,2,3", "0/0:."),
        _site(6, "A", "C") + ("GT", "0/1", "0/0")], samples=("s1", "s2"))
    assert _query(source, tmp_path, r"%AC{0} %INFO/AC{1} %AD{2} %ALT{1} %AC{5}\n") == (
        "1 2 7 G .\n. . . . .\n")
    assert _query(source, tmp_path, r"[%PL{1} %AC ]\n") == (
        "2 1,2 . 1,2 \n. . . . \n")
    for text in ("%AC{x}", "%AC{1", "%POS{1}", "%AC{}"):
        with pytest.raises(OSError, match="subscript"):
            _query(source, tmp_path, text)


# Positions ------------------------------------------------------------------------

def test_the_telomere_is_position_zero(tmp_path):
    rows = [_site(0, "N", "<DEL>", "END=500", name="t"), _site(5, "A", "C", name="a")]
    source = _vcf(tmp_path / "in.vcf", rows)
    assert _view(source, tmp_path, "chr1") == [("chr1", 0), ("chr1", 5)]
    assert _view(source, tmp_path, "chr1:1-10") == [("chr1", 5)]
    for name in ("a.vcf.gz", "a.bcf"):
        output = str(tmp_path / name)
        bcftools.view(source, output=output)
        bcftools.index(output, csi=True)
        with rubam.VariantFile(output) as variants:
            for start, end, expected in ((0, 10, ["t", "a"]), (100, 200, ["t"]), (500, 600, [])):
                assert [r.id for r in variants.fetch("chr1", start, end)] == expected
    with rubam.BGZFile(str(tmp_path / "a.bcf"), "rb") as raw:
        data = raw.read()
    size = struct.unpack_from("<I", data, 5)[0]
    assert struct.unpack_from("<iii", data, 9 + size + 8) == (0, -1, 501)


@pytest.mark.parametrize("extension", ["vcf.gz", "bcf"])
def test_fetch_reaches_records_past_the_declared_length(tmp_path, extension):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C"), _site(1001, "A", "C")])
    output = str(tmp_path / f"a.{extension}")
    bcftools.view(source, output=output)
    bcftools.index(output, csi=True)
    with rubam.VariantFile(output) as variants:
        assert [record.pos for record in variants.fetch("chr1", 900, 2000)] == [1001]


def test_vcf_4_5_still_reads_a_written_end(tmp_path):
    header = HEADER.replace("VCFv4.2", "VCFv4.5")
    source = _vcf(tmp_path / "in.vcf", [_site(100, "A", "<DEL>", "END=200")], header=header)
    assert _view(source, tmp_path, "chr1:150-160") == [("chr1", 100)]


# Values -----------------------------------------------------------------------------

def test_new_records_accept_what_is_read(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [_site(5, "A", "C", name="rs1;rs2")])
    output = tmp_path / "out.vcf"
    with rubam.VariantFile(source) as variants, \
            rubam.VariantFile(str(output), "w", header=variants.header) as out:
        record = next(iter(variants))
        copy = out.new_record(contig=record.chrom, start=record.start, id=record.id,
                              alleles=("A", "C"))
        with pytest.raises(ValueError, match="32-bit"):
            copy.set_info("AF", [1e300])
        out.write(copy)
        with pytest.raises(ValueError, match="32-bit"):
            out.new_record(contig="chr1", start=5, alleles=("A", "C"), qual=1e40)
        out.write(out.new_record(contig="chr1", start=5, alleles=("A", "C"), id="."))
    assert [row[2] for row in _body(output)] == ["rs1;rs2", "."]


@pytest.mark.parametrize("csi", [False, True])
def test_fetch_reaches_the_last_indexed_position(tmp_path, csi):
    header = HEADER.replace("ID=chr1,length=1000", f"ID=chr1,length={2**29}")
    source = _vcf(tmp_path / "in.vcf", [_site(2**29, "A", "C")], header=header)
    output = str(tmp_path / "a.vcf.gz")
    bcftools.view(source, output=output)
    bcftools.index(output, csi=csi)
    with rubam.VariantFile(output) as variants:
        assert [record.pos for record in variants.fetch("chr1", 0, 2**29)] == [2**29]


def test_stats_count_reference_blocks_as_sites_without_alt(tmp_path):
    source = _vcf(tmp_path / "in.vcf", [
        _site(1, "A", "."), _site(2, "A", "<NON_REF>"), _site(3, "A", "<*>"),
        _site(4, "A", "*"), _site(5, "A", "C,<NON_REF>")])
    stats = bcftools.stats(source)
    assert (stats["no_alts"], stats["snps"], stats["total_records"]) == (3, 1, 5)
