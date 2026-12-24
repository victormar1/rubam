"""pysam's interface, without pysam nor samtools: small files made here."""
import array
import copy
import importlib
import os
import pickle
import subprocess
import sys

import pytest

from rubam.compat import install_as_pysam, pysam

HERE = os.path.dirname(os.path.abspath(__file__))
SAM = """@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:chr1\tLN:100
@SQ\tSN:chr2\tLN:50
r1\t99\tchr1\t11\t60\t4M1I3M\t=\t21\t18\tACGTACGT\tIIIIIIII\tNM:i:1\tRG:Z:a
r2\t0\tchr1\t13\t20\t2S6M\t*\t0\t0\tTTGTACGG\t########
r1\t147\tchr1\t21\t60\t8M\t=\t11\t-18\tCCCCAAAA\tIIIIIIII\tMD:Z:8
r3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*
"""


@pytest.fixture
def bam(tmp_path):
    sam, bam = str(tmp_path / "a.sam"), str(tmp_path / "a.bam")
    with open(sam, "w", newline="") as out:
        out.write(SAM)
    pysam.view("-b", "--no-PG", "-o", bam, sam, catch_stdout=False)
    pysam.index(bam)
    return bam


@pytest.fixture
def fasta(tmp_path):
    path = str(tmp_path / "a.fa")
    with open(path, "w", newline="") as out:
        out.write(">chr1 first\nACGTAC\nGTACGT\nAC\n>chr2\nTTTT\n")
    return path


def test_every_name_is_there():
    for name in pysam.__all__:
        assert hasattr(pysam, name), name
    assert pysam.get_include() == [os.path.dirname(pysam.__file__)]
    assert pysam.get_defines() == pysam.get_libraries() == []


def test_install_as_pysam():
    code = """if True:
        from rubam.compat import install_as_pysam
        package = install_as_pysam()
        import pysam, pysam.samtools as s, pysam.bcftools
        from pysam import AlignmentFile, libcalignmentfile
        from pysam.libcalignmentfile import AlignmentFile as other
        import pysam.libcalignedsegment, pysam.libcbcf, pysam.libcbgzf, pysam.libcfaidx
        import pysam.libchtslib, pysam.libcsamfile, pysam.libcsamtools, pysam.libcbcftools
        import pysam.libctabix, pysam.libctabixproxies, pysam.libcutils, pysam.libcvcf
        import pysam.Pileup, pysam.config, pysam.utils
        from pysam.version import __version__
        from importlib.metadata import version
        assert version("pysam") == __version__
        assert pysam is package and install_as_pysam() is package
        assert AlignmentFile is other is package.AlignmentFile
        assert s is package.samtools and __version__ == pysam.__version__
    """
    subprocess.run([sys.executable, "-c", code], check=True)


def test_install_as_pysam_comes_first(monkeypatch):
    other = type(sys)("pysam")
    other.AlignmentFile = object
    monkeypatch.setitem(sys.modules, "pysam", other)
    with pytest.raises(RuntimeError, match="already imported"):
        install_as_pysam()


def test_alignments(bam):
    with pysam.AlignmentFile(bam) as file:
        assert file.references == ("chr1", "chr2") and file.lengths == (100, 50)
        assert (file.mapped, file.unmapped) == (3, 1)
        first, second = list(file.fetch("chr1", 10, 14))
        assert (first.query_name, first.reference_start, first.reference_end) == ("r1", 10, 17)
        assert first.cigartuples == [(0, 4), (1, 1), (0, 3)]
        assert first.get_tag("NM") == 1 and first.tags == [("NM", 1), ("RG", "a")]
        assert first.is_paired and first.is_proper_pair and not first.is_reverse
        assert second.query_alignment_sequence == "GTACGG"
        assert second.query_qualities == array.array("B", [2] * 8)
        assert file.count("chr1") == 3 and file.count("chr2") == 0
        depths = {c.reference_pos: c.nsegments for c in file.pileup("chr1", min_base_quality=0)}
        assert depths[10] == 1 and depths[13] == 2
        with pytest.raises(ValueError):
            file.fetch("chr3")
    with pytest.raises(ValueError):
        next(file.fetch("chr1"))


def test_alignments_are_written(tmp_path):
    header = pysam.AlignmentHeader.from_references(["x"], [1000])
    read = pysam.AlignedSegment(header)
    read.query_name = "q"
    read.reference_id, read.reference_start, read.mapping_quality = 0, 5, 30
    read.query_sequence = "ACGT"
    read.query_qualities = pysam.qualitystring_to_array("IIII")
    read.cigarstring = "4M"
    read.set_tag("XA", 7)
    for mode, name in (("wb", "a.bam"), ("w", "a.sam")):
        path = str(tmp_path / name)
        with pysam.AlignmentFile(path, mode, header=header) as out:
            out.write(read)
        with pysam.AlignmentFile(path) as file:
            assert [str(r) for r in file] == [str(read)]


def test_commands(bam, tmp_path):
    assert pysam.view("-c", "-F", "4", bam) == "3\n"
    assert pysam.view("-h", "--no-PG", bam) == SAM
    assert pysam.view(bam, "chr1:21-30").split("\t")[3] == "21"
    assert pysam.idxstats(bam) == "chr1\t100\t3\t0\nchr2\t50\t0\t0\n*\t0\t0\t1\n"
    assert pysam.flagstat(bam).startswith("4 + 0 in total")
    by_name = str(tmp_path / "n.bam")
    pysam.sort("-n", "-o", by_name, bam)
    with pysam.AlignmentFile(by_name, check_sq=False) as file:
        assert [r.query_name for r in file] == ["r1", "r1", "r2", "r3"]
        program = file.header["PG"][-1]
        assert program["ID"] == "samtools" and program["VN"] == pysam.__samtools_version__
        assert program["CL"] == "samtools sort -n -o %s %s" % (by_name, bam)
    with pytest.raises(pysam.SamtoolsError):
        pysam.view(str(tmp_path / "absent.bam"))


def test_a_dash_is_the_standard_output(bam, fasta, tmp_path, capfd):
    """It is not caught, unlike what commands print."""
    sorts = (["-O", "sam", bam], ["-O", "sam", "-o", "-", bam])
    for args in sorts:
        for catch in (True, False, None):
            assert not pysam.sort("--no-PG", *args, catch_stdout=catch)
            assert capfd.readouterr().out.count("\n") == SAM.count("\n")
    assert pysam.merge("-O", "sam", "-", bam, bam) == ""
    assert capfd.readouterr().out.count("\nr1\t") == 4
    for args in ([], ["-o", "-"]):
        assert pysam.faidx(*args, fasta, "chr2:2-3") == ""
        assert capfd.readouterr().out == ">chr2:2-3\nTT\n"
    assert pysam.view("-U", "-", "-F", "4", bam).count("\n") == 3
    assert capfd.readouterr().out.startswith("r3\t")
    for command, option in ((pysam.view, ["-h"]), (pysam.sort, [])):
        path = tmp_path / "saved.sam"
        command(*option, "-O", "sam", bam, save_stdout=str(path))
        assert path.read_text().count("\nr") == 4
        assert capfd.readouterr().out == ""


def test_what_commands_print_is_caught(bam, capfd):
    whole = pysam.cat(bam, bam)
    assert isinstance(whole, bytes) and whole[:2] == b"\x1f\x8b"
    for command, args in ((pysam.view, ["-c"]), (pysam.cat, []), (pysam.head, []), (pysam.depth, [])):
        assert command(*args, bam)
        assert command(*args, bam, catch_stdout=False) is None
        assert capfd.readouterr().out == ""
    pysam.view("-c", bam, catch_stdout=None)
    assert capfd.readouterr().out == "4\n"


def test_mpileup(monkeypatch, bam, fasta):
    monkeypatch.setenv("PATH", "")
    lines = pysam.mpileup("-x", "-s", "--output-extra", "FLAG,NM", bam).splitlines()
    assert len(lines) == 16
    assert lines[3] == "chr1\t14\tN\t1\tT+1A\tI\t]\t99\t1"
    assert lines[7] == "chr1\t18\tN\t0\t*\t*\t*\t*\t*"
    lines = pysam.mpileup("-a", "-B", "-f", fasta, "-r", "chr1:10-12", bam).splitlines()
    assert lines == ["chr1\t10\tC\t0\t*\t*", "chr1\t11\tG\t1\t^]A\tI", "chr1\t12\tT\t1\tC\tI"]


def test_commands_need_a_program(monkeypatch, bam):
    monkeypatch.setenv("PATH", "")
    monkeypatch.delenv("RUBAM_SAMTOOLS", raising=False)
    with pytest.raises(Exception, match="RUBAM_SAMTOOLS"):
        pysam.samtools.markdup(bam, bam + ".out")


def test_fasta(fasta):
    with pysam.FastaFile(fasta) as file:
        assert os.path.exists(fasta + ".fai")
        assert file.references == ["chr1", "chr2"] and file.lengths == [14, 4]
        assert file.fetch("chr1", 4, 8) == "ACGT"
        assert file.fetch(region="chr1:13-14") == file["chr1"][12:] == "AC"
        with pytest.raises(KeyError):
            file.fetch("chr3")
    with pysam.FastxFile(fasta) as file:
        assert [(r.name, r.comment, len(r.sequence)) for r in file] == [
            ("chr1", "first", 14),
            ("chr2", None, 4),
        ]


def test_tabix(tmp_path):
    path = str(tmp_path / "a.bed")
    with open(path, "w", newline="") as out:
        out.write("#head\nchr1\t5\t10\ta\nchr1\t20\t30\tb\nchr2\t0\t4\tc\n")
    path = pysam.tabix_index(path, preset="bed")
    with pysam.TabixFile(path, parser=pysam.asBed()) as file:
        assert file.contigs == ["chr1", "chr2"] and list(file.header) == ["#head"]
        assert [(r.contig, r.start, r.end, r.name) for r in file.fetch("chr1", 8, 21)] == [
            ("chr1", 5, 10, "a"),
            ("chr1", 20, 30, "b"),
        ]
        (row,) = file.fetch("chr2", parser=pysam.asTuple())
        assert tuple(row) == ("chr2", "0", "4", "c") and row[3] == "c"
        with pytest.raises(ValueError):
            file.fetch("chr3")


@pytest.mark.parametrize("name", ["asTuple", "asGTF", "asGFF3", "asBed", "asVCF"])
def test_parsers_are_copied(name):
    line = "chr1\tx\ty\t4\t9\t.\t+\t.\t\xe9"
    parser = getattr(pysam, name)(encoding="latin-1")
    for other in (copy.copy(parser), copy.deepcopy(parser), pickle.loads(pickle.dumps(parser))):
        assert type(other) is type(parser)
        row = other(line.encode("latin-1"), len(line))
        assert str(row) == line


def test_gtf(tmp_path):
    path = str(tmp_path / "a.gtf")
    with open(path, "w", newline="") as out:
        out.write('chr1\tsrc\texon\t11\t20\t.\t+\t.\tgene_id "g"; exon_number 2;\n')
    with open(path) as file:
        (row,) = pysam.tabix_iterator(file, pysam.asGTF())
    assert (row.start, row.end, row.strand, row.score) == (10, 20, "+", None)
    assert row.gene_id == "g" and row.to_dict()["exon_number"] == 2


def test_bgzf(tmp_path):
    path = str(tmp_path / "a.gz")
    lines = [b"line %d\n" % i for i in range(20000)]
    with pysam.BGZFile(path, "w") as out:
        out.write(b"".join(lines))
    with pysam.BGZFile(path) as file:
        assert list(file) == [line.rstrip(b"\n") for line in lines]
        file.seek(0)
        assert file.readline() == b"line 0"


def test_bgzf_without_blocks(tmp_path):
    path, index = str(tmp_path / "a"), str(tmp_path / "a.gzi")
    for mode in ("wu", "wg"):
        with pysam.BGZFile(path, mode, index=index) as out:
            out.write(b"abc")
            assert out.tell() == 3
        with open(index, "rb") as source:
            assert source.read() == bytes(8)
        with pysam.BGZFile(path) as file:
            assert file.read() == b"abc"
    data = b"BZh91AY&SY not really"
    with open(path, "wb") as out:
        out.write(data)
    with pysam.BGZFile(path) as file:
        assert file.read() == data


def test_variants(tmp_path):
    source = os.path.join(HERE, "vcf_conformance", "fixtures", "multi_sample.vcf")
    path = str(tmp_path / "a.bcf")
    with pysam.VariantFile(source) as file, pysam.VariantFile(path, "wb", header=file.header) as out:
        for record in file:
            out.write(record)
    pysam.tabix_index(path, preset="bcf")
    with pysam.VariantFile(path) as file:
        first, second = file.fetch("chr1", 99, 200)
        assert (first.pos, first.ref, first.alts, first.qual) == (100, "A", ("G",), 30)
        assert first.info["DP"] == 100 and list(first.filter) == ["PASS"]
        assert second.samples["NA12878"]["GT"] == (1, 1) and second.samples[1]["DP"] == 21


def test_header_lines_are_removed():
    header = pysam.VariantHeader()
    for i in range(3):
        header.add_line("##source=%d" % i)
    header.add_line("##other=x")
    records = [line for line in header.records if line.key == "source"]
    # With those of the same key that come before.
    records[1].remove()
    assert [line.value for line in header.records if line.key == "source"] == ["2"]
    assert [line.value for line in header.records if line.key == "other"] == ["x"]
    assert None not in header.records[0]


def test_what_can_be_hashed_and_reversed():
    header = pysam.VariantHeader()
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="x">')
    header.add_line('##INFO=<ID=I,Number=1,Type=Integer,Description="x">')
    header.contigs.add("1", length=100)
    header.add_samples(["s", "t"])
    record = header.new_record(contig="1", start=1, stop=2, alleles=("A", "C"), filter="PASS")
    for view in (record.format, header.info, header.formats, header.filters, header.contigs,
                 header.samples, header.records, header.records[0], header.info["I"], header):
        assert isinstance(hash(view), int)
    for view in (record, record.info, record.filter, record.samples, record.samples[0]):
        with pytest.raises(TypeError, match="unhashable"):
            hash(view)
    assert [sample.name for sample in reversed(record.samples)] == ["t", "s"]
    assert list(reversed(header.samples)) == ["t", "s"]
    assert [filter.name for filter in reversed(record.filter)] == ["PASS"]
    assert [contig.name for contig in reversed(header.contigs)] == ["1"]


def test_a_file_must_be_one():
    for nothing in (None, 1.5, []):
        with pytest.raises(AttributeError):
            pysam.VariantFile(nothing)


def test_contigs_with_gaps_in_their_numbers(tmp_path):
    path = str(tmp_path / "a.bcf")
    header = pysam.VariantHeader()
    for name in ("chr1", "chr2", "chr3"):
        header.contigs.add(name, 1000)
    header.contigs["chr2"].remove_header()
    with pysam.VariantFile(path, "wb", header=header) as out:
        for name in ("chr1", "chr3"):
            out.write(out.new_record(name, 9, 10, ("A", "C")))
    pysam.tabix_index(path, preset="bcf")
    with pysam.VariantFile(path) as file:
        assert [r.contig for r in file.fetch("chr3")] == ["chr3"]
        assert file.get_reference_name(file.get_tid("chr3")) == "chr3"


def test_a_longer_reference_moves_the_end():
    header = pysam.VariantHeader()
    header.contigs.add("chr1", 1000)
    record = header.new_record("chr1", 4, 5, ("N", "<DEL>"))
    record.ref = "ACGTACGT"
    assert record.stop == 12 and "END=12" in str(record)


def test_the_index_is_found_by_its_name(tmp_path):
    source = str(tmp_path / "a.vcf")
    with open(source, "w", newline="") as out:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=1>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t5\t.\tA\tC\t.\t.\t.\n")
    path = pysam.tabix_index(source, preset="vcf")
    other = str(tmp_path / "other.tbi")
    os.replace(path + ".tbi", other)
    url = "file://" + ("" if other.startswith("/") else "/") + other.replace(os.sep, "/")
    for name, index in ((path + "##idx##" + other, None), (path, other), (path, url)):
        with pysam.VariantFile(name, index_filename=index) as file:
            assert [r.pos for r in file.fetch("1")] == [5]


def test_contigs_are_those_of_the_index(tmp_path):
    source = str(tmp_path / "a.vcf")
    with open(source, "w", newline="") as out:
        out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        out.write("1\t5\t.\tA\tC\t.\t.\t.\n2\t5\t.\tA\tC\t.\t.\t.\n")
    path = pysam.tabix_index(source, preset="vcf")
    url = "file://" + ("" if path.startswith("/") else "/") + path.replace(os.sep, "/")
    for name in (path, url):
        with pysam.VariantFile(name) as file:
            assert list(file.header.contigs) == ["1", "2"]
            assert len({file.index, file.index}) == 1


def test_arguments_of_a_new_record():
    header = pysam.VariantHeader()
    header.contigs.add("1", length=100)
    header.info.add("DP", 1, "Integer", "x")
    header.info.add("END", 1, "Integer", "x")
    header.formats.add("GT", 1, "String", "x")
    header.formats.add("DP", 1, "Integer", "x")
    header.add_samples(["s", "t"])
    pairs = [("DP", 3), ("END", 50)]
    for info in (dict(pairs), pairs, iter(pairs), type("Info", (dict,), {})(pairs)):
        record = header.new_record("1", 4, 9, ("AC", "A"), "rs1", 30, "PASS", info,
                                   [{"GT": (0, 1)}, [("GT", (1, 1)), ("DP", 7)]], DP=5)
        assert str(record) == "1\t5\trs1\tAC\tA\t30\tPASS\tDP=3\tGT:DP\t0/1:5\t1/1:7\n"
    assert header.new_record(start=3, stop=9).rlen == 6
    for error, arguments in (
        (ValueError, {"contig": "2"}), (ValueError, {"start": -1}), (ValueError, {"stop": -1}),
        (OverflowError, {"start": 1 << 40}), (TypeError, {"stop": "5"}), (TypeError, {"qual": "x"}),
        (ValueError, {"alleles": ("A",)}), (KeyError, {"info": {"XX": 1}}), (TypeError, {"id": 5}),
        (IndexError, {"samples": [{}, {}, {"GT": (0, 0)}]}), (ValueError, {"info": [("DP", 1, 2)]}),
        (KeyError, {"samples": [{"XX": 1}]}), (TypeError, {"info": 5}),
    ):
        with pytest.raises(error):
            header.new_record(**arguments)


def test_names_are_not_mixed_up():
    header = pysam.VariantHeader()
    header.contigs.add("1", length=100)
    names = ["F%d" % i for i in range(60)]
    for name in names:
        header.info.add(name, 1, "Integer", "x")
    record = header.new_record("1", 4, 5, ("A", "C"))
    for i, name in enumerate(names):
        record.info[name] = i
    for _ in range(2):
        # The same text in other objects, which take the place of the first ones.
        assert [record.info["".join(name)] for name in names] == list(range(60))
        assert [record.info[name.encode().decode()] for name in names] == list(range(60))


def test_commands_keep_their_inputs(bam, tmp_path):
    with open(bam, "rb") as source:
        before = source.read()
    for arguments in (
        (pysam.cat, "-o", bam, bam, bam),
        (pysam.merge, "-f", bam, bam, bam),
        (pysam.view, "-b", "-o", bam, bam),
    ):
        with pytest.raises(pysam.SamtoolsError, match="both an input and the output"):
            arguments[0](*arguments[1:], catch_stdout=False)
        with open(bam, "rb") as source:
            assert source.read() == before
    # A sort reads all of its input before it writes.
    pysam.sort("--no-PG", "-o", bam, bam)
    assert pysam.view("-c", bam) == "4\n"


def test_commands_name_the_index(bam, tmp_path):
    for i, command in enumerate((pysam.view, pysam.sort, pysam.merge)):
        out, index = str(tmp_path / ("%d.bam" % i)), str(tmp_path / ("%d.other.bai" % i))
        name = out + "##idx##" + index
        if command is pysam.merge:
            command("--write-index", name, bam, bam)
        else:
            command("--write-index", "-o", name, bam, catch_stdout=False)
        with open(index, "rb") as source:
            assert source.read(4) == b"BAI\1"
        with pysam.AlignmentFile(name) as file:
            assert file.is_bam and file.count("chr1") == (6 if command is pysam.merge else 3)


def test_depth_with_different_headers(tmp_path):
    names = []
    for i, references in enumerate((("a",), ("b", "c"))):
        name = str(tmp_path / ("%d.sam" % i))
        with open(name, "w", newline="") as out:
            out.writelines("@SQ\tSN:%s\tLN:5\n" % reference for reference in references)
            out.write("r\t0\t%s\t2\t60\t2M\t*\t0\t0\tAC\tII\n" % references[-1])
        names.append(name)
    # Records are put side by side by number, and named after their own file.
    assert pysam.depth(*names) == "a\t2\t1\t0\na\t3\t1\t0\nc\t2\t0\t1\nc\t3\t0\t1\n"
    assert pysam.depth(*names[::-1]) == "a\t2\t0\t1\na\t3\t0\t1\nc\t2\t1\t0\nc\t3\t1\t0\n"


def test_headers_in_another_order(tmp_path):
    names = []
    for name, references in (("ab", "ab"), ("ba", "ba"), ("b", "b")):
        sam, bam = str(tmp_path / (name + ".sam")), str(tmp_path / (name + ".bam"))
        with open(sam, "w", newline="") as out:
            out.writelines("@SQ\tSN:%s\tLN:4\n" % reference for reference in references)
            out.write("r\t0\t%s\t2\t60\t2M\t*\t0\t0\tAC\tII\n" % references[-1])
        pysam.view("-b", "-o", bam, sam, catch_stdout=False)
        pysam.index(bam)
        names.append(bam)
    # A region is looked for in the header of each file, but records and gaps
    # are named after the first one.
    lines = pysam.mpileup("-r", "a", *names[:2]).splitlines()
    assert lines == ["b\t2\tN\t0\t*\t*\t1\t^]A\tI", "b\t3\tN\t0\t*\t*\t1\tC$\tI"]
    with pytest.raises(pysam.SamtoolsError):
        pysam.mpileup("-aa", "-r", "b", names[2], names[0])
    zeros = pysam.depth("-a", "-r", "a", *names[:2])
    assert zeros == "a\t1\t0\t0\na\t2\t0\t1\na\t3\t0\t1\nb\t4\t0\t0\n"


def test_padding_is_not_covered(tmp_path):
    path = str(tmp_path / "a.sam")
    with open(path, "w", newline="") as out:
        out.write("@SQ\tSN:a\tLN:20\nr\t0\ta\t5\t60\t3M2P3M\t*\t0\t0\tACGTAC\tIIIIII\n")
    bam = str(tmp_path / "a.bam")
    pysam.view("-b", "-o", bam, path, catch_stdout=False)
    pysam.index(bam)
    with pysam.AlignmentFile(bam) as file:
        with pytest.raises(IndexError):
            file.count_coverage("a")
        # Bases that are not there are only missed for their quality.
        counts = file.count_coverage("a", quality_threshold=0)
        assert [sum(count) for count in counts] == [1, 2, 1, 0]


@pytest.mark.parametrize(
    "scores",
    [
        b"\x01\x02\x03\x04",
        bytearray([1, 2, 3, 4]),
        memoryview(b"\x01\x00\x02\x00\x03\x00\x04")[::2],
        array.array("H", [1, 2, 3, 4]),
        array.array("q", [1, 2, 3, 4]),
        array.array("d", [1, 2, 3, 4]),
        (1, 2, 3, 4),
    ],
)
def test_qualities_of_any_kind(scores):
    read = pysam.AlignedSegment()
    read.query_sequence = "ACGT"
    read.query_qualities = scores
    assert read.query_qualities == array.array("B", [1, 2, 3, 4])


@pytest.mark.parametrize(
    "scores, error",
    [
        (array.array("H", [1, 2, 3, 256]), OverflowError),
        (array.array("h", [1, 2, 3, -1]), OverflowError),
        (array.array("H", [1, 2]), ValueError),
        (memoryview(b"\x01\x02\x03\x04").cast("B", (2, 2)), ValueError),
    ],
)
def test_qualities_that_do_not_fit(scores, error):
    read = pysam.AlignedSegment()
    read.query_sequence = "ACGT"
    with pytest.raises(error):
        read.query_qualities = scores


def test_a_name_ends_at_a_null_byte():
    read = pysam.AlignedSegment()
    read.query_name = "ab\0cd"
    assert read.query_name == "ab"


def test_an_argument_after_two_dashes(bam):
    expected = pysam.view(bam, "chr1")
    assert len(expected.splitlines()) == 3
    assert pysam.view("--", bam, "chr1") == expected
    assert pysam.view(bam, "--", "chr1") == expected
    assert pysam.mpileup("--", bam) == pysam.mpileup(bam)


@pytest.mark.parametrize("args", [
    ("sort", "-m", "-5"),
    ("view", "-O", "bam,level=10"),
    ("view", "-O", "bam,nthreads=0"),
    ("view", "--input-fmt-option", "nthreads=0"),
    ("merge", "-s", "99999999999999999999", "-"),
    ("merge", "-s", "9223372036854775808", "-"),
    ("sort", "-m", "9223372036854775807"),
])
def test_numbers_that_have_no_sense(bam, args):
    with pytest.raises(pysam.SamtoolsError):
        getattr(pysam, args[0])(*args[1:], bam)


@pytest.mark.parametrize("seed", [(1 << 63) - 1, -(1 << 63)])
def test_seeds_at_the_limits(bam, seed):
    args = ("--subsample", "0.999999", "--subsample-seed=%d" % seed)
    assert pysam.view("-c", *args, bam) == "4\n"


@pytest.mark.parametrize("option", ["nthreads=0", "nthreads=x"])
def test_options_that_have_no_sense(bam, option):
    with pytest.raises(ValueError, match="applying the requested format options"):
        pysam.AlignmentFile(bam, format_options=[option])


def test_a_level_is_for_writing(bam, tmp_path):
    for level in ("level=99", "level=-2"):
        with pysam.AlignmentFile(bam, format_options=[level]) as file:
            assert len(list(file)) == 4
            header = file.header
        for mode in ("wb", "wc"):
            with pytest.raises((OSError, ValueError)):
                path = str(tmp_path / "out")
                pysam.AlignmentFile(path, mode, header=header, format_options=[level])


@pytest.mark.parametrize("kind, options", [
    ("bam", ["nthreads=2"]), ("cram", ["nthreads=2", "nthreads=0"]), ("sam", ["nthreads=2"]),
])
def test_threads_are_asked_for_once(bam, tmp_path, kind, options):
    path = str(tmp_path / ("other." + kind))
    pysam.view("-h", "-O", kind, "-o", path, bam, catch_stdout=False)
    for option in options:
        with pysam.AlignmentFile(path, format_options=[option]) as file:
            assert len(list(file)) == 4
        with pytest.raises(ValueError, match="applying the requested format options"):
            pysam.AlignmentFile(path, threads=3, format_options=[option])


@pytest.fixture
def cram(bam, tmp_path):
    path = str(tmp_path / "a.cram")
    pysam.view("-O", "cram,no_ref=1", "--no-PG", "-o", path, bam, catch_stdout=False)
    pysam.index(path)
    return path


# What is not asked for has the values that pysam gives. Without the places,
# they are those of the first record.
@pytest.mark.parametrize("fields, third", [
    ("0x7fffffff", "r1 147 0 20 60 8M 0 10 -18 CCCCAAAA 8 MD:8"),
    ("0", "? 147 0 20 60 8M -1 -1 0 None None MD:8"),
    ("0x1", "r1 4 0 10 0 None -1 -1 0 None None"),
    ("0x2", "? 147 0 10 40 None -1 -1 0 None None"),
    ("0xe", "? 147 0 20 40 None -1 -1 0 None None"),
    ("0x18", "? 147 0 20 60 None -1 -1 0 None None"),
    ("0x20", "? 147 0 10 40 8M -1 -1 0 None None"),
    ("0x144", "? 147 0 20 40 8M 0 10 -18 None None"),
    ("0x200", "? 147 0 20 40 8M -1 -1 0 CCCCAAAA None"),
    ("0x600", "? 147 0 20 40 8M -1 -1 0 CCCCAAAA 8"),
    ("2050", "? 147 0 10 40 None -1 -1 0 None None MD:8"),
])
@pytest.mark.parametrize("threads", [1, 3])
def test_cram_fields_that_are_asked_for(cram, fields, third, threads):
    options = ["required_fields=" + fields]
    with pysam.AlignmentFile(cram, threads=threads, format_options=options) as file:
        reads = list(file)
    read, scores = reads[2], reads[2].query_qualities
    tags = ",".join("%s:%s" % tag for tag in read.tags)
    found = [
        read.query_name, read.flag, read.reference_id, read.reference_start,
        read.mapping_quality, read.cigarstring, read.next_reference_id,
        read.next_reference_start, read.template_length, read.query_sequence,
        scores and len(scores), tags]
    assert " ".join(map(str, found)).rstrip() == third
    assert len(reads) == 4


def test_a_region_needs_the_places(cram):
    with pysam.AlignmentFile(cram, format_options=["required_fields=0x6"]) as file:
        assert [read.reference_start for read in file.fetch("chr1", 20, 30)] == [20]
        assert file.count("chr1", 0, 30) == 3


@pytest.mark.parametrize("kind, count", [("bam", 3), ("cram", 4)])
def test_a_file_opened_again_has_no_option(bam, cram, kind, count):
    path = {"bam": bam, "cram": cram}[kind]
    with pysam.AlignmentFile(path, format_options=["filter=mapq > 30"]) as file:
        assert sum(1 for _ in file.fetch("chr1")) == 2
        assert sum(1 for _ in file.fetch("chr1", multiple_iterators=True)) == 3
        assert sum(1 for _ in file.fetch(multiple_iterators=True)) == count


def test_a_file_opened_again_without_a_placed_read(bam, tmp_path):
    path = str(tmp_path / "unplaced.cram")
    with pysam.AlignmentFile(bam) as file:
        with pysam.AlignmentFile(path, "wc", header=file.header) as output:
            for n in range(3):
                read = pysam.AlignedSegment(file.header)
                read.query_name, read.flag = "u%d" % n, 4
                read.query_sequence = "ACGT"
                output.write(read)
    pysam.index(path)
    with pysam.AlignmentFile(path) as file:
        assert sum(1 for _ in file.fetch(until_eof=True)) == 3
        assert sum(1 for _ in file.fetch(multiple_iterators=True)) == 0
        assert sum(1 for _ in file.fetch(multiple_iterators=True, until_eof=True)) == 3


def test_scores_that_a_subclass_gives():
    class Next(bytes):
        def __iter__(self):
            return (score + 1 for score in bytes(self))

    read = pysam.AlignedSegment()
    read.query_sequence = "ACGT"
    read.query_qualities = Next(b"\1\2\3\4")
    assert list(read.query_qualities) == [2, 3, 4, 5]


def test_scores_of_a_masked_array():
    numpy = pytest.importorskip("numpy")
    read = pysam.AlignedSegment()
    read.query_sequence = "ACGT"
    scores = numpy.arange(4, dtype="u1")
    read.query_qualities = scores
    assert list(read.query_qualities) == [0, 1, 2, 3]
    with pytest.raises(numpy.ma.MaskError):
        read.query_qualities = numpy.ma.array(scores, mask=[0, 1, 0, 0])


@pytest.fixture
def verbosity():
    yield
    pysam.set_verbosity(3)


def test_commands_change_the_verbosity(bam, tmp_path, capfd, verbosity):
    cut = str(tmp_path / "cut.bam")
    with open(bam, "rb") as source, open(cut, "wb") as out:
        out.write(source.read()[:-28])
    assert pysam.view("-c", "--verbosity", "0", cut) == "4\n"
    assert pysam.get_verbosity() == 0
    pysam.set_verbosity(3)
    with pytest.raises(pysam.SamtoolsError):
        pysam.quickcheck(cut)
    assert capfd.readouterr().err == ""
    assert pysam.get_verbosity() == 0
    for level in (3, -1):
        pysam.set_verbosity(level)
        assert pysam.view("-c", cut) == "4\n"
        assert "EOF marker is absent" in capfd.readouterr().err


def test_numbers_are_those_of_c(bam):
    with pysam.AlignmentFile(bam, threads=2.0) as file:
        assert len(list(file.fetch("chr1", multiple_iterators=1))) == 3
        assert len(list(file.head(2.0, multiple_iterators=0))) == 2
        assert len(list(file.fetch(tid=0.0, start=10.0, stop=14.0))) == 2
        assert file.parse_region(tid=1.0)[1] == 1
        counts = file.count_coverage("chr1", 10.0, 12.0, quality_threshold=15.0)
        assert [list(c) for c in counts] == [[1, 0], [0, 1], [0, 0], [0, 0]]
        with pytest.raises(TypeError):
            file.mate("r1")
    with pytest.raises((OverflowError, ValueError)):
        pysam.AlignmentFile(bam, threads=1 << 32)


def test_warnings_point_to_the_caller(bam, tmp_path):
    with open(bam, "rb") as source:
        data = source.read()
    cut = str(tmp_path / "cut.bam")
    with open(cut, "wb") as out:
        out.write(data[:-28])
    with pytest.warns(UserWarning, match="may be truncated") as warned:
        pysam.AlignmentFile(cut, ignore_truncation=True).close()
    assert warned[0].filename == __file__


def test_a_failure_lasts(bam, tmp_path):
    with open(bam, "rb") as source:
        data = bytearray(source.read())
    path = str(tmp_path / "bad.bam")
    with pysam.BGZFile(path, "wb") as out:
        for block in (b"a" * 0xff00, b"b" * 0xff00, b"c" * 0xff00):
            out.write(block)
    with open(path, "rb") as source:
        data = bytearray(source.read())
    size = int.from_bytes(data[16:18], "little") + 1
    data[size + 30] ^= 0xFF
    with open(path, "wb") as out:
        out.write(data)
    file = pysam.BGZFile(path)
    assert len(file.read(0xff00)) == 0xff00
    for _ in range(3):
        with pytest.raises(OSError):
            file.read(1)
    file.seek(0)
    with pytest.raises(OSError, match="Error closing"):
        file.close()
    assert file.closed


def test_closed_files_raise(bam, fasta):
    for file, use in (
        (pysam.AlignmentFile(bam), lambda f: f.fetch("chr1")),
        (pysam.FastaFile(fasta), lambda f: f.fetch("chr1")),
    ):
        file.close()
        with pytest.raises(ValueError):
            use(file)


def test_submodules_import():
    for name in ("libcalignmentfile", "libcvcf", "libctabix", "samtools", "Pileup"):
        module = importlib.import_module("rubam.compat.pysam." + name)
        assert getattr(pysam, name) is module
