"""Native commands, checked against synthetic data without external tools."""
import gzip
import inspect
from pathlib import Path
import pytest
import rubam
from rubam import tools

BAM = Path(__file__).parent / "fixtures" / "smoke.bam"


def test_python_signatures():
    for name, cls in vars(rubam._rubam).items():
        if name.startswith("_") or not callable(cls):
            continue
        if not isinstance(cls, type) or cls.__text_signature__:
            inspect.signature(cls)
        if isinstance(cls, type):
            for attr in vars(cls):
                if not attr.startswith("_") and callable(method := getattr(cls, attr)):
                    assert method.__text_signature__, (name, attr)
                    inspect.signature(method)
    assert "reference_filename" in inspect.signature(rubam.get_depths).parameters
    for cls in (rubam.AlignmentFile, rubam.AlignedSegment, rubam.FastaFile,
                rubam.BGZFile, rubam.FastxFile, rubam._rubam.TabixFile,
                rubam.VariantFile, rubam.VariantRecord):
        assert inspect.signature(cls).parameters
    assert inspect.signature(rubam.VariantFile).parameters["threads"].default == 1
    assert inspect.signature(rubam.AlignmentFile).parameters["mode"].default == "rb"


def make_bam(folder, groups=("first", "second")):
    with rubam.AlignmentFile(BAM) as f:
        header = f.header.to_string() + "".join(f"@RG\tID:{g}\tSM:{g}\n" for g in groups)
    template = folder / "template.bam"
    assert tools.reheader(BAM, header, template) == 50
    path = folder / "in.bam"
    with rubam.AlignmentFile(template) as src, rubam.AlignmentFile(path, "wb", template=src) as out:
        for name, flag, group in [("pair", 65, groups[0]), ("pair", 145, groups[0]),
                                  ("single", 0, groups[1]), ("extra", 256, groups[1])]:
            rec = rubam.AlignedSegment(src.header)
            rec.query_name = name
            rec.flag = flag
            rec.reference_id = 0
            rec.reference_start = 10
            rec.cigarstring = "5M"
            rec.query_sequence = "ACMRY"
            rec.query_qualities = [0, 1, 2, 3, 4]
            rec.set_tag("RG", group)
            out.write(rec)
    return path


def test_fastx_primary_orientation_and_singletons(tmp_path):
    path = make_bam(tmp_path)
    a, b = tmp_path / "a.fq", tmp_path / "b.fq.gz"
    assert tools.fastq(path, a, b, separate_singleton=True) == 3
    assert a.read_bytes() == b'@pair\nACMRY\n+\n!"#$%\n'
    assert gzip.decompress(b.read_bytes()) == b'@pair\nRYKGT\n+\n%$#"!\n'
    assert Path(str(a) + ".singletons.fastq").read_bytes().startswith(b"@single\n")
    fa = tmp_path / "out.fa"
    assert tools.fasta(path, fa) == 3
    assert fa.read_bytes() == b">pair/1\nACMRY\n>pair/2\nRYKGT\n>single\nACMRY\n"
    with pytest.raises(OSError):
        tools.fasta(path, fa)
    with pytest.raises(OSError):
        tools.fastq(path, path)
    assert tools.quickcheck(path)


def test_group_split_and_reheader(tmp_path):
    path = make_bam(tmp_path)
    outputs = tools.split(path, tmp_path / "{index}-{RG}.bam")
    assert [Path(p).name for p in outputs] == ["0-first.bam", "1-second.bam"]
    for p, group in zip(outputs, ("first", "second")):
        with rubam.AlignmentFile(p) as f:
            assert [g["ID"] for g in f.header.to_dict()["RG"]] == [group]
            assert [r.get_tag("RG") for r in f] == [group, group]
    target = tmp_path / "new.bam"
    with pytest.raises(OSError, match="dictionary"):
        tools.reheader(path, "@SQ\tSN:wrong\tLN:1000\n", target)
    assert not target.exists()
    with rubam.AlignmentFile(BAM) as f, pytest.raises(OSError, match="undeclared"):
        tools.reheader(path, f.header, target)
    assert not target.exists()
    assert tools.quickcheck(path)
    short = tmp_path / "short.bam"
    short.write_bytes(path.read_bytes()[:-28])
    assert not tools.quickcheck(short)
    assert not tools.quickcheck(target)
    with pytest.raises(OSError, match="EOF"):
        tools.fasta(short, target)
    assert not target.exists()


def test_split_blocks_unsafe_names_and_collisions(tmp_path):
    path = make_bam(tmp_path, ("first", "../other"))
    with pytest.raises(OSError):
        tools.split(path, tmp_path / "%!.bam")
    assert not (tmp_path / "first.bam").exists()
    outputs = tools.split(path, tmp_path / "%#.%." )
    assert all(tools.quickcheck(p) for p in outputs)
    dest = tmp_path / "same.fastq"
    with pytest.raises(OSError):
        tools.fastq(path, dest, dest)
    assert not dest.exists()
