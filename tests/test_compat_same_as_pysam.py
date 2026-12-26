"""rubam.compat.pysam next to pysam itself, on files made at random."""
import importlib
import inspect
import random

import pytest

real = pytest.importorskip("pysam")
from rubam.compat import pysam as ours  # noqa: E402

if real.__version__ != ours.__version__:
    pytest.skip("another release of pysam is installed", allow_module_level=True)

MODULES = (
    "Pileup bcftools config libcalignedsegment libcalignmentfile libcbcf libcbgzf libcfaidx "
    "libchtslib libcsamfile libctabix libctabixproxies libcutils libcvcf samtools utils version"
).split()
COMMANDS = [
    ("view", "-h", "--no-PG", "-o", "OUT", "FILE"),
    ("view", "-c", "-F", "16", "-q", "20", "FILE"),
    ("view", "--no-PG", "-e", "mapq >= 20 && [NM] > 1", "-o", "OUT", "FILE"),
    ("view", "--no-PG", "-o", "OUT", "FILE", "c0:20-60"),
    ("sort", "-n", "--no-PG", "-O", "sam", "-o", "OUT", "FILE"),
    ("flagstat", "FILE"),
    ("idxstats", "FILE"),
    ("depth", "-a", "FILE"),
    ("depth", "-s", "-q", "13", "-J", "-o", "OUT", "FILE"),
    ("mpileup", "-A", "-Q", "0", "-s", "-O", "-o", "OUT", "FILE"),
    ("mpileup", "-f", "FASTA", "--output-extra", "FLAG,NM", "FILE"),
    ("faidx", "-o", "OUT", "FASTA", "c0:5-30", "c1"),
]


def public(thing):
    return {name for name in dir(thing) if not name.startswith("_")}


@pytest.mark.parametrize("name", MODULES)
def test_every_member_is_there(name):
    theirs = importlib.import_module("pysam." + name)
    module = importlib.import_module("rubam.compat.pysam." + name)
    for member in getattr(theirs, "__all__", ()):
        assert hasattr(module, member), member
    for member, value in vars(theirs).items():
        if inspect.isclass(value) and value.__module__ == theirs.__name__ and member[0] != "_":
            missing = public(value) - public(getattr(module, member))
            assert not missing, (member, missing)


@pytest.fixture(params=range(4))
def files(request, tmp_path):
    rng = random.Random(request.param)
    contigs = {"c%d" % i: "".join(rng.choices("ACGTN", [9, 9, 9, 9, 1], k=300)) for i in range(2)}
    fasta = str(tmp_path / "a.fa")
    with open(fasta, "w", newline="") as out:
        for name, sequence in contigs.items():
            out.write(">%s\n" % name)
            out.writelines(sequence[i:i + 60] + "\n" for i in range(0, 300, 60))
    lines = ["@HD\tVN:1.6\tSO:coordinate"]
    lines += ["@SQ\tSN:%s\tLN:300" % name for name in contigs] + ["@RG\tID:g\tSM:s"]
    reads = []
    for i in range(200):
        tid, pos, parts, bases = rng.randrange(2), rng.randrange(200), [], ""
        for op in rng.choice(["M", "SM", "MIM", "MDM", "MNM", "MIMDMS", "HMS", "=XM"]):
            size = rng.randint(1, 12)
            parts.append("%d%s" % (size, op))
            if op not in "DNH":
                bases += "".join(rng.choices("ACGTN", [9, 9, 9, 9, 1], k=size))
        qualities = "".join(chr(33 + rng.randrange(60)) for _ in bases)
        mate = ("=", rng.randint(1, 200), rng.randint(-80, 80)) if i % 2 else ("*", 0, 0)
        flag = rng.choice([99, 147, 83, 163, 1089]) if i % 2 else rng.choice([0, 16, 256, 1024])
        tags = "NM:i:%d\tRG:Z:g\tXF:f:%.3f\tXB:B:s,1,-2" % (rng.randrange(5), rng.random())
        reads.append((tid, pos, "q%d\t%d\tc%d\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s\t%s" % (
            i // 3, flag, tid, pos + 1, rng.randrange(61), "".join(parts), *mate, bases, qualities, tags)))
    lines += [line for _, _, line in sorted(reads, key=lambda read: read[:2])]
    lines.append("u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII")
    sam = str(tmp_path / "a.sam")
    with open(sam, "w", newline="") as out:
        out.write("\n".join(lines) + "\n")
    return sam, fasta, tmp_path


def described(module, path, fasta):
    """What a file holds, seen through the interface."""
    seen = []
    with module.AlignmentFile(path, reference_filename=fasta) as file:
        seen += [str(file.header), file.mapped, file.unmapped, file.get_index_statistics()]
        for read in file.fetch(until_eof=True):
            seen.append((
                read.to_string(), read.reference_end, read.query_alignment_sequence, read.get_tags(True),
                read.get_blocks(), read.get_aligned_pairs(), read.get_cigar_stats()[0].tolist(),
            ))
        seen += [read.query_name for read in file.fetch("c1", 50, 90)]
        seen.append([counts.tolist() for counts in file.count_coverage("c0", 10, 250)])
        for options in ({}, {"stepper": "samtools", "min_base_quality": 0}, {"truncate": True}):
            for column in file.pileup("c0", 40, 160, **options):
                seen.append((
                    column.reference_pos, column.nsegments, column.get_query_names(),
                    column.get_query_sequences(mark_matches=True, mark_ends=True, add_indels=True),
                    column.get_query_qualities(), column.get_query_positions(),
                ))
    return seen


def test_zero_span_cram_written_by_pysam(tmp_path):
    # htslib can write a zero span for an entirely clipped read. The
    # indexed lookup should agree with the position in the sequential scan.
    ref = str(tmp_path / "short.fa")
    (tmp_path / "short.fa").write_bytes(b">chr1\n" + b"A" * 100 + b"\n")
    real.faidx(ref)
    path = str(tmp_path / "short.cram")
    with real.AlignmentFile(
        path, "wc", reference_names=["chr1"], reference_lengths=[100],
        reference_filename=ref, format_options=[b"seqs_per_slice=1"],
    ) as out:
        for line in [
            "clip\t0\tchr1\t31\t60\t4S\t*\t0\t0\tAAAA\tIIII",
            "next\t0\tchr1\t50\t60\t4M\t*\t0\t0\tAAAA\tIIII",
        ]:
            out.write(real.AlignedSegment.fromstring(line, out.header))
    real.index(path)
    with ours.AlignmentFile(path, reference_filename=ref) as file:
        assert [r.query_name for r in file.fetch("chr1", 30, 31)] == ["clip"]
        assert not list(file.fetch("chr1", 31, 32))


@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_alignments_are_the_same(files, kind):
    sam, fasta, folder = files
    for writer in (real, ours):
        path = str(folder / (writer.__name__ + "." + kind))
        with writer.AlignmentFile(sam) as source, writer.AlignmentFile(
            path, "w" + kind[0], template=source, reference_filename=fasta
        ) as out:
            for read in source:
                out.write(read)
        writer.index(path)
        assert described(ours, path, fasta) == described(real, path, fasta)


@pytest.mark.parametrize("command", COMMANDS, ids=" ".join)
def test_commands_are_the_same(files, command):
    sam, fasta, folder = files
    path = str(folder / "a.bam")
    real.view("-b", "--no-PG", "-o", path, sam, catch_stdout=False)
    real.index(path)

    def printed(module):
        output = str(folder / (module.__name__ + ".txt"))
        names = {"FILE": path, "FASTA": fasta, "OUT": output}
        args = [names.get(arg, arg) for arg in command[1:]]
        if "OUT" not in command:
            return getattr(module, command[0])(*args)
        getattr(module, command[0])(*args, catch_stdout=False)
        with open(output) as file:
            return file.read()

    assert printed(ours) == printed(real) != ""


@pytest.mark.parametrize("seed", range(4))
def test_variants_are_the_same(tmp_path, seed):
    rng = random.Random(seed)
    lines = [
        "##fileformat=VCFv4.2", "##contig=<ID=c0,length=1000>", '##FILTER=<ID=low,Description="x">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="x">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="x">',
        '##INFO=<ID=DB,Number=0,Type=Flag,Description="x">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
    ]
    for pos in sorted(rng.sample(range(1, 900), 60)):
        alts = rng.sample(["A", "CT", "G", "TTT"], rng.randint(1, 3))
        info = "DP=%d;AF=%s" % (rng.randrange(99), ",".join("%.3f" % rng.random() for _ in alts))
        samples = [
            "%d%s%d:%s" % (
                rng.randint(0, len(alts)), rng.choice("/|"), rng.randint(0, len(alts)),
                ",".join(str(rng.randrange(50)) for _ in range(len(alts) + 1)),
            )
            for _ in range(2)
        ]
        lines.append("\t".join([
            "c0", str(pos), rng.choice([".", "rs%d" % pos]), rng.choice(["A", "AC"]), ",".join(alts),
            rng.choice([".", "30", "12.5"]), rng.choice([".", "PASS", "low"]),
            rng.choice([info, info + ";DB", "."]), "GT:AD", *samples,
        ]))
    source = str(tmp_path / "a.vcf")
    with open(source, "w", newline="") as out:
        out.write("\n".join(lines) + "\n")

    def edited(module, mode, name):
        path, seen = str(tmp_path / (module.__name__ + name)), []
        with module.VariantFile(source) as file, module.VariantFile(path, mode, header=file.header) as out:
            for number, record in enumerate(file):
                seen.append((str(record), record.stop, record.alleles_variant_types, dict(record.info)))
                seen += [(sample.name, sample.alleles, sample.phased) for sample in record.samples.values()]
                if number % 3 == 0:
                    record.info["DP"] = 7
                    record.samples["s1"]["GT"] = (0, 1)
                    record.filter.add("low")
                out.write(record)
        module.tabix_index(path, preset="bcf" if mode == "wb" else "vcf", force=True)
        with module.VariantFile(path) as file:
            return seen + [str(file.header)] + [str(record) for record in file.fetch("c0", 100, 700)]

    for mode, name in (("wz", ".vcf.gz"), ("wb", ".bcf")):
        assert edited(ours, mode, name) == edited(real, mode, name)


def test_tables_are_the_same(tmp_path):
    path = str(tmp_path / "a.gtf")
    with open(path, "w", newline="") as out:
        for i in range(500):
            out.write('c%d\tx\texon\t%d\t%d\t.\t+\t.\tgene_id "g%d"; n %d;\n' % (i // 250, i % 250 * 9 + 1, i % 250 * 9 + 40, i, i))

    def read(module):
        packed = str(tmp_path / (module.__name__ + ".gz"))
        module.tabix_compress(path, packed, force=True)
        module.tabix_index(packed, preset="gff", force=True)
        with module.TabixFile(packed) as file:
            rows = file.fetch("c1", 300, 900, parser=module.asGTF())
            return file.contigs, [(str(row), row.gene_id, row.start, row.end, row.attributes) for row in rows]

    assert read(ours) == read(real)
