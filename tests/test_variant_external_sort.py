"""External sort of variant files: rubam.tools.bcftools.sort with a memory budget.

Every file here is synthetic and small. A budget of one byte puts each record
in its own run, so a few hundred records force several merge passes whatever
the fan-in. The reference is the same sort with the default budget, which
keeps everything in one run, and an order computed here from the input text.
"""
from __future__ import annotations

import gzip
import inspect
import random
from pathlib import Path

import pytest

from rubam.tools import bcftools


DEFAULT_LIMIT = 64 << 20
FORCED_LIMITS = [1, 2, 300, 4096]
# Record counts around the fan-in of the merge (16): exactly one pass, one
# more run, more than 20 runs, 16², and past 16² where a third pass is needed.
RUN_COUNTS = [1, 16, 17, 21, 256, 257, 300]
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
SORT_ERRORS = (OSError, ValueError)

HEADER = (
    "##fileformat=VCFv4.3\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##FILTER=<ID=q10,Description="Quality below 10">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
    '##INFO=<ID=DB,Number=0,Type=Flag,Description="Known">\n'
    '##INFO=<ID=TAG,Number=1,Type=String,Description="Tag">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "##contig=<ID=chr1,length=250000000>\n"
    "##contig=<ID=chr2,length=250000000>\n"
    "##contig=<ID=chr10,length=250000000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n"
)
DECLARED = ["chr1", "chr2", "chr10"]

# Escapes and non-ASCII text that must reach the output as they were read.
ESCAPE_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=100>\n"
    "##contig=<ID=chr2,length=100>\n"
    '##INFO=<ID=X,Number=1,Type=String,Description="x">\n'
    '##INFO=<ID=L,Number=.,Type=String,Description="l">\n'
    '##INFO=<ID=C,Number=1,Type=Character,Description="c">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
    '##FORMAT=<ID=S,Number=1,Type=String,Description="s">\n'
    '##FORMAT=<ID=K,Number=1,Type=Character,Description="k">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n"
)
ESCAPE_ROWS = [
    "chr1\t1\ta%3Bb\tA\tC\t.\t.\tX=p.Gly12=\tS:K\t50%:%3b\n",
    "chr1\t2\t.\tA\tC\t.\t.\tX=a%3Bb%2C%zz%;L=a%2Cb,é,100%25;C=%3B\tS:K\ta%3Ab:x\n",
    "chr1\t3\t.\tA\tC\t.\t.\tX=%C3%A9%FF\tS\t%%41,%4%41\n",
    "chr1\t4\t.\tA\tC\t.\t.\t.\tS\t.\n",
    "chr1\t5\t.\tA\t<DEL>\t.\t.\tX=%2E;END=9\tS\tb=c\n",
    "chr1\t6\tuni\tA\tC\t.\t.\tX=漢字_ü_🧬\tS\tñ😀\n",
]


# ---------------------------------------------------------------------------
# Synthetic inputs
# ---------------------------------------------------------------------------

def make_rows(n, *, seed, contigs=DECLARED, span=60, first=0):
    """`n` records with unique IDs, on few positions so that ties abound."""
    rng = random.Random(seed)
    rows = []
    for i in range(first, first + n):
        chrom = rng.choice(contigs)
        pos = rng.randint(1, span)
        ref = rng.choice("ACGT")
        alts = rng.choice([["G"], ["T"], ["G", "T"], ["AT"]])
        af = ",".join(rng.choice(["0.25", "0.5", "1"]) for _ in alts)
        qual = rng.choice(["30", "12.5", "."])
        filt = rng.choice(["PASS", "q10", "."])
        info = f"DP={rng.randint(0, 999)};AF={af};TAG=t{i}"
        if rng.random() < 0.3:
            info += ";DB"
        s1 = f"{rng.choice(['0|1', '1|1', '0/0'])}:{rng.randint(0, 99)}"
        s2 = f"{rng.choice(['./.', '0/1'])}:{rng.randint(0, 99)}"
        rows.append(
            f"{chrom}\t{pos}\tv{i}\t{ref}\t{','.join(alts)}\t{qual}\t{filt}\t{info}\tGT:DP\t{s1}\t{s2}\n"
        )
    return rows


def expected_order(rows, declared=DECLARED):
    """Declared contigs first, then the others by first appearance; then by
    position; records at the same place keep their input order."""
    rank = {name: i for i, name in enumerate(declared)}
    for row in rows:
        rank.setdefault(row.split("\t", 1)[0], len(rank))

    def key(row):
        chrom, pos = row.split("\t", 2)[:2]
        return rank[chrom], int(pos)

    return sorted(rows, key=key)


def write_vcf(path, header, rows):
    # Bytes, so that Windows does not turn the line ends into CRLF
    path.write_bytes((header + "".join(rows)).encode("utf-8"))
    return path


def write_gzip(path, header, rows):
    """Plain gzip, one member, without the BGZF block layout."""
    path.write_bytes(gzip.compress((header + "".join(rows)).encode("utf-8")))
    return path


def write_input(directory, kind, header, rows, name="input"):
    """A VCF, gzip VCF, BGZF VCF or BCF holding `rows` in their order."""
    directory.mkdir(parents=True, exist_ok=True)
    if kind == "vcf":
        return write_vcf(directory / f"{name}.vcf", header, rows)
    if kind == "gzip":
        return write_gzip(directory / f"{name}.vcf.gz", header, rows)
    plain = write_vcf(directory / f"{name}.source.vcf", header, rows)
    target = directory / (f"{name}.vcf.gz" if kind == "bgzf" else f"{name}.bcf")
    bcftools.view(str(plain), output=str(target), output_type="z" if kind == "bgzf" else "b")
    plain.unlink()
    return target


def bgzf_blocks(data):
    """(offset, size) of each BGZF block."""
    blocks, offset = [], 0
    while offset < len(data):
        size = int.from_bytes(data[offset + 16:offset + 18], "little") + 1
        blocks.append((offset, size))
        offset += size
    return blocks


# ---------------------------------------------------------------------------
# Reading the outputs
# ---------------------------------------------------------------------------

def payload(path):
    """Uncompressed content: VCF text, or the binary BCF stream."""
    data = Path(path).read_bytes()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def record_lines(path, scratch):
    """Record lines of a VCF or BCF output, as VCF text."""
    path = Path(path)
    if str(path).lower().endswith(".bcf"):
        scratch.mkdir(parents=True, exist_ok=True)
        text = scratch / (path.name + ".as.vcf")
        if text.exists():
            text.unlink()
        bcftools.view(str(path), output=str(text), output_type="v")
        path = text
    lines = payload(path).decode("utf-8").splitlines(keepends=True)
    return [line for line in lines if not line.startswith("#")]


def header_lines(path):
    lines = payload(path).decode("utf-8").splitlines(keepends=True)
    return [line for line in lines if line.startswith("#")]


def tree(directory):
    """Every path under `directory`, relative and sorted."""
    directory = Path(directory)
    if not directory.exists():
        return None
    return sorted(str(p.relative_to(directory)) for p in directory.rglob("*"))


def sort(src, out, **options):
    return bcftools.sort(str(src), str(out), **options)


EXTENSIONS = {"v": ".vcf", "z": ".vcf.gz", "b": ".bcf"}


def check_format(path, output_type):
    data = Path(path).read_bytes()
    if output_type == "v":
        assert data.startswith(b"##fileformat=VCF")
        return
    assert data[:2] == b"\x1f\x8b" and data.endswith(BGZF_EOF)
    body = gzip.decompress(data)
    if output_type == "b":
        assert body[:3] == b"BCF"
    else:
        assert body.startswith(b"##fileformat=VCF")


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture(autouse=True)
def system_temp(tmp_path, monkeypatch):
    """The system temporary directory, private to each test and checked empty."""
    system = tmp_path / "system-temp"
    system.mkdir()
    for name in ("TMP", "TEMP", "TMPDIR"):
        monkeypatch.setenv(name, str(system))
    yield system
    assert tree(system) == [], "temporary files left in the system temporary directory"


@pytest.fixture
def dirs(tmp_path):
    """Separate folders for inputs, outputs, spills and conversions."""
    paths = {name: tmp_path / name for name in ("inp", "out", "spill", "scratch")}
    for path in paths.values():
        path.mkdir()
    return paths


def sort_both(src, dirs, name, limit, output_type=None, **options):
    """Sort with the default budget and with `limit`, into two outputs."""
    ext = EXTENSIONS[output_type or "v"]
    big = dirs["out"] / f"{name}.big{ext}"
    small = dirs["out"] / f"{name}.small{ext}"
    n_big = sort(src, big, output_type=output_type, **options)
    n_small = sort(src, small, output_type=output_type, memory_limit=limit,
                   temp_dir=dirs["spill"], **options)
    assert n_big == n_small
    assert tree(dirs["spill"]) == []
    return big, small, n_big


# ---------------------------------------------------------------------------
# Signature and budget
# ---------------------------------------------------------------------------

def test_signature_is_keyword_only_with_documented_defaults():
    params = inspect.signature(bcftools.sort).parameters
    assert list(params)[:2] == ["input", "output"]
    for name, default in [("output_type", None), ("memory_limit", DEFAULT_LIMIT), ("temp_dir", None)]:
        assert params[name].kind is inspect.Parameter.KEYWORD_ONLY, name
        assert params[name].default == default, name


@pytest.mark.parametrize("limit", [0, -1])
def test_non_positive_budget_is_refused_and_writes_nothing(dirs, limit):
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, make_rows(30, seed=1))
    out = dirs["out"] / "out.vcf"
    out.write_bytes(b"previous output\n")
    with pytest.raises(ValueError):
        sort(src, out, memory_limit=limit, temp_dir=dirs["spill"])
    assert out.read_bytes() == b"previous output\n"
    assert tree(dirs["out"]) == ["out.vcf"]
    assert tree(dirs["spill"]) == []
    with pytest.raises(ValueError):
        sort(src, dirs["out"] / "new.vcf", memory_limit=limit)
    assert tree(dirs["out"]) == ["out.vcf"]


@pytest.mark.parametrize("limit", [1, 64, DEFAULT_LIMIT, 1 << 40])
def test_any_positive_budget_is_accepted(dirs, limit):
    rows = make_rows(40, seed=2)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    out = dirs["out"] / "out.vcf"
    assert sort(src, out, memory_limit=limit, temp_dir=dirs["spill"]) == len(rows)
    assert record_lines(out, dirs["scratch"]) == expected_order(rows)
    assert tree(dirs["spill"]) == []


@pytest.mark.parametrize("output_type", ["v", "z", "b"])
def test_record_larger_than_the_budget_is_sorted_alone(dirs, output_type):
    """One record of a mebibyte among small ones, with budgets far below it."""
    rows = make_rows(30, seed=3)
    wide = rows[7].replace("TAG=t7", "TAG=" + "ACGT" * (1 << 18))
    rows[7] = wide
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    for limit in (1, 4096):
        big, small, n = sort_both(src, dirs, f"wide{limit}", limit, output_type)
        assert n == len(rows)
        assert payload(big) == payload(small)
        assert record_lines(small, dirs["scratch"]) == expected_order(rows)
        assert wide in record_lines(small, dirs["scratch"])


# ---------------------------------------------------------------------------
# Same result whatever the number of runs
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("limit", FORCED_LIMITS)
def test_forced_runs_match_one_run_on_every_field(dirs, limit):
    rows = make_rows(300, seed=4)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    big, small, n = sort_both(src, dirs, "all", limit)
    assert n == len(rows)
    assert big.read_bytes() == small.read_bytes()
    assert record_lines(small, dirs["scratch"]) == expected_order(rows)


@pytest.mark.parametrize("n", RUN_COUNTS)
def test_singleton_runs_around_the_fan_in(dirs, n):
    """A one-byte budget makes one run per record: 257 runs need three passes."""
    rows = make_rows(n, seed=100 + n, span=10_000)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    big, small, count = sort_both(src, dirs, f"n{n}", 1)
    assert count == n
    assert big.read_bytes() == small.read_bytes()
    assert record_lines(small, dirs["scratch"]) == expected_order(rows)


@pytest.mark.parametrize("n", [17, 21, 33, 257, 271, 300])
def test_ties_keep_the_input_order_across_merge_passes(dirs, n):
    """All records on three places: only a stable merge keeps the ID order."""
    rows = make_rows(n, seed=200 + n, contigs=["chr2", "chr1"], span=2)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    out = dirs["out"] / "ties.vcf"
    assert sort(src, out, memory_limit=1, temp_dir=dirs["spill"]) == n
    got = record_lines(out, dirs["scratch"])
    assert got == expected_order(rows)
    for place in {tuple(r.split("\t", 2)[:2]) for r in rows}:
        ids = [r.split("\t")[2] for r in got if tuple(r.split("\t", 2)[:2]) == place]
        assert ids == sorted(ids, key=lambda i: int(i[1:])), place


def test_reverse_and_sorted_inputs(dirs):
    rows = expected_order(make_rows(300, seed=5, span=100_000))
    for name, order in [("sorted", rows), ("reverse", rows[::-1])]:
        src = write_vcf(dirs["inp"] / f"{name}.vcf", HEADER, order)
        big, small, _ = sort_both(src, dirs, name, 1)
        assert big.read_bytes() == small.read_bytes()
        assert record_lines(small, dirs["scratch"]) == expected_order(order)
    # Positions compare as numbers, not as text
    numeric = [r for r in rows if r.startswith("chr1\t")]
    positions = [int(r.split("\t")[1]) for r in numeric]
    assert positions == sorted(positions)


def test_declared_contigs_then_unknown_ones_by_first_appearance(dirs):
    """Unknown contigs first seen late, after many runs, still come in the
    order of their first appearance in the whole input."""
    early = make_rows(150, seed=6, contigs=["chrZ", "chr10", "chr1"])
    late = make_rows(150, seed=7, contigs=["chrA", "chrZ", "chr2", "chrM"], first=150)
    rows = early + late
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    big, small, _ = sort_both(src, dirs, "unknown", 1)
    assert big.read_bytes() == small.read_bytes()
    got = record_lines(small, dirs["scratch"])
    assert got == expected_order(rows)
    seen = list(dict.fromkeys(r.split("\t", 1)[0] for r in got))
    unknown = [c for c in dict.fromkeys(r.split("\t", 1)[0] for r in rows) if c not in DECLARED]
    assert unknown[0] == "chrZ" and set(unknown) == {"chrZ", "chrA", "chrM"}
    assert seen == DECLARED + unknown


def test_no_declared_contig_follows_first_appearance(dirs):
    header = "".join(l for l in HEADER.splitlines(keepends=True) if not l.startswith("##contig"))
    rows = make_rows(120, seed=8, contigs=["chr7", "chr3", "chrX", "chr11"])
    src = write_vcf(dirs["inp"] / "in.vcf", header, rows)
    big, small, _ = sort_both(src, dirs, "nocontig", 1)
    assert big.read_bytes() == small.read_bytes()
    assert record_lines(small, dirs["scratch"]) == expected_order(rows, declared=[])


# ---------------------------------------------------------------------------
# Formats, encodings and shapes
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("output_type", ["v", "z", "b"])
@pytest.mark.parametrize("kind", ["vcf", "gzip", "bgzf", "bcf"])
def test_every_input_format_to_every_output_format(dirs, kind, output_type):
    rows = make_rows(60, seed=9)
    src = write_input(dirs["inp"], kind, HEADER, rows)
    for limit in (1, 512):
        big, small, n = sort_both(src, dirs, f"{kind}{limit}", limit, output_type)
        assert n == len(rows)
        check_format(small, output_type)
        assert payload(big) == payload(small)
        assert record_lines(small, dirs["scratch"]) == expected_order(rows)


@pytest.mark.parametrize("output_type", ["v", "z", "b"])
def test_output_type_follows_the_extension(dirs, output_type):
    rows = make_rows(25, seed=10)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    out = dirs["out"] / ("by-name" + EXTENSIONS[output_type])
    assert sort(src, out, memory_limit=1, temp_dir=dirs["spill"]) == len(rows)
    check_format(out, output_type)
    assert record_lines(out, dirs["scratch"]) == expected_order(rows)


@pytest.mark.parametrize("output_type", ["v", "z", "b"])
@pytest.mark.parametrize("kind", ["vcf", "bcf"])
def test_escapes_and_non_ascii_text_survive_the_spills(dirs, kind, output_type):
    chr2 = [r.replace("chr1\t", "chr2\t", 1) for r in ESCAPE_ROWS]
    rows = [row for pair in zip(chr2[::-1], ESCAPE_ROWS[::-1]) for row in pair]
    src = write_input(dirs["inp"], kind, ESCAPE_HEADER, rows)
    big, small, n = sort_both(src, dirs, "escapes", 1, output_type)
    assert n == len(rows)
    assert payload(big) == payload(small)
    assert record_lines(small, dirs["scratch"]) == ESCAPE_ROWS + chr2


def test_many_samples(dirs):
    samples = [f"sample_{i}" for i in range(400)]
    header = HEADER.replace("\ts1\ts2\n", "\t" + "\t".join(samples) + "\n")
    rng = random.Random(11)
    rows = []
    for i in range(40):
        values = "\t".join(f"{rng.choice(['0|0', '0|1', './.'])}:{rng.randint(0, 60)}" for _ in samples)
        rows.append(f"chr{rng.choice([1, 2])}\t{rng.randint(1, 20)}\tv{i}\tA\tG\t30\tPASS\tDP=1\tGT:DP\t{values}\n")
    for output_type in ("v", "b"):
        src = write_vcf(dirs["inp"] / "wide.vcf", header, rows)
        big, small, _ = sort_both(src, dirs, f"samples{output_type}", 1, output_type)
        assert payload(big) == payload(small)
        assert record_lines(small, dirs["scratch"]) == expected_order(rows)


@pytest.mark.parametrize("output_type", ["v", "z", "b"])
def test_position_zero_sorts_first_when_supported(dirs, output_type):
    rows = [
        "chr1\t5\tc\tA\tG\t.\t.\t.\tGT:DP\t0|1:1\t0|1:1\n",
        "chr2\t0\td\tN\tA\t.\t.\t.\tGT:DP\t0|1:1\t0|1:1\n",
        "chr1\t0\ta\tN\tA\t.\t.\t.\tGT:DP\t0|1:1\t0|1:1\n",
        "chr1\t1\tb\tA\tG\t.\t.\t.\tGT:DP\t0|1:1\t0|1:1\n",
        "chr1\t0\ta2\tN\tC\t.\t.\t.\tGT:DP\t0|1:1\t0|1:1\n",
    ]
    src = write_vcf(dirs["inp"] / "zero.vcf", HEADER, rows)
    probe = dirs["scratch"] / ("probe" + EXTENSIONS[output_type])
    try:
        sort(src, probe, output_type=output_type)
        record_lines(probe, dirs["scratch"])
    except SORT_ERRORS as e:
        pytest.skip(f"position 0 not supported for {output_type!r}: {e}")
    big, small, _ = sort_both(src, dirs, "zero", 1, output_type)
    assert payload(big) == payload(small)
    ids = [r.split("\t")[2] for r in record_lines(small, dirs["scratch"])]
    assert ids == ["a", "a2", "b", "c", "d"]


@pytest.mark.parametrize("output_type", ["v", "z", "b"])
@pytest.mark.parametrize("kind", ["vcf", "gzip", "bgzf", "bcf"])
def test_empty_input(dirs, kind, output_type):
    src = write_input(dirs["inp"], kind, HEADER, [])
    big, small, n = sort_both(src, dirs, "empty", 1, output_type)
    assert n == 0
    check_format(small, output_type)
    assert payload(big) == payload(small)
    assert record_lines(small, dirs["scratch"]) == []
    if output_type != "b":
        assert header_lines(small)[-1] == HEADER.splitlines(keepends=True)[-1]


# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("as_path", [True, False])
def test_unicode_and_spaces_in_every_path(tmp_path, as_path):
    base = tmp_path / "données é 漢字 ü" / "sous dossier"
    spill = base / "tri temporaire ñ"
    spill.mkdir(parents=True)
    rows = make_rows(50, seed=12)
    src = write_input(base, "bgzf", HEADER, rows, name="entrée variants")
    for output_type in ("v", "b"):
        out = base / ("sortie triée" + EXTENSIONS[output_type])
        temp = spill if as_path else str(spill)
        assert sort(src, out, memory_limit=1, temp_dir=temp, output_type=output_type) == len(rows)
        assert record_lines(out, tmp_path / "scratch") == expected_order(rows)
        assert tree(spill) == []
    assert tree(base) == sorted(["entrée variants.vcf.gz", "sortie triée.vcf", "sortie triée.bcf",
                                 "tri temporaire ñ"])


@pytest.mark.parametrize("as_path", [True, False])
def test_temp_dir_accepts_path_and_str(dirs, as_path):
    rows = make_rows(40, seed=13)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    out = dirs["out"] / "out.vcf"
    temp = dirs["spill"] if as_path else str(dirs["spill"])
    assert sort(src, out, memory_limit=1, temp_dir=temp) == len(rows)
    assert record_lines(out, dirs["scratch"]) == expected_order(rows)
    assert tree(dirs["spill"]) == []


def test_default_temp_dir_leaves_nothing(dirs):
    rows = make_rows(40, seed=14)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    out = dirs["out"] / "out.vcf"
    assert sort(src, out, memory_limit=1) == len(rows)
    assert record_lines(out, dirs["scratch"]) == expected_order(rows)
    assert tree(dirs["out"]) == ["out.vcf"]
    assert tree(dirs["inp"]) == ["in.vcf"]


def test_success_replaces_a_previous_output(dirs):
    rows = make_rows(40, seed=15)
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, rows)
    out = dirs["out"] / "out.vcf"
    out.write_bytes(b"previous output\n")
    sort(src, out, memory_limit=1, temp_dir=dirs["spill"])
    assert record_lines(out, dirs["scratch"]) == expected_order(rows)
    assert tree(dirs["out"]) == ["out.vcf"]


# ---------------------------------------------------------------------------
# Failures keep the previous output and leave no temporary file
# ---------------------------------------------------------------------------

def corrupt_text(directory):
    rows = make_rows(200, seed=16)
    rows.append("chr1\tnot-a-position\tbad\tA\tG\t.\t.\t.\tGT:DP\t0|1:1\t0|1:1\n")
    return write_vcf(directory / "late.vcf", HEADER, rows)


def corrupt_gzip(directory):
    """Plain gzip whose deflate stream breaks near its end."""
    rows = make_rows(600, seed=17)
    path = write_gzip(directory / "late.vcf.gz", HEADER, rows)
    data = bytearray(path.read_bytes())
    for i in range(len(data) - 40, len(data) - 24):
        data[i] ^= 0xFF
    path.write_bytes(bytes(data))
    return path


def corrupt_bcf(directory):
    """A BCF that keeps its EOF marker but whose last data block is damaged."""
    rows = make_rows(900, seed=18)
    rows = [r.replace(f"TAG=t{i}", f"TAG={random.Random(i).getrandbits(800):x}")
            for i, r in enumerate(rows)]
    path = write_input(directory, "bcf", HEADER, rows, name="late")
    data = bytearray(path.read_bytes())
    blocks = bgzf_blocks(bytes(data))
    assert len(blocks) >= 4, "the fixture must span several BGZF blocks"
    offset, size = blocks[-2]
    for i in range(offset + 18 + size // 3, offset + 18 + size // 3 + 16):
        data[i] ^= 0xFF
    path.write_bytes(bytes(data))
    return path


CORRUPTIONS = {"text": corrupt_text, "gzip": corrupt_gzip, "bcf": corrupt_bcf}


@pytest.mark.parametrize("limit", [1, 4096, DEFAULT_LIMIT])
@pytest.mark.parametrize("damage", list(CORRUPTIONS))
def test_late_corruption_keeps_previous_output(dirs, damage, limit):
    src = CORRUPTIONS[damage](dirs["inp"])
    inputs = tree(dirs["inp"])
    for output_type in ("v", "z", "b"):
        out = dirs["out"] / ("previous" + EXTENSIONS[output_type])
        out.write_bytes(b"previous output\n")
        with pytest.raises(SORT_ERRORS):
            sort(src, out, memory_limit=limit, temp_dir=dirs["spill"], output_type=output_type)
        assert out.read_bytes() == b"previous output\n"
        assert tree(dirs["spill"]) == []
        fresh = dirs["out"] / ("fresh" + EXTENSIONS[output_type])
        with pytest.raises(SORT_ERRORS):
            sort(src, fresh, memory_limit=limit, output_type=output_type)
        assert not fresh.exists()
    assert tree(dirs["out"]) == ["previous.bcf", "previous.vcf", "previous.vcf.gz"]
    assert tree(dirs["inp"]) == inputs


@pytest.mark.parametrize("limit", [1, 4096, DEFAULT_LIMIT])
def test_invalid_temp_dir_keeps_previous_output(dirs, limit):
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, make_rows(100, seed=19))
    out = dirs["out"] / "out.vcf"
    out.write_bytes(b"previous output\n")
    missing = dirs["spill"] / "missing"
    regular = dirs["spill"] / "a file"
    regular.write_bytes(b"not a folder\n")
    for temp in (missing, str(missing), regular, str(regular)):
        with pytest.raises(SORT_ERRORS):
            sort(src, out, memory_limit=limit, temp_dir=temp)
        assert out.read_bytes() == b"previous output\n"
        assert not missing.exists()
        assert regular.read_bytes() == b"not a folder\n"
    assert tree(dirs["out"]) == ["out.vcf"]
    assert tree(dirs["spill"]) == ["a file"]


def test_output_aliasing_the_input_is_refused(dirs):
    src = write_vcf(dirs["inp"] / "in.vcf", HEADER, make_rows(60, seed=20))
    before = src.read_bytes()
    with pytest.raises(SORT_ERRORS):
        sort(src, src, memory_limit=1, temp_dir=dirs["spill"])
    assert src.read_bytes() == before
    assert tree(dirs["inp"]) == ["in.vcf"]
    assert tree(dirs["spill"]) == []
