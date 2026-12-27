"""Public VariantFile contracts on wide text VCF streams, threads 1 to 8.

These widths exercise the short batches used for large cohorts. Each stream
crosses multiple block boundaries. Synthetic data only.
"""
import gc
import gzip
import zlib

import pytest

import rubam

WIDTHS = [1024, 2047, 2048, 2100]
THREADS = [1, 2, 4, 8]
FORMATS = ["vcf", "bgzf", "gzip"]
ROWS = 40


def _gt(i, j):
    return [(0, 1), (1, 1), (0, 0)][(i + j) % 3]


def _dp(i, j):
    return (i * 31 + j) % 1000


def _contig_pos(i):
    # Repeated positions, and a second contig with its own repeats.
    return ("c1", 1 + i // 3) if i < ROWS // 2 else ("c2", 1 + (i - ROWS // 2) // 5)


def _line(i, width, info=None):
    contig, pos = _contig_pos(i)
    if info is None:
        info = "X=%d" % i if i % 2 else "."
    calls = "".join("\t%s:%d" % ("/".join(map(str, _gt(i, j))), _dp(i, j)) for j in range(width))
    return "%s\t%d\tv%d\tA\tG\t.\tPASS\t%s\tGT:DP%s\n" % (contig, pos, i, info, calls)


def _header(width):
    return ("##fileformat=VCFv4.3\n"
            "##contig=<ID=c1,length=1000000>\n##contig=<ID=c2,length=1000000>\n"
            '##INFO=<ID=X,Number=1,Type=Integer,Description="x">\n'
            '##INFO=<ID=S,Number=1,Type=String,Description="s">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join("S%d" % j for j in range(width)) + "\n")


def _bgzf_block(data):
    deflate = zlib.compressobj(1, zlib.DEFLATED, -15)
    raw = deflate.compress(data) + deflate.flush()
    return (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
            + (len(raw) + 25).to_bytes(2, "little") + raw
            + zlib.crc32(data).to_bytes(4, "little") + len(data).to_bytes(4, "little"))


EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def _write(path, text, fmt):
    data = text.encode()
    if fmt == "vcf":
        path = path.with_suffix(".vcf")
        path.write_bytes(data)
    elif fmt == "gzip":
        path = path.with_suffix(".vcf.gz")
        path.write_bytes(gzip.compress(data, compresslevel=1))
    else:
        path = path.with_suffix(".vcf.gz")
        step = 60000
        path.write_bytes(b"".join(_bgzf_block(data[k:k + step])
                                  for k in range(0, len(data), step)) + EOF_BLOCK)
    return str(path)


@pytest.fixture(scope="module")
def wide(tmp_path_factory):
    """Path of a wide file, built once per (width, format, damage)."""
    cache = {}

    def build(width, fmt, damage=None):
        key = (width, fmt, damage)
        if key not in cache:
            lines = [_line(i, width) for i in range(ROWS)]
            if damage is not None:
                lines[damage] = lines[damage].replace("\t%d\t" % _contig_pos(damage)[1],
                                                      "\tx\t", 1)
            base = tmp_path_factory.mktemp("wide") / ("w%d_%s" % (width, damage))
            cache[key] = _write(base, _header(width) + "".join(lines), fmt)
        return cache[key]
    return build


def _key(r):
    return (r.contig, r.pos, r.id)


def _expected_key(i):
    return _contig_pos(i) + ("v%d" % i,)


def _check(r, i, width, columns, projected=False):
    """Values of `r`, decoded from row `i`, at the given sample columns.
    A sample projection discards INFO other than END."""
    assert _key(r) == _expected_key(i)
    assert r.info == ({"X": i} if i % 2 and not projected else {})
    for j in columns:
        call = r.samples["S%d" % j]
        assert call["GT"] == _gt(i, j) and call["DP"] == _dp(i, j), (i, j)
    return r


def _ends(width):
    return [0, width // 2, width - 1]


@pytest.mark.parametrize("threads", THREADS)
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("width", WIDTHS)
def test_retained_records_survive_mutation_and_recycling(wide, width, fmt, threads):
    """Kept records, records mutated then dropped, and sample views of dropped
    records must not share a buffer with records decoded later."""
    columns = _ends(width)
    kept, views, seen = [], [], []
    with rubam.VariantFile(wide(width, fmt), threads=threads) as f:
        for i, r in enumerate(f):
            seen.append(_key(_check(r, i, width, columns)))
            if i % 5 == 0:
                kept.append((i, r))
            elif i % 5 == 1:
                views.append((i, r.samples["S%d" % (width - 1)]))
            else:
                # Mutated, then released to the pool when `r` is rebound.
                r.set_info("X", -1)
                r.set_position(999999)
                assert r.info == {"X": -1} and r.pos == 999999
        del r
        gc.collect()
    assert seen == [_expected_key(i) for i in range(ROWS)]
    for i, r in kept:
        _check(r, i, width, columns)
    for i, v in views:
        assert v["GT"] == _gt(i, width - 1) and v["DP"] == _dp(i, width - 1)


@pytest.mark.parametrize("threads", [2, 8])
@pytest.mark.parametrize("width", [1024, 2100])
def test_projection_applies_to_recycled_records(wide, width, threads):
    """A buffer reused after a projected record must be decoded whole again,
    then projected, for every record; dropping samples removes them all.
    Projection also discards INFO other than END: no stale INFO may leak."""
    chosen = [1, width // 2, width - 1]
    names = ["S%d" % j for j in chosen]
    with rubam.VariantFile(wide(width, "bgzf"), threads=threads) as f:
        f.subset_samples(names)
        kept = []
        for i, r in enumerate(f):
            assert list(r.samples) == names
            _check(r, i, width, chosen, projected=True)
            if i % 7 == 0:
                kept.append((i, r))
            else:
                r.set_info("X", -2)
    for i, r in kept:
        assert list(r.samples) == names
        _check(r, i, width, chosen, projected=True)
    with rubam.VariantFile.open(wide(width, "gzip"), threads=threads, drop_samples=True) as f:
        got = []
        for r in f:
            assert not list(r.samples) and r.info == {}
            got.append(_key(r))
    assert got == [_expected_key(i) for i in range(ROWS)]


@pytest.mark.parametrize("threads", THREADS)
@pytest.mark.parametrize("fmt", FORMATS)
def test_tell_seek_and_reset_mid_stream(wide, fmt, threads):
    """tell() names the next record even while blocks are in flight; seek()
    and reset() restart there without loss, duplication or reordering."""
    width = 2048
    expected = [_expected_key(i) for i in range(ROWS)]
    with rubam.VariantFile(wide(width, fmt), threads=threads) as f:
        it = iter(f)
        head = [_key(next(it)) for _ in range(13)]
        mark = f.tell()
        one = _key(next(it))
        rest = [_key(r) for r in f]
        assert head + [one] + rest == expected
        assert not list(f)
        for _ in range(2):
            assert f.seek(mark) == mark and f.tell() == mark
            assert _key(next(iter(f))) == expected[13]
            # Seek again with a partly consumed read-ahead.
            f.seek(mark)
            assert [_key(r) for r in f] == expected[13:]
        f.reset()
        r = next(iter(f))
        _check(r, 0, width, _ends(width))
        assert [_key(r)] + [_key(x) for x in f] == expected
        f.seek(mark)
        assert _key(next(iter(f))) == expected[13]


@pytest.mark.parametrize("threads", THREADS)
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("width,damage", [(1024, 24), (1024, 25), (2100, 27)])
def test_late_error_keeps_valid_prefix(wide, width, fmt, threads, damage):
    """Every record before a damaged line is delivered, in order and intact,
    then the error is raised, again on retry, and the cursor stays put."""
    columns = _ends(width)
    with rubam.VariantFile(wide(width, fmt, damage), threads=threads) as f:
        it = iter(f)
        kept = [_check(next(it), i, width, columns) for i in range(damage)]
        mark = f.tell()
        for _ in range(2):
            with pytest.raises(OSError):
                next(it)
            assert f.tell() == mark
        f.reset()
        again = [_key(next(it)) for _ in range(damage)]
        with pytest.raises(OSError):
            next(it)
    assert again == [_expected_key(i) for i in range(damage)]
    for i, r in enumerate(kept):
        _check(r, i, width, columns)


@pytest.mark.parametrize("threads", [2, 4, 8])
@pytest.mark.parametrize("fmt", FORMATS)
def test_early_close_with_blocks_in_flight(wide, fmt, threads):
    """Closing after two records, with workers still busy, keeps what was
    returned, closes the iterator and leaves the file readable again."""
    width = 2100
    columns = _ends(width)
    path = wide(width, fmt)
    for _ in range(3):
        f = rubam.VariantFile(path, threads=threads)
        it = iter(f)
        kept = [next(it), next(it)]
        f.close()
        with pytest.raises(ValueError, match="closed"):
            next(it)
        del f
        gc.collect()
        for i, r in enumerate(kept):
            _check(r, i, width, columns)
    with rubam.VariantFile(path, threads=threads) as f:
        assert [_key(r) for r in f] == [_expected_key(i) for i in range(ROWS)]


@pytest.mark.parametrize("threads", [1, 2, 8])
def test_lines_larger_than_a_block(tmp_path, threads):
    """Lines beyond the 1 MiB block budget and the 2 MiB buffer kept for reuse
    are framed whole, in order, between ordinary wide lines."""
    width = 2048
    sizes = {1: 1100 * 1024, 3: 2200 * 1024}
    lines = [_line(i, width, info="S=%s" % ("ab" * (sizes[i] // 2)) if i in sizes else None)
             for i in range(6)]
    path = _write(tmp_path / "long", _header(width) + "".join(lines), "bgzf")
    del lines
    with rubam.VariantFile(path, threads=threads) as f:
        got = []
        for i, r in enumerate(f):
            assert _key(r) == _expected_key(i)
            info = r.info
            if i in sizes:
                assert len(info["S"]) == sizes[i] and info["S"][:4] == "abab"
            else:
                assert info == ({"X": i} if i % 2 else {})
            call = r.samples["S%d" % (width - 1)]
            assert call["GT"] == _gt(i, width - 1) and call["DP"] == _dp(i, width - 1)
            got.append(i)
        assert got == list(range(6))


@pytest.mark.parametrize("width", [2100, 16385])
def test_wide_bcf_shards_and_shared_cursor(tmp_path, width):
    """Cover both sides of the budget for two simultaneously active contigs."""
    indices = [0, 1, 2, 3, 4, 5, 6, 7, 8, 20, 21, 22, 23, 24, 25, 26, 27, 28]
    cols = _ends(width)
    src = _write(tmp_path / "cohort", _header(width) + "".join(_line(i, width) for i in indices), "vcf")
    bcf = str(tmp_path / "cohort.bcf")
    with rubam.VariantFile(src, threads=8) as f, rubam.VariantFile(bcf, "wb", header=f.header) as out:
        for record in f:
            out.write(record)
    for indexed in (False, True):
        if indexed:
            rubam.tools.bcftools.index(bcf, csi=True)
        with rubam.VariantFile(bcf, threads=8) as f:
            assert f.threads == 8
            f.subset_samples(["S%d" % j for j in reversed(cols)])
            it = iter(f)
            kept = next(it)
            mark = f.tell()
            for i in indices[1:]:
                _check(next(it), i, width, cols, projected=True)
            assert not list(it)
            f.seek(mark)
            _check(next(it), indices[1], width, cols, projected=True)
            f.reset()
            assert [_key(r) for r in f] == [_expected_key(i) for i in indices]
        _check(kept, indices[0], width, cols, projected=True)
