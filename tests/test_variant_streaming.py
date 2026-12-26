"""Indexed VariantFile.fetch and fetch_1based streaming: VCF TBI, VCF CSI, BCF CSI.

Synthetic data only. BGZF blocks are stored without compression, so a damaged
copy of the same length keeps every block offset and the index built on the
intact file stays valid for it.
"""
import gc
import gzip
import os
from pathlib import Path
import struct
import subprocess
import sys
import zlib

import pytest

import rubam

KINDS = ["vcf-tbi", "vcf-csi", "bcf-csi"]
EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
HEADER = (
    "##fileformat=VCFv4.3\n"
    "##contig=<ID=a,length=1000>\n##contig=<ID=c,length=100000>\n"
    "##contig=<ID=e,length=1000>\n##contig=<ID=z,length=1000>\n"
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
)


def _block(data):
    deflate = zlib.compressobj(0, zlib.DEFLATED, -15)
    raw = deflate.compress(data) + deflate.flush()
    return (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
            + struct.pack("<H", len(raw) + 25) + raw
            + struct.pack("<II", zlib.crc32(data), len(data)))


def _bgzf(data, size=512):
    return b"".join(_block(data[i:i + size]) for i in range(0, len(data), size)) + EOF_BLOCK


def _row(chrom, pos, rid, ref="A", alt="G", info=".", i=0):
    return "%s\t%d\t%s\t%s\t%s\t.\tPASS\t%s\tGT:DP\t0/0:%d\t%s:%d\t1|0:%d\n" % (
        chrom, pos, rid, ref, alt, info, i, "0/1" if i % 2 else "1/1", i + 1, i + 2)


def _bcf_records(raw):
    """Offsets of each record in an uncompressed BCF stream."""
    offset, found = 9 + struct.unpack_from("<I", raw, 5)[0], []
    while offset < len(raw):
        shared, indiv = struct.unpack_from("<II", raw, offset)
        found.append(offset)
        offset += 8 + shared + indiv
    return found


def _build(tmp_path, kind, rows, damage=None):
    """Write and index `rows`; with `damage` (a row index), damage that row afterwards."""
    text = (HEADER + "".join(rows)).encode()
    if kind == "bcf-csi":
        plain, path = tmp_path / "plain.vcf", tmp_path / "data.bcf"
        plain.write_bytes(text)
        with rubam.VariantFile(str(plain)) as f, \
                rubam.VariantFile(str(path), "wb", header=f.header) as w:
            for record in f:
                w.write(record)
        data = gzip.decompress(path.read_bytes())
    else:
        path, data = tmp_path / "data.vcf.gz", text
    path.write_bytes(_bgzf(data))
    rubam.tools.bcftools.index(str(path), csi=kind != "vcf-tbi")
    if damage is not None:
        bad = bytearray(data)
        if kind == "bcf-csi":
            # Typed descriptor of the ID field: type 4 does not exist.
            bad[_bcf_records(data)[damage] + 8 + 24] = 0x04
        else:
            line = rows[damage].encode()
            at = data.index(line) + line.index(b"\t") + 1
            bad[at] = ord("x")  # first digit of POS
        assert len(bad) == len(data)
        path.write_bytes(_bgzf(bytes(bad)))
        # Exercise the late decoder error even on fine-grained filesystems.
        Path(str(path) + (".tbi" if kind == "vcf-tbi" else ".csi")).touch()
    return str(path)


# Spans, 1-based inclusive: duplicates at 100 and 5000, a deletion starting
# before 100, a symbolic deletion ending at 180 by INFO/END.
BOUNDS = [("c", 98, "AAAAA", "A", "."), ("c", 100, "A", "G", "."), ("c", 100, "A", "T", "."),
          ("c", 100, "A", "C", "."), ("c", 100, "ACGT", "A", "."),
          ("c", 150, "N", "<DEL>", "END=180"), ("c", 200, "A", "G", "."),
          ("c", 201, "A", "G", "."), ("c", 201, "A", "T", ".")]
BOUNDS += [("c", 5000, "A", "G", ".")] * 30 + [("c", p, "A", "G", ".") for p in range(5001, 9000, 97)]
BOUNDS += [("z", 1, "A", "G", "."), ("z", 1000, "A", "G", ".")]
BOUND_ROWS = [_row(c, p, "r%d" % i, ref, alt, info, i) for i, (c, p, ref, alt, info) in enumerate(BOUNDS)]


def _span(entry):
    _, pos, ref, _, info = entry
    end = int(info[4:]) if info.startswith("END=") else pos - 1 + len(ref)
    return pos - 1, end


def _expected(contig, start, end):
    return [("r%d" % i,) for i, e in enumerate(BOUNDS)
            if e[0] == contig and _span(e)[0] < end and _span(e)[1] > start]


def _ids(records):
    return [r.ids for r in records]


@pytest.fixture(params=KINDS)
def bounds(request, tmp_path):
    return _build(tmp_path, request.param, BOUND_ROWS)


@pytest.mark.parametrize("start,end,first", [
    (0, 97, None), (97, 98, "r0"), (99, 100, "r0"), (101, 102, "r0"), (102, 103, "r4"),
    (103, 104, None), (149, 150, "r5"), (179, 180, "r5"), (180, 181, None),
    (199, 201, "r6"), (200, 201, "r7"), (4999, 5000, "r9"), (4998, 4999, None),
    (8000, 10 ** 9, "r70"),
])
def test_bounds_and_duplicates_match_overlap(bounds, start, end, first):
    expected = _expected("c", start, end)
    assert [i for (i,) in expected[:1]] == ([first] if first else [])
    with rubam.VariantFile(bounds) as f:
        assert _ids(f.fetch("c", start, end)) == expected
        assert _ids(f.fetch_1based("c", start + 1, end)) == expected


@pytest.mark.parametrize("kind", KINDS)
def test_damage_after_valid_prefix_is_reported_late_and_stays(tmp_path, kind):
    rows = [_row("a", p, "a%d" % p, i=p) for p in range(1, 21)]
    rows += [_row("c", p, "c%d" % p, i=p) for p in range(1000, 1400)]
    path = _build(tmp_path, kind, rows, damage=20 + 300)  # the record at c:1300
    with rubam.VariantFile(path) as f:
        main = iter(f)
        assert next(main).pos == 1
        damaged = f.fetch("c", 999, 2000)
        assert [next(damaged).pos for _ in range(300)] == list(range(1000, 1300))
        for _ in range(3):
            with pytest.raises(OSError):
                next(damaged)
        assert [r.pos for r in f.fetch_1based("c", 1000, 1100)] == list(range(1000, 1101))
        assert [r.pos for r in f.fetch("a", 0, 1000)] == list(range(1, 21))
        assert next(main).pos == 2


@pytest.mark.parametrize("threads", [1, 3])
def test_interleaved_iterators_ignore_main_cursor_and_close(bounds, threads):
    whole_c = _expected("c", 0, 10 ** 6)
    with rubam.VariantFile(bounds, threads=threads) as f:
        main = iter(f)
        assert _ids(next(main) for _ in range(3)) == [("r0",), ("r1",), ("r2",)]
        first, second, other = f.fetch("c", 0, 10 ** 6), f.fetch_1based("c", 1, 10 ** 6), f.fetch("z", 0, 1000)
        got = {"first": [], "second": [], "main": []}
        for _ in range(5):
            got["first"].append(next(first).ids)
            got["second"].append(next(second).ids)
            got["main"].append(next(main).ids)
        got["second"].append(next(second).ids)
        assert got["main"] == [("r%d" % i,) for i in range(3, 8)]
        assert next(other).ids == ("r%d" % (len(BOUNDS) - 2),)
        unread = f.fetch("c", 4999, 5000)
    with pytest.raises(ValueError):
        f.fetch("c", 0, 1)
    with pytest.raises(ValueError):
        f.fetch_1based("c", 1, 1)
    assert got["first"] + _ids(first) == whole_c
    assert got["second"] + _ids(second) == whole_c
    assert _ids(other) == [("r%d" % (len(BOUNDS) - 1),)]
    assert len(list(unread)) == 30
    for it in (first, second, other, unread):
        with pytest.raises(StopIteration):
            next(it)


@pytest.mark.parametrize("kind", KINDS)
def test_iterator_outlives_unreferenced_parent(tmp_path, kind):
    path = _build(tmp_path, kind, BOUND_ROWS)
    it = rubam.VariantFile(path).fetch("c", 4999, 5000)
    gc.collect()
    assert len(list(it)) == 30


def test_empty_regions_and_rejected_arguments(bounds):
    with rubam.VariantFile(bounds) as f:
        for contig, start, end in [("e", 0, 1000), ("c", 300, 4999), ("c", 100, 100),
                                   ("c", 9000, 100000), ("z", 1, 999)]:
            it = f.fetch(contig, start, end)
            assert list(it) == []
            with pytest.raises(StopIteration):
                next(it)
        assert list(f.fetch_1based("e", 1, 1000)) == []
        for start, end in [(0, 5), (6, 5)]:
            with pytest.raises(ValueError):
                f.fetch_1based("c", start, end)
        with pytest.raises(ValueError):
            f.fetch("absent", 0, 10)


@pytest.mark.parametrize("kind", KINDS)
def test_sample_selection_applies_to_every_streamed_record(tmp_path, kind):
    path = _build(tmp_path, kind, BOUND_ROWS)
    with rubam.VariantFile(path) as f:
        f.subset_samples(["C", "A"])
        assert f.header.samples == ("A", "C")
        first, second = f.fetch("c", 4999, 9000), f.fetch("c", 0, 300)
        records = []
        for _ in range(9):
            records += [next(first), next(second)]
        records += list(first) + list(second)
        with pytest.raises(ValueError):
            f.subset_samples(["B"])
    assert len(records) == len(_expected("c", 4999, 9000)) + len(_expected("c", 0, 300))
    for r in records:
        i = int(r.ids[0][1:])
        assert tuple(r.samples) == ("A", "C")
        assert r.samples["A"]["DP"] == i and r.samples["C"]["DP"] == i + 2
        assert r.samples["C"]["GT"] == (1, 0) and r.samples["C"].phased
        with pytest.raises(KeyError):
            r.samples["B"]
    with rubam.VariantFile(path, drop_samples=True) as f:
        assert [len(r.samples) for r in f.fetch("c", 4999, 5000)] == [0] * 30


def test_early_close_releases_query_and_keeps_returned_samples(bounds):
    with rubam.VariantFile(bounds) as source:
        query = source.fetch("c", 0, 100000)
        record = next(query)
    query.close()
    query.close()
    assert not list(query)
    # On Windows an outstanding reader can prevent replacing this file.
    Path(bounds).unlink()
    assert record.pos == 98 and record.samples["B"]["DP"] == 1


@pytest.mark.parametrize("ext", [".vcf", ".vcf.gz", ".bcf"])
def test_export_publishes_only_complete_regions(bounds, tmp_path, ext):
    path = str(tmp_path / ("export" + ext))
    with rubam.VariantFile(bounds) as f:
        f.subset_samples(["C", "A"])
        main = iter(f)
        next(main)
        cursor = f.tell()
        expected = list(f.fetch("c", 99, 180))
        assert f.export_region("c", 99, 180, path) == len(expected) == 6
        assert f.tell() == cursor

    def fields(r):
        return r.ids, r.pos, r.stop, r.ref, r.alts, r.info, [
            (key, r.samples[key]["GT"], r.samples[key]["DP"], r.samples[key].phased)
            for key in r.samples
        ]

    with rubam.VariantFile(path) as output:
        assert output.header.samples == ("A", "C")
        assert [fields(r) for r in output] == [fields(r) for r in expected]


@pytest.mark.parametrize("kind", KINDS)
def test_no_partial_region_on_late_error(tmp_path, kind):
    rows = [_row("c", n, "r%d" % n) for n in range(1, 200)]
    path = _build(tmp_path, kind, rows, damage=150)
    with rubam.VariantFile(path) as f:
        before = set(tmp_path.iterdir())
        for ext in (".vcf", ".vcf.gz", ".bcf"):
            with pytest.raises(OSError):
                f.export_region("c", 0, 199, str(tmp_path / ("failed" + ext)))
            assert set(tmp_path.iterdir()) == before
        # The valid interval must still be usable after the failed exports.
        assert f.export_region("c", 0, 25, str(tmp_path / "ok.vcf")) == 25


@pytest.mark.parametrize("suffix", ["", ".tbi", ".csi"])
def test_export_never_overwrites_a_file_or_its_index(bounds, tmp_path, suffix):
    dest = str(tmp_path / "saved.vcf.gz")
    existing = Path(dest + suffix)
    existing.write_bytes(b"keep")
    with rubam.VariantFile(bounds) as f, pytest.raises(FileExistsError):
        f.export_region("c", 0, 201, dest)
    assert existing.read_bytes() == b"keep"
    assert Path(dest).is_file() == (not suffix)


def test_empty_region_export_keeps_projected_header(bounds, tmp_path):
    dest = str(tmp_path / "empty.vcf")
    with rubam.VariantFile(bounds, drop_samples=True) as f:
        assert f.export_region("e", 0, 1000, dest) == 0
    with rubam.VariantFile(dest) as f:
        assert f.header.samples == ()
        assert list(f) == []


@pytest.mark.parametrize("select", [False, True])
def test_query_rejects_relabelled_samples(tmp_path, select):
    path = _build(tmp_path, "vcf-tbi", BOUND_ROWS)
    with rubam.VariantFile(path) as f:
        if select:
            f.subset_samples(["A"])
        data = gzip.decompress(Path(path).read_bytes())
        changed = data.replace(b"\tA\tB\tC\n", b"\tB\tA\tC\n")
        assert data != changed
        Path(path).write_bytes(_bgzf(changed))
        with pytest.raises(OSError, match="sample order"):
            f.fetch("c", 0, 10000)


@pytest.mark.parametrize("kind", ["vcf-tbi", "vcf-csi"])
def test_late_projected_error_does_not_skip_a_row_or_publish(tmp_path, kind):
    path = _build(tmp_path, kind, BOUND_ROWS)
    data = gzip.decompress(Path(path).read_bytes())
    # Drop a sample, padding the ID to keep the original chunk offsets.
    row = BOUND_ROWS[3].encode()
    shorter = row.rsplit(b"\t", 1)[0] + b"\n"
    shorter = shorter.replace(b"\tr3\t", b"\tr3" + b"x" * (len(row) - len(shorter)) + b"\t")
    assert len(shorter) == len(row)
    Path(path).write_bytes(_bgzf(data.replace(row, shorter)))
    Path(path + (".tbi" if kind == "vcf-tbi" else ".csi")).touch()
    with rubam.VariantFile(path) as f:
        f.subset_samples(["C"])
        it = f.fetch("c", 0, 2000)
        assert [next(it).pos for _ in range(3)] == [98, 100, 100]
        for _ in range(2):
            with pytest.raises(OSError):
                next(it)
        target = tmp_path / "missing.vcf"
        with pytest.raises(OSError):
            f.export_region("c", 0, 2000, str(target))
        assert not target.exists()


@pytest.mark.skipif(sys.platform != "linux", reason="requires fork")
def test_inherited_indexed_reader_does_not_move_parent_cursor(bounds):
    subprocess.run([sys.executable, "-c", """
import os, signal, sys, rubam
with rubam.VariantFile(sys.argv[1]) as f:
    it = f.fetch("c", 0, 100000)
    assert next(it).pos == 98
    pid = os.fork()
    if pid == 0:
        signal.alarm(5)
        try:
            next(it)
        except OSError as exc:
            if "fork" in str(exc):
                it.close()
                os._exit(0)
        os._exit(1)
    assert os.waitpid(pid, 0)[1] == 0
    assert next(it).pos == 100
""", bounds], check=True, timeout=15)


def test_invalid_fetch_does_not_consume_sample_selection(bounds):
    with rubam.VariantFile(bounds) as source:
        with pytest.raises(ValueError):
            source.fetch("unknown", 3, 10)
        with pytest.raises(ValueError):
            source.fetch("c", 2, 1)
        source.subset_samples(["C"])
        it = source.fetch("c", 90, 101)
        assert isinstance(it, rubam.BCFIterator)
        assert isinstance(it, rubam.BaseIterator)
        assert tuple(next(it).samples) == ("C",)


def test_invalid_vcf_indexes_fail_before_iteration(tmp_path):
    bcf = _build(tmp_path, "bcf-csi", BOUND_ROWS)
    vcf = _build(tmp_path, "vcf-csi", BOUND_ROWS)
    plain = tmp_path / "not-compressed.vcf"
    plain.write_bytes(gzip.decompress(Path(vcf).read_bytes()))
    Path(str(plain) + ".csi").write_bytes(Path(vcf + ".csi").read_bytes())
    with rubam.VariantFile(str(plain)) as f, pytest.raises(OSError, match="BGZF"):
        f.fetch("c", 1, 1)
    # A BCF CSI has no Tabix dictionary. A declared contig could otherwise
    # appear to be a valid empty result for every query.
    vcf_index = Path(vcf + ".csi").read_bytes()
    Path(vcf + ".csi").write_bytes(Path(bcf + ".csi").read_bytes())
    Path(bcf + ".csi").write_bytes(vcf_index)
    with rubam.VariantFile(bcf) as f, pytest.raises(OSError, match="Tabix"):
        f.fetch("c", 0, 1000)
    with rubam.VariantFile(vcf) as f, pytest.raises(OSError, match="Tabix"):
        f.fetch("c", 0, 1000)


@pytest.mark.parametrize("kind", KINDS)
def test_chunk_beyond_data_is_not_a_valid_prefix(tmp_path, kind):
    path = _build(tmp_path, kind, BOUND_ROWS)
    raw = gzip.decompress(Path(path).read_bytes())
    cut = _bcf_records(raw)[9] if kind == "bcf-csi" else raw.index(BOUND_ROWS[9].encode())
    # The replacement ends cleanly at a row boundary but the old index
    # still covers the full file.
    Path(path).write_bytes(_bgzf(raw[:cut]))
    with rubam.VariantFile(path) as f, pytest.raises(OSError):
        list(f.fetch("c", 0, 100000))


@pytest.mark.parametrize("kind", KINDS)
def test_chunk_end_must_be_a_record_boundary(tmp_path, kind):
    rows = [_row("a", n, "r%d" % n) for n in (1, 2, 3)]
    path = _build(tmp_path, kind, rows)
    # Keep every position in one block so its uncompressed offsets are
    # virtual offsets. The first contig has a single data bin and chunk.
    raw = gzip.decompress(Path(path).read_bytes())
    Path(path).write_bytes(_bgzf(raw, size=8192))
    tbi = kind == "vcf-tbi"
    rubam.tools.bcftools.index(path, csi=not tbi, force=True)
    sidecar = Path(path + (".tbi" if tbi else ".csi"))
    index = bytearray(gzip.decompress(sidecar.read_bytes()))
    if tbi:
        names_len = struct.unpack_from("<I", index, 32)[0]
        start = 36 + names_len + 12
    else:
        aux_len = struct.unpack_from("<I", index, 12)[0]
        start = 20 + aux_len + 20
    first, end = struct.unpack_from("<QQ", index, start)
    assert 0 < first < len(raw) and end == (os.path.getsize(path) - len(EOF_BLOCK)) << 16

    # End of this block and start of the next are equivalent.
    struct.pack_into("<Q", index, start + 8, len(raw))
    sidecar.write_bytes(_bgzf(index))
    with rubam.VariantFile(path) as f:
        assert [r.pos for r in f.fetch("a", 0, 10)] == [1, 2, 3]

    # End one byte inside the second record. No truncated export is valid.
    second = _bcf_records(raw)[1] if kind == "bcf-csi" else raw.index(rows[1].encode())
    struct.pack_into("<Q", index, start + 8, second + 1)
    sidecar.write_bytes(_bgzf(index))
    with rubam.VariantFile(path) as f:
        it = f.fetch("a", 0, 10)
        assert next(it).pos == 1
        for _ in range(2):
            with pytest.raises(OSError, match="boundary"):
                next(it)
        out = tmp_path / "partial.vcf"
        with pytest.raises(OSError, match="boundary"):
            f.export_region("a", 0, 10, str(out))
        assert not out.exists()


def test_many_columns_across_bgzf_blocks(tmp_path):
    names = ["S%d" % i for i in range(2500)]
    header = HEADER.replace("A\tB\tC\n", "\t".join(names) + "\n")
    calls = "\t".join(f"0/1:{i}" for i in range(len(names)))
    raw = header + "".join(f"c\t{p}\t.\tA\tG\t.\tPASS\t.\tGT:DP\t{calls}\n" for p in (1, 2, 2, 3))
    path = str(tmp_path / "wide.vcf.gz")
    Path(path).write_bytes(_bgzf(raw.encode(), size=4096))
    rubam.tools.bcftools.index(path, csi=False)
    with rubam.VariantFile(path) as f:
        f.subset_samples([names[-1], names[0]])
        retained = list(f.fetch("c", 1, 2))
    assert [r.pos for r in retained] == [2, 2]
    for r in retained:
        assert tuple(r.samples) == (names[0], names[-1])
        assert r.samples[names[0]]["DP"] == 0
        assert r.samples[names[-1]]["DP"] == len(names) - 1


def test_stale_index_warns_for_read_and_blocks_export(bounds, tmp_path):
    idx = next(Path(bounds + ext) for ext in (".tbi", ".csi") if Path(bounds + ext).is_file())
    t = Path(bounds).stat().st_mtime - 86400
    os.utime(idx, (t, t))
    with rubam.VariantFile(bounds) as source:
        with pytest.warns(RuntimeWarning, match="older"):
            it = source.fetch("c", 99, 100)
        assert _ids(it) == _expected("c", 99, 100)
        output = tmp_path / "out.vcf"
        with pytest.raises(OSError, match="older"):
            source.export_region("c", 99, 100, str(output))
        assert not output.exists()


@pytest.mark.parametrize("kind", KINDS)
def test_overlap_uses_end_before_projection(tmp_path, kind):
    rows = [_row("c", 100, "long", "A", "<DEL>", "END=60000")]
    rows.extend(_row("c", i, str(i)) for i in range(500, 70000, 500))
    path = _build(tmp_path, kind, rows)
    with rubam.VariantFile(path, drop_samples=True) as f:
        assert _ids(f.fetch("c", 49999, 50000)) == [("long",), ("50000",)]
        assert _ids(f.fetch_1based("c", 60000, 60000)) == [("long",), ("60000",)]
        assert not list(f.fetch("c", 60000, 60001))


def test_bcf_index_can_omit_empty_trailing_contigs(tmp_path):
    path = _build(tmp_path, "bcf-csi", [_row("a", 1, "only")])
    sidecar = Path(path + ".csi")
    data = gzip.decompress(sidecar.read_bytes())
    # Keep the first contig's bins and the optional count after the dictionary.
    nref = 16 + struct.unpack_from("<I", data, 12)[0]
    count, bins = struct.unpack_from("<II", data, nref)
    offset = nref + 8
    for _ in range(bins):
        offset += 16 + 16 * struct.unpack_from("<I", data, offset + 12)[0]
    tail = offset + 4 * (count - 1)
    assert count == 4 and data[offset:tail] == bytes(tail - offset)
    short = data[:nref] + struct.pack("<I", 1) + data[nref + 4:offset] + data[tail:]
    sidecar.write_bytes(_bgzf(short))
    out = str(tmp_path / "empty.bcf")
    with rubam.VariantFile(path) as f:
        assert _ids(f.fetch("a", 0, 10)) == [("only",)]
        assert list(f.fetch("z", 0, 10)) == []
        assert f.export_region("z", 0, 10, out) == 0
        with pytest.raises(ValueError):
            f.fetch("unknown", 0, 10)
    with rubam.VariantFile(out) as saved:
        assert list(saved) == []


def test_changed_format_is_rejected_during_setup(tmp_path):
    path = _build(tmp_path, "vcf-csi", BOUND_ROWS)
    with rubam.VariantFile(path) as f:
        data = gzip.decompress(Path(path).read_bytes())
        assert b"Depth" in data
        Path(path).write_bytes(_bgzf(data.replace(b"Depth", b"Other")))
        with pytest.raises(OSError, match="header changed"):
            f.fetch("c", 0, 1000)
        with pytest.raises(OSError, match="header changed"):
            f.fetch("c", 0, 0)
        Path(path + ".csi").touch()
        out = tmp_path / "empty.vcf"
        with pytest.raises(OSError, match="header changed"):
            f.export_region("e", 0, 100, str(out))
        assert not out.exists()


def test_failed_export_preserves_selection(bounds, tmp_path):
    with rubam.VariantFile(bounds) as source:
        with pytest.raises(OSError):
            source.export_region("c", 0, 100, str(tmp_path / "absent" / "out.bcf"))
        source.subset_samples(["C"])
        out = str(tmp_path / "selected.bcf")
        assert source.export_region("c", 0, 100, out) == 5
    with rubam.VariantFile(out) as saved:
        assert saved.header.samples == ("C",)
        assert _ids(saved) == _expected("c", 0, 100)


def test_export_validates_destination_and_suffixes(bounds, tmp_path):
    with rubam.VariantFile(bounds) as f:
        with pytest.raises(ValueError):
            f.export_region("c", 0, 100, str(tmp_path / "bad.txt"))
        for ext in (".VCF.GZ", ".vcf.bgz"):
            path = tmp_path / ("export" + ext)
            assert f.export_region("c", 0, 100, str(path)) == 5
            assert gzip.decompress(path.read_bytes()).startswith(b"##fileformat=")
            with rubam.VariantFile(str(path)) as saved:
                assert saved.is_vcf and saved.format == "VCF.gz"
                saved.index()
                assert _ids(saved.fetch("c", 0, 100)) == _expected("c", 0, 100)
        with pytest.raises(ValueError, match="select samples"):
            f.subset_samples(["C"])


@pytest.mark.skipif(os.name != "posix", reason="Unix permissions")
def test_export_keeps_private_permissions(tmp_path):
    os.close(os.open(tmp_path / "mode", os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600))
    if (tmp_path / "mode").stat().st_mode & 0o077:
        pytest.skip("volume does not enforce Unix permissions")
    path = tmp_path / "export.vcf"
    with rubam.VariantFile(_build(tmp_path, "vcf-tbi", BOUND_ROWS)) as source:
        source.export_region("c", 0, 100, str(path))
    assert path.stat().st_mode & 0o077 == 0


def test_records_created_before_selection_keep_their_own_header(bounds):
    with rubam.VariantFile(bounds) as f:
        old = f.new_record(contig="c", start=1, alleles=("G", "A"))
        f.subset_samples(["C"])
        query = f.fetch("c", 0, 1000)
        assert old.header.samples == ("A", "B", "C")
        assert next(query).header.samples == ("C",)
