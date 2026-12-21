"""Column ownership, on-disk round trips and chunk boundary regressions."""
from pathlib import Path
import pytest
import rubam
from rubam import analytics

np = pytest.importorskip("numpy")
HERE = Path(__file__).parent
BAM = HERE / "example.bam"
ARGS = (BAM, "chr1", 1_000_000, 1_000_020)


@pytest.mark.parametrize("kind,width", [("depth", 16), ("pileup", 56)])
def test_sampling_grid_and_budget(kind, width):
    expected = (rubam.get_depths if kind == "depth" else rubam.pileup_bases)(
        str(BAM), *ARGS[1:], step=3)
    batches = list(analytics.batches(*ARGS, kind=kind, chunk_size=5, step=3,
                                     max_memory=width * 2))
    assert max(map(len, batches)) == 2
    for i, name in enumerate(batches[0].to_numpy()):
        col = np.concatenate([b.to_numpy()[name] for b in batches])
        assert col.tolist() == expected[i]
        assert col.dtype == (np.uint64 if i == 0 else np.uint32)
    with pytest.raises(MemoryError):
        (analytics.get_depths if kind == "depth" else analytics.pileup_bases)(
            *ARGS, max_memory=width * 2)
    with pytest.raises(ValueError):
        list(analytics.batches(*ARGS, kind=kind, max_memory=width - 1))
    chunks = list(rubam.depth_chunks(*ARGS, step=3, chunk_size=5, max_memory=32))
    assert np.concatenate([p for p, _ in chunks]).tolist() == expected[0]


@pytest.mark.parametrize("func", [analytics.get_depths, analytics.pileup_bases])
def test_shared_buffers(func, tmp_path):
    pytest.importorskip("pandas")
    pa = pytest.importorskip("pyarrow")
    result = func(*ARGS)
    frame, arrow = result.to_pandas(), result.to_arrow()
    assert frame.attrs["contig"] == "chr1"
    for name, col in result.to_numpy().items():
        assert not col.flags.owndata
        assert np.shares_memory(col, frame[name].to_numpy(copy=False))
        assert arrow[name].chunk(0).buffers()[1].address == col.ctypes.data
    assert result.to_parquet(tmp_path / "out.parquet") == 21
    assert result.to_ipc(tmp_path / "out.arrow") == 21
    del result
    assert frame.depth.tolist() == arrow["depth"].to_pylist()
    assert pa.ipc.open_file(str(tmp_path / "out.arrow")).read_all().equals(arrow)


@pytest.mark.parametrize("ext", ["parquet", "arrow"])
@pytest.mark.parametrize("kind", ["depth", "pileup"])
def test_streaming_export(tmp_path, ext, kind):
    pa = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq
    dest = tmp_path / ("data." + ext)
    assert analytics.export(*ARGS, dest, kind=kind, chunk_size=4, step=3) == 7
    if ext == "parquet":
        f = pq.ParquetFile(dest)
        assert f.num_row_groups == 4
        table = f.read()
    else:
        f = pa.ipc.open_file(str(dest))
        assert f.num_record_batches == 4
        table = f.read_all()
    assert table.schema.metadata == {b"contig": b"chr1", b"coordinates": b"1-based"}
    assert table["depth"].to_pylist() == rubam.get_depths(*ARGS, step=3)[1]
    assert table["position"].type == pa.uint64()
    assert table["depth"].type == pa.uint32()


def test_failed_export_preserves_original(tmp_path, monkeypatch):
    pytest.importorskip("pyarrow")
    dest = tmp_path / "out.arrow"
    dest.write_bytes(b"old")
    with pytest.raises(ValueError, match="aliases"):
        analytics.export(*ARGS, BAM, format="arrow")
    def interrupted(*args, **kwargs):
        yield analytics.get_depths(*ARGS)
        raise OSError("interrupted")
    monkeypatch.setattr(analytics, "batches", interrupted)
    with pytest.raises(OSError, match="interrupted"):
        analytics.export(*ARGS, dest)
    assert dest.read_bytes() == b"old"
    assert list(tmp_path.iterdir()) == [dest]


def test_positions_and_callable(tmp_path):
    pytest.importorskip("pandas")
    sample = HERE / "fixtures" / "smoke.bam"
    sites = [("chr1", 102), ("chr1", 1), ("chr1", 102)]
    result = analytics.pileup_at_positions(sample, sites)
    assert result.position.tolist() == [102, 1, 102]
    assert result.depth.iloc[0] == result.depth.iloc[2]
    intervals = analytics.callable_regions(sample, min_depth=0, max_depth=2, chunk_size=79)
    expected = rubam.get_depths(sample, "chr1", 1, 1000)[1]
    assert [i for _, a, b in intervals for i in range(a, b)] == [
        i for i, d in enumerate(expected) if d <= 2]
    bed = tmp_path / "in.bed"
    bed.write_text("chr1\t0\t10\ttarget\n")
    assert analytics.coverage_summary(sample, bed).iloc[0].gene == "target"


def test_native_memory_budget():
    for func, width in [(rubam.get_depths, 16), (rubam.get_depths_numpy, 16),
                        (rubam.pileup_bases, 56), (rubam.pileup_bases_numpy, 56)]:
        with pytest.raises(MemoryError):
            func(str(BAM), *ARGS[1:], max_memory=width * 20)
        assert len(func(str(BAM), *ARGS[1:], max_memory=width * 21)[0]) == 21


def test_polars():
    pytest.importorskip("polars")
    pytest.importorskip("pyarrow")
    batch = analytics.get_depths(*ARGS)
    assert batch.to_polars()["depth"].to_list() == batch.to_numpy()["depth"].tolist()
