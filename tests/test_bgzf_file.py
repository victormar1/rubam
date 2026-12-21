"""Exercise BGZF block boundaries independently of the variant parser."""
import gzip
from pathlib import Path
import sys

import pytest

import rubam


@pytest.mark.parametrize("method", ["write", "writelines", "small_writes"])
def test_complete_multiblock_io(tmp_path, method):
    path = tmp_path / "blocks.bgz"
    data = bytes(range(256)) * 1024 + b"last\n"
    with rubam.BGZFile(path, "wb") as f:
        assert f.write(b"") == 0
        if method == "write":
            assert f.write(data) == len(data)
        elif method == "writelines":
            assert f.writelines([data[:35000], data[35000:], b""]) == len(data)
        else:
            for i in range(0, len(data), 97):
                chunk = data[i:i+97]
                assert f.write(chunk) == len(chunk)
        f.flush()
        assert gzip.decompress(path.read_bytes()) == data
    assert f.closed
    f.close()
    assert gzip.decompress(path.read_bytes()) == data
    with rubam.BGZFile(path) as f:
        assert bytes(f.read(0)) == b""
        assert bytes(f.read(200000)) == data[:200000]
        assert bytes(f.read(200000)) == data[200000:]
        assert bytes(f.read(1)) == b""


@pytest.mark.skipif(sys.platform != "linux" or not Path("/dev/full").exists(),
                    reason="requires the Linux full device")
def test_bgzf_close_reports_failed_final_block():
    f = rubam.BGZFile("/dev/full", "wb")
    assert f.write(b"short") == 5
    with pytest.raises(OSError):
        f.close()
    assert f.closed
    f.close()
    with pytest.raises(OSError):
        with rubam.BGZFile("/dev/full", "wb") as dst:
            dst.write(b"short")
