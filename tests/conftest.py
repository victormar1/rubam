"""Small synthetic files shared by the Python and CLI checks."""
import pytest


@pytest.fixture
def calmd_reference(tmp_path):
    # All alignments in example.bam end by 1,000,240. Include room for
    # read-ahead without allocating an entire chromosome per invocation.
    path = tmp_path / "ambiguous.fa"
    with path.open("wb") as out:
        out.write(b">chr1\n")
        block = b"N" * 1000 + b"\n"
        for _ in range(2000):
            out.write(block)
    return str(path)
