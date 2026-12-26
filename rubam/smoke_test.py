"""Minimal smoke test for an installed rubam wheel.

Run as: ``python -m rubam.smoke_test``

The point is to validate that the *wheel* itself is functional in a clean
environment, i.e. without the rubam source tree on ``sys.path``. It must
therefore rely exclusively on what the wheel ships:

  - the native extension (``rubam._rubam``)
  - the package data file ``tests/fixtures/smoke.bam`` (+ ``.bai``)
    installed alongside the native package.

Exit code is 0 on success, non-zero on any failure (assertion or
exception propagates).
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import rubam


def _resolve_smoke_bam() -> Path:
    """Find the smoke fixture in the installed wheel or source checkout."""
    # The native extension and its fixture must both be on disk. Resolve
    # from this module so the check also works on Python 3.8.
    bam = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "smoke.bam"
    if bam.is_file():
        return bam

    raise FileNotFoundError(
        "smoke.bam fixture not found next to the installed rubam package. "
        "Check the [tool.maturin] include directive in pyproject.toml."
    )


def _native_variants() -> None:
    """Exercise all three commands using just the installed wheel."""
    from rubam.compat import pysam

    with tempfile.TemporaryDirectory(prefix="rubam smoke ") as tmp:
        src = Path(tmp) / "in.vcf"
        src.write_bytes(
            b"##fileformat=VCFv4.3\n##contig=<ID=c,length=10>\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            b"c\t3\tv1\tA\tC\t.\tPASS\t.\n"
        )
        dest = str(src) + ".gz"
        pysam.bcftools.view("--no-version", "-Oz", "-o", dest, str(src),
                             catch_stdout=False, native_only=True)
        pysam.bcftools.index("-t", dest, native_only=True)
        with pysam.VariantFile(dest) as handle:
            assert [r.pos for r in handle.fetch("c", 2, 3)] == [3]
        rows = pysam.bcftools.query("-f", r"%CHROM:%POS\t%ID\n", dest, native_only=True)
        assert rows == "c:3\tv1\n"


def main() -> int:
    print(f"rubam version: {rubam.__version__}")

    bam_path = _resolve_smoke_bam()
    print(f"smoke bam: {bam_path}")

    # Synth BAM uses chr1 over [1, 1000]. Query a slice that's guaranteed
    # to have coverage given the synth params (5x over 1000 bp, 100 bp reads).
    positions, depths = rubam.get_depths(str(bam_path), "chr1", 100, 500)

    assert len(positions) == len(depths), "positions/depths length mismatch"
    assert len(positions) > 0, "expected at least one sampled position"
    assert any(d > 0 for d in depths), (
        "expected at least one position with non-zero depth; "
        f"got depths={depths[:20]}..."
    )

    print(f"sampled {len(positions)} positions, max depth = {max(depths)}")
    _native_variants()
    print("smoke test OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
