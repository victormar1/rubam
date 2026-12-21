"""Check the published VCF fixture directly against pysam without a private harness."""
from pathlib import Path

import pytest

import rubam


def test_rubam_vs_pysam_synth_3sample_100rec():
    pysam = pytest.importorskip("pysam")
    path = str(Path(__file__).parent / "data" / "validation_3sample_100rec.vcf.gz")
    with rubam.VariantFile(path) as actual, pysam.VariantFile(path) as expected:
        observed = [
            (r.reference_name, r.position, r.reference, tuple(r.alternates),
             tuple(r.ids), r.quality, sorted(r.filters))
            for r in actual
        ]
        reference = [
            (r.contig, r.pos, r.ref, tuple(r.alts or ()),
             tuple(r.id.split(";")) if r.id else (), r.qual, sorted(r.filter.keys()))
            for r in expected
        ]
    assert len(reference) == 100
    assert observed == reference
