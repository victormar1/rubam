"""Test the public Tabix wrapper and its half-open interval handling."""
from __future__ import annotations

from pathlib import Path

import pytest

import rubam


FIXTURE = Path(__file__).parent / "data" / "validation_3sample_100rec.vcf.gz"


def test_tabix_file_class_exists():
    """`rubam.TabixFile` must be importable as a class so pysam-porting
    code that does `isinstance(x, rubam.TabixFile)` doesn't break."""
    assert rubam.TabixFile is not None
    assert isinstance(rubam.TabixFile, type)


@pytest.fixture
def tabix_file():
    import shutil

    if shutil.which("tabix") is None:
        pytest.skip("tabix is not on PATH")
    with rubam.TabixFile(FIXTURE) as tf:
        yield tf


def test_tabix_file_constructor(tabix_file):
    assert isinstance(tabix_file.contigs, tuple)
    assert tabix_file.contigs


def test_tabix_fetch_lines(tabix_file):
    contig = tabix_file.contigs[0]
    lines = list(tabix_file.fetch(contig, 0, 1_000_000_000))
    assert lines
    assert all(line.split("\t")[0] == contig for line in lines)


def test_tabix_iter_empty_region(tabix_file):
    assert list(tabix_file.fetch(tabix_file.contigs[0], 0, 0)) == []


def test_tabix_bounds_before_launch(monkeypatch):
    from rubam import _tabix

    monkeypatch.setattr(_tabix.shutil, "which", lambda name: "tabix")
    monkeypatch.setattr(_tabix.subprocess, "check_output", lambda *a, **k: "chr1\n")

    def unexpected_launch(*args, **kwargs):
        pytest.fail("invalid or empty interval reached tabix")

    monkeypatch.setattr(_tabix.subprocess, "Popen", unexpected_launch)
    with rubam.TabixFile(FIXTURE) as tf:
        for start, end in [(None, 0), (0, 0), (15, 15)]:
            assert list(tf.fetch("chr1", start, end)) == []
        for start, end in [(-1, 0), (15, 3)]:
            with pytest.raises(ValueError):
                list(tf.fetch("chr1", start, end))
