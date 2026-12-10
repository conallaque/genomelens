# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No gnomAD record in a low-mappability or segmental-duplication region is "frequency unresolved", not "not observed" (RC7 D-A-203).

THE DEFECT (risk/novel_variants.py frequency_for): a position with no gnomAD record was always ABSENT_FROM_GNOMAD ("not observed"), counted as
rare and priced. gnomAD leaves out sites it cannot call, which cluster in segmental duplications, so seventeen such rows in paralog families
read as rare. SYNTHETIC tables and mask only (the real mask is GIAB v3.6, tools/builders/fetch_giab_hard_regions.py).
"""
from __future__ import annotations

import gzip

import pytest

from risk import hard_regions as H
from risk import novel_variants as nv
from tests.unit.test_novel_variants import _make_am_table, _make_gnomad_table, _write_vcf

pysam = pytest.importorskip("pysam")


@pytest.fixture
def mask(tmp_path, monkeypatch):
    d = tmp_path / "giab_strat"
    d.mkdir()
    with gzip.open(d / H.FILES["grch38"], "wt") as f:
        f.write("chr1\t4999\t6000\n")                 # BED: bases 5000-6000 (1-based)
    monkeypatch.setattr(H, "MASK_DIR", d)
    H._intervals.cache_clear()
    yield d
    H._intervals.cache_clear()




def test_in_hard_region_bounds(mask):
    assert H.in_hard_region("grch38", "1", 5000) and H.in_hard_region("GRCh38", "chr1", 6000)
    assert H.in_hard_region("grch38", "1", 4999) is False and H.in_hard_region("grch38", "1", 6001) is False
    assert H.in_hard_region("grch38", "2", 5500) is False and H.in_hard_region("grch37", "1", 5500) is None    # no GRCh37 mask installed


def test_absence_in_a_hard_region_is_unresolved_and_leaves_the_priced_buckets(tmp_path, monkeypatch, mask):
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    _make_am_table(tmp_path, [("1", "1000", "C", "T", "0.98", "likely_pathogenic"), ("1", "5500", "C", "T", "0.98", "likely_pathogenic"),
                              ("1", "8000", "C", "T", "0.98", "likely_pathogenic")])
    _make_gnomad_table(tmp_path, [("1", "8000", "C", "T", "0.0000012")])
    r = nv.analyze_novel_variants(_write_vcf(tmp_path, [("1", "1000", "C", "T", "0/1"), ("1", "5500", "C", "T", "0/1"),
                                                       ("1", "8000", "C", "T", "0/1")]), "grch38")
    st = {f["pos"]: (f["frequency_state"], f["frequency_basis"]) for b in r["buckets"].values() for f in b}
    assert st[1000][0] == nv.ABSENT_FROM_GNOMAD and "not installed" not in st[1000][1]
    assert st[5500][0] == nv.FREQUENCY_UNRESOLVED and "segmental-duplication" in st[5500][1]
    assert [f["pos"] for f in r["buckets"][nv.B_UNRESOLVED]] == [5500]


def test_without_a_mask_absence_stays_absent_and_says_so(tmp_path, monkeypatch):
    monkeypatch.setattr(H, "MASK_DIR", tmp_path / "none")
    H._intervals.cache_clear()
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    _make_am_table(tmp_path, [("1", "5500", "C", "T", "0.98", "likely_pathogenic")])
    _make_gnomad_table(tmp_path, [("1", "8000", "C", "T", "0.0000012")])
    r = nv.analyze_novel_variants(_write_vcf(tmp_path, [("1", "5500", "C", "T", "0/1")]), "grch38")
    f = r["buckets"][nv.B_ABSENT][0]
    assert "mask is not installed" in f["frequency_basis"]
    H._intervals.cache_clear()
