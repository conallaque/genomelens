# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The carrier page's read states are about the panel's own alleles and the entries it screens (lane B, 2026-11-25; found by scoring the states against real 1000 Genomes reads).

THE DEFECTS. `_carrier_panel_position_map()` began from the back-fill's coordinate table, `_carrier_position_map()`, whose job is to tell a callset where a variant sits and which non-reference allele
the file carries. Two things followed that the read states cannot afford:
  1. IRF6 rs642961. The panel's risk allele (A) IS the GRCh38 reference base and the table's alternate is G, so the scan looked for the NON-risk allele: a person with only A reads (homozygous for the
     risk allele) came back `screened_negative`, and anyone with G reads (about 97% of people) came back `alternate_observed`, so the carrier page listed "alternate allele seen in the reads" for nearly
     everyone. An entry whose pathogenic allele is the reference base has nothing to look for (`not_assessable`, as PTPN22's is); this one never got that because the table supplied its alternate.
  2. Three entries the panel does not screen (rs763035 and rs63750449, `retired_identity`; rs121909001, `redundant_representation`) got read states too, so the page could say "screened negative" about
     an entry nobody screens.
NOW: the whole-panel map keeps only the entries the panel screens, and looks for an alternate only when it is the panel's pathogenic allele (or its complement); otherwise there is none. SYNTHETIC reads only.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from core.genome_input import _carrier_panel_position_map, _carrier_position_map
from core.reads import assess_carrier_callability
from core.rsid_coordinates import lookup
from risk.carrier import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
SCREENED = [e for e in CARRIER_VARIANTS if e.get("panel_status") not in _NOT_SCREENED_STATUSES]
NOT_SCREENED = [e for e in CARRIER_VARIANTS if e.get("panel_status") in _NOT_SCREENED_STATUSES]
IRF6 = "rs642961"


class _Cov:
    n_reads, effective_depth, mq50_frac = 40, 30.0, 1.0

    def verdict(self):
        return "usable"


class _Reads:
    """Depth everywhere; allele counts scripted per position (reference-only reads where nothing is scripted)."""

    def __init__(self, counts_at=None):
        self._at = counts_at or {}

    def depth_profile(self, chrom, start, end):
        return _Cov()

    def allele_counts(self, chrom, pos):
        return SimpleNamespace(counts=self._at.get((str(chrom), int(pos)), {"A": 30, "C": 0, "G": 0, "T": 0}))

    def indel_support(self, chrom, pos, ref_len=1):
        return {"indel_reads": 0, "depth": 30}


def _panel_entry(rsid):
    return next(e for e in CARRIER_VARIANTS if e["rsid"] == rsid)


def _site(rsid):
    return next(k for k, r in _carrier_panel_position_map().items() if r.rsid == rsid)


# ── the premise ─────────────────────────────────────────────────────────────────────────────────

def test_the_premise_the_back_fill_table_holds_entries_the_panel_does_not_screen_and_one_whose_risk_allele_is_the_reference():
    narrow = {r.rsid: r for r in _carrier_position_map().values()}
    assert {e["rsid"] for e in NOT_SCREENED} >= {"rs763035", "rs63750449", "rs121909001"}
    assert {"rs763035", "rs63750449", "rs121909001"} <= set(narrow), "the table lists them, because the back-fill reads it for another purpose"
    irf6 = narrow[IRF6]
    assert _panel_entry(IRF6)["pathogenic_allele"] == irf6.ref.upper() and irf6.alt.upper() != irf6.ref.upper()


# ── the entries the panel does not screen have no read state ─────────────────────────────────────

def test_an_entry_the_panel_does_not_screen_is_absent_from_the_whole_panel_scan():
    in_map = {r.rsid for r in _carrier_panel_position_map().values()}
    scanned = set(assess_carrier_callability(_Reads(), whole_panel=True)["positions"])
    for e in NOT_SCREENED:
        assert e["rsid"] not in in_map and e["rsid"] not in scanned, (e["rsid"], e.get("panel_status"))


def test_every_screened_entry_that_has_a_coordinate_is_still_scanned():
    in_map = {r.rsid for r in _carrier_panel_position_map().values()}
    table = {r.rsid for r in _carrier_position_map().values()}
    expected = {e["rsid"] for e in SCREENED if e["rsid"] in table or lookup(e["rsid"]) is not None}
    assert in_map == expected
    assert len(in_map) == len(SCREENED) - sum(1 for e in SCREENED if e["rsid"] not in expected), "no screened entry with a coordinate is lost"


# ── an alternate is looked for only when it is the panel's pathogenic allele ─────────────────────

def test_the_alternate_to_look_for_is_the_pathogenic_allele_or_its_complement_or_nothing():
    for rec in _carrier_panel_position_map().values():
        if rec.vclass != "snv":
            continue
        want = str(_panel_entry(rec.rsid).get("pathogenic_allele") or "").upper()
        alt = rec.alt.upper()
        assert alt == "" or alt in (want, COMP.get(want, "")), (rec.rsid, want, alt)
        assert alt != rec.ref.upper(), (rec.rsid, "never the reference base")


@pytest.mark.parametrize("counts, what", [
    ({"A": 30, "C": 0, "G": 0, "T": 0}, "only the risk allele: homozygous risk, which used to read screened_negative"),
    ({"A": 15, "C": 0, "G": 15, "T": 0}, "both alleles, which used to read alternate_observed"),
    ({"A": 0, "C": 0, "G": 30, "T": 0}, "only the other allele, which used to read alternate_observed"),
])
def test_irf6_is_not_assessable_whatever_the_reads_say_because_its_risk_allele_is_the_reference_base(counts, what):
    chrom, pos = _site(IRF6)
    d = assess_carrier_callability(_Reads({(chrom, pos): counts}), whole_panel=True)["positions"][IRF6]
    assert d["state"] == "not_assessable" and "no single-base alternate" in d["reason"], what


def test_ptpn22_stays_not_assessable_as_before_and_a_registry_placed_alternate_is_still_found():
    scan = assess_carrier_callability(_Reads(), whole_panel=True)["positions"]
    assert scan["rs2476601"]["state"] == "not_assessable"
    c = lookup("rs6025")                                           # factor V Leiden: the pathogenic alternate T
    hit = assess_carrier_callability(_Reads({(str(c.chrom), int(c.pos)): {"A": 0, "C": 15, "G": 0, "T": 15}}), whole_panel=True)
    assert hit["positions"]["rs6025"]["state"] == "alternate_observed"


def test_a_table_snv_with_a_pathogenic_alternate_is_still_screened_and_still_finds_its_variant():
    """The fix removes nothing it should keep: MEFV M694V (T to C, pathogenic C) is in the back-fill table, and its alternate reads still count."""
    rec = next(r for r in _carrier_panel_position_map().values() if r.rsid == "rs61752717")
    assert rec.alt.upper() == "C"
    chrom, pos = _site("rs61752717")
    hit = assess_carrier_callability(_Reads({(chrom, pos): {"A": 0, "C": 12, "G": 0, "T": 18}}), whole_panel=True)["positions"]["rs61752717"]
    clean = assess_carrier_callability(_Reads({(chrom, pos): {"A": 0, "C": 0, "G": 0, "T": 30}}), whole_panel=True)["positions"]["rs61752717"]
    assert hit["state"] == "alternate_observed" and clean["state"] == "screened_negative"


def test_the_narrow_scan_is_unchanged_it_is_a_default_the_pipeline_does_not_use():
    narrow = assess_carrier_callability(_Reads())
    assert narrow["n_positions"] == len(_carrier_position_map())
