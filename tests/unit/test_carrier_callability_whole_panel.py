# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The read-level carrier callability scan must visit the WHOLE carrier panel, and must not guess what to look for.

THE DEFECT (open_blockers: ASSESS_CARRIER_CALLABILITY_IS_LOGGED_ONLY, second half). `assess_carrier_callability` walked
`_carrier_position_map()`, which holds only the entries the rsID registry could not place -- 31 of the 49 panel entries. The
other 18 are registry-placed SNVs (HFE C282Y, factor V Leiden, HbS, SERPINA1 Z, PAH R408W ...) and were never visited, in a
function whose docstring says "every carrier-panel position". This pins the scan's coverage and the rule that an alternate allele is
never invented; where the states go (the carrier result and page, never a dollar figure) is pinned in test_carrier_read_callability.py.

Synthetic read source plus, where the public GIAB HG002 carrier slice is available, its real counts.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from core.benchmarks import resolve_public_benchmark
from core.genome_input import _carrier_panel_position_map, _carrier_position_map
from core.reads import ReadSource, assess_carrier_callability
from core.rsid_coordinates import lookup
from risk.carrier import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS

_SCREENED = [e for e in CARRIER_VARIANTS if e.get("panel_status") not in _NOT_SCREENED_STATUSES]
_BASE_RSIDS = {r.rsid for r in _carrier_position_map().values()}
_EXTRA = [e for e in _SCREENED if e["rsid"] not in _BASE_RSIDS and lookup(e["rsid"]) is not None]


def test_the_premise_registry_placed_snvs_exist_outside_the_narrow_map():
    assert len(_EXTRA) >= 15, "premise: the narrow map misses the registry-placed SNVs"
    assert {"rs1800562", "rs6025", "rs334", "rs28929474", "rs5030858"} <= {e["rsid"] for e in _EXTRA}


def test_the_whole_panel_map_visits_every_screened_entry_that_has_a_coordinate():
    got = {r.rsid for r in _carrier_panel_position_map().values()}
    # the narrow map's retired and redundant entries are left out since 2026-11-25 (the panel does not screen them, so a read state for them
    # says "screened negative" about nothing: tests/unit/test_carrier_read_states_follow_the_panel.py); the whole-panel map adds the screened
    # entries the registry placed
    screened = {e["rsid"] for e in _SCREENED}
    expected = (_BASE_RSIDS & screened) | {e["rsid"] for e in _SCREENED if lookup(e["rsid"]) is not None}
    assert got == expected
    assert _BASE_RSIDS & screened <= got, "every screened entry of the narrow map is in the whole-panel map"


def test_a_retired_or_redundant_entry_is_not_scanned():
    got = {r.rsid for r in _carrier_panel_position_map().values()}
    for e in CARRIER_VARIANTS:
        if e.get("panel_status") in _NOT_SCREENED_STATUSES and e["rsid"] not in _BASE_RSIDS:
            assert e["rsid"] not in got


def test_the_alternate_allele_to_look_for_is_never_guessed():
    """It is a registry ALT that equals the panel's pathogenic allele (or its complement); otherwise it is empty, which the
    read layer reports as `not_assessable`. It is never the reference base."""
    by_rs = {r.rsid: r for r in _carrier_panel_position_map().values()}
    for e in _EXTRA:
        rec = by_rs[e["rsid"]]
        c = lookup(e["rsid"])
        alts = {a.strip().upper() for a in c.alt.split(",")}
        assert rec.alt == "" or (rec.alt in alts and rec.alt != c.ref.upper()), (e["rsid"], rec.alt)
    # an entry whose pathogenic allele IS the reference base has nothing to look for
    for rsid in ("rs2476601",):
        c = lookup(rsid)
        pa = next(e for e in CARRIER_VARIANTS if e["rsid"] == rsid)["pathogenic_allele"]
        assert pa == c.ref.upper() and by_rs[rsid].alt == ""


# ── behavior, with scripted reads ───────────────────────────────────────────

class _Cov:
    n_reads, effective_depth, mq50_frac = 40, 30.0, 1.0

    def verdict(self):
        return "usable"


class _Reads:
    """Depth everywhere; allele counts scripted per position."""

    def __init__(self, counts_at=None):
        self._at = counts_at or {}

    def depth_profile(self, chrom, start, end):
        return _Cov()

    def allele_counts(self, chrom, pos):
        return SimpleNamespace(counts=self._at.get((str(chrom), int(pos)), {"A": 30, "C": 0, "G": 0, "T": 0}))

    def indel_support(self, chrom, pos, ref_len=1):
        return {"indel_reads": 0, "depth": 30}


def test_the_default_scan_is_the_narrow_one_and_the_pipeline_scan_is_the_whole_panel():
    narrow = assess_carrier_callability(_Reads())
    whole = assess_carrier_callability(_Reads(), whole_panel=True)
    assert narrow["n_positions"] == len(_BASE_RSIDS)
    assert whole["n_positions"] == len(_carrier_panel_position_map())
    assert "rs6025" not in narrow["positions"] and "rs6025" in whole["positions"]


def test_a_registry_placed_snv_with_alternate_reads_is_not_a_negative():
    """Factor V Leiden: the pathogenic ALT is T. 15 of 30 reads carry it, so the position is not screened negative."""
    c = lookup("rs6025")
    alt_pos = (str(c.chrom), int(c.pos))
    hit = assess_carrier_callability(_Reads({alt_pos: {"A": 0, "C": 15, "G": 0, "T": 15}}), whole_panel=True)
    d = hit["positions"]["rs6025"]
    assert d["state"] == "alternate_observed" and "15 of 30" in d["reason"]
    clean = assess_carrier_callability(_Reads({alt_pos: {"A": 0, "C": 30, "G": 0, "T": 0}}), whole_panel=True)
    assert clean["positions"]["rs6025"]["state"] == "screened_negative"


def test_a_reference_equal_pathogenic_allele_is_not_assessable_not_a_negative():
    """PTPN22 R620W: the pathogenic A IS the GRCh38 reference base. 'No alternate reads' says nothing about carriage."""
    d = assess_carrier_callability(_Reads(), whole_panel=True)["positions"]["rs2476601"]
    assert d["state"] == "not_assessable" and "no single-base alternate" in d["reason"]


# ── the real public slice ────────────────────────────────────────────────────

_CARRIER = resolve_public_benchmark("giab-hg002-carrier")
needs_carrier = pytest.mark.skipif(not _CARRIER.available, reason=_CARRIER.skip_reason)

#: Positions this slice has no reads at. Pinned as an EQUALITY, so a position gained or lost shows up. The slice predates
#: G542X, W1282X, N1303K and 185delAG joining the panel, and was cut around the narrow map's positions, so it has reads at
#: only one registry-placed SNV (HBB rs334). An uncovered position reporting `not_covered` rather than a negative is the
#: layer working.
_SLICE_UNCOVERED = {
    "rs113993959", "rs77010898", "rs80034486", "rs80357914",
    "rs1050828", "rs17879961", "rs1799945", "rs1799963", "rs1800562", "rs2187668",
    "rs2476601", "rs28929474", "rs4349859", "rs5030858", "rs5742904", "rs6025", "rs7454108", "rs75932628", "rs76763715",
}


@needs_carrier
def test_the_real_slice_whole_panel_scan_never_turns_an_uncovered_position_into_a_negative():
    with ReadSource(str(_CARRIER.path), expect_build="grch38") as rs:
        r = assess_carrier_callability(rs, whole_panel=True)
    assert r["n_positions"] == len(_carrier_panel_position_map())
    uncovered = {k for k, d in r["positions"].items() if d["state"] == "not_covered"}
    assert uncovered == _SLICE_UNCOVERED, sorted(uncovered ^ _SLICE_UNCOVERED)
    for k in uncovered:
        assert r["positions"][k]["state"] != "screened_negative"
    hbb = r["positions"]["rs334"]
    assert hbb["state"] == "screened_negative" and hbb["effective_depth"] > 100
