# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A30 (2026-11-26; E-103 item 1, Lane B's exact percentile): the CAD row's percentile-reference caveat and basis label follow the engine.

The caveat quoted the ledger's shares and said the engine's percentile "is a European-centered normal curve"; the row's `prs_percentile_basis` said the same in a fixed string. After E-103
the engine reads the exact rank in the distribution of the score under the panel's own model, so:

  * the caveat quotes a share only from an entry that follows the engine (a panel that counts 9p21 three times is reachable only by reverting A25, and its entry records the former
    curve), and names the percentile the row says the engine read;
  * the row's basis is the engine's own `percentile_basis`, and the old label only for a result that has none.

Synthetic rows and the ledger only. Needs `lane-b/E103-exact-percentile` under it (`percentile_basis`).
"""
from __future__ import annotations

import pytest

import risk.prs as prs
from econ.audit import outcome_targets as ot
from econ.parameters import instrument_check as ic
from econ.totals import health_economics as HE
from econ.totals import modeled_total as MT

PANEL = "Coronary Artery Disease"
ENTRIES = {e["id"]: e for e in ot.load()}
ONCE_80 = ENTRIES["cad_prs_percentile_at_or_above_80_locus_once"]
FOUND_80 = ENTRIES["cad_prs_percentile_at_or_above_80"]


def stored(entry):
    return {g: o["share"] for g, o in entry["observed"].items()}


# ── the caveat and the basis ──────────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def engine_panel(monkeypatch):
    """Give the engine the 14-variant CAD panel of the 2026-11-18 record (nine 9p21 variants counted as three), or leave it as it is."""
    def put(variants):
        panel = dict(prs.PRS_PANELS[PANEL])
        panel["variants"] = [dict(v, gene="x") for v in variants]
        monkeypatch.setitem(prs.PRS_PANELS, PANEL, panel)
    return put


def _rsids():
    """The rsIDs of the CAD panel the engine has now (what `modeled_total` hands to `instrument_check`, which imports nothing from the product: A33, A13)."""
    return frozenset(v["rsid"] for v in prs.PRS_PANELS[PANEL]["variants"])


def _reference(row):
    return next(i.ref for i in MT._cad_transfer_assumptions(row) if i.name.startswith("percentile reference"))


def test_a_panel_that_counts_9p21_three_times_is_quoted_no_share_because_its_entry_describes_the_former_curve(engine_panel):
    engine_panel(FOUND_80["quantity"]["args"]["variants"])
    assert ic.measured(_rsids())[2] == "three" and ic.percentile_fill(_rsids()) is None
    ref = _reference({})
    assert "not recorded in the outcome ledger for this panel" in ref and "%" not in ref


def test_the_panel_the_engine_has_is_quoted_from_the_entry_that_follows_it():
    text = ic.percentile_fill(_rsids())
    obs = stored(ONCE_80)
    assert f"{obs['EUR']:.1%} of European-ancestry genomes and {obs['AFR']:.1%} of African-ancestry genomes" in text and ONCE_80["id"] in text


@pytest.mark.parametrize("args,follows", [({}, True), ({"curve": "engine"}, True), ({"curve": "normal"}, False)])
def test_an_entry_follows_the_engine_unless_it_names_the_former_curve(args, follows):
    assert ic._follows_the_engine({"quantity": {"args": args}}) is follows
    assert ic._follows_the_engine({}) is False and ic._follows_the_engine({"quantity": None}) is False             # unreadable: not quoted


def test_the_reference_names_the_percentile_the_row_says_the_engine_read():
    exact = _reference({"prs_percentile_basis": prs.PERCENTILE_BASIS})
    assert "the exact rank in the distribution of the panel's own model" in exact and "normal curve" not in exact and "European-centered" in exact
    assert "no ancestry call was made, so it is applied as it stands" in exact
    assert _reference({}) == exact                                                                              # a row that says nothing is the engine as it is
    legacy = _reference({"prs_percentile_basis": "European-centered normal curve (the engine's analytic percentile)"})
    assert "a European-centered normal curve, which " in legacy and "exact rank" not in legacy                   # a result from before E-103 keeps saying what it was read from
    within = _reference({"prs_percentile_basis": "within-ancestry: EUR among 503 1000 Genomes phase 3 samples"})
    assert "its own called ancestry group" in within and "exact rank" not in within and "normal curve" not in within


def test_the_row_carries_the_engines_own_statement_of_its_percentile_and_the_old_label_only_for_a_result_without_one():
    summary = {PANEL: {"tier": "Elevated", "percentile": 85.0, "z_score": 1.0, "percentile_basis": prs.PERCENTILE_BASIS}}
    (row,) = HE._prs_findings(summary)
    assert row["prs_percentile_basis"] == prs.PERCENTILE_BASIS
    summary[PANEL].pop("percentile_basis")
    (old,) = HE._prs_findings(summary)
    assert old["prs_percentile_basis"] == "European-centered normal curve (the engine's analytic percentile)"
    summary[PANEL]["percentile_basis"] = ""
    (blank,) = HE._prs_findings(summary)
    assert blank["prs_percentile_basis"] == old["prs_percentile_basis"]                                         # an empty statement is no statement


def test_a_real_result_from_the_engine_has_a_basis_the_row_then_carries():
    import pandas as pd
    vs = prs.PRS_PANELS[PANEL]["variants"]
    genotypes = {v["rsid"]: v["effect_allele"] * 2 for v in vs}                                                 # two copies of every effect allele: the top of the score
    r = prs._score_panel(pd.DataFrame({"genotype": list(genotypes.values())}, index=pd.Index(list(genotypes), name="rsid")), prs.PRS_PANELS[PANEL])
    assert r["percentile_basis"] == prs.PERCENTILE_BASIS and r["percentile"] > 95
    (row,) = HE._prs_findings({PANEL: r})
    assert row["prs_percentile_basis"] == prs.PERCENTILE_BASIS
