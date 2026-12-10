# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A PGx row the one verdict calls actionable with no economic estimate shows its own calculated expectation, labeled, in no total.

The curated PGx table prices each row as p_rx × p_adr × rrr × the event cost (`health_economics._pgx_findings`); the reconcile layer
gives the SLCO1B1 simvastatin rows the verdict "actionable, with no economic estimate yet" and keeps them out of every total, so no page
printed the figure the row carries (about $4.22 against a $150 test). The project's rule of 2026-11-29: every calculated value is shown with
its provenance label and never summed into a headline unless an existing rule allows. The figure is a `shown_values` line labeled
`Calculated from published data`, its inputs read from the table row of the row's own gene and drug (never from its text); the state
stays "no model yet" with no projected value, so no total, count or headline moves. A zero, a not-assessable call and a row whose own
figure is not that product show none. Synthetic phenotypes through the economics layer's own builders; no person, no genome.
"""
from __future__ import annotations

import pytest
from _drug_keyed_e1 import build

from core import provenance_labels as pl
from econ.qualification import per_finding_reconcile as PFR
from econ.totals import health_economics as he
from econ.totals import projected_value as PV


def _real(gene: str, ph: str) -> tuple[list[dict], dict]:
    """The rows a run carries at the projected table: built, gated, reconciled."""
    rows = he._pgx_findings({gene: {"phenotype": ph}})
    for r in rows:
        he._gate_row_value(r)
    mt = build(rows)
    econ = {"findings_with_economics": [dict(r) for r in rows]}
    PFR.reconcile(econ, mt)
    return econ["findings_with_economics"], mt


def _calculated(e: dict) -> list[dict]:
    return [v for v in e.get("shown_values") or () if v["label"] == pl.CALCULATED_FROM_PUBLISHED]


@pytest.mark.parametrize("ph", ["Decreased Function", "Poor Function"])
def test_the_slco1b1_row_shows_its_calculated_value_labeled_beside_its_trial(ph):
    (r,), mt = _real("SLCO1B1", ph)
    assert r["per_finding_state"] == PV._NO_ANCHOR_STATE and r["outcome_value"] == 4, "anti-vacuity: the verdict and figure runs carry"
    e = PV.entry_for(r, mt)
    assert e["state"] == PV.NO_MODEL_YET and e["projected_value"] is None and e["sound_value"] is None
    [v] = _calculated(e)
    assert "about $4.22" in v["text"] and "p_rx 0.2 × p_adr 0.1 × rrr 0.5 × $421.93" in v["text"] and "$150 to act" in v["text"]
    assert "PMID:31952675" in v["basis"] and "MS-DRG 558" in v["basis"] and "kept out of every total" in v["basis"]
    # what the figure assumed, from the row's structured statuses (NO_ESTIMATE, COST_SOURCED_UTILITY_ABSENT), not from its text
    assert "risk reduction is the program's assumption" in v["basis"] and "no sourced utility" in v["basis"]
    assert [x["label"] for x in e["shown_values"]] == [pl.PUBLISHED, pl.CALCULATED_FROM_PUBLISHED], "I-PICC first, then the figure"


def test_the_figure_moves_no_total_and_reaches_no_cohort_figure(monkeypatch):
    rows, mt = _real("SLCO1B1", "Decreased Function")
    findings = [{"display_name": rows[0]["finding"], "is_monetized": False, "gene": "SLCO1B1", "category": "Pharmacogenomics"}]
    pv = PV.projected_values({"findings_with_economics": rows}, mt, findings)
    [e] = pv["entries"]
    assert _calculated(e), "anti-vacuity: the payload's not-monetized finding reaches the line"
    monkeypatch.setattr(PV, "_own_tree_value", lambda row: [])
    bare = PV.projected_values({"findings_with_economics": rows}, mt, findings)
    assert not _calculated(bare["entries"][0])
    assert {k: v for k, v in pv.items() if k != "entries"} == {k: v for k, v in bare.items() if k != "entries"}
    assert PV.declined_figure(PV.entry_for(rows[0], {})) == {}


def test_the_terms_come_from_the_table_not_the_rows_text():
    (r,), mt = _real("SLCO1B1", "Decreased Function")
    r = dict(r, evidence="SLCO1B1 phenotype: Decreased Function — p_rx=0.9 × p_adr=0.9 × rrr=0.9 × $99,999")
    [v] = _calculated(PV.entry_for(r, mt))
    assert "about $4.22" in v["text"] and "$99,999" not in v["text"]


@pytest.mark.parametrize("change", [
    {"outcome_value": 0}, {"outcome_value": None}, {"outcome_value": 90},          # the row's own figure is not the table's product
    {"per_finding_state": "ZERO_DECISION_DELTA"}, {"per_finding_state": "NOT_ASSESSABLE"}, {"per_finding_state": "", "not_valued_reason": ""},
    {"kind": "condition"}, {"drug": "atorvastatin"},
], ids=["zero", "none", "other-figure", "zero-state", "not-assessable", "unreconciled", "not-pgx", "another-drug"])
def test_no_figure_where_the_row_does_not_carry_this_one(change):
    (r,), mt = _real("SLCO1B1", "Decreased Function")
    assert _calculated(PV.entry_for(r, mt)), "anti-vacuity"
    assert not _calculated(PV.entry_for(dict(r, **change), mt))


def test_a_labeled_default_cost_is_said_and_the_contradicting_source_line_is_not_printed():
    (r,), mt = _real("TPMT", "Poor Metabolizer")
    assert r["cost_offset_state"] == "LABELLED_DEFAULT", "anti-vacuity"
    [v] = _calculated(PV.entry_for(r, mt))
    assert "a labeled default" in v["basis"] and "PMID 26072396" in v["basis"]
    assert "not established" not in v["basis"]


def test_a_warfarin_row_not_assessable_from_this_input_shows_none():
    rows, mt = _real("VKORC1", "Poor Metabolizer")
    assert rows and float(rows[0]["outcome_value"] or 0) > 0, "anti-vacuity: the row carries a curated figure"
    assert rows[0]["per_finding_state"] == "NOT_ASSESSABLE"
    assert not _calculated(PV.entry_for(rows[0], mt))


def test_every_row_that_shows_one_is_a_no_model_row_with_no_projected_value():
    """The whole curated PGx table, every actionable phenotype word: a calculated line appears only beside "no model yet"."""
    from _drug_keyed_e1 import PHENOTYPES
    shown = 0
    for gene in sorted(he.PGX_ECONOMICS):
        for ph in PHENOTYPES:
            rows, mt = _real(gene, ph)
            for r in rows:
                e = PV.entry_for(r, mt)
                if _calculated(e):
                    shown += 1
                    assert e["state"] == PV.NO_MODEL_YET and e["projected_value"] is None, (gene, ph)
                    assert r["per_finding_state"] == PV._NO_ANCHOR_STATE, (gene, ph)
    assert shown, "anti-vacuity"
