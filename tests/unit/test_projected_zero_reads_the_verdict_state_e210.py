# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The projected layer reads a zero from the row's verdict STATE, never from words found anywhere in its text (E-210).

`econ/totals/projected_value.py::entry_for` ended with a substring test (`_has(why, _ZERO)`: "measured null", "valued at zero", "does not
change care", "no change in care"), so a verdict that only mentions those words read as a computed zero: the SLCO1B1 simvastatin rows
(8 of the 50 rc14 genomes, and the golden genome) read "Computed: zero from the published evidence (no change in care)" beside a verdict of
"actionable, with no economic estimate yet ... it is not a measured null for a carrier". The zero now comes from the reconcile layer's
own field (`per_finding_state`), or, on a row it did not reconcile, from the state the reason opens with by the reconcile layer's one table
(`state_of`). A row without a model shows its own drug's trial, `Published` with its citation (the project's rules of 2026-11-28 and
2026-11-29), never a zero its verdict denies. Synthetic phenotypes through the economics layer's own builders; no person, no genome.
"""
from __future__ import annotations

import pytest
from _drug_keyed_e1 import build, rows_for

from core import provenance_labels as pl
from econ.qualification import per_finding_reconcile as PFR
from econ.totals import modeled_total as M
from econ.totals import projected_value as PV

#: every phrase the old substring test read as a zero
_PHRASES = ("measured null", "valued at zero", "does not change care", "no change in care", "care does not change")


def _reconciled(gene: str, ph: str) -> tuple[list[dict], dict]:
    rows = rows_for(gene, ph)
    mt = build(rows)
    econ = {"findings_with_economics": [dict(r) for r in rows]}
    PFR.reconcile(econ, mt)
    return econ["findings_with_economics"], mt


@pytest.mark.parametrize("ph", ["Decreased Function", "Poor Function"])
def test_the_slco1b1_simvastatin_row_is_not_a_zero_its_verdict_denies(ph):
    rows, mt = _reconciled("SLCO1B1", ph)
    (r,) = rows
    assert r["per_finding_state"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "anti-vacuity: the verdict real runs write"
    assert "not a measured null" in r["not_valued_reason"], "anti-vacuity: the words the old test matched"
    e = PV.entry_for(r, mt)
    assert e["state"] == PV.NO_MODEL_YET and e["sound_value"] is None
    assert "zero" not in e["sound_text"].lower() and "no change in care" not in e["sound_text"]


def test_the_slco1b1_row_shows_its_own_drugs_trial_published_and_cited():
    rows, mt = _reconciled("SLCO1B1", "Decreased Function")
    # the trial; the row's own calculated figure follows it (test_pgx_row_shows_its_own_calculated_value.py)
    [v] = [x for x in PV.entry_for(rows[0], mt)["shown_values"] if x["label"] == pl.PUBLISHED]
    assert v == {"label": pl.PUBLISHED, **M.PRINTED_NULL_RESULT["statin_slco1b1"]}
    assert "PMID 33270123" in v["basis"] and "PMID 33270123" in rows[0]["not_valued_reason"], "the trial its own verdict cites"


@pytest.mark.parametrize("state", ["ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "EVIDENCE_INSUFFICIENT", "NOT_ASSESSABLE", "MODIFIER_ONLY"])
def test_a_reconciled_row_whose_text_mentions_a_zero_but_whose_state_is_not_one_is_not_a_zero(state):
    why = (PFR.MARK + "no earlier figure; the decision models' verdict: actionable, with no economic estimate yet: the trial is not a "
           "measured null for a carrier; a guideline that does not change care elsewhere (where care does not change); not valued at zero; "
           "no change in care is shown")
    assert all(p in why for p in _PHRASES), "anti-vacuity"
    row = {"finding": "XYZ1 variant", "gene": "XYZ1", "category": "Pharmacogenomics", "not_valued_reason": why, "per_finding_state": state}
    e = PV.entry_for(row, {"decisions": []})
    assert e["state"] != PV.COMPUTED_ZERO and e["sound_value"] is None


def test_an_unreconciled_reason_that_only_mentions_a_zero_is_not_one():
    why = "Not priced: no cost-utility estimate exists; the one trial is not a measured null, and care does not change only in adults"
    e = PV.entry_for({"finding": "XYZ1 variant", "gene": "XYZ1", "not_valued_reason": why}, {"decisions": []})
    assert e["state"] != PV.COMPUTED_ZERO


def test_a_reconciled_zero_stays_a_zero_whatever_its_wording():
    row = {"finding": "XYZ1 variant", "gene": "XYZ1", "per_finding_state": "ZERO_DECISION_DELTA",
           "not_valued_reason": PFR.MARK + "no earlier figure; the decision models' verdict: valued at zero: a guideline recommends against"}
    e = PV.entry_for(row, {"decisions": []})
    assert e["state"] == PV.COMPUTED_ZERO and e["sound_value"] == 0.0


def test_an_unreconciled_guideline_zero_stays_a_zero():
    """CCR5's curated row: no decision model decides the gene, so no verdict state; its reason opens with the zero (the reference scenario)."""
    from econ.totals.health_economics import IMMUNOGENETICS_ECONOMICS
    why = IMMUNOGENETICS_ECONOMICS["CCR5"]["no_change_reason"]
    e = PV.entry_for({"finding": "CCR5 — CCR5-delta32 — HIV resistance", "gene": "CCR5", "not_valued_reason": why}, {"decisions": []})
    assert e["state"] == PV.COMPUTED_ZERO and e["sound_value"] == 0.0


@pytest.mark.parametrize("gene", ["APOE", "DRD2"])
def test_a_curated_guideline_no_change_row_stays_a_zero_and_the_cohort_view_prints_no_figure_for_it(gene):
    """The curated table's guideline zero (`registry_basis` "guideline-no-change", reason `guideline_no_change`'s "No change in care
    (guideline): ..."): the cohort view's declined row reads the projected layer with no modeled total, and a figure the guideline
    contradicts stays unprinted there (ruling b). Found by the golden check: without the mark the APOE row printed "about $35,153 net"."""
    why = M.guideline_no_change({"gene": gene, "finding": f"{gene} variant"})
    assert why.startswith("No change in care (guideline):"), "anti-vacuity"
    row = {"finding": f"{gene} variant", "gene": gene, "category": "Genotype", "not_valued_reason": why, "registry_basis": "guideline-no-change",
           "curated_outcome_value": 50000, "curated_qaly_gain": 0.5, "prevalence": 0.25, "intervention_cost": 100}
    assert PV.entry_for(row, {})["state"] == PV.COMPUTED_ZERO
    assert PV.declined_figure(PV.entry_for(row, {})) == {}
    assert PV.declined_figure(PV.entry_for({**row, "registry_basis": "curated", "not_valued_reason": "Not priced"}, {})), "anti-vacuity: a figure exists"


def test_the_reconcile_layers_sourced_guideline_route_zero_stays_a_zero():
    """CHRNA5: a static no-change route and no row in the modeled total; reconcile writes the route's zero and its state."""
    econ = {"findings_with_economics": [{"finding": "CHRNA5 rs16969968", "gene": "CHRNA5", "category": "Addiction", "outcome_value": 0}]}
    mt = {"available": True, "decisions": []}
    PFR.reconcile(econ, mt)
    (r,) = econ["findings_with_economics"]
    assert r["per_finding_state"] == "ZERO_DECISION_DELTA", "anti-vacuity"
    assert PV.entry_for(r, mt)["state"] == PV.COMPUTED_ZERO


def test_the_text_fallback_is_gone():
    assert not hasattr(PV, "_ZERO"), "the substring list the fallback read"
    assert PV._verdict_state({"per_finding_state": "", "not_valued_reason": "x is not valued at zero"}) != PV._ZERO_STATE
