# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The addiction panel's curated model is shown beside the reason it is not counted, as a held model, and is never summed (inventory HV-44).

HISTORY. `ADDICTION_ECONOMICS` holds a full curated model per substance category (an outcome value, a QALY gain, a prevalence, a cost of acting and a cited paper), and the
panel's rows are emitted as `hypothetical` ("surfaced, not valued", the whole source panel is awareness, not evidence). Every other refusal branch keeps the figure it withholds
(`curated_outcome_value`, `curated_qaly_gain`); this one zeroed them where the record is emitted, so the projected-value layer found no figure and page 4 told the reader
"no GenomeLens model of this finding yet; research pending, no number invented" for a panel that holds one per category. The project's ruling of 2026-11-29 ("fix ALL hidden
values that are calculated"; the coordinator's decision for this panel: research tier, never summed) keeps the model on the row, and the projected layer shows it in the
`held_not_supported` state: beside "not clinically supported" and the reason, in the table and the chips, and never a term of the projected total. The row's own outcome value
stays withheld, so no dollar total, headline or priced list moves. Synthetic findings only.
"""
from __future__ import annotations

import html as _html
import re

import pandas as pd
import pytest

from econ.totals import health_economics as he
from econ.totals import projected_value as PV
from report import economic_opportunity as eo
from report.payload import hypothetical_rows_from

_ADD = {"available": True, "findings": [
    {"impact": "susceptible", "category": "Alcohol — Metabolism & Dependence", "gene": "ADH1B", "genotype": "AA", "verdict": "v", "confidence": "high"},
    {"impact": "susceptible", "category": "Nicotine & Stimulant", "gene": "CHRNA5", "genotype": "AG", "verdict": "v", "confidence": "high"}]}


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


@pytest.fixture(scope="module")
def result():
    return he.analyze_health_economics({"pgx_summary": {}}, pd.DataFrame(), addiction_result=_ADD)


@pytest.fixture(scope="module")
def rows(result):
    return [r for r in result["findings_with_economics"] if r.get("kind") == "addiction"]


def test_each_addiction_row_keeps_its_curated_model_and_stays_unvalued(rows):
    assert {r["gene"] for r in rows} == {"ADH1B", "CHRNA5"}
    for r in rows:
        econ = he._match_econ_category(he.ADDICTION_ECONOMICS, r["category"] if r.get("category") else "")
        assert r["registry_basis"] == "hypothetical", "the row is still a hypothetical-panel row"
        assert r["outcome_value"] is None and r["qaly_gain"] is None, "the row's own value stays withheld: no dollar total moves"
        assert r["curated_outcome_value"] in (25_000, 35_000) and r["curated_qaly_gain"] in (0.8, 1.5)
        assert "(2018)" in r["curated_source"] or "(2012)" in r["curated_source"], "the curated paper is carried"
        assert econ is None or econ["outcome_value"] == r["curated_outcome_value"]


def test_the_projected_layer_shows_the_model_as_a_held_model(rows):
    for r in rows:
        e = PV.entry_for(r, {})
        assert e["state"] == PV.HELD and e["projected_value"] is not None and e["projected_value"] > 0
        assert e["sound_text"].startswith("Not clinically supported: a hypothetical panel")
        assert "no genotype-contingent action" in e["why"]
        ins = e["projected_terms"]["inputs"]
        assert ins["outcome if it occurs (USD)"] == r["curated_outcome_value"] and ins["chance it arises (curated prevalence)"] == r["prevalence"]
        assert e["source"] == r["curated_source"]
        assert "no number invented" not in e["pointer"] and "no GenomeLens model" not in e["pointer"]


def test_it_is_never_a_term_of_the_projected_total(result):
    pv = PV.projected_values(result, {}, None)
    held = [e for e in pv["entries"] if e["state"] == PV.HELD]
    assert len(held) == 2 and all(e["projected_value"] > 0 for e in held), "anti-vacuity: both held values are on the page's entries"
    assert pv["total"]["projected_findings"] == 0 and pv["total"]["n_projected_findings"] == 0
    assert pv["total"]["value"] == 0, "no evidence-supported value in this scenario, and the held values add nothing"


def test_page_4_table_and_chip_show_the_value_beside_the_reason(result):
    pv = PV.projected_values(result, {}, None)
    t = _text(eo.hypothetical_block(hypothetical_rows_from(result), {}, projected=pv))
    for gene in ("ADH1B", "CHRNA5"):
        i = t.index(gene)
        row = t[i:i + 700]
        assert "Not clinically supported" in row and "GenomeLens model, held (not summed)" in row and "$" in row
        assert "Kranzler & Soyka (2018)" in t or "Chen et al. (2012)" in t
    assert "No model yet" not in t and "no number invented" not in t
    chip = _text(eo.projected_chip(next(e for e in pv["entries"] if e["gene"] == "ADH1B")))
    assert "held as not clinically supported; never summed" in chip and "no model yet" not in chip.lower()


def test_the_row_joins_the_hypothetical_list_like_every_other_refused_row(result):
    hyp = hypothetical_rows_from(result)
    assert {h["finding"].split(" — ")[0] for h in hyp} >= {"ADH1B", "CHRNA5"}
    assert all(h["label"] == "Hypothetical, based on assumptions" and h["basis"] == "hypothetical" for h in hyp if h["finding"].startswith(("ADH1B", "CHRNA5")))


def test_no_dollar_total_moves_when_the_model_is_kept_on_the_row(monkeypatch):
    with_model = he.analyze_health_economics({"pgx_summary": {}}, pd.DataFrame(), addiction_result=_ADD)
    orig = he._addiction_findings

    def stripped(ar):
        out = orig(ar)
        for r in out:
            for k in ("curated_outcome_value", "curated_qaly_gain", "curated_source"):
                r.pop(k, None)
        return out
    monkeypatch.setattr(he, "_addiction_findings", stripped)
    without = he.analyze_health_economics({"pgx_summary": {}}, pd.DataFrame(), addiction_result=_ADD)
    keys = [k for k, v in with_model.items() if isinstance(v, int | float) and not isinstance(v, bool)]
    assert keys, "anti-vacuity: the result carries numeric totals"
    for k in keys:
        assert with_model[k] == without[k], k


def test_a_top_drug_row_with_no_curated_figure_still_says_no_model_yet():
    """Only the addiction panel has a curated model; a hypothetical row with none keeps the old statement."""
    e = PV.entry_for({"finding": "CYP2C19 — top-drug actionable (amitriptyline)", "registry_basis": "hypothetical", "gene": "CYP2C19"}, {})
    assert e["state"] == PV.NO_MODEL_YET


def test_a_panel_row_whose_gene_a_decision_model_values_keeps_that_verdict_e130():
    """One verdict per finding (E-130): the OPRM1 panel row met the naltrexone trial's measured null in rc10 and must keep it, with the trial's
    printed result (HV-28), not show the curated addiction model the null contradicts."""
    from econ.totals import modeled_total as M
    mt = {"decisions": [{"decision": "naltrexone", "label": "OPRM1-guided naltrexone", "genes": ["OPRM1"], "nmb": 0.0, "status": "MEASURED NULL"}]}
    row = {"finding": "OPRM1 — Opioid-response pharmacogenomic variant", "gene": "OPRM1", "registry_basis": "hypothetical", "outcome_value": None,
           "curated_outcome_value": 25_000, "curated_qaly_gain": 1.2, "prevalence": 0.05, "intervention_cost": 500, "category": "Addiction"}
    e = PV.entry_for(row, mt)
    assert e["state"] == PV.COMPUTED_ZERO and e["sound_value"] == 0.0 and e["projected_value"] is not None, "the projection exists but is not shown"
    assert [v["text"] for v in e["shown_values"]] == [M.PRINTED_NULL_RESULT["naltrexone"]["text"]]
    assert PV.entry_for(row, {"decisions": []})["state"] == PV.HELD, "with no decision model, the panel's model is held, as HV-44 built"
