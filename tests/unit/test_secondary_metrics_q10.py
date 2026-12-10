# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Review Q10 (2026-11-22): misleading secondary metrics removed or relabeled.

- The per-finding economics table has no payback column. The benefit is booked
  once at the horizon midpoint, so every repaid row printed the same 18 months:
  a constant of the convention, not a measurement of the finding.
- The cohort-model run beside the pooled result is an illustration of a
  different, lifetime question. It is titled as one, lists the inputs it ran
  on, and is never called "the more careful" figure; its within-cycle weights
  are named as the ones it uses, not as Simpson's 1/3.
- The personal sheet states the horizon its models ran on instead of a typed
  "ten years".
"""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he
from econ import params as ep
from econ.methods import engine as ee
from econ.voi import value_of_information as voi
from report.pages.economics.personal_sheet import render_economic_analysis_html
from report.pages.economics.pooled import _structural_html
from report.renderers import build_economics_html


def _priced(**kw) -> dict:
    row = {"finding": "Row A", "canonical_benefit_id": "bid:A", "result_bookable": True,
           "clinical_benefit": "action A", "confidence": "high", "intervention_cost": 300,
           "outcome_value": 15_000, "qaly_gain": 0.1, "roi": 50.0, "npv_3year": 13_427.0,
           "payback_months": 18.0, "cost_basis": "one-time"}
    row.update(kw)
    return row


def _refused() -> dict:
    return {"finding": "Row R", "canonical_benefit_id": "bid:R", "confidence": "low",
            "clinical_benefit": "action R", "not_valued_reason": "no source for the effect",
            "intervention_cost": None, "outcome_value": None, "roi": None, "npv_3year": None,
            "payback_months": None}


def _table(html: str) -> str:
    m = re.search(r'<table class="econ-tbl">(.*?)</table>', html, re.S)
    assert m, "vacuous: the findings table was not rendered"
    return m.group(1)


def _heads(table: str) -> list[str]:
    head = re.search(r"<thead><tr>(.*?)</tr></thead>", table, re.S).group(1)
    return re.findall(r"<th[^>]*>(.*?)</th>", head, re.S)


# ── payback ──────────────────────────────────────────────────────────────
def test_the_findings_table_has_no_payback_column():
    table = _table(build_economics_html({"findings_with_economics": [_priced()]}))
    heads = _heads(table)
    assert heads, "vacuous: no header cells"
    assert not any("payback" in h.lower() for h in heads), heads
    assert "18.0 mo" not in table and "18 mo" not in table


def test_the_intro_no_longer_promises_a_payback_period():
    html = build_economics_html({"findings_with_economics": [_priced()]})
    intro = re.search(r'<p class="econ-intro"[^>]*>(.*?)</p>', html, re.S).group(1)
    assert "payback" not in intro.lower()


def test_every_row_has_as_many_cells_as_the_header():
    """Dropping a column must drop it from the refused rows too, or they shift right."""
    table = _table(build_economics_html({"findings_with_economics": [_priced(), _refused()]}))
    n = len(_heads(table))
    body = re.search(r"<tbody>(.*?)</tbody>", table, re.S).group(1)
    rows = re.findall(r"<tr\b[^>]*>(.*?)</tr>", body, re.S)
    assert len(rows) >= 2, "vacuous: the priced and the refused row were not both rendered"
    for r in rows:
        cells = re.findall(r"<td\b([^>]*)>", r)
        spans = [int(m) for m in re.findall(r'colspan="(\d+)"', " ".join(cells))]
        width = sum(spans) + len(cells) - len(spans)
        assert width == n, (width, n, r[:120])


# ── the structural block ─────────────────────────────────────────────────
def _pooled() -> dict:
    return {"conditions": [{"condition": "CAD", "inmb": 5_685, "baseline_risk": 0.20,
                            "combined_rrr": 0.15, "intervention_cost": 250.0}],
            "cea": {"horizon_years": 10.0}}


def test_the_structural_run_is_labeled_an_illustration_with_its_inputs():
    pooled = _pooled()
    voi._structural_reestimate(pooled, 45.0, 118_891.36)
    (rec,) = pooled["structural"]
    assert rec["available"] is True
    assert rec["illustration"] is True
    assert rec["title"] == voi.STRUCTURAL_ILLUSTRATION_TITLE
    text = " ".join(rec["inputs"])
    # each stated input is the value the run used
    assert "divided by 25" in text and "10-year horizon" in text
    assert f"{rec['disutility_per_year']:g} a year" in text
    assert rec["disutility_per_year"] == pytest.approx(0.15)
    assert "1.5 (legacy_default), a value in no registry" in text
    assert "from age 45 to age 100" in text
    assert "LEGACY_NONVALIDATED_INTEGRATION" in text


def test_the_relabel_moves_no_number():
    """Labeling only: the run is the engine's, on the same inputs as before."""
    pooled = _pooled()
    voi._structural_reestimate(pooled, 45.0, 118_891.36)
    (rec,) = pooled["structural"]
    direct = ee.incremental_analysis(start_age=45.0, annual_incidence=0.20 / 25.0, coi_key="CAD",
                                     rrr=0.15, intervention_cost_annual=250.0 / 10.0,
                                     wtp=118_891.36)
    for k in ("incremental_cost", "incremental_qaly", "icer", "inmb", "life_years_gained"):
        assert rec[k] == direct[k], k


def test_the_structural_block_makes_no_superiority_or_simpson_claim():
    pooled = _pooled()
    voi._structural_reestimate(pooled, 45.0, 118_891.36)
    html = _structural_html(pooled)
    assert html, "vacuous: the block was not rendered"
    assert "more careful" not in html
    assert "Simpson" not in html
    assert "Illustrative lifetime extrapolation" in html
    for line in pooled["structural"][0]["inputs"]:
        assert line.split(":")[0] in html


# ── the personal sheet's horizon ─────────────────────────────────────────
@pytest.mark.parametrize("h", [10, 7])
def test_the_sheet_states_the_horizon_its_models_ran_on(h):
    html = render_economic_analysis_html({"available": False, "horizon_years": h})
    assert f"{h} years)" in html
    if h != 10:
        assert "ten years" not in html


# ── part two: the payload's payback, the NPV's horizon, call-time reads ──

PM = {"phenotype": "Poor Metabolizer"}


def _pgx_result() -> dict:
    return he.analyze_health_economics(findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}}, snps_df=None)


def test_no_booked_row_carries_a_payback_and_nothing_breaks_on_none():
    """The constant 18 is gone from the payload too; every consumer of the key still renders (coordinator's condition 5)."""
    r = _pgx_result()
    rows = r.get("findings_with_economics") or []
    assert rows, "vacuous: the fixture booked no rows"
    assert all(f.get("payback_months") is None for f in rows), [f.get("payback_months") for f in rows]
    assert any(isinstance(f.get("npv_3year"), int | float) and f["npv_3year"] >= 0 for f in rows), \
        "vacuous: no repaid row, where the constant used to print"
    html = build_economics_html(r)
    assert html and "18.0 mo" not in html and " mo</td>" not in html
    md = he.generate_economics_summary(r)
    assert "payback" not in md.lower()
    sheet = render_economic_analysis_html(he.analyze_personal_economics(r))
    assert sheet.startswith("<!DOCTYPE html>")


def test_each_record_states_the_npvs_horizon_and_the_page_prints_it():
    r = _pgx_result()
    rows = [f for f in r["findings_with_economics"] if isinstance(f.get("npv_3year"), int | float)]
    assert rows
    assert {f.get("npv_horizon_years") for f in rows} == {10}
    html = build_economics_html(r)
    assert "<th>NPV (10y)</th>" in html and "NPV (3y)" not in html
    assert "its 10-year NPV (discounted at 3%)" in html


def test_the_npv_note_on_the_qualified_surface_follows_the_horizon():
    from econ.qualification.qualified_surface import _npv_note
    assert _npv_note({"npv_horizon_years": 10}) == "10-year NPV"
    assert _npv_note({}) == "NPV"


def test_the_midpoint_discount_is_read_at_call_time():
    """P1: horizon and rate were frozen at import, so no scenario could move the personal sheet."""
    assert he._midpoint_discount() == pytest.approx(1 / 1.03 ** 5)
    assert round(he._midpoint_discount(), 4) == 0.8626          # no figure moves at the registry's values
    with ep.overridden({"horizon_years_personal": 20.0}):
        assert he.personal_horizon_years() == 20.0
        assert he._midpoint_discount() == pytest.approx(1 / 1.03 ** 10)
    with ep.overridden({"discount_rate": 0.05}):
        assert he._midpoint_discount() == pytest.approx(1 / 1.05 ** 5)


def test_a_scenario_now_reaches_the_personal_sheet():
    fake = {"findings_with_economics": [{"finding": "synthetic", "outcome_value": 100_000, "prevalence": 0.5,
                                         "qaly_gain": 2.0, "cost": 500, "confidence": "high"}]}
    base = he.analyze_personal_economics(fake)
    assert base["available"] and base["horizon_years"] == 10.0
    with ep.overridden({"discount_rate": 0.05}):
        harder = he.analyze_personal_economics(fake)
    with ep.overridden({"horizon_years_personal": 20.0}):
        longer = he.analyze_personal_economics(fake)
    assert harder["total_avoided"] < base["total_avoided"]
    assert longer["horizon_years"] == 20.0 and longer["total_avoided"] < base["total_avoided"]


def test_npv_3year_is_a_true_3_year_npv_and_the_table_prints_the_personal_one():
    """Decided by the coordinator on the project's delegation (2026-11-23): no key says 3 years while holding 10."""
    from core.format import money
    r = _pgx_result()
    rows = [f for f in r["findings_with_economics"] if isinstance(f.get("npv_3year"), int | float)]
    assert rows, "vacuous: no booked NPV"
    for f in rows:
        rec = f.get("cost_basis") == "annual"
        assert f["npv_3year"] == pytest.approx(he.calculate_npv(f["intervention_cost"], f["outcome_value"],
                                                                recurring_cost=rec, horizon=3))
        assert f["npv_personal_horizon"] == pytest.approx(he.calculate_npv(f["intervention_cost"], f["outcome_value"],
                                                                           recurring_cost=rec, horizon=10))
        assert f["payback_months"] is None
    html = build_economics_html(r)
    assert any(money(f["npv_personal_horizon"]) in html for f in rows)
