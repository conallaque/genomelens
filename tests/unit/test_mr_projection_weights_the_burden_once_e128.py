# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A Mendelian-randomization row's projection takes its attributable burden once (E-128).

`econ/totals/health_economics.py::_mr_findings` stores the burden `(RR - 1) x 10-year baseline risk x cost of illness`, already an expectation,
and `prevalence = baseline risk`. `curated_projection` multiplied the burden and the QALY loss by that prevalence again, so the projected
layer (an ASSUMPTION_BASED entry, a term of the projected total) showed BMI to type 2 diabetes at RR 1.20 at about a seventh of its own
arithmetic. The projection now passes the burden through the shared adherence, marginal-cost and discount factors once, names the excess
risk as already inside it, and states its own assumption (acting removes the whole excess). Other curated rows are unchanged. Synthetic rows.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ.totals import health_economics as he
from econ.totals import projected_value as PV

_MR = {"findings": [{"status": "ok", "exposure": "BMI", "outcome": "Type 2 Diabetes", "outcome_relative_risk": 1.20, "exposure_z": 1.0,
                     "n_used": 10}]}


@pytest.fixture(scope="module")
def result():
    return he.analyze_health_economics({"pgx_summary": {}}, pd.DataFrame(), mr_result=_MR)


def _row(result):
    return next(f for f in result["findings_with_economics"] if f.get("kind") == "mr")


def test_the_row_carries_the_excess_risk_that_is_inside_its_burden(result):
    r = _row(result)
    oc = he.MR_OUTCOME_COSTS["T2D"]
    assert r["mr_excess_risk"] == pytest.approx(0.20 * oc["baseline_10yr"])
    assert r["curated_outcome_value"] == round(r["mr_excess_risk"] * oc["cost"])


def test_the_projection_equals_the_shared_terms_on_the_burden_with_no_second_baseline_factor(result):
    r = _row(result)
    proj = he.curated_projection(r)
    once = he.personal_terms(r.get("category") or "Pharmacogenomic / genomic", float(r["curated_outcome_value"]), float(r["curated_qaly_gain"]),
                             float(r.get("intervention_cost") or 0))
    twice = he.personal_terms(r.get("category") or "Pharmacogenomic / genomic", float(r["curated_outcome_value"]) * r["prevalence"],
                              float(r["curated_qaly_gain"]) * r["prevalence"], float(r.get("intervention_cost") or 0))
    assert proj["net"] == once["net"] and proj["net"] != twice["net"], "anti-vacuity: the double-weighted figure differs"
    assert proj["inputs"]["excess 10-year risk (already inside the burden)"] == r["mr_excess_risk"]
    assert "chance it arises (curated prevalence)" not in proj["inputs"]


def test_the_projected_entry_states_the_mr_assumption_and_not_the_prevalence_one(result):
    e = next(e for e in PV.projected_values(result, {}, None)["entries"] if e["finding"].startswith("MR:"))
    assert e["state"] == PV.ASSUMPTION_BASED and e["projected_value"] == he.curated_projection(_row(result))["net"]
    text = " ".join(e["assumptions"])
    assert "removed the whole excess risk" in text and "curated population prevalence" not in text
    assert PV.assumption_effect(e["assumptions"][0]).startswith("Overstates")


def test_a_curated_row_that_is_not_mr_is_still_weighted_by_its_prevalence():
    row = {"curated_outcome_value": 20_000, "curated_qaly_gain": 0.4, "prevalence": 0.1, "intervention_cost": 300,
           "category": "Pharmacogenomic / genomic"}
    proj = he.curated_projection(row)
    assert proj["net"] == he.personal_terms("Pharmacogenomic / genomic", 2_000.0, 0.04, 300.0)["net"]
    assert proj["inputs"]["chance it arises (curated prevalence)"] == 0.1


def test_an_mr_row_without_the_excess_risk_field_keeps_the_old_path():
    """A KNOWN-WRONG FALLBACK, pinned so it is visible, not intended behavior: an older or synthetic MR row without `mr_excess_risk` (no
    production row: `_mr_findings` always sets it) is still weighted by its prevalence, the E-128 arithmetic, rather than guessing its excess
    risk from the burden."""
    row = {"kind": "mr", "curated_outcome_value": 1_000, "curated_qaly_gain": 0.02, "prevalence": 0.1, "intervention_cost": 500}
    assert "chance it arises (curated prevalence)" in he.curated_projection(row)["inputs"]
