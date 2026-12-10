# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A type 2 diabetes Mendelian-randomization row is scaled by the one measured effect of acting, and every CYP2D6-based estimate says it holds only if the call does (E-890). SYNTHETIC ROWS ONLY."""
from __future__ import annotations

from econ.totals import projected_value as pv
from econ.totals import row_estimates as re_

WTP = 118_891.36
MR = {"finding": "MR: low Genetically predicted SHBG → Type 2 Diabetes (RR 1.20)", "kind": "mr", "category": "Mendelian Randomization", "condition": "Type 2 diabetes",
      "curated_outcome_value": 2550.0, "curated_qaly_gain": 0.06, "mr_excess_risk": 0.03, "intervention_cost": 500.0, "not_valued_reason": "x"}
MT = {"decisions": [], "testing_strategy": [], "row_estimates": []}


def test_the_type_2_diabetes_mr_row_is_the_scenario_scaled_by_the_lifestyle_programs_effect():
    e = pv.entry_for(MR, MT)
    assert e["state"] == pv.ASSUMPTION_BASED                      # a term of the labeled projected total, as before
    from econ.totals.health_economics import curated_projection
    p = curated_projection(MR)
    gross, cost = p["avoided"] + p["qaly_value"], p["intervention"]
    assert abs(e["projected_value"] - (gross * 0.58 - cost)) < 0.02 and e["projected_value"] < p["net"]       # below the "remove the whole excess" scenario
    lo, hi = e["interval_usd"]
    assert lo < e["projected_value"] < hi
    text = " ".join(e["assumptions"])
    assert "PMID 11832527" in text and "Mendelian-randomization estimate is the effect of a lifelong difference" in text and "58%" in text


def test_only_a_type_2_diabetes_mr_row_is_scaled():
    ms = {**MR, "finding": "MR: low Genetically predicted 25-OH Vitamin D → Multiple Sclerosis (RR 1.02)", "condition": "Multiple sclerosis"}
    assert "interval_usd" not in pv.entry_for(ms, MT)
    assert "interval_usd" not in pv.entry_for({**MR, "kind": "prs"}, MT)


def test_every_cyp2d6_estimate_says_it_holds_only_if_the_call_does():
    rows = {"tca": [{"gene": "CYP2D6", "drug": "amitriptyline", "phenotype": "Intermediate Metabolizer", "finding": "CYP2D6 (amitriptyline)"}],
            "pooled": [{"gene": "CYP2C19", "drug": "amitriptyline", "finding": "CYP2C19 (amitriptyline)"}],
            "codeine": [{"gene": "CYP2D6", "drug": "codeine / tramadol", "phenotype": "Intermediate Metabolizer", "finding": "CYP2D6 Intermediate Metabolizer (codeine / tramadol)"}]}
    for rs in rows.values():
        (e,) = re_.build(pgx_unresolved=[], wtp=WTP, rows=rs)
        assert "copy-number read" in e["basis"] and e["basis"].endswith("Not in any total") and e["basis"].count("CALL:") == 1
        assert e["flag"].endswith("applies if the CYP2D6 call is right")
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=[{"gene": "TPMT", "drug": "azathioprine", "finding": "TPMT (azathioprine)"}])
    assert all("CALL:" not in e["basis"] for e in est)


def test_the_scaled_row_still_fills_its_cost_outcome_and_net_columns_in_the_table():
    """The table reads cost, outcome and net from the entry's projected terms; a scaled row that dropped them printed "no program cost is registered" and no net (the dollars-gone gate caught it)."""
    from report.calculated_total import numeric_cells
    e = pv.entry_for(MR, MT)
    cost, outcome, _qaly, _roi, net = numeric_cells(e)
    assert "no program cost" not in cost and "no net value" not in net and "$" in cost and "$" in outcome and "$" in net
    t = e["projected_terms"]
    assert abs(t["net"] - e["projected_value"]) < 0.01 and abs((t["avoided"] + t["qaly_value"]) / 0.58 - (pv_gross(MR))) < 0.05


def pv_gross(row):
    from econ.totals.health_economics import curated_projection
    p = curated_projection(row)
    return p["avoided"] + p["qaly_value"]


def test_every_other_mr_row_keeps_the_figure_it_had_before_the_scaling():
    """The BMI -> type 2 diabetes row (and any other exposure) stays the scenario's own figure with its own terms (the LP drop of 12-07)."""
    from econ.totals.health_economics import curated_projection
    for exposure in ("BMI", "waist-to-hip ratio", "fasting insulin", "25-OH Vitamin D"):
        row = {**MR, "finding": f"MR: Genetically predicted {exposure} → Type 2 Diabetes (RR 1.01)"}
        e, p = pv.entry_for(row, MT), curated_projection(row)
        assert e["state"] == pv.ASSUMPTION_BASED and e["projected_value"] == float(p["net"]) and e["projected_terms"] == p and "interval_usd" not in e
