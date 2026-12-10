# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No unqualified cross-item total is published: removed, labeled, or built
from qualified additive rows only.

On the §62 synthetic reference scenario the payload carried a personal "total
health-economic value" of $9,223 and a 13.2 value per testing dollar -- sums
and a ratio across two personal-sheet items the canonical set classifies as
UNRESOLVED -- beside a qualified headline of NOT AVAILABLE. Refused rows
stated `health_economic_value` 0 beside a canonical value of None. The main
report printed the share of "positive canonical value" measured pathways
carry, a ratio of two sums of UNRESOLVED values. And the 100,000-member cohort
projection scaled the UNRESOLVED CYP2C19 row to $3,000,000 of cost, $1,590,000
averted and 30.0 QALYs. Synthetic inputs only.
"""
from __future__ import annotations

import json
import re

import pytest
from tools.dev.pipeline_source import run_source

WITHHELD = ("medical_cost_avoided", "intervention_cost", "net_cash",
            "qaly_gain", "monetized_qaly_value", "total_health_economic_value",
            "canonical_total_expected_nmb", "legacy_curated_total",
            "value_per_dollar_of_testing")


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import build
    return build()


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_personal_view_carries_no_cross_item_total(built):
    pv = built["payload"].personal_view
    for k in WITHHELD:
        assert getattr(pv, k) is None, k
    assert pv.verdict == ""
    assert "not totaled" in pv.totals_withheld_reason
    # Counts and the scope statement are not totals, and stay.
    assert (pv.n_items, pv.n_not_monetized, pv.n_records_considered) == (
        2, 7, 9)
    assert "not a person-specific total" in pv.scope_disclosure


def test_the_items_themselves_are_kept_with_their_states(built):
    """Nothing legitimate is lost: each item is still published on its own."""
    by_value = {f.health_economic_value: f for f in built["payload"].findings
                if f.health_economic_value is not None}
    # DPP item intention-to-treat (final audit M6; was 7,968). 2026 dollars: 22,765 -> 26,644 and 1,255 -> 1,586, because only the QALY term
    # moves (x the threshold 118,891.36 vs 100,000: 20,531 -> 24,409 and 1,752 -> 2,083); the cash terms (+2,235 and -497) carry no year
    assert {26644.0, 1586.0} <= set(by_value)
    canon = {r.value: r for r in built["qualified"].results
             if str(r.benefit_id).startswith("legacy:personal:")}
    assert set(canon) == {26644.0, 1586.0}
    assert all(r.qualification.status.value == "unresolved"
               for r in canon.values())


def test_one_row_one_answer(built):
    """A row with no canonical value states no value anywhere."""
    rows = [f for f in built["payload"].findings
            if f.canonical_expected_nmb is None and not f.is_monetized]
    assert len(rows) == 7
    assert all(f.health_economic_value is None for f in rows)


def test_the_payload_json_carries_neither_figure(built):
    from report.payload import payload_to_json
    pv = json.loads(payload_to_json(built["payload"]))["personal_view"]
    # the summed total (was 9,223; the two items now sum to 28,230, was 24,020 in 2019 dollars) is in none of the nine total fields; since 2026-11-29 it is carried apart,
    # labeled, in `calculated_sums` and printed marked under the sheet's items (HV-45: test_personal_sheet_sum_shown_marked_hv45.py)
    assert 28230 not in pv.values() and 24020 not in pv.values() and 13.2 not in pv.values()


def test_the_main_report_states_counts_and_no_share_of_a_total():
    from report.payload import (EconomicsReportPayload, FindingEconomics,
                                PersonalView, ReferenceCase)
    from report.renderers import render_canonical_economic_summary
    p = EconomicsReportPayload()
    p.reference_case = ReferenceCase(
        available=True, strategy="s", incremental_cost=-115.0,
        incremental_qalys=0.0218, medical_cost_averted=1040.0, nmb=2295.0,
        icer=None, dominance_status="dominant", wtp=100000.0,
        horizon_years=10.0, discount_rate=0.03)
    p.findings = ([FindingEconomics(display_name="m",
                                    canonical_expected_nmb=2650.0,
                                    effect_size_basis="condition_trial")]
                  + [FindingEconomics(
                      display_name=f"d{i}", canonical_expected_nmb=v,
                      effect_size_basis="model_default_no_measured_effect")
                     for i, v in enumerate((400.0, 350.0, -100.0))])
    p.personal_view = PersonalView(n_findings_standardized=4)
    t = _text(render_canonical_economic_summary(p))
    assert ("Of 4 contributing pathway(s), 1 use a measured "
            "(trial-registered) effect size") in t
    assert "positive canonical value" not in t
    assert not re.search(r"\d+% of the", t)


def test_the_cohort_projection_is_not_valued_on_the_reference_scenario(built):
    cp = built["payload"].advanced.cohort_projection
    assert cp["projection_basis"] == "qualified_additive_rows_only"
    for k in ("total_intervention_cost", "total_cost_averted", "total_qalys",
              "net_cash", "cost_per_qaly", "total_cost", "total_benefit",
              "roi", "net_savings"):
        assert cp[k] is None, k
    assert cp["per_finding"] == [] and cp["legacy"] is None
    assert [x["finding"] for x in cp["not_projected"]] == [
        "CYP2C19 Poor Metabolizer (clopidogrel)"]
    clinic = built["economics_result"]["clinic_dashboard"]
    assert clinic["value_to_cost_ratio"] is None and clinic["avg_roi"] is None


def test_the_gate_admits_a_credited_id_once_and_names_the_rest(monkeypatch):
    """CYP2C9 and VKORC1 are one warfarin dosing decision: the ledger credits
    one id, so the projection admits one finding for it."""
    import econ.health_economics as he
    rows = [{"finding": f"{g} (warfarin)", "gene": g, "kind": "pgx",
             "category": "Pharmacogenomics", "prevalence": 0.2,
             "outcome_value": 1000.0, "qaly_gain": 0.01,
             "intervention_cost": 100.0}
            for g in ("CYP2C9", "VKORC1")]
    rows.append({"finding": "unkeyed", "category": "Disease Risk",
                 "prevalence": 0.1, "outcome_value": 500.0,
                 "qaly_gain": 0.0, "intervention_cost": 50.0})
    fe = {"findings_with_economics": rows}
    ids = {he._row_benefit_id(r) for r in rows[:2]}
    assert ids == {"benefit:pgx:warfarin_dosing"}
    monkeypatch.setattr(he, "_cohort_credited_ids", lambda _fe: frozenset(ids))
    t = he._cohort_totals(fe, 1_000)
    assert t["n_findings"] == 1
    reasons = {x["finding"]: x["reason"] for x in t["not_projected"]}
    assert "already credited" in reasons["VKORC1 (warfarin)"]
    assert "not an evidence-qualified" in reasons["unkeyed"]
    assert t["total_intervention_cost"] is not None


def test_nothing_credited_is_none_in_both_forms_when_nothing_is_valued():
    """R8: a cohort with nothing valued is None, not 0, in the audit form
    too."""
    import econ.health_economics as he
    t = he._cohort_totals({"findings_with_economics": [
        {"finding": "x", "category": "Disease Risk", "prevalence": 0.0,
         "outcome_value": 0, "intervention_cost": 0}]}, 1_000,
        qualified_only=False)
    assert t["n_findings"] == 0 and t["net_cash"] is None


def test_the_run_log_prints_no_cross_item_total():
    """The payload withholds the personal-sheet sum; the run log must not
    print it (or the verdict drawn from it) in its place."""
    from pathlib import Path
    src = run_source()
    i = src.index("Economic-impact analysis saved")
    call = src[i:src.index("not totaled)", i)]         # the log call itself
    assert "total_net" not in call and "legacy sum" not in call
    assert "['verdict']" not in call
