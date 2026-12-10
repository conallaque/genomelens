# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Unit tests for `health_economics.py`.

Critical invariants:
  1. ROI / payback / NPV math is exact on known cases. NPV uses a real 3%
     discount, so the warfarin case is ~42.1k, NOT the undiscounted 44.7k.
  2. Only *actionable* (atypical) PGx phenotypes and *elevated* PRS tiers
     become findings; Normal / Indeterminate / Average are suppressed.
  3. scale_to_clinic / scale_to_payer aggregate correctly and degrade
     gracefully to a `note` when there are no findings.
  4. Missing cost data and empty inputs never raise.
  5. End-to-end: a profile with findings produces an HTML section.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from econ import health_economics as he
from report import renderers

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent


# ── Core math ────────────────────────────────────────────────────────────────

def test_calculate_roi_known_case():
    # CYP2C9 warfarin: $15,000 averted / $300 test = 50:1
    assert he.calculate_roi(300, 15_000) == 50.0


def test_calculate_roi_zero_cost_is_none():
    assert he.calculate_roi(0, 15_000) is None
    assert he.calculate_roi(-5, 15_000) is None


def test_no_payback_is_computed_on_the_midpoint_convention():
    # REVIEW Q10 (2026-11-22). With the benefit booked once at the horizon
    # midpoint (round 9, P2), every repaid row printed the same 18 months: a
    # constant of the convention, not a measurement of the finding. No dated
    # stream exists to compute a real one, so none is reported.
    assert he.calculate_payback_months(300, 15_000) is None


def test_a_payback_is_never_printed_beside_an_npv_of_either_sign():
    """Round 9 found "29 mo" beside NPV -$6,093; the constant 18 then sat beside every positive NPV."""
    signs = set()
    for cost, value in ((300, 15_000), (300, 600), (10_570, 4_680),
                        (300, 310), (2_601, 5_850)):
        npv = he.calculate_npv(cost, value)
        signs.add(npv >= 0)
        assert he.calculate_payback_months(cost, value) is None, (cost, value, npv)
    assert signs == {True, False}, "vacuous: the cases must cover both signs of the NPV"


def test_payback_none_when_never_breaks_even():
    # Benefit so small it cannot repay the cost inside the 10-year window.
    assert he.calculate_payback_months(1_000_000, 1) is None


def test_payback_zero_outcome_is_none():
    assert he.calculate_payback_months(300, 0) is None


def test_npv_one_time_cost_is_discounted_not_naive():
    # Benefit accrues ONCE at the horizon midpoint, not once per year.
    # The default is the 3-year window `npv_3year` names: 15000 / 1.03^1.5 - 300.
    # Explicitly NOT the annualized or undiscounted figures this assertion once pinned.
    npv = he.calculate_npv(300, 15_000, recurring_cost=False)
    assert npv == pytest.approx(14049.46, abs=0.5)
    assert npv != 44_700
    # On the personal sheet's 10-year convention (`npv_personal_horizon`, review Q10): 15000 / 1.03^5 - 300.
    assert he._live_npv_horizon() == 10
    assert he.calculate_npv(300, 15_000, horizon=he._live_npv_horizon()) == pytest.approx(12_639.13, abs=0.01)


def test_npv_recurring_cost_discounts_the_cost_stream_only():
    # THE BUG THIS GUARDS. `recurring` describes the COST: a statin is $500 a
    # year. It never described the benefit — $250,000 is the value of
    # preventing one event, not of preventing one every year. This test used to
    # assert the annualized benefit, which is how a $250,000 prevented MI
    # became a $705,739 three-year NPV.
    benefit = 250_000 / 1.03 ** (3 / 2.0)          # once, at the midpoint
    spend = sum(500 / 1.03 ** t for t in range(1, 4))   # each year
    assert he.calculate_npv(500, 250_000, recurring_cost=True) == pytest.approx(
        round(benefit - spend, 2), abs=0.5
    )
    # On the personal sheet's 10-year convention (review Q10): the recurring cost
    # is charged over the same 10 years the benefit's midpoint sits in.
    benefit10 = 250_000 / 1.03 ** (10 / 2.0)
    spend10 = sum(500 / 1.03 ** t for t in range(1, 11))
    assert he.calculate_npv(500, 250_000, recurring_cost=True, horizon=10) == pytest.approx(
        round(benefit10 - spend10, 2), abs=0.5
    )


def test_npv_never_credits_one_prevented_event_more_than_once():
    # Directional guard that survives any horizon change: the benefit side can
    # never exceed the undiscounted value of the single event it represents.
    for horizon in (1, 3, 5, 10):
        npv = he.calculate_npv(0, 100_000, recurring_cost=False, horizon=horizon)
        assert npv <= 100_000 + 1e-6, (
            f"horizon={horizon} credited more than the event is worth")


# ── Finding extraction ─────────────────────────────────────────────────────

def test_actionable_pgx_classification():
    assert he._is_actionable_pgx("Poor Metabolizer (PM)")
    assert he._is_actionable_pgx("Rapid Metabolizer (RM)")
    assert he._is_actionable_pgx("Non-expressor (PM)")
    # Not actionable:
    assert not he._is_actionable_pgx("Normal Metabolizer (NM)")
    assert not he._is_actionable_pgx("Normal Warfarin Sensitivity")
    assert not he._is_actionable_pgx("Indeterminate — no defining variants typed")
    assert not he._is_actionable_pgx("")


# ── Top-drug screen: the label must name a gene that qualified ────────────
# pgx.top_drugs admits a drug when ANY of its genes is actionable, so the
# econ row has to pick which gene to name. It used to pick by first match
# over PGX_ECONOMICS -- alphabetical order minus whatever a previous drug
# claimed -- which is unrelated to which gene actually qualified.

def _top_drug_entry(drug, genes, phenos):
    return {"genes": list(genes), "generic": drug,
            "gene_phenotypes": [{"gene": g, "phenotype": p} for g, p in phenos]}


def test_a_top_drug_row_never_names_a_non_actionable_gene():
    """A Normal Metabolizer must not appear under an "actionable" heading.

    This produced "CYP2D6 - top-drug actionable (sertraline)" on HG002 with
    an evidence string asserting a "CYP2D6 actionable phenotype", while the
    called CYP2D6 phenotype was Normal. CPIC assigns sertraline dosing to
    CYP2C19 and CYP2B6 and rates the CYP2D6 pair level C with
    usedForRecommendation=No -- and `data/drug_database.json` already
    carries that refusal verbatim.
    """
    # The mechanism needs two drugs: `seen_genes` must already hold CYP2C19
    # from an earlier drug, so the old first-match selector falls through to
    # the next PGX_ECONOMICS gene -- CYP2D6 -- regardless of its phenotype.
    # A one-drug fixture passes even with the gate removed, which is why this
    # reproduces the real ordering.
    res = {"available": True, "actionable": [
        _top_drug_entry("amitriptyline", ["CYP2C19", "CYP2D6"],
                        [("CYP2C19", "Rapid Metabolizer (RM)"),
                         ("CYP2D6", "Normal Metabolizer (NM)")]),
        _top_drug_entry("sertraline", ["CYP2B6", "CYP2C19", "CYP2D6"],
                        [("CYP2C19", "Rapid Metabolizer (RM)"),
                         ("CYP2D6", "Normal Metabolizer (NM)")])]}
    rows = he._top_drugs_findings(res)
    named = [r.get("gene") for r in rows]
    assert "CYP2D6" not in named, (
        f"a top-drug row named CYP2D6, whose phenotype is Normal Metabolizer, "
        f"under a heading reading 'top-drug actionable': {named}")
    drugs = [r.get("drug") or r.get("finding", "") for r in rows]
    assert not any("sertraline" in str(d) for d in drugs), (
        f"sertraline still produced a row; its only actionable gene here is "
        f"CYP2C19, already claimed by amitriptyline, and CPIC makes no "
        f"CYP2D6 sertraline recommendation: {drugs}")


def test_a_drug_with_no_actionable_gene_emits_no_row():
    res = {"available": True, "actionable": [
        _top_drug_entry("sertraline", ["CYP2C19", "CYP2D6"],
                        [("CYP2D6", "Normal Metabolizer (NM)"),
                         ("CYP2C19", "Normal Metabolizer (NM)")])]}
    assert he._top_drugs_findings(res) == [], (
        "every gene is Normal, so there is no actionable pairing to surface")


def test_the_top_drug_row_charges_nothing():
    """Zero benefit and zero cost, for the one reason.

    The row is a p_rx refinement of a Pharmacogenomics row for the same
    gene, so its benefit is deliberately $0 to avoid double-counting. The
    test was already charged on that row too. Charging it twice while
    counting the benefit once made `_cohort_totals` report a pure negative:
    $20,525,000 of intervention cost against $0 averted at
    DEFAULT_PAYER_MEMBERS, surfaced as net_cash -$20,525,000 in a card
    labeled "Net cash". The payload path already published 0.0 here.
    """
    res = {"available": True, "actionable": [
        _top_drug_entry("amitriptyline", ["CYP2C19"],
                        [("CYP2C19", "Rapid Metabolizer (RM)")])]}
    rows = he._top_drugs_findings(res)
    assert len(rows) == 1
    assert rows[0].get("intervention_cost") == 0, (
        f"top-drug row charges {rows[0].get('intervention_cost')}; the same "
        f"test is already charged on the Pharmacogenomics row for this gene")
    assert rows[0].get("outcome_value") == 0


def test_top_drug_rows_cannot_book_a_cohort_loss_on_their_own():
    """The aggregate consequence, asserted end to end.

    A row with no benefit must not be able to drag a reported cohort total
    negative by itself. This is the invariant the $20.5M defect violated,
    and it is worth pinning at the totals rather than only at the record.
    """
    res = {"available": True, "actionable": [
        _top_drug_entry("amitriptyline", ["CYP2C19"],
                        [("CYP2C19", "Rapid Metabolizer (RM)")]),
        _top_drug_entry("tacrolimus", ["CYP3A5"],
                        [("CYP3A5", "Non-expressor (PM)")])]}
    rows = he._top_drugs_findings(res)
    assert rows, "fixture should emit rows"
    fe = {"status": "success", "findings_with_economics": rows}
    # The correction arithmetic, ungated: these rows are not qualified.
    t = he._cohort_totals(fe, he.DEFAULT_PAYER_MEMBERS, qualified_only=False)
    assert t["total_intervention_cost"] == 0, (
        f"top-drug rows contributed ${t['total_intervention_cost']:,.0f} of "
        f"cost against ${t['total_cost_averted']:,.0f} averted")
    assert t["net_cash"] == 0


def test_one_drug_under_two_names_is_priced_once():
    """warfarin and "warfarin sodium" are the same agent.

    `data/top_prescribed_drugs.json` lists both. CPIC prescribes a single
    dosing algorithm taking CYP2C9 and VKORC1 together and producing one
    dose, so two rows would charge one decision twice. Naming the gene that
    qualified -- rather than the alphabetically first one not yet claimed --
    makes both entries resolve to the same gene, which the seen_genes guard
    then dedups.
    """
    phenos = [("CYP2C9", "Normal Metabolizer (NM)"),
              ("VKORC1", "High Warfarin Sensitivity")]
    res = {"available": True, "actionable": [
        _top_drug_entry("warfarin", ["CYP2C9", "VKORC1"], phenos),
        _top_drug_entry("warfarin sodium", ["CYP2C9", "VKORC1"], phenos)]}
    rows = he._top_drugs_findings(res)
    assert len(rows) == 1, (
        f"warfarin priced {len(rows)} times: {[r.get('finding') for r in rows]}")
    assert rows[0].get("gene") == "VKORC1", (
        "the qualifying gene is VKORC1; CYP2C9 is Normal here")


def test_pgx_normal_phenotype_suppressed():
    findings = {"pgx_summary": {"CYP2C9": {"phenotype": "Normal Metabolizer (NM)"}}}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["n_findings"] == 0
    assert res["status"] == "no_findings"


def test_pgx_actionable_phenotype_included_with_correct_roi():
    # The confidence is DECLARED. This fixture used to supply only a
    # phenotype and assert `confidence == "high"`, which asserted the
    # producer's grade for a producer that had said nothing -- the
    # hardcoded `confidence="high"` in `_pgx_findings`. `pgx/core` does
    # compute a real one; the fixture now supplies it, so the assertion
    # tests that the row carries the producer's grade rather than that an
    # unstated grade is the best one.
    findings = {"pgx_summary": {"CYP2C9": {
        "phenotype": "Poor Metabolizer (PM)", "confidence": "high"}}}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["n_findings"] == 1
    f = res["findings_with_economics"][0]
    # outcome_value is the PROBABILITY-WEIGHTED averted cost
    # (p_prescribed x p_adr x rrr x adr_cost), not the raw cost of an adverse
    # event, so ROI is a modest ratio rather than the ~50x the undiscounted
    # event cost would imply.
    assert f["roi"] == round(f["outcome_value"] / f["intervention_cost"], 1)
    assert f["outcome_value"] > 0 and 0 <= f["roi"] < 5   # WAS 0 < roi: the event-matched warfarin row (2026-10-15) books $6 on a $300 test, 0.0 at one decimal
    assert f["confidence"] == "high"
    assert "warfarin" in f["finding"]

    # AND THE CONVERSE, which is the defect this pins. A caller that
    # declares no confidence has told us nothing, and nothing must not
    # read as the best available grade.
    undeclared = he.analyze_health_economics(
        {"pgx_summary": {"CYP2C9": {"phenotype": "Poor Metabolizer (PM)"}}},
        pd.DataFrame())
    assert undeclared["findings_with_economics"][0]["confidence"] != "high", (
        "an unstated PGx confidence was labeled high")


def test_unknown_gene_without_cost_data_is_suppressed():
    findings = {"pgx_summary": {"FAKE9": {"phenotype": "Poor Metabolizer (PM)"}}}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["n_findings"] == 0


def test_prs_only_elevated_tiers_fire():
    findings = {"prs_summary": {
        "Coronary Artery Disease": {"tier": "Elevated", "percentile": 89.0},
        "Type 2 Diabetes": {"tier": "Below Average", "percentile": 8.6},
    }}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["n_findings"] == 1
    assert "coronary" in res["findings_with_economics"][0]["finding"].lower()


def test_apoe_e4_genotype_fires():
    findings = {"apoe_genotype": "e3/e4"}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["n_findings"] == 1
    assert "APOE" in res["findings_with_economics"][0]["finding"]


def test_apoe_non_e4_genotype_suppressed():
    findings = {"apoe_genotype": "e3/e3"}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["n_findings"] == 0


# ── Scaling ─────────────────────────────────────────────────────────────────

def _five_finding_profile():
    return {
        "pgx_summary": {
            "CYP2C9": {"phenotype": "Poor Metabolizer (PM)"},
            # IM, the loss-of-function phenotype the clopidogrel value is for;
            # a rapid metabolizer is declined (test below, 2026-09-26)
            "CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)"},
            "TPMT": {"phenotype": "Intermediate Metabolizer (IM)"},
        },
        "prs_summary": {
            "Coronary Artery Disease": {"tier": "Elevated", "percentile": 90},
            "Type 2 Diabetes": {"tier": "High", "percentile": 95},
        },
    }


def _credit_every_keyed_row(monkeypatch):
    """Stub the canonical credit decision so the dashboard arithmetic runs.

    The published projection admits only findings the canonical ledger
    credits, and no production pathway is creditable today. Crediting every
    row that carries a canonical benefit id exercises the arithmetic
    downstream of that decision; the two polygenic rows carry no id, so the
    ledger could never credit them and they stay out."""
    monkeypatch.setattr(he, "_cohort_credited_ids", lambda fe: frozenset(
        he._row_benefit_id(f) for f in fe["findings_with_economics"]) - {""})


def test_the_published_dashboards_admit_no_unqualified_finding():
    """Nothing in this profile is qualified: the dashboards are not valued,
    with every figure None rather than 0, and each finding listed."""
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    clinic = he.scale_to_clinic(res, patient_count=100)
    payer = he.scale_to_payer(res, member_population=100_000)
    for d in (clinic, payer):
        # Every finding is listed once: the three PGx rows as not projected
        # (unqualified), the two polygenic ones as declined (refused).
        declined = (d.get("correction") or {}).get("excluded_not_valued") or []
        assert d["n_findings"] == 0 and len(d["not_projected"]) == 3
        assert len(declined) == 2
        assert d["total_cost"] is None and d["total_benefit"] is None
        assert "not valued" in d["summary"] and "$0" not in d["summary"]
    assert clinic["avg_roi"] is None and clinic["value_to_cost_ratio"] is None
    assert payer["roi"] is None and payer["net_savings"] is None


def test_scale_to_clinic_100_patients_5_findings(monkeypatch):
    _credit_every_keyed_row(monkeypatch)
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    assert res["n_findings"] == 5
    clinic = he.scale_to_clinic(res, patient_count=100)
    assert clinic["patient_count"] == 100
    assert clinic["n_findings"] == 3, "the three keyed PGx rows"
    # The two polygenic findings carry the VOI policy refusal and are listed
    # among those that declined a value, not dropped silently.
    declined = {e["finding"] for e in clinic["correction"]["excluded_not_valued"]}
    assert {"Elevated coronary-artery-disease polygenic risk",
            "Elevated type-2-diabetes polygenic risk"} <= declined
    # totals are per-patient average * count
    assert clinic["total_cost"] == pytest.approx(clinic["avg_cost_per_patient"] * 100)
    assert clinic["total_benefit"] == pytest.approx(clinic["avg_benefit_per_patient"] * 100)
    assert clinic["revenue_model_monthly"] == he.CLINIC_REVENUE_MONTHLY
    assert clinic["gross_margin"] == he.CLINIC_GROSS_MARGIN
    assert clinic["avg_roi"] > 0


def test_scale_to_payer_100k_members(monkeypatch):
    _credit_every_keyed_row(monkeypatch)
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    payer = he.scale_to_payer(res, member_population=100_000)
    assert payer["member_population"] == 100_000
    assert payer["affected_members"] > 0
    # WAS benefit > cost, on the PGx table's unsourced figures. Since the
    # inputs were read from sources (2026-10-14) CYP2C19's offset is $56 (was
    # $204) and TPMT's is not established (was $184), so this cohort recovers
    # about 80 cents per dollar: the ratio and the totals must agree.
    assert payer["total_benefit"] < payer["total_cost"]
    assert payer["roi"] == pytest.approx(
        payer["total_benefit"] / payer["total_cost"], abs=0.05)
    # A ratio is only meaningful when cost and effect move the same way. This
    # cohort is modeled as dominant, so the ICER is withheld and the fact is
    # stated as a flag — the same convention markov.py and CEAResult use. The
    # old assertion required a number here, which is what let a $616/QALY
    # figure sit beside a claim of $8bn in savings.
    if payer["dominant"]:
        assert payer["cost_per_qaly"] is None
        assert "dominant" in payer["cost_per_qaly_note"]
    else:
        assert payer["cost_per_qaly"] > 0
    # per-finding rows sum to the aggregate cost
    assert sum(p["total_cost"] for p in payer["per_finding"]) == pytest.approx(
        payer["total_cost"], abs=1
    )


# ── Edge cases ──────────────────────────────────────────────────────────────

def test_zero_findings_graceful():
    res = he.analyze_health_economics({}, pd.DataFrame())
    assert res["status"] == "no_findings"
    assert res["findings_with_economics"] == []
    assert "note" in res["clinic_dashboard"]
    assert "note" in res["payer_impact"]


def test_none_findings_does_not_raise():
    res = he.analyze_health_economics(None, pd.DataFrame())
    assert res["status"] == "no_findings"


def test_missing_cost_data_suppressed_not_error():
    # gene present in pgx summary but absent from PGX_ECONOMICS
    findings = {"pgx_summary": {"NOTACPIC": {"phenotype": "Poor Metabolizer (PM)"}}}
    res = he.analyze_health_economics(findings, pd.DataFrame())
    assert res["status"] == "no_findings"


def test_summary_markdown_renders_top3():
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    md = he.generate_economics_summary(res)
    assert "ROI" in md
    # disclaimer present
    assert "estimates" in md.lower()


def test_main_summary_gated_to_high_confidence():
    """Mixed profile: high-confidence PGx + moderate PRS/APOE. The main
    summary (markdown top-3 and HTML headline) must show only the
    high-confidence findings, while the detailed table keeps all."""
    profile = {
        # Declared, not inferred: see the note in the ROI test above.
        "pgx_summary": {"CYP2C9": {"phenotype": "Poor Metabolizer (PM)",
                                   "confidence": "high"}},  # high
        "prs_summary": {"Coronary Artery Disease": {"tier": "Elevated", "percentile": 90}},  # moderate
        "apoe_genotype": "e3/e4",  # moderate
    }
    res = he.analyze_health_economics(profile, pd.DataFrame())
    assert res["n_findings"] == 3
    assert len(res["high_confidence"]) == 1  # only the PGx finding

    md = he.generate_economics_summary(res)
    assert "high-confidence" in md.lower()
    # CAD/APOE (moderate) must NOT appear in the gated top section
    headline_section = md.split("### Clinic")[0]
    assert "CYP2C9" in headline_section
    assert "coronary" not in headline_section.lower()
    assert "APOE" not in headline_section

    html = renderers.build_economics_html(res)
    # The HTML top list is gated harder than the markdown one: it holds only
    # rows the qualification would book, and none of these is bookable -- a
    # ranked "top interventions" list of unresolved figures stated a value
    # judgment nothing supported. So there is no callout at all...
    headline = html.split('class="tbl-wrap"')[0]
    assert "Top high-confidence" not in headline
    assert "APOE" not in headline
    # ...but the full table still lists all three findings.
    assert "CYP2C9" in html
    assert "APOE" in html
    assert "coronary" in html.lower()


# ── End-to-end: module → renderer → HTML section ─────────────────────────────

def test_renderer_empty_returns_blank():
    assert renderers.build_economics_html(None) == ""
    assert renderers.build_economics_html({"findings_with_economics": []}) == ""


def _tier1_fixture() -> dict:
    """A hermetic tier-1 summary with known-actionable findings.

    Deliberately does NOT read the on-disk ``tier1_results.json``: that file is a
    gitignored runtime artifact whose contents depend on whichever genome was
    analyzed last, so a test bound to it skips on CI, skips on a fresh clone, and
    skips silently the moment someone runs a different input. Building the input
    inline makes this test actually run everywhere.
    """
    return {
        "pgx_summary": {
            "CYP2C19": {"phenotype": "Intermediate metabolizer", "activity_score": 1.0},
            "CYP2C9": {"phenotype": "Poor metabolizer", "activity_score": 0.5},
        },
        "prs_summary": {
            "Coronary Artery Disease": {"tier": "High", "percentile": 92},
            "Type 2 Diabetes": {"tier": "Elevated", "percentile": 78},
        },
        "apoe_genotype": "e3/e4",
    }


def test_end_to_end_html_section_appears():
    """Economics analysis → rendered HTML section, on a self-contained fixture."""
    res = he.analyze_health_economics(_tier1_fixture(), pd.DataFrame())
    assert res["n_findings"] >= 1, "hermetic fixture should yield actionable findings"
    html = renderers.build_economics_html(res)
    assert 'id="health-economics"' in html
    assert "Health Economics" in html
    assert "ROI" in html


def test_on_disk_tier1_matches_engine_when_present():
    """Opportunistic check against the real runtime artifact, when it happens to be
    present AND was produced from a genome with actionable findings. Skipping here is
    legitimate — this asserts nothing the hermetic test above doesn't already cover;
    it only catches drift between the saved file's shape and the engine's expectations.
    """
    tier1_path = PROJECT_ROOT / "tier1_results.json"
    if not tier1_path.exists():
        pytest.skip("tier1_results.json not present — optional integration check")
    d = json.loads(tier1_path.read_text())
    res = he.analyze_health_economics({
        "pgx_summary": d.get("pgx_summary", {}),
        "prs_summary": d.get("prs_summary", {}),
        "apoe_genotype": d.get("apoe_genotype"),
    }, pd.DataFrame())
    # Shape contract must hold regardless of whether the genome had findings.
    assert isinstance(res.get("n_findings"), int)
    assert "findings_with_economics" in res
    assert res.get("status") in ("ok", "no_findings", None) or isinstance(res.get("status"), str)


# ── Personal economic-impact sheet ────────────────────────────────────────────

def test_personal_economics_models_items() -> None:
    from econ import health_economics as he
    from report.pages.economics import personal_sheet as ps
    econ = he.analyze_personal_economics(
        economics_result={"findings_with_economics": [
            {"clinical_benefit": "Avoid warfarin bleed", "outcome_value": 15000,
             "prevalence": 0.35, "qaly_gain": 0.3, "cost": 300, "confidence": "high"}]},
        bloodwork_result={"clinical": {"advanced": {
            "indices": [{"id": "prevent_ascvd", "value": 9.2}],
            "biological_age": {"accel": 2.0, "inputs": {"glucose": 108}}}, "flags": []}})
    assert econ["available"] and econ["n_items"] >= 2
    cats = {i["category"] for i in econ["items"]}
    assert "Metabolic" in cats
    # UPDATED when PREVENT monetization was gated. Cardiovascular no longer
    # appears in `items`: the AHA PREVENT coefficients cannot be checked
    # against the citation they carry, so the risk is still displayed and
    # the dollars are withheld. The row moves to `not_monetized`, which is a
    # first-class rendered output, rather than disappearing.
    assert "Cardiovascular" not in cats, "monetization is withheld"
    withheld = {i["category"] for i in econ["not_monetized"]}
    assert "Cardiovascular" in withheld
    cv = next(i for i in econ["not_monetized"]
              if i["category"] == "Cardiovascular")
    assert cv["evidence_state"] == he.PREVENT_EVIDENCE_STATE
    assert cv["withheld_by_policy"] is True
    assert "9.2%" in cv["finding"], "the risk itself is still reported"
    assert econ["roi"] is not None
    html = ps.render_economic_analysis_html(econ, "t")
    assert "Economic-Impact Analysis" in html and "Actual value varies" in html


def test_personal_economics_empty() -> None:
    from econ import health_economics as he
    from report.pages.economics import personal_sheet as ps
    econ = he.analyze_personal_economics()
    assert econ["available"] is False and econ["n_items"] == 0
    html = ps.render_economic_analysis_html(econ)
    # an empty curated sheet, stated as such (audit 2026-09-27)
    assert "No curated personal-sheet items" in html


def test_biological_aging_confidence_matches_what_its_basis_says() -> None:
    from econ import health_economics as he
    econ = he.analyze_personal_economics(bloodwork_result={"clinical": {"advanced": {
        "indices": [], "biological_age": {
            "accel": 1.2, "chronological": 41, "mortality_10yr_pct": 2.6, "inputs": {},
            # Only a measured result is valued; an absent state is not one.
            "provenance_status": "PHENOAGE_MEASURED"}},
        "flags": []}})
    b = next(i for i in econ["items"] if i["category"] == "Biological aging")
    assert b["confidence"] == "low"                      # F6 (2026-11-28): the clock's link to mortality is cited (Levine), the value rests on four unsourced constants the basis names first
    assert b["basis"].startswith("ASSUMPTIONS, none sourced")
    assert "mortality" in b["basis"].lower() and "Levine" in b["basis"]
    assert b["net"] > 0



# ══════════════════════════════════════════════════════════════════════════
# Cohort views must agree with the individual sheet
# ══════════════════════════════════════════════════════════════════════════

def test_cohort_corrections_only_ever_reduce_the_claimed_benefit():
    # THE CONSTRAINT, AS A GUARDRAIL. The cohort views used to report the raw
    # curated figures: no pooling, no adherence, no discounting, no
    # marginal-cost fraction. Every one of those corrections must move the
    # number down. If a future change makes a cohort figure larger than the
    # uncorrected sum, it is a bug in the correction, not a discovery.
    #
    # ON ONE BASE. The published legacy block this compared against is
    # retired: it charged refused rows' intervention cost while zeroing their
    # benefit. The raw sum is taken here over the rows the corrections admit
    # (none refused), against the ungated correction arithmetic.
    from econ.pathway import economic_refusal
    n = 100_000
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    audit = he._cohort_totals(res, n, qualified_only=False)
    rows = [f for f in res["findings_with_economics"]
            if not economic_refusal(f)]
    raw_benefit = sum(n * float(f.get("prevalence") or 0.0)
                      * float(f.get("outcome_value") or 0.0) for f in rows)
    raw_qalys = sum(n * float(f.get("prevalence") or 0.0)
                    * float(f.get("qaly_gain") or 0.0) for f in rows)
    assert 0 < audit["total_cost_averted"] < raw_benefit
    assert 0 < audit["total_qalys"] < raw_qalys
    payer = he.scale_to_payer(res, member_population=n)
    assert payer["legacy"] is None and payer["benefit_reduction"] is None


def test_cohort_views_apply_the_same_corrections_as_the_individual_sheet():
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    _items, corr = he._corrected_cohort_items(res)
    assert corr["marginal_cost_fraction"] < 1.0
    assert corr["midpoint_discount"] < 1.0
    assert corr["mean_adherence"] < 1.0
    assert corr["pooling_applied"], "cohort views must pool correlated targets"


def test_the_cohort_headcount_and_the_money_are_capped_together(monkeypatch):
    # The old code capped the displayed member count at plan size while leaving
    # the benefit summed over every finding independently — so the report said
    # "100,000 of 100,000 members affected" and still added up the dollars as
    # though they were different people.
    _credit_every_keyed_row(monkeypatch)
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    p = he.scale_to_payer(res, member_population=100_000)
    assert p["unique_members_affected"] <= p["member_population"]
    assert "intervention_events" in p, "event count must be stated, not hidden"
    if p["prevalence_sum_exceeds_cohort"]:
        assert p["intervention_events"] > p["unique_members_affected"]


def test_the_subscription_model_is_not_mixed_into_the_health_value_ratio(
        monkeypatch):
    _credit_every_keyed_row(monkeypatch)
    res = he.analyze_health_economics(_five_finding_profile(), pd.DataFrame())
    c = he.scale_to_clinic(res, patient_count=100)
    rm = c["revenue_model"]
    assert rm["monthly_per_patient"] and rm["gross_margin"]
    assert "not a clinical or economic result" in rm["note"]
    # The health-value ratio must be benefit over cost, with no revenue term.
    expected = he.calculate_roi(c["avg_cost_per_patient"],
                                c["avg_benefit_per_patient"])
    assert c["value_to_cost_ratio"] == expected


def test_family_planning_is_pooled_against_carrier_screening_not_dropped():
    # Both price the same reproductive decision — the carrier line at a flat
    # $2,000, the family-planning line decomposed as partner-carrier frequency
    # x child clinical risk x cost of an affected child. Dropping the second
    # lost real value; counting both double-counted one decision.
    assert "Family Planning" not in he.COHORT_NOT_VALUED
    assert he.COHORT_NOT_VALUED == ("Longevity",)


def test_longevity_stays_out_because_it_re_aggregates_priced_variants():
    assert "Longevity" in he.COHORT_NOT_VALUED


# ══════════════════════════════════════════════════════════════════════════
# Silent string mismatches between a module and its economics table
# ══════════════════════════════════════════════════════════════════════════

def _neuro(rsid, gt):
    import pandas as pd
    return pd.DataFrame({"genotype": [gt]}, index=[rsid])


def test_a_wild_type_genotype_is_not_priced_as_a_finding():
    # THE BUG. _neurochemistry_findings guards on finding["impact"] == "neutral",
    # but neurochemistry.py never emitted an "impact" key, so .get() returned
    # None, None is not "neutral", and the guard never fired. OPRM1 A/A —
    # "standard mu-opioid receptor", action "None specific." — was priced at the
    # full $25,000. Nothing crashed; the total was just wrong.
    from wellness import neurochemistry as nc
    wild = nc._oprm1(_neuro("rs1799971", "AA"))
    assert wild["impact"] == "neutral", "a typical result must declare itself"
    assert he._neurochemistry_findings({"available": True, "findings": [wild]}) == []

    carrier = nc._oprm1(_neuro("rs1799971", "GG"))
    assert carrier["impact"] == "informative"
    priced = he._neurochemistry_findings({"available": True, "findings": [carrier]})
    assert len(priced) == 1 and priced[0]["outcome_value"] > 0, (
        "the guard must suppress non-findings without suppressing real ones")


def test_every_neurochemistry_record_declares_an_impact():
    # The economics layer reads this field. A record without it silently opts
    # out of the guard, which is how the original defect stayed invisible.
    import pandas as pd

    from wellness import neurochemistry as nc
    probes = [("_comt", nc._comt, "rs4680", "AA"), ("_maoa", nc._maoa, "rs6323", "GG"),
              ("_bdnf", nc._bdnf, "rs6265", "TT"), ("_drd2", nc._drd2, "rs1800497", "AA"),
              ("_drd4", nc._drd4, "rs1800955", "TT"),
              ("_oprm1", nc._oprm1, "rs1799971", "GG"),
              ("_cacna1c", nc._cacna1c, "rs1006737", "AA"),
              ("_chrna5", nc._chrna5, "rs16969968", "AA")]
    for name, fn, rsid, gt in probes:
        rec = fn(pd.DataFrame({"genotype": [gt]}, index=[rsid]))
        if rec is None:
            continue
        assert "impact" in rec, f"{name} emits no impact field"
        assert rec["impact"] in ("informative", "neutral"), (
            f"{name} impact={rec['impact']!r} is not a value the guard understands")


def test_a_compound_locus_label_still_resolves_to_its_econ_entry():
    # THE OTHER BUG, opposite direction. The table is keyed "DRD2"; the module
    # reports the Taq1A locus as "DRD2/ANKK1" because it spans both genes. The
    # lookup was exact, so that finding was never priced at all — a suppressed
    # line rather than an inflated one, and equally invisible.
    from wellness import neurochemistry as nc
    rec = nc._drd2(_neuro("rs1800497", "AA"))   # Taq1A A1/A1 on the plus strand
    assert rec["gene"] == "DRD2/ANKK1"
    priced = he._neurochemistry_findings({"available": True, "findings": [rec]})
    assert len(priced) == 1, "a compound gene label must resolve to its entry"
    assert priced[0]["outcome_value"] == \
        he.NEUROCHEMISTRY_ECONOMICS["DRD2"]["outcome_value"]


def test_econ_table_keys_resolve_against_the_strings_modules_emit():
    # Generalizes both bugs. An economics table keyed on a gene symbol is only
    # useful if some module actually emits that symbol; a key that matches
    # nothing is a valuation the model silently never computes.
    import pandas as pd

    from wellness import neurochemistry as nc
    emitted = set()
    for fn, rsid, gt in ((nc._comt, "rs4680", "AA"), (nc._bdnf, "rs6265", "TT"),
                         (nc._drd2, "rs1800497", "AA"), (nc._oprm1, "rs1799971", "GG")):
        rec = fn(pd.DataFrame({"genotype": [gt]}, index=[rsid]))
        if rec:
            emitted.add(rec["gene"])
            emitted.add(rec["gene"].split("/")[0].strip())
    unreachable = set(he.NEUROCHEMISTRY_ECONOMICS) - emitted
    assert not unreachable, (
        f"econ entries no module can reach: {sorted(unreachable)}")


# ══════════════════════════════════════════════════════════════════════════
# Wired-but-dead panels: revived, labeled, and worth nothing
# ══════════════════════════════════════════════════════════════════════════

def test_verbose_category_labels_resolve_to_short_econ_keys():
    # THE BUG. ADDICTION_ECONOMICS is keyed "Alcohol"/"Opioid"/"Nicotine"; the
    # module emits "Alcohol — Metabolism & Dependence", "Opioid &
    # Endogenous-reward". The lookup was exact, so every one returned None and
    # the entire panel produced nothing — while plumbed at every other layer,
    # down to a registered condition anchor and an evidence haircut. Silent.
    for verbose in ("Alcohol — Metabolism & Dependence",
                    "Opioid & Endogenous-reward", "Nicotine & Stimulant",
                    "Cannabis & Endocannabinoid", "Stress × Substance-use"):
        assert he._match_econ_category(he.ADDICTION_ECONOMICS, verbose) is not None, (
            f"{verbose!r} does not resolve to an econ key")
    # An unrelated label must still miss rather than fuzzy-match something.
    assert he._match_econ_category(he.ADDICTION_ECONOMICS, "Eye Color") is None


def test_the_addiction_panel_produces_records_again():
    import pandas as pd

    from wellness import addiction_genetics as ag
    loci = ["rs110402", "rs1229984", "rs1360780", "rs16969968", "rs1799971",
            "rs1801272", "rs2023239", "rs2031920", "rs27072", "rs279858",
            "rs324420", "rs671"]
    df = pd.DataFrame({"genotype": ["AA"] * len(loci)}, index=loci)
    recs = he._addiction_findings(ag.analyze_addiction_genetics(df))
    assert recs, "the panel is dead again"
    for r in recs:
        assert r["outcome_value"] == 0 and r["qaly_gain"] == 0.0, (
            f"{r['finding']} carries value; this panel is awareness only")


def test_the_top_drugs_screen_reads_the_keys_the_module_emits():
    # It read drug_info["gene"] and ["drug"]; the module emits `genes` (a LIST)
    # plus `generic`/`brand`. Every entry fell through and the screen was silent.
    #
    # The fixtures now carry `gene_phenotypes`, which is what the real
    # producer emits for every entry it puts in `actionable` (pgx/top_drugs.py
    # sets it before the tier branch, and the branch requires an actionable
    # code). The row must name a gene that actually qualified, so a fixture
    # without it is not a realistic input -- see the fail-closed assertion at
    # the end, which is new and additional, not a relaxation.
    recs = he._top_drugs_findings({"available": True, "actionable": [
        {"genes": ["CYP2C19"], "generic": "clopidogrel",
         "gene_phenotypes": [{"gene": "CYP2C19",
                              "phenotype": "Poor Metabolizer (PM)",
                              "code": "PM"}]},
        {"genes": ["SLCO1B1"], "brand": "Lipitor",
         "gene_phenotypes": [{"gene": "SLCO1B1",
                              "phenotype": "Decreased Function",
                              "code": "IM"}]}]})
    assert len(recs) == 2, "the screen is dead again"
    assert all(r["outcome_value"] == 0 for r in recs), (
        "this screen refines an existing pharmacogenomic record's p_rx; valuing "
        "it separately counts one benefit twice")
    # The legacy singular keys must keep working if anything still sends them.
    assert he._top_drugs_findings({"available": True, "actionable": [
        {"gene": "CYP2C19", "drug": "clopidogrel",
         "gene_phenotypes": [{"gene": "CYP2C19",
                              "phenotype": "Poor Metabolizer (PM)",
                              "code": "PM"}]}]})
    # FAIL CLOSED: no per-gene phenotype, no row. Guessing which gene to name
    # is what produced "CYP2D6 — top-drug actionable (sertraline)" against a
    # Normal Metabolizer call.
    assert he._top_drugs_findings({"available": True, "actionable": [
        {"genes": ["CYP2C19", "CYP2D6"], "generic": "clopidogrel"}]}) == [], (
        "with no phenotype data the screen must refuse, not pick a gene")


def test_hypothetical_sources_are_excluded_from_valuation_not_from_the_report():
    from econ import value_of_information as voi
    for src in he.HYPOTHETICAL_SOURCES:
        assert voi._not_valued_reason(src), f"{src} carries no documented reason"
        assert len(voi._not_valued_reason(src)) > 80
        # NOT_VALUED is authoritative: a registered source must not also
        # resolve to a condition anchor, or it gets counted twice.
        assert voi._classify_category(src, "")[0] == "", (
            f"{src} is both excluded and routed to an anchor")


def test_no_priced_gene_bills_its_reference_genotype():
    # The generalization of the wild-type bug, scoped to where it costs money.
    # The pre-existing "declares an impact" test is satisfied by _find's
    # impact="informative" DEFAULT, so a branch that never mentions impact
    # passes it while still being priced — which is exactly how COMT and BDNF
    # stayed billed on the reference genotype for a whole extra fix cycle.
    # This asserts on the priced outcome instead of the field's presence.
    #
    # The reference genotype is the one the econ entry's intervention does not
    # apply to. For COMT that is the HETEROZYGOTE (intermediate clearance, the
    # population mode), not a homozygote.
    import pandas as pd

    from wellness import neurochemistry as nc
    reference = {
        "COMT":  (nc._comt,  "rs4680",     "AG"),   # Val/Met — intermediate
        "BDNF":  (nc._bdnf,  "rs6265",     "CC"),   # Val/Val — full secretion
        "DRD2":  (nc._drd2,  "rs1800497",  "GG"),   # A2/A2 (plus strand) — typical density
        "OPRM1": (nc._oprm1, "rs1799971",  "AA"),   # A/A    — standard receptor
    }
    assert set(reference) == set(he.NEUROCHEMISTRY_ECONOMICS), (
        "a priced gene has no declared reference genotype — add one here, "
        "or it will be billed on every genotype without any test noticing"
    )
    for gene, (fn, rsid, gt) in reference.items():
        rec = fn(pd.DataFrame({"genotype": [gt]}, index=[rsid]))
        assert rec["impact"] == "neutral", (
            f"{gene} {gt} is the reference genotype but declares "
            f"impact={rec['impact']!r}, so it gets priced"
        )
        priced = he._neurochemistry_findings({"available": True, "findings": [rec]})
        assert priced == [], (
            f"{gene} {gt} carries no signal but was priced at "
            f"${priced[0]['outcome_value']:,}"
        )


def test_a_neutral_finding_still_reaches_the_narrative_report():
    # The guard must suppress the *valuation*, not the finding. COMT Val/Met is
    # neutral for economics but is genuinely favorable news the report should
    # still tell the reader, so it keeps its phenotype and its action.
    from wellness import neurochemistry as nc
    rec = nc._comt(_neuro("rs4680", "AG"))
    assert rec["impact"] == "neutral"
    assert "heterozygote advantage" in rec["phenotype"]
    assert rec["action"] and rec["action"] != "None specific."

    # And assert the RENDERER actually emits it. Keeping the keys on the dict
    # proves nothing if the panel's own renderer filters neutral rows out --
    # the neurochemistry section is not covered by tests/snapshots/, so nothing
    # else here would notice COMT Val/Met silently vanishing from the report.
    from report import renderers
    html = renderers.build_neurochemistry_html(
        nc.analyze_neurochemistry(_neuro("rs4680", "AG")))
    assert "heterozygote advantage" in html, (
        "a neutral finding must still reach the narrative report -- `impact` "
        "gates the economics only"
    )
    assert "Genuinely favorable" in html


def test_neurochemistry_evidence_is_not_silently_empty():
    # THE THIRD STRING BUG. The evidence line read `verdict`, a real key on
    # addiction_genetics findings (where this block was copy-pasted from) but
    # one neurochemistry never emits. Every evidence string rendered as
    # "COMT AG — " and shipped that way into economic_analysis.html.
    from wellness import neurochemistry as nc
    assert "verdict" not in nc._comt(_neuro("rs4680", "GG"))
    for rsid, gt in (("rs4680", "GG"), ("rs6265", "TT"), ("rs1799971", "GG")):
        rec = nc.analyze_neurochemistry(_neuro(rsid, gt))
        for priced in he._neurochemistry_findings(rec):
            tail = priced["evidence"].split("—", 1)[-1].strip()
            assert tail, f"{priced['finding']!r} shipped an empty evidence tail"


def test_the_personal_model_skips_the_reference_comt_class():
    # Same defect class, second surface. The personal-economics path filtered
    # `comt_class != "normal"`, but _classify_comt returns warrior / middle /
    # worrier / unknown and never "normal" — so the test passed for every
    # genotype and priced COMT for the reference heterozygote too.
    from wellness import neurochemistry as nc
    produced = {nc._classify_comt(gt) for gt in ("GG", "AG", "AA", None)}
    assert "normal" not in produced, (
        "if _classify_comt ever emits 'normal' this guard needs revisiting"
    )
    assert produced == {"warrior", "middle", "worrier", "unknown"}

    def comt_lines(gt):
        df = pd.DataFrame({"genotype": [gt]}, index=["rs4680"])
        df.index.name = "rsid"
        model = he.analyze_personal_economics(
            neurochemistry_result=nc.analyze_neurochemistry(df))
        return [i for i in (model.get("items") or [])
                if "COMT" in str(i.get("finding", ""))]

    assert comt_lines("AG") == [], "the reference heterozygote must not be priced"
    # Warrior is not priced here either, since 2026-09-23: this branch was a
    # second pricing of the row `_neurochemistry_findings` already emits, and
    # the registry loop refuses that row as a source-genre mismatch. It was
    # collapsed like the HLA and carrier second paths. The upstream row owns
    # the finding and carries the refusal.
    assert comt_lines("GG") == [], "COMT is valued upstream, not here"
    _df = pd.DataFrame({"genotype": ["GG"]}, index=["rs4680"])
    _df.index.name = "rsid"
    _up = he.analyze_health_economics(
        {}, _df, neurochemistry_result=nc.analyze_neurochemistry(_df))
    _comt = [f for f in _up["findings_with_economics"]
             if str(f.get("gene", "")).startswith("COMT")]
    assert _comt and all(f["registry_basis"] == "source-genre-mismatch"
                         for f in _comt)

    # Distinct error class, same guard: with rs4680 absent the class is
    # "unknown", which was truthy AND != "normal", so a chip that never
    # genotyped COMT still got a COMT valuation. Billing an ungenotyped gene is
    # worse than billing a reference genotype.
    from wellness import neurochemistry as nc2
    df = pd.DataFrame({"genotype": ["TT"]}, index=["rs6265"])   # BDNF only
    df.index.name = "rsid"
    absent = he.analyze_personal_economics(
        neurochemistry_result=nc2.analyze_neurochemistry(df))
    assert [i for i in (absent.get("items") or [])
            if "COMT" in str(i.get("finding", ""))] == [], (
        "COMT was priced on a chip that never genotyped rs4680"
    )


# ── silent numeric fallbacks in the valuation path ────────────────────────────
#
# THE DEFECT THESE PIN. analyze_personal_economics read
#   prev = f.get("prevalence", 0.15)
#   cost = f.get("cost", 200)
# so a record arriving without either was priced off a constant rather than
# reported as unvaluable. The failure mode is what made it survive: every record
# missing both produced the SAME plausible figure, so seven findings across four
# unrelated genes each reported $2,579 averted / 0.004 QALY / $100 to act, and
# no single number looked wrong enough to check. Two pages of one report then
# disagreed, and the consistency gate passed because each page was internally
# valid.
#
# It is also the mechanism by which the stated policy — a finding without a
# registry-backed pathway is reported without a value rather than assigned one —
# stopped holding. The default WAS the value.

def _rec(**kw):
    r = {"finding": "synthetic finding", "outcome_value": 10_000,
         "qaly_gain": 0.2, "prevalence": 0.10, "cost": 300,
         "confidence": "moderate"}
    r.update(kw)
    return r


def test_record_missing_prevalence_is_refused_not_defaulted():
    r = he.analyze_personal_economics({"findings_with_economics": [
        _rec(finding="no prevalence", prevalence=None)]})
    labels = [n["finding"] for n in r["not_monetized"]]
    assert "no prevalence" in labels, r["not_monetized"]
    assert not any(i.get("finding") == "no prevalence"
                   for i in r["items"]), \
        "a record without prevalence must not be priced"
    reason = next(n["reason"] for n in r["not_monetized"]
                  if n["finding"] == "no prevalence")
    assert "prevalence" in reason


def test_record_missing_cost_is_refused_not_defaulted():
    r = he.analyze_personal_economics({"findings_with_economics": [
        _rec(finding="no cost", cost=None)]})
    labels = [n["finding"] for n in r["not_monetized"]]
    assert "no cost" in labels, r["not_monetized"]
    reason = next(n["reason"] for n in r["not_monetized"]
                  if n["finding"] == "no cost")
    assert "cost" in reason


def test_incomplete_records_do_not_collapse_onto_one_shared_figure():
    """The observable symptom, asserted directly.

    Four unrelated findings, none carrying prevalence or cost. Previously they
    were all valued off the same two constants and emitted four identical
    figures. Now none of them is valued at all, so there is no shared figure to
    mistake for a result.
    """
    recs = [_rec(finding=f"gene{i} finding", prevalence=None, cost=None)
            for i in range(4)]
    r = he.analyze_personal_economics({"findings_with_economics": recs})
    assert r["n_not_monetized"] >= 4
    valued = [i for i in r["items"]
              if str(i.get("finding", "")).endswith("finding")]
    assert valued == [], f"none should be priced; got {valued}"
    assert r["n_items"] == 0 and r["total_avoided"] == 0


def test_complete_records_are_still_valued():
    # REGRESSION: the guard must reject incomplete records, not all records.
    r = he.analyze_personal_economics({"findings_with_economics": [
        _rec(finding="complete finding")]})
    assert not any(n["finding"] == "complete finding"
                   for n in r["not_monetized"])
    assert r["n_items"] == 1
    assert r["total_avoided"] > 0 and r["total_qaly"] > 0


def test_a_record_from_the_real_producer_is_not_called_incomplete():
    """Built by `_econ_record`, not by hand. That difference hid a defect.

    Every fixture in this file wrote `"cost": 300` directly, but `_econ_record`
    emits the cost of acting as `intervention_cost` and never as `cost`. The
    completeness gate asked for `cost`, so it was "missing" on every real
    record, and 28 fully-costed genomic findings were published as
    "Unvaluable — incomplete economics" citing an input none of them lacked.
    916 tests were green throughout, because the fixtures agreed with the bug.

    Asserted against the producer's own output so the two cannot drift again.
    """
    rec = he._econ_record(
        finding="BRCA1 pathogenic variant", clinical_benefit="Enhanced screening",
        cost=2_000.0, outcome_value=100_000.0, confidence="high",
        prevalence=0.001, qaly_gain=0.02, kind="clinvar", gene="BRCA1",
        condition="BreastOvarian")
    assert rec.get("cost") is None, (
        "if _econ_record starts emitting `cost`, the routing below changes "
        "meaning — update both together")
    assert rec["intervention_cost"] == 2_000.0

    r = he.analyze_personal_economics({"findings_with_economics": [rec]})
    rows = r.get("not_monetized") or []
    assert len(rows) == 1
    row = rows[0]
    assert row["finding"] == "BRCA1 pathogenic variant"
    # It is complete. Whatever reason is given, it must not claim otherwise.
    assert "incomplete" not in row["category"].lower(), row["category"]
    assert "without cost" not in row["reason"], row["reason"]
    assert "reached the valuation step without" not in row["reason"], row["reason"]
    assert row["indicative_cost"] == 2_000.0, (
        "the cost is known and must be shown, not reported as absent")


def test_an_empty_personal_view_does_not_claim_not_cost_effective():
    """Nothing evaluated is not the same finding as evaluated and rejected.

    On the 30x genome the personal view produced `n_items = 0` with
    every total at $0, and the verdict branch read `total_net <= 0` and
    reported "not cost-effective at this threshold" -- next to a reference
    case of $3,593. The zero came from measuring nothing, not from weighing
    the findings and finding them poor value.
    """
    from econ.health_economics import analyze_personal_economics
    r = analyze_personal_economics({}) or {}
    assert r.get("n_items") == 0
    v = str(r.get("verdict", ""))
    assert "not cost-effective" not in v.lower(), v
    assert "not evaluated" in v.lower(), v


def test_a_rapid_metabolizer_is_declined_from_every_projection(monkeypatch):
    """2026-09-26: CYP2C19 RM forms normal or increased active metabolite
    (CPIC 2022); the loss-of-function clopidogrel benefit is not its to carry,
    in the personal sheet or a cohort projection."""
    _credit_every_keyed_row(monkeypatch)
    prof = {"pgx_summary": {"CYP2C19": {"phenotype": "Rapid Metabolizer (RM)"}}}
    res = he.analyze_health_economics(prof, pd.DataFrame())
    (row,) = [f for f in res["findings_with_economics"] if f.get("gene") == "CYP2C19"]
    assert row["not_valued_reason"].startswith("Valued at zero")
    payer = he.scale_to_payer(res, member_population=100_000)
    assert not payer.get("per_finding")
