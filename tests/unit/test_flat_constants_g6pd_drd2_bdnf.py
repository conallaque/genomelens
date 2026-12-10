# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DRD2_BDNF_G6PD_FLAT_CONSTANTS_UNADJUDICATED and FLAT_PER_CARRIER_CONSTANTS (2026-10-21).

The register said DRD2 ($18,000), BDNF ($10,000) and G6PD ($20,000) stayed
visible as UNRESOLVED expected cost offsets. Measured at 975f82b: DRD2 and
BDNF already reach the guideline no-change refusal (ISPG 2019); G6PD did not,
and reached the canonical ledger as an EXPECTED_COST_OFFSET of the raw $20,000
(and an NPV of $18,983) and the report as a 133:1 ROI. The producer now
refuses G6PD in the decision model's own words. No source was audited or
invented: the refusal restates `modeled_total.UNANCHORED_ACTIONABLE`.
Synthetic inputs only.
"""
from __future__ import annotations

import pytest

import econ.health_economics as he
from econ.monetization_state import State, classify_legacy
from econ.pathway import economic_refusal
from econ.qualified_surface import collect
from econ.result_qualification import ResultQualification as R

OFFSET_QS = ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND")


def _neuro():
    return {"available": True, "findings": [
        {"gene": "BDNF", "name": "Val66Met", "impact": "informative",
         "genotype": "TT", "phenotype": "x"},
        {"gene": "DRD2/ANKK1", "name": "Taq1A", "impact": "informative",
         "genotype": "TT", "phenotype": "x"}]}


def _metal(dose=1):
    return {"predictions": [{"econ_gene": "G6PD", "risk_allele_dose": dose,
                             "trait": "G6PD", "result": "carrier"}]}


def _row(econ, needle):
    (r,) = [f for f in econ["findings_with_economics"]
            if needle in f["finding"]]
    return r


def _offsets(econ, needle):
    return [x for x in collect(economics_result=econ).results
            if x.quantity in OFFSET_QS and needle in str(x.source_finding)]


# ── DRD2 and BDNF: refused through the guideline row, now pinned end to end ──

@pytest.fixture(scope="module")
def neuro_econ():
    return he.analyze_health_economics({}, None, neurochemistry_result=_neuro())


@pytest.mark.parametrize("needle,curated", [("BDNF", 10_000), ("DRD2", 18_000)])
def test_drd2_and_bdnf_are_refused_with_their_figure_kept(neuro_econ, needle, curated):
    r = _row(neuro_econ, needle)
    assert r["registry_basis"] == "guideline-no-change"
    assert "ISPG 2019" in economic_refusal(r)
    assert r["outcome_value"] == 0 and r["curated_outcome_value"] == curated
    got = _offsets(neuro_econ, needle)
    assert got and all(x.value is None and x.qualification.status is R.REFUSED
                       for x in got)


# ── G6PD: refused at the producer ────────────────────────────────────────────

@pytest.fixture(scope="module")
def g6pd_econ():
    return he.analyze_health_economics({}, None, metal_oxidative_result=_metal())


def test_g6pd_is_refused_at_the_producer_with_its_figure_kept(g6pd_econ):
    r = _row(g6pd_econ, "G6PD")
    assert economic_refusal(r) == he._g6pd_not_valued()
    assert "no economic evaluation" in economic_refusal(r)
    assert "flat constant" in economic_refusal(r)
    assert r["outcome_value"] in (None, 0) and r["qaly_gain"] in (None, 0.0)   # refused: no counted value (None since the zero-rows repair)
    assert r["curated_outcome_value"] == he.METAL_OXIDATIVE_ECONOMICS[
        "G6PD"]["outcome_value"]
    assert r["roi"] is None and r["npv_3year"] is None


def test_g6pd_no_longer_reaches_the_ledger_as_an_expected_offset(g6pd_econ):
    got = _offsets(g6pd_econ, "G6PD")
    assert len(got) == 2
    assert all(x.value is None and x.qualification.status is R.REFUSED
               and not x.headline_eligible for x in got)


def test_g6pd_is_not_in_the_cohort_projection(g6pd_econ):
    p = he.scale_to_payer(g6pd_econ, 100_000)
    assert (p.get("total_cost_averted") or 0) == 0


def test_the_personal_sheet_reports_it_as_a_policy_refusal_with_a_state(g6pd_econ):
    pe = he.analyze_personal_economics(g6pd_econ)
    (n,) = [n for n in pe["not_monetized"] if "G6PD" in n["finding"]]
    assert n["withheld_by_policy"] is True and n["indicative_cost"] is None
    assert classify_legacy(n) is State.ACTIONABLE_NO_ANCHOR
    assert not pe["items"]


def test_a_non_carrier_still_emits_nothing():
    econ = he.analyze_health_economics({}, None,
                                       metal_oxidative_result=_metal(dose=0))
    assert not [f for f in econ["findings_with_economics"] if "G6PD" in f["finding"]]


def test_the_refusal_text_is_read_from_the_decision_model():
    from econ.modeled_total import UNANCHORED_ACTIONABLE
    assert UNANCHORED_ACTIONABLE["G6PD"] in he._g6pd_not_valued()


def test_plant_the_g6pd_guard_is_not_vacuous(monkeypatch):
    """Without the refusal the same row publishes the raw constant."""
    monkeypatch.setattr(he, "_g6pd_not_valued", lambda: "")
    econ = he.analyze_health_economics({}, None, metal_oxidative_result=_metal())
    assert not economic_refusal(_row(econ, "G6PD"))
    vals = [x.value for x in _offsets(econ, "G6PD")]
    assert 20_000 in vals


# ── the inventory: no flat curated constant is left unrefused outside PGx ───

def _profile():
    from tools.econ_large_values import broad_profile
    p = broad_profile()
    p["metal_oxidative_result"] = {"predictions": [
        {"econ_gene": g, "risk_allele_dose": 1, "trait": g, "result": "carrier"}
        for g in he.METAL_OXIDATIVE_ECONOMICS]}
    p["neurochemistry_result"] = {"available": True, "findings": [
        {"gene": g, "name": "v", "impact": "informative", "genotype": "x",
         "phenotype": "y"} for g in he.NEUROCHEMISTRY_ECONOMICS]}
    p["addiction_result"] = {"available": True,
                             "composite": {"overall_tier": "High"},
                             "findings": [{"gene": "DRD2", "category": c}
                                          for c in he.ADDICTION_ECONOMICS]}
    p["gut_health_result"] = {"available": True, "findings": [
        {"gene": "HLA-DQ2.5", "trait": "celiac"}]}
    return p


def _unrefused_flat_rows():
    p = _profile()
    econ = he.analyze_health_economics(p.pop("findings"), None, **p)
    return [f["finding"] for f in econ["findings_with_economics"]
            if f.get("registry_basis") == "curated" and not economic_refusal(f)
            and f.get("kind") != "pgx"]


def test_no_flat_curated_constant_is_unrefused_outside_pharmacogenomics():
    """Over every producer that takes a module-shaped input (the harness
    profile plus the metal, neurochemistry, addiction and gut panels it omits),
    every row valued on its curated figure is a PGx chain row. The urologic
    table is left out on purpose: unreachable, pinned in tests/registry."""
    assert _unrefused_flat_rows() == []


def test_plant_the_inventory_names_the_row_it_would_miss(monkeypatch):
    monkeypatch.setattr(he, "_g6pd_not_valued", lambda: "")
    assert any("G6PD" in f for f in _unrefused_flat_rows())
