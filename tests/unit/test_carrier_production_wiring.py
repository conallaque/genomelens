# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The clinical-state layer is authoritative in production, not advisory.

Every test here drives the real `analyze_carriers` -> `analyze_health_economics`
path on synthetic genotypes. Nothing reads a personal genome.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ.health_economics import analyze_health_economics
from risk.carrier import CARRIER_VARIANTS, analyze_carriers
from risk.carrier_clinical import has_declaration


def _df(**genotypes) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(genotypes.values())},
                        index=list(genotypes.keys()))


def _pathogenic(rsid: str, copies: int = 2) -> str:
    """A synthetic genotype carrying `copies` of the row's pathogenic allele."""
    row = next(r for r in CARRIER_VARIANTS if r["rsid"] == rsid)
    alt = str(row["pathogenic_allele"])
    if len(alt) != 1:
        pytest.skip(f"{rsid} is an indel sentinel, not a single base")
    other = "ACGT".replace(alt.upper(), "")[0]
    return alt * 2 if copies == 2 else alt + other


def _carrier_econ(carrier_result, **kw):
    r = analyze_health_economics({}, None, carrier_result=carrier_result, **kw)
    return [f for f in r["findings_with_economics"]
            if f.get("category") == "Carrier Screening"]


# ── the layer is actually imported and used ────────────────────────────────
def test_production_path_imports_the_clinical_state_layer():
    import risk.carrier as carrier_mod
    src = open(carrier_mod.__file__).read()
    assert "carrier_clinical" in src, "carrier production path must import it"
    assert "_resolve_clinical_layer" in src
    assert "_resolve_compound_layer" in src


def test_no_declared_row_uses_the_legacy_fallback():
    """The legacy `dose == 1 -> carrier` path exists only for unmigrated rows.

    All 50 current rows are declared, so the fallback must be unreachable. If
    a row is added without a declaration this fails, which is the intent.
    """
    assert all(has_declaration(r) for r in CARRIER_VARIANTS), (
        "every carrier row needs a clinical-state declaration")
    res = analyze_carriers(_df(rs1800562="AA"))
    records = (res["tested"] + res["unresolved"] + res["untestable"])
    legacy = [r for r in records
              if r.get("clinical_state_basis") != "declared"]
    assert not legacy, f"{len(legacy)} row(s) fell back to the dose bucket"


def test_every_record_carries_the_canonical_contract():
    res = analyze_carriers(_df(rs1800562="AA", rs334=_pathogenic("rs334", 1)))
    for rec in res["affected"] + res["carriers"]:
        for field in ("clinical_state", "identity_status", "pathway_owner",
                      "parameter_fit", "actionability",
                      "canonical_variant_id", "canonical_benefit_id"):
            assert rec.get(field), f"{rec['rsid']} missing {field}"


# ── identity is the FIRST gate ─────────────────────────────────────────────
def test_identity_conflict_blocks_economics_before_actionability():
    """APOB R3500Q: visible, actionable, and not priced on the carrier route.

    Until the round-7 repair its stored allele was a sibling substitution and
    identity refused it (the synthetic ordering test below keeps that rule).
    With the plus-strand ALT restored identity is verified, and the carrier
    route still books nothing: the FH pathway owns the benefit.
    """
    res = analyze_carriers(_df(rs5742904=_pathogenic("rs5742904", 1)))
    recs = _carrier_econ(res)
    apob = [f for f in recs if f.get("gene") == "APOB"]
    assert apob, "APOB finding should still be visible"
    for f in apob:
        assert f["econ_status"] == "econ_duplicate_pathway"
        assert not f.get("econ_eligible")
        assert (f.get("outcome_value") or 0) == 0
        assert f["clinically_actionable"] is True, (
            "actionability is reported even when identity blocks value")


def test_identity_ordering_is_declared_not_incidental():
    from core.clinical_state import (Actionability, ClinicalState,
                                     ParameterFit, PathwayOwner)
    from econ.pathway import EconEligibility, EconStatus
    e = EconEligibility(
        "x", identity_status="identity_conflict",
        clinical_state=ClinicalState.DOMINANT_PATHOGENIC_HET,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
        owner=PathwayOwner.CARRIER, evaluating_route=PathwayOwner.CARRIER)
    assert e.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED


# ── the confirmed false positives are gone ─────────────────────────────────
@pytest.mark.parametrize("copies", [1, 2])
def test_ptpn22_produces_no_economic_value(copies):
    """$3,705 in both zygosities, identically. Neither may return."""
    res = analyze_carriers(_df(rs2476601=_pathogenic("rs2476601", copies)))
    for f in _carrier_econ(res):
        if f.get("gene") != "PTPN22":
            continue
        assert (f.get("outcome_value") or 0) == 0
        assert (f.get("qaly_gain") or 0) == 0
        assert f["econ_status"] != "econ_modeled"


def test_ptpn22_homozygosity_does_not_become_an_affected_state():
    res = analyze_carriers(_df(rs2476601=_pathogenic("rs2476601", 2)))
    recs = [r for r in res["affected"] + res["carriers"]
            if r["rsid"] == "rs2476601"]
    assert recs
    for r in recs:
        assert r["clinical_state"] == "susceptibility_allele"


@pytest.mark.parametrize("copies", [1, 2])
def test_chek2_i157t_produces_no_economic_value(copies):
    res = analyze_carriers(_df(rs17879961=_pathogenic("rs17879961", copies)))
    for f in _carrier_econ(res):
        if f.get("gene") != "CHEK2":
            continue
        # The stored allele was p.I157S until the round-7 repair and identity
        # refused it. Now identity is verified and the moderate-penetrance
        # adjudication refuses it.
        assert f["econ_status"] in ("econ_not_actionable",
                                    "econ_not_actionable_at_this_genotype")
        assert not f.get("econ_eligible")
        assert (f.get("outcome_value") or 0) == 0


def test_a_disease_association_alone_cannot_unlock_a_coi_anchor():
    """The registry loop must not re-anchor a refused finding."""
    res = analyze_carriers(_df(rs2476601=_pathogenic("rs2476601", 1)))
    for f in _carrier_econ(res):
        if not f.get("econ_eligible"):
            assert f.get("registry_basis") == "eligibility-refused"
            assert not f.get("coi_key"), (
                "a refused finding must not acquire a cost-of-illness anchor")


# ── VTE stays retired ──────────────────────────────────────────────────────
@pytest.mark.parametrize("rsid", ["rs6025", "rs1799963"])
@pytest.mark.parametrize("copies", [1, 2])
def test_vte_does_not_use_cad_mace_economics(rsid, copies):
    res = analyze_carriers(_df(**{rsid: _pathogenic(rsid, copies)}))
    for f in _carrier_econ(res):
        if f.get("gene") not in ("F5", "F2"):
            continue
        assert (f.get("outcome_value") or 0) == 0
        assert f.get("coi_key") in (None, "", False)
        assert f["econ_status"] in (
            "econ_identity_not_verified",
            "econ_not_actionable_at_this_genotype",
            "econ_unmodeled_pending_evidence")


# ── the HFE duplicate collapses to one benefit ─────────────────────────────
HFE_TITLE = "HFE C282Y Homozygous — Classical Hemochromatosis Risk"


def test_two_detection_routes_yield_one_benefit():
    """Same biological state, two detection routes, one economic benefit."""
    res = analyze_carriers(_df(rs1800562="AA"))
    inter = {"findings": [{"title": HFE_TITLE, "severity": "high"}]}
    r = analyze_health_economics({}, None, carrier_result=res,
                                 interactions_result=inter)
    hfe = [f for f in r["findings_with_economics"]
           if "c282y" in str(f.get("finding", "")).lower()]
    assert len(hfe) == 1, f"expected one benefit, got {len(hfe)}"
    assert sum(f.get("outcome_value") or 0 for f in hfe) == 0
    collapsed = hfe[0].get("duplicate_routes_collapsed") or []
    assert collapsed, "the collapsed route must stay visible for audit"


def test_deduplication_does_not_rely_on_display_text():
    """Renaming a display label must not change the economic result.

    The old key was derived from `finding`, so a rewording changed routing.
    """
    res = analyze_carriers(_df(rs1800562="AA"))
    base = _carrier_econ(res)
    ids = {f["canonical_benefit_id"] for f in base}
    statuses = {f["canonical_benefit_id"]: f["econ_status"] for f in base}

    for rec in res["affected"] + res["carriers"]:
        for entry in rec.get("clinical_contexts", []):
            entry["disease"] = "Totally Different Label " + entry["context_id"]
    renamed = _carrier_econ(res)
    assert {f["canonical_benefit_id"] for f in renamed} == ids
    assert {f["canonical_benefit_id"]: f["econ_status"]
            for f in renamed} == statuses


def test_hfe_generic_proxy_cannot_pass_the_parameter_gate():
    res = analyze_carriers(_df(rs1800562="AA"))
    hfe = [f for f in _carrier_econ(res) if f.get("gene") == "HFE"]
    assert hfe
    for f in hfe:
        if f.get("clinical_state") == "recessive_affected":
            assert f["parameter_fit"] == "disease_population_proxy"
            assert f["econ_status"] == "econ_needs_state_specific_pathway"
            assert (f.get("outcome_value") or 0) == 0
            assert f.get("curated_outcome_value"), (
                "the curated disease-cost parameter must be preserved")
            assert f["is_zero_estimate"] is False


# ── route ownership prevents a second benefit ──────────────────────────────
@pytest.mark.parametrize("rsid,gene", [
    ("rs5742904", "APOB"), ("rs80359550", "BRCA2"),
    ("rs63750449", "MLH1"), ("rs80357906", "BRCA1"),
    ("rs763035", "HLA-B*57:01 (proxy)"), ("rs1050828", "G6PD"),
    ("rs2187668", "HLA-DQA1"), ("rs7454108", "HLA-DQB1"),
    ("rs4349859", "HLA-B*27 region"),
])
def test_owned_pathways_get_no_carrier_economics(rsid, gene):
    row = next(r for r in CARRIER_VARIANTS if r["rsid"] == rsid)
    alt = str(row["pathogenic_allele"])
    if len(alt) != 1:
        pytest.skip("indel sentinel; detection is a separate question")
    res = analyze_carriers(_df(**{rsid: alt * 2}))
    for f in _carrier_econ(res):
        if f.get("gene") != gene:
            continue
        assert (f.get("outcome_value") or 0) == 0, (
            f"{gene} must not receive carrier-route value")
        assert f["econ_status"] != "econ_modeled"


# ── compound and X-linked resolution are production-reachable ──────────────
def test_compound_state_is_production_reachable():
    res = analyze_carriers(_df(rs334=_pathogenic("rs334", 1),
                               rs33930165=_pathogenic("rs33930165", 1)))
    assert res["n_compound_states"] == 1
    comp = res["compound_states"][0]
    assert comp["label"] == "HbSC disease"
    assert comp["gene"] == "HBB"
    marked = [r for r in res["carriers"] if r.get("superseded_by")]
    assert len(marked) == 2, "both contributing alleles must be superseded"


def test_single_carrier_is_not_a_compound_in_production():
    res = analyze_carriers(_df(rs113993960=_pathogenic("rs113993960", 1)))
    assert res["n_compound_states"] == 0


def test_compound_resolution_precedes_economic_eligibility():
    """Two carrier hits that are one condition must not each be valued."""
    res = analyze_carriers(_df(rs334=_pathogenic("rs334", 1),
                               rs33930165=_pathogenic("rs33930165", 1)))
    for f in _carrier_econ(res):
        if f.get("superseded_by"):
            assert (f.get("outcome_value") or 0) == 0
            assert f["econ_status"] == "econ_excluded_by_policy"


def test_x_linked_ploidy_is_respected_in_production():
    """A one-character genotype is a haploid call, not a parse failure."""
    res = analyze_carriers(_df(rs1050828=_pathogenic("rs1050828", 2)))
    g6pd = [r for r in res["affected"] + res["carriers"]
            if r["rsid"] == "rs1050828"]
    assert g6pd
    assert g6pd[0]["clinical_state"].startswith("x_linked")


def test_x_linked_without_sex_reports_the_missing_input():
    res = analyze_carriers(_df(rs1050828=_pathogenic("rs1050828", 1)))
    g6pd = [r for r in res["carriers"] if r["rsid"] == "rs1050828"]
    assert g6pd
    assert g6pd[0]["clinical_state"] == "uncertain"
    assert g6pd[0]["unmet_requirements"], "the missing input must be named"


# ── genotype state, not coi_key, decides ───────────────────────────────────
def test_same_disease_and_key_may_resolve_differently_by_state():
    """MEFV M694V het and hom share a disease and a table row, and must not
    share an economic verdict."""
    het = analyze_carriers(_df(rs61752717=_pathogenic("rs61752717", 1)))
    hom = analyze_carriers(_df(rs61752717=_pathogenic("rs61752717", 2)))
    h = [f for f in _carrier_econ(het) if f.get("gene") == "MEFV"][0]
    o = [f for f in _carrier_econ(hom) if f.get("gene") == "MEFV"][0]
    assert h["clinical_state"] != o["clinical_state"]
    assert h["actionability"] != o["actionability"]
    assert h["econ_status"] != o["econ_status"], (
        "a shared condition anchor must not make het and hom equivalent")
