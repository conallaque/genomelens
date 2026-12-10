# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The modeled total of every finding (project decision, 2026-09-24).

Every finding is priced and reaches a headline; unsourced parameters use the
model default and say so; a measured null is priced at the measured result;
nothing is counted twice, nothing that belongs to another beneficiary enters
the person's figure, and no finding is given the generic anchor. The
qualified total is a different figure and is tested elsewhere.

Synthetic inputs only.
"""
from __future__ import annotations

import pytest

from econ import currency as cx
from econ import modeled_total as MT
from econ import params as ep
from econ.value_of_information import _evidence_haircut

# The threshold and the price year are read from the registry (decision D-038: one price year, 2026), never typed.
WTP = float(ep.value("wtp_per_qaly"))


def _f(year: int) -> float:
    """Restating factor from `year` dollars to the price year, built straight from the one CPI series in the data file (not
    through `MT.price_factor`, so the test stays an independent formula)."""
    cpi = cx.cpi_medical_care()
    return cpi[ep.price_year()] / cpi[year]


def _coi(label, gene, coi_key, *, inert=False, condition="", status="",
         state="", p=0.2, rrr=0.3, qaly=0.5, qaly_explicit=True,
         pen="model_default_uncited_assumption",
         eff="model_default_no_measured_effect"):
    return {"kind": "coi", "label": label, "gene": gene, "coi_key": coi_key,
            "condition": condition or coi_key, "econ_inert": inert,
            "econ_status": status, "clinical_state": state,
            "p_event": p, "rrr": rrr, "qaly": 0.0 if inert else qaly,
            "qaly_explicit": qaly_explicit, "intervention": 500.0,
            "haircut": 0.0 if inert else 1.0, "confidence": "moderate",
            "source_category": "Genotype", "penetrance_basis": pen,
            "rrr_basis": eff}


def _pgx(label, gene, drug, *, effect="RANDOMISED_CONCURRENT",
         params="COST_AND_UTILITY_SOURCED", basis="curated",
         phenotype="Intermediate Metabolizer (IM)"):
    # production rows always name the phenotype (the per-gene allowlist
    # fails closed without it, in every pricer since 2026-09-26)
    return {"kind": "pgx", "finding": label, "gene": gene, "drug": drug,
            "phenotype": phenotype,
            "registry_basis": basis, "cea_effect_status": effect,
            "cea_parameter_status": params,
            "canonical_benefit_id": f"benefit:pgx:{drug}"}


PGX_TABLE = {"CYP2C19": {"p_rx": 0.10, "p_adr": 0.20, "rrr": 0.34,
                         "adr_cost": 30_000, "qaly_gain": 0.35},
             "CYP3A5": {"p_rx": 0.02, "p_adr": 0.30, "rrr": 0.50,
                        "adr_cost": 20_000, "qaly_gain": 0.20}}


def _build(disease_rows, fwe_rows=(), test_cost=599.0):
    return MT.build(disease_rows=list(disease_rows), fwe_rows=list(fwe_rows),
                    pgx_table=PGX_TABLE, evidence_haircut=_evidence_haircut,
                    wtp=WTP, test_cost=test_cost)


APOE = _coi("APOE e4 carrier", "APOE", "Alzheimer", pen="gene_specific",
            eff="condition_trial")
CELIAC = _coi("Celiac-permissive HLA haplotype", "HLA-DQA1/HLA-DQB1", "Celiac")


def _labels(rows):
    return {r["label"]: r["reason"] for r in rows}


def test_a_typed_duplicate_is_excluded():
    dup = _coi("Celiac carrier row", "HLA-DQB1", "Pathogenic", inert=True,
               condition="Celiac Disease Susceptibility",
               status="econ_duplicate_pathway")
    inc, exc = MT.classify_disease_rows([CELIAC, dup])
    assert _labels(exc)["Celiac carrier row"] == MT.EXCL_DUPLICATE
    assert [r["label"] for r in inc] == [CELIAC["label"]]


def test_the_same_biology_on_a_second_row_is_a_duplicate():
    """An HLA-DQ2/DQ8 carrier row is the celiac haplotype reached twice."""
    again = _coi("HLA-DQ2/DQ8 carrier", "HLA-DQA1", "Pathogenic", inert=True,
                 condition="Celiac Disease Susceptibility",
                 status="econ_identity_not_verified",
                 state="susceptibility_allele")
    _, exc = MT.classify_disease_rows([CELIAC, again])
    assert _labels(exc)["HLA-DQ2/DQ8 carrier"] == MT.EXCL_DUPLICATE


def test_a_recessive_carrier_belongs_to_another_beneficiary():
    carrier = _coi("Sickle cell carrier", "HBB", "Pathogenic", inert=True,
                   state="recessive_carrier", status="econ_not_actionable")
    _, exc = MT.classify_disease_rows([carrier])
    assert _labels(exc)["Sickle cell carrier"] == MT.EXCL_OTHER_BENEFICIARY


def test_a_modifier_allele_carries_no_value_of_its_own():
    mod = _coi("HFE mild", "HFE", "Pathogenic", inert=True,
               state="modifier_allele")
    _, exc = MT.classify_disease_rows([mod])
    assert _labels(exc)["HFE mild"] == MT.EXCL_MODIFIER


def test_no_finding_is_given_the_generic_anchor():
    """The generic 'Pathogenic' cost of illness priced eleven unrelated
    findings at one identical value; a finding without its own disease model
    waits for a reviewed anchor instead."""
    orphan = _coi("PTPN22 carrier", "PTPN22", "Pathogenic", inert=True,
                  state="susceptibility_allele",
                  status="econ_identity_not_verified")
    priced_generic = _coi("Unanchored priced row", "XYZ1", "Pathogenic")
    inc, exc = MT.classify_disease_rows([orphan, priced_generic])
    assert not inc
    reasons = _labels(exc)
    # nothing is priced off the generic anchor; a gene a guideline covers
    # (PTPN22: USPSTF, PMID 25798805) says so, and only an uncovered gene
    # waits for a model (2026-09-27)
    assert reasons["Unanchored priced row"] == MT.EXCL_NO_MODEL
    assert reasons["PTPN22 carrier"].startswith("Valued at zero")
    assert "PMID 25798805" in reasons["PTPN22 carrier"]


def test_a_non_apoe_alzheimer_allele_is_priced_at_no_change_in_care():
    """ACMG/NSGC 2011: susceptibility testing is not clinically recommended,
    a sourced no-change that replaced the TREM2 model-default anchor."""
    trem2 = _coi("LOAD susceptibility", "TREM2", "Pathogenic", inert=True,
                 condition="Late-Onset Alzheimer's Disease (susceptibility)",
                 state="susceptibility_allele",
                 status="econ_no_actionable_pathway")
    out = _build([trem2])
    (row,) = out["no_change_in_care"]
    assert row["gene"] == "TREM2" and "PMID 21577118" in row["sources"]


def test_wellness_trait_nulls_are_priced_at_the_measured_result():
    b12 = dict(_coi("Vitamin B12 Status", "", "CAD", inert=True),
               economic_pathway_id="wellness_trait:nutrition")
    vd = dict(_coi("Vitamin D Synthesis Efficiency", "", "CAD", inert=True),
              economic_pathway_id="wellness_trait:nutrition")
    out = _build([b12, vd])
    nulls = {d["decision"]: d for d in out["decisions"]}
    assert set(nulls) == {"wellness_b12", "wellness_vitamin_d"}
    assert all(d["basis"] == MT.BASIS_MEASURED_NULL and d["nmb"] == 0.0
               for d in nulls.values())
    assert not out["conditions"]     # never priced on the CAD anchor


def test_a_measured_null_is_priced_at_the_measured_result():
    """No benefit, the cost of acting: never a positive default. The effect
    carries the trial's citation; the value still rests on the table's
    uncited exposure, so it is labeled a default rather than a sourced null."""
    pgx, _ = MT.drug_response_rows(
        [_pgx("CYP3A5 intermediate expressor (tacrolimus)", "CYP3A5", "tacrolimus",
              effect="MEASURED_NULL")], PGX_TABLE, wtp=WTP, horizon=10.0,
        rate=0.03, mcf=0.6, cost_per_exposure=100.0)
    (row,) = pgx
    # a NON-expressor starts at the standard dose (CPIC tacrolimus): no
    # decision changes, so it is a zero decision delta, not the trial's null
    nonx, exc = MT.drug_response_rows(
        [_pgx("CYP3A5 non-expressor (PM) (tacrolimus)", "CYP3A5", "tacrolimus",
              effect="MEASURED_NULL")], PGX_TABLE, wtp=WTP, horizon=10.0,
        rate=0.03, mcf=0.6, cost_per_exposure=100.0)
    assert not nonx and exc[0]["method"] == "ZERO_DECISION_DELTA"
    assert row["qaly_gained"] == 0 and row["cost_averted"] == 0
    assert row["nmb"] == pytest.approx(-100.0 * 0.02)
    effect = next(i for i in row["inputs"] if "measured null" in i["name"])
    assert effect["value"] == 0.0 and effect["citation"] == "PMID 26714287"
    assert row["basis"] == MT.BASIS_DEFAULT      # P(prescribed) is uncited


def test_each_drug_is_counted_once_and_panel_duplicates_are_dropped():
    rows = [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel"),
            _pgx("CYP2C19 IM (clopidogrel), second route", "CYP2C19",
                 "clopidogrel"),
            _pgx("CYP2C19 top-drug (amitriptyline)", "CYP2C19", "",
                 basis="hypothetical")]
    pgx, exc = MT.drug_response_rows(rows, PGX_TABLE, wtp=WTP,
                                     horizon=10.0, rate=0.03, mcf=0.6,
                                     cost_per_exposure=100.0)
    assert len(pgx) == 1
    assert sorted(e["reason"] for e in exc) == sorted(
        [MT.EXCL_DUPLICATE, MT.EXCL_SUPPRESSED])


def test_the_total_reconciles_to_its_published_rows():
    out = _build([APOE, CELIAC],
                 [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel")])
    rows = (sum(c["nmb"] for c in out["conditions"])
            + sum(p["nmb"] for p in out["drug_response"])
            + sum(d["nmb"] for d in out["decisions"]) - out["test_cost_charged"])
    # per-condition rows are whole dollars; one dollar of slack per row
    assert abs(out["nmb"] - rows) <= len(out["conditions"]) + 0.01


def test_the_sunk_test_is_not_charged_and_the_net_figure_sits_beside():
    """Owner, 2026-09-25: a genome already sequenced has paid for the test,
    so the evidence-supported value does not charge it (the price is sunk: it
    does not change whether acting on a finding is worth it). The figure net
    of the test is kept beside as a RETROSPECTIVE figure on this genome's
    observed findings -- here none, so it is the price with a minus sign --
    and never as the expected value for someone deciding whether to be
    sequenced (wording corrected 2026-10-08; see `value_net_of_test_basis`)."""
    out = _build([], [])
    assert out["sequencing_sunk"] and out["test_cost_charged"] == 0.0
    assert out["nmb"] == pytest.approx(0.0)
    assert out["evidence_supported_value"] == pytest.approx(0.0)
    assert out["value_net_of_test"] == pytest.approx(-599.0)
    assert not out["available"]


def test_with_the_test_not_sunk_it_is_charged_once_even_with_no_finding():
    out = MT.build(disease_rows=[], fwe_rows=[], pgx_table=PGX_TABLE,
                   evidence_haircut=_evidence_haircut, wtp=WTP,
                   test_cost=599.0, sequencing_sunk=False)
    assert out["nmb"] == pytest.approx(-599.0)
    assert out["evidence_supported_value"] == pytest.approx(-599.0)
    assert out["value_net_of_test"] == pytest.approx(-599.0)


def test_the_net_figure_is_the_evidence_value_less_the_test_once():
    out = _build([APOE, CELIAC],
                 [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel")])
    assert out["value_net_of_test"] == pytest.approx(
        out["evidence_supported_value"] - 599.0, abs=0.01)


def test_the_default_share_is_the_difference_it_claims_to_be():
    out = _build([APOE, CELIAC],
                 [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel")])
    assert out["nmb_on_sourced_parameters_only"] + \
        out["nmb_resting_on_defaults"] == pytest.approx(out["nmb"], abs=0.02)
    assert out["nmb_resting_on_defaults"] != 0     # CELIAC rests on defaults


def test_every_published_value_carries_its_basis():
    out = _build([APOE, CELIAC],
                 [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel")])
    allowed = set(MT.BASES)
    for c in out["conditions"]:
        assert c["basis"] in allowed
        for f in c["findings"]:
            assert f["basis"] in allowed
    for p in out["drug_response"]:
        assert p["basis"] in allowed


def test_another_beneficiarys_value_never_enters_the_personal_total():
    carrier = _coi("Gaucher carrier", "GBA", "Pathogenic", inert=True,
                   state="recessive_carrier")
    with_carrier = _build([APOE, carrier])
    without = _build([APOE])
    assert with_carrier["nmb"] == without["nmb"]
    assert any(e["reason"] == MT.EXCL_OTHER_BENEFICIARY
               for e in with_carrier["excluded"])


def test_the_modeled_total_is_never_called_qualified():
    assert _build([APOE])["qualification"] == "modeled, unresolved"


# ── decisions and guideline no-change (verified 2026-09-24) ──────────────

def _pgx_row(gene, drug, label=None, phenotype="Intermediate Metabolizer"):
    # Real producer rows name the phenotype; the carrier-share decisions
    # fail closed without it (audit round 2, 2026-09-26).
    return {"kind": "pgx", "finding": label or f"{gene} {phenotype} ({drug})",
            "gene": gene, "phenotype": phenotype,
            "drug": drug, "registry_basis": "curated",
            "cea_effect_status": "RANDOMISED_CONCURRENT",
            "cea_parameter_status": "COST_AND_UTILITY_SOURCED",
            "canonical_benefit_id": f"benefit:pgx:{drug}"}


def test_a_gene_with_two_decisions_prices_both_once(monkeypatch):
    """CYP2C19 changes antidepressant selection AND antiplatelet therapy after
    a stent; each is priced by its own decision, and the curated drug-table
    row for clopidogrel is not priced a second time."""
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    out = _build([], [_pgx_row("CYP2C19", "clopidogrel")])
    assert out["drug_response"] == []
    # the two antidepressant models are models of ONE strategy: one selected,
    # the other an alternative, never both counted (review 2026-09-28)
    assert [d["decision"] for d in out["decisions"]] == [
        "antidepressant_long_horizon",
        "clopidogrel", "clopidogrel_after_10y",
        # the second clopidogrel decision, after a minor stroke or TIA
        # (research/stroke_route_pricing.md, 2026-09-26)
        "clopidogrel_stroke", "clopidogrel_stroke_after_10y"]
    assert any(e["reason"] == MT.EXCL_BY_DECISION for e in out["excluded"])


def test_the_antidepressant_decision_is_counted_once_per_genome(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    out = _build([], [_pgx_row("CYP2C19", "clopidogrel"),
                      _pgx_row("CYP2D6", "codeine", phenotype="Poor Metabolizer (PM)")])
    keys = [d["decision"] for d in out["decisions"]]
    # one antidepressant decision counted, whichever model is selected
    assert sum(1 for k in keys if k.startswith("antidepressant")) == 1
    assert "opioid_analgesia" in keys


def test_a_measured_null_decision_carries_no_benefit():
    out = _build([], [_pgx_row("CYP2D6", "codeine", phenotype="Poor Metabolizer (PM)")])
    (op,) = [d for d in out["decisions"] if d["decision"] == "opioid_analgesia"]
    assert op["basis"] == MT.BASIS_MEASURED_NULL
    assert op["nmb"] == 0.0       # no benefit, and a generic switch costs nothing


def test_a_null_with_no_sourced_exposure_is_priced_at_zero_not_refused():
    out = _build([], [_pgx_row("CYP3A5", "tacrolimus")])
    (tac,) = out["decisions"]
    assert tac["basis"] == MT.BASIS_MEASURED_NULL and tac["nmb"] == 0.0
    assert tac["exposure"] is None


def test_the_antidepressant_transfer_arithmetic(monkeypatch):
    """The QALY transfers; the Canadian payer saving does not (Phase 8), so
    the value is the QALY term only. With no observed age the value today
    is modeled; with an age inside the source's 40-64 it is derived."""
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    d = MT.DECISIONS["antidepressant_selection"]
    p = MT._over_horizon(0.033, 4.0, 10.0)
    disc = 1.0 / 1.03 ** 5.0
    # the trial-supported part (PREPARE psychiatry, 0.935 vs 0.925 QALYs)
    want = p * ((0.935 - 0.925) * WTP) * disc
    kw = dict(disease_rows=[], fwe_rows=[_pgx_row("CYP2C19", "clopidogrel")],
              pgx_table=PGX_TABLE, evidence_haircut=_evidence_haircut,
              wtp=WTP, test_cost=599.0)
    (ad,) = [x for x in MT.build(**kw, age=50).get("alternatives") or () if x.get("decision") == d.key]
    assert ad["nmb"] == pytest.approx(want, abs=0.01)
    # audit M5 (2026-09-26): the Greek PREPARE arm was allocated sequentially
    # and scored on a visual analogue scale, so even this part is modeled
    assert ad["status"] == MT.STATUS_MODELLED
    (an,) = [x for x in MT.build(**kw).get("alternatives") or () if x.get("decision") == d.key]
    assert an["status"] == MT.STATUS_MODELLED
    assert "age not observed" in {i["name"] for i in an["inputs"]}
    # ONE STRATEGY, TWO MODELS (review 2026-09-28): the 20-year model is the
    # selected model at its full 0.381 QALY; PREPARE is an alternative model,
    # shown, never added (it was a "trial-supported window" of one value)
    out50 = MT.build(**kw, age=50)
    (lh,) = [x for x in out50["decisions"] if x["decision"] == "antidepressant_long_horizon"]
    assert lh["status"] == MT.STATUS_MODELLED
    assert lh["nmb"] == pytest.approx(p * (0.381 * WTP) * disc, abs=0.02)      # 0.381 QALY x threshold (was the literal 38,100 at $100,000)
    assert any(a.get("decision") == d.key for a in out50.get("alternatives") or ())

def test_a_guideline_no_change_finding_is_priced_at_zero():
    chek2 = _coi("CHEK2 I157T carrier", "CHEK2", "Pathogenic", inert=True,
                 state="dominant_risk_het", status="econ_identity_not_verified")
    out = _build([chek2])
    (row,) = out["no_change_in_care"]
    assert row["gene"] == "CHEK2" and row["nmb"] == 0.0
    assert row["basis"] == MT.BASIS_NO_CHANGE and row["sources"]
    assert not any(e["label"] == "CHEK2 I157T carrier"
                   and e["reason"] == MT.EXCL_NO_MODEL for e in out["excluded"])


def test_every_decision_value_carries_a_basis():
    out = _build([], [_pgx_row("CYP2D6", "codeine"),
                      _pgx_row("CYP3A5", "tacrolimus")])
    assert all(d["basis"] in MT.BASES for d in out["decisions"])


def test_one_gene_two_findings_the_typed_state_decides():
    """GBA as a recessive Gaucher carrier belongs to another beneficiary even
    though GBA as a Parkinson's susceptibility allele is a no-change."""
    gaucher = _coi("Gaucher carrier", "GBA", "Pathogenic", inert=True,
                   state="recessive_carrier")
    pd = _coi("GBA Parkinson's susceptibility", "GBA", "Pathogenic",
              inert=True, state="susceptibility_allele",
              condition="Parkinson's Disease (GBA susceptibility)")
    out = _build([gaucher, pd])
    reasons = {e["label"]: e["reason"] for e in out["excluded"]}
    assert reasons["Gaucher carrier"] == MT.EXCL_OTHER_BENEFICIARY
    assert [r["gene"] for r in out["no_change_in_care"]] == ["GBA"]


# ── the source ledger (2026-09-24) ───────────────────────────────────────
# A pool was labeled sourced because two of its fields said "gene specific"
# while the gene anchor itself read "UNSOURCED penetrance". The label is now
# the weakest of every number the row rests on.

# A gene that still pools (MSH6 and PMS2 have no per-carrier value of their
# own: the Lynch value pools four genes and overstates these two).
LDLR = _coi("MSH6 Lynch syndrome variant", "MSH6", "Colorectal", p=0.5,
            rrr=0.5, qaly=2.5, pen="gene_specific", eff="gene_specific")


def _all_rows(out):
    return (list(out["conditions"]) + list(out["drug_response"])
            + list(out["decisions"]) + list(out["no_change_in_care"]))


def _pool_only(monkeypatch):
    """The pool machinery under test, without the PMS2/MSH6 lifetime carrier
    rows that now price those genes' colorectal findings (2026-09-26)."""
    monkeypatch.setattr(MT, "CARRIER_VALUES", tuple(
        cv for cv in MT.CARRIER_VALUES
        if not cv.key.startswith(("carrier_lynch_msh6_", "carrier_lynch_pms2_", "carrier_lynch_engine_msh6_", "carrier_lynch_engine_pms2_"))))
    import econ.pool_inputs as PI
    monkeypatch.setattr(PI, "NATURAL_HISTORY_OWNED", {
        k: v for k, v in PI.NATURAL_HISTORY_OWNED.items() if k not in PI._LYNCH_OWNED})


def test_an_unverified_anchor_field_makes_its_pool_a_default(monkeypatch):
    _pool_only(monkeypatch)
    # an observed age: without one a gene's lifetime risk is refused
    # (round 8, one refuse-or-price rule)
    out = MT.build(disease_rows=[LDLR], fwe_rows=[], pgx_table=PGX_TABLE,
                   evidence_haircut=_evidence_haircut, wtp=WTP,
                   test_cost=599.0, age=45)
    (cad,) = out["conditions"]
    assert cad["basis"] == MT.BASIS_DEFAULT
    refs = {i["ref"] for i in cad["inputs"] if i["tier"] == MT.TIER_ASSUMPTION}
    assert "gene anchor MSH6 penetrance" in refs
    assert out["nmb_on_sourced_parameters_only"] == pytest.approx(0.0)


def test_a_row_is_cited_only_when_every_input_is(monkeypatch):
    """Verify the anchor fields and the row's cost of acting, and the pool is
    derived from published estimates; leave one out and it is a default."""
    _pool_only(monkeypatch)
    fields = {("MSH6", "penetrance"): ("published", "PMID 1"),
              ("MSH6", "rrr"): ("published", "PMID 2"),
              ("MSH6", "cost"): ("derived", "PMID 3")}
    monkeypatch.setattr(MT, "VERIFIED_ANCHOR_FIELDS", fields)
    row = dict(LDLR, intervention_basis="gene_specific")
    # the anchor cost path: the in-window schedule cost is an assumption
    # until its schedule is verified (round 8, T), which is not under test
    import econ.pool_inputs as PI
    monkeypatch.setattr(PI, "window_cost", lambda *a, **k: (None, "off"))
    # audit round 5: a lifetime penetrance is converted to the horizon only
    # from an observed age; without one the pool carries that gap
    def _aged(rows):
        return MT.build(disease_rows=rows, fwe_rows=[], pgx_table=PGX_TABLE,
                        evidence_haircut=_evidence_haircut, wtp=WTP,
                        test_cost=599.0, age=40)
    (cad,) = _aged([row])["conditions"]
    assert cad["basis"] == MT.BASIS_DERIVED, [
        i for i in cad["inputs"] if i["tier"] == MT.TIER_ASSUMPTION]
    monkeypatch.setattr(MT, "VERIFIED_ANCHOR_FIELDS",
                        {k: v for k, v in fields.items() if k[1] != "rrr"})
    (cad,) = _aged([row])["conditions"]
    assert cad["basis"] == MT.BASIS_DEFAULT


def test_no_row_labeled_cited_rests_on_an_assumption():
    out = _build([APOE, CELIAC, LDLR],
                 [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel"),
                  _pgx_row("CYP2D6", "codeine")])
    for r in _all_rows(out):
        tiers = {i["tier"] for i in r["inputs"]}
        assert r["inputs"], r                          # anti-vacuity
        assert (r["basis"] == MT.BASIS_DEFAULT) == (MT.TIER_ASSUMPTION in tiers), r


def test_an_input_is_cited_exactly_when_it_is_not_an_assumption():
    out = _build([APOE, CELIAC, LDLR],
                 [_pgx("CYP2C19 IM (clopidogrel)", "CYP2C19", "clopidogrel"),
                  _pgx_row("CYP2D6", "codeine")])
    ins = [i for r in _all_rows(out) for i in r["inputs"]] + out["structure"]
    for i in ins:
        assert bool(i["citation"]) == (i["tier"] != MT.TIER_ASSUMPTION), i
    listed = {(u["name"], u["ref"]) for u in out["uncited_inputs"]}
    assert listed == {(i["name"], i["ref"]) for r in _all_rows(out)
                      for i in r["inputs"] if i["tier"] == MT.TIER_ASSUMPTION}


def test_two_findings_for_one_disease_take_one_actions_effect_once(monkeypatch):
    """No uncited pooling weight or cap: the pool takes its strongest single
    effect, as the engine already charges one course of action's cost."""
    _pool_only(monkeypatch)
    # anchor costs, so the two rows' cost of acting is comparable; the
    # in-window schedules differ by gene and are not what is under test
    import econ.pool_inputs as PI
    monkeypatch.setattr(PI, "window_cost", lambda *a, **k: (None, "off"))
    apob = _coi("PMS2 Lynch syndrome variant", "PMS2", "Colorectal", p=0.4,
                rrr=0.45, qaly=2.5, pen="gene_specific", eff="gene_specific")
    def _b(rows):
        return MT.build(disease_rows=rows, fwe_rows=[], pgx_table=PGX_TABLE,
                        evidence_haircut=_evidence_haircut, wtp=WTP,
                        test_cost=599.0, age=45)
    (one,) = _b([LDLR])["conditions"]
    (two,) = _b([LDLR, apob])["conditions"]
    assert two["nmb"] == one["nmb"]            # LDLR's effect and risk dominate
    refs = {i["ref"] for i in two["inputs"]}
    assert not refs & {"correlated_signal_penalty", "max_combined_rrr"}


def test_the_cited_share_is_the_sum_of_the_fully_cited_rows():
    out = _build([APOE, CELIAC],
                 [_pgx_row("CYP2C19", "clopidogrel"),
                  _pgx_row("CYP2D6", "codeine")])
    want = -out["test_cost_charged"] + sum(r["nmb"] for r in _all_rows(out)
                                   if r["basis"] != MT.BASIS_DEFAULT)
    assert out["nmb_on_sourced_parameters_only"] == pytest.approx(want, abs=0.01)


def test_decision_values_are_the_arithmetic_of_their_cited_inputs():
    d = MT.DECISIONS["antidepressant_selection"]
    v = {i.name: i.value for i in d.inputs + d.exposure_inputs}
    assert d.exposure_window[0] == v["P(citalopram started), 4 years"]
    assert d.dqaly == pytest.approx(v["QALYs, PGx-guided (major depressive "
                                      "disorder)"] - v["QALYs, control"])
    lh = MT.DECISIONS["antidepressant_long_horizon"]
    w = {i.name: i.value for i in lh.inputs}
    # the 20-year model's own value, whole (not less another model's arm)
    assert lh.dqaly == pytest.approx(w["QALYs gained per guided patient (Canadian model)"])
    assert d.dcost_usd == 0.0          # the CA$ saving is not counted
    c = MT.PRS_DECISIONS["Coronary Artery Disease"]
    w = {i.name: i.value for i in c.inputs}
    top = w["in-band top-fifth adults without a statin"]
    band_share = top / w["in-band adults"]
    all_share = top / w["primary-prevention adults"]
    per = all_share / band_share / w["share of adults in the top fifth of the score"]
    # audit M4 (2026-09-26): only MI-GENES's increase in statin starts is
    # credited, 39% vs 22%
    inc = (w["statins started after disclosing a genetic risk score "
             "(vs 22% with a conventional score)"]
           - w["statins started with a conventional risk score"])
    assert c.dqaly == pytest.approx(w["QALYs gained per in-band adult, 10 years"] * per * inc)
    assert c.dcost_usd == pytest.approx(-w["cost saved per in-band adult, 2019 USD"] * per * inc)


def test_model_structure_is_stated_once_with_its_tiers():
    out = _build([APOE])
    refs = [i["ref"] for i in out["structure"]]
    assert refs == ["horizon_years_personal", "discount_rate", "wtp_per_qaly",
                    "marginal_cost_fraction", "cost_wgs"]
    for r in _all_rows(out):
        assert not {i["ref"] for i in r["inputs"]} & set(refs), r


# ── two numbers per decision (2026-09-24) ───────────────────────────────

def test_a_decision_states_its_value_if_it_comes_up_and_today():
    """Limdi 2020 Tables 1 and 3: +0.011 QALY for $352 per patient with the
    test sunk (2016 USD, restated to 2019), carried by the 32% who are
    carriers; the total carries the carrier's value times the chance of a
    stent, discounted to mid-horizon."""
    out = _build([], [_pgx_row("CYP2C19", "clopidogrel")])
    (c,) = [d for d in out["decisions"] if d["decision"] == "clopidogrel"]
    f = _f(2016)
    per = (((6493 - 6047) / 42_365) * WTP - ((6493 - 94) - 6047) * f) / (640_976 / 2_000_000)
    assert c["value_if_exposed"] == pytest.approx(per, abs=0.01)
    assert c["if_exposed_status"] == MT.STATUS_DERIVED
    # the next 10 years from the sourced routes (heart attack x stent by age
    # x clopidogrel share): no age observed, so modeled; the years after
    # hold the shares for life, a separate research row
    assert c["horizon"] == "the next 10 years" and c["nmb"] > 0
    (after,) = [d for d in out["decisions"]
                if d["decision"] == "clopidogrel_after_10y"]
    assert after["status"] == MT.STATUS_MODELLED
    assert c["status"] == MT.STATUS_MODELLED      # age not observed

def test_the_per_patient_value_is_cited_even_when_the_exposure_is_not(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    out = _build([], [_pgx_row("CYP2C19", "clopidogrel"),
                      _pgx_row("CYP2C9", "warfarin"),
                      _pgx_row("VKORC1", "warfarin")])
    by = {d["decision"]: d for d in out["decisions"]}
    assert by["clopidogrel"]["if_exposed_basis"] == MT.BASIS_DERIVED
    # warfarin: the test price inside Meckley's figure is assumed (sunk here)
    assert by["warfarin"]["if_exposed_status"] == MT.STATUS_MODELLED
    for k in ("clopidogrel", "warfarin"):
        assert by[k]["basis"] == MT.BASIS_DEFAULT      # assumed drug shares


def test_warfarin_is_one_decision_for_all_its_genes(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    out = _build([], [_pgx_row("CYP2C9", "warfarin"),
                      _pgx_row("VKORC1", "warfarin", label="VKORC1 (warfarin)")])
    keys = [d["decision"] for d in out["decisions"]]
    assert keys.count("warfarin") == 1 and out["drug_response"] == []


def test_a_measured_null_drug_decision_is_zero_with_its_trial():
    out = _build([], [_pgx_row("CYP3A5", "tacrolimus", phenotype="Intermediate expressor (IM)")])
    (s,) = [d for d in out["decisions"] if d["decision"] == "tacrolimus"]
    assert s["nmb"] == 0.0 and s["basis"] == MT.BASIS_MEASURED_NULL
    assert "PMID 26714287" in s["sources"]


def test_an_itt_null_over_mostly_non_carriers_is_not_a_carrier_null():
    """I-PICC (review 2026-09-28) tested LDL-C non-inferiority across all
    randomized patients, most of them non-carriers: not a measured null for a
    SLCO1B1 carrier (the TOPIC rule). Actionable, unquantified, never $0."""
    out = _build([], [_pgx_row("SLCO1B1", "simvastatin")])
    assert not any(d["decision"] == "statin_slco1b1" for d in out["decisions"])
    (e,) = [x for x in out["excluded"] if x.get("method") == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"
            and "SLCO1B1" in (x.get("genes") or ())]
    assert "PMID 33270123" in e["reason"] and "not a measured null for a carrier" in e["reason"]


def test_a_polygenic_panel_without_decision_evidence_shows_as_expected():
    """Owner, 2026-09-24: out of the QUALIFIED total, but every calculated
    number shows. A panel with no trial showing the score changes care is
    priced from its nearest published model and labeled expected."""
    rows = [{"kind": "prs", "prs_percentile": 95.0, "condition": c, "finding": f"Elevated {c} polygenic risk",
             "category": "Polygenic Risk"}
            for c in ("Type 2 Diabetes", "Breast Cancer", "Coronary Artery Disease")]
    out = MT.build(disease_rows=[], fwe_rows=rows, pgx_table=PGX_TABLE,
                   evidence_haircut=_evidence_haircut, wtp=WTP,
                   test_cost=599.0, sex="female", age=55)
    by = {d["decision"]: d for d in out["decisions"]}
    # 2026-09-26 gate: without measured lipids and blood pressure the CAD
    # value is the expectation over risk bands (transferred shares): research,
    # with the in-band value shown as context-conditional
    assert by["prs_cad_statin"]["status"] == MT.STATUS_MODELLED
    assert any(c["decision"] == "prs_cad_statin" for c in out["conditional"])
    t2d = by["prs_t2d_prs"]
    assert t2d["status"] == MT.STATUS_EXPECTED and t2d["nmb"] == 2101.0
    assert by["prs_breast_prs"]["nmb"] == 902.0
    assert out["research_value"] >= 2101.0 + 902.0 - 0.01
    man = MT.build(disease_rows=[], fwe_rows=rows, pgx_table=PGX_TABLE,
                   evidence_haircut=_evidence_haircut, wtp=WTP,
                   test_cost=599.0, sex="male", age=55)
    assert "prs_breast_prs" not in {d["decision"] for d in man["decisions"]}

def test_a_carrier_is_owed_the_undiluted_value(monkeypatch):
    """Per-tested value / the source model's carrier share, when care changes
    for carriers alone."""
    import dataclasses
    d = MT.DECISIONS["clopidogrel"]
    share = MT._cited("LOF carriers in the model", 0.25, "PMID 32042096")
    monkeypatch.setitem(MT.DECISIONS, "clopidogrel",
                        dataclasses.replace(d, carrier_share=share))
    out = _build([], [_pgx_row("CYP2C19", "clopidogrel")])
    (c,) = [x for x in out["decisions"] if x["decision"] == "clopidogrel"]
    f = _f(2016)
    per_tested = ((6493 - 6047) / 42_365) * WTP - ((6493 - 94) - 6047) * f
    assert c["value_if_exposed"] == pytest.approx(per_tested / 0.25, abs=0.01)
    assert "LOF carriers in the model" in {i["name"] for i in c["inputs"]}


def test_a_horizon_specific_exposure_is_used_when_listed(monkeypatch):
    import dataclasses
    d = MT.DECISIONS["warfarin"]
    monkeypatch.setitem(MT.DECISIONS, "warfarin", dataclasses.replace(
        d, exposure_at=((55.0, 10.0, 0.0028), (55.0, 20.0, 0.008))))
    p20, _ = MT._exposure(MT.DECISIONS["warfarin"], 20.0, 55)
    assert p20 == 0.008
    p15, _ = MT._exposure(MT.DECISIONS["warfarin"], 15.0, 55)
    assert p15 == pytest.approx(MT._over_horizon(0.0028, 10.0, 15.0))


def test_the_age_band_nearest_an_observed_age_is_used_and_none_is_modelled():
    d = MT.DECISIONS["clopidogrel"]
    p40, extra40 = MT._exposure(d, 10.0, 41)
    assert p40 == 0.0029 and not extra40
    p_none, extra = MT._exposure(d, 10.0, None)
    assert p_none == 0.0153
    assert [i.name for i in extra] == ["age not observed"]


# ── carriers of a high-penetrance variant (2026-09-24) ──────────────────

FH = _coi("LDLR familial hypercholesterolemia", "LDLR", "CAD", p=0.5, rrr=0.5,
          qaly=1.5, pen="gene_specific", eff="gene_specific")
BRCA1 = _coi("BRCA1 pathogenic variant", "BRCA1", "BreastOvarian", p=0.6,
             rrr=0.45, qaly=2.5, pen="gene_specific", eff="gene_specific")


def _carrier(out, key):
    (d,) = [x for x in out["decisions"] if x["decision"] == key]
    return d


def test_an_fh_carrier_is_priced_per_carrier_from_the_screening_model():
    """Spencer 2022, Table 2: 84 QALYs per 100,000 35-year-olds screened at an
    ICER of $234,000 (the printed $20M is rounded, so the cost is backed out
    of the ICER), $200 test, 0.4% carriers, 2021 USD restated to the price year. With
    no observed age the person's value is modeled; the conditional value
    'if identified at 35' is derived."""
    kw = dict(fwe_rows=[], pgx_table=PGX_TABLE, evidence_haircut=_evidence_haircut,
              wtp=WTP, test_cost=599.0)
    out = MT.build(disease_rows=[FH], **kw)
    d = _carrier(out, "carrier_fh")
    f = _f(2021)
    want = (84 / 100_000 / 0.004) * WTP - (234_000 * 84 / 100_000 - 200) / 0.004 * f
    assert d["value_if_exposed"] == pytest.approx(want, abs=0.01)
    assert d["age_at_identification"] == 35
    assert d["if_exposed_status"] == MT.STATUS_DERIVED
    assert d["status"] == MT.STATUS_MODELLED
    assert not out["conditions"]                 # never pooled a second time
    # audit round 4: interpolated between the printed ages 20 and 35
    aged = _carrier(MT.build(disease_rows=[FH], age=30, **kw), "carrier_fh")
    # closure pass 2026-09-28: interpolated is not "every input sourced at the
    # assumed age": labeled INTERPOLATED, and limited
    assert aged["status"] == MT.STATUS_MODELLED and aged["age_at_identification"] == 30
    assert aged["age_basis"]["class"] == "INTERPOLATED"
    assert "interpolated between the source's rows" in {i["name"] for i in aged["inputs"]}

def test_a_brca_carrier_is_verified_only_where_the_source_covers_the_person():
    kw = dict(fwe_rows=[], pgx_table=PGX_TABLE,
              evidence_haircut=_evidence_haircut, wtp=WTP, test_cost=599.0)
    unknown = MT.build(disease_rows=[BRCA1], **kw)
    # release gate 2026-09-26: unresolved sex is not a woman -- the value is
    # shown as conditional on the person being female, in neither total
    assert not [x for x in unknown["decisions"] if x["decision"] == "carrier_hboc"]
    (u,) = [c for c in unknown["conditional"] if c["decision"] == "carrier_hboc"]
    assert "female" in u["context"] and u["in_total"] is False
    woman40 = MT.build(disease_rows=[BRCA1], sex="female", age=40, **kw)
    d = _carrier(woman40, "carrier_hboc")
    # audit round 4: interpolated two-thirds of the way from the age-30 row to
    # the age-45 row, never the age-45 value stretched back
    # Guzauskas 2020's printed costs are 2019 USD (the row's cost_year), restated to the price year
    v30 = (240 / 92_600) / 0.00495 * WTP - (240 - 200) / 0.00495 * _f(2019)
    v45 = (250 / 354_500) / 0.00495 * WTP - (250 - 200) / 0.00495 * _f(2019)
    want = v30 + (v45 - v30) * 10 / 15
    assert d["value_if_exposed"] == pytest.approx(want, abs=0.01)
    assert d["age_at_identification"] == 40
    assert d["status"] == MT.STATUS_MODELLED          # interpolated (closure pass 2026-09-28)
    assert d["age_basis"]["class"] == "INTERPOLATED"
    # CHANGED 2026-10-01 (BRCA1 model-range decision, 2026-10-01). This asserted a
    # woman of 60 priced at the age-45 row, research-labeled. The source prints
    # identification at 30 and 45 only; the 45-year-old's lifetime horizon is
    # not an older woman's. She now gets an explicit "outside the model's
    # range, not clinically irrelevant" exclusion (code EXCL_AGE_MODEL_RANGE),
    # and the finding stays actionable.
    old = MT.build(disease_rows=[BRCA1], sex="female", age=60, **kw)
    assert not [x for x in old["decisions"] if x["decision"] == "carrier_hboc"]
    ex = [e for e in old["excluded"] if e.get("code") == "EXCL_AGE_MODEL_RANGE"]
    assert ex and "not clinically irrelevant" in ex[0]["reason"]
    at45 = MT.build(disease_rows=[BRCA1], sex="female", age=45, **kw)
    assert _carrier(at45, "carrier_hboc")["age_at_identification"] == 45
    man = MT.build(disease_rows=[BRCA1], sex="male", **kw)
    assert not [x for x in man["decisions"] if x["decision"] == "carrier_hboc"]


def test_a_per_carrier_value_needs_the_carriers_drug_finding():
    """CYP2C19 alone (an antidepressant-only finding) does not price the
    clopidogrel carrier value; the actionable clopidogrel row does."""
    anti = _build([], [_pgx_row("CYP2C19", "citalopram")])
    assert "clopidogrel" not in [d["decision"] for d in anti["decisions"]]
    clop = _build([], [_pgx_row("CYP2C19", "clopidogrel")])
    assert "clopidogrel" in [d["decision"] for d in clop["decisions"]]


def test_a_carrier_value_without_a_sourced_start_rate_shows_but_adds_nothing():
    """DPYD: Brooks 2022 +$78 and +0.0038 QALYs per tested patient with the
    $174.42 test, 6.3% carriers. Worth this to a carrier who starts a
    fluoropyrimidine; no US start rate is sourced, so the total gets $0."""
    import pytest as _pt
    mp = _pt.MonkeyPatch()
    mp.delitem(MT._LIFETIME, "dpyd")     # the machinery, without a start rate
    try:
        out = _build([], [_pgx_row("DPYD", "capecitabine")])
    finally:
        mp.undo()
    (d,) = [x for x in out["decisions"] if x["decision"] == "dpyd"]
    f = _f(2020)
    want = (0.0038 * WTP - (78.0 - 174.42) * f) / 0.063
    assert d["value_if_exposed"] == pytest.approx(want, abs=0.01)
    assert d["if_exposed_status"] == MT.STATUS_DERIVED
    # NOT CALCULATED IS NOT $0 (audit D9, 2026-09-28): the expected value is
    # None, never a stored 0.0; it still adds nothing to either total
    assert d["nmb"] is None and d["today_missing"] is True
    assert d["status"] == MT.STATUS_NOT_CALCULATED
    others = sum(float(x["nmb"]) for x in out["decisions"]
                 if x is not d and x.get("nmb") is not None
                 and x["status"] not in (MT.STATUS_NOT_CALCULATED,))
    assert out["research_value"] + out["evidence_supported_value"] + float(
        out.get("test_cost_charged") or 0) == pytest.approx(others)


# ── the evidence brief's regression tests (2026-09-25) ───────────────────

def _kw(**extra):
    return dict(pgx_table=PGX_TABLE, evidence_haircut=_evidence_haircut,
                wtp=WTP, test_cost=599.0, **extra)


def test_a_research_value_never_enters_the_evidence_supported_value():
    rows = [{"kind": "prs", "prs_percentile": 95.0, "condition": "Type 2 Diabetes", "category": "Polygenic Risk",
             "finding": "Elevated Type 2 Diabetes polygenic risk"}]
    out = MT.build(disease_rows=[FH], fwe_rows=rows, **_kw())
    research = [r for r in out["decisions"] if r["status"] in MT.RESEARCH]
    assert research and all(r["nmb"] > 0 for r in research)
    assert out["evidence_supported_value"] == pytest.approx(0.0)
    assert out["research_value"] == pytest.approx(sum(r["nmb"] for r in research))


def test_a_missing_probability_is_not_calculated_never_zero_value(monkeypatch):
    monkeypatch.delitem(MT._LIFETIME, "dpyd")
    out = MT.build(disease_rows=[], fwe_rows=[_pgx_row("DPYD", "capecitabine")],
                   **_kw(age=50))
    (d,) = [x for x in out["decisions"] if x["decision"] == "dpyd"]
    assert d["status"] == MT.STATUS_NOT_CALCULATED and d["value_if_exposed"] > 0
    assert out["coverage"]["n_not_calculated"] >= 1
    assert out["evidence_supported_value"] == pytest.approx(0.0)


def test_a_measured_null_is_zero_and_evidence_supported():
    out = MT.build(disease_rows=[], fwe_rows=[_pgx_row(
        "CYP3A5", "tacrolimus", phenotype="Intermediate expressor (IM)")], **_kw())
    (s,) = [d for d in out["decisions"] if d["decision"] == "tacrolimus"]
    assert s["status"] == MT.STATUS_NULL and s["nmb"] == 0.0
    assert out["coverage"]["n_null"] >= 1


def test_a_fully_sourced_loss_stays_negative_and_counts(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    import dataclasses
    d = MT.DECISIONS["warfarin"]
    monkeypatch.setitem(MT.DECISIONS, "warfarin", dataclasses.replace(
        d, dqaly=0.0, exposure_inputs=(), exposure_at=(), exposure_ages=None,
        exposure_window=(0.01, 10.0), dcost_usd=162.0, inputs=d.inputs[:2]))
    monkeypatch.delitem(MT._LIFETIME, "warfarin")   # its lifetime shares are held
    out = MT.build(disease_rows=[], fwe_rows=[_pgx_row("CYP2C9", "warfarin"),
                                              _pgx_row("VKORC1", "warfarin")], **_kw())
    (w,) = [x for x in out["decisions"] if x["decision"] == "warfarin"]
    assert w["nmb"] < 0 and w["status"] == MT.STATUS_NEGATIVE
    assert out["evidence_supported_value"] == pytest.approx(w["nmb"], abs=0.01)


def test_one_statin_decision_is_counted_once_across_findings():
    rows = [{"kind": "prs", "prs_percentile": 95.0, "condition": "Coronary Artery Disease",
             "category": "Polygenic Risk",
             "finding": "Elevated coronary-artery-disease polygenic risk"}]
    out = MT.build(disease_rows=[FH], fwe_rows=rows, **_kw(age=30))
    keys = [d.get("decision_key") for d in out["decisions"]]
    assert keys.count("statin_initiation") == 1
    assert [d["decision"] for d in out["decisions"]
            if d.get("decision_key") == "statin_initiation"] == ["carrier_fh"]
    assert any(e["reason"].startswith(MT.EXCL_SAME_DECISION) for e in out["excluded"])


def test_a_conditional_value_is_never_counted_as_unconditional(monkeypatch):
    monkeypatch.delitem(MT._LIFETIME, "dpyd")
    out = MT.build(disease_rows=[], fwe_rows=[_pgx_row("DPYD", "capecitabine")],
                   **_kw(age=50))
    (d,) = [x for x in out["decisions"] if x["decision"] == "dpyd"]
    assert d["value_if_exposed"] > 1000 and d["nmb"] is None      # not calculated, never 0.0


def test_costs_are_restated_to_one_price_year_reproducibly():
    assert MT.PRICE_YEAR == 2026 == ep.price_year()          # was 2019: one price year for the threshold and every cost (D-038)
    assert MT.price_factor(2016) == pytest.approx(592.570 / 463.675)
    assert MT.price_factor(2019) == pytest.approx(592.570 / 498.413)    # x1.18891: the factor that used to be 1.0
    assert MT.price_factor(2026) == 1.0 and MT.price_factor(None) == 1.0


def test_prepare_is_a_scenario_beside_the_per_drug_rows_never_added():
    out = MT.build(disease_rows=[], fwe_rows=[_pgx_row("CYP2C19", "clopidogrel")],
                   **_kw(age=55))
    ps = out["prepare_scenario"]
    assert ps["sources"] == ["PMID 36739136", "PMID 41502919"]
    assert ps["value_today"] > 0 and ps["status"] == MT.STATUS_MODELLED
    rows = (sum(r["nmb"] for r in out["decisions"]) + sum(p["nmb"] for p in
            out["drug_response"]) + sum(c["nmb"] for c in out["conditions"]))
    assert out["nmb"] == pytest.approx(rows, abs=0.01)   # not in it


def test_provenance_survives_serialization():
    import json
    out = MT.build(disease_rows=[FH], fwe_rows=[_pgx_row("CYP2C19", "clopidogrel")],
                   **_kw(age=30))
    back = json.loads(json.dumps(out))
    for r in back["decisions"]:
        for i in r["inputs"]:
            assert {"name", "value", "tier", "citation", "ref", "unit", "gap"} <= set(i)
            assert bool(i["citation"]) == (i["tier"] != MT.TIER_ASSUMPTION)


def test_unknown_sex_or_age_fails_closed_for_person_specific_values():
    kw = _kw()
    out = MT.build(disease_rows=[BRCA1], fwe_rows=[], **kw)
    assert not [x for x in out["decisions"] if x["decision"] == "carrier_hboc"]
    assert any(c["decision"] == "carrier_hboc" for c in out["conditional"])
    fh = _carrier(MT.build(disease_rows=[FH], fwe_rows=[], **kw), "carrier_fh")
    assert fh["status"] not in MT.EVIDENCE_SUPPORTED
    assert fh["if_exposed_status"] in MT.EVIDENCE_SUPPORTED


def test_dpyd_is_now_valued_over_the_lifetime_from_sourced_start_rates():
    """research/lifetime_leftovers.md: SEER colorectal incidence by age x the
    derived share starting a fluoropyrimidine; the share is held for life,
    so the value is modeled research value."""
    out = MT.build(disease_rows=[], fwe_rows=[_pgx_row("DPYD", "capecitabine")],
                   **_kw(age=50))
    (d,) = [x for x in out["decisions"] if x["decision"] == "dpyd"]
    assert d["nmb"] > 0 and d["horizon"] == "the next 10 years"
    assert d["status"] == MT.STATUS_DERIVED          # every input sourced
    (a,) = [x for x in out["decisions"] if x["decision"] == "dpyd_after_10y"]
    assert a["status"] == MT.STATUS_MODELLED and a["nmb"] > 0



def test_cyp2d6_intermediate_and_half_called_warfarin_are_refused_with_reasons():
    """2026-09-26: SNV calls cannot resolve CYP2D6 copy number, and warfarin
    dosing needs both genes; each refusal is explicit, never a silent $0."""
    out = _build([], [_pgx_row("CYP2D6", "codeine"), _pgx_row("CYP2C9", "warfarin")])
    keys = {d["decision"] for d in out["decisions"]}
    assert "opioid_analgesia" not in keys and "warfarin" not in keys
    reasons = [e["reason"] for e in out["excluded"]]
    assert MT.EXCL_CYP2D6_CNV in reasons
    assert any(r.startswith("warfarin dosing needs both") for r in reasons)
    counts = (out.get("monetization") or {}).get("counts") or {}
    assert counts.get("NOT_ASSESSABLE", 0) >= 2


def test_a_polygenic_decision_is_priced_only_for_a_top_decile_score():
    """Final audit C1: the decision is valued "when a top-decile score lifts" the person into it. HG002 sat at the 80.5th percentile
    and was priced at $2,101; a score below the 90th percentile, or with no numeric percentile, is not priced."""
    from econ.modeled_total import polygenic_rows
    base = {"kind": "prs", "condition": "Type 2 Diabetes", "category": "Polygenic Risk", "finding": "Elevated type-2-diabetes polygenic risk"}
    def keys(pct):
        row = {**base, **({} if pct is None else {"prs_percentile": pct})}
        return [d["decision"] for d in polygenic_rows([row], sex="male", age=45, cad_priced=False)[0]]
    assert keys(95.0) == ["prs_t2d_prs"] and keys(90.0) == ["prs_t2d_prs"]
    assert keys(80.5) == [] and keys(None) == []
