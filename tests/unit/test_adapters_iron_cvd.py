# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Phase 9 B2 family (iron, lipid and cardiovascular-risk research models) end to end through the registry.

Every genome here is a hand-made synthetic fact set (a tier-1 row, a carrier result, a ClinVar finding, a PRS panel, a few bloodwork
values); the bloodwork values are odd numbers (ferritin 1234.5, hemoglobin 15.67) so a leak into a row's text is visible. No
real genome or lab is read. What is pinned:

- the HFE PSA: only a C282Y homozygote man; its restated interval; the penetrance caveat; the comparison with the engine's own HFE
  decision (inside the interval: attached to it, no dollar repeated; outside, as today: a second model, economics report only;
  no production row: stands alone);
- the induction course: the stratum the labs pick (hemoglobin in g/dL converted), what is missing without labs, no lab value in any
  text, no dollar;
- the confirmatory bound: computed from the Medicare unit price of phlebotomy (RC9 M-23), not computed where the sex or stratum is unsettled;
- the two model notes (the bloodwork illustration badge, the lipid "not a genome value" label);
- the three refusal statements, in the production refusal's own terms, with no number;
- isolation, determinism, American English, no research row on the main report that is not an economic value.
"""
from __future__ import annotations

import copy
import json
import re

import pytest

from econ.adapters import registry as R
from econ.adapters import research_iron_cvd as RI
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import Budget

FERRITIN, HB = 1234.5, 15.67        # synthetic: they must never appear in a row's text
C282Y = {"rsid": "rs1800562", "gene": "HFE", "my_genotype": "AA", "risk_allele": "A", "risk_copies": 2, "unresolved": False}
KEYS = ("iron_cvd.hfe_psa", "iron_cvd.hfe_induction_course", "iron_cvd.confirmatory", "iron_cvd.genome_bloodwork_view",
        "iron_cvd.lipid_pathways", "iron_cvd.absolute_risk_bridge", "iron_cvd.prevent_chain", "iron_cvd.prevent_chain_evidence")


def _production_mt(age: float = 45.0) -> dict:
    """The engine's own modeled total for a synthetic C282Y homozygote man, at the engine's willingness-to-pay."""
    from econ import modeled_total as MT
    from econ.parameters.params import value
    row = {"kind": "coi", "gene": "HFE", "label": "HFE C282Y homozygous", "condition": "Hereditary Hemochromatosis (HH, type 1)",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic", "econ_inert": True,
           "econ_status": "econ_needs_state_specific_pathway"}
    return MT.build(disease_rows=[row], fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=value("wtp_per_qaly"),
                    test_cost=599.0, alt_wtp=None, sex="male", age=age)


def _state(labs=()):
    from core.context_adapters import DictContextAdapter
    payload = {"demographics": {"sex": "male", "age_years": 50.0, "ancestry": ""},
               "labs": [{"marker": k, "value": v} for k, v in labs], "medications": [], "genome_assay": "wgs"}
    return DictContextAdapter(source_name="test").adapt(payload)


def _facts(**kw):
    return facts_from_run(**kw)


def _run(facts):
    logs: list[str] = []
    res = R.run_all(facts, budget=Budget(), log=logs.append)
    return res, logs


def _mine(res):
    out = {}
    for k in ("rows", "not_applicable", "not_computed", "model_notes"):
        for r in res[k]:
            if r["adapter"] in KEYS:
                out[r["adapter"]] = r
    return out


def _homozygote(**kw):
    kw.setdefault("sex", "male")
    kw.setdefault("tier1_hits", (C282Y,))
    return _facts(**kw)


@pytest.fixture(scope="module")
def man():
    mt = _production_mt()
    res, logs = _run(_homozygote(modeled_total=mt, labs={"ferritin": FERRITIN, "hemoglobin": HB}))
    return res, logs, mt


# ── the shared genotype detector ─────────────────────────────────────────────────────────────────────────────────────────

def test_the_genotype_is_read_from_each_route_the_run_records():
    assert RI._c282y_homozygote(_facts(tier1_hits=(C282Y,)))
    assert not RI._c282y_homozygote(_facts(tier1_hits=({**C282Y, "risk_copies": 1, "my_genotype": "GA"},)))
    assert not RI._c282y_homozygote(_facts(tier1_hits=({**C282Y, "unresolved": True},)))
    assert RI._c282y_homozygote(_facts(carrier={"affected": [{"rsid": "rs1800562", "carrier_state": "positive_homozygous",
                                                              "dosage": 2}]}))
    assert not RI._c282y_homozygote(_facts(carrier={"affected": [{"rsid": "rs1800562", "carrier_state": "positive_heterozygous",
                                                                  "dosage": 1}]}))
    cv = {"gene": "HFE", "zygosity": "homozygous", "is_vus": False, "variant": "p.Cys282Tyr", "condition": "hemochromatosis"}
    assert RI._c282y_homozygote(_facts(clinical_findings=(cv,)))
    assert not RI._c282y_homozygote(_facts(clinical_findings=({**cv, "variant": "p.His63Asp"},)))
    assert not RI._c282y_homozygote(_facts(clinical_findings=({**cv, "zygosity": "heterozygous"},)))
    assert RI._c282y_homozygote(_facts(modeled_total=_production_mt()))
    assert not RI._c282y_homozygote(_facts())


def test_a_genome_that_is_not_a_c282y_homozygote_gets_four_not_applicable_rows_and_no_log():
    res, logs = _run(_facts(sex="male"))
    mine = _mine(res)
    assert not logs
    for k in ("iron_cvd.hfe_psa", "iron_cvd.hfe_induction_course", "iron_cvd.confirmatory", "iron_cvd.genome_bloodwork_view"):
        assert mine[k]["status"] == "not_applicable" and mine[k]["reason"] and mine[k]["value"] is None
    assert mine["iron_cvd.hfe_psa"]["applicability_scope"] == "person"


# ── R27: the PSA ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_psa_is_a_second_model_of_the_engines_hfe_decision_today(man):
    res, logs, mt = man
    assert not logs
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_psa"]
    assert row["alternative_to"] == row["decision_key"] == "carrier_hh_male" and row["kind"] == "alternative"
    assert row["main_report"] is False and row["perspective"] == "healthcare payer" and row["price_year"] == 2026
    assert row["status"] == "conditional" and row["research_caveat"] and row["model_grade"]
    prod = next(d for d in mt["decisions"] if d["decision"] == "carrier_hh_male")
    assert not row["low"] <= prod["nmb"] <= row["high"] and prod["nmb"] > row["high"]       # production lies above the interval
    assert "second model" in row["caveat"] and "above the top" in row["caveat"]
    text = json.dumps(row)
    assert f"{prod['nmb']:,.0f}" not in text and str(int(prod["nmb"])) not in text         # the production dollar is not repeated


def test_the_psa_says_the_interval_leaves_out_the_penetrance_and_names_what_it_refused(man):
    (row,) = [r for r in man[0]["rows"] if r["adapter"] == "iron_cvd.hfe_psa"]
    assert "leaves out the penetrance, the dominant uncertainty" in row["caveat"] and "0.25" in row["caveat"]
    assert "C282Y homozygote man" in row["caveat"]
    refused = [d["text"] for d in row["details"] if d["label"] == "Not sampled"]
    assert len(refused) == 3 and any("clinical penetrance" in t for t in refused) and any("phlebotomy cost" in t for t in refused)
    assert {d["label"] for d in row["details"]} >= {"Sampled over its published interval", "Price years"}


def test_the_psa_interval_is_the_modules_restated_for_the_2025_floor(man):
    from econ.adapters.rows import restate_usd
    from econ.pathways.iron.hfe_iron_pathways import HFE_MODEL
    from econ.research import psa
    raw = psa.hfe_psa(n=10_000)
    shift = restate_usd(HFE_MODEL.surveillance_cost, 2025) - HFE_MODEL.surveillance_cost
    (row,) = [r for r in man[0]["rows"] if r["adapter"] == "iron_cvd.hfe_psa"]
    assert 0 < shift < 3                                                                    # immaterial, and disclosed as about one dollar
    assert row["low"] == pytest.approx(raw.p2_5 - shift) and row["high"] == pytest.approx(raw.p97_5 - shift)
    assert row["value"] == pytest.approx(raw.median - shift)
    assert "about one dollar" in json.dumps(row["details"])


def test_the_psa_attaches_to_the_decision_when_production_lies_inside_its_interval():
    mt = _production_mt()
    mid = next(a for a in R.all_adapters() if a.key == "iron_cvd.hfe_psa")
    base = mid.compute(_homozygote(modeled_total=mt), Budget())[0]
    inside = copy.deepcopy(mt)
    for d in inside["decisions"]:
        if d["decision"] == "carrier_hh_male":
            d["nmb"] = (base.low + base.high) / 2
    (row,) = mid.compute(_homozygote(modeled_total=inside), Budget())
    assert row.decision_key == "carrier_hh_male" and row.alternative_to is None and row.value is None and row.main_report
    assert row.low is not None and "inside this interval" in row.caveat and "second model" not in row.caveat
    res, logs = _run(_homozygote(modeled_total=inside))
    assert not logs and any(r["adapter"] == "iron_cvd.hfe_psa" and r["main_report"] for r in res["rows"])


def test_the_psa_stands_alone_when_the_engine_prices_no_hfe_decision():
    res, logs = _run(_homozygote())                                                         # a tier-1 row only: no production row
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_psa"]
    assert not logs and row["decision_key"] is None and row["alternative_to"] is None and not row["main_report"]
    assert "prices no HFE decision" in row["caveat"] and row["value"] is not None


@pytest.mark.parametrize("sex", ["female", None, "two sources conflict"])
def test_the_psa_is_not_shown_for_a_woman_or_an_unsettled_sex(sex):
    res, _ = _run(_homozygote(sex=sex))
    r = _mine(res)["iron_cvd.hfe_psa"]
    assert r["status"] == "not_applicable" and "twenty times" in r["reason"] and r["value"] is None


def test_the_psa_is_deterministic(man):
    again, _ = _run(_homozygote(modeled_total=man[2], labs={"ferritin": FERRITIN, "hemoglobin": HB}))
    assert again["rows"] == man[0]["rows"]


# ── R11: the induction course ────────────────────────────────────────────────────────────────────────────────────────────

def test_the_course_picks_the_stratum_from_the_labs_and_prints_no_lab_value(man):
    res, _, _ = man
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_induction_course"]
    assert row["quantity"] == "COUNT" and row["value"] == 26.7 and row["price_year"] is None and not row["main_report"]
    assert "ferritin over 1000, hemoglobin at or above 150" in row["caveat"]        # 15.67 g/dL is 156.7 g/L
    assert "upper bound" in row["caveat"] and "Conditional on confirmed iron overload" in row["caveat"]
    assert "$" not in json.dumps(row)
    blob = json.dumps(res)
    assert "1234.5" not in blob and "15.67" not in blob and "156.7" not in blob


def test_a_low_hemoglobin_in_g_per_dl_picks_the_low_stratum():
    res, _ = _run(_homozygote(labs={"ferritin": FERRITIN, "hemoglobin": 13.9}))
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_induction_course"]
    assert row["value"] == 39.1 and "hemoglobin under 150" in row["caveat"]


def test_a_man_without_labs_gets_the_all_men_figure_and_the_row_says_why():
    res, _ = _run(_homozygote())
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_induction_course"]
    assert row["value"] == 21.7 and "male, all" in row["caveat"] and "no baseline ferritin in the loaded range" in row["caveat"]


def test_a_man_with_a_loaded_ferritin_and_no_hemoglobin_is_told_what_is_missing():
    res, _ = _run(_homozygote(labs={"ferritin": FERRITIN}))
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_induction_course"]
    assert row["value"] == 21.7 and "no hemoglobin is recorded" in row["caveat"] and "1234.5" not in json.dumps(res)


def test_a_woman_needs_a_high_ferritin_and_the_row_names_what_is_missing():
    res, _ = _run(_homozygote(sex="female"))
    r = _mine(res)["iron_cvd.hfe_induction_course"]
    assert r["status"] == "not_computed" and "begin at a baseline ferritin over 1,000" in r["reason"]
    assert "a baseline ferritin over 1,000 ug/L and a hemoglobin" in r["reason"] and r["value"] is None
    res, _ = _run(_homozygote(sex="female", labs={"ferritin": FERRITIN}))
    assert "without a hemoglobin" in _mine(res)["iron_cvd.hfe_induction_course"]["reason"]
    res, _ = _run(_homozygote(sex="female", labs={"ferritin": FERRITIN, "hemoglobin": 12.9}))
    (row,) = [r for r in res["rows"] if r["adapter"] == "iron_cvd.hfe_induction_course"]
    assert row["value"] == 37.3 and "female, ferritin over 1000, hemoglobin under 138" in row["caveat"]
    assert "1234.5" not in json.dumps(res) and "12.9" not in json.dumps(res)


def test_the_course_for_an_unsettled_sex_is_not_computed():
    res, _ = _run(_homozygote(sex="two sources conflict"))
    assert _mine(res)["iron_cvd.hfe_induction_course"]["status"] == "not_computed"


# ── L3: the confirmatory bound ───────────────────────────────────────────────────────────────────────────────────────────

def test_the_confirmatory_bound_is_computed_from_the_medicare_unit_price_m23(man):
    """RC9 M-23: the bound was "not computed" for want of the Medicare unit price of phlebotomy. CPT 99195's national amount (2.94 RVUs at the 2026
    conversion factor 33.4009, in the CMS file's own words) is the unit price; the bound is the test's price over the course's price, against one
    minus the published clinical penetrance. It is a cost-side bound with no QALY."""
    from econ.adapters import research_iron_cvd as ri
    from econ.adapters.rows import restate_usd
    assert ri.PHLEBOTOMY_UNIT_PRICE == 98.20 == round(2.94 * 33.4009, 2) and ri.PHLEBOTOMY_PRICE_YEAR == 2026
    r = _mine(man[0])["iron_cvd.confirmatory"]
    assert r["status"] == "conditional" and r["quantity"] == "PROBABILITY" and r["low"] < r["value"] == r["high"] < 1
    assert "CPT 99195" in json.dumps(r) and "not a cost-effectiveness result" in r["caveat"] and "no QALY" in r["caveat"]
    from econ.pathways.iron import hfe_iron_pathways as hfe
    from econ.research import hfe_induction_course as ic
    unit, test = restate_usd(98.20, 2026), restate_usd(float(hfe.HFE_MODEL.surveillance_cost), 2026)
    sk = _course_stratum_of(r)
    st = ic.STRATA[sk]
    assert r["low"] == pytest.approx(test / (st.mean * unit), rel=1e-9) and r["high"] == pytest.approx(test / (ic.guideline_adjusted_units(sk) * unit), rel=1e-9)
    assert r["value"] == r["high"] and "does" in " ".join(str(v) for _, v in r["display"].items()) if isinstance(r["display"], dict) else True


def _course_stratum_of(row):
    """The stratum key the row's caveat names (the labels the course row also prints)."""
    from econ.research import hfe_induction_course as ic
    return next(k for k, v in ic.STRATA.items() if v.label in row["caveat"])


def test_the_confirmatory_bound_is_still_not_computed_where_the_sex_or_the_stratum_is_unsettled_m23():
    res, _ = _run(_homozygote(sex="two sources conflict"))
    r = _mine(res)["iron_cvd.confirmatory"]
    assert r["status"] == "not_computed" and r["value"] is None and "sex" in r["reason"]


# ── R10 and R13: the model notes ─────────────────────────────────────────────────────────────────────────────────────────

def test_the_bloodwork_illustration_is_a_badged_note_with_no_value_and_no_lab_number(man):
    r = _mine(man[0])["iron_cvd.genome_bloodwork_view"]
    assert r["status"] == "describes_model" and r["value"] is None and r["low"] is None
    assert r["reason"].startswith("ILLUSTRATION: synthetic panels, not your bloodwork") and "ILLUSTRATION: synthetic panels, not your bloodwork" in r["label"]
    assert len(r["details"]) == 5 and not re.search(r"\b(640|165|120|330|95)\b", json.dumps(r))   # no panel value
    assert "reads none of your labs" in r["reason"]


def _apob(sig="Pathogenic", vus=False):
    return {"gene": "APOB", "significance": sig, "is_vus": vus, "zygosity": "heterozygous", "stars": 2}


def test_the_lipid_note_applies_to_apob_plp_only_and_carries_its_label():
    res, logs = _run(_facts(clinical_findings=(_apob(),)))
    r = _mine(res)["iron_cvd.lipid_pathways"]
    assert not logs and r["status"] == "describes_model" and r["value"] is None and r["quantity"] == "STATE"
    assert "not a genome value: an LDL result decides treatment" in r["label"] and "lab-decisive" in r["reason"]
    assert "$" not in json.dumps(r) and "0.27" in r["reason"]
    for f in (_apob("Likely pathogenic"), ):
        assert _mine(_run(_facts(clinical_findings=(f,)))[0])["iron_cvd.lipid_pathways"]["status"] == "describes_model"
    for f in (_apob("Uncertain significance", vus=True), _apob("Conflicting classifications of pathogenicity"),
              {**_apob(), "gene": "LDLR"}):
        assert _mine(_run(_facts(clinical_findings=(f,)))[0])["iron_cvd.lipid_pathways"]["status"] == "not_applicable"


# ── R1, R25, R26: readiness and refusal ──────────────────────────────────────────────────────────────────────────────────

def _cad_panel(status="computed"):
    return {"panels": {"Coronary Artery Disease": {"trait_short": "CAD", "result": {"status": status, "percentile": 91.0}},
                       "Type 2 Diabetes": {"trait_short": "T2D", "result": {"status": "computed"}}}}


@pytest.fixture(scope="module")
def cardio():
    labs = {"total_cholesterol": 211.0, "hdl": 47.0, "systolic_bp": 133.0, "egfr": 88.0}
    res, logs = _run(_facts(sex="male", prs=_cad_panel(), clinical_findings=(_apob(),), clinical_state=_state(), labs=labs))
    return res, logs


def test_the_three_refusal_statements_use_the_production_refusal_and_show_no_number(cardio):
    from econ.qualification.qualified_surface import from_prevent
    res, logs = cardio
    assert not logs
    prod = from_prevent(None)[0].reason
    for clause in ("no risk-reclassification analysis exists", "the 7.5% threshold is unregistered",
                   "relative-to-absolute composition is an assumption"):
        assert clause in prod
    mine = _mine(res)
    for k in ("iron_cvd.absolute_risk_bridge", "iron_cvd.prevent_chain"):
        r = mine[k]
        assert r["status"] == "describes_model" and r["value"] is None and r["low"] is None and r["quantity"] == "STATE"
        for clause in ("no risk-reclassification analysis exists", "the 7.5% threshold is unregistered",
                       "relative-to-absolute composition is an assumption"):
            assert clause in r["reason"]
        assert "$" not in json.dumps(r) and "133" not in json.dumps(r) and "211" not in json.dumps(r)


def test_the_chain_links_that_block_are_the_three_production_names_and_nothing_else():
    from econ.research import prevent_chain as pc
    assert pc.prevent_chain().unverified_links == ("risk_reclassification", "intervention_eligibility", "absolute_risk_reduction")
    assert pc.prevent_chain().endpoint_qualification.value == "unresolved"


def test_the_bridge_names_the_readiness_state_and_what_is_missing(cardio):
    r = _mine(cardio[0])["iron_cvd.absolute_risk_bridge"]
    assert r["reason"].startswith("Readiness: unsupported") and "Missing from the clinical record" in r["reason"]
    assert "bp treatment status" in r["reason"] and "relative risk is refused as a shortcut" in r["reason"]
    assert "registry holds no equation" in r["reason"]


def test_the_bridge_without_a_clinical_state_is_not_computed():
    res, _ = _run(_facts(prs=_cad_panel()))
    r = _mine(res)["iron_cvd.absolute_risk_bridge"]
    assert r["status"] == "not_computed" and "clinical state was not built" in r["reason"]


def test_the_evidence_statement_names_the_links_by_kind_and_ends_in_the_verdict(cardio):
    r = _mine(cardio[0])["iron_cvd.prevent_chain_evidence"]
    assert r["status"] == "describes_model" and r["value"] is None
    assert "void, not weak" in r["reason"] and "0 of 3 recorded links hold" in r["reason"]
    assert "the finding changes the calculated risk" in r["reason"] and "the changed risk crosses a treatment threshold" in r["reason"]
    assert "predictor list is closed" in r["reason"] and "The refusal stands." in r["reason"]
    assert "0.0" not in r["reason"] and "$" not in r["reason"]


def test_a_genome_with_no_risk_finding_gets_not_applicable_for_all_three():
    res, _ = _run(_facts(sex="male", clinical_state=_state()))
    mine = _mine(res)
    for k in ("iron_cvd.absolute_risk_bridge", "iron_cvd.prevent_chain", "iron_cvd.prevent_chain_evidence", "iron_cvd.lipid_pathways"):
        assert mine[k]["status"] == "not_applicable"


def test_a_prevent_risk_from_the_bloodwork_alone_applies_the_chain_but_not_the_evidence_by_kind():
    labs = {"total_cholesterol": 200.0, "hdl": 50.0, "systolic_bp": 120.0, "egfr": 90.0}
    mine = _mine(_run(_facts(sex="male", labs=labs, clinical_state=_state()))[0])
    assert mine["iron_cvd.prevent_chain"]["status"] == "describes_model"
    assert mine["iron_cvd.absolute_risk_bridge"]["status"] == "describes_model"
    assert mine["iron_cvd.prevent_chain_evidence"]["status"] == "not_applicable"
    assert _mine(_run(_facts(prs=_cad_panel("not_applicable"), clinical_state=_state()))[0])["iron_cvd.prevent_chain"]["status"] == "not_applicable"


# ── the family as a whole ────────────────────────────────────────────────────────────────────────────────────────────────

def test_every_adapter_is_wired_and_the_family_names_all_eight_modules():
    mine = [a for a in R.all_adapters() if a.key.startswith("iron_cvd.")]
    assert [a.key for a in mine] == list(KEYS) and all(a.wired and a.tier == "research" and not a.heavy for a in mine)
    named = {m for a in mine for m in a.modules}
    assert set(RI.MODULES) <= named


def test_no_row_of_the_family_reaches_the_main_report_or_breaks_a_validator_rule(man):
    from report.validate_research import _row_findings
    res, _, _ = man
    for r in (x for k in ("rows", "not_applicable", "not_computed", "model_notes") for x in res[k] if x["adapter"] in KEYS):
        assert not r["main_report"], r["model_key"]
        assert not [f for f in _row_findings(r, {}, 2026) if f.severity.name == "ERROR"], r["model_key"]


def test_a_failing_target_is_isolated_and_logged(monkeypatch):
    from econ.research import psa

    def boom(*a, **k):
        raise RuntimeError("psa failed")
    monkeypatch.setattr(psa, "hfe_psa", boom)
    res, logs = _run(_homozygote(labs={"ferritin": FERRITIN, "hemoglobin": HB}))
    assert _mine(res)["iron_cvd.hfe_psa"]["status"] == "not_computed"
    assert any("research model iron_cvd.hfe_psa not computed" in x for x in logs)
    assert any(r["adapter"] == "iron_cvd.hfe_induction_course" for r in res["rows"])        # the rest of the family went on


def test_the_family_uses_american_english_and_prints_no_lab_value(man, cardio):
    texts = json.dumps([man[0], cardio[0]])
    british = ("behaviour", "colour", "favour", "modelled", "modelling", "labour", "centre", "haemo", "anaemi", "paediatric",
               "randomis", "organis", "recognis", "summaris", "utilis", "analyse", "programme", "licence")
    assert not [w for w in british if w in texts.lower().replace("unmodelled", "")]
    assert "1234.5" not in texts and "15.67" not in texts and "133.0" not in texts and "211.0" not in texts
