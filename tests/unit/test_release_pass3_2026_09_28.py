# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Release pass 3 (2026-09-28): the page-one economic summary, the couple
screen's mechanism gate, laboratory context, and the source-faithful texts.

The page tests replay the exact inputs the cohort pipeline passed to
`modeled_total.build` for public genomes (tests/fixtures/production_inputs),
through the qualified surface and the renderer the reports use, so they test
the production route, not a hand-built row (CORRECTIONS_LOG C16).
"""
from __future__ import annotations

import json
import pathlib
import re

import pytest

from econ import modeled_total as MT
from econ import qualified_surface as QS
from econ.health_economics import PGX_ECONOMICS
from econ.parameters import params as ep
from econ.value_of_information import _evidence_haircut, labs_measured

FIX = pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "production_inputs"
_LAB_KEYS = ("total_cholesterol", "hdl", "ldl", "triglycerides", "systolic_bp", "hba1c",
             "fasting_glucose", "ferritin", "transferrin_sat", "iron", "tibc", "apob",
             "lp_a", "alt", "fib4")


def _public(on: bool):
    from core import input_provenance as ip
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK) if on else ip.InputProvenance())


@pytest.fixture(autouse=True)
def _public_run():
    _public(True)
    yield
    _public(False)


def _mt(sid: str) -> dict:
    kw = json.loads((FIX / f"{sid}.mt_inputs.json").read_text())
    assert kw.pop("labs_supplied") is False
    kw["labs"] = {k: None for k in _LAB_KEYS}
    kw["wtp"] = float(ep.value("wtp_per_qaly"))   # the fixture was recorded at a literal 100,000; a run now carries the registered threshold (2026 dollars, D-038)
    return MT.build(pgx_table=PGX_ECONOMICS, evidence_haircut=_evidence_haircut, **kw)


def _payload(mt: dict) -> dict:
    q = QS.collect(voi_result={"modeled_total": mt})
    return {"modeled_total": mt, "qualified_economics": q.as_dict()}


def _text(h: str) -> str:
    import html as _html
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _pages(sid: str):
    from report.economic_opportunity import opportunity_items, render_economic_opportunity
    pl = _payload(_mt(sid))
    return opportunity_items(pl), _text(render_economic_opportunity(pl, sid, public=True))


# ── page one: the number leads, the caveat sits beside it ──────────────────
def test_the_lynch_value_leads_page_one_with_its_alternative_and_family_value_apart():
    m, t = _pages("hu4AE0F2")
    h = m["headline"]
    # F6 (2026-10-23) led with the engine's age-conditional model at the person's age (MSH2, a man, 45), labeled hypothetical, not
    # Guzauskas's age-30 row; Kastrinos 2021 compares schedules among known carriers and is not a value of this decision (2026-10-23).
    # Decision D-045 (2026-11-19): the engine model rests on the marginal-cost fraction, now an assumption, so it is DEFAULT / ASSUMPTION
    # and the lead is Guzauskas's age-30 row carried to 45, a published model: lead 49,468.49 -> 47,746.89, label "MSH2 carrier
    # identified (man): colonoscopy every 2 years" (hypothetical) -> "Lynch syndrome carrier identified (MSH2): colonoscopy surveillance
    # after identification" (a published model's printed outputs)
    assert h["cls"] == "PRIMARY MODELED" and h["value"] == pytest.approx(47746.89, abs=0.5)   # D-038: was 41,608.14; D-039: was 48,331.74
    assert "Page 2" in t
    p1 = t[:t.find("Page 2")]
    assert "$47,747" in p1 and "PRIMARY MODELED net monetary benefit" in p1
    assert p1.find("$47,747") < p1.find("Lynch syndrome carrier identified (MSH2)")         # the number first
    assert "colonoscopy surveillance after identification" in p1 and "a published model's printed outputs" in p1
    assert "Kastrinos" not in p1
    # the alternative and the relatives' value: visible, labeled, never added; the alternative shown is the one the selection record
    # ranks first, not the largest (Bennette's "$107,587" not on page one: asserted last, see the OPEN note there)
    assert "Alternative modeled scenario" in p1                                                # 2026 dollars: $40,160 and $90,492 were x1.18891
    assert "Not included in the primary value" in p1
    assert "Family / cascade-testing value" in p1 and "$8,566" in p1   # was $7,205 (x1.18891)
    assert "not additive" in p1
    for bad in ("Highest defensible", "preferred", "evidence-qualified model", "(the rule"):
        assert bad not in t
    # the qualification line: assumed age, research-data calls, not diagnostic
    assert "not been independently confirmed by a clinical laboratory" in p1
    # D-045: the lead is carried from 30, not recomputed at 45, so page one says so ("held at 45" not in p1 -> in p1, as before F6)
    assert "Assumed age 45" in p1 and "the source's value for identification at 30, held at 45" in p1
    # page 3 proves the number from its own terms (retitled by the presentation brief of 2026-10-22, s.3: "Economic methodology")
    anchor = "Economic methodology: how the primary modeled value is calculated"
    assert anchor in t, "the methodology page's own heading is the slice anchor; a missing anchor must fail, not slice nothing"
    p3 = t[t.find(anchor):]
    # D-038, 2026 dollars: the threshold was $100,000 and the change in cost $2,114 (only the 2019 scope price is restated);
    # D-039: the averted treatment cost is restated from its 2019 price year too, so the change in cost falls $3,650 -> $2,513.
    # D-045: page 3 proves Guzauskas's row, the new lead: "0.43722 QALYs ... $2,513 ... compared with no surveillance" -> "0.50914 QALYs
    # ... $12,785 ... compared with family history-based testing alone"
    assert "0.50914 QALYs times $118,891 per QALY" in p3 and "$12,785" in p3
    assert "compared with family history-based testing alone" in p3
    # OPEN, decision D-045, NOT repinned (left failing for the author): the engine model is now DEFAULT / ASSUMPTION, so the selection
    # record lists Bennette 2015 (EXPECTED / MODELED) before it and page one's "Alternative modeled scenario" is Bennette's $107,587, a
    # model ranked below on the validity of its evidence (penetrance not corrected for ascertainment; never in the uplift). On main the
    # tile was Guzauskas's $47,747 here and the engine model's $38,955 at a stated 30, where D-045 was to change nothing
    assert "$107,587" not in p1


def test_a_value_whose_price_year_is_unknown_is_shown_but_not_headlined():
    # closure pass 2026-09-28: Butzke is a per-patient-tested average, shown
    # only as a testing-strategy value, with no NMB (its price year unknown)
    m, t = _pages("HG03372")
    ug = [i for i in m["items"] if "UGT1A1" in (i.get("finding") or "")]
    assert ug and all(i["cls"] in ("TESTING-STRATEGY / POPULATION-LEVEL VALUE", "UNQUANTIFIED")
                      and not i.get("headline_ok") for i in ug)
    assert any(i["cls"] == "TESTING-STRATEGY / POPULATION-LEVEL VALUE" for i in ug)
    assert m["headline"] is None or "UGT1A1" not in m["headline"]["finding"]
    assert "price year not stated in the abstract (nominal, not restated)" in t


def test_a_nudt15_carrier_has_no_headline_thiopurine_value():
    m, t = _pages("HG007")
    assert not any("thiopurine" in str(i.get("decision") or "").lower() and i.get("value")
                   for i in m["items"])
    assert "$828" not in t
    assert any(i["cls"] == "UNQUANTIFIED" and "NUDT15" in i["finding"] for i in m["items"])


def test_every_class_on_page_two_is_a_public_class_and_nothing_is_summed():
    from report.economic_opportunity import CLASS_ORDER
    for sid in ("hu4AE0F2", "hu9B70F8", "NA12878", "HG007", "HG03372", "huFE0257"):
        m, t = _pages(sid)
        assert {i["cls"] for i in m["items"]} <= set(CLASS_ORDER), sid
        assert "total value" not in t.lower(), sid
        assert "Unknown is not $0" in t, sid


def test_a_once_arising_value_is_shown_per_person_never_as_an_expected_value():
    m, t = _pages("NA12878")
    st = [i for i in m["items"] if i["cls"] == "STANDARDIZED MODELED"]
    assert st and all(i["unit"] for i in st)
    # one per decision: the two windows of a decision carry one per-person value
    names = [(i["decision"], round(i["value"], 2)) for i in st]
    assert len(names) == len(set(names))
    assert "not an expected value today" in t


# ── laboratory context ─────────────────────────────────────────────────────
def test_laboratory_context_needs_a_measured_value():
    assert labs_measured({k: None for k in _LAB_KEYS}) is False
    assert labs_measured(None) is False and labs_measured({}) is False
    assert labs_measured({"ldl": 131.0, "hdl": None}) is True


def test_no_public_genome_with_all_null_labs_is_given_laboratory_context():
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    for f in sorted(FIX.glob("*.mt_inputs.json")):
        kw = json.loads(f.read_text())
        assert kw["labs_supplied"] is False, f.name          # as captured
        sid = f.name.split(".")[0]
        pl = _payload(_mt(sid))
        h = _text(render_economic_analysis_html({"available": False, "not_monetized": []},
                                                sid, payload=pl))
        assert "blood-work results" not in h and "blood test" not in h.lower(), sid


# ── the couple screen: a shared gene is not a 25% affected-child risk ──────
def _v(pos, zyg="heterozygous", alt="T", phase=None):
    d = {"chrom": "chr12", "pos": pos, "ref": "C", "alt": alt, "zygosity": zyg}
    if phase:
        d["phase"] = phase
    return d


def test_alleles_of_different_mechanisms_in_one_gene_are_not_a_recessive_risk():
    from tools import couple_screen as cs
    a, b = _v(6034812), _v(6018100)            # a 2N allele; a (synthetic) type 2B allele
    mech = {cs.variant_key(a): [{"disease": "von Willebrand disease type 2N",
                                 "inheritance": "AR", "applies_to_this_variant": True,
                                 "penetrance": 1.0}],
            cs.variant_key(b): [{"disease": "von Willebrand disease type 2B",
                                 "inheritance": "AD", "applies_to_this_variant": True}]}
    r = cs.shared_gene_result("VWF", [a], [b], mech)
    assert r["status"] == cs.MECHANISMS_DIFFER
    assert r["affected_probability"] is None and r["affected_probability"] != 0.25
    assert r["biallelic_genotype_probability"] == 0.25     # transmission only


def test_a_shared_gene_without_mechanism_records_gets_no_affected_probability():
    from tools import couple_screen as cs
    r = cs.shared_gene_result("GENE", [_v(100)], [_v(200)], {})
    assert r["status"] == cs.MECHANISM_NOT_ESTABLISHED and r["affected_probability"] is None


def test_the_same_recessive_disease_on_both_sides_is_a_supported_risk():
    from tools import couple_screen as cs
    a = _v(6034812)
    rec = [{"disease": "von Willebrand disease type 2N", "inheritance": "AR",
            "applies_to_this_variant": True, "penetrance": 1.0}]
    r = cs.shared_gene_result("VWF", [a], [dict(a)], {cs.variant_key(a): rec})
    assert r["status"] == cs.RECESSIVE_SUPPORTED and r["affected_probability"] == 0.25
    hom = cs.shared_gene_result("VWF", [_v(6034812, "homozygous")], [dict(a)],
                                {cs.variant_key(a): rec})
    assert hom["affected_probability"] == 0.5


def test_two_unphased_heterozygous_alleles_refuse_a_probability():
    from tools import couple_screen as cs
    r = cs.shared_gene_result("GENE", [_v(100), _v(150)], [_v(200)], {})
    assert r["status"] == cs.PHASE_UNRESOLVED
    assert r["biallelic_genotype_probability"] is None and r["affected_probability"] is None
    ok = cs.shared_gene_result("GENE", [_v(100, phase="trans"), _v(150, phase="trans")],
                               [_v(200)], {})
    assert ok["biallelic_genotype_probability"] == 0.5


def test_the_screen_never_prints_a_shared_gene_risk_per_pregnancy():
    import inspect
    from tools import couple_screen as cs
    assert "risk_per_pregnancy\": 0.5 if hom else 0.25" not in inspect.getsource(cs)


# ── source-faithful texts ──────────────────────────────────────────────────
def test_prime_care_is_reported_with_both_co_primary_results():
    d = MT.DECISIONS["antidepressant_long_horizon"]
    (persist,) = [i for i in d.inputs if i.name.startswith("remission gains persist")]
    for txt in (d.note, persist.ref):                        # the note and the input
        assert MT.PRIME_CARE_SUMMARY in txt                  # one canonical text (closure pass)
        assert "OR 1.28" in txt and "P = .02" in txt, txt    # across the 24 weeks
        assert "P = .45" in txt and "59.3/30.0/10.7%" in txt # week 24; the prescribing co-primary
        assert "not shown in any trial" not in txt


def test_the_psa_model_carries_all_fifteen_strategies_and_its_discount_origin():
    from econ import brca2_male_prostate as bp
    assert len(bp.SCENARIO1) == 15 and bp.check_printed() == []
    assert len({r[0] for r in bp.SCENARIO1}) == 15
    doc = bp.__doc__
    assert "youngest age for all interventions" in doc and "one-off screen at\n50 ranks first" in doc
    assert "understate the\nvalue at 45 by up to about 2.4x; that is not applied" not in doc


def test_a_public_sheet_carries_no_unsourced_curated_table():
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    pl = _payload(_mt("hu4AE0F2"))
    pub = render_economic_analysis_html({"available": False, "not_monetized": []},
                                        "hu4AE0F2", payload=pl)
    assert "Additional individual-health model outputs" not in pub
    # nor the per-finding list, which carried trait labels no result uses
    # (release review 2026-09-28): every finding is classed on pages 2 and 4
    assert "Findings reported without a dollar figure" not in pub
    assert "classed, with its reason, on pages 2 and 4" in pub
    assert "not medical, clinical or financial advice" in pub
    _public(False)
    priv = render_economic_analysis_html({"available": False, "not_monetized": []},
                                         "x", payload=pl)
    assert "Additional individual-health model outputs" in priv


# ── page one, second pass (2026-09-28): what the page-one inspection found ──
def test_the_headline_decision_shows_its_value_once_it_arises_beside_the_expected_value():
    m, t = _pages("NA12878")
    h = m["headline"]
    assert h["cls"] == "PRIMARY MODELED"
    assert "Page 2" in t
    p1 = t[:t.find("Page 2")]
    assert "Economic-opportunity summary" in p1
    hero = p1[:p1.find("Economic-opportunity summary")]
    # closure pass 2026-09-28: the antidepressant is no longer a personal
    # value; the headline decision's once-arising value still sits beside it
    assert "$38,100" not in hero
    assert "once the decision arises" in hero
    assert "weights it by the chance that the decision arises" in hero


def test_a_zero_cost_held_by_an_assumption_says_so_beside_the_zero():
    from report.economic_opportunity import _dc_html
    from report import econ_anchor as EA
    it = {"dc": 0.0, "dc_counted": True, "dc_ent": None,
          "limits": ["age stated, not observed; cost per person screened at this age"],
          "conditions": []}
    assert "held at the test price, not charged" in _dc_html(it)
    it["limits"] = ["age stated, not observed"]
    assert "held at the test price" not in _dc_html(it)


def test_the_page_one_line_never_restates_the_scenario_age_as_a_condition():
    m, t = _pages("hu4AE0F2")
    assert "Page 2" in t
    p1 = t[:t.find("Page 2")]
    assert "This value is if identified" not in p1 and "This value: if identified at 45" not in p1
    # F6 recomputed the lead at 45, so nothing was held from 30. Decision D-045 (2026-11-19): the lead is Guzauskas's age-30 row carried
    # to 45, so page one states the carry ("held at 45" not in p1 -> the sentence below in p1, as before F6); the scenario age itself is
    # still never written as a condition of the value
    assert "Assumed age 45" in p1 and "This value: the source's value for identification at 30, held at 45." in p1


def test_a_once_arising_headline_never_borrows_the_expected_rows_draw_range():
    from report import econ_anchor as EA
    for sid in ("NA12878", "hu9B70F8", "HG007", "huFE0257"):
        m, _ = _pages(sid)
        for i in m["items"]:
            if i["cls"] == "STANDARDIZED MODELED":
                assert i["p5"] is None and i["p95"] is None, sid
