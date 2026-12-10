# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Closure pass (2026-09-28): each economic-model fix on the production route.

Where a public genome's captured production input exists (tests/fixtures/
production_inputs), it is replayed through the real builder, the qualified
surface and the public page renderer. Two routes have no captured input (a
RYR1 carrier; an FH carrier at 45): those use the smallest real row the
producer emits, through the same builder.
"""
from __future__ import annotations

import json
import pathlib
import re

import pytest

from econ import modeled_total as MT
from econ import params as ep
from econ import modeled_identity as MI
from econ import qualified_surface as QS
from econ.health_economics import PGX_ECONOMICS
from econ.value_of_information import _evidence_haircut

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


def _mt(sid: str, **over) -> dict:
    kw = json.loads((FIX / f"{sid}.mt_inputs.json").read_text())
    assert kw.pop("labs_supplied") is False
    kw["labs"] = {k: None for k in _LAB_KEYS}
    # the fixture was captured when production passed 100,000 (2019 dollars); production now passes the registry threshold, in the
    # price year (2026) dollars (D-038), so the stale literal is replaced by it
    kw["wtp"] = ep.value("wtp_per_qaly")
    kw.update(over)
    return MT.build(pgx_table=PGX_ECONOMICS, evidence_haircut=_evidence_haircut, **kw)


def _payload(mt: dict) -> dict:
    q = QS.collect(voi_result={"modeled_total": mt})
    return {"modeled_total": mt, "qualified_economics": q.as_dict()}


def _text(h: str) -> str:
    import html as _html
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _pages(mt: dict, sid: str):
    from report.economic_opportunity import opportunity_items, render_economic_opportunity
    pl = _payload(mt)
    return opportunity_items(pl), _text(render_economic_opportunity(pl, sid, public=True))


def _b(dr, fwe=(), **kw):
    return MT.build(disease_rows=list(dr), fwe_rows=list(fwe), pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=ep.value("wtp_per_qaly"), test_cost=599.0,
                    alt_wtp=None, **kw)


def _bases(mt):
    return {str(d.get("decision_base") or d.get("decision")) for d in mt["decisions"]}


# ── PART 3: a CYP2C19 intermediate metabolizer's antidepressant value ───────
@pytest.mark.parametrize("sid", ["NA12878", "hu9B70F8"])
def test_an_intermediate_metabolizer_gets_no_personal_antidepressant_value(sid):
    mt = _mt(sid)
    assert not _bases(mt) & {"antidepressant_long_horizon", "antidepressant_selection"}
    ts = {t["decision"]: t for t in mt["testing_strategy"]}
    assert "antidepressant_long_horizon" in ts                     # kept, as population value
    assert "per patient tested" in ts["antidepressant_long_horizon"]["estimand"]
    nc = [u for u in mt["no_change_in_care"] if u.get("decision") == "antidepressant_long_horizon"]
    assert nc and nc[0]["nmb"] == 0.0 and "recommended starting dose" in nc[0]["reason"]
    assert "PMID 37032427" in nc[0]["reason"]
    m, t = _pages(mt, sid)
    h = m["headline"]
    assert h is None or "antidepressant" not in str(h.get("decision")).lower()
    assert "Page 2" in t
    p1 = t[:t.find("Page 2")]
    assert "$38,100" not in p1 and "$2,645" not in p1
    assert "POPULATION TESTING STRATEGY:" in t                     # shown, labeled
    assert "Testing-strategy (population)" in p1                  # counted on page 1


def test_a_cyp2d6_poor_metabolizer_is_actionable_unquantified_not_zero():
    kind, why = MT._antidepressant_outcome({"CYP2D6": "poor metabolizer", "CYP2C19": "rapid"})
    assert kind == MT.APPL_UNQUANTIFIED and "paroxetine" in why
    kind, _ = MT._antidepressant_outcome({"CYP2C19": "intermediate metabolizer"})
    assert kind == MT.APPL_NO_CHANGE


# ── PART 6/7/8: warfarin, UGT1A1, TPMT leave the personal ledger ─────────────
@pytest.mark.parametrize("sid,key", [("NA12878", "warfarin"), ("huFE0257", "warfarin"),
                                     ("huFE0257", "thiopurine"), ("HG03372", "irinotecan")])
def test_a_per_patient_tested_average_is_never_a_personal_value(sid, key):
    mt = _mt(sid)
    assert key not in _bases(mt)
    ts = {t["decision"]: t for t in mt["testing_strategy"]}
    assert key in ts
    ex = [e for e in mt["excluded"] if "person-level value not quantified" in str(e.get("reason"))]
    assert ex, (sid, key)                                         # actionable, not $0


def test_testing_strategy_figures_are_the_sources_own():
    w = MT.testing_strategy_value("warfarin", 1e5)
    # Meckley 2010: +0.003 QALY, +$162 (2007, the test included), restated
    assert w["dqaly"] == 0.003
    assert w["dcost_2019"] == pytest.approx(162.0 * MT.price_factor(2007), abs=0.01)
    assert w["nmb_per_patient_tested"] == pytest.approx(300.0 - 162.0 * MT.price_factor(2007), abs=0.01)
    u = MT.testing_strategy_value("irinotecan", 1e5)
    assert u["nmb_per_patient_tested"] is None and "not restated" in u["why_no_nmb"]
    t = MT.testing_strategy_value("thiopurine", 1e5)
    assert t["dcost_2019"] == pytest.approx(161.0 * 1.1069 * MT.price_factor(2016), abs=0.01)


def test_the_tpmt_sign_follows_the_source():
    t = MT.testing_strategy_value("thiopurine", 1e5)
    # healthcare perspective: +EUR 161 per patient is MORE spending (positive)
    assert t["dcost_2019"] > 0 and "EUR 52 saved from the societal perspective" in t["printed"]


# ── PART 4: Lynch, estimand A headlined, estimand B shown ───────────────────
def test_lynch_post_sequencing_value_and_its_screening_estimand():
    cv = next(c for c in MT.CARRIER_VALUES if c.key == "carrier_lynch")
    age, q, c = cv.rows[0]
    pf = MT.price_factor(cv.cost_year)
    a_dq, a_dc = q / cv.prevalence, (c - cv.test_cost) / cv.prevalence * pf
    # every figure below was pinned in 2019 dollars (40,160.10 / -69.29 / -23,097) and moves x1.18891 in 2026 dollars: the QALY term by the
    # threshold (118,891.36), the 2021 cost by CPI 2021 -> 2026 instead of 2021 -> 2019; the sign of estimand B is unchanged
    wtp = ep.value("wtp_per_qaly")
    assert a_dq * wtp - a_dc == pytest.approx(47746.89, abs=0.05)          # estimand A
    b_person = q * wtp - c * pf                                            # estimand B
    assert b_person == pytest.approx(-82.38, abs=0.01)
    assert b_person / cv.prevalence == pytest.approx(-27461, abs=1)
    ctx = MI.MODEL_CONTEXT["carrier_lynch"]
    assert ctx["stage"] == MI.STAGE_ACTING and "sunk" in ctx["per"]
    assert "negative per person screened" in ctx["other_estimand"] and "153,200 USD" in ctx["other_estimand"]
    assert "-$69" not in ctx["other_estimand"]            # a derived figure with no anchor on the page
    m, t = _pages(_mt("hu4AE0F2"), "hu4AE0F2")
    assert "Page 2" in t
    p1 = t[:t.find("Page 2")]
    # F6 (2026-10-23) led with the engine's age-conditional model at the person's age (MSH2, a man, 45), Guzauskas's age-30 row beside it.
    # Decision D-045 (2026-11-19) retiered the marginal-cost fraction the engine model rests on to `assumption`, so it is DEFAULT /
    # ASSUMPTION and the lead is Guzauskas's row, estimand A above: lead $49,468 -> $47,747, the screening estimand beside it. The engine
    # model ($49,468) is an alternative, shown in the pages and never added.
    # 2026 dollars (D-038): $41,608 -> $48,332 (QALY term x the threshold, the 2019 scope price restated, the averted treatment cost as
    # typed) and $40,160 -> $47,747 (x1.1889); D-039: the averted treatment cost from its 2019 price year too, $48,332 -> $49,468
    assert m["headline"]["value"] == pytest.approx(a_dq * wtp - a_dc, abs=0.05)          # the lead is estimand A
    assert "$47,747" in p1 and "genome-first screening value" in p1.lower() and "negative per person screened" in p1
    assert "5th to 95th percentile of the draws" in p1
    assert "$49,468" in t


# ── PART 5: FH, no back-calculated QALY ───────────────────────────────────────
_LDLR = {"kind": "coi", "gene": "LDLR", "label": "LDLR pathogenic", "coi_key": "CAD",
         "condition": "CAD", "econ_inert": False, "clinical_state": ""}


def test_fh_at_45_is_unquantified_not_a_figure_read_value():
    out = _b([_LDLR], sex="male", age=45)
    assert "carrier_fh" not in _bases(out)
    assert any("Spencer 2022 prints QALYs and costs at screening ages 20 and 35"
               in str(e.get("reason")) for e in out["excluded"])
    cv = next(c for c in MT.CARRIER_VALUES if c.key == "carrier_fh")
    assert not cv.digitized_ages and sorted(r[0] for r in cv.rows) == [20.0, 35.0]


def test_the_fh_age_limit_exclusion_is_a_sourced_state_and_prints_no_false_zero():
    out = _b([_LDLR], sex="male", age=45)
    (e,) = [x for x in out["excluded"] if "Spencer 2022 prints" in str(x.get("reason"))]
    # a stated, sourced reason: actionable and not quantified, never "insufficient evidence"
    assert e["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" and e["genes"] == ["LDLR"]
    assert "$0" not in e["reason"]                        # read as a false zero by the zero audit


def test_the_pgx_applicability_texts_carry_no_dose_figure():
    # a dose range reads as a clinical instruction (and trips the forbidden-string scan);
    # the economics pages state that the dose differs, never what it is
    from econ.modeled_total import PERSON_APPLICABILITY
    for k in ("warfarin", "irinotecan", "thiopurine"):
        _, why = PERSON_APPLICABILITY[k]["outcome"]({})
        assert "%" not in why and not re.search(r"\d+\s*[-\u2013]\s*\d+\s*(?:mcg|mg)/day", why), (k, why)
    _, why = PERSON_APPLICABILITY["irinotecan"]["outcome"]({})
    assert "reduced irinotecan starting dose" in why


def test_fh_at_35_is_age_specific_and_at_25_interpolated_and_limited():
    at35 = {d["decision"]: d for d in _b([_LDLR], sex="male", age=35)["decisions"]}["carrier_fh"]
    assert at35["age_basis"]["class"] == "AGE_SPECIFIC"
    assert at35["nmb"] == pytest.approx(25937, abs=2)     # was 21,816 in 2019 dollars: x1.18891 (threshold and costs)
    at25 = {d["decision"]: d for d in _b([_LDLR], sex="male", age=25)["decisions"]}["carrier_fh"]
    assert at25["age_basis"]["class"] == "INTERPOLATED"
    assert at25["status"] not in MT.EVIDENCE_SUPPORTED


# ── PART 10: age labels ───────────────────────────────────────────────────────
def test_a_transferred_value_is_never_supported_at_another_age():
    for age in (25, 35):
        mt = _mt("hu4AE0F2", age=age)
        # F6 (2026-10-23) made the engine's model, recomputed at the person's age, the primary Lynch row and the source's age-30 row an
        # alternative. Decision D-045 (2026-11-19): the engine model rests on the marginal-cost fraction, now an assumption, so it is
        # DEFAULT / ASSUMPTION, and the source's age-30 row, carried to another age, is the primary row (was an alternative). Carried, it
        # is never evidence-supported there, wherever it sits
        ly = [d for d in mt["decisions"] if d["decision"] == "carrier_lynch"]
        assert ly and ly[0]["age_basis"]["class"] == "TRANSFERRED"                     # was RECOMPUTED (the engine model's row)
        assert ly[0]["age_at_identification"] == 30.0 != age
        assert "age at identification" in {i["name"] for i in ly[0]["inputs"]}          # the carried-age caveat
        assert ly[0]["status"] not in MT.EVIDENCE_SUPPORTED
        assert not [d for d in mt["decisions"] if d["decision"].startswith("carrier_lynch_")]
        assert [a for a in mt["alternatives"] if a["decision"] == "carrier_lynch_msh2_male"]   # the recomputation, now an alternative
        sc = mt.get("scenario_at_stated_age") or {}
        assert "carrier_lynch" not in {str(r) for r in sc.get("rows") or ()}


# ── PART 6: one lifetime value per windowed decision ───────────────────────
def test_windows_are_parts_of_one_lifetime_value_on_page_one():
    mt = _mt("hu9B70F8")
    ws = [d for d in mt["decisions"] if str(d.get("lifetime_base")) == "clopidogrel"]
    assert len(ws) == 2
    assert ws[0]["lifetime_nmb"] == pytest.approx(sum(d["nmb"] for d in ws), abs=0.01)
    m, _ = _pages(mt, "hu9B70F8")
    clop = [i for i in m["items"] if i["cls"] == "PRIMARY MODELED"
            and (((i.get("row") or {}).get("context") or {}).get("lifetime_base")) == "clopidogrel"]
    assert len(clop) == 1 and clop[0].get("windows") and len(clop[0]["windows"]) == 2


# ── PART 7: a cost of unknown price year is in no constant-dollar sum ──────
def test_nominal_rows_are_excluded_from_every_subtotal():
    mt = _mt("HG03372")
    nominal = set(mt.get("nominal_rows") or ())
    for d in mt["decisions"]:
        if str(d.get("cost_price_year")) == "unknown" and d.get("nmb"):
            assert d["decision"] in nominal
    ps = mt["prepare_scenario"]
    assert "nominal" in ps["price_basis"] and "testing-strategy" in ps["label"]


# ── RYR1: the MH value needs an EMHG diagnostic variant ──────────────────────
def test_ryr1_value_needs_an_emhg_variant():
    assert MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 c.7300G>A"}]) is None
    k, why = MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 c.7835+2T>G"}])
    assert k == MT.APPL_NO_CHANGE and "uncertain susceptibility" in why
    k, _ = MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 pathogenic (ClinVar)"}])
    assert k == MT.APPL_UNQUANTIFIED                                  # fail closed
    row = {"kind": "coi", "gene": "RYR1", "label": "RYR1 pathogenic (ClinVar)",
           "coi_key": "Pathogenic", "econ_inert": False, "clinical_state": ""}
    out = _b([row], sex="male", age=45)
    assert "ryr1_anesthesia" not in _bases(out)
    assert not any(c.get("decision") == "carrier_mh_b45" for c in out["conditional"])


# ── PART 9: PRIME Care is described one way, and bounds rather than supports ──
def test_prime_care_is_one_balanced_description_and_not_a_value_source():
    s = MT.PRIME_CARE_SUMMARY
    for x in ("59.3/30.0/10.7%", "OR 1.28", "P = .45", "small nonpersistent"):
        assert x in s
    d = MT.DECISIONS["antidepressant_long_horizon"]
    assert "PMID 35819423" not in d.sources and s in d.note
    assert "35819423" not in " ".join(MT.NO_CHANGE_IN_CARE["COMT"][1])
