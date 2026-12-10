# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The decision-model results reach every economic page (2026-09-27).

THE DEFECT. In run PRE_GATE_DEBUG_d12a33a755, hu4AE0F2's modeled total
carried $90,492.25 for an MSH2 carrier (Bennette 2015, evidence-supported),
yet `qualified_economics` had no headline-eligible result, and three of the
four economic pages said no finding was monetized. `collect()` never read the
modeled total, and `economics.html`, `economic_analysis.html` and the
findings-first page never rendered it.

The fixture is that run's own saved `modeled_total`, trimmed. It is run
through the producer's identity step and the canonical adapter, then every
renderer. Content is tested on the rendered pages, not on intermediate
structures. Public data only.
"""
from __future__ import annotations

import copy
import json
import re
from pathlib import Path

import pytest

from econ import modeled_identity as MI
from econ import modeled_total as MT
from econ import qualified_surface as QS

FIX = Path(__file__).resolve().parents[1] / "fixtures" / \
    "hu4AE0F2_modeled_total_d12a33a.json"
BID = "benefit:modeled:carrier_lynch_b45"


def _annotated(mt):
    mt = copy.deepcopy(mt)
    MI.annotate(mt, lifetime_bases=frozenset(MT._LIFETIME),
                carrier_keys={cv.key: cv.decision_key for cv in MT.CARRIER_VALUES})
    return mt


@pytest.fixture(scope="module")
def saved():
    return json.loads(FIX.read_text())["modeled_total"]


@pytest.fixture(scope="module")
def msh2(saved):
    """The saved modeled total, connected: (mt, qualified set, payload)."""
    from tools.econ_reference_scenario import build
    mt = _annotated(saved)
    q = QS.collect(voi_result={"modeled_total": mt})
    p = build()["payload"]
    p.modeled_total = mt
    p.qualified_economics = q.as_dict()
    return mt, q, p


def _text(h):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h))


def _pages(p):
    from report.findings_first import render_findings_first
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    from report.renderers import render_canonical_economic_summary
    return {"report.html": render_canonical_economic_summary(p),
            "economic_analysis.html": render_economic_analysis_html(
                {"available": False, "not_monetized": []}, payload=p),
            "economics-findings-first.html": render_findings_first(p)}


# ── the saved result reaches the canonical set ───────────────────────────

def test_the_expected_class_follows_from_the_saved_rows_own_inputs(saved):
    """Derived before the adapter is consulted: every input of the saved
    Bennette row is published or derived, and the run's age reads as observed
    (no stated-age input), so the row can only be evidence-qualified."""
    (row,) = [d for d in saved["decisions"] if d["decision"] == "carrier_lynch_b45"]
    assert {i["tier"] for i in row["inputs"]} <= {"published", "derived"}
    assert not any(i["name"] == MT.AGE_STATED_INPUT for i in row["inputs"])
    assert row["status"] in MT.EVIDENCE_SUPPORTED
    assert saved["age_observed"] is True


def test_the_saved_msh2_result_is_a_canonical_credited_result(msh2):
    mt, q, _p = msh2
    (r,) = [x for x in q.results if x.benefit_id == BID]
    assert r.value == pytest.approx(90492.25)
    # --age 45 without --age-source reads as observed, so every input of the
    # row is sourced: evidence-qualified, credited, the headline
    assert r.qualification.status.value == "evidence_qualified"
    assert r.headline_eligible
    rec = q.reconciliation()
    assert BID in {c["benefit_id"] for c in rec["contributions"]}
    assert rec["headline_value"] == pytest.approx(mt["evidence_supported_value"])
    # the frame travels with it
    assert r.comparator == "the finding not returned"
    assert r.context["stage"] == MI.STAGE_RETURN
    assert r.context["source_price_year"] == 2013 and r.price_year == 2019
    assert "lifetime" in r.time_horizon
    assert dict(r.components)["DELTA_QALY"] == pytest.approx(0.95)
    assert dict(r.components)["DELTA_COST_2019_USD"] == pytest.approx(4507.75)
    assert r.interval and r.interval[0] < r.value < r.interval[1]


def test_the_ledger_and_the_modeled_total_agree_row_by_row(msh2):
    mt, q, _p = msh2
    cov = QS.modeled_coverage(mt, q.results)
    assert cov["reconciles"], cov
    assert cov["evidence_rows_sum"] == pytest.approx(mt["evidence_supported_value"])


# ── every renderer shows it, with its state, conditions and provenance ───

@pytest.mark.parametrize("page", ["report.html", "economic_analysis.html",
                                  "economics-findings-first.html"])
def test_every_page_shows_the_result_its_state_conditions_and_source(msh2, page):
    from report import econ_anchor as EA
    _mt, q, p = msh2
    html = _pages(p)[page]
    (r,) = [x for x in q.results if x.benefit_id == BID]
    key = EA.result_entity(r).key
    m = re.search(r'<li[^>]*data-econ-row="' + key + r'"[^>]*>(.*?)</li>',
                  html, re.S)
    assert m, f"{page}: the MSH2 result is not rendered as its own row"
    row = _text(m.group(1))
    assert "$90,492" in row
    assert "EVIDENCE-QUALIFIED" in row
    assert "if identified at 45" in row
    assert "PMID 25394171" in row
    assert "ΔQALY +0.95" in row and "$4,508" in row
    assert "the finding not returned" in row and "lifetime" in row
    assert "not cash saved" in _text(html)


def test_no_page_says_the_findings_were_not_monetized(msh2):
    _mt, _q, p = msh2
    for name, html in _pages(p).items():
        t = _text(html)
        for m in re.finditer(r"no finding enters the pooled model", t):
            assert "decision model" in t[m.start():m.start() + 400], name
        for m in re.finditer(r"None of the \d+ modeled economic records", t):
            assert "Curated personal sheet only" in t[max(0, m.start() - 60):
                                                       m.start()], name
        assert "no PSA: no pooled model" not in t, name
        assert "Not yet economically modeled" not in t or "MSH2" not in t, name


def test_hiding_the_result_fails_the_coverage_check_and_parity(msh2):
    from tools.econ_parity import audit
    mt, q, p = msh2
    hidden = QS.QualifiedEconomics(
        tuple(r for r in q.results if r.benefit_id != BID),
        q.surfaces_present, q.surfaces_suppressed)
    cov = QS.modeled_coverage(mt, hidden.results)
    assert not cov["reconciles"] and "carrier_lynch_b45" in cov["missing"]
    # and a page that drops the anchored figure leaves the result unrendered
    from report import econ_anchor as EA
    (r,) = [x for x in q.results if x.benefit_id == BID]
    key = EA.result_entity(r).key
    pages = _pages(p)
    # every anchored figure of the entity, wherever it is printed (the list
    # items of the category sections and the summary pages' tiles and table)
    stripped = {n: re.sub(r'<(span|tspan)[^>]*data-econ-key="' + key + r'"[^>]*>.*?</\1>', "",
                          re.sub(r'<li[^>]*data-econ-row="' + key + r'".*?</li>',
                                 "", h, flags=re.S), flags=re.S)
                for n, h in pages.items() if n != "economics-findings-first.html"}
    a = audit({"qualified": q, "payload": p, "voi_result": {"modeled_total": mt}},
              stripped)
    assert any(u["benefit_id"] == BID for u in a["unrendered_results"])


def _misqualified(q, tier="assumption"):
    """The canonical set with the carrier row published under a provenance
    tier its inputs do not have."""
    from econ.economic_result import (Dimension, DimensionStatus,
                                      EconomicResultGateway)
    out = []
    for r in q.results:
        if r.benefit_id == BID:
            dims = [DimensionStatus(Dimension.PROVENANCE, True, tier, "MUTANT")
                    if d.dimension is Dimension.PROVENANCE else d
                    for d in r.qualification.dimensions]
            r = EconomicResultGateway.build(
                r.quantity, r.value, r.unit, dimensions=dims,
                benefit_id=r.benefit_id, mechanism=r.mechanism, arm=r.arm,
                beneficiary=r.beneficiary, comparator=r.comparator,
                provenance=r.provenance, economic_identity=r.economic_identity,
                identity_source=r.identity_source, components=r.components,
                source_finding=r.source_finding, price_year=r.price_year,
                currency=r.currency, perspective=r.perspective,
                time_horizon=r.time_horizon, context=r.context,
                conditions=r.conditions, interval=r.interval)
        out.append(r)
    return QS.QualifiedEconomics(tuple(out), q.surfaces_present,
                                 q.surfaces_suppressed)


def test_a_wrong_qualification_fails_the_coverage_check_and_parity(msh2):
    """The carrier row published as assumption-driven, which its inputs do
    not support: the row-by-row check reports the mismatch, and the audit of
    the correctly rendered pages rejects every anchor of the row against the
    misqualified canonical set."""
    from tools.econ_parity import audit
    mt, q, p = msh2
    bad = _misqualified(q)
    (r,) = [x for x in bad.results if x.benefit_id == BID]
    assert r.qualification.status.value == "assumption_driven"
    cov = QS.modeled_coverage(mt, bad.results)
    assert not cov["reconciles"]
    assert ("carrier_lynch_b45", "DERIVED — VERIFIED INPUTS",
            "assumption_driven") in cov["mismatched"]
    pages = {n: h for n, h in _pages(p).items()
             if n != "economics-findings-first.html"}
    a = audit({"qualified": bad, "payload": p,
               "voi_result": {"modeled_total": mt}}, pages)
    codes = {f["code"] for f in a["failures"]}
    assert {"WRONG_STATE", "WRONG_QUALIFICATION"} <= codes, codes
    assert a["gates"]["ENTITY_LEVEL_PARITY"] == "FAIL"
    # and the correct set passes the same audit of the same pages
    good = audit({"qualified": q, "payload": p,
                  "voi_result": {"modeled_total": mt}}, pages)
    assert not [f for f in good["failures"]
                if f["code"] in ("WRONG_STATE", "WRONG_QUALIFICATION")]


def test_an_assumed_age_keeps_the_value_and_changes_only_its_class(saved):
    """The same saved row priced at a STATED age (--age-source): the value is
    unchanged and visible, the class is assumption-driven, the binding input
    named. Rebuilt through the producer rule, not by editing the saved row."""
    mt = _annotated(saved)
    for d in mt["decisions"]:
        if d.get("age_at_identification") is not None:
            d["inputs"] = list(d["inputs"]) + [{
                "name": MT.AGE_STATED_INPUT, "value": 45.0,
                "tier": "assumption", "citation": "", "gap": "modeled",
                "ref": "demonstration age", "unit": ""}]
            d["status"] = MT.status_of(d["basis"], d["inputs"], d["nmb"])
    q = QS.collect(voi_result={"modeled_total": mt})
    (r,) = [x for x in q.results if x.benefit_id == BID]
    assert r.value == pytest.approx(90492.25)
    assert r.qualification.status.value == "assumption_driven"
    assert MT.AGE_STATED_INPUT in r.reason or any(
        MT.AGE_STATED_INPUT in d.detail for d in r.qualification.dimensions)
    assert not r.headline_eligible and "carrier_lynch_b45" not in {
        c["benefit_id"] for c in q.reconciliation()["contributions"]}


# ── BRCA2: female, male, and sex unresolved ──────────────────────────────

def _brca2(sex):
    row = {"kind": "coi", "gene": "BRCA2", "label": "BRCA2 pathogenic",
           "coi_key": "BreastOvarian", "condition": "BreastOvarian",
           "econ_inert": False, "clinical_state": ""}
    mt = MT.build(disease_rows=[row], fwe_rows=[], pgx_table={},
                  evidence_haircut=lambda c: 1.0, wtp=100_000.0, test_cost=599.0,
                  alt_wtp=None, sex=sex, age=45)
    q = QS.collect(voi_result={"modeled_total": mt})
    return mt, q


def _render(mt, q):
    from report.renderers import render_economic_categories
    return render_economic_categories({"modeled_total": mt,
                                       "qualified_economics": q.as_dict()})


def test_brca2_woman_the_breast_decision_is_her_credited_value():
    mt, q = _brca2("female")
    rec = q.reconciliation()
    assert [c["benefit_id"] for c in rec["contributions"]] == [
        "benefit:modeled:carrier_hboc"]
    assert rec["headline_value"] == pytest.approx(mt["evidence_supported_value"])
    t = _text(_render(mt, q))
    assert "prostate" not in t.lower()


def test_brca2_man_prostate_screening_not_the_womans_value():
    mt, q = _brca2("male")
    ids = {r.benefit_id for r in q.results if r.mechanism == "modeled_total"}
    assert "benefit:modeled:carrier_hboc" not in ids
    prim = [r for r in q.results if r.mechanism == "modeled_total"
            and r.economic_identity.aggregation_role.value == "PRIMARY"
            and r.arm == "individual_health"]
    (sel,) = [r for r in prim if "prostate" in r.benefit_id]
    assert sel.benefit_id.startswith("benefit:modeled:carrier_brca2_prostate_")
    # his other decisions are his own rows, never the woman's value: no
    # PRIMARY row reads the breast/ovarian pool
    assert all("hboc" not in r.benefit_id for r in prim)
    # PANCREATIC SURVEILLANCE (2026-09-27): every strategy of Peters 2024 is
    # negative at $100,000/QALY against no screening, so the selected strategy
    # is no screening, a sourced zero -- the only qualified result here, so
    # the qualified total is exactly it; each screening strategy stays visible
    # with its own negative value
    (pz,) = [r for r in prim if "pancreas" in r.benefit_id]
    assert pz.benefit_id.endswith("no_screening") and pz.value == 0.0
    assert q.total() == pz.value == 0.0
    alts = [a for a in mt.get("alternatives") or ()
            if str(a.get("decision_key")) == "pancreatic_surveillance"]
    assert alts and all(float(a.get("nmb")) < 0 for a in alts)
    t = _text(_render(mt, q))
    assert "no screening" in t.lower()
    # the man's own breast pathway is stated in section E with its reason (final correction, 2026-10-23: no economic evaluation of male breast
    # surveillance exists, with the search date); that sentence is the only place "breast" may appear, never as a value
    t_ = re.sub(r"family history of breast", "", t)
    t_ = re.sub(r"BRCA1/2 in a man, breast pathway:.*?\(searched [0-9-]+\)\.", "", t_, flags=re.I)
    assert "breast" not in t_.lower()


def test_brca2_sex_unresolved_branches_are_shown_never_summed_never_zero():
    mt, q = _brca2(None)
    assert mt["evidence_supported_range_if_sex_unresolved"][1] > 0
    mod = [r for r in q.results if r.mechanism == "modeled_total"
           and r.arm == QS.CONTEXT_CONDITIONAL_ARM]
    assert {("female" in " ".join(r.conditions)) for r in mod} == {True, False}
    # neither branch reaches any total, and the missing sex is not a zero
    assert q.total() is None
    assert all(not r.headline_eligible for r in mod)
    b = q.bucket()
    assert b["assumption_driven_total"] is None
    t = _text(_render(mt, q))
    assert "only if the person is female" in t and "only if the person is male" in t
    assert "Not available" in t
    for r in mod:
        assert r.value is not None and "CONTEXT CONDITIONAL" in t
