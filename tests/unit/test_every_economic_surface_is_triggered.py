# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every economic surface is triggered on purpose, and carries its state.

A parity audit that finds nothing unmatched proves little on a page where a
surface never rendered. Each test below builds a synthetic input that makes
one surface appear, checks that it did (anti-vacuity), and checks the state
it carries and that it stays out of the headline. The qualified and
unqualified hero, and the unavailable value of information, are triggered in
test_hero_banner_is_qualified.py and test_voi_is_one_canonical_state.py.

Synthetic inputs only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
from econ import value_of_information as voi
from econ.qualified_surface import collect, economic_state


def _text(h):
    h = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", h, flags=re.S | re.I)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _report(voi_result, economics_result=None, **kw):
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        return R_.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
            no_ai=True, model="none",
            economics_result=economics_result or {}, voi_result=voi_result,
            **kw)
    finally:
        set_active_mode(prev)


BRCA2 = {"finding": "BRCA2 pathogenic (planted)", "gene": "BRCA2",
         "category": "Genotype", "confidence": "high",
         "coi_key": "BreastOvarian"}


@pytest.fixture(scope="module")
def pathogenic():
    econ = {"findings_with_economics": [BRCA2]}
    cvr = {"available": True, "buckets": {"actionable": [
        {"gene": "BRCA1", "significance": "Pathogenic",
         "zygosity": "heterozygous"}]}}
    v = voi.analyze_value_of_information(
        economics_result=econ, clinical_variants_result=cvr,
        input_type="wgs", seed=7, n_mc=200,
        # observed, so the BRCA lifetime risk converts (audit round 7)
        person={"sex": "female", "age": 40})
    return econ, cvr, v


# ── pathogenic findings ───────────────────────────────────────────────────────

def test_a_pathogenic_finding_enters_the_pool_unresolved(pathogenic):
    from report.payload import build_report_payload
    econ, cvr, v = pathogenic
    p = build_report_payload(econ, v, {}, {})
    names = [n for c in p.condition_results for n in c.contributing_findings]
    assert any("BRCA1" in n for n in names), names          # triggered
    assert p.reference_case.available is True
    q = collect(economics_result=econ, voi_result=v)
    (nmb,) = [r for r in q.results
              if r.benefit_id == "benefit:pooled:net_monetary_benefit"]
    assert economic_state(nmb) == "UNRESOLVED"
    assert not nmb.headline_eligible
    # the pooled NMB never reaches the headline, whatever else qualifies
    assert nmb.benefit_id not in {c["benefit_id"] for c in
                                  q.reconciliation()["contributions"]}


# ── family cascade ────────────────────────────────────────────────────────────

def test_the_family_cascade_proxy_renders_as_a_different_beneficiary(
        pathogenic):
    _econ, _cvr, v = pathogenic
    assert v["cascade_value"]["n_cascade_findings"] >= 1       # triggered
    t = _text(_report(v))
    i = t.find("Family cascade testing (indicative proxy)")
    assert i >= 0
    block = t[i:i + 900]
    assert "DIFFERENT BENEFICIARY · UNQUALIFIED PROXY" in block
    assert "not added to any total" in block
    assert "individual value)" not in block


# ── cost of inaction: unreachable today, gated when reached ──────────────────

def test_cost_of_inaction_is_unreachable_from_the_producer(pathogenic):
    """UNREACHABLE_CURRENTLY: the block reads pooled_economics["findings"],
    which no producer writes."""
    assert "findings" not in pathogenic[2]["pooled_economics"]


def _inaction_voi(pathogenic):
    v = dict(pathogenic[2])
    v["pooled_economics"] = dict(v["pooled_economics"], findings=[
        {"label": "Planted pooled finding", "nmb": 4_321.0}])
    return v


def test_cost_of_inaction_stays_hidden_while_the_pool_is_unresolved(
        pathogenic):
    assert "Cost of inaction" not in _text(_report(_inaction_voi(pathogenic)))


def test_cost_of_inaction_renders_for_a_qualified_pool(pathogenic,
                                                       monkeypatch):
    """Anti-vacuity for the test above: the planted row reaches the block
    once the pooled result is qualified."""
    from econ.qualified_surface import POOLED_NMB_ID
    from test_hero_banner_is_qualified import _qualified, _with_results
    _with_results(monkeypatch, _qualified(POOLED_NMB_ID, 5_000.0))
    t = _text(_report(_inaction_voi(pathogenic)))
    assert "Cost of inaction" in t and "$4,321" in t


# ── replacement and reproductive: other beneficiaries, never booked ──────────

@pytest.fixture(scope="module")
def scenario():
    from tools.econ_reference_scenario import build
    return build()


def test_replacement_testing_is_a_payer_value_outside_the_headline(scenario):
    q = scenario["qualified"]
    (r,) = [x for x in q.results if x.benefit_id == "benefit:replace:testing"]
    assert r.value and r.value > 0                           # triggered
    assert r.beneficiary == "payer"
    assert economic_state(r) == "DIFFERENT_BENEFICIARY"
    assert not r.headline_eligible
    rec = q.reconciliation()
    assert all(c.get("benefit_id") != r.benefit_id
               for c in rec["contributions"])


def test_the_reproductive_arm_is_visible_and_never_booked(scenario):
    q = scenario["qualified"]
    rows = [x for x in q.results
            if x.benefit_id.startswith("benefit:reproductive:")]
    assert rows                                              # triggered
    for r in rows:
        assert r.arm == "reproductive"
        assert r.beneficiary == "prospective_child"
        assert economic_state(r) == "DIFFERENT_BENEFICIARY"
        assert not r.headline_eligible
    from tools.econ_reference_scenario import artifacts
    t = _text(artifacts(scenario)["report.html"])
    assert rows[0].benefit_id in t
