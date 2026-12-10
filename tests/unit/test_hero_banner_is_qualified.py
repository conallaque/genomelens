# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§40: a headline tile may state only the qualified headline.

The report's economics hero banner showed "Modeled return 25.5x" and
"Overall verdict: Worth doing -- and it saves money" beside a canonical set
in which nothing qualified: both came from the pooled model, which the set
classifies as unresolved. In personal mode it also printed an employer's
per-employee value. Found by running the pipeline on the synthetic chip
fixture.

The first gate asked whether ANY headline qualified, which let a qualified
$100 elsewhere republish the pooled model's verdict, its "worth doing in 89
of every 100 runs" and its number-needed-to-screen lines -- claims about a
result that stayed unresolved. Each claim is now released by its own
result's state: pooled claims by the pooled NMB, the return multiple and
the wait-or-test line by the value of information. Synthetic inputs only.

SINCE 2026-11-29 (project, "fix ALL hidden values that are calculated"; inventory HV-05) the number-needed-to-screen and confidence lines are
shown on an unqualified pooled result WITH the provenance label "Calculated from published data"; the verdict and the return tile stay
out of the hero (a headline-class claim is never released by a label), and a qualified result states its claims without one.
"""
from __future__ import annotations

import re

import pytest

from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
from econ.qualification.perspective import Perspective


def _report(mode, voi):
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(mode)
    try:
        return R_.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
            no_ai=True, model="none", economics_result={}, voi_result=voi)
    finally:
        set_active_mode(prev)


@pytest.fixture(scope="module")
def voi():
    """A value-of-information result carrying the three tiles' inputs."""
    return {"available": True,
            "risk_adjusted": {"available": True, "roi_multiple": 25.5},
            "plain_language": {"available": True, "verdict": {
                "headline": "Worth doing — and it saves money",
                "tone": "positive"}},
            "employer_value": {"available": True, "items": [
                "Modeled net monetary benefit: $2,550 per employee tested"]},
            "real_option": {"available": True, "recommendation":
                            "Deferring ~5 years costs more than it saves"},
            # A pooled NMB WITH a value, unresolved -- the production case.
            # Without it, a gate that ignored the state would pass here.
            "pooled_economics": {"available": True, "cea": {
                "inmb": 5173.0, "incremental_qaly": 0.0,
                "incremental_cost": -5173.0, "cost_averted": 5173.0},
                "plain": {
                "available": True,
                "verdict": {"headline": "Worth doing — and it saves money",
                            "tone": "positive"},
                "number_needed_to_screen": [{
                    "condition": "CAD", "number_needed_to_screen": 33,
                    "plain": "About 1 in 33 people like you who act would "
                             "avoid a heart attack or stroke"}],
                "confidence": {"available": True, "n_in_100": 89}}}}


#: The pooled verdict is a headline-class claim: it stays out unless the pooled result is qualified (the label is no license to lead with it).
VERDICT_CLAIMS = ("Worth doing",)
#: The number needed to screen and the confidence line are probability claims about the pooled result: since 2026-11-29 they are shown, marked
#: "Calculated from published data", when that result is not evidence-qualified (inventory HV-05).
LABELED_CLAIMS = ("1 in 33", "89 of every 100 runs")
POOLED_CLAIMS = VERDICT_CLAIMS + LABELED_CLAIMS
VOI_CLAIMS = ("25.5×", "Deferring ~5 years")
_LABEL = "Calculated from published data"


def _each_labeled(t):
    """Every labeled probability claim sits beside the provenance label (within a few hundred characters)."""
    for claim in LABELED_CLAIMS:
        i = t.find(claim)
        assert i >= 0, claim
        assert _LABEL in t[max(0, i - 700): i + 900], claim


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_no_unqualified_return_or_verdict_in_a_personal_report(voi):
    """UNQUALIFIED_CE_PROBABILITY_IN_PERSONAL_MODE = 0 and
    UNQUALIFIED_NNS_IN_PERSONAL_MODE = 0, with the rest of the banner."""
    t = _text(_report(ExecutionMode.PERSONAL_LOCAL, voi))
    for claim in VERDICT_CLAIMS + VOI_CLAIMS:
        assert claim not in t, claim
    _each_labeled(t)
    assert "per employee tested" not in t
    assert "not shown in a personal report" in t


def test_the_banner_says_no_quantity_qualifies(voi):
    t = _text(_report(ExecutionMode.PERSONAL_LOCAL, voi))
    i = t.find("Qualified personal medical value")
    assert i >= 0 and "NOT AVAILABLE" in t[i:i + 60]


def _with_results(monkeypatch, *results):
    """Run the report against a canonical set holding `results` in place of
    the fixture's pooled and value-of-information rows."""
    from econ import qualified_surface as qs
    real = qs.collect

    def collect(**kw):
        q = real(**kw)
        ids = {r.benefit_id for r in results}
        return qs.QualifiedEconomics(
            tuple(r for r in q.results if r.benefit_id not in ids) + results,
            q.surfaces_present, q.surfaces_suppressed)
    monkeypatch.setattr(qs, "collect", collect)


def _qualified(bid, value, quantity="NMB"):
    from econ.double_counting import (AggregationRole, EconomicConstruct,
                                      EconomicIdentity, IdentitySource)
    from econ.economic_result import DimensionStatus
    from econ.economic_result import EconomicResultGateway as G
    return G.build(
        quantity, value, "USD", benefit_id=bid, arm="individual_health",
        beneficiary="individual",
        dimensions=[DimensionStatus(d, True, "published", "fixture")
                    for d in G.required_dimensions(quantity)],
        economic_identity=EconomicIdentity(
            economic_pathway_id=bid, intervention_id=f"i::{bid}",
            clinical_outcome_id=f"o::{bid}",
            economic_construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
            aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
        identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)


def test_an_unrelated_qualified_headline_releases_no_pooled_claim(
        voi, monkeypatch):
    """The gate this file used to pin: a qualified $100 on another pathway
    brought back "25.5x" and the pooled verdict. It now brings back only
    its own figure."""
    _with_results(monkeypatch, _qualified("benefit:t:unrelated", 100.0))
    t = _text(_report(ExecutionMode.PERSONAL_LOCAL, voi))
    for claim in VERDICT_CLAIMS + VOI_CLAIMS:
        assert claim not in t, claim
    _each_labeled(t)      # the pooled result is still unqualified, so its probability claims are shown WITH the label
    i = t.find("the reconciled headline; its contributions are listed")
    assert i >= 0 and "$100" in t[max(0, i - 80):i]
    assert "No quantity qualifies" not in t


def test_a_qualified_pooled_result_releases_its_own_claims(voi, monkeypatch):
    """QUALIFIED_CE_PROBABILITY_VISIBLE and QUALIFIED_NNS_VISIBLE. Also the
    anti-vacuity half of every 'absent' above: the fixture reaches the
    lines, so their absence is the gate's doing."""
    from report.renderers import POOLED_NMB_ID
    _with_results(monkeypatch, _qualified(POOLED_NMB_ID, 5_000.0))
    t = _text(_report(ExecutionMode.PERSONAL_LOCAL, voi))
    for claim in POOLED_CLAIMS:
        assert claim in t, claim
    for claim in LABELED_CLAIMS:      # qualified: stated without the label
        i = t.find(claim)
        assert _LABEL not in t[max(0, i - 300): i + 300], claim
    for claim in VOI_CLAIMS:
        assert claim not in t, claim


def test_a_qualified_information_value_releases_its_own_claims(
        voi, monkeypatch):
    from report.renderers import VOI_ID
    _with_results(monkeypatch, _qualified(VOI_ID, 900.0))
    t = _text(_report(ExecutionMode.PERSONAL_LOCAL, voi))
    for claim in VOI_CLAIMS:
        assert claim in t, claim
    for claim in VERDICT_CLAIMS:
        assert claim not in t, claim
    _each_labeled(t)      # a qualified information value does not qualify the pooled result: its claims keep the label


def test_a_qualified_claim_needs_a_value(voi, monkeypatch):
    """Evidence-qualified with no value is not a figure to restate."""
    from report.renderers import POOLED_NMB_ID
    _with_results(monkeypatch, _qualified(POOLED_NMB_ID, None))
    t = _text(_report(ExecutionMode.PERSONAL_LOCAL, voi))
    for claim in VERDICT_CLAIMS:
        assert claim not in t, claim
    _each_labeled(t)      # evidence-qualified with no value does not release the claims unmarked
