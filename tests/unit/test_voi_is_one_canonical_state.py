# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value of information is stated once, from the canonical set, everywhere.

With every finding refused, the ex-post "value of the genome" is the test cost
set against nothing: -$599 on a whole genome, -$100 on a chip, with a 95%
interval of zero width. The AI prompt, the chat context, the run log and the
VOI section each formatted that raw mean themselves, and the narrative
guardrail passed it because the number was in the source data. They now print
`econ.qualified_surface.voi_state`, which states a dollar figure only when the
canonical VOI result is evidence-qualified and an interval only when it has
width. Synthetic rows only.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from econ import qualified_surface as qs
from econ import value_of_information as voi
from econ.qualification.perspective import Perspective
from report.payload import build_report_payload
from report.renderers import build_voi_html
from tools.dev.pipeline_source import run_source

REFUSED = {"finding": "Planted refused carrier", "category": "Genotype",
           "confidence": "high",
           "not_valued_reason": "planted refusal for the test"}
PRICED = {"finding": "BRCA2 pathogenic", "category": "Genotype",
          "confidence": "high"}

#: The shapes a raw ex-post figure takes once formatted.
_FAKE = re.compile(r"(?:[-−]\$|\$-)\s?(?:100|599)\b")
#: A dollar interval -- not the "95% CI 0.43-1.02" of a cited hazard ratio.
_DOLLAR_CI = re.compile(r"95% CI [-\u2212]?\$")


#: Framings that restate the value of information as dollars.
DERIVED = ("Option value of waiting", "Return multiple",
           "Marginal value of upgrading chip")


def _voi(rows, input_type="chip"):
    return voi.analyze_value_of_information(
        economics_result={"findings_with_economics": rows},
        input_type=input_type, seed=7, n_mc=200)


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


@pytest.fixture(scope="module")
def empty():
    return _voi([REFUSED])


def _surfaces(v):
    """Every consumer the brief names, as text."""
    from analyze import _build_module_context
    from tools.chat import _summarise_context
    econ = {"findings_with_economics": [REFUSED]}
    return {
        "ai": _build_module_context(voi_result=v),
        "chat": _summarise_context(Path("/nonexistent/tier1.json"),
                                   voi_result=v),
        "html": _text(build_voi_html(v)),
        "payload": str(build_report_payload(econ, v, {}, {})
                       .value_of_information),
    }


def test_the_fixture_is_the_fake_figure(empty):
    """Anti-vacuity: the raw fields still hold the test cost against nothing
    and a zero-width interval, so their absence below is the fix's doing."""
    assert empty["voi_expost_mean"] == -100
    assert empty["voi_ci_low"] == empty["voi_ci_high"] == -100
    assert not any(not r["econ_inert"] for r in empty["nmb_rows"])


def test_unqualified_voi_rendered_as_dollar_value_is_zero(empty):
    for name, text in _surfaces(empty).items():
        assert not _FAKE.search(text), (name, _FAKE.search(text))
        assert not _DOLLAR_CI.search(text), name


def test_every_consumer_prints_the_one_statement(empty):
    st = qs.voi_state(empty)
    assert st["established"] is False and st["value"] is None
    assert st["reason"] == qs.NO_PRICED_VOI
    for name, text in _surfaces(empty).items():
        assert "Value of information: not established" in text, name
        assert qs.NO_PRICED_VOI in text, name


def test_a_priced_but_unqualified_voi_is_shown_marked_and_never_as_an_established_value():
    """Owner, 2026-11-29 (inventory HV-14): a model output of the value-of-information analysis is shown under one caveat line that carries
    the provenance label and the state's reason; it was hidden. It is still not an established value: the page says so beside it."""
    v = _voi([PRICED, REFUSED])
    assert v["voi_expost_mean"] > 0                    # a real model output
    st = qs.voi_state(v)
    assert st["established"] is False
    assert st["reason"] != qs.NO_PRICED_VOI
    html = _text(build_voi_html(v))
    label = "Calculated from published data"
    assert "Value of information: not established" in html and "NOT ESTABLISHED" in html
    assert label in html and "never added to a total or read as a headline" in html
    assert "Expected value of your genome" in html and f"${v['voi_expost_mean']:,.0f}" in html
    assert html.index(label) < html.index("Expected value of your genome"), "the label comes before the figure it marks"
    for framing in DERIVED:
        if framing in html:
            assert html.index(label) < html.index(framing), framing


def test_the_canonical_row_carries_the_same_reason(empty):
    (r,) = qs.from_voi(empty)
    assert r.value is None
    assert qs.NO_PRICED_VOI in r.reason
    assert qs.economic_state(r) == "INFORMATION_ONLY"


def _qualified_voi(monkeypatch, value):
    from econ.double_counting import (
        AggregationRole,
        EconomicConstruct,
        EconomicIdentity,
        IdentitySource,
    )
    from econ.economic_result import DimensionStatus
    from econ.economic_result import EconomicResultGateway as G
    bid = "benefit:meta:value_of_information"
    r = G.build("VOI", value, "USD", benefit_id=bid, arm="individual_health",
                beneficiary="individual",
                dimensions=[DimensionStatus(d, True, "published", "fixture")
                            for d in G.required_dimensions("VOI")],
                economic_identity=EconomicIdentity(
                    economic_pathway_id=bid, intervention_id=f"i::{bid}",
                    clinical_outcome_id=f"o::{bid}",
                    economic_construct=(
                        EconomicConstruct.VALUE_OF_INFORMATION_EX_POST),
                    aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
                identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)
    monkeypatch.setattr(qs, "from_voi", lambda v: [r])


def test_a_qualified_voi_is_stated_with_its_interval(monkeypatch):
    """Anti-vacuity for every 'not established' above: the path that states
    a figure exists, and the section renders it."""
    _qualified_voi(monkeypatch, 900.0)
    v = dict(_voi([PRICED]), voi_ci_low=100, voi_ci_high=1700)
    st = qs.voi_state(v)
    assert st["established"] and st["ci"] == (100.0, 1700.0)
    assert st["statement"] == ("Value of information: $900 "
                               "(95% CI $100 to $1,700)")
    html = _text(build_voi_html(v))
    assert "$900" in html and "95% CI $100 – $1,700" in html
    for framing in DERIVED:
        assert framing in html, framing


def test_a_valued_but_unqualified_voi_is_not_established(monkeypatch):
    """A figure is not a qualification: a VOI row carrying a value with its
    comparator unestablished states no dollar value."""
    from econ.economic_result import DimensionStatus, Unestablished
    from econ.economic_result import EconomicResultGateway as G
    # a figure no other line of the page carries (the budget table prints the registry's $900 offset since 2026-11-19, L4-04)
    r = G.build("VOI", 937.0, "USD",
                benefit_id="benefit:meta:value_of_information",
                arm="individual_health", beneficiary="individual",
                dimensions=[DimensionStatus(
                    d, False, "missing", "no comparator",
                    unestablished_reason=Unestablished.NOT_MODELLED)
                    for d in G.required_dimensions("VOI")])
    monkeypatch.setattr(qs, "from_voi", lambda v: [r])
    v = dict(_voi([PRICED]), voi_ci_low=100, voi_ci_high=1700)
    assert qs.voi_state(v)["established"] is False
    assert "$937" not in _text(build_voi_html(v))


def test_voi_fake_zero_width_ci_is_zero_even_when_established(monkeypatch):
    _qualified_voi(monkeypatch, 900.0)
    v = dict(_voi([PRICED]), voi_ci_low=900, voi_ci_high=900)
    st = qs.voi_state(v)
    assert st["ci"] is None
    assert "interval not characterized" in st["statement"]
    html = _text(build_voi_html(v))
    assert not _DOLLAR_CI.search(html)
    assert "interval not characterized" in html


def test_a_refused_row_is_not_printed_as_zero(empty):
    html = _text(build_voi_html(empty))
    i = html.find(REFUSED["finding"])
    assert i >= 0
    row = html[i:i + 60]
    assert "not valued" in row and "$0" not in row


def test_the_acceptability_curve_waits_on_the_value(empty):
    """P(net benefit > 0) of the test cost against nothing is 0 at every
    threshold: a curve about a value that does not exist."""
    assert empty.get("ceac")
    assert "acceptability curve" not in _text(build_voi_html(empty))


def test_the_personalized_panels_wait_on_the_value(empty):
    from tools.cohort_simulator import personalize_for_report
    out = personalize_for_report(empty, age=45.0)
    assert out["available"] is False
    assert "not established" in out["reason"]


def test_the_run_log_prints_the_state_not_the_mean():
    src = run_source()
    i = src.index("Value of Information ({_input_type})")
    assert "voi_state" in src[i - 200:i + 200]
    assert "voi_expost_mean" not in src[i - 200:i + 200]
