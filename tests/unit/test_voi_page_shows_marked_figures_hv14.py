# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value-of-information page shows its figures, marked, when the value is priced but not evidence-qualified (inventory HV-14, owner 2026-11-29).

Before: `voi_state(...)["established"]` False dropped the acceptability curve, the personalized block (with no word) and the extended framings,
and replaced the headline cards with one "not available" statement. Now:
  * priced but not evidence-qualified: the cards, the curve and the framings print under ONE caveat line that carries the provenance label
    "Calculated from published data", the state's own reason and "never added to a total or read as a headline";
  * nothing priced (or no model): the figure the analysis could compute is the test cost set against nothing, so the page says that in words
    (an inability, not a hidden value) and prints no figure;
  * a block that cannot be built says why instead of vanishing (the personalized panels).
Synthetic reference scenarios only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

_LABEL = "Calculated from published data"


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


@pytest.fixture(scope="module")
def priced_unqualified():
    from tools.econ_reference_scenario import POOLED_GENE, build
    return build(pooled_gene=POOLED_GENE)["voi_result"]


@pytest.fixture(scope="module")
def nothing_priced():
    from tools.econ_reference_scenario import build
    return build()["voi_result"]


def test_the_fixtures_are_the_two_states_under_test(priced_unqualified, nothing_priced):
    from econ.qualification.qualified_surface import NO_PRICED_VOI, UNQUALIFIED_VOI, voi_state
    a, b = voi_state(priced_unqualified), voi_state(nothing_priced)
    assert not a["established"] and a["reason"] == UNQUALIFIED_VOI
    assert not b["established"] and b["reason"] == NO_PRICED_VOI


def test_a_priced_but_unqualified_value_prints_its_figures_under_one_labeled_caveat(priced_unqualified):
    from report.pages.economics.voi import build_voi_html
    html = build_voi_html(priced_unqualified)
    t = _text(html)
    assert _LABEL in t and "NOT ESTABLISHED" in t
    assert "the VOI block reports an analysis basis, not an evidence qualification" in t, "the state's own reason sits in the caveat"
    assert "never added to a total or read as a headline" in t
    assert "Expected value of your genome" in t and "Marginal value of upgrading chip" in t
    assert "<svg" in html and "Cost-effectiveness acceptability curve" in t
    assert "Extended economic framings" in t
    # beside the caveat, readable without hover
    assert "title=" not in "".join(re.findall(r'<span class="prov-label"[^>]*>', html))
    # the label comes before the figures it marks
    assert t.index(_LABEL) < t.index("Expected value of your genome")
    # the old withheld statement is gone for this state
    assert "No expected value, interval" not in t


def test_the_figures_are_the_models_own_not_a_rewritten_number(priced_unqualified):
    from report.pages.economics.voi import _m, build_voi_html
    t = _text(build_voi_html(priced_unqualified))
    mean = priced_unqualified.get("voi_expost_mean", priced_unqualified.get("voi_expost_point", 0))
    assert _m(mean) in t, "the card prints the model's mean as it computed it"


def test_the_personalized_block_prints_or_says_why_it_did_not(priced_unqualified):
    from report.pages.economics.voi import _personalized_block_html, build_voi_html
    assert "Personalized value of information: not computed (the model built no personal frontier for this genome)" in _text(build_voi_html(priced_unqualified))
    assert _personalized_block_html({"available": False, "reason": "no strategies priced"}, True).count("no strategies priced") == 1
    assert _personalized_block_html(None, False) == "", "the headline already says there is nothing to value"


def test_with_nothing_priced_the_page_says_so_and_prints_no_figure(nothing_priced):
    from report.pages.economics.voi import build_voi_html
    html = build_voi_html(nothing_priced)
    t = _text(html)
    assert "NOT AVAILABLE" in t
    assert "no finding in the value-of-information model carries a priced value" in t
    assert "Expected value of your genome" not in t and "<svg" not in html
    assert _LABEL not in t, "no figure is printed, so nothing is marked"


def test_an_established_value_needs_no_label(priced_unqualified, monkeypatch):
    """The anti-vacuity half: when the canonical set establishes the value the page is as it was, with no caveat line."""
    import econ.qualification.qualified_surface as qs
    from report.pages.economics.voi import build_voi_html
    mean = priced_unqualified.get("voi_expost_mean", priced_unqualified.get("voi_expost_point", 0))
    monkeypatch.setattr(qs, "voi_state", lambda v: {"established": True, "value": float(mean), "ci": (mean - 1.0, mean + 1.0), "reason": "",
                                                    "statement": "Value of information: established"})
    t = _text(build_voi_html(priced_unqualified))
    # the value-of-information caveat line is gone; another panel on the page (the sequencing decision's parts) may carry labels of its own
    assert "a model output of the value-of-information analysis" not in t and "NOT ESTABLISHED" not in t and "Expected value of your genome" in t
