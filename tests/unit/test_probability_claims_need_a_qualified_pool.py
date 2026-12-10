# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A probability claim about a pooled result that is not evidence-qualified is shown, marked, and never hidden or put in a headline.

HISTORY. This file pinned the opposite until 2026-11-29: P(cost-effective), P(cost-saving), "N of M simulations", the CEAC-at-$0 line and
number-needed-to-screen are claims ABOUT the pooled result, and every economics page replaced them with "not stated: the pooled result it
describes is unresolved" unless that result was evidence-qualified. The project's ruling of 2026-11-29 ("fix ALL hidden values that are
calculated"; then "visible but marked as computed but not based on published data ... the whole point of the calculations was to show it")
reversed the gate (inventory entry HV-05). The one predicate is still `report.econ_anchor.ratio_released`, which the renderers and the parity
audit both read, so they cannot disagree; what it releases has changed:

  * a claim on an UNQUALIFIED pool is released WITH the provenance label "Calculated from published data" beside it, and the audit
    requires that label in the claim's own row (`UNLABELED_PROBABILITY`);
  * a claim on a QUALIFIED pool needs no label;
  * a claim whose simulation drew the same net monetary benefit every time (a zero-width interval at a value that is not zero) is an
    inability, said in words: a share of draws of a model with no uncertainty is 0% or 100% by construction;
  * a claim in a headline role is still refused (`WRONG_HEADLINE_ELIGIBILITY`): the label is not a license to lead with it.

The fixture is the reference scenario with one pooled APOE finding, so the pool is populated and the PSA runs. Synthetic inputs only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from core.privacy_mode import ExecutionMode, active_mode, set_active_mode

#: Every shape a stated probability claim takes on these artifacts.
_CLAIM = re.compile(
    r"P\(cost-(?:effective|saving)\)\s*<?\w*>?\s*[\d.]+%"
    r"|[\d,]+ of [\d,]+ (?:modeled )?simulations"
    r"|of the same draws|of every 100 runs|At a \$0 threshold"
    r"|\d+(?:\.\d+)?% cost-effective|1 in [\d,]+ people")

_LABEL = "Calculated from published data"
_ECON_PAGES = ("economic_analysis.html", "economics.html", "economics-findings-first.html")


def _text(h):
    h = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", h, flags=re.S | re.I)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _render(b):
    from report.findings_first import render_findings_first
    from tools.econ_reference_scenario import artifacts
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        arts = dict(artifacts(b))
        arts["economics-findings-first.html"] = render_findings_first(
            b["payload"])
    finally:
        set_active_mode(prev)
    return arts


def _audit(b, arts):
    from tools import econ_parity as ep
    arts = dict(arts)
    ff = arts.pop("economics-findings-first.html")
    return ep.audit(b, arts, detail={"economics-findings-first.html": ff})


@pytest.fixture(scope="module")
def pooled():
    from tools.econ_reference_scenario import POOLED_GENE, build
    return build(pooled_gene=POOLED_GENE)


@pytest.fixture(scope="module")
def pooled_arts(pooled):
    return _render(pooled)


def test_the_pool_is_populated_and_sampled(pooled):
    """Anti-vacuity: the PSA ran and carries probabilities to show."""
    u = pooled["payload"].uncertainty
    assert pooled["payload"].reference_case.available is True
    assert u.psa_available and u.psa_iterations > 0
    assert isinstance(u.probability_cost_effective, float)
    assert u.probability_claims_qualified is False


def test_every_unqualified_probability_claim_is_shown_and_none_is_withheld(pooled_arts):
    """Shown on every economics page and on the main report's hero, and the old 'not stated: the pooled result it describes is unresolved'
    wording is gone from all of them."""
    import report.econ_anchor as ea
    for name, h in pooled_arts.items():
        t = _text(h)
        assert ea.PROBABILITY_WITHHELD not in t, name
        if name in _ECON_PAGES:
            assert _CLAIM.search(t), (name, "the claim must be shown")
    assert _CLAIM.search(_text(pooled_arts["report.html"])), "the hero's number needed to screen and confidence lines are shown too"


def test_each_claim_sits_beside_its_label_not_a_page_away(pooled_arts):
    """'Beside its caveat, readable without hover' (the project's rule): the label is within a few hundred characters of every claim, as words."""
    for name, h in pooled_arts.items():
        t = _text(h)
        for m in _CLAIM.finditer(t):
            near = t[max(0, m.start() - 700): m.end() + 700]
            assert _LABEL in near, (name, m.group(0), near[:200])
        assert "title=" not in "".join(re.findall(r'<span class="prov-label"[^>]*>', h))


def test_the_labeled_artifacts_pass_parity(pooled, pooled_arts):
    a = _audit(pooled, pooled_arts)
    assert a["unmatched"] == [], a["unmatched"][:3]
    assert a["unrendered_ratios"] == []
    assert not [f for f in a["failures"] if f["code"] == "UNLABELED_PROBABILITY"], a["failures"][:3]
    for gate in ("ENTITY_LEVEL_PARITY", "SIGN_SENSITIVE_PARITY", "RATIO_PARITY"):
        assert a["gates"][gate] == "PASS", gate


def test_the_audit_requires_the_label_beside_a_probability_on_an_unqualified_pool(pooled, pooled_arts):
    """Negative case: the same pages with the label taken out fail, as UNLABELED_PROBABILITY, in the ratio gate."""
    arts = {k: re.sub(r'<span class="prov-label"[^>]*>' + re.escape(_LABEL) + r"</span>", "", v) for k, v in pooled_arts.items()}
    assert all(_LABEL not in _text(v) for v in arts.values())
    a = _audit(pooled, arts)
    fails = [f for f in a["failures"] if f["code"] == "UNLABELED_PROBABILITY"]
    assert fails, "an unlabeled probability on an unqualified pool must fail the audit"
    assert a["gates"]["RATIO_PARITY"] == "FAIL"


def test_a_probability_in_a_headline_role_still_fails(pooled, pooled_arts):
    """The label is not a license to lead with the claim: a probability presented as THE headline is refused."""
    arts = dict(pooled_arts)
    html = arts["economic_analysis.html"]
    m = re.search(r'<span data-econ-key="[^"]*" data-econ-id="[^"]*" data-econ-q="P_COST_EFFECTIVE"', html)
    assert m, "the page must anchor P(cost-effective)"
    arts["economic_analysis.html"] = html[:m.start()] + html[m.start():m.end()].replace("<span ", '<span data-econ-role="headline" ', 1) + html[m.end():]
    a = _audit(pooled, arts)
    assert any(f["code"] == "WRONG_HEADLINE_ELIGIBILITY" for f in a["failures"]), a["failures"][:3]


def test_a_simulation_that_drew_one_value_prints_no_share_and_says_why(pooled):
    """Degenerate input: a zero-width interval at a non-zero value (every draw the same) is an inability, not a hidden value; the audit
    does not demand a figure the page cannot honestly state."""
    import report.econ_anchor as ea
    b = dict(pooled)
    payload = pooled["payload"]
    u = payload.uncertainty
    saved = (u.nmb_ci_low, u.nmb_ci_high)
    u.nmb_ci_low = u.nmb_ci_high = 7_000.0
    try:
        assert ea.probability_claims_degenerate(payload)
        arts = _render(b)
        for name in _ECON_PAGES:
            t = _text(arts[name])
            assert not [m.group(0) for m in _CLAIM.finditer(t) if "simulations" in m.group(0) or "P(cost" in m.group(0)], name
            assert ea.PROBABILITY_INABILITY.split(":")[0] in t, name
        a = _audit(b, arts)
        assert a["unrendered_ratios"] == []
    finally:
        u.nmb_ci_low, u.nmb_ci_high = saved


def test_qualified_ce_probability_visible_and_needs_no_label(pooled, monkeypatch):
    """A qualified pooled NMB releases the statements, derived by the payload itself, and they carry no label."""
    from test_hero_banner_is_qualified import _qualified, _with_results
    from econ.qualified_surface import POOLED_NMB_ID
    from report.payload import build_report_payload
    _with_results(monkeypatch, _qualified(POOLED_NMB_ID, 5_000.0))
    b = dict(pooled)
    b["payload"] = build_report_payload(
        pooled["economics_result"], pooled["voi_result"],
        pooled.get("personal_econ") or {}, {},
        substitution_econ=pooled.get("substitution_econ"),
        reproductive_econ=pooled.get("reproductive_econ"))
    assert b["payload"].uncertainty.probability_claims_qualified is True
    arts = _render(b)
    for name in _ECON_PAGES:
        t = _text(arts[name])
        assert _CLAIM.search(t), name
        assert "Calculated from published data a simulation" not in t, name
