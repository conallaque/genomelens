# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§37/§42: one source of economic truth across the rendered artifacts.

Over the §62 reference scenario, every dollar figure in report.html,
economic_analysis.html and economics.html is either the value of a canonical
result with its state printed nearby, or an allowlisted true price with a
written reason; and every canonical result appears in some artifact. A
figure that is neither is printed outside the qualification gate.
"""
from __future__ import annotations

import pytest


@pytest.fixture(scope="module")
def run():
    from tools.econ_reference_scenario import artifacts, build
    b = build()
    return b, artifacts(b)


def test_every_dollar_figure_is_canonical_or_a_stated_price(run):
    from tools.econ_parity import audit
    a = audit(*run)
    assert a["unmatched"] == [], "\n".join(
        f"[{r['artifact']}] {r['value']:,.0f}: {r['context']}"
        for r in a["unmatched"])


def test_every_canonical_result_is_rendered(run):
    from tools.econ_parity import audit
    assert audit(*run)["unrendered_results"] == []


def test_the_audit_sees_canonical_figures_in_every_artifact(run):
    from tools.econ_parity import audit
    for name, counts in audit(*run)["artifacts"].items():
        assert counts["CANONICAL"] > 0, name


def test_a_planted_unqualified_figure_is_caught(run):
    """Anti-vacuity: the check must fail on the thing it exists to catch."""
    from tools.econ_parity import audit
    built, arts = run
    planted = dict(arts)
    planted["economic_analysis.html"] = arts["economic_analysis.html"].replace(
        "</body>", "<p>Projected lifetime saving $12,345</p></body>")
    got = [r["value"] for r in audit(built, planted)["unmatched"]]
    assert 12345.0 in got


def test_every_allowlisted_price_states_its_reason(run):
    from tools.econ_parity import price_allowlist
    for value, reason in price_allowlist(run[0]).items():
        assert value > 0 and len(reason) > 15, (value, reason)
