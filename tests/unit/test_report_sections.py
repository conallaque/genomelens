# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§34: the qualified panel is sectioned A-G from the canonical set alone.

A  qualified personal medical value (the reconciled headline)
B  additional individual-health model outputs
C  potential life-years and QALYs
D  future testing and replacement (payer)
E  reproductive and family planning
F  value of information
G  the qualification ledger, with every column §35 lists

No total is stated across sections. Synthetic inputs only.
"""
from __future__ import annotations

import re

import pytest

from econ.qualification.perspective import Perspective

LETTERS = "ABCDEFG"


@pytest.fixture(scope="module")
def html():
    from report.renderers import build_qualified_economics_html
    from tools.econ_reference_scenario import build
    return build_qualified_economics_html(build()["qualified"])


def _sections(html: str) -> dict[str, str]:
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    marks = [(m.start(), m.group(1)) for m in
             re.finditer(r"\b([A-G])\. [A-Z][a-z]", t)]
    out = {}
    for i, (pos, letter) in enumerate(marks):
        end = marks[i + 1][0] if i + 1 < len(marks) else len(t)
        out.setdefault(letter, t[pos:end])
    return out


def test_all_seven_sections_are_present_in_order(html):
    s = _sections(html)
    assert list(s) == list(LETTERS)


def _credited_rows():
    """The decision-model rows the scenario's own producer calls
    evidence-supported: selected, priced, every input sourced. Derived from
    the modeled total, independently of the renderer (2026-09-27)."""
    from econ.modeled_total import EVIDENCE_SUPPORTED
    from tools.econ_reference_scenario import build
    mt = build()["voi_result"]["modeled_total"]
    return [d for d in mt["decisions"] if d["status"] in EVIDENCE_SUPPORTED
            and d.get("nmb") is not None and not d.get("today_missing")]


def test_each_category_lands_in_its_section(html):
    s = _sections(html)
    # A: the reconciled headline is exactly those rows, summed once, and each
    # is listed where it is counted (before the decision models reached the
    # ledger this section read NOT AVAILABLE)
    rows = _credited_rows()
    assert rows, "anti-vacuity"
    assert f"${sum(float(d['nmb']) for d in rows):,.0f} from {len(rows)} " \
           f"reconciled contribution(s)" in s["A"]
    assert "NOT AVAILABLE" not in s["A"]
    for d in rows:
        entry = f"{d['label']} &middot; NMB"      # the exact rendered entry
        assert entry in s["A"], d["decision"]
        assert entry not in s["B"], d["decision"]
    assert "HLA-B*58:01" in s["B"] and "ACTIONABLE BUT UNVALUED" in s["B"]
    assert "ΔQALY" in s["C"] and "ΔLY" in s["C"]
    assert "DIFFERENT BENEFICIARY" in s["D"] and "$991" in s["D"]
    assert "DIFFERENT BENEFICIARY" in s["E"]
    assert "INFORMATION ONLY" in s["F"]
    for letter in "CDEF":
        assert "HLA-B*58:01" not in s[letter]


def test_the_ledger_carries_every_column(html):
    head = re.search(r"G\. Qualification ledger.*?</thead>", html, re.S).group(0)
    for col in ("Quantity", "Benefit identity", "Pathway", "Finding", "Arm",
                "Beneficiary", "Value", "Unit", "Qualification", "Visible",
                "Bookable", "Headline eligible", "Additive", "Comparator",
                "Reason"):
        assert f"<th>{col}</th>" in head, col


def test_unvalued_is_never_printed_as_zero(html):
    """An unvalued result is never printed as $0. A zero that IS valued -- a
    measured null a trial found (TRUE ZERO), or the reconciliation residual --
    may be, and only inside its own row with its own state."""
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    assert "not valued" in t
    for m in re.finditer(r"<(li|tr)[^>]*>(.*?)</\1>", html, re.S):
        row = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(2)))
        if re.search(r"\$0(?![\d,.])", row):
            assert "TRUE ZERO" in row or "TRUE_ZERO" in row, row[:160]
    # every $0 outside a list or ledger row is the residual, stated as one
    body = re.sub(r"<(li|tr)[^>]*>.*?</\1>", " ", html, flags=re.S)
    tb = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", body))
    for m in re.finditer(r"\$0(?![\d,.])", tb):
        assert "residual" in tb[max(0, m.start() - 12):m.start()], \
            tb[max(0, m.start() - 80):m.end() + 20]


def test_no_total_across_sections(html):
    assert "No total is stated across these sections" in html


def test_the_ledger_reports_a_credited_row_as_additive():
    """The reference scenario has nothing additive, so a constant "no"
    would pass everything above. A qualified fixture must print "yes"."""
    from econ.double_counting import (
        AggregationRole,
        EconomicConstruct,
        EconomicIdentity,
        IdentitySource,
    )
    from econ.economic_result import DimensionStatus
    from econ.economic_result import EconomicResultGateway as G
    from econ.qualified_surface import QualifiedEconomics, Surface
    from report.renderers import build_qualified_economics_html
    bid = "benefit:t:booked"
    ident = EconomicIdentity(
        economic_pathway_id=bid, intervention_id="i", clinical_outcome_id="o",
        economic_construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)
    r = G.build("NMB", 700.0, "USD",
                dimensions=[DimensionStatus(d, True, "published", "fixture")
                            for d in G.required_dimensions("NMB")],
                benefit_id=bid, arm="individual_health",
                beneficiary="individual", economic_identity=ident,
                identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)
    html = build_qualified_economics_html(
        QualifiedEconomics((r,), (Surface.PGX_FINDINGS,), ()))
    # The row carries its P6 entity anchor (`data-econ-row`) on the <tr>.
    row = re.search(r'<tr[^>]*><td>NMB</td><td data-econ-raw-id="benefit:t:booked">Booked \(t\)</td>.*?</tr>',
                    html, re.S).group(0)
    cells = re.findall(r"<td>(yes|no)</td>", row)
    assert cells == ["yes", "yes", "yes", "yes"], cells  # visible..additive
    assert "$700" in _sections(html)["A"]
