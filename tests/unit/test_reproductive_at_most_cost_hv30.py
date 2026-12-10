# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A dominant or undeclared allele shows the most one pregnancy could cost, under its provenance label (inventory HV-30).

The reproductive arm computed `chance a child inherits the allele x cost of the condition` and then withheld it, because no penetrance is registered and most
carriers never develop the condition (final audit, 2026-10-21, C2). The withholding is right about the EXPECTED cost: the product assumes full penetrance and
overstates it. The project's ruling of 2026-11-29 ("fix ALL hidden values that are calculated"; "visible but marked") shows the product for what it is: an upper
bound, `At most $X per pregnancy`, labeled `Calculated from published data`, with its assumption beside it, in no total. The expected cost stays withheld.
Synthetic carriers from the engine's own panel only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from core import provenance_labels as pl
from econ.reproductive_risk_costs import reproductive_risk_costs
from report.economic_opportunity import (
    AT_MOST_BASIS,
    at_most_html,
    hypothetical_block,
    reproductive_risk_li,
)
from risk.carrier import CARRIER_VARIANTS

_E = {}
for _e in CARRIER_VARIANTS:
    if _e.get("panel_status") != "retired_identity":
        _E.setdefault(_e["gene"], _e)


def _rows(*genes):
    return {r["gene"]: r for r in reproductive_risk_costs({"carriers": [dict(_E[g], dosage=1) for g in genes]}, ancestry="European")["rows"]}


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def test_the_upper_bound_is_the_transmission_chance_times_the_cost_and_the_expected_cost_stays_withheld():
    rows = _rows("PTPN22", "F5")
    for g in ("PTPN22", "F5"):
        r = rows[g]
        assert r["p_child"] == 0.5 and r["child_cost"] is not None
        assert r["expected_cost_at_most"] == round(0.5 * r["child_cost"], 2) and r["expected_cost_at_most"] > 0
        hi = r["child_cost_high"]
        assert r["expected_cost_at_most_high"] == (None if hi is None else round(0.5 * hi, 2))
        assert r["expected_cost_per_pregnancy"] is None and r["expected_value_per_pregnancy"] is None and r["expected_withheld"], "the expected cost is still withheld"
        assert r["additive_to_any_total"] is False


def test_a_recessive_risk_keeps_its_expectation_and_has_no_upper_bound():
    r = _rows("CFTR")["CFTR"]
    assert r["expected_cost_per_pregnancy"] > 0 and "expected_cost_at_most" not in r


def test_an_allele_that_cannot_make_an_affected_child_gets_no_upper_bound():
    k832r = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs1061472")
    [r] = reproductive_risk_costs({"carriers": [dict(k832r, dosage=1)]}, ancestry="European")["rows"]
    assert r["p_child"] is None and "expected_cost_at_most" not in r


def test_the_list_row_says_the_expected_cost_is_not_stated_and_then_gives_the_labeled_upper_bound():
    r = _rows("PTPN22")["PTPN22"]
    html = reproductive_risk_li(r)
    t = _text(html)
    i = t.index("Expected cost per pregnancy not stated")
    j = t.index("At most $")
    assert i < j and f"At most ${r['expected_cost_at_most']:,.0f} per pregnancy" in t
    assert pl.CALCULATED_FROM_PUBLISHED in t[i:j] and AT_MOST_BASIS in t and "overstates the cost" in t and "in no total" in t
    assert 'data-prov="computed"' in html and "title=" not in html and "<details" not in html


def test_the_table_and_the_family_card_show_it_too():
    rrc = reproductive_risk_costs({"carriers": [dict(_E[g], dosage=1) for g in ("F5", "CFTR")]}, ancestry="European")
    f5 = next(r for r in rrc["rows"] if r["gene"] == "F5")
    table = _text(hypothetical_block([], rrc, projected={}))
    assert "Not stated" in table and f"At most ${f5['expected_cost_at_most']:,.0f} per pregnancy" in table and pl.CALCULATED_FROM_PUBLISHED in table
    from report.renderers import build_family_planning_html
    from risk.family_planning import analyze_family_planning
    fp = analyze_family_planning(carrier_result={"carriers": [dict(_E[g], dosage=1) for g in ("F5", "CFTR")]}, ancestry="European")
    card = _text(build_family_planning_html(fp, rrc))
    assert "no expected cost is stated" in card and f"At most ${f5['expected_cost_at_most']:,.0f} per pregnancy" in card
    assert card.count("At most $") == 1, "only the dominant risk carries an upper bound, not the recessive one"


def test_a_row_with_no_upper_bound_prints_none_and_the_helper_is_empty_for_it():
    assert at_most_html({}) == "" and at_most_html({"expected_cost_at_most": None}) == ""


def test_the_marked_figure_passes_the_audit_and_a_planted_neighbor_does_not():
    from tools.audit import econ_parity as ep
    out = at_most_html({"expected_cost_at_most": 1234.0, "expected_cost_at_most_high": 2345.0})
    html = f"<p>{out}</p><p>A figure of $9,876 planted beside it.</p>"
    art = ep._Artifact("t.html", html, whole_scope=True)
    i, j = art.doc.text.index("$1,234"), art.doc.text.index("$9,876")
    assert art.is_illustrative(i, i + 6) and not art.is_illustrative(j, j + 6)
    assert "up to $2,345 at the higher cost estimate" in _text(out)


@pytest.mark.parametrize("gene", ["PTPN22", "F5"])
def test_nothing_else_about_the_row_changed(gene):
    r = _rows(gene)[gene]
    for k in ("p_child", "child_cost", "test_cost", "cost_basis", "label", "assumptions"):
        assert k in r, k
    assert "no penetrance is registered" in r["expected_withheld"]
