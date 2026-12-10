# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The 2026-10-21 hypothetical tier never presents a flat constant as an expected value.

FLAT_PER_CARRIER_CONSTANTS_LABELED_AS_EXPECTED_VALUES, close-out. Refused
curated figures (DRD2, BDNF, G6PD, OPRM1, vitamin D, CCR5) are
now also printed, apart from every total, as a scenario on GenomeLens's own
assumptions. This pins what that tier says about them: it names the figure an
assumption scenario, lists the inputs and the assumptions (a population
prevalence standing in for a person's chance; an outcome value and QALY gain
with no derivation), carries the not-from-published-data label, never says
"expected", and never reaches the evidence headline or the canonical ledger as
a value. Synthetic inputs only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

import econ.health_economics as he
from econ.projected_value import PROJECTED_LABEL
from econ.qualified_surface import collect

EXTRA = (("rs1050828", "X", 154536002, "TT"),    # G6PD
         ("rs6265", "11", 27679916, "AA"),       # BDNF
         ("rs1800497", "11", 113400106, "AA"),   # DRD2/ANKK1
         ("rs1801133", "1", 11796321, "AA"))     # MTHFR 677TT


@pytest.fixture(scope="module")
def built():
    from tools import econ_reference_scenario as S
    mp = pytest.MonkeyPatch()
    orig = he.analyze_health_economics

    def with_metal(findings, df, **kw):
        from wellness.metal_oxidative import analyze_metal_oxidative
        kw.setdefault("metal_oxidative_result", analyze_metal_oxidative(df))
        return orig(findings, df, **kw)

    try:
        mp.setattr(S, "GENOTYPES", tuple(S.GENOTYPES) + EXTRA)
        mp.setattr(he, "analyze_health_economics", with_metal)
        yield S.build()
    finally:
        mp.undo()


def _flat(entries):
    """Entries projected from a curated flat constant (not the engine's own model)."""
    return [e for e in entries
            if e.get("projected_value") is not None
            and "chance it arises (curated prevalence)"
            in ((e.get("projected_terms") or {}).get("inputs") or {})]


def _text(markup: str) -> str:
    t = re.sub(r"<style.*?</style>", "", markup, flags=re.S)
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", t)))


def test_the_scenario_exercises_the_rows_it_is_about(built):
    names = " ".join(e["finding"] for e in _flat(
        built["payload"].projected_values["entries"]))
    for want in ("G6PD deficiency", "DRD2", "OPRM1", "CCR5"):
        assert want in names, (want, names)


def test_every_flat_projection_carries_the_label_and_the_assumptions(built):
    flat = _flat(built["payload"].projected_values["entries"])
    assert len(flat) >= 4
    assert "based on assumptions" in PROJECTED_LABEL
    assert "not from published data" in PROJECTED_LABEL
    for e in flat:
        assert e["label"] == PROJECTED_LABEL, e["finding"]
        a = " ".join(e["assumptions"]).lower()
        assert "curated population prevalence" in a, e["finding"]
        assert "no derivation" in a, e["finding"]


def test_the_tier_never_says_expected(built):
    from report.economic_opportunity import render_hypothetical_value
    t = _text(render_hypothetical_value(built["payload"], standalone=True))
    # Table 2 is the reproductive risks (a real chance times the child's
    # condition cost); the claim is about the findings table before it.
    head, _, _ = t.partition("Table 2")
    # R4 H1 (2026-10-24): the label names the rows that are summed ("Sum of this column" stood beside figures that are not added)
    assert "Sum of the rows not marked" in head and "Scenario" in head
    assert not re.search(r"expected", head, re.I), re.findall(r".{60}expected.{60}", head, re.I)
    for e in _flat(built["payload"].projected_values["entries"]):
        words = " ".join([e["label"], e["sound_text"], e["pointer"], *e["assumptions"]])
        assert "expected" not in words.lower(), e["finding"]


def test_the_projection_is_in_no_total_that_is_a_result(built):
    pv = built["payload"].projected_values
    assert pv["total"]["not_the_headline"] is True
    q = built["qualified"]
    head = q.reconciliation()
    flat_names = {e["finding"] for e in _flat(pv["entries"])}
    # none of these findings is a contribution to the evidence headline
    assert not [c for c in head["contributions"]
                if any(n.split(" — ")[0] in str(c) for n in flat_names)]
    # and none is a canonical offset carrying its flat figure
    for r in collect(economics_result=built["economics_result"]).results:
        if r.quantity in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND") \
                and r.source_finding in flat_names:
            assert r.value is None, (r.source_finding, r.value)
