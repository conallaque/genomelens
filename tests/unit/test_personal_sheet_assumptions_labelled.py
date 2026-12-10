# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PERSONAL_SHEET_SURVIVORS_REST_ON_UNSOURCED_CONSTANTS (audit close-out 2026-10-21).

The prediabetes (DPP) row and the biological-age row are the two items the
personal sheet still books. Their progression risk, lifetime cost, QALY loss
and program cost, and the biological-age row's remaining-QALY count, cost
multiplier, program cost and reversibility, carry no source on the row. Only
`_DPP_RRR` (the 10-year DPPOS effect, PMID 19878986) does. The fix is the
engine's existing mechanism for what it cannot source: say so, wherever the
row is printed. No source or value was added; the dollars and QALYs do not
move. Synthetic inputs only.
"""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he
from econ.qualified_surface import collect
from report.pages.economics import personal_sheet as ps


def _blood(accel=4.0):
    return {"clinical": {"advanced": {"indices": [], "biological_age": {
        "inputs": {"glucose": 110}, "accel": accel, "chronological": 50,
        "mortality_10yr_pct": 5.0, "provenance_status": "PHENOAGE_MEASURED"}},
        "flags": []}}


@pytest.fixture(scope="module")
def run():
    res = he.analyze_health_economics({}, None)
    pe = he.analyze_personal_economics(res, bloodwork_result=_blood())
    return res, pe


def _item(pe, category):
    (i,) = [i for i in pe["items"] if i["category"] == category]
    return i


def test_the_prediabetes_row_names_each_unsourced_constant(run):
    b = _item(run[1], "Metabolic")["basis"]
    assert b.startswith("ASSUMPTIONS, no source on this row")
    for part in ("progression risk", "lifetime cost", "QALY loss per case",
                 "program cost"):
        assert part in b.split("~")[0], part
    # the one published figure is named as such, with its source
    assert "10-year DPPOS effect, PMID 19878986" in b
    assert "34% reduction" in b


def test_the_biological_age_row_names_each_unsourced_assumption(run):
    i = _item(run[1], "Biological aging")
    head = i["basis"].split("Derived from")[0]
    assert head.startswith("ASSUMPTIONS, none sourced")
    for part in ("remaining healthy QALYs", "lifetime-cost multiplier",
                 "program cost", "reversibility"):
        assert part in head, part
    assert i["finding"].endswith("reversible via lifestyle (assumed)")


def test_no_new_amount_is_printed(run):
    """An amount in a basis must be on the parity price allowlist; the only
    one there is the restated lifetime cost."""
    amounts = {m for it in run[1]["items"]
               for m in re.findall(r"\$[\d,]+", it["basis"])}
    assert amounts <= {"$85,000"}, amounts


def test_the_label_reaches_the_canonical_result_inside_its_provenance(run):
    got = [r for r in collect(personal_econ=run[1]).results
           if r.mechanism == "personal_sheet"]
    assert len(got) == 2
    for r in got:
        assert any(p.startswith("ASSUMPTIONS") for p in r.provenance), r.provenance


def test_the_label_is_printed_on_the_sheet(run):
    html = ps.render_economic_analysis_html(run[1], file_label="synthetic")
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    assert "ASSUMPTIONS, no source on this row" in text
    assert "ASSUMPTIONS, none sourced" in text
    assert "reversible via lifestyle (assumed)" in text


def test_the_label_reaches_the_payload_findings(run):
    from report.payload import build_report_payload
    res, pe = run
    payload = build_report_payload(res, {}, pe, {})
    summaries = [f.action_summary for f in payload.findings
                 if f.category in ("Metabolic", "Biological aging")]
    assert len(summaries) == 2
    assert all(s.startswith("ASSUMPTIONS") for s in summaries), summaries


def test_the_dollars_and_qalys_did_not_move(run):
    """Audit trail: before -> after on this fixture is identical except the diabetes-prevention item, which is intention-to-treat since the final audit (M6)."""
    d = _item(run[1], "Metabolic")
    assert (d["avoided"], d["qaly"], d["intervention"], d["net"]) == (
        5235, 0.24, 3000, 26644)   # intention-to-treat, no second adherence factor (final audit M6; was 1832, 0.08, 1050, 7968); net 22,765 at WTP $100,000 (2019 USD): the QALY term (20,530 -> 24,409) moved by F = 1.18891 with the threshold, avoided and intervention costs carry no year
    b = _item(run[1], "Biological aging")
    assert (b["avoided"], b["qaly"], b["intervention"], b["net"]) == (
        28, 0.02, 525, 1586)   # net 1,255 at WTP $100,000: QALY term 1,752 -> 2,083 (x F = 1.18891)
    assert he._DPP_RRR == 0.34


def test_the_rows_stay_unresolved_and_never_headline_eligible(run):
    for r in collect(personal_econ=run[1]).results:
        if r.mechanism == "personal_sheet":
            assert r.qualification.status.value == "unresolved"
            assert not r.headline_eligible
