# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No value moves because HapB3 is typed, and a genotype resting on HapB3 alone books nothing (route 05, lane B, B9, 2026-11-23).

Before B9 the panel typed three of the four EMA variants, so a person who carried HapB3 alone was a Normal Metabolizer and booked nothing.
HapB3 is typed now (through its exonic tag), so that person is an Intermediate Metabolizer; without a rule they would book the pooled DPYD
value, which Brooks derived over four variants and the first-event reduction (0.466) describes the other three, not HapB3 (Henricks 2018:
relative risk 1.69 against 1.72 for HapB3). By the NUDT15 precedent (an effect no one measured books nothing) they book nothing.

THE CLAIM THESE TESTS HOLD: for each of the 81 genotypes of the four typed alleles, the value booked now equals the value the three-allele
panel booked for the same person. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import itertools

import pandas as pd
import pytest

from econ import health_economics as he
from pgx import dpyd as d
from pgx.core import analyze_pgx
from pipeline.stages.wellness import _carried_rsids

ALLELES = ("rs3918290", "rs55886062", "rs67376798", "rs56038477")                 # *2A, *13, c.2846A>T, HapB3 (the table's order)
STRINGS = {"rs3918290": ("CC", "CT", "TT"), "rs55886062": ("AA", "AC", "CC"), "rs67376798": ("TT", "TA", "AA"),
           "rs56038477": ("CC", "CT", "TT")}                                         # reference homozygote, heterozygote, variant homozygote
IM, PM = "Intermediate Metabolizer (IM)", "Poor Metabolizer (PM)"
ALL = list(itertools.product(range(3), repeat=4))


def _call(copies):
    genome = pd.DataFrame.from_dict({rs: {"genotype": STRINGS[rs][n]} for rs, n in zip(ALLELES, copies, strict=True)}, orient="index")
    return analyze_pgx(genome)["per_gene"]["DPYD"]


def _summary(r):
    """What the wellness stage hands the economics for this gene (pipeline/stages/wellness.py::run)."""
    return {"phenotype": r["phenotype"], "activity_score": r.get("activity_score"), "confidence": r.get("confidence"),
            "confidence_note": r.get("confidence_note"), "indeterminate": r.get("indeterminate"),
            "callability_pct": r.get("callability_pct"), "callable_variants": r.get("callable_variants"),
            "total_variants": r.get("total_variants"), **_carried_rsids("DPYD", r)}


def _booked(rows):
    return (sum(r.get("outcome_value") or 0 for r in rows), round(sum(r.get("qaly_gain") or 0 for r in rows), 4))


REFERENCE = _booked(he._pgx_findings({"DPYD": {"phenotype": PM, "confidence": "high"}}))        # what an actionable DPYD call books
assert REFERENCE[0] == 58 and REFERENCE[1] > 0, REFERENCE


def _three_allele_phenotype(copies):
    score, _ = d.activity_score(dict(zip(ALLELES[:3], copies[:3], strict=True)))
    return d.phenotype_for(score)


@pytest.mark.parametrize("copies", ALL)
def test_every_genotype_books_what_the_three_allele_panel_booked_for_the_same_person(copies):
    before = _three_allele_phenotype(copies)
    expected = REFERENCE if before in (IM, PM) else (0, 0)
    got = _booked(he._pgx_findings({"DPYD": _summary(_call(copies))}))
    assert got == expected, (copies, before)


def test_the_genotypes_that_rest_on_hapb3_alone_are_the_only_ones_whose_call_changed_to_actionable():
    newly_actionable = [c for c in ALL if _three_allele_phenotype(c) not in (IM, PM) and _call(c)["phenotype_code"] in ("IM", "PM")]
    assert set(newly_actionable) == {(0, 0, 0, 1), (0, 0, 0, 2)}, newly_actionable


def test_a_hapb3_alone_carrier_is_called_and_reported_but_books_nothing():
    for copies in ((0, 0, 0, 1), (0, 0, 0, 2)):
        r = _call(copies)
        assert r["phenotype_code"] == "IM"                                                  # the clinical call stands
        assert any(a["gene"] == "DPYD" for a in analyze_pgx(pd.DataFrame.from_dict(
            {rs: {"genotype": STRINGS[rs][n]} for rs, n in zip(ALLELES, copies, strict=True)}, orient="index"))["actionable_findings"])
        (row,) = he._pgx_findings({"DPYD": _summary(r)})
        assert (row.get("outcome_value"), row.get("qaly_gain")) == (None, None)
        assert row["effect_not_measured"] and row["cost_offset_state"] == "NOT_ESTABLISHED"
        assert "HapB3 alone" in row["cost_offset_reason"] and "No cost offset and no health gain is claimed" in row["cost_offset_reason"]
        assert "an effect not measured for this variant" in row["evidence"]


def test_through_the_full_economics_a_hapb3_alone_carrier_adds_no_money_and_a_hapb3_with_another_variant_adds_what_that_variant_does():
    base = {"CYP2C9": {"phenotype": PM, "confidence": "high"}}

    def totals(summary):
        rows = he.analyze_health_economics({"pgx_summary": summary}, pd.DataFrame())["findings_with_economics"]
        return (sum(r.get("outcome_value") or 0 for r in rows), sum(r.get("qaly_gain") or 0 for r in rows))
    control = totals(base)
    assert control[0] > 0, "vacuous: the control booked nothing"
    assert totals(dict(base, DPYD=_summary(_call((0, 0, 0, 1))))) == control
    assert totals(dict(base, DPYD=_summary(_call((0, 0, 1, 1))))) == totals(dict(base, DPYD=_summary(_call((0, 0, 1, 0))))) > control


# ── the disclosure is in the output ─────────────────────────────────────────────────────────────────────────────────────────────
def test_the_tag_call_and_the_threshold_are_on_the_economic_row():
    from econ.pathways.pgx.pgx_pathways import dpyd_cost_thresholds
    statement = dpyd_cost_thresholds()["statement"]
    for copies, tag_expected in (((0, 0, 0, 1), True), ((0, 0, 1, 1), True), ((1, 0, 0, 0), False)):
        (row,) = he._pgx_findings({"DPYD": _summary(_call(copies))})
        assert statement in row["evidence"] and statement in row["dpyd_basis_notes"], copies
        assert (d.HAPB3_TAG_DISCLOSURE in row["evidence"]) is tag_expected, copies
        assert ("exonic tag" in row["evidence"]) is tag_expected, copies
    assert "$286" in statement and "$100 per carrier" in statement


def test_the_projection_carries_the_alleles_only_when_there_are_some_and_only_for_dpyd():
    assert _carried_rsids("DPYD", _call((0, 0, 0, 0))) == {}                                # nothing carried: the summary is what it was
    assert _carried_rsids("DPYD", _call((1, 0, 0, 1))) == {"carried_rsids": ["rs3918290", "rs56038477"]}
    assert _carried_rsids("DPYD", {"variant_calls": [{"rsid": "rs1", "dosage": None}, {"rsid": "rs2", "dosage": 0}]}) == {}
    assert _carried_rsids("DPYD", {}) == {}
    carrying = {"variant_calls": [{"rsid": "rs4244285", "dosage": 1}]}
    assert _carried_rsids("CYP2C19", carrying) == {} and _carried_rsids("DPYD", carrying) == {"carried_rsids": ["rs4244285"]}   # no other gene's summary moves
