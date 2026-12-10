# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A PGx economic row carries the producer's confidence, not a constant.

THE DEFECT, found by the production reachability audit. `pgx/core.
_analyze_gene` returns nineteen fields per gene, including `confidence`,
`confidence_note`, `indeterminate`, `callability_pct`, `callable_variants`
and `total_variants`. `pipeline.py` projected that to TWO keys --
`phenotype` and `activity_score` -- and `_pgx_findings` then hardcoded
`confidence="high"`.

Measured on a frame carrying rs4244285 alone: CYP2C19 resolved Poor
Metabolizer from **1 of 2 callable variants**, callability 50%, with the
producer's own confidence `"moderate"`. The economics row was booked at
full conditional value, labeled `"high"`, and placed in
`high_confidence` -- which feeds the report's "Top high-confidence
interventions by ROI" section.

The value itself is not the defect and is unchanged: a Poor Metabolizer
call from one informative variant is a real finding. The claim about how
well it is known was manufactured, and a phenotype from 1 of 2 variants
was indistinguishable on the row from one read at 5 of 5.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ import health_economics as he

ACTIONABLE = "Poor Metabolizer (PM)"


def _summary(**extra) -> dict:
    return {"pgx_summary": {"CYP2C9": {"phenotype": ACTIONABLE, **extra}}}


def _row(**extra) -> dict:
    res = he.analyze_health_economics(_summary(**extra), pd.DataFrame())
    rows = res["findings_with_economics"]
    assert rows, "vacuous: the fixture booked no PGx row"
    return rows[0]


@pytest.mark.parametrize("declared", ["high", "moderate", "low"])
def test_the_row_carries_the_producers_confidence(declared):
    assert _row(confidence=declared)["confidence"] == declared


def test_an_unstated_confidence_is_not_high():
    """The whole defect in one assertion."""
    assert _row()["confidence"] != "high"


def test_an_unstated_confidence_does_not_reach_the_high_confidence_list():
    """That list feeds the report's top-interventions section, so this is
    where the fabricated grade became a user-visible claim."""
    res = he.analyze_health_economics(_summary(), pd.DataFrame())
    assert not res["high_confidence"], (
        "a row with no stated confidence was advertised as high-confidence")


def test_a_declared_high_confidence_still_reaches_it():
    """Without this, the fix is satisfiable by emptying the list."""
    res = he.analyze_health_economics(_summary(confidence="high"),
                                      pd.DataFrame())
    assert len(res["high_confidence"]) == 1


@pytest.mark.parametrize("junk", ["", "  ", "HIGH-ish", "unknown", None, 3,
                                  "very high"])
def test_an_unrecognised_confidence_does_not_become_high(junk):
    """An allowlist of three grades. A producer emitting a fourth spelling
    must not be read as the best of them."""
    assert _row(confidence=junk)["confidence"] in ("moderate", "low")


def test_the_value_is_unchanged_by_the_confidence_correction():
    """This must not become a quiet repricing. The correction is to the
    CLAIM, not the arithmetic."""
    low = _row(confidence="low")
    high = _row(confidence="high")
    assert low["outcome_value"] == high["outcome_value"]
    assert low["qaly_gain"] == high["qaly_gain"]
    assert low["intervention_cost"] == high["intervention_cost"]


def test_callability_travels_with_the_row():
    """A phenotype from 1 of 2 variants and one from 5 of 5 were
    indistinguishable downstream."""
    r = _row(confidence="moderate", callability_pct=50.0,
             callable_variants=1, total_variants=2,
             confidence_note="1 of 2 variants callable")
    assert r["callability_pct"] == 50.0
    assert r["callable_variants"] == 1 and r["total_variants"] == 2
    assert r["confidence_note"]


def test_the_orchestrator_still_threads_the_evidence_fields():
    """`pipeline.py` is where the fields were dropped. A reachability fix
    that only touches the consumer leaves the producer's answer discarded
    one layer up, which is how this defect existed at all."""
    # THE PROJECTION IS CALLED, NOT READ AS TEXT (2026-12-01). It is now the
    # named function `wellness._pgx_summary`, which the pipeline calls and
    # the economics reads, so this checks the keys of what it returns rather
    # than searching the source for a dict literal a refactor can move.
    # MATCHED AS A KEY, still: the first version of this test checked
    # `"confidence" in block`, which `"confidence_note"` also satisfies, so
    # deleting the `confidence` key left it green.
    import pgx.core as pc
    from pipeline.stages import wellness
    df = pd.DataFrame({"genotype": ["AA"]}, index=["rs4244285"])
    entry = wellness._pgx_summary(pc.analyze_pgx(df))["CYP2C19"]
    for field in ("confidence", "confidence_note", "indeterminate",
                  "callability_pct", "callable_variants", "total_variants"):
        assert field in entry, (
            f"the pipeline's pgx_summary projection drops the {field!r} key, "
            f"so the economics consumer cannot see it")


def test_the_real_producer_and_consumer_agree():
    """End to end on the gene that exposed this, through both real modules
    rather than a hand-built summary."""
    import pgx.core as pc
    df = pd.DataFrame({"genotype": ["AA"]}, index=["rs4244285"])
    df.attrs["build"] = "grch38"
    per = pc.analyze_pgx(df)["per_gene"]
    assert per["CYP2C19"]["confidence"] == "moderate", (
        "fixture drift: this gene must resolve at moderate confidence for "
        "the assertion below to mean anything")
    assert per["CYP2C19"]["callability_pct"] == 50.0

    summary = {g: {"phenotype": r["phenotype"],
                   "confidence": r.get("confidence"),
                   "callability_pct": r.get("callability_pct")}
               for g, r in per.items()}
    res = he.analyze_health_economics({"pgx_summary": summary}, df)
    rows = [f for f in res["findings_with_economics"]
            if f.get("gene") == "CYP2C19"]
    assert rows, "vacuous: CYP2C19 booked no row"
    assert rows[0]["confidence"] == "moderate"
    assert not res["high_confidence"]
