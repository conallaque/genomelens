# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Production emits a result-level qualification on every economic row.

MEASURED BEFORE THIS EXISTED. The live call-graph audit
(`docs/evidence/LIVE-ECON-CALL-GRAPH.md`) traced the real pipeline under
`sys.settrace` and found `econ/result_qualification.py` had **zero**
production consumers. The exact check its own docstring names —
`[k for k in result if "qualif" in k]` at the result level — returned `[]`.

Rows carried `identity_qualification` and nothing else, so a consumer could
see that a row's IDENTITY was sound and still have no way to ask how
defensible the dollar figure was.
"""
from __future__ import annotations

import pytest

from econ import health_economics as he
from econ.economic_result import Dimension
from econ.result_qualification import ResultQualification as R

PM = {"phenotype": "Poor Metabolizer"}


@pytest.fixture(scope="module")
def live():
    r = he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)
    assert r.get("findings_with_economics"), (
        "the fixture must book rows or every assertion below is vacuous")
    return r


# ── every row, and the result itself ─────────────────────────────────────

def test_every_live_row_carries_a_result_level_qualification(live) -> None:
    for f in live["findings_with_economics"]:
        assert f.get("result_qualification"), f.get("finding")
        assert f["result_qualification"] in {q.value for q in R}
        assert isinstance(f.get("result_bookable"), bool)
        assert "result_qualification_detail" in f


def test_the_check_that_used_to_return_empty_now_does_not(live) -> None:
    """The literal measurement from the audit."""
    keys = [k for k in live if "qualif" in k.lower()]
    assert keys, "result-level qualification keys are still absent"
    assert "result_qualification_counts" in keys


def test_identity_qualification_is_no_longer_the_only_one(live) -> None:
    row = live["findings_with_economics"][0]
    assert row.get("identity_qualification"), "the old key still works"
    assert row.get("result_qualification"), "and it is no longer alone"
    assert row["result_qualification"] != row["identity_qualification"], (
        "a row whose identity is evidence_qualified is NOT therefore an "
        "evidence-qualified result — that conflation is the defect")


def test_every_row_reports_all_eight_dimensions(live) -> None:
    wanted = {d.value for d in Dimension
              if d is not Dimension.SURVIVAL_EVIDENCE}
    for f in live["findings_with_economics"]:
        got = {d["dimension"]
               for d in f["result_qualification_detail"]["dimensions"]}
        assert got == wanted, f.get("finding")


# ── the honest downgrade ─────────────────────────────────────────────────

def test_pgx_rows_are_not_bookable_because_two_dimensions_are_unmodelled(
        live) -> None:
    """The truthful answer, not a regression.

    These figures were previously rendered with no result-level statement at
    all. They now say what is missing: no usual-care comparator is modeled
    for curated PGx rows, and this path never calls the attribution model.
    """
    rows = live["findings_with_economics"]
    assert all(f["result_qualification"] == R.UNRESOLVED.value
               for f in rows), {f["result_qualification"] for f in rows}
    assert all(not f["result_bookable"] for f in rows)
    for f in rows:
        unresolved = f["result_unresolved_dimensions"]
        assert "comparator:not_modelled" in unresolved
        assert "attribution:not_modelled" in unresolved


def test_a_not_modelled_dimension_is_not_reported_as_a_data_gap(live) -> None:
    """"Nobody built a comparator arm" is not "go measure something"."""
    detail = live["findings_with_economics"][0][
        "result_qualification_detail"]
    comp = next(d for d in detail["dimensions"]
                if d["dimension"] == "comparator")
    assert comp["unestablished_reason"] == "not_modelled"
    assert comp["is_a_data_gap"] is False


def test_the_reason_names_the_binding_dimension(live) -> None:
    row = live["findings_with_economics"][0]
    assert "comparator" in row["result_qualification_reason"]


def test_the_provenance_contradiction_is_now_surfaced(live) -> None:
    """The audit found a row shipping `provenance_tier: "unresolved"` beside
    `identity_qualification: "evidence_qualified"` and `confidence: "high"`,
    with nothing combining them. The weakest-link rule now does."""
    row = live["findings_with_economics"][0]
    detail = row["result_qualification_detail"]
    ident = next(d for d in detail["dimensions"]
                 if d["dimension"] == "identity")
    prov = next(d for d in detail["dimensions"]
                if d["dimension"] == "provenance")
    if ident["status"] == R.EVIDENCE_QUALIFIED.value and \
            not prov["established"]:
        assert row["result_qualification"] != R.EVIDENCE_QUALIFIED.value, (
            "a sound identity must not carry an unsourced result")


# ── the coverage funnel §20 / §21 ────────────────────────────────────────

def test_the_funnel_reports_each_stage_separately(live) -> None:
    f = live["qualified_coverage_funnel"]
    assert f["findings_interpreted"] == live["n_economic_rows"]
    for d in Dimension:
        if d is Dimension.SURVIVAL_EVIDENCE:
            continue
        assert f"n_{d.value}_established" in f, d.value
    assert "evidence_qualified_economics" in f


def test_fully_qualified_coverage_excludes_unresolved_rows(live) -> None:
    """A result with qualification != EVIDENCE_QUALIFIED must not count."""
    assert live["n_fully_qualified"] == 0
    assert live["fully_qualified_coverage"] == 0.0
    assert live["n_not_bookable"] == live["n_economic_rows"]


def test_partial_and_unresolved_are_counted_separately(live) -> None:
    """Collapsing them into one coverage number is what let run 03's
    0.0105-QALY headline read as "low-risk genome"."""
    counts = live["result_qualification_counts"]
    assert sum(counts.values()) == live["n_economic_rows"]
    assert live["n_partially_supported"] == counts.get(
        R.PARTIALLY_SUPPORTED.value, 0)


def test_the_interpretation_rule_travels_with_the_number(live) -> None:
    rule = live["coverage_interpretation_rule"]
    assert "does NOT mean a low-risk genome" in rule
    assert "EVIDENCE_QUALIFIED" in rule


def test_coverage_would_rise_if_a_row_became_qualified() -> None:
    """Negative control for the funnel: a hand-built all-published row must
    count, so a 0.0 reading is a measurement rather than a stuck value."""
    from econ.economic_result import (DimensionStatus, Dimension as D,
                                      EconomicResultGateway)
    dims = [DimensionStatus(d, True, "published")
            for d in EconomicResultGateway.required_dimensions("ΔCost")]
    r = EconomicResultGateway.build("ΔCost", 1.0, "USD", dimensions=dims)
    assert r.qualification.status is R.EVIDENCE_QUALIFIED
    assert r.bookable is True


# ── verified PREVENT risk is still not verified PREVENT economics ────────

def test_verified_prevent_risk_does_not_imply_verified_economics() -> None:
    from econ.prevent_chain import RISK_EQUATION, prevent_chain
    ch = prevent_chain()
    eq = next(l for l in ch.links if l.name == RISK_EQUATION)
    assert eq.qualification is R.EVIDENCE_QUALIFIED, "the risk half passes"
    assert ch.endpoint_qualification is not R.EVIDENCE_QUALIFIED
    assert not ch.bookable, "and the economic half does not"
    assert he.PREVENT_EVIDENCE_STATE == \
        "RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"
