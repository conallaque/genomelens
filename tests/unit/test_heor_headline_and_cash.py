# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two claims a health-economic report must not make casually.

§30 -- a zero evidence-qualified total has to be STATED. "$0" sitting in a
card beside four other numbers reads as a rounding artifact when it is
actually the finding: nothing on the individual-health arm derives end to end
at the required evidence standard. An illustrative scenario may sit beside
that sentence; it may never stand in for it.

§31 -- "cost-saving" is a claim about a perspective. Costs avoided minus
intervention cost is the DOWNSTREAM view, which assumes the test is already
paid for. Subtract the cost of testing and the sign routinely flips. Calling
the whole program cost-saving on the downstream figure is how a program that
costs more than it returns gets reported as returning money.
"""
from __future__ import annotations

import re

import pytest

from econ.economic_result import (Dimension, DimensionStatus, EconomicResult,
                                  ResultQualification, Unestablished, derive)
from econ.qualification.perspective import Perspective
from econ.qualified_surface import QualifiedEconomics
from report.renderers import build_qualified_economics_html


def _dims(established: bool):
    return tuple(DimensionStatus(
        dimension=d, established=established,
        tier="published" if established else "assumed", detail="fixture",
        unestablished_reason=None if established else Unestablished.MISSING)
        for d in Dimension)


def _identity(role=None, construct=None, pathway="benefit:fixture"):
    """A canonical identity, as a MIGRATED producer would author one.

    The fixture must carry this now. A result with no identity is
    excluded by the ledger -- correctly, since it cannot be shown not
    to double count -- so a fixture without one would test fail-closed
    behavior while claiming to test the zero-statement rule.
    """
    from econ.double_counting import (AggregationRole, EconomicConstruct,
                                      EconomicIdentity)
    return EconomicIdentity(
        economic_pathway_id=pathway,
        # DISTINCT PER PATHWAY. Every fixture row previously shared one
        # identity, so two rows differing only in qualification tier
        # both claimed the same consequence as PRIMARY -- which the
        # ledger now refuses whatever flags it is passed. Two estimates
        # of ONE consequence need exactly one PRIMARY; two estimates of
        # DIFFERENT consequences need distinct ids.
        intervention_id=f"intervention_for::{pathway}",
        clinical_outcome_id=f"outcome_for::{pathway}",
        economic_construct=construct
        or EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        aggregation_role=role or AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)


def _result(value, established, quantity="NMB",
            pathway="benefit:fixture"):
    # Uses a REGISTERED quantity. A currency headline now admits only
    # net-benefit constructs, and an unregistered label fails closed --
    # correct behavior, but this file is testing the zero-statement
    # rule, not the quantity registry, so it supplies a real one.
    return EconomicResult(
        quantity=quantity, value=value, unit="USD",
        qualification=derive(_dims(established)),
        benefit_id=pathway, arm="individual_health",
        # The canonical beneficiary; "patient" now fails closed.
        beneficiary="individual",
        economic_identity=_identity(pathway=pathway),
        identity_source=__import__(
            "econ.double_counting", fromlist=["IdentitySource"]
        ).IdentitySource.AUTHORITATIVE_MODEL_SPEC)


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).lower()


# ── §30 ─────────────────────────────────────────────────────────────────────

def test_a_zero_qualified_total_is_stated_in_words() -> None:
    qualified = QualifiedEconomics(results=(_result(4200.0, established=False),))
    # None, not 0: nothing qualified, which is a different statement
    # from qualifying to zero.
    assert qualified.bucket()["evidence_qualified_total"] is None
    assert qualified.bucket()["headline_available"] is False
    text = _text(build_qualified_economics_html(qualified))
    assert ("evidence-qualified individual-health total for this run is "
            "not available") in text
    assert "is $0" not in text
    assert "not a statement that no risk was found" in text


def test_a_nonzero_qualified_total_does_not_get_the_zero_statement() -> None:
    """Non-vacuity: the sentence must be conditional, not boilerplate."""
    qualified = QualifiedEconomics(results=(_result(1500.0, established=True),))
    assert qualified.bucket()["evidence_qualified_total"] > 0
    text = _text(build_qualified_economics_html(qualified))
    assert "total for this run is $0" not in text


def test_an_illustrative_figure_never_becomes_the_qualified_total() -> None:
    """A big assumption-driven number beside a zero qualified total must not
    move the authoritative figure."""
    qualified = QualifiedEconomics(results=(
        _result(50_000.0, established=False, quantity="NMB",
                pathway="benefit:fixture:illustrative"),
        _result(0.0, established=False, pathway="benefit:fixture:other"),
    ))
    # None, not 0 -- an illustrative figure leaves NO qualified total,
    # which is a stronger statement than a qualified total of zero.
    assert qualified.bucket()["evidence_qualified_total"] is None
    text = _text(build_qualified_economics_html(qualified))
    assert "total for this run is not available" in text
    assert "total for this run is $0" not in text


# ── §31 ─────────────────────────────────────────────────────────────────────

from econ.health_economics import cash_perspectives  # noqa: E402


def test_the_two_cash_perspectives_are_computed_separately() -> None:
    r = cash_perspectives(total_avoided=1000.0, total_intervention=200.0,
                          testing_cost=600.0, total_net=1000.0, has_items=True)
    assert r["downstream_cash_impact"] == 800.0
    assert r["full_program_cash_impact"] == 200.0


def test_downstream_positive_but_program_negative_is_not_called_cost_saving() -> None:
    """THE CASE THAT MATTERS. Management spending falls, but buying the
    information costs more than it saves."""
    r = cash_perspectives(total_avoided=1000.0, total_intervention=200.0,
                          testing_cost=1500.0, total_net=1000.0, has_items=True)
    assert r["downstream_cash_impact"] > 0          # the tempting figure
    assert r["full_program_cash_impact"] < 0
    assert r["is_cost_saving"] is False
    assert r["is_cost_saving_downstream_only"] is True
    assert r["verdict"].startswith("cost-saving from the downstream")
    assert "including the cost of testing" in r["verdict"]


@pytest.mark.parametrize("avoided,intervention,testing,expect_saving", [
    (5000.0, 500.0, 400.0, True),     # returns cash even after testing
    (1000.0, 200.0, 1500.0, False),   # downstream positive, program negative
    (100.0, 900.0, 400.0, False),     # loses money either way
])
def test_is_cost_saving_follows_the_full_program_figure(
        avoided, intervention, testing, expect_saving) -> None:
    r = cash_perspectives(avoided, intervention, testing,
                          total_net=1000.0, has_items=True)
    assert r["is_cost_saving"] is expect_saving
    assert (r["verdict"] == "cost-saving") is expect_saving


def test_nothing_evaluated_is_not_reported_as_a_negative_result() -> None:
    """An absent result and a negative result are different claims."""
    r = cash_perspectives(0.0, 0.0, 700.0, total_net=0.0, has_items=False)
    assert "not evaluated" in r["verdict"]
    assert "not cost-effective" not in r["verdict"]


def test_the_live_function_exposes_both_figures() -> None:
    """The rule is not just a helper -- the production result carries both."""
    from econ.health_economics import analyze_personal_economics

    result = analyze_personal_economics()
    for key in ("downstream_cash_impact", "full_program_cash_impact",
                "testing_cost", "is_cost_saving",
                "is_cost_saving_downstream_only", "cash_perspective_note"):
        assert key in result, f"{key} missing from the economics result"
    assert result["full_program_cash_impact"] == (
        result["downstream_cash_impact"] - result["testing_cost"])
