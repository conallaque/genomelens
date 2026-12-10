# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§75. One synthetic report carrying every value category at once.

Each rule in the economics tranche is tested somewhere in isolation. This
fixture puts all eight categories in the same object and checks they still
behave when they are next to each other -- which is where the failures
actually happened: a scenario value beside a qualified one, an expected
future value beside a conditional payoff, a reproductive figure beside an
individual-health total.
"""
from __future__ import annotations

import re

import pytest

from econ.economic_result import (Dimension, DimensionStatus, EconomicResult,
                                  ResultQualification, Unestablished, derive)
from econ.finding_routing import ROUTES, Route
from econ.health_economics import cash_perspectives
from econ.qualified_surface import QualifiedEconomics
from report.renderers import (build_finding_routing_html,
                              build_qualified_economics_html)


def _dims(weak_tier: str | None = None, *, unestablished: bool = False):
    """Eight dimensions, all established at `published` except one.

    The qualification is the WEAKEST dimension, so a single weak tier is what
    actually produces each category. Declaring every dimension unestablished
    -- the obvious way to write this fixture -- collapses everything to
    UNRESOLVED and the categories stop being distinguishable.
    """
    dims = []
    for i, d in enumerate(Dimension):
        if i == 0 and unestablished:
            dims.append(DimensionStatus(dimension=d, established=False,
                                        tier="missing", detail="fixture",
                                        unestablished_reason=Unestablished.MISSING))
        elif i == 0 and weak_tier:
            dims.append(DimensionStatus(dimension=d, established=True,
                                        tier=weak_tier, detail="fixture"))
        else:
            dims.append(DimensionStatus(dimension=d, established=True,
                                        tier="published", detail="fixture"))
    return tuple(dims)


from econ.double_counting import (AggregationRole as _Role,
                                  EconomicConstruct as _Construct,
                                  EconomicIdentity as _Identity,
                                  IdentitySource as _IdentitySource)

#: Quantity -> construct, so two fixture quantities on one pathway land
#: in different subtotals instead of colliding.
_FIXTURE_CONSTRUCTS = {
    "NMB": _Construct.NET_MONETARY_BENEFIT_QALY_BASED,
    "ΔCost": _Construct.INCREMENTAL_COST_ONLY,
    "EXPECTED_COST_OFFSET": _Construct.COST_OFFSET_ONLY,
    "ΔQALY": _Construct.HEALTH_QUANTITY_NOT_MONETISED,
}


def _fixture_identity(benefit_id, quantity):
    from econ.qualification.perspective import Perspective
    bid = benefit_id or "benefit:fixture:unnamed"
    return _Identity(
        economic_pathway_id=bid,
        intervention_id=f"intervention_for::{bid}",
        clinical_outcome_id=f"outcome_for::{bid}",
        economic_construct=_FIXTURE_CONSTRUCTS.get(
            quantity, _Construct.NET_MONETARY_BENEFIT_QALY_BASED),
        aggregation_role=_Role.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)


def _r(quantity, value, *, weak_tier=None, unestablished=False, synthetic=False,
       unit="USD", arm="individual_health", beneficiary="individual",
       benefit_id=None):
    # "individual", not "patient": the headline admits only the beneficiary
    # vocabulary the reconciliation counts as the individual. "patient" was
    # credited while n_cross_beneficiary counted it, so the validator blocked
    # this fixture's 2,440 headline.
    # THIS FIXTURE TESTS QUALIFICATION TIERS, NOT QUANTITY CONSTRUCTS.
    # Two things changed under it and both are correct: a currency
    # headline now admits only net-benefit constructs, and one pathway
    # contributes once. The label and the identity are therefore
    # supplied properly here rather than left as free text -- the rows
    # previously shared one benefit_id, so deduplication alone would
    # have collapsed them regardless of tier, which is not what this
    # file is trying to measure.
    _label = quantity
    benefit_id = benefit_id or f"benefit:fx:{abs(hash(_label)) % 10**6}"
    quantity = "NMB"
    return EconomicResult(
        quantity=quantity, value=value, unit=unit,
        qualification=derive(_dims(weak_tier, unestablished=unestablished),
                             synthetic=synthetic),
        benefit_id=benefit_id, arm=arm, beneficiary=beneficiary,
        notes=(f"fixture label: {_label}",),
        # A MIGRATED PRODUCER AUTHORS ITS IDENTITY. Without this the
        # ledger excludes the row as MISSING_ECONOMIC_IDENTITY, which is
        # correct behavior but would silently turn every acceptance
        # assertion below into a test of fail-closed exclusion.
        #
        # The intervention and outcome are derived from `benefit_id` so
        # that DISTINCT fixture pathways stay distinct and identical
        # ones collide -- which is what these acceptance tests are
        # about. That derivation is legitimate HERE and nowhere in
        # production: a fixture's benefit_id IS its declared identity,
        # whereas a production label is incidental.
        economic_identity=_fixture_identity(benefit_id, quantity),
        identity_source=_IdentitySource.AUTHORITATIVE_MODEL_SPEC)


@pytest.fixture(scope="module")
def surface() -> QualifiedEconomics:
    """All eight §75 categories in one object."""
    return QualifiedEconomics(results=(
        _r("evidence-qualified current value", 1_800.0),
        _r("assumption-driven value", 900.0, weak_tier="assumption"),
        _r("unresolved value", None, unestablished=True),
        _r("expected future PGx value", 640.0,
           benefit_id="benefit:pgx:clopidogrel"),
        _r("conditional payoff if triggered", 36_425.0, weak_tier="assumption"),
        _r("reproductive value", 58_096.0, arm="reproductive",
           beneficiary="couple", benefit_id="benefit:reproductive:panel"),
        _r("replacement / testing value", 519.0, arm="payer",
           beneficiary="health_plan", benefit_id="benefit:replacement"),
        _r("illustrative scenario value", 50_000.0, synthetic=True,
           weak_tier="synthetic"),
    ))


def test_only_eligible_value_enters_the_qualified_headline(surface) -> None:
    bucket = surface.bucket()
    # 1800 + 640, both evidence-qualified on the individual-health arm.
    assert bucket["evidence_qualified_total"] == 2_440.0
    for excluded in (36_425.0, 58_096.0, 50_000.0, 519.0):
        assert bucket["evidence_qualified_total"] != excluded


def test_unresolved_does_not_enter_any_total(surface) -> None:
    """A value of None is a statement, not a zero, and it must not be
    silently absorbed into a bucket."""
    bucket = surface.bucket()
    assert bucket["unresolved_count"] >= 1
    # None means "no total for this bucket" and is skipped. Coercing it
    # to 0 here would make the test pass for the wrong reason: a bucket
    # that lost its rows entirely would look like a bucket that
    # correctly totaled nothing.
    banked = sum(v for k, v in bucket.items()
                 if k.endswith("_total") and v is not None)
    individual = sum(r.value for r in surface.results
                     if r.value is not None and r.arm == "individual_health")
    assert banked == pytest.approx(individual), (
        "the buckets do not account for exactly the individual-health values "
        "that carry a number"
    )
    # And removing the unresolved row changes nothing.
    without = QualifiedEconomics(
        results=tuple(r for r in surface.results if r.value is not None))
    assert without.bucket()["evidence_qualified_total"] == (
        bucket["evidence_qualified_total"])


def test_the_reproductive_arm_stays_separate(surface) -> None:
    excluded = surface.bucket()["separate_arm_excluded"]
    arms = {x["arm"] for x in excluded}
    assert "reproductive" in arms and "payer" in arms
    for entry in excluded:
        assert entry["arm"] != "individual_health"


def test_scenario_value_is_visibly_labelled(surface) -> None:
    html = build_qualified_economics_html(surface).lower()
    assert "scenario" in html or "synthetic" in html
    assert "50,000" in html          # shown, not hidden
    assert "$2,440" in build_qualified_economics_html(surface)


def test_expected_future_is_not_the_same_thing_as_conditional_payoff() -> None:
    """§25. A conditional payoff presented as expected value inflates by the
    reciprocal of an exposure probability that is often 0.02."""
    bases = {r.exposure_basis for r in ROUTES if r.exposure_basis}
    assert {"plausible_future", "hypothetical"} <= bases
    for entry in ROUTES:
        if entry.exposure_basis == "hypothetical":
            assert entry.route is not Route.QUANTIFIABLE_NOW


def test_the_testing_cost_perspective_is_explicit() -> None:
    r = cash_perspectives(total_avoided=1_000.0, total_intervention=200.0,
                          testing_cost=1_500.0, total_net=1_000.0,
                          has_items=True)
    assert r["downstream_cash_impact"] != r["full_program_cash_impact"]
    assert "perspective" in r["verdict"]


def test_health_and_cash_are_separated_in_the_rendered_report() -> None:
    from econ.report_payload import build_payload
    from report.econ_report import render_econ_report

    text = re.sub(r"<[^>]+>", " ", render_econ_report(build_payload())).lower()
    assert "health value and cash impact" in text
    assert "full-program perspective" in text


def test_unpriced_findings_read_as_a_standard_not_a_gap() -> None:
    from econ.report_payload import build_payload
    from report.econ_report import render_econ_report

    text = re.sub(r"<[^>]+>", " ", render_econ_report(build_payload()))
    assert "Actionable findings not assigned a dollar value" in text
    # §56: implementation-facing wording must not reach the primary surface.
    assert "routed to the engine" not in text.lower()


def test_the_routing_block_renders_every_category() -> None:
    html = build_finding_routing_html().lower()
    assert html
    for heading in ("evidence-qualified value", "conditional",
                    "separate beneficiary arm", "intentionally unpriced"):
        assert heading in html
