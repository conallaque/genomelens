# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every surfaced finding has an economic destination and a stated reason.

"Reported but not costed" is an absence, and an absence looks identical
whether a finding was weighed and deliberately left unpriced or simply
forgotten. These tests pin the difference, and pin the specific refusals
§19 and §23-§27 require.
"""
from __future__ import annotations

import pytest

from econ.finding_routing import (P_MANAGEMENT_CHANGES, ROUTES, Route,
                                  FindingRoute, route_for, summary,
                                  unpriced_reasons)


def test_every_finding_has_a_route_and_a_reason() -> None:
    assert ROUTES
    for entry in ROUTES:
        assert isinstance(entry.route, Route)
        assert entry.reason.strip(), f"{entry.finding_id} routed with no reason"
        assert entry.section, f"{entry.finding_id} cites no governing section"


def test_benefit_ids_are_unique() -> None:
    """A duplicate id is a double-book waiting to happen."""
    ids = [entry.finding_id for entry in ROUTES]
    assert len(ids) == len(set(ids))


def test_the_route_is_derived_not_declared() -> None:
    """Promotion must require establishing an input, not relabelling."""
    base = FindingRoute(finding_id="x", label="x", has_decision=True,
                        has_comparator=True, missing_parameter="an effect size")
    assert base.route is Route.QUANTIFIABLE_CONDITIONALLY
    promoted = FindingRoute(
        finding_id="x", label="x", has_decision=True, has_comparator=True,
        has_effect_estimate=True, has_economic_parameters=True,
        has_genomic_attribution=True)
    assert promoted.route is Route.QUANTIFIABLE_NOW


def test_who_benefits_is_decided_before_whether_it_can_be_priced() -> None:
    """A reproductive finding with every parameter established still does
    not belong in the individual-health headline."""
    entry = FindingRoute(
        finding_id="x", label="x", has_decision=True, has_comparator=True,
        has_effect_estimate=True, has_economic_parameters=True,
        has_genomic_attribution=True, arm="reproductive", beneficiary="couple")
    assert entry.route is Route.SEPARATE_ARM


# ── §19 ─────────────────────────────────────────────────────────────────────

def test_cad_prs_is_not_promoted_without_the_attribution_parameter() -> None:
    """The chain must run score -> absolute risk -> reclassification ->
    management change -> events. Without the management-change probability
    the model prices statins in general, not the value of knowing."""
    cad = route_for("prs:cad")
    assert cad is not None
    assert cad.route is Route.QUANTIFIABLE_CONDITIONALLY
    assert cad.route is not Route.QUANTIFIABLE_NOW
    assert not cad.has_genomic_attribution
    assert cad.missing_parameter == P_MANAGEMENT_CHANGES


def test_no_polygenic_finding_is_quantifiable_now() -> None:
    for entry in ROUTES:
        if entry.finding_id.startswith("prs:"):
            assert entry.route is not Route.QUANTIFIABLE_NOW


# ── §22 ─────────────────────────────────────────────────────────────────────

def test_warfarin_is_one_benefit_not_two() -> None:
    """CYP2C9 and VKORC1 inform one dosing decision."""
    warfarin = [e for e in ROUTES if "warfarin" in e.finding_id]
    assert len(warfarin) == 1
    assert "CYP2C9" in warfarin[0].label and "VKORC1" in warfarin[0].label

    from econ.health_economics import _canonical_pgx_benefit_id
    assert (_canonical_pgx_benefit_id("CYP2C9", "") ==
            _canonical_pgx_benefit_id("VKORC1", "") ==
            "benefit:pgx:warfarin_dosing")


def test_tpmt_and_nudt15_share_one_benefit_too() -> None:
    entries = [e for e in ROUTES if "thiopurine" in e.finding_id]
    assert len(entries) == 1


# ── §20 ─────────────────────────────────────────────────────────────────────

def test_a_hypothetical_exposure_is_never_labelled_expected_value() -> None:
    """Presenting a conditional payoff as expected value inflates by the
    reciprocal of a probability that is often 0.02."""
    for entry in ROUTES:
        if entry.exposure_basis == "hypothetical":
            assert entry.route is not Route.QUANTIFIABLE_NOW, (
                f"{entry.finding_id} would be summed as present value on a "
                f"hypothetical exposure"
            )


def test_every_quantifiable_now_finding_declares_its_exposure_basis() -> None:
    priced = [e for e in ROUTES if e.route is Route.QUANTIFIABLE_NOW]
    assert priced, "nothing is priced, so this rule is untested"
    for entry in priced:
        assert entry.exposure_basis in ("realized", "plausible_future"), (
            f"{entry.finding_id} is priced without saying whether the "
            f"exposure has happened"
        )


# ── §23-§27 refusals ────────────────────────────────────────────────────────

@pytest.mark.parametrize("finding_id", [
    "composite:longevity",          # §25 valued elsewhere, would double count
    "gabra2:alcohol",               # §26 awareness is not a decision
    "chrna5:nicotine",              # §26
    "predicted:damaging_bulk",      # §27 prediction is not identity
])
def test_these_findings_are_deliberately_unpriced(finding_id) -> None:
    entry = route_for(finding_id)
    assert entry is not None
    assert entry.route is Route.INTENTIONALLY_UNPRICED
    assert entry.reason.strip()


def test_bulk_predicted_variants_can_never_be_summed() -> None:
    """§27 is absolute: not at 142, not at any number."""
    entry = route_for("predicted:damaging_bulk")
    assert entry.route is Route.INTENTIONALLY_UNPRICED
    assert not entry.has_genomic_attribution
    assert not entry.has_effect_estimate


def test_a_carrier_finding_is_not_priced_on_the_affected_disease_pathway() -> None:
    """§23. Pricing the disease pathway for a carrier values a disease they
    do not have."""
    carrier = route_for("mefv:carrier")
    assert carrier.route is Route.SEPARATE_ARM
    assert carrier.arm == "reproductive"
    het = route_for("mefv:heterozygote_health")
    assert het.route is Route.INTENTIONALLY_UNPRICED


def test_reproductive_value_stays_on_its_own_arm() -> None:
    entry = route_for("reproductive:carrier_panel")
    assert entry.route is Route.SEPARATE_ARM
    assert entry.beneficiary != "patient"


def test_cyp2d6_is_not_priced_on_snp_only_evidence() -> None:
    """§5. Reference blocks raise SNP callability; they do not resolve
    CYP2D6 copy number, and a diplotype ignoring duplication errs in the
    direction that matters."""
    for decision in ("benefit:pgx:codeine_tramadol_analgesia", "benefit:pgx:tricyclic_dosing"):
        entry = route_for(decision)
        assert entry.route is not Route.QUANTIFIABLE_NOW
        assert "structural" in entry.missing_parameter or "duplication" in entry.missing_parameter
    # the lumped id was retired by the split (lane B, B17): no route is left under it
    assert route_for("benefit:pgx:codeine_antidepressant_metabolism") is None


# ── the summary surface ─────────────────────────────────────────────────────

def test_summary_accounts_for_every_finding_exactly_once() -> None:
    s = summary()
    assert sum(s["counts"].values()) == s["n_findings"] == len(ROUTES)
    assert set(s["routes"]) == {r.value for r in Route}


def test_unpriced_reasons_are_available_for_the_report() -> None:
    reasons = unpriced_reasons()
    assert reasons
    for label, reason in reasons:
        assert label and reason
