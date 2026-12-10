# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Six gates, decided independently. The matrices prove the independence."""

import pytest

from econ.attribution_decision import (AttributionState, InformationTiming,
                                       decide)
from econ.comparator_admissibility import CHECKS, Admissibility, classify
from econ.multi_outcome import Completeness, completeness_for
from econ.precision_gate import (Precision, assess, nmb_range,
                                 sign_can_change)
from econ.validation_profile import (PATHWAYS, Transportability,
                                     all_profiles, profile_for,
                                     transportability_for)


# ── D8: comparator and attribution are independent ───────────────────

def test_a_valid_comparator_can_coexist_with_refuted_attribution():
    """THE DEFECT THIS CLOSES. The two were derived from one boolean, so
    attribution could never fail while a comparator held -- exactly
    backwards, since attribution is the dimension that fails WHILE the
    comparator is valid."""
    d = decide("benefit:pgx:tacrolimus_dosing")
    assert d.state is AttributionState.REFUTED
    # Its comparator is real: weight-based dosing with monitoring.
    assert "therapeutic drug monitoring" in d.counterfactual_id
    assert d.management_change is True
    assert d.health_effect_change is False


def test_attribution_is_independent_of_comparator_success():
    """PART 18. Comparator success must not force attribution success.

    RENAMED, AND THE CLAIM CORRECTED. This was
    `test_the_four_permitted_combinations_all_occur`, asserting in its
    docstring that "every combination appears". Two of four appear:
    (False, False) and (False, True). The line that would have caught the
    discrepancy was `assert (False, True) not in seen or True` -- always
    true, and `(False, True)` IS in `seen`, so without the `or True` it
    failed. A trailing tautology was holding up a false headline.

    `forbidden` was computed and never asserted on. It is asserted now.

    What the profiles genuinely establish is independence in one
    direction: comparator_ok is uniformly False here while attribution_ok
    varies, across four distinct attribution states. That is the real
    result and it is what this test now says.
    """
    seen = {(p.comparator_ok, p.attribution_ok) for p in all_profiles()}

    # Attribution varies while comparator does not -- the independence
    # PART 18 is about.
    assert len({a for _c, a in seen}) >= 2, seen
    assert {c for c, _a in seen} == {False}, (
        "comparator_ok now varies; the independence claim below needs "
        f"re-deriving rather than re-asserting: {seen}")

    # The combination PART 18 forbids: comparator passing while
    # attribution silently fails.
    forbidden = [p for p in all_profiles()
                 if p.comparator_ok and not p.attribution_ok]
    assert forbidden == [], forbidden

    attribution_states = {p.attribution_status for p in all_profiles()}
    assert len(attribution_states) >= 3, attribution_states


def test_attribution_turns_on_timing_not_on_clinical_meaningfulness():
    """A genotype can be real, guideline-endorsed and contribute
    nothing, because standard care reaches the same management in
    time."""
    tac = decide("benefit:pgx:tacrolimus_dosing")
    aba = decide("benefit:pgx:abacavir")
    assert tac.usual_care_information_timing \
        is InformationTiming.AFTER_EXPOSURE_VIA_MONITORING
    assert aba.usual_care_information_timing \
        is InformationTiming.ONLY_BY_GENOTYPING
    assert aba.timing_gap_matters and tac.timing_gap_matters
    # Same timing category, opposite verdicts -- because the monitoring
    # arrives before the outcome in one case and not the other.
    assert aba.state is AttributionState.ESTABLISHED
    assert tac.state is AttributionState.REFUTED


def test_a_refusal_never_generalises_across_pathways_sharing_a_gene():
    lipid = decide("benefit:monogenic:ldlr")
    assert lipid.state is AttributionState.REFUTED
    assert decide("benefit:pgx:clopidogrel").state \
        is not AttributionState.REFUTED


# ── D9: comparator admissibility ─────────────────────────────────────

def test_no_registered_arm_may_promote_the_strongest_qualification():
    from econ.comparator_admissibility import audit
    assert audit()["may_promote_strongest"] == []


def test_a_null_study_cannot_certify_a_positive_figure():
    """PART 5. A study whose interval straddles zero has not measured a
    difference. Reporting it as support inverts what it found."""
    assert classify("thiopurine_topic") is Admissibility.NULL_RESULT
    assert not Admissibility.NULL_RESULT.may_promote_strongest_qualification


def test_a_sign_flipping_study_is_not_one_result():
    """Positive from one perspective and negative from another at the
    same timepoint. Which is quoted is a choice, and it must be visible."""
    c = CHECKS["tricyclic_pgx_trial"]
    assert c.sign_flips_by_perspective
    assert classify("tricyclic_pgx_trial") in (
        Admissibility.NULL_RESULT, Admissibility.DIFFERENT_PERSPECTIVE)


def test_structural_mismatches_are_not_rebasable():
    """PART 7. A different comparator is a different model, not a price
    adjustment."""
    c = CHECKS["heterozygous_fh_kazi"]
    assert "comparator" in c.structural_mismatches
    assert "price_year" in c.rebasable_mismatches
    # Structural decides, even though a rebasable dimension is present.
    assert classify("heterozygous_fh_kazi") is \
        Admissibility.DIFFERENT_COMPARATOR


# ── D10: transportability ────────────────────────────────────────────

def test_published_does_not_mean_applicable():
    """PART 19."""
    assert transportability_for("thiopurines_azathioprine_6_mercaptopurine"
                                ).status is Transportability.NON_TRANSFERABLE
    assert transportability_for("nonexistent").status \
        is Transportability.UNKNOWN


def test_a_rebasing_must_be_performed_not_merely_possible():
    """REBASABLE is not DIRECT -- tested on the type, not on a pathway.

    This invariant used to be pinned to abacavir, which made it a
    hostage to evidence: when research showed that arm was not
    rebasable after all, a rule about the TYPE failed for a reason that
    had nothing to do with the rule.
    """
    assert not Transportability.REBASABLE.permits_strongest_tier
    assert Transportability.DIRECT.permits_strongest_tier
    for name in PATHWAYS:
        t = transportability_for(name)
        if t.status is Transportability.REBASABLE:
            assert t.requires_rebasing and t.rebasing_dimensions, (
                f"{name} claims REBASABLE without naming a dimension")


def test_abacavir_is_not_described_as_one_lookup_from_promoting():
    """The recovered price year made this arm look nearly admissible.

    Its own stated enabling condition -- abacavir cheaper per month
    than tenofovir -- has reversed sign at current acquisition prices,
    so the blocking axis is structural and no rebasing reaches it.
    """
    t = transportability_for("abacavir")
    assert t.status is Transportability.NON_TRANSFERABLE
    assert not t.requires_rebasing
    assert t.research_id, "a reversed premise must cite its evidence"
    check = CHECKS["abacavir_schackman"]
    assert "price_year" not in check.mismatches
    assert check.structural_mismatches


# ── D11: precision ───────────────────────────────────────────────────

def test_the_precision_matrix_distinguishes_five_shapes():
    """PART 20."""
    assert assess("abacavir_effect") is Precision.TIGHT
    assert assess("clopidogrel_effect") is Precision.CROSSES_NULL
    assert assess("warfarin_bleeding") is Precision.CROSSES_NULL
    assert assess("thiopurine_carrier_effect") \
        is Precision.WIDE_BUT_DIRECTIONAL
    assert assess("never_assessed") is Precision.UNCHARACTERIZED


def test_sparse_events_are_flagged_however_dramatic_the_ratio():
    """PART 10. Two against eight is a real comparison and a fragile
    one, and the fragility does not show in the ratio."""
    from econ.precision_gate import ASSESSMENTS
    w = ASSESSMENTS["warfarin_bleeding"]
    assert w.total_events == 10 and w.is_sparse
    assert w.point == 0.24          # dramatic
    assert not w.classify().supports_a_robust_claim


def test_a_sign_changing_result_is_not_robust():
    """PART 9. A result that can be positive or negative under its own
    interval is not robust whatever its center says."""
    lo, hi = nmb_range(100_000.0, (-0.009, 0.010), (-682.0, 569.0))
    assert sign_can_change(lo, hi)
    assert lo < 0 < hi


def test_a_wide_interval_still_supports_a_direction():
    """An eightyfold interval excluding the null tells you the direction
    and not the magnitude, and saying so is more useful than refusing."""
    p = assess("thiopurine_carrier_effect")
    assert p.supports_a_direction and not p.supports_a_robust_claim


# ── D12: harm completeness ───────────────────────────────────────────

def test_five_of_six_pathways_are_one_sided_by_construction():
    from econ.multi_outcome import audit
    a = audit()
    assert a["by_completeness"]["MODEL_ONE_SIDED"] == 5
    assert a["permitting_strongest_tier"] == ["benefit:pgx:abacavir"]


def test_the_antiplatelet_harm_moved_the_wrong_way():
    """Escalation buys ischemic protection and PAYS in bleeding."""
    from econ.multi_outcome import outcomes_for
    p = outcomes_for("benefit:pgx:clopidogrel")
    bleed = [o for o in p.harms if "bleeding" in o.name][0]
    assert bleed.p_genomic > bleed.p_usual
    assert not bleed.modeled
    assert completeness_for("benefit:pgx:clopidogrel") \
        is Completeness.MODEL_ONE_SIDED


def test_a_one_sided_model_cannot_reach_the_strongest_tier():
    assert not Completeness.MODEL_ONE_SIDED.permits_strongest_tier
    assert not Completeness.MODEL_PARTIAL.permits_strongest_tier
    assert Completeness.MODEL_COMPLETE.permits_strongest_tier


# ── PART 22: headline eligibility requires every gate ────────────────

def test_headline_eligibility_requires_all_six_gates():
    for p in all_profiles():
        assert p.headline_eligible == (p.gates_passed == 6)
        if not p.headline_eligible:
            assert p.binding_gates, p.economic_pathway_id


def test_no_pathway_currently_passes_all_six():
    """The honest state. The best reaches four of six."""
    from econ.validation_profile import audit
    a = audit()
    assert a["headline_eligible"] == 0
    assert max(a["gates_passed"].values()) == 4


def test_the_profile_keeps_six_separate_verdicts():
    """PART 21. Collapsing them into one boolean destroys the
    information needed to act on a failure."""
    p = profile_for("abacavir")
    fields = (p.effect_status, p.comparator_status, p.attribution_status,
              p.transportability_status, p.precision_status,
              p.model_completeness_status)
    assert all(isinstance(f, str) and f for f in fields)
    assert len(set(fields)) >= 4, "six dimensions collapsed to too few"


# ── PART 36: mutations that must fail ────────────────────────────────

def test_mutation_aliasing_attribution_to_comparator_would_be_detected():
    """If attribution were derived from comparator again, these two
    pathways would have to agree. They do not."""
    tac = profile_for("tacrolimus_dosing")
    aba = profile_for("abacavir")
    assert tac.attribution_status != aba.attribution_status
    assert not any(p.comparator_ok and p.attribution_ok
                   for p in all_profiles()), (
        "no pathway currently passes both; if one did, verify the two "
        "gates are still deciding independently")


def test_mutation_accepting_a_null_comparator_would_be_detected():
    assert classify("thiopurine_topic") is Admissibility.NULL_RESULT
    assert not classify("thiopurine_topic"
                        ).may_promote_strongest_qualification


def test_mutation_ignoring_a_crossing_interval_would_be_detected():
    assert not assess("clopidogrel_effect").supports_a_robust_claim


def test_mutation_removing_a_harm_branch_would_be_detected():
    from econ.multi_outcome import outcomes_for
    for pid in ("benefit:pgx:clopidogrel", "benefit:pgx:warfarin_dosing",
                "benefit:pgx:tacrolimus_dosing",
                "benefit:pgx:irinotecan_dosing"):
        assert outcomes_for(pid).unmodelled_harms, pid
