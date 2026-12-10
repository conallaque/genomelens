# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Diagnoses and family history must move the counterfactual, DOWNWARD.

These tests are written before the module they exercise, because the thing
being pinned is a DIRECTION and directions are exactly what an implementation
written first will quietly get backwards. The product thesis is "what is the
value of knowing EARLIER", so anything that makes usual care find the
condition sooner, or at all, must SUBTRACT from the genomic answer. An
implementation that made a strong family history look valuable would be
selling the wrong number with total confidence.

The second thing pinned here is the refusal. There is no registered parameter
in this repo for "how much does a referral-threshold pedigree raise usual-care
detection probability". Passing the unmodified baseline through in its absence
would report the NO-family-history answer as though it applied to the
STRONG-family-history case -- a silent, invisible, wrong number. Refusing is
worse for the demo and better for the user, and these tests make the refusal
non-negotiable.

Every numeric parameter used below is SYNTHETIC and labeled as such. None of
it is a clinical claim.
"""
from __future__ import annotations

import pytest

from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, FamilyHistory,
                                         FamilyHistoryEntry,
                                         FamilyHistoryStrength, Relation)
from core.use_context import Tristate
from econ.attribution_v2 import DiscoveryModel, InterventionEffect
from econ.discovery_modifiers import (DISCOVERY_TARGETS, DiscoveryModifier,
                                      Magnitude, ManagementNeed,
                                      ModifiedAttribution, ModifierDirection,
                                      ModifierTarget, Quantification,
                                      ValueDirection, compose_discovery,
                                      context_modifiers, diagnosis_modifiers,
                                      family_history_modifiers,
                                      quantify_synthetically,
                                      synthetic_magnitude)

CONDITION = "synthetic condition alpha"
OTHER_CONDITION = "synthetic condition beta"


# ── synthetic fixtures ───────────────────────────────────────────────────

def _baseline(t2: float = 10.0, p: float = 0.5) -> DiscoveryModel:
    """The usual-care counterfactual for someone with NO recorded modifier."""
    return DiscoveryModel(genomic_discovery_time=0.0,
                          usual_care_discovery_time=t2,
                          usual_care_detection_probability=p,
                          provenance="SYNTHETIC baseline for unit test")


def _effect() -> InterventionEffect:
    return InterventionEffect(
        event_rate_ratio=0.5, utility_well=0.90, utility_with_event=0.60,
        mortality_after_event=0.05, annual_cost=500.0, event_cost=20_000.0,
        provenance="SYNTHETIC demo intervention", source_tier="assumption")


def _ctx(*, diagnoses=(), family_history=None) -> ClinicalStateContext:
    return ClinicalStateContext(
        sample_id="synthetic", diagnoses=tuple(diagnoses),
        family_history=family_history or FamilyHistory(),
        context_source="unit test fixture", is_scenario=True)


def _diagnosed(status: DiagnosisStatus,
               condition: str = CONDITION) -> ClinicalStateContext:
    return _ctx(diagnoses=(Diagnosis(condition=condition, status=status,
                                     source="synthetic"),))


def _no_family_history() -> ClinicalStateContext:
    """Asked, and explicitly negative -- CONFIRMED_ABSENT, not unrecorded."""
    return _ctx(family_history=FamilyHistory(entries=(),
                                             history_taken=Tristate.YES,
                                             source="synthetic"))


def _strong_family_history(
        condition: str = CONDITION) -> ClinicalStateContext:
    """Two affected first-degree relatives: the referral-threshold pedigree."""
    return _ctx(family_history=FamilyHistory(
        entries=(FamilyHistoryEntry(condition=condition,
                                    relation=Relation.MOTHER,
                                    age_at_diagnosis=44.0),
                 FamilyHistoryEntry(condition=condition,
                                    relation=Relation.SIBLING,
                                    age_at_diagnosis=51.0)),
        history_taken=Tristate.YES, source="synthetic"))


def _weak_fh() -> ClinicalStateContext:
    """Third-degree relative only: below every referral threshold."""
    return _ctx(family_history=FamilyHistory(
        entries=(FamilyHistoryEntry(condition=CONDITION,
                                    relation=Relation.COUSIN),),
        history_taken=Tristate.YES))


def _moderate_fh() -> ClinicalStateContext:
    """One first-degree relative, diagnosed late."""
    return _ctx(family_history=FamilyHistory(
        entries=(FamilyHistoryEntry(condition=CONDITION,
                                    relation=Relation.FATHER,
                                    age_at_diagnosis=66.0),),
        history_taken=Tristate.YES))


def _attr(context: ClinicalStateContext, *, condition: str = CONDITION,
          baseline: DiscoveryModel | None = None,
          modifiers=None) -> ModifiedAttribution:
    return ModifiedAttribution(
        pathway_id="synthetic-pathway",
        discovery=compose_discovery(
            baseline or _baseline(),
            (context_modifiers(context, condition)
             if modifiers is None else tuple(modifiers)),
            condition=condition),
        effect=_effect(), baseline_event_hazard=0.01)


# ══════════════════════════════════════════════════════════════════════════
# Section 7 — a diagnosis changes the baseline state, not just the label
# ══════════════════════════════════════════════════════════════════════════

def test_an_active_diagnosis_collapses_genomic_discovery_value() -> None:
    """THE FLAGSHIP. Same genotype, same pathway, same intervention.

    Case A: genomic predisposition, no diagnosis on record.
    Case B: genomic predisposition, condition ALREADY DIAGNOSED and active.

    B has more disease and LESS genomic discovery value, because the care
    system already holds the diagnosis: there is nothing left to discover.
    An engine that reported B >= A would be pricing a discovery that already
    happened.
    """
    undiagnosed = _attr(_ctx()).genomic_incremental_nmb
    diagnosed = _attr(_diagnosed(DiagnosisStatus.ACTIVE)) \
        .genomic_incremental_nmb

    assert undiagnosed.established, undiagnosed.reason
    assert diagnosed.established, diagnosed.reason
    assert diagnosed.value < undiagnosed.value, (
        "a condition the care system already has on its books cannot be "
        "worth MORE to discover than the same condition in someone "
        "undiagnosed")
    assert undiagnosed.value > 0
    assert diagnosed.value == pytest.approx(0.0, abs=1e-9)


def test_the_already_diagnosed_case_still_needs_management() -> None:
    """Discovery value falling is NOT management need falling.

    The two are different questions and the flagship result is only honest
    if they are answered separately. Someone with active disease needs at
    least as much management as someone merely predisposed.
    """
    r = _attr(_diagnosed(DiagnosisStatus.ACTIVE))
    assert r.management_need is not ManagementNeed.LOWER
    assert r.management_need is ManagementNeed.HIGHER
    assert r.direction_on_genomic_discovery_value is ValueDirection.LOWERS


def test_management_and_discovery_refuse_independently() -> None:
    """The sharpest proof the two channels are not collapsed: they cross.

    ACTIVE     discovery resolves to a number, management REFUSES (the
               diagnosed cohort does not start in the well state and no
               starting-state distribution is registered).
    SUSPECTED  discovery REFUSES (an open workup changes detection by an
               unregistered amount), management resolves to a number.

    One object, two answers, opposite resolution states. A collapsed
    implementation cannot produce this.
    """
    active = _attr(_diagnosed(DiagnosisStatus.ACTIVE))
    suspected = _attr(_diagnosed(DiagnosisStatus.SUSPECTED))

    assert active.genomic_incremental_nmb.established
    assert not active.management_nmb.established

    assert not suspected.genomic_incremental_nmb.established
    assert suspected.management_nmb.established


def test_an_unquantified_non_discovery_modifier_does_not_refuse_discovery(
) -> None:
    """Refusal is PER CHANNEL, not global.

    The active-diagnosis bundle carries an unquantified disease-state
    modifier. It must not poison the discovery answer, which does not
    depend on it -- but it must still be named in the output rather than
    dropped.
    """
    r = _attr(_diagnosed(DiagnosisStatus.ACTIVE))
    assert r.genomic_incremental_nmb.established
    assert (ModifierTarget.EXISTING_DISEASE_STATE.value
            in r.discovery.unresolved_channels)


def test_active_resolved_and_suspected_are_three_counterfactuals() -> None:
    """A diagnosis is a label with a tense and the tenses do not agree.

    ACTIVE     already discovered -> a number, and that number is zero.
    RESOLVED   back in the undiagnosed population for discovery, but the
               care system carries a prior -> direction only.
    SUSPECTED  a workup is open right now -> direction only, and a
               different missing parameter from RESOLVED.
    """
    active = _attr(_diagnosed(DiagnosisStatus.ACTIVE))
    resolved = _attr(_diagnosed(DiagnosisStatus.RESOLVED))
    suspected = _attr(_diagnosed(DiagnosisStatus.SUSPECTED))

    assert active.genomic_incremental_nmb.established
    assert not resolved.genomic_incremental_nmb.established
    assert not suspected.genomic_incremental_nmb.established

    # resolved and suspected both refuse, but not for the same reason
    assert (resolved.genomic_incremental_nmb.reason
            != suspected.genomic_incremental_nmb.reason)
    assert set(resolved.discovery.missing_parameters) \
        != set(suspected.discovery.missing_parameters)

    # ...and all three are distinguishable in the serialized output
    keys = {r.as_dict()["discovery"]["modifier_ids"]
            for r in (active, resolved, suspected)}
    assert len(keys) == 3


def test_active_and_history_coincide_on_discovery_deliberately() -> None:
    """Both are on the books, so both have nothing left to discover.

    The collapse is intentional, so it is pinned: they must agree on the
    discovery channel and disagree somewhere else, proving the equality is
    a decision rather than an accident.
    """
    active = _attr(_diagnosed(DiagnosisStatus.ACTIVE))
    history = _attr(_diagnosed(DiagnosisStatus.HISTORY))

    assert (active.genomic_incremental_nmb.value
            == pytest.approx(history.genomic_incremental_nmb.value))
    assert active.management_need is not history.management_need


def test_an_unknown_diagnosis_tense_refuses_it_is_not_undiagnosed() -> None:
    """UNKNOWN is not "no diagnosis confirmed".

    Someone wrote this condition into the record and did not say the tense.
    Every tense implies a different counterfactual, so the honest answer is
    a refusal -- never the undiagnosed answer.
    """
    unknown = _attr(_diagnosed(DiagnosisStatus.UNKNOWN))
    undiagnosed = _attr(_ctx())

    assert undiagnosed.genomic_incremental_nmb.established
    assert not unknown.genomic_incremental_nmb.established
    assert unknown.discovery.missing_parameters, (
        "a refusal must name what is missing")


def test_no_diagnosis_entry_is_a_caveated_identity() -> None:
    """Absence of a record is not a record of absence.

    The baseline DiscoveryModel IS the no-recorded-modifier population, so
    an absent record warrants no modification and the number is produced --
    the genome-only default must stay computable. But the output has to
    carry the caveat, because nobody confirmed this person is undiagnosed.
    """
    r = _attr(_ctx())
    assert r.genomic_incremental_nmb.established
    assert r.discovery.assumes_unverified_absence is True
    assert "unverified" in r.as_dict()["discovery"]["caveats"][0].lower()


def test_a_diagnosis_record_that_is_present_removes_nothing_silently(
) -> None:
    """A recorded diagnosis for a DIFFERENT condition is not an assessment
    of this one, so the caveat stays.

    `has_modality("diagnoses")` being True says somebody has some diagnosis,
    not that anyone considered this condition.
    """
    ctx = _diagnosed(DiagnosisStatus.ACTIVE, condition=OTHER_CONDITION)
    r = _attr(ctx, condition=CONDITION)
    assert r.discovery.assumes_unverified_absence is True
    assert r.genomic_incremental_nmb.established


def test_ruled_out_declares_indeterminate_rather_than_guessing() -> None:
    """A closed negative workup has two readings and neither is registered.

    It could mean the care system will not look again soon (so the genomic
    advantage grows) or that the exclusion was correct. Emitting a guessed
    sign would be worse than emitting none, so the direction itself is
    INDETERMINATE -- and INDETERMINATE still refuses the number.
    """
    r = _attr(_diagnosed(DiagnosisStatus.RULED_OUT))
    assert not r.genomic_incremental_nmb.established
    assert r.direction_on_genomic_discovery_value \
        is ValueDirection.INDETERMINATE
    mods = diagnosis_modifiers(_diagnosed(DiagnosisStatus.RULED_OUT),
                               CONDITION)
    assert all(m.direction is ModifierDirection.INDETERMINATE for m in mods)


# ══════════════════════════════════════════════════════════════════════════
# Section 8 — family history modifies the counterfactual
# ══════════════════════════════════════════════════════════════════════════

def test_strong_family_history_points_usual_care_detection_up() -> None:
    """Same genotype, opposite pedigrees.

    A referral-threshold pedigree puts the person in a surveillance
    program, so usual care is more likely to find the condition and
    likely to find it sooner. Both directions must be declared.
    """
    mods = family_history_modifiers(_strong_family_history(), CONDITION)
    by_target = {m.target: m for m in mods}

    assert (by_target[ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY]
            .direction is ModifierDirection.INCREASE)
    assert (by_target[ModifierTarget.USUAL_CARE_DISCOVERY_TIME]
            .direction is ModifierDirection.DECREASE)


def test_strong_family_history_lowers_the_genomic_discovery_advantage(
) -> None:
    """The counterintuitive direction, stated as a value claim."""
    r = _attr(_strong_family_history())
    assert r.direction_on_genomic_discovery_value is ValueDirection.LOWERS


def test_strong_family_history_refuses_and_names_the_parameter() -> None:
    """No registered magnitude, so no number -- and the refusal is specific.

    "Cannot compute" is useless to an evidence-blockers list. The reason
    must name the parameter a study would have to supply.
    """
    no_fh = _attr(_no_family_history()).genomic_incremental_nmb
    strong = _attr(_strong_family_history()).genomic_incremental_nmb

    assert no_fh.established, "the negative pedigree must stay computable"
    assert not strong.established
    assert "family_history" in strong.reason or "pedigree" in strong.reason
    assert any("family_history" in p for p in
               _attr(_strong_family_history()).discovery.missing_parameters)


def test_the_refusal_does_not_pass_the_baseline_through() -> None:
    """THE DEFECT THIS MODULE EXISTS TO PREVENT.

    Silently ignoring an unquantified modifier would hand the consumer the
    no-family-history number labeled as the strong-family-history answer.
    The composed model must be absent, not equal to the baseline.
    """
    composed = compose_discovery(
        _baseline(), context_modifiers(_strong_family_history(), CONDITION),
        condition=CONDITION)
    assert composed.model is None, (
        "a refused composition must not hand back a usable DiscoveryModel")
    assert not composed.usual_care_detection_probability.established
    assert not composed.usual_care_discovery_time.established


def test_direction_survives_the_refusal() -> None:
    """"Usual care would probably find this sooner, and we cannot yet say
    how much sooner" must be expressible in one object."""
    composed = compose_discovery(
        _baseline(), context_modifiers(_strong_family_history(), CONDITION),
        condition=CONDITION)

    assert (composed.direction_for(ModifierTarget.USUAL_CARE_DISCOVERY_TIME)
            is ModifierDirection.DECREASE)
    assert (composed.direction_for(
        ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY)
        is ModifierDirection.INCREASE)
    assert composed.direction_on_genomic_discovery_value \
        is ValueDirection.LOWERS

    d = composed.as_dict()
    assert d["direction_on_genomic_discovery_value"] == "lowers"
    assert d["magnitude_established"] is False


def test_not_recorded_family_history_is_not_confirmed_absent() -> None:
    """Unknown is not negative -- the invariant the context object exists
    to protect, carried through to the economics.

    Both cases produce a number (the baseline is the no-modifier
    population), and they must still be distinguishable: only one of them
    was actually asked.
    """
    unrecorded = _ctx()
    assert (unrecorded.family_history_strength(CONDITION)
            is FamilyHistoryStrength.NOT_RECORDED)
    assert (_no_family_history().family_history_strength(CONDITION)
            is FamilyHistoryStrength.CONFIRMED_ABSENT)

    a = compose_discovery(_baseline(),
                          family_history_modifiers(unrecorded, CONDITION))
    b = compose_discovery(_baseline(),
                          family_history_modifiers(_no_family_history(),
                                                   CONDITION))
    assert a.assumes_unverified_absence is True
    assert b.assumes_unverified_absence is False
    assert a.as_dict()["caveats"] != b.as_dict()["caveats"]


def test_weak_family_history_is_unquantified_not_a_modelled_zero() -> None:
    """A sub-referral-threshold pedigree is not a measured absence of effect.

    `FamilyHistoryStrength.elevates_usual_care_suspicion` is False for WEAK,
    which says the pedigree does not cross a REFERRAL threshold -- not that
    its effect on detection is nil. Emitting a quantified zero here would
    repeat exactly the conflation `value_of_knowing_earlier` was written to
    stop: a zero is a claim, a null is an admission.
    """
    weak_ctx = _weak_fh()
    assert (weak_ctx.family_history_strength(CONDITION)
            is FamilyHistoryStrength.WEAK)

    mods = family_history_modifiers(weak_ctx, CONDITION)
    applicable = [m for m in mods if m.direction.applicable]
    assert applicable, "WEAK must not be dropped as a no-op"
    assert all(m.quantification is Quantification.UNQUANTIFIED
               for m in applicable)
    assert not _attr(weak_ctx).genomic_incremental_nmb.established


def test_moderate_and_strong_name_different_missing_parameters() -> None:
    """The referral criteria differ, so the studies that would settle them
    differ, so the blockers are not interchangeable."""
    moderate_ctx = _moderate_fh()
    assert (moderate_ctx.family_history_strength(CONDITION)
            is FamilyHistoryStrength.MODERATE)

    mod = {m.missing_parameter for m
           in family_history_modifiers(moderate_ctx, CONDITION)}
    strong = {m.missing_parameter for m
              in family_history_modifiers(_strong_family_history(),
                                          CONDITION)}
    assert mod and strong and mod.isdisjoint(strong)


# ══════════════════════════════════════════════════════════════════════════
# Quantification: a sourced magnitude does produce a number
# ══════════════════════════════════════════════════════════════════════════

def test_a_synthetic_quantified_modifier_produces_a_number() -> None:
    """Quantify the family-history modifiers with an explicitly synthetic,
    clearly-labeled test factor. The refusal must lift."""
    mods = tuple(quantify_synthetically(m, factor=0.5,
                                        note="unit test, not evidence")
                 if m.target in DISCOVERY_TARGETS and m.direction.applicable
                 else m
                 for m in family_history_modifiers(_strong_family_history(),
                                                   CONDITION))
    r = _attr(_strong_family_history(), modifiers=mods)
    nmb = r.genomic_incremental_nmb
    assert nmb.established, nmb.reason
    assert "SYNTHETIC" in nmb.provenance


def test_the_quantified_family_history_number_moves_value_down() -> None:
    """PROOF THAT VALUE CAN GO DOWN.

    Identical genotype, identical intervention, identical baseline pathway.
    The only difference is a strong pedigree, quantified with a synthetic
    factor that makes usual care find the condition in half the time and
    miss half as often. The genomic incremental value MUST fall.
    """
    mods = tuple(quantify_synthetically(m, factor=0.5, note="unit test")
                 if m.target in DISCOVERY_TARGETS and m.direction.applicable
                 else m
                 for m in family_history_modifiers(_strong_family_history(),
                                                   CONDITION))
    with_fh = _attr(_strong_family_history(),
                    modifiers=mods).genomic_incremental_nmb
    without_fh = _attr(_no_family_history()).genomic_incremental_nmb

    assert with_fh.established and without_fh.established
    assert with_fh.value < without_fh.value, (
        "a strong family history makes usual care more likely to get there "
        "first, which REDUCES what the genome adds")


def test_the_composed_model_moves_the_two_inputs_in_the_declared_direction(
) -> None:
    """The declared direction and the arithmetic must agree."""
    mods = tuple(quantify_synthetically(m, factor=0.5, note="unit test")
                 if m.target in DISCOVERY_TARGETS and m.direction.applicable
                 else m
                 for m in family_history_modifiers(_strong_family_history(),
                                                   CONDITION))
    base = _baseline(t2=10.0, p=0.5)
    composed = compose_discovery(base, mods, condition=CONDITION)

    assert composed.usual_care_discovery_time.value == pytest.approx(5.0)
    assert composed.usual_care_detection_probability.value \
        == pytest.approx(0.75)
    assert composed.model is not None
    assert composed.model.lead_time == pytest.approx(5.0)


def test_a_magnitude_that_contradicts_its_direction_is_rejected() -> None:
    """A QUANTIFIED modifier whose factor points the other way is a bug, and
    the only place to catch it is construction."""
    shorten = family_history_modifiers(_strong_family_history(), CONDITION)
    time_mod = next(m for m in shorten
                    if m.target is ModifierTarget.USUAL_CARE_DISCOVERY_TIME)
    with pytest.raises(ValueError, match="direction"):
        quantify_synthetically(time_mod, factor=1.4, note="wrong way")


def test_a_magnitude_cannot_be_attached_to_an_indeterminate_direction(
) -> None:
    """If the sign is not established, a magnitude is meaningless."""
    mods = diagnosis_modifiers(_diagnosed(DiagnosisStatus.RULED_OUT),
                               CONDITION)
    with pytest.raises(ValueError, match="indeterminate"):
        quantify_synthetically(mods[0], factor=0.5, note="nonsense")


def test_a_magnitude_on_a_non_discovery_target_is_rejected() -> None:
    """This module composes the two discovery channels and nothing else.

    Accepting a factor on baseline risk would record a magnitude that never
    gets applied -- a number in the audit trail that changed no answer.
    """
    with pytest.raises(ValueError, match="composes only"):
        DiscoveryModifier(
            modifier_id="bogus", target=ModifierTarget.BASELINE_RISK,
            direction=ModifierDirection.INCREASE, rationale="synthetic",
            source_modality="diagnoses",
            magnitude=synthetic_magnitude(1.3, "synthetic"))


def test_an_unquantified_applicable_modifier_must_name_its_parameter(
) -> None:
    with pytest.raises(ValueError, match="missing_parameter"):
        DiscoveryModifier(
            modifier_id="bogus",
            target=ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
            direction=ModifierDirection.DECREASE, rationale="synthetic",
            source_modality="family_history")


# ══════════════════════════════════════════════════════════════════════════
# Composition mechanics
# ══════════════════════════════════════════════════════════════════════════

def _synth(mid: str, target: ModifierTarget, direction: ModifierDirection,
           factor: float) -> DiscoveryModifier:
    return DiscoveryModifier(
        modifier_id=mid, target=target, direction=direction,
        rationale="synthetic unit-test modifier", source_modality="test",
        magnitude=synthetic_magnitude(factor, "unit test"))


def test_composition_is_order_independent_and_exact() -> None:
    """Three factors, six orderings, one answer -- and it is the product.

    Float multiplication is commutative but NOT associative, so two
    modifiers would pass this by accident. Three will not: the composition
    canonicalizes the fold order rather than relying on the arithmetic.
    """
    import itertools

    factors = (0.3, 0.7, 0.11)
    mods = [_synth(f"m{i}", ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
                   ModifierDirection.DECREASE, f)
            for i, f in enumerate(factors)]
    base = _baseline(t2=10.0)

    answers = {compose_discovery(base, tuple(p))
               .usual_care_discovery_time.value
               for p in itertools.permutations(mods)}
    assert len(answers) == 1, f"order changed the answer: {answers}"

    expected = 10.0
    for f in sorted(factors):
        expected *= f
    assert answers.pop() == expected


def test_detection_probability_composes_on_the_miss_rate() -> None:
    """Factors multiply the MISS probability, which keeps p in [0, 1] for
    free and makes "already discovered" just factor 0.0."""
    base = _baseline(p=0.5)
    one = compose_discovery(base, (
        _synth("a", ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
               ModifierDirection.INCREASE, 0.5),))
    two = compose_discovery(base, (
        _synth("a", ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
               ModifierDirection.INCREASE, 0.5),
        _synth("b", ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
               ModifierDirection.INCREASE, 0.5)))
    assert one.usual_care_detection_probability.value == pytest.approx(0.75)
    assert two.usual_care_detection_probability.value == pytest.approx(0.875)


def test_a_detection_factor_cannot_push_probability_out_of_bounds() -> None:
    base = _baseline(p=0.2)
    c = compose_discovery(base, (
        _synth("a", ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
               ModifierDirection.DECREASE, 4.0),))
    p = c.usual_care_detection_probability.value
    assert 0.0 <= p <= 1.0
    assert c.as_dict()["clamped"] is True


def test_no_modifiers_reproduces_the_baseline_exactly() -> None:
    base = _baseline(t2=7.0, p=0.42)
    c = compose_discovery(base, ())
    assert c.model == base
    assert c.direction_on_genomic_discovery_value is ValueDirection.UNCHANGED


def test_an_incomplete_baseline_refuses_and_says_so() -> None:
    """Nothing to modify is a different failure from nothing to source."""
    c = compose_discovery(DiscoveryModel(), (
        _synth("a", ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
               ModifierDirection.DECREASE, 0.5),))
    assert c.model is None
    assert "baseline" in c.usual_care_discovery_time.reason


def test_conflicting_directions_compose_to_indeterminate() -> None:
    c = compose_discovery(_baseline(), (
        _synth("a", ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
               ModifierDirection.INCREASE, 0.5),
        _synth("b", ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
               ModifierDirection.DECREASE, 1.5)))
    assert c.direction_for(ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY) \
        is ModifierDirection.INDETERMINATE
    assert c.direction_on_genomic_discovery_value \
        is ValueDirection.INDETERMINATE


def test_diagnosis_and_family_history_modifiers_compose_together() -> None:
    """Both modalities feed one bundle; the strongest constraint wins the
    resolution state."""
    ctx = ClinicalStateContext(
        sample_id="synthetic",
        diagnoses=(Diagnosis(condition=CONDITION,
                             status=DiagnosisStatus.ACTIVE),),
        family_history=_strong_family_history().family_history,
        is_scenario=True)
    mods = context_modifiers(ctx, CONDITION)
    sources = {m.source_modality for m in mods}
    assert sources == {"diagnoses", "family_history"}
    # UPDATED when saturation landed. This previously asserted a refusal,
    # because the family-history half is unquantified. It is now resolved,
    # and to ZERO: the ACTIVE diagnosis sets both discovery factors to 0,
    # and every factor is constrained finite and non-negative, so the
    # product is 0 whatever the family-history factor turns out to be.
    # Refusing here would have been refusing to state a value that cannot
    # be anything else. See tests/unit/test_modifier_precedence.py.
    nmb = _attr(ctx).genomic_incremental_nmb
    assert nmb.established and nmb.value == 0.0
    assert "SATURATION" in _attr(ctx).discovery.\
        usual_care_discovery_time.provenance


# ══════════════════════════════════════════════════════════════════════════
# Genericity — the mechanism, not the disease
# ══════════════════════════════════════════════════════════════════════════

def test_the_mechanism_is_condition_agnostic() -> None:
    """Two unrelated condition names, same structure, same modifiers.

    Any per-condition branching would show up here immediately.
    """
    a = diagnosis_modifiers(_diagnosed(DiagnosisStatus.SUSPECTED, "alpha"),
                            "alpha")
    b = diagnosis_modifiers(_diagnosed(DiagnosisStatus.SUSPECTED, "omega"),
                            "omega")
    assert [(m.target, m.direction, m.quantification) for m in a] \
        == [(m.target, m.direction, m.quantification) for m in b]
    assert {m.condition for m in a} == {"alpha"}
    assert {m.condition for m in b} == {"omega"}


def test_every_diagnosis_status_is_handled() -> None:
    """No status may fall through to an empty bundle -- a status nobody
    mapped would silently become "no modifier", i.e. the undiagnosed
    answer."""
    for status in DiagnosisStatus:
        mods = diagnosis_modifiers(_diagnosed(status), CONDITION)
        assert mods, f"{status} produced no modifier at all"


def test_every_family_history_strength_is_handled() -> None:
    """Same argument as for diagnosis status: an unmapped strength would
    fall through to the no-family-history answer."""
    seen = set()
    for ctx in (_ctx(), _no_family_history(), _weak_fh(), _moderate_fh(),
                _strong_family_history()):
        strength = ctx.family_history_strength(CONDITION)
        seen.add(strength)
        assert family_history_modifiers(ctx, CONDITION), \
            f"{strength} produced no modifier at all"
    assert seen == set(FamilyHistoryStrength)


# ══════════════════════════════════════════════════════════════════════════
# Serialization
# ══════════════════════════════════════════════════════════════════════════

def test_as_dict_carries_direction_refusal_and_blockers() -> None:
    d = _attr(_strong_family_history()).as_dict()
    assert d["genomic_incremental_nmb"]["status"] == "unsupported"
    assert d["direction_on_genomic_discovery_value"] == "lowers"
    assert d["discovery"]["missing_parameters"]
    assert d["discovery"]["magnitude_established"] is False


def test_synthetic_magnitudes_are_labelled_in_every_output() -> None:
    mods = tuple(quantify_synthetically(m, factor=0.5, note="unit test")
                 if m.target in DISCOVERY_TARGETS and m.direction.applicable
                 else m
                 for m in family_history_modifiers(_strong_family_history(),
                                                   CONDITION))
    d = _attr(_strong_family_history(), modifiers=mods).as_dict()
    assert d["synthetic"] is True
    assert "SYNTHETIC" in d["genomic_incremental_nmb"]["provenance"]


def test_the_definitional_magnitude_is_not_an_effect_size() -> None:
    """"Already diagnosed means usual care has already discovered it" is a
    tautology from the record, not a parameter anyone measured. It has to
    be tiered as such so an audit does not go looking for the citation."""
    mods = diagnosis_modifiers(_diagnosed(DiagnosisStatus.ACTIVE), CONDITION)
    quantified = [m for m in mods
                  if m.quantification is Quantification.QUANTIFIED
                  and m.magnitude is not None]
    assert quantified
    assert all(m.magnitude.tier == "definitional" for m in quantified)
    assert all(m.magnitude.factor == 0.0 for m in quantified)
