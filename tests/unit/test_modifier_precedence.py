# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A definitive fact can determine a channel an unknown modifier shares.

THE PROBLEM. `compose_discovery` refused a channel whenever ANY modifier on
it was unquantified. That is right almost always — silently passing the
unmodified baseline through would report the no-family-history answer as if
it applied to someone with a strong pedigree. But it produced one wrong
answer: a person whose condition is ALREADY DIAGNOSED has a usual-care
discovery time of zero and a detection probability of one, by definition, and
an unquantified family-history modifier cannot make them less
already-diagnosed.

WHY THIS IS NOT A PRECEDENCE LADDER. The brief proposed ordering definitive
facts above unquantified modifiers. That would be a policy, and policies
weaken refusals in places nobody checked. This is arithmetic instead. Both
composed channels are products:

    discovery time     t    = base · f₁ · f₂ · …
    detection miss     miss = (1 − base) · f₁ · f₂ · …

and `Magnitude.__post_init__` requires every factor to be finite and `>= 0`.
So a factor of exactly 0 makes the product 0 for EVERY admissible value of
the remaining factors, known or not. The channel is determined; refusing it
would refuse to state a value that cannot be anything else.

The tests below prove that claim by quantifying over the unknown factor
rather than asserting the rule.
"""
from __future__ import annotations

import pytest

from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, FamilyHistory,
                                         FamilyHistoryEntry,
                                         FamilyHistoryStrength, Medication,
                                         MedicationStatus, Relation)
from core.use_context import Tristate
from econ.attribution_v2 import DiscoveryModel
from econ.discovery_modifiers import (DISCOVERY_TARGETS, ModifierTarget,
                                      Quantification, compose_discovery,
                                      context_modifiers)

COND = "hereditary hemochromatosis"
BASELINE = DiscoveryModel(usual_care_discovery_time=10.0,
                          usual_care_detection_probability=0.45)


def _ctx(**kw) -> ClinicalStateContext:
    return ClinicalStateContext(sample_id="SYN", sex="M", age_years=48.0,
                                genomic_findings=("HFE C282Y/C282Y",), **kw)


_STRONG_FH = FamilyHistory(
    entries=(FamilyHistoryEntry(COND, Relation.FATHER,
                                age_at_diagnosis=44.0),),
    history_taken=Tristate.YES)
_ACTIVE_DX = (Diagnosis(COND, DiagnosisStatus.ACTIVE),)


def _compose(ctx):
    return compose_discovery(BASELINE, context_modifiers(ctx, COND), COND)


# ── conservative refusal is NOT weakened ─────────────────────────────────

def test_an_unquantified_modifier_alone_still_refuses() -> None:
    """The rule must not become 'resolve whenever anything is known'."""
    md = _compose(_ctx(family_history=_STRONG_FH))
    assert not md.usual_care_discovery_time.established
    assert not md.usual_care_detection_probability.established
    assert md.saturated_channels == ()
    assert md.missing_parameters, "and it still names what is missing"


def test_a_nonzero_quantified_modifier_does_not_rescue_the_channel() -> None:
    """Only SATURATION determines. A merely-known factor does not, because
    the product still depends on the unknown one."""
    from econ.discovery_modifiers import quantify_synthetically
    mods = context_modifiers(_ctx(family_history=_STRONG_FH), COND)
    partly = tuple(
        quantify_synthetically(m, factor=0.5, note="synthetic test")
        if m.target is ModifierTarget.USUAL_CARE_DISCOVERY_TIME else m
        for m in mods)
    md = compose_discovery(BASELINE, partly, COND)
    assert md.usual_care_discovery_time.established
    assert not md.usual_care_detection_probability.established, (
        "the other channel is still blocked by its own unknown")


# ── but a definitive fact determines the channel it saturates ────────────

def test_a_definitive_diagnosis_resolves_despite_an_unknown_modifier() -> None:
    """THE HEADLINE. Active diagnosis + strong family history: the discovery
    channel is determined even though the family-history magnitude is not."""
    md = _compose(_ctx(diagnoses=_ACTIVE_DX, family_history=_STRONG_FH))
    t = md.usual_care_discovery_time
    p = md.usual_care_detection_probability
    assert t.established and t.value == pytest.approx(0.0)
    assert p.established and p.value == pytest.approx(1.0)
    assert set(md.saturated_channels) == {t.value for t in ()} | {
        ModifierTarget.USUAL_CARE_DISCOVERY_TIME.value,
        ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY.value}


def test_the_resolution_says_it_came_from_saturation_and_names_the_gap(
) -> None:
    """A determined value must not look like an estimated one."""
    md = _compose(_ctx(diagnoses=_ACTIVE_DX, family_history=_STRONG_FH))
    prov = md.usual_care_discovery_time.provenance
    assert "DETERMINED BY SATURATION" in prov
    assert "non-negative" in prov
    assert any(b in prov for b in md.missing_parameters), (
        "the unresolved factor is still named, not hidden")


def test_saturation_matches_the_no_unknown_case_exactly() -> None:
    """Adding an unknown modifier to a saturated channel changes nothing —
    which is the whole claim."""
    only_dx = _compose(_ctx(diagnoses=_ACTIVE_DX))
    with_fh = _compose(_ctx(diagnoses=_ACTIVE_DX, family_history=_STRONG_FH))
    assert only_dx.usual_care_discovery_time.value == \
        with_fh.usual_care_discovery_time.value
    assert only_dx.usual_care_detection_probability.value == \
        with_fh.usual_care_detection_probability.value


def test_the_determination_holds_for_EVERY_admissible_unknown_factor(
) -> None:
    """The proof, not the assertion.

    `Magnitude` requires factors finite and >= 0. Quantify the unknown
    family-history factor across that whole admissible range and confirm the
    saturated channel never moves. If any value moved it, saturation would
    be a policy rather than arithmetic.
    """
    from econ.discovery_modifiers import quantify_synthetically
    mods = context_modifiers(
        _ctx(diagnoses=_ACTIVE_DX, family_history=_STRONG_FH), COND)

    # The admissible range depends on BOTH direction and target, and not in
    # the obvious way: on the detection channel the factor multiplies the
    # MISS probability, so "increase detection" needs a factor below 1 while
    # "decrease discovery time" also needs one below 1. Rather than encode
    # that table here and risk encoding it wrong, probe by construction —
    # offer a spread of candidates and keep the ones the guard accepts.
    candidates = (0.0, 1e-9, 0.25, 0.5, 0.999, 1.001, 2.0, 1e6)
    probes_run = 0
    for guess in candidates:
        resolved, ok = [], True
        for m in mods:
            if (m.quantification is Quantification.UNQUANTIFIED
                    and m.target in DISCOVERY_TARGETS):
                try:
                    resolved.append(quantify_synthetically(
                        m, factor=guess, note="probe"))
                except ValueError:
                    ok = False     # inadmissible for this modifier
                    break
            else:
                resolved.append(m)
        if not ok:
            continue
        probes_run += 1
        md = compose_discovery(BASELINE, tuple(resolved), COND)
        assert md.usual_care_discovery_time.value == pytest.approx(0.0), guess
        assert md.usual_care_detection_probability.value == \
            pytest.approx(1.0), guess
    assert probes_run >= 3, (
        f"only {probes_run} admissible probes ran; the quantification is "
        f"not actually being exercised")


def test_a_negative_factor_is_impossible_which_is_what_makes_it_a_proof(
) -> None:
    """If a factor could be negative the product would not be pinned."""
    from econ.discovery_modifiers import synthetic_magnitude
    with pytest.raises(ValueError, match="cannot be negative"):
        synthetic_magnitude(-1.0, "probe")


# ── the other precedence claims the brief asks for ───────────────────────

def test_unknown_family_history_cannot_masquerade_as_no_family_history(
) -> None:
    ctx_unknown = _ctx()
    ctx_absent = _ctx(family_history=FamilyHistory(
        entries=(), history_taken=Tristate.YES))
    assert ctx_unknown.family_history_strength(COND) is \
        FamilyHistoryStrength.NOT_RECORDED
    assert ctx_absent.family_history_strength(COND) is \
        FamilyHistoryStrength.CONFIRMED_ABSENT
    # `assumes_unverified_absence` is a whole-bundle flag, and the DIAGNOSIS
    # modality also asserts absence here, so check the family-history
    # modifiers specifically rather than the bundle.
    def _fh_assumes(ctx) -> bool:
        return any(m.assumes_unverified_absence
                   for m in context_modifiers(ctx, COND)
                   if m.source_modality == "family_history")
    assert _fh_assumes(ctx_unknown) is True
    assert _fh_assumes(ctx_absent) is False


def test_active_medication_outranks_historical_for_current_actionability(
) -> None:
    from econ.pgx_medication_context import resolve_medication_context
    active = resolve_medication_context(_ctx(medications=(
        Medication("clopidogrel", MedicationStatus.ACTIVE),)))
    hist = resolve_medication_context(_ctx(medications=(
        Medication("clopidogrel", MedicationStatus.HISTORICAL),)))
    assert active.value.bookable_as_present_value
    assert not hist.value.bookable_as_present_value
    assert active.decision is not hist.decision


def test_a_measured_normal_lab_differs_from_a_missing_lab() -> None:
    from core.clinical_measurement import (MeasurementSet,
                                           measurement_from_lab_value)
    from econ.expression_state import (HFE_SPEC, ExpressionState,
                                       resolve_expression)
    missing = resolve_expression(HFE_SPEC, _ctx())
    normal = resolve_expression(HFE_SPEC, _ctx(labs=MeasurementSet(
        (measurement_from_lab_value("ferritin", 120.0,
                                    timestamp="2026-06-01"),
         measurement_from_lab_value("transferrin_sat", 28.0,
                                    timestamp="2026-06-01")), sex="M")))
    assert missing.state is ExpressionState.GENOTYPE_ONLY_UNRESOLVED
    assert normal.state is ExpressionState.NOT_CURRENTLY_EXPRESSING
    assert missing.resolving_test and not normal.resolving_test
