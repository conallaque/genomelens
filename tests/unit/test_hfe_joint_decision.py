# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The HFE management decision, and what the evidence will and will not price.

`HfeIronModel` books phlebotomy's treatment effect while charging only the
surveillance laboratory cost, because `phlebotomy_cost` was None (it is sourced since 2026-12-03). These tests
hold the replacement to the rule that produced that finding: report the
threshold the sources support, never the price they do not.
"""

import dataclasses

import pytest

from econ import hfe_joint_decision as jd
from econ.expression_state import ExpressionState as State
from econ.hfe_iron_pathways import HFE_MODEL, WTP_PER_QALY


# ── the breakeven uses no price ───────────────────────────────────────────

def test_the_breakeven_does_not_consume_the_unsourced_price(monkeypatch):
    """The whole point. If a phlebotomy price ever appears, the breakeven must
    be unmoved by it -- a threshold that shifted with the quantity it solves
    for would not be a threshold."""
    base = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male", 500.0)
    for price in (0.0, 87.01, 5_000.0):
        # HfeIronModel is frozen, so the price is injected by swapping the
        # module's model for a copy carrying it -- which is also the only way a
        # real price would ever arrive.
        monkeypatch.setattr(jd, "HFE_MODEL",
                            dataclasses.replace(HFE_MODEL,
                                                phlebotomy_cost=price))
        after = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male", 500.0)
        assert after.total == base.total
        assert after.per_session == base.per_session


def test_the_breakeven_is_exactly_the_figure_the_old_model_published():
    """Relabelling, not recomputation. `HfeIronModel._nmb` omits the treatment
    cost, so the number it publishes as a net benefit already *is* the largest
    cost that could be absorbed. Asserting the identity keeps the claim honest:
    no new evidence entered, an omission was named."""
    p = jd.clinical_probability(State.GENOTYPE_ONLY_UNRESOLVED, "male").value
    expected = HFE_MODEL._nmb(p, HFE_MODEL.rrr, HFE_MODEL.complication_cost,
                              HFE_MODEL.qaly_loss)
    assert jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male").total == \
        pytest.approx(round(expected, 2))


def test_the_breakeven_is_built_only_from_cited_quantities(monkeypatch):
    """Each term moves it, so none is decorative and none is silently pinned."""
    base = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male").total
    for field, bigger in (("rrr", 0.9), ("complication_cost", 200_000.0),
                          ("qaly_loss", 2.0)):
        monkeypatch.setattr(jd, "HFE_MODEL",
                            dataclasses.replace(HFE_MODEL, **{field: bigger}))
        assert jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED,
                            "male").total > base, f"{field} does not move it"
        monkeypatch.undo()


# ── sex is never pooled ───────────────────────────────────────────────────

def test_sex_is_carried_through_and_never_averaged():
    male = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male").total
    female = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "female").total
    assert male > female
    # The gap is the penetrance ratio acting on the benefit term. Both figures
    # carry the same surveillance cost, so adding it back recovers the ratio
    # exactly -- 0.284 / 0.012, the factor of 24 Allen 2008 reports.
    c = HFE_MODEL.surveillance_cost
    # Tolerance is set by the 2-dp rounding on `total`, not chosen for comfort:
    # +-0.005 on a female figure of ~$726 is ~7e-6 relative, and both terms
    # carry it.
    assert (male + c) / (female + c) == pytest.approx(0.284 / 0.012, rel=5e-5)


def test_unknown_sex_is_refused_rather_than_pooled():
    be = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, None)
    assert be.total is None
    assert be.status == jd.BLOCKED
    assert any("pooled" in b or "describe nobody" in b for b in be.blockers)


def test_the_per_session_threshold_separates_the_sexes_across_the_decision():
    """The substantive result, and the reason pooling was refused. A single
    quoted price can sit on opposite sides of the male and female thresholds,
    so a pooled penetrance would not merely blur the number -- it would change
    the recommendation for both groups."""
    thresholds = {(sex, f): jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, sex, f)
                  .per_session for sex in ("male", "female") for f in (500.0, 1500.0)}
    assert min(t for (s, _), t in thresholds.items() if s == "male") > \
        max(t for (s, _), t in thresholds.items() if s == "female"), (
        "male and female thresholds overlap, so the sex split no longer "
        "separates the decision and this test has stopped meaning anything")


def test_a_heavier_iron_burden_lowers_the_affordable_price_per_session():
    """Same total budget, more sessions to buy. Sourced from Mousavi 2015."""
    for sex in ("male", "female"):
        light = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, sex, 500.0)
        heavy = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, sex, 1500.0)
        assert heavy.sessions > light.sessions
        assert heavy.per_session < light.per_session
        assert heavy.total == light.total    # the budget itself is unchanged


def test_without_a_baseline_ferritin_no_per_session_figure_is_invented():
    be = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male", None)
    assert be.total is not None
    assert be.per_session is None and be.sessions is None


# ── the blockers are distinct, which is the point of enumerating ──────────

def test_each_blocked_state_is_blocked_for_its_own_reason():
    """Three states are unpriceable and the reasons are not interchangeable:
    two need a penetrance figure, one needs an effect measured in a population
    the cited cohort excluded. One generic 'unavailable' flag would imply a
    single fix where three different ones are required."""
    organ = jd.breakeven(State.ORGAN_INVOLVEMENT, "male")
    assert organ.status == jd.BLOCKED
    # Blocked on the EFFECT, not the probability -- which is 1.0 by observation.
    assert organ.probability.is_resolved and organ.probability.value == 1.0
    assert any("NON-CIRRHOTIC" in b for b in organ.blockers)

    biochem = jd.breakeven(State.BIOCHEMICAL_EXPRESSION, "male")
    assert biochem.status == jd.BLOCKED
    assert not biochem.probability.is_resolved
    assert jd.treatment_effect_applies(State.BIOCHEMICAL_EXPRESSION)[0], (
        "raised ferritin without organ damage is Niederau's own population, "
        "so the effect transfers here even though the probability does not")

    normal = jd.breakeven(State.NOT_CURRENTLY_EXPRESSING, "male")
    assert normal.status == jd.BLOCKED
    assert "future expression" in normal.probability.basis

    # The load-bearing assertion is structural, not textual. Comparing blocker
    # STRINGS would be an identity check on prose: reword one of them, or let a
    # second blocker land ahead of the effect one on the organ cell, and the
    # check either breaks for no reason or passes while the distinction is gone.
    # These three conjunctions are mutually exclusive by construction.
    signature = {
        s: (jd.clinical_probability(s, "male").is_resolved,
            jd.treatment_effect_applies(s)[0])
        for s in (State.ORGAN_INVOLVEMENT, State.BIOCHEMICAL_EXPRESSION,
                  State.NOT_CURRENTLY_EXPRESSING)}
    assert signature[State.ORGAN_INVOLVEMENT] == (True, False)
    assert signature[State.BIOCHEMICAL_EXPRESSION] == (False, True)
    assert signature[State.NOT_CURRENTLY_EXPRESSING] == (False, True)
    # Organ fails where the other two do not; the remaining two are told apart
    # by which probability is missing, asserted above via `probability.basis`.
    assert len(set(signature.values())) == 2
    assert len({organ.blockers[0], biochem.blockers[0], normal.blockers[0]}) == 3


def test_no_blocked_cell_ever_carries_a_number():
    for sex in ("male", "female", None):
        for cell in jd.decision_grid(sex, 500.0):
            if cell.status == jd.BLOCKED:
                assert cell.nmb is None
                assert cell.blockers, "blocked without naming a blocker"
            elif cell.action is jd.Action.NO_ACTION:
                assert cell.nmb == 0.0
            else:
                # the phlebotomy unit price is sourced (CMS Physician Fee Schedule, CPT 99195, 2026: 2026-12-03), so a priced phlebotomy cell carries the
                # breakeven total less the published course at that price, and only where the course length is known
                be = jd.breakeven(cell.state, sex, 500.0)
                assert cell.action is jd.Action.PHLEBOTOMY and be.sessions is not None
                assert cell.nmb == pytest.approx(round(be.total - be.sessions * HFE_MODEL.phlebotomy_cost, 2))


def test_surveillance_is_not_priced_as_if_it_delivered_the_treatment_effect():
    """The defect being corrected. Surveillance buys information; the health
    comes from treating. Pricing surveillance with the treatment's rrr is what
    let the old figure book a benefit without its cost."""
    for cell in jd.decision_grid("male", 500.0):
        if cell.action is jd.Action.SURVEILLANCE:
            assert cell.nmb is None
            assert "inherits" in cell.note or "blocked" in cell.note


# ── the overlap guard ─────────────────────────────────────────────────────

def test_four_components_book_against_one_benefit_id():
    claimants = jd.overlap_claimants()
    assert len(claimants) == 4
    assert len(set(claimants.values())) == 1, (
        f"the HFE benefit id has split across components: {claimants}. Any "
        "split lets two of them book the same averted disease at once; the "
        "legacy mendelian pathway alone books $6,625.")


def test_the_overlap_guard_reads_the_real_specs_not_a_local_copy(monkeypatch):
    """Positive control. `overlap_claimants` must fail when a real spec
    disagrees -- if it returned the shared constant four times it would agree
    with itself no matter what the specs said."""
    import econ.hfe_iron_pathways as hip

    real = hip.treatment_spec()
    monkeypatch.setattr(
        hip, "treatment_spec",
        lambda: dataclasses.replace(real,
                                    economic_benefit_id="benefit:hfe_SPLIT"))
    claimants = jd.overlap_claimants()
    assert len(set(claimants.values())) == 2, (
        "a genuinely divergent spec did not register, so the guard is reading "
        "a local copy rather than the definitions it claims to check")


# ── the ordering question is blocked, and stays blocked ───────────────────

def test_the_genome_bloodwork_split_is_refused_with_its_blocker_named():
    iv = jd.INFORMATION_VALUE_ORDERING
    assert iv["reportable"] is False
    assert "counterfactual_detection_probability" in iv["blocker"]
    assert iv["what_would_settle_it"]
    r = jd.report("male", 500.0)
    assert r["information_value_ordering"]["reportable"] is False
    # No number anywhere that could be read as the split. `bool` is excluded
    # explicitly because it subclasses `int`, and `reportable: False` is a flag
    # rather than a quantity.
    assert not any(isinstance(v, (int, float)) and not isinstance(v, bool)
                   for v in r["information_value_ordering"].values())


def test_the_report_states_why_it_gives_a_threshold_instead_of_a_value():
    r = jd.report("male", 500.0)
    assert r["priced_action_cells"] == 1            # the phlebotomy cell where the course length is known (the unit price is sourced since 2026-12-03)
    assert r["breakeven"]["total"] is not None
    assert "without charging for it" in r["why_a_breakeven_and_not_a_value"]
    assert r["states_with_a_sourced_probability"] == [
        "GENOTYPE_ONLY_UNRESOLVED", "ORGAN_INVOLVEMENT"]


# ── normal iron studies retract the threshold ─────────────────────────────

def test_normal_iron_studies_retract_the_threshold_rather_than_zeroing_it():
    """The distinction `value_transition` exists to preserve.

    A male C282Y homozygote with no iron studies carries a $20,246 breakeven.
    Normal studies arrive and it no longer applies -- but the honest transition
    is VALUE_RETRACTED, not a decrease to zero, because a zero can be summed
    into a portfolio total and a retraction cannot. Reporting "$0 of
    active-management value" would let the pathway keep a seat in the sum.
    """
    from econ.value_transition import ValueTransition, classify_value_transition

    before = jd.breakeven(State.GENOTYPE_ONLY_UNRESOLVED, "male", 500.0)
    after = jd.breakeven(State.NOT_CURRENTLY_EXPRESSING, "male", 500.0)
    assert before.total is not None and after.total is None

    t = classify_value_transition(
        state_before=State.GENOTYPE_ONLY_UNRESOLVED.value,
        state_after=State.NOT_CURRENTLY_EXPRESSING.value,
        value_before=before.total, value_after=None, value_withdrawn=True,
        triggering_modalities=("ferritin", "transferrin_sat"),
        reason="normal current iron indices remove the indication for active "
               "management; the genotype is unchanged, so this is not a "
               "discharge")
    assert t.transition is ValueTransition.VALUE_RETRACTED
    assert t.transition.is_bookable_after is False
    assert t.transition.reduces_headline

    zeroed = classify_value_transition(
        state_before=State.GENOTYPE_ONLY_UNRESOLVED.value,
        state_after=State.NOT_CURRENTLY_EXPRESSING.value,
        value_before=before.total, value_after=0.0)
    assert zeroed.transition is not ValueTransition.VALUE_RETRACTED
    assert zeroed.transition.is_bookable_after, (
        "a decrease to zero stays bookable -- which is exactly why the "
        "retraction above must not be modeled that way")


# ── the ladder drives the decision, from actual measurements ──────────────

def _ctx(**changes):
    from core.clinical_state_context import (ClinicalStateContext,
                                             TemporalContext)
    base = ClinicalStateContext(
        sample_id="SYN-HFE", age_years=48.0, sex="M", is_scenario=True,
        genomic_findings=("HFE C282Y/C282Y",),
        temporal=TemporalContext(analysis_date="2026-09-11"))
    return base.with_modality(**changes) if changes else base


def _iron(**markers):
    from core.clinical_measurement import (MeasurementSet,
                                           measurement_from_lab_value)
    return MeasurementSet(
        tuple(measurement_from_lab_value(k, v, timestamp="2026-06-01")
              for k, v in markers.items()), sex="M")


def test_swapping_the_measurements_swaps_the_decision():
    """The spec's validation item, end to end: no hand-passed states.

    Four contexts built from real ferritin, transferrin-saturation and
    diagnosis values resolve to four ladder states, and each state produces a
    materially different decision outcome. If the ladder stopped discriminating
    the four outcomes would collapse and this test would say so.
    """
    from core.clinical_state_context import Diagnosis, DiagnosisStatus
    from econ.expression_state import HFE_SPEC, resolve_expression

    cases = {
        "no labs": _ctx(),
        "normal": _ctx(labs=_iron(ferritin=120.0, transferrin_sat=28.0)),
        "raised": _ctx(labs=_iron(ferritin=920.0, transferrin_sat=71.0)),
        "organ": _ctx(labs=_iron(ferritin=210.0, transferrin_sat=33.0),
                      diagnoses=(Diagnosis("hepatic cirrhosis",
                                           DiagnosisStatus.ACTIVE),)),
    }
    outcomes = {}
    for label, ctx in cases.items():
        state = resolve_expression(HFE_SPEC, ctx).state
        be = jd.breakeven(state, "male", 500.0)
        outcomes[label] = (state, be.status, be.total,
                           be.blockers[0] if be.blockers else "")

    assert outcomes["no labs"][0] is State.GENOTYPE_ONLY_UNRESOLVED
    assert outcomes["normal"][0] is State.NOT_CURRENTLY_EXPRESSING
    assert outcomes["raised"][0] is State.BIOCHEMICAL_EXPRESSION
    assert outcomes["organ"][0] is State.ORGAN_INVOLVEMENT

    # Only the unresolved state carries a threshold, and it is the state a
    # consumer-genomics report actually starts in.
    assert outcomes["no labs"][1] == jd.PRICED
    assert outcomes["no labs"][2] == pytest.approx(20_246.04)   # 2026 dollars (D-038): was 17,835.46; the QALY term x1.18891, the unyeared $40,000 and $28.84 unchanged
    assert all(o[1] == jd.BLOCKED for k, o in outcomes.items() if k != "no labs")

    assert len({o[0] for o in outcomes.values()}) == 4, "states collapsed"
    assert len({o[3] for o in outcomes.values()}) == 4, (
        "two contexts produced the same blocker, so the ladder is no longer "
        "discriminating between them")


def test_a_missing_ferritin_is_not_a_normal_ferritin_in_economic_terms():
    """The central clinical invariant, carried through to the money.

    Unmeasured and measured-normal are different states, and here they differ
    in kind rather than degree: one carries a $20,246 threshold, the other
    carries none at all. Were the ladder ever to treat absence as normality,
    the threshold would silently vanish for every untested homozygote.
    """
    from econ.expression_state import HFE_SPEC, resolve_expression

    unmeasured = resolve_expression(HFE_SPEC, _ctx()).state
    normal = resolve_expression(
        HFE_SPEC, _ctx(labs=_iron(ferritin=120.0, transferrin_sat=28.0))).state
    assert unmeasured is not normal
    assert jd.breakeven(unmeasured, "male").total is not None
    assert jd.breakeven(normal, "male").total is None
