# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Contract tests for medication context as a value-changing modality.

WRITTEN BEFORE THE IMPLEMENTATION, and the reason is directional. The easy
way to build a "context makes the genome more valuable" layer is to let every
added fact push the number up, which makes the layer unfalsifiable: whatever
the clinical record says, the answer improves. So the direction is pinned here
first, and two of these tests pin it DOWNWARD --
`test_never_taken_neutralises_relative_to_not_recorded` and
`test_historical_is_not_a_current_decision` both require that more context
NARROW the claim.

The defect being fenced is measured, not hypothetical. Run against the
gateway directly, a CYP2C19 poor metabolizer with no medication recorded, one
recorded as HISTORICAL, and one recorded as NEVER_TAKEN produce byte-identical
output:

    econ_conditional / conditional_on_medication / "clopidogrel exposure"
    / value_if_triggered $6,250   (-$3,419 since 2026-10-14)

Three different clinical facts, one string. `test_gateway_collapses_unknown_
and_negative` pins that as a live upstream defect so this module's reason for
existing cannot quietly evaporate.
"""
from __future__ import annotations

import pytest

from core.clinical_state_context import MedicationStatus
from econ.pathway import EconStatus
from econ.pgx_medication_context import (CASE_A_CONFIRMED_NEVER_TAKEN,
                                         CASE_A_NO_MEDICATION_RECORDED,
                                         CASE_B_CLOPIDOGREL_ACTIVE,
                                         CASE_C_CLOPIDOGREL_HISTORICAL,
                                         CLOPIDOGREL_BENEFIT_ID,
                                         CYP2C19_POOR_METABOLIZER,
                                         DecisionOpportunity, ExposureBasis,
                                         ValueCategory,
                                         exclusive_states_audit,
                                         medication_context_ladder,
                                         present_value_across_states,
                                         resolve_medication_context)
from econ.value_mechanism import ValueRealizationState
from econ.value_of_knowing_earlier import MODELED, REFUSED, UNSUPPORTED

#: The clopidogrel payoff, which medication context must not move: the
#: pathway's own chain, pinned to its sources in test_pgx_payoff_identity.py.
#: WAS $6,250 until the inputs were read from sources (2026-10-14); negative
#: since, once the drug-cost difference and the bleeding of switching count.
from econ.parameters import params as _ep_params
from econ.pgx_pathways import PATHWAYS_BY_GENE as _PW  # noqa: E402

_CP = _PW["CYP2C19"][0]
PAYOFF = ((_CP.qaly_intervention - _CP.qaly_comparator) * float(_ep_params.value("wtp_per_qaly"))   # 2026 dollars (D-038): was a literal 100_000
          - (_CP.cost_intervention - _CP.cost_comparator))

A = resolve_medication_context(CASE_A_NO_MEDICATION_RECORDED)
B = resolve_medication_context(CASE_B_CLOPIDOGREL_ACTIVE)
C = resolve_medication_context(CASE_C_CLOPIDOGREL_HISTORICAL)
NEG = resolve_medication_context(CASE_A_CONFIRMED_NEVER_TAKEN)
ABC = (A, B, C)


# ── 1. historical is not active ───────────────────────────────────────────
def test_historical_is_not_a_current_decision():
    """C vs B. A drug taken in 2019 is context, not a live prescription.

    `MedicationStatus.in_play` already excludes HISTORICAL; this pins that the
    economic layer above it honors the exclusion instead of reading
    "clopidogrel appears in the record" as "clopidogrel decision pending".
    """
    assert not MedicationStatus.HISTORICAL.in_play
    assert MedicationStatus.HISTORICAL.ever_exposed

    assert B.decision is DecisionOpportunity.CURRENT
    assert C.decision is DecisionOpportunity.HISTORICAL_ONLY
    assert B.decision is not C.decision

    assert B.canonical_state.currently_actionable
    assert not C.canonical_state.currently_actionable
    assert B.value.bookable_as_present_value
    assert not C.value.bookable_as_present_value
    assert C.value.category is ValueCategory.RETROSPECTIVE_CONTEXT


def test_historical_exposure_probability_is_not_the_population_model():
    """The registered trigger is a FIRST-myocardial-infarction model.

    It cannot describe someone whose antiplatelet exposure has already
    happened -- `CLOPIDOGREL_TRIGGER` excludes recurrent MI by its own note --
    so C's forward exposure is UNSUPPORTED rather than reused from A.
    """
    assert C.exposure.basis is ExposureBasis.OBSERVED_PAST_ONLY
    assert C.exposure.forward_probability.status == UNSUPPORTED
    assert C.exposure.forward_probability.value is None
    assert "recurrent" in C.exposure.forward_probability.reason.lower()
    assert C.timing.years_to_decision.status == UNSUPPORTED


# ── 2. unknown is not negative ────────────────────────────────────────────
def test_context_unknown_is_not_context_negative():
    """A's NOT_RECORDED against an explicit NEVER_TAKEN.

    Nobody asked, versus asked and answered no. Only the second may support a
    negative conclusion, so the two must not resolve to one state.
    """
    assert A.medication_status is MedicationStatus.NOT_RECORDED
    assert NEG.medication_status is MedicationStatus.NEVER_TAKEN

    assert A.decision is DecisionOpportunity.FUTURE_OR_CURRENT_UNKNOWN
    assert NEG.decision is DecisionOpportunity.FUTURE_ONLY
    assert A.decision is not NEG.decision
    assert A.value.category is not NEG.value.category


def test_not_recorded_is_conditional_and_names_the_missing_circumstance():
    """Case A is neither zero nor booked, and says what it is waiting on.

    The gateway's own answer is the string "clopidogrel exposure", which names
    a drug and not a circumstance. A structured `missing_circumstance` is the
    whole improvement this layer offers over it.
    """
    assert A.canonical_state.econ_status is EconStatus.ECON_CONDITIONAL
    assert (A.canonical_state.realization
            is ValueRealizationState.CONDITIONAL_ON_MEDICATION)
    assert A.value.category is ValueCategory.CONDITIONAL_OPTION

    assert not A.value.bookable_as_present_value      # never booked
    assert A.value.total_management_payoff.value == pytest.approx(PAYOFF, abs=0.01)
    assert A.value.total_management_payoff.value != 0.0   # never zero

    assert A.missing_circumstance
    assert "P2Y12" in A.missing_circumstance
    assert A.missing_circumstance != "clopidogrel exposure"


def test_not_recorded_exposure_is_labelled_a_population_statement():
    """Requirement 3: the honest input with no medication recorded is the
    existing population figure, and it must not read as an individual one."""
    assert A.exposure.basis is ExposureBasis.POPULATION_AVERAGE
    assert not A.exposure.describes_this_individual
    assert A.exposure.forward_probability.status == MODELED
    assert A.exposure.forward_probability.value == pytest.approx(0.0232)
    assert "US adults 20+" in A.exposure.population

    assert B.exposure.basis is ExposureBasis.OBSERVED_CURRENT
    assert B.exposure.describes_this_individual
    assert B.exposure.forward_probability.value == pytest.approx(1.0)


# ── 3. the genotype never moves ───────────────────────────────────────────
def test_genotype_is_identical_across_all_three_cases():
    """The claim the whole module rests on: only the context varied.

    Checked three ways -- object identity, dataclass equality, and the
    canonical object's own `modality_diff`, which is the one that proves
    nothing ELSE moved either.
    """
    assert A.finding is B.finding is C.finding is CYP2C19_POOR_METABOLIZER
    assert A.finding == B.finding == C.finding
    assert {r.finding.as_dict()["payload"]["diplotype"] for r in ABC} == {"*2/*2"}

    for other in (CASE_B_CLOPIDOGREL_ACTIVE, CASE_C_CLOPIDOGREL_HISTORICAL,
                  CASE_A_CONFIRMED_NEVER_TAKEN):
        assert (CASE_A_NO_MEDICATION_RECORDED.modality_diff(other)
                == ("medications",)), "only the medication modality may differ"


def test_genome_is_present_in_every_case_context():
    """`modality_diff` only proves the genome is unchanged if the genome is
    actually carried. An empty `genomic_findings` would make the previous
    test vacuous on the one field it most needs to cover."""
    for ctx in (CASE_A_NO_MEDICATION_RECORDED, CASE_B_CLOPIDOGREL_ACTIVE,
                CASE_C_CLOPIDOGREL_HISTORICAL):
        assert ctx.has_modality("genome")
        assert ctx.genomic_findings == (CYP2C19_POOR_METABOLIZER,)


# ── 4. one benefit, three states ──────────────────────────────────────────
def test_one_benefit_id_preserved_across_all_three_states():
    """Deduplication keys on the ACTION. Three medication states are three
    descriptions of one clopidogrel decision, so the id must not move with
    the context -- if it did, the same decision could be booked three times."""
    ids = {r.economic_benefit_id for r in ABC} | {NEG.economic_benefit_id}
    assert ids == {CLOPIDOGREL_BENEFIT_ID} == {"benefit:pgx:clopidogrel"}
    assert {r.clinical_pathway_id for r in ABC} == {
        "pathway:pgx:CYP2C19:clopidogrel"}


def test_the_three_states_are_mutually_exclusive_and_never_summed():
    """They are states of ONE pathway. Adding them gives three payoffs for a single
    prescribing decision, which is the exact double-count the benefit id
    exists to prevent."""
    assert exclusive_states_audit(ABC) == ()
    assert sum(r.value.total_management_payoff.value or 0.0
               for r in ABC) == pytest.approx(3 * PAYOFF, abs=0.03), "the wrong answer"
    assert present_value_across_states(ABC) == pytest.approx(PAYOFF, abs=0.01)

    assert sum(1 for r in ABC if r.value.bookable_as_present_value) == 1
    assert len({r.decision for r in ABC}) == 3

    with pytest.raises(ValueError, match="one pathway"):
        present_value_across_states((B, B))


# ── 5. the decision moves even where the dollars do not ───────────────────
def test_medication_context_changes_decision_even_with_null_economics():
    """Requirement 4. The genomic incremental value is null in every case --
    `CLOPIDOGREL_COUNTERFACTUAL.real_world_uptake` is unsourced, so the share
    of the decision attributable to sequencing cannot be established -- and
    the state machine still has to work."""
    for r in ABC:
        assert r.value.genomic_incremental_value.status == UNSUPPORTED
        assert r.value.genomic_incremental_value.value is None
        assert "uptake" in r.value.genomic_incremental_value.reason

    assert len({r.decision for r in ABC}) == 3
    assert len({r.value.category for r in ABC}) == 3
    assert len({r.canonical_state.realization for r in ABC}) == 2


def test_the_payoff_is_identical_and_only_bookability_moves():
    """What medication context changes is whether the payoff is live, NOT how
    big it is. Reporting a dollar difference between these cases would claim
    the context re-priced the decision; it did not."""
    payoffs = {r.value.total_management_payoff for r in ABC}
    assert len(payoffs) == 1, "one payoff, three states"
    assert next(iter(payoffs)).value == pytest.approx(PAYOFF, abs=0.01)

    assert [r.value.bookable_as_present_value for r in ABC] == [False, True,
                                                                False]


def test_all_four_declared_channels_move_with_context():
    """Current actionability, exposure probability, timing and value category
    -- the four the mandate names -- with the genotype held fixed."""
    assert len({r.canonical_state.currently_actionable for r in ABC}) == 2
    assert len({r.exposure.basis for r in ABC}) == 3
    assert len({r.timing.years_to_decision for r in ABC}) == 3
    assert len({r.value.category for r in ABC}) == 3

    assert B.timing.years_to_decision.value == pytest.approx(0.0)
    assert B.timing.discount_factor == pytest.approx(1.0)
    assert A.timing.years_to_decision.value == pytest.approx(5.0)
    assert A.timing.discount_factor == pytest.approx(0.8626, abs=1e-4)
    assert C.timing.discount_factor is None


# ── 6. more context may reduce the claim ──────────────────────────────────
def test_never_taken_neutralises_relative_to_not_recorded():
    """The direction that makes this layer falsifiable.

    NOT_RECORDED leaves the might-already-be-on-it branch OPEN; an explicit
    NEVER_TAKEN closes it. The remaining possibilities under NEVER_TAKEN are a
    strict subset, so its value category can only be weaker or equal -- never
    stronger.

    Asserted on the category rank and NOT on the exposure probability, which
    is deliberately equal between the two: a person who has never taken
    clopidogrel faces the same first-MI hazard as one nobody asked. Claiming
    otherwise would invent a number.
    """
    assert NEG.value.category.rank >= A.value.category.rank
    assert NEG.decision.rank >= A.decision.rank
    assert not NEG.value.bookable_as_present_value

    assert (NEG.exposure.forward_probability.value
            == A.exposure.forward_probability.value)
    assert NEG.exposure.basis is A.exposure.basis

    assert NEG.value.total_management_payoff == A.value.total_management_payoff


def test_no_case_can_outrank_an_observed_current_exposure():
    """The lattice has one top and the observed case holds it."""
    assert B.value.category.rank == 0
    assert all(r.value.category.rank >= B.value.category.rank
               for r in (A, C, NEG))


# ── 7. the upstream defect, now fixed at the gateway ──────────────────────
def test_the_gateway_distinguishes_unknown_from_negative():
    """WAS A PIN ON A LIVE DEFECT, NOW A REGRESSION TEST.

    `ClinicalUseContext.drug_in_play` returns UNKNOWN for an unrecorded drug
    and NO for HISTORICAL or NEVER_TAKEN, and `gateway._check_context` used
    to discard that one line later at `if state is not Tristate.YES`,
    emitting the identical reason string for all three. Three different
    facts arrived at the consumer as one: only the second supports a
    negative conclusion, and only the third explains a past adverse event.
    """
    from core.use_context import Tristate

    ctxs = [c.to_use_context() for c in (CASE_A_NO_MEDICATION_RECORDED,
                                         CASE_C_CLOPIDOGREL_HISTORICAL,
                                         CASE_A_CONFIRMED_NEVER_TAKEN)]
    states = [c.drug_in_play("clopidogrel") for c in ctxs]
    assert states == [Tristate.UNKNOWN, Tristate.NO, Tristate.NO], \
        "the information is available at the call site"

    triggers = [r.canonical_state.gateway_trigger for r in (A, C, NEG)]
    assert len(set(triggers)) == 3, "and the gateway now carries it through"
    assert "unrecorded" in triggers[0], "A: nobody asked"
    assert "historical" in triggers[1], "C: taken before, not now"
    assert "positively recorded as not in play" in triggers[2], "NEG: asked"


def test_unrecorded_is_never_phrased_as_absent():
    """The reason string a consumer renders must not let 'nobody asked'
    read as 'confirmed not taking'."""
    trigger = A.canonical_state.gateway_trigger
    assert "not the same as absent" in trigger


# ── 8. no manufactured numbers ────────────────────────────────────────────
def test_every_modelled_quantity_traces_to_a_registered_object():
    """Nothing here may be a new number. Each modeled figure is checked
    against the registry object it was taken from, so a hand-typed constant
    drifting in later fails rather than merely looking plausible."""
    from econ.pathway import (DEFAULT_WTP_PER_QALY, incremental_cost,
                              incremental_qaly, net_monetary_benefit)
    from econ.pgx_pathways import DRUG_GENE_PATHWAYS
    from econ.pgx_triggers import CLOPIDOGREL_TRIGGER

    clop = next(p for p in DRUG_GENE_PATHWAYS if p.gene == "CYP2C19")
    expected = net_monetary_benefit(
        incremental_qaly(clop.qaly_intervention, clop.qaly_comparator),
        incremental_cost(clop.cost_intervention, clop.cost_comparator),
        DEFAULT_WTP_PER_QALY)
    assert A.value.total_management_payoff.value == pytest.approx(expected)

    assert (A.exposure.forward_probability.value
            == CLOPIDOGREL_TRIGGER.trigger_probability)
    assert (A.timing.years_to_decision.value
            == CLOPIDOGREL_TRIGGER.time_to_trigger)
    assert A.timing.discount_factor == CLOPIDOGREL_TRIGGER.discount_factor


def test_case_a_economics_is_refused_and_case_c_unsupported():
    """Two different nulls. A has evidence a gate declined to apply; C has no
    forward evidence at all. The `Quantity` vocabulary distinguishes them and
    collapsing both to one status would lose why each is null."""
    assert A.value.context_expected_value.status == REFUSED
    assert C.value.context_expected_value.status == UNSUPPORTED
    assert A.value.context_expected_value.value is None
    assert C.value.context_expected_value.value is None
    assert "population" in A.value.context_expected_value.reason


def test_clopidogrel_is_the_forced_choice_and_the_reason_still_holds():
    """The other three PGx pathways already have pre-prescription genotyping
    in standard care, so genomic-first testing adds little there. This
    verifies the reading against the registry rather than trusting a comment.
    """
    from econ.pgx_triggers import COUNTERFACTUALS

    tested = {k: c.standard_care_tests_before_dosing
              for k, c in COUNTERFACTUALS.items()}
    assert tested == {"hla_b_5701_abacavir": True,
                      "dpyd_fluoropyrimidine": True,
                      "tpmt_nudt15_thiopurine": True,
                      "cyp2c19_clopidogrel": False}


# ── 9. shape of the required output ───────────────────────────────────────
def test_every_case_exposes_the_six_required_fields():
    """finding / context / canonical state / decision opportunity /
    usual-care comparator / value status, for all three."""
    required = {"finding", "context", "canonical_state",
                "decision_opportunity", "usual_care_comparator",
                "value_status"}
    for r in ABC:
        d = r.as_dict()
        assert required <= set(d), sorted(required - set(d))
        assert all(d[k] is not None for k in required)


def test_the_comparator_differs_by_case():
    """Usual care is not one thing. With no decision pending there is nothing
    for it to do differently; with the drug active there is a live
    prescription it would leave unchanged; after the exposure has ended there
    is no prescription left to redirect."""
    assert len({r.comparator.description for r in ABC}) == 3
    assert all(not r.comparator.standard_care_tests_before_dosing
               for r in ABC)
    assert all(r.comparator.detection_probability.value is None for r in ABC)


def test_ladder_is_ordered_and_complete():
    rungs = medication_context_ladder()
    assert [r.case_id for r in rungs] == ["A", "B", "C"]
    assert [r.medication_status for r in rungs] == [
        MedicationStatus.NOT_RECORDED, MedicationStatus.ACTIVE,
        MedicationStatus.HISTORICAL]
