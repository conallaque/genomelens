# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Expected present value, counterfactuals, replacement testing, cascade and
the attribution ledger.

Synthetic and public sources only. No personal genome or bloodwork is read.
"""
from __future__ import annotations

import pytest

from core.trigger_model import (ProbabilityBasis, ProbabilityEstimate,
                                TriggerModel, UNSOURCED,
                                cumulative_from_annual_hazard)
from econ.cascade_value import (APOB_FH_CASCADE, CascadePathway,
                                DiagnosticOdysseyEvaluation,
                                evaluate_odyssey_for_carrier_panel)
from econ.incremental_information import (IncrementalAttribution,
                                          IncrementalInformationRole)
from econ.pgx_triggers import (CLOPIDOGREL_COUNTERFACTUAL, CLOPIDOGREL_TRIGGER,
                               COUNTERFACTUALS, DPYD_TRIGGER,
                               THIOPURINE_TRIGGER, TRIGGERS)
from econ.psa import cyp2c19_sensitivity, hfe_psa, run_psa
from econ.replacement_testing import (BenefitComponent,
                                      BenefitComponentLedger,
                                      CYP2C19_ASSAY, DPD_ENZYME_ASSAY,
                                      HLA_B_TYPING, REPLACEMENT_PATHWAYS,
                                      SubstitutionAdequacy)
from econ.value_ledger import (LedgerRow, LongitudinalGenomeValue, ValueLedger)
from econ.value_mechanism import ValueMechanism, ValueRealizationState
from econ.pgx_pathways import PATHWAYS_BY_GENE

SOURCED = ProbabilityEstimate(0.02, ProbabilityBasis.INCIDENCE_RATE, "src")
CERTAIN = ProbabilityEstimate(1.0, ProbabilityBasis.GUIDELINE_CERTAINTY, "g")


# ── 1. a missing probability never becomes 1 ──────────────────────────────
def test_a_missing_trigger_probability_does_not_become_one():
    t = TriggerModel("t", "event", event_probability=SOURCED,
                     action_given_event=UNSOURCED)
    assert t.trigger_probability is None
    assert t.expected_present_value(10_000.0) is None
    assert t.unresolved_links


def test_an_unsourced_event_probability_also_blocks():
    t = TriggerModel("t", "event", action_given_event=CERTAIN)
    assert t.trigger_probability is None
    assert len(t.unresolved_links) == 1


@pytest.mark.parametrize("tid", list(TRIGGERS))
def test_no_declared_trigger_silently_assumes_certainty(tid):
    t = TRIGGERS[tid]
    p = t.trigger_probability
    assert p is None or p < 1.0, "no pathway may assume the drug is certain"


# ── 2. expected value is distinct from payoff ─────────────────────────────
def test_a_sourced_probability_creates_expected_value_distinct_from_payoff():
    payoff = 6_250.0
    ev = CLOPIDOGREL_TRIGGER.expected_present_value(payoff)
    assert ev is not None
    assert ev < payoff / 10, (
        "a 2.3% ten-year trigger cannot be worth a large share of the payoff")
    assert CLOPIDOGREL_TRIGGER.trigger_probability == pytest.approx(
        0.0232, abs=1e-4)


def test_the_event_probability_is_not_the_trigger_probability():
    """P(event) alone would quietly assume everyone who has the event gets
    the drug."""
    t = TriggerModel("t", "e", event_probability=SOURCED,
                     action_given_event=ProbabilityEstimate(
                         0.5, ProbabilityBasis.PREVALENCE, "s"))
    assert t.trigger_probability == pytest.approx(0.01)
    assert t.trigger_probability != t.event_probability.value


# ── 3. discounting ────────────────────────────────────────────────────────
def test_expected_future_value_is_discounted():
    t = TriggerModel("t", "e", event_probability=SOURCED,
                     action_given_event=CERTAIN,
                     time_horizon_years=20.0, discount_rate=0.03)
    assert t.time_to_trigger == 10.0
    assert t.discount_factor < 1.0
    undiscounted = t.trigger_probability * 10_000.0
    assert t.expected_present_value(10_000.0) < undiscounted


def test_a_later_trigger_is_worth_less_today():
    near = TriggerModel("a", "e", event_probability=SOURCED,
                        action_given_event=CERTAIN, time_horizon_years=2.0)
    far = TriggerModel("b", "e", event_probability=SOURCED,
                       action_given_event=CERTAIN, time_horizon_years=40.0)
    assert (near.expected_present_value(10_000.0)
            > far.expected_present_value(10_000.0))


# ── 4. zero is an answer, None is not ─────────────────────────────────────
def test_a_zero_probability_gives_zero_not_an_eligibility_failure():
    t = TriggerModel("t", "e",
                     event_probability=ProbabilityEstimate(
                         0.0, ProbabilityBasis.INCIDENCE_RATE, "s"),
                     action_given_event=CERTAIN)
    ev = t.expected_present_value(10_000.0)
    assert ev == 0.0
    assert ev is not None, "zero and unresolved must not print the same"
    assert not t.unresolved_links


# ── 5. reactive standard care reduces the genomic share ───────────────────
@pytest.mark.parametrize("key", ["hla_b_5701_abacavir",
                                 "dpyd_fluoropyrimidine",
                                 "tpmt_nudt15_thiopurine"])
def test_a_guideline_recommendation_does_not_by_itself_remove_the_claim(key):
    """REWRITTEN. The previous version asserted the defect.

    It asserted `standard_care_tests_before_dosing` implies
    `health_value_already_averted` and a counterfactual of 1.0 for all
    three pathways -- i.e. that a guideline saying testing should occur is
    evidence that it does. The observed evidence says otherwise:

      HLA-B*57:01  ~46% screened before abacavir (17-84% across years),
                   in the strongest guideline case in the panel
      DPYD         pretreatment testing is NOT recommended in the US at
                   all; the DPWG recommendation is Dutch
      TPMT         no US real-world rate obtainable

    Zeroing the genome's health contribution against perfect compliance
    compared preemptive sequencing to care that does not exist.
    """
    cf = COUNTERFACTUALS[key]
    assert cf.standard_care_tests_before_dosing, (
        "the recommendation is still recorded")
    assert not cf.health_value_already_averted, (
        "but the recommendation alone no longer averts the health value")
    p = cf.counterfactual_detection_probability
    assert p is None or p < 1.0, (
        "the counterfactual is observed uptake, never assumed compliance")


def test_the_dpyd_counterfactual_is_rejected_on_jurisdiction():
    cf = COUNTERFACTUALS["dpyd_fluoropyrimidine"]
    assert cf.guideline_jurisdiction == "NL"
    assert not cf.jurisdiction_matches, (
        "a Dutch guideline cannot describe US standard care in a model "
        "whose denominators are SEER, CDC and CMS")


def test_clopidogrel_is_the_exception_and_says_why():
    cf = CLOPIDOGREL_COUNTERFACTUAL
    assert not cf.standard_care_tests_before_dosing
    assert cf.counterfactual_detection_probability is None, (
        "absence of a testing recommendation is not proof that nobody "
        "tests, so the counterfactual is unresolved rather than zero")
    assert "no guideline recommends" in cf.incremental_health_reason


# ── 6. one dollar, one mechanism ──────────────────────────────────────────
def test_an_avoided_test_cost_cannot_be_counted_under_two_mechanisms():
    led = BenefitComponentLedger()
    led.add(BenefitComponent("component:avoided_cyp2c19_assay",
                             ValueMechanism.REPLACEMENT_TESTING, 100.0, "x"))
    with pytest.raises(ValueError, match="counted twice"):
        led.add(BenefitComponent("component:avoided_cyp2c19_assay",
                                 ValueMechanism.PHARMACOGENOMIC, 100.0, "x"))
    assert not led.conflicts()


def test_the_value_ledger_also_refuses_a_shared_component():
    led = ValueLedger()
    led.add(LedgerRow("b:1", (), "p", ValueMechanism.PHARMACOGENOMIC,
                      "individual", ValueRealizationState.CURRENTLY_ACTIONABLE,
                      component_ids=("component:shared",)))
    with pytest.raises(ValueError, match="already claimed"):
        led.add(LedgerRow("b:2", (), "p",
                          ValueMechanism.REPLACEMENT_TESTING, "payer",
                          ValueRealizationState.CURRENTLY_ACTIONABLE,
                          component_ids=("component:shared",)))


# ── 7. one thiopurine decision ────────────────────────────────────────────
def test_tpmt_and_nudt15_remain_one_thiopurine_benefit():
    tpmt = PATHWAYS_BY_GENE["TPMT"][0]
    nudt15 = PATHWAYS_BY_GENE["NUDT15"][0]
    assert tpmt.economic_benefit_id == nudt15.economic_benefit_id
    assert THIOPURINE_TRIGGER.trigger_id.count("tpmt_nudt15") == 1


# ── 8. replacement needs real substitutability ────────────────────────────
def test_replacement_value_requires_true_substitutability():
    assert not DPD_ENZYME_ASSAY.adequacy.may_claim_replacement
    assert DPD_ENZYME_ASSAY.expected_avoided_cost is None
    assert "fresh_specimen" in DPD_ENZYME_ASSAY.blocked_reason


def test_a_tag_proxy_cannot_replace_direct_typing():
    assert HLA_B_TYPING.adequacy is SubstitutionAdequacy.MODALITY_NOT_DETECTED
    assert HLA_B_TYPING.expected_avoided_cost is None
    assert HLA_B_TYPING.upper_bound_avoided_cost is None, (
        "not even an upper bound: the substitution itself is invalid")


def test_a_partial_substitute_books_nothing_until_quantified():
    from econ.replacement_testing import DPYD_ASSAY
    assert DPYD_ASSAY.adequacy is SubstitutionAdequacy.PARTIAL_SUBSTITUTE
    assert DPYD_ASSAY.expected_avoided_cost is None


def test_a_full_substitute_is_blocked_only_on_a_named_parameter():
    """CYP2C19 is the one replacement pathway whose trigger resolves, so its
    only blocker is the assay price."""
    assert CYP2C19_ASSAY.adequacy.may_claim_replacement
    assert CYP2C19_ASSAY.trigger.trigger_probability is not None
    assert "price is not sourced" in CYP2C19_ASSAY.blocked_reason
    assert CYP2C19_ASSAY.expected_avoided_cost is None


# ── 9-10. cascade ─────────────────────────────────────────────────────────
def test_cascade_value_uses_a_separate_beneficiary():
    assert APOB_FH_CASCADE.beneficiary == "relative"
    assert APOB_FH_CASCADE.mechanism is ValueMechanism.FAMILY_CASCADE
    assert not APOB_FH_CASCADE.mechanism.aggregates_into_individual_health


def test_cascade_cannot_declare_the_sequenced_person_as_beneficiary():
    with pytest.raises(ValueError, match="RELATIVE"):
        CascadePathway("x", "G", "c", "b", beneficiary="individual")


def test_family_size_and_uptake_cannot_default_silently():
    """A CITED count is allowed; an invented one is not.

    This asserted `expected_reachable_relatives is None`, which enforced the
    right rule by the wrong mechanism: it could not tell a sourced value from
    a defaulted one, so supplying a measurement broke it. The rule being
    protected is that the number may not be INVENTED.

    Kerr 2017 (PMID 28387827) measured it -- 1.33 tested relatives per
    mutation-positive index case -- and the original refusal was vindicated
    by the size of it: NICE's projected 3.2 would have overstated the arm
    about 2.4x. So the guard now demands a citation rather than absence.
    """
    rel = APOB_FH_CASCADE.expected_reachable_relatives
    if rel is not None:
        assert rel > 0
        src = APOB_FH_CASCADE.relatives_source
        assert "PMID" in src or "DOI" in src, (
            f"a family-size value with no citation is an invented one: {src!r}")

    # Uptake is still unsourced, so the arm STILL produces no figure. Sourcing
    # one link must not be mistaken for opening the arm.
    assert not APOB_FH_CASCADE.cascade_uptake.is_usable
    assert APOB_FH_CASCADE.expected_value is None


def test_the_cascade_link_list_falls_only_with_a_citation_behind_it():
    assert APOB_FH_CASCADE.kinship_probability.value == 0.5
    assert APOB_FH_CASCADE.kinship_probability.is_usable
    # Was 4, then 3, now 2, and each drop names its source.
    #
    # 4 -> 3: family size became cited (Kerr 2017, PMID 28387827).
    # 3 -> 2: uptake left the list for a different reason -- not because it was
    #   sourced, but because it was found to be ALREADY INSIDE the family-size
    #   figure. Kerr's denominator is relatives TESTED ("For each
    #   mutation-positive index case, 1.33 relatives were tested"), so
    #   multiplying by an uptake probability discounted the arm twice. Sourcing
    #   uptake for this pathway is now refused at construction. See
    #   tests/unit/test_cascade_uptake_double_count.py.
    #
    # Asserted by identity rather than by count, so a future drop cannot be
    # achieved by removing the wrong link.
    assert APOB_FH_CASCADE.unresolved_links == (
        "P(actionable state | relative carries the variant)",
        "value per actionable relative")
    assert not any("uptake" in link
                   for link in APOB_FH_CASCADE.unresolved_links)
    assert APOB_FH_CASCADE.expected_value is None, (
        "two links remain unresolved, so the arm must stay unbookable")


# ── 11. no odyssey value for an incidental finding ────────────────────────
def test_asymptomatic_incidental_findings_get_no_diagnostic_odyssey_value():
    for e in evaluate_odyssey_for_carrier_panel():
        assert not e.applies
        assert e.expected_value is None
        assert "asymptomatic" in e.reason


def test_a_symptomatic_context_is_required_not_merely_a_serious_finding():
    e = DiagnosticOdysseyEvaluation("x", symptomatic=False,
                                    avoided_cost=25_000.0)
    assert e.expected_value is None, (
        "a cost cannot be avoided if the workup was never going to happen")
    ok = DiagnosticOdysseyEvaluation("y", symptomatic=True,
                                     workup_would_have_occurred=True,
                                     avoided_cost=25_000.0)
    assert ok.expected_value == 25_000.0


# ── 12. lab-decisive attribution ──────────────────────────────────────────
def test_lab_decisive_management_is_not_attributed_to_genomics():
    from econ.lipid_pathways import apob_lipid_spec
    spec = apob_lipid_spec()
    assert spec.incremental_role is IncrementalInformationRole.LAB_DECISIVE
    a = IncrementalAttribution(spec.incremental_role, 50_000.0, 0.95, "s", True)
    assert a.genomic_incremental_nmb is None


# ── 13-14. what may not enter a total ─────────────────────────────────────
def test_a_raw_conditional_payoff_cannot_enter_longitudinal_present_value():
    led = ValueLedger()
    led.add(LedgerRow("b:abacavir", (), "p", ValueMechanism.PHARMACOGENOMIC,
                      "individual",
                      ValueRealizationState.CONDITIONAL_ON_MEDICATION,
                      payoff_if_triggered=36_425.0,
                      expected_present_value=None))
    lgv = LongitudinalGenomeValue(led)
    assert lgv.individual_arm == 0.0
    assert lgv.payoff_not_booked == 36_425.0
    assert lgv.as_dict()["individual_expected_present_value"] == 0.0


def test_scenario_values_cannot_enter_expected_value():
    led = ValueLedger()
    led.add(LedgerRow("b:s", (), "p", ValueMechanism.FAMILY_CASCADE,
                      "relative", ValueRealizationState.SCENARIO_ONLY,
                      expected_present_value=9_999.0))
    assert led.total_bookable() == 0.0, (
        "a scenario figure is not bookable however it was computed")


def test_other_beneficiary_arms_are_never_folded_into_the_individual_arm(
        monkeypatch):
    led = ValueLedger()
    _harms_modelled(monkeypatch, "b:i", "b:r")
    led.add(LedgerRow("b:i", (), "p", ValueMechanism.PHARMACOGENOMIC,
                      "individual",
                      ValueRealizationState.CURRENTLY_ACTIONABLE,
                      expected_present_value=125.0))
    led.add(LedgerRow("b:r", (), "p", ValueMechanism.FAMILY_CASCADE,
                      "relative", ValueRealizationState.CURRENTLY_ACTIONABLE,
                      expected_present_value=4_000.0))
    lgv = LongitudinalGenomeValue(led)
    assert lgv.individual_arm == 125.0
    assert lgv.other_arms["family_cascade:relative"] == 4_000.0
    assert "individual_expected_present_value" in lgv.as_dict()
    assert lgv.as_dict()["individual_expected_present_value"] != 4_125.0


# ── 15. the ledger reconciles ─────────────────────────────────────────────
def test_the_benefit_ledger_reconciles_to_the_reported_total():
    import tools.coverage_frontier_v4 as f4
    led = f4.build_ledger()
    lgv = LongitudinalGenomeValue(led)
    rec = lgv.as_dict()["reconciliation"]
    assert rec["reconciles"], rec
    assert rec["difference"] == 0.0
    assert rec["sum_of_rows"] == pytest.approx(
        lgv.individual_arm + sum(lgv.other_arms.values()))
    assert rec["n_rows"] > rec["n_bookable_rows"], (
        "most rows are blocked, and every one of them is in the ledger")


def test_every_blocked_ledger_row_names_its_missing_parameter():
    import tools.coverage_frontier_v4 as f4
    for r in f4.build_ledger().blocked():
        assert r.blocked_reason.strip(), r.economic_benefit_id
        assert r.bookable == 0.0


def test_a_bookable_total_can_still_have_an_unresolved_genomic_share():
    """CYP2C19 books an expected TOTAL management value and no
    genome-attributable value, because the counterfactual is unresolved
    rather than zero. Those are different states and need different fields."""
    import tools.coverage_frontier_v4 as f4
    row = next(r for r in f4.build_ledger().rows
               if r.economic_benefit_id == "benefit:pgx:cyp2c19_clopidogrel")
    # A booked total. NEGATIVE from 2026-10-14 on a one-year horizon (the drug-cost difference outweighed a year of events); POSITIVE and
    # small since the lifetime horizon (2026-10-15): $4.36, the sign not established.
    assert row.bookable > 0
    assert not row.blocked_reason, "nothing blocks the total"
    # Its countervailing harm is registered and unmodelled. That is
    # disclosed on the row rather than withheld from the total, so the
    # figure here is one-directional and says so.
    assert row.harm_registry_status == "one_sided"
    assert row.harm_caveat
    assert row.attribution_blocked_reason, "the attribution is blocked"
    assert row.total_management_value is not None
    assert row.genomic_incremental_value is None


# ── 16-17. uncertainty discipline ─────────────────────────────────────────
def test_psa_does_not_change_the_deterministic_point_estimate():
    from econ.attribution_model import ATTRIBUTIONS
    s = cyp2c19_sensitivity()
    assert s["deterministic"] == CLOPIDOGREL_TRIGGER.expected_present_value(
        ATTRIBUTIONS["cyp2c19_clopidogrel"].payoff_if_triggered)
    r = hfe_psa(500)
    assert r.deterministic is None, (
        "HFE's deterministic estimate is unresolved and the PSA does not "
        "invent one")
    from econ.hfe_iron_pathways import HFE_MODEL
    assert HFE_MODEL.point_estimate() is None


def test_unsupported_parameters_cannot_have_invented_distributions():
    r = run_psa(lambda v: 1.0, [])
    assert not r.is_runnable
    assert "no parameter carries a published interval" in r.note
    p = hfe_psa(500)
    assert p.refused, "the unsourced penetrances must be reported as refused"
    assert any("penetrance" in x for x in p.refused)


def test_a_prescription_volume_is_refused_as_a_probability():
    """The specific bad inference: dispensed volume is not exposure risk."""
    with pytest.raises(ValueError, match="not a probability"):
        ProbabilityEstimate(0.08, ProbabilityBasis.PRESCRIPTION_VOLUME, "s")


def test_a_probability_outside_zero_to_one_is_refused():
    with pytest.raises(ValueError):
        ProbabilityEstimate(1.4, ProbabilityBasis.INCIDENCE_RATE, "s")


def test_the_hazard_conversion_is_a_rate_calculation():
    assert cumulative_from_annual_hazard(0.001, 10) == pytest.approx(
        1 - 0.999 ** 10)
    assert cumulative_from_annual_hazard(0.002345, 10) < 0.002345 * 10, (
        "compounding must not exceed the naive product")


def test_every_trigger_declares_its_competing_risk_position():
    for t in TRIGGERS.values():
        assert t.competing_risk_note or t.provenance, t.trigger_id
    assert not CLOPIDOGREL_TRIGGER.competing_risk_adjusted
    assert "not modeled" in CLOPIDOGREL_TRIGGER.competing_risk_note.lower()
    assert DPYD_TRIGGER.correlation_note, (
        "one cancer diagnosis exposing several drugs must be flagged")


class _HarmComplete:
    """Stub pathway whose harms are modeled, for fixtures that test the
    ARITHMETIC of the ledger rather than the harm precondition itself.

    Declared explicitly so the exemption is visible. Abacavir is currently
    the only real pathway with modeled harms, and one benefit id cannot
    carry two mechanisms (`BenefitIdentityConflict`), so a two-arm
    creditable ledger cannot be built from production pathways at all.
    """

    def completeness(self):
        from econ.multi_outcome import Completeness
        return Completeness.MODEL_COMPLETE


def _harms_modelled(monkeypatch, *benefit_ids):
    import econ.multi_outcome as _mo
    monkeypatch.setattr(_mo, "PATHWAYS",
                        {**_mo.PATHWAYS,
                         **{b: _HarmComplete() for b in benefit_ids}})


def test_the_cascade_proxy_cannot_be_mistaken_for_the_relative_arm():
    """`value_of_information` reports a cascade figure; it is a PROXY.

    Arithmetically it is the proband's own NMB scaled by the tested-relative
    rate, so it embeds the proband's intervention costs and the proband's
    event probabilities. A relative's value depends on their cascade uptake,
    their P(actionable | carrier) and the value per actionable relative --
    all three of which `econ/cascade_value.py` holds unsourced and refuses to
    default.

    The figure is kept because a labeled proxy beats a silence, but the
    label is what makes that defensible -- so the label is what is asserted.
    Checked on the source rather than by driving the pipeline: the point is
    that every emission site carries the disclaimer, and a fixture that
    happens to miss one branch would not notice a missing one.
    """
    import pathlib as _pl
    src = (_pl.Path(__file__).resolve().parents[2]
           / "econ" / "voi" / "value_of_information.py").read_text(encoding="utf-8")

    # Emitted on both the cascade and no-cascade branches.
    assert src.count('"basis": "proband_nmb_scaled"') >= 1
    assert '"is_relative_arm_valuation": False' in src
    assert '"additive_to_any_total": False' in src
    assert "UNRESOLVED. The relative-accruing arm is computed in" in src

    # The relative COUNT is sourced; the per-relative VALUE is not, and the
    # src string must not let the first imply the second.
    assert "28387827" in src
    assert "The per-relative VALUE is" in src

    # And the arm that would be a real valuation still refuses.
    assert APOB_FH_CASCADE.expected_value is None


def test_the_renderer_does_not_present_the_cascade_proxy_as_family_value():
    """The payload's disclosure has to reach the reader.

    `report/renderers.py` headed this block "Family cascade testing" beside
    "(1.33x individual value)", which presents a proband-NMB-scaled figure as
    a resolved valuation of relatives' outcomes. A label that exists only in
    the payload is not a disclosure -- that is the same producer/consumer gap
    that let an assay-aware message sit behind a hard-coded chip paragraph.
    """
    from report import renderers
    src = renderers.source_text()

    assert '_cascade.get("basis") == "proband_nmb_scaled"' in src
    assert "Family cascade testing (indicative proxy)" in src
    # Fragments, because the prose is split across string literals in the
    # source. Matching the joined sentence would pass only by accident.
    assert "measured on relatives" in src
    assert "indicative proxy rather than a family-arm valuation" in src
    assert "added to any total" in src
    # Deliberately NOT asserting the bare heading is absent: the non-proxy
    # branch legitimately keeps it as the fallback for a future real
    # family-arm valuation. What matters is that the proxy path cannot use
    # it, which the basis check above establishes.

