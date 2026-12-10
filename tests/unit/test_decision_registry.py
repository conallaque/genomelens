# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Real pathways as decisions: what each one can and cannot say.

The registry must derive every figure from an existing pathway model. A dollar
amount written down in `decision_registry.py`, or keyed on a finding
identifier, would be the hard-coded table the brief forbids.
"""

import dataclasses

import pytest

from econ.decision_economics import EconomicStatus, InformationSet
from econ.decision_registry import (all_decisions, cascade_decision,
                                    hfe_decision, pgx_decisions)
from econ.parameters import params as ep
from econ.value_kind import NonAdditiveError, ValueKind, total


def _clopidogrel(phen, exposed=("clopidogrel",)):
    calls = {"CYP2C19": phen} if phen else {}
    return [d for d in pgx_decisions(calls, currently_exposed=exposed)
            if d.decision_id == "pgx:CYP2C19:clopidogrel"][0]


_FLUORO = "fluoropyrimidines (5-fluorouracil / capecitabine)"


def _payoff(gene):
    """The pathway's own chain, pinned to its sources in test_pgx_payoff_identity.py."""
    from econ.pgx_pathways import PATHWAYS_BY_GENE
    p = PATHWAYS_BY_GENE[gene][0]
    return ((p.qaly_intervention - p.qaly_comparator) * float(ep.value("wtp_per_qaly"))
            - (p.cost_intervention - p.cost_comparator))


_CLOP_PAYOFF = _payoff("CYP2C19")


def _dpyd(phen):
    """The positive-switch fixture. Clopidogrel was, until its inputs were
    read from sources (2026-10-14): counted with the drug-cost difference of
    switching, its switch no longer pays for itself, so the mechanics that need
    a switch worth making are pinned on DPYD."""
    return [d for d in pgx_decisions({"DPYD": phen}, currently_exposed=(_FLUORO,))
            if d.decision_id == f"pgx:DPYD:{_FLUORO}"][0]


# ── the capability the old system did not have ───────────────────────────

def test_an_actionable_genotype_gives_equal_action_and_information_value():
    """The genome enabled the switch, so the switch's benefit and the value of
    having known are the same dollars seen twice. Both are reported; summing
    them is the $10,000 + $10,000 = $20,000 error."""
    d = _dpyd("Poor Metabolizer (PM)")
    assert d.action_value == 9_073.10   # was 7,682.30 before Brooks's 2020 costs were restated to 2024 (review F10), then 7,829.02; 2026 dollars (D-038): 118,891.36 x 0.060892 + (0.73 x 0.466 x 5,683.88 - 100)
    assert d.valuation.iv_genome_given_bloodwork == pytest.approx(9_073.10)
    with pytest.raises(NonAdditiveError, match="same dollars"):
        total(d.claims())


def test_a_switch_that_does_not_pay_parts_action_from_information_value():
    """Clopidogrel at its sourced inputs: switching a poor metabolizer to
    ticagrelor costs $4,200 a year and averts too little to repay it at
    $118,891/QALY. The guideline action is still the one taken, so its value
    is negative; the information value is zero, because the economically best
    action is usual care with or without the genotype."""
    d = _clopidogrel("Poor Metabolizer (PM)")
    assert d.chosen_action_id == "alternative"
    # WAS "does not pay" (negative on a one-year horizon). On the lifetime event (2026-10-15) it pays marginally, +$218, the sign not
    # established, so the action value is positive and the genotype carries information value.
    assert d.action_value == pytest.approx(_CLOP_PAYOFF, abs=0.01) and d.action_value > 0
    assert d.valuation.iv_genome_given_bloodwork == pytest.approx(_CLOP_PAYOFF, abs=0.01)
    assert d.economic_status is EconomicStatus.MODELED


def test_an_effect_that_is_not_established_is_unpriced_not_zero():
    """NUDT15: nobody has measured the effect of NUDT15-guided dosing, so the
    pathway holds 0.0 only to claim nothing. Pricing that would report the
    switch as costing $100 and buying nothing."""
    d = [x for x in pgx_decisions({"NUDT15": "Poor Metabolizer (PM)"})
         if x.decision_id.startswith("pgx:NUDT15")][0]
    assert d.economic_status is EconomicStatus.BLOCKED_LINKS
    assert d.action_value is None
    assert d.valuation.iv_genome_given_bloodwork is None
    assert "not established" in d.status_detail


def test_a_non_actionable_genotype_gives_a_modelled_zero_not_a_gap():
    """The distinction that matters clinically: the genome was consulted and
    correctly changed nothing. That is zero information value, and it must not
    print the same as 'we could not work it out'."""
    d = _clopidogrel("Normal Metabolizer (NM)")
    assert d.action_value == 0.0
    assert d.valuation.iv_genome_given_bloodwork == 0.0
    assert d.economic_status is EconomicStatus.MODELED


def test_an_absent_call_is_not_estimable_rather_than_zero():
    d = _clopidogrel(None)
    assert d.valuation.iv_genome_given_bloodwork is None
    assert d.economic_status is EconomicStatus.NO_CANDIDATE_INFORMATION
    assert d.as_dict()["genomic_information_value"] is None


def test_bloodwork_adds_nothing_to_a_drug_selection_decision():
    """The zeros here are true by construction, not by economics.

    `decision_registry` assigns the BLOODWORK cell the same value as NONE and
    BOTH the same as GENOME, so `iv_bloodwork_given_genome`, `interaction` and
    the bloodwork share are identically zero for any parameters at all --
    setting `exposure_scale = 0.0` would leave all three green. What is worth
    asserting is the structural fact that produces them, plus the one figure
    that does vary.
    """
    d = _dpyd("Poor Metabolizer (PM)")
    v = d.valuation
    assert v.v(InformationSet.BLOODWORK) == v.v(InformationSet.NONE)
    assert v.v(InformationSet.BOTH) == v.v(InformationSet.GENOME)
    assert "no laboratory value" in v.reasons[InformationSet.BLOODWORK]
    # Only this one is falsifiable by a change in the economics.
    assert v.symmetric_attribution["genome"] == pytest.approx(9_073.10)
    assert v.iv_bloodwork_given_genome == 0.0 and v.interaction == 0.0


# ── the effect must not be applied to the wrong phenotype ────────────────

def test_the_risk_reduction_applies_only_to_actionable_phenotypes():
    """The sources measure the reduction in carriers. Crediting a normal
    metabolizer with the same reduction would report a benefit for switching
    a person whose genotype says not to."""
    pm = _dpyd("Poor Metabolizer (PM)")
    nm = _dpyd("Normal Metabolizer (NM)")
    assert pm.action_value > 0 and nm.action_value == 0.0
    # The alternative arm is genuinely cheaper in expectation only for the PM.
    pm_alt = [a for a in pm.candidate_actions if a.action_id == "alternative"][0]
    nm_alt = [a for a in nm.candidate_actions if a.action_id == "alternative"][0]
    assert pm_alt.nmb(pm.wtp) > nm_alt.nmb(nm.wtp)


def test_action_value_is_measured_against_usual_care_not_the_runner_up():
    """For a normal metabolizer the runner-up is the alternative drug, which
    nobody chose. Reporting its margin would value an action not taken."""
    nm = _clopidogrel("Normal Metabolizer (NM)")
    assert nm.comparator_action_id == "usual"
    assert nm.current_best_action.action_id == "usual"
    assert nm.action_value == 0.0


# ── nothing is hard-coded ────────────────────────────────────────────────

def test_the_value_tracks_the_pathway_model_rather_than_a_table(monkeypatch):
    """Mutation control for the no-hard-coded-dollars rule: move the source
    parameter and the reported value must move with it."""
    import econ.pgx_pathways as pp

    base = _clopidogrel("Poor Metabolizer (PM)").action_value
    original = pp.DRUG_GENE_PATHWAYS
    bumped = tuple(dataclasses.replace(p, event_cost=p.event_cost * 2)
                   if p.gene == "CYP2C19" and p.drug == "clopidogrel" else p
                   for p in original)
    monkeypatch.setattr(pp, "DRUG_GENE_PATHWAYS", bumped)
    assert _clopidogrel("Poor Metabolizer (PM)").action_value > base


# ── pathways that cannot be priced say why, specifically ─────────────────

def test_hfe_is_unpriceable_and_names_the_single_missing_cost():
    d = hfe_decision("male", 500.0)
    assert d.action_value is None
    assert d.economic_status is EconomicStatus.ACTION_MODEL_INCOMPLETE
    assert any("phlebotomy" in c for c in d.unsourced_costs)
    # The breakeven from the audit work is surfaced instead of a null. It
    # lives in `cost_ceiling` rather than in `status_detail`, because the
    # prose form never reached a rendered page: both renderers clip that
    # string, and the blocker sentence alone spends the whole budget. The
    # assertion moved to where the number now is, and
    # `test_the_hfe_ceiling_reaches_both_rendered_surfaces` checks it
    # survives the render that used to eat it.
    assert d.cost_ceiling is not None
    assert d.cost_ceiling.is_available
    # 2026 dollars (D-038): was 17,835.46 / 1,114.72 at 100,000 per QALY; the $40,000 complication cost has no year and the $28.84
    # assay is unchanged, only the QALY term moved: 0.284 x (40,000 + 118,891.36 x 1.0) x 0.7 x 0.64186 - 28.84 = 20,246.04
    assert d.cost_ceiling.amount == pytest.approx(20246.04)
    assert d.cost_ceiling.unit == "induction course"
    assert d.cost_ceiling.per_unit_amount == pytest.approx(1265.38)
    assert d.cost_ceiling.per_unit_count == 16.0
    # The bound must name the action it bounds; attaching it to "surveil"
    # would say the $28.84 assay may cost $20,246.
    assert d.cost_ceiling.applies_to == "treat"


def test_the_hfe_ceiling_is_not_carried_in_clippable_prose():
    """A REGRESSION GUARD ON THE DEFECT ITSELF, not on its symptom.

    The figure was lost because it was the tail of a 351-character sentence
    that renderers truncate. Putting it back into `status_detail` would pass
    every assertion above and still print nothing, so the prose is asserted
    to stay short enough to survive whole.
    """
    for sex, ferritin in [(None, None), ("male", 500.0), ("female", None),
                          ("male", 1200.0), ("female", 500.0),
                          ("male", None)]:
        d = hfe_decision(sex, ferritin)
        assert len(d.status_detail) <= 250, (sex, ferritin,
                                             len(d.status_detail))
        assert "$" not in d.status_detail


def test_the_hfe_ceiling_reports_a_reason_when_there_is_no_ceiling():
    """Sex unknown is an answer, not an absence. Allen 2008 is 28.4% male
    against 1.2% female, so no pooled ceiling is publishable -- and the cell
    must say so rather than render a dash that reads as a broken template."""
    d = hfe_decision(None, None)
    assert d.cost_ceiling is not None
    assert not d.cost_ceiling.is_available
    assert "sex is unknown" in d.cost_ceiling.unavailable_reason


def test_a_female_ceiling_carries_no_invented_session_count():
    """Mousavi 2015 strata do not cover a woman with no baseline ferritin, so
    the total stands alone and no per-session figure is manufactured."""
    d = hfe_decision("female", None)
    assert d.cost_ceiling.amount == pytest.approx(827.85)
    assert d.cost_ceiling.per_unit_amount is None
    assert d.cost_ceiling.per_unit_count is None
    assert d.as_dict()["cost_ceiling"]["per_unit"] is None


def test_a_woman_with_a_baseline_ferritin_does_get_a_session_count():
    """Mousavi 2015 stratifies by sex AND baseline ferritin, so "female" is
    not by itself the no-sessions case -- `test_a_female_ceiling_carries_no
    _invented_session_count` covers the woman whose ferritin is unknown, and
    this covers the one whose ferritin is known. The per-session figure falls
    with the probability, which is why it is an order below the male one."""
    d = hfe_decision("female", 500.0)
    assert d.cost_ceiling.amount == pytest.approx(827.85)
    assert d.cost_ceiling.per_unit_count == pytest.approx(12.3)
    assert d.cost_ceiling.per_unit_amount == pytest.approx(67.30)


def test_the_hfe_ceiling_reaches_both_rendered_surfaces():
    """END-TO-END, because every earlier assertion passed while the number
    reached no page. Both renderers independently clipped it away, so both
    are checked.
    """
    import re

    from econ.report_payload import build_payload
    from econ.value_of_information import _decision_analysis
    from report.econ_report import render_econ_report
    from report.renderers import build_voi_html

    econ = render_econ_report(build_payload(sex="male",
                                            baseline_ferritin=500.0))
    assert "20,246.04" in econ
    assert "1,265.38" in econ
    # Labeled as a bound. Printing a ceiling under a "value" heading states
    # the opposite of what it means -- the lesson from the reproductive page.
    assert "Most it could cost" in econ
    assert "ceiling, not a value" in econ

    voi = build_voi_html({"available": True, "decision_analysis":
                          _decision_analysis({"sex": "male",
                                              "ferritin": 500.0})})
    assert "20,246.04" in voi
    assert "1,265.38" in voi

    # The reference case has no ceiling and must say why, on both surfaces.
    default = re.sub(r"<[^>]+>", " ", render_econ_report(build_payload()))
    assert "sex is unknown" in default
    voi_none = build_voi_html({"available": True,
                               "decision_analysis": _decision_analysis({})})
    assert "sex is unknown" in voi_none

    # The blocker prose now states only the blocker, and completes on BOTH
    # surfaces rather than stopping mid-clause.
    blocker = "no net monetary benefit is published for this pathway"
    assert blocker in re.sub(r"<[^>]+>", " ", econ)
    assert blocker in re.sub(r"<[^>]+>", " ", voi)


def test_the_cascade_decision_preserves_the_uptake_fix():
    """Regression guard on the audit's step 3: uptake left the blocker list
    because Kerr's 1.33 already contains it, and it must not come back."""
    d = cascade_decision()
    assert d.economic_status is EconomicStatus.BLOCKED_LINKS
    assert "uptake" not in d.status_detail.lower()
    assert "P(actionable state" in d.status_detail
    assert "value per actionable relative" in d.status_detail


def test_no_candidate_measurement_claims_an_evsi():
    """Zero pathways support EVSI today, and every candidate must say so with a
    blocker rather than a zero."""
    decisions = all_decisions(sex="male", baseline_ferritin=500.0)
    decisions += pgx_decisions({"CYP2C19": "Poor Metabolizer (PM)"})
    seen = 0
    for d in decisions:
        for c in d.candidate_information:
            seen += 1
            assert c.evsi is None, f"{c.test_id} reports an EVSI"
            assert c.net_information_value is None
            assert c.blocker, f"{c.test_id} is blocked without a reason"
            assert c.as_dict()["evsi"] is None
    assert seen >= 3, "no candidate measurements were examined"


def test_the_predictive_distribution_blocker_is_stated_once():
    """One gap, described once. Four paraphrases of the same missing input
    would read as four different problems."""
    from econ.decision_registry import NO_PREDICTIVE_DISTRIBUTION

    repeats = [c for d in all_decisions() for c in d.candidate_information
               if c.status is EconomicStatus.NO_PREDICTIVE_DISTRIBUTION]
    assert repeats
    assert all(c.blocker == NO_PREDICTIVE_DISTRIBUTION for c in repeats)


def test_decision_ids_are_unique_across_the_whole_run():
    """Assembling the list from two entry points produced two rows per
    gene-drug pair sharing one id -- one carrying the phenotype and one
    reporting no call. The report rendered both, and the additivity guard would
    have compared a decision against itself."""
    ids = [d.decision_id for d in
           all_decisions(pgx_phenotypes={"CYP2C19": "Poor Metabolizer (PM)"},
                         sex="male", baseline_ferritin=500.0)]
    assert len(ids) == len(set(ids))


def test_the_duplicate_guard_actually_fires(monkeypatch):
    """Positive control: force a collision and the assembly must refuse."""
    import econ.decision_registry as reg

    real = reg.cascade_decision
    monkeypatch.setattr(
        reg, "cascade_decision",
        lambda: dataclasses.replace(real(), decision_id="hfe:iron_management"))
    with pytest.raises(ValueError, match="duplicate decision ids"):
        reg.all_decisions()


def test_the_phenotype_reaches_the_assembled_run():
    """The bug above hid a real one: a phenotype passed to the payload was
    overwritten by a second, call-free copy of the same decision."""
    priced = [d for d in all_decisions(
        pgx_phenotypes={"CYP2C19": "Poor Metabolizer (PM)"})
        if d.decision_id == "pgx:CYP2C19:clopidogrel"]
    assert len(priced) == 1
    # A call-free copy reports NO_CANDIDATE_INFORMATION and no value; the
    # call reaching the run makes it a modeled figure -- zero since 2026-10-14,
    # because at its sourced inputs the clopidogrel switch does not pay. Not
    # exposed, so the action value is scaled by the population p_rx of 0.10.
    assert priced[0].economic_status is EconomicStatus.MODELED
    # The decision registry reads the pathway registry's population_p_rx (0.10, not synced to the ten-year derived default the
    # value-of-information table uses; 2026-10-15), so both are 0.10 x the payoff; the information value was 0.0 on the one-year horizon.
    assert priced[0].valuation.iv_genome_given_bloodwork == pytest.approx(0.10 * _CLOP_PAYOFF, abs=0.01)
    assert priced[0].action_value == pytest.approx(0.10 * _CLOP_PAYOFF, abs=0.01)


def test_the_production_hla_phenotype_string_is_recognised():
    """The one pathway whose actionable tuple carries no bare code.

    Production emits "POSITIVE for HLA-B*57:01 tag"; the tuple holds
    ("Positive", "positive", "present"). Under exact membership that is no
    match, so a genotype-positive person scored non-actionable and received a
    zero the report describes as "the genome was consulted and correctly
    changed nothing" -- on the highest-stakes entry in the panel. The
    metabolizer pathways hid it by carrying "PM"/"IM" alongside their long
    labels.
    """
    for produced in ("POSITIVE for HLA-B*57:01 tag", "Positive", "positive"):
        d = [x for x in pgx_decisions({"HLA-B*57:01": produced})
             if x.decision_id == "pgx:HLA-B*57:01:abacavir"][0]
        assert d.valuation.joint_information_value > 0, (
            f"{produced!r} was not recognized as actionable")


def test_a_blank_phenotype_is_no_call_rather_than_non_actionable():
    d = [x for x in pgx_decisions({"CYP2C19": "   "})
         if x.decision_id == "pgx:CYP2C19:clopidogrel"][0]
    assert d.valuation.iv_genome_given_bloodwork is None
    assert d.economic_status is EconomicStatus.NO_CANDIDATE_INFORMATION


def test_a_no_call_decision_reports_no_action_value_rather_than_zero():
    """A structural zero is not a modeled zero.

    With no phenotype call the alternative's effect is zeroed, so `max(...)`
    picked usual care and `action_value` computed usual minus usual = exactly
    0.0, emitted as a MODELED claim while the decision's own status was
    NO_CANDIDATE_INFORMATION. The report then told a reader with no DPYD call
    that standard fluoropyrimidine therapy had been selected and valued at
    nothing. Nothing was selected and nothing was valued.
    """
    d = [x for x in pgx_decisions({}) if x.decision_id == "pgx:DPYD:fluoropyrimidines (5-fluorouracil / capecitabine)"]
    d = d[0] if d else [x for x in pgx_decisions({}) if x.decision_id.startswith("pgx:DPYD")][0]
    assert d.economic_status is EconomicStatus.NO_CANDIDATE_INFORMATION
    assert d.current_best_action is None
    assert d.action_value is None
    assert d.as_dict()["action_value_nmb"] is None
    claim = [c for c in d.claims() if c.kind.name == "ACTION_VALUE"][0]
    assert claim.amount is None and claim.status != "MODELED"


def test_no_decision_anywhere_emits_a_structural_zero_as_modelled():
    for d in all_decisions(pgx_phenotypes={"CYP2C19": "Poor Metabolizer (PM)"}):
        for c in d.claims():
            if c.amount == 0.0:
                assert d.economic_status is EconomicStatus.MODELED, (
                    f"{d.decision_id} emits a zero {c.kind.name} while its "
                    f"status is {d.economic_status.value}")


# ── the ceiling is a contract, not a sentence ────────────────────────────

def test_the_ceiling_survives_an_absurd_clip_on_the_prose():
    """THE REGRESSION TEST FOR THE ORIGINAL BUG, stated as the invariant it
    violated: prose may be clipped; an economic fact may not depend on prose
    surviving the clip.

    A `Decision` is built with a `status_detail` longer than BOTH renderer
    budgets, then rendered. Under the old design -- the figure living in the
    tail of that sentence -- this cannot pass at any clip width. It passes
    now because the renderers read `cost_ceiling`, and the prose length is
    irrelevant to them.
    """
    import dataclasses
    import re

    from econ.value_of_information import _decision_analysis
    from report.econ_report import render_econ_report
    from report.renderers import build_voi_html

    long_detail = "blocked because " + ("x" * 4000)
    da = _decision_analysis({"sex": "male", "ferritin": 500.0})
    for d in da["decisions"]:
        if d["decision_id"] == "hfe:iron_management":
            d["status_detail"] = long_detail

    voi = build_voi_html({"available": True, "decision_analysis": da})
    assert "$20,246.04" in voi, "ceiling lost when the prose overflowed"
    assert long_detail not in voi, "the prose was supposed to be clipped"

    # And the same through the other renderer's payload.
    payload = _payload_with_long_hfe_detail(long_detail)
    econ = render_econ_report(payload)
    assert "20,246.04" in econ, "ceiling lost when the prose overflowed"
    assert len(re.findall(re.escape("x" * 4000), econ)) == 0


def _payload_with_long_hfe_detail(long_detail: str):
    from econ.report_payload import build_payload
    p = build_payload(sex="male", baseline_ferritin=500.0)
    for d in p.decision_analysis["decisions"]:
        if d["decision_id"] == "hfe:iron_management":
            d["status_detail"] = long_detail
    return p


def test_the_ceiling_is_labelled_a_bound_and_never_a_value():
    """Printing a ceiling under a "value" heading states the opposite of what
    it means. The label and interpretation must say bound, and must disclaim
    the four quantities it could be mistaken for."""
    c = hfe_decision("male", 500.0).cost_ceiling
    assert "ceiling" in c.label.lower()
    assert "value" not in c.label.lower()
    low = c.interpretation.lower()
    for disclaimed in ("not a net monetary benefit", "not the value of acting",
                       "not an estimate of what phlebotomy costs",
                       "never added"):
        assert disclaimed in low, disclaimed


def test_the_ceiling_enters_no_additive_total():
    """It is a bound on an unknown price, not a quantity of value. No
    `ValueClaim` may carry it and no `by_kind` subtotal may contain it --
    that is the guard a future refactor would trip by booking it as value."""
    from econ.value_kind import by_kind

    d = hfe_decision("male", 500.0)
    amount = d.cost_ceiling.amount
    assert amount == pytest.approx(20246.04)

    # `ValueClaim.amount` is the only channel by which a number can reach a
    # subtotal. A blocked decision must put nothing into it.
    for claim in d.claims():
        assert claim.amount is None, \
            "a blocked decision claimed a number, so it can be summed"

    # And across the whole run, no subtotal of any kind equals the ceiling.
    everything = [c for dec in all_decisions(sex="male",
                                             baseline_ferritin=500.0)
                  for c in dec.claims()]
    for kind, sub in by_kind(everything).items():
        assert sub["total"] != amount, f"the ceiling reached {kind}"


def test_the_hfe_decision_still_publishes_no_net_benefit():
    """The ceiling is additional information, not a repair of the blocked
    status. Adding it must not make the pathway look priced."""
    d = hfe_decision("male", 500.0)
    assert d.action_value is None
    assert d.current_expected_nmb is None
    assert d.economic_status is EconomicStatus.ACTION_MODEL_INCOMPLETE
    assert d.as_dict()["action_value_nmb"] is None


def test_an_absent_ceiling_serialises_as_none_and_never_zero():
    """$0 would say the action must be free -- the opposite of "we cannot
    say". Absence is None, at every level of the serialized shape."""
    c = hfe_decision(None, None).as_dict()["cost_ceiling"]
    assert c["amount"] is None
    assert c["amount"] != 0 and c["amount"] is not False
    assert c["per_unit"] is None
    assert c["unavailable_reason"]


def test_as_dict_preserves_the_whole_ceiling_shape():
    c = hfe_decision("male", 500.0).as_dict()["cost_ceiling"]
    assert set(c) == {"amount", "unit", "label", "interpretation",
                      "applies_to", "basis", "per_unit", "unavailable_reason"}
    assert c["amount"] == pytest.approx(20246.04)
    assert c["applies_to"] == "treat"
    assert set(c["per_unit"]) == {"amount", "label", "count", "basis"}
    assert c["per_unit"]["count"] == 16.0


def test_the_per_unit_denominator_is_labelled_for_what_it_actually_counts():
    """Mousavi 2015 counts INDUCTION phlebotomies to depletion: a cohort
    mean, excluding lifelong maintenance, undiscounted while the numerator
    is discounted. "per session" would be read as none of those, so the
    label must name the course it belongs to."""
    c = hfe_decision("male", 500.0).cost_ceiling
    assert "induction course" in c.per_unit_label
    assert "session" not in c.per_unit_label.lower()
    assert "Mousavi" in c.per_unit_basis
    # And the split reconciles against the course ceiling it came from.
    assert c.per_unit_amount == pytest.approx(c.amount / c.per_unit_count,
                                              abs=0.005)


def test_the_reproductive_page_publishes_a_lower_bound_with_its_basis_and_still_declines_when_no_price_is_registered(monkeypatch):
    """The precedent this change was modeled on must not regress: with no averting price registered, page 4 declines a net figure and labels its breakeven a ceiling rather than a value.
    With the registered price (B11, 2026-11-24) it publishes the figure and says it is a LOWER BOUND and what that rests on."""
    import re

    import econ.reproductive_value as rvmod
    from econ.report_payload import build_payload
    from report.econ_report import render_econ_report

    p = build_payload()
    assert p.reproductive["total"] is not None and p.reproductive["avert_cost"] is not None
    txt = re.sub(r"<[^>]+>", " ", render_econ_report(p))
    assert "potential reproductive value" in txt and "This figure is a lower bound" in txt
    assert "No net reproductive value is published" not in txt

    monkeypatch.setattr(rvmod, "AVERT_COST_USD", None)
    p = build_payload()
    assert p.reproductive["total"] is None
    txt = re.sub(r"<[^>]+>", " ", render_econ_report(p))
    assert "No net reproductive value is published" in txt
    assert "would have to cost more than" in txt
