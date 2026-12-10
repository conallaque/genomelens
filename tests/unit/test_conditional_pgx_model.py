# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two-arm conditional model.

NOTE ON SCENARIO CALLS. These tests exercise model MECHANICS -- sign,
monotonicity, arithmetic -- and drive them with the registry's own
effect values. Those values are no longer an input to production: an
audit traced all ten to their sources and none matched, so a reviewed
pathway now reads its published effect and an unreviewed one reads
nothing. Passing `scenario_rrr` is how a caller says "I am supplying
this effect deliberately"; such a result computes but never publishes.
"""
"""Two-arm conditional PGx model: it executes, and the arithmetic is right.

26 of 27 MODEL_GAPs were pharmacogenomic, and every component a decision
model needs was already registered -- exposure probability, event
probability given exposure, the relative risk reduction from acting,
the event cost, the QALY decrement, the test cost. What was missing was
the model. Nothing assembled them into two arms and took a difference, so
the engine reported a gross value and the qualification layer correctly
refused to call it incremental.

That is a modeling gap, not an evidence gap. No parameter here is new.

CONDITIONAL IS NOT EXPECTED. `value_if_exposed` is what the decision is
worth to someone taking the drug; `expected_value` weights it by the
probability of ever being prescribed, which is under 10% for most of
these. Reporting the first as the second overstates by roughly the
reciprocal of the exposure probability.
"""

import pytest

from econ.conditional_pgx_model import Arm, build
from econ.health_economics import PGX_ECONOMICS
from econ.parameters import currency  # noqa: E402
from econ.parameters import params as ep  # noqa: E402

_SPEC = {"p_adr": 0.20, "rrr": 0.50, "adr_cost": 30_000.0,
         "qaly_gain": 0.20, "cost": 300.0, "src": "test"}


def _m(**over):
    s = dict(_SPEC, **over)
    return build(gene="G", drug="d", spec=s,
                 scenario_rrr=s.get("rrr"),
                 exposure_probability=over.pop("p_rx", 0.10))


# ── execution ─────────────────────────────────────────────────────────────

def test_every_registered_pathway_executes():
    for gene, spec in PGX_ECONOMICS.items():
        r = build(gene=gene, drug=spec.get("drug", ""), spec=spec,
                  exposure_probability=spec.get("p_rx"),
                  scenario_rrr=spec.get("rrr"))
        assert r.executed is True, gene
        assert r.error is None, gene
        assert r.status


def test_a_pathway_missing_components_still_executes():
    """A model that cannot run is still a finding about the model and must
    not vanish from the accounting."""
    r = build(gene="G", drug="d", spec={"p_adr": 0.2})
    assert r.executed is True
    assert r.status == "INSUFFICIENT_COMPONENTS"
    assert "rrr" in r.limitations[0]


# ── the arithmetic ────────────────────────────────────────────────────────

def test_the_two_arms_differ_only_by_testing_and_averted_events():
    r = _m()
    a, b = r.arm_usual_care, r.arm_genotype_guided
    assert a.testing_cost == 0.0 and b.testing_cost == 300.0
    assert b.event_probability == pytest.approx(0.20 * 0.50)


def test_incremental_cost_is_test_minus_averted_event_cost():
    """300 - 30000 x 0.20 x 0.50 = -2700."""
    assert _m().incremental_cost == pytest.approx(-2700.0)


def test_incremental_qalys_are_decrement_times_events_averted():
    """0.20 x 0.20 x 0.50 = 0.02."""
    assert _m().incremental_qalys == pytest.approx(0.02)


def test_nmb_combines_health_and_cash_without_conflating_them():
    r = _m()
    assert r.nmb == pytest.approx(ep.value("wtp_per_qaly") * 0.02 - (-2700.0))
    assert r.costs_avoided != r.nmb, "NMB is not 'savings'"


def test_expected_value_is_far_below_the_conditional_value():
    """The distinction that stops a 10% exposure being priced as a
    certainty."""
    r = _m()
    assert r.expected_value == pytest.approx(0.10 * r.nmb)
    assert r.expected_value < 0.25 * r.nmb


def test_current_realized_value_is_a_true_modelled_zero():
    """Nobody is recorded as taking the drug, so the decision has not
    arisen. Distinct from a value of unknown size."""
    assert _m().current_realized_value == 0.0
    exposed = build(gene="G", drug="d", spec=_SPEC,
                    scenario_rrr=_SPEC.get("rrr"),
                    exposure_probability=0.1, currently_exposed=True)
    assert exposed.current_realized_value == exposed.nmb


def test_no_exposure_probability_yields_no_expected_value():
    """Annualizing without a defensible exposure probability would invent
    one."""
    r = build(gene="G", drug="d", spec=_SPEC, exposure_probability=None,
              scenario_rrr=_SPEC.get("rrr"))
    assert r.expected_value is None
    assert r.nmb != 0.0, "the conditional value is still reported"


# ── extreme values ────────────────────────────────────────────────────────

def test_zero_effect_means_the_test_cost_and_nothing_else():
    r = _m(rrr=0.0)
    assert r.incremental_qalys == 0.0
    assert r.incremental_cost == pytest.approx(300.0)
    assert r.nmb < 0, "paying for a test that changes nothing is a net loss"


def test_zero_event_risk_means_nothing_to_avert():
    r = _m(p_adr=0.0)
    assert r.incremental_qalys == 0.0
    assert r.incremental_cost == pytest.approx(300.0)


def test_a_free_test_is_pure_saving():
    assert _m(cost=0.0).incremental_cost == pytest.approx(-3000.0)


def test_a_larger_effect_never_reduces_the_benefit():
    assert _m(rrr=0.8).nmb > _m(rrr=0.2).nmb


# ── internal consistency (NOT external validation) ────────────────────────

def test_the_registered_payoff_is_no_longer_reproducible_and_that_is_right():
    """THIS TEST USED TO REPRODUCE A HARDCODED LITERAL, AND THAT WAS
    NEVER EVIDENCE.

    It asserted the model recomputes $6,250, a figure stored as a
    literal and derived from the very parameters the model was given.
    Agreement to four significant figures showed only that one
    reimplementation matched another; it said nothing about whether
    either was right. It was relabelled as an internal-consistency
    check earlier, which was honest but did not make it useful.

    It is now unreproducible, because the model no longer reads the
    registered effect at all -- an audit traced all ten registered
    values to their sources and none matched. The literal's parent
    parameter is gone from production, so the literal has nothing left
    to agree with.

    What remains worth pinning is that the pathway declines to publish,
    and why.
    """
    from econ.intervention_effect import EffectGate, gate_for
    spec = PGX_ECONOMICS["CYP2C19"]
    m = build(gene="CYP2C19", drug=spec["drug"], spec=spec)
    assert m.executed
    assert m.reportable_nmb is None
    assert gate_for("clopidogrel") is EffectGate.EFFECT_NOT_SIGNIFICANT
    # And the scenario path still computes, visibly labeled as one.
    scen = build(gene="CYP2C19", drug=spec["drug"], spec=spec,
                 scenario_rrr=spec["rrr"])
    # WAS 6250.0, ON rrr=0.50. The registered effect was corrected to the
    # OBSERVED 0.34: TAILOR-PCI states it had "85% power to detect a minimum
    # hazard ratio of 0.50", so 0.50 was the design assumption, and the trial
    # observed HR 0.66. The scenario figure moves with the parameter it is
    # built from, which is the only thing this assertion ever demonstrated.
    # THEN 4,170, until the other inputs were read from sources (2026-10-14):
    # TAILOR-PCI's own 5.9% carrier event rate for the unsourced 0.20, and
    # Limdi 2020's $27,840 and 0.12 for an unsourced $30,000 and 0.35 --
    #   100,000 x 0.059 x 0.34 x 0.12 - (250 - 0.059 x 0.34 x 27,840) = 549.19
    # THEN on the LIFETIME event (2026-10-15): 1.9957 QALY and $23,847 per averted event,
    #   100,000 x 0.059 x 0.34 x 1.9728 - (250 - 0.059 x 0.34 x 23,847.18) = 4,185.81
    # THEN with the derived stroke QALY (2.321, 2026-10-16) the per-event loss is 1.9957:
    #   100,000 x 0.059 x 0.34 x 1.9957 - (250 - 0.059 x 0.34 x 23,847.18) = 4,231.75
    # THEN 2026 dollars (D-038, 2026-11-06): ONE willingness to pay stated in the price year (118,891.36, was 100,000 in 2019
    # dollars) and the 2024-dollar event cost restated by currency.usd (x1.05095); the $250 fee is typed without a year and stays:
    #   118,891.36 x 0.059 x 0.34 x 1.9957 - (250 - 0.059 x 0.34 x usd(23,847.18, 2024)) = 5,012.41   (was 4,231.75)
    assert scen.nmb == pytest.approx(
        ep.value("wtp_per_qaly") * 0.059 * 0.34 * 1.9957
        - (250 - 0.059 * 0.34 * currency.usd(23_847.18, 2024)), abs=1)
    assert scen.reportable_nmb is None
    assert scen.effect_verdict.startswith("SCENARIO:")


def test_every_model_declares_perspective_and_horizon():
    for gene, spec in PGX_ECONOMICS.items():
        r = build(gene=gene, drug=spec.get("drug", ""), spec=spec,
                  scenario_rrr=spec.get("rrr"))
        assert r.perspective == "healthcare sector"
        assert r.horizon_years > 0


def test_every_model_says_whether_it_is_direct_or_synthesized():
    r = _m()
    assert r.model_basis == "SYNTHESIZED_DECISION_MODEL"


def test_the_evidence_grade_is_not_high():
    """One cited source per pathway, no pooled estimate. Grading this HIGH
    would be grading it by citation count."""
    for gene, spec in PGX_ECONOMICS.items():
        r = build(gene=gene, drug=spec.get("drug", ""), spec=spec,
                  exposure_probability=spec.get("p_rx"),
                  scenario_rrr=spec.get("rrr"))
        assert r.evidence_grade in ("MODERATE", "LOW", "EXPLORATORY")


# ── genuine external validation ───────────────────────────────────────────

def test_the_model_is_directionally_concordant_with_popular_genetics():
    """REAL EXTERNAL CHECK, unlike the registered-payoff test above.

    POPular Genetics (PMID 34490590) reports +0.00898 QALY and EUR 725.55
    saved per patient, derived from a randomized trial and sharing no
    parameter with this engine. Direction is the first thing to agree.
    """
    from econ.usual_care_comparator import comparator_for
    spec = PGX_ECONOMICS["CYP2C19"]
    m = build(gene="CYP2C19", drug=spec["drug"], spec=spec,
              scenario_rrr=spec["rrr"])
    pop = comparator_for("popular_genetics")
    assert m.incremental_cost < 0 and pop.incremental_cost_per_patient < 0
    assert m.incremental_qalys > 0 and pop.incremental_qaly_per_patient > 0


def test_the_two_ratios_agreeing_is_vacuous():
    """MUTATION TEST FOR A RETRACTED ARGUMENT.

    This engine once claimed the ~3.9x gap against POPular Genetics was
    PROVED to be a denominator difference, because the ratio was the same
    on the QALY axis and the cost axis, and a coincidence that good across
    two independent dimensions had to be a denominator rather than an
    error. The two axes are not independent:

        dQALY =            qaly x p_adr x rrr
        dCost = test_cost - adr_cost x p_adr x rrr

    Both are driven by the same p_adr x rrr product and only the small
    test_cost term stops them being exactly proportional. So the old
    assertion `abs(qaly_ratio - cost_ratio) < 0.5` holds for EVERY value
    of rrr in the plausible range -- it could not fail, and a test that
    cannot fail is not evidence. This test plants that defect and proves
    it is undetectable, which is why the original assertion was deleted.
    """
    from econ.usual_care_comparator import comparator_for
    pop = comparator_for("popular_genetics")
    # THE SPEC THE RETRACTED ASSERTION RAN ON. On the inputs read from
    # sources since 2026-10-14 the test cost is no longer small beside the
    # averted cost, the two ratios separate, and the old assertion would fail
    # for some rrr -- which changes nothing about the retracted claim: the
    # magnitude gap is still unexplained.
    base = dict(PGX_ECONOMICS["CYP2C19"], p_adr=0.20, adr_cost=30_000,
                qaly_gain=0.35)

    spread = []
    for rrr in (0.20, 0.35, 0.50, 0.65, 0.80, 0.95):
        m = build(gene="CYP2C19", drug=base["drug"], spec=base,
                  scenario_rrr=rrr)
        spread.append(abs(m.incremental_qalys / pop.incremental_qaly_per_patient
                          - m.incremental_cost / pop.incremental_cost_per_patient))

    assert max(spread) < 0.5, (
        "the old assertion would now FAIL for some rrr, which would make it "
        "a real test again -- re-examine before restoring it")


def test_no_module_claims_the_gap_is_explained():
    """The magnitude gap is UNEXPLAINED and must be labeled that way.

    Fails if a future edit reintroduces the implied-carrier-frequency
    inference as an established fact anywhere in the economics package.
    """
    import pathlib
    from tools.dev.econ_sources import econ_module_files
    offenders = []
    for f in econ_module_files():
        low = f.read_text().lower()
        if "implied carrier frequency" in low and "retracted" not in low:
            offenders.append(f.name)
    assert not offenders, (
        f"{offenders} assert an implied carrier frequency explains the "
        "POPular Genetics gap; that inference was never proved")


def test_the_denominator_travels_with_the_number():
    """Without it a reader comparing against published per-patient
    economics concludes the engine is four times too high."""
    spec = PGX_ECONOMICS["CYP2C19"]
    d = build(gene="CYP2C19", drug=spec["drug"], spec=spec,
              scenario_rrr=spec["rrr"]).as_dict()
    assert "carrier" in d["denominator"]
