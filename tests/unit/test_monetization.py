# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A gate that rejects nothing is not a gate."""

import pytest

from econ.monetization import (DEFAULT_WTP, Gate, audit, evaluate, monetized,
                               total_conditional_nmb)
from econ.parameters.currency import usd

# The threshold is read from the registry (2026 dollars), never typed. Each source's cost difference is restated from its
# own price year before it meets the threshold (review 2026-11-18, L2-06; they were netted as printed, 848.01 and 246.35).
WTP = DEFAULT_WTP
CLOPIDOGREL_NMB = WTP * 0.0027 + usd(527.0, 2020)         # VHA (2020 USD): 0.0027 QALY gained, cost difference -527
ABACAVIR_NMB = WTP * (110.0 / 36_700.0) - usd(110.0, 2006)  # Schackman (2006 USD): $110 at the published $36,700 per QALY


def test_two_pathways_clear_every_gate():
    a = audit()
    assert a["defensibly_monetized_pathways"] == 2
    assert set(a["monetized"]) == {"abacavir", "clopidogrel"}
    assert a["monetized"]["clopidogrel"] == round(CLOPIDOGREL_NMB, 2)
    assert a["total_conditional_nmb"] == pytest.approx(CLOPIDOGREL_NMB + ABACAVIR_NMB, abs=0.01)


def test_every_gate_rejects_at_least_one_real_pathway():
    """MUTATION-STYLE CHECK ON THE GATES THEMSELVES. A criterion that
    never fires is decoration. Three of the six fire on live pathways;
    the remaining three are structural and are asserted separately."""
    fired = {g for v in evaluate().values() for g in v.failed}
    assert Gate.COMPONENTS_PRESENT in fired
    assert Gate.RESULT_NOT_NULL in fired
    assert Gate.EFFECT_NOT_REFUTED in fired
    assert len(fired) >= 3


def test_a_null_result_is_not_booked_as_a_saving():
    """Its interval spans zero, so no difference was detected. Booking
    the point estimate would rewrite that as a measured saving."""
    v = evaluate()["thiopurines_azathioprine_6_mercaptopurine"]
    assert Gate.RESULT_NOT_NULL in v.failed
    assert v.conditional_nmb is None
    assert "no difference was detected" in v.reason


def test_an_analysis_without_utilities_cannot_form_a_net_benefit():
    v = evaluate()["allopurinol"]
    assert Gate.COMPONENTS_PRESENT in v.failed
    assert "inventing its denominator" in v.reason


def test_a_refuted_effect_cannot_be_monetised():
    for p in ("simvastatin_myopathy_avoidance", "tacrolimus_dosing"):
        v = evaluate()[p]
        assert Gate.EFFECT_NOT_REFUTED in v.failed
        assert v.conditional_nmb is None


def test_the_conservative_branch_is_taken_on_a_rounding_disagreement():
    """One analysis printed its health gain to one significant figure,
    so recomputing its ratio lands 9.2% from the published one. Both
    readings are defensible; the lower is booked."""
    v = evaluate()["abacavir"]
    assert v.is_monetized
    naive = DEFAULT_WTP * 0.0033 - usd(110.0, 2006)   # from rounded QALY
    assert v.conditional_nmb < naive
    assert v.conditional_nmb == pytest.approx(ABACAVIR_NMB, abs=0.01)
    assert "rounding" in v.reason


def test_the_sum_is_only_taken_across_independent_pathways():
    """Two different drugs, two different outcomes, so no prevented
    event is credited twice. This would not hold across the
    lipid-lowering cluster, where five findings claim one event."""
    mon = monetized()
    assert len({v.denominator for v in mon.values()}) == 1
    assert total_conditional_nmb() == sum(
        v.conditional_nmb for v in mon.values())


def test_conditional_is_booked_and_ex_ante_is_not():
    """Conditional value is defensible today. Weighting it into an
    expected value needs a lifetime exposure probability, and none
    exists for any of these drugs."""
    a = audit()
    assert a["ex_ante_available"] is False
    assert "no lifetime exposure probability" in a["ex_ante_blocker"]
    assert a["current_realized_nmb"] == 0.0
    assert a["realized_is_a_true_zero"] is True


def test_the_denominator_travels_with_the_booked_value():
    for v in monetized().values():
        assert v.denominator == "PER_PATIENT_TESTED"
        assert v.basis == "DIRECT_PUBLISHED_ECONOMIC_MODEL"


def test_a_ratio_alone_still_yields_a_signed_verdict():
    """TIER TWO. A published ICER cannot give a per-patient net benefit,
    which blocked several pathways. It can give a scale-free one: WTP
    minus the ratio, needing no components at all."""
    from econ.monetization import THRESHOLD_VERDICTS, threshold_verdicts
    v = THRESHOLD_VERDICTS["carbamazepine"]
    assert v.nmb_per_qaly_gained == 7192.0
    assert v.is_cost_effective
    assert len(threshold_verdicts()) == 2
    assert audit()["pathways_with_any_monetary_verdict"] == 4


def test_the_negative_verdict_is_kept_not_dropped():
    """A pathway that misses its threshold by $403,000 per QALY is a
    defensible economic conclusion, not a gap. Reporting only positive
    results is how a portfolio starts looking better than its evidence."""
    from econ.monetization import THRESHOLD_VERDICTS
    v = THRESHOLD_VERDICTS["familial_hypercholesterolemia"]
    assert v.nmb_per_qaly_gained < -400_000
    assert not v.is_cost_effective
    assert "MISSES BY A LARGE MARGIN" in v.caveat
    assert "may not survive repricing" in v.caveat


def test_the_two_tiers_cannot_be_summed():
    """A scale-free verdict is not a per-person figure, and the total
    must not silently absorb one."""
    from econ.monetization import THRESHOLD_VERDICTS
    assert all(not v.is_per_patient for v in THRESHOLD_VERDICTS.values())
    a = audit()
    assert a["total_conditional_nmb"] == pytest.approx(CLOPIDOGREL_NMB + ABACAVIR_NMB, abs=0.01)
    assert a["total_conditional_nmb"] < 7192.0  # tier two is excluded
