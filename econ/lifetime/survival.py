# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Survival, and life-years derived from survival alone.

THE ONE RULE THIS MODULE ENFORCES STRUCTURALLY: nothing here can see a
utility, a cost, or a willingness-to-pay threshold. Not by convention
-- the functions do not accept them. Added life-years are a property
of mortality, and the only way to guarantee that an economic
assumption cannot manufacture survival is for the survival code to be
unable to reach one.

This is why the file imports no cost or utility module, and why
`delta_life_years` takes two survival curves rather than two model
results. A model result carries money; a survival curve cannot.

DISCOUNTED AND UNDISCOUNTED ARE BOTH RETURNED, never one overwriting
the other. The existing engine reports discounted life-years under the
plain name `life_years`, so 31.4 undiscounted years at age 50 surface
as 19.4 -- a correct number under a stated convention, but one that
reads as a biological quantity while being a financial one. Survival
is a fact about a person; discounting is a claim about how a decision
maker weighs their future. Reporting only the second is how a
life-year stops meaning a year.
"""
from __future__ import annotations

from dataclasses import dataclass

from econ.lifetime.integration import (CycleCorrection, TailTreatment,
                                       integrate, weights)
from econ.lifetime.mortality import qx_for_age, qx_table


@dataclass(frozen=True)
class SurvivalCurve:
    """Probability of being alive at the start of each modeled year."""

    start_age: int
    sex: str
    #: ``s[0] == 1.0`` at ``start_age``; one entry per modeled year.
    values: tuple[float, ...]
    terminal_age: int

    def __post_init__(self) -> None:
        if not self.values or self.values[0] != 1.0:
            raise ValueError("a survival curve must begin at exactly 1.0")
        prev = 1.0
        for i, v in enumerate(self.values):
            if not 0.0 <= v <= 1.0:
                raise ValueError(f"survival outside [0,1] at index {i}: {v}")
            if v > prev + 1e-12:
                raise ValueError(
                    f"survival rose at index {i} ({prev} -> {v}). Death is "
                    f"absorbing; a curve that recovers is a resurrection.")
            prev = v

    @property
    def n_years(self) -> int:
        return len(self.values)


def survival_curve(start_age: int, sex: str,
                   terminal_age: int | None = None) -> SurvivalCurve:
    """S(0)=1; S(t+1) = S(t) x (1 - q_{age+t}).

    Runs to the end of the table by default rather than to a rounder
    horizon, because truncating survival silently discards life-years
    that the data can account for.
    """
    tbl = qx_table(sex)
    last = max(tbl) if terminal_age is None else int(terminal_age)
    if last < start_age:
        raise ValueError(
            f"terminal age {last} precedes start age {start_age}")
    s = 1.0
    vals = [1.0]
    # RANGE ENDS AT `last`, NOT `last + 1`. It used to run one age
    # further, so `values[-1]` was S(last+1) while the dataclass
    # recorded terminal_age=last -- the final index did not mean what
    # the field said. The tail term then multiplied the publisher's
    # e_x at `last` by the survivors at `last + 1`, on top of an
    # integral that had already consumed L_last. Small (-0.0007 years
    # scaled by l_last) and unambiguously wrong: the correct closure is
    # sum(L_a for a in [x, last)) + l_last * e_last.
    for age in range(start_age, last):
        s *= (1.0 - qx_for_age(age, sex))
        vals.append(s)
    return SurvivalCurve(start_age=start_age, sex=sex,
                         values=tuple(vals), terminal_age=last)


def life_years(curve: SurvivalCurve, discount_rate: float = 0.0,
               terminal_ex: float | None = None,
               rule: CycleCorrection = CycleCorrection.TRAPEZOIDAL_LIFE_TABLE) -> float:
    """Expected years alive, integrating the survival curve.

    The default convention is the life-table L_x under deaths
    distributed uniformly across each year of age -- the trapezoid --
    which reproduces the source's own published life expectancy to
    to within 0.005 years across every row of the vendored table that has an interval to integrate -- 236 of its 240, the remainder being the terminal age itself, whose e_x is the closure term alone. It is
    not an approximation being tolerated; it is the convention the
    published column was computed with.

    `rule` is exposed so the alternatives can be cross-checked, not so
    a caller can pick one casually: the legacy transcription sits 0.32
    years from the published answer and a phase-correct Simpson's rule
    still sits 0.016 away, because Simpson's integrates a smooth
    analytic function and a life table is not one.

    `terminal_ex` closes the open-ended final interval with the
    source's own life expectancy at the terminal age. Omitting it
    truncates, which understates by a measured 0.0433 years at age 119
    and less below; it is a separate argument rather than a default so
    the choice is visible at the call site.
    """
    if discount_rate < 0:
        raise ValueError(f"negative discount rate: {discount_rate}")
    if terminal_ex is not None and terminal_ex < 0:
        raise ValueError(f"negative terminal life expectancy: {terminal_ex}")
    if not discount_rate:
        total = integrate(list(curve.values), rule)
    else:
        # THE RULE APPLIES HERE TOO. This branch used to hard-code the
        # trapezoid and ignore `rule` entirely, which was worse than a
        # dead argument: a caller asking for a legacy rule got legacy
        # weights in `delta_undiscounted` and the trapezoid in
        # `delta_discounted`, inside one frozen result carrying one
        # `cycle_correction` label. The label was then true of one field
        # and false of the other, which defeats the point of recording
        # it at all.
        #
        # Discounting cannot be factored out of the sum, so the weights
        # are applied per cycle. Mid-year timing is the correct pairing
        # with trapezoidal exposure: 0.5*(v_t + v_{t+1}) is the
        # person-years lived in [t, t+1) and the midpoint is where they
        # occur. Convergence to the undiscounted value as the rate goes
        # to zero is first order and tested.
        # Quadrature of the DISCOUNTED INTEGRAND rather than a
        # discount factor applied to an undiscounted total. The
        # quantity wanted is the integral of S(t)*(1+r)^-t, so the
        # discount belongs inside the integrand where the rule can
        # weight it. This form is general across rules and reduces
        # EXACTLY to the validated undiscounted result at r = 0, which
        # a separately-cased midpoint formula would not.
        g = [v / ((1.0 + discount_rate) ** t)
             for t, v in enumerate(curve.values)]
        total = integrate(g, rule)
    if terminal_ex is not None:
        tail = curve.values[-1] * terminal_ex
        if discount_rate:
            n = len(curve.values) - 1
            tail /= (1.0 + discount_rate) ** n
        total += tail
    return total


def delta_life_years(informed: SurvivalCurve, usual_care: SurvivalCurve,
                     discount_rate: float = 0.0,
                     rule: CycleCorrection = CycleCorrection.TRAPEZOIDAL_LIFE_TABLE
                     ) -> float:
    """The integral of the difference between two survival curves.

    Takes CURVES, not model results, so there is no argument through
    which a cost or a utility could enter. Identical mortality gives
    exactly 0.0 -- a numeric zero this function is entitled to state,
    unlike the case where no mortality effect was ever estimated,
    which belongs to `MortalityEffectState` and is not zero.
    """
    if informed.sex != usual_care.sex:
        raise ValueError(
            f"comparing curves for different sexes ({informed.sex} vs "
            f"{usual_care.sex}): that is not an intervention effect")
    if informed.start_age != usual_care.start_age:
        raise ValueError(
            f"comparing curves from different start ages "
            f"({informed.start_age} vs {usual_care.start_age})")
    if informed.terminal_age != usual_care.terminal_age:
        # Identical mortality over different horizons returned a
        # non-zero "effect" of 0.0134 years -- a pure artifact of the
        # truncation point, indistinguishable from a real benefit.
        raise ValueError(
            f"comparing curves with different terminal ages "
            f"({informed.terminal_age} vs {usual_care.terminal_age}): the "
            f"difference would include the truncation gap, not only the "
            f"intervention")
    return (life_years(informed, discount_rate, rule=rule)
            - life_years(usual_care, discount_rate, rule=rule))


def tail_treatment(terminal_ex: float | None) -> TailTreatment:
    """Which open-interval convention a life-year figure used.

    Exposed as a function rather than inferred downstream, because the
    difference between the two is a borrowed published value and that
    must never be invisible on a result.
    """
    return (TailTreatment.TAIL_CLOSED_USING_PUBLISHED_EX
            if terminal_ex is not None
            else TailTreatment.OPEN_INTERVAL_APPROXIMATION)
