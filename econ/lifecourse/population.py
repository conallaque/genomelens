# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""From the value of one identified case to the value of a screening program.

A handful of selected cases with known findings cannot establish that
screening a population is worthwhile: the program's value depends on how
often an actionable finding occurs in the people screened, how many accept
testing, what it costs to test everyone (most of whom have no actionable
finding), and the follow-up burden of uncertain and false results. This
module is the bridge, and it FAILS CLOSED: a per-case value is never
multiplied by a population size unless the eligible population, the uptake,
the actionable yield and the per-case value are all supplied.

    program value = found x value per actionable finding
                      - tested x (test cost + per-person implementation)
                      - found x follow-up cost
                      - tested x VUS rate x VUS work-up cost
                      - tested x false-positive rate x false-positive cost
                      - fixed implementation cost
    found  = tested x actionable yield x analytic sensitivity
    tested = eligible population x uptake

Budget impact is reported by year from per-identified cost and saving
profiles, undiscounted, as ISPOR budget-impact practice does; it is a
different question from cost-effectiveness and is never merged with it.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


class PopulationScalingError(ValueError):
    """A required population input is missing: program value is refused."""


@dataclass(frozen=True)
class ProgramInputs:
    eligible_population: int | None = None
    uptake: float | None = None
    test_cost: float | None = None
    actionable_yield: float | None = None
    value_per_actionable: float | None = None
    analytic_sensitivity: float = 1.0
    followup_cost_per_actionable: float = 0.0
    vus_rate: float = 0.0
    vus_cost: float = 0.0
    false_positive_rate: float = 0.0
    false_positive_cost: float = 0.0
    implementation_fixed: float = 0.0
    implementation_per_tested: float = 0.0

    def __post_init__(self):
        for name in ("uptake", "actionable_yield", "analytic_sensitivity",
                     "vus_rate", "false_positive_rate"):
            v = getattr(self, name)
            if v is not None and not (0.0 <= v <= 1.0):
                raise ValueError(f"{name} must be a probability, got {v}")
        for name in ("test_cost", "followup_cost_per_actionable", "vus_cost",
                     "false_positive_cost", "implementation_fixed",
                     "implementation_per_tested"):
            v = getattr(self, name)
            if v is not None and (v < 0 or not math.isfinite(v)):
                raise ValueError(f"{name} must be a non-negative cost")
        if self.eligible_population is not None and self.eligible_population < 0:
            raise ValueError("eligible population must be non-negative")


REQUIRED = ("eligible_population", "uptake", "actionable_yield",
            "value_per_actionable", "test_cost")


def _require(inp: ProgramInputs, names=REQUIRED):
    missing = [n for n in names if getattr(inp, n) is None]
    if missing:
        raise PopulationScalingError(
            "program value refused: missing " + ", ".join(missing) +
            ". A per-case value is not multiplied by a population without "
            "the eligible population, uptake, actionable yield, per-case "
            "value and test cost.")


def program_value(inp: ProgramInputs) -> dict:
    _require(inp)
    tested = inp.eligible_population * inp.uptake
    found = tested * inp.actionable_yield * inp.analytic_sensitivity
    benefit = found * inp.value_per_actionable
    costs = {
        "testing": tested * inp.test_cost,
        "implementation_per_tested": tested * inp.implementation_per_tested,
        "implementation_fixed": inp.implementation_fixed,
        "follow_up_of_actionable": found * inp.followup_cost_per_actionable,
        "vus_workup": tested * inp.vus_rate * inp.vus_cost,
        "false_positive_workup": tested * inp.false_positive_rate * inp.false_positive_cost,
    }
    total_cost = sum(costs.values())
    net = benefit - total_cost
    return {"tested": tested, "actionable_found": found,
            "benefit_from_found_cases": benefit, "costs": costs,
            "total_cost": total_cost, "net_value": net,
            "net_value_per_tested": net / tested if tested else None,
            "number_needed_to_screen": (1.0 / (inp.actionable_yield * inp.analytic_sensitivity)
                                        if inp.actionable_yield and inp.analytic_sensitivity
                                        else None)}


def max_justifiable_test_price(inp: ProgramInputs) -> dict:
    """The per-person test price at which net program value is zero, given
    every other input: a MODEL-DERIVED BREAK-EVEN, not pricing advice."""
    _require(inp, ("eligible_population", "uptake", "actionable_yield",
                   "value_per_actionable"))
    zero_price = program_value(ProgramInputs(**{**inp.__dict__, "test_cost": 0.0}))
    tested = zero_price["tested"]
    price = zero_price["net_value"] / tested if tested else None
    return {"break_even_test_price": price,
            "label": "MODEL-DERIVED BREAK-EVEN VALUE, NOT PRODUCT PRICING ADVICE"}


def min_actionable_yield(inp: ProgramInputs) -> dict:
    """The actionable yield at which net program value is zero."""
    _require(inp, ("eligible_population", "uptake", "value_per_actionable", "test_cost"))
    per_found = (inp.value_per_actionable - inp.followup_cost_per_actionable) \
        * inp.analytic_sensitivity
    per_tested_cost = (inp.test_cost + inp.implementation_per_tested
                       + inp.vus_rate * inp.vus_cost
                       + inp.false_positive_rate * inp.false_positive_cost)
    tested = inp.eligible_population * inp.uptake
    fixed_per_tested = inp.implementation_fixed / tested if tested else math.inf
    if per_found <= 0:
        return {"break_even_yield": None,
                "reason": "each found case is worth no more than its follow-up: no yield breaks even"}
    y = (per_tested_cost + fixed_per_tested) / per_found
    return {"break_even_yield": y if y <= 1.0 else None,
            "reason": "" if y <= 1.0 else "break-even yield exceeds 1: not attainable"}


def budget_impact(inp: ProgramInputs, *, cost_profile_per_found: list[float],
                  saving_profile_per_found: list[float], years: int = 5,
                  plan_members: int | None = None) -> dict:
    """Undiscounted net budget impact by year for a single cohort tested in
    year 1: testing and implementation in year 1; per-found follow-up and
    management costs and savings by the supplied yearly profiles."""
    _require(inp, ("eligible_population", "uptake", "actionable_yield", "test_cost"))
    tested = inp.eligible_population * inp.uptake
    found = tested * inp.actionable_yield * inp.analytic_sensitivity
    rows, cum = [], 0.0
    for y in range(1, years + 1):
        spend = 0.0
        if y == 1:
            spend += (tested * (inp.test_cost + inp.implementation_per_tested)
                      + inp.implementation_fixed
                      + found * inp.followup_cost_per_actionable
                      + tested * inp.vus_rate * inp.vus_cost
                      + tested * inp.false_positive_rate * inp.false_positive_cost)
        c = cost_profile_per_found[y - 1] if y - 1 < len(cost_profile_per_found) else 0.0
        s = saving_profile_per_found[y - 1] if y - 1 < len(saving_profile_per_found) else 0.0
        spend += found * (c - s)
        cum += spend
        row = {"year": y, "net_budget_impact": spend, "cumulative": cum}
        if plan_members:
            row["pmpm"] = spend / plan_members / 12.0
        rows.append(row)
    return {"tested": tested, "found": found, "by_year": rows,
            "discounted": False,
            "note": "budget impact (affordability), not cost-effectiveness"}
