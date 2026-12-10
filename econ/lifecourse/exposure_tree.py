# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pharmacogenomic option value without assumed exposure.

A metabolizer phenotype has value only when a drug it changes is prescribed.
For a person on no relevant drug, the CURRENT realized value is nothing, and
the FUTURE value is an option over exposures that may never happen. This
module refuses the two shortcuts that inflate it:

  * it does not assume an exposure that is not documented;
  * it does not add exposure probabilities across drugs. The chance of at
    least one exposure is reported as its Frechet bounds -- no less than the
    largest single probability, no more than their sum (capped at 1) -- and
    an independence figure is shown only as a labeled assumption.

A money value is produced only when every actionable drug in scope has a
sourced exposure probability, outcome evidence that genotype-guided
prescribing changes outcomes, and a sourced value per exposure.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

ACTIONS = ("avoid", "dose_change", "monitor", "no_change", "not_applicable")
OUTCOME_EVIDENCE = ("measured", "null", "none")


@dataclass(frozen=True)
class DrugOption:
    drug: str
    gene: str
    phenotype: str
    action: str
    guideline: str
    strength: str
    applies_from_age: float = 0.0
    window: tuple[float, float] | None = None
    p_exposure: float | None = None
    exposure_source: str = ""
    outcome_evidence: str = "none"
    value_per_exposure: float | None = None
    note: str = ""

    def __post_init__(self):
        if self.action not in ACTIONS:
            raise ValueError(f"{self.drug}: action must be one of {ACTIONS}")
        if self.outcome_evidence not in OUTCOME_EVIDENCE:
            raise ValueError(f"{self.drug}: outcome_evidence must be one of {OUTCOME_EVIDENCE}")
        if self.p_exposure is not None and not (0.0 <= self.p_exposure <= 1.0):
            raise ValueError(f"{self.drug}: p_exposure must be a probability")

    @property
    def actionable(self) -> bool:
        return self.action in ("avoid", "dose_change", "monitor")


def summarize(options: list[DrugOption], *, current_age: float,
              documented_current_drugs: tuple[str, ...] = ()) -> dict:
    act = [o for o in options if o.actionable]
    current = {d.strip().lower() for d in documented_current_drugs}
    realized = [o.drug for o in act if o.drug.lower() in current
                and current_age >= o.applies_from_age]
    blocked_now = [o.drug for o in act if current_age < o.applies_from_age]
    probs = [o.p_exposure for o in act if o.p_exposure is not None]
    unknown = [o.drug for o in act if o.p_exposure is None]
    bounds = None
    indep = None
    if probs:
        bounds = (max(probs), min(1.0, sum(probs)))
        indep = 1.0 - math.prod(1.0 - p for p in probs)
    money = None
    money_reason = ""
    if not act:
        money_reason = "no actionable drug for this phenotype"
    elif unknown:
        money_reason = ("exposure probability not sourced for: " + ", ".join(unknown))
    elif any(o.outcome_evidence != "measured" for o in act):
        missing = [o.drug for o in act if o.outcome_evidence != "measured"]
        money_reason = ("no measured outcome effect of genotype-guided prescribing for: "
                        + ", ".join(missing))
    elif any(o.value_per_exposure is None for o in act):
        money_reason = "no sourced value per exposure"
    else:
        money = sum(o.p_exposure * o.value_per_exposure for o in act)
        money_reason = ("sum over drugs of P(exposure) x value: an UPPER BOUND when "
                        "exposures overlap")
    return {"current_realized": realized,
            "current_realized_value_note": (
                "none: no documented current exposure to an actionable drug"
                if not realized else "documented exposure: " + ", ".join(realized)),
            "actionable_drugs": [o.drug for o in act],
            "not_actionable_drugs": [o.drug for o in options if not o.actionable],
            "restricted_at_current_age": blocked_now,
            "p_any_exposure_bounds": bounds,
            "p_any_exposure_if_independent": indep,
            "independence_is_an_assumption": True,
            "drugs_without_exposure_probability": unknown,
            "option_value": money, "option_value_reason": money_reason,
            "status": ("OPTION_VALUE_ONLY" if money is not None
                       else "CLINICALLY_RELEVANT_NOT_MONETIZED" if act
                       else "NO_CHANGE_IN_CARE")}
