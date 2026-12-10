# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Value statuses, kinds of zero, and how precisely to display a number.

Three rules this module exists to enforce:
  1. A dollar figure is shown only under a status that permits one. A status
     that says the evidence does not support a value renders as words, never
     as "$0".
  2. Zeros are not interchangeable. A modeled zero, "no change in care",
     "not established", "not applicable", missing data, "not modeled" and a
     value that rounds to zero mean different things and are labeled.
  3. Precision follows uncertainty: a figure whose plausible range spans
     tens of thousands of dollars is not printed to the dollar.
"""
from __future__ import annotations

import math
from enum import Enum


class ValueStatus(str, Enum):
    EVIDENCE_SUPPORTED = "EVIDENCE_SUPPORTED"
    CONDITIONAL = "CONDITIONAL"
    RESEARCH_SCENARIO = "RESEARCH_SCENARIO"
    OPTION_VALUE_ONLY = "OPTION_VALUE_ONLY"
    CLINICALLY_RELEVANT_NOT_MONETIZED = "CLINICALLY_RELEVANT_NOT_MONETIZED"
    INSUFFICIENT_EVIDENCE = "INSUFFICIENT_EVIDENCE"
    NO_CHANGE_IN_CARE = "NO_CHANGE_IN_CARE"
    NOT_APPLICABLE = "NOT_APPLICABLE"
    TECHNICALLY_UNRESOLVED = "TECHNICALLY_UNRESOLVED"


#: Statuses under which a money figure may be displayed (each with its label).
MONEY_ALLOWED = {
    ValueStatus.EVIDENCE_SUPPORTED: "evidence-supported",
    ValueStatus.CONDITIONAL: "conditional",
    ValueStatus.RESEARCH_SCENARIO: "research scenario",
    ValueStatus.OPTION_VALUE_ONLY: "option value (not realized)",
}

STATUS_WORDS = {
    ValueStatus.CLINICALLY_RELEVANT_NOT_MONETIZED: "clinically relevant; not monetized",
    ValueStatus.INSUFFICIENT_EVIDENCE: "value not established (insufficient evidence)",
    ValueStatus.NO_CHANGE_IN_CARE: "no change in care",
    ValueStatus.NOT_APPLICABLE: "not applicable",
    ValueStatus.TECHNICALLY_UNRESOLVED: "technically unresolved",
}


class ZeroKind(str, Enum):
    TRUE_MODELED_ZERO = "TRUE_MODELED_ZERO"
    NO_CHANGE_IN_CARE = "NO_CHANGE_IN_CARE"
    INSUFFICIENT_EVIDENCE = "INSUFFICIENT_EVIDENCE"
    NOT_APPLICABLE = "NOT_APPLICABLE"
    MISSING_DATA = "MISSING_DATA"
    NOT_MODELED = "NOT_MODELED"
    ROUNDING_TO_ZERO = "ROUNDING_TO_ZERO"


ZERO_WORDS = {
    ZeroKind.TRUE_MODELED_ZERO: "$0 (modeled: no incremental effect under the stated comparator)",
    ZeroKind.NO_CHANGE_IN_CARE: "no change in care",
    ZeroKind.INSUFFICIENT_EVIDENCE: "not established",
    ZeroKind.NOT_APPLICABLE: "not applicable",
    ZeroKind.MISSING_DATA: "not computed (input missing)",
    ZeroKind.NOT_MODELED: "not modeled",
    ZeroKind.ROUNDING_TO_ZERO: "less than the display precision",
}


def display_step(value: float, low: float | None, high: float | None) -> int:
    """Rounding step from the width of the plausible range relative to the
    value: >= 50% (or a range spanning zero) -> thousands; 10-50% ->
    hundreds; < 10% -> tens; no range -> thousands (unknown precision is
    not precision)."""
    if low is None or high is None:
        return 1000
    width = abs(high - low)
    if low <= 0 <= high:
        return 1000
    rel = width / max(abs(value), 1e-9)
    if rel >= 0.5:
        return 1000
    if rel >= 0.1:
        return 100
    return 10


def fmt_money(value: float, *, low: float | None = None, high: float | None = None,
              step: int | None = None) -> str:
    if value is None or not math.isfinite(value):
        raise ValueError("not a displayable number")
    s = step or display_step(value, low, high)
    r = int(round(value / s) * s)
    if r == 0 and value != 0:
        return f"less than ${s:,} in magnitude"
    sign = "-" if r < 0 else ""
    return f"{sign}${abs(r):,}"


def render_value(value: float | None, status: ValueStatus, *,
                 zero_kind: ZeroKind | None = None, low: float | None = None,
                 high: float | None = None) -> str:
    """The text a report shows for a value under a status."""
    status = ValueStatus(status)
    if status not in MONEY_ALLOWED:
        return STATUS_WORDS[status]
    if value is None:
        return ZERO_WORDS[zero_kind or ZeroKind.MISSING_DATA]
    if value == 0:
        if zero_kind is None:
            raise ValueError("a displayed zero must say what kind of zero it is")
        return ZERO_WORDS[zero_kind]
    return f"{fmt_money(value, low=low, high=high)} ({MONEY_ALLOWED[status]})"
