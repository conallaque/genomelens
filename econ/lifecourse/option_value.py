# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Value deferred to the age at which an action becomes possible.

A finding can be important and still have no use yet: adult cancer
surveillance cannot start in infancy. Its value to the person today is an
OPTION -- the value at the age the action begins, multiplied by the chance
the information is still held and acted on then, and by the chance it would
NOT have been learned some other way by that age, discounted back. It is
never a current value, never realized savings, and it accrues to no payer
before the activation age.
"""
from __future__ import annotations

import math

STATUS_OPTION_VALUE_ONLY = "OPTION_VALUE_ONLY"


def _prob(name: str, p: float) -> float:
    p = float(p)
    if not (0.0 <= p <= 1.0) or not math.isfinite(p):
        raise ValueError(f"{name} must be a probability, got {p}")
    return p


def deferred_option_value(*, value_at_activation: float, activation_age: float,
                          current_age: float, rate: float,
                          p_information_retained: float,
                          p_acted_on: float,
                          p_identified_otherwise: float) -> dict:
    """Present value now of an action available from `activation_age`.

    `value_at_activation`: the net monetary benefit of having the result at
    the activation age, against learning it later or never, valued AT that
    age (already discounted within its own horizon to that age).
    `p_identified_otherwise`: the chance the person would have learned the
    result anyway by the activation age (cascade from a relative, adult
    screening); the result adds value only in the remaining share."""
    if activation_age < current_age:
        raise ValueError("the action age has already passed: this is not an option")
    if not math.isfinite(value_at_activation):
        raise ValueError("value at activation is not finite")
    pr = _prob("p_information_retained", p_information_retained)
    pa = _prob("p_acted_on", p_acted_on)
    po = _prob("p_identified_otherwise", p_identified_otherwise)
    years = float(activation_age) - float(current_age)
    df = (1.0 + rate) ** -years
    share = pr * pa * (1.0 - po)
    return {"status": STATUS_OPTION_VALUE_ONLY,
            "value_now": value_at_activation * share * df,
            "value_at_activation": value_at_activation,
            "years_until_activation": years,
            "discount_factor": df,
            "share_attributable": share,
            "components": {"p_information_retained": pr, "p_acted_on": pa,
                           "p_identified_otherwise": po},
            "realized_before_activation": 0.0}
