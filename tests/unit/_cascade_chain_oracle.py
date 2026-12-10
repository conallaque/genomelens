# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Brute-force expected value for the cascade chain.

Imports nothing from ``econ``. The chain under test is a product of
probabilities, and a product is exactly the kind of thing that agrees with
itself when the oracle shares its code -- so this one enumerates the underlying
family outcomes instead and lets linearity of expectation do the work.

For a family of n first-degree relatives, each independently carries the variant
with probability ``p_carrier`` and, if a carrier, independently reaches an
actionable state with probability ``p_actionable``. Enumerating all 2^n carrier
patterns and every actionable count within each gives the expected number of
actionable relatives without ever forming the product n * p_carrier *
p_actionable -- which is the identity being checked.

Any extra multiplicand in the implementation (an uptake term applied on top of
an uptake-inclusive relatives count, say) shows up here as a constant-factor
mismatch.
"""

import itertools
from math import comb


def expected_actionable_relatives(n: int, p_carrier: float,
                                  p_actionable: float) -> float:
    """Enumerated, not multiplied out."""
    total = 0.0
    for pattern in itertools.product((0, 1), repeat=n):
        prob = 1.0
        for carries in pattern:
            prob *= p_carrier if carries else (1.0 - p_carrier)
        carriers = sum(pattern)
        for k in range(carriers + 1):
            total += (prob * comb(carriers, k) * (p_actionable ** k)
                      * ((1.0 - p_actionable) ** (carriers - k)) * k)
    return total


def cascade_expected_value(n: int, p_carrier: float, p_actionable: float,
                           value_per_relative: float, discount_rate: float,
                           years: float, uptake: float = 1.0) -> float:
    """Present value of the cascade arm, from the enumerated count."""
    df = 1.0 / ((1.0 + discount_rate) ** years)
    return (expected_actionable_relatives(n, p_carrier, p_actionable)
            * uptake * value_per_relative * df)
