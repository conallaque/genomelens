# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Closed-form EVPI for a two-action decision with one uniform parameter.

Deliberately imports nothing from ``econ``. If the oracle shared the estimator's
code it would agree with it by construction, which is the failure mode this file
exists to rule out -- the same separation asserted for the Strong 2015 oracle.

Setup: one uncertain parameter x ~ Uniform[a, b]; net benefit is linear in x, so
it sweeps L = NB(a) to H = NB(b); the choice is to act (NB) or not (0).

    EVPI = E[max(NB, 0)] - max(E[NB], 0)

E[NB] = (L + H) / 2. When L and H share a sign the clairvoyant never chooses
differently and EVPI is 0. When L < 0 < H, NB crosses zero at a fraction
t = -L / (H - L) along the range; above it NB rises linearly from 0 to H with
mean H/2, so

    E[max(NB, 0)] = (1 - t) * H / 2 = H**2 / (2 * (H - L))
"""


def evpi_two_action_uniform(nb_at_low: float, nb_at_high: float) -> float:
    """EVPI in closed form, from net benefit at each end of the interval."""
    lo, hi = sorted((float(nb_at_low), float(nb_at_high)))
    mean = 0.5 * (lo + hi)
    expected_max = 0.0 if hi <= 0.0 else (
        mean if lo >= 0.0 else hi * hi / (2.0 * (hi - lo)))
    return expected_max - max(mean, 0.0)
