# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The integration weights, and a defect they contain.

Recorded as an executable finding rather than fixed in place: the
weights are pinned against an external replication repository and
reach rendered output, so changing them moves published numbers and is
a decision rather than a patch.
"""
from __future__ import annotations

import csv
import math

import pytest

from econ.engine import simpson_weights


def _survival(sex, x0, last):
    mx = {}
    with open("data/LifeTable_USA_Mx_2015.csv") as fh:
        for r in csv.DictReader(fh):
            mx[int(r["Age"])] = float(r[sex])
    s, out = 1.0, [1.0]
    for a in range(x0, last + 1):
        s *= math.exp(-mx[a])
        out.append(s)
    return out


def test_trapezoidal_weights_sum_to_the_interval_length():
    """The property any quadrature rule must have, stated for contrast."""
    n = 10
    trapz = [0.5] + [1.0] * (n - 1) + [0.5]
    assert sum(trapz) == pytest.approx(n)


def test_the_simpson_weights_do_not_sum_to_the_interval_length():
    """KNOWN DEFECT, quantified.

    Composite Simpson's 1/3 over n even intervals with h=1 requires
    weights 1/3, 4/3, 2/3, 4/3, ... , 4/3, 1/3, which sum to exactly n.
    The implemented vector begins 1/3, 2/3, 4/3 -- the interior weights
    are one position out of phase -- so it sums to n - 2/3 for every
    even n. A weight vector that does not sum to the interval length is
    not a quadrature rule for that interval.

    This test asserts the CURRENT behavior so that correcting it
    becomes a visible, deliberate change rather than a silent one.
    """
    for n in (10, 20, 60):
        w = simpson_weights(n)
        assert sum(w) == pytest.approx(n - 2.0 / 3.0), n
        assert sum(w) != pytest.approx(n)
    assert simpson_weights(10)[1] == pytest.approx(2.0 / 3.0)
    correct_second_weight = 4.0 / 3.0
    assert simpson_weights(10)[1] != pytest.approx(correct_second_weight)


@pytest.mark.parametrize("sex", ["Male", "Female"])
@pytest.mark.parametrize("age", [40, 60, 80])
def test_the_defect_costs_about_a_third_of_a_year_of_absolute_life(sex, age):
    """Near-constant across start age and sex, which is the signature of
    a boundary-weight error rather than an accumulating one."""
    v = _survival(sex, age, 99)
    trapz = sum(0.5 * (v[i] + v[i + 1]) for i in range(len(v) - 1))
    simp = sum(x * w for x, w in zip(v, simpson_weights(len(v) - 1)))
    assert simp < trapz
    assert (trapz - simp) == pytest.approx(0.34, abs=0.02)


@pytest.mark.parametrize("age", [40, 60, 80])
def test_the_defect_largely_cancels_in_a_difference(age):
    """Why this is a reporting problem rather than a ranking problem:
    both arms carry the same weights, so a between-arm difference keeps
    most of its accuracy even while each arm's level is understated."""
    mx = {}
    with open("data/LifeTable_USA_Mx_2015.csv") as fh:
        for r in csv.DictReader(fh):
            mx[int(r["Age"])] = float(r["Male"])

    def curve(scale):
        s, out = 1.0, [1.0]
        for a in range(age, 100):
            s *= math.exp(-mx[a] * scale)
            out.append(s)
        return out

    base, better = curve(1.0), curve(0.9)
    w = simpson_weights(len(base) - 1)

    def trapz(v):
        return sum(0.5 * (v[i] + v[i + 1]) for i in range(len(v) - 1))

    def simp(v):
        return sum(x * wi for x, wi in zip(v, w))

    d_t = trapz(better) - trapz(base)
    d_s = simp(better) - simp(base)
    assert abs((d_s - d_t) / d_t) < 0.02, (
        "the integration defect must stay under 2% of the delta, which is "
        "why it degrades absolute life-expectancy reporting far more than it "
        "degrades an incremental comparison")
