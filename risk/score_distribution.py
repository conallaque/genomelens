# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The exact distribution of a weighted-dosage score under a panel's own model, and where a score falls in it. 2026-11-25 (ledger E-103; measured by Lane A, A28).

THE MODEL is the one `risk.prs` has always assumed for its z-score: each variant's effect-allele dose is Binomial(2, af) (Hardy-Weinberg, allele frequencies of the European
reference), the variants are independent, and the score is the sum of weight x dose (the weight is the log odds ratio). Nothing here is fitted to data and no genotype is read.

WHY NOT THE NORMAL CURVE. The z-score divides the score's distance from its mean by its standard deviation, which is exact for the first two moments, and the old percentile then read
that z off a normal curve. A sum of many small effects is close to normal; a score led by one rare large effect (APOE epsilon 4 in Alzheimer's disease, CHEK2 I157T in breast cancer, PITX2
in atrial fibrillation) is skewed, and the curve puts too many people in the top 5%. Measured on the 2,504 public 1000 Genomes genomes, 8.3% of Europeans fell in the breast panel's "top 5%",
9.7% in Alzheimer's and 8.9% in atrial fibrillation's; under THIS distribution six of the seven panels fill the European top fifth and top 5% within sampling error. The fix is a percentile,
not a new score: the score and its z do not change.

THE PERCENTILE of a score s is the share of the model population below s plus half the share equal to s (the middle of its step). A score takes few distinct values on a small panel
(atrial fibrillation's three variants give 27), and everyone who ties shares one step, so the middle of the step is the rank that treats them alike; the two ends of the step would put
the same genotype at two different percentiles.

HOW. The distribution is built by convolving one variant at a time on a grid of `GRID` log-odds units (a dose x weight is rounded to the grid; the person's own score is rounded the same way,
so a score always sits in its own step). The result is exact up to that rounding, which is far below anything a panel's weights (given to three decimals) can resolve.
"""
from __future__ import annotations

import functools
import math
from collections.abc import Sequence

import numpy as np

GRID = 1e-4                  # log-odds units: a variant's dose x weight is rounded to a multiple of this
DOSES = (0, 1, 2)

Effects = Sequence[tuple[float, float]]            # one (weight, effect-allele frequency) per variant


def _clean(effects: Effects) -> tuple[tuple[float, float], ...]:
    out = []
    for beta, af in effects:
        beta, af = float(beta), float(af)
        if not math.isfinite(beta) or not 0.0 <= af <= 1.0:
            raise ValueError(f"a score needs a finite weight and a frequency from 0 to 1, not ({beta}, {af})")
        out.append((beta, af))
    return tuple(out)


@functools.lru_cache(maxsize=128)
def _distribution(effects: tuple[tuple[float, float], ...]) -> tuple[np.ndarray, tuple[tuple[int, int, int], ...]]:
    """(the cumulative probability of each grid score, and each variant's grid shift for a dose of 0, 1 and 2).

    Every variant's shifts are moved so its lowest is zero, which keeps all indexes non-negative; the person's index is built from the same shifts, so the two always agree."""
    shifts = []
    for beta, _ in effects:
        raw = [round(d * beta / GRID) for d in DOSES]
        low = min(raw)
        shifts.append((raw[0] - low, raw[1] - low, raw[2] - low))
    width = sum(max(s) for s in shifts) + 1
    probs = np.zeros(width)
    probs[0] = 1.0
    reach = 0                                       # the highest index that holds any probability so far
    for (_, af), sh in zip(effects, shifts, strict=True):
        q = ((1.0 - af) ** 2, 2.0 * af * (1.0 - af), af ** 2)
        new = np.zeros(width)
        for qd, s in zip(q, sh, strict=True):
            if qd:
                new[s:s + reach + 1] += qd * probs[:reach + 1]
        reach += max(sh)
        probs = new
    cum = np.cumsum(probs)
    cum.setflags(write=False)
    return cum, tuple(shifts)


def score_probabilities(effects: Effects) -> np.ndarray:
    """The probability of each grid score under the model, lowest score first (index 0); the probabilities add to 1. Used to check the percentile and to measure a panel's calibration."""
    cum, _ = _distribution(_clean(effects))
    return np.diff(cum, prepend=0.0)


def exact_percentile(effects: Effects, doses: Sequence[int]) -> float:
    """The percentile (0 to 100) of the score `sum(weight x dose)` in the model's distribution, by the middle of its step.

    `effects` lists (weight, effect-allele frequency) for exactly the variants that were scored and `doses` the person's effect-allele dose (0, 1 or 2) at each, in the same order. A variant that
    could not be read is left out of BOTH, as the z-score leaves it out, so the percentile is the person's place among people scored on the same variants."""
    eff = _clean(effects)
    if len(doses) != len(eff):
        raise ValueError(f"{len(eff)} variants but {len(doses)} doses")
    if any(d not in DOSES for d in doses):
        raise ValueError(f"a dose is 0, 1 or 2 copies of the effect allele, not {list(doses)}")
    cum, shifts = _distribution(eff)
    idx = sum(sh[int(d)] for sh, d in zip(shifts, doses, strict=True))
    below = float(cum[idx - 1]) if idx > 0 else 0.0
    return min(100.0, max(0.0, 100.0 * (below + float(cum[idx])) / 2.0))
