# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The polygenic percentile is the exact rank under the panel's own model, not the normal curve (ledger E-103, found by Lane A in A28; the choice is logged as D-P3-14).

THE DEFECT. `risk.prs` read a percentile off the normal curve, Phi(z). A score led by one rare large effect (APOE epsilon 4, CHEK2 I157T, PITX2) is skewed and the curve puts too many people in
the top of it: measured on the 2,504 public 1000 Genomes genomes, 8.3% of Europeans fell in the breast panel's "top 5%", 9.7% in Alzheimer's and 8.9% in atrial fibrillation's, and a genome could
be labeled High while the share of the model population above it was more than 5%. Under the exact distribution of the score (Hardy-Weinberg, independent variants, the panel's own frequencies) six
of the seven panels filled the European top fifth and top 5% within sampling error.

THE FIX. `risk.score_distribution.exact_percentile`: the share of the model population below the score plus half the share equal to it. The z-score is untouched. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import itertools
import math
import random

import numpy as np
import pandas as pd
import pytest

from risk import prs
from risk import score_distribution as sd

GRID = sd.GRID

#: (weight, effect-allele frequency) of small synthetic panels: a rare large effect with common small ones and a protective one; ties; the edges (frequency 0 and 1); mostly protective.
PANELS = {
    "skewed": [(1.0, 0.05), (0.12, 0.4), (0.10, 0.5), (0.08, 0.3), (-0.10, 0.2)],
    "equal": [(0.2, 0.5)] * 4,
    "edges": [(0.5, 0.0), (0.3, 1.0), (0.2, 0.5)],
    "protective": [(-0.4, 0.1), (-0.25, 0.3), (0.35, 0.6)],
}


def _binom(af):
    return ((1 - af) ** 2, 2 * af * (1 - af), af ** 2)


def brute(effects, doses):
    """The percentile by enumerating every genotype, with no convolution: the probability of each, its score on the grid, and the rank of the person's own."""
    mass = {}
    for combo in itertools.product((0, 1, 2), repeat=len(effects)):
        p = math.prod(_binom(af)[d] for (_, af), d in zip(effects, combo, strict=True))
        s = sum(round(d * b / GRID) for (b, _), d in zip(effects, combo, strict=True))
        mass[s] = mass.get(s, 0.0) + p
    mine = sum(round(d * b / GRID) for (b, _), d in zip(effects, doses, strict=True))
    below = math.fsum(p for s, p in mass.items() if s < mine)
    return 100.0 * (below + 0.5 * mass[mine])


def normal_percentile(effects, doses):
    mean = sum(b * 2 * a for b, a in effects)
    sd_ = math.sqrt(sum(b * b * 2 * a * (1 - a) for b, a in effects))
    z = (sum(b * d for (b, _), d in zip(effects, doses, strict=True)) - mean) / sd_
    return 50.0 * (1.0 + math.erf(z / math.sqrt(2.0)))


def frame(genotypes):
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=pd.Index(list(genotypes), name="rsid"))


def synthetic_panel(effects):
    return {"trait_short": "SYN", "description": "synthetic", "reference": "synthetic",
            "variants": [{"rsid": f"rsSYN{i}", "effect_allele": "A", "log_or": b, "af": a, "gene": f"G{i}"} for i, (b, a) in enumerate(effects)]}


def genotypes_for(effects, doses):
    return {f"rsSYN{i}": {0: "GG", 1: "AG", 2: "AA"}[d] for i, d in enumerate(doses)}


# ── the function itself ──────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("name", sorted(PANELS))
def test_it_matches_a_brute_force_enumeration_of_every_genotype(name):
    effects = PANELS[name]
    for doses in itertools.product((0, 1, 2), repeat=len(effects)):
        assert sd.exact_percentile(effects, doses) == pytest.approx(brute(effects, doses), abs=1e-9), (name, doses)


@pytest.mark.parametrize("name", sorted(PANELS))
def test_the_probabilities_are_a_distribution(name):
    p = sd.score_probabilities(PANELS[name])
    assert (p >= 0).all() and p.sum() == pytest.approx(1.0, abs=1e-12)


def test_genotypes_that_tie_share_one_percentile_and_it_is_the_middle_of_their_step():
    effects = [(0.2, 0.5), (0.2, 0.5), (0.2, 0.5)]
    same = {sd.exact_percentile(effects, d) for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1))}
    assert len(same) == 1
    # three equal-weight variants at frequency 0.5 make the score 0.2 times a Binomial(6, 0.5) count of effect alleles: with one allele, 1/64 of people are below and 6/64 are equal
    below, equal = 1 / 64, 6 / 64
    assert same.pop() == pytest.approx(100 * (below + equal / 2), abs=1e-9)


def test_a_symmetric_score_has_its_median_at_50_and_mirror_genotypes_sum_to_100():
    effects = PANELS["equal"]
    assert sd.exact_percentile(effects, (1, 1, 1, 1)) == pytest.approx(50.0, abs=1e-9)
    for doses in itertools.product((0, 1, 2), repeat=4):
        mirror = tuple(2 - d for d in doses)
        assert sd.exact_percentile(effects, doses) + sd.exact_percentile(effects, mirror) == pytest.approx(100.0, abs=1e-9)


def test_a_panel_with_nothing_scored_is_the_median_and_edge_frequencies_are_fine():
    assert sd.exact_percentile([], []) == 50.0
    assert 0.0 < sd.exact_percentile(PANELS["edges"], (0, 2, 0)) < 100.0          # frequency 0 and 1 variants carry no spread but must not break it


@pytest.mark.parametrize("effects, doses", [
    ([(0.2, 0.5)], (3,)), ([(0.2, 0.5)], (-1,)), ([(0.2, 0.5)], ()), ([(0.2, 1.2)], (1,)), ([(0.2, -0.1)], (1,)), ([(float("nan"), 0.5)], (1,)),
])
def test_bad_inputs_are_refused_not_guessed(effects, doses):
    with pytest.raises(ValueError):
        sd.exact_percentile(effects, doses)


def test_it_rises_with_the_score_on_every_real_panel_including_protective_variants():
    """Adding an effect allele at a risk-raising variant, or removing one at a protective variant, never lowers the percentile (the grid shifts of a negative weight are the easy thing to get wrong)."""
    rng = random.Random(20261125)
    for name, panel in prs.PRS_PANELS.items():
        eff = [(v["log_or"], v["af"]) for v in panel["variants"]]
        for _ in range(60):
            doses = [rng.choice((0, 1, 2)) for _ in eff]
            j = rng.randrange(len(eff))
            raised = list(doses)
            raised[j] = min(2, doses[j] + 1) if eff[j][0] > 0 else max(0, doses[j] - 1)
            assert sd.exact_percentile(eff, raised) >= sd.exact_percentile(eff, doses) - 1e-9, (name, j)


# ── what it fixes ─────────────────────────────────────────────────────────────────────────────────

def _atom_percentiles(effects):
    p = sd.score_probabilities(effects)
    cum = np.cumsum(p)
    below = np.concatenate([[0.0], cum[:-1]])
    return p, 100.0 * (below + cum) / 2.0


def test_the_premise_the_normal_curve_overfills_the_top_of_a_skewed_score():
    """A rare large effect: the share of the model population the normal curve puts at or above its 95th percentile is well above 5%."""
    effects = PANELS["skewed"]
    share = sum(math.prod(_binom(af)[d] for (_, af), d in zip(effects, combo, strict=True))
                for combo in itertools.product((0, 1, 2), repeat=len(effects)) if normal_percentile(effects, combo) >= 95.0)
    assert share > 0.08, share


@pytest.mark.parametrize("threshold", [80, 95])
def test_every_real_panel_fills_each_tail_by_construction(threshold):
    """The share of the model population at or above the Tth percentile is 1 - T/100, to within the largest step of the score (the middle-of-step rule bounds the error by half of it)."""
    for name, panel in prs.PRS_PANELS.items():
        eff = [(v["log_or"], v["af"]) for v in panel["variants"]]
        p, pct = _atom_percentiles(eff)
        share = float(p[(pct >= threshold) & (p > 0)].sum())
        assert abs(share - (1.0 - threshold / 100.0)) <= float(p.max()) / 2.0 + 1e-9, (name, threshold, share, float(p.max()))


def test_the_panel_reports_the_exact_percentile_and_keeps_the_z_and_the_old_curve_beside_it():
    effects = PANELS["skewed"]
    doses = (1, 0, 0, 1, 1)
    r = prs._score_panel(frame(genotypes_for(effects, doses)), synthetic_panel(effects))
    mean = sum(b * 2 * a for b, a in effects)
    sd_ = math.sqrt(sum(b * b * 2 * a * (1 - a) for b, a in effects))
    z = (sum(b * d for (b, _), d in zip(effects, doses, strict=True)) - mean) / sd_
    assert r["status"] == "computed"
    assert r["z_score"] == round(z, 3), "the z-score is untouched"
    assert r["percentile"] == round(brute(effects, doses), 1)
    assert r["percentile_normal_curve"] == round(normal_percentile(effects, doses), 1)
    assert r["percentile"] < 95.0 < r["percentile_normal_curve"], "the premise of this case: the two disagree about the 95th"
    assert r["percentile_basis"] == prs.PERCENTILE_BASIS and "exact distribution" in r["percentile_basis"]


def test_the_tier_follows_the_exact_percentile_not_the_curve():
    """Over every genotype of the skewed panel: where the curve says 95th or higher and the rank says below 94, the tier is Elevated, not High."""
    effects = PANELS["skewed"]
    panel = synthetic_panel(effects)
    disagree = [d for d in itertools.product((0, 1, 2), repeat=len(effects))
                if normal_percentile(effects, d) >= 95.0 and sd.exact_percentile(effects, d) < 94.0]
    assert len(disagree) >= 5, "the premise: genotypes the old curve called High that sit below the 94th percentile"
    for d in disagree:
        r = prs._score_panel(frame(genotypes_for(effects, d)), panel)
        assert r["tier"] == "Elevated" and r["tier_class"] == "tier-elevated" and r["percentile"] < 94.0, (d, r["percentile"], r["tier"])
    # and the other way is empty: whoever the rank calls High, the curve already did
    assert not [d for d in itertools.product((0, 1, 2), repeat=len(effects)) if sd.exact_percentile(effects, d) >= 95.0 > normal_percentile(effects, d)]


def test_a_variant_that_could_not_be_read_is_left_out_of_the_distribution_too():
    """The percentile is the person's place among people scored on the same variants: the missing one leaves both the score and the distribution, as it leaves the z-score."""
    effects = PANELS["skewed"]
    doses = (1, 0, 0, 1, 1)
    g = genotypes_for(effects, doses)
    del g["rsSYN1"]
    r = prs._score_panel(frame(g), synthetic_panel(effects))
    assert r["status"] == "computed" and r["n_used"] == 4 and r["n_expected"] == 5
    kept = [e for i, e in enumerate(effects) if i != 1]
    assert r["percentile"] == round(brute(kept, [d for i, d in enumerate(doses) if i != 1]), 1)
    assert r["percentile"] != round(brute(effects, doses), 1), "reading it over the full panel's distribution would give another number"


def test_the_two_ends_of_every_real_panel_sit_at_half_of_their_own_step():
    """The lowest and the highest possible score are one step each, and the middle-of-step rule puts them at half of it (atrial fibrillation's lowest, no effect allele at all, is 39% of people: its percentile is 20, not 0)."""
    for name, panel in prs.PRS_PANELS.items():
        eff = [(v["log_or"], v["af"]) for v in panel["variants"]]
        top = [2 if b > 0 else 0 for b, _ in eff]
        bottom = [0 if b > 0 else 2 for b, _ in eff]
        p = sd.score_probabilities(eff)
        assert sd.exact_percentile(eff, bottom) == pytest.approx(100.0 * p[0] / 2.0, abs=1e-9), name
        assert sd.exact_percentile(eff, top) == pytest.approx(100.0 * (1.0 - p[-1] / 2.0), abs=1e-9), name
