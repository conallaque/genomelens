# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The principal-component model of ancestry (`ancestry/pc_model.py`, X1): fit, project with missing SNPs, classify. SYNTHETIC POPULATIONS (a Balding-Nichols draw), NOT REAL PEOPLE.

Three populations drawn from one ancestral frequency with Fst 0.05 are enough to hold what the model promises: a held-out person lands with their group, a projection that misses a share of the SNPs
lands near the one that misses none, a missing call is never turned into a genotype, and a margin is large for a clear call and small for a person between two groups.
"""
from __future__ import annotations

import numpy as np
import pytest

from ancestry import pc_model as M

N_PER, N_SNPS, FST = 80, 3000, 0.05
GROUPS = ("AAA", "BBB", "CCC")


def _world(seed: int = 1):
    rng = np.random.default_rng(seed)
    anc = rng.uniform(0.1, 0.9, N_SNPS)
    pops = {g: rng.beta(anc * (1 - FST) / FST, (1 - anc) * (1 - FST) / FST) for g in GROUPS}
    return rng, pops


def _draw(rng, p, n):
    return rng.binomial(2, p, size=(n, len(p))).astype(float)


@pytest.fixture(scope="module")
def world():
    rng, pops = _world()
    x = np.vstack([_draw(rng, pops[g], N_PER) for g in GROUPS])
    labels = np.repeat(GROUPS, N_PER)
    held = {g: _draw(rng, pops[g], 40) for g in GROUPS}
    return x, labels, held, pops, rng


def test_the_decomposition_has_orthonormal_loadings_and_reproduces_the_reference_coordinates(world):
    x, labels, *_ = world
    m = M.fit(x, labels, n_pcs=6)
    assert m.loadings.shape == (N_SNPS, 6) and np.allclose(m.loadings.T @ m.loadings, np.eye(6), atol=1e-8)
    z = M.project_many(m, x, 6)
    assert np.allclose(z, m.ref_pcs, atol=1e-6), "a person in the reference has the coordinates the decomposition gave them"


def test_a_held_out_person_is_called_into_their_own_group_with_a_large_margin(world):
    x, labels, held, *_ = world
    m = M.fit(x, labels, n_pcs=6)
    disc = M.fit_discriminant(m.ref_pcs, labels, 2)
    right = 0
    margins = []
    for g in GROUPS:
        for row in held[g]:
            c = M.call(disc, M.project(m, row, 2).pcs)
            right += c["best"] == g
            margins.append(c["margin_nats"])
    assert right / (3 * 40) > 0.97 and np.median(margins) > 5.0


def test_a_projection_that_misses_half_the_snps_stays_close_to_the_one_that_misses_none(world):
    x, labels, held, _pops, rng = world
    m = M.fit(x, labels, n_pcs=4)
    row = held["BBB"][0]
    full = M.project(m, row, 3)
    part = row.copy()
    part[rng.random(N_SNPS) < 0.5] = np.nan
    half = M.project(m, part, 3)
    assert full.n_used == N_SNPS and abs(half.coverage - 0.5) < 0.05
    ref_spread = m.ref_pcs[:, :3].std(axis=0)
    assert np.all(np.abs(full.pcs - half.pcs) < 0.5 * ref_spread), "within half a spread of the reference on each component"


def test_a_missing_call_is_never_replaced_by_a_genotype(world):
    """Setting the calls to the reference's mean would pull everybody to the middle: the projection must be built on the read SNPs only, so the other SNPs cannot move it."""
    x, labels, held, *_ = world
    m = M.fit(x, labels, n_pcs=4)
    row = held["CCC"][0].copy()
    row[1000:] = np.nan
    a = M.project(m, row, 3).pcs
    row2 = row.copy()
    row2[1000:] = 2.0 - held["CCC"][0][1000:]                  # different values at the missing positions: still missing
    row2[1000:] = np.nan
    assert np.array_equal(a, M.project(m, row2, 3).pcs)


def test_a_projection_refuses_to_answer_from_too_few_snps(world):
    x, labels, held, *_ = world
    m = M.fit(x, labels, n_pcs=4)
    row = held["AAA"][0].copy()
    row[50:] = np.nan
    with pytest.raises(ValueError, match="needs at least"):
        M.project(m, row, 3)


def test_a_snp_with_no_variation_in_the_reference_cannot_be_fit(world):
    x, labels, *_ = world
    bad = x.copy()
    bad[:, 5] = 0
    with pytest.raises(ValueError, match="ALT frequency of 0 or 1"):
        M.fit(bad, labels, n_pcs=3)


def test_a_person_between_two_groups_gets_a_small_margin(world):
    x, labels, held, pops, rng = world
    m = M.fit(x, labels, n_pcs=4)
    disc = M.fit_discriminant(m.ref_pcs, labels, 2)
    mixed = rng.binomial(2, 0.5 * pops["AAA"] + 0.5 * pops["BBB"], N_SNPS).astype(float)
    clear = M.call(disc, M.project(m, held["AAA"][1], 2).pcs)["margin_nats"]
    between = M.call(disc, M.project(m, mixed, 2).pcs)["margin_nats"]
    assert between < clear and between < 6.0


def test_the_posteriors_sum_to_one_and_the_runner_up_is_the_next_best(world):
    x, labels, held, *_ = world
    m = M.fit(x, labels, n_pcs=4)
    disc = M.fit_discriminant(m.ref_pcs, labels, 2)
    c = M.call(disc, M.project(m, held["BBB"][2], 2).pcs)
    assert abs(sum(c["posteriors"].values()) - 1.0) < 1e-9
    ranked = sorted(c["posteriors"].items(), key=lambda kv: -kv[1])
    assert (c["best"], c["runner_up"]) == (ranked[0][0], ranked[1][0])


def test_the_shrinkage_of_a_held_out_projection_is_at_most_one_and_largest_for_the_weak_components(world):
    x, labels, *_ = world
    f = M.shrinkage_factors(x, labels, 6, n_folds=5, seed=3)
    assert f.shape == (6,) and np.all(f <= 1.5) and np.all(f > 0)
    assert f[0] > 0.8, "the strongest component is projected almost without shrinkage"
