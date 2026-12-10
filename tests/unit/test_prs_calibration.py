# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ancestry calibration of a polygenic percentile (`risk/prs_calibration.py`, X1). SYNTHETIC SCORES AND COMPONENTS, NOT REAL PEOPLE.

The world: two ancestry components, a score that depends on them (its mean shifts with the first, its spread grows with the second, and its shape is skewed in one group) plus noise. A calibration that works puts the
expected share of a held-out group at or above the 80th and 95th percentiles in each group; a global rank (the European-model way) does not.
"""
from __future__ import annotations

import numpy as np
import pytest

from risk import prs_calibration as C


def _world(n=3000, seed=3):
    rng = np.random.default_rng(seed)
    group = rng.integers(0, 3, n)                                  # three ancestry groups
    centers = np.array([[0.0, 0.0], [4.0, 0.0], [0.0, 4.0]])
    pcs = centers[group] + rng.normal(0, 0.7, (n, 2))
    pcs = np.hstack([pcs, rng.normal(0, 1, (n, 4))])               # four more components with no part in the score
    mean = 1.5 * pcs[:, 0] - 0.4 * pcs[:, 1]
    sd = np.exp(0.15 * pcs[:, 1])
    noise = rng.normal(0, 1, n)
    noise = np.where(group == 2, np.exp(0.6 * noise) - np.exp(0.18), noise)        # a skewed group: location and scale alone cannot fix its tail
    return pcs, mean + sd * noise, group


@pytest.fixture(scope="module")
def world():
    return _world()


def _ref(pcs, group, k=100, n_pcs=6):
    return C.make_reference(pcs, [f"G{g}" for g in group], [f"S{i}" for i in range(len(group))], k=k, n_pcs=n_pcs)


def test_a_held_out_person_is_ranked_among_their_nearest_and_every_group_gets_its_expected_share_where_a_global_rank_does_not(world):
    pcs, score, g = world
    train, test = np.arange(len(score)) % 5 != 0, np.arange(len(score)) % 5 == 0
    ref = _ref(pcs[train], g[train])
    outs = [C.neighbor_percentile(ref, score[train], pcs[i], score[i]) for i in np.flatnonzero(test)]
    applied = np.array([o["applied"] for o in outs])
    assert applied.mean() > 0.98, "about 0.5% of people from the reference's own distribution are further from their neighbors than the limit allows; no more than a few in a hundred"
    pct = np.array([o.get("percentile", np.nan) for o in outs])
    gt = g[test]
    pct, gt = pct[applied], gt[applied]
    for k in range(3):
        assert abs((pct[gt == k] >= 80).mean() - 0.20) < 0.07 and abs((pct[gt == k] >= 95).mean() - 0.05) < 0.04, k
    glob = (score[test] > np.quantile(score[train], 0.80))[applied]
    shares = [glob[gt == k].mean() for k in range(3)]
    assert max(shares) - min(shares) > 0.3, "a rank among everyone puts one group at the top 20% far more often than another: the thing this removes"


def test_the_regression_cross_check_recovers_the_mean_and_the_spread_and_standardizes_the_reference(world):
    pcs, score, g = world
    m = C.fit_score_model(score[g != 2], pcs[g != 2], n_pcs=6)
    assert abs(m.mean_coef[1] - 1.5) < 0.1 and abs(m.mean_coef[2] + 0.4) < 0.1
    assert abs(m.var_coef[2] - 2 * 0.15) < 0.15, "the log variance grows 2 x 0.15 per unit of the second component"
    assert abs(m.z_ref.mean()) < 0.05 and abs(m.z_ref.std() - 1.0) < 0.05 and np.all(np.diff(m.z_ref) >= 0)


def test_the_rank_counts_half_of_an_equal_score_and_the_percentile_in_a_sorted_reference_is_the_middle_of_a_step():
    assert C.rank_among(np.array([1, 2, 2, 2, 5]), 2) == 50.0 and C.rank_among(np.array([1, 2, 3]), 0) == 0.0 and C.rank_among(np.array([1, 2, 3]), 9) == 100.0
    z_ref = np.array([-1.0, 0.0, 0.0, 0.0, 2.0])
    assert C.percentile_in(z_ref, 0.0) == 50.0 and C.percentile_in(z_ref, 1.0) == 80.0


def test_a_person_far_from_everyone_in_the_reference_is_not_calibrated_and_the_reason_says_how_far(world):
    pcs, score, g = world
    ref = _ref(pcs, g)
    out = C.neighbor_percentile(ref, score, np.array([40.0, 40.0, 0, 0, 0, 0]), 0.0)
    assert out["applied"] is False and "nobody in the reference is close enough" in out["reason"] and out["kth_neighbor_distance"] > ref.kth_distance_limit


def test_the_persons_own_reference_sample_can_be_left_out_of_their_neighbors(world):
    pcs, score, g = world
    ref = _ref(pcs, g)
    idx, _ = C.neighbors_of(ref, pcs[0])
    assert 0 in idx, "a person who is in the reference is their own nearest neighbor"
    idx2, _ = C.neighbors_of(ref, pcs[0], exclude={"S0"})
    assert 0 not in idx2 and len(idx2) == ref.k


def test_the_neighbors_report_which_groups_they_are_from(world):
    pcs, score, g = world
    ref = _ref(pcs, g)
    out = C.neighbor_percentile(ref, score, pcs[np.flatnonzero(g == 1)[0]], 0.0)
    assert out["applied"] and out["neighbors"] == 100 and next(iter(out["neighbor_groups"])) == "G1" and sum(out["neighbor_groups"].values()) == 100


# ── the reference's score from stored genotypes ──────────────────────────────

def _prs(n=50):
    rng = np.random.default_rng(1)
    g = rng.integers(0, 3, (n, 3)).astype(np.int8)
    return {"rsid": np.array(["rsA", "rsB", "rsC"]), "ref": np.array(["A", "C", "G"]), "alt": np.array(["G", "T", "T"]), "genotypes": g}


def test_the_effect_allele_decides_whether_a_stored_alt_count_or_its_complement_to_two_is_the_dosage():
    prs = _prs()
    variants = [{"rsid": "rsA", "effect_allele": "G", "log_or": 0.3}, {"rsid": "rsB", "effect_allele": "C", "log_or": -0.2}]
    mat, kept, left = C.reference_dosages(prs, variants)
    assert len(kept) == 2 and not left
    assert np.array_equal(mat[:, 0], prs["genotypes"][:, 0]) and np.array_equal(mat[:, 1], 2 - prs["genotypes"][:, 1])
    scores, _k, _l = C.reference_scores(prs, variants)
    assert np.allclose(scores, 0.3 * mat[:, 0] - 0.2 * mat[:, 1])


def test_a_variant_the_reference_does_not_hold_or_holds_on_other_alleles_is_left_out_and_named():
    prs = _prs()
    mat, kept, left = C.reference_dosages(prs, [{"rsid": "rsC", "effect_allele": "A", "log_or": 0.1}, {"rsid": "rsZ", "effect_allele": "G", "log_or": 0.1}, {"rsid": "rsA", "effect_allele": "G", "log_or": 0.1}])
    assert [k["rsid"] for k in kept] == ["rsA"] and {x["rsid"]: x["reason"] for x in left} == {"rsC": "effect allele A is neither of the reference's alleles (G/T)", "rsZ": "not in the reference"}
    assert mat.shape == (50, 1)


def test_a_score_whose_variants_the_reference_does_not_all_hold_is_not_calibrated_and_says_why():
    prs = _prs()
    pcs = np.random.default_rng(2).normal(0, 1, (50, 6))
    ref = C.make_reference(pcs, ["G"] * 50, [f"S{i}" for i in range(50)], k=10, n_pcs=4)
    out = C.calibrate_score(prs, ref, [{"rsid": "rsA", "effect_allele": "G", "log_or": 0.3}, {"rsid": "rsZ", "effect_allele": "G", "log_or": 0.3}], 0.5, np.zeros(6))
    assert out["applied"] is False and "rsZ (not in the reference)" in out["reason"] and out["variants_left_out"][0]["rsid"] == "rsZ"
    none = C.calibrate_score(prs, ref, [{"rsid": "rsZ", "effect_allele": "G", "log_or": 0.3}], 0.5, np.zeros(6))
    assert none["applied"] is False and none["variants_left_out"][0]["rsid"] == "rsZ"


def test_a_whole_calibration_from_stored_genotypes_returns_the_block_a_report_reads():
    prs = _prs(400)
    rng = np.random.default_rng(7)
    pcs = rng.normal(0, 1, (400, 6))
    ref = C.make_reference(pcs, ["EUR"] * 400, [f"S{i}" for i in range(400)], k=50, n_pcs=4)
    used = [{"rsid": "rsA", "effect_allele": "G", "log_or": 0.3}, {"rsid": "rsB", "effect_allele": "T", "log_or": 0.2}]
    out = C.calibrate_score(prs, ref, used, 0.4, np.zeros(6), regression_pcs=pcs)
    assert out["applied"] is True and out["n_ref"] == 400 and out["n_variants"] == 2 and out["n_pcs"] == 4 and out["neighbors"] == 50
    assert 0.0 <= out["percentile"] <= 100.0 and out["predicted_sd"] >= 0 and out["neighbor_groups"] == {"EUR": 50}
    assert set(out["regression_check"]) == {"percentile", "z", "agrees_within_15_points"}
    assert "nearest reference people in ancestry" in out["method"]
