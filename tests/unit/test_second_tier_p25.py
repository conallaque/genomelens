# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P2.5: the second-tier cutoff optimizer, MSUD in the Dutch program (econ/program/second_tier.py)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from econ.program import newborn_iem as iem
from econ.program import second_tier as st


@pytest.fixture(scope="module")
def base() -> dict:
    return st.optimize(n=4_000)


def test_the_published_counts_are_stroeks():
    assert (st.SCREENED, st.CASES, st.FALSE_POSITIVES) == (1_963_465, 4, 118)
    assert st.FP_REMAINING["Xle/Phe"][5.0] == 17 and st.FP_REMAINING["Xle/Phe"][4.0] == 50
    # remaining false positives never rise with the cutoff
    for cuts in st.FP_REMAINING.values():
        vals = [cuts[c] for c in sorted(cuts)]
        assert vals == sorted(vals, reverse=True)


def test_only_tier1_positive_patients_count():
    # the variants with Xle 295 and 288 would not be referred by tier 1 (Xle >= 400), so their ratios 4.1 and 4.5 do not enter
    assert st.patients("Xle/Phe", "variant") == [4.4, 7.2, 13.2]
    assert sorted(st.patients("Xle/Phe", "classic")) == [7.5, 11.43, 16.61, 20.34, 28.6, 31.58]
    assert len(st.patients("Xle/Phe", "variant", dutch_as="variant")) == 7


def test_the_objective_is_the_stated_formula(base):
    ins = base["inputs"]
    lam, c_fp, fp0 = ins["wtp"]["value"], ins["c_fp"]["value"], ins["fp0"]["value"]
    g = {"classic": ins["gain_classic"]["value"], "variant": ins["gain_variant"]["value"]}
    for r in base["rows"]:
        expected = base["fp_value_each"] * r["fp_avoided_per_100k"] - lam * sum(base["n_per_100k"][k] * r["p_miss"][k]["mean"] * g[k] for k in g)
        assert r["dnmb_per_100k"]["mean"] == pytest.approx(expected, rel=1e-9)
    assert lam == 118_891.36 and c_fp == iem.val("c_fp") and fp0 == pytest.approx(118 / 1_963_465 * 1e5)


def test_the_inputs_are_the_msud_models(base):
    assert base["inputs"]["gain_variant"]["value"] == iem.gain("variant")
    n = base["n_per_100k"]
    assert n["classic"] / n["variant"] == pytest.approx(22 / 11)
    assert base["breakeven_variant_miss"] == pytest.approx(
        base["fp_value_each"] * base["inputs"]["fp0"]["value"] / (118_891.36 * n["variant"] * iem.gain("variant")))


def test_the_miss_posterior_is_monotone_and_centered():
    draws = st.posterior_miss([4.4, 7.2, 13.2], [4.0, 5.0, 8.0, 20.0], n=20_000, seed=1)
    m = draws.mean(axis=0)
    assert np.all(np.diff(m) > 0) and np.all((draws >= 0) & (draws <= 1))
    # at the patients' geometric mean the posterior median of P(miss) is one half
    gm = math.exp(np.log([4.4, 7.2, 13.2]).mean())
    assert np.median(st.posterior_miss([4.4, 7.2, 13.2], [gm], n=20_000, seed=2)) == pytest.approx(0.5, abs=0.02)


def test_the_exact_bound_says_what_nine_patients_can_show(base):
    assert st.upper95(0, 9) == pytest.approx(1 - 0.05 ** (1 / 9))
    r4 = next(r for r in base["rows"] if r["cutoff"] == 4.0)
    assert (r4["patients_below"], r4["patients"]) == (0, 9) and r4["upper95_share_missed"] == pytest.approx(0.283, abs=0.001)
    # the >= 5 rule the Dutch program adopted would miss the published variant at 4.4
    r5 = next(r for r in base["rows"] if r["cutoff"] == 5.0)
    assert r5["patients_below"] == 1


def test_the_pooled_sigma_is_the_base_and_a_group_of_two_is_flagged():
    o = st.optimize(dutch_as="variant", n=4_000)
    assert o["small_groups"] == ["classic"] and o["sigma"] == "pooled across phenotypes"
    sep = st.optimize(pooled=False, n=4_000)
    assert sep["sigma"] == "each phenotype its own"
    d = st.pooled_posterior_miss({"a": [4.4, 7.2, 13.2], "b": [7.5, 28.6]}, [5.0], n=2_000, seed=3)
    assert set(d) == {"a", "b"} and d["a"].shape == (2_000, 1)


def test_the_loss_split_adds_to_the_loss(base):
    lam = base["inputs"]["wtp"]["value"]
    for r in base["rows"]:
        lost = sum(r["p_miss"][k]["loss_per_100k"] for k in ("classic", "variant"))
        assert lost == pytest.approx(base["fp_value_each"] * r["fp_avoided_per_100k"] - r["dnmb_per_100k"]["mean"], rel=1e-9)
        if r["cutoff"] <= 5.0:   # below the patients' center sigma's long tail pulls the mean above the median
            assert lam > 0 and r["p_miss"]["variant"]["median"] <= r["p_miss"]["variant"]["mean"] + 1e-9


def test_probabilities_add_up(base):
    assert sum(r["prob_best"] for r in base["rows"]) + base["prob_tier1_alone_best"] == pytest.approx(1.0)


def test_the_martens_check_is_out_of_sample():
    m = st.martens_check()
    assert m["observed_remaining"] == pytest.approx(4 / 17) and m["projected_remaining"] == pytest.approx(17 / 118)
    assert 0.5 < m["expected_cases_in_window"] < 1.5


def test_markers_without_patient_data_beyond_the_dutch_four_are_not_ranked():
    rows = {m["marker"]: m for m in st.marker_comparison()}
    assert rows["Xle/Phe"]["patients"] == 9 and all(rows[m]["patients"] == 4 for m in rows if m != "Xle/Phe")


def test_the_formulas_document_carries_the_optimizer():
    from tools.dev import newborn_conditions_formulas as f
    text = f.render()
    assert "## Second-tier test optimizer: MSUD" in text and "Out-of-sample check (Martens 2024)" in text and "PMID 32685353" in text


def test_each_false_positive_also_costs_the_parents_a_qaly_loss_p26():
    """P2.6: the value of a false positive avoided is the work-up plus lambda x 0.0005 QALY; switching the burden off returns the work-up alone."""
    on, off = st.optimize(), st.optimize(fp_qaly=0.0)
    assert on["fp_value_each"] == pytest.approx(on["inputs"]["c_fp"]["value"] + 118_891.36 * 0.0005)
    assert off["fp_value_each"] == off["inputs"]["c_fp"]["value"]
    assert on["breakeven_variant_miss"] > off["breakeven_variant_miss"]
