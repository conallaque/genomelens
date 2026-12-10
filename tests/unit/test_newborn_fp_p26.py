# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P2.6: the false-positive burden on one footing across the eight newborn models, and its place in the PSA and the second-tier cutoff."""
from __future__ import annotations

import pytest

from econ.program import newborn_fp as fp
from econ.program import newborn_psa as ps
from econ.program import second_tier as st


def test_every_model_has_its_native_definition_and_workload():
    assert set(fp.NATIVE) == set(fp.WORKLOAD) == set(fp.MODELS) == set(ps.MODELS)


def test_the_value_is_published_with_its_citation_and_flag():
    assert fp.PER_PARENT == 0.0005 and "20123779" in fp.CITE and "33281187" in fp.CITE and "18762606" in fp.CITE
    assert "one primary study" in fp.FLAG


def test_no_screening_arm_refers_nobody():
    for m in fp.MODELS:
        a0 = fp.arms(m)["A0"]
        assert a0["fp_referrals_per_100k"] == 0.0 and a0["fp_extra_qalys"] == 0.0


def test_referrals_are_cases_found_plus_false_positives_per_100k():
    for m in fp.MODELS:
        mod = fp.module(m)
        for a, r in fp.arms(m).items():
            if a != "A0":
                assert r["fp_referrals_per_100k"] == pytest.approx((r.get("found_by_screening", r.get("presymptomatic")) + r["false_positives"]) * 100_000 / mod.N)


def test_pompe_is_not_charged_twice():
    assert fp.charged_in_model("pompe") == 0.0005
    assert all(r["fp_extra_qalys"] == 0.0 for r in fp.arms("pompe").values())


def test_mcad_which_charged_zero_gets_the_burden():
    r = fp.arms("mcad")["A1"]
    assert r["fp_extra_qalys"] == pytest.approx(r["false_positives"] * 0.0005) and r["qalys_with_fp"] < r["qalys"]


def test_two_parents_double_the_burden_where_nothing_was_charged():
    one, two = fp.arms("cf")["A1"], fp.arms("cf", parents=2)["A1"]
    assert two["fp_extra_qalys"] == pytest.approx(2 * one["fp_extra_qalys"])


def test_the_models_own_arms_are_untouched():
    for m in fp.MODELS:
        mod = fp.module(m)
        for a, r in fp.arms(m).items():
            assert r["qalys"] == mod.arm(a)["qalys"] and r["cost"] == mod.arm(a)["cost"]


@pytest.mark.parametrize("model", ["cf", "scid", "pku", "xald"])
def test_the_break_even_is_where_the_screening_decision_turns(model):
    v = fp.breakeven_per_parent(model, "A1", "A0")
    assert v is not None and v > 0
    mod = fp.module(model)
    lam = float(mod.val("wtp"))
    a, b = mod.arm("A1"), mod.arm("A0")
    inmb = lam * (a["qalys"] - b["qalys"] - (a["false_positives"] - b["false_positives"]) * (v - fp.charged_in_model(model))) - (a["cost"] - b["cost"])
    assert inmb == pytest.approx(0.0, abs=1e-6)


def test_the_psa_samples_the_value_and_reports_the_normalized_counts():
    r = ps.run("cf", 2000, 7, 0)
    assert any(s["key"] == ps.FP_COLUMN for s in r["sampled"])
    assert r["false_positive_burden"]["per_parent_base"] == 0.0005
    assert r["false_positive_burden"]["referrals_per_100k"]["A0"] == 0.0
    assert ps.draw_fp(5000, 1).mean() == pytest.approx(0.0005, rel=0.2) and (ps.draw_fp(5000, 1) >= 0).all()


def test_the_cutoff_decision_values_a_false_positive_at_work_up_plus_the_parents_loss():
    on, off = st.optimize(), st.optimize(fp_qaly=0.0)
    assert on["fp_value_each"] == pytest.approx(on["inputs"]["c_fp"]["value"] + 118_891.36 * 0.0005)
    assert off["fp_value_each"] == off["inputs"]["c_fp"]["value"]
