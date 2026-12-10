# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P2.4: the PSA and value of information of the eight newborn models (econ/program/newborn_psa*.py)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from core import provenance_labels as pl
from econ.program import newborn_psa as ps
from econ.program import newborn_psa_inputs as d

N_SMALL, BOOT_SMALL = 300, 20


@pytest.fixture(scope="module")
def small() -> dict[str, dict]:
    return {m: ps.run(m, N_SMALL, ps.SEED, BOOT_SMALL) for m in ps.MODELS}


@pytest.mark.parametrize("model", ps.MODELS)
def test_every_input_has_a_distribution_or_a_reason(model):
    keys = [i.key for i in ps.module(model).inputs()]
    table = d.table(model)
    assert set(table) == set(keys), (set(keys) ^ set(table))
    for k in keys:
        dist = table[k]
        assert dist.basis.strip(), (model, k)
        assert dist.kind == "fixed" or dist.provenance in pl.LABELS, (model, k, dist.provenance)


@pytest.mark.parametrize("model", ps.MODELS)
def test_draws_are_centered_on_the_base_and_stay_in_bounds(model):
    mod = ps.module(model)
    overrides, _cols, sampled, _fixed = ps.draw_inputs(model, 4_000, 7)
    for row in sampled:
        base = mod.val(row["key"])
        vals = [p[row["key"]] for p in overrides]
        if isinstance(base, int | float) and not isinstance(base, bool):
            x = np.asarray(vals, dtype=float)
            assert np.all(np.isfinite(x)) and np.all(x >= 0), (model, row["key"])
            if 0 < base < 1 and row["kind"].startswith("Beta"):
                assert np.all(x <= 1), (model, row["key"])
            # every distribution is centered on the base value: the mean is within Monte Carlo error
            assert abs(x.mean() - base) <= 1e-9 * abs(base) + 5 * x.std() / math.sqrt(len(x)), (model, row["key"], x.mean(), base)
        if row["kind"].startswith("Dirichlet"):
            assert all(abs(sum(v) - 1.0) < 1e-9 for v in vals), (model, row["key"])


@pytest.mark.parametrize("model", ps.MODELS)
def test_every_sampled_input_moves_the_model(model):
    """A sampled input the model never reads would carry a draw and no consequence (MCAD's le_loss and SMA's le_state did, until P2.4)."""
    mod = ps.module(model)
    overrides, _cols, sampled, _fixed = ps.draw_inputs(model, 3, 11)
    base = [(mod.arm(a)["qalys"], mod.arm(a)["cost"]) for a in mod.ARMS]
    for row in sampled:
        moved = any([(mod.arm(a, {row["key"]: p[row["key"]]})["qalys"], mod.arm(a, {row["key"]: p[row["key"]]})["cost"]) for a in mod.ARMS] != base
                    for p in overrides)
        assert moved, (model, row["key"])


def _fp_price(mod, model, a, b):
    """P2.6: the price per birth of the false-positive burden the PSA adds to arm a against arm b (the models' own results carry none of it)."""
    from econ.program import newborn_fp as fp
    ra, rb = mod.arm(a), mod.arm(b)
    return mod.val("wtp") * (fp.extra_qalys(model, ra) - fp.extra_qalys(model, rb)) / mod.N


@pytest.mark.parametrize("model", ps.MODELS)
def test_the_deterministic_figures_are_the_models_own_less_the_false_positive_burden(model, small):
    mod = ps.module(model)
    r = small[model]
    assert r["wtp"] == mod.val("wtp") == 118_891.36
    c = mod.compare(mod.arm("A1"), mod.arm("A0"))
    want = c["thresholds"]["base"]["price_per_birth"] - _fp_price(mod, model, "A1", "A0")
    assert r["screen"]["inmb_per_birth"]["deterministic"] == pytest.approx(want, rel=1e-9, abs=1e-9)
    for name, a, b in ps.GENOME:
        c = mod.compare(mod.arm(a), mod.arm(b))
        want = c["thresholds"]["base"]["price_per_birth"] - _fp_price(mod, model, a, b)
        assert r["genome"][name]["breakeven_per_birth"]["deterministic"] == pytest.approx(want, rel=1e-9, abs=1e-9)


@pytest.mark.parametrize("model", ps.MODELS)
def test_the_value_of_information_is_consistent(model, small):
    s = small[model]["screen"]
    assert 0.0 <= s["prob_positive"] <= 1.0 and s["evpi_per_birth"] >= 0.0
    assert s["evpi_us_cohort"] == pytest.approx(s["evpi_per_birth"] * ps.US_BIRTHS)
    # EVPI is the smaller expected loss (HEMA): min(loss of acting, loss of not acting)
    assert s["evpi_per_birth"] == pytest.approx(min(s["expected_loss"]["act"], s["expected_loss"]["not_act"]), abs=1e-9)
    for row in s["evppi"]:
        assert row["evppi_per_birth"] >= -1e-9
        assert row["evppi_per_birth"] <= s["evpi_per_birth"] + 3 * (row["se"] or 0.0) + 1e-6, (model, row["input"])
    for g in small[model]["genome"].values():
        assert g["evpi_per_birth"] >= 0.0 and 0.0 <= g["prob_breakeven_positive"] <= 1.0


def test_one_seed_gives_one_answer():
    a, b = ps.run("pku", 200, 3, 10), ps.run("cf", 200, 3, 10)
    assert ps.run("pku", 200, 3, 10) is a and a["screen"]["evpi_per_birth"] == ps.run.__wrapped__("pku", 200, 3, 10)["screen"]["evpi_per_birth"]
    assert b["model"] == "cf"


def test_a_draw_with_every_early_transplant_at_drs_3_4_is_finite():
    """E-347 under the PSA: a Dirichlet draw can put nearly all of the early-transplant mass in ALD-DRS 3-4."""
    from econ.program import newborn_xald as x
    for drs in ((0.0, 0.0, 0.0, 1.0), (1e-12, 0.0, 0.0, 1.0 - 1e-12)):
        r = x.arm("A1", {"drs": drs})
        assert math.isfinite(r["qalys"]) and math.isfinite(r["cost"])


def test_the_us_cohort_is_the_registry_figure():
    import json
    from pathlib import Path
    cites = json.loads((Path(__file__).resolve().parents[2] / "data" / "pediatric_registry" / "citations.json").read_text(encoding="utf-8"))
    assert "3,628,934" in cites["web"]["web:cdc-nchs-births-2024"]["note"] and ps.US_BIRTHS == 3_628_934


def test_list_prices_and_owner_choices_are_held_and_say_why():
    t = d.table("sma")
    assert t["c_onasemnogene"].kind == "fixed" and "list price" in t["c_onasemnogene"].basis
    assert d.table("mcad")["u_treated"].kind == "fixed" and "owner" in d.table("mcad")["u_treated"].basis


def test_ordered_utilities_stay_ordered():
    for model, key in (("sma", "utility"), ("xald", "utility"), ("krabbe", "utility"), ("scid", "utility")):
        overrides, *_ = ps.draw_inputs(model, 2_000, 5)
        for p in overrides:
            u = p[key]
            assert all(u[j] >= u[j + 1] for j in range(len(u) - 1)), (model, u)
    overrides, *_ = ps.draw_inputs("pku", 2_000, 5)
    assert all(p["utility"][1][0] <= p["utility"][0][0] and p["utility"][1][1] <= p["utility"][0][1] for p in overrides)


def test_the_formulas_document_writes_each_conditions_uncertainty_from_the_result(small):
    from econ.program import newborn_iem as nm
    from tools.dev import newborn_conditions_formulas as f
    text = f.render(psa=small)
    for m in ps.MODELS:
        r = small[m]
        assert f"### {r['name']}: uncertainty" in text and f"#### {r['name']}: the distributions" in text
        assert f"| EVPI per birth | {nm.per_birth(r['screen']['evpi_per_birth'])}" in text
        assert f"{r['screen']['prob_positive']:.1%} |" in text
    assert "## Uncertainty" not in f.render()
