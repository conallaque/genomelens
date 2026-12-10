# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The newborn MCAD and SMA models (P2.1, 2026-11-30): labels, one survival basis, the trees' arithmetic, the arms, the published checks, the
2001-dollar restatement and the formulas document. No person, no genome."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.parameters import currency
from econ.program import newborn_iem as nm
from econ.program import newborn_mcad as M
from econ.program import newborn_sma as S

LABELS = (pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED)


@pytest.mark.parametrize("mod", [M, S], ids=["mcad", "sma"])
def test_every_input_has_a_label_and_every_estimate_or_transfer_says_why(mod):
    ins = mod.inputs()
    assert len(ins) > 15, "anti-vacuity"
    for i in ins:
        assert i.provenance in LABELS, (i.key, i.provenance)
        if i.section != "Frame":
            assert i.cite, i.key
        if i.provenance == pl.ESTIMATED and i.section != "Frame":
            assert i.flag, i.key
        if "transfer" in i.flag.lower() or "NO US FIGURE" in i.flag:
            assert i.provenance == pl.DERIVED_FROM_PUBLISHED, i.key


def test_one_survival_basis_with_the_msud_model():
    r = 0.03
    assert M.years("normal", r) == nm.life_expectancy(r)
    assert M.capped_years(r, 200.0) < nm.life_expectancy(r) and M.capped_years(r, 200.0) > nm.life_expectancy(r) - 0.5, "no tail beyond the cap"
    assert M.years("crisis_death", r) < M.years("severe", r) < M.years("mild", r) < M.years("normal", r)
    assert S.state_years(r)["walking"] == nm.life_expectancy(r)


def test_the_mcad_tree_sums_to_one_case_and_screening_cuts_the_crisis_by_its_effect():
    for route in ("screen", "none"):
        c = M.case_outcome(route)
        alive = 1 - M.val("p_early_death")
        recovered = alive * M.crisis_probability(route) * (1 - M.val("p_death_crisis") - M.val("p_severe") - M.val("p_mild"))
        no_crisis = alive * (1 - M.crisis_probability(route))
        assert c["p_death"] + c["p_severe"] + c["p_mild"] + recovered + no_crisis == pytest.approx(1.0)
    assert M.crisis_probability("screen") == pytest.approx(0.67 * 0.25)


def test_hamers_each_reading_reproduces_its_part_of_the_paper():
    keep, drop = M.hamers_check(True), M.hamers_check(False)
    assert keep["reproduces"]["deaths_averted"] and keep["reproduces"]["sequelae"] and keep["reproduces"]["ly"]
    assert not keep["reproduces"]["testing_cost"]
    assert drop["reproduces"]["testing_cost"] and not drop["reproduces"]["deaths_averted"]
    assert drop["treatment_saving_rebuilt"] == pytest.approx(M.HAMERS_CALCULATED["treatment_saving"], rel=0.002)
    assert keep["qaly"] == pytest.approx(M.HAMERS_CALCULATED["qaly_implied"], abs=0.05), "sequelae utility from the crisis (E-344 item 1)"
    assert keep["icer_qaly_on_printed_net"] == pytest.approx(M.HAMERS_PRINTED["icer_qaly"], rel=0.001)


def test_the_mcad_arms():
    v = M.run()
    a = v["arms"]
    c = v["comparisons"]
    assert a["A1"]["deaths"] < a["A0"]["deaths"] and a["A1"]["found_by_screening"] == pytest.approx(a["A1"]["cases"])
    assert c["A1_vs_A0"]["icer"]["quadrant"] == "north-east" and 20_000 < c["A1_vs_A0"]["icer"]["value"] < 45_000
    assert c["A2_vs_A1"]["delta_qalys"] < 0, "a genome that misses 12% of cases loses QALYs against MS/MS"
    assert c["A3_vs_A1"]["delta_qalys"] == pytest.approx(0.0, abs=1e-9), "MS/MS already finds every case: a genome adds no QALY"
    assert v["msms_threshold_price"]["base"] > M.val("c_test")


def test_the_treated_child_utility_is_paid_in_both_arms():
    base, low = M.arm("A0"), M.arm("A0", {"u_treated": 0.92})
    assert low["qalys"] < base["qalys"], "an unscreened child diagnosed at a crisis is a treated child too"
    d_base, d_low = M.run()["comparisons"]["A1_vs_A0"]["delta_qalys"], M.run()["u_treated_092"]["A1_vs_A0"]["delta_qalys"]
    assert d_low < d_base


def test_venditti_2001_dollars_are_restated_by_the_one_index():
    from econ.research import pediatric_models as pm
    assert currency.us_medical_index(2001)[0] == 272.758, "P2.0: the shared index holds 1990-2004 at the BLS's 3 decimals"
    assert M.val("c_test") == pytest.approx(round(4.0 * pm.cost_factor(2001), 2)) == pytest.approx(round(4.0 * 592.57 / 272.758, 2))


def test_the_sma_state_shares_and_groups():
    for g in S.GROUPS:
        assert sum(S.val(f"state_{g}")) == pytest.approx(1.0), g
    for arm in S.ARMS:
        assert sum(S.group_mix(arm).values()) == pytest.approx(1.0), arm
    assert S.group_outcome("pre2")["qalys"] > S.group_outcome("type1")["qalys"]


def test_the_sma_arms_and_where_a_genome_adds_value():
    c = S.run()["comparisons"]
    assert c["A1_vs_A0"]["icer"]["quadrant"] == "dominant", "screening with presymptomatic treatment saves drug and care costs (Weidlich: dominant)"
    assert c["A2_vs_A1"]["delta_qalys"] < 0, "a genome result at day 38 leaves more 2-copy infants symptomatic"
    assert c["A3_vs_A1"]["delta_qalys"] > 0 and c["A3_vs_A1"]["thresholds"]["base"]["price_per_birth"] > 0
    blind = S.arm("A3", {"genome_sensitivity": 0.0})
    assert blind["qalys"] == pytest.approx(S.arm("A1")["qalys"]), "A3's gain is only the point-mutation cases the genome sees"


def test_the_jalali_13_month_risks_and_the_rebuild_is_labeled_not_a_reproduction():
    assert pytest.approx(0.507, abs=0.001) == 1 - (1 - 0.0529) ** 13 and pytest.approx(0.920, abs=0.001) == 1 - (1 - 0.1766) ** 13
    j = S.jalali_rebuild()
    assert j["ly"]["screening"] > j["ly"]["nusinersen"] > j["ly"]["none"]
    assert "not a reproduction" in j["note"]


def test_the_formulas_document_prints_the_models_numbers():
    from core import format as fmt
    from tools.dev import newborn_conditions_formulas as F
    text = F.render()
    m, s = M.run(), S.run()
    assert "## MCAD deficiency" in text and "## SMA" in text
    assert m["comparisons"]["A1_vs_A0"]["icer"]["text"] in text
    assert fmt.money(s["comparisons"]["A1_vs_A0"]["delta_cost"]) in text
    assert f"{m['hamers']['removed']['testing_cost']:,.0f}" in text
    for i in (*M.inputs(), *S.inputs()):
        assert i.label in text, i.key


@pytest.mark.parametrize("mod", [M, S], ids=["mcad", "sma"])
def test_no_published_label_on_a_proxy_or_an_estimate(mod):
    """'Published' means printed in the source: an input whose flag calls it a proxy, a stand-in, an estimate, not printed or a reading is labeled Estimated."""
    words = ("proxy", "proxies", "stand in", "stand-in", "not printed", "estimate", "read as")
    bad = [i.key for i in mod.inputs() if i.provenance == pl.PUBLISHED and any(w in i.flag.lower() for w in words)]
    assert not bad, bad


def test_hamers_icers_rebuilt_beside_the_printed():
    drop = M.hamers_check(False)
    assert drop["icer_qaly_rebuilt"] == pytest.approx(M.HAMERS_PRINTED["icer_qaly"], rel=0.03)
    assert drop["icer_qaly_pku_rebuilt"] == pytest.approx(M.HAMERS_PRINTED["icer_qaly_pku_switch"], rel=0.05)
    assert M.HAMERS_FRAME["births"] == 821_000 and M.HAMERS_FRAME["le"]["severe"] == 56.0


def test_the_sma_a3_genome_found_cases_take_the_genome_timing():
    mix = S.group_mix("A3", {"genome_sensitivity": 1.0})
    dele, c2 = S.val("deletion_share"), S.val("copies")[0]
    expect = dele * c2 * S.val("symptomatic_2copy_qpcr") + (1 - dele) * c2 * S.val("symptomatic_2copy_genome")
    assert mix["screen_symptomatic"] == pytest.approx(expect)


def test_jalali_doses_six_in_the_first_year():
    from econ.program.newborn_sma import JALALI_FRAME as F
    k = [F["loading_months"].get(m, 1 if m >= F["maintenance_from"] and (m - F["maintenance_from"]) % F["maintenance_every"] == 0 else 0) for m in range(12)]
    assert sum(k) == 6
