# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Rare-disease wave 1 (2026-10-12): seven researched models (HFI, Stickler, PCD, NF2, Gaucher, Alagille, NF1) and one engine gate (`lof_only`).

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. No genome is read; every engine row below is one or two hand-made ClinVar findings.

What is pinned:
  * the code port reproduces each author's printed base case exactly (the unrestated model on the author's parameters);
  * the registry's own numbers (costs restated to 2024 dollars with the BLS medical-care index, as every model in the repo) and the two places
    where restatement moves the author's figure (HFI c_crisis 2011, Alagille c_lt 2019);
  * six rows are held out of the engine with a written reason and no engine row, and their output stays in the research record;
  * the Stickler COL2A1 row is priced, the COL11A1 row is held, and the `lof_only` gate refuses a glycine-missense record that names
    "Stickler syndrome type 1; SEDC" and admits a stop-gained one whatever its trait list says; no other row's default behavior changes;
  * the twelve earlier models and the nine round-3 models keep their base cases, and the registry has 111 conditions (the 110 of the evidence map and ped111 hereditary hemochromatosis, added 2026-10-13).
"""
from __future__ import annotations

import contextlib
import io
import json
import pathlib
import subprocess
import sys

import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ import modeled_total as MT
from econ import params as ep
from econ import pediatric_models as PM
from econ import pediatric_models_wave1 as W1
from risk import pediatric_registry as pr
from risk.clinical_variants import _classify

ROOT = pathlib.Path(__file__).resolve().parents[2]
LAMBDA = float(ep.value("wtp_per_qaly"))      # the engine's threshold, read from the registry (2026 dollars), never typed
AUTHOR_LAMBDA = 100_000.0                     # the authors' own printed runs were made at $100,000: only the "author's run" checks use it


def _calc(rank: int) -> dict:
    return next(c for c in pr.load()["conditions"] if c["original_rank"] == rank)["calculation"]


def _keys() -> set[str]:
    return {cv.key for cv in MT.CARRIER_VALUES}


# ── the port reproduces each author's run ─────────────────────────────────────────────────────────────────────────────────────────
#: (qaly, payer cost, individual NMB, payer NMB) as printed by each model_draft.py (docs/research/pediatric/wave1/*/run_output.txt)
AUTHOR_RUN = {
    "hfi": (0.03817, 1764.0, 1502.0, 2053.0),          # household cost $2,315 (individual NMB = QALY x 100,000 - household)
    "pcd": (-0.10026, 1301.26, -10026.36, -11327.62),
    "nf2": (0.3396, 8291.0, 33957.0, 25665.0),
    "gaucher": (-0.1179, 473929.0, -11785.0, -485714.0),
    "alagille": (0.01288, 2261.5, 1287.7, -973.8),
    "nf1": (0.00124, 716.62, 124.28, -592.35),
}


@pytest.mark.parametrize("name", sorted(AUTHOR_RUN))
def test_the_ported_model_reproduces_the_authors_printed_base_case(name):
    """The model function on the author's parameters, UNRESTATED (the author's own run), equals the printed figures. The 2026-10-15
    cost research replaced some of PCD's, Gaucher's and Alagille's parameters in place, so the author's run is the current base with
    those replacements reverted to the values they replaced (PM.RESEARCHED_2026_10_15)."""
    # HFI: the 2026-10-18 credit split is behind `credit_split`, set to 1 in RESEARCHED_2026_10_18, so reverting the dated records below
    # returns the drafted structure (0) and the authors' run is reproduced again
    fn, base, _ = PM.MODELS[name]
    # the 2026-10-16 replacements are reverted too; where a parameter was replaced on both dates the 2026-10-15 "was" (the original) wins,
    # and the 2026-10-30 research is reverted first, so an older record always wins over it
    base = PM.with_(base, **{**{k: r["was"] for k, r in PM.RESEARCHED_2026_10_30.get(name, {}).items()},
                             **{k: r["was"] for k, r in PM.RESEARCHED_2026_10_18.get(name, {}).items()},
                             **{k: r["was"] for k, r in PM.RESEARCHED_2026_10_16.get(name, {}).items()},
                             **{k: r["was"] for k, r in PM.RESEARCHED_2026_10_15.get(name, {}).items()}})
    q, c = fn(base)
    if name == "hfi":
        q, c = W1._hfi_payer_model(base)
        household = W1._hfi_household(base)
        assert household == pytest.approx(2315, abs=1)
        assert q * AUTHOR_LAMBDA - household == pytest.approx(AUTHOR_RUN[name][2], abs=1)
    else:
        assert q * AUTHOR_LAMBDA == pytest.approx(AUTHOR_RUN[name][2], abs=max(1.0, abs(AUTHOR_RUN[name][2]) * 6e-4))
    aq, ac, _ind, anmb = AUTHOR_RUN[name]
    assert q == pytest.approx(aq, abs=6e-5)
    assert c == pytest.approx(ac, abs=1.0)
    assert q * AUTHOR_LAMBDA - c == pytest.approx(anmb, abs=max(1.5, abs(anmb) * 6e-4))


def test_the_stickler_port_reproduces_the_authors_two_classes_with_the_review_changes_switched_off():
    """The draft is the revised model at couple_fellow 0, pen 1.0 (COL2A1) and the draft's yield; COL11A1 at the draft's pen 0.56."""
    base = PM.with_(W1.STICKLER_BASE, **W1.STICKLER_AUTHORED_OVERRIDES)
    q1, c1 = W1.stickler_col2a1(PM.restate(base))
    # The draft's printed figures (1,514; 5,996; 3,199; -923) were at $100,000 and 2024 dollars. The engine now restates every stated
    # cost year to 2026 and values QALYs at the registered threshold, so the same model prints: COL2A1 cost 1,514 -> 1,562 (x1.032: the
    # 2024-, 2021- and 2013-priced parts move by the 2024 -> 2026 CPI ratio, 1.05095, the 2026-priced part does not), NMB 5,996 -> 7,366;
    # COL11A1 cost 3,199 -> 3,333, NMB -923 -> -627 (negative before and after).
    assert (round(q1, 4), round(c1)) == (0.0751, 1562)
    assert q1 * LAMBDA - c1 == pytest.approx(7366, abs=1)
    q2, c2 = W1.stickler_col11a1(PM.restate(PM.with_(W1.STICKLER_BASE, couple_fellow=0.0)))
    assert (round(q2, 4), round(c2)) == (0.0228, 3333)
    assert q2 * LAMBDA - c2 == pytest.approx(-627, abs=1)
    assert PM.with_(W1.STICKLER_BASE, couple_fellow=0.0)["t2_pen"]["value"] == 0.56


# ── the registry's numbers ─────────────────────────────────────────────────────────────────────────────────────────────────────────
#: name -> (qaly, payer cost, cost charged to the household, individual NMB, payer NMB), costs restated to 2024 dollars
REGISTRY_BASE = {
    # WAS (0.038171, 1472.5148, 2314.9478, 1502.0, 2344.6): 2026-10-15 cost research (second batch), c_counsel $300 -> $160.28 and c_follow_year $400 -> $150.50
    # then (round 2) c_crisis $55,000 (2011) -> $12,634.42 (2024), c_odyssey $5,000 -> $758.67: was (0.038171, -442.7879, 2314.9478, 1502.2, 4259.9)
    # then 2026-10-16 parameter research (u_symp 0.05 -> 0.149 celiac proxy, c_follow_year re-specified for HFI $150.50 -> $278.79, c_confirm
    # $555.60 -> $554.82): was (0.038171, 1437.1961, 2314.9478, 1502.2, 2379.9)
    # then 2026-10-18 (timing): the credit split (symptomatic years credited to every child undiagnosed at the result) and the modern
    # early-exposure share e_first6w 0.55 -> 0.06: was (0.087361, 2349.4001, 2314.9478, 6421.1, 6386.7)
    # then 2026-10-30 research (p_present 0.5 -> 0.598 from the Finnish registry, p_sev 0.05 -> 0.048 tied to it): was (0.209998, 2217.7869,
    # 2458.9824, 18540.8, 18782.0)
    # decision D-038, 2026 dollars (the QALY term x1.18891; 2024 Medicare prices x1.05095, older years restated): was (0.272294, 1813.7748, 2104.2688, 25125.2, 25415.6)
    "hfi": (0.272294, 1906.1908, 2104.2688, 30269.2, 30467.2),
    # WAS (-0.100264, 1301.2564, 0.0, -10026.4, -11327.6): the 2026-10-15 cost research priced c_adjunct_tests (an EU micro-costing
    # converted, $500 -> $136.13) and c_exac (CY2024 Medicare, $2,000 -> $860.72, so less is saved), and q_exac now blends the same
    # sourced admission share (0.003 -> 0.00258)
    # decision D-038, 2026 dollars (the QALY term x1.18891; 2024 Medicare prices x1.05095, older years restated): was (-0.100875, 2860.5925, 0.0, -10087.5, -12948.1)
    "pcd": (-0.100875, 2798.615, 0.0, -11993.2, -14791.8),
    # 2026-10-30 research: effect_per_year 0.01 -> 0.00014 (round 3's hearing chain), u_base 0.85 -> 0.864: was (0.339565, 8290.3032, 0.0,
    # 33956.5, 25666.2); before that 8291.2066, 25665.3: cost_incidental $500 -> $349.69 (2026-10-15, fourth cost batch)
    # decision D-038, 2026 dollars (the QALY term x1.18891; 2024 Medicare prices x1.05095, older years restated): was (-0.001671, 8703.5766, 0.0, -167.1, -8870.7)
    "nf2": (-0.001671, 8953.142, 0.0, -198.7, -9151.9),
    # WAS (-0.117853, 473928.7254, 0.0, -11785.3, -485714.0): c_surv_child priced on the pre-symptomatic schedule, $1,500 -> $157.04
    # then c_confirm priced as a Medicare bundle, $600 -> $675.07 (second batch): was (-0.117853, 461268.4232, 0.0, -11785.3, -473053.7)
    # then c_surv_child, c_confirm and (round 2) c_admin_inf $250 -> $262.56 restated from 2017: was (-0.117853, 461332.2327, 0.0, -11785.3, -473117.6)
    # then 2026-10-16 parameter research (years_over 20 -> 54, wt_child 35 -> 19.2 kg, dose_child 45 -> 47, p_known_usual, a_s_t3, p_ert_t2):
    # was (-0.117853, 460950.7944, 0.0, -11785.3, -472736.1)
    # then 2026-10-18: childhood over-treatment from 2.4 years at child weight, type 3 at its own weight (9.76 kg) and dose (60 U/kg):
    # was (-0.175122, 520564.0653, 0.0, -17512.2, -538076.3)
    # then decision D-011, p_overtreat 0.1 -> 0 (the pediatric guideline treats on signs): was (-0.263301, 631654.929, 0.0, -26330.1, -657985.0)
    # decision D-038, 2026 dollars (the QALY term x1.18891; 2024 Medicare prices x1.05095, older years restated): was (-0.055111, 216716.3381, 0.0, -5511.1, -222227.5)
    "gaucher": (-0.055111, 217477.5084, 0.0, -6552.3, -224029.8),   # was (…464084.495…, -475869.8): c_surv_adult $600 -> $209.00 (fourth cost batch)
    # WAS (0.012877, 2197.4539, 0.0, 1287.7, -909.8): c_kasai priced at CY2024 Medicare DRG 409, $60,000 -> $20,840.84
    # then counseling and laboratory bundles priced (second batch): was (0.012877, 2835.0855, 0.0, 1287.7, -1547.4)
    # then 2026-10-30 research (lifelong surveillance 18 -> 78.4 years, p_nc 0.28 -> 0.275, lt_decrement 0.1 -> 0.09): was (0.012877,
    # 2298.9801, 0.0, 1287.7, -1011.3); before that (…2299.5001…, -1011.8): c_parents $370.40 -> $369.88 (fourth cost batch)
    # then decision D-011, w_kasai 0.5 -> 0.43 (calibrated to the one adjusted estimate): was (0.011884, 4269.6932, 0.0, 1188.4, -3081.2)
    # decision D-038, 2026 dollars (the QALY term x1.18891; 2024 Medicare prices x1.05095, older years restated): was (0.009521, 4345.5564, 0.0, 952.1, -3393.5)
    "alagille": (0.009521, 4538.5793, 0.0, 1131.9, -3406.7),
    "nf1": (0.000675, 421.414, 0.0, 80.3, -341.2),   # 2026-10-18: u_loss_unilateral 0 -> 0.037, p_clinical 1 -> 0.55; was (0.001334, 400.983, 0.0, 133.4, -267.6); was (0.001243, 716.624, 0.0, 124.3, -592.3): 2026-10-16 research, confirm_cost $600 -> $345.22, gt_cost, p_bilateral, horizon
}


@pytest.mark.parametrize("name", sorted(REGISTRY_BASE))
def test_the_registry_base_case_of_each_new_model(name):
    q, _total, h, payer = PM.split(name)
    eq, epayer, eh, eind, epnmb = REGISTRY_BASE[name]
    assert q == pytest.approx(eq, abs=1e-6)
    assert payer == pytest.approx(epayer, abs=0.01)
    assert h == pytest.approx(eh, abs=0.01)
    assert PM.nmb(q, h) == pytest.approx(eind, abs=0.2)           # individual: QALY x the threshold less what the household bears
    assert PM.nmb(q, payer) == pytest.approx(epnmb, abs=0.2)      # payer: QALY x the threshold less the payer cost


def test_the_stickler_cola2a1_base_case_after_the_review():
    q, c = W1.stickler_col2a1(PM.restate(W1.STICKLER_BASE))
    # was (0.0717, 1556.96), 7,172 and 5,615; COL11A1 3,225.95 and -1,159: the cost x1.0327 (2024-priced and older parts x1.05095, the 2026-priced
    # part unmoved), the QALY term x1.18891 with the threshold; the COL11A1 NMB is negative before and after
    assert (round(q, 4), round(c, 2)) == (0.0717, 1607.97)
    assert q * LAMBDA == pytest.approx(8527, abs=1) and q * LAMBDA - c == pytest.approx(6919, abs=1)
    q11, c11 = W1.stickler_col11a1(PM.restate(W1.STICKLER_BASE))
    assert (round(q11, 4), round(c11, 2)) == (0.0207, 3362.01)
    assert q11 * LAMBDA - c11 == pytest.approx(-905, abs=1)


def test_restatement_moves_only_the_figures_whose_costs_carry_a_price_year_other_than_the_price_year():
    """A model's payer cost differs from the author's unrestated run exactly when one of its costs carries a price year other than the
    models' price year. Until decision D-038 that year was 2024, so only Gaucher (c_admin_inf, 2017 dollars) and Alagille (c_lt, 2019
    dollars) moved; in 2026 dollars every model here with a CY2024 Medicare price moves too. WAS HFI and Alagille: HFI's c_crisis, 2011
    dollars, is now a 2024 DRG payment."""
    moved, carries = {}, {}
    for name in ("hfi", "pcd", "nf2", "gaucher", "alagille", "nf1"):
        fn, base, _ = PM.MODELS[name]
        raw = W1._hfi_payer_model(base)[1] if name == "hfi" else fn(base)[1]
        moved[name] = round(PM.split(name)[3] - raw, 2)
        carries[name] = any(p.get("price_year") not in (None, PM.COST_YEAR) for p in base.values())
    # Gaucher 1,739.16 and Alagille -64.02 in 2024 dollars (the Alagille check had been folded into a comment; restored with D-038);
    # Gaucher 3393.37 before decision D-011 (no over-treatment at base), 2692.73 before the childhood over-treatment years (2026-10-18),
    # 2189.78 before the 2026-10-16 research lengthened years_over
    assert moved["gaucher"] == pytest.approx(2500.33, abs=0.05) and moved["alagille"] == pytest.approx(138.95, abs=0.05)
    assert all((moved[k] != 0.0) == carries[k] for k in moved), (moved, carries)


@pytest.mark.parametrize("name", ["hfi", "stickler", "pcd", "nf2", "gaucher", "alagille", "nf1"])
def test_every_price_year_is_stamped_in_the_parameter_and_every_unstated_cost_has_none(name):
    _fn, base, _ = PM.MODELS[name]
    for k, y in PM.PRICE_YEARS[name].items():
        assert base[k].get("price_year") == y, (name, k)
    for k in PM.PRICE_YEAR_UNSTATED[name]:
        assert "price_year" not in base[k], (name, k)


def test_hfi_household_cost_is_charged_to_the_individual_and_never_subtracted_twice():
    """The author's model returns the PAYER cost; the registered function returns payer + household so split() recovers both."""
    q, total, h, payer = PM.split("hfi")
    assert payer == pytest.approx(W1._hfi_payer_model(PM.restate(W1.HFI_BASE))[1], abs=1e-6) and h > 0 and total == pytest.approx(payer + h)
    assert PM.nmb(q, total) == pytest.approx(PM.nmb(q, h) - payer)       # the full-cost line charges both, once


def test_hfi_death_before_diagnosis_is_p_sev_times_the_fatality_of_a_severe_crisis():
    """The HFI statistical finding: p_die is no longer a free parameter; the only fatality figure is 4 of 15 from one 1978 series, and the gnomAD
    depletion bound (19 observed vs 18.28 expected homozygotes) allows a genotype-level death share up to 0.374."""
    b = W1.HFI_BASE
    # p_sev 0.048 since the 2026-10-30 research (it was 0.05)
    assert W1.hfi_implied_p_die(b) == pytest.approx(b["p_sev"]["value"] * b["cfr_sev"]["value"]) == pytest.approx(0.048 * 4 / 15)
    assert b["cfr_sev"]["value"] == pytest.approx(4 / 15)
    assert W1.HFI_GNOMAD_DEPLETION_UPPER_95 == 0.374
    assert W1.hfi_genotype_death_share(b) < W1.HFI_GNOMAD_DEPLETION_UPPER_95
    assert "19 observed versus 18.28 expected" in b["p_present"]["basis"]


# ── held rows ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
HELD = {50: ("carrier_ped_ped050", "unmeasured"), 23: ("carrier_ped_ped023", "causal weight"), 68: ("carrier_ped_ped068", "effect_per_year"),
        81: ("carrier_ped_ped081", "zero in range"), 95: ("carrier_ped_ped095", "assumption-only"), 8: ("carrier_ped_ped008", "avoidable")}


@pytest.mark.parametrize("rank,key,phrase", [(r, k, p) for r, (k, p) in sorted(HELD.items())])
def test_a_held_wave1_model_has_no_engine_row_and_says_why(rank, key, phrase):
    calc = _calc(rank)
    assert calc["status"] == "modelled_not_wired" and calc["not_wired_reason"] and phrase in calc["not_wired_reason"]
    assert "kept as research" in calc["not_wired_reason"]
    assert not {k for k in _keys() if k == key or k.startswith(key + "_")}
    assert calc["outputs"]["incremental_qaly"] is not None and calc["input_research"]          # the research record is kept


def test_the_held_reasons_state_the_numbers_they_rest_on():
    # "p_sev" before the 2026-10-30 research settled it (decision D-005): the diet's utility loss now decides HFI's sign
    assert "u_diet" in _calc(50)["not_wired_reason"] and "p_present" in _calc(50)["not_wired_reason"]
    # Gaucher's two numbers are checked against the model ($474,000 and -0.28 had gone stale before decision D-011 restated them)
    zero = PM.with_(PM.MODELS["gaucher"][1], d_sym=0.0, s_avoid=0.0, s_avoid_ad=0.0, loss_irrev_qaly=0.0)
    assert f"${round(PM.split('gaucher')[3], -3):,.0f} per child" in _calc(81)["not_wired_reason"]
    assert f"the QALY is {PM.split('gaucher', zero)[0]:.2f}" in _calc(81)["not_wired_reason"]
    assert "-0.10" in _calc(23)["not_wired_reason"] and "-0.13" in _calc(23)["not_wired_reason"]
    assert "GALA HR 3.2" in _calc(95)["not_wired_reason"] and "max_age" in _calc(95)["not_wired_reason"]


def test_the_held_zero_benefit_ends_are_what_the_reasons_say():
    def q(name, **kw):
        return PM.split(name, PM.with_(PM.MODELS[name][1], **kw))[0]
    assert q("nf2", effect_per_year=0.0) == pytest.approx(-0.0067, abs=1e-4)
    assert q("nf1", avoidable=0.0) == pytest.approx(-0.001, abs=2e-4)
    assert q("gaucher", d_sym=0.0, s_avoid=0.0, s_avoid_ad=0.0, loss_irrev_qaly=0.0) == pytest.approx(-0.223, abs=0.005)   # -0.431 before decision D-011 (p_overtreat 0); -0.343 before childhood over-treatment (2026-10-18); -0.28 before years_over 20 -> 54
    assert q("pcd", w_causal=0.0) == pytest.approx(-0.1348, abs=1e-4)
    # the zero-benefit end moved from p_sev 0.03 to 0.004 once u_symp took the celiac proxy (2026-10-16); since the 2026-10-18 credit split
    # (symptomatic years credited to every child undiagnosed at the result) a zero crisis risk still leaves a gain, and the benefit is
    # held to zero only when neither crises nor symptomatic years count
    assert q("hfi", p_sev=0.0) > 0 and q("hfi", p_sev=0.0, u_symp=0.0) < 0
    assert q("alagille", w_kasai=0.0) < 0 and q("alagille", hr_kasai=1.0) < 0


def test_stickler_prices_the_col2a1_row_alone_and_holds_col11a1():
    calc = _calc(22)
    assert calc["status"] == "modeled" and calc["lof_only"] is True and calc["max_age"] == 1.0
    assert set(calc["gene_not_wired"]) == {"COL11A1"} and "no engine gate" in calc["gene_not_wired"]["COL11A1"]
    assert calc["genes"] == ["COL2A1", "COL11A1"] and calc["conditional_context"] == "" and calc["require_tokens"] == []
    keys = _keys()
    assert "carrier_ped_ped022_col2a1" in keys and "carrier_ped_ped022_col11a1" not in keys and "carrier_ped_ped022" not in keys
    (row,) = [cv for cv in MT.CARRIER_VALUES if cv.key == "carrier_ped_ped022_col2a1"]
    assert row.lof_only and row.max_age == 1.0 and row.conditional_context == "" and "valued for a result at birth" in row.no_value_at_age_reason
    assert round(row.rows[0][1], 4) == 0.0717 and row.rows[0][2] == 0.0                      # QALY; the individual is charged nothing under full coverage
    assert row.payer_cost == pytest.approx(1607.97, abs=0.01)      # 1,556.96 before the 2026 price year (x1.0327)


def test_the_registry_has_111_conditions_and_the_seven_dossiers_are_merged():
    doc = pr.load()
    assert len(doc["conditions"]) == 111          # the 110 of the evidence map and hereditary hemochromatosis, added 2026-10-13 at the project's request
    for rank in (50, 22, 23, 68, 81, 95, 8):
        c = next(c for c in doc["conditions"] if c["original_rank"] == rank)
        assert c["calculation"]["input_research"]["date"] == "2026-10-12"
        assert (ROOT / "docs" / "research" / "pediatric" / "inputs" / f"ped{rank:03d}.json").exists()
        assert (ROOT / "docs" / "research" / "pediatric" / "wave1" / f"ped{rank:03d}" / "notes.md").exists()
    assert (ROOT / "docs" / "research" / "pediatric" / "wave1" / "ped022" / "col2a1_lof_variants.csv").exists()
    stickler = next(c for c in doc["conditions"] if c["original_rank"] == 22)
    assert stickler["genes"] == ["COL2A1", "COL11A1"] == stickler["calculation"]["genes"]            # COL11A2, COL9A1, COL9A2 are not valued


#: base cases of the nine round-3 models at the commit before wave 1 (54607b5): QALY, payer cost, NMB to the person, full-cost NMB
ROUND3_BASE = {
    "rpe65": (0.3565, 134142.0, 42380, -91762),   # decision D-038, 2026 dollars (the QALY term x1.18891; dated costs restated to 2026): was (0.3565, 134311.07, 35646, -98665); then c_ae $10,000 -> $1,753.47 (round-2 cost research 2026-10-15): was (0.3565, 134610.72, 35646, -98965); before that (0.3565, 136913.55, 35646, -101268): batch-1 research 2026-10-12, c_admin
    "tp53": (0.0244, 23456.29, 2906, -20550),   # 2026 dollars and the registered threshold (was (0.0244, 22422.23, 2445, -19978): cost x1.0461, person NMB x1.1889); earlier: was (0.0244, 22644.87, 2445, -20200): batch-2 research 2026-10-12, counselling_cost
    "gorlin": (0.0302, 1579.28, 3594, 2015),   # 2026 dollars and the registered threshold (was (0.0302, 1595.36, 3023, 1428): cost x0.9899 because the avoided cost is restated more than the program cost, person NMB x1.1889); earlier: then dental_cost_per_year $150 -> $50.50 (round-2 cost research 2026-10-15): was (0.0302, 1783.74, 3023, 1239); before that (0.0302, 2111.17, 3023, 912): batch-3 research 2026-10-12
   
    "marfan": (0.0466, 5628.08, 5542, -86),   # 2026 dollars and the registered threshold (was (0.0466, 5639.33, 4662, -978): cost x0.998, person NMB x1.1889; still payer-negative); earlier: decision D-008, case_fatality 0.30 -> 0.377 with dissection_prediagnosis x 1.43 (0.1068 -> 0.1528): was (0.0241, 5705.79, 2405, -3300); 2026-10-30 research, share_known_family 0.5 -> 0.163 (more children newly surveilled): was (0.0241, 3712.87, 2405, -1307); before that (0.0241, 4224.94, 2405, -1819): batch-3 research 2026-10-12
    "aadc": (5.22, 1168277.08, 620607, -547670),   # decision D-038, 2026 dollars (the QALY term x1.18891; dated costs restated to 2026): was (5.22, 1111636.64, 521995, -589641); then c_odyssey $15,000 -> $4,200 (2013 dollars, restated): was (5.22, 1107834.59, 521995, -585839)
    #   # was (5.22, 1112963.5, 521995, -590968): 2026-10-15 cost research, c_workup $6,000 -> $871.09; before that (5.2172, 1114797.08, 521719, -593078): batch-1, ae_qaly_loss and c_ae
    "pde": (0.0734, -1164.01, 8724, 9888),   # P2.0, 1990-2005 costs on the one CPI index: was (0.0734, -1163.54, 8724, 9887); decision D-038, 2026 dollars (the QALY term x1.18891; dated costs restated to 2026): was (0.0734, -1172.03, 7338, 8510); was (0.0734, -958.84, 7338, 8296): c_dietitian_year $600 -> $329.44 (fourth cost batch)
    #   # was (0.0734, -791.38, 7338, 8129): 2026-10-15 round-2 cost research, c_formula_year, c_arg_year, c_pyr_year
    "chi": (0.0148, 1126.55, 1759, 632),   # decision D-038, 2026 dollars (the QALY term x1.18891; dated costs restated to 2026): was (0.0148, 1141.31, 1479, 338); decision D-011, w_causal 0.4 -> 0.22: was (0.0285, 773.2, 2853, 2080); SIGN MOVED 2026-10-30 (rd_ndi 0.333, delay saturation 11 days, mild decrement 0.06; still held): was (0.0103, 1307.9, 1027, -281). 2026-10-18 CORRECTION: p_onset_after_return matched to the live 34-day result (Kapoor, 5/63 after day 30), not 13 days (6/63); the full-cost sign did NOT move. The 2026-10-16 push showed (0.0127, 1252.23, 1268, 16): was (0.0027, 1484.18, 265, -1219)
      # was (0.0027, 1723.9, 265, -1459): 2026-10-15 cost research, c_counsel $400 -> $160.28 (c_surgery and c_dm_year enter only when p_subtotal_avoided > 0)
    "hht": (0.0116, 8207.29, 1384, -6824),   # decision D-038, 2026 dollars (the QALY term x1.18891; dated costs restated to 2026): was (0.0116, 8206.55, 1164, -7043); decision D-009, cost_early_mgmt_shift $4,000 -> 0 (its benefit share is 0): was (0.0116, 11806.55, 1164, -10643); 2026-10-16 research: PAVM events older (50), less fatal (0.043) and less disabling (0.18 a year), more of them before diagnosis (0.72), fewer known families (0.2): was (0.0191, 9605.07, 1911, -7694)
      # then cost_confirmation_counselling $640 -> $398.61 (second batch): was (0.0191, 9846.46, 1911, -7936)
    #   # was (0.0191, 10616.01, 1911, -8705): 2026-10-15 cost research, cost_sedation $900 -> $142.24 and cost_bavm_treatment $60,000 -> $27,795.93; before that (0.0207, 10842.41, 2069, -8774): batch-2 research 2026-10-12
    "otc": (0.151, 1276.91, 17949, 16672),   # decision D-038, 2026 dollars (the QALY term x1.18891; dated costs restated to 2026): was (0.151, 1225.97, 15097, 13871); SIGN MOVED, decision D-011, early_start_male 0.05 -> 0 (no chronic scavenger for an asymptomatic male): was (0.148, 17632.04, 14802, -2830); F18 2026-10-16: the genetics visit was charged twice to the late-onset and female groups (inside an assumed $700 confirm_cost and again as counselling_cost); confirm_cost is now the labs, $338.90, and every positive pays one visit: was (0.148, 17862.42, 14802, -3060); then cost_crisis_late $40,000 -> $14,516.22 (round 2): was (0.148, 16909.18, 14802, -2107); before that (0.148, 19331.17, 14802, -4529): 2026-10-15 cost research, counselling_cost $300 -> $160.28 and monitor_cost_year $400 -> $150.50
}


@pytest.mark.parametrize("name", sorted(ROUND3_BASE))
def test_a_round3_model_keeps_its_base_case_in_the_shipped_output(name):
    r = json.loads((ROOT / "data" / "pediatric_registry" / "economist_models.json").read_text(encoding="utf-8"))[name]
    assert (r["qaly_per_carrier"], r["payer_cost"], r["nmb_individual"], r["nmb_per_carrier"]) == ROUND3_BASE[name]


def test_the_shipped_output_has_29_models_and_the_wave1_rows_equal_the_functions():
    out = json.loads((ROOT / "data" / "pediatric_registry" / "economist_models.json").read_text(encoding="utf-8"))
    assert len(out) == 29 and {"hfi", "stickler", "pcd", "nf2", "gaucher", "alagille", "nf1"} <= set(out)
    for name in REGISTRY_BASE:
        q, _t, _h, payer = PM.split(name)
        assert out[name]["qaly_per_carrier"] == round(q, 4) and out[name]["payer_cost"] == round(payer, 2)


# ── ranges, turnaround, circular import ──────────────────────────────────────────────────────────────────────────────────────────────
def test_the_turnaround_ratchet_covers_hfi_pcd_and_alagille_without_resetting_the_authors_ranges():
    """Imported after round 2, so the 3-45 day reset never touched them; each keeps the author's own ranges."""
    for model, (param, unit) in {"hfi": ("a_screen", "years"), "pcd": ("a_screen", "years"), "alagille": ("result_day", "days")}.items():
        assert PM.RESULT_DAY_PARAM[model] == (param, unit)
        assert PM.MODELS[model][1][param]["value"] == pytest.approx(PM._result_day_value(unit, PM.RESULT_DAY_US))
        assert "rapid result (13 days)" in PM.SCENARIOS[model]
    assert [r for r in PM.RANGES["alagille"] if r[0] == "result_day"] == [("result_day", 13.0, 75.0)]
    assert [r for r in PM.PSA_RANGES["alagille"] if r[0] == "result_day"] == [("result_day", 13.0, 60.0)]
    assert [r for r in PM.RANGES["hfi"] if r[0] == "a_screen"] == [("a_screen", 3.0 / 365.25, 45.0 / 365.25)]


@pytest.mark.parametrize("first", ["econ.pediatric_models_wave1", "econ.pediatric_models_hh", "econ.pediatric_models"])
def test_either_import_order_works_in_a_fresh_interpreter(first):
    """Whichever module is imported first, the tables are the same: neither satellite imports pediatric_models (2026-11-16).
    Before, importing the hemochromatosis module first failed (KeyError 'hfe' in the research passes), and importing wave 1
    first registered hfe ahead of the wave-1 models."""
    code = (f"import {first}; from econ import pediatric_models as pm; import econ.pediatric_models_wave1 as w; "
            "assert len(pm.MODELS) == 29 and 'stickler' in pm.MODELS and pm.SLOT_META['hfi']['status'] == 'modelled_not_wired'; "
            "assert list(pm.MODELS)[-8:] == ['hfi', 'stickler', 'pcd', 'nf2', 'gaucher', 'alagille', 'nf1', 'hfe'], list(pm.MODELS); "
            "assert pm._RESEARCH_APPLIED and w.HFI_BASE is pm.MODELS['hfi'][1]; print('ok')")
    r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=300)
    assert r.returncode == 0 and r.stdout.strip() == "ok", r.stderr[-600:]


# ── the lof_only gate ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _run_alleles(gene, alleles, age=0.1):
    """(pos, ref, alt, CLNDN, stars, ClinVar MC) findings of one gene, all heterozygous: the decisions and conditional rows."""
    vs = [{"chrom": "12", "pos": a[0], "ref": a[1], "alt": a[2], "gene": gene, "condition": a[3], "significance": "Pathogenic", "stars": a[4],
           "vc": "SNV" if len(a[1]) == len(a[2]) else "Deletion", "is_vus": False, "zygosity": "heterozygous", "mc": a[5] if len(a) > 5 else ""} for a in alleles]
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify(vs, 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person={"sex": "female", "age": age})
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person={"sex": "female", "age": age})
    mt = r["modeled_total"]
    return {x["decision"]: x for x in list(mt.get("decisions", [])) + list(mt.get("conditional", []))}


ROW = "carrier_ped_ped022_col2a1"
_STICKLER_SEDC = "Stickler_syndrome,_type_1|Spondyloepiphyseal_dysplasia_congenita|not_provided"


def test_a_glycine_missense_record_naming_stickler_type_1_and_sedc_does_not_fire_the_row():
    """THE GATE (review F1). ClinVar joins every submitter's trait, so this triple-helix glycine substitution names Stickler type 1; it is a
    dominant-negative SEDC allele, visible at birth, and must not be priced at the haploinsufficiency value."""
    missense = (47_980_000, "C", "T", _STICKLER_SEDC, 2, "missense_variant")
    assert ROW not in _run_alleles("COL2A1", [missense])


@pytest.mark.parametrize("allele", [
    (47_980_029, "G", "A", _STICKLER_SEDC, 2, "nonsense"),                                  # stop-gained, labeled
    (47_980_029, "G", "A", "not_provided", 1, "stop_gained"),                               # stop-gained, no trait named: the consequence decides
    (47_977_101, "C", "T", "Platyspondylic_dysplasia", 1, "splice_donor_variant"),          # canonical splice
    (47_978_678, "AG", "A", "not_provided", 1, ""),                                         # frameshift deletion with no MC: the length rule
    (47_980_009, "C", "CG", "not_provided", 1, "frameshift_variant"),
])
def test_a_loss_of_function_record_fires_the_row_whatever_its_trait_list_names(allele):
    assert ROW in _run_alleles("COL2A1", [allele])


@pytest.mark.parametrize("allele", [
    (47_980_000, "C", "T", _STICKLER_SEDC, 2, "missense_variant"),
    (47_980_100, "CAAG", "C", "Stickler_syndrome,_type_1", 1, "inframe_deletion"),           # an in-frame deletion is not loss of function
    (47_980_200, "C", "T", "Stickler_syndrome,_type_1", 1, "synonymous_variant"),
])
def test_a_non_truncating_record_does_not_fire_the_row(allele):
    assert ROW not in _run_alleles("COL2A1", [allele])


def test_a_refused_first_allele_does_not_hide_a_loss_of_function_second_allele():
    missense = (47_980_000, "C", "T", _STICKLER_SEDC, 3, "missense_variant")           # ranked first by stars
    stop = (47_980_029, "G", "A", "not_provided", 1, "nonsense")
    assert ROW in _run_alleles("COL2A1", [missense, stop])


def test_the_row_is_valued_for_a_result_at_birth_only_and_never_for_col11a1():
    stop = (47_980_029, "G", "A", _STICKLER_SEDC, 2, "nonsense")
    assert ROW in _run_alleles("COL2A1", [stop], age=0.1)
    assert ROW not in _run_alleles("COL2A1", [stop], age=5.0)
    out = _run_alleles("COL11A1", [(103_000_000, "G", "A", "Stickler_syndrome,_type_2", 2, "nonsense")])
    assert not [d for d in out if d.startswith("carrier_ped_ped022")]


def test_lof_only_demands_positive_evidence_and_is_not_the_plain_complement_of_activating_only():
    """DECISION 2026-10-12: `_loss_of_function` lets a length change override a non-truncating ClinVar MC. Right for `activating_only` (the
    error is toward no value), wrong for `lof_only` (it would ADMIT an intronic +4 indel and credit it the type-1 value)."""
    ev = MT._lof_evidence
    assert ev({"mc": "nonsense"}) and ev({"mc": "stop_gained"}) and ev({"mc": "missense_variant,nonsense"}) and ev({"mc": "splice_donor_variant,intron_variant"})
    assert ev({"mc": "", "ref": "AG", "alt": "A"}) and ev({"mc": "", "ref": "C", "alt": "CG"})             # empty MC: the length rule
    assert not ev({"mc": "", "ref": "CAAG", "alt": "C"}) and not ev({"mc": "", "ref": "C", "alt": "T"})       # in-frame, or an SNV with no consequence
    for intronic in ({"mc": "intron_variant", "ref": "CT", "alt": "C"}, {"mc": "intron_variant", "ref": "C", "alt": "CT"},   # c.609+4del, c.654+4dup
                     {"mc": "missense_variant", "ref": "AG", "alt": "A"}, {"mc": "inframe_deletion", "ref": "AG", "alt": "A"}):
        assert MT._loss_of_function(intronic) and not ev(intronic), intronic      # the plain rule admits them; the lof_only rule does not
    assert MT.CarrierValue.__dataclass_fields__["lof_only"].default is False
    assert [cv.key for cv in MT.CARRIER_VALUES if cv.lof_only] == [ROW]                    # no other row changes its default behavior
    assert {cv.key for cv in MT.CARRIER_VALUES if cv.activating_only} and not {cv.key for cv in MT.CARRIER_VALUES if cv.activating_only} & {ROW}


def test_an_intronic_indel_that_the_length_rule_would_admit_does_not_fire_the_row():
    """c.609+4del (GRCh38 12-47996543-CT-C, MC intron_variant, Likely pathogenic, 1 star, 'Stickler syndrome type 1'): +4 is not a canonical splice site."""
    assert ROW not in _run_alleles("COL2A1", [(47_996_543, "CT", "C", "Stickler_syndrome_type_1", 1, "intron_variant")])
    assert ROW in _run_alleles("COL2A1", [(47_996_543, "CT", "C", "Stickler_syndrome_type_1", 1, "")])       # the same alleles with no MC: the length rule decides


# ── the Stickler revisions ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_variant_table_reproduces_the_yield_and_the_penetrance_arithmetic():
    import csv
    rows = list(csv.DictReader(open(ROOT / "docs" / "research" / "pediatric" / "wave1" / "ped022" / "col2a1_lof_variants.csv")))
    summary = json.loads((ROOT / "docs" / "research" / "pediatric" / "wave1" / "ped022" / "col2a1_yield_summary.json").read_text())
    assert len(rows) == summary["admitted_rows_present_in_gnomad_v4"] == 54
    assert sum(int(r["ac_counted_filters_empty"]) for r in rows) == summary["alleles_counted_filters_empty"] == 27
    assert summary["matched_on_exact_vcf_key"] == 54 and summary["indels_among_them"] == 18 and summary["same_54_in_gnomads_own_clinvar_snapshot"]
    assert summary["rows_admitted_by_the_gate"] == 605 and summary["rows_the_plain_loss_of_function_rule_would_add_and_lof_only_refuses"] == ["12-47995870-C-CT (intron_variant)", "12-47996543-CT-C (intron_variant)"]
    assert all(MT._lof_evidence({"mc": r["clinvar_mc"], "ref": r["grch38_vcf_key"].split("-")[2], "alt": r["grch38_vcf_key"].split("-")[3]}) for r in rows)
    assert W1.STICKLER_COL2A1_YIELD == pytest.approx(summary["yield_us_weighted_filters_empty_BASE"], rel=1e-4)
    assert W1.STICKLER_T1_INCIDENCE == pytest.approx(0.8 * 4.58e-5)
    pen = W1.STICKLER_BASE["pen"]["value"]
    assert pen == min(1.0, W1.STICKLER_T1_INCIDENCE / W1.STICKLER_COL2A1_YIELD) == 1.0
    assert summary["pen_ratio_before_cap"] == pytest.approx(1.38, abs=0.005)
    # the other counts the pen text reports
    for y, expect in ((3.387e-5, 1.0), (3.770e-5, 0.972), (3.923e-5, 0.934), (5.17e-5, 0.709), (6.06e-5, 0.605)):
        assert min(1.0, W1.STICKLER_T1_INCIDENCE / y) == pytest.approx(expect, abs=0.002)


def test_the_fellow_eye_of_a_screened_child_uses_the_same_prophylaxis_as_the_first_eye():
    """Review F6: with the coupling, rrr_fellow no longer sets the screened arm's bilateral risk; it matters only to usual care's post-detachment arm."""
    def q(**kw):
        return W1.stickler_col2a1(PM.restate(PM.with_(W1.STICKLER_BASE, **kw)))[0]
    assert q(rrr=0.5, rrr_fellow=0.5, couple_fellow=1.0) == pytest.approx(q(rrr=0.5, rrr_fellow=0.5, couple_fellow=0.0))
    assert q(couple_fellow=1.0) < q(couple_fellow=0.0)                       # rrr 0.77 < rrr_fellow 0.88: the draft over-credited the screened fellow eye
    assert q(couple_fellow=1.0, rrr_fellow=0.0) > q(couple_fellow=1.0, rrr_fellow=0.88) - 0.2 and q(rrr_fellow=0.0) != q(rrr_fellow=0.88)


def test_the_stickler_psa_reaches_the_stated_floors_and_the_one_way_range_contains_it():
    psa = {k: (lo, hi) for k, lo, hi in PM.PSA_RANGES["stickler"]}
    one = {k: (lo, hi) for k, lo, hi in PM.RANGES["stickler"]}
    assert psa["share_unrecognised"] == (0.14, 0.75) and psa["pen"] == (0.5, 1.0) and one["pen"] == (0.25, 1.0) and one["share_unrecognised"] == (0.14, 0.90)


def test_the_stickler_sign_flips_when_two_assumption_level_inputs_sit_at_their_floors():
    """Reported, not hidden (round-3 rule: a labeled assumption that drives the result is kept; AADC and RPE65 were priced while payer-negative)."""
    def payer_nmb(**kw):
        q, c = W1.stickler_col2a1(PM.restate(PM.with_(W1.STICKLER_BASE, **kw)))
        return q * LAMBDA - c, q
    assert payer_nmb()[0] > 5000
    assert payer_nmb(share_unrecognised=0.14)[0] > 0 and payer_nmb(pen=0.5)[0] > 0                   # one at its floor: still positive
    nmb, q = payer_nmb(share_unrecognised=0.14, pen=0.5)
    assert nmb == pytest.approx(-549, abs=2) and q > 0      # was -623 (negative before and after)                                                # both: payer-negative, the person's QALY still positive
    nmb0, q0 = payer_nmb(rrr=0.0, rrr_fellow=0.0)                                                     # the no-efficacy end
    assert q0 == pytest.approx(-0.0057, abs=1e-4) and nmb0 == pytest.approx(-4018, abs=2)      # was -3776


def test_the_stickler_labels_the_review_asked_for():
    b = W1.STICKLER_BASE
    assert "Owner-attested" in b["c_confirm_tests"]["basis"] and "hospital COST" in b["c_rd_surgery"]["basis"] and "SECONDHAND" in b["d_uni"]["basis"]
    assert "1.65-fold" in W1._STICKLER_YIELD_TEXT and "5.8-fold more frequent than the whole expected" not in W1._STICKLER_YIELD_TEXT
    assert "couple_fellow" not in {r[0] for r in PM.RANGES["stickler"]}                                # structural switch, not ranged
    assert PM.sources_of(b["yield_col2a1"]["basis"]) and PM.sources_of(b["pen"]["basis"])


def test_a_per_gene_row_lists_its_own_payer_cost_not_the_yield_weighted_mean():
    """The calculation-level payer cost of a by-gene model is the yield-weighted mean of its genes, a reporting average no row prices; the row's
    'payer cost per carrier identified' input printed it ($2,086 beside COL2A1's $1,557) until 2026-10-12."""
    for key in ("carrier_ped_ped022_col2a1", "carrier_ped_ped018_eng", "carrier_ped_ped018_smad4", "carrier_ped_ped066_sufu"):
        (cv,) = [c for c in MT.CARRIER_VALUES if c.key == key]
        listed = [i.value for i in cv.extra_inputs if i.name.startswith("payer cost per carrier")]
        assert listed == [pytest.approx(cv.payer_cost)], key


# ── the COL2A1 row's own sensitivity analysis (tools/pediatric_stickler_col2a1_analysis.py) ──────────────────────────────────────────────
@pytest.fixture(scope="module")
def col2a1_analysis():
    sys.path.insert(0, str(ROOT))
    from tools import pediatric_stickler_col2a1_analysis as tool
    return tool.analysis()


def test_the_shipped_col2a1_analysis_is_what_the_tool_computes(col2a1_analysis):
    shipped = json.loads((ROOT / "docs" / "research" / "pediatric" / "wave1" / "ped022" / "col2a1_analysis.json").read_text())
    assert col2a1_analysis == shipped


def test_the_numbers_the_notes_report_for_the_col2a1_row(col2a1_analysis):
    a = col2a1_analysis
    assert a["base_revised"] == {"qaly": 0.0717, "payer_cost": 1607.97, "individual_nmb": 8527, "payer_nmb": 6919}      # was 1556.96, 7172, 5615
    assert a["author_draft"]["qaly"] == 0.0751 and a["author_draft"]["payer_nmb"] == 7366      # was 5996 (draft at $100,000 and 2024 dollars)
    assert a["zero_efficacy"] == {"qaly": -0.0057, "payer_cost": 3341.96, "individual_nmb": -676, "payer_nmb": -4018}      # was 3206.87, -569, -3776
    be = a["break_even_payer_nmb_zero"]
    assert (round(be["rrr"], 3), round(be["share_unrecognised"], 3), round(be["pen"], 3), round(be["p_rd"], 3), round(be["p_poor_eye"], 3),
            round(be["uptake_pro"], 3)) == (0.317, 0.08, 0.37, 0.174, 0.135, 0.187)      # was (0.338, 0.089, 0.405, 0.19, 0.147, 0.197): a higher threshold needs less efficacy to break even
    assert round(a["break_even_efficacy_scale_qaly_zero"], 3) == 0.058
    assert round(a["break_even_qaly_zero"]["rrr"], 3) == 0.144 and round(a["break_even_qaly_zero"]["share_unrecognised"], 3) == 0.033
    j = a["joint_floors"]
    assert j["share_unrecognised 0.14 and pen 0.5"]["payer_nmb"] == -549 and j["share_unrecognised 0.14 and pen 0.5"]["individual_nmb"] == 671      # was -623, 564
    assert j["share_unrecognised 0.14 and pen 0.605"]["payer_nmb"] == -226 and j["pen 0.26"]["payer_nmb"] == -1205      # were -346, -1363
    assert j["share_unrecognised 0.14"]["payer_nmb"] == 988 and j["pen 0.5"]["payer_nmb"] == 1430      # were 697, 900
    assert j["PSA pessimistic corner"]["qaly"] == -0.0005 and j["PSA pessimistic corner"]["payer_nmb"] == -1218      # was -1180
    p = a["psa"]
    # since 2026-10-30 the fellow-eye prophylaxis range stops at its sourced ceiling, 0.381 (it ran to 0.8): was 0.951, (-435, 4222,
    # 12544), with pen third
    assert (p["n"], p["seed"], p["p_qaly_positive"], p["p_payer_nmb_positive"]) == (20000, 20261012, 1.0, 0.976)      # p_payer_nmb_positive was 0.963
    assert (p["payer_nmb_p2_5"], p["payer_nmb_mean"], p["payer_nmb_p97_5"]) == (18, 5761, 16172)      # was (-242, 4612, 13381): the 2.5th percentile CHANGES SIGN, -242 -> +18
    assert list(p["variance_share_qaly"])[:3] == ["share_unrecognised", "p_poor_eye", "d_bil"]
