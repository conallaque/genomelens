# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The thin adapter between the newborn MSUD/IEM model (`econ/program/newborn_iem.py`) and the independent oracle (`_newborn_iem_oracle.py`).

The oracle was written from the papers before this adapter was; the adapter reads the model only through its public results (`run()`, `inputs()`, `val()` and a few of its functions) and turns them into the
oracle's claims. It states, from the model's own code, the conventions the model uses where the papers leave them open: discounted life years from the engine's trapezoidal life table with mid-year timing, both
sexes weighted equally, from birth, to the end of the table.

`claim_sets()` yields one labeled claims dictionary for every combination the model prints (an arm, a panel-sensitivity scenario, a gain per extra case, a threshold). `constants_compared()` lists every typed
constant of the model beside the oracle's own transcription of the same table. Neither is in the product: this file imports the model and is imported by tests only.
"""
from __future__ import annotations

from typing import Any

from tests.unit import _newborn_iem_oracle as oracle

#: the second-heel-puncture total Martens prints (Table 3, p. 6) and its components (EUR: screener, set for the dried blood spot, analysis by the laboratory, medical advisor)
MARTENS_HEEL_PUNCTURE = {"screener": 26.0, "dbs_set": 3.0, "laboratory": 94.0, "medical_advisor": 150.0, "printed_total": 272.0}
#: the false-positive MSUD work-up (Martens Table 5, p. 7), EUR: medical advisor, GP visit, metabolic pediatrician and tests; and the printed total
MARTENS_MSUD_WORKUP = {"medical_advisor": 150.0, "gp": 29.0, "metabolic_visit_and_tests": 2001.0, "printed_total": 2180.0}
#: Martens section 3.4 and p. 2: MSUD false positives before and after the Xle/Phe ratio over 2.5 years, and the births a year
MARTENS_MSUD_COUNTS = {"before": 17, "after": 4, "years": 2.5, "births_per_year": 170_000, "printed_saving_eur_per_year": 11_336.0}

MSUD_SCENARIOS = ("Chen's one MSUD case", "the group's panel sensitivity", "best case")


def _model():
    from econ.program import newborn_iem as nm
    return nm


def conventions(nm=None) -> dict[str, Any]:
    """The model's frame and the conventions its life years use (read from `life_expectancy` and the engine's `life_years`)."""
    nm = nm or _model()
    return {"discount_rate": nm.val("discount_rate"), "lam": nm.val("wtp"), "sex": "both", "timing": "mid", "horizon_years": None,
            "infancy": "birth", "n_births": nm.N}


def _q(nm) -> float:
    lost, total = nm.val("qc_fail")
    return lost / total


def _threshold(nm, arm: dict[str, Any], key: str) -> dict[str, float]:
    t = arm["thresholds"][key]
    return {"lam": t["lambda"], "d_qaly": arm["delta_qalys"], "d_cost_other": arm["delta_cost"], "n": float(nm.N), "q_fail": _q(nm),
            "repeat_share": 1.0, "redraw_other": nm.val("c_redraw"), "c_star": t["price"]}


def _bessey_block(nm) -> dict[str, Any]:
    life = nm.life_expectancy(nm.val("discount_rate"))
    out: dict[str, Any] = {}
    for name, subtype in (("classic", "classic"), ("intermediate", "variant")):
        out[name] = {"quality_factor_early": nm.case_qalys(subtype, "early") / life, "quality_factor_late": nm.case_qalys(subtype, "late") / life,
                     "delta_q_case": nm.gain(subtype)}
    classic, variant = nm.val("msud_classic_cases"), nm.val("msud_variant_cases")
    out["classic_share"] = classic / (classic + variant)
    out["classic_share_basis"] = "Mengler 2024: 22 classic and 11 variant cases among 33 screen-detected cases (German cohort)"
    out["uses_table1_lifetime_levels"] = False
    return out


def _rules_block(nm, run: dict[str, Any], overlap: str) -> dict[str, Any]:
    g = run["group"]
    k = g["counts"]
    arms = g["arms"]
    msms_den = sum(nm.val("group_msms_fp_tn"))
    panel_den = sum(nm.val("group_panel_fp_tn"))

    def rule(arm: dict[str, Any], denominator: int | None) -> dict[str, Any]:
        out = {"sensitivity": arm["true_positives"] / k["cases"], "false_positives_per_100k": arm["false_positives"] / k["unaffected"] * 100_000}
        if denominator is not None:
            out["fp_denominator"] = denominator
        return out

    return {"msms": rule(arms["A0"][overlap], msms_den), "either": rule(arms["A1"][overlap], msms_den), "both": rule(arms["A2"][overlap], panel_den),
            "panel": rule(arms["A3"][overlap], panel_den)}


def claim_sets() -> list[tuple[str, dict[str, Any]]]:
    """Every combination the model prints, as a labeled claims dictionary for `oracle.compare`."""
    nm = _model()
    run = nm.run()
    conv = conventions(nm)
    base = {"conventions": conv, "bessey": _bessey_block(nm)}
    sets: list[tuple[str, dict[str, Any]]] = [("frame: rules (the model's default overlap), outcomes", {**base, "rules": _rules_block(nm, run, "none")}),
                                              ("frame: rules at complete overlap (the model's other outer bound)", {"conventions": conv, "rules": _rules_block(nm, run, "all")})]
    keys = ("base", *(f"{int(t)}" for t in nm.THRESHOLDS))

    # the MSUD slice: every panel-sensitivity scenario, timing and panel arm, at every threshold
    cases = run["cases"]
    total_cases = cases["classic"] + cases["variant"]
    for scenario in run["msud"]:
        for arm in scenario["arms"]:
            if arm["arm"] == "A0p" or arm["arm"] == "A0":
                continue
            for key in keys:
                block: dict[str, Any] = {"threshold": _threshold(nm, arm, key)}
                if arm["arm"] in ("A1", "A2"):
                    extra = arm["delta_early"]
                    block["panel_only_share"] = extra / total_cases
                    block["share_basis"] = (f"{scenario['label']}: the cases MS/MS misses (Mengler 2024: 2 of 11 variant cases, 0 of 22 classic) times the panel sensitivity "
                                            f"{scenario['sensitivity']:.4g}")
                    block["incidence_per_100k"] = total_cases
                    if extra > 0:
                        block["delta_q_case"] = arm["delta_qalys"] / extra
                sets.append((f"MSUD, {scenario['label']}, in time {scenario['in_time']}, {arm['arm']}, threshold {key}", {"conventions": conv, "msud": block}))

    # the wider group: every gain per extra case, overlap and arm, at every threshold
    for row in run["group"]["by_gain"]:
        for arm_name, variants in row["arms"].items():
            for overlap, arm in variants.items():
                if arm_name == "A0":
                    continue
                for key in keys:
                    label = f"group, gain {row['g']:.4g}, {arm_name}, overlap {overlap}, threshold {key}"
                    if arm_name == "A1":
                        sets.append((label, {"conventions": conv, "iem_slice": {"incremental_cases_per_100k": arm["delta_early"], "threshold": _threshold(nm, arm, key)}}))
                    else:
                        sets.append((label, {"conventions": conv, "threshold": _threshold(nm, arm, key)}))
    return sets


def constants_compared() -> list[tuple[str, Any, Any]]:
    """(name, the oracle's transcription, the model's typed constant): equal pairs are two sessions' independent readings of one table."""
    nm = _model()
    t3 = oracle.CHEN_TABLE3
    ms, panel = t3["biochemical"]["aa_oa_fao"]["counts"], t3["genetic"]["aa_oa_fao"]["counts"]            # inconclusive, tn, tp, fp, fn
    joint = oracle.derived_joint()
    sym, scr = ("classic", "symptomatic"), ("classic", "screen")
    pairs = [
        ("Chen Table 3, MS/MS: true positives, false negatives", (ms[2], ms[4]), nm.val("group_msms_tp_fn")),
        ("Chen Table 3, MS/MS: false positives, true negatives", (ms[3], ms[1]), nm.val("group_msms_fp_tn")),
        ("Chen Table 3, panel: true positives, false negatives", (panel[2], panel[4]), nm.val("group_panel_tp_fn")),
        ("Chen Table 3, panel: false positives, true negatives", (panel[3], panel[1]), nm.val("group_panel_fp_tn")),
        ("Chen Table 2, joint detection: both, MS/MS only, panel only", (joint.both, joint.ms_only, joint.panel_only), nm.val("group_joint")),
        ("Chen, cases found by either test", oracle.AA_CASES, nm.val("group_cases")),
        ("Chen, conclusive results on both tests", oracle.AA_CONCLUSIVE, nm.val("group_conclusive")),
        ("Chen p. 4, panel results lost to quality control, newborns recruited", (oracle.CHEN_PANEL_QC_FAILED, oracle.CHEN_RECRUITED), nm.val("qc_fail")),
        ("Bessey Table 2, utilities", oracle.BESSEY_UTILITY, nm.val("utilities")),
        ("Bessey Table 2, classic found by screening", oracle.BESSEY_SHARES[("classic", "screen")], nm.val("shares_classic_early")),
        ("Bessey Table 2, classic found by symptoms", oracle.BESSEY_SHARES[("classic", "symptomatic")], nm.val("shares_classic_late")),
        ("Bessey Table 2, intermediate found by screening", oracle.BESSEY_SHARES[("intermediate", "screen")], nm.val("shares_variant_early")),
        ("Bessey Table 2, intermediate found by symptoms", oracle.BESSEY_SHARES[("intermediate", "symptomatic")], nm.val("shares_variant_late")),
        ("Bessey p. 6, classic first-month mortality: screening, symptoms", (oracle.BESSEY_FIRST_MONTH_MORTALITY[scr], oracle.BESSEY_FIRST_MONTH_MORTALITY[sym]), nm.val("mortality_classic")),
        ("Bessey Table 1, MSUD lifetime QALYs: no screening, screening, incremental", (14.17, 24.73, oracle.BESSEY_DELTA_QALY_CASE_TABLE1), nm.val("bessey_printed")),
        ("Martens, MSUD false positives before the Xle/Phe ratio: cases, years, births a year",
         (MARTENS_MSUD_COUNTS["before"], MARTENS_MSUD_COUNTS["years"], MARTENS_MSUD_COUNTS["births_per_year"]), nm.val("fp_msud_old")),
        ("Martens, MSUD false positives after the ratio: cases, years, births a year",
         (MARTENS_MSUD_COUNTS["after"], MARTENS_MSUD_COUNTS["years"], MARTENS_MSUD_COUNTS["births_per_year"]), nm.val("fp_msud_new")),
        ("the engine's willingness to pay", oracle.WTP_ENGINE, nm.val("wtp")),
        ("the owner's four thresholds", tuple(w for w in oracle.WTP_NAMED if w != oracle.WTP_ENGINE), nm.THRESHOLDS),
    ]
    return pairs


def martens_checks() -> dict[str, tuple[float, float]]:
    """(oracle's figure, figure to compare) for what Martens prints and what is built from it, in euros unless it says otherwise."""
    w, h, c = MARTENS_MSUD_WORKUP, MARTENS_HEEL_PUNCTURE, MARTENS_MSUD_COUNTS
    nm = _model()
    redraw = h["screener"] + h["dbs_set"] + h["medical_advisor"]
    return {
        "MSUD work-up: its three components against the printed total (Table 5)": (w["medical_advisor"] + w["gp"] + w["metabolic_visit_and_tests"], w["printed_total"]),
        "MSUD saving a year: 13 avoided in 2.5 years at EUR 2,180 against the printed EUR 11,336": ((c["before"] - c["after"]) / c["years"] * w["printed_total"], c["printed_saving_eur_per_year"]),
        "heel puncture: its four components against the printed total of EUR 272 (Table 3)": (h["screener"] + h["dbs_set"] + h["laboratory"] + h["medical_advisor"], h["printed_total"]),
        "redraw without the laboratory: its three components against the printed total less EUR 94": (redraw, h["printed_total"] - h["laboratory"]),
        "the model's two euro-to-dollar factors (the redraw and the work-up) against each other": (nm.val("c_redraw") / redraw, nm.val("c_fp") / w["printed_total"]),
    }


def independent_numbers() -> dict[str, float]:
    """The model's headline numbers rebuilt from the papers' printed counts (the oracle's constants), Sontag's and Mengler's counts as the model types them, and the model's three priced inputs only
    (the confirmation bundle, the false-positive work-up and the redraw, which no paper in hand prices in dollars). No function of the model is called except `val` for those inputs."""
    nm = _model()
    n = float(oracle.PER)
    rate = oracle.ENGINE_DISCOUNT
    declared = {"sex": "both", "timing": "mid", "horizon_years": None, "infancy": "birth"}
    life, life15 = oracle.discounted_life_years(rate, **declared), oracle.discounted_life_years(oracle.BESSEY_DISCOUNT, **declared)
    inc = nm.val("msud_cases_counted") / nm.val("msud_births_counted")
    c, v = nm.val("msud_classic_cases"), nm.val("msud_variant_cases")
    n_classic, n_variant = n * inc * c / (c + v), n * inc * v / (c + v)
    s_variant = 1.0 - nm.val("msms_missed_variant") / v
    q = oracle.CHEN_QC_FAILURE_RATE
    c_confirm, c_fp, c_redraw = nm.val("c_confirm"), nm.val("c_fp"), nm.val("c_redraw")
    panel_level = n * q * c_redraw
    out: dict[str, float] = {"life_3": life, "life_1_5": life15, "n_classic": n_classic, "n_variant": n_variant}
    for subtype, phenotype in (("classic", "classic"), ("variant", "intermediate")):
        out[f"q_{subtype}_early"] = life * oracle.quality_factor(phenotype, "screen")
        out[f"q_{subtype}_late"] = life * oracle.quality_factor(phenotype, "symptomatic")
        out[f"gain_{subtype}"] = life * oracle.delta_quality_factor(phenotype)
        out[f"gain_{subtype}_1_5"] = life15 * oracle.delta_quality_factor(phenotype)
    out["bessey_increment_1_5"] = (c * out["gain_classic_1_5"] + v * out["gain_variant_1_5"]) / (c + v)
    out["bessey_screened_1_5"] = life15 * (c * oracle.quality_factor("classic", "screen") + v * oracle.quality_factor("intermediate", "screen")) / (c + v)
    out["bessey_unscreened_1_5"] = life15 * (c * oracle.quality_factor("classic", "symptomatic") + v * oracle.quality_factor("intermediate", "symptomatic")) / (c + v)
    # the MSUD best case for the panel: every case MS/MS misses is found, in time
    extra = n_variant * (1.0 - s_variant)
    d_q, d_c = extra * out["gain_variant"], extra * c_confirm
    out.update({"msud_extra_cases": extra, "msud_dq": d_q, "msud_dc": d_c, "panel_level_cost": panel_level, "redraw_per_birth": q * c_redraw})
    out["msud_price_120000"] = (120_000.0 * d_q - d_c - panel_level) / (n * (1.0 + q))
    out["msud_price_150000"] = (150_000.0 * d_q - d_c - panel_level) / (n * (1.0 + q))
    out["msud_ceiling_120000"] = (120_000.0 * d_q - d_c) / n
    out["msud_icer_at_zero"] = (d_c + panel_level) / d_q
    # Martens: the Xle/Phe ratio
    old, new = MARTENS_MSUD_COUNTS["before"], MARTENS_MSUD_COUNTS["after"]
    per_n = lambda cases: cases / (MARTENS_MSUD_COUNTS["years"] * MARTENS_MSUD_COUNTS["births_per_year"]) * n  # noqa: E731
    out.update({"fp_old": per_n(old), "fp_new": per_n(new), "a0p_saving": (per_n(old) - per_n(new)) * c_fp})
    # the wider group as Chen counted it, scaled to 100,000 births
    j = oracle.derived_joint()
    n_group = n * oracle.AA_CASES / oracle.AA_CONCLUSIVE
    n_unaffected = n - n_group
    f_ms, f_panel = j.ms_fp / j.unaffected, j.panel_fp / j.unaffected
    extra_group = n_group * j.panel_only / oracle.AA_CASES
    d_fp = n_unaffected * f_panel                                       # the flowchart's derived overlap of zero: the panel adds all seven per 29,431
    d_c_group = extra_group * c_confirm + d_fp * c_fp
    out.update({"group_cases": n_group, "group_unaffected": n_unaffected, "group_fp_a0": n_unaffected * f_ms, "group_fp_a1": n_unaffected * (f_ms + f_panel),
                "group_extra": extra_group, "group_dfp": d_fp, "group_dc": d_c_group})
    out["group_gstar_120000"] = (d_c_group + panel_level) / (120_000.0 * extra_group)
    out["group_icer_classic_gain"] = (d_c_group + panel_level) / (extra_group * out["gain_classic"])
    out["group_price_120000_at_classic_gain"] = (120_000.0 * extra_group * out["gain_classic"] - d_c_group - panel_level) / (n * (1.0 + q))
    return out
