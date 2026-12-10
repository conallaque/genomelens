# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Independent oracle for a newborn gene-panel model of maple syrup urine disease (MSUD) and other inborn errors of metabolism.

Written from the printed numbers of two owner-supplied papers, without reading the model it checks, and it imports
nothing from the engine: an oracle that shared the model's code would agree with it by construction. Standard
library only. Every constant names its paper, table and page. A value computed here from those constants is DERIVED;
the one quantity the papers do not print, the overlap of the two tests' false-positive sets, is derived from the
flowchart's counts and kept beside Chen's outer bounds.

    Chen    Chen T et al., JAMA Netw Open 2023;6(9):e2331162 (doi 10.1001/jamanetworkopen.2023.31162): a gene panel
            run beside biochemical screening on 29,601 newborns in China. Pages are the PDF's printed pages.
    Bessey  Bessey A et al., Int J Neonatal Screen 2020;6:93 (doi 10.3390/ijns6040093): cost-effectiveness of adding
            five disorders, MSUD among them, to the UK tandem mass spectrometry (MS/MS) program.

Three parts, each checkable on its own:
  1. Referral rules (Chen): sensitivity and false positives for MS/MS alone, the panel alone, "refer if either is
     positive" and "refer only if both are".
  2. Per-case outcomes (Bessey Table 2) at the engine's 3% discount rate. What the paper fixes (state shares, first-month
     mortality, utilities) is exact. What it leaves to conventions (life table, sex mix, timing within the year, horizon)
     is a parameter, and a claim is compared with the band those conventions span, or exactly when it declares them.
  3. The threshold panel price: the price per infant screened at which net monetary benefit is zero, with the QALY
     term only (no lifetime cost offsets: none is printed at 3%), and a ceiling from Chen's two incremental cases.

`compare(claims)` checks a model's declared outputs against all three. The claims schema is in `CLAIMS_SCHEMA`.
Run `python tests/unit/_newborn_iem_oracle.py CLAIMS.json` to check a claims file, or add `--reference` to print the
claims the oracle itself would make.
"""
from __future__ import annotations

import argparse
import csv
import functools
import itertools
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

# ---------------------------------------------------------------------------------------------------------------------
# Chen 2023: counts the paper prints
# ---------------------------------------------------------------------------------------------------------------------

# Cohort (Chen p2 and p4).
CHEN_RECRUITED = 29_989
CHEN_PANEL_QC_FAILED = 388                     # p4: failed the panel's quality control
CHEN_ELIGIBLE = 29_601                         # p4: had both screening results
CHEN_QC_FAILURE_RATE = CHEN_PANEL_QC_FAILED / CHEN_RECRUITED          # DERIVED: 1.29%
CHEN_FIRST_PASS_POSITIVE = 820                 # p4
CHEN_FAMILIES_PHASED = 55                      # p4: parents sampled for newborns with two variants in a recessive gene
CHEN_CIS_CARRIERS = 7                          # p4: of those 55, found to carry both variants on one chromosome
CHEN_INCONCLUSIVE_BIOCHEMICAL_AA = 146         # Table 3 (p6): includes positives lost to follow-up
CHEN_INCONCLUSIVE_PANEL_AA = 1                 # Table 3 (p6)

# Table 2 (p5): (detected by both tests, undetected by biochemical screening, undetected by the panel, all).
CHEN_TABLE2_GROUPS = {
    "g6pd": (318, 10, 0, 328),
    "g6pd_male": (272, 10, 0, 282),
    "g6pd_female": (46, 0, 0, 46),
    "ch_and_isolated_htt": (10, 8, 76, 94),
    "congenital_hypothyroidism": (4, 2, 24, 30),
    "isolated_htt": (6, 6, 52, 64),
    "aa_oa_fao": (15, 2, 6, 23),
}
CHEN_TABLE2_TOTALS = (343, 20, 82, 445)
# The amino acid, organic acid and fatty acid oxidation disorders row by row (Table 2, p5), same column order.
CHEN_TABLE2_AA_OA_FAO = {
    "methylmalonic acidemia, cblC type": (4, 1, 0, 5),
    "primary carnitine deficiency": (4, 0, 1, 5),
    "phenylketonuria": (3, 0, 0, 3),
    "isobutyryl-CoA dehydrogenase deficiency": (1, 0, 1, 2),
    "short-chain acyl-CoA dehydrogenase deficiency": (1, 0, 1, 2),
    "medium-chain acyl-CoA dehydrogenase deficiency": (1, 0, 0, 1),
    "methylmalonic acidemia, cblA type": (1, 0, 0, 1),
    "carnitine palmitoyltransferase II deficiency": (0, 0, 1, 1),
    "maple syrup urine disease, type II": (0, 0, 1, 1),
    "multiple acyl-CoA dehydrogenase deficiency": (0, 0, 1, 1),
    "citrin deficiency": (0, 1, 0, 1),
}

# The flowchart (Figure, p4).
CHEN_FIGURE = {
    "eligible": 29_601, "excluded_quality_control": 388, "panel_positive": 813, "lost_to_follow_up": 16,
    "followed_up": 797, "positive_on_both": 343, "positive_on_panel_only": 454,
    "unaffected": 395, "unaffected_g6pd": 361, "unaffected_ch_htt": 21, "unaffected_aa_oa_fao": 7,
    "unaffected_panel_only_disorders": 6,
    "affected": 402, "affected_g6pd": 328, "affected_ch_htt": 18, "affected_aa_oa_fao": 17,
    "affected_panel_only_disorders": 39,
    # of the affected, the number the biochemical test did not detect: G6PD, CH/HTT, AA/OA/FAO (the panel-only
    # disorders have no biochemical test, so all 39 count as undetected by it)
    "missed_by_biochemical": {"g6pd": 10, "ch_htt": 8, "aa_oa_fao": 2},
}

# Table 3 (p6): per (test, group), the counts and the printed percentages, each as (estimate, lower, upper).
# Counts: inconclusive, true negative, true positive, false positive, false negative.
_P = "printed"
CHEN_TABLE3 = {
    "biochemical": {
        "g6pd_male": {"counts": (0, 13_343, 272, 40, 10), _P: {
            "sensitivity": (96.45, 93.59, 98.06), "specificity": (99.70, 99.59, 99.78),
            "ppv": (87.18, 83.01, 90.44), "fnr": (3.55, 1.94, 6.41)}},
        "g6pd_female": {"counts": (2, 12_601, 46, 36, 0), _P: {
            "sensitivity": (100.0, 92.29, 100.0), "specificity": (99.72, 99.61, 99.80),
            "ppv": (56.10, 45.33, 66.33), "fnr": (0.0, 0.0, 7.71)}},
        "g6pd_all": {"counts": (2, 25_962, 318, 76, 10), _P: {
            "sensitivity": (96.95, 94.48, 98.33), "specificity": (99.71, 99.64, 99.77),
            "ppv": (80.71, 76.52, 84.30), "fnr": (3.05, 1.67, 5.52)}},
        "aa_oa_fao": {"counts": (146, 29_055, 21, 376, 2), _P: {
            "sensitivity": (91.30, 73.20, 97.58), "specificity": (98.72, 98.59, 98.84),
            "ppv": (5.29, 3.49, 7.95), "fnr": (8.70, 2.42, 26.80)}},
    },
    "genetic": {
        "g6pd_male": {"counts": (0, 13_381, 282, 2, 0), _P: {
            "sensitivity": (100.0, 98.66, 100.0), "specificity": (99.99, 99.95, 100.00),
            "ppv": (99.30, 97.48, 99.81), "fnr": (0.0, 0.0, 1.34)}},
        "g6pd_female": {"counts": (0, 12_278, 46, 359, 0), _P: {
            "sensitivity": (100.0, 92.29, 100.0), "specificity": (97.16, 96.86, 97.44),
            "ppv": (11.36, 8.63, 14.82), "fnr": (0.0, 0.0, 7.71)}},
        "g6pd_all": {"counts": (0, 25_677, 328, 361, 0), _P: {
            "sensitivity": (100.0, 98.84, 100.0), "specificity": (98.61, 98.46, 98.75),
            "ppv": (47.61, 43.90, 51.34), "fnr": (0.0, 0.0, 1.16)}},
        "aa_oa_fao": {"counts": (1, 29_424, 17, 7, 6), _P: {
            "sensitivity": (73.91, 53.53, 87.45), "specificity": (99.98, 99.96, 99.99),
            "ppv": (70.83, 50.83, 85.08), "fnr": (26.09, 12.55, 46.47)}},
    },
}
CHEN_G6PD_NOT_TESTED_BIOCHEMICALLY = 3_233     # Table 3 footnote a: one hospital did not run the G6PD assay
CHEN_G6PD_UNKNOWN_SEX_TRUE_NEGATIVES = 18      # Table 3 footnote b

# MS/MS is the biochemical test for the amino acid, organic acid and fatty acid oxidation (AA/OA/FAO) group.
AA_CASES = 23                                  # Table 2: all AA/OA/FAO patients, found by at least one test
AA_UNAFFECTED = 29_055 + 376                   # DERIVED: true negatives plus false positives (identical in both columns)
AA_CONCLUSIVE = 29_454                         # DERIVED: AA_CASES + AA_UNAFFECTED; both columns' counts sum to it
PER = 100_000


# ---------------------------------------------------------------------------------------------------------------------
# Intervals
# ---------------------------------------------------------------------------------------------------------------------

Z95 = 1.959964


def wilson_interval(k: int, n: int, z: float = Z95) -> tuple[float, float]:
    """Wilson score interval for k of n, as fractions. Chen's printed intervals reproduce with it (see the tests)."""
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


def _bisect(f, lo: float, hi: float, steps: int = 200) -> float:
    flo = f(lo)
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if (f(mid) > 0) == (flo > 0):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def poisson_exact_interval(k: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact (Garwood) interval for a Poisson count, by bisection on the distribution function."""
    def cdf(x: int, mu: float) -> float:
        term = math.exp(-mu)
        total = term
        for i in range(1, x + 1):
            term *= mu / i
            total += term
        return total

    upper = _bisect(lambda mu: cdf(k, mu) - alpha / 2.0, 1e-9, 10.0 * (k + 10))
    lower = 0.0 if k == 0 else _bisect(lambda mu: (1.0 - cdf(k - 1, mu)) - alpha / 2.0, 1e-9, 10.0 * (k + 10))
    return (lower, upper)


def rates(tp: int, fp: int, tn: int, fn: int) -> dict[str, float]:
    """Sensitivity, specificity, positive predictive value and false-negative rate from a 2-by-2 table, as fractions."""
    return {"sensitivity": tp / (tp + fn), "specificity": tn / (tn + fp), "ppv": tp / (tp + fp), "fnr": fn / (tp + fn)}


# ---------------------------------------------------------------------------------------------------------------------
# Part 1: referral rules from Chen's AA/OA/FAO counts
# ---------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class AaJoint:
    """The AA/OA/FAO joint table of MS/MS and the panel. Cases are the 23 found by at least one test, so the number
    missed by both is not observable and is not in the table."""
    both: int
    ms_only: int
    panel_only: int
    ms_fp: int
    panel_fp: int
    fp_overlap: int           # unaffected infants positive on both tests
    unaffected: int


def flowchart_chain() -> dict[str, int]:
    """The two links that fix the false-positive overlap. DERIVED from Chen's Figure (p4) and Table 2 (p5).

    Link 1: the Figure counts 343 followed-up infants positive on both the biochemical screen and the panel, and Table 2
    counts 343 affected infants detected by both. Every infant positive on both was therefore affected, so no unaffected
    infant was positive on both tests.
    Link 2: 454 infants were positive on the panel only; 59 of them were affected (10 + 8 + 2 + 39), leaving 395, which is
    exactly the Figure's count of unaffected infants. Every unaffected panel-positive infant sat in the panel-only box.
    Caveats: 16 panel-positive infants were lost to follow-up and are outside the 797; one panel result and 146 MS/MS
    results in the AA/OA/FAO group were inconclusive; the Figure's biochemical screen is all three tests, not MS/MS alone.
    """
    f = CHEN_FIGURE
    missed = sum(f["missed_by_biochemical"].values()) + f["affected_panel_only_disorders"]
    return {
        "unaffected_positive_on_both": f["positive_on_both"] - CHEN_TABLE2_TOTALS[0],
        "affected_panel_only": missed,
        "unaffected_panel_only": f["positive_on_panel_only"] - missed,
        "figure_unaffected": f["unaffected"],
    }


def derived_joint() -> AaJoint:
    both, undetected_by_ms, undetected_by_panel, total = CHEN_TABLE2_GROUPS["aa_oa_fao"]
    assert both + undetected_by_ms + undetected_by_panel == total == AA_CASES
    t3 = CHEN_TABLE3
    ms_fp, panel_fp = t3["biochemical"]["aa_oa_fao"]["counts"][3], t3["genetic"]["aa_oa_fao"]["counts"][3]
    return AaJoint(both=both, ms_only=undetected_by_panel, panel_only=undetected_by_ms, ms_fp=ms_fp, panel_fp=panel_fp,
                   fp_overlap=flowchart_chain()["unaffected_positive_on_both"], unaffected=AA_UNAFFECTED)


def overlap_bounds(joint: AaJoint | None = None) -> tuple[int, int]:
    """Chen's outer bounds on the false-positive overlap, from Table 3 alone (Frechet bounds)."""
    j = joint or derived_joint()
    return (max(0, j.ms_fp + j.panel_fp - j.unaffected), min(j.ms_fp, j.panel_fp))


def referral_rules(joint: AaJoint | None = None) -> dict[str, dict]:
    """Sensitivity (of the 23 cases at least one test found) and false positives for the four result-combination rules.

    `fp` is the DERIVED count, using the overlap the flowchart implies; `fp_bounds` are Chen's outer bounds from Table 3
    alone; `fp_per_100k` is per 100,000 unaffected infants.
    """
    j = joint or derived_joint()
    lo, hi = overlap_bounds(j)
    n = j.both + j.ms_only + j.panel_only
    table = {
        "msms": (j.both + j.ms_only, j.ms_fp, (j.ms_fp, j.ms_fp)),
        "panel": (j.both + j.panel_only, j.panel_fp, (j.panel_fp, j.panel_fp)),
        "either": (n, j.ms_fp + j.panel_fp - j.fp_overlap, (j.ms_fp + j.panel_fp - hi, j.ms_fp + j.panel_fp - lo)),
        "both": (j.both, j.fp_overlap, (lo, hi)),
    }
    out = {}
    for name, (tp, fp, bounds) in table.items():
        out[name] = {
            "tp": tp, "fn": n - tp, "sensitivity": tp / n, "fp": fp, "fp_bounds": bounds,
            "fp_per_100k": fp / j.unaffected * PER,
            "fp_bounds_per_100k": tuple(b / j.unaffected * PER for b in bounds),
            "ppv": tp / (tp + fp) if tp + fp else math.nan,
        }
    return out


# MS/MS referrals: the 397 conclusive positives plus those among the 146 inconclusive results that were lost to follow-up.
MSMS_REFERRALS_BOUNDS = (21 + 376, 21 + 376 + CHEN_INCONCLUSIVE_BIOCHEMICAL_AA)       # DERIVED: 397 to 543

# Chen's MSUD observation (Table 2, p5): one case, detected by MS/MS and not by the panel.
CHEN_MSUD = {"cases": 1, "found_by_ms": 1, "found_by_panel": 0}
# The incremental AA/OA/FAO cases the panel found beyond MS/MS: cblC methylmalonic acidemia and citrin deficiency.
CHEN_AA_INCREMENTAL_CASES = 2


def aa_incremental_per_100k() -> dict[str, float]:
    """Incremental AA/OA/FAO detections per 100,000 infants screened, with the exact 95% interval for the count of 2."""
    lo, hi = poisson_exact_interval(CHEN_AA_INCREMENTAL_CASES)
    return {"point": CHEN_AA_INCREMENTAL_CASES / CHEN_ELIGIBLE * PER, "lower": lo / CHEN_ELIGIBLE * PER,
            "upper": hi / CHEN_ELIGIBLE * PER}


# ---------------------------------------------------------------------------------------------------------------------
# Part 2: Bessey's per-case outcomes at 3%
# ---------------------------------------------------------------------------------------------------------------------

# Table 2 (p7): utility by state (normal, mild, moderate, severe disability), and the state shares.
BESSEY_UTILITY = (1.0, 0.721, 0.503, 0.075)
BESSEY_SHARES = {
    ("classic", "symptomatic"): (0.10, 0.50, 0.30, 0.10),
    ("classic", "screen"): (0.40, 0.40, 0.175, 0.025),
    ("intermediate", "symptomatic"): (0.35, 0.55, 0.10, 0.0),
    ("intermediate", "screen"): (1.0, 0.0, 0.0, 0.0),
}
# p6: first-month mortality in classic MSUD, 26% symptomatic and 8% screen-detected; normal survival in the others.
BESSEY_FIRST_MONTH_MORTALITY = {
    ("classic", "symptomatic"): 0.26, ("classic", "screen"): 0.08,
    ("intermediate", "symptomatic"): 0.0, ("intermediate", "screen"): 0.0,
}
BESSEY_DISCOUNT = 0.015                        # p1, p2: Bessey's rate; the engine's is 3%
ENGINE_DISCOUNT = 0.03
# Table 1 (p4), MSUD column, per 100,000 births and as printed.
BESSEY_INCIDENCE_NO_SCREEN, BESSEY_INCIDENCE_SCREEN = 0.73, 0.74
BESSEY_SENSITIVITY = 0.8847
BESSEY_DELTA_QALY_CASE_TABLE1 = 10.56          # at 1.5%, with UK social-care costs and an unreported classic share
BESSEY_UK_INCIDENCE_2014_2018 = 0.5            # Table 1 sensitivity analysis
BESSEY_PER_BABY_QALY = {"base": 0.000069, "uk_incidence": 0.000047}            # Table 3 (p9), incremental, MSUD
BESSEY_PACKAGE_POUNDS_PER_BABY = 0.50 + 0.09   # p8: laboratory time plus dietetic input, all five conditions together
BESSEY_PACKAGE_POUNDS_PER_YEAR = 413_000       # p8
BESSEY_BABIES_PER_YEAR = 700_000               # p8

SSA_CSV = Path(__file__).resolve().parents[2] / "data" / "econ" / "mortality" / "ssa_period_life_table_2023_TR2026.csv"
TIMINGS = {"start": 0.0, "mid": 0.5, "end": 1.0}
CONVENTION_VALUES = {
    "sex": ("male", "female", "both"),
    "timing": tuple(TIMINGS),
    "horizon_years": (None, 40),
    "infancy": ("birth", "after_first_year"),
}


def expected_utility(phenotype: str, detection: str) -> float:
    return sum(s * u for s, u in zip(BESSEY_SHARES[(phenotype, detection)], BESSEY_UTILITY, strict=True))


def quality_factor(phenotype: str, detection: str) -> float:
    """First-month survival times the expected utility of the survivors: the share of a full, healthy life one case keeps.
    Reading of Table 2: its shares sum to 100% without a death state, so they apply to first-month survivors."""
    return (1.0 - BESSEY_FIRST_MONTH_MORTALITY[(phenotype, detection)]) * expected_utility(phenotype, detection)


def delta_quality_factor(phenotype: str) -> float:
    return quality_factor(phenotype, "screen") - quality_factor(phenotype, "symptomatic")


@functools.lru_cache(maxsize=1)
def _ssa() -> tuple[dict[str, tuple[float, ...]], dict[tuple[str, int], float]]:
    qx: dict[str, dict[int, float]] = {"male": {}, "female": {}}
    ex: dict[tuple[str, int], float] = {}
    with SSA_CSV.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            sex = row["sex"].lower()
            qx[sex][int(row["age"])] = float(row["qx"])
            ex[(sex, int(row["age"]))] = float(row["ex_published"])
    ordered = {sex: tuple(by_age[a] for a in sorted(by_age)) for sex, by_age in qx.items()}
    return ordered, ex


def reconstructed_life_expectancy(sex: str, age: int = 0) -> float:
    """Remaining life expectancy at `age` from the table's one-year death probabilities, deaths at mid-year."""
    q = _ssa()[0][sex]
    survivors, years, at_age = 1.0, 0.0, 1.0
    for a, qa in enumerate(q):
        nxt = survivors * (1.0 - qa)
        if a == age:
            at_age = survivors
        if a >= age:
            years += 0.5 * (survivors + nxt)
        survivors = nxt
    return years / at_age


def published_life_expectancy(sex: str, age: int = 0) -> float:
    return _ssa()[1][(sex, age)]


def discounted_life_years(rate: float, *, sex: str = "both", timing: str = "mid", horizon_years: int | None = None,
                          infancy: str = "birth") -> float:
    """Discounted life-years of a person with the general population's survival, from birth.

    timing: when in each year of life that year's person-years are discounted (start, middle or end).
    infancy: "birth" uses the table's survival from birth; "after_first_year" treats the first year as lived.
    horizon_years: stop after this many years, or None for the table's whole span.
    """
    if sex == "both":
        return 0.5 * sum(discounted_life_years(rate, sex=s, timing=timing, horizon_years=horizon_years, infancy=infancy)
                         for s in ("male", "female"))
    q = _ssa()[0][sex]
    offset = TIMINGS[timing]
    horizon = len(q) if horizon_years is None else min(int(horizon_years), len(q))
    survivors, total = 1.0, 0.0
    for age in range(horizon):
        if age == 0 and infancy == "after_first_year":
            nxt, years = 1.0, 1.0
        else:
            nxt = survivors * (1.0 - q[age])
            years = 0.5 * (survivors + nxt)
        total += years / (1.0 + rate) ** (age + offset)
        survivors = nxt
    return total


def _conventions(declared: dict | None) -> list[dict]:
    declared = declared or {}
    axes = {k: ((declared[k],) if k in declared else v) for k, v in CONVENTION_VALUES.items()}
    return [dict(zip(axes, combo, strict=True)) for combo in itertools.product(*axes.values())]


def delta_q_case(phenotype: str, rate: float, **conventions) -> float:
    """Discounted QALYs one early-detected case gains over a symptomatically detected one."""
    return discounted_life_years(rate, **conventions) * delta_quality_factor(phenotype)


def delta_q_band(phenotype: str, rate: float, declared: dict | None = None) -> tuple[float, float]:
    """The range of `delta_q_case` over every combination of the conventions the claim did not declare."""
    values = [delta_q_case(phenotype, rate, **c) for c in _conventions(declared)]
    return (min(values), max(values))


def life_years_max(rate: float, declared: dict | None = None) -> float:
    return max(discounted_life_years(rate, **c) for c in _conventions(declared))


def per_baby_qaly_gain(incidence_per_100k: float, sensitivity: float, delta_q: float) -> float:
    """Incremental QALYs per baby screened: incidence, times the share the test finds, times the gain per case."""
    return incidence_per_100k / PER * sensitivity * delta_q


# ---------------------------------------------------------------------------------------------------------------------
# Part 3: the threshold panel price
# ---------------------------------------------------------------------------------------------------------------------

WTP_ENGINE = 118_891.36                        # the engine's willingness to pay per QALY, 2026 dollars (decision D-038)
WTP_NAMED = (50_000.0, 100_000.0, WTP_ENGINE, 120_000.0, 150_000.0)     # the engine's, and those the brief and papers name


def panel_runs_per_infant(q_fail: float, repeat_share: float = 1.0) -> float:
    return 1.0 + q_fail * repeat_share


def nmb_of_panel(price: float, *, lam: float, d_qaly: float, d_cost_other: float, n: float, q_fail: float,
                 repeat_share: float = 1.0, redraw_other: float = 0.0) -> float:
    """Net monetary benefit of adding the panel at `price` per run: QALY value, less other cost differences, less the
    panel cost. A failed sample is redrawn: `repeat_share` of the panel price is paid again, plus `redraw_other` each."""
    return (lam * d_qaly - d_cost_other - n * q_fail * redraw_other
            - price * n * panel_runs_per_infant(q_fail, repeat_share))


def threshold_price(*, lam: float, d_qaly: float, d_cost_other: float, n: float, q_fail: float,
                    repeat_share: float = 1.0, redraw_other: float = 0.0) -> float:
    """The price per infant at which `nmb_of_panel` is zero."""
    return (lam * d_qaly - d_cost_other - n * q_fail * redraw_other) / (n * panel_runs_per_infant(q_fail, repeat_share))


def qaly_term_price_ceiling(*, lam: float, incremental_per_infant: float, qaly_per_case: float,
                            q_fail: float = CHEN_QC_FAILURE_RATE, repeat_share: float = 1.0) -> float:
    """The most the QALY term alone can support per infant (cost offsets excluded, false-positive harm excluded)."""
    return lam * incremental_per_infant * qaly_per_case / panel_runs_per_infant(q_fail, repeat_share)


# ---------------------------------------------------------------------------------------------------------------------
# Claims: what a model declares, and how it is checked
# ---------------------------------------------------------------------------------------------------------------------

CLAIMS_SCHEMA = """\
{
  "conventions": {"discount_rate": 0.03, "lam": 118891.36, "sex": "both|male|female", "timing": "start|mid|end",
                  "horizon_years": null | 40, "infancy": "birth|after_first_year", "n_births": 100000},
  "rules": {                                   # Chen's AA/OA/FAO counts only, per 100,000 unaffected infants; any subset.
                                               # A US MS/MS rate or an MSUD-specific sensitivity belongs under another key.
    "msms|panel|either|both": {"sensitivity": 0.913, "false_positives_per_100k": 1277.6, "fp_denominator": 29431},
    "tiered": {"sensitivity": ..., "false_positives_per_100k": ..., "basis": "assumption"}   # optional
  },
  "bessey": {
    "classic|intermediate": {"quality_factor_early": ..., "quality_factor_late": ..., "delta_q_case": ...},
    "other": {...},                              # Table 2 prints nothing for it: any claim is unsupported
    "classic_share": 0.667, "classic_share_basis": "text",    # the split is not printed: a proxy when its basis is declared
    "uses_table1_lifetime_levels": false
  },
  "msud": {"panel_only_share": 0.0, "share_basis": "text", "incidence_per_100k": ..., "delta_q_case": ...,
           "threshold": {THRESHOLD}},          # at share 0 a positive price needs a negative d_cost_other, named
  "iem_slice": {"incremental_cases_per_100k": 6.76, "threshold": {THRESHOLD}},
  "threshold": {THRESHOLD}                     # an all-conditions panel, optional
}
THRESHOLD = {"lam", "d_qaly", "d_cost_other", "n", "q_fail", "c_star", "repeat_share" (default 1), "redraw_other" (default 0)}
Every key is optional; a key that is absent is not checked.
"""

MATCH, WITHIN_BAND, PROXY = "match", "within_band", "proxy"
OFF_DERIVED, OUTSIDE_BAND, MISMATCH = "off_derived", "outside_band", "mismatch"
VIOLATES_BOUND, UNSUPPORTED, INCOMPLETE = "violates_bound", "unsupported", "incomplete"
PASSING = frozenset({MATCH, WITHIN_BAND, PROXY})


@dataclass(frozen=True)
class Finding:
    key: str
    verdict: str
    detail: str

    @property
    def passes(self) -> bool:
        return self.verdict in PASSING


def _sensitivity_findings(name: str, value: float, ref: dict, rules: dict) -> list[Finding]:
    key = f"rules.{name}.sensitivity"
    note = ""
    if name == "either":
        note = (" Relative to the 23 cases at least one test found: a case missed by both tests is not observable, so "
                "this is not an absolute sensitivity.")
        if value < rules["msms"]["sensitivity"] - 0.005:
            return [Finding(key, VIOLATES_BOUND, f"a rule that refers whenever MS/MS is positive cannot be less sensitive "
                            f"than MS/MS alone ({rules['msms']['sensitivity']:.4f}); claimed {value:.4f}.")]
    if value > 1.0 + 1e-12:
        return [Finding(key, VIOLATES_BOUND, f"a sensitivity above 1: {value}.")]
    if abs(value - ref["sensitivity"]) <= 0.005:
        return [Finding(key, MATCH, f"{value:.4f} against {ref['tp']}/{ref['tp'] + ref['fn']} = {ref['sensitivity']:.4f}.{note}")]
    return [Finding(key, MISMATCH, f"claimed {value:.4f}; Chen's counts give {ref['tp']}/{ref['tp'] + ref['fn']} = "
                    f"{ref['sensitivity']:.4f}.{note}")]


def _fp_findings(name: str, value: float, ref: dict) -> list[Finding]:
    key = f"rules.{name}.false_positives_per_100k"
    point, (lo, hi) = ref["fp_per_100k"], ref["fp_bounds_per_100k"]
    tol = max(0.005 * point, 0.5)
    shown = f"{value:.1f} per 100,000; derived {point:.1f} ({ref['fp']} of {AA_UNAFFECTED:,}), outer bounds {lo:.1f} to {hi:.1f}"
    if abs(value - point) <= tol:
        return [Finding(key, MATCH, shown + ".")]
    if lo - tol <= value <= hi + tol:
        why = ("inside Chen's outer bounds but not the value the flowchart implies: the claim assumes the two tests' "
               "false-positive sets overlap, and the flowchart shows no unaffected infant positive on both")
        if name == "either" and value < point:
            why = ("FAVORS THE PANEL: " + why + f". Chen's counts give {ref['fp']}, MS/MS's 376 plus the panel's 7")
        return [Finding(key, OFF_DERIVED, f"{shown}: {why}.")]
    return [Finding(key, VIOLATES_BOUND, f"{shown}: outside what Table 3 allows.")]


def _check_rules(claims: dict) -> list[Finding]:
    block = claims.get("rules") or {}
    rules = referral_rules()
    out: list[Finding] = []
    for name, ref in rules.items():
        c = block.get(name)
        if not c:
            continue
        if "sensitivity" in c:
            out += _sensitivity_findings(name, float(c["sensitivity"]), ref, rules)
        if "false_positives_per_100k" in c:
            out += _fp_findings(name, float(c["false_positives_per_100k"]), ref)
        if "fp_denominator" in c and int(c["fp_denominator"]) != AA_UNAFFECTED:
            out.append(Finding(f"rules.{name}.fp_denominator", MISMATCH,
                               f"a false-positive rate is per unaffected infant: true negatives plus false positives = "
                               f"{AA_UNAFFECTED:,}; claimed {int(c['fp_denominator']):,} (29,454 includes the 23 cases, "
                               f"29,601 the whole cohort, which the printed 98.72 excludes; the effect is 0.08% to 0.6%)."))
    # Rules defined by test results cannot keep MS/MS's sensitivity with fewer false positives than MS/MS alone.
    best = rules["msms"]
    for name in ("either", "both", "panel"):
        c = block.get(name) or {}
        if ("sensitivity" in c and "false_positives_per_100k" in c
                and c["sensitivity"] >= best["sensitivity"] - 0.005
                and c["false_positives_per_100k"] < best["fp_per_100k"] - 0.5):
            out.append(Finding(f"rules.{name}", VIOLATES_BOUND,
                               "claims MS/MS's sensitivity or better with fewer false positives than MS/MS alone; with "
                               "Chen's counts every result-combination rule that keeps the 6 MS/MS-only cases keeps all 376 "
                               "MS/MS false positives."))
    tiered = block.get("tiered")
    if tiered:
        lo_s, hi_s = rules["both"]["sensitivity"], rules["either"]["sensitivity"]
        lo_f, hi_f = 0.0, rules["either"]["fp_per_100k"]
        for k, lo, hi in (("sensitivity", lo_s, hi_s), ("false_positives_per_100k", lo_f, hi_f)):
            if k not in tiered:
                continue
            v = float(tiered[k])
            envelope = f"envelope {lo:.4g} to {hi:.4g}"
            if not lo - 1e-9 <= v <= hi + 1e-9:
                out.append(Finding(f"rules.tiered.{k}", VIOLATES_BOUND, f"claimed {v:.4g}, outside the {envelope}."))
            elif tiered.get("basis") in ("assumption", "proxy", "owner-attested"):
                out.append(Finding(f"rules.tiered.{k}", PROXY, f"claimed {v:.4g}, a declared {tiered['basis']}; {envelope}."))
            else:
                out.append(Finding(f"rules.tiered.{k}", UNSUPPORTED,
                                   f"claimed {v:.4g}: the rule needs analyte-level false positives and the joint table by "
                                   f"analyte, which Chen does not print; the counts only bound it ({envelope})."))
    return out


def _check_bessey(claims: dict) -> list[Finding]:
    conv = claims.get("conventions") or {}
    block = claims.get("bessey") or {}
    out: list[Finding] = []
    rate = conv.get("discount_rate")
    if rate is not None and abs(float(rate) - ENGINE_DISCOUNT) > 1e-9:
        out.append(Finding("conventions.discount_rate", MISMATCH,
                           f"the engine discounts at 3%; claimed {rate} (Bessey's own 1.5% is not the engine's)."))
    rate = float(rate) if rate is not None else ENGINE_DISCOUNT
    declared = {k: conv[k] for k in CONVENTION_VALUES if k in conv}
    for phenotype in ("classic", "intermediate"):
        c = block.get(phenotype)
        if not c:
            continue
        for claim_key, detection in (("quality_factor_early", "screen"), ("quality_factor_late", "symptomatic")):
            if claim_key in c:
                ref = quality_factor(phenotype, detection)
                ok = abs(float(c[claim_key]) - ref) <= 1e-4
                out.append(Finding(f"bessey.{phenotype}.{claim_key}", MATCH if ok else MISMATCH,
                                   f"{float(c[claim_key]):.5f} against {ref:.5f} (Table 2's shares and utilities and, "
                                   f"for classic MSUD, the first-month mortality on p6)."))
        if "delta_q_case" in c:
            lo, hi = delta_q_band(phenotype, rate, declared)
            v = float(c["delta_q_case"])
            exact = len(declared) == len(CONVENTION_VALUES)
            margin = 0.001 if exact else 0.015          # declared conventions leave 0.014% (the life table's end), a band leaves the rounding of its edges
            inside = lo * (1.0 - margin) <= v <= hi * (1.0 + margin)
            verdict = (MATCH if exact else WITHIN_BAND) if inside else OUTSIDE_BAND
            hint = "" if inside else (" Name the input that moves it: age-specific utilities, a crisis disutility, another "
                                      "survival, a horizon, or 1.5% discounting.")
            out.append(Finding(f"bessey.{phenotype}.delta_q_case", verdict,
                               f"{v:.3f} QALYs per case against {lo:.3f} to {hi:.3f} "
                               f"({'declared conventions' if exact else 'the band over the conventions not declared'}, "
                               f"discount {rate:.3f}).{hint}"))
    if "other" in block:
        out.append(Finding("bessey.other", UNSUPPORTED,
                           "Table 2 prints no state shares for 'Other' MSUD; p6 says only that its survival was normal "
                           "with and without screening."))
    if "classic_share" in block:
        basis = block.get("classic_share_basis")
        out.append(Finding("bessey.classic_share", PROXY if basis else UNSUPPORTED,
                           f"{float(block['classic_share']):.4g}: Bessey does not report the classic/intermediate/other split"
                           + (f"; a declared proxy (basis: {basis})." if basis else "; state the basis.")))
    if block.get("uses_table1_lifetime_levels"):
        out.append(Finding("bessey.uses_table1_lifetime_levels", VIOLATES_BOUND,
                           "Table 1's lifetime QALYs and costs are discounted at 1.5%, include UK social-care costs, and "
                           "reflect a classic/intermediate split the paper does not report; they are not 3% values."))
    return out


def _check_threshold_block(prefix: str, tb: dict) -> list[Finding]:
    need = ("lam", "d_qaly", "d_cost_other", "n", "q_fail", "c_star")
    missing = [k for k in need if k not in tb]
    if missing:
        return [Finding(prefix, INCOMPLETE, f"cannot check the threshold price: missing {', '.join(missing)}.")]
    kwargs = {k: float(tb[k]) for k in ("lam", "d_qaly", "d_cost_other", "n", "q_fail")}
    kwargs["repeat_share"] = float(tb.get("repeat_share", 1.0))
    kwargs["redraw_other"] = float(tb.get("redraw_other", 0.0))
    out: list[Finding] = []
    if not any(abs(kwargs["lam"] - w) < 0.005 for w in WTP_NAMED):
        out.append(Finding(f"{prefix}.lam", MISMATCH, f"{kwargs['lam']} is not the engine's {WTP_ENGINE} nor a named "
                           f"threshold ({', '.join(f'{w:,.0f}' for w in WTP_NAMED if w != WTP_ENGINE)})."))
    ref = threshold_price(**kwargs)
    claimed = float(tb["c_star"])
    tol = max(0.01, 3e-4 * abs(ref))
    if abs(claimed - ref) <= tol:
        out.append(Finding(f"{prefix}.c_star", MATCH, f"{claimed:.2f} per infant; net monetary benefit at that price is "
                           f"{nmb_of_panel(claimed, **kwargs):+.2f} on {kwargs['n']:,.0f} infants."))
    else:
        alternatives = []
        for label, other in (("without the redraw runs", dict(kwargs, q_fail=0.0, redraw_other=0.0)),
                             ("with the redraw cost on top of the panel price", dict(kwargs, repeat_share=0.0))):
            if abs(claimed - threshold_price(**other)) <= max(0.01, 3e-4 * abs(claimed)):
                alternatives.append(label)
        diagnosis = f" It matches the formula {alternatives[0]}." if alternatives else ""
        out.append(Finding(f"{prefix}.c_star", MISMATCH, f"claimed {claimed:.2f}; setting net monetary benefit to zero gives "
                           f"{ref:.2f}.{diagnosis}"))
    return out


def _check_thresholds(claims: dict) -> list[Finding]:
    out: list[Finding] = []
    if claims.get("threshold"):
        out += _check_threshold_block("threshold", claims["threshold"])
    msud = claims.get("msud") or {}
    if msud.get("threshold"):
        out += _check_threshold_block("msud.threshold", msud["threshold"])
    if "panel_only_share" in msud:
        share, tb = float(msud["panel_only_share"]), msud.get("threshold") or {}
        basis = msud.get("share_basis", "not stated")
        if share == 0.0:
            d_qaly, c_star = float(tb.get("d_qaly", 0.0)), float(tb.get("c_star", 0.0))
            d_cost = tb.get("d_cost_other")
            costs_not_negative = d_cost is None or float(d_cost) >= 0.0
            if d_qaly > 1e-9:
                out.append(Finding("msud.threshold", UNSUPPORTED,
                                   f"a positive QALY term ({d_qaly:.4g}) though the panel finds no MSUD case MS/MS misses (share 0, "
                                   f"Chen 0 of 1): it can only come from avoided false-positive harm, which the papers do not "
                                   f"quantify. Name the source."))
            elif c_star > 1e-9 and costs_not_negative:
                out.append(Finding("msud.threshold", VIOLATES_BOUND,
                                   "the panel finds no MSUD case MS/MS misses, so it adds no QALYs, and with other costs at or "
                                   "above zero its threshold price is at most $0; claimed a positive price."))
            elif c_star > 1e-9:
                out.append(Finding("msud.threshold", UNSUPPORTED,
                                   f"the positive price rests on a cost offset (other costs {float(d_cost):,.0f}), for example a "
                                   f"saved MS/MS run or avoided false-positive work-ups; the papers print none at 3%. Name it."))
            else:
                out.append(Finding("msud.panel_only_share", MATCH,
                                   "0: Chen's MSUD case was found by MS/MS and missed by the panel."))
        else:
            ceiling = ""
            if "incidence_per_100k" in msud and "delta_q_case" in msud and tb:
                value = qaly_term_price_ceiling(lam=float(tb["lam"]), incremental_per_infant=float(msud["incidence_per_100k"]) / PER * share,
                                                qaly_per_case=float(msud["delta_q_case"]), q_fail=float(tb["q_fail"]))
                ceiling = f" The QALY term supports at most ${value:.2f} per infant."
            out.append(Finding("msud.panel_only_share", PROXY,
                               f"{share:.4g} is a proxy transfer (basis: {basis}); Chen's own MSUD observation is 0 of 1 "
                               f"(Wilson 95% upper bound {wilson_interval(0, 1)[1]:.0%}, so it is uninformative either way).{ceiling}"))
    iem = claims.get("iem_slice") or {}
    if "incremental_cases_per_100k" in iem:
        value, inc = float(iem["incremental_cases_per_100k"]), aa_incremental_per_100k()
        shown = f"{value:.2f} per 100,000 against Chen's {inc['point']:.2f} (exact 95% interval {inc['lower']:.2f} to {inc['upper']:.2f})"
        if abs(value - inc["point"]) <= 0.01 * inc["point"]:
            out.append(Finding("iem_slice.incremental_cases_per_100k", MATCH, shown + "."))
        elif value > inc["upper"]:
            out.append(Finding("iem_slice.incremental_cases_per_100k", VIOLATES_BOUND, shown + ": above the interval's upper end."))
        else:
            out.append(Finding("iem_slice.incremental_cases_per_100k", OFF_DERIVED, shown + ": state the transfer that moves it."))
    if iem.get("threshold"):
        out += _check_threshold_block("iem_slice.threshold", iem["threshold"])
        tb = iem["threshold"]
        if "incremental_cases_per_100k" in iem and {"d_qaly", "n", "lam", "q_fail"} <= tb.keys():
            rate = float((claims.get("conventions") or {}).get("discount_rate", ENGINE_DISCOUNT))
            cap = float(tb["n"]) * float(iem["incremental_cases_per_100k"]) / PER * life_years_max(rate)
            if float(tb["d_qaly"]) > cap * 1.0001:
                out.append(Finding("iem_slice.threshold.d_qaly", VIOLATES_BOUND,
                                   f"{float(tb['d_qaly']):.1f} QALYs exceed the {cap:.1f} that {iem['incremental_cases_per_100k']:.2f} "
                                   f"incremental cases per 100,000 could gain if each gained a whole discounted life "
                                   f"({life_years_max(rate):.1f} years at {rate:.0%})."))
    return out


def compare(claims: dict) -> list[Finding]:
    """Check a model's declared outputs against the oracle. Only the keys present are checked."""
    return _check_rules(claims) + _check_bessey(claims) + _check_thresholds(claims)


def reference_claims() -> dict:
    """The claims the oracle would make: each key the schema names, with the value the printed numbers give."""
    rules = referral_rules()
    conv = {"discount_rate": ENGINE_DISCOUNT, "lam": WTP_ENGINE, "sex": "both", "timing": "mid", "horizon_years": None,
            "infancy": "birth", "n_births": PER}
    declared = {k: conv[k] for k in CONVENTION_VALUES}
    q_fail = CHEN_QC_FAILURE_RATE
    inc = aa_incremental_per_100k()["point"]
    # Illustrative inputs: the cost difference and the per-case gain are placeholders, chosen only to be consistent.
    msud_tb = {"lam": WTP_ENGINE, "d_qaly": 0.0, "d_cost_other": 4_000.0, "n": PER, "q_fail": q_fail}
    msud_tb["c_star"] = round(threshold_price(**msud_tb), 4)
    iem_tb = {"lam": WTP_ENGINE, "d_qaly": PER * inc / PER * 5.0, "d_cost_other": 0.0, "n": PER, "q_fail": q_fail}
    iem_tb["c_star"] = round(threshold_price(**iem_tb), 4)
    return {
        "conventions": conv,
        "rules": {name: {"sensitivity": round(r["sensitivity"], 6), "false_positives_per_100k": round(r["fp_per_100k"], 3),
                         "fp_denominator": AA_UNAFFECTED} for name, r in rules.items()},
        "bessey": {ph: {"quality_factor_early": round(quality_factor(ph, "screen"), 6),
                        "quality_factor_late": round(quality_factor(ph, "symptomatic"), 6),
                        "delta_q_case": round(delta_q_case(ph, ENGINE_DISCOUNT, **declared), 6)}
                   for ph in ("classic", "intermediate")} | {"uses_table1_lifetime_levels": False},
        "msud": {"panel_only_share": 0.0, "share_basis": "Chen MSUD 0 of 1; MS/MS catches classic MSUD", "threshold": msud_tb},
        "iem_slice": {"incremental_cases_per_100k": round(inc, 4), "threshold": iem_tb},
    }


def render(findings: list[Finding]) -> str:
    width = max((len(f.key) for f in findings), default=10)
    lines = [f"{f.verdict:<14} {f.key:<{width}}  {f.detail}" for f in findings]
    bad = sum(1 for f in findings if not f.passes)
    lines.append(f"\n{len(findings)} checked, {len(findings) - bad} pass, {bad} need attention")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check a newborn MSUD/IEM model's declared outputs against the papers' printed numbers.")
    parser.add_argument("claims", nargs="?", help="a claims JSON file (see CLAIMS_SCHEMA)")
    parser.add_argument("--reference", action="store_true", help="print the oracle's own claims as JSON and exit")
    parser.add_argument("--schema", action="store_true", help="print the claims schema and exit")
    args = parser.parse_args(argv)
    if args.schema:
        print(CLAIMS_SCHEMA)
        return 0
    if args.reference:
        print(json.dumps(reference_claims(), indent=2))
        return 0
    if not args.claims:
        parser.error("give a claims file, or --reference, or --schema")
    findings = compare(json.loads(Path(args.claims).read_text(encoding="utf-8")))
    print(render(findings))
    return 0 if findings and all(f.passes for f in findings) else 1


if __name__ == "__main__":
    sys.exit(main())
