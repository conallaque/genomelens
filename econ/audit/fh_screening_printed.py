# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The printed arithmetic of a population genomic screening evaluation for familial hypercholesterolemia in the United States (A45, 2026-11-28).

Layer: L2 audit, beside `published_models.py` (A16). SOURCE: Spencer SJ, Jones LK, Guzauskas GF, Hao J, Williams MS, Peterson JF, Veenstra DL. Cost-effectiveness of population-wide genomic screening for familial
hypercholesterolemia in the United States. J Clin Lipidol 2022;16(5):667-675, PMID 35961838, doi 10.1016/j.jacl.2022.07.014, PMC9926472 (the author manuscript, read through the PubMed connector on 2026-11-28).

WHAT THIS IS, AND WHAT IT IS NOT. The paper's model is a decision tree plus a 10-state Markov model; its Table 1 prints every parameter with its distribution, but the model cannot be rebuilt from the text: the ten states and
their transitions are in a supplementary figure, the annual probabilities of MI and stroke come from Framingham equations whose covariates are not given, and the age-by-age statin and LDL-C-target proportions and the
calibration of the transitions to a 61-year-old distribution are not printed. So this module does NOT run that model. It holds what the paper PRINTS (Table 2, the scenario results and the probabilities cost-effective) and
checks that the printed figures agree with each other, the way a reader with a calculator would: the totals subtract to the printed increments, each printed ICER lies inside the range the rounding of its printed incremental cost and
QALYs allows, the incremental cost is the test price times the cohort (so the printed downstream net cost is about zero), and the break-even test price those figures imply is shown with its rounding range. A pass is
consistency of a source's own numbers, not a reproduction of its model and not a validation (decision D-031). The paper's own misprints are recorded as found.
"""
from __future__ import annotations

from typing import Any

SOURCE = ("Spencer SJ et al., J Clin Lipidol 2022;16(5):667-675 (PMID 35961838, PMC9926472), Table 2, Results and Abstract")
COHORT = 100_000                      # people per printed cohort
THRESHOLD = 100_000.0                 # USD per QALY, the paper's reference threshold
TEST_PRICE = 200.0                    # USD, the base case's population screening test cost
COST_STEP, QALY_STEP = 1_000_000.0, 1.0       # what the printed incremental costs and QALYs are rounded to (the nearest USD 1 million and whole QALY)

#: Table 2, per cohort of 100,000: (cost USD, QALYs, life years) with and without the test, the printed increments and ICER, and the 95% credible ranges as printed
TABLE_2: dict[int, dict[str, Any]] = {
    20: {"test": (2_449_000_000, 2_616_492, 2_711_663), "no_test": (2_429_000_000, 2_616_381, 2_711_594),
         "incremental": {"cost": 20_000_000, "qalys": 111, "life_years": 69, "icer": 181_000},
         "cr95": {"cost": (16_000_000, 24_000_000), "qalys": (87, 309), "life_years": (54, 193), "icer": (61_000, 242_000)}},
    35: {"test": (3_378_000_000, 2_224_944, 2_343_758), "no_test": (3_358_000_000, 2_224_860, 2_343_704),
         "incremental": {"cost": 20_000_000, "qalys": 84, "life_years": 54, "icer": 234_000},
         "cr95": {"cost": (16_000_000, 24_000_000), "qalys": (63, 233), "life_years": (41, 150), "icer": (79_000, 324_000)}},
}
#: the credible ranges of the two rows the paper printed wrongly, as printed (a misprint in the source, recorded and not repaired)
TABLE_2_AS_PRINTED_DEFECTS = (
    {"cohort_age": 35, "row": "Test, cost", "printed": "($2,696,000,000 to $2,696,000,000)",
     "defect": "the lower and the upper bound are the same number, and both lie below the printed estimate of $3,378,000,000"},
    {"cohort_age": 20, "row": "Test, QALYs", "printed": "(2,391,303 to $2,957,000,000)",
     "defect": "the upper bound is a dollar figure, the upper bound of the cost row above it"},
)
#: the scenario results: key -> (cohort age, test price USD or None, printed incremental cost USD, how it is printed, printed QALYs or None for the base case's, printed ICER)
SCENARIOS: dict[str, dict[str, Any]] = {
    "price_150_age20": {"age": 20, "test_price": 150.0, "cost": 15_000_000, "qalys": None, "icer": 136_000},
    "price_150_age35": {"age": 35, "test_price": 150.0, "cost": 15_000_000, "qalys": None, "icer": 174_000},
    "price_100_age20": {"age": 20, "test_price": 100.0, "cost": 10_000_000, "qalys": None, "icer": 91_000},
    "price_100_age35": {"age": 35, "test_price": 100.0, "cost": 10_000_000, "qalys": None, "icer": 115_000},
    "pcsk9_age20": {"age": 20, "test_price": 200.0, "cost": 23_000_000, "qalys": 134, "icer": 171_000},
    "pcsk9_age35": {"age": 35, "test_price": 200.0, "cost": 22_000_000, "qalys": 114, "icer": 192_000},
    # the societal perspective is printed as a DECREASE of the base incremental cost (USD 7.5 and 5.8 million per 100,000), so its incremental cost is derived
    "societal_age20": {"age": 20, "test_price": 200.0, "cost_decrease": 7_500_000, "decrease_step": 100_000, "qalys": None, "icer": 113_000},
    "societal_age35": {"age": 35, "test_price": 200.0, "cost_decrease": 5_800_000, "decrease_step": 100_000, "qalys": None, "icer": 169_000},
}
#: the probability screening is cost-effective at USD 50,000, 100,000 and 150,000 per QALY in the paper's 10,000 simulations, as printed
PROBABILITY_COST_EFFECTIVE = {20: {50_000: 0.01, 100_000: 0.38, 150_000: 0.81}, 35: {50_000: 0.0, 100_000: 0.14, 150_000: 0.57}}
PROBABILITY_AT_PRICE_100 = 0.94        # the Discussion: lowering the test cost to USD 100 gives a 94 percent probability of cost-effectiveness at USD 100,000 per QALY


def icer_range(cost: float, qalys: float, cost_slack: float = COST_STEP / 2, qaly_slack: float = QALY_STEP / 2) -> tuple[float, float]:
    """The ICER range the rounding of a printed incremental cost and QALYs allows: the cost at its smallest over the QALYs at their largest, and the reverse."""
    return (cost - cost_slack) / (qalys + qaly_slack), (cost + cost_slack) / (qalys - qaly_slack)


def totals_subtract_to_the_printed_increments() -> dict[int, dict[str, bool]]:
    """Whether each cohort's printed totals (test minus no test) equal the printed incremental cost, QALYs and life years exactly."""
    out = {}
    for age, t in TABLE_2.items():
        d = tuple(a - b for a, b in zip(t["test"], t["no_test"], strict=True))
        inc = t["incremental"]
        out[age] = {"cost": d[0] == inc["cost"], "qalys": d[1] == inc["qalys"], "life_years": d[2] == inc["life_years"]}
    return out


def base_icer_checks() -> dict[int, dict[str, Any]]:
    """Check 1: each cohort's printed ICER lies inside the range its printed incremental cost and QALYs allow."""
    out = {}
    for age, t in TABLE_2.items():
        inc = t["incremental"]
        lo, hi = icer_range(inc["cost"], inc["qalys"])
        out[age] = {"range": (lo, hi), "printed": inc["icer"], "inside": lo <= inc["icer"] <= hi, "point": inc["cost"] / inc["qalys"]}
    return out


def scenario_icer_checks() -> dict[str, dict[str, Any]]:
    """Check 2: each printed scenario ICER lies inside the range its printed (or derived) incremental cost and QALYs allow; the base case's QALYs where the scenario prints none."""
    out = {}
    for key, s in SCENARIOS.items():
        base = TABLE_2[s["age"]]["incremental"]
        qalys = s["qalys"] if s["qalys"] is not None else base["qalys"]
        if "cost" in s:
            cost, slack = s["cost"], COST_STEP / 2
        else:
            cost, slack = base["cost"] - s["cost_decrease"], COST_STEP / 2 + s["decrease_step"] / 2
        lo, hi = icer_range(cost, qalys, cost_slack=slack)
        out[key] = {"cost": cost, "qalys": qalys, "range": (lo, hi), "printed": s["icer"], "inside": lo <= s["icer"] <= hi}
    return out


def downstream_net_cost() -> dict[int, dict[str, float]]:
    """Check 3: the printed incremental cost minus the test price times the cohort, in USD per cohort, and the range the rounding of the printed cost allows. Zero is inside it when the downstream net cost is nothing."""
    return {age: {"downstream": t["incremental"]["cost"] - TEST_PRICE * COHORT, "slack": COST_STEP / 2,
                  "zero_is_inside": abs(t["incremental"]["cost"] - TEST_PRICE * COHORT) <= COST_STEP / 2} for age, t in TABLE_2.items()}


def break_even_test_price(age: int) -> dict[str, float]:
    """Check 4: the test price at which the ICER equals the threshold, from the printed figures alone: `(threshold x QALYs - downstream) / cohort`, with the range the rounding of the QALYs and of the downstream net cost allows.

    Not printed by the paper. The downstream net cost is taken as the printed incremental cost less the printed test cost (zero in the printed figures), with the slack of one cost rounding step."""
    inc = TABLE_2[age]["incremental"]
    downstream = inc["cost"] - TEST_PRICE * COHORT
    point = (THRESHOLD * inc["qalys"] - downstream) / COHORT
    low = (THRESHOLD * (inc["qalys"] - QALY_STEP / 2) - downstream - COST_STEP / 2) / COHORT
    high = (THRESHOLD * (inc["qalys"] + QALY_STEP / 2) - downstream + COST_STEP / 2) / COHORT
    return {"point": point, "low": low, "high": high}


def printed_defects() -> tuple[dict[str, Any], ...]:
    """The misprints found in Table 2, as found."""
    return TABLE_2_AS_PRINTED_DEFECTS
