# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Tier 1 panel program sheet: a published model's figures for screening adults for Lynch syndrome, HBOC and FH.

Layer: L2 economics, program level (A6, route 07). What population genomic screening for the three CDC Tier 1
conditions is worth to a US payer, as Guzauskas et al. (2023) print it, with every dollar restated to the registry's
price year by the medical-care price index alone (`modeled_total.price_factor`, decision D-038). Nothing here reads a
genome or a run, and `econ/` never imports it (`tests/structure/test_program_boundary.py`). The project's wording travels
with every figure: "Hypothetical, based on assumptions" (`modeled_total.HEREDITARY_PANEL_LABEL`, owner 2026-10-20).

THE SOURCE. Guzauskas GF, Garbett S, Zhou Z, et al. Population genomic screening for three common hereditary conditions:
a cost-effectiveness analysis. Ann Intern Med. 2023;176(5):585-595 (PMID 37155986), read in the NIH author manuscript
(PMC11791829). A US payer perspective with direct medical costs in 2020 USD, a lifetime horizon, annual cycles, 3% a
year discounting, cohorts of 100,000 and a threshold of USD 100,000 per QALY.

ONE TABLE. Every figure is a `Figure`: its value as printed, where it is printed (table and row, or the section of the
text) and, for a derived figure, the arithmetic that gives it. The page (`report/program_sheet.py`) and the CSV
(`csv_text`) are both rendered from `rows()`, so they cannot disagree. The ages stay at the five the text prints (20,
30, 40, 50 and 60), and nothing is read off the source's Figure 2, which shows the per-age totals as bars.

THE THRESHOLD TEST PRICE. The source prints USD 413 at age 30, the assay price at which its ICER reaches its threshold.
`econ.lifecourse.population.max_justifiable_test_price` recomputes it from other printed figures, never from USD 413
itself (D-031: nothing is tuned toward a target):
  - each assay dollar adds USD 95,500 per 100,000 screened, the rate Table 3's two assay-cost rows imply: (USD 57.8
    million at USD 500 - USD 19.6 million at USD 100) / USD 400;
  - the incremental cost other than the assay is USD 33.9 million - USD 250 x 95,500 = USD 10.025 million;
  - the benefit at the threshold is 495 QALYs x USD 100,000 = USD 49.5 million.
The net value at a zero test price over the cost added per assay dollar is USD 39.475 million / 95,500 = USD 413.35: the
printed USD 413, inside the range the rounding of those totals allows (USD 411.88 to 414.83). If every one of the
100,000 paid the full assay price, each assay dollar would add USD 100,000 and the break-even would be USD 406.00
(USD 405.00 to 407.00), which does not reproduce it. The article does not say why each assay dollar adds less than
USD 100,000: its Figure 1 caption says persons without a variant are still screened and incur the screening cost, and
its methods say its decision trees accounted for persons who declined screening. The break-even is the same whatever
the cause; the rate reaches `ProgramInputs` as its uptake, which is only how a rate per person screened is passed in.
The USD 250 follow-up is per identified proband
(Methods, "Cost and Quality-of-Life Parameters"; Table 1), so it is part of the cost other than the assay and not of the
test price; the article prints no count of identified probands, so it is not a line of its own. The article prints no
per-100,000 cost or QALYs at 40 or 50, so USD 290 and USD 166 are shown as printed, not recomputed, and the test price
is open at age 30 alone.
"""
from __future__ import annotations

import csv
import functools
import io
import itertools
import math
from dataclasses import dataclass
from typing import Any

from core import format as fmt
from econ.lifecourse import population as pop
from econ.parameters import params as ep
from econ.totals import modeled_total as mt

SOURCE = ("Guzauskas GF, Garbett S, Zhou Z, et al. Population genomic screening for three common hereditary conditions: "
          "a cost-effectiveness analysis. Ann Intern Med. 2023;176(5):585-595. PMID 37155986. Read in the NIH author "
          "manuscript, PMC11791829.")
SOURCE_SHORT = "Guzauskas et al., Ann Intern Med 2023;176:585 (PMID 37155986)"     # the one-line form of `SOURCE`
SOURCE_PRICE_YEAR = 2020
LABEL = mt.HEREDITARY_PANEL_LABEL          # the project's wording (2026-10-20), one copy
PRINTED, DERIVED = "printed", "derived"

USD, USD_M, USD_PER_QALY, USD_PER_ASSAY_DOLLAR = "USD", "USD million", "USD per QALY", "USD per assay dollar"
QALY, SHARE, PEOPLE, PERSONS, YEAR, AGE, MULTIPLIER, TEXT = (
    "QALYs", "share", "people per 100,000", "people", "year", "age", "multiplier", "text")
MONEY_UNITS = (USD, USD_M, USD_PER_QALY)

FRAME = "The source's model"
INPUTS = "Inputs the source prints"
AGES = "Results by age at screening"
BASE = "Base case: 100,000 30-year-olds screened"
THRESHOLDS = "Threshold test prices"
RECOMPUTED = "The age-30 threshold test price, recomputed"
PRICES = "The age-30 result at other test prices"
SCENARIOS = "Scenario analyses at age 30"
SECTIONS = (FRAME, BASE, AGES, THRESHOLDS, RECOMPUTED, PRICES, SCENARIOS, INPUTS)   # the page's order

#: the half-width of each printed total's rounding: costs to USD 0.1 million, QALYs to whole QALYs
_COST_ROUNDING, _QALY_ROUNDING = 0.05, 0.5
#: the five ages the Results text prints, with Table 3's age-30 row; probability cost-effective at the threshold
_AGE_PROBABILITY = {20: 0.993, 30: 0.994, 40: 0.88, 50: 0.19, 60: 0.0}
_AGE_WHERE = "Results, 'Age at Time of Screening' (text)"
_T3 = "Table 3, row '{}'"


@dataclass(frozen=True)
class Figure:
    """One figure on the sheet. `value` is in the source's 2020 USD; `low` and `high` are its interval or range."""
    key: str
    section: str
    label: str
    value: float | None
    unit: str
    where: str
    basis: str = PRINTED
    low: float | None = None
    high: float | None = None
    places: int | None = None       # decimals as printed; None prints the decimals the value has
    text: str = ""                  # a wording figure's words, or the source's own words for a printed figure
    arithmetic: str = ""            # how a derived figure is computed from the figures it names
    note: str = ""
    on_page: bool = True


def _f(key, section, label, value, unit, where, **kw) -> Figure:
    return Figure(key, section, label, value, unit, where, **kw)


#: Table 3 of the source, scenario by scenario: (key, row as printed, what changes, the changed input and its unit,
#: incremental cost in USD million with its 95% UI, incremental QALYs with its UI, ICER with its UI, probability).
_SCENARIOS: tuple[tuple[Any, ...], ...] = (
    ("societal", "Societal Perspective", "Productivity losses counted", "societal", TEXT,
     (25.6, 16.4, 40.3), (495, 401, 757), (51_700, 24_200, 106_200), 0.999),
    ("assay_low", "Lower Genetic Assay Cost", "Assay cost", 100.0, USD,
     (19.6, 15.1, 24.4), (495, 401, 757), (39_700, 23_500, 51_800), 1.0),
    ("assay_high", "Higher Genetic Assay Cost", "Assay cost", 500.0, USD,
     (57.8, 45.3, 70.7), (495, 401, 757), (116_800, 71_200, 154_000), 0.44),
    ("adherence_low", "Lower Adherence to Follow-Up", "Adherence multiplier", 0.5, MULTIPLIER,
     (31.2, 24.9, 37.7), (292, 228, 436), (106_800, 66_700, 141_700), 0.57),
    ("adherence_high", "Higher Adherence to Follow-Up", "Adherence multiplier", 1.2, MULTIPLIER,
     (35.0, 28.0, 42.1), (570, 461, 883), (61_400, 37_000, 77_900), 1.0),
    ("no_cascade", "Without Cascade Testing", "Cascade testing uptake", 0.0, SHARE,
     (32.0, 25.2, 39.0), (436, 347, 692), (73_300, 42_000, 96_100), 0.98),
    ("cascade_high", "Higher Uptake of Cascade Testing", "Cascade testing uptake", 0.35, SHARE,
     (36.9, 29.3, 44.7), (582, 478, 865), (63_400, 41_100, 79_700), 1.0),
    ("prior_low", "Low Prior Knowledge", "Prior knowledge of variant", 0.07, SHARE,
     (34.5, 27.1, 41.7), (512, 413, 780), (67_400, 40_700, 88_000), 0.994),
    ("prior_high", "High Prior Knowledge", "Prior knowledge of variant", 0.11, SHARE,
     (33.4, 26.1, 40.4), (477, 386, 739), (69_900, 41_300, 93_000), 0.989),
    ("prevalence_low", "Low Variant Prevalence", "Total variant proportion", 0.011, SHARE,
     (31.4, 24.6, 37.9), (371, 303, 576), (84_600, 50_800, 108_100), 0.93),
    ("prevalence_high", "High Variant Prevalence", "Total variant proportion", 0.02, SHARE,
     (36.5, 29.1, 44.2), (618, 501, 945), (59_000, 35_900, 75_400), 1.0),
)
_SCENARIO_NOTES = {
    "prevalence_low": ("The Results text says QALYs fell 'to 124'; Table 3 prints 371, which is 124 fewer than the base "
                     "case's 495. The table's figure is used."),
}


def _printed() -> tuple[Figure, ...]:
    """Every printed figure, in the order the CSV lists them."""
    return tuple(_printed_model_inputs_and_base() + _printed_management_inputs() + _printed_ages_and_thresholds()
                 + _printed_scenarios())


def _printed_model_inputs_and_base() -> list[Figure]:
    base = _T3.format("Main (Base Case) Analysis")
    return [
        _f("frame.perspective", FRAME, "Perspective", None, TEXT, "Methods, 'Overall Approach'",
           text="US payer, direct medical costs (a societal scenario is in Table 3)"),
        _f("frame.price_year", FRAME, "Price year of its dollars", SOURCE_PRICE_YEAR, YEAR, "Methods, 'Overall Approach'"),
        _f("frame.horizon", FRAME, "Time horizon and cycle", None, TEXT, "Methods, 'Overall Approach'",
           text="Lifetime, in annual cycles"),
        _f("frame.discount", FRAME, "Discount rate, costs and QALYs", 0.03, SHARE,
           "Methods, 'Overall Approach'; Table 3, footnotes"),
        _f("frame.cohort", FRAME, "People in each modeled cohort", 100_000, PERSONS, "Methods, 'Overall Approach'"),
        _f("frame.threshold", FRAME, "Cost-effectiveness threshold", 100_000.0, USD_PER_QALY,
           "Abstract, 'Results of Sensitivity Analysis'; Table 3, footnotes"),
        _f("frame.ages", FRAME, "Ages at screening", None, TEXT,
           "Methods, 'Decision Model Structure'; Results, 'Age at Time of Screening'",
           text="41 cohorts, ages 20 to 60; the text prints results at 20, 30, 40, 50 and 60"),
        _f("in.prevalence_hboc", INPUTS, "Variant prevalence: hereditary breast and ovarian cancer", 0.0072, SHARE,
           "Table 1, 'Variant Prevalence', row 'Hereditary Breast and Ovarian Cancer (HBOC)'", low=0.0054, high=0.009,
           places=2),
        _f("in.prevalence_ls", INPUTS, "Variant prevalence: Lynch syndrome", 0.0035, SHARE,
           "Table 1, 'Variant Prevalence', row 'Lynch Syndrome (LS)'", low=0.0026, high=0.0044, places=2),
        _f("in.prevalence_fh", INPUTS, "Variant prevalence: familial hypercholesterolemia", 0.0043, SHARE,
           "Table 1, 'Variant Prevalence', row 'Familial Hypercholesterolemia (FH)'", low=0.0032, high=0.0054,
           places=2),
        _f("in.prevalence_total", INPUTS, "Total variant proportion", 0.015, SHARE,
           base + ", column 'Total Variant Proportion'"),
        _f("in.assay", INPUTS, "Screening assay cost, per person screened", 250.0, USD,
           "Table 1, 'Selected Costs', row 'Screening Assay Cost'; " + base, low=188.0, high=313.0),
        _f("in.followup", INPUTS, "Follow-up cost, per identified proband (confirmation testing and genetic counseling)",
           250.0, USD, "Table 1, 'Selected Costs', row 'Follow-Up Cost'; Methods, 'Cost and Quality-of-Life Parameters'",
           low=188.0, high=313.0, text="For identified probands, we assumed an additional cost of $250",
           note="Charged per identified proband, not per person screened: part of the cost other than the assay."),
        _f("in.adherence", INPUTS, "Adherence multiplier on recommended follow-up", 1.0, MULTIPLIER,
           base + ", column 'Follow-Up Multiplier'",
           note="Table 3 calls it the follow-up multiplier (0.5 and 1.2 in its scenarios); it scales adherence, not "
                "the USD 250 follow-up cost."),
        _f("in.inform", INPUTS, "Probands who inform their first-degree relatives", 0.70, SHARE,
           "Table 1, 'Cascade Testing', row 'Proportion Who Inform Their Family Members'", low=0.53, high=0.88),
        _f("in.relatives_tested", INPUTS, "Informed relatives who are tested", 0.20, SHARE,
           "Table 1, 'Cascade Testing', row 'Proportion of Family Members Who Get Tested'", low=0.15, high=0.25),
        _f("in.cascade", INPUTS, "Cascade testing uptake (70% x 20%)", 0.14, SHARE,
           base + ", column 'Cascade Testing Uptake' and its footnote"),
        _f("in.prior", INPUTS, "Probands who already know their variant", 0.09, SHARE,
           base + ", column 'Prior Knowledge of Variant' and its footnote"),
        _f("in.population", INPUTS, "Who the inputs describe", None, TEXT,
           "Methods, 'Variant Prevalence Parameters'; Abstract, 'Limitations'",
           text=("prevalence from the Healthy Nevada Project, weighted to the US population; inputs drawn mainly from "
                 "European-ancestry cohorts")),
        _f("base.cost", BASE, "Incremental cost", 33.9, USD_M, base + ", column 'Incremental Cost (95% UI)'",
           low=27.0, high=41.1, places=1),
        _f("base.qalys", BASE, "Incremental QALYs", 495.0, QALY, base + ", column 'Incremental QALYs (95% UI)'",
           low=401.0, high=757.0),
        _f("base.icer", BASE, "Incremental cost-effectiveness ratio", mt.HEREDITARY_PANEL_ICER[30], USD_PER_QALY,
           base + ", column 'ICER (95% UI)'", low=41_800.0, high=88_900.0),
        _f("base.probability", BASE, "Probability cost-effective at the threshold (5,000 simulations)",
           _AGE_PROBABILITY[30], SHARE, base + ", column 'Cost-Effectiveness Probability'"),
        _f("base.cancers", BASE, "Fewer cancers (breast, ovarian and colorectal)", 101.0, PEOPLE,
           "Results, 'Base-Case Analysis'; Table 2, 'Total Cancers'", low=77.0, high=127.0),
        _f("base.breast", BASE, "Fewer breast cancers", 45.0, PEOPLE, "Results, 'Base-Case Analysis'", low=31.0, high=61.0),
        _f("base.ovarian", BASE, "Fewer ovarian cancers", 8.0, PEOPLE, "Results, 'Base-Case Analysis'", low=3.0, high=12.0),
        _f("base.colorectal", BASE, "Fewer colorectal cancers", 48.0, PEOPLE, "Results, 'Base-Case Analysis'",
           low=32.0, high=68.0),
        _f("base.cardiovascular", BASE, "Fewer cardiovascular events", 15.0, PEOPLE, "Results, 'Base-Case Analysis'",
           low=4.0, high=28.0),
        _f("base.mi", BASE, "Fewer myocardial infarctions", 9.0, PEOPLE, "Results, 'Base-Case Analysis'", low=3.0, high=18.0),
        _f("base.stroke", BASE, "Fewer strokes", 6.0, PEOPLE, "Results, 'Base-Case Analysis'", low=2.0, high=10.0),
    ]


def _printed_management_inputs() -> list[Figure]:
    """Table 1's unit costs of managing an identified carrier, the uptake of each intervention, the share of relatives who carry
    the variant, and the prior knowledge by condition: the figures `econ/program/payer_budget.py` reads (A12), kept here so each
    source figure has one copy. USD 2020, as printed."""
    t1c, t1u = "Table 1, 'Selected Costs', row '{}'", "Table 1, 'Risk-Reducing Intervention Uptake', row '{}'"
    out = [
        _f("in.cost_mastectomy", INPUTS, "Risk-reducing mastectomy, cost", 22_110.0, USD, t1c.format("Mastectomy"),
           low=16_583.0, high=27_638.0),
        _f("in.cost_rrso", INPUTS, "Risk-reducing salpingo-oophorectomy, cost", 8_476.0, USD, t1c.format("Salpingo-Oophorectomy"),
           low=6_357.0, high=10_595.0),
        _f("in.cost_mammography", INPUTS, "Mammography, cost", 228.0, USD, t1c.format("Mammography"), low=171.0, high=285.0),
        _f("in.cost_mri", INPUTS, "Breast magnetic resonance imaging, cost", 1_403.0, USD,
           t1c.format("Magnetic Resonance Imaging"), low=1_052.0, high=1_754.0),
        _f("in.cost_colonoscopy", INPUTS, "Colonoscopy surveillance for Lynch syndrome, cost a year", 1_555.0, USD,
           t1c.format("CRC Colonoscopy Surveillance (annual)"), low=1_166.0, high=1_944.0),
        _f("in.cost_statin", INPUTS, "Statin therapy, cost a year", 312.0, USD, t1c.format("Statins (annual)"),
           low=234.0, high=390.0),
        _f("in.uptake_colonoscopy", INPUTS, "Lynch carriers who take up increased colonoscopy surveillance", 0.80, SHARE,
           t1u.format("LS Increased Colonoscopy Surveillance, Ages 20-75"), low=0.60, high=1.0),
        _f("in.uptake_statin", INPUTS, "Familial hypercholesterolemia carriers tested who take statins", 0.60, SHARE,
           t1u.format("FH Proportion of Tested Individuals Who Take Statins"), low=0.45, high=0.75),
        _f("in.relatives_carriers", INPUTS, "Relatives tested who carry the variant", 0.50, SHARE,
           "Table 1, 'Cascade Testing', row 'Proportion of Family Members With Variants'", low=0.38, high=0.63,
           note="Tier 'Assumption' in the source's own table."),
        _f("in.prior_hboc", INPUTS, "Prior knowledge of the variant: hereditary breast and ovarian cancer", 0.17, SHARE,
           "Table 3, footnote ** (and Methods, 'Variant Prevalence Parameters')",
           note="Applies to the women among the probands: the footnote weights it by 51% (females only)."),
        _f("in.prior_ls", INPUTS, "Prior knowledge of the variant: Lynch syndrome", 0.13, SHARE,
           "Table 3, footnote ** (and Methods, 'Variant Prevalence Parameters')"),
        _f("in.prior_fh", INPUTS, "Prior knowledge of the variant: familial hypercholesterolemia (a prior diagnosis)", 0.05,
           SHARE, "Table 3, footnote **", note="Methods call it an age-based proportion; the footnote uses 5%."),
        _f("in.female_share_footnote", INPUTS, "The female share the footnote applies to HBOC prior knowledge", 0.51, SHARE,
           "Table 3, footnote **"),
    ]
    for age, share, lo, hi in ((30, 0.15, 0.11, 0.19), (40, 0.30, 0.23, 0.38), (50, 0.36, 0.27, 0.45), (60, 0.36, 0.27, 0.45)):
        out.append(_f(f"in.uptake_rrm.{age}", INPUTS, f"Cumulative risk-reducing mastectomy by age {age}", share, SHARE,
                      t1u.format(f"Cumulative Mastectomy by Age {age}") if age == 30 else
                      f"Table 1, 'Risk-Reducing Intervention Uptake', row 'by Age {age}' under 'Cumulative Mastectomy'",
                      low=lo, high=hi))
    for age, share, lo, hi in ((30, 0.08, 0.06, 0.10), (40, 0.48, 0.36, 0.60), (50, 0.68, 0.51, 0.85), (60, 0.74, 0.56, 0.93)):
        out.append(_f(f"in.uptake_rrso.{age}", INPUTS, f"Cumulative risk-reducing salpingo-oophorectomy by age {age}", share,
                      SHARE,
                      t1u.format(f"Cumulative Salpingo-Oophorectomy by Age {age}") if age == 30 else
                      f"Table 1, 'Risk-Reducing Intervention Uptake', row 'by Age {age}' under 'Cumulative Salpingo-Oophorectomy'",
                      low=lo, high=hi))
    return out


def _printed_ages_and_thresholds() -> list[Figure]:
    base = _T3.format("Main (Base Case) Analysis")
    out: list[Figure] = []
    for age, icer in sorted(mt.HEREDITARY_PANEL_ICER.items()):
        a = int(age)
        where = base if a == 30 else _AGE_WHERE
        out += [_f(f"age.{a}.icer", AGES, f"ICER, screened at {a}", icer, USD_PER_QALY, where),
                _f(f"age.{a}.probability", AGES, f"Probability cost-effective, screened at {a}", _AGE_PROBABILITY[a],
                   SHARE, where)]
    out += [
        _f("age.limit", AGES, "Oldest age at which screening is cost-effective at the threshold (deterministic), about",
           float(mt.HEREDITARY_PANEL_MAX_AGE_AT_100K), AGE, _AGE_WHERE),
        _f("age.conclusion", AGES, "The source's conclusion", None, TEXT, "Abstract, 'Conclusion'",
           text=("likely cost-effective in US adults younger than 40, if the test costs relatively little and probands "
                 "can reach preventive care")),
    ]
    thr_where = "Abstract, 'Results of Sensitivity Analysis'; Results, 'Effect of Assay Cost'"
    not_recomputed = ("Shown as printed: the article prints no per-100,000 cost or QALYs at this age, so it is not "
                      "recomputed here.")
    out += [
        _f("threshold.30", THRESHOLDS, "Assay price at which the ICER reaches the threshold, screened at 30", 413.0, USD,
           thr_where, note="Recomputed in the next section."),
        _f("threshold.40", THRESHOLDS, "The same, screened at 40", 290.0, USD, thr_where, note=not_recomputed),
        _f("threshold.50", THRESHOLDS, "The same, screened at 50", 166.0, USD, thr_where, note=not_recomputed),
    ]
    return out


def _printed_scenarios() -> list[Figure]:
    out: list[Figure] = []
    for key, row, changes, value, unit, cost, qalys, icer, prob in _SCENARIOS:
        where = _T3.format(row)
        note = _SCENARIO_NOTES.get(key, "")
        given = (_f(f"scenario.{key}.input", SCENARIOS, f"{row}: what changes", None, TEXT, where, text=changes)
                 if unit == TEXT else
                 _f(f"scenario.{key}.input", SCENARIOS, f"{row}: {changes.lower()}", value, unit, where,
                    places=1 if key.startswith("prevalence") else None))      # printed as 1.1% and 2.0%
        out += [given,
                _f(f"scenario.{key}.cost", SCENARIOS, f"{row}: incremental cost", cost[0], USD_M, where,
                   low=cost[1], high=cost[2], places=1),
                _f(f"scenario.{key}.qalys", SCENARIOS, f"{row}: incremental QALYs", float(qalys[0]), QALY, where,
                   low=float(qalys[1]), high=float(qalys[2]), note=note),
                _f(f"scenario.{key}.icer", SCENARIOS, f"{row}: ICER", float(icer[0]), USD_PER_QALY, where,
                   low=float(icer[1]), high=float(icer[2])),
                _f(f"scenario.{key}.probability", SCENARIOS, f"{row}: probability cost-effective", prob, SHARE, where)]
    return out


@dataclass(frozen=True)
class Terms:
    """The age-30 totals the threshold test price is recomputed from, in 2020 USD per 100,000 screened."""
    cohort: float
    threshold: float          # the source's, USD per QALY
    qalys: float
    price_low: float          # the two assay-cost scenarios' prices and incremental costs
    cost_low: float
    price_high: float
    cost_high: float
    price_base: float
    cost_base: float
    carrier_share: float      # carries the net value into the break-even function; the result does not depend on it
    per_assay_dollar: float   # USD added per assay dollar, per 100,000 screened (passed to ProgramInputs as uptake)
    other_cost: float         # the incremental cost other than the assay

    @property
    def benefit(self) -> float:
        return self.qalys * self.threshold

    @property
    def net_at_zero_price(self) -> float:
        return self.benefit - self.other_cost


def _values(figs: tuple[Figure, ...]) -> dict[str, float]:
    """The numeric figures by key (a wording figure has no value)."""
    return {f.key: float(f.value) for f in figs if f.value is not None}


def terms(printed: tuple[Figure, ...] | None = None, *, charge_everyone: bool = False) -> Terms:
    """The age-30 terms from the printed figures. USD 413 is not among them. By default the cost added per assay dollar
    is the rate the two assay-cost scenarios imply; `charge_everyone` makes it the whole cohort instead, as if every one
    of the 100,000 paid the full price (the reading that fails)."""
    v = _values(printed or _printed())
    cohort, price_base, cost_base = v["frame.cohort"], v["in.assay"], v["base.cost"] * 1e6
    lo_p, hi_p = v["scenario.assay_low.input"], v["scenario.assay_high.input"]
    lo_c, hi_c = v["scenario.assay_low.cost"] * 1e6, v["scenario.assay_high.cost"] * 1e6
    per_dollar = cohort if charge_everyone else (hi_c - lo_c) / (hi_p - lo_p)
    return Terms(cohort=cohort, threshold=v["frame.threshold"], qalys=v["base.qalys"],
                 price_low=lo_p, cost_low=lo_c, price_high=hi_p, cost_high=hi_c, price_base=price_base,
                 cost_base=cost_base, carrier_share=v["in.prevalence_total"],
                 per_assay_dollar=per_dollar, other_cost=cost_base - price_base * per_dollar)


def program_inputs(t: Terms, test_price: float, *, carrier_share: float | None = None) -> pop.ProgramInputs:
    """The terms as `ProgramInputs`. The article prints no count of identified probands, so the net value at a zero test
    price is carried per carrier, and the follow-up is inside the cost other than the assay; the split cannot move the
    break-even (`tests/unit/test_tier1_panel_sheet_a6.py`). The cost added per assay dollar is passed as the uptake: the
    break-even is the net value at a zero price over it, whatever makes it less than the cohort."""
    share = t.carrier_share if carrier_share is None else carrier_share
    return pop.ProgramInputs(eligible_population=int(t.cohort), uptake=t.per_assay_dollar / t.cohort, test_cost=float(test_price),
                             actionable_yield=share, value_per_actionable=t.net_at_zero_price / (t.per_assay_dollar * share),
                             followup_cost_per_actionable=0.0)


def break_even(t: Terms) -> dict:
    """`max_justifiable_test_price` on the terms: the break-even test price and the function's own label."""
    return pop.max_justifiable_test_price(program_inputs(t, 0.0))


def rounding_range(printed: tuple[Figure, ...] | None = None, *, charge_everyone: bool = False) -> tuple[float, float]:
    """The break-even over every combination of the printed totals at the ends of their rounding (USD 0.05 million on
    each cost, half a QALY): the range a recomputation from the printed figures can reach."""
    t0 = terms(printed, charge_everyone=charge_everyone)
    out = []
    for dl, db, dh, dq in itertools.product(*[(-_COST_ROUNDING, _COST_ROUNDING)] * 3, (-_QALY_ROUNDING, _QALY_ROUNDING)):
        lo_c, base_c, hi_c = t0.cost_low + dl * 1e6, t0.cost_base + db * 1e6, t0.cost_high + dh * 1e6
        per_dollar = t0.cohort if charge_everyone else (hi_c - lo_c) / (t0.price_high - t0.price_low)
        other = base_c - t0.price_base * per_dollar
        out.append(((t0.qalys + dq) * t0.threshold - other) / per_dollar)
    return min(out), max(out)


def at_test_price(price: float, *, age: int = 30, t: Terms | None = None) -> dict:
    """The age-30 result at an assay price in 2020 USD: the ICER and the net value per person screened at the source's
    threshold, along the line the printed assay-cost rows set. Refused at another age (no per-100,000 totals there)."""
    if age != 30:
        raise ValueError(f"the article prints per-100,000 totals at age 30 alone, not at {age}")
    if not (isinstance(price, int | float) and math.isfinite(price) and price >= 0):
        raise ValueError(f"a test price is a non-negative amount, got {price!r}")
    t = t or terms()
    value = pop.program_value(program_inputs(t, price))
    inside = t.price_low <= price <= t.price_high
    return {"price": float(price), "icer": round((t.other_cost + t.per_assay_dollar * price) / t.qalys, 2),
            "net_value_per_person": round(value["net_value"] / t.cohort, 2),
            "basis": (f"between the source's printed assay-cost scenarios (USD {t.price_low:g} and USD "
                      f"{t.price_high:g})" if inside else
                      f"beyond the source's printed assay-cost scenarios (USD {t.price_low:g} and USD "
                      f"{t.price_high:g}), on the same line")}


def _price_key(p: float) -> str:
    return "price." + f"{p:.2f}".rstrip("0").rstrip(".").replace(".", "_")


def _derived(printed: tuple[Figure, ...], test_prices=()) -> tuple[Figure, ...]:
    t, every = terms(printed), terms(printed, charge_everyone=True)
    be = break_even(t)
    be_every = break_even(every)["break_even_test_price"]
    lo, hi = rounding_range(printed)
    lo_e, hi_e = rounding_range(printed, charge_everyone=True)
    printed_413 = _values(printed)["threshold.30"]
    reproduces = lo <= printed_413 <= hi
    m = 1e6
    rows = [
        _f("recomputed.per_assay_dollar", RECOMPUTED, "Cost added per assay dollar, per 100,000 screened",
           t.per_assay_dollar, USD_PER_ASSAY_DOLLAR, _T3.format("Lower Genetic Assay Cost") + "; " + _T3.format("Higher Genetic Assay Cost"),
           basis=DERIVED, arithmetic=f"(USD {t.cost_high / m:.1f} million - USD {t.cost_low / m:.1f} million) / "
                               f"(USD {t.price_high:g} - USD {t.price_low:g})"),
        _f("recomputed.other_cost", RECOMPUTED, "Incremental cost other than the assay (follow-up, cascade testing, "
           "prevention, minus averted disease)", t.other_cost / m, USD_M, _T3.format("Main (Base Case) Analysis"),
           basis=DERIVED, places=3,
           arithmetic=f"USD {t.cost_base / m:.1f} million - USD {t.price_base:g} x {fmt.count(t.per_assay_dollar)}"),
        _f("recomputed.benefit", RECOMPUTED, "The QALYs valued at the threshold", t.benefit / m, USD_M,
           _T3.format("Main (Base Case) Analysis"), basis=DERIVED, places=1,
           arithmetic=f"{t.qalys:g} x USD {fmt.count(t.threshold)}"),
        _f("recomputed.net_at_zero", RECOMPUTED, "Net value at a zero test price", t.net_at_zero_price / m, USD_M,
           "the two lines above", basis=DERIVED, places=3,
           arithmetic=f"USD {t.benefit / m:.1f} million - USD {t.other_cost / m:.3f} million"),
        _f("recomputed.break_even", RECOMPUTED, "Break-even test price", be["break_even_test_price"], USD,
           "the lines above", basis=DERIVED, low=lo, high=hi, places=2,
           arithmetic=f"USD {t.net_at_zero_price / m:.3f} million / {fmt.count(t.per_assay_dollar)}",
           note=f"{be['label']}. The range is what the rounding of the printed totals allows."),
        _f("recomputed.reproduces", RECOMPUTED, "Against the printed USD 413", None, TEXT, "the line above",
           basis=DERIVED, text=("reproduced: the printed figure lies inside the range" if reproduces else
                                "not reproduced: the printed figure lies outside the range"),
           arithmetic=f"USD {lo:.2f} to {hi:.2f} against USD {printed_413:g}"),
        _f("recomputed.everyone_charged", RECOMPUTED, "Break-even if every one of the 100,000 paid the full assay price",
           be_every, USD, _T3.format("Main (Base Case) Analysis"), basis=DERIVED, low=lo_e, high=hi_e, places=2,
           arithmetic=f"USD {t.price_base:g} + (USD {t.benefit / m:.1f} million - USD {t.cost_base / m:.1f} million) / "
                      f"{fmt.count(t.cohort)}",
           note=("Does not reproduce the printed USD 413, so the sheet uses the cost per assay dollar the printed "
                 "costs imply.")),
        _f("recomputed.per_carrier", RECOMPUTED, "Net value at a zero test price per carrier",
           t.net_at_zero_price / (t.per_assay_dollar * t.carrier_share), USD, "the lines above; Table 3, 'Total Variant Proportion'",
           basis=DERIVED, places=2, on_page=False,
           arithmetic=f"USD {t.net_at_zero_price / m:.3f} million / ({fmt.count(t.per_assay_dollar)} x 1.5%)",
           note=("Carries the net value into the break-even function. The article prints no count of identified "
                 "probands; the break-even does not depend on this split.")),
    ]
    v = _values(printed)
    printed_icer = {v[f"scenario.{k}.input"]: v[f"scenario.{k}.icer"] for k in ("assay_low", "assay_high")}
    printed_icer[t.price_base] = v["base.icer"]
    prices = sorted({t.price_low, t.price_base, round(be["break_even_test_price"], 2), t.price_high,
                     *(float(p) for p in test_prices)})
    for p in prices:
        r = at_test_price(p, t=t)
        k = _price_key(p)
        shown = f"{p:.2f}".rstrip("0").rstrip(".")
        icer_note = (f"Printed: USD {fmt.count(printed_icer[p])} per QALY." if p in printed_icer else "")
        rows += [
            _f(f"{k}.icer", PRICES, f"ICER at a USD {shown} test", r["icer"], USD_PER_QALY, "the lines above",
               basis=DERIVED, places=0, arithmetic=(f"(USD {t.other_cost / m:.3f} million + {fmt.count(t.per_assay_dollar)} x "
                                                    f"USD {shown}) / {t.qalys:g}"),
               note=" ".join(x for x in (icer_note, r["basis"][0].upper() + r["basis"][1:] + ".") if x)),
            _f(f"{k}.net", PRICES, f"Net value per person screened at a USD {shown} test, at the threshold",
               r["net_value_per_person"], USD, "the lines above", basis=DERIVED, places=2,
               arithmetic=(f"(USD {t.net_at_zero_price / m:.3f} million - {fmt.count(t.per_assay_dollar)} x USD {shown}) / "
                           f"{fmt.count(t.cohort)}")),
        ]
    for f in printed:
        if f.section == AGES and f.key.endswith(".icer") and f.value is not None:
            below = f.value <= t.threshold
            rows.append(_f(f.key.replace(".icer", ".verdict"), AGES, f.label.replace("ICER", "At the threshold"),
                           None, TEXT, f.where, basis=DERIVED,
                           text=("below it: cost-effective" if below else "above it: not cost-effective"),
                           arithmetic=(f"USD {fmt.count(f.value)} " + ("<=" if below else ">")
                                       + f" USD {fmt.count(t.threshold)} per QALY")))
    return tuple(rows)


def _derived_inputs(printed: tuple[Figure, ...]) -> tuple[Figure, ...]:
    """Printed arithmetic of the inputs, recomputed: the prior knowledge of Table 3 (9%) from its footnote's components, a
    prevalence-weighted average of 17% of HBOC (women only, 51% of probands), 13% of Lynch and 5% of FH probands."""
    v = _values(printed)
    w = (v["in.prevalence_hboc"] * v["in.prior_hboc"] * v["in.female_share_footnote"]
         + v["in.prevalence_ls"] * v["in.prior_ls"] + v["in.prevalence_fh"] * v["in.prior_fh"]) / v["in.prevalence_total"]
    return (_f("recomputed.prior_knowledge", INPUTS, "Prior knowledge of the variant, recomputed from its printed components", w,
               SHARE, "Table 3, footnote **; Table 1, 'Variant Prevalence'", basis=DERIVED, places=1,
               arithmetic="(0.72% x 17% x 51% + 0.35% x 13% + 0.43% x 5%) / 1.5%",
               note="Prints as 8.6%, which the source rounds to the 9% in its Table 3."),)


def figures(test_prices=()) -> tuple[Figure, ...]:
    """Every figure on the sheet, printed and derived. `test_prices` (2020 USD) adds age-30 rows at those prices."""
    printed = _printed()
    return printed + _derived_inputs(printed) + _derived(printed, test_prices)


@functools.cache
def _printed_by_key() -> dict[str, Figure]:
    return {f.key: f for f in _printed()}


def printed(key: str) -> Figure:
    """One printed figure of the source by its key, so a model reads each source figure from this table and keeps no copy."""
    try:
        return _printed_by_key()[key]
    except KeyError:
        raise KeyError(f"no printed figure {key!r} in the Guzauskas 2023 table") from None


def printed_value(key: str) -> float:
    """The printed value of a numeric figure, in the source's units (USD 2020 for money)."""
    v = printed(key).value
    if v is None:
        raise ValueError(f"{key!r} is a wording figure, with no value")
    return float(v)


# ── display: one function for the page and the CSV ────────────────────────────────────────────────────────────────────
def factor() -> float:
    """2020 USD to the registry's price year, by the medical-care price index alone (D-038)."""
    return mt.price_factor(SOURCE_PRICE_YEAR)


def _number(v: float, places: int | None) -> str:
    return f"{v:,.{places}f}" if places is not None else f"{v:,.3f}".rstrip("0").rstrip(".")


def _share(v: float, places: int | None) -> str:
    return (f"{v * 100:.{places}f}" if places is not None else f"{v * 100:.2f}".rstrip("0").rstrip(".")) + "%"


def shown(f: Figure, v: float | None = None) -> str:
    """The figure as the source writes it: source amounts as "USD ...", shares as percentages."""
    v = f.value if v is None else v
    if f.unit == TEXT or v is None:
        return f.text
    sign = "-" if v < 0 else ""          # the sign leads, as in GenomeLens's own amounts
    if f.unit == USD:
        return f"{sign}USD {_number(abs(v), f.places)}"
    if f.unit == USD_M:
        return f"{sign}USD {_number(abs(v), f.places)} million"
    if f.unit == USD_PER_QALY:
        return f"{sign}USD {_number(abs(v), f.places)} per QALY"
    if f.unit == USD_PER_ASSAY_DOLLAR:          # a ratio of dollars, so a restatement leaves it unchanged
        return f"{sign}USD {_number(abs(v), f.places)} per assay dollar"
    if f.unit == SHARE:
        return _share(v, f.places)
    if f.unit in (YEAR, AGE, MULTIPLIER):
        return f"{v:g}"
    return _number(v, f.places)


def shown_restated(f: Figure, v: float | None = None) -> str:
    """A source amount in the registry's price year, in GenomeLens's own style; "" for anything that is not money."""
    v = f.value if v is None else v
    if f.unit not in MONEY_UNITS or v is None:
        return ""
    x = v * factor()
    if f.unit == USD_M:
        return f"${_number(x, 2)} million"
    return fmt.money(x) + (" per QALY" if f.unit == USD_PER_QALY else "")


def shown_range(f: Figure) -> str:
    """The interval or range, with the unit written once: "USD 27.0 to 41.1 million", "0.54% to 0.90%"."""
    if f.low is None or f.high is None:
        return ""
    if f.unit == SHARE:
        return f"{_share(f.low, f.places)} to {_share(f.high, f.places)}"
    lo, hi = _number(f.low, f.places), _number(f.high, f.places)
    if f.unit in (USD, USD_PER_QALY):
        return f"USD {lo} to {hi}"
    if f.unit == USD_M:
        return f"USD {lo} to {hi} million"
    return f"{lo} to {hi}"


def shown_range_restated(f: Figure) -> str:
    """The same range in the registry's price year; "" for anything that is not money."""
    if f.unit not in MONEY_UNITS or f.low is None or f.high is None:
        return ""
    lo, hi = f.low * factor(), f.high * factor()
    if f.unit == USD_M:
        return f"${_number(lo, 2)} to ${_number(hi, 2)} million"
    return f"{fmt.money(lo)} to {fmt.money(hi)}"


def rows(test_prices=()) -> list[dict]:
    """One dict per figure: the CSV's columns, and every string the page prints."""
    f26, out = factor(), []
    for f in figures(test_prices):
        money = f.unit in MONEY_UNITS and f.value is not None
        rng, rng26 = shown_range(f), shown_range_restated(f)
        out.append({
            "key": f.key, "section": f.section, "label": f.label, "basis": f.basis,
            "value": "" if f.value is None else f.value, "low": "" if f.low is None else f.low,
            "high": "" if f.high is None else f.high, "unit": f.unit, "shown": shown(f), "range_shown": rng,
            f"value_{ep.price_year()}": round(f.value * f26, 2) if money and f.value is not None else "",
            f"shown_{ep.price_year()}": shown_restated(f), f"range_{ep.price_year()}": rng26,
            "where_in_source": f.where, "wording": f.text, "arithmetic": f.arithmetic, "note": f.note,
            "on_page": "yes" if f.on_page else "no"})
    return out


def csv_text(test_prices=()) -> str:
    """The CSV of every figure, with the table and row each comes from."""
    data = rows(test_prices)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(data)
    return buf.getvalue()


def page_text() -> dict:
    """The sheet's prose. Every sentence that travels with the figures is written here, not in the renderer."""
    t, py, f26 = terms(), ep.price_year(), factor()
    be = break_even(t)
    be_every = break_even(terms(charge_everyone=True))["break_even_test_price"]
    lo, hi = rounding_range()
    thr26 = fmt.money(t.threshold * f26)
    return {
        "title": "Screening adults for Lynch syndrome, HBOC and familial hypercholesterolemia: a program sheet",
        "label": LABEL,
        "intro": ("What population genomic screening for three CDC Tier 1 conditions is worth to a US payer, "
                  f"as one published model prints it (Guzauskas et al., 2023), with its dollars restated to {py}. It is "
                  "not a GenomeLens model run and not any person's value: every figure is the source's, or arithmetic "
                  "on the source's figures written beside it. The CSV that accompanies this page lists every figure "
                  "with the table and row it comes from."),
        "notes": (
            ("Dollars", f"Restated from 2020 to {py} by the BLS consumer price index for medical care (CPI-U, annual "
                        f"averages), a factor of {f26:.5f}; the {py} average is preliminary, the mean of January to "
                        "September. Nothing else changes: QALYs, probabilities and the source's verdicts are as "
                        f"printed, and its threshold is restated with its costs, to {thr26} per QALY. GenomeLens's own "
                        f"threshold ({fmt.money(ep.value('wtp_per_qaly'))} per QALY) is not used here: the verdicts "
                        "stay the source's, at the source's threshold."),
            ("The follow-up cost", "The source charges its USD 250 follow-up (confirmation testing and genetic "
                                   "counseling) per identified proband, not per person screened: \"For identified "
                                   "probands, we assumed an additional cost of $250\" (Methods, 'Cost and "
                                   "Quality-of-Life Parameters'). It is part of the cost other than the assay, so a "
                                   "test price here is the assay's alone. The article prints no count of identified "
                                   "probands, so the follow-up is not a line of its own."),
            ("The threshold test price", "Recomputed from three printed totals, never from the printed USD 413: each "
                                         f"assay dollar adds USD {fmt.count(t.per_assay_dollar)} per 100,000 "
                                         "screened (Table 3's two "
                                         "assay-cost rows), the rest of the incremental cost is "
                                         f"USD {t.other_cost / 1e6:.3f} million, and 495 QALYs at the threshold are "
                                         f"worth USD {t.benefit / 1e6:.1f} million. That gives "
                                         f"USD {be['break_even_test_price']:.2f}, inside the USD {lo:.2f} to "
                                         f"{hi:.2f} the rounding of those totals allows. If every one of the 100,000 "
                                         f"paid the full price it would be USD {be_every:.2f}, which does not reproduce "
                                         "it. The article does not say why each assay dollar adds less than USD 100,000 "
                                         "(its Figure 1 caption says everyone screened incurs the screening cost; its "
                                         "methods mention persons who declined screening), and its supplementary material "
                                         f"was not read. {be['label']}."),
            ("Ages 40 and 50", "The article prints no per-100,000 cost or QALYs at 40 or 50 (its Figure 2 shows them "
                               "as bars), so their threshold test prices, USD 290 and USD 166, are shown as printed "
                               "and not recomputed, and other test prices are worked at age 30 alone."),
            ("Who the inputs describe", "The source's prevalence comes from the Healthy Nevada Project, weighted to "
                                        "the US population, and its inputs mainly from European-ancestry cohorts; "
                                        "results differ across ancestries and health systems."),
            ("The source's text and its table", _SCENARIO_NOTES["prevalence_low"]),
        ),
        "source": SOURCE,
        "price_year": py,
    }


__all__ = [
    "AGES",
    "BASE",
    "DERIVED",
    "FRAME",
    "INPUTS",
    "LABEL",
    "MONEY_UNITS",
    "PRICES",
    "PRINTED",
    "RECOMPUTED",
    "SCENARIOS",
    "SECTIONS",
    "SOURCE",
    "SOURCE_PRICE_YEAR",
    "SOURCE_SHORT",
    "THRESHOLDS",
    "Figure",
    "Terms",
    "at_test_price",
    "break_even",
    "csv_text",
    "factor",
    "figures",
    "page_text",
    "printed",
    "printed_value",
    "program_inputs",
    "rounding_range",
    "rows",
    "shown",
    "shown_range",
    "shown_range_restated",
    "shown_restated",
    "terms",
]
