# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lynch syndrome surveillance economics, stratified by gene.

THE GENE IS THE PARAMETER, NOT "LYNCH". Colorectal risk to age 75 runs
from about 10% for the lowest-penetrance gene to about 57% for the
highest -- a fivefold spread across four genes that are routinely
managed under one protocol. A uniform protocol buys the low-penetrance
carrier surveillance against a risk that may sit near population
baseline, and the published confidence interval for that gene spans
from below-average to high-penetrance, so the data cannot exclude
either extreme.

THE BENEFIT LIVES IN SURVEYING AT ALL, NOT IN SURVEYING OFTEN. A
controlled comparison against no surveillance reports a 62% reduction in
colorectal cancer and no cancer deaths in the surveilled arm. But a
prospective comparison ACROSS intervals -- annual against one-to-two
yearly against two-to-three yearly -- found no significant difference in
incidence or stage. Economically that is decisive: the marginal
colonoscopy in an annual protocol is close to pure added cost, and any
model that credits shortening the interval with extra benefit is
crediting something the evidence does not show. The one such credit used
here is Kang 2022's stated assumption (a hazard ratio 0.05 lower for each
year shorter than the 3-yearly interval it was fitted at); it is an
assumption, labeled as one, and is not extrapolated to ten-year intervals.

THE INCREMENTAL QUESTION IS UNANSWERED IN THE LITERATURE. The one
management cost-effectiveness analysis found compares surveillance
against NO INTERVENTION. What this engine needs is surveillance against
average-risk screening, because an identified carrier would otherwise
receive that, not nothing. Borrowing the published ratio would import a
comparator nobody faces. The increment has to be constructed: `lifetime_rows`
constructs it here against NO surveillance, which overstates it (the comparator
is labeled an assumption wherever the value is printed), and an average-risk
screening arm is not built.

AGE-CONDITIONAL RISK IS NOT PUBLISHED AS A TABLE. Cumulative incidence
runs from age 25. A carrier unaffected at 45 has already survived part
of that hazard, so applying the from-25 figure to them OVERSTATES
remaining risk. No source consulted publishes the conditional form, and
deriving it would require assumptions the sources do not state.

THE TWO LARGEST COHORTS DISAGREE by 10 to 14 absolute points at age 70
for the high-penetrance genes, because one follows a surveilled cohort
and the other is family-ascertained. Choosing a point estimate is
choosing a source population, and that is recorded rather than hidden.

AND COLORECTAL CANCER IS NO LONGER WHERE THE DEATHS ARE. Among
surveilled carriers, more deaths followed non-colorectal Lynch cancers
than colorectal ones. A colonoscopy-only model understates the residual
burden precisely because colonoscopy works.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.lynch_surveillance` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.lynch_surveillance"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "lynch_surveillance", _sys.modules[__name__])

from dataclasses import dataclass

PLSD = ("Dominguez-Valentin M et al., Genet Med 2020;22:15-25. "
        "PMID 31337882. Prospective Lynch Syndrome Database, 6350 "
        "carriers, 51,646 follow-up years.")
CEA = ("Kastrinos F et al., Gastroenterology 2021. PMID 33839100. "
       "State-transition model, healthy 25-year-old carriers, 2019 USD.")


@dataclass(frozen=True)
class GeneRisk:
    """Cumulative incidence to age 75, by sex where reported."""

    gene: str
    colorectal_female: float
    colorectal_male: float
    endometrial: float | None
    ovarian: float | None
    colorectal_ci: tuple[float, float]

    @property
    def interval_spans_population_baseline(self) -> bool:
        """True when the interval cannot exclude near-average risk."""
        return self.colorectal_ci[0] < 0.05


RISKS: dict[str, GeneRisk] = {
    "MLH1": GeneRisk("MLH1", 0.483, 0.571, 0.370, 0.110, (0.409, 0.679)),
    "MSH2": GeneRisk("MSH2", 0.466, 0.514, 0.489, 0.174, (0.391, 0.650)),
    "MSH6": GeneRisk("MSH6", 0.203, 0.182, 0.411, 0.108, (0.079, 0.432)),
    "PMS2": GeneRisk("PMS2", 0.104, 0.104, 0.128, 0.030, (0.029, 0.408)),
}


@dataclass(frozen=True)
class OptimalStrategy:
    """The published cost-effective protocol, by gene."""

    gene: str
    start_age: int
    interval_years: int
    total_cost_per_carrier: float
    total_qalys_per_carrier: float


#: Note how far these diverge: a uniform protocol overspends badly on
#: the low-penetrance genes.
OPTIMAL: dict[str, OptimalStrategy] = {
    "MLH1": OptimalStrategy("MLH1", 25, 1, 40_783.80, 29.506),
    "MSH2": OptimalStrategy("MSH2", 25, 2, 26_231.66, 29.696),
    "MSH6": OptimalStrategy("MSH6", 35, 3, 14_072.41, 29.892),
    "PMS2": OptimalStrategy("PMS2", 40, 3, 11_491.14, 29.941),
}

#: 2019 Medicare rates from the same model.
COLONOSCOPY_COST = 979.14
COLONOSCOPY_WITH_POLYPECTOMY_COST = 1_203.00
CRC_TREATMENT_STAGE_I = 45_409.31
CRC_TREATMENT_STAGE_IV = 96_295.01

#: Surveillance versus NONE. Large, and observational.
SURVEILLANCE_VS_NONE = {
    "crc_reduction": 0.62,
    "crc_screened": (8, 133), "crc_controls": (19, 119),
    "p_value": 0.014,
    "crc_deaths_screened": 0, "crc_deaths_controls": 9,
    "source": "Jarvinen HJ et al., Gastroenterology 2000. PMID 10784581",
    "caveat": "Not randomized: allocation followed patient acceptance, "
              "the cohort is small, and it used 1990s colonoscopy.",
}

#: Surveillance interval intensity. No demonstrated incremental effect.
INTERVAL_INTENSITY_EFFECT = {
    "finding": "no significant reduction in incidence or stage from "
               "annual against longer intervals",
    "source": "Engel C et al., Gastroenterology 2018. PMID 30063918",
    "implication": "the marginal colonoscopy in an annual protocol is "
                   "close to pure added cost",
}

#: Aspirin chemoprevention, randomized.
ASPIRIN = {
    "hazard_ratio": 0.65, "ci": (0.43, 0.97), "p": 0.035,
    "events": "40 of 427 on aspirin against 58 of 434 on placebo",
    "dose_mg": 600, "follow_up_years": 10,
    "source": "Burn J et al., Lancet 2020;395:1855-1863. PMID 32534647",
}

UNRESOLVED = {
    "comparator": "the one management analysis compares against NO "
                  "intervention, not against average-risk screening, "
                  "which is what an identified carrier would otherwise "
                  "receive",
    "age_conditional_risk": "cumulative incidence runs from age 25; the "
                            "remaining-risk form a model needs is not "
                            "published",
    "delta_cost_and_delta_qaly": "the analysis reports totals per "
                                 "carrier and ratios against a "
                                 "next-best strategy that was not "
                                 "recoverable",
    "discounting_arithmetic": "reported QALYs of 29.5 to 29.9 cannot be "
                              "3% discounted over ages 25 to 75, which "
                              "caps near 25.7. Either they are "
                              "undiscounted or the horizon is longer. "
                              "Unresolved, so the totals are not used.",
    "surveillance_start_age": "guideline sources give 25, 30 or 35 for "
                              "the lower-penetrance genes, a ten-year "
                              "spread and the largest cost driver in "
                              "that arm",
}


def uniform_protocol_overspend(gene: str) -> float:
    """Extra cost of applying the highest-penetrance protocol to a gene.

    The concrete price of treating "Lynch" as one condition.
    """
    return OPTIMAL["MLH1"].total_cost_per_carrier - \
        OPTIMAL[gene].total_cost_per_carrier


def risk_spread() -> tuple[float, float]:
    lows = [min(r.colorectal_female, r.colorectal_male)
            for r in RISKS.values()]
    highs = [max(r.colorectal_female, r.colorectal_male)
             for r in RISKS.values()]
    return min(lows), max(highs)


def audit() -> dict:
    lo, hi = risk_spread()
    return {
        "genes": len(RISKS),
        "colorectal_risk_low": lo,
        "colorectal_risk_high": hi,
        "risk_fold_difference": round(hi / lo, 1),
        "genes_whose_interval_spans_baseline": [
            g for g, r in RISKS.items()
            if r.interval_spans_population_baseline],
        "uniform_protocol_overspend_on_lowest": round(
            uniform_protocol_overspend("PMS2"), 2),
        "interval_intensity_has_effect": False,
        "comparator_resolved": False,
        "unresolved": sorted(UNRESOLVED),
    }


# ── LIFETIME SURVEILLANCE VALUE PER CARRIER IDENTIFIED (2026-09-26) ─────
# ADJUDICATION (docs/public_demo/LYNCH_PMS2_MSH6_ADJUDICATION_2026-09-26.md),
# made on validity, not on the sign of the answer. The ten-year pool priced
# a lifetime program on its least favorable decade and started from a
# risk MEASURED UNDER SURVEILLANCE (PLSD) shrunk again by a BRCA-derived
# ascertainment factor, then took a surveillance effect off it: the effect
# was counted twice. Kang 2022 fits the no-surveillance risk and the
# surveillance hazard ratio jointly, inside PLSD's surveilled incidence,
# Bonadona 2011's ascertainment-adjusted unsurveilled risk and Jarvinen's
# controlled comparison, and prints both curves by sex and gene; that pair
# is used together here. Benefit: first colorectal cancers averted to the
# top printed age (80); cost: every scope to 75 (Kastrinos 2021's stopping
# age); deaths from other causes netted out with the US life table.

KANG = ("Kang YJ et al., Genet Med 2022;24:1831-1846 (PMID 35809086), "
        "Supplementary Table S3 p.13 and Appendix 1.2")

#: Cumulative risk of FIRST colorectal cancer WITHOUT surveillance, by age,
#: as printed (whole percent). MLH1/MSH2/MSH6: the source's best-fitting
#: set; PMS2: ten Broeke 2018 (J Clin Oncol), the source's surrogate for
#: no-surveillance risk. research_lynch/raw/Kang2022_TableS3_first_CRC_risk_
#: transcribed.csv, checked against the supplement.
KANG_NONE: dict[tuple[str, str], tuple] = {
    ("MLH1", "male"): ((30, .07), (40, .11), (50, .26), (60, .42), (70, .48), (80, .53)),
    ("MLH1", "female"): ((30, .05), (40, .07), (50, .17), (60, .23), (70, .43), (80, .48)),
    ("MSH2", "male"): ((30, .02), (40, .06), (50, .15), (60, .30), (70, .50), (80, .55)),
    ("MSH2", "female"): ((30, .06), (40, .06), (50, .12), (60, .19), (70, .34), (80, .39)),
    ("MSH6", "male"): ((30, 0.), (40, 0.), (50, 0.), (60, .03), (70, .08), (80, .13)),
    ("MSH6", "female"): ((30, 0.), (40, 0.), (50, .02), (60, .05), (70, .15), (80, .20)),
    ("PMS2", "male"): ((30, 0.), (40, .01), (50, .03), (60, .05), (70, .08), (80, .13)),
    ("PMS2", "female"): ((30, 0.), (40, .01), (50, .03), (60, .04), (70, .07), (80, .12)),
}
#: The same table's 3-yearly-surveillance column, a check on the fit only.
KANG_3Y: dict[tuple[str, str], tuple] = {
    ("MSH6", "male"): ((30, 0.), (40, 0.), (50, 0.), (60, .01), (70, .05), (80, .08)),
    ("MSH6", "female"): ((30, 0.), (40, 0.), (50, .01), (60, .03), (70, .09), (80, .12)),
    ("PMS2", "male"): ((30, 0.), (40, .01), (50, .02), (60, .03), (70, .05), (80, .07)),
    ("PMS2", "female"): ((30, 0.), (40, .01), (50, .01), (60, .03), (70, .04), (80, .07)),
}
#: Fitted hazard ratio for first CRC under 3-yearly colonoscopy vs none
#: (Appendix 1.2), 0.05 lower for each year the interval shortens. PMS2 is
#: the source's own assumption (equal to MSH6), so PMS2 values carry it.
KANG_HR_3Y = {"MLH1": 0.587, "MSH2": 0.585, "MSH6": 0.587, "PMS2": 0.587}
KANG_HR_ASSUMED = frozenset({"PMS2"})
#: Jarvinen 2000 through Snowsill's reconstruction (HR 0.387, 95% CI
#: 0.169-0.885, as Kang prints it): the only controlled comparison with no
#: surveillance, mostly MLH1 founder families, with five biases toward a
#: larger effect that Kang lists. The high-effect SCENARIO, never expected.
JARVINEN_HR = 0.387
#: ADHERENCE OF IDENTIFIED CARRIERS, Kang 2022 Table S8 (confirmed Lynch
#: patients): 90.6% ever take part; of them, the share keeping the protocol
#: interval, 1-yearly 0.703, 2-yearly 0.803, 3-yearly 0.903 (Engel 2018;
#: Pylvanainen; Bleiker; Newton). Their product is the share followed as the
#: protocol assumes; the rest are credited nothing (conservative: late
#: surveillance still helps). The engine's general screening adherence
#: (0.65, an average-risk population) does not describe an identified carrier.
KANG_ADHERENCE_INITIAL = 0.906
KANG_ADHERENCE_INTERVAL = {1: 0.703, 2: 0.803, 3: 0.903}
SURVEILLANCE_STOP_AGE = 75.0   # Kastrinos 2021: surveillance to 75
TOP_PRINTED_AGE = 80.0         # the grid's last printed age

LIFE_TABLE = ("NCHS United States Life Tables, 2024 (NVSR 75-5), Table 1, "
              "l(x), total population (gap_sources/nvsr_75-05_Table01.xlsx, "
              "SHA-256 d9ce5588); the table the engine's QALE uses")
#: Survivors to exact age x per 100,000 born, US 2024, total population.
LX_US2024 = {
    20: 98950, 21: 98879, 22: 98802, 23: 98718, 24: 98631, 25: 98541,
    26: 98448, 27: 98352, 28: 98251, 29: 98143, 30: 98027, 31: 97902,
    32: 97770, 33: 97630, 34: 97483, 35: 97329, 36: 97167, 37: 96997,
    38: 96817, 39: 96628, 40: 96428, 41: 96217, 42: 95994, 43: 95760,
    44: 95516, 45: 95262, 46: 94996, 47: 94717, 48: 94420, 49: 94103,
    50: 93763, 51: 93397, 52: 93004, 53: 92583, 54: 92132, 55: 91648,
    56: 91130, 57: 90574, 58: 89971, 59: 89313, 60: 88595, 61: 87817,
    62: 86982, 63: 86090, 64: 85141, 65: 84133, 66: 83063, 67: 81918,
    68: 80708, 69: 79429, 70: 78082, 71: 76668, 72: 75173, 73: 73584,
    74: 71897, 75: 70090, 76: 68157, 77: 66086, 78: 63917, 79: 61524,
    80: 58997, 81: 56274, 82: 53397, 83: 50322, 84: 47121, 85: 43776}


#: Remaining life expectancy e(x), same table: life-years lost per death.
EX_US2024 = {20: 59.75, 25: 54.98, 30: 50.26, 35: 45.6, 40: 41.0, 45: 36.47,
             50: 32.01, 55: 27.69, 60: 23.55, 65: 19.66, 70: 15.98, 75: 12.51,
             80: 9.36, 85: 6.71, 90: 4.62}


def _ex(age: float) -> float:
    a = min(max(float(age), 20.0), 90.0)
    lo = int(a // 5 * 5)
    hi = min(lo + 5, 90)
    return EX_US2024[lo] + (0 if hi == lo else (a - lo) / 5.0 * (EX_US2024[hi] - EX_US2024[lo]))


def _cum_hazard(curve, x: float) -> float:
    """Cumulative hazard of first CRC at age x: constant hazard inside each
    printed band (linear in -ln(1-F)), zero at the engine's onset age 20."""
    import math
    pts = [(20.0, 0.0)] + [(float(a), -math.log(1.0 - f)) for a, f in curve]
    x = min(max(float(x), pts[0][0]), pts[-1][0])
    for (a0, h0), (a1, h1) in zip(pts, pts[1:]):
        if a0 <= x <= a1:
            return h0 + (h1 - h0) * (x - a0) / (a1 - a0)
    return pts[-1][1]


def _alive(age: float, t: float) -> float:
    """Probability alive at age t given alive at `age`, US 2024 l(x),
    linear between single years."""
    def lx(x):
        lo = int(x)
        hi = min(lo + 1, 85)
        return LX_US2024[lo] + (x - lo) * (LX_US2024[hi] - LX_US2024[lo])
    return lx(min(t, 85.0)) / lx(age)


#: Kang 2022 Table S9 (printed): stage at diagnosis of first CRC without
#: surveillance (Morris et al.) and under surveillance (Snowsill; Mecklin),
#: and 5-year overall survival of CRC in Lynch syndrome by stage (Lew; Lin;
#: Barnetson). Stage I, II, III, IV.
STAGE_MIX_NONE = (0.156, 0.369, 0.362, 0.113)
STAGE_MIX_SURVEILLED = (0.686, 0.105, 0.128, 0.081)
OS5_LYNCH = (0.925, 0.846, 0.424, 0.095)
#: Kastrinos 2021 Results (printed): lifetime CRC incidence and mortality
#: with no intervention; their ratio is the US model's case fatality, the
#: low-mortality sensitivity (my arithmetic).
KASTRINOS_NONE = {"MLH1": (0.5746, 0.1554), "MSH2": (0.4765, 0.1021),
                  "MSH6": (0.1866, 0.0306), "PMS2": (0.0920, 0.0166)}


#: Kastrinos 2021 Table 2 "Base-case results by specific MMR gene" (PMID 33839100), as printed, from the transcription checked against
#: the source (research_lynch/raw/Kastrinos2021_Table2_transcribed.csv): (gene, interval in years, start age, QALYs, CRC incidence,
#: cost in 2019 USD). QALYs and cost are totals per carrier from age 25 under perfect adherence; incidence is lifetime. The strategies
#: the source lists per gene; used only to cross-check this engine's model against a model developed by others.
KASTRINOS_TABLE2 = (
    ("MLH1", 5, 40, 27.867, 0.5280, 102074.89), ("MLH1", 3, 35, 28.558, 0.3075, 73022.45), ("MLH1", 3, 25, 29.347, 0.2319, 38982.50),
    ("MLH1", 2, 25, 29.433, 0.2116, 37514.06), ("MLH1", 1, 25, 29.506, 0.1704, 40783.80),
    ("MSH2", 5, 40, 29.032, 0.4237, 51362.57), ("MSH2", 3, 35, 29.530, 0.1989, 30477.17), ("MSH2", 3, 25, 29.668, 0.1821, 25323.40),
    ("MSH2", 2, 25, 29.696, 0.1657, 26231.66), ("MSH2", 1, 25, 29.699, 0.1327, 32261.21),
    ("MSH6", 5, 40, 29.785, 0.1595, 18164.77), ("MSH6", 3, 40, 29.885, 0.0683, 14272.85), ("MSH6", 3, 35, 29.892, 0.0656, 14072.41),
    ("MSH6", 3, 25, 29.895, 0.0613, 14813.35), ("MSH6", 1, 25, 29.835, 0.0438, 25999.77),
    ("PMS2", 5, 40, 29.887, 0.0780, 13349.79), ("PMS2", 4, 40, 29.912, 0.0588, 12328.57), ("PMS2", 3, 40, 29.941, 0.0325, 11491.14),
    ("PMS2", 3, 35, 29.940, 0.0289, 11672.08), ("PMS2", 1, 25, 29.853, 0.0205, 25094.03),
)


#: The ICER column of the same table, as printed, in the same row order: "--" is the reference strategy of the efficiency frontier,
#: "Dominated" a strategy another one beats (the source's Results text calls them strongly dominated: higher cost with fewer QALYs), and a
#: number the ICER (USD per QALY) against the previous strategy on the frontier. Transcribed from the source, never computed here.
KASTRINOS_TABLE2_ICER = (
    "Dominated", "Dominated", "Dominated", "--", "$44,790.96",
    "Dominated", "Dominated", "--", "$29,298.71", "$2,009,850.42",
    "Dominated", "Dominated", "--", "$246,980.73", "Dominated",
    "Dominated", "Dominated", "--", "Dominated", "Dominated",
)

#: The setting of that table, from the source's Methods (verified against the text): a Markov cohort of healthy 25-year-olds cycled
#: annually to age 75 or death; the US health-care system perspective; the optimal strategy is the highest QALYs with an ICER below
#: 100,000 USD (2019 USD) per QALY; costs and QALYs discounted at 3% a year; perfect adherence assumed; men and women aggregated;
#: Medicare-based costs; the least intensive strategy is the current management for a family history of colorectal cancer (colonoscopy
#: every 5 years from age 40). Outcomes with no intervention are in the source's Supplemental Table S4.
KASTRINOS_SETTING = ("healthy 25-year-old carriers followed to age 75 or death; US health-care system perspective; costs and QALYs "
                     "discounted at 3% a year; 2019 US dollars; perfect adherence to surveillance; men and women aggregated; the "
                     "optimal strategy is the highest QALYs with an ICER below 100,000 USD per QALY")


#: What the printed totals do and do not settle about discounting (final correction, 2026-10-23, audit F4). The source states 3% a year, but its
#: printed QALYs (27.9 to 29.9 across genes and strategies) are larger than the most that 3% discounting can give a cohort followed from 25 to 75
#: (an annual sum of 1/1.03^t over 50 years is 25.7 to 26.5), and its printed 46.6 undiscounted life-years cap the discounted ones lower still.
KASTRINOS_DISCOUNT_NOTE = ("Discounting is unresolved: the source states 3% a year, but its printed QALYs (27.9 to 29.9) exceed the most that 3% "
                           "discounting can give over ages 25 to 75 (about 26); every figure here is arithmetic on the totals as printed.")
KASTRINOS_DISCOUNT_NOTE_SHORT = ("Its discounting is unresolved: the printed QALYs exceed what its stated 3% can give, so these figures are "
                                 "arithmetic on the totals as printed.")


def _os5(mix) -> float:
    return sum(m * o for m, o in zip(mix, OS5_LYNCH))


def crc_death_risk(age: float, surveilled: bool) -> float:
    """Five-year risk of dying of the CRC, diagnosed at `age`: one minus
    the stage-mix survival over the background 5-year survival at that age
    (the printed survival is overall survival)."""
    bg = _alive(age, age + 5.0)
    return max(0.0, 1.0 - _os5(STAGE_MIX_SURVEILLED if surveilled
                                else STAGE_MIX_NONE) / bg)


#: Kang 2022 Appendix 1.2 and Table S12 (printed): the fitted 3-yearly hazard ratio when the fit searches the 95% CI of Jarvinen's
#: hazard ratio (0.169-0.885) instead of its standard-error range (0.254-0.590): a SMALLER surveillance effect, the source's own
#: uncertainty analysis. Table S12 prints 0.702 / 0.652 / 0.602 for MLH1 at 3 / 2 / 1-yearly (0.05 lower per year shorter), and the
#: same shift for the others; PMS2 is set equal to MSH6, as in the baseline.
KANG_HR_REDUCED_EFFECT = {"MLH1": 0.702, "MSH2": 0.743, "MSH6": 0.775, "PMS2": 0.775}


def hazard_ratio_range(gene: str, interval_years: int) -> tuple:
    """(low, mode, high) of the surveillance hazard ratio at the gene's protocol interval, from the two printed ends: Jarvinen's 0.387
    (the larger effect, the engine's high-effect scenario) and Kang's reduced-effect fit (Table S12)."""
    mode = hazard_ratio(gene, interval_years)
    high = round(KANG_HR_REDUCED_EFFECT[str(gene).upper()] - 0.05 * (3 - int(interval_years)), 3)
    return min(mode, JARVINEN_HR), mode, max(mode, high)


def lynch_adherence(gene: str) -> float:
    return round(KANG_ADHERENCE_INITIAL
                 * KANG_ADHERENCE_INTERVAL[OPTIMAL[str(gene).upper()].interval_years], 4)


def hazard_ratio(gene: str, interval_years: int) -> float:
    return round(KANG_HR_3Y[gene] - 0.05 * (3 - int(interval_years)), 3)


def lifetime_value(gene: str, sex: str, age: float, *,
                   cost_per_case: float, marginal_cost_fraction: float,
                   adherence: float, qale=None, qaly_per_case: float | None = None,
                   hr: float | None = None, case_fatality: float | None = None,
                   rate: float = 0.03, end_age: float | None = None,
                   interval: int | None = None, start_age: float | None = None,
                   trace: list | None = None, scope_cost_factor: float = 1.0) -> dict:
    """Surveillance (Kastrinos 2021's optimal interval, first scope at
    identification or the protocol's start age if later, last at 75) against
    none, per carrier identified at `age` and free of CRC, over the printed
    ages. Per year: first-CRC hazard from the no-surveillance curve, times
    the hazard ratio while under surveillance (one interval past the last
    scope); cases weighted by survival from other causes and discounted at
    mid-year. With `qale` (discounted QALE by age), a case is valued by
    its risk of dying of the cancer times the QALE at diagnosis, the stage
    mix and survival from the same source as the risk and the effect, so a
    cancer still diagnosed under surveillance is valued at its earlier
    stage; morbidity and the stage difference in treatment cost are not
    credited. `case_fatality` replaces the unsurveilled death risk (the
    surveilled one scaled by the same ratio): the US model's lower figure.
    With `qaly_per_case` instead, the engine's generic per-case anchor
    values every case alike (no stage shift): the sensitivity. Treatment
    cost averted: the engine's cost per case for cancers prevented.
    Adherence scales cost and benefit alike (as the pool does). `end_age`
    below 80 gives the same model over a shorter window (the ten-year
    check).

    `interval` and `start_age` replace the gene's optimal protocol (Kastrinos 2021) for a comparison with the strategies that source
    prints; the hazard ratio then follows Kang's rule for that interval. `trace`, a list, receives one record per year of the
    model (cases and QALYs lost to cancer death with and without surveillance, before adherence) and one per scope, for the
    action-versus-inaction chart; it changes no value. `scope_cost_factor` multiplies the scope price, a stated 2019 Medicare rate, to
    carry it to another price year; the averted treatment cost has no stated year and is not scaled. The default 1.0 leaves both as
    printed (the comparison with Kastrinos 2021, whose costs are 2019 dollars)."""
    import math
    g, sx = str(gene).upper(), str(sex).lower()
    curve = KANG_NONE[(g, sx)]
    o = OPTIMAL[g]
    iv = int(interval) if interval is not None else o.interval_years
    hr = hazard_ratio(g, iv) if hr is None else float(hr)
    a0 = float(age)
    top = min(TOP_PRINTED_AGE, float(end_age) if end_age else TOP_PRINTED_AGE)
    first = max(a0, float(start_age if start_age is not None else o.start_age))
    stop = min(SURVEILLANCE_STOP_AGE, top)
    scopes = []
    s = first
    while s <= stop + 1e-9 and s < top:
        scopes.append(s)
        s += iv
    covered_to = min(top, (scopes[-1] + iv) if scopes else a0)
    s0 = s1 = 1.0
    cases0 = cases1 = disc_cases = q_gain = ly_gain = 0.0
    t = a0
    while t < top - 1e-9:
        t1 = min(t + 1.0, top)
        h = _cum_hazard(curve, t1) - _cum_hazard(curve, t)
        h1 = h * (hr if (scopes and scopes[0] <= t < covered_to) else 1.0)
        alive = 0.5 * (_alive(a0, t) + _alive(a0, t1))
        c0 = s0 * (1.0 - math.exp(-h)) * alive
        c1 = s1 * (1.0 - math.exp(-h1)) * alive
        d = (1.0 + rate) ** -((t - a0) + 0.5 * (t1 - t))
        cases0 += c0
        cases1 += c1
        disc_cases += (c0 - c1) * d
        tm = 0.5 * (t + t1)
        q0 = q1 = 0.0
        if qale is not None:
            m0 = crc_death_risk(tm, False)
            m1 = crc_death_risk(tm, h1 < h)
            if case_fatality is not None:
                m1, m0 = m1 * float(case_fatality) / m0, float(case_fatality)
            q_gain += (c0 * m0 - c1 * m1) * qale(tm) * d
            ly_gain += (c0 * m0 - c1 * m1) * _ex(tm)
            q0, q1 = c0 * m0 * qale(tm) * d, c1 * m1 * qale(tm) * d
        else:
            q_gain += (c0 - c1) * float(qaly_per_case) * d
            q0, q1 = c0 * float(qaly_per_case) * d, c1 * float(qaly_per_case) * d
        if trace is not None:
            trace.append({"kind": "year", "from": t, "to": t1, "cases_none": c0, "cases_surveilled": c1, "discount": d,
                          "qaly_lost_none": q0, "qaly_lost_surveilled": q1})
        s0 *= math.exp(-h)
        s1 *= math.exp(-h1)
        t = t1
    # a scope is done on a carrier alive and still free of CRC
    s1 = 1.0
    scope_pv = 0.0
    t = a0
    for sa in scopes:
        s1 *= math.exp(-(_cum_hazard(curve, sa) - _cum_hazard(curve, t))
                       * (hr if t >= first else 1.0))
        t = sa
        scope_pv += (COLONOSCOPY_WITH_POLYPECTOMY_COST * scope_cost_factor * _alive(a0, sa) * s1
                     / (1.0 + rate) ** (sa - a0))
        if trace is not None:
            trace.append({"kind": "scope", "age": sa, "pv": COLONOSCOPY_WITH_POLYPECTOMY_COST * scope_cost_factor * _alive(a0, sa) * s1
                          / (1.0 + rate) ** (sa - a0)})
    dq = adherence * q_gain
    saved = adherence * disc_cases * cost_per_case * marginal_cost_fraction
    dc = adherence * scope_pv - saved
    return {"gene": g, "sex": sx, "age": a0, "hr": hr,
            "interval_years": iv, "first_scope": first,
            "last_scope": scopes[-1] if scopes else None,
            "n_scopes": len(scopes), "end_age": top,
            "cases_none": round(cases0, 5), "cases_surveilled": round(cases1, 5),
            "cases_averted_adherent": round(cases0 - cases1, 5),
            "discounted_cases_averted": round(adherence * disc_cases, 6),
            "scope_cost_pv": round(adherence * scope_pv, 2),
            "treatment_cost_averted": round(saved, 2),
            "dqaly": round(dq, 5), "dcost": round(dc, 2),
            "life_years_undiscounted": (round(adherence * ly_gain, 4)
                                        if qale is not None else None)}


def lifetime_ly_rows(gene: str, sex: str, *, ages=range(20, 76), **anchors) -> tuple:
    """(age, undiscounted life-years gained) per carrier identified, each age."""
    return tuple((float(a), lifetime_value(gene, sex, float(a), **anchors)
                  ["life_years_undiscounted"]) for a in ages)


def lifetime_rows(gene: str, sex: str, *, hr: float | None = None,
                  ages=range(25, 76), **anchors) -> tuple:
    """(age, QALYs, incremental cost) per carrier identified, each age."""
    out = []
    for a in ages:
        r = lifetime_value(gene, sex, float(a), hr=hr, **anchors)
        out.append((float(a), r["dqaly"], r["dcost"]))
    return tuple(out)
