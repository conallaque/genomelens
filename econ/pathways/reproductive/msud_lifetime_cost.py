# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The lifetime cost of a child with maple syrup urine disease, rebuilt at the engine's 3% from Bessey's supplementary cost tables (2026-11-30).

WHY. The reproductive arm costed an MSUD child from Bessey et al.'s Table 1 (Int J Neonatal Screen 2020;6:93, PMID 33233828): GBP 432,070 for
the long-term health and social care impact plus GBP 531,328 for managing the condition, screened cohort, 2012 pounds, discounted at 1.5% and
counted to the UK NHS AND personal social services. The engine discounts at 3% and counts a payer's costs. The project's decision ("include
papers", 2026-11-30, through the coordinator) supplied the paper's supplement, which prints the unit costs the totals are built from, so the
cost is rebuilt here at 3% and to the health-care sector.

WHAT IS COUNTED, per affected child found by screening (the US screens for MSUD), each year weighted by the same discounted survival the
newborn model's QALYs use (`econ.lifetime.survival`, the vendored SSA 2023 table, both sexes equally, the trapezoid with the published e_x at
the terminal age; first-month mortality from Bessey's Table 2 for classic MSUD):
  * diagnosis, once (Table S2f, "Diagnosis": GBP 360 of appointments and GBP 115 of tests);
  * management every year alive (Table S2f: appointments, branched-chain amino acid monitoring and the diet, by age band). The 1-5 band's
    components sum to GBP 11,645 and the table prints GBP 11,654: the components are used (the precedent of the newborn model's Martens
    redraw) and the printed total is kept beside them;
  * preventive emergency admissions to age 12 (Table S3b frequencies times Table S3a's cost of one admission, GBP 1,321 for a child without
    dystonia and GBP 3,181 for a dystonic child). For age 1 the table prints GBP 3,391 for a dystonic child, which is not 4 x 3,181 = 12,724
    (every other cell is the frequency times the unit cost): the components are used and the printed cell is kept. Which children are
    dystonic is NOT stated: the moderate and severe long-term states are taken as dystonic, an assumption.

WHAT IS NOT COUNTED, so the figure is a LOWER BOUND for the health-care sector:
  * Table S3c, the yearly cost of living with developmental delay (the PSSRU 2012 autism proxy). It is health AND social care in one
    figure and cannot be split, so it is computed and shown on its own line (`disability_care_gbp`), never added in;
  * an encephalopathic crisis in a screen-detected child (Table S3a prices one, GBP 28,845, and a second, GBP 4,808, but the supplement
    prints no frequency for a screened MSUD child).

THE CHECK, beside the figure: at the paper's own 1.5%, the rebuild's management cost and its long-term impact (S3b plus S3c) are compared
with Table 1's printed GBP 531,328 and GBP 432,070. They are NOT reproduced (1.33 and 0.88 times the printed figures; no one survival
horizon gives both, about 51 years matching the first), as the newborn model's QALY levels are not: Bessey's life table and horizon are not
printed. The rebuild is a structure on the paper's unit costs, not a reproduction of its totals.
"""
from __future__ import annotations

from functools import cache

from econ.lifetime import mortality as _mortality
from econ.lifetime import survival as _survival

SOURCE = "Bessey A, Chilcott J, Pandor A, Paisley S. Int J Neonatal Screen 2020;6(4):93, PMID 33233828, doi:10.3390/ijns6040093"
SUPPLEMENT = "Bessey et al. 2020, supplementary costs, {}"
CURRENCY, PRICE_YEAR, COUNTRY = "GBP", 2012, "GBR"

#: the four long-term states, in the order Bessey's Table 2 prints them
STATES = ("normal", "mild", "moderate", "severe")
#: Bessey's Table 2 (p. 7), expert opinion: the share of each long-term state, by subtype and route of detection
SHARES = {("classic", "early"): (0.40, 0.40, 0.175, 0.025), ("classic", "late"): (0.10, 0.50, 0.30, 0.10),
          ("variant", "early"): (1.0, 0.0, 0.0, 0.0), ("variant", "late"): (0.35, 0.55, 0.10, 0.0)}
#: Bessey p. 6, expert elicitation: classic MSUD's first-month mortality, found by screening and by symptoms (intermediate MSUD: none)
MORTALITY_CLASSIC = (0.08, 0.26)
#: Mengler et al., Pediatrics 2024 (PMID 38957900), abstract: classic and variant MSUD among screen-detected cases (the newborn model's mix)
CASE_MIX = {"classic": 22, "variant": 11}

# ── Table S2f (p. 8): MSUD management, by age band: appointments, bloods, diet; GBP a year (diagnosis: once) ──
DIAGNOSIS = (360.0, 115.0)                       # appointments, bloods (Table S2f "Diagnosis": total GBP 475)
#: (first age, last age or None, appointments, bloods, supplements, printed total)
MANAGEMENT_BANDS = ((0, 0, 480.0, 313.0, 8_318.0, 9_111.0), (1, 5, 480.0, 313.0, 10_852.0, 11_654.0), (6, 10, 480.0, 313.0, 12_502.0, 13_295.0),
                    (11, 15, 480.0, 313.0, 16_621.0, 17_414.0), (16, None, 480.0, 313.0, 16_772.0, 17_565.0))

# ── Tables S3a and S3b (pp. 9-10): preventive emergency admissions ──
ADMISSION = {"asymptomatic": (3, 440.0, 1_321.0), "dystonic": (4, 795.0, 3_181.0)}   # days, cost a day, printed total (S3a)
#: (first year of life, last, episodes a year needing admission (mid), printed annual cost without and with dystonia); S3b's "Age 1" is
#: read as the first year of life and its "6 - 12" row as years 7 to 12 (the row "6" precedes it), an assumption about its labels
PREVENTIVE = ((1, 1, 4, 5_283.0, 3_391.0), (2, 6, 2, 2_641.0, 6_362.0), (7, 12, 2, 0.0, 6_362.0))
#: the long-term states taken as dystonic for S3b's two columns: an assumption (the supplement does not map them)
DYSTONIC = frozenset({"moderate", "severe"})

# ── Table S3c (p. 10): health and social care for neurological impairment, GBP a year, ages 0-3, 4-11, 12-17, 18+ ──
DISABILITY = {"mild": (652.0, 23_265.0, 23_265.0, 9_009.0), "moderate": (1_353.0, 23_339.0, 38_221.0, 41_808.0),
              "severe": (1_406.0, 50_336.0, 82_432.0, 90_168.0)}

#: Table 1 (p. 4), MSUD, screening cohort, 2012 pounds at 1.5%, NHS and personal social services: what the rebuild is checked against
PRINTED_TABLE1 = {"long-term health and social care impact": 432_070.0, "managing the condition": 531_328.0}
PRINTED_INTERVALS = {"long-term health and social care impact": (319_000.0, 576_000.0), "managing the condition": (393_000.0, 707_000.0)}


def management_cost(age: int) -> float:
    """Table S2f's yearly management cost at an age, from its components."""
    for lo, hi, appt, bloods, diet, _printed in MANAGEMENT_BANDS:
        if age >= lo and (hi is None or age <= hi):
            return appt + bloods + diet
    raise ValueError(f"no management band for age {age}")


def admission_cost(kind: str) -> float:
    """One preventive emergency admission, Table S3a's printed total (its cost a day is rounded: 3 x 440 = 1,320 against 1,321 printed, and
    Table S3b's cells are built on the printed totals: 2 x 1,321 = 2,642 against 2,641, 2 x 3,181 = 6,362)."""
    return ADMISSION[kind][2]


def preventive_cost(age: int, dystonic: bool) -> float:
    """Table S3b's yearly cost of preventive admissions at an age (0 = the first year of life), from its frequency and the unit cost."""
    year = age + 1
    for lo, hi, episodes, _asym, _dyst in PREVENTIVE:
        if lo <= year <= hi:
            if not dystonic and lo >= 7:
                return 0.0                         # the table prints 0 for a child without dystonia after age 6
            return episodes * admission_cost("dystonic" if dystonic else "asymptomatic")
    return 0.0


def disability_cost(age: int, state: str) -> float:
    """Table S3c's yearly health and social care cost of neurological impairment at an age; 0 for the normal state."""
    if state == "normal":
        return 0.0
    v = DISABILITY[state]
    return v[0] if age <= 3 else v[1] if age <= 11 else v[2] if age <= 17 else v[3]


@cache
def _weights(rate: float) -> tuple[tuple[tuple[float, ...], float], ...]:
    """Per sex: the discounted person-years lived in each year of age (the trapezoid of S(t)/(1+r)^t, as `survival.life_years` integrates
    it) and the discounted tail closed with the table's e_x at the terminal age."""
    out = []
    for sex in ("Male", "Female"):
        curve = _survival.survival_curve(0, sex)
        g = [v / (1.0 + rate) ** t for t, v in enumerate(curve.values)]
        w = tuple((g[t] + g[t + 1]) / 2.0 for t in range(len(g) - 1))
        tail = curve.values[-1] * _mortality.published_ex(sex)[curve.terminal_age] / (1.0 + rate) ** (len(g) - 1)
        out.append((w, tail))
    return tuple(out)


def present_value(yearly, rate: float) -> float:
    """SUM_t yearly(t) x the discounted person-years in year t, plus the tail at the last age's cost; both sexes equally weighted."""
    total = 0.0
    for w, tail in _weights(rate):
        total += sum(yearly(t) * wt for t, wt in enumerate(w)) + yearly(len(w)) * tail
    return total / len(_weights(rate))


def case_cost(subtype: str, route: str, rate: float) -> dict[str, float]:
    """One case's discounted lifetime cost by component (GBP 2012): diagnosis, management, preventive admissions, and the S3c disability care
    that is shown and not counted. Survival after the first month is (1 - first-month mortality); diagnosis is paid for every case."""
    m = dict(zip(("early", "late"), MORTALITY_CLASSIC, strict=True))[route] if subtype == "classic" else 0.0
    shares = dict(zip(STATES, SHARES[(subtype, route)], strict=True))
    alive = 1.0 - m
    return {"diagnosis": sum(DIAGNOSIS),
            "management": alive * present_value(management_cost, rate),
            "preventive_admissions": alive * sum(s * present_value(lambda a, d=(st in DYSTONIC): preventive_cost(a, d), rate)
                                                 for st, s in shares.items() if s),
            "disability_care_not_counted": alive * sum(s * present_value(lambda a, st=st: disability_cost(a, st), rate)
                                                       for st, s in shares.items() if s)}


def screened_child(rate: float) -> dict[str, float]:
    """The screen-detected case mix (Mengler's 22 classic to 11 variant), each component weighted by it."""
    n = sum(CASE_MIX.values())
    parts = [case_cost(k, "early", rate) for k in CASE_MIX]
    keys = parts[0].keys()
    mixed = {key: sum(CASE_MIX[k] * p[key] for k, p in zip(CASE_MIX, parts, strict=True)) / n for key in keys}
    mixed["health_care_sector"] = mixed["diagnosis"] + mixed["management"] + mixed["preventive_admissions"]
    return mixed


def table1_check() -> dict[str, float]:
    """The rebuild at the paper's 1.5% beside Table 1's printed figures: management against GBP 531,328, the long-term impact (preventive
    admissions plus S3c) against GBP 432,070. Not a reproduction (see the module docstring)."""
    c = screened_child(0.015)
    mgmt = c["diagnosis"] + c["management"]
    impact = c["preventive_admissions"] + c["disability_care_not_counted"]
    pm, pi = PRINTED_TABLE1["managing the condition"], PRINTED_TABLE1["long-term health and social care impact"]
    return {"rebuilt_management": mgmt, "printed_management": pm, "management_ratio": mgmt / pm,
            "rebuilt_impact": impact, "printed_impact": pi, "impact_ratio": impact / pi}
