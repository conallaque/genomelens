# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HFE C282Y homozygotes: a replication of de Graaff et al. 2017.

The per-carrier value of identifying a male C282Y homozygote, computed by
re-running the published Australian Markov model from its own parameters,
never tuned to a result.

SOURCES. The model, its parameters (Table 2) and its validation outputs
(Tables 3 and 4): de Graaff B et al., PharmacoEconomics Open 2017, PMID
29442300, PMC5691808. The same group's screening cost-effectiveness analysis
on that model: de Graaff B et al., Appl Health Econ Health Policy 2017, PMID
28035629 (abstract): genotyping men at 30 costs AUD 7 (blood) / AUD 63
(buccal) per man for ICERs of AUD 1,673 / 15,233 per QALY, and identifies
40% of homozygotes against 3% today.

WHAT THE REPLICATION SHOWS (checked in tests/unit/test_hfe_degraaff2017.py):
  * With the model untreated, the published life expectancy and time in
    each category for male homozygotes are reproduced within a tenth of a
    year (49.88 vs 49.91; 10.40 / 13.58 / 23.16 / 2.74 vs 10.42 / 13.53 /
    23.19 / 2.79).
  * Applying the table's venesection adherence YEAR BY YEAR (a diagnosed
    man is adherent in year y with probability A(y)) gives 1.64 QALY per
    newly identified man at 30. That reproduces the screening CEA's implied
    QALY per man screened exactly: 0.0068 x (0.40 - 0.03) x 1.64 = 0.00413
    against 63 / 15,233 = 0.00414.

WHY IT IS STILL MODELED. The published outputs that test the TREATED arm
disagree with each other. The time-in-states table is fitted best with
nobody treated. The text says Category 1 occupancy rises after screening,
which needs about 24-31% diagnosed. And if dropouts never resume, the gain is
1.02 QALY at 30, which does not reproduce the screening CEA. So the
per-carrier value rests on the one published figure that checks the treated
arm, and ages above 30 are extensions of the model beyond the cohort the
authors reported.

WOMEN. The source's female utilities rise from Category 1 to Category 2
(0.71 -> 0.77), so moving a woman back to Category 1 scores as a QALY loss.
That is a property of the utility sample, not a finding that treatment
harms women, and no female value is taken from it.

COSTS. Every venesection-cost assumption from 0 to AUD 1,117 a year gives a
net saving for men at every age. The screening CEA's AUD 7 increment per man
already contains an AUD 31 genotype for at least 40% of men. The carrier's
cost term is therefore set to zero: the saving is real but not claimed.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.hfe_degraaff2017` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.hfe_degraaff2017"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "hfe_degraaff2017", _sys.modules[__name__])

import math
from functools import lru_cache

SOURCE = "PMID 29442300"
SCREENING_CEA = "PMID 28035629"

# ── Table 2 (PMC5691808), men | women ───────────────────────────────────
P12 = {"male": 0.071, "female": 0.0542}          # Category 1 -> 2, untreated
P23 = {"male": 0.0625, "female": 0.0167}         # Category 2 -> 3, untreated
P34 = 0.0083                                     # Category 3 -> 4, untreated
P32_TREATED = 0.0083                             # Category 3 -> 2, treated
C4_MORTALITY_MULTIPLIER = 2.45                   # text, Mortality section
START = {"male": (30, (0.8, 0.2, 0.0, 0.0)),
         "female": (45, (0.95, 0.05, 0.0, 0.0))}
UTILITY = {"male": (0.88, 0.85, 0.59, 0.59),
           "female": (0.71, 0.77, 0.60, 0.41)}
DISCOUNT = 0.05
ADHERENCE = (0.905, 0.837, 0.769, 0.701, 0.633, 0.565, 0.497, 0.429, 0.361,
             0.293)                               # year 10 and thereafter
UPTAKE, CASCADE_SHARE = 0.05, 0.5
SENS_GENOTYPE = 0.92
SENS_TFS = {"male": (0.938, 0.90), "female": (0.546, 0.55)}
PREVALENCE = 0.0068

# ── Table 3: ABS annual mortality, the source's literature column ───────
MORTALITY = {"male": {30: 0.00079, 40: 0.00134, 50: 0.00291, 60: 0.00678,
                      70: 0.01691, 80: 0.05126},
             "female": {45: 0.00121, 55: 0.00270, 65: 0.00626, 75: 0.01783,
                        85: 0.06603}}
MAX_AGE = 110

# ── Published outputs used as checks (Tables 3 and 4) ───────────────────
PUBLISHED = {
    "male": {"population_le": 51.0, "homozygote_le": 49.91,
             "time_in_states": (10.42, 13.53, 23.19, 2.79)},
    "female": {"population_le": 40.4, "homozygote_le": 40.15,
               "time_in_states": (14.77, 19.54, 5.51, 0.41)},
}
SCREENING_CEA_QALY_PER_MAN = 63.0 / 15_233.0     # buccal: AUD 63 / AUD 15,233
SCREENING_CEA_NEWLY_IDENTIFIED = 0.40 - 0.03


def mortality(sex: str, age: float) -> float:
    """Log-linear interpolation of Table 3; Gompertz beyond its last age."""
    pts = sorted(MORTALITY[sex].items())
    ages = [a for a, _ in pts]
    logs = [math.log(q) for _, q in pts]
    i = (0 if age <= ages[0] else len(ages) - 2 if age >= ages[-1] else
         max(k for k in range(len(ages) - 1) if ages[k] <= age))
    slope = (logs[i + 1] - logs[i]) / (ages[i + 1] - ages[i])
    return min(1.0, math.exp(logs[i] + slope * (age - ages[i])))


def adherence(year: int) -> float:
    """Share adherent in year `year` after diagnosis (1-based)."""
    return ADHERENCE[min(year, len(ADHERENCE)) - 1]


def _step(occ, sex: str, age: float, adh: float, p23_scale: float = 1.0) -> list[float]:
    """One annual cycle: death first, then moves among survivors. Treated
    Category 2 -> 1 is '1-(mortality)' in Table 2: every survivor moves. `p23_scale` multiplies the untreated Category 2 -> 3 move
    (1.0: the source's own Table 2; see `calibrated_p23_scale`)."""
    q = mortality(sex, age)
    death = (q, q, q, min(1.0, C4_MORTALITY_MULTIPLIER * q))
    p23 = P23[sex] * p23_scale
    untreated = ((1 - P12[sex], P12[sex], 0, 0), (0, 1 - p23, p23, 0),
                 (0, 0, 1 - P34, P34), (0, 0, 0, 1))
    treated = ((1, 0, 0, 0), (1, 0, 0, 0),
               (0, P32_TREATED, 1 - P32_TREATED, 0), (0, 0, 0, 1))
    new = [0.0] * 4
    for i in range(4):
        alive = occ[i] * (1.0 - death[i])
        for j in range(4):
            new[j] += alive * (adh * treated[i][j] + (1 - adh) * untreated[i][j])
    return new


def _accrue(acc, occ, nxt, t, utility, discount=DISCOUNT, offset=0):
    """Half-cycle accounting, discounted at 5% (the source's base case). `discount` and `offset` (years between the discounting origin and
    the first cycle) let a caller restate the value at another rate and origin (2026-10-13: the pediatric row, 3% to birth)."""
    d0, d1 = (1 + discount) ** -(t + offset), (1 + discount) ** -(t + offset + 1)
    for i in range(4):
        acc["le"] += 0.5 * (occ[i] + nxt[i])
        acc["tis"][i] += 0.5 * (occ[i] + nxt[i])
        acc["qaly"] += utility[i] * 0.5 * (occ[i] * d0 + nxt[i] * d1)
        acc["dtis"][i] += 0.5 * (occ[i] * d0 + nxt[i] * d1)       # discounted time in each category (2026-10-13)


def run(sex: str, age0: int, occ0, *, treated: bool,
        mechanics: str = "yearly", discount: float = DISCOUNT, offset: int = 0, utility: tuple | None = None,
        p23_scale: float = 1.0) -> dict:
    """Life-years, discounted QALYs and undiscounted time in each category
    from `age0`. mechanics: "yearly" -- adherence is a fresh probability each
    year; "dropout" -- A(y) is the share still adherent, dropouts never
    resume (the low end)."""
    acc = {"le": 0.0, "qaly": 0.0, "tis": [0.0] * 4, "dtis": [0.0] * 4}
    u = UTILITY[sex] if utility is None else utility
    if not treated or mechanics == "yearly":
        occ = list(occ0)
        for t in range(MAX_AGE - age0):
            nxt = _step(occ, sex, age0 + t, adherence(t + 1) if treated else 0.0, p23_scale)
            _accrue(acc, occ, nxt, t, u, discount, offset)
            occ = nxt
        return acc
    on, off, prev = list(occ0), [0.0] * 4, 1.0
    for t in range(MAX_AGE - age0):
        a = adherence(t + 1)
        keep = a / prev
        off = [x + y * (1 - keep) for x, y in zip(off, on)]
        on = [y * keep for y in on]
        prev = a
        n_on, n_off = _step(on, sex, age0 + t, 1.0, p23_scale), _step(off, sex, age0 + t, 0.0, p23_scale)
        _accrue(acc, [x + y for x, y in zip(on, off)],
                [x + y for x, y in zip(n_on, n_off)], t, u, discount, offset)
        on, off = n_on, n_off
    return acc


def p_status_quo(sex: str) -> float:
    """Share diagnosed by today's Australian pathway at the starting age:
    5% screened, half by cascade genotyping and half incidentally (two
    transferrin saturations, then a genotype)."""
    t1, t2 = SENS_TFS[sex]
    return UPTAKE * (CASCADE_SHARE * SENS_GENOTYPE
                     + (1 - CASCADE_SHARE) * t1 * t2 * SENS_GENOTYPE)


def distribution_at(sex: str, age: int, p23_scale: float = 1.0) -> list[float]:
    """Category mix of an undiagnosed surviving homozygote at `age`, from
    the source's starting age on the untreated path."""
    age0, occ = START[sex]
    occ = list(occ)
    for t in range(age - age0):
        occ = _step(occ, sex, age0 + t, 0.0, p23_scale)
    total = sum(occ)
    return [x / total for x in occ]


@lru_cache(maxsize=None)
def per_identified_qaly(sex: str, age: int, mechanics: str = "yearly", discount: float = DISCOUNT, offset: int = 0,
                        utility: tuple | None = None, p23_scale: float = 1.0) -> float:
    """QALYs gained by identifying a homozygote at `age` versus today's care.
    At the source's own age the counterfactual still carries today's chance
    of diagnosis; at later ages the person is past that one-off screen.
    `discount` / `offset`: restate at another rate and discounting origin (default: the source's 5%, origin = `age`).
    `utility`: four category utilities replacing the source's; a constant tuple leaves only the survival gain (mortality alone).
    `p23_scale`: the factor on the untreated Category 2 -> 3 move (1.0 is the source's; `calibrated_p23_scale` is the one that matches
    the Melbourne cohort's observed morbidity)."""
    age0, occ0 = START[sex]
    occ = occ0 if age == age0 else tuple(distribution_at(sex, age, p23_scale))
    gain = (run(sex, age, occ, treated=True, mechanics=mechanics, discount=discount, offset=offset, utility=utility,
                p23_scale=p23_scale)["qaly"]
            - run(sex, age, occ, treated=False, discount=discount, offset=offset, utility=utility, p23_scale=p23_scale)["qaly"])
    return (1.0 - p_status_quo(sex)) * gain if age == age0 else gain


@lru_cache(maxsize=None)
def state_years_identified(sex: str, age: int, mechanics: str = "yearly", discount: float = DISCOUNT, offset: int = 0) -> dict:
    """Discounted person-years in each of the four categories from `age`, treated (identified) and untreated, per homozygote alive at
    `age`, with the factor that removes those already diagnosed by today's pathway (the same factor `per_identified_qaly` applies at the
    source's own age). Lets a caller price the categories: the avoided cost is the untreated minus the treated years in Categories 3 and 4."""
    age0, occ0 = START[sex]
    occ = occ0 if age == age0 else tuple(distribution_at(sex, age))
    t = run(sex, age, occ, treated=True, mechanics=mechanics, discount=discount, offset=offset)["dtis"]
    u = run(sex, age, occ, treated=False, discount=discount, offset=offset)["dtis"]
    return {"treated": tuple(t), "untreated": tuple(u),
            "factor": (1.0 - p_status_quo(sex)) if age == age0 else 1.0}


@lru_cache(maxsize=None)
def lifetime_share_category2(sex: str = "male") -> float:
    """Share of an untreated cohort from the source's starting age that is ever in Category 2 or beyond (elevated iron studies): the
    starting Category 2 share plus every Category 1 -> 2 move, among those alive, to death. The share of homozygotes the replication has
    ever needing venesection."""
    age0, occ0 = START[sex]
    occ = list(occ0)
    ever = occ[1] + occ[2] + occ[3]
    for t in range(MAX_AGE - age0):
        q = mortality(sex, age0 + t)
        ever += occ[0] * (1.0 - q) * P12[sex]
        occ = _step(occ, sex, age0 + t, 0.0)
    return ever


# ── CALIBRATION TO THE MELBOURNE COHORT (A19, 2026-11-24; review B3) ─────────────────────────────────────────────────────────────
#: Allen KJ et al., N Engl J Med 2008 (PMID 18199861): of the 95 male C282Y homozygotes the Melbourne Collaborative Cohort Study found
#: by genotyping its whole cohort (so a genotype-first sample, not one found through disease), 28.4% (95% CI 18.8 to 40.2) had
#: documented iron-overload-related disease over about 12 years. The model puts 72.4% of untreated surviving men in Category 3 or
#: 4 over ages 52 to 81 (ledger entry `hfe_untreated_morbidity_melbourne`: a miss, recorded and never tuned).
MELBOURNE = {"sex": "male", "share": 0.284, "interval": (0.188, 0.402), "age_from": 52, "age_to": 81,
             "source": "Allen KJ et al., N Engl J Med 2008 (PMID 18199861)"}


def untreated_symptomatic_share(sex: str = "male", age_from: int = 52, age_to: int = 81, p23_scale: float = 1.0) -> float:
    """The share of untreated surviving homozygotes in Category 3 or 4 (early symptoms or organ damage), averaged over ages
    `age_from` to `age_to`, from the source's starting age and mix. The quantity the Melbourne figure is compared with."""
    age0, occ = START[sex]
    occ, vals = list(occ), []
    for t in range(age_to - age0):
        occ = _step(occ, sex, age0 + t, 0.0, p23_scale)
        if age_from <= age0 + t + 1 <= age_to:
            vals.append((occ[2] + occ[3]) / sum(occ))
    return sum(vals) / len(vals)


@lru_cache(maxsize=64)
def calibrated_p23_scale(target: float = MELBOURNE["share"], sex: str = "male", age_from: int = 52, age_to: int = 81) -> float:
    """The one factor on the untreated Category 2 -> 3 move that makes the model's untreated symptomatic share equal `target`.

    WHY THAT MOVE, AND ONLY THAT. The miss is a morbidity miss (72.4% against 28.4%); the model's mortality is consistent with the
    UK Biobank undiagnosed men, so mortality is not touched. Category 3 is where the 0.26 utility drop sits, so the move into it is
    the one the symptomatic share measures. Scaling Category 1 -> 2 instead gives a different row at older ages (the review's other
    methods), and scaling both gives a third; the choice is the decided-under-delegation one recorded in the notes. The factor is
    found by bisection on the share, which falls as the factor falls; nothing else is adjusted and no value is read.
    """
    lo, hi = 1e-4, 1.0
    if untreated_symptomatic_share(sex, age_from, age_to, 1.0) <= target:
        return 1.0
    for _ in range(80):
        mid = (lo + hi) / 2.0
        if untreated_symptomatic_share(sex, age_from, age_to, mid) > target:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2.0


def validation(sex: str) -> dict:
    """The replication beside the source's published outputs."""
    age0, occ0 = START[sex]
    untreated = run(sex, age0, occ0, treated=False)
    l, pop = 1.0, 0.0
    for t in range(MAX_AGE - age0):
        n = l * (1 - mortality(sex, age0 + t))
        pop += 0.5 * (l + n)
        l = n
    out = {"population_le": pop, "homozygote_le_untreated": untreated["le"],
           "time_in_states_untreated": tuple(untreated["tis"]),
           "published": PUBLISHED[sex]}
    if sex == "male":
        gain = (run(sex, age0, occ0, treated=True)["qaly"]
                - untreated["qaly"])
        out["qaly_per_man_screened"] = (PREVALENCE
                                        * SCREENING_CEA_NEWLY_IDENTIFIED * gain)
        out["screening_cea_qaly_per_man_screened"] = SCREENING_CEA_QALY_PER_MAN
    return out
