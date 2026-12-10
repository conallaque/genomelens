# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""X-linked Alport syndrome (COL4A5), hemizygous male, found before kidney
failure: earlier RAAS blockade, valued per carrier identified. RESEARCH TIER,
and its number is driven by STRUCTURE AND ASSUMPTIONS, not by measured effect.

    genotype (COL4A5 pathogenic variant, male, hemizygous, identified at age a,
              kidney function not yet failed, not yet diagnosed or treated)
      -> changed decision: start RAAS blockade (ramipril) at identification,
         at the hematuria / microalbuminuria stage, instead of at the
         proteinuria stage when clinical recognition usually occurs
      -> comparator: USUAL CARE = blockade started at the proteinuria stage
         (Gross 2012: dialysis at a median age of 40 in that group). NOT
         "never treated" (median 22), and not the sibling comparison (below).
      -> outcome: age at kidney failure (dialysis / transplant), a Weibull
         time-to-event
      -> QALYs and costs: discounted at 3% to the age at identification,
         annual cycles to 100, US male life table from age 0, post-failure
         mortality from USRDS

THE EFFECT IS READ IN ONE OF TWO WAYS, AND THE TWO DIFFER BY A FACTOR OF 2-10
(the independent review of 2026-10-01; see docs/pathways/ALPORT_METHODS.md)

  PROGRESSION (the base). EARLY PRO-TECT (Gross 2020, PMID 32299679; 22
  children randomized) measured time to the next ALBUMINURIA stage -- the
  progression toward proteinuria, which is exactly the event that starts usual
  care. The hazard ratio (0.51, 95% CI 0.12-2.20, not significant) is read as
  slowing that progression: the boy reaches proteinuria LATER by
  delay = (T - a) * (HR ** (-1/k_p) - 1), T being the assumed age usual care
  starts treatment, and, both arms being treated from there, kidney failure is
  delayed by the same number of years. Needs two assumptions no source gives:
  T (varied 10-25) and the shape k_p of the time to proteinuria (varied 1-5).

  WINDOW (the lower bound). The same hazard ratio multiplies the kidney-failure
  hazard only from identification to T, with no carry-over afterwards. It
  cannot exceed ~$24k at any age whatever the drug does, because the usual-care
  hazard puts only 1-4% of boys into kidney failure before 15.

The value is therefore a RANGE across readings, not an estimate. Neither
reading is measured: a surrogate (albuminuria progression) is carried to
kidney-failure timing, and the carry-over is assumed.

NOT USED IN ANY TOTAL OR ENVELOPE: the observational "13-year delay" (Gross
2012 sibling pairs). Its comparator is "later or NO therapy in older siblings"
(the abstract), which includes the untreated group this model refuses as a
comparator, and it ignores the age at identification. It is computed here for
the documentation only, labeled scenario-only (evidence level E).

NOT IN THE MODEL, AND WHICH WAY IT CUTS (declared, not hidden)
  * T and k_p are assumed; the value is proportional to the delay they imply;
  * variant severity (truncating variants fail earlier): pooled;
  * transplant share and timing: stated mix (assumption, varied 0-1);
  * the pre-failure state is one state with an adult stage 3-5 utility and an
    all-CKD Medicare cost (age 66+): for a child the extra years gained are
    early-stage years with higher utility and lower cost, so this LOWERS the
    value (conservative); a sensitivity row shows the opposite extreme;
  * monitoring costs of earlier treatment: omitted (RAISES the value); an
    unsourced illustrative sensitivity is shown, never used;
  * uptake and persistence: the value assumes the family starts daily
    ramipril in a young child and continues it, and that the boy is not
    already diagnosed or treated (an ACE inhibitor / ARB at intake refuses the
    row); the counseling charge of a returned finding is added by the engine;
  * hearing, ocular and other extra-renal manifestations.

WHAT IT DOES NOT COVER: a woman (different, milder natural history), a man whose
kidney status is unknown or who is an adult, a heterozygous call in a male
(flagged discordant upstream), and any autosomal Alport gene.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.alport_pathway` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.alport_pathway"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "alport_pathway", _sys.modules[__name__])

import csv
import math
import pathlib
from dataclasses import dataclass

from econ.parameters.currency import TARGET_YEAR as _PRICE_YEAR
from econ.parameters.currency import inflate_usd as _inflate_usd
from econ.parameters.params import value as _param_value

ROOT = pathlib.Path(__file__).resolve().parents[3]

# ── evidence levels (docs/pathways) ───────────────────────────────────────
A, B, C, D, E = ("A directly measured", "B strong observational",
                 "C externally derived", "D model assumption", "E scenario only")


@dataclass(frozen=True)
class Param:
    name: str
    value: float
    units: str
    level: str
    source: str
    detail: str
    low: float | None = None
    high: float | None = None


GROSS12 = "Gross O et al. Kidney Int 2012;81:494-501, PMID 22166847"
GROSS20 = "Gross O et al. Kidney Int 2020;97:1275-1286 (EARLY PRO-TECT), PMID 32299679"
ZENG23 = ("Zeng M et al. Nephrol Dial Transplant 2023;38:2485-2493, PMID 37218713 "
          "(meta-analysis)")
JAIS00 = "Jais JP et al. J Am Soc Nephrol 2000;11:649-657, PMID 10752524"
BEKH10 = "Bekheirnia MR et al. J Am Soc Nephrol 2010, PMID 20378821"
JAIS03 = "Jais JP et al. J Am Soc Nephrol 2003, PMID 14514738"
USRDS24 = "USRDS 2024 Annual Data Report, ESRD ch. 9 (Medicare FFS, 2022 USD)"
USRDS25 = "USRDS 2025 Annual Data Report, ESRD ch. 6 (2023)"
USRDS25C = "USRDS 2025 Annual Data Report, CKD ch. 6 (Medicare FFS, 2023 USD)"
WYLD12 = "Wyld M et al. PLoS Med 2012;9:e1001307, PMID 22984353 (time trade-off)"
NADAC = "CMS NADAC, ramipril 5 mg capsule, effective 2026-09-23"

#: RCT hazard ratio and its 95% CI (Gross 2020), and the paper's own Bayesian
#: synthesis of the randomized and open-label children. Both are shown.
RCT_HR = (0.51, 0.12, 2.20)
BAYES_HR = (0.52, 0.19, 1.39)

#: BLS CPI-U medical care annual averages (the engine's own table): a 2023
#: cost is restated to 2022 dollars so the model's cost year is one year.
CPI_2022, CPI_2023 = 546.554, 549.084
RESTATE_TO_2022 = {"cost_pre_failure_year": CPI_2022 / CPI_2023}
#: The model's costs are 2022 dollars; its own net benefit (`nmb`, `sensitivity`, the break-evens) carries them to the
#: engine's price year, the year of the threshold it is paired with. The rows (`carrier_rows`) stay in 2022 dollars: the
#: engine restates them once, from the row's cost_year.
COST_TO_PRICE_YEAR = _inflate_usd(1.0, 2022, _PRICE_YEAR)

PARAMS: dict[str, Param] = {p.name: p for p in (
    Param("median_age_kidney_failure_usual_care", 40.0, "years", B, GROSS12,
          "median age at dialysis, patients treated from the proteinuria stage "
          "(n=115); mixed genotypes and sexes, a registry cohort", 33.0, 47.0),
    Param("weibull_shape", 3.0, "-", D, "assumed",
          "shape of the age-at-kidney-failure distribution; no source reports "
          "it for this comparator. Varied 2-5", 2.0, 5.0),
    Param("weibull_shape_progression", 3.0, "-", D, "assumed",
          "shape of the time to proteinuria progression, which turns the hazard "
          "ratio into a delay; no source reports it. Set equal to the "
          "kidney-failure shape as the neutral default. Varied 1-5", 1.0, 5.0),
    Param("age_usual_care_start", 15.0, "years", D, "assumed",
          "age at which usual care starts blockade (proteinuria stage) in a "
          "male with X-linked Alport; not sourced for this group. EARLY "
          "PRO-TECT enrolled children 2-<18 still at stage 0-1, so it lies in "
          "adolescence for many. Varied 10-25", 10.0, 25.0),
    Param("time_shift_years", 13.0, "years", E, GROSS12,
          "sibling pairs: earlier therapy delayed dialysis by 13 years "
          "compared with LATER OR NO therapy in older siblings (the abstract); "
          "the comparator includes untreated patients and the age at "
          "identification is ignored. Documentation only, never a scenario "
          "in the engine", 5.0, 13.0),
    Param("hazard_ratio_base", 0.51, "HR", D, GROSS20,
          "RCT HR for progression to the next ALBUMINURIA stage (0.12-2.20, "
          "not significant), read as slowing progression toward proteinuria "
          "and carried to the timing of kidney failure: a surrogate transfer",
          0.12, 2.20),
    Param("hazard_ratio_high_benefit", 0.32, "HR", B, ZENG23,
          "RAAS blockade vs none, kidney failure, males with X-linked Alport "
          "(0.22-0.48; low certainty per the abstract as read); the comparator "
          "is no blockade, which is the right comparator inside the "
          "pre-recognition window", 0.22, 0.48),
    Param("share_transplanted", 0.5, "fraction", D, "assumed",
          "post-failure state mix of transplant vs dialysis; no Alport-specific "
          "US share was found", 0.0, 1.0),
    Param("cost_dialysis_year", 99_369.0, "USD/yr (2022)", B, USRDS24,
          "in-center hemodialysis per person-year, Medicare FFS"),
    Param("cost_transplant_year", 45_128.0, "USD/yr (2022)", B, USRDS24,
          "kidney transplant per person-year, prevalent recipients "
          "(no first-year split found)"),
    Param("cost_pre_failure_year", 31_176.0, "USD/yr (2023, restated to 2022)", C,
          USRDS25C,
          "all-CKD Medicare FFS average, age 66+: a poor proxy, higher than a "
          "young man's, which LOWERS the modeled value", 0.0, 31_176.0),
    Param("cost_ramipril_year", 18.77, "USD/yr (2026)", B, NADAC,
          "5 mg once daily at pharmacy acquisition cost"),
    Param("cost_monitoring_year", 0.0, "USD/yr", E, "omitted",
          "monitoring of earlier treatment (visits, urine albumin, potassium): "
          "OMITTED, which raises the value. No source was found; a value is "
          "tried only as an illustrative, unsourced sensitivity", 0.0, 1_000.0),
    Param("utility_pre_failure", 0.79, "QALY weight", B, WYLD12,
          "pre-treatment CKD (adult stage 3-5), time trade-off; not Alport- or "
          "child-specific", 0.70, 0.89),
    Param("utility_dialysis", 0.70, "QALY weight", B, WYLD12,
          "dialysis, adult time trade-off", 0.62, 0.78),
    Param("utility_transplant", 0.82, "QALY weight", B, WYLD12,
          "transplant, adult time trade-off", 0.74, 0.90),
    Param("mortality_dialysis_year", 0.0737, "per person-year", B, USRDS25,
          "adjusted all-cause mortality on dialysis, age 18-44 (73.7 per 1,000)"),
    Param("mortality_transplant_year", 0.0497, "per person-year", B, USRDS25,
          "adjusted all-cause mortality, transplant recipients, all ages "
          "(49.7 per 1,000); the 18-44 figure was not found"),
    Param("discount_rate", 0.03, "per year", C, "engine default", "costs and QALYs"),
)}


def _p(name: str, over: dict | None) -> float:
    v = float((over or {}).get(name, PARAMS[name].value))
    return v * RESTATE_TO_2022.get(name, 1.0)


_MX: dict | None = None


def mx_male() -> dict:
    """US male all-cause mortality hazard by single year of age (2015 table)."""
    global _MX
    if _MX is None:
        mx: dict[int, float] = {}
        with open(ROOT / "data" / "LifeTable_USA_Mx_2015.csv", newline="",
                  encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                mx[int(r["Age"])] = float(r["Male"])
        _MX = mx
    return _MX


def _weibull_scale(median: float, shape: float) -> float:
    return median / (math.log(2.0) ** (1.0 / shape))


def _cum_hazard(scale: float, k: float):
    return lambda x: (max(x, 0.0) / scale) ** k


# ── the two readings of the hazard ratio ────────────────────────────────────

def progression_delay(age0: float, hr: float, over: dict | None = None) -> float:
    """Years by which blockade from `age0` delays reaching proteinuria (and so,
    both arms being treated from there, kidney failure): a time-to-event
    multiplied by HR ** (-1/k_p) over the time left until usual care starts.
    Zero at or after that age; NEGATIVE for HR > 1 (earlier progression)."""
    ts = _p("age_usual_care_start", over)
    if age0 >= ts:
        return 0.0
    kp = _p("weibull_shape_progression", over)
    return (ts - age0) * (hr ** (-1.0 / kp) - 1.0)


def _cohort(age0: float, *, early: bool, over: dict | None = None,
            shift: float = 0.0, window_hr: float | None = None,
            horizon_age: int = 100) -> tuple[float, float, float]:
    """(discounted QALYs, discounted cost, expected years before kidney
    failure inside the horizon) for a male alive and pre-failure at `age0`.

    USUAL CARE (early=False): the Weibull hazard, treatment from
    `age_usual_care_start` already inside it. EARLY (early=True), one of:
      * `shift` (years, signed): the usual-care hazard moved later (earlier if
        negative) -- the progression reading, and the observational scenario;
      * `window_hr`: the hazard times that ratio from identification to
        `age_usual_care_start`, then the usual-care hazard (no carry-over).
    Annual cycles; transitions at the cycle midpoint."""
    k = _p("weibull_shape", over)
    scale = _weibull_scale(_p("median_age_kidney_failure_usual_care", over), k)
    ts = _p("age_usual_care_start", over)
    w = _p("share_transplanted", over)
    r = _p("discount_rate", over)
    u_pre = _p("utility_pre_failure", over)
    u_f = w * _p("utility_transplant", over) + (1 - w) * _p("utility_dialysis", over)
    c_pre0 = _p("cost_pre_failure_year", over)
    c_rx = _p("cost_ramipril_year", over)
    c_mon = _p("cost_monitoring_year", over)
    c_f = w * _p("cost_transplant_year", over) + (1 - w) * _p("cost_dialysis_year", over)
    m_f = w * _p("mortality_transplant_year", over) + (1 - w) * _p("mortality_dialysis_year", over)
    H = _cum_hazard(scale, k)
    if not early:
        Hc = H
    elif window_hr is not None:
        Hc = lambda x: (window_hr * H(x) if x <= ts                  # noqa: E731
                        else window_hr * H(ts) + (H(x) - H(ts)))
    else:
        Hc = lambda x: H(x - shift)                                  # noqa: E731
    mx = mx_male()
    a0 = int(math.floor(age0))
    alive_pre, alive_f = 1.0, 0.0
    q = c = ttf = 0.0
    for a in range(a0, horizon_age):
        p_fail = 1.0 - math.exp(-max(Hc(a + 1) - Hc(a), 0.0))
        m_pre = 1.0 - math.exp(-mx.get(a, mx[max(mx)]))
        m_post = 1.0 - math.exp(-max(m_f, mx.get(a, 0.0)))
        d = 1.0 / (1.0 + r) ** (a - a0 + 0.5)
        pre_end = alive_pre * (1 - m_pre) * (1 - p_fail)
        to_f = alive_pre * (1 - m_pre) * p_fail
        f_end = alive_f * (1 - m_post) + to_f
        occ_pre = 0.5 * (alive_pre + pre_end)
        occ_f = 0.5 * (alive_f + f_end)
        # ramipril: the early arm from identification; usual care from the age
        # it would start; both arms to kidney failure after that age
        on_drug = (a >= ts) or early
        c_pre = (c_pre0 + (c_rx if on_drug else 0.0)
                 + (c_mon if (early and a < ts) else 0.0))
        q += d * (occ_pre * u_pre + occ_f * u_f)
        c += d * (occ_pre * c_pre + occ_f * c_f)
        ttf += occ_pre
        alive_pre, alive_f = pre_end, f_end
    return q, c, ttf


def value_per_identified(age: float, *, hr: float | None = None,
                         over: dict | None = None, structure: str = "progression",
                         shift: float | None = None) -> tuple[float, float]:
    """(QALYs gained, cost change) per male identified pre-failure at `age`:
    earlier blockade vs usual care. Cost change is negative when it saves.

    `structure`: "progression" (the base) or "window" (the no-carry-over lower
    bound). `shift` (years) replaces both with an explicit delay: the
    observational scenario, for documentation only. Every reading is zero at
    or after the age usual care would start treatment."""
    h = _p("hazard_ratio_base", over) if hr is None else hr
    if age >= _p("age_usual_care_start", over):
        return 0.0, 0.0
    if age != int(age):
        # a fractional age is read between the two whole-year cohorts, as the
        # engine reads its printed rows, so the model and the engine agree
        lo, w = int(age), age - int(age)
        a0, b0 = (value_per_identified(lo, hr=hr, over=over, structure=structure,
                                       shift=shift),
                  value_per_identified(lo + 1, hr=hr, over=over,
                                       structure=structure, shift=shift))
        return a0[0] + w * (b0[0] - a0[0]), a0[1] + w * (b0[1] - a0[1])
    if shift is not None:
        q1, c1, _ = _cohort(age, early=True, over=over, shift=shift)
    elif structure == "window":
        q1, c1, _ = _cohort(age, early=True, over=over, window_hr=h)
    elif structure == "progression":
        q1, c1, _ = _cohort(age, early=True, over=over,
                            shift=progression_delay(age, h, over))
    else:
        raise ValueError(f"unknown structure {structure!r}")
    q0, c0, _ = _cohort(age, early=False, over=over)
    return q1 - q0, c1 - c0


def cumulative_cost_difference(age: float, horizon_years: int | None = None, *,
                               hr: float | None = None, over: dict | None = None,
                               structure: str = "progression",
                               shift: float | None = None,
                               discounted: bool = True) -> float:
    """Cumulative health-care cost, earlier blockade minus usual care, over the
    first `horizon_years` whole years after identification (None: the model's
    horizon, age 100). Positive is more spending with the earlier start.

    UNITS ARE THE MODEL'S OWN: its price year (2022 USD), before the engine's
    restatement to 2019 USD and before the one-time counseling charge of a
    returned finding. Both are the engine's, applied by `econ.case_result`;
    they are not repeated here so a constant cannot drift between two files.

    `discounted=True` is the present value the model nets into its value, to
    the age at identification, so with `horizon_years=None` it equals the cost
    term of `value_per_identified` exactly. `discounted=False` sums the same
    annual flows without discounting, in constant dollars of the model's price
    year: the budget-year view, with no inflation projected. A cumulative
    difference at a short horizon is NOT the lifetime figure cut short with
    a different convention: it is the same two cohorts run to that age.

    Zero at or after the age usual care would start blockade, as the value
    is. A fractional age is read between the two whole-year cohorts, as
    `value_per_identified` reads it, so the lifetime figure and the engine's
    row agree at every age."""
    if horizon_years is not None and (horizon_years < 0
                                      or float(horizon_years) != int(horizon_years)):
        raise ValueError("horizon_years must be a whole number of years "
                         "(annual cycles), or None for the model's horizon")
    if age >= _p("age_usual_care_start", over):
        return 0.0
    if age != int(age):
        lo, w = int(age), age - int(age)
        a0, b0 = (cumulative_cost_difference(lo, horizon_years, hr=hr, over=over,
                                             structure=structure, shift=shift,
                                             discounted=discounted),
                  cumulative_cost_difference(lo + 1, horizon_years, hr=hr,
                                             over=over, structure=structure,
                                             shift=shift, discounted=discounted))
        return a0 + w * (b0 - a0)
    ov = dict(over or {})
    if not discounted:
        ov["discount_rate"] = 0.0
    h = _p("hazard_ratio_base", over) if hr is None else hr
    end = 100 if horizon_years is None else min(100, int(age) + int(horizon_years))
    if shift is not None:
        _q1, c1, _ = _cohort(age, early=True, over=ov, shift=shift, horizon_age=end)
    elif structure == "window":
        _q1, c1, _ = _cohort(age, early=True, over=ov, window_hr=h, horizon_age=end)
    elif structure == "progression":
        _q1, c1, _ = _cohort(age, early=True, over=ov, horizon_age=end,
                             shift=progression_delay(age, h, over))
    else:
        raise ValueError(f"unknown structure {structure!r}")
    _q0, c0, _ = _cohort(age, early=False, over=ov, horizon_age=end)
    return c1 - c0


#: ages (whole years) the rows are computed at. The row at the assumed
#: usual-care start age is a modeled zero (kept so interpolation tapers to it);
#: the engine refuses an age at or after it (MAX_AGE).
AGES = tuple(range(0, 16))
MAX_AGE = PARAMS["age_usual_care_start"].value - 1e-3


def carrier_rows(hr: float | None = None, structure: str = "progression"
                 ) -> tuple[tuple[float, float, float], ...]:
    return tuple((float(a),) + value_per_identified(float(a), hr=hr,
                                                    structure=structure)
                 for a in AGES)


def scenario_rows() -> tuple[tuple[float, float, float], ...]:
    """The higher-benefit scenario: the same structure and comparator under the
    meta-analysis hazard ratio (0.32), a published alternative input (shown in
    the scenario envelope only, never in a total). The observational 13-year
    delay is NOT used: its comparator includes untreated patients."""
    return carrier_rows(hr=PARAMS["hazard_ratio_high_benefit"].value)


def nmb(age: float, wtp: float = _param_value("wtp_per_qaly"), **kw) -> float:
    q, c = value_per_identified(age, **kw)
    return q * wtp - c * COST_TO_PRICE_YEAR


# ── sensitivity ─────────────────────────────────────────────────────────────

def sensitivity(age: float, wtp: float = _param_value("wtp_per_qaly")) -> list[dict]:
    """One-way sensitivity of the NMB per identified at `age`. Each row varies
    ONE input over its stated range, including the trial's own interval and
    the readings of the effect."""
    rows: list[dict] = []

    def add(label, **kw):
        q, c = value_per_identified(age, **kw)
        rows.append({"case": label, "qaly": q, "cost": c, "nmb": q * wtp - c * COST_TO_PRICE_YEAR})

    add("base: RCT HR 0.51 read as slower progression (progression structure)")
    add("lower bound: same HR, no carry-over beyond the usual-care start age",
        structure="window")
    add("meta-analysis HR 0.32 (progression)", hr=0.32)
    add("Bayesian synthesis lower CI HR 0.19 (progression)", hr=BAYES_HR[1])
    add("RCT lower CI HR 0.12 (progression)", hr=RCT_HR[1])
    add("Bayesian synthesis upper CI HR 1.39 (progression; harm)", hr=BAYES_HR[2])
    add("RCT upper CI HR 2.20 (progression; harm)", hr=RCT_HR[2])
    add("no effect HR 1.00", hr=1.0)
    add("[scenario only, comparator includes no-therapy siblings] 13-year delay",
        shift=PARAMS["time_shift_years"].value)
    for nm in ("age_usual_care_start", "weibull_shape_progression",
               "weibull_shape", "median_age_kidney_failure_usual_care",
               "share_transplanted", "cost_pre_failure_year",
               "utility_pre_failure"):
        p = PARAMS[nm]
        for tag, v in (("low", p.low), ("high", p.high)):
            if v is not None and v != p.value:
                add(f"{nm} {tag} = {v:g}", over={nm: v})
    add("extra years are early-stage: pre-failure utility 0.89 and cost 0",
        over={"utility_pre_failure": 0.89, "cost_pre_failure_year": 0.0})
    add("post-failure mortality halved",
        over={"mortality_dialysis_year": PARAMS["mortality_dialysis_year"].value / 2,
              "mortality_transplant_year": PARAMS["mortality_transplant_year"].value / 2})
    for m in (250.0, 500.0, 1000.0):
        add(f"[illustrative, unsourced] monitoring ${m:,.0f}/yr before usual care starts",
            over={"cost_monitoring_year": m})
    add("discount 5%", over={"discount_rate": 0.05})
    add("discount 0%", over={"discount_rate": 0.0})
    return rows


def grid_hr_by_shape(age: float, wtp: float = _param_value("wtp_per_qaly"),
                     hrs=(0.12, 0.32, 0.51, 1.0, 1.39, 2.20),
                     shapes=(1.0, 2.0, 3.0, 5.0)) -> list[list[float]]:
    """NMB over the hazard ratio (rows) and the progression shape (columns)."""
    return [[nmb(age, wtp, hr=h, over={"weibull_shape_progression": k})
             for k in shapes] for h in hrs]


def expected_nmb(age: float, ci: tuple[float, float, float] = RCT_HR,
                 wtp: float = _param_value("wtp_per_qaly"), n: int = 161) -> float:
    """The NMB averaged over the trial's own statistical uncertainty: the hazard
    ratio is log-normal with the point and 95% interval `ci`. The point value
    is not the expectation, because the benefit is capped above and the harm is
    not."""
    pt, lo, hi = ci
    mu, sd = math.log(pt), (math.log(hi) - math.log(lo)) / (2 * 1.959964)
    zs = [-5 + 10 * i / (n - 1) for i in range(n)]
    ws = [math.exp(-0.5 * z * z) for z in zs]
    tot = sum(ws)
    return sum(w * nmb(age, wtp, hr=math.exp(mu + sd * z)) for z, w in zip(zs, ws)) / tot


def prob_benefit(ci: tuple[float, float, float] = RCT_HR, threshold: float = 1.0
                 ) -> float:
    """P(HR < threshold) under the same log-normal."""
    pt, lo, hi = ci
    mu, sd = math.log(pt), (math.log(hi) - math.log(lo)) / (2 * 1.959964)
    z = (math.log(threshold) - mu) / sd
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def threshold_hr(age: float, wtp: float = _param_value("wtp_per_qaly"), **kw) -> float | None:
    """The hazard ratio at which NMB is zero; None if NMB does not change sign
    over (0.05, 3)."""
    f = lambda h: nmb(age, wtp, hr=h, **kw)             # noqa: E731
    lo, hi = 0.05, 3.0
    if f(lo) < 0 or f(hi) > 0:
        return None
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return round((lo + hi) / 2, 4)


def threshold_delay(age: float, wtp: float = _param_value("wtp_per_qaly")) -> float | None:
    """The delay in kidney failure (years) at which NMB is zero: bisected from
    one second of a year, never reported as its search floor."""
    f = lambda d: nmb(age, wtp, shift=d)                # noqa: E731
    lo, hi = 1e-7, 30.0
    if age >= PARAMS["age_usual_care_start"].value or f(hi) < 0:
        return None
    if f(lo) > 0:
        return lo
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    return (lo + hi) / 2
