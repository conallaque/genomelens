# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""2013 ACC/AHA Pooled Cohort Equations: 10-year hard ASCVD risk.

Goff DC Jr et al. 2013 ACC/AHA Guideline on the Assessment of Cardiovascular
Risk. Circulation 2014;129(25 Suppl 2):S49-73, PMID 24222018, Table A
(equation parameters) and its worked example: a 55-year-old, total
cholesterol 213 mg/dL, HDL 50 mg/dL, untreated systolic 120 mmHg, non-smoker,
no diabetes, whose risk is 2.1% (white woman), 3.0% (African-American
woman), 5.3% (white man) and 6.1% (African-American man).
`tests/unit/test_pce.py` reproduces those four figures.

The CAD polygenic score's economic source (Mujwara 2022) defined its
population with these equations, not with PREVENT, which is why they are
implemented here rather than reusing `econ.prevent_chain`.

Unknown inputs are not defaulted. `risk_interval` evaluates every
combination of the unknown binary inputs (smoking, treated blood pressure,
diabetes, and the equation set when race is unknown) and returns the range,
so a gate can say "in band whatever the unknowns" or "indeterminate".
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pce` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pce"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pce", _sys.modules[__name__])

import itertools
import math

#: (sex, set) -> coefficients, baseline survival, mean of the linear predictor
_P = {
    ("female", "white"): dict(
        ln_age=-29.799, ln_age2=4.884, ln_tc=13.540, ln_age_tc=-3.114,
        ln_hdl=-13.578, ln_age_hdl=3.149, ln_sbp_t=2.019, ln_age_sbp_t=0.0,
        ln_sbp_u=1.957, ln_age_sbp_u=0.0, smoker=7.574, ln_age_smoker=-1.665,
        diabetes=0.661, s10=0.9665, mean=-29.18),
    ("female", "black"): dict(
        ln_age=17.114, ln_age2=0.0, ln_tc=0.940, ln_age_tc=0.0,
        ln_hdl=-18.920, ln_age_hdl=4.475, ln_sbp_t=29.291, ln_age_sbp_t=-6.432,
        ln_sbp_u=27.820, ln_age_sbp_u=-6.087, smoker=0.691, ln_age_smoker=0.0,
        diabetes=0.874, s10=0.9533, mean=86.61),
    ("male", "white"): dict(
        ln_age=12.344, ln_age2=0.0, ln_tc=11.853, ln_age_tc=-2.664,
        ln_hdl=-7.990, ln_age_hdl=1.769, ln_sbp_t=1.797, ln_age_sbp_t=0.0,
        ln_sbp_u=1.764, ln_age_sbp_u=0.0, smoker=7.837, ln_age_smoker=-1.795,
        diabetes=0.658, s10=0.9144, mean=61.18),
    ("male", "black"): dict(
        ln_age=2.469, ln_age2=0.0, ln_tc=0.302, ln_age_tc=0.0,
        ln_hdl=-0.307, ln_age_hdl=0.0, ln_sbp_t=1.916, ln_age_sbp_t=0.0,
        ln_sbp_u=1.809, ln_age_sbp_u=0.0, smoker=0.549, ln_age_smoker=0.0,
        diabetes=0.645, s10=0.8954, mean=19.54),
}
SOURCE = "Goff 2013 ACC/AHA risk guideline, PMID 24222018, Table A"
#: The equations' validated domain (the guideline's own limits).
AGE_RANGE = (40.0, 79.0)
TC_RANGE = (130.0, 320.0)
HDL_RANGE = (20.0, 100.0)
SBP_RANGE = (90.0, 200.0)


def risk(*, sex: str, race: str, age: float, tc: float, hdl: float,
         sbp: float, bp_treated: bool, smoker: bool, diabetes: bool) -> float:
    """10-year risk of a first hard ASCVD event, as a fraction."""
    c = _P[(sex, race)]
    la, lt, lh, ls = math.log(age), math.log(tc), math.log(hdl), math.log(sbp)
    s = (c["ln_age"] * la + c["ln_age2"] * la * la + c["ln_tc"] * lt
         + c["ln_age_tc"] * la * lt + c["ln_hdl"] * lh + c["ln_age_hdl"] * la * lh
         + c["smoker"] * smoker + c["ln_age_smoker"] * la * smoker
         + c["diabetes"] * diabetes)
    if bp_treated:
        s += c["ln_sbp_t"] * ls + c["ln_age_sbp_t"] * la * ls
    else:
        s += c["ln_sbp_u"] * ls + c["ln_age_sbp_u"] * la * ls
    return 1.0 - c["s10"] ** math.exp(s - c["mean"])


def in_domain(age, tc, hdl, sbp) -> bool:
    return (AGE_RANGE[0] <= age <= AGE_RANGE[1] and TC_RANGE[0] <= tc <= TC_RANGE[1]
            and HDL_RANGE[0] <= hdl <= HDL_RANGE[1]
            and SBP_RANGE[0] <= sbp <= SBP_RANGE[1])


def risk_interval(*, sex: str | None, age, tc, hdl, sbp, race: str | None = None,
                  bp_treated: bool | None = None, smoker: bool | None = None,
                  diabetes: bool | None = None) -> dict:
    """The range of 10-year risk over every value the unknown inputs could
    take. `available` False (with the missing names) when a continuous
    input or sex is absent or outside the validated domain."""
    missing = [n for n, v in (("age", age), ("total cholesterol", tc),
                              ("HDL cholesterol", hdl), ("systolic BP", sbp))
               if v is None]
    sx = str(sex or "").strip().lower()
    sx = "female" if sx.startswith("f") else "male" if sx.startswith("m") else None
    if sx is None:
        missing.append("sex")
    if missing:
        return {"available": False, "missing": missing}
    age, tc, hdl, sbp = float(age), float(tc), float(hdl), float(sbp)
    if not in_domain(age, tc, hdl, sbp):
        return {"available": False, "missing": [], "out_of_domain": True}
    races = [race] if race in ("white", "black") else ["white", "black"]
    opts = lambda v: [v] if v is not None else [False, True]
    vals, unknown = [], []
    if race not in ("white", "black"):
        unknown.append("race (equation set)")
    for name, v in (("smoking", smoker), ("treated blood pressure", bp_treated),
                    ("diabetes", diabetes)):
        if v is None:
            unknown.append(name)
    for r, b, s, d in itertools.product(races, opts(bp_treated), opts(smoker),
                                        opts(diabetes)):
        vals.append(risk(sex=sx, race=r, age=age, tc=tc, hdl=hdl, sbp=sbp,
                         bp_treated=bool(b), smoker=bool(s), diabetes=bool(d)))
    return {"available": True, "low": min(vals), "high": max(vals),
            "unknown": unknown, "source": SOURCE}
