# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Vitamin D dose computed from a MEASURED 25(OH)D and body mass index.

The lab-driven vitamin D card used to print one fixed range (1,500-2,000 IU/day) whatever the level or the build. This module
replaces the range with a dose worked out from the person's own result, and says exactly how.

THE MODEL (Ekwaru 2014, PMID 25372709; observational, not a trial). Table 4 of that paper gives the mean serum 25(OH)D reached at
600-15,000 IU/day for normal-weight, overweight and obese adults. Read as an INCREMENT curve (level at a dose minus level at zero
dose) it says how far a given dose raises 25(OH)D for that build. The dose is the point on the person's BMI-class curve where the
rise equals what is still needed to reach the target:

    needed rise = (30 ng/mL - measured level) x 2.496 nmol/L per ng/mL        (target: Endocrine Society 2011, PMID 21646368)
    total dose  = curve(BMI class) inverted at (level at the current dose + needed rise)

Two things in that table must not be misused. Its "dose for a target" rows describe the GROUP-AVERAGE person, whose unsupplemented
level is 61-75 nmol/L, so for someone deficient they return nonsense (normal weight, 75 nmol/L: 28 IU/day); only the dose-to-level
rows are used. And the zero-dose level is not tabulated: it is derived as the 1,000 IU level minus the paper's 0-1,000 IU rise per
1,000 IU (13.1 / 11.5 / 8.6 nmol/L), which puts the values at 74.9 / 68.5 / 61.4 nmol/L. Table values are integers (+-0.5 nmol/L).

THE CROSS-CHECK (Heaney 2003, PMID 12499343; controlled dosing, abstract read, full text not opened). In 67 men the steady-state
level rose about 0.70 nmol/L per 1 mcg/day (1.75 nmol/L per 100 IU). It is printed beside the model dose, never used to set it:
the men started near 70 nmol/L, and Ekwaru's authors note that studies in people starting low found larger rises (20-25 nmol/L per 1,000 IU
against about 12 in their data), so both estimates are rough and the dose may overshoot.

THE CAP. A self-started dose never exceeds the 4,000 IU/day adult upper limit (IOM 2011, PMID 21118827; total intake, food
included). When the computed need is higher the card shows 4,000 IU/day and says the rest is clinician-directed repletion.

PERSONAL RESPONSE. With two or more dated 25(OH)D results that each state a dose, a straight line through (dose, level) gives the
person's own rise per 100 IU/day. It is an estimate from n points, shown beside the model dose, and never replaces it.

The module opens no file and reads no genome: callers pass numbers in and get a plain dict back.
"""
from __future__ import annotations

import math
from datetime import date

#: 1 ng/mL = 2.496 nmol/L (the factor wellness/bloodwork.py uses for the same conversion)
NMOL_PER_NG = 2.496
#: the level treated as sufficient: the Endocrine Society 2011 guideline's "consistently above 30 ng/mL" (75 nmol/L)
TARGET_NG_ML = 30.0
#: adult tolerable upper intake level, IU/day (IOM 2011; counts food and every supplement)
UPPER_LIMIT_IU = 4000
#: doses are shown to the nearest 100 IU, the smallest step a label or a capsule makes sensible
ROUND_TO_IU = 100
HEANEY_NMOL_PER_MCG = 0.70
IU_PER_MCG = 40.0
#: the highest dose Table 4 reaches
CURVE_MAX_IU = 15000
#: Ekwaru 2014's BMI classes: <=18.5, >18.5 to <=25, >25 to <=30, >30
UNDERWEIGHT_MAX_BMI = 18.5
NORMAL_MAX_BMI = 25.0
OVERWEIGHT_MAX_BMI = 30.0
#: guard rails on typed or reported body size (GenomeLens limits, not from a paper)
PLAUSIBLE_BMI = (10.0, 80.0)
PLAUSIBLE_WEIGHT_KG = (20.0, 400.0)
PLAUSIBLE_HEIGHT_CM = (100.0, 250.0)

NORMAL, OVERWEIGHT, OBESE, UNDERWEIGHT = "normal weight", "overweight", "obese", "underweight"

#: Ekwaru 2014 Table 4: mean serum 25(OH)D (nmol/L) at each daily dose (IU), by BMI class
_TABLE4 = {
    NORMAL: {600: 83, 1000: 88, 2000: 99, 4000: 118, 10000: 151, 15000: 163},
    OVERWEIGHT: {600: 76, 1000: 80, 2000: 90, 4000: 107, 10000: 140, 15000: 153},
    OBESE: {600: 66, 1000: 70, 2000: 78, 4000: 91, 10000: 121, 15000: 135},
}
#: Ekwaru 2014 Results text: nmol/L gained per 1,000 IU/day over the 0-1,000 IU interval
_RATE_0_TO_1000 = {NORMAL: 13.1, OVERWEIGHT: 11.5, OBESE: 8.6}

SOURCES = {
    "ekwaru2014": {
        "pmid": "25372709",
        "citation": "Ekwaru JP et al. The importance of body weight for the dose response relationship of oral vitamin D supplementation "
                    "and serum 25-hydroxyvitamin D in healthy volunteers. PLoS One 2014;9(11):e111265.",
        "design": "observational, 22,214 visits from 17,614 adult volunteers, self-reported doses (not a trial)",
        "read": "full text and Tables 1-5 (PMC4220998)"},
    "heaney2003": {
        "pmid": "12499343",
        "citation": "Heaney RP et al. Human serum 25-hydroxycholecalciferol response to extended oral dosing with cholecalciferol. "
                    "Am J Clin Nutr 2003;77(1):204-10.",
        "design": "controlled dosing trial in 67 men, about 20 weeks in winter, baseline about 70 nmol/L",
        "read": "abstract only (the publisher's full text was not opened)"},
    "es2011": {
        "pmid": "21646368",
        "citation": "Holick MF et al. Evaluation, treatment, and prevention of vitamin D deficiency: an Endocrine Society clinical practice "
                    "guideline. J Clin Endocrinol Metab 2011;96(7):1911-30.",
        "design": "clinical practice guideline",
        "read": "full text read on 2026-10-10 per data/supplements/product_evidence.json (not re-opened for this change)"},
    "iom2011": {
        "pmid": "21118827",
        "citation": "Ross AC et al. The 2011 report on dietary reference intakes for calcium and vitamin D from the Institute of Medicine: "
                    "what clinicians need to know. J Clin Endocrinol Metab 2011;96(1):53-8.",
        "design": "dietary reference intake report (upper limit 4,000 IU/day for adults)",
        "read": "abstract and the NIH Office of Dietary Supplements table of upper limits"},
}


def _num(x) -> float | None:
    """A finite number, or None (bools, NaN, junk are None)."""
    if x is None or isinstance(x, bool):
        return None
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _fmt_iu(iu: float) -> str:
    return f"{int(math.floor(iu + 0.5)):,}"


def _round_iu(iu: float) -> int:
    """To the nearest 100 IU, halves upward (Python's round() would send 3,650 to 3,600)."""
    return int(math.floor(iu / ROUND_TO_IU + 0.5)) * ROUND_TO_IU


# ── body size ───────────────────────────────────────────────────────────────────────────────────────────────────────

def bmi_class(bmi: float) -> str:
    """Ekwaru 2014's class for a BMI: 18.5 is underweight, 25.0 normal, 30.0 overweight, above 30 obese."""
    if bmi <= UNDERWEIGHT_MAX_BMI:
        return UNDERWEIGHT
    if bmi <= NORMAL_MAX_BMI:
        return NORMAL
    if bmi <= OVERWEIGHT_MAX_BMI:
        return OVERWEIGHT
    return OBESE


def body_inputs(weight_kg=None, height_cm=None, reported_bmi=None) -> dict:
    """BMI from what the person supplied, and where it came from.

    Typed weight AND height win (they are what the operator entered for this run); a BMI reported in the bloodwork file is used
    only when they are not both given. A weight without a height (or the reverse) gives no BMI: Ekwaru 2014 found BMI, not
    absolute weight, the better predictor, and its dose curves are by BMI class.
    Returns {"bmi", "source", "note", "missing"}: `missing` says why there is no BMI, `note` records a disagreement."""
    w, h, rb = _num(weight_kg), _num(height_cm), _num(reported_bmi)
    out = {"bmi": None, "source": None, "note": None, "missing": None, "missing_code": None}
    typed_bmi = None
    if w is not None and h is not None:
        if not (PLAUSIBLE_WEIGHT_KG[0] <= w <= PLAUSIBLE_WEIGHT_KG[1] and PLAUSIBLE_HEIGHT_CM[0] <= h <= PLAUSIBLE_HEIGHT_CM[1]):
            out["missing"], out["missing_code"] = "the weight or height given is outside a plausible adult range", "implausible_body_size"
        else:
            typed_bmi = w / ((h / 100.0) ** 2)
    if rb is not None and not (PLAUSIBLE_BMI[0] <= rb <= PLAUSIBLE_BMI[1]):
        rb = None
    if typed_bmi is not None and not (PLAUSIBLE_BMI[0] <= typed_bmi <= PLAUSIBLE_BMI[1]):
        out["missing"], out["missing_code"] = "the weight and height given make an implausible BMI", "implausible_body_size"
        typed_bmi = None
    if typed_bmi is not None:
        out.update(bmi=round(typed_bmi, 1), source="--weight-kg and --height-cm")
        if rb is not None and abs(rb - typed_bmi) >= 1.0:
            out["note"] = (f"the bloodwork file reports BMI {rb:g}; the typed weight and height give {typed_bmi:.1f} and were used")
        return out
    if rb is not None:
        out.update(bmi=round(rb, 1), source="BMI reported in the bloodwork file", missing=None, missing_code=None)
        return out
    if out["missing"] is None:
        if (w is None) != (h is None):
            out["missing"] = ("only a " + ("weight" if w is not None else "height") + " was given; BMI needs both --weight-kg and --height-cm "
                              "(Ekwaru 2014's curves are by BMI class, and BMI predicted 25(OH)D better than weight)")
            out["missing_code"] = "weight_or_height_only"
        else:
            out["missing"] = ("neither --weight-kg with --height-cm nor a BMI in the bloodwork file was supplied")
            out["missing_code"] = "no_body_size"
    return out


# ── the dose-response curve ─────────────────────────────────────────────────────────────────────────────────────────

def curve(bmi_cls: str) -> list[tuple[float, float]]:
    """[(IU/day, mean 25(OH)D nmol/L)] for a BMI class, starting at the DERIVED zero-dose level."""
    table = _TABLE4[bmi_cls]
    zero = table[1000] - _RATE_0_TO_1000[bmi_cls]
    return [(0.0, zero)] + [(float(d), float(v)) for d, v in sorted(table.items())]


def level_at(bmi_cls: str, iu: float) -> float | None:
    """The class's mean 25(OH)D at a daily dose, linear between table points; None above the table's highest dose."""
    pts = curve(bmi_cls)
    if iu < 0 or iu > pts[-1][0]:
        return None
    for (d0, v0), (d1, v1) in zip(pts, pts[1:]):
        if d0 <= iu <= d1:
            return v0 + (v1 - v0) * (iu - d0) / (d1 - d0)
    return None


def dose_for_level(bmi_cls: str, level_nmol: float) -> float | None:
    """The daily dose at which the class curve reaches a level; None when the table never reaches it."""
    pts = curve(bmi_cls)
    if level_nmol < pts[0][1]:
        return 0.0
    for (d0, v0), (d1, v1) in zip(pts, pts[1:]):
        if v0 <= level_nmol <= v1:
            return d0 + (d1 - d0) * (level_nmol - v0) / (v1 - v0)
    return None


def heaney_dose(rise_nmol: float, current_iu: float = 0.0) -> float:
    """The total dose a straight 0.70 nmol/L per mcg/day line gives for a needed rise (the cross-check)."""
    return current_iu + rise_nmol / (HEANEY_NMOL_PER_MCG / IU_PER_MCG)


# ── the dose ────────────────────────────────────────────────────────────────────────────────────────────────────────

def _fixed(measured_ng_ml: float | None, reason: str, code: str, **extra) -> dict:
    """The result when no dose is computed. `code` names the reason without any value, so a run log can print it."""
    return {"computed": False, "reason": reason, "reason_code": code, "measured": {"value": measured_ng_ml, "unit": "ng/mL"},
            "target": {"value": TARGET_NG_ML, "unit": "ng/mL"}, "dose_iu_per_day": None, "capped": False,
            "clinician_directed": False, "upper_limit_iu_per_day": UPPER_LIMIT_IU, **extra}


def plan(measured_ng_ml: float, body: dict | None = None, current_iu: float | None = None, points: list | None = None) -> dict:
    """The vitamin D dose for a measured level, or the reason it cannot be computed (the caller then keeps its fixed range).

    `body` is `body_inputs(...)`. `current_iu` is the daily dose the person says they take now (None: none stated, and the
    calculation says it assumed none). `points` are dated results with stated doses for the personal estimate."""
    body = body or {}
    level = _num(measured_ng_ml)
    if level is None or level <= 0:
        return _fixed(None, "the measured 25(OH)D could not be read as a positive number", "level_unreadable")
    personal = personal_response(points, TARGET_NG_ML)
    bmi = _num(body.get("bmi"))
    if bmi is None:
        res = _fixed(level, body.get("missing") or "no BMI was supplied", body.get("missing_code") or "no_body_size")
        res["personal_response"] = personal
        return res
    cls = bmi_class(bmi)
    bmi_info = {"value": bmi, "class": cls, "source": body.get("source")}
    if cls == UNDERWEIGHT:
        res = _fixed(level, f"BMI {bmi:g} is 18.5 or below; Ekwaru 2014 reports no dose-response rate for the underweight group "
                            "(279 of its 22,214 visits)", "underweight", bmi=bmi_info)
        res["personal_response"] = personal
        return res
    rise_ng = TARGET_NG_ML - level
    if rise_ng <= 0:
        res = _fixed(level, "the measured level is already at or above the 30 ng/mL target", "at_or_above_target", bmi=bmi_info)
        res["personal_response"] = personal
        return res
    rise_nmol = rise_ng * NMOL_PER_NG
    stated = _num(current_iu)
    current = stated if stated is not None and stated >= 0 else 0.0
    cur_state = {"iu_per_day": current, "stated": stated is not None and stated >= 0}
    res = {"computed": True, "reason": None, "measured": {"value": level, "unit": "ng/mL", "nmol_per_l": round(level * NMOL_PER_NG, 1)},
           "target": {"value": TARGET_NG_ML, "unit": "ng/mL", "nmol_per_l": round(TARGET_NG_ML * NMOL_PER_NG, 1)},
           "needed_rise_ng_ml": round(rise_ng, 1), "needed_rise_nmol_l": round(rise_nmol, 1), "bmi": bmi_info, "current_dose": cur_state,
           "model": "ekwaru2014_bmi_class_curve_inverted", "upper_limit_iu_per_day": UPPER_LIMIT_IU, "personal_response": personal,
           "sources": [SOURCES["ekwaru2014"], SOURCES["heaney2003"], SOURCES["es2011"], SOURCES["iom2011"]],
           "rounding": f"nearest {ROUND_TO_IU} IU/day"}
    cross = heaney_dose(rise_nmol, current)
    res["corroboration"] = {"method": "heaney2003_linear_slope", "iu_per_day": _round_iu(cross),
                            "slope_nmol_l_per_mcg_day": HEANEY_NMOL_PER_MCG}
    if current >= UPPER_LIMIT_IU:
        res.update(raw_need_iu_per_day=None, beyond_curve=False, dose_iu_per_day=None, capped=False, clinician_directed=True,
                   clinician_reason=(f"you state {_fmt_iu(current)} IU/day, already at or above the {UPPER_LIMIT_IU:,} IU/day upper limit, and "
                                     "the level is still low"))
        return res
    at_current = level_at(cls, current)
    raw = None
    beyond = True
    if at_current is not None:
        raw = dose_for_level(cls, at_current + rise_nmol)
        beyond = raw is None
    res["raw_need_iu_per_day"] = None if raw is None else round(raw, 1)
    res["beyond_curve"] = beyond
    capped = beyond or raw > UPPER_LIMIT_IU
    res["capped"] = capped
    res["clinician_directed"] = capped
    res["dose_iu_per_day"] = UPPER_LIMIT_IU if capped else _round_iu(raw)
    return res


def dose_text(iu: int) -> str:
    """The card's dose string: IU and mcg, once a day."""
    return f"{iu:,} IU ({iu / IU_PER_MCG:g} mcg) daily"


def basis_text(p: dict) -> str:
    """The `dose_basis` sentence for a computed plan: the source, the inputs, the target, the cross-check and the cap."""
    m, t, b, cur = p["measured"], p["target"], p["bmi"], p["current_dose"]
    if p.get("dose_iu_per_day") is None:
        return (f"No dose is computed: {p['clinician_reason']}. Measured 25(OH)D {m['value']:g} ng/mL against the {t['value']:g} ng/mL "
                f"sufficiency level (Endocrine Society 2011, PMID {SOURCES['es2011']['pmid']}); the {UPPER_LIMIT_IU:,} IU/day upper limit "
                f"is IOM 2011 (PMID {SOURCES['iom2011']['pmid']}). A clinician directs any further repletion.")
    cur_txt = (f"your stated current dose of {_fmt_iu(cur['iu_per_day'])} IU/day" if cur["stated"]
               else "an assumed current dose of zero (state yours with d3_dose_iu_per_day in the bloodwork file)")
    return (f"Computed from your measured 25(OH)D of {m['value']:g} ng/mL ({m['nmol_per_l']:g} nmol/L) and BMI {b['value']:g} "
            f"({b['class']}; from {b['source']}): the daily dose at which the BMI-specific dose-response curve of Ekwaru 2014 "
            f"(PMID {SOURCES['ekwaru2014']['pmid']}; {SOURCES['ekwaru2014']['design']}) rises by the {p['needed_rise_ng_ml']:g} ng/mL "
            f"still needed to reach {t['value']:g} ng/mL, the sufficiency level in the Endocrine Society 2011 guideline "
            f"(PMID {SOURCES['es2011']['pmid']}; the Institute of Medicine's 20 ng/mL is the level that meets the needs of at least 97.5% of people), "
            f"starting from {cur_txt}; rounded to {ROUND_TO_IU} IU. "
            f"Cross-check: the straight-line response of Heaney 2003 (PMID {SOURCES['heaney2003']['pmid']}; {SOURCES['heaney2003']['design']}; "
            f"{SOURCES['heaney2003']['read']}) gives about {_fmt_iu(p['corroboration']['iu_per_day'])} IU/day. "
            f"A self-started dose is capped at the {UPPER_LIMIT_IU:,} IU/day adult upper limit (IOM 2011, PMID {SOURCES['iom2011']['pmid']}; "
            "food and every other vitamin D source count toward it). Ekwaru's authors note that other studies, in people starting low, found rises of "
            "20-25 nmol/L per 1,000 IU against about 12 in their own data, so this dose may overshoot: re-measure after about 3 months.")


def short_basis_text(p: dict) -> str:
    """A one-line dose basis for the compact report table."""
    if not p.get("computed"):
        return f"fixed range, not computed ({p.get('reason_code')}); see the full dashboard"
    if p.get("dose_iu_per_day") is None:
        return "clinician-directed: stated dose already at the upper limit"
    b, cur = p["bmi"], p["current_dose"]
    return (f"computed from your 25(OH)D of {p['measured']['value']:g} ng/mL and {b['class']} BMI toward {p['target']['value']:g} ng/mL "
            f"(Ekwaru 2014, PMID {SOURCES['ekwaru2014']['pmid']}; Heaney 2003 cross-check); "
            + ("capped at the 4,000 IU/day upper limit, the rest clinician-directed" if p["capped"] else "within the 4,000 IU/day upper limit")
            + ("" if cur["stated"] else "; assumes no current vitamin D"))


def fixed_basis_text(reason: str) -> str:
    """The `dose_basis` sentence when the dose is NOT computed: the fixed range and why."""
    return (f"Fixed Endocrine Society 2011 maintenance range (1,500-2,000 IU/day; PMID {SOURCES['es2011']['pmid']}), NOT computed from your "
            f"level: {reason}. With a BMI (--weight-kg and --height-cm, or BMI in the bloodwork file) the dose is computed from your measured "
            "25(OH)D instead.")


def summary_lines(p: dict) -> list[str]:
    """Short human lines for a computed plan (the dashboard and the classic page print these)."""
    if not p.get("computed"):
        out = [f"Dose not computed: {p.get('reason')}."]
        pr = p.get("personal_response")
        if pr and pr.get("text"):
            out.append(pr["text"])
        return out
    m, b, cur = p["measured"], p["bmi"], p["current_dose"]
    lines = [f"Measured {m['value']:g} ng/mL; target {p['target']['value']:g} ng/mL; still needed +{p['needed_rise_ng_ml']:g} ng/mL "
             f"({p['needed_rise_nmol_l']:g} nmol/L).",
             f"BMI {b['value']:g} ({b['class']}), from {b['source']}.",
             "Current vitamin D dose: " + (f"{_fmt_iu(cur['iu_per_day'])} IU/day (stated)." if cur["stated"] else "assumed zero (none stated).")]
    raw = p.get("raw_need_iu_per_day")
    if p.get("clinician_directed") and p.get("dose_iu_per_day") is None:
        lines.append("Result: " + p["clinician_reason"] + "; any further vitamin D is clinician-directed repletion.")
    elif p.get("capped"):
        need = "more than the curve reaches (15,000 IU/day)" if raw is None else f"about {_fmt_iu(raw)} IU/day"
        lines.append(f"Computed need: {need}, above the {UPPER_LIMIT_IU:,} IU/day upper limit. Shown dose: {UPPER_LIMIT_IU:,} IU/day; "
                     "the rest is clinician-directed repletion.")
    else:
        lines.append(f"Computed dose: {_fmt_iu(p['dose_iu_per_day'])} IU/day (raw {raw:g}, rounded to {ROUND_TO_IU} IU).")
    lines.append(f"Cross-check (Heaney 2003 straight line): about {_fmt_iu(p['corroboration']['iu_per_day'])} IU/day.")
    pr = p.get("personal_response")
    if pr and pr.get("text"):
        lines.append(pr["text"])
    return lines


# ── personal response (N-of-1) ──────────────────────────────────────────────────────────────────────────────────────

def _iso(d) -> date | None:
    try:
        return date.fromisoformat(str(d)[:10])
    except ValueError:
        return None


def personal_response(points: list | None, target_ng_ml: float = TARGET_NG_ML) -> dict:
    """The person's own rise in 25(OH)D per 100 IU/day, from dated results that each state a dose.

    Each point is {"date", "value" (ng/mL), "dose_iu_per_day"}. A point without a real date, a number, or a stated dose is not
    used (a missing dose is never filled in as zero). A straight line (least squares) through (dose, level) gives the slope, and
    with three or more points a 95% interval. This is an ESTIMATE FROM n POINTS: it assumes each result was drawn on a steady
    dose long enough to reach steady state (the file does not record how long), and levels also move with season and sun."""
    clean = []
    for p in points or []:
        d, v, dose = _iso((p or {}).get("date")), _num((p or {}).get("value")), _num((p or {}).get("dose_iu_per_day"))
        if d is None or v is None or dose is None or v <= 0 or dose < 0:
            continue
        clean.append((d, v, dose))
    clean.sort()
    n = len(clean)
    out = {"status": "not_estimable", "n_points": n, "points": [{"date": d.isoformat(), "value": v, "dose_iu_per_day": dose} for d, v, dose in clean],
           "label": f"Personal estimate from {n} dated 25(OH)D result(s) with a stated dose; not a trial result", "text": ""}
    if n < 2:
        out["reason"] = "needs at least two dated 25(OH)D results that each state a vitamin D dose in IU/day"
        out["text"] = "" if n == 0 else f"Personal response: {out['reason']} (found {n})."
        return out
    if len({dose for _, _, dose in clean}) < 2:
        out["reason"] = "every stated dose is the same, so no dose-response can be fitted"
        out["text"] = f"Personal response: {out['reason']}."
        return out
    xs = [dose / 100.0 for _, _, dose in clean]
    ys = [v for _, v, _ in clean]
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    intercept = my - slope * mx
    out.update(slope_ng_ml_per_100_iu=round(slope, 3), level_at_zero_dose_ng_ml=round(intercept, 1), ci95_ng_ml_per_100_iu=None,
               trial_slope_ng_ml_per_100_iu=round(HEANEY_NMOL_PER_MCG * (100.0 / IU_PER_MCG) / NMOL_PER_NG, 3))
    if n >= 3:
        try:
            from scipy.stats import t as _t
            sse = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
            se = math.sqrt(sse / (n - 2) / sxx)
            half = float(_t.ppf(0.975, n - 2)) * se
            out["ci95_ng_ml_per_100_iu"] = [round(slope - half, 3), round(slope + half, 3)]
        except ImportError:
            pass
    head = f"Your own response, an estimate from {n} points (not a trial result)"
    if slope <= 0:
        out["status"] = "no_rise"
        out["reason"] = "the level did not rise with dose across these points"
        out["text"] = (f"{head}: the level did not rise with dose ({slope:+.2f} ng/mL per 100 IU/day), so it is not used. Timing of the draws, "
                       "missed doses or a change of season could explain it; ask a clinician to look at the pattern.")
        return out
    if intercept <= 0:
        out["status"] = "implausible_fit"
        out["reason"] = "the fitted level without supplement is below zero"
        out["text"] = (f"{head}: the line through your points puts the unsupplemented level below zero, so it does not describe a real "
                       "response and is not used.")
        return out
    need = (target_ng_ml - intercept) / slope * 100.0
    lo, hi = min(d for _, _, d in clean), max(d for _, _, d in clean)
    out.update(status="estimated", dose_for_target_iu_per_day=max(0, _round_iu(need)),
               extrapolated=not (lo <= need <= hi))
    ci = out["ci95_ng_ml_per_100_iu"]
    ci_txt = f" (95% interval {ci[0]:.2f} to {ci[1]:.2f})" if ci else " (two points fit a line exactly, so no interval can be given)"
    out["text"] = (f"{head}: +{slope:.2f} ng/mL per 100 IU/day{ci_txt}, against {out['trial_slope_ng_ml_per_100_iu']:.2f} in Heaney 2003. At that "
                   f"rate {target_ng_ml:g} ng/mL needs about {_fmt_iu(need)} IU/day"
                   + (", beyond the doses in your points" if out["extrapolated"] else ", inside the doses in your points")
                   + ". It assumes each result was drawn on a steady dose for weeks; levels also move with season and sun.")
    return out
