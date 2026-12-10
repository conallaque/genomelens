# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Blood-Work Analysis (comprehensive)
===================================

Two independent layers over a user-supplied lab panel (JSON):

  A. COMPREHENSIVE CLINICAL PANEL (``analyze_clinical_bloodwork`` → the
     ``clinical`` key). Every biomarker is classified against BOTH standard
     clinical reference ranges and tighter functional/optimal ranges, grouped
     into body-system panels (lipids, glycemic, inflammation, liver, kidney,
     thyroid, iron, CBC, electrolytes, hormones, vitamins, blood pressure),
     with ~12 calculated markers (non-HDL, TG:HDL, ApoB:ApoA1, remnant
     cholesterol, HOMA-IR, eGFR, transferrin saturation, NLR, MAP, FIB-4,
     BUN:creatinine, free-T estimate), genotype-aware interpretation (the
     user's own variants — HFE, APOE, TCF7L2, MTHFR, GC/CYP2R1, FUT2, ABCG2,
     UGT1A1, LPA — contextualize flagged results), and per-system + overall
     health scores. Runs whenever labs are supplied; no PheWAS needed.

  B. GENETIC-PREDICTION COMPARISON (the original ``rows`` layer). Compares each
     lab value against its PheWAS-derived polygenic prediction:

Compares user-supplied lab panel results (JSON) against the PheWAS-derived
genetic predictions and identifies:
  • Confirmed — predicted value matches measured value within ±0.5 trait SD
  • Partial   — within 0.5–1.0 SD of prediction
  • Diverged  — measured value differs from prediction by >1.0 SD; the
                divergence direction tells us whether the genotype is being
                amplified (lifestyle aligned with genetic risk) or buffered
                (lifestyle/environment opposing genetic prediction)

JSON format expected (case-insensitive keys, synonyms supported):

    {
      "ldl": 142,              "hdl": 48,           "triglycerides": 180,
      "lp_a": 35,              "fasting_glucose": 96, "hba1c": 5.7,
      "crp": 2.4,              "ferritin": 180,      "iron": null,
      "vitamin_d": 22,         "vitamin_b12": 410,   "folate": 14,
      "testosterone": 480,     "shbg": 32,           "igf1": 175,
      "tsh": 1.8,              "alt": 28,            "creatinine": 1.0,
      "uric_acid": 6.2,        "hemoglobin": 14.8,   "mcv": 89,
      "platelets": 235,        "wbc": 6.1,           "systolic_bp": 128,
      "diastolic_bp": 82,      "heart_rate": 64
    }

Values may be null or missing for any biomarker; only present numeric values
are scored. Units default to the PheWAS catalog (mg/dL, ng/mL, ng/dL, mIU/L —
standard US clinical reports), which is a DEFAULT and no longer an unchecked
assumption: a file may declare SI units and they are converted.

    {"vitamin_d": 49.2, "ldl": 3.8, "unit_system": "si"}
    {"vitamin_d": 49.2, "ldl": 147, "units": {"vitamin_d": "nmol/L"}}

Declaring matters most where the ranges overlap. 25-OH vitamin D of 49 nmol/L
is insufficiency; read as ng/mL it is "optimal", and since 49 ng/mL is itself a
plausible value no bounds check can tell the two apart. Undeclared files keep
the US reading so nothing already written for this module changes meaning.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import TYPE_CHECKING

# The biomarker reference table and the derived-marker computation live in `core/biomarkers.py` (so `core` lab modules
# can read them); re-imported here, the same objects.
from core.biomarkers import (
    _ALIAS_TO_ID,
    _BIOMARKERS,
    _BM_BY_ID,
    _DERIVED_BMS,  # noqa: F401  (re-exported: the derived-marker table moved to core with its registration)
    _normalize_key,
    _ranges_for,
    classify_clinical,
    compute_derived_markers,
)
from wellness import lab_units as _lab_units

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from wellness.contracts import BloodworkResult

logger = logging.getLogger(__name__)

# Map of free-form JSON keys → exact PheWAS trait name.
# All variant spellings (case, dashes, common abbreviations) collapse here.
_LAB_TO_PHEWAS: dict[str, str] = {
    # Lipids
    "ldl":                "LDL cholesterol",
    "ldl_c":              "LDL cholesterol",
    "ldl_cholesterol":    "LDL cholesterol",
    "hdl":                "HDL cholesterol",
    "hdl_c":              "HDL cholesterol",
    "hdl_cholesterol":    "HDL cholesterol",
    "triglycerides":      "Triglycerides",
    "tg":                 "Triglycerides",
    "lp_a":               "Lipoprotein(a)",
    "lipoprotein_a":      "Lipoprotein(a)",
    "lpa":                "Lipoprotein(a)",
    # Glucose
    "fasting_glucose":    "Fasting glucose",
    "glucose":            "Fasting glucose",
    "fpg":                "Fasting glucose",
    "hba1c":              "HbA1c (predicted)",
    "a1c":                "HbA1c (predicted)",
    "homa_ir":            "HOMA-IR (insulin resistance)",
    # Anthropometric
    "bmi":                "Body Mass Index (BMI)",
    "height":             "Height",
    "height_cm":          "Height",
    "whr":                "Waist-Hip Ratio (BMI-adjusted)",
    # Cardio
    "systolic_bp":        "Systolic Blood Pressure",
    "sbp":                "Systolic Blood Pressure",
    "diastolic_bp":       "Diastolic Blood Pressure",
    "dbp":                "Diastolic Blood Pressure",
    "heart_rate":         "Resting Heart Rate",
    "resting_hr":         "Resting Heart Rate",
    "rhr":                "Resting Heart Rate",
    # Hematology
    "hemoglobin":         "Hemoglobin",
    "hgb":                "Hemoglobin",
    "hb":                 "Hemoglobin",
    "mcv":                "Mean Corpuscular Volume",
    "platelets":          "Platelets",
    "plt":                "Platelets",
    "wbc":                "White Blood Cell Count",
    "white_blood_cells":  "White Blood Cell Count",
    # Inflammation
    "crp":                "C-Reactive Protein",
    "hs_crp":             "C-Reactive Protein",
    # Metabolic / liver / kidney
    "uric_acid":          "Uric acid / urate",
    "urate":              "Uric acid / urate",
    "creatinine":         "Serum creatinine / eGFR",
    "alt":                "ALT (liver function)",
    "sgpt":               "ALT (liver function)",
    # Thyroid
    "tsh":                "TSH",
    # Vitamins / minerals
    "vitamin_d":          "25-OH Vitamin D",
    "25_oh_d":            "25-OH Vitamin D",
    "25ohd":              "25-OH Vitamin D",
    "vitamin_b12":        "Serum vitamin B12",
    "b12":                "Serum vitamin B12",
    "folate":             "Folate",
    "ferritin":           "Iron / ferritin",
    "iron":               "Iron / ferritin",
    "iron_ferritin":      "Iron / ferritin",
    # Hormones
    "testosterone":       "Testosterone (men)",
    "total_testosterone": "Testosterone (men)",
    "estradiol":          "Estradiol (women)",
    "e2":                 "Estradiol (women)",
    "shbg":               "SHBG",
    "igf1":               "IGF-1",
    "igf_1":              "IGF-1",
    "cortisol":           "Cortisol (proxy)",
}




# ── unit handling ────────────────────────────────────────────────────────────
# This module's reference ranges are US clinical units (mg/dL, ng/mL, ...) and
# for a long time that was an ASSUMPTION stated in the docstring and never
# checked. Most of the world reports SI units, and the failure is silent rather
# than loud: 25-OH vitamin D of 49 nmol/L is insufficiency, but read as ng/mL it
# is "optimal", so the single most actionable line in a panel disappears without
# a warning. A bounds check cannot rescue that one - 49 is a perfectly plausible
# ng/mL value, so the ranges overlap and no threshold separates them.
#
# The only reliable fix is to let the file SAY what it is. Declared units are
# converted deterministically and the conversion is recorded, so a reader can
# see it happened. Undeclared input keeps the old behavior, because changing
# the default would silently reinterpret every file already written for it.
_SI_TO_US: dict[str, tuple[str, float]] = {
    # marker: (SI unit, multiply SI value by this to get the US unit)
    "vitamin_d":         ("nmol/l", 1.0 / 2.496),   # nmol/L -> ng/mL
    "fasting_glucose":   ("mmol/l", 18.016),        # mmol/L -> mg/dL
    "glucose":           ("mmol/l", 18.016),
    "total_cholesterol": ("mmol/l", 38.67),
    "ldl":               ("mmol/l", 38.67),
    "hdl":               ("mmol/l", 38.67),
    "triglycerides":     ("mmol/l", 88.57),
    "creatinine":        ("umol/l", 1.0 / 88.4),    # umol/L -> mg/dL
    "uric_acid":         ("umol/l", 1.0 / 59.48),
    "vitamin_b12":       ("pmol/l", 1.0 / 0.7378),  # pmol/L -> pg/mL
    "testosterone":      ("nmol/l", 28.84),         # nmol/L -> ng/dL
    "iron":              ("umol/l", 5.587),
}


def convert_units(values: dict[str, float], declared: dict[str, str], report: dict | None = None
                  ) -> tuple[dict[str, float], list[str]]:
    """Apply declared units. Returns (values, notes describing conversions).

    Every marker in the biomarker catalog (`wellness.lab_units.MARKERS`) takes every unit that table knows for it, and
    a declared unit it does not know REMOVES the value rather than leaving it to be read in the default unit; `report`,
    if given, collects both (`conversions`, `problems`). A name outside the catalog converts only its one SI unit in
    `_SI_TO_US`, as before."""
    out = dict(values)
    notes: list[str] = []
    for raw_key, unit in (declared or {}).items():
        key = _normalize_key(raw_key)
        if key not in out:
            continue
        if key in _lab_units.MARKERS:
            decision = _lab_units.decide(key, out[key], unit)
            if decision is None:
                continue
            if decision.value is None:
                out.pop(key)
                if report is not None:
                    report.setdefault("problems", []).append(decision.as_problem())
            elif decision.converted:
                out[key] = decision.value
                notes.append(f"{key}: {decision.reported_value} {unit} -> {decision.value} (US units)")
                if report is not None:
                    report.setdefault("conversions", []).append(decision.as_conversion())
            continue
        spec = _SI_TO_US.get(key)
        u = str(unit).strip().lower().replace("µ", "u")
        if not spec or u != spec[0]:
            continue
        before = out[key]
        out[key] = round(before * spec[1], 3)
        notes.append(f"{key}: {before} {unit} -> {out[key]} (US units)")
    return out, notes


#: keys in a bloodwork file that are context for a calculation, not laboratory results. They are never read as labs (a name such as
#: "vitamin_d_iu_per_day" would otherwise be matched to the 25(OH)D marker), and they are read separately by `_dosing_context`.
_CONTEXT_KEYS = frozenset({"d3_dose_iu_per_day"})

def _labs_from_mapping(raw: dict, declared: dict | None = None, system: str = "", announce: bool = False,
                       report: dict | None = None) -> dict[str, float]:
    """The numeric labs in one mapping (a flat file, or one dated entry), named by biomarker id and in US units.

    Report-style names are renamed to their biomarker id, declared units (`units`, `unit_system`) are converted, and keys that are
    context rather than labs are dropped. `announce` prints what was renamed or converted (the flat-file loader does; a history entry
    stays quiet)."""
    declared = dict(declared or {})
    cleaned: dict[str, float] = {}
    for k, v in raw.items():
        # A KEY THAT STARTS WITH AN UNDERSCORE IS ABOUT THE FILE, NOT A LAB (E-951): `_synthetic_test_inputs`, `_user_supplied_inputs` and `_synthetic` declare where the values came from
        # (`wellness.bloodwork_ingest.declared_origins`), and any other such key changed nothing and is named in the run (`unread_keys`). `true` would otherwise be read as the number 1, a lab.
        if v is None or k in ("units", "unit_system", "date", "Date") or str(k).startswith("_"):
            continue
        try:
            cleaned[_normalize_key(k)] = float(v)
        except (TypeError, ValueError):
            continue
    cleaned = {k: v for k, v in cleaned.items() if k not in _CONTEXT_KEYS}
    cleaned, declared, name_notes = _canonical_lab_keys(cleaned, declared)
    if announce:
        for n in name_notes:
            print(f"  bloodwork lab name — {n}")
    if system in ("si", "metric"):
        # an SI report's unit for each marker; a marker SI reports give either of two ways must be named under "units"
        declared = ({k: _SI_TO_US[k][0] for k in cleaned if k in _SI_TO_US}
                    | {k: _lab_units.SI_UNIT[k] for k in cleaned if k in _lab_units.SI_UNIT}
                    | {k: _lab_units.SI_UNSTATED for k in cleaned if k in _lab_units.SI_AMBIGUOUS} | dict(declared))
    rep: dict = report if report is not None else {}
    cleaned, notes = convert_units(cleaned, declared, report=rep)
    if notes and announce:
        cleaned["_unit_conversions"] = float(len(notes))
        for n in notes:
            print(f"  bloodwork unit conversion — {n}")
    if announce:
        for prob in rep.get("problems", []):
            print(f"  bloodwork unit not recognized — {prob['id']}: {prob['value']:g} {prob['unit']}; the value is not used")
    return cleaned


def _latest_history_entry(history: list) -> dict | None:
    """The entry `_parse_series` makes the current panel: the last after a stable sort on the date label."""
    rows = [(str(e.get("date") or e.get("Date") or f"T{i + 1}"), e) for i, e in enumerate(history) if isinstance(e, dict)]
    return sorted(rows, key=lambda x: x[0])[-1][1] if rows else None


def load_bloodwork(path: str, report: dict | None = None) -> dict[str, float]:
    """Read and normalize a bloodwork JSON file. Drops null/non-numeric values.

    Two optional keys control units:
      "units": {"vitamin_d": "nmol/L", "ldl": "mmol/L"}   per-marker, or
      "unit_system": "si"                                  all convertible markers
    Anything undeclared is read as US clinical units, as before.

    A file with a "history" list of dated entries gives its LATEST entry (over any top-level values) as the current panel, the same
    rule `compare_bloodwork` applies when it is handed the path; before 2026-10-11 such a file gave only its top-level numbers.
    """
    p = Path(path).expanduser()
    if not p.exists():
        raise FileNotFoundError(f"Bloodwork file not found: {p}")
    raw = json.loads(p.read_text())
    if not isinstance(raw, dict):
        raise ValueError("Bloodwork JSON must be an object at the top level.")
    declared = raw.get("units") if isinstance(raw.get("units"), dict) else {}
    system = str(raw.get("unit_system", "")).strip().lower()
    history = raw.get("history")
    if isinstance(history, list) and history:
        scalars = {k: v for k, v in raw.items() if k != "history" and not isinstance(v, (list, dict))}
        series = _parse_series(history, scalars, declared, system)
        if series:
            latest = _latest_history_entry(history)
            if report is not None and latest is not None:
                _labs_from_mapping({**scalars, **latest}, declared, system, report=report)
            return series[-1][1]
    return _labs_from_mapping(raw, declared, system, announce=True, report=report)


def _classify(delta_sd: float) -> tuple[str, str]:
    """
    Return (label, html_class) for a difference expressed in trait SDs.

    Thresholds are calibrated for *common-variant polygenic predictions*, which
    typically explain only 5–20% of biomarker variance. The vast majority of
    measured variance is environmental (diet, training, sleep, medication,
    chance). We therefore use generous tolerances:

      |Δ| ≤ 0.75 SD  → Confirmed (well within the predictable range)
      |Δ| ≤ 1.5  SD  → Partial   (small lifestyle / environmental contribution)
      |Δ| >  1.5 SD  → Diverged  (large non-genetic driver dominating)

    Earlier 0.5 / 1.0 thresholds flagged most users as "diverged" simply because
    PRS variance explained is low; that is misleading, not informative.
    """
    a = abs(delta_sd)
    if a <= 0.75:
        return "Confirmed", "bw-confirmed"
    if a <= 1.5:
        return "Partial", "bw-partial"
    return "Diverged", "bw-diverged"


# Markers tracked over time in the longitudinal view: (key, label, unit,
# good_direction). "bioage"/"overall" are computed, not raw labs.
_TRAJECTORY_TRACKED = [
    ("bioage", "Biological Age", "yr", "down"),
    ("overall", "Health Score", "/100", "up"),
    ("prevent", "10-yr ASCVD", "%", "down"),
    ("ldl", "LDL", "mg/dL", "down"),
    ("hdl", "HDL", "mg/dL", "up"),
    ("triglycerides", "Triglycerides", "mg/dL", "down"),
    ("fasting_glucose", "Glucose", "mg/dL", "down"),
    ("hba1c", "HbA1c", "%", "down"),
    ("crp", "hs-CRP", "mg/L", "down"),
    ("systolic_bp", "Systolic BP", "mmHg", "down"),
    ("alt", "ALT", "U/L", "down"),
    ("ferritin", "Ferritin", "ng/mL", "down"),
    ("vitamin_d", "25(OH)D", "ng/mL", "up"),
]


def _parse_series(history: list, scalars: dict, declared: dict | None = None, system: str = "") -> list:
    """Normalize a list of timepoint dicts → sorted [(date, cleaned_labs)].

    Each entry is cleaned the way a flat file is (canonical names, declared units converted); the history path used to skip that, so a
    file declaring nmol/L for 25(OH)D was read as ng/mL here."""
    out = []
    for i, entry in enumerate(history):
        if not isinstance(entry, dict):
            continue
        date = entry.get("date") or entry.get("Date") or f"T{i + 1}"
        out.append((str(date), _labs_from_mapping({**scalars, **entry}, declared, system)))
    out.sort(key=lambda x: x[0])
    return out


def _build_trajectory(series: list, snps_df, meta: dict) -> dict | None:
    """Compute per-timepoint clinical score, biological age and tracked markers,
    then assemble the metric trajectories."""
    if len(series) < 2:
        return None
    points = []
    for date, labs in series:
        tp_meta = dict(meta)
        if "age" in labs:
            tp_meta["age"] = labs["age"]
        cl = analyze_clinical_bloodwork(labs, snps_df=None, meta=tp_meta)
        adv = cl.get("advanced") or {}
        bio = adv.get("biological_age")
        prevent = next((i["value"] for i in adv.get("indices", [])
                        if i["id"] == "prevent_ascvd"), None)
        rec = {"date": date, "overall": cl.get("overall_score"),
               "bioage": bio["phenoage"] if bio else None, "prevent": prevent}
        for k in ("ldl", "hdl", "triglycerides", "fasting_glucose", "hba1c",
                  "crp", "systolic_bp", "alt", "ferritin", "vitamin_d"):
            rec[k] = labs.get(k)
        points.append(rec)

    metrics = []
    for key, label, unit, good in _TRAJECTORY_TRACKED:
        vals = [(p["date"], p.get(key)) for p in points if p.get(key) is not None]
        if len(vals) >= 2:
            first, last = vals[0][1], vals[-1][1]
            delta = last - first
            improving = (delta < 0 and good == "down") or (delta > 0 and good == "up") or delta == 0
            metrics.append({
                "key": key, "label": label, "unit": unit, "good": good,
                "series": vals, "first": round(first, 1), "last": round(last, 1),
                "delta": round(delta, 1), "improving": improving,
            })
    return {"n_timepoints": len(points), "dates": [p["date"] for p in points],
            "metrics": metrics}


_VITD_NOT = ("1_25", "dihydroxy", "calcitriol", "binding", "d2", "d3", "ergocalciferol", "cholecalciferol")
_B12_NOT = ("holo", "transcobalamin", "binding", "unsaturated", "ubbc")
_LAB_NAME_RULES = (
    # (canonical id, tokens that must appear in the normalized name, tokens that must NOT). A fraction (D2, D3) or a different assay
    # (1,25-dihydroxy D, holotranscobalamin, B12 binding capacity) is not the marker; "total" overrides the D2/D3 exclusion only.
    ("vitamin_d", ("vitamin_d",), _VITD_NOT),
    ("vitamin_d", ("25_oh",), _VITD_NOT),
    ("vitamin_d", ("25_hydroxy",), _VITD_NOT),
    ("vitamin_d", ("25ohd",), _VITD_NOT),
    ("ferritin", ("ferritin",), ()),
    ("folate", ("folate",), ("rbc", "red_cell")),
    ("folate", ("folic",), ("rbc", "red_cell")),
    ("vitamin_b12", ("b12",), _B12_NOT),
    ("vitamin_b12", ("cobalamin",), _B12_NOT),
)
_TOTAL_OVERRIDES = frozenset({"d2", "d3", "ergocalciferol", "cholecalciferol"})


def _norm_lab_name(name: str) -> str:
    import re as _re
    return _re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")


def _lab_id_from_name(name: str) -> str | None:
    """A lab written the way a lab report writes it ("Vitamin D, 25-OH (ng/mL)", "Ferritin, Serum") finds its biomarker: the name is normalized, an exact alias wins, then a small set of
    token rules covers the vitamins the supplement checks depend on. A name no rule matches stays unrecognized and is listed, never guessed."""
    n = _norm_lab_name(name)
    if n in _ALIAS_TO_ID:
        return _ALIAS_TO_ID[n]
    total = "total" in n
    for cid, must, mustnot in _LAB_NAME_RULES:
        if all(t in n for t in must) and not any(t in n for t in mustnot if not (total and t in _TOTAL_OVERRIDES)):
            return cid if any(b["id"] == cid for b in _BIOMARKERS) else None
    return None


def _canonical_lab_keys(cleaned: dict, declared: dict) -> tuple[dict, dict, list[str]]:
    """Rename report-style lab names to their biomarker id at load time, so every consumer (clinical ranges, unit conversion, the
    supplement checks) sees the same key. An exact alias always wins; between two report-style names for one marker the one saying
    "total" wins, otherwise the first; the loser keeps its own name (and so is listed as unrecognized), never silently overwritten.
    A unit written in the name ("(nmol/L)") is honored when no unit was declared for that marker."""
    decl = {_normalize_key(k): v for k, v in (declared or {}).items()}
    out = {k: v for k, v in cleaned.items() if k.startswith("_") or k in _ALIAS_TO_ID or _lab_id_from_name(k) is None}
    taken: dict[str, str] = {}
    notes: list[str] = []
    for k, v in cleaned.items():
        if k in out:
            continue
        cid = _lab_id_from_name(k)
        if cid in out or any(_ALIAS_TO_ID.get(a) == cid for a in out if not a.startswith("_")):
            notes.append(f"'{k}' not used: {cid} is already supplied under its own name")
            out[k] = v
            continue
        prev = taken.get(cid)
        if prev is not None:
            if "total" in _norm_lab_name(k) and "total" not in _norm_lab_name(prev):
                notes.append(f"'{prev}' not used: '{k}' is the total {cid}")
                out[prev] = out.pop(cid)
                decl.pop(cid, None)
            else:
                notes.append(f"'{k}' not used: '{prev}' already supplies {cid}")
                out[k] = v
                continue
        out[cid] = v
        taken[cid] = k
        if k in decl:
            decl[cid] = decl.pop(k)
        elif cid in _SI_TO_US and _SI_TO_US[cid][0].replace("/", "_") in _norm_lab_name(k).replace("µ", "u"):
            decl[cid] = _SI_TO_US[cid][0]
        elif cid in _lab_units.MARKERS:
            # "Folate (nmol/L)": a non-default unit written in the name is honored for every catalog marker
            named = "_" + _norm_lab_name(k) + "_"
            for u in _lab_units.convertible_units(cid):
                if "_" + _norm_lab_name(u) + "_" in named:
                    decl[cid] = u
                    break
    return out, decl, notes


def _finite_dose(v) -> float | None:
    """A stated daily dose in IU: a finite number of zero or more, else None (a missing dose is never filled in as zero)."""
    if v is None or isinstance(v, bool):
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if x == x and x not in (float("inf"), float("-inf")) and x >= 0 else None


def _own_dose(entry: dict) -> float | None:
    for k, v in entry.items():
        if _normalize_key(str(k)) in _CONTEXT_KEYS:
            return _finite_dose(v)
    return None


def _dosing_context(raw, labs: dict) -> dict:
    """The inputs the supplement dosing reads that are not themselves lab results.

    `vitamin_d`: the dated 25(OH)D results that each STATE a dose (`d3_dose_iu_per_day` inside the same history entry; the entry's own
    values only, never inherited from the top level, so a missing dose is never defaulted), and the dose in effect now (the latest
    entry's own dose, else the top-level value). Declared units are applied to each result. `reported_bmi` is a `bmi` value in the
    labs, if there is one."""
    ctx: dict = {"vitamin_d": {"points": [], "current_dose_iu_per_day": None, "n_history_entries": 0, "n_results_without_dose": 0},
                 "reported_bmi": labs.get("bmi") if isinstance(labs, dict) else None}
    if isinstance(raw, list):
        history, top = raw, {}
    elif isinstance(raw, dict):
        history, top = (raw.get("history") if isinstance(raw.get("history"), list) else []), raw
    else:
        return ctx
    declared = top.get("units") if isinstance(top.get("units"), dict) else {}
    system = str(top.get("unit_system", "")).strip().lower()
    vd = ctx["vitamin_d"]
    entries = sorted(((str(e.get("date") or e.get("Date") or f"T{i + 1}"), e) for i, e in enumerate(history) if isinstance(e, dict)),
                     key=lambda x: x[0])
    vd["n_history_entries"] = len(entries)
    for date, entry in entries:
        level = _labs_from_mapping(entry, declared, system).get("vitamin_d")
        dose = _own_dose(entry)
        if level is None:
            continue
        if dose is None:
            vd["n_results_without_dose"] += 1
            continue
        vd["points"].append({"date": date, "value": level, "dose_iu_per_day": dose})
    latest_own = _own_dose(entries[-1][1]) if entries else None
    vd["current_dose_iu_per_day"] = latest_own if latest_own is not None else _own_dose(top)
    return ctx


def _is_fhir(path) -> bool:
    """True when the JSON file at `path` is a FHIR document, which the ingest boundary reads and the flat loader cannot."""
    from wellness.bloodwork_ingest import _fhir_resources
    try:
        return _fhir_resources(Path(path).expanduser().read_text(encoding="utf-8-sig")) is not None
    except (OSError, UnicodeDecodeError):
        return False


def _declared_synthetic_labs(raw: dict, labs: dict, meta: dict) -> None:
    """The raw-JSON door's reading of a file's synthetic declarations (E-951): the markers the file declares synthetic leave `labs` and go to `meta["synthetic_labs"]`.

    THE SAME READER AS THE INGEST (`wellness.bloodwork_ingest.declared_origins`), so a file means the same through either door: `_synthetic_test_inputs` as a list, or as `true` (every marker),
    and a `_synthetic` sentence the PDF path's classifier reads as a declaration."""
    from core.bloodwork_ingest import declared_origins
    moved = {}
    for cid in declared_origins(raw, list(labs)).synthetic:
        if cid in labs:
            moved[str(cid)] = labs.pop(cid)
    if moved:
        meta.setdefault("synthetic_labs", moved)


def _trajectory_of(series: list, raw, snps_df, meta: dict) -> dict | None:
    """The longitudinal view of a dated history, or None for a file declared synthetic as a whole (E-951): it charts every dated entry as a laboratory result, and none of these is."""
    from core.bloodwork_ingest import declared_origins
    if isinstance(raw, dict) and declared_origins(raw, ()).whole_file:
        return None
    return _build_trajectory(series, snps_df, meta)


def compare_bloodwork(
    bloodwork_path: str,
    phewas_result: Mapping[str, Any] | None,
    snps_df=None,
    meta: dict | None = None,
) -> BloodworkResult:
    """
    Build the comprehensive bloodwork analysis structure.

    Two independent layers are produced:

      1. ``clinical`` — every supplied biomarker classified against standard
         clinical reference ranges AND tighter functional/optimal ranges,
         grouped into body-system panels, with calculated markers (ratios,
         eGFR, HOMA-IR, …), genotype-aware interpretation (the user's own
         variants amplify/contextualize flagged results), and per-system +
         overall health scores. This does not need PheWAS and runs whenever
         labs are supplied.

      2. The original genetic-prediction comparison (``rows`` etc.) — each lab
         value vs its PheWAS-derived polygenic prediction, classified
         Confirmed / Partial / Diverged. Requires ``phewas_result``.

    ``snps_df`` (optional) enables the genotype-aware layer; ``meta`` may carry
    ``{"age": int, "sex": "M"|"F"}`` for sex-specific ranges and age-dependent
    calculated markers (eGFR, FIB-4).

    Backwards compatible: callers passing only (path, phewas_result) still get
    the original keys; the new analysis is attached under ``clinical``.
    """
    meta = dict(meta or {})
    trajectory = None

    # ── ONE INGESTION BOUNDARY ──────────────────────────────────────────
    # This function used to begin `json.loads(Path(p).read_text())`.
    # `read_text()` decodes UTF-8, so a PDF died on its first non-ASCII byte
    # and the pipeline logged "Bloodwork comparison failed: 'utf-8' codec
    # can't decode byte 0xe2". The PDF was readable the whole time --
    # `core.pdf_lab_tables` extracts it -- but JSON and PDF had two separate
    # ingestion paths and `--bloodwork` fed only the first.
    #
    # A caller may now pass an already-normalized `BloodworkIngestion`, which
    # is what the pipeline does so the file is parsed exactly once. A path is
    # still accepted for backwards compatibility, and is dispatched on
    # CONTENT rather than extension, so a PDF can never reach `json.load`.
    from core.bloodwork_ingest import BloodworkIngestion, ingest_bloodwork
    _ing = None
    if isinstance(bloodwork_path, BloodworkIngestion):
        _ing = bloodwork_path
    else:
        with open(Path(bloodwork_path).expanduser(), "rb") as _fh:
            _head = _fh.read(8).lstrip()
        if _head[:1] not in (b"{", b"[") or _is_fhir(bloodwork_path):
            _ing = ingest_bloodwork(str(bloodwork_path))

    # what happened to each catalog marker's unit (`wellness.lab_units`): converted, or refused
    unit_report: dict = {}
    if _ing is not None:
        if not _ing.state.usable:
            raise ValueError(f"{_ing.state.value}: {_ing.diagnostics}")
        labs = _ing.labs()
        unit_report = _ing.unit_report()
        # SYNTHETIC INPUTS TRAVEL SEPARATELY, NEVER MIXED IN.
        #
        # `labs()` defaults to clinical origins, so a synthetic test value
        # cannot reach a clinical interpretation by accident -- and it must
        # not. But dropping them entirely removes the one honest use they
        # have: exercising the PhenoAge pathway and saying so. The ingest
        # API documents `allow` as the deliberate hook for exactly this, so
        # the synthetic values are carried in a SEPARATE channel that only
        # the test-mode branch reads. Nothing that consumes `labs` sees
        # them. The accessor lives on the ingest object because
        # `core.marker_provenance` is inside the hormone subsystem's import
        # boundary and this module may not reach across it.
        _syn_view = _ing.synthetic_labs()
        if _syn_view:
            meta.setdefault("synthetic_labs", _syn_view)
        meta.setdefault("bloodwork_state", _ing.state.value)
        meta.setdefault("bloodwork_source_format", _ing.source_format)
        raw = None
    else:
        raw = json.loads(Path(bloodwork_path).expanduser().read_text())

    if raw is not None and isinstance(raw, dict | list) and (
            isinstance(raw, list) or isinstance(raw.get("history"), list)):
        if isinstance(raw, list):
            history, scalars = raw, {}
        else:
            history = raw["history"]
            scalars = {k: v for k, v in raw.items()
                       if k != "history" and not isinstance(v, list | dict)}
        series = (_parse_series(history, scalars,
                                raw.get("units") if isinstance(raw, dict) and isinstance(raw.get("units"), dict) else {},
                                str(raw.get("unit_system", "")).strip().lower() if isinstance(raw, dict) else "")
                  if history else [])
        if series:
            labs = series[-1][1]                      # latest visit = current panel
            _latest = _latest_history_entry(history)
            if _latest is not None:
                _labs_from_mapping({**scalars, **_latest},
                                   raw.get("units") if isinstance(raw, dict) and isinstance(raw.get("units"), dict) else {},
                                   str(raw.get("unit_system", "")).strip().lower() if isinstance(raw, dict) else "",
                                   report=unit_report)
            if "sex" not in meta and "sex" in scalars:
                meta["sex"] = scalars["sex"]
            if "age" not in meta:
                _fa = labs.get("age") or scalars.get("age")
                if _fa is not None:
                    meta["age"] = _fa
            trajectory = _trajectory_of(series, raw, snps_df, meta)
        else:
            labs = load_bloodwork(bloodwork_path, report=unit_report)
    elif raw is not None:
        labs = load_bloodwork(bloodwork_path, report=unit_report)

    # HONOR `_synthetic_test_inputs` ON THE RAW-JSON PATH TOO.
    #
    # `compare_bloodwork` has two entry points: an ingest object, which
    # carries per-marker provenance, and a bare path, which is read by
    # `load_bloodwork` as plain numbers. A file declaring
    # `_synthetic_test_inputs: ["lymphocyte_pct", "crp"]` was therefore
    # honored through one door and ignored through the other -- the same
    # file yielding PHENOAGE_CONDITIONAL_TEST or PHENOAGE_MEASURED depending
    # on how it was opened. The second is the exact misrepresentation the
    # provenance system exists to prevent, reachable by accident.
    #
    # Reading the declaration here makes the two doors agree. The ingest
    # boundary remains the better path; this stops the other one lying.
    if raw is not None and isinstance(raw, dict):
        _declared_synthetic_labs(raw, labs, meta)

    # ONE AUTHORITATIVE AGE, AND A CONFLICT IS TYPED RATHER THAN SILENTLY
    # RESOLVED. Applied here rather than inside the history branch, because
    # a plain-dict panel takes a different path and would otherwise skip the
    # check entirely -- which is how the first version of this passed its
    # history-based test and did nothing for the common case.
    #
    # The CLI value wins: it is what the operator typed for this run. But a
    # file stating a different age means one of the two describes a
    # different draw date or a different person, and quietly preferring
    # either hides that.
    _file_age = (raw or {}).get("age") if isinstance(raw, dict) else None
    if _file_age is None:
        _file_age = labs.get("age")
    if meta.get("age") is not None and _file_age is not None:
        try:
            _delta = abs(float(_file_age) - float(meta["age"]))
        except (TypeError, ValueError):
            _delta = None
        if _delta is not None and _delta >= 1.0:
            meta["age_conflict"] = {
                "cli": float(meta["age"]), "file": float(_file_age),
                "resolved_to": "cli",
                "why": ("the explicitly supplied --age is used; the "
                        "bloodwork file states a different age, which may "
                        "mean it describes a different draw date or a "
                        "different person"),
            }

    clinical = analyze_clinical_bloodwork(labs, snps_df=snps_df, meta=meta)
    if _ing is not None:                       # the laboratory's own interval and unit travel with each measured hormone (E-797)
        _hm = {k: m for k, m in _ing.markers.items() if k in ("lh", "fsh", "prolactin", "testosterone_free", "testosterone_bioavailable")}
        if _hm:
            _calc = next((m["value"] for s_ in clinical.get("systems", []) for m in s_["markers"] if m["id"] == "free_testosterone"), None)
            from wellness.hormone_panel_labs import build as _hp_build
            clinical["hormone_panel"] = _hp_build(labs, sex=clinical.get("sex_used"), age=meta.get("age"), markers=_hm, calculated_free_t_ng_dl=_calc)
    if trajectory:
        clinical["trajectory"] = trajectory
    # read by the supplement lab rules: a converted value carries what the report said, a refused one is never "not measured"
    clinical["unit_conversions"] = list(unit_report.get("conversions", []))
    clinical["unit_problems"] = list(unit_report.get("problems", []))
    # a converted value says what the report printed, so the reader recognizes their own result
    reported = {c["id"]: c for c in clinical["unit_conversions"]}
    for sysrow in clinical.get("systems", []) or []:
        for m in sysrow.get("markers", []) or []:
            if m.get("id") in reported:
                m["as_reported"] = {"value": reported[m["id"]]["from_value"], "unit": reported[m["id"]]["from_unit"]}
    # what the supplement dosing needs that is not a lab: the stated vitamin D dose(s) and any BMI the file reports
    _raw_for_dosing = raw
    if _raw_for_dosing is None and _ing is not None and getattr(_ing, "source_format", "") == "JSON":
        try:
            _raw_for_dosing = json.loads(Path(_ing.source_path).expanduser().read_text())
        except (OSError, ValueError):
            _raw_for_dosing = None
    clinical["dosing_context"] = _dosing_context(_raw_for_dosing, labs)

    if not phewas_result or not phewas_result.get("traits"):
        return {
            "status": "no_phewas",
            "n_labs_supplied": len(labs),
            "n_matched": 0, "n_confirmed": 0, "n_partial": 0, "n_diverged": 0,
            "accuracy_pct": 0.0,
            "rows": [], "unmatched": list(labs.keys()),
            "clinical": clinical,
            "notes": (
                "PheWAS module did not run — genetic-prediction comparison "
                "unavailable, but the clinical reference-range analysis below "
                "is fully populated."
            ),
        }

    traits = phewas_result["traits"]
    rows: list[dict] = []
    unmatched: list[str] = []

    for lab_key, actual_val in labs.items():
        trait_name = _LAB_TO_PHEWAS.get(lab_key)
        if not trait_name or trait_name not in traits:
            unmatched.append(lab_key)
            continue
        trait = traits[trait_name]
        res = trait.get("result", {})
        if res.get("status") != "ok":
            unmatched.append(lab_key)
            continue

        mean = float(trait["mean"])
        sd = float(trait["sd"]) or 1.0
        predicted = float(res["predicted_value"])
        delta_abs = actual_val - predicted
        delta_sd = delta_abs / sd

        verdict, vclass = _classify(delta_sd)
        predicted_tier = res.get("tier", "Average")

        # Determine actual tier from raw measurement vs population mean+sd
        actual_z = (actual_val - mean) / sd
        if actual_z >= 1.65:
            actual_tier = "Very high"
        elif actual_z >= 0.84:
            actual_tier = "Above average"
        elif actual_z >= -0.84:
            actual_tier = "Average"
        elif actual_z >= -1.65:
            actual_tier = "Below average"
        else:
            actual_tier = "Very low"

        # Interpretation narrative — the most useful column for the user
        interp = _build_interpretation(
            trait_name, predicted_tier, actual_tier, delta_sd, sd
        )

        rows.append({
            "trait": trait_name,
            "category": trait["category"],
            "unit": trait["unit"],
            "predicted": round(predicted, 2),
            "actual": round(actual_val, 2),
            "mean": mean,
            "sd": sd,
            "delta_abs": round(delta_abs, 2),
            "delta_sd": round(delta_sd, 2),
            "predicted_tier": predicted_tier,
            "actual_tier": actual_tier,
            "verdict": verdict,
            "verdict_class": vclass,
            "interpretation": interp,
            "callability_pct": res.get("callability_pct", 0),
            "n_used": res.get("n_used", 0),
            "n_total": res.get("n_total", 0),
        })

    # Sort: diverged first (most actionable), then partial, then confirmed.
    order = {"Diverged": 0, "Partial": 1, "Confirmed": 2}
    rows.sort(key=lambda r: (order[r["verdict"]], -abs(r["delta_sd"])))

    n_conf = sum(1 for r in rows if r["verdict"] == "Confirmed")
    n_part = sum(1 for r in rows if r["verdict"] == "Partial")
    n_div = sum(1 for r in rows if r["verdict"] == "Diverged")
    matched = len(rows)

    return {
        "status": "ok" if matched else "no_matches",
        "n_labs_supplied": len(labs),
        "n_matched": matched,
        "n_confirmed": n_conf,
        "n_partial": n_part,
        "n_diverged": n_div,
        "accuracy_pct": round(100 * (n_conf + 0.5 * n_part) / matched, 1) if matched else 0.0,
        "rows": rows,
        "unmatched": unmatched,
        "clinical": clinical,
        "notes": (
            f"Compared {matched}/{len(labs)} supplied lab values against "
            f"PheWAS-derived genetic predictions. Each row shows the trait, "
            f"the prediction, the measured lab value, and the SD-scaled "
            f"divergence (Δ in SD units of the trait)."
        ),
    }


def _build_interpretation(
    trait: str, predicted_tier: str, actual_tier: str,
    delta_sd: float, sd: float,
) -> str:
    """Plain-English summary of what the gene–lab comparison means for this row."""
    pred_extreme = predicted_tier in ("Very high", "Above average", "Very low", "Below average")
    actual_extreme = actual_tier in ("Very high", "Above average", "Very low", "Below average")

    if abs(delta_sd) <= 0.75:
        if pred_extreme and actual_extreme:
            return (
                f"Genetic prediction CONFIRMED: predicted {predicted_tier.lower()}, "
                f"measured {actual_tier.lower()}. Genotype is expressing as expected."
            )
        return (
            "Within prediction. Genotype and labs both average; nothing notable."
        )

    direction = "higher" if delta_sd > 0 else "lower"
    if abs(delta_sd) > 1.5:
        if pred_extreme and not actual_extreme:
            return (
                f"DIVERGENCE: genetics predicted {predicted_tier.lower()} but labs are "
                f"average. Lifestyle / environment / medication is likely BUFFERING the "
                f"genetic risk — keep doing whatever is working."
            )
        if not pred_extreme and actual_extreme:
            return (
                f"DIVERGENCE: genetics predicted average but labs are {actual_tier.lower()}. "
                f"Strong NON-GENETIC driver (diet, training, stress, illness, medication) "
                f"is dominating — investigate lifestyle/clinical causes."
            )
        return (
            f"Genetics directionally correct but measured value is {abs(delta_sd):.1f} SD "
            f"{direction} than predicted — gene-environment effect amplifying the genotype."
        )

    return (
        f"Partial match: measured value runs {abs(delta_sd):.1f} SD {direction} than "
        f"the genotype-only prediction. Minor environmental contribution."
    )


# ══════════════════════════════════════════════════════════════════════════
# COMPREHENSIVE CLINICAL ENGINE (V6.1 — reference ranges + genotype-aware)
# ══════════════════════════════════════════════════════════════════════════
#
# Everything below is independent of PheWAS. It classifies each supplied
# biomarker against (a) standard clinical reference ranges and (b) tighter
# functional/optimal ranges, groups results into body-system panels, computes
# derived markers (ratios, eGFR, HOMA-IR, …), layers in the user's own genotype
# where a variant meaningfully changes interpretation, and scores each system.
#
# Reference ranges are typical adult US-lab values and are approximate — real
# ranges vary by lab, assay, age and sex. This is educational, not diagnostic.

import math as _math  # noqa: E402  (kept under the reference-range banner above)

# System (panel) display order
SYSTEM_ORDER = [
    "Lipids & Cardiovascular", "Glycemic & Metabolic", "Inflammation",
    "Liver", "Kidney", "Thyroid", "Iron Status", "Complete Blood Count",
    "Electrolytes & Minerals", "Hormones", "Vitamins", "Blood Pressure",
]

# ── Biomarker catalog ───────────────────────────────────────────────────────

# Build lookups: canonical id + every alias → definition


# ── status classification ─────────────────────────────────────────────────────

_STATUS_META = {
    # status → (label, css class, score 0-100, severity 0-3)
    "optimal":        ("Optimal", "cl-optimal", 100, 0),
    "normal":         ("Normal", "cl-normal", 88, 0),
    "borderline":     ("Borderline", "cl-borderline", 62, 1),
    "high":           ("High", "cl-high", 34, 2),
    "low":            ("Low", "cl-low", 34, 2),
    "critical_high":  ("Critical high", "cl-critical", 0, 3),
    "critical_low":   ("Critical low", "cl-critical", 0, 3),
}


# ── genotype-aware interpretation ─────────────────────────────────────────────

def _gt(snps_df, rsid: str) -> str | None:
    try:
        from core.locus_resolution import genotype_or_reference
        return genotype_or_reference(snps_df, rsid) or None
    except Exception as exc:     # the locus resolver and the frame it reads: an open failure set, logged not narrowed
        logger.warning("reading the genotype at %s failed (%s: %s); the locus is read as untested",
                       rsid, type(exc).__name__, exc)
        return None


def _genotype_note(bm_id: str, status: str, snps_df) -> str:
    """Return a genotype-aware sentence for a flagged biomarker, or ''."""
    if snps_df is None:
        return ""
    flagged_high = status in ("high", "critical_high", "borderline")
    flagged_low = status in ("low", "critical_low", "borderline")

    if bm_id in ("ferritin", "transferrin_sat", "iron") and flagged_high:
        c282y = _gt(snps_df, "rs1800562")   # A = C282Y risk
        h63d = _gt(snps_df, "rs1799945")     # G = H63D risk
        if c282y and c282y.count("A") == 2:
            return ("You are homozygous for HFE C282Y — with elevated iron markers this is "
                    "the classic hereditary-hemochromatosis picture. Confirm with iron "
                    "studies and discuss with a clinician (phlebotomy is the treatment).")
        if (c282y and "A" in c282y) or (h63d and "G" in h63d):
            return ("You carry an HFE variant (C282Y/H63D). Elevated iron markers in a "
                    "carrier are worth monitoring for iron overload.")
    if bm_id in ("ldl", "total_cholesterol", "apob", "non_hdl") and flagged_high:
        e = _gt(snps_df, "rs429358")   # C = ε4-tagging
        if e and "C" in e:
            n = e.count("C")
            return (f"You carry {n} APOE ε4-tagging allele(s) — high LDL/ApoB matters more "
                    "with ε4 (higher cardiovascular and Alzheimer's risk). Prioritize lowering ApoB.")
    if bm_id in ("fasting_glucose", "hba1c", "homa_ir") and flagged_high:
        t = _gt(snps_df, "rs7903146")   # T = TCF7L2 T2D risk
        if t and "T" in t:
            return (f"You carry the TCF7L2 rs7903146 T allele ({t}), the strongest common "
                    "type-2-diabetes variant — elevated glucose is worth acting on early.")
    if bm_id == "homocysteine" and flagged_high:
        m = _gt(snps_df, "rs1801133")   # plus A = MTHFR 677T
        if m and "A" in m:
            # ACMG: no genotype-specific form of folate (round 9, P7)
            return (f"Your MTHFR C677T genotype ({m}) can raise homocysteine modestly; low "
                    "B12, low folate and kidney function are the usual causes to check. The "
                    "ACMG guideline recommends no genotype-specific form of folate (Hickey 2013).")
    if bm_id == "folate" and flagged_low:
        m = _gt(snps_df, "rs1801133")
        if m and "A" in m:
            return (f"Low folate is corrected with ordinary folic acid whatever the MTHFR "
                    f"genotype ({m}); no genotype-specific form is recommended (ACMG 2013).")
    if bm_id == "vitamin_d" and flagged_low:
        gc = _gt(snps_df, "rs2282679")
        if gc:
            return ("Your vitamin-D binding-protein / CYP2R1 genotype is among the factors "
                    "that make some people need a higher D3 dose to reach target — dose to labs.")
    if bm_id == "vitamin_b12":
        f = _gt(snps_df, "rs602662")
        if f:
            return ("FUT2 secretor status (rs602662) shifts serum B12 readings — non-secretors "
                    "often show higher serum B12 that can mask functional need; MMA is a better check.")
    if bm_id == "uric_acid" and flagged_high:
        a = _gt(snps_df, "rs2231142")   # ABCG2 Q141K
        if a and ("T" in a or "A" in a):
            return ("You carry an ABCG2 variant that reduces uric-acid excretion — diet/fructose "
                    "control matters more for you, and gout risk is genetically higher.")
    if bm_id == "bilirubin_total" and flagged_high:
        return ("Isolated mildly-high bilirubin with normal liver enzymes is most often benign "
                "Gilbert's syndrome (UGT1A1) — a harmless variant, not liver disease.")
    if bm_id == "lp_a" and flagged_high:
        return ("Lp(a) is ~90% genetically determined and doesn't respond to diet — treat it by "
                "driving LDL/ApoB especially low and flagging family cardiovascular history.")
    return ""


# ── master clinical analyzer ──────────────────────────────────────────────────

# ══════════════════════════════════════════════════════════════════════════
# ADVANCED COMPOSITE INDICES & BIOLOGICAL AGE (V6.2)
# ══════════════════════════════════════════════════════════════════════════
#
# Validated, published multi-marker indices — a biological-age clock plus
# cardiovascular, insulin-resistance, inflammation and liver-fibrosis scores.
# Each carries its literature citation. Formulas and thresholds sourced from the
# primary papers (see citations); reference ranges are approximate.

ADV_GROUP_ORDER = [
    "Biological Age", "Cardiovascular Risk", "Insulin Resistance & Metabolic",
    "Systemic Inflammation", "Liver Fibrosis", "Renal & Acid–Base",
]


def _phenoage_core(albumin_gdl, creatinine_mgdl, glucose_mgdl, crp_mgL,
                   lymph_pct, mcv, rdw, alp, wbc, age) -> tuple[float, float]:
    """Levine 2018 PhenoAge. Returns (biological_age, 10-year_mortality_risk).
    Inputs are US clinical units and are converted to the formula's SI units
    (albumin g/L, creatinine µmol/L, glucose mmol/L, CRP mg/dL) before applying
    the published coefficients — skipping this conversion (as several online
    implementations do) makes the score meaningless.
    Ref: Levine et al., Aging 2018, doi:10.18632/aging.101414."""
    # EVERY INPUT MUST BE A FINITE NUMBER BEFORE THE FORMULA RUNS.
    # The mortality term is clamped to (1e-9, 1-1e-9) further down so the final
    # logarithm stays defined. That clamp is correct for extreme-but-real
    # profiles and wrong for degenerate ones: fed an infinity it turns the
    # saturated probability back into a finite, plausible-looking age
    # (glucose=inf produced 117.5). A non-finite or non-numeric input is a
    # representation error, not a biological extreme, and must not be given an
    # answer. Note this validates REPRESENTATION only -- abnormal but possible
    # laboratory values are deliberately left analysable.
    _named = (("albumin", albumin_gdl), ("creatinine", creatinine_mgdl),
              ("glucose", glucose_mgdl), ("crp", crp_mgL),
              ("lymph_pct", lymph_pct), ("mcv", mcv), ("rdw", rdw),
              ("alp", alp), ("wbc", wbc), ("age", age))
    for _name, _v in _named:
        if isinstance(_v, bool) or not isinstance(_v, (int, float)):
            raise ValueError(
                f"PhenoAge: {_name} is {type(_v).__name__}, not a number")
        if not _math.isfinite(float(_v)):
            raise ValueError(f"PhenoAge: {_name} is not finite ({_v})")
    if age < 0:
        raise ValueError(f"PhenoAge: age cannot be negative ({age})")
    for _name, _v in (("albumin", albumin_gdl), ("creatinine", creatinine_mgdl),
                      ("glucose", glucose_mgdl), ("crp", crp_mgL),
                      ("mcv", mcv), ("rdw", rdw), ("alp", alp), ("wbc", wbc)):
        if _v < 0:
            raise ValueError(
                f"PhenoAge: {_name} cannot be negative ({_v})")
    if not (0.0 <= lymph_pct <= 100.0):
        raise ValueError(
            f"PhenoAge: lymphocyte percentage out of range ({lymph_pct}); "
            f"expected 0-100, so a fraction such as 0.30 is the wrong "
            f"representation")

    alb = albumin_gdl * 10.0                 # g/dL → g/L
    creat = creatinine_mgdl * 88.4017        # mg/dL → µmol/L
    glu = glucose_mgdl / 18.0182             # mg/dL → mmol/L
    crp = max(crp_mgL / 10.0, 1e-3)          # mg/L → mg/dL (floored for ln)
    ln_crp = _math.log(crp)
    # Published intercept is -19.9067 (Levine 2018, Table 2). Production
    # carried -19.907, a rounding that biased every result by a constant
    # +0.0033 years against an independent transcription of the paper.
    # Small, systematic, and free to remove.
    xb = (-19.9067
          - 0.0336 * alb + 0.0095 * creat + 0.1953 * glu + 0.0954 * ln_crp
          - 0.0120 * lymph_pct + 0.0268 * mcv + 0.3306 * rdw
          + 0.00188 * alp + 0.0554 * wbc + 0.0804 * age)
    g = 0.0076927
    m = 1.0 - _math.exp(-_math.exp(xb) * (_math.exp(120 * g) - 1.0) / g)
    m = min(max(m, 1e-9), 1.0 - 1e-9)
    pheno = 141.50225 + _math.log(-0.00553 * _math.log(1.0 - m)) / 0.090165
    return pheno, m


def _phenoage(albumin_gdl, creatinine_mgdl, glucose_mgdl, crp_mgL,
              lymph_pct, mcv, rdw, alp, wbc, age) -> float:
    return _phenoage_core(albumin_gdl, creatinine_mgdl, glucose_mgdl, crp_mgL,
                          lymph_pct, mcv, rdw, alp, wbc, age)[0]


# Ideal biomarker targets (US clinical units) for the PhenoAge longevity
# simulator — mid-optimal values that push each term toward "younger".
_PHENOAGE_IDEAL = {
    "albumin": 4.7, "creatinine": 0.85, "glucose": 85.0, "crp": 0.5,
    "lymph_pct": 35.0, "mcv": 85.0, "rdw": 12.2, "alp": 48.0, "wbc": 4.8,
}
_PHENOAGE_LABELS = {
    "albumin": "Albumin", "creatinine": "Creatinine", "glucose": "Fasting glucose",
    "crp": "hs-CRP", "lymph_pct": "Lymphocyte %", "mcv": "MCV", "rdw": "RDW",
    "alp": "Alkaline phosphatase", "wbc": "White blood cells",
}


def phenoage_levers(alb, creat, glu, crp, lymph_pct, mcv, rdw, alp, wbc, age) -> dict:
    """Counterfactual attribution: how many biological-age years each modifiable
    marker is costing, and how many are recoverable if all were optimal."""
    cur = {"albumin": alb, "creatinine": creat, "glucose": glu, "crp": crp,
           "lymph_pct": lymph_pct, "mcv": mcv, "rdw": rdw, "alp": alp, "wbc": wbc}

    def pa(d):
        return _phenoage(d["albumin"], d["creatinine"], d["glucose"], d["crp"],
                         d["lymph_pct"], d["mcv"], d["rdw"], d["alp"], d["wbc"], age)

    base = pa(cur)
    levers = []
    for k, ideal in _PHENOAGE_IDEAL.items():
        mod = dict(cur)
        mod[k] = ideal
        delta = base - pa(mod)          # years recovered by optimizing this marker
        if delta > 0.15:
            levers.append({
                "marker": _PHENOAGE_LABELS[k], "current": round(cur[k], 2),
                "ideal": ideal, "years_cost": round(delta, 1),
            })
    levers.sort(key=lambda x: -x["years_cost"])
    all_ideal = dict(cur)
    all_ideal.update(_PHENOAGE_IDEAL)
    best = pa(all_ideal)
    recoverable = round(max(0.0, base - best), 1)
    return {"levers": levers, "recoverable_years": recoverable,
            "best_possible": round(best, 1)}


# AHA PREVENT 2023 — 10-year ASCVD base-model coefficients (sex-specific).
# Source: Khan SS et al., Circulation 2024;149:430-449, Supplemental Table
# S12.A ("Regression coefficients for 10 year cardiovascular risks models —
# PREVENT Base model"), sheet `Table S12A base 10yr`, columns D (ASCVD Women)
# and E (ASCVD Men). All 40 values verified against that workbook by exact
# float equality, and against the algebraic equations printed in Supplemental
# Appendix 4. Provenance record: docs/evidence/PREVENT-PRIMARY-SOURCE.md.
# These were originally transcribed from the preventr R package (v0.11.0,
# sysdata.rda); that lineage is now superseded by the primary source, which
# agrees with it exactly.
_PREVENT_ASCVD_10YR = {
    "F": {"age": 0.7198830, "nonHdlC": 0.1176967, "hdlC": -0.1511850,
          "sbpLt110": -0.0835358, "sbpGte110": 0.3592852, "dm": 0.8348585,
          "smoking": 0.4831078, "egfrLt60": 0.4864619, "egfrGte60": 0.0397779,
          "bpTx": 0.2265309, "statin": -0.0592374, "bpTxSbpGte110": -0.0395762,
          "statinNonHdlC": 0.0844423, "ageNonHdlC": -0.0567839, "ageHdlC": 0.0325692,
          "ageSbpGte110": -0.1035985, "ageDm": -0.2417542, "ageSmoking": -0.0791142,
          "ageEgfrLt60": -0.1671492, "constant": -3.8199750},
    "M": {"age": 0.7099847, "nonHdlC": 0.1658663, "hdlC": -0.1144285,
          "sbpLt110": -0.2837212, "sbpGte110": 0.3239977, "dm": 0.7189597,
          "smoking": 0.3956973, "egfrLt60": 0.3690075, "egfrGte60": 0.0203619,
          "bpTx": 0.2036522, "statin": -0.0865581, "bpTxSbpGte110": -0.0322916,
          "statinNonHdlC": 0.1145630, "ageNonHdlC": -0.0300005, "ageHdlC": 0.0232747,
          "ageSbpGte110": -0.0927024, "ageDm": -0.2018525, "ageSmoking": -0.0970527,
          "ageEgfrLt60": -0.1217081, "constant": -3.5006550},
}


def prevent_ascvd_10yr_detailed(sex, age, total_chol, hdl, sbp, egfr,
                                diabetes=0, smoking=0, bp_treated=0,
                                statin=0):
    """AHA PREVENT 2023 10-year ASCVD risk, with an explicit refusal state.

    Returns `(risk_percent_or_None, DomainCheck)`. The check names the
    offending field, its value, and a TYPED reason — missing / unknown /
    out-of-domain / invalid-type / biologically-impossible — so a caller can
    branch on why without parsing prose.

    REFUSES RATHER THAN EXTRAPOLATES. `AHAprevent` v1.0.0, written by the
    paper's own authors, returns NA outside the fitted domain, and this
    matches it. Nothing is clipped, extrapolated, or replaced by a boundary
    value: the published source specifies no such handling, so inventing one
    would be a silent model change. See `wellness/prevent_domain.py` for every
    bound and the source line it came from.
    """
    from wellness.prevent_domain import check_domain
    chk = check_domain(sex=sex, age=age, total_chol=total_chol, hdl=hdl,
                       sbp=sbp, egfr=egfr, diabetes=diabetes,
                       smoking=smoking, bp_treated=bp_treated,
                       statin=statin)
    if not chk.ok:
        return None, chk
    return _prevent_ascvd_10yr_unchecked(
        chk.normalised_sex, float(age), float(total_chol), float(hdl),
        float(sbp), float(egfr), int(diabetes), int(smoking),
        int(bp_treated), int(statin)), chk


def prevent_ascvd_10yr(sex, age, total_chol, hdl, sbp, egfr,
                       diabetes=0, smoking=0, bp_treated=0, statin=0):
    """AHA PREVENT 2023 10-year atherosclerotic-CVD risk (%).

    Cholesterol mg/dL, SBP mmHg, eGFR mL/min/1.73m². Returns None when the
    inputs fall outside the domain PREVENT was fitted on — use
    `prevent_ascvd_10yr_detailed` when the reason matters.
    """
    return prevent_ascvd_10yr_detailed(
        sex, age, total_chol, hdl, sbp, egfr, diabetes, smoking,
        bp_treated, statin)[0]


def _prevent_ascvd_10yr_unchecked(sex, age, total_chol, hdl, sbp, egfr,
                                  diabetes=0, smoking=0, bp_treated=0,
                                  statin=0):
    """The arithmetic, with the domain already verified by the caller.

    Kept separate so the equation can be exercised outside its domain by
    tests that are ABOUT the equation (spline continuity, the coefficient
    parity oracle) without either weakening the production guard or
    duplicating the formula.
    """
    c = _PREVENT_ASCVD_10YR.get((sex or "").upper()[:1])
    if c is None:
        return None
    def to_mmol(mg: float) -> float:
        # The factor is the paper's, not a rounding of it: Supplemental
        # Appendix 4 Table S25 footnote and the authors' own AHAprevent
        # v1.0.0 (AHA_prevent_equations.R:35) both multiply by 0.02586.
        # Dividing by 38.67 is a hair off (1/0.02586 = 38.66976) and misses
        # the published worked example in its last printed digit.
        return mg * 0.02586
    a = (age - 55) / 10.0
    nh = to_mmol(total_chol - hdl) - 3.5
    hd = (to_mmol(hdl) - 1.3) / 0.3
    sl = (min(sbp, 110) - 110) / 20.0
    sh = (max(sbp, 110) - 130) / 20.0
    el = (min(egfr, 60) - 60) / -15.0
    eh = (max(egfr, 60) - 90) / -15.0
    x = (c["constant"] + c["age"] * a + c["nonHdlC"] * nh + c["hdlC"] * hd
         + c["sbpLt110"] * sl + c["sbpGte110"] * sh + c["dm"] * diabetes
         + c["smoking"] * smoking + c["egfrLt60"] * el + c["egfrGte60"] * eh
         + c["bpTx"] * bp_treated + c["statin"] * statin
         + c["bpTxSbpGte110"] * (bp_treated * sh) + c["statinNonHdlC"] * (statin * nh)
         + c["ageNonHdlC"] * (a * nh) + c["ageHdlC"] * (a * hd)
         + c["ageSbpGte110"] * (a * sh) + c["ageDm"] * (a * diabetes)
         + c["ageSmoking"] * (a * smoking) + c["ageEgfrLt60"] * (a * el))
    return _math.exp(x) / (1 + _math.exp(x)) * 100.0


# Longevity-associated variants (meta-analysis of exceptional-longevity GWAS;
# Revelas 2018, Sebastiani, Broer). Effect sizes are modest — a genetic "lean",
# not a verdict — and are shown alongside the phenotypic PhenoAge clock.
def _genetic_longevity(snps_df) -> dict | None:
    if snps_df is None:
        return None
    variants = []

    def check(rsid, gene, allele, favorable_label, detail):
        gt = _gt(snps_df, rsid)
        if not gt:
            return
        variants.append({"gene": gene, "rsid": rsid, "genotype": gt,
                         "favorable": allele in gt, "label": favorable_label,
                         "detail": detail})

    check("rs2802292", "FOXO3", "G", "longevity G-allele",
          "The strongest common longevity variant — G-allele carriers have ~1.9× odds of "
          "reaching 95, with better telomere maintenance and stress resistance.")
    check("rs5882", "CETP", "G", "Val405 (VV) longevity allele",
          "CETP Val405 is linked to larger HDL particles, slower cognitive decline and longevity.")
    check("rs9536314", "KLOTHO", "G", "KL-VS heterozygote advantage",
          "The klotho KL-VS variant; heterozygosity is associated with longevity and better cognition.")
    check("rs1800795", "IL6", "G", "-174 G-allele",
          "An IL-6 promoter variant associated in meta-analysis with exceptional longevity.")
    check("rs1042522", "TP53", "G", "Pro72 allele",   # plus G = Pro72, C = Arg72
          "TP53 Arg72Pro; the Pro allele has been associated with longevity in some cohorts (trade-off with cancer/repair).")

    # APOE ε2 (protective) / ε4 (adverse) from the two tag SNPs
    e_rs429358 = _gt(snps_df, "rs429358")   # C = ε4 tag
    e_rs7412 = _gt(snps_df, "rs7412")       # T = ε2 tag
    if e_rs429358 and e_rs7412:
        e4 = e_rs429358.count("C")
        e2 = e_rs7412.count("T")
        if e2:
            variants.append({"gene": "APOE", "rsid": "rs7412", "genotype": e_rs7412,
                             "favorable": True, "label": f"ε2 allele ×{e2}",
                             "detail": "APOE ε2 is over-represented in centenarians (longevity-protective)."})
        if e4:
            variants.append({"gene": "APOE", "rsid": "rs429358", "genotype": e_rs429358,
                             "favorable": False, "label": f"ε4 allele ×{e4}",
                             "detail": "APOE ε4 is under-represented in the very old and raises "
                                       "Alzheimer's / cardiovascular risk."})

    if not variants:
        return None
    fav = sum(1 for v in variants if v["favorable"])
    adv = sum(1 for v in variants if not v["favorable"])
    if fav and not adv:
        lean = ("favorable", "Your genome leans toward longevity at the variants tested.")
    elif adv and not fav:
        lean = ("adverse", "Your genome carries longevity-adverse variants at the loci tested.")
    elif fav or adv:
        lean = ("mixed", "A mix of longevity-favorable and -adverse variants.")
    else:
        lean = ("neutral", "No strong genetic longevity signal at these loci.")
    return {"variants": variants, "n_favorable": fav, "n_adverse": adv,
            "lean": lean[0], "summary": lean[1]}


def compute_advanced_indices(labs: dict[str, float], derived: dict[str, float],
                             meta: dict, snps_df=None) -> dict:
    """Composite clinical indices and a biological age from one lab panel.

    Inputs: `labs` and `derived` (biomarker id -> value, merged with `derived` winning on a shared
    id; each index reads a lab by its aliases and skips a value that does not convert to a number),
    `meta` (`sex`, its first letter upper-cased; `age`, else the panel's own `age`; and for PhenoAge
    `units`, `synthetic_labs` and `age_conflict`) and `snps_df` (the genotype table the longevity
    variants are read from, or None).

    Output: `available` and `n_indices`; `biological_age` (the PhenoAge record, or None) and
    `biological_age_unavailable` (why PhenoAge was withheld, or None); `indices`, one record per
    computed index in computation order; `groups`, the `ADV_GROUP_ORDER` groups that have one; and
    `genetic_longevity`. The index families run in group order, each in its own helper; when PhenoAge
    is available, the families after it use its normalized albumin, glucose and age.
    """
    src: dict[str, float] = {**labs, **derived}

    def g(*keys):
        for k in keys:
            v = src.get(k)
            if v is not None:
                try:
                    return float(v)
                except (TypeError, ValueError):
                    continue
        return None

    sex = (meta.get("sex") or "").upper()[:1] or None
    age = meta.get("age") or g("age")
    indices: list[dict] = []

    def add(id, name, value, unit, group, status, label, interp, cite):
        indices.append({
            "id": id, "name": name, "value": value, "unit": unit, "group": group,
            "status": status, "status_label": label, "interp": interp,
            "citation": cite,
        })

    glu = g("fasting_glucose", "glucose")
    tg = g("triglycerides", "tg")
    hdl = g("hdl", "hdl_c")
    tc = g("total_cholesterol", "cholesterol")
    ins = g("fasting_insulin", "insulin")
    alb = g("albumin")
    neut = g("neutrophils")
    lym = g("lymphocytes")
    plt = g("platelets")
    mono = g("monocytes")
    ast = g("ast")
    alt = g("alt")
    a1c = g("hba1c", "a1c")
    bmi = g("bmi")

    bio, bio_unavailable, alb, glu, age = _advanced_biological_age(add, src, meta, age, alb, glu)
    _advanced_cardiovascular(g, add, sex, age, tc, hdl, tg, a1c, glu)
    _advanced_insulin_metabolic(g, add, sex, tg, glu, ins, hdl, bmi, a1c)
    _advanced_inflammation(add, neut, lym, plt, mono, alb)
    _advanced_liver_fibrosis(g, add, age, ast, alt, plt, bmi, alb, a1c, glu, tg)
    _advanced_renal_acid_base(g, add, alb)

    groups = [gname for gname in ADV_GROUP_ORDER
              if any(i["group"] == gname for i in indices)]
    return {
        "available": bool(indices),
        "n_indices": len(indices),
        "biological_age": bio,
        "biological_age_unavailable": bio_unavailable,
        "indices": indices,
        "groups": groups,
        "genetic_longevity": _genetic_longevity(snps_df),
    }


def _advanced_biological_age(add, src, meta, age, alb, glu):
    """Biological Age (Levine PhenoAge) via the input contract: (bio, bio_unavailable, alb, glu, age), the last three normalized when available."""
    bio = None
    # ── Biological Age (PhenoAge) ───────────────────────────────────────────
    # NAME WHAT IS MISSING. PhenoAge needs all ten inputs, and when one is
    # absent the clock simply did not appear -- while the section header still
    # advertised "a mortality-calibrated biological-age clock" and the genetics
    # panel still referred to "the PhenoAge clock above". A reader could not
    # tell whether the metric had been removed, had failed, or was waiting on
    # one more lab. Recording the gap turns that into an answerable question.
    # ONE INPUT CONTRACT, SHARED. The ten inputs were gathered by
    # hardcoded alias lists at this call site, and one of them omitted
    # `lymphocyte_pct` -- the canonical id the rest of GenomeLens uses.
    # A complete, correctly-united panel therefore produced
    # "lymphocyte % was not supplied" while the same output listed
    # `lymphocyte_pct` under `unrecognized`. Two halves of one answer,
    # neither pointing at the other.
    #
    # `wellness.phenoage_inputs` now owns the contract: canonical ids,
    # units, aliases, conversions and representable ranges, imported by
    # every implementation so they cannot drift apart again.
    from wellness import phenoage_inputs as _pai
    # The synthetic channel is handed to the contract, not merged into
    # `src`. The contract tags each input's origin and decides whether the
    # result is measured, conditional or unavailable -- this layer no longer
    # second-guesses it. An earlier version retried the whole normalization
    # after a missing-input failure, which worked but meant synthetic values
    # were reported missing first and un-reported afterwards.
    _pa_norm = _pai.normalize(src, age, units=meta.get("units"),
                              synthetic=meta.get("synthetic_labs"))
    _pa_vals = _pa_norm["values"]
    _synthetic_used = _pa_norm["synthetic_inputs"]
    _label = {i.canonical_id: i.label for i in _pai.PHENOAGE_INPUTS}
    _pa_missing = [_label.get(c, c) for c in _pa_norm["missing"]]
    if _pa_norm["status"] != _pai.AVAILABLE:
        _detail = _pa_norm["unit_problems"] or _pa_norm["invalid"]
        bio_unavailable = {
            "status": "unavailable",
            "reason_code": _pa_norm["status"],
            "missing": _pa_missing,
            "invalid": _pa_norm["invalid"],
            "unit_problems": _pa_norm["unit_problems"],
            "required": [i.label for i in _pai.PHENOAGE_INPUTS],
            "model": _pa_norm["model"],
            "message": (
                ("Phenotypic age (Levine PhenoAge) needs all ten inputs; "
                 + ", ".join(_pa_missing) + " "
                 + ("was" if len(_pa_missing) == 1 else "were")
                 + " not supplied.") if _pa_missing else
                ("Phenotypic age (Levine PhenoAge) could not use the "
                 "supplied inputs: "
                 + "; ".join(f"{d['input']} ({d['why']})" for d in _detail))),
        }
    else:
        bio_unavailable = None
    if _pa_norm["status"] == _pai.AVAILABLE:
        alb = _pa_vals["albumin"]; creat_v = _pa_vals["creatinine"]
        glu = _pa_vals["fasting_glucose"]; crp = _pa_vals["crp"]
        lymph_pct = _pa_vals["lymphocyte_pct"]; mcv = _pa_vals["mcv"]
        rdw = _pa_vals["rdw"]; alp = _pa_vals["alp"]; wbc = _pa_vals["wbc"]
        age = _pa_vals["age"]
        bio = _advanced_phenoage_record(add, meta, _pai, _pa_norm, _pa_vals, _synthetic_used,
                                        alb, creat_v, glu, crp, lymph_pct, mcv, rdw, alp, wbc, age)
    return bio, bio_unavailable, alb, glu, age


def _advanced_phenoage_record(add, meta, _pai, _pa_norm, _pa_vals, _synthetic_used,
                              alb, creat_v, glu, crp, lymph_pct, mcv, rdw, alp, wbc, age):
    """The PhenoAge record (`biological_age`) from the contract's normalized inputs; adds the phenoage index."""
    pa, mort = _phenoage_core(alb, creat_v, glu, crp, lymph_pct, mcv, rdw, alp, wbc, age)
    accel = pa - age
    levers = phenoage_levers(alb, creat_v, glu, crp, lymph_pct, mcv, rdw, alp, wbc, age)
    status = "cl-optimal" if accel <= -1 else ("cl-high" if accel >= 3 else "cl-borderline")
    interp = (
        f"Your blood-derived biological age is <strong>{pa:.1f}</strong> vs a "
        f"chronological age of {age:.0f} — "
        + ("<strong>younger</strong> than your years (favorable)."
           if accel < 0 else
           "<strong>older</strong> than your years.")
        + " PhenoAge predicts all-cause mortality better than chronological age."
    )
    # The contract decides the state; this layer reports it.
    _pa_status = _pa_norm["result_state"]
    _label_for = {i.canonical_id: i.label for i in _pai.PHENOAGE_INPUTS}
    if _synthetic_used:
        _names = ", ".join(_label_for.get(c, c) for c in _synthetic_used)
        interp = (
            f"<strong>Conditional test result.</strong> {_names} "
            f"{'is a' if len(_synthetic_used) == 1 else 'are'} synthetic "
            f"placeholder{'' if len(_synthetic_used) == 1 else 's'}, not "
            f"measured lab{'' if len(_synthetic_used) == 1 else 's'}, so "
            f"this figure exercises the calculation rather than "
            f"measuring anyone's aging. " + interp)
    bio = {"phenoage": round(pa, 1), "chronological": round(age, 0),
           "accel": round(accel, 1), "status": status, "interp": interp,
           "provenance_status": _pa_status,
           "synthetic_inputs": _synthetic_used,
           "measured_inputs": sorted(
               c for c in _pa_vals if c not in _synthetic_used),
           # PHENOAGE_INPUTS already carries `age` as its tenth entry;
           # appending it again made the contract look like 11 inputs.
           "required_inputs": [i.canonical_id
                               for i in _pai.PHENOAGE_INPUTS],
           "age_conflict": meta.get("age_conflict"),
           # Contract-supplied metadata. `input_detail` rather than
           # `inputs`, which is already taken below by the simulator's
           # flat value map -- reusing the name silently replaced a dict
           # of floats with a dict of records and broke the renderer.
           "model_id": _pa_norm["model_id"],
           "counts": _pa_norm["counts"],
           "input_detail": _pa_norm["inputs"],
           "provenance_summary": _pa_norm["origins"],
           "mortality_10yr_pct": round(mort * 100, 1),
           "levers": levers["levers"], "recoverable_years": levers["recoverable_years"],
           "best_possible": levers["best_possible"],
           "inputs": {"albumin": alb, "creatinine": creat_v, "glucose": glu,
                      "crp": crp, "lymph_pct": round(lymph_pct, 1), "mcv": mcv,
                      "rdw": rdw, "alp": alp, "wbc": wbc, "age": age}}
    add("phenoage", "Biological Age (PhenoAge)", round(pa, 1), "yrs",
        "Biological Age", status, f"{accel:+.1f} yr vs chronological", interp,
        "Levine et al., <em>Aging</em> 2018 (10.18632/aging.101414)")
    return bio


def _advanced_cardiovascular(g, add, sex, age, tc, hdl, tg, a1c, glu):
    """Cardiovascular Risk: Sampson LDL-C, AIP, Castelli index I and the AHA PREVENT 10-year ASCVD risk."""
    # ── Cardiovascular risk ratios ──────────────────────────────────────────
    if tc and hdl and tg and tg <= 800:
        nonhdl = tc - hdl
        ldl_s = (tc / 0.948 - hdl / 0.971
                 - (tg / 8.56 + tg * nonhdl / 2140.0 - tg * tg / 16100.0) - 9.44)
        st = "cl-optimal" if ldl_s < 100 else ("cl-high" if ldl_s >= 160 else "cl-borderline")
        add("ldl_sampson", "LDL-C (Sampson–NIH, calculated)", round(ldl_s, 0), "mg/dL",
            "Cardiovascular Risk", st,
            {"cl-optimal": "Optimal", "cl-borderline": "Borderline", "cl-high": "High"}[st],
            "The current-generation LDL calculation (more accurate than Friedewald, "
            "especially at high triglycerides / low LDL).",
            "Sampson et al., <em>JAMA Cardiol</em> 2020")
    if tg and hdl:
        aip = _math.log10(tg / hdl)
        st = "cl-optimal" if aip < 0.11 else ("cl-high" if aip > 0.21 else "cl-borderline")
        add("aip", "Atherogenic Index of Plasma (AIP)", round(aip, 2), "",
            "Cardiovascular Risk", st,
            {"cl-optimal": "Low risk", "cl-borderline": "Medium risk", "cl-high": "High risk"}[st],
            "log10(TG/HDL) — tracks small-dense LDL and cardiovascular risk. "
            "<0.11 low, 0.11–0.21 medium, >0.21 high.",
            "Dobiášová & Frohlich, <em>Clin Biochem</em> 2001")
    if tc and hdl:
        c1 = tc / hdl
        st = "cl-optimal" if c1 < 3.5 else ("cl-high" if c1 > 5 else "cl-borderline")
        add("castelli1", "Castelli Risk Index I (TC/HDL)", round(c1, 2), "",
            "Cardiovascular Risk", st,
            {"cl-optimal": "Optimal", "cl-borderline": "Moderate", "cl-high": "High"}[st],
            "Total:HDL cholesterol ratio; <3.5 optimal.",
            "Castelli et al., <em>Circulation</em> 1983")
    # AHA PREVENT 2023 10-year ASCVD risk (needs age, sex, TC, HDL, SBP, eGFR)
    egfr = g("egfr")
    sbp = g("systolic_bp", "sbp")
    if age and sex in ("M", "F") and tc and hdl and sbp and egfr and 30 <= age <= 79:
        dm = 1 if (a1c and a1c >= 6.5) or (glu and glu >= 126) else 0
        smoke = 1 if (g("smoker", "smoking", "current_smoker") or 0) >= 1 else 0
        bptx = 1 if (g("bp_meds", "antihypertensive", "bp_treated") or 0) >= 1 else 0
        statin = 1 if (g("statin", "on_statin") or 0) >= 1 else 0
        risk = prevent_ascvd_10yr(sex, age, tc, hdl, sbp, egfr, dm, smoke, bptx, statin)
        if risk is not None:
            st = ("cl-optimal" if risk < 5 else
                  ("cl-high" if risk >= 20 else "cl-borderline"))
            band = ("Low (<5%)" if risk < 5 else
                    ("Borderline (5–7.5%)" if risk < 7.5 else
                     ("Intermediate (7.5–20%)" if risk < 20 else "High (≥20%)")))
            assume = []
            if not smoke and not g("smoker", "smoking"):
                assume.append("non-smoker")
            if not bptx and not g("bp_meds"):
                assume.append("no BP meds")
            if not statin and not g("statin"):
                assume.append("no statin")
            assume_txt = (f" Assumed: {', '.join(assume)} (add smoker/bp_meds/statin to labs to refine)."
                          if assume else "")
            add("prevent_ascvd", "10-Year ASCVD Risk (AHA PREVENT 2023)", round(risk, 1), "%",
                "Cardiovascular Risk", st, band,
                "The current American Heart Association guideline model for 10-year "
                "atherosclerotic cardiovascular disease risk (heart attack / stroke). "
                "≥7.5% is the usual statin-consideration threshold." + assume_txt,
                "Khan et al., <em>Circulation</em> 2024 (PREVENT)")


def _advanced_insulin_metabolic(g, add, sex, tg, glu, ins, hdl, bmi, a1c):
    """Insulin Resistance & Metabolic: TyG, QUICKI, METS-IR, estimated average glucose and ATP III metabolic syndrome."""
    # ── Insulin resistance & metabolic ──────────────────────────────────────
    if tg and glu:
        tyg = _math.log(tg * glu / 2.0)
        st = "cl-optimal" if tyg < 8.5 else ("cl-high" if tyg >= 8.75 else "cl-borderline")
        add("tyg", "TyG Index (insulin resistance)", round(tyg, 2), "",
            "Insulin Resistance & Metabolic", st,
            {"cl-optimal": "Low IR", "cl-borderline": "Borderline", "cl-high": "Insulin-resistant"}[st],
            "ln(TG×glucose/2). A simple, well-validated insulin-resistance surrogate "
            "that rivals HOMA-IR; ≥8.75 flags metabolic-syndrome risk.",
            "Simental-Méndez 2008; Guerrero-Romero 2010")
    if ins and glu and ins > 0 and glu > 0:
        quicki = 1.0 / (_math.log10(ins) + _math.log10(glu))
        st = "cl-optimal" if quicki >= 0.36 else ("cl-high" if quicki < 0.33 else "cl-borderline")
        add("quicki", "QUICKI (insulin sensitivity)", round(quicki, 3), "",
            "Insulin Resistance & Metabolic", st,
            {"cl-optimal": "Sensitive", "cl-borderline": "Reduced", "cl-high": "Resistant"}[st],
            "Quantitative insulin-sensitivity check index; higher = more sensitive "
            "(≥0.36 healthy, <0.33 insulin-resistant).",
            "Katz et al., <em>JCEM</em> 2000")
    if glu and tg and hdl and bmi and hdl > 0:
        mets_ir = _math.log(2 * glu + tg) * bmi / _math.log(hdl)
        st = "cl-optimal" if mets_ir < 40 else ("cl-high" if mets_ir >= 50 else "cl-borderline")
        add("mets_ir", "METS-IR (metabolic score for IR)", round(mets_ir, 1), "",
            "Insulin Resistance & Metabolic", st,
            {"cl-optimal": "Sensitive", "cl-borderline": "Intermediate", "cl-high": "Resistant"}[st],
            "A validated insulin-resistance score combining glucose, triglycerides, "
            "HDL and BMI; predicts incident diabetes and cardiovascular mortality.",
            "Bello-Chavolla et al., <em>Eur J Endocrinol</em> 2018")
    if a1c:
        eag = 28.7 * a1c - 46.7
        note = ""
        if glu:
            note = (f" Your measured fasting glucose is {glu:.0f}; a fasting value well "
                    f"below the {eag:.0f} average suggests post-meal spikes carry your average up."
                    if glu < eag - 15 else "")
        add("eag", "Estimated Average Glucose (from HbA1c)", round(eag, 0), "mg/dL",
            "Insulin Resistance & Metabolic", "cl-normal", "3-month average",
            "The average glucose your HbA1c corresponds to." + note,
            "Nathan et al. (ADAG), <em>Diabetes Care</em> 2008")
    # Metabolic syndrome (NCEP ATP III): ≥3 of 5
    ms_crit = []
    if tg is not None:
        ms_crit.append(("Triglycerides ≥150", tg >= 150))
    if hdl is not None:
        thr = 50 if sex == "F" else 40
        ms_crit.append((f"HDL <{thr}", hdl < thr))
    sbp, dbp = g("systolic_bp", "sbp"), g("diastolic_bp", "dbp")
    if sbp is not None or dbp is not None:
        ms_crit.append(("BP ≥130/85", (sbp or 0) >= 130 or (dbp or 0) >= 85))
    if glu is not None:
        ms_crit.append(("Glucose ≥100", glu >= 100))
    waist = g("waist", "waist_circumference")
    if waist is not None:
        thr = 88 if sex == "F" else 102  # cm
        ms_crit.append((f"Waist ≥{thr}cm", waist >= thr))
    elif bmi is not None:
        ms_crit.append(("BMI ≥30 (waist proxy)", bmi >= 30))
    if len(ms_crit) >= 3:
        n_met = sum(1 for _, m in ms_crit if m)
        has_ms = n_met >= 3
        st = "cl-high" if has_ms else ("cl-borderline" if n_met == 2 else "cl-optimal")
        crit_txt = "; ".join(f"{'✓' if m else '✗'} {c}" for c, m in ms_crit)
        add("metsyn", "Metabolic Syndrome (ATP III)", f"{n_met}/{len(ms_crit)}", "criteria",
            "Insulin Resistance & Metabolic", st,
            ("Present" if has_ms else ("Borderline" if n_met == 2 else "Absent")),
            f"Meets {n_met} of {len(ms_crit)} evaluable criteria ({'≥3 = metabolic syndrome' if has_ms else 'need 3'}). {crit_txt}.",
            "NCEP ATP III / Grundy et al., <em>Circulation</em> 2005")


def _advanced_inflammation(add, neut, lym, plt, mono, alb):
    """Systemic Inflammation: SII, SIRI, PLR, AISI and the prognostic nutritional index."""
    # ── Systemic inflammation indices ───────────────────────────────────────
    if neut and lym and plt and lym > 0:
        sii = plt * neut / lym
        st = "cl-optimal" if sii < 330 else ("cl-high" if sii > 500 else "cl-borderline")
        add("sii", "Systemic Immune-Inflammation Index (SII)", round(sii, 0), "",
            "Systemic Inflammation", st,
            {"cl-optimal": "Low", "cl-borderline": "Moderate", "cl-high": "Elevated"}[st],
            "Platelets×Neutrophils/Lymphocytes — a composite inflammation/immune-"
            "activation index linked to cardiovascular and cancer outcomes.",
            "Hu et al., <em>Clin Cancer Res</em> 2014")
    if neut and mono and lym and lym > 0:
        siri = neut * mono / lym
        st = "cl-optimal" if siri < 1.0 else ("cl-high" if siri > 1.5 else "cl-borderline")
        add("siri", "Systemic Inflammation Response Index (SIRI)", round(siri, 2), "",
            "Systemic Inflammation", st,
            {"cl-optimal": "Low", "cl-borderline": "Moderate", "cl-high": "Elevated"}[st],
            "Neutrophils×Monocytes/Lymphocytes — monocyte-weighted; tracks the "
            "chronic low-grade inflammation behind atherosclerosis and aging.",
            "Qi et al., <em>Cancer</em> 2016")
    if plt and lym and lym > 0:
        plr = plt / lym
        st = "cl-optimal" if plr < 150 else ("cl-high" if plr > 200 else "cl-borderline")
        add("plr", "Platelet:Lymphocyte Ratio (PLR)", round(plr, 0), "",
            "Systemic Inflammation", st,
            {"cl-optimal": "Low", "cl-borderline": "Moderate", "cl-high": "Elevated"}[st],
            "A thrombo-inflammatory ratio complementary to the NLR.",
            "Templeton et al., <em>JNCI</em> 2014")
    if neut and mono and plt and lym and lym > 0:
        aisi = neut * mono * plt / lym
        st = "cl-optimal" if aisi < 250 else ("cl-high" if aisi > 500 else "cl-borderline")
        add("aisi", "Aggregate Index of Systemic Inflammation (AISI)", round(aisi, 0), "",
            "Systemic Inflammation", st,
            {"cl-optimal": "Low", "cl-borderline": "Moderate", "cl-high": "Elevated"}[st],
            "Neutrophils×Monocytes×Platelets/Lymphocytes — a four-cell aggregate "
            "inflammation index tied to all-cause and cardiovascular mortality.",
            "Putzu et al., 2018; NHANES analyses")
    if alb and lym:
        pni = 10 * alb + 0.005 * (lym * 1000.0)   # lymphocytes K/µL → /µL
        st = "cl-optimal" if pni >= 50 else ("cl-high" if pni < 45 else "cl-borderline")
        add("pni", "Prognostic Nutritional Index (PNI)", round(pni, 1), "",
            "Systemic Inflammation", st,
            {"cl-optimal": "Robust", "cl-borderline": "Borderline", "cl-high": "Low reserve"}[st],
            "10×albumin + 0.005×lymphocytes — a nutrition/immune-reserve index; "
            "higher reflects better protein status and resilience.",
            "Onodera et al., 1984")


def _advanced_liver_fibrosis(g, add, age, ast, alt, plt, bmi, alb, a1c, glu, tg):
    """Liver Fibrosis: FIB-4, APRI, the NAFLD fibrosis score and the fatty liver index."""
    # ── Liver fibrosis panel ────────────────────────────────────────────────
    if age and ast and alt and plt and alt > 0:
        fib4 = age * ast / (plt * _math.sqrt(alt))
        st = "cl-optimal" if fib4 < 1.3 else ("cl-high" if fib4 > 2.67 else "cl-borderline")
        add("fib4_adv", "FIB-4 (liver fibrosis)", round(fib4, 2), "",
            "Liver Fibrosis", st,
            {"cl-optimal": "Low risk", "cl-borderline": "Indeterminate", "cl-high": "Advanced-fibrosis risk"}[st],
            "Age×AST/(Platelets×√ALT). <1.3 low, 1.3–2.67 indeterminate, >2.67 → "
            "refer for advanced-fibrosis evaluation.",
            "Sterling et al., <em>Hepatology</em> 2006")
    if ast and plt:
        apri = (ast / 40.0) * 100.0 / plt
        st = "cl-optimal" if apri < 0.5 else ("cl-high" if apri > 1.5 else "cl-borderline")
        add("apri", "APRI (AST-platelet ratio)", round(apri, 2), "",
            "Liver Fibrosis", st,
            {"cl-optimal": "Low", "cl-borderline": "Indeterminate", "cl-high": "Significant fibrosis"}[st],
            "(AST/ULN×100)/platelets — a second non-invasive fibrosis marker.",
            "Wai et al., <em>Hepatology</em> 2003")
    if age and ast and alt and plt and bmi and alb and alt > 0:
        diab = 1 if (a1c and a1c >= 6.5) or (glu and glu >= 100) else 0
        nfs = (-1.675 + 0.037 * age + 0.094 * bmi + 1.13 * diab
               + 0.99 * (ast / alt) - 0.013 * plt - 0.66 * alb)
        st = "cl-optimal" if nfs < -1.455 else ("cl-high" if nfs > 0.676 else "cl-borderline")
        add("nfs", "NAFLD Fibrosis Score", round(nfs, 2), "",
            "Liver Fibrosis", st,
            {"cl-optimal": "F0–F2 (low)", "cl-borderline": "Indeterminate", "cl-high": "F3–F4 (advanced)"}[st],
            "A fatty-liver-specific fibrosis score (needs BMI). <−1.455 low, >0.676 advanced.",
            "Angulo et al., <em>Hepatology</em> 2007")
    ggt = g("ggt")
    waist = g("waist", "waist_circumference")
    if tg and bmi and ggt and waist and tg > 0 and ggt > 0:
        lp = (0.953 * _math.log(tg) + 0.139 * bmi + 0.718 * _math.log(ggt)
              + 0.053 * waist - 15.745)
        fli = _math.exp(lp) / (1 + _math.exp(lp)) * 100.0
        st = "cl-optimal" if fli < 30 else ("cl-high" if fli >= 60 else "cl-borderline")
        add("fli", "Fatty Liver Index (steatosis)", round(fli, 0), "/100",
            "Liver Fibrosis", st,
            {"cl-optimal": "Steatosis ruled out", "cl-borderline": "Indeterminate", "cl-high": "Steatosis likely"}[st],
            "A validated non-invasive predictor of hepatic steatosis (fatty liver) "
            "from TG, BMI, GGT and waist. <30 rules out, ≥60 rules in.",
            "Bedogni et al., <em>BMC Gastroenterol</em> 2006")


def _advanced_renal_acid_base(g, add, alb):
    """Renal & Acid–Base: albumin-corrected calcium and the anion gap."""
    # ── Renal & acid–base derived labs ──────────────────────────────────────
    ca = g("calcium")
    if ca and alb:
        cca = ca + 0.8 * (4.0 - alb)
        st = "cl-optimal" if 8.6 <= cca <= 10.3 else "cl-high"
        add("corr_ca", "Corrected Calcium", round(cca, 1), "mg/dL",
            "Renal & Acid–Base", st, "Albumin-adjusted",
            "Calcium corrected for albumin (the physiologically meaningful value "
            "when albumin is abnormal).",
            "Payne et al., <em>BMJ</em> 1973")
    na, cl, co2 = g("sodium"), g("chloride"), g("co2", "bicarbonate", "hco3")
    if na and cl and co2:
        ag = na - (cl + co2)
        st = "cl-optimal" if 8 <= ag <= 12 else "cl-high"
        add("anion_gap", "Anion Gap", round(ag, 0), "mmol/L",
            "Renal & Acid–Base", st, "Acid–base",
            "Na − (Cl + CO₂); a high gap flags a metabolic acidosis worth explaining.",
            "Standard clinical chemistry")


def _used_by_other_calculation(name: str) -> str:
    """What reads a lab name the biomarker table does not list: the PhenoAge inputs and the BMI the insulin-resistance index uses (E-797)."""
    from wellness.phenoage_inputs import ALIAS_TO_ID, BY_ID
    n = _normalize_key(name)
    if n in BY_ID or n in ALIAS_TO_ID:
        return "used by the PhenoAge biological-age calculation"
    if n == "bmi":
        return "used by the METS-IR insulin-resistance index"
    return ""


def _hormone_panel(labs, meta, sex, rows, markers=None) -> dict:
    from wellness.hormone_panel_labs import build
    calc = next((r["value"] for r in rows if r["id"] == "free_testosterone"), None)
    return build(labs, sex=sex, age=meta.get("age"), markers=markers, calculated_free_t_ng_dl=calc)


def analyze_clinical_bloodwork(labs: dict[str, float], snps_df=None,
                               meta: dict | None = None) -> dict:
    """Classify every supplied biomarker against clinical + optimal ranges,
    compute derived markers, add genotype-aware notes, and score each system."""
    meta = meta or {}
    sex = (meta.get("sex") or "").upper()[:1] or None
    # allow age supplied inside the labs JSON (numeric) if not in meta
    if "age" not in meta and "age" in labs:
        meta = {**meta, "age": labs["age"]}

    # map supplied labs → canonical ids
    vals: dict[str, float] = {}
    unrecognized: list[str] = []
    used_elsewhere: dict[str, str] = {}
    from wellness.hormone_panel_labs import IDS as _HORMONE_IDS
    for k, v in labs.items():
        cid = _ALIAS_TO_ID.get(k) or _lab_id_from_name(k)
        if cid:
            vals[cid] = v
        elif k in _HORMONE_IDS:
            continue                                          # read by the hormone panel below (E-797): interpreted, not unrecognized
        elif k not in ("age",):
            why = _used_by_other_calculation(k)
            if why:
                used_elsewhere[k] = why                       # E-797: a name a calculation uses is not "not used"
            else:
                unrecognized.append(k)

    derived = compute_derived_markers(vals, meta)
    all_vals = {**vals, **derived}

    rows: list[dict] = []
    unparseable: list[dict] = []
    for cid, value in all_vals.items():
        bm = _BM_BY_ID.get(cid)
        if not bm:
            continue
        # A NON-NUMERIC VALUE IS A REFUSAL, NOT A CRASH. classify_clinical
        # compares against the reference bounds, so a string reached
        # `value >= crit_hi` and raised TypeError -- aborting the whole
        # clinical panel, not merely that marker. One stray cell in a lab
        # file took the entire report down, and the traceback named the
        # comparison rather than the field.
        #
        # Recorded rather than dropped: a marker that could not be read is
        # a different thing from one that was not supplied, and the reader
        # is entitled to know which.
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            unparseable.append({"id": cid, "name": bm["name"],
                                "value": value,
                                "why": f"{type(value).__name__}, not a number"})
            continue
        if value != value or value in (float("inf"), float("-inf")):
            unparseable.append({"id": cid, "name": bm["name"],
                                "value": value, "why": "not finite"})
            continue
        status = classify_clinical(value, bm, sex)
        label, css, score, severity = _STATUS_META[status]
        (clo, chi), (olo, ohi) = _ranges_for(bm, sex)
        rows.append({
            "id": cid, "name": bm["name"], "unit": bm["unit"],
            "system": bm["system"], "value": value,
            "status": status, "status_label": label, "status_class": css,
            "score": score, "severity": severity,
            "clinical_low": clo, "clinical_high": chi,
            "optimal_low": olo, "optimal_high": ohi,
            "direction": bm["direction"], "desc": bm["desc"],
            "action": bm.get("high_action") if status in ("high", "critical_high", "borderline")
                       else (bm.get("low_action") if status in ("low", "critical_low") else ""),
            "genes": list(bm.get("genes", ())),
            "derived": cid in derived,
            "genotype_note": _genotype_note(cid, status, snps_df),
        })

    # group by system + score
    systems: list[dict] = []
    by_sys: dict[str, list[dict]] = {}
    for r in rows:
        by_sys.setdefault(r["system"], []).append(r)
    for sysname in SYSTEM_ORDER:
        members = by_sys.get(sysname)
        if not members:
            continue
        members.sort(key=lambda r: (-r["severity"], r["name"]))
        sys_score = round(sum(m["score"] for m in members) / len(members))
        n_flag = sum(1 for m in members if m["severity"] >= 2)
        systems.append({
            "system": sysname, "score": sys_score, "n_markers": len(members),
            "n_flagged": n_flag, "markers": members,
        })

    all_scored = [r for r in rows]
    overall = round(sum(r["score"] for r in all_scored) / len(all_scored)) if all_scored else None
    flags = sorted([r for r in rows if r["severity"] >= 2],
                   key=lambda r: (-r["severity"], r["name"]))
    optimal_ct = sum(1 for r in rows if r["status"] == "optimal")

    advanced = compute_advanced_indices(labs, derived, meta, snps_df=snps_df)

    return {
        "available": bool(rows),
        "n_markers": len(rows),
        "n_derived": len(derived),
        "n_optimal": optimal_ct,
        "n_flagged": len(flags),
        "overall_score": overall,
        "systems": systems,
        "flags": flags,
        "advanced": advanced,
        "unrecognized": unrecognized,
        "used_elsewhere": used_elsewhere,
        "hormone_panel": _hormone_panel(labs, meta, sex, rows),
        "unparseable": unparseable,
        "sex_used": sex,
        "age_used": meta.get("age"),
    }


def clinical_marker_value(bloodwork_result: Mapping[str, Any] | None,
                          marker_id: str) -> float | None:
    """One measured clinical marker's value, or None when it was not supplied.

    The value sits three levels down -- `clinical.systems[*].markers[*]`,
    keyed by `id` -- and a caller outside this module should not need that
    shape to read a number out of it. `resolve_age` in the life-stage
    playbook exists for the same reason and warns of the same hazard: marker
    values live under `clinical`, never at the top level, so a caller that
    guesses `result["egfr"]` receives None and misreads it as an absent
    bloodwork panel.

    None means NOT MEASURED, and downstream code must leave it as None. A
    marker that was never drawn is a different state from one that was drawn
    and sat inside its reference range; only the second is evidence.
    """
    clinical = (bloodwork_result or {}).get("clinical") or {}
    for system in clinical.get("systems") or ():
        for m in system.get("markers") or ():
            if m.get("id") == marker_id:
                v = m.get("value")
                return None if v is None else float(v)
    return None


# ── HTML rendering ───────────────────────────────────────────────────────────

def _esc(s) -> str:
    s = "" if s is None else str(s)
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


_BW_CSS = """
<style>
.bw-wrap { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
           color:#222; max-width: 1100px; margin: 24px auto; padding: 0 16px; }
.bw-wrap h1 { font-size: 1.6em; border-bottom: 2px solid #333; padding-bottom: 6px; }
.bw-summary { display:flex; gap:14px; flex-wrap:wrap; margin: 18px 0; }
.bw-stat { background:#f6f6f7; border:1px solid #ddd; border-radius:8px;
           padding:10px 14px; min-width:120px; }
.bw-stat .v { font-size:1.5em; font-weight:600; }
.bw-stat .l { font-size:0.8em; color:#666; text-transform:uppercase; letter-spacing:0.05em; }
table.bw { width:100%; border-collapse: collapse; margin-top:10px; font-size:0.92em; }
table.bw th, table.bw td { padding:8px 10px; border-bottom:1px solid #eee; vertical-align: top; }
table.bw th { text-align:left; background:#f9f9f9; }
.bw-confirmed { background:#e7f6ea; }
.bw-partial   { background:#fff7e0; }
.bw-diverged  { background:#fde4e4; }
.bw-verdict { font-weight:600; }
.bw-verdict.bw-confirmed { color:#2c7a30; }
.bw-verdict.bw-partial   { color:#a06800; }
.bw-verdict.bw-diverged  { color:#a32a2a; }
.bw-num { font-variant-numeric: tabular-nums; }
.bw-unmatched { color:#666; font-size:0.9em; margin-top:14px; }

/* ---- comprehensive clinical layer ---- */
.cl-hero { display:flex; gap:20px; align-items:center; flex-wrap:wrap;
           background:linear-gradient(135deg,#f8fafc,#eef2f7); border:1px solid #dde3ea;
           border-radius:14px; padding:18px 22px; margin:16px 0; }
.cl-score-ring { width:96px; height:96px; border-radius:50%; display:flex;
           align-items:center; justify-content:center; font-size:1.9em; font-weight:800;
           color:#fff; flex:0 0 auto; }
.cl-hero .cl-summary { flex:1; min-width:220px; }
.cl-hero h2 { border:none; margin:0 0 4px; font-size:1.35em; }
.cl-chips { display:flex; gap:8px; flex-wrap:wrap; margin-top:8px; }
.cl-chip { font-size:.8em; padding:3px 10px; border-radius:20px; background:#fff; border:1px solid #dde3ea; }
.cl-sys { border:1px solid #e3e7ec; border-radius:12px; margin:14px 0; overflow:hidden; }
.cl-sys-head { display:flex; align-items:center; gap:12px; padding:11px 16px;
           background:#f7f9fb; border-bottom:1px solid #e3e7ec; cursor:pointer; }
.cl-sys-head h3 { margin:0; font-size:1.05em; flex:1; }
.cl-sys-bar { width:120px; height:8px; border-radius:5px; background:#e6e9ee; overflow:hidden; }
.cl-sys-bar > div { height:100%; }
.cl-sys-score { font-weight:700; font-variant-numeric:tabular-nums; min-width:34px; text-align:right; }
table.cl { width:100%; border-collapse:collapse; font-size:0.9em; }
table.cl th, table.cl td { padding:8px 12px; border-bottom:1px solid #eef1f4; vertical-align:top; text-align:left; }
table.cl th { background:#fbfcfd; font-size:.82em; text-transform:uppercase; letter-spacing:.04em; color:#667; }
.cl-name { font-weight:600; } .cl-name .cl-derived { font-size:.7em; color:#8a94a3; font-weight:500;
           background:#eef2f7; border-radius:4px; padding:1px 5px; margin-left:6px; vertical-align:middle; }
.cl-badge { display:inline-block; font-size:.78em; font-weight:700; padding:2px 9px; border-radius:20px; white-space:nowrap; }
.cl-optimal   { background:#e7f6ea; color:#1a7f37; }
.cl-normal    { background:#eef2f7; color:#41505f; }
.cl-borderline{ background:#fff4d6; color:#8a6100; }
.cl-high, .cl-low { background:#fde4e4; color:#b3261e; }
.cl-critical  { background:#b3261e; color:#fff; }
.cl-ref { color:#78828e; font-size:.85em; }
.cl-note { margin-top:5px; font-size:.86em; color:#2b5f8e; background:#eef5fb;
           border-left:3px solid #7ab3e0; padding:5px 9px; border-radius:0 6px 6px 0; }
.cl-action { margin-top:4px; font-size:.86em; color:#444; }
.cl-track { position:relative; height:8px; border-radius:5px; background:#e9edf1; margin:6px 0 2px; }
.cl-opt-band { position:absolute; height:100%; background:#bfe6c8; border-radius:5px; }
.cl-dot { position:absolute; top:-3px; width:14px; height:14px; border-radius:50%;
          border:2px solid #fff; box-shadow:0 0 0 1px rgba(0,0,0,.15); transform:translateX(-50%); }
.cl-flags { background:#fff8f8; border:1px solid #f3d6d6; border-radius:12px; padding:6px 16px 12px; margin:14px 0; }
.cl-flags h3 { color:#b3261e; }
.cl-disclaimer { color:#7a828c; font-size:.82em; margin-top:8px; }
</style>
"""


def _score_color(score: int | None) -> str:
    if score is None:
        return "#8a94a3"
    if score >= 85:
        return "#1a7f37"
    if score >= 65:
        return "#8a6100"
    return "#b3261e"


def _range_text(r: dict) -> str:
    def fmt(lo, hi):
        if lo is not None and hi is not None:
            return f"{lo:g}–{hi:g}"
        if hi is not None:
            return f"&lt;{hi:g}"
        if lo is not None:
            return f"&gt;{lo:g}"
        return "—"
    clin = fmt(r["clinical_low"], r["clinical_high"])
    opt = fmt(r["optimal_low"], r["optimal_high"])
    return (f"<span class='cl-ref'>ref {clin} {_esc(r['unit'])}"
            f" · optimal {opt}</span>")


def _range_bar(r: dict) -> str:
    """A small track showing the optimal band + a dot at the measured value."""
    v = r["value"]
    lo = r["optimal_low"] if r["optimal_low"] is not None else r["clinical_low"]
    hi = r["optimal_high"] if r["optimal_high"] is not None else r["clinical_high"]
    # establish a display scale
    lo_ref = r["clinical_low"] if r["clinical_low"] is not None else (lo if lo is not None else 0)
    hi_ref = r["clinical_high"] if r["clinical_high"] is not None else (hi if hi is not None else v * 1.6 or 1)
    span_pts = [p for p in (lo_ref, hi_ref, lo, hi, v) if p is not None]
    tmin, tmax = min(span_pts), max(span_pts)
    pad = (tmax - tmin) * 0.18 or (abs(tmax) * 0.2 or 1)
    tmin -= pad
    tmax += pad
    if tmax <= tmin:
        return ""

    def pct(x):
        return max(0.0, min(100.0, 100 * (x - tmin) / (tmax - tmin)))

    band = ""
    if r["optimal_low"] is not None or r["optimal_high"] is not None:
        bl = pct(r["optimal_low"]) if r["optimal_low"] is not None else 0.0
        bh = pct(r["optimal_high"]) if r["optimal_high"] is not None else 100.0
        band = f"<div class='cl-opt-band' style='left:{bl:.1f}%;width:{max(0,bh-bl):.1f}%'></div>"
    dot_color = _STATUS_META[r["status"]][1]
    dot_bg = {"cl-optimal": "#1a7f37", "cl-normal": "#41505f", "cl-borderline": "#d29922",
              "cl-high": "#b3261e", "cl-low": "#b3261e", "cl-critical": "#7a0f0f"}.get(dot_color, "#41505f")
    return (f"<div class='cl-track'>{band}"
            f"<div class='cl-dot' style='left:{pct(v):.1f}%;background:{dot_bg}'></div></div>")


_ADV_BORDER = {"cl-optimal": "#3fb950", "cl-normal": "#8a94a3",
               "cl-borderline": "#d29922", "cl-high": "#f85149"}


def _has_phenoage(advanced: dict | None) -> bool:
    return bool((advanced or {}).get("biological_age"))


def _clock_clause(advanced: dict | None) -> str:
    """Only advertise the biological-age clock when it was actually computed."""
    return ("a mortality-calibrated biological-age clock plus "
            if _has_phenoage(advanced) else "")


def _phenotype_clause(advanced: dict | None) -> str:
    """Only point at the clock when there is one to point at."""
    if _has_phenoage(advanced):
        return ("; the PhenoAge clock above is your current phenotype, and "
                "when both point the same way the signal is stronger")
    return ""


def _bioage_gap_html(advanced: dict | None) -> str:
    """Say which markers the phenotypic-age clock is waiting on.

    Silence here is what made the metric look removed rather than incomplete:
    the clock needs all ten inputs, and a run missing one produced no clock and
    no explanation.
    """
    gap = (advanced or {}).get("biological_age_unavailable")
    if not gap or _has_phenoage(advanced):
        return ""
    missing = ", ".join(gap.get("missing") or [])
    return (
        '<div style="border-left:4px solid #c9a227;background:#fffdf5;'
        'padding:8px 12px;border-radius:0 6px 6px 0;margin:8px 0">'
        '<strong style="color:#8a6100">Phenotypic age (Levine PhenoAge) not '
        'calculated</strong>'
        f'<div style="color:#667;font-size:.85em;margin-top:3px">It requires all '
        f'ten inputs; missing: <strong>{_esc(missing)}</strong>. '
        'Add these to your lab file and it will be calculated. It cannot be '
        'derived from DNA.</div></div>')


def _svg_age_gauge(chrono: float, bio: float) -> str:
    """Horizontal gradient gauge: green (younger) → red (older), with a
    chronological tick and a biological-age marker."""
    lo, hi = chrono - 18, chrono + 18
    span = hi - lo

    def px(v):
        return 15 + 370 * max(0.0, min(1.0, (v - lo) / span))

    accel = bio - chrono
    bcol = "#1a7f37" if accel <= -1 else ("#b3261e" if accel >= 3 else "#8a6100")
    xc, xb = px(chrono), px(bio)
    return f"""
<svg viewBox="0 0 400 62" width="100%" style="max-width:520px;margin:8px 0" xmlns="http://www.w3.org/2000/svg">
  <defs><linearGradient id="agegrad" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#1a7f37"/><stop offset="0.5" stop-color="#d29922"/>
    <stop offset="1" stop-color="#b3261e"/></linearGradient></defs>
  <text x="15" y="12" font-size="9" fill="#8a94a3">younger</text>
  <text x="385" y="12" font-size="9" fill="#8a94a3" text-anchor="end">older</text>
  <rect x="15" y="20" width="370" height="12" rx="6" fill="url(#agegrad)" opacity="0.85"/>
  <line x1="{xc:.0f}" y1="16" x2="{xc:.0f}" y2="36" stroke="#41505f" stroke-width="2" stroke-dasharray="3,2"/>
  <text x="{xc:.0f}" y="50" font-size="9" fill="#41505f" text-anchor="middle">chrono {chrono:.0f}</text>
  <circle cx="{xb:.0f}" cy="26" r="9" fill="{bcol}" stroke="#fff" stroke-width="2"/>
  <text x="{xb:.0f}" y="61" font-size="10" font-weight="700" fill="{bcol}" text-anchor="middle">bio {bio:.1f}</text>
</svg>"""


def _svg_radar(systems: list[dict]) -> str:
    """Radar/spider chart of body-system health scores (0–100)."""
    pts = [(s["system"], s["score"]) for s in systems if s.get("score") is not None]
    n = len(pts)
    if n < 3:
        return ""
    cx = cy = 130
    R = 96
    poly = []
    axes = ""
    labels = ""
    for i, (name, score) in enumerate(pts):
        ang = -_math.pi / 2 + 2 * _math.pi * i / n
        r = R * max(0.0, min(100.0, score)) / 100.0
        px_, py_ = cx + r * _math.cos(ang), cy + r * _math.sin(ang)
        poly.append(f"{px_:.1f},{py_:.1f}")
        ex, ey = cx + R * _math.cos(ang), cy + R * _math.sin(ang)
        axes += f'<line x1="{cx}" y1="{cy}" x2="{ex:.1f}" y2="{ey:.1f}" stroke="#e3e7ec" stroke-width="1"/>'
        lx, ly = cx + (R + 14) * _math.cos(ang), cy + (R + 14) * _math.sin(ang)
        anchor = "middle" if abs(_math.cos(ang)) < 0.3 else ("start" if _math.cos(ang) > 0 else "end")
        short = name.split(" ")[0].split("&")[0][:9]
        labels += (f'<text x="{lx:.1f}" y="{ly:.1f}" font-size="8.5" fill="#5b6673" '
                   f'text-anchor="{anchor}" dominant-baseline="middle">{_esc(short)}</text>')
    rings = "".join(
        f'<circle cx="{cx}" cy="{cy}" r="{R*f:.0f}" fill="none" stroke="#eef1f4" stroke-width="1"/>'
        for f in (0.33, 0.66, 1.0))
    avg = sum(s for _, s in pts) / n
    col = "#1a7f37" if avg >= 80 else ("#b3261e" if avg < 65 else "#8a6100")
    return f"""
<svg viewBox="0 0 260 260" width="230" xmlns="http://www.w3.org/2000/svg">
  {rings}{axes}
  <polygon points="{' '.join(poly)}" fill="{col}" fill-opacity="0.18" stroke="{col}" stroke-width="2"/>
  {labels}
</svg>"""


def _sparkline(vals: list, color: str) -> str:
    ys = [v for _, v in vals]
    n = len(ys)
    mn, mx = min(ys), max(ys)
    rng = (mx - mn) or 1.0
    W, H, pad = 130, 34, 4
    pts = []
    for i, y in enumerate(ys):
        x = pad + (W - 2 * pad) * (i / (n - 1))
        yy = H - pad - (H - 2 * pad) * ((y - mn) / rng)
        pts.append((x, yy))
    poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    lx, ly = pts[-1]
    dots = "".join(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="1.5" fill="{color}" opacity=".45"/>'
                   for x, y in pts[:-1])
    return (f'<svg width="{W}" height="{H}" xmlns="http://www.w3.org/2000/svg">'
            f'<polyline points="{poly}" fill="none" stroke="{color}" stroke-width="2"/>'
            f'{dots}<circle cx="{lx:.1f}" cy="{ly:.1f}" r="3" fill="{color}"/></svg>')


def _render_trajectory(traj: dict | None) -> str:
    """Longitudinal view: sparklines + direction for each tracked metric."""
    if not traj or not traj.get("metrics"):
        return ""
    dates = traj["dates"]
    cards = ""
    for m in traj["metrics"]:
        col = "#1a7f37" if m["improving"] else "#b3261e"
        arrow = "▼" if m["delta"] < 0 else ("▲" if m["delta"] > 0 else "→")
        cards += (
            f'<div style="border:1px solid #e3e7ec;border-radius:8px;padding:10px 12px;'
            f'background:#fff;break-inside:avoid">'
            f'<div style="display:flex;justify-content:space-between;align-items:baseline">'
            f'<span style="font-weight:700;font-size:.9em">{_esc(m["label"])}</span>'
            f'<span style="color:{col};font-weight:700;font-size:.85em">{arrow} '
            f'{("+" if m["delta"]>0 else "")}{m["delta"]:g}{_esc(m["unit"])}</span></div>'
            f'<div style="margin:4px 0">{_sparkline(m["series"], col)}</div>'
            f'<div style="font-size:.78em;color:#8a94a3">'
            f'{m["first"]:g} → <strong style="color:{col}">{m["last"]:g}</strong> {_esc(m["unit"])}</div>'
            f'</div>')
    return f"""
    <section style="margin:8px 0">
      <h2 style="font-size:1.3em;border-bottom:2px solid #e3e8ee;padding-bottom:4px;color:#12467a">
        Trajectory Over Time <span style="font-size:.6em;color:#8a94a3;font-weight:400">
        · {traj['n_timepoints']} visits · {_esc(dates[0])} → {_esc(dates[-1])}</span></h2>
      <p style="color:#667;margin:6px 0 10px">How your biological age, health score, cardiovascular
      risk and key markers have moved across your panels. <span style="color:#1a7f37">Green</span> =
      improving, <span style="color:#b3261e">red</span> = worsening (direction-aware per marker).</p>
      <div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(200px,1fr));gap:10px">{cards}</div>
    </section>"""


_BA_SLIDERS = [
    ("albumin", "Albumin", 3.0, 5.5, 0.1, "g/dL"),
    ("creatinine", "Creatinine", 0.5, 2.0, 0.05, "mg/dL"),
    ("glucose", "Fasting glucose", 70, 180, 1, "mg/dL"),
    ("crp", "hs-CRP", 0.1, 15, 0.1, "mg/L"),
    ("lymph_pct", "Lymphocyte %", 10, 50, 1, "%"),
    ("mcv", "MCV", 75, 105, 1, "fL"),
    ("rdw", "RDW", 11, 18, 0.1, "%"),
    ("alp", "Alk. phosphatase", 30, 150, 1, "U/L"),
    ("wbc", "White blood cells", 3, 12, 0.1, "K/µL"),
]


def _render_bioage_simulator(inputs: dict | None) -> str:
    """An in-browser interactive PhenoAge calculator: drag the sliders and watch
    biological age recompute live (works in the HTML report; static in PDF)."""
    if not inputs:
        return ""
    rows = ""
    for key, label, mn, mx, step, unit in _BA_SLIDERS:
        val = inputs.get(key)
        if val is None:
            continue
        val = max(mn, min(mx, val))
        rows += (
            f'<div style="display:grid;grid-template-columns:130px 1fr 74px;gap:8px;'
            f'align-items:center;margin:5px 0;font-size:.86em">'
            f'<label style="color:#33404d">{label}</label>'
            f'<input type="range" id="ba_{key}" min="{mn}" max="{mx}" step="{step}" '
            f'value="{val}" oninput="baUpdate()" style="width:100%">'
            f'<span id="bav_{key}" style="text-align:right;font-variant-numeric:tabular-nums">'
            f'{val:g} <span style="color:#9aa4b0;font-size:.85em">{unit}</span></span></div>')
    age = inputs.get("age", 40)
    keys = [k for k, *_ in _BA_SLIDERS if inputs.get(k) is not None]
    js_keys = ",".join(f'"{k}"' for k in keys)
    return f"""
<div style="border:1px solid #dbe3ec;border-radius:12px;padding:14px 16px;margin:14px 0;
     background:linear-gradient(135deg,#f7fbff,#eef4fb)">
  <div style="font-weight:700;color:#12467a;font-size:1.05em">🎛️ Interactive biological-age simulator</div>
  <div style="color:#667;font-size:.85em;margin-bottom:8px">Drag any marker to its target and watch
  your biological age recompute live (uses the same Levine PhenoAge formula, in-browser).</div>
  <div style="display:flex;gap:18px;flex-wrap:wrap;align-items:center">
    <div style="flex:1;min-width:280px">{rows}</div>
    <div style="text-align:center;min-width:150px">
      <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Simulated bio-age</div>
      <div id="ba_out" style="font-size:2.6em;font-weight:800;color:#12467a">{inputs.get('age',0):.0f}</div>
      <div id="ba_delta" style="font-weight:700"></div>
      <div style="font-size:.75em;color:#9aa4b0">chronological {age:.0f}</div>
    </div>
  </div>
  <script>
  (function(){{
    var AGE={age}, KEYS=[{js_keys}];
    function phenoAge(v){{
      var alb=v.albumin*10, creat=v.creatinine*88.4017, glu=v.glucose/18.0182;
      var crp=Math.max(v.crp/10,1e-3), lncrp=Math.log(crp);
      var xb=-19.907 -0.0336*alb +0.0095*creat +0.1953*glu +0.0954*lncrp
        -0.0120*v.lymph_pct +0.0268*v.mcv +0.3306*v.rdw +0.00188*v.alp +0.0554*v.wbc +0.0804*AGE;
      var g=0.0076927;
      var m=1-Math.exp(-Math.exp(xb)*(Math.exp(120*g)-1)/g);
      m=Math.min(Math.max(m,1e-9),1-1e-9);
      return 141.50225 + Math.log(-0.00553*Math.log(1-m))/0.090165;
    }}
    window.baUpdate=function(){{
      var v={{age:AGE}};
      KEYS.forEach(function(k){{
        var el=document.getElementById("ba_"+k); v[k]=parseFloat(el.value);
        var s=document.getElementById("bav_"+k); if(s) s.firstChild.nodeValue=(v[k])+" ";
      }});
      // defaults for any missing marker so the formula stays valid
      ["albumin","creatinine","glucose","crp","lymph_pct","mcv","rdw","alp","wbc"].forEach(function(k){{
        if(v[k]===undefined) v[k]={{albumin:4.4,creatinine:1.0,glucose:90,crp:1.0,lymph_pct:30,mcv:90,rdw:13,alp:70,wbc:6}}[k];
      }});
      var pa=phenoAge(v), d=pa-AGE;
      var out=document.getElementById("ba_out"), del=document.getElementById("ba_delta");
      out.textContent=pa.toFixed(1);
      var col=d<=-1?"#1a7f37":(d>=3?"#b3261e":"#8a6100");
      out.style.color=col;
      del.textContent=(d>=0?"+":"")+d.toFixed(1)+" yr";
      del.style.color=col;
    }};
    baUpdate();
  }})();
  </script>
</div>"""


def _render_genetic_longevity(gl: dict | None,
                              advanced: dict | None = None) -> str:
    """Longevity-associated variants from the user's genome, alongside the clock.

    `advanced` is needed only so the closing sentence can point at the
    PhenoAge clock when one exists. It was previously read as a free variable
    from an enclosing scope that does not exist at call time, which raised
    NameError, aborted the whole bloodwork page, and -- because the biological
    age is read back out of that same `advanced` block -- made a working
    PhenoAge look like missing lab coverage.
    """
    if not gl or not gl.get("variants"):
        return ""
    lean_col = {"favorable": "#1a7f37", "adverse": "#b3261e",
                "mixed": "#8a6100", "neutral": "#8a94a3"}.get(gl["lean"], "#8a94a3")
    cards = ""
    for v in gl["variants"]:
        col = "#1a7f37" if v["favorable"] else "#b3261e"
        tag = "✓ favorable" if v["favorable"] else "✕ adverse"
        cards += (
            f'<div style="border:1px solid #e3e7ec;border-left:4px solid {col};border-radius:8px;'
            f'padding:9px 12px;background:#fff;break-inside:avoid">'
            f'<div style="display:flex;justify-content:space-between;gap:8px;align-items:baseline">'
            f'<span style="font-weight:700">{_esc(v["gene"])} <span style="color:#9aa4b0;'
            f'font-weight:400;font-size:.82em">{_esc(v["rsid"])} ({_esc(v["genotype"])})</span></span>'
            f'<span style="color:{col};font-weight:700;font-size:.8em">{tag}</span></div>'
            f'<div style="font-size:.82em;color:#4a5560;margin-top:3px">'
            f'<strong>{_esc(v["label"])}</strong> — {_esc(v["detail"])}</div></div>')
    return f"""
    <h3 style="margin:18px 0 4px">Genetics × Aging — longevity variants in your genome</h3>
    <div style="border-left:4px solid {lean_col};background:#f7f9fb;padding:8px 12px;border-radius:0 6px 6px 0;
         margin-bottom:8px"><strong style="color:{lean_col}">{_esc(gl['summary'])}</strong>
      <span style="color:#8a94a3;font-size:.85em"> ({gl['n_favorable']} favorable / {gl['n_adverse']} adverse
      of {len(gl['variants'])} tested)</span>
      <div style="color:#8a94a3;font-size:.8em;margin-top:2px">These are your inherited longevity
      lean{_phenotype_clause(advanced)}. Effect sizes are individually modest.</div></div>
    <div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(280px,1fr));gap:8px">{cards}</div>"""


def _render_advanced_section(advanced: dict | None) -> str:
    """Biological age + validated composite indices, each with its citation."""
    if not advanced:
        return ""
    if not advanced.get("available"):
        # THE EXPLANATION FOR ABSENCE MUST NOT BE GATED ON PRESENCE.
        # `available` is False when no composite index computed. PhenoAge
        # is frequently the only one, so when it refused this returned ""
        # and took the refusal banner with it -- the reader saw no clock
        # and no reason, which is indistinguishable from the feature not
        # existing. That is the silent failure this banner was written to
        # prevent, defeated by the guard above it.
        gap = _bioage_gap_html(advanced)
        if not gap:
            return ""
        return (
            '<section style="margin:8px 0 6px">'
            '<h2 style="font-size:1.35em;border-bottom:2px solid #e3e8ee;'
            'padding-bottom:4px;color:#12467a">Advanced Risk &amp; Aging '
            'Indices</h2>' + gap + '</section>')

    hero = ""
    bio = advanced.get("biological_age")
    if bio:
        col = {"cl-optimal": "#1a7f37", "cl-borderline": "#8a6100",
               "cl-high": "#b3261e"}.get(bio["status"], "#41505f")
        accel = bio["accel"]
        arrow = "▼" if accel < 0 else ("▲" if accel > 0 else "•")
        gauge = _svg_age_gauge(bio["chronological"], bio["phenoage"])
        mort = bio.get("mortality_10yr_pct")
        mort_html = ""
        if mort is not None:
            mort_html = (
                f'<div style="text-align:center;min-width:120px;padding:6px 10px">'
                f'<div style="font-size:1.9em;font-weight:800;color:{col}">{mort:.1f}%</div>'
                f'<div style="font-size:.74em;color:#8a94a3">estimated 10-year<br>mortality risk</div></div>')

        # Longevity levers simulator
        from core.provenance_labels import CALCULATED_FROM_PUBLISHED as _CALC
        levers = bio.get("levers") or []
        levers_html = ""
        if levers:
            maxc = max(v["years_cost"] for v in levers) or 1
            rows = ""
            for lev in levers:      # every lever (at most nine): the total below sums them all, so none may be left off (HV-68)
                w = 100 * lev["years_cost"] / maxc
                rows += (
                    f'<div style="display:flex;align-items:center;gap:8px;margin:4px 0;font-size:.86em">'
                    f'<div style="width:150px;color:#33404d">{_esc(lev["marker"])} '
                    f'<span style="color:#9aa4b0">{lev["current"]}→{lev["ideal"]}</span></div>'
                    f'<div style="flex:1;background:#eef1f4;border-radius:4px;height:12px;overflow:hidden">'
                    f'<div style="width:{w:.0f}%;height:100%;background:#b3261e;opacity:.75"></div></div>'
                    f'<div style="width:52px;text-align:right;font-weight:700;color:#b3261e">−{lev["years_cost"]:.1f} yr</div>'
                    f'</div>')
            rec = bio.get("recoverable_years", 0)
            levers_html = (
                f'<div style="margin-top:12px;border-top:1px solid #e3e8ee;padding-top:10px">'
                f'<div style="font-weight:700;color:#12467a">🧪 Longevity levers — up to '
                f'<span style="color:#b3261e">{rec:.1f} biological years</span> recoverable</div>'
                f'<div style="color:#8a94a3;font-size:.8em;margin-bottom:6px">Counterfactual: '
                f'the biological-age cost of each marker vs its optimal value (holding others fixed). '
                f'<strong>{_esc(_CALC)}</strong> <small>Levine 2018 PhenoAge coefficients, each marker moved to its optimal value with the others held fixed</small></div>'
                f'{rows}</div>')

        hero = f"""
        <div class="cl-hero" style="border:1.5px solid {col};display:block">
          <div style="display:flex;gap:18px;align-items:center;flex-wrap:wrap">
            <div class="cl-score-ring" style="background:{col}">{bio['phenoage']:.0f}</div>
            <div style="flex:1;min-width:240px">
              <h2 style="border:none;margin:0">Biological Age — {bio['phenoage']:.1f} years</h2>
              <div style="font-size:1.05em;color:{col};font-weight:700;margin:2px 0">
                {arrow} {accel:+.1f} years vs your chronological age of {bio['chronological']:.0f}</div>
              <div style="color:#556;line-height:1.5">{bio['interp']}</div>
            </div>
            {mort_html}
          </div>
          {gauge}
          {levers_html}
          <div style="color:#8a94a3;font-size:.78em;margin-top:6px">Levine PhenoAge —
            a 9-biomarker mortality-calibrated clock (units SI-converted per the paper).</div>
        </div>"""

    groups_html = ""
    for gname in advanced.get("groups", []):
        if gname == "Biological Age":
            continue
        members = [i for i in advanced["indices"] if i["group"] == gname]
        if not members:
            continue
        cards = ""
        for i in members:
            border = _ADV_BORDER.get(i["status"], "#8a94a3")
            cards += f"""
            <div style="border:1px solid #e3e7ec;border-left:4px solid {border};
                border-radius:8px;padding:11px 13px;background:#fff;break-inside:avoid">
              <div style="display:flex;justify-content:space-between;gap:8px;align-items:baseline;flex-wrap:wrap">
                <span style="font-weight:700">{_esc(i['name'])}</span>
                <span class="cl-badge {i['status']}">{_esc(i['status_label'])}</span>
              </div>
              <div style="font-size:1.5em;font-weight:800;margin:3px 0;color:#1a1f26">
                {_esc(i['value'])} <span style="font-size:.5em;color:#8a94a3;font-weight:600">{_esc(i['unit'])}</span></div>
              <div style="font-size:.88em;color:#4a5560;line-height:1.45">{i['interp']}</div>
              <div style="font-size:.75em;color:#9aa4b0;margin-top:5px">📖 {i['citation']}</div>
            </div>"""
        groups_html += (
            f'<h3 style="margin:16px 0 6px">{_esc(gname)}</h3>'
            f'<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(280px,1fr));gap:10px">{cards}</div>')

    sim_html = _render_bioage_simulator(bio.get("inputs") if bio else None)
    genetic_html = _render_genetic_longevity(
        advanced.get("genetic_longevity"), advanced)
    return f"""
    <section style="margin:8px 0 6px">
      <h2 style="font-size:1.35em;border-bottom:2px solid #e3e8ee;padding-bottom:4px;color:#12467a">
        Advanced Risk &amp; Aging Indices <span style="font-size:.6em;color:#8a94a3;font-weight:400">
        · {advanced['n_indices']} validated composite scores</span></h2>
      <p style="color:#667;margin:6px 0 10px">Multi-marker indices from the published literature —
      {_clock_clause(advanced)}cardiovascular, insulin-resistance,
      inflammation and liver-fibrosis scores. Each is cited to its source paper.</p>
      {hero}
      {_bioage_gap_html(advanced)}
      {sim_html}
      {genetic_html}
      {groups_html}
    </section>"""


def _reported_text(m: dict) -> str:
    """A converted value's line: the value and unit the report itself printed."""
    rep = m.get("as_reported")
    if not rep:
        return ""
    shown = f"{float(rep['value']):g} {rep['unit']}"
    return f"<span class='cl-ref'>reported as {_esc(shown)}</span><br>"


def _render_hormone_panel(panel) -> str:
    """The measured hormone-panel rows (E-797): value, interval and its source, decisions, and the calculated free-testosterone check."""
    if not panel or not panel.get("available"):
        return ""
    lab = {"within": "Within the interval", "below": "Below the interval", "above": "Above the interval", "no_interval": "No interval applied"}
    rows = ""
    for r in panel["rows"]:
        iv = f"{_esc(r['interval'])} <span style='color:#8a94a3'>({_esc(r['interval_source'])})</span>" if r.get("interval") else "—"
        note = _esc(r.get("note") or "") + (" Unit assumed (the file stated none)." if r.get("unit_assumed") else "")
        rows += (f"<tr><td>{_esc(r['name'])}</td><td>{r['value']:g} {_esc(r['unit'])}</td><td>{iv}</td><td>{lab[r['status']]}</td><td>{note}</td></tr>")
    dec = "".join(f"<p class='bw-hormone-decision'>{_esc(d['text'])}</p>" for d in panel.get("decisions", []))
    chk = panel.get("check")
    chk_html = (f"<p class='bw-hormone-check'>Free testosterone: measured {chk['measured_ng_dl']:g} ng/dL, calculated from total testosterone and SHBG "
                f"{chk['calculated_ng_dl']:g} ng/dL (ratio {chk['ratio']:g}). {_esc(chk['text'])}</p>") if chk else ""
    return ("<details class='cl-sys' open><summary class='cl-sys-head'><h3>Measured hormone panel</h3></summary>"
            "<table class='cl'><tr><th>Analyte</th><th>Value</th><th>Interval</th><th>Status</th><th>Note</th></tr>" + rows + "</table>"
            + dec + chk_html + f"<p class='cl-disclaimer'>{_esc(panel.get('limits', ''))}</p></details>")


def _render_clinical_section(clinical: dict) -> str:
    if not clinical or not clinical.get("available"):
        return ""
    overall = clinical.get("overall_score")
    ring = (f"<div class='cl-score-ring' style='background:{_score_color(overall)}'>"
            f"{overall if overall is not None else '—'}</div>")
    radar = _svg_radar(clinical.get("systems", []))
    radar_html = (f'<div style="text-align:center"><div style="font-size:.75em;color:#8a94a3;'
                  f'text-transform:uppercase;letter-spacing:.04em;margin-bottom:2px">System scores</div>'
                  f'{radar}</div>') if radar else ""
    hero = f"""
    <div class="cl-hero">
      {ring}
      <div class="cl-summary">
        <h2>Comprehensive Blood Panel</h2>
        <div style="color:#556">Each biomarker scored against standard clinical ranges and tighter
        functional/optimal targets, grouped by body system, with calculated markers and your own
        genotype folded in.</div>
        <div class="cl-chips">
          <span class="cl-chip"><strong>{clinical['n_markers']}</strong> markers</span>
          <span class="cl-chip"><strong>{clinical['n_derived']}</strong> calculated</span>
          <span class="cl-chip" style="color:#1a7f37"><strong>{clinical['n_optimal']}</strong> optimal</span>
          <span class="cl-chip" style="color:#b3261e"><strong>{clinical['n_flagged']}</strong> flagged</span>
        </div>
      </div>
      {radar_html}
    </div>
    """

    # priority flags
    flags_html = ""
    if clinical["flags"]:
        items = ""
        for f in clinical["flags"][:12]:
            note = f"<div class='cl-note'>🧬 {_esc(f['genotype_note'])}</div>" if f.get("genotype_note") else ""
            action = f"<div class='cl-action'>{_esc(f['action'])}</div>" if f.get("action") else ""
            items += (f"<div style='margin:9px 0'><span class='cl-badge {f['status_class']}'>"
                      f"{_esc(f['status_label'])}</span> <strong>{_esc(f['name'])}</strong> "
                      f"<span class='bw-num'>{_esc(f['value'])} {_esc(f['unit'])}</span> "
                      f"{_range_text(f)}{action}{note}</div>")
        flags_html = f"<div class='cl-flags'><h3>⚑ Priority — out-of-range markers</h3>{items}</div>"

    # per-system panels
    sys_html = ""
    for s in clinical["systems"]:
        rows = ""
        for m in s["markers"]:
            note = f"<div class='cl-note'>🧬 {_esc(m['genotype_note'])}</div>" if m.get("genotype_note") else ""
            action = f"<div class='cl-action'>{_esc(m['action'])}</div>" if m.get("action") else ""
            derived_tag = "<span class='cl-derived'>calculated</span>" if m["derived"] else ""
            rows += f"""
            <tr>
              <td style="width:34%"><span class="cl-name">{_esc(m['name'])}{derived_tag}</span>
                  <div style="color:#8a94a3;font-size:.82em">{_esc(m['desc'])}</div></td>
              <td style="width:16%" class="bw-num"><strong>{_esc(m['value'])}</strong> {_esc(m['unit'])}<br>
                  {_reported_text(m)}{_range_text(m)}</td>
              <td style="width:18%"><span class="cl-badge {m['status_class']}">{_esc(m['status_label'])}</span>
                  {_range_bar(m)}</td>
              <td>{action}{note}{'' if (action or note) else '<span style=color:#aeb6c0>—</span>'}</td>
            </tr>"""
        col = _score_color(s["score"])
        sys_html += f"""
        <details class="cl-sys" open>
          <summary class="cl-sys-head">
            <h3>{_esc(s['system'])}</h3>
            <span style="color:#8a94a3;font-size:.85em">{s['n_flagged']} flagged / {s['n_markers']}</span>
            <div class="cl-sys-bar"><div style="width:{s['score']}%;background:{col}"></div></div>
            <span class="cl-sys-score" style="color:{col}">{s['score']}</span>
          </summary>
          <table class="cl">
            <tr><th>Biomarker</th><th>Value / range</th><th>Status</th><th>What it means / action</th></tr>
            {rows}
          </table>
        </details>"""

    unrec = _render_hormone_panel(clinical.get("hormone_panel"))
    if clinical.get("used_elsewhere"):
        unrec += ("<p class='bw-used'>Supplied values the biomarker table does not list but another calculation uses: "
                  + "; ".join(f"{_esc(k)} ({_esc(v)})" for k, v in clinical["used_elsewhere"].items()) + ".</p>")
    if clinical.get("unrecognized"):
        unrec += (f"<p class='bw-unmatched'>Supplied values not recognized as biomarkers: "
                  f"{', '.join(_esc(u) for u in clinical['unrecognized'])}.</p>")

    return (hero + flags_html + sys_html + unrec +
            "<p class='cl-disclaimer'>Reference and optimal ranges are typical adult values and "
            "vary by lab, assay, age and sex. This is educational, not a diagnosis — discuss "
            "abnormal or borderline results with your clinician.</p>")


def render_bloodwork_html(result: Mapping[str, Any], file_label: str = "") -> str:
    """Render the bloodwork analysis as a standalone HTML document: the
    comprehensive clinical panel first, then the genetic-prediction comparison."""
    clinical_dict = result.get("clinical") or {}
    advanced_html = _render_advanced_section(clinical_dict.get("advanced"))
    trajectory_html = _render_trajectory(clinical_dict.get("trajectory"))
    clinical_html = (trajectory_html + advanced_html
                     + _render_clinical_section(result.get("clinical")))

    gene_header = (
        "<h1 style='margin-top:34px'>Genetic-Prediction Comparison</h1>"
        "<p style='color:#666'>How your measured labs line up with your "
        "<em>polygenic</em> (PheWAS) predictions — a different lens from the "
        "clinical ranges above.</p>"
    ) if clinical_html else ""

    if result.get("status") == "no_phewas":
        body = gene_header + (
            f"<p>PheWAS predictions weren't available, so the genetic-comparison "
            f"layer is skipped. The comprehensive clinical panel above covers all "
            f"{result['n_labs_supplied']} supplied values.</p>"
        )
    elif not result.get("rows"):
        body = gene_header + (
            f"<p>None of the {result['n_labs_supplied']} supplied lab values matched "
            f"a scored PheWAS biomarker.</p>"
        )
    else:
        rows_html = []
        for r in result["rows"]:
            rows_html.append(f"""
              <tr class="{r['verdict_class']}">
                <td><strong>{_esc(r['trait'])}</strong><br>
                    <span style="color:#777;font-size:0.85em">{_esc(r['category'])}</span></td>
                <td class="bw-num">{_esc(r['predicted'])} {_esc(r['unit'])}<br>
                    <span style="color:#777;font-size:0.85em">{_esc(r['predicted_tier'])}</span>
                    {f'<br><span style="color:#999;font-size:0.78em">genetic coverage {r["callability_pct"]:.0f}% ({r.get("n_used",0)} SNPs)</span>' if r.get('callability_pct') else ''}</td>
                <td class="bw-num">{_esc(r['actual'])} {_esc(r['unit'])}<br>
                    <span style="color:#777;font-size:0.85em">{_esc(r['actual_tier'])}</span></td>
                <td class="bw-num">{r['delta_abs']:+.2f}<br>
                    <span style="color:#777;font-size:0.85em">{r['delta_sd']:+.2f} SD</span></td>
                <td class="bw-verdict {r['verdict_class']}">{_esc(r['verdict'])}</td>
                <td>{_esc(r['interpretation'])}</td>
              </tr>
            """)
        body = gene_header + _GENE_HOWTO_HTML + f"""
          <div class="bw-summary">
            <div class="bw-stat"><div class="v">{result['n_matched']}</div>
                <div class="l">Compared</div></div>
            <div class="bw-stat"><div class="v" style="color:#2c7a30">{result['n_confirmed']}</div>
                <div class="l">Confirmed</div></div>
            <div class="bw-stat"><div class="v" style="color:#a06800">{result['n_partial']}</div>
                <div class="l">Partial</div></div>
            <div class="bw-stat"><div class="v" style="color:#a32a2a">{result['n_diverged']}</div>
                <div class="l">Diverged</div></div>
            <div class="bw-stat"><div class="v">{result['accuracy_pct']}%</div>
                <div class="l">Accuracy</div></div>
          </div>
          <table class="bw">
            <tr>
              <th>Biomarker</th><th>Predicted (genetics)</th><th>Actual (lab)</th>
              <th>Δ</th><th>Verdict</th><th>Interpretation</th>
            </tr>
            {''.join(rows_html)}
          </table>
        """
        if result.get("unmatched"):
            body += (
                f"<p class='bw-unmatched'>Supplied labs not matched to a scored "
                f"genetic prediction: {', '.join(_esc(u) for u in result['unmatched'])}.</p>"
            )
    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Comprehensive Blood Work Analysis{(' — ' + _esc(file_label)) if file_label else ''}</title>
{_BW_CSS}</head><body><div class="bw-wrap">
<h1>Comprehensive Blood Work Analysis</h1>
<p style="color:#666">{_esc(result.get('notes',''))}</p>
{clinical_html}
{body}
</div></body></html>"""


# Genetic-comparison explainer (attached to the genetic section, not the top).
_GENE_HOWTO_HTML = """
<details style="background:#f6f6f7;border:1px solid #ddd;border-radius:8px;
                padding:10px 14px;margin:12px 0;">
  <summary style="cursor:pointer;font-weight:600">
    How to read this table — what "Diverged" really means
  </summary>
  <p style="margin-top:10px;color:#444">
    Polygenic predictions built from common GWAS variants typically explain
    only <strong>5–20% of the variance</strong> in any single biomarker. The
    remaining 80–95% is driven by diet, exercise, sleep, medications, illness,
    age, sex, season, and chance. The thresholds used here are calibrated to
    that reality:
  </p>
  <ul style="color:#444">
    <li><strong>Confirmed</strong> (|Δ| &le; 0.75 SD) — measured value sits well
        within where genetics alone would predict.</li>
    <li><strong>Partial</strong> (|Δ| &le; 1.5 SD) — small lifestyle / environmental
        contribution on top of genetics.</li>
    <li><strong>Diverged</strong> (|Δ| &gt; 1.5 SD) — large non-genetic driver
        dominating; investigate diet, training, medication, stress, illness.
        This is the most actionable row in the table.</li>
  </ul>
  <p style="color:#444">
    "Diverged" never means the genetic prediction is <em>wrong</em> — it means
    a real-world driver is overriding it. That driver is what's modifiable.
  </p>
</details>
"""
