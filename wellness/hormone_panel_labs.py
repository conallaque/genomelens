# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The measured hormone-panel analytes the bloodwork ingest recognizes and the clinical panel had left out: LH, FSH, prolactin, measured free and measured
bioavailable testosterone (E-797, 2026-12-05).

Layer: wellness. Consumer: `wellness.bloodwork.analyze_clinical_bloodwork` (attaches `clinical["hormone_panel"]`) and `_render_clinical_section` (prints it).

THE DEFECT. `wellness/hormone_markers.py` recognizes these names at ingest, and `core/biomarkers.py` had no entry for them, so the run log and the page said they "matched no
biomarker and were not used": they were read and interpreted nowhere, while the page printed a free testosterone calculated from total testosterone and SHBG beside the measured one it
discarded.

THE RULE. Each value is shown with its unit and compared with, in order: (1) the interval the laboratory printed beside the value, when the ingest carried one (it is the authority for
that assay; `MarkerValue.laboratory_status`); (2) otherwise a published adult interval, only where one applies to this sex, age and assay: the Mayo Clinic Laboratories test catalog
(Mayo-derived intervals, read 2026-12-05) for prolactin (both sexes, 18 years and older), LH and FSH (adult males: females' intervals depend on the cycle phase or menopause, which
a lab file has no field for, so a female value is shown with Mayo's phase table named and is not classified), and free and bioavailable testosterone (adult males by age; a measured free
value from a direct immunoassay is a different quantity from the calculated one the interval describes, so it is not compared). Where no interval applies the value is shown as such.
The measured free testosterone is also set beside the program's calculated estimate (total testosterone and SHBG), kept as a check and never replaced by it.

DECISIONS, and only those a published source states. A man with total testosterone below the adult interval (Mayo, 240-950 ng/dL, 19 years and older) and an LH or FSH reading gets the
published reading of the pattern: raised gonadotropins with low testosterone point to primary (testicular) failure, low or low-normal ones to secondary or tertiary (pituitary or
hypothalamic) disease (Mayo Clinic Laboratories test interpretation; Endocrine Society guideline, Bhasin 2018, PMID 29562364, which says to measure LH and FSH to tell them apart).
A prolactin above its interval is flagged to be repeated and to have other causes explored (Mayo; Endocrine Society, Melmed 2011, PMID 21296991). None of this is a diagnosis or a
dose; every line says to discuss the result with a clinician.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

SOURCE = "Mayo Clinic Laboratories test catalog (Mayo-derived intervals), read 2026-12-05"
URLS = {"prolactin": "https://www.mayocliniclabs.com/test-catalog/overview/85670",
        "lh": "https://www.mayocliniclabs.com/test-catalog/overview/602752",
        "fsh": "https://www.mayocliniclabs.com/test-catalog/overview/602753",
        "testosterone_free": "https://www.mayocliniclabs.com/test-catalog/overview/83686",
        "testosterone_bioavailable": "https://www.mayocliniclabs.com/test-catalog/overview/83686"}
NAMES = {"lh": "LH", "fsh": "FSH", "prolactin": "Prolactin", "testosterone_free": "Free testosterone (measured)",
         "testosterone_bioavailable": "Bioavailable testosterone (measured)"}
#: the unit each name is read in when the file carries none: the ingest's canonical unit (`wellness.hormone_markers.HORMONE_MARKERS`)
CANONICAL_UNIT = {"lh": "mIU/mL", "fsh": "mIU/mL", "prolactin": "ng/mL", "testosterone_free": "pg/mL", "testosterone_bioavailable": "ng/dL"}
IDS = tuple(NAMES)
TOTAL_T_LOW_MALE = 240.0       # Mayo: total testosterone, males 19 years and older, 240-950 ng/dL
_PRL = {"M": (4.0, 15.2), "F": (4.8, 23.3)}                      # ng/mL, 18 years and older
_GONADOTROPIN_M = {"lh": (1.3, 9.6), "fsh": (1.2, 15.8)}         # IU/L, males over 18 years
_FEMALE_PHASES = {"lh": "premenopausal follicular 1.9-14.6, midcycle 12.2-118.0, luteal 0.7-12.9; postmenopausal 5.3-65.4 IU/L",
                  "fsh": "premenopausal follicular 2.9-14.6, midcycle 4.7-23.2, luteal 1.4-8.9; postmenopausal 16.0-157.0 IU/L"}
#: free testosterone, adult males, ng/dL, by lower bound of the five-year age band (Mayo), and bioavailable by decade
_FREE_M = {20: (5.25, 20.7), 25: (5.05, 19.8), 30: (4.85, 19.0), 35: (4.65, 18.1), 40: (4.46, 17.1), 45: (4.26, 16.4), 50: (4.06, 15.6), 55: (3.87, 14.7),
           60: (3.67, 13.9), 65: (3.47, 13.0), 70: (3.28, 12.2), 75: (3.08, 11.3), 80: (2.88, 10.5), 85: (2.69, 9.61), 90: (2.49, 8.76), 95: (2.29, 7.91)}
_BIOAVAIL_M = {20: (83.0, 257.0), 30: (72.0, 235.0), 40: (61.0, 213.0), 50: (50.0, 190.0), 60: (40.0, 168.0)}
_TO_NG_DL = {"free": {"pg/ml": 0.1, "ng/dl": 1.0, "nmol/l": 28.84, "pmol/l": 0.02884}, "bio": {"ng/dl": 1.0, "nmol/l": 28.84}}
_PRL_UNITS = {"ng/ml": 1.0, "ug/l": 1.0, "mcg/l": 1.0}
_GN_UNITS = {"miu/ml": 1.0, "iu/l": 1.0, "u/l": 1.0}


def _sex(sex: Any) -> str | None:
    s = str(sex or "").strip().upper()[:1]
    return s if s in ("M", "F") else None


def _band(table: dict[int, tuple[float, float]], age: float | None, upper: float | None = None) -> tuple[float, float] | None:
    """The interval of the age band holding `age`; None below the first band or at or above `upper` (the first age with no published interval)."""
    if age is None or age < min(table) or (upper is not None and age >= upper):
        return None
    return table[max(k for k in table if k <= age)]


def _unit_factor(table: Mapping[str, float], unit: str | None) -> float | None:
    return table.get(str(unit or "").strip().lower().replace("µ", "u"), None) if unit else 1.0


def _value_in(cid: str, value: float, unit: str | None) -> tuple[float | None, str, str]:
    """(value in the unit the published interval uses, that unit, a note when the unit was not understood)."""
    if cid == "prolactin":
        f = _unit_factor(_PRL_UNITS, unit)
        return (value * f if f is not None else None), "ng/mL", ("" if f is not None else f"unit {unit!r} not understood")
    if cid in ("lh", "fsh"):
        f = _unit_factor(_GN_UNITS, unit)
        return (value * f if f is not None else None), "IU/L", ("" if f is not None else f"unit {unit!r} not understood")
    f = _unit_factor(_TO_NG_DL["free" if cid == "testosterone_free" else "bio"], unit)
    return (value * f if f is not None else None), "ng/dL", ("" if f is not None else f"unit {unit!r} not understood")


def _interval(cid: str, sex: str | None, age: float | None, method: str | None) -> tuple[tuple[float, float] | None, str]:
    """(published interval for this sex, age and assay, or None) and a sentence saying why none applies."""
    if cid == "prolactin":
        return (_PRL[sex], "") if sex else (None, "sex not recorded; the prolactin interval differs by sex")
    if cid in ("lh", "fsh"):
        if sex == "M":
            return _GONADOTROPIN_M[cid], ""
        if sex == "F":
            return None, f"an interval for a woman depends on the cycle phase or menopause, which a lab file has no field for (Mayo: {_FEMALE_PHASES[cid]})"
        return None, "sex not recorded"
    if sex != "M":
        return None, "the published adult interval used here is for men; none is applied" if sex == "F" else "sex not recorded"
    if cid == "testosterone_free":
        if str(method or "").lower() == "direct":
            return None, "a direct-immunoassay free testosterone is a different quantity from the calculated one the published interval describes; no interval is applied"
        return (_band(_FREE_M, age), "") if _band(_FREE_M, age) else (None, "age not recorded or outside the published adult bands")
    b = _band(_BIOAVAIL_M, age, 70)
    return (b, "") if b else (None, "age not recorded or outside the published bands (20-69 years)")


def _row(cid: str, value: float, unit: str | None, sex: str | None, age: float | None, marker: Any) -> dict[str, Any]:
    cval, cunit, unote = _value_in(cid, value, unit or CANONICAL_UNIT[cid])
    method = getattr(marker, "assay_method", None) if marker is not None else None
    lab_lo = getattr(marker, "reference_low", None) if marker is not None else None
    lab_hi = getattr(marker, "reference_high", None) if marker is not None else None
    row: dict[str, Any] = {"id": cid, "name": NAMES[cid], "value": value, "unit": unit or CANONICAL_UNIT[cid], "unit_assumed": unit is None,
                           "assay_method": method, "status": "no_interval", "interval": None, "interval_source": "", "note": unote, "url": URLS[cid]}
    if lab_lo is not None or lab_hi is not None:
        lo_s = f"{lab_lo:g}" if lab_lo is not None else "…"
        hi_s = f"{lab_hi:g}" if lab_hi is not None else "…"
        st = marker.laboratory_status().replace("_source_range", "").replace("_", " ")
        row.update(status={"within": "within", "below": "below", "above": "above"}.get(st, "no_interval"), interval=f"{lo_s}–{hi_s} {unit or ''}".strip(),
                   interval_source="the laboratory's own interval, printed beside the value")
        return row
    if cval is None:
        return row
    iv, why = _interval(cid, sex, age, method)
    if iv is None:
        row["note"] = (row["note"] + "; " if row["note"] else "") + why
        return row
    lo, hi = iv
    row.update(status="below" if cval < lo else ("above" if cval > hi else "within"), interval=f"{lo:g}–{hi:g} {cunit}", interval_source=SOURCE,
               value_in_interval_unit=round(cval, 3))
    return row


def _decisions(rows: list[dict[str, Any]], sex: str | None, total_t: float | None) -> list[dict[str, str]]:
    by = {r["id"]: r for r in rows}
    out: list[dict[str, str]] = []
    pr = by.get("prolactin")
    if pr and pr["status"] == "above":
        out.append({"id": "prolactin_high", "text": ("Prolactin is above its interval: repeat it to confirm, and explore other causes (medicines that block dopamine, pregnancy, an underactive thyroid, "
                    "kidney disease, or macroprolactin, an inactive form some assays count) before reading it as a pituitary finding. A prolactin above about 250 ng/mL suggests a "
                    "macroadenoma and above 500 ng/mL is diagnostic of a macroprolactinoma (Mayo Clinic Laboratories; Endocrine Society guideline, Melmed 2011, PMID 21296991). "
                    "Discuss the result with a clinician.")})
    gon = [by[k] for k in ("lh", "fsh") if k in by and by[k]["status"] in ("above", "below", "within")]
    if sex == "M" and total_t is not None and total_t < TOTAL_T_LOW_MALE and gon:
        high = any(g["status"] == "above" for g in gon)
        text = ("Total testosterone is below the adult male interval (240-950 ng/dL, Mayo Clinic Laboratories) and " +
                ("LH or FSH is raised: that pattern points to primary (testicular) failure. " if high else
                 "LH and FSH are not raised: low testosterone with low or normal gonadotropins points to secondary or tertiary (pituitary or hypothalamic) disease. ") +
                "The Endocrine Society guideline (Bhasin 2018, PMID 29562364) says to measure LH and FSH to tell them apart and to confirm a low testosterone with a repeat morning "
                "measurement. This is a pattern, not a diagnosis: discuss it with a clinician.")
        out.append({"id": "gonadal_axis_pattern", "text": text})
    return out


def build(labs: Mapping[str, Any], *, sex: Any = None, age: Any = None, markers: Mapping[str, Any] | None = None,
          calculated_free_t_ng_dl: float | None = None) -> dict[str, Any]:
    """The panel rows for the five names present in `labs`, their decisions, and the free-testosterone check. Empty when the file holds none of them."""
    s = _sex(sex)
    try:
        a = float(age) if age is not None else None
    except (TypeError, ValueError):
        a = None
    rows = []
    for cid in IDS:
        v = labs.get(cid)
        if isinstance(v, bool) or not isinstance(v, int | float) or v != v:
            continue
        m = (markers or {}).get(cid)
        rows.append(_row(cid, float(v), getattr(m, "unit", None) if m is not None else None, s, a, m))
    if not rows:
        return {"available": False, "rows": [], "decisions": [], "check": None}
    tt = labs.get("testosterone")
    total_t = float(tt) if isinstance(tt, int | float) and not isinstance(tt, bool) else None
    check = None
    free = next((r for r in rows if r["id"] == "testosterone_free"), None)
    if free is not None and calculated_free_t_ng_dl:
        cv, _u, _n = _value_in("testosterone_free", free["value"], free["unit"])
        if cv is not None:
            check = {"measured_ng_dl": round(cv, 2), "calculated_ng_dl": round(float(calculated_free_t_ng_dl), 2),
                     "ratio": round(cv / float(calculated_free_t_ng_dl), 2),
                     "text": ("The measured free testosterone is kept and the calculated estimate (total testosterone and SHBG) is shown beside it as a check; they are different "
                              "quantities (assay method, binding assumptions) and are never converted into one another.")}
    return {"available": True, "rows": rows, "decisions": _decisions(rows, s, total_t), "check": check, "source": SOURCE,
            "limits": "Reference intervals are assay-, sex- and age-specific; the laboratory's own interval is used when the file carries it. Educational, not a diagnosis."}


__all__ = ["IDS", "NAMES", "build"]
