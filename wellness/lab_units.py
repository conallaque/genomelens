# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Units for every laboratory marker in the biomarker catalog, and the conversions between them.

Layer: wellness (lab data). Read by `wellness.bloodwork.convert_units` (units a JSON file declares), by
`wellness.bloodwork_ingest` (the unit printed on a PDF or health-record row) and by `wellness.supplements.lab_driven`
(each supplement rule's threshold is in one unit). One table, so the three cannot disagree. It began with the six
markers the supplement rules read (D2) and was extended to every catalog marker (D2b, 2026-11-22, decided by the
coordinator on the project's delegation: reading a PDF glucose in mmol/L as mg/dL is a safety defect).

THE CANONICAL UNIT IS THE BIOMARKER CATALOG'S (`core.biomarkers`), the unit every clinical range, every calculated
marker and every rule threshold is written in. A value is handed on in that unit or not at all: a unit this table does
not know for the marker is refused, never read as the default, because the ranges overlap. 25(OH)D of 40 nmol/L is
deficient; read as 40 ng/mL it is "not deficient". Glucose of 5.4 mmol/L is normal; read as 5.4 mg/dL it is a
critical low. No bounds check can tell such pairs apart.

WHERE THE FACTORS COME FROM. A molar factor is the molar mass that turns a mass concentration into a molar one, and
each is the conventional factor of the standard SI conversion tables (the AMA Manual of Style's, for one); the tests
check each against a textbook pair (for example 100 mg/dL glucose = 5.55 mmol/L). Where the program already converted a
marker (`wellness.bloodwork._SI_TO_US`) the same factor is kept, so no earlier output moves:
  - cholesterol (total, LDL, HDL) 386.65 g/mol: 1 mmol/L = 38.67 mg/dL; triglycerides as triolein: 1 mmol/L = 88.57 mg/dL;
  - glucose 180.16 g/mol: 1 mmol/L = 18.016 mg/dL; creatinine 113.12 g/mol: 1 mg/dL = 88.4 umol/L;
  - uric acid 168.11 g/mol: 1 mg/dL = 59.48 umol/L; bilirubin 584.66 g/mol: 1 mg/dL = 17.1 umol/L;
  - urea: 1 mmol/L of urea carries 28.01 mg of nitrogen, so 1 mmol/L = 2.801 mg/dL of urea nitrogen (BUN);
  - iron 55.845 g/mol: 1 umol/L = 5.587 ug/dL (iron and TIBC); calcium 40.078 g/mol: 1 mmol/L = 4.008 mg/dL;
  - magnesium 24.305 g/mol: 1 mmol/L = 2.4305 mg/dL; calcium and magnesium are divalent, so 1 mEq/L = 0.5 mmol/L;
  - hemoglobin, counted per monomer as the mmol/L reports do: 1 mmol/L = 1.611 g/dL;
  - 25-hydroxyvitamin D3 400.64 g/mol: 1 ng/mL = 2.496 nmol/L; cyanocobalamin 1355.37 g/mol: 1 pg/mL = 0.7378 pmol/L;
  - folic acid 441.40 g/mol: 1 ng/mL = 2.266 nmol/L; C-peptide 3020.3 g/mol: 1 nmol/L = 3.02 ng/mL;
  - testosterone 288.42 g/mol: 1 nmol/L = 28.84 ng/dL; estradiol 272.38 g/mol: 1 pg/mL = 3.671 pmol/L;
  - DHEA-S 368.5 g/mol: 1 umol/L = 36.85 ug/dL; IGF-1 7649 g/mol: 1 nmol/L = 7.649 ng/mL;
  - cortisol 362.46 g/mol: 1 ug/dL = 27.59 nmol/L; free T4 776.87 g/mol: 1 ng/dL = 12.87 pmol/L;
  - free T3 650.97 g/mol: 1 pg/mL = 1.536 pmol/L; an enzyme's 1 ukat/L = 60 U/L;
  - HbA1c, IFCC mmol/mol to NGSP %: % = 0.09148 x mmol/mol + 2.152 (the IFCC-NGSP master equation; not a ratio).
The rest are one unit spelled another way: ug/L = ng/mL, ng/L = pg/mL, mIU/L = uIU/mL, 10^9/L = 10^3/uL = K/uL,
mEq/L = mmol/L for sodium and potassium, g/L = 100 mg/dL, L/L = 100 % for hematocrit.

REFUSED ON PURPOSE, where a factor would be a guess:
  - Lp(a) in nmol/L: the mass for a mole of Lp(a) depends on the apo(a) isoform size, so no single factor is right;
  - insulin in pmol/L: laboratories convert with 6.0 or with 6.945 pmol per uIU, about 16% apart;
  - ferritin in pmol/L: it rests on a molar mass for a 24-subunit protein that this table does not assert;
  - a bloodwork file that says `"unit_system": "si"` without naming the unit of HbA1c, hematocrit, IGF-1 or C-peptide,
    which SI reports give either way (% or mmol/mol; % or L/L; ng/mL or nmol/L; nmol/L or pmol/L).
"""
from __future__ import annotations

from dataclasses import dataclass

_CHOL = {"mg/dl": 1.0, "mmol/l": 38.67}
#: blood counts: thousands per microliter, written many ways ("103/ul" is "x10³/µL" with its superscript flattened by a
#: PDF's text layer). A bare "G/L" is refused: it also spells grams per liter.
_COUNT = {"k/ul": 1.0, "10^3/ul": 1.0, "103/ul": 1.0, "thou/ul": 1.0, "10^9/l": 1.0, "109/l": 1.0, "/nl": 1.0,
          "giga/l": 1.0, "cells/ul": 0.001, "/ul": 0.001}
_ENZYME = {"u/l": 1.0, "iu/l": 1.0, "unit/l": 1.0, "units/l": 1.0, "ukat/l": 60.0}
_MICRO_IU = {"uiu/ml": 1.0, "miu/l": 1.0, "uu/ml": 1.0, "mu/l": 1.0}

#: marker -> {normalized unit: (scale, offset)}; a value in that unit times scale plus offset is the catalog unit
_RULES: dict[str, dict[str, tuple[float, float]]] = {k: {u: (f, 0.0) for u, f in v.items()} for k, v in {
    # lipids
    "total_cholesterol": _CHOL, "ldl": _CHOL, "hdl": _CHOL,
    "triglycerides": {"mg/dl": 1.0, "mmol/l": 88.57},
    "apob": {"mg/dl": 1.0, "g/l": 100.0, "mg/l": 0.1},
    "lp_a": {"mg/dl": 1.0, "g/l": 100.0, "mg/l": 0.1},
    "apoa1": {"mg/dl": 1.0, "g/l": 100.0, "mg/l": 0.1},
    # glycemic
    "fasting_glucose": {"mg/dl": 1.0, "mmol/l": 18.016},
    "hba1c": {"%": 1.0},
    "fasting_insulin": _MICRO_IU,
    "c_peptide": {"ng/ml": 1.0, "ug/l": 1.0, "nmol/l": 3.02, "pmol/l": 0.00302},
    # inflammation
    "crp": {"mg/l": 1.0, "ug/ml": 1.0, "mg/dl": 10.0},
    "homocysteine": {"umol/l": 1.0},
    "esr": {"mm/hr": 1.0, "mm/h": 1.0},
    "uric_acid": {"mg/dl": 1.0, "umol/l": 1.0 / 59.48, "mmol/l": 1000.0 / 59.48},
    # liver
    "alt": _ENZYME, "ast": _ENZYME, "ggt": _ENZYME, "alp": _ENZYME,
    "bilirubin_total": {"mg/dl": 1.0, "umol/l": 1.0 / 17.1},
    "albumin": {"g/dl": 1.0, "g/l": 0.1},
    # kidney
    "creatinine": {"mg/dl": 1.0, "umol/l": 1.0 / 88.4, "mmol/l": 1000.0 / 88.4},
    "bun": {"mg/dl": 1.0, "mmol/l": 2.801},
    "cystatin_c": {"mg/l": 1.0},
    # thyroid
    "tsh": _MICRO_IU,
    "free_t4": {"ng/dl": 1.0, "pmol/l": 1.0 / 12.87},
    "free_t3": {"pg/ml": 1.0, "ng/l": 1.0, "pmol/l": 1.0 / 1.536},
    "tpo_ab": {"iu/ml": 1.0, "u/ml": 1.0, "kiu/l": 1.0, "ku/l": 1.0},
    # iron status and blood count
    "ferritin": {"ng/ml": 1.0, "ug/l": 1.0},
    "iron": {"ug/dl": 1.0, "umol/l": 5.587},
    "tibc": {"ug/dl": 1.0, "umol/l": 5.587},
    "hemoglobin": {"g/dl": 1.0, "g/l": 0.1, "mmol/l": 1.611},
    "hematocrit": {"%": 1.0, "l/l": 100.0},
    "wbc": _COUNT, "neutrophils": _COUNT, "lymphocytes": _COUNT, "platelets": _COUNT,
    "mcv": {"fl": 1.0, "um^3": 1.0, "um3": 1.0},
    "rdw": {"%": 1.0},
    # electrolytes and minerals
    "sodium": {"mmol/l": 1.0, "meq/l": 1.0},
    "potassium": {"mmol/l": 1.0, "meq/l": 1.0},
    "calcium": {"mg/dl": 1.0, "mmol/l": 4.008, "meq/l": 2.004},
    "magnesium": {"mg/dl": 1.0, "mmol/l": 2.4305, "meq/l": 1.21525},
    # hormones
    "testosterone": {"ng/dl": 1.0, "nmol/l": 28.84, "ng/ml": 100.0},
    "shbg": {"nmol/l": 1.0},
    "estradiol": {"pg/ml": 1.0, "ng/l": 1.0, "pmol/l": 1.0 / 3.671},
    "dhea_s": {"ug/dl": 1.0, "umol/l": 36.85},
    "igf1": {"ng/ml": 1.0, "ug/l": 1.0, "nmol/l": 7.649},
    "cortisol": {"ug/dl": 1.0, "nmol/l": 1.0 / 27.59},
    # vitamins
    "vitamin_d": {"ng/ml": 1.0, "ug/l": 1.0, "nmol/l": 1.0 / 2.496},
    "vitamin_b12": {"pg/ml": 1.0, "ng/l": 1.0, "pmol/l": 1.0 / 0.7378},
    "folate": {"ng/ml": 1.0, "ug/l": 1.0, "nmol/l": 1.0 / 2.266},
    "omega3_index": {"%": 1.0},
    # vital signs
    "systolic_bp": {"mmhg": 1.0}, "diastolic_bp": {"mmhg": 1.0},
    "resting_hr": {"bpm": 1.0, "/min": 1.0, "beats/min": 1.0},
}.items()}
# HbA1c reported in IFCC units is converted by the IFCC-NGSP master equation, which has an intercept
_RULES["hba1c"]["mmol/mol"] = (0.09148, 2.152)

#: every marker this table covers: each marker of the biomarker catalog
MARKERS: frozenset[str] = frozenset(_RULES)
#: the six markers `wellness.supplements.LAB_RULES` reads
RULE_MARKERS: frozenset[str] = frozenset({"vitamin_d", "vitamin_b12", "folate", "ferritin", "magnesium", "omega3_index"})

#: the unit an SI report gives each marker, for a bloodwork file that declares `"unit_system": "si"`. Markers whose
#: SI unit is the catalog's own (enzymes, counts, electrolytes, ...) need no entry.
SI_UNIT: dict[str, str] = {
    "total_cholesterol": "mmol/L", "ldl": "mmol/L", "hdl": "mmol/L", "triglycerides": "mmol/L", "apob": "g/L",
    "apoa1": "g/L", "lp_a": "nmol/L", "fasting_glucose": "mmol/L", "fasting_insulin": "pmol/L", "uric_acid": "umol/L",
    "bilirubin_total": "umol/L", "albumin": "g/L", "creatinine": "umol/L", "bun": "mmol/L", "free_t4": "pmol/L",
    "free_t3": "pmol/L", "iron": "umol/L", "tibc": "umol/L", "hemoglobin": "g/L", "calcium": "mmol/L",
    "magnesium": "mmol/L", "testosterone": "nmol/L", "estradiol": "pmol/L", "dhea_s": "umol/L", "cortisol": "nmol/L",
    "vitamin_d": "nmol/L", "vitamin_b12": "pmol/L", "folate": "nmol/L", "ferritin": "ug/L", "omega3_index": "%",
}
#: markers an SI report gives in either of two units; "unit_system": "si" alone cannot say which
SI_AMBIGUOUS: frozenset[str] = frozenset({"hba1c", "hematocrit", "igf1", "c_peptide"})
#: the declared unit that stands for "an SI report, unit not stated" (never a real unit, so it is always refused)
SI_UNSTATED = "si (unit not stated)"

_SUPERSCRIPTS = str.maketrans({"³": "3", "⁹": "9", "²": "2", "×": "x"})


def normalize_unit(unit: object) -> str:
    """One spelling per unit: lowercase, no spaces, both micro signs and "mc" as "u", "percent" as "%", powers of ten as
    "10^n", and the per-cubic-millimeter of older reports as per-microliter (1 mm^3 = 1 uL)."""
    # UCUM writes some units with brackets (mm[Hg], [IU]/L, u[IU]/mL); the bracket adds nothing here
    u = str(unit or "").strip().lower().replace(" ", "").translate(_SUPERSCRIPTS).replace("[", "").replace("]", "")
    u = u.replace("µ", "u").replace("μ", "u").replace("mcg", "ug").replace("mcl", "ul").replace("mcmol", "umol")
    u = u.replace("*", "^").replace("10e", "10^").replace("cumm", "ul").replace("mm^3", "ul").replace("mm3", "ul")
    if u.startswith("x10"):
        u = u[1:]
    return "%" if u in ("percent", "pct") else u


def canonical_unit(marker: str) -> str | None:
    """The biomarker catalog's unit for `marker`, as the catalog spells it, or None for a marker it does not list."""
    from core.biomarkers import _BM_BY_ID
    bm = _BM_BY_ID.get(marker)
    return bm["unit"] if bm else None


def _rule(marker: str, unit: object) -> tuple[float, float] | None:
    return _RULES.get(marker, {}).get(normalize_unit(unit))


def factor(marker: str, unit: object) -> float | None:
    """Multiply a `marker` value in `unit` by this to get the catalog unit; None when the unit is unknown for the
    marker, or when its conversion has an intercept (HbA1c in mmol/mol: use `convert`)."""
    r = _rule(marker, unit)
    return r[0] if r and r[1] == 0.0 else None


def convertible_units(marker: str) -> tuple[str, ...]:
    """The units `marker` is converted FROM (anything but its catalog unit's spellings), normalized: the ones worth
    reading out of a lab's name."""
    return tuple(u for u, (s, o) in _RULES.get(marker, {}).items() if (s, o) != (1.0, 0.0))


def convert(marker: str, value: float, from_unit: object, to_unit: object) -> float | None:
    """`value` in `from_unit` expressed in `to_unit`, rounded to 3 decimals; None when either unit is unknown."""
    r_from, r_to = _rule(marker, from_unit), _rule(marker, to_unit)
    if r_from is None or r_to is None:
        return None
    catalog = float(value) * r_from[0] + r_from[1]
    return round((catalog - r_to[1]) / r_to[0], 3)


@dataclass(frozen=True)
class UnitDecision:
    """What happened to one reported value: handed on in the catalog unit (`value`), or refused (`value` None)."""

    marker: str
    reported_value: float
    reported_unit: str
    value: float | None
    unit: str

    @property
    def converted(self) -> bool:
        return self.value is not None and normalize_unit(self.reported_unit) != normalize_unit(self.unit)

    def as_conversion(self) -> dict:
        return {"id": self.marker, "from_value": self.reported_value, "from_unit": self.reported_unit,
                "value": self.value, "unit": self.unit}

    def as_problem(self) -> dict:
        if self.reported_unit == SI_UNSTATED:
            why = (f'the file says "unit_system": "si", and SI reports give {self.marker} in either of two units, so '
                   f'its unit must be named under "units"; the value is not used')
        else:
            why = (f"{self.reported_unit!r} is not a unit this program converts for {self.marker}, so the value is not "
                   f"used (known: {', '.join(sorted(_RULES[self.marker]))})")
        return {"id": self.marker, "value": self.reported_value, "unit": self.reported_unit, "why": why}


def decide(marker: str, value: float, unit: object) -> UnitDecision | None:
    """The decision for a covered marker's reported value; None for a marker this table does not cover, or no unit.

    A value reported without a unit is not decided here: it keeps the catalog unit, which is how a bloodwork file that
    declares nothing has always been read."""
    if marker not in _RULES or not normalize_unit(unit):
        return None
    canon = canonical_unit(marker) or ""
    return UnitDecision(marker, float(value), str(unit).strip(), convert(marker, value, unit, canon), canon)


__all__ = ["MARKERS", "RULE_MARKERS", "SI_AMBIGUOUS", "SI_UNIT", "SI_UNSTATED", "UnitDecision", "canonical_unit",
           "convert", "convertible_units", "decide", "factor", "normalize_unit"]
