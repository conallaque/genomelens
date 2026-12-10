# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical Levine 2018 PhenoAge input contract, in one place.

WHY THIS EXISTS. A complete nine-marker panel failed in production
because one field name was not in a hardcoded alias list. The value was
present, correct and in the right units; `analyze_clinical_bloodwork`
looked for ``lymphocyte_percent`` / ``lymph_pct`` / ``lymphocytes_percent``
and the rest of the codebase calls that marker ``lymphocyte_pct``. The
report then said "lymphocyte % was not supplied" while listing
``lymphocyte_pct`` under `unrecognized` -- two halves of one answer,
neither pointing at the other.

The alias list lived inline at the call site, so a second implementation
(`wellness/phenoage_provenance.py`) picked a different canonical id and
nothing made them agree. One contract, imported by both, is the fix.

WHAT THIS DOES NOT DO. It never invents, imputes, defaults, or
substitutes a marker. A missing input yields a refusal naming it. A value
that cannot be a measurement in the canonical unit yields a refusal
saying so rather than a plausible-looking age.

UNITS. `_phenoage_core` takes US clinical units and converts to the SI
units the published coefficients use. This layer's job is to deliver the
US clinical units it expects, converting from a declared SI unit when the
caller supplies one. Ref: Levine et al., Aging 2018,
doi:10.18632/aging.101414.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

# ── status vocabulary ───────────────────────────────────────────────────
AVAILABLE = "AVAILABLE"
UNAVAILABLE_MISSING_INPUT = "UNAVAILABLE_MISSING_INPUT"
UNAVAILABLE_UNIT = "UNAVAILABLE_UNIT"
UNAVAILABLE_INVALID_INPUT = "UNAVAILABLE_INVALID_INPUT"
CALCULATION_ERROR = "CALCULATION_ERROR"

# ── provenance vocabulary ───────────────────────────────────────────────
# These strings ARE the values of `core.marker_provenance.Provenance`, written
# out rather than imported. That module sits inside the hormone subsystem's
# declared import boundary, whose one permitted production consumer is
# `wellness/bloodwork_ingest.py`; widening it to save an import is a bad trade.
# `tests/unit/test_phenoage_contract.py` asserts these stay identical to the
# enum -- a test may import what production may not.
#
# USER_SUPPLIED has no counterpart in that enum and is defined here: a
# chronological age typed on the command line is neither a laboratory
# measurement nor a synthetic placeholder, and calling it MEASURED would
# claim a lab drew it.
MEASURED = "measured"
DERIVED = "derived"
SYNTHETIC_TEST_INPUT = "synthetic_test_input"
USER_SUPPLIED = "user_supplied"
MISSING = "missing"

#: Origins that may carry a result presented as clinically measured.
CLINICAL_ORIGINS = frozenset({MEASURED, DERIVED, USER_SUPPLIED})
#: Origins that are real but make any result conditional on test data.
CONDITIONAL_ORIGINS = frozenset({SYNTHETIC_TEST_INPUT})

# ── result states ───────────────────────────────────────────────────────
#: Every mathematical input present, all from clinical origins.
PHENOAGE_MEASURED = "PHENOAGE_MEASURED"
#: Every mathematical input present, one or more explicitly synthetic. The
#: number is computed, because computing it is the point of a test fixture,
#: and marked so it can never be read as a clinical finding.
PHENOAGE_CONDITIONAL_TEST = "PHENOAGE_CONDITIONAL_TEST"
#: An input is genuinely absent or unusable. Nothing is computed.
PHENOAGE_UNAVAILABLE = "PHENOAGE_UNAVAILABLE"

# ── per-input states ────────────────────────────────────────────────────
# PRESENT-BUT-UNUSABLE IS NOT MISSING. A lymphocyte percentage of 603.8%,
# produced by reading a 32.0% differential as an absolute count, was refused
# with an EMPTY missing-list: the value was rejected as out-of-range, and the
# only thing the report could say was that nothing was missing. A reader has
# no way to act on that. The reason travels with the input.
INPUT_AVAILABLE = "AVAILABLE"
INPUT_MISSING = "MISSING"
INPUT_INVALID = "PRESENT_BUT_INVALID"
INPUT_OUT_OF_RANGE = "PRESENT_BUT_OUT_OF_RANGE"
INPUT_WRONG_UNIT = "PRESENT_BUT_WRONG_UNIT"

MODEL_ID = "levine_phenotypic_age_2018"
MODEL_VERSION = "Levine 2018 PhenoAge"
MODEL_SOURCE = "Levine et al., Aging 2018, doi:10.18632/aging.101414"


@dataclass(frozen=True)
class PhenoAgeInput:
    """One required input: what it is called, its unit, and what is sane.

    `plausible` is a REPRESENTATION check, not a clinical one. It is wide
    enough to admit any value a real patient can have and narrow enough
    to catch a unit error, which is the failure mode PhenoAge is most
    sensitive to. An albumin of 45 is g/L read as g/dL; a lymphocyte
    fraction of 0.30 is a proportion read as a percentage.
    """

    canonical_id: str
    label: str
    unit: str
    aliases: tuple[str, ...]
    plausible: tuple[float, float]
    #: (declared SI unit, multiplier to reach `unit`)
    si: tuple[str, float] | None = None


#: The ten inputs, their canonical units, and every spelling seen in this
#: codebase or in a real laboratory feed. `canonical_id` is the name the
#: rest of GenomeLens uses.
PHENOAGE_INPUTS: tuple[PhenoAgeInput, ...] = (
    PhenoAgeInput("albumin", "Albumin", "g/dL",
                  ("albumin", "alb", "albumin_serum", "serum_albumin"),
                  (1.0, 7.0), si=("g/l", 0.1)),
    PhenoAgeInput("creatinine", "Creatinine", "mg/dL",
                  ("creatinine", "creat", "cre", "creatinine_serum"),
                  (0.1, 20.0), si=("umol/l", 1.0 / 88.4017)),
    PhenoAgeInput("fasting_glucose", "Glucose", "mg/dL",
                  ("fasting_glucose", "glucose", "glu", "glucose_serum",
                   "fasting_blood_glucose"),
                  (20.0, 800.0), si=("mmol/l", 18.0182)),
    PhenoAgeInput("crp", "hs-CRP", "mg/L",
                  ("crp", "hs_crp", "hscrp", "c_reactive_protein",
                   "high_sensitivity_crp"),
                  (0.01, 500.0), si=("mg/dl", 10.0)),
    PhenoAgeInput("lymphocyte_pct", "Lymphocyte %", "%",
                  # The spelling that failed in production is FIRST.
                  ("lymphocyte_pct", "lymph_pct", "lymphocyte_percent",
                   "lymphocytes_percent", "lymphs_pct", "lymphocyte_percentage",
                   # NOT "lymphs" or "lymphocytes": those name the
                   # ABSOLUTE count, a different quantity. Reading one as
                   # the other is the same class of error this module
                   # exists to stop.
                   "lymphocyte_%", "lymphocytes_%", "lymph_%"),
                  # Floor is 1.0, not 0.0. A value below 1 is ambiguous: it
                  # could be a genuine 0.38% (extraordinary even in severe
                  # lymphopenia, which runs 1-3%) or the far likelier 38%
                  # written as a proportion. Read as a percentage, 0.38
                  # produced a plausible-looking 25.3 instead of 20.3 --
                  # a five-year error from a representation choice. An
                  # ambiguous representation is refused, not guessed.
                  (1.0, 100.0)),
    PhenoAgeInput("mcv", "MCV", "fL",
                  ("mcv", "mean_cell_volume", "mean_corpuscular_volume"),
                  (50.0, 150.0)),
    PhenoAgeInput("rdw", "RDW", "%",
                  ("rdw", "rdw_cv", "red_cell_distribution_width"),
                  (5.0, 40.0)),
    PhenoAgeInput("alp", "Alkaline phosphatase", "U/L",
                  ("alp", "alkaline_phosphatase", "alk_phos", "alkp"),
                  (5.0, 2000.0)),
    PhenoAgeInput("wbc", "WBC", "10^3/uL",
                  ("wbc", "white_blood_cells", "white_blood_cell_count",
                   "leukocytes", "wbc_count"),
                  (0.1, 200.0)),
    PhenoAgeInput("age", "Chronological age", "years",
                  ("age", "chronological_age", "age_years"),
                  (0.0, 130.0)),
)

BY_ID = {i.canonical_id: i for i in PHENOAGE_INPUTS}

#: alias -> canonical id. Built once; a collision is a programming error
#: and raises at import rather than resolving one of the two silently.
ALIAS_TO_ID: dict[str, str] = {}
for _i in PHENOAGE_INPUTS:
    for _a in _i.aliases:
        _k = _a.strip().lower().replace(" ", "_").replace("-", "_")
        if _k in ALIAS_TO_ID and ALIAS_TO_ID[_k] != _i.canonical_id:
            raise RuntimeError(
                f"PhenoAge alias {_a!r} claimed by both "
                f"{ALIAS_TO_ID[_k]} and {_i.canonical_id}")
        ALIAS_TO_ID[_k] = _i.canonical_id


def _norm_key(key: str) -> str:
    return str(key).strip().lower().replace(" ", "_").replace("-", "_")


def _norm_unit(unit: str) -> str:
    return (str(unit or "").strip().lower()
            .replace("µ", "u").replace("μ", "u").replace(" ", ""))


def _first_numeric(labs: dict, keys) -> float | None:
    """First key that resolves to a finite number, or None."""
    wanted = {_norm_key(k) for k in keys}
    for raw_key, raw_val in (labs or {}).items():
        if _norm_key(raw_key) not in wanted:
            continue
        if isinstance(raw_val, bool) or raw_val is None:
            continue
        try:
            v = float(raw_val)
        except (TypeError, ValueError):
            continue
        if math.isfinite(v):
            return v
    return None


def normalize(labs: dict, age=None, units: dict | None = None,
              origins: dict | None = None,
              synthetic: dict | None = None) -> dict:
    """Map a bloodwork dict onto the ten canonical inputs.

    Returns a dict carrying the status, the normalized values in canonical
    units, and enough provenance to audit the result: what each value came
    from, what unit it arrived in, and what was done to it.

    Never fills a gap. `age` may be supplied separately because it is
    metadata rather than a laboratory result.
    """
    units = {_norm_key(k): v for k, v in (units or {}).items()}
    origins = dict(origins or {})
    supplied: dict[str, tuple[str, object]] = {}
    origin_of: dict[str, str] = {}
    for raw_key, raw_val in (labs or {}).items():
        cid = ALIAS_TO_ID.get(_norm_key(raw_key))
        if cid and cid not in supplied:
            supplied[cid] = (str(raw_key), raw_val)
            origin_of[cid] = origins.get(cid, MEASURED)

    # SYNTHETIC INPUTS ARE AVAILABLE, NOT MISSING.
    #
    # A fixture declaring `_synthetic_test_inputs: ["crp", "lymphocyte_pct"]`
    # carries both values. Reporting them missing was factually wrong -- the
    # report said "PhenoAge needs hs-CRP" about a file containing hs-CRP --
    # and dropping them silently was the other half of the same error. They
    # enter here tagged, so the result can be computed and then correctly
    # refused the word "measured".
    for cid, val in (synthetic or {}).items():
        cid = ALIAS_TO_ID.get(_norm_key(cid), cid)
        if cid in BY_ID and cid not in supplied:
            supplied[cid] = (f"{cid} (synthetic test input)", val)
            origin_of[cid] = SYNTHETIC_TEST_INPUT
    # THE EXPLICIT AGE WINS OVER ONE EMBEDDED IN THE LABS.
    #
    # This read `if age is not None and "age" not in supplied`, so a file
    # carrying its own `age` field silently overrode the value passed by the
    # caller -- which is the CLI's `--age`. The result reported the file's
    # age as chronological while the operator had typed a different one, and
    # nothing said the two disagreed.
    #
    # Precedence follows the docstring above: age is METADATA, not a
    # laboratory result, so the metadata channel is authoritative. Detecting
    # and reporting the disagreement is the caller's job
    # (`compare_bloodwork` emits `age_conflict`); this function's job is to
    # use the right one.
    if age is not None:
        supplied["age"] = ("age", age)
        # Typed by a person, not drawn by a lab. MEASURED would be a false
        # claim about where the number came from.
        origin_of["age"] = USER_SUPPLIED
    elif "age" in supplied:
        origin_of.setdefault("age", MEASURED)
    elif "age" not in supplied:
        pass                      # no age anywhere; the refusal names it

    # DERIVATION, NOT IMPUTATION. Lymphocyte percentage is the absolute
    # lymphocyte count over the white-cell count. Both are routine CBC
    # fields and many feeds carry them instead of the percentage, so
    # computing it is arithmetic on measured values -- not a substitute
    # for a marker that was never taken. It is recorded as derived so a
    # reader can tell the two apart.
    if "lymphocyte_pct" not in supplied:
        _lym = _first_numeric(labs, ("lymphocytes", "lymphs",
                                     "lymphocyte_count", "absolute_lymphocytes",
                                     "lymphocytes_absolute"))
        _wbc = _first_numeric(labs, BY_ID["wbc"].aliases)
        if _lym is not None and _wbc:
            supplied["lymphocyte_pct"] = ("derived: lymphocytes / wbc",
                                          100.0 * _lym / _wbc)
            origin_of["lymphocyte_pct"] = DERIVED

    values: dict[str, float] = {}
    provenance: list[dict] = []
    missing: list[str] = []
    invalid: list[dict] = []
    unit_problems: list[dict] = []

    for spec in PHENOAGE_INPUTS:
        got = supplied.get(spec.canonical_id)
        if got is None:
            missing.append(spec.canonical_id)
            continue
        source_field, raw = got

        if isinstance(raw, bool) or raw is None:
            invalid.append({"input": spec.canonical_id,
                            "source_field": source_field, "value": raw,
                            "state": INPUT_INVALID, "why": "not a number"})
            continue
        try:
            val = float(raw)
        except (TypeError, ValueError):
            invalid.append({"input": spec.canonical_id,
                            "source_field": source_field, "value": raw,
                            "state": INPUT_INVALID, "why": "not a number"})
            continue
        if not math.isfinite(val):
            invalid.append({"input": spec.canonical_id,
                            "source_field": source_field, "value": raw,
                            "state": INPUT_INVALID, "why": "not finite"})
            continue

        declared = _norm_unit(units.get(_norm_key(source_field))
                              or units.get(spec.canonical_id) or "")
        conversion = "none"
        if declared and declared != _norm_unit(spec.unit):
            if spec.si and declared == _norm_unit(spec.si[0]):
                val *= spec.si[1]
                conversion = f"{spec.si[0]} -> {spec.unit} (x{spec.si[1]:.6g})"
            else:
                unit_problems.append({
                    "input": spec.canonical_id, "source_field": source_field,
                    "declared_unit": declared, "canonical_unit": spec.unit,
                    "state": INPUT_WRONG_UNIT,
                    "why": ("no conversion is defined from this unit; "
                            "refusing rather than assuming the value is "
                            "already canonical")})
                continue

        lo, hi = spec.plausible
        if not (lo <= val <= hi):
            invalid.append({
                "input": spec.canonical_id, "source_field": source_field,
                "value": val, "canonical_unit": spec.unit,
                "state": INPUT_OUT_OF_RANGE,
                "why": (f"outside the representable range {lo}-{hi} "
                        f"{spec.unit}; this is characteristic of a unit "
                        f"error rather than a biological extreme")})
            continue

        values[spec.canonical_id] = val
        provenance.append({
            "input": spec.canonical_id, "label": spec.label,
            "source_field": source_field, "declared_unit": declared or None,
            "canonical_unit": spec.unit, "conversion": conversion,
            "provenance": origin_of.get(spec.canonical_id, MEASURED),
            "state": INPUT_AVAILABLE,
            "value": val})

    if unit_problems:
        status = UNAVAILABLE_UNIT
    elif invalid:
        status = UNAVAILABLE_INVALID_INPUT
    elif missing:
        status = UNAVAILABLE_MISSING_INPUT
    else:
        status = AVAILABLE

    # ── the canonical per-input object ───────────────────────────────────
    # One place a consumer reads to learn what each input is, where it came
    # from and why it is or is not usable. The renderer must not rederive
    # any of this.
    inputs: dict[str, dict] = {}
    for rec in provenance:
        inputs[rec["input"]] = dict(rec)
    for rec in invalid:
        inputs[rec["input"]] = {**rec, "provenance":
                                origin_of.get(rec["input"], MEASURED)}
    for rec in unit_problems:
        inputs[rec["input"]] = {**rec, "provenance":
                                origin_of.get(rec["input"], MEASURED)}
    for cid in missing:
        inputs[cid] = {"input": cid, "label": BY_ID[cid].label,
                       "state": INPUT_MISSING, "provenance": MISSING,
                       "why": "no value was supplied for this input"}

    counts = {
        "required": len(PHENOAGE_INPUTS),
        "available": len(values),
        "measured": sum(1 for c in values
                        if origin_of.get(c, MEASURED) == MEASURED),
        "user_supplied": sum(1 for c in values
                             if origin_of.get(c) == USER_SUPPLIED),
        "derived": sum(1 for c in values if origin_of.get(c) == DERIVED),
        "synthetic": sum(1 for c in values
                         if origin_of.get(c) == SYNTHETIC_TEST_INPUT),
        "missing": len(missing),
        "invalid": len(invalid),
        "unit_problems": len(unit_problems),
    }
    synthetic_inputs = sorted(c for c in values
                              if origin_of.get(c) == SYNTHETIC_TEST_INPUT)

    # ── the result state ─────────────────────────────────────────────────
    # Three outcomes, and the middle one is why this exists. A panel whose
    # mathematics are complete but whose CRP is a declared placeholder is
    # neither a measurement nor an absence; calling it either was the defect.
    if status != AVAILABLE:
        result_state = PHENOAGE_UNAVAILABLE
    elif synthetic_inputs:
        result_state = PHENOAGE_CONDITIONAL_TEST
    else:
        result_state = PHENOAGE_MEASURED

    return {
        "status": status,
        "result_state": result_state,
        "model_id": MODEL_ID,
        "inputs": inputs,
        "counts": counts,
        "synthetic_inputs": synthetic_inputs,
        "origins": dict(origin_of),
        "model": MODEL_VERSION,
        "model_source": MODEL_SOURCE,
        "values": values,
        "provenance": provenance,
        "missing": missing,
        "invalid": invalid,
        "unit_problems": unit_problems,
        "required": [i.canonical_id for i in PHENOAGE_INPUTS],
    }
