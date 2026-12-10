# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical Levine PhenoAge, with the provenance of every input exposed.

Status: used by validation scripts only; not on the production path (`validation/production_reachability.json`).

THE LEVINE MATHEMATICS ARE NOT TOUCHED. This module calls the existing
`_phenoage_core` and adds nothing to it -- no hormone term, no genetic term,
no correction. A biological age adjusted by a "hormone bonus" would not be
PhenoAge, and calling it PhenoAge would be the misrepresentation this
wrapper exists to make impossible.

What it adds is the answer to a question the bare number cannot carry: WHAT
WAS THIS COMPUTED FROM? A PhenoAge derived partly from software test inputs
is a pipeline check, not a measurement of anyone's aging, and the two must
never be presented alike.
"""
from __future__ import annotations

from core.marker_provenance import Provenance

#: Levine's nine biomarkers plus chronological age, in the core's argument
#: order. Marker ids are the canonical bloodwork ids.
PHENOAGE_INPUTS: tuple[tuple[str, str], ...] = (
    ("albumin", "Albumin"), ("creatinine", "Creatinine"),
    ("fasting_glucose", "Fasting glucose"), ("crp", "hs-CRP"),
    ("lymphocyte_pct", "Lymphocyte %"), ("mcv", "MCV"), ("rdw", "RDW"),
    ("alp", "Alkaline phosphatase"), ("wbc", "White blood cells"),
)

PHENOAGE_MEASURED = "PHENOAGE_MEASURED"
PHENOAGE_TEST_MODE = "PHENOAGE_TEST_MODE"
PHENOAGE_UNAVAILABLE = "PHENOAGE_UNAVAILABLE"

#: Origins that may contribute to a PhenoAge presented as a real result.
_ELIGIBLE = (Provenance.MEASURED, Provenance.DERIVED)


def phenoage_with_provenance(markers: dict, age: float | None) -> dict:
    """Canonical PhenoAge plus the origin of each constituent input.

    `markers` maps canonical id -> MarkerValue.

    Three outcomes, and the middle one is the reason this exists:

    PHENOAGE_MEASURED     every required input is measured or derived
    PHENOAGE_TEST_MODE    at least one required input is a synthetic test
                          value; the number is computed so the pipeline can
                          be exercised, and is flagged
                          SYNTHETIC_INPUT_DEPENDENT so no consumer can show
                          it as a biological age
    PHENOAGE_UNAVAILABLE  a required input is missing entirely
    """
    from wellness.bloodwork import _phenoage_core

    inputs, missing, synthetic = [], [], []
    values: dict[str, float] = {}

    for cid, label in PHENOAGE_INPUTS:
        mv = markers.get(cid)
        if mv is None or mv.value is None:
            missing.append(cid)
            inputs.append({"marker": cid, "label": label, "value": None,
                           "provenance": Provenance.MISSING.value, "source": ""})
            continue
        values[cid] = float(mv.value)
        if mv.provenance is Provenance.SYNTHETIC_TEST_INPUT:
            synthetic.append(cid)
        elif mv.provenance not in _ELIGIBLE:
            # UNKNOWN or GENETIC_PREDICTION: not eligible, and not silently
            # promoted. Treated as missing for the purpose of the status.
            missing.append(cid)
        inputs.append({"marker": cid, "label": label, "value": float(mv.value),
                       "provenance": mv.provenance.value,
                       "source": mv.source_file or "",
                       "source_page": mv.source_page})

    if age is None:
        missing.append("chronological_age")

    if missing:
        return {"available": False, "status": PHENOAGE_UNAVAILABLE,
                "chronological_age": age, "phenotypic_age": None,
                "age_acceleration": None, "inputs": inputs,
                "missing_inputs": sorted(set(missing)),
                "synthetic_inputs": sorted(synthetic),
                "provenance": "canonical Levine PhenoAge; not computed",
                "note": "Required inputs are absent. No value is estimated; a "
                        "PhenoAge built on imputed inputs would not be one."}

    pheno = _phenoage_core(
        values["albumin"], values["creatinine"], values["fasting_glucose"],
        values["crp"], values["lymphocyte_pct"], values["mcv"], values["rdw"],
        values["alp"], values["wbc"], float(age))[0]

    test_mode = bool(synthetic)
    return {
        "available": True,
        "status": PHENOAGE_TEST_MODE if test_mode else PHENOAGE_MEASURED,
        "synthetic_input_dependent": test_mode,
        "chronological_age": float(age),
        "phenotypic_age": pheno,
        "age_acceleration": pheno - float(age),
        "inputs": inputs,
        "missing_inputs": [],
        "synthetic_inputs": sorted(synthetic),
        "provenance": "canonical Levine PhenoAge, unmodified",
        "note": (
            "SYNTHETIC_INPUT_DEPENDENT: computed using one or more declared "
            "test inputs (" + ", ".join(sorted(synthetic)) + "). This "
            "exercises the pipeline and is NOT this person's biological age."
            if test_mode else
            "All constituent inputs are measured or derived from measurements."),
    }
