# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Qualitative reconciliation of PhenoAge with the endocrine picture.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

NO ARITHMETIC CROSSES THIS BOUNDARY. PhenoAge and the hormone analysis are
computed independently and meet only here, as prose plus a descriptive
state. There is deliberately no adjusted age, no hormone-weighted
acceleration and no combined score, because any such number would be an
invented quantity wearing a validated model's name.
"""
from __future__ import annotations

from core.marker_provenance import Provenance
from wellness.phenoage_provenance import (PHENOAGE_MEASURED, PHENOAGE_TEST_MODE,
                                          PHENOAGE_UNAVAILABLE)

BROADLY_CONCORDANT = "BROADLY_CONCORDANT"
ENDOCRINE_SIGNAL_WITH_FAVORABLE_PHENOAGE = "ENDOCRINE_SIGNAL_WITH_FAVORABLE_PHENOAGE"
PHENOAGE_SIGNAL_WITH_NORMAL_ENDOCRINE_CONTEXT = "PHENOAGE_SIGNAL_WITH_NORMAL_ENDOCRINE_CONTEXT"
GENETIC_PHENOTYPE_DISCORDANCE = "GENETIC_PHENOTYPE_DISCORDANCE"
INSUFFICIENT_INFORMATION = "INSUFFICIENT_INFORMATION"


def endocrine_context(phenoage: dict, hormones: dict) -> dict:
    """Descriptive state only. Never age arithmetic."""
    limits: list[str] = []
    evidence: list[str] = []

    status = (phenoage or {}).get("status")
    if status == PHENOAGE_TEST_MODE:
        limits.append(
            "PhenoAge was computed using declared synthetic test inputs and "
            "does not describe this person's biological age.")
    if status == PHENOAGE_UNAVAILABLE:
        limits.append("PhenoAge could not be computed from the supplied panel.")

    measured = [m for m in (hormones or {}).get("measured_markers", [])]
    if not measured:
        limits.append("No hormone marker was measured in the supplied panel.")

    # Out-of-range MEASURED hormones only. A synthetic value cannot signal.
    abnormal = [m for m in (hormones or {}).get("notable_findings", [])]
    discord = [r for r in (hormones or {}).get("reconciliations", [])
               if r.get("state") == "DISCORDANT"]

    if status == PHENOAGE_UNAVAILABLE or not measured:
        state = INSUFFICIENT_INFORMATION
        interp = ("There is not enough information to relate endocrine "
                  "physiology to biological aging in this sample.")
    elif discord:
        state = GENETIC_PHENOTYPE_DISCORDANCE
        interp = ("At least one hormone genotype points in a direction the "
                  "measurement does not support. The measurement is the fact; "
                  "the genotype may be weakly expressed, compensated, or not "
                  "predictive for this individual.")
        evidence += [f"{d['rsid']}: expected {d['expected_direction']}, "
                     f"observed {d.get('observed')}" for d in discord]
    elif abnormal and (phenoage or {}).get("age_acceleration", 0) < 0:
        state = ENDOCRINE_SIGNAL_WITH_FAVORABLE_PHENOAGE
        interp = ("An endocrine marker sits outside its laboratory reference "
                  "interval while the phenotypic-age markers are favorable. "
                  "PhenoAge does not include any hormone, so the two are not "
                  "in conflict -- they describe different systems.")
    elif not abnormal and (phenoage or {}).get("age_acceleration", 0) > 0:
        state = PHENOAGE_SIGNAL_WITH_NORMAL_ENDOCRINE_CONTEXT
        interp = ("Phenotypic age exceeds chronological age while the measured "
                  "endocrine markers are within their laboratory reference "
                  "intervals. The drivers lie among the PhenoAge inputs rather "
                  "than in the hormones measured here.")
    else:
        state = BROADLY_CONCORDANT
        interp = ("The endocrine markers measured and the phenotypic-age "
                  "markers give a broadly consistent picture.")

    limits.append(
        "This is a qualitative reconciliation. PhenoAge is reported unchanged; "
        "no hormone or genotype enters its calculation.")

    return {"status": state, "interpretation": interp,
            "supporting_evidence": evidence, "limitations": limits}
