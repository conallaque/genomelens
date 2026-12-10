# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genotype expectation against measured phenotype, and what follows.

Status: used by validation scripts only; not on the production path (`validation/production_reachability.json`).

THE ASYMMETRY THAT MATTERS. A genotype supplies a directional prior about a
population. A measurement supplies this person's value. When they disagree
the measurement wins on fact, and the genotype at most explains. This
module may never reinterpret a normal measured value as abnormal because genetics
predicted otherwise.
"""
from __future__ import annotations

from core.marker_provenance import Provenance

CONCORDANT = "CONCORDANT"
PARTIALLY_CONCORDANT = "PARTIALLY_CONCORDANT"
DISCORDANT = "DISCORDANT"
UNRESOLVED = "UNRESOLVED"
INSUFFICIENT_EVIDENCE = "INSUFFICIENT_EVIDENCE"

#: Which measured marker each studied trait can be checked against. A trait
#: with no measurable counterpart here is UNRESOLVED by construction rather
#: than quietly matched to something adjacent.
_TRAIT_TO_MARKER = {
    "shbg": "shbg",
    "sex hormone binding globulin": "shbg",
    "total testosterone": "testosterone_total",
    "testosterone": "testosterone_total",
    "free testosterone": "testosterone_free",
    "estradiol": "estradiol",
    "dhea-s": "dhea_s",
}


def _marker_for_trait(trait: str) -> str | None:
    t = (trait or "").lower()
    for key in sorted(_TRAIT_TO_MARKER, key=len, reverse=True):
        if key in t:
            return _TRAIT_TO_MARKER[key]
    return None


SEX_NOT_APPLICABLE = "SEX_STRATUM_NOT_APPLICABLE"


def _sex_gate(finding: dict, subject_sex: str | None) -> str | None:
    """Refusal reason when this variant's sex stratum does not apply.

    NOT a caveat, a gate. The registry states a sex stratum for every
    entry and nothing consulted it -- the eighth instance in this codebase
    of a policy declared in one place and honored in none of the paths it
    governs. It matters most here: the cross-sex genetic correlation for
    testosterone is 0.001 (Ruth 2020), so a male-derived effect carries
    essentially no information about a female genome. SHBG at 0.83 is the
    one exception, and it is an exception per phenotype, not per variant.
    """
    stratum = (finding.get("studied_sex") or "").strip().lower()
    if not stratum or stratum == "both":
        return None
    sex = (subject_sex or "").strip().lower()
    if sex in ("m", "male"):
        sex = "male"
    elif sex in ("f", "female"):
        sex = "female"
    else:
        return (f"variant was studied in {stratum} subjects only and the "
                f"subject's sex is not recorded; refusing rather than "
                f"assuming it applies")
    if sex != stratum:
        return (f"variant was studied in {stratum} subjects only; this "
                f"subject is {sex}. The effect does not transfer across "
                f"sex for this phenotype.")
    return None


def reconcile(finding: dict, markers: dict,
              subject_sex: str | None = None) -> dict:
    """One genetic finding against the measured panel.

    `markers` maps canonical_id -> MarkerValue. Only MEASURED and DERIVED
    values are eligible to settle a reconciliation; a synthetic input cannot
    confirm or refute a genotype about a real person.
    """
    trait = finding.get("trait", "")
    marker_id = _marker_for_trait(trait)
    base = {"rsid": finding.get("rsid"), "gene": finding.get("gene"),
            "trait": trait, "expected_direction": finding.get("expected_direction"),
            "tier": finding.get("tier"), "measured_marker": marker_id}

    gate = _sex_gate(finding, subject_sex)
    if gate:
        return {**base, "state": INSUFFICIENT_EVIDENCE, "reason": gate,
                "refused_on": SEX_NOT_APPLICABLE}

    if finding.get("status") != "interpreted":
        return {**base, "state": INSUFFICIENT_EVIDENCE,
                "reason": finding.get("reason", "genotype not interpretable")}
    if finding.get("effect_allele_dose", 0) == 0:
        return {**base, "state": INSUFFICIENT_EVIDENCE,
                "reason": "zero copies of the effect allele; the variant "
                          "predicts nothing for this person"}
    if marker_id is None:
        return {**base, "state": UNRESOLVED,
                "reason": f"no measurable counterpart for the studied trait "
                          f"{trait!r} in the supported marker set"}

    mv = markers.get(marker_id)
    if mv is None or mv.value is None:
        return {**base, "state": UNRESOLVED,
                "reason": f"{marker_id} was not measured, so the genotype "
                          f"supplies a direction with nothing to check it "
                          f"against. It does NOT establish a value."}
    if mv.provenance not in (Provenance.MEASURED, Provenance.DERIVED):
        return {**base, "state": UNRESOLVED,
                "reason": f"{marker_id} is {mv.provenance.value}, which cannot "
                          f"confirm or refute a genotype about this person"}

    status = mv.laboratory_status()
    exp = finding.get("expected_direction")
    obs = {"below_source_range": "lower", "above_source_range": "higher",
           "within_source_range": "within_range"}.get(status, "unknown")

    if obs == "unknown":
        return {**base, "state": UNRESOLVED, "observed": status,
                "reason": "no laboratory reference interval supplied for this "
                          "marker, so high/low cannot be established"}
    if obs == "within_range":
        # NOT a discordance. A directional prior is entirely compatible with
        # a value inside the interval; the genotype may be weakly expressed,
        # compensated, or simply non-predictive for this individual.
        return {**base, "state": PARTIALLY_CONCORDANT,
                "observed": status, "measured_value": mv.value, "unit": mv.unit,
                "reason": f"genotype predicts {exp}; the measured value is "
                          f"within the laboratory reference interval. A "
                          f"population-level direction does not require an "
                          f"out-of-range individual value."}
    if obs == exp:
        return {**base, "state": CONCORDANT, "observed": status,
                "measured_value": mv.value, "unit": mv.unit,
                "reason": f"genotype predicts {exp} and the measured value is "
                          f"{status.replace('_', ' ')}"}
    return {**base, "state": DISCORDANT, "observed": status,
            "measured_value": mv.value, "unit": mv.unit,
            "reason": f"genotype predicts {exp} but the measured value is "
                      f"{status.replace('_', ' ')}. The measurement is the "
                      f"fact; the genotype does not override it."}


def detect_patterns(markers: dict) -> list[dict]:
    """Relationships between markers, not verdicts about disease."""
    pats: list[dict] = []

    def val(mid):
        mv = markers.get(mid)
        if mv is None or mv.value is None:
            return None
        if mv.provenance not in (Provenance.MEASURED, Provenance.DERIVED):
            return None
        return mv

    tt, ft, sh = val("testosterone_total"), val("testosterone_free"), val("shbg")

    if tt and ft:
        ts, fs = tt.laboratory_status(), ft.laboratory_status()
        combos = {
            ("within_source_range", "below_source_range"): (
                "total_normal_free_low",
                ["increased binding-protein concentration",
                 "assay method difference between the two measurements",
                 "timing or sampling variation"]),
            ("above_source_range", "below_source_range"): (
                "total_high_free_low",
                ["markedly increased binding protein",
                 "assay discordance"]),
            ("below_source_range", "within_source_range"): (
                "total_low_free_preserved",
                ["reduced binding protein",
                 "total measurement not reflecting bioavailable fraction"]),
            ("below_source_range", "below_source_range"): (
                "total_and_free_low", ["reduced production", "suppression"]),
            ("above_source_range", "above_source_range"): (
                "total_and_free_high", ["increased production",
                                        "exogenous source", "assay interference"]),
        }
        hit = combos.get((ts, fs))
        if hit:
            name, mechs = hit
            missing = [] if sh else ["shbg"]
            pats.append({
                "pattern": name,
                "observed_evidence": [
                    f"total testosterone {tt.value} {tt.unit} ({ts})",
                    f"free testosterone {ft.value} {ft.unit} ({fs})"
                    + (f" by {ft.assay_method}" if ft.assay_method else "")],
                "possible_mechanisms": mechs,
                "genetic_support": [],
                "missing_information": missing,
                "confidence": "low" if missing else "moderate",
            })

    if sh is None and (tt or ft):
        pats.append({
            "pattern": "binding_protein_not_measured",
            "observed_evidence": ["SHBG absent from the supplied panel"],
            "possible_mechanisms": [],
            "genetic_support": [],
            "missing_information": ["shbg"],
            "confidence": "n/a",
        })
    return pats
