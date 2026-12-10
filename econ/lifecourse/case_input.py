# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The input record for one genomic finding, with missingness made explicit.

A field that is not supplied is MISSING, and a missing field never becomes a
default that produces value: a model that needs it must refuse, or carry an
assumption that is labeled as one. Each field states why it is needed, so
the same table serves as a data dictionary for whoever supplies cases.

Values are validated: an age must be a human age, a probability a
probability, a classification one of the ACMG terms, and so on. Synthetic
templates for this schema carry `synthetic: true` and are named as such.
"""
from __future__ import annotations

from dataclasses import dataclass

MISSING = None

CLASSIFICATIONS = ("pathogenic", "likely_pathogenic", "uncertain_significance",
                   "likely_benign", "benign", "not_applicable")
FINDING_TYPES = ("monogenic_variant", "pharmacogenomic")
PGX_PHENOTYPES = ("poor", "intermediate", "normal", "rapid", "ultrarapid", "indeterminate")
ZYGOSITIES = ("heterozygous", "homozygous", "hemizygous", "compound_heterozygous",
              "mosaic", "not_applicable")
SEXES = ("female", "male")
SEX_SOURCES = ("stated_by_provider", "inferred_from_genotype", "inferred_from_context",
               "unknown")
PHENO_STATES = ("unaffected_reported", "affected", "unknown")
DIAGNOSIS_STATES = ("not_diagnosed", "diagnosed", "unknown")
TREATMENT_STATES = ("untreated", "treated", "unknown")


@dataclass(frozen=True)
class Field:
    name: str
    type: str
    required: bool
    valid: str
    why: str
    example: str


FIELDS: tuple[Field, ...] = (
    Field("case_id", "string", True, "provider's de-identified ID", "links outputs to the case without identifying the person", "SYN-001"),
    Field("finding_type", "string", True, "/".join(FINDING_TYPES), "a pharmacogenomic phenotype is not an ACMG-classified variant", "monogenic_variant"),
    Field("age_years", "number", True, "0-120", "which actions are possible now, discounting, pediatric rules", "5"),
    Field("age_is_approximate", "boolean", False, "true/false", "an approximate age widens timing uncertainty", "true"),
    Field("sex", "string", False, "/".join(SEXES), "X-linked interpretation and sex-specific management (required by those models)", "male"),
    Field("sex_source", "string", False, "/".join(SEX_SOURCES), "a sex inferred from context is labeled, not treated as stated", "stated_by_provider"),
    Field("gene", "string", True, "HGNC symbol", "selects the clinical pathway", "MYH7"),
    Field("variant_hgvs_c", "string", False, "HGVS c. on a stated transcript", "variant-level severity, ClinVar cross-check", "NM_000257.4:c.1234G>A"),
    Field("variant_hgvs_p", "string", False, "HGVS p.", "truncating vs missense severity", "p.(Gly412Arg)"),
    Field("genome_build", "string", False, "GRCh37/GRCh38", "coordinate cross-check against ClinVar", "GRCh38"),
    Field("zygosity", "string", False, "/".join(ZYGOSITIES), "carrier vs affected; ploidy check on X (required by inheritance-dependent models)", "heterozygous"),
    Field("classification", "string", True, "/".join(CLASSIFICATIONS), "only P/LP findings enter a clinical-action pathway; not_applicable for a PGx phenotype", "pathogenic"),
    Field("pgx_phenotype", "string", False, "/".join(PGX_PHENOTYPES), "the metabolizer status a pharmacogenomic finding reports", "poor"),
    Field("classification_source", "string", True, "laboratory name or 'ClinVar'", "a lab call is labeled as external, never as GenomeLens's own", "provider laboratory"),
    Field("condition", "string", False, "free text", "the condition the classification refers to", "X-linked Alport syndrome"),
    Field("inheritance", "string", False, "AD/AR/XL/MT", "relatives' risk; cascade structure", "XL"),
    Field("phenotype_status", "string", False, "/".join(PHENO_STATES), "screen-detected (unaffected) vs diagnostic context changes the counterfactual", "unaffected_reported"),
    Field("diagnosis_status", "string", False, "/".join(DIAGNOSIS_STATES), "if already diagnosed, the genome changes nothing", "not_diagnosed"),
    Field("treatment_status", "string", False, "/".join(TREATMENT_STATES), "if already treated, an earlier start is not available", "untreated"),
    Field("current_medications", "list", False, "drug names", "pharmacogenomic realized value needs documented exposure", "[]"),
    Field("relevant_labs", "object", False, "named results with units and dates", "phenotype confirmation (e.g. immunoglobulins, urine albumin)", "{}"),
    Field("family_history", "string", False, "free text", "a known family history moves usual-care diagnosis earlier", "maternal uncle on dialysis"),
    Field("relatives_known", "object", False, "counts by relation", "cascade value needs a family structure, never an assumed one", "{\"siblings\": 1}"),
    Field("pgx_diplotype", "string", False, "star alleles", "an external phenotype call is interpretable only with its diplotype", "*4/*4"),
    Field("pgx_copy_number", "number", False, "integer", "CYP2D6 deletions and duplications change the phenotype", "2"),
    Field("pgx_method", "string", False, "caller/assay", "whether copy number and hybrids were assessed", "WGS + CNV-aware caller"),
    Field("ascertainment", "string", False, "screening/diagnostic/cascade/unknown", "selection matters for any population inference", "screening"),
    Field("related_cases", "list", False, "case_ids", "relatives in the same submission are not independent (cascade, second-sibling value)", "[\"SYN-002\"]"),
    Field("source_note", "string", False, "free text", "provenance of every field", "transcribed from the ordering clinician's note"),
)

FIELD_NAMES = tuple(f.name for f in FIELDS)


class CaseError(ValueError):
    pass


def validate_case(rec: dict) -> dict:
    """Validated copy of `rec`: unknown keys refused, required fields
    present, values in range; absent optional fields set to MISSING and
    listed in `missing`."""
    unknown = set(rec) - set(FIELD_NAMES) - {"synthetic", "notes"}
    if unknown:
        raise CaseError(f"unknown field(s): {sorted(unknown)}")
    out = {}
    for f in FIELDS:
        v = rec.get(f.name, MISSING)
        if v in ("", "unknown") and f.name not in ("sex_source", "phenotype_status",
                                                   "diagnosis_status", "treatment_status",
                                                   "ascertainment"):
            v = MISSING
        if f.required and v is MISSING:
            raise CaseError(f"{rec.get('case_id', '?')}: required field {f.name!r} missing")
        out[f.name] = v
    age = out["age_years"]
    if isinstance(age, bool) or not isinstance(age, (int, float)) or not (0 <= age <= 120):
        raise CaseError(f"age_years {age!r} is not a human age")
    if out["finding_type"] not in FINDING_TYPES:
        raise CaseError(f"finding_type {out['finding_type']!r} not in {FINDING_TYPES}")
    if out["sex"] is not MISSING and out["sex"] not in SEXES:
        raise CaseError(f"sex {out['sex']!r} not in {SEXES}")
    if out["zygosity"] is not MISSING and out["zygosity"] not in ZYGOSITIES:
        raise CaseError(f"zygosity {out['zygosity']!r} not in {ZYGOSITIES}")
    if out["classification"] not in CLASSIFICATIONS:
        raise CaseError(f"classification {out['classification']!r} not in {CLASSIFICATIONS}")
    if out["finding_type"] == "pharmacogenomic":
        if out["classification"] != "not_applicable":
            raise CaseError("a pharmacogenomic phenotype carries classification 'not_applicable'")
        if out["pgx_phenotype"] not in PGX_PHENOTYPES:
            raise CaseError(f"pgx_phenotype {out['pgx_phenotype']!r} not in {PGX_PHENOTYPES}")
    elif out["classification"] == "not_applicable":
        raise CaseError("a monogenic variant needs an ACMG classification")
    flags = []
    if out["zygosity"] == "hemizygous":
        if out["sex"] == "female":
            raise CaseError("hemizygous call in a person recorded as female: resolve sex or ploidy")
        if out["sex"] is MISSING:
            flags.append("hemizygous call with sex not supplied: sex-dependent models refuse")
    if out["sex"] is not MISSING and out["sex_source"] in (MISSING, "unknown"):
        flags.append("sex supplied without its source")
    if rec.get("age_is_approximate"):
        flags.append("age is approximate")
    for name, allowed in (("sex_source", SEX_SOURCES), ("phenotype_status", PHENO_STATES),
                          ("diagnosis_status", DIAGNOSIS_STATES),
                          ("treatment_status", TREATMENT_STATES)):
        v = out[name]
        if v is not MISSING and v not in allowed:
            raise CaseError(f"{name} {v!r} not in {allowed}")
    out["flags"] = flags
    out["missing"] = [f.name for f in FIELDS if out[f.name] is MISSING]
    out["synthetic"] = bool(rec.get("synthetic", False))
    out["notes"] = rec.get("notes", "")
    return out


def actionable_classification(case: dict) -> bool:
    return case["classification"] in ("pathogenic", "likely_pathogenic")


def require(case: dict, *names: str, model: str) -> None:
    """A model's own input requirements: refuse (fail closed) when any is
    missing, naming the model and the fields."""
    missing = [n for n in names if case.get(n) is MISSING]
    if missing:
        raise CaseError(f"{model} needs {', '.join(missing)} for case "
                        f"{case.get('case_id')}: not supplied, so no value is computed")


def data_dictionary_rows() -> list[dict]:
    return [{"field": f.name, "type": f.type, "required": "REQUIRED" if f.required else "optional",
             "valid_values": f.valid, "why_needed": f.why, "example": f.example} for f in FIELDS]
