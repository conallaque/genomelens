# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Diplotype rules CPIC states that a per-SNP activity sum cannot reproduce (E-336, E-455; 2026-11-30).

UGT1A1 (E-455). CPIC gives *80 itself Unknown function and calls *1/*80 and *80/*80 Indeterminate (API `allele` and
`diplotype`, 2026-11-30): only the phased *80+*28 and *80+*37 haplotypes are decreased function, and this panel reads
rs887829, the tag, not the TA repeat. A variant's `inferred_impact` is what CPIC's own consultation text licenses from
the tag alone -- one copy an intermediate, two a poor metabolizer -- and `unknown_function_result` prints it as the
estimate beside the Indeterminate call, never as a measured score. tests/unit/test_pgx_ugt1a1_tag_indeterminate.py pins
every diplotype the tag can produce.

`pgx.core` scores a gene as baseline + sum(impact x dosage) and bins the total. For CYP2C19 that sum reads
*2/*17 as 2.0 - 1.0 + 0.5 = 1.5, a Normal Metabolizer, where CPIC's diplotype table says Intermediate:
an increased-function allele does not offset a no-function one. A gene that sets
`no_function_masks_increased` gets that rule here instead of moved bins, since no bin edges fix *2/*17
without breaking *1/*2 or *1/*1. tests/unit/test_pgx_cpic_diplotype_classes.py pins every typed diplotype.
"""
from __future__ import annotations

MASKED_NOTE = ("Adds nothing to the score: a no-function allele is present, and CPIC calls one "
               "increased-function plus one no-function allele an Intermediate Metabolizer.")

#: What the withdrawal rests on, printed beside the score so the arithmetic on the page adds up (E-272).
MASKED_BASIS = ("CPIC's diplotype table is the authority, not the sum: it calls *2/*17 an Intermediate "
                "Metabolizer, so an increased-function allele does not offset a no-function one. The activity "
                "score itself is this program's proxy, because CPIC publishes none for CYP2C19")
MASKED_SOURCE = "CPIC CYP2C19 diplotype table (api.cpicpgx.org/v1/diplotype), retrieved 2026-11-30"


def masked_increased_activity(gene_def: dict, variant_calls: list[dict]) -> float:
    """Withdraw what increased-function copies added when a no-function copy is called; return the amount.

    The masked calls stay on the record with their dosage; only `applied_impact` is zeroed, and
    `masked_note` says why, so the change is auditable rather than hidden inside the arithmetic.
    """
    if not gene_def.get("no_function_masks_increased") or not any(
            c.get("called") and c.get("cpic_function") == "No function"
            and (c.get("effective_dosage") or 0) > 0 for c in variant_calls):
        return 0.0
    withdrawn = 0.0
    for c in variant_calls:
        if c.get("called") and c.get("cpic_function") == "Increased function" and c.get("applied_impact"):
            withdrawn += c["applied_impact"]
            c["masked_impact"] = c["applied_impact"]        # kept so the page can print the arithmetic (E-272)
            c["applied_impact"] = 0.0
            c["masked_note"] = MASKED_NOTE
    return withdrawn


#: CPIC's own words for a diplotype it declines to translate, from the `consultationtext` of UGT1A1 *1/*80 and *80/*80
#: (CPIC API `diplotype`, retrieved 2026-11-30): the phenotype "cannot be determined currently", while one or two copies of
#: the tag license an inferred intermediate or poor metabolizer.
UNKNOWN_FUNCTION_PHENOTYPE = "Indeterminate"


def unknown_function_result(gene_name: str, gene_def: dict, variant_calls: list[dict], activity: float,
                            classify) -> dict:
    """The Indeterminate phenotype and the estimate beside it, for a called copy of an unknown-function allele; {} when none.

    CPIC's table assigns no phenotype to such a diplotype, so the call is Indeterminate. It is not left bare: the allele's
    `inferred_impact` is what CPIC's own consultation text licenses from the tag -- one copy an intermediate, two a poor
    metabolizer -- and that score, the phenotype it falls in, and the published chance the tag really carries the allele it
    stands in for all print beside the call, labeled."""
    copies = unknown_function_copies(gene_def, variant_calls)
    if not copies:
        return {}
    from core.provenance_labels import ESTIMATED
    from pgx.frequencies import tag_allele_chance
    unknown = [c for c in variant_calls if c.get("called") and c.get("cpic_function") == "Unknown function"]
    inferred = max(round(activity + sum((c.get("inferred_impact") or 0.0) * int(c.get("dosage") or 0) for c in unknown), 4), 0.0)
    label, code, cls = classify(inferred, gene_def["phenotype_bins"])
    return {
        "phenotype": (f"{UNKNOWN_FUNCTION_PHENOTYPE} -- CPIC assigns no phenotype to a diplotype with "
                      f"{copies} cop{'y' if copies == 1 else 'ies'} of an unknown-function allele"),
        "phenotype_code": "IND", "phenotype_class": "pheno-indeterminate",
        "indeterminate": True, "activity_score": None,       # spread over the scored result, which these two replace
        "estimated_phenotype": label, "estimated_phenotype_code": code, "estimated_phenotype_class": cls,
        "estimated_activity": inferred,
        "estimated_activity_line": (f"Estimated activity score if the tag carries the allele it stands in for: "
                                    f"{inferred:g}, which is {label}."),
        "estimated_activity_label": ESTIMATED,
        "estimated_activity_basis": ("CPIC's own consultation text for this diplotype: one copy of the tag licenses an "
                                     "intermediate and two a poor metabolizer, which this applies as the allele's function "
                                     "impact; an inference from a tag, not a measured call"),
        "estimated_activity_source": gene_def["cpic_guideline"],
        **(tag_allele_chance(gene_name, unknown[0]["rsid"]) if unknown else {}),
    }


def unknown_function_copies(gene_def: dict, variant_calls: list[dict]) -> int:
    """How many copies of an unknown-function allele were called, for a gene whose CPIC table makes such a diplotype Indeterminate.

    0 when the gene does not set `unknown_function_indeterminate`, or no such allele was called."""
    if not gene_def.get("unknown_function_indeterminate"):
        return 0
    return sum(int(c.get("dosage") or 0) for c in variant_calls
               if c.get("called") and c.get("cpic_function") == "Unknown function")
def masked_activity_fields(gene_def: dict, variant_calls: list[dict], baseline: float, activity: float) -> dict:
    """The line that makes a masked score's arithmetic readable, with its label and source; {} when nothing was masked.

    Without it the card prints a called increased-function allele at impact 0 beside a score the reader cannot
    reproduce -- 2.0 - 1.0 + 0.5 is 1.5, not 1.0 -- and the reason, already computed, never reaches the page (E-272).
    """
    from core.provenance_labels import CALCULATED_FROM_PUBLISHED
    masked = [c for c in variant_calls if c.get("masked_note")]
    if not masked:
        return {}
    applied = [c for c in variant_calls if c.get("called") and c.get("applied_impact")]
    # Activity scores read as 1.0 and 2.0 everywhere else, so the arithmetic is written the same way.
    parts = [f"baseline {baseline:.1f}"]
    parts += [f"{c['applied_impact']:+.1f} for {c['star_allele']} ({c['rsid']})" for c in applied]
    parts += [f"{c['masked_impact']:+.1f} for {c['star_allele']} ({c['rsid']}) withdrawn" for c in masked]
    return {"masked_activity_line": f"Activity score {activity:.1f}: " + ", ".join(parts) + ".",
            "masked_activity_label": CALCULATED_FROM_PUBLISHED,
            "masked_activity_basis": MASKED_BASIS,
            "masked_activity_source": MASKED_SOURCE}


def phase_fields_for(gene: str, variant_calls: list[dict]) -> dict:
    """`phase_chance` for the call that carries an unphased caveat, or {} when none does (E-273).

    The caveat itself was computed and never rendered: a TPMT genome heterozygous at both sites was reported an
    Intermediate Metabolizer and the page never said a poor metabolizer could not be excluded, which is a tenfold
    difference in a thiopurine dose."""
    from pgx.frequencies import phase_chance
    for c in variant_calls:
        if c.get("phase_caveat") and c.get("dosage") == 1 and c.get("effective_dosage", 1) == 0:
            return phase_chance(gene, c["rsid"])
    return {}
