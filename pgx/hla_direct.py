# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The HLA-B*57:01 call on the PGx card, answered by a direct typing when one covers it (RC7 D-A-304, "Wire them in", 2026-12-02).

THE DEFECT. The PGx gene card and the drug-by-gene grid called HLA-B*57:01 from one tag SNP (rs2395029, `pgx/core.py`), while the allergy section, from the same run, said an HLA typing had been supplied and that HLA alleles are
never inferred from SNPs. The typing (T1K on the alignment, `hla_from_reads`) reached `pgx/hla.analyze_hla` and never the card.

THE FIX. `apply` takes the card's result and the direct typing. Where the typing answers B*57:01 at two fields (`pgx/hla.apply_direct_typing`, the one place that decides whether a typing covers an allele), the card's call is the typing's:
POSITIVE for a carrier or homozygote, NEGATIVE for a typed non-carrier, and the card says "direct typing" where it said "tag". The tag call is kept beside it and never decides. Where the typing does not cover the allele
the card is returned unchanged. The recommendation strings (`drug_recs`) are the card's own and are not touched: only which call is made changes.
"""
from __future__ import annotations

ALLELE = "HLA-B*57:01"


def apply(result: dict, typing: dict | None) -> dict:
    """`result` (the HLA-B*57:01 gene result) with the direct typing's call, or `result` unchanged."""
    if not typing or str(typing.get("method", "")).lower() != "direct" or not result.get("is_binary"):
        return result
    from pgx.hla import HLA_TAGS, apply_direct_typing
    allele_def = next((d for d in HLA_TAGS if d.get("allele") == ALLELE), None)
    if allele_def is None:
        return result
    row = apply_direct_typing({"allele": ALLELE, "status": "untested", "dosage": None}, allele_def, typing)
    if row.get("typing_method") != "direct":
        return result
    positive = bool(row["dosage"])
    return {**result, "indeterminate": False, "confidence": "direct typing", "confidence_note": f"Typed directly: {', '.join(row['typed_alleles'])} ({row['typing_source']}).",
            "binary_result": "POSITIVE (direct typing)" if positive else "Negative (direct typing)",
            "phenotype": "POSITIVE for HLA-B*57:01 (direct typing)" if positive else "Negative for HLA-B*57:01 (direct typing)",
            "phenotype_code": "POS" if positive else "NEG", "phenotype_class": "pheno-pm" if positive else "pheno-nm",
            "typing_method": "direct", "typed_alleles": row["typed_alleles"], "typing_source": row["typing_source"],
            "tag_result": {"phenotype": result.get("phenotype"), "phenotype_code": result.get("phenotype_code")}}
