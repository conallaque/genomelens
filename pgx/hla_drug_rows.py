# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The HLA drug-gene calls the reads give, row by row (RC9, 2026-12-05; exceed-plan item 2; the project's "Wire them in" ruling and the coordinator's conditions of 2026-12-05).

THE GAP. T1K's typing of the reads (`core.hla_t1k`, stage 3) already answered the HLA-B*57:01 card (`pgx/hla_direct.py`) and the allele table (`pgx/hla.analyze_hla`), but the drug rows that name HLA-B*15:02, HLA-A*31:01 and
HLA-B*58:01 (carbamazepine, oxcarbazepine, phenytoin, lamotrigine, allopurinol) had no call at all: those three alleles have no tag SNP, so the medication lookup said only that the gene is not phenotyped here.

WHAT A ROW SAYS. One row per allele in `ALLELES`, from the direct typing alone:
  carried          T1K typed the allele's gene with quality above 0 at both alleles and one or both of them is this allele at two fields;
  not_carried      the gene is typed at that confidence and neither allele is this one (a null `N` allele is not expressed and does not count);
  not_determined   the gene was typed without that confidence, was not typed, or no direct typing exists. NEVER "not carried": a typing that cannot support an absence says "not determined from reads".
Each row is labeled "direct typing from reads (T1K)" with the stated floor and the typed alleles, and carries the tag result beside it where a tag exists (B*57:01 only; B*15:02, A*31:01 and B*58:01 have none). Where a tag
and the typing disagree, the row shows both and says so.

WHAT IT DOES NOT TOUCH. No `drug_recs`, recommendation, dosing or prescribing string is written here. A carried row points at the allele's existing clinical text in `pgx.hla.HLA_TAGS`, verbatim, and nothing else.
"""
from __future__ import annotations

from typing import Any

LABEL = "direct typing from reads (T1K)"
NOT_DETERMINED = "not determined from reads"
#: allele -> the drugs whose row it answers (names only; the recommendation is the allele's existing text)
ALLELES: dict[str, tuple[str, ...]] = {
    "HLA-B*57:01": ("abacavir",),
    "HLA-B*58:01": ("allopurinol",),
    "HLA-B*15:02": ("carbamazepine", "oxcarbazepine", "phenytoin", "lamotrigine"),
    "HLA-A*31:01": ("carbamazepine",),
}

#: the validation basis printed in small type beside a typed call (validation/hla_drug_alleles_t1k_2026-12-05.md): 20 public carriers per allele, none missed, computed truth
VALIDATION_BASIS = ("Validated on 20 public 1000 Genomes carriers of this allele and 79 non-carriers: all 20 carriers were found (95% lower bound on sensitivity 86%) and no non-carrier was called a carrier; "
                    "the reference types are computed from exome data, not laboratory-typed.")
#: alleles whose validation carriers were mostly European, so the check says little about carriers of East Asian ancestry
ANCESTRY_CAVEAT = {"HLA-B*57:01": "2", "HLA-A*31:01": "3"}


def validation_note(allele: str) -> str:
    n = ANCESTRY_CAVEAT.get(allele)
    extra = f" Only {n} of the 20 carriers were of East Asian ancestry, so this check says little about carriers of that ancestry." if n else ""
    return VALIDATION_BASIS + extra


def _two(a: str) -> list[str]:
    return a.replace("HLA-", "").split(":")[:2]


def _clinical_text(allele: str) -> str | None:
    from pgx.hla import HLA_TAGS
    d = next((x for x in HLA_TAGS if x.get("allele") == allele), None)
    return " ".join(t for _, t in d.get("clinical", [])) if d and d.get("clinical") else None


def _tag_state(allele: str, tag_calls: dict[str, str] | None) -> str | None:
    """The tag SNP's call for the allele ('carried' or 'not_carried'), or None when no tag exists or it was not read."""
    return (tag_calls or {}).get(allele)


def _row(allele: str, typing: dict | None, tag_calls: dict[str, str] | None) -> dict[str, Any]:
    base: dict[str, Any] = {"allele": allele, "drugs": list(ALLELES[allele]), "label": LABEL, "quality_floor": (typing or {}).get("quality_floor", ""),
                            "tag_result": _tag_state(allele, tag_calls), "tag_exists": allele in (tag_calls or {}), "typed_alleles": [], "disagrees_with_tag": False, "recommendation": None}
    if not typing or str(typing.get("method", "")).lower() != "direct":
        return {**base, "state": "not_determined", "reason": "no direct typing from the reads exists for this input, so the call is " + NOT_DETERMINED}
    locus = allele.replace("HLA-", "").split("*")[0]
    gene = "HLA-" + locus
    if gene in (typing.get("typed_not_confident") or []):
        return {**base, "state": "not_determined", "reason": f"{gene} was typed below the confidence floor ({typing.get('quality_floor', 'quality above 0 at both alleles')}), so the call is {NOT_DETERMINED}, never \"not carried\""}
    want = _two(allele)
    at_locus = [a for a in typing.get("alleles") or [] if a.replace("HLA-", "").split("*")[0] == locus]
    if len(at_locus) != 2:
        return {**base, "state": "not_determined", "reason": f"{gene} was not typed from the reads, so the call is {NOT_DETERMINED}"}
    n = sum(1 for a in at_locus if not a.endswith("N") and _two(a)[:2] == want)
    state = "carried" if n else "not_carried"
    row = {**base, "state": state, "copies": n, "typed_alleles": list(at_locus), "confidence": f"{typing.get('quality_floor', 'quality above 0')}; two-field resolution",
           "source": typing.get("source", ""), "reason": f"typed directly from the reads: {', '.join(at_locus)}", "validation": validation_note(allele)}
    if state == "carried":
        row["recommendation"] = _clinical_text(allele)          # the allele's existing clinical text, verbatim
    tag = base["tag_result"]
    if tag and tag != state:
        row["disagrees_with_tag"] = True
        row["flag"] = f"the tag SNP says {tag.replace('_', ' ')} and the direct typing says {state.replace('_', ' ')}: both are shown, and the typing is the call"
    return row


def build(typing: dict | None, tag_calls: dict[str, str] | None = None) -> list[dict[str, Any]]:
    """The rows for `ALLELES`; empty when there is no typing input at all (an input with no alignment shows no direct-typing block)."""
    if not typing:
        return []
    return [_row(a, typing, tag_calls) for a in ALLELES]


def for_drug(rows: list[dict[str, Any]] | None, gene: str) -> dict[str, Any] | None:
    """The row for `gene` (an HLA allele name as the medication table spells it), or None."""
    return next((r for r in rows or [] if r["allele"] == gene), None)
