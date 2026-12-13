# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Drug genes CPIC defines alleles for that the PGx card does not score, called from the callset (lane A, E-842 onward, 2026-12-04).

Layer: L1 analysis (pgx). Consumer: `pgx.drug_phenotypes.call_all`, which adds each gene here to the `drug_phenotypes` entries beside the four it already calls.

CFTR (CPIC ivacaftor guideline, E-843): CPIC's table names every pair of its 103 ivacaftor-responsive variants and its one non-responsive reference sequence. The call is carried in
`cpic_phenotype` for display only; `phenotype_code` stays "IND", so no drug row or tier reads it and the ivacaftor rows are byte-identical with or without the entry.

IFNL3 (E-845): CPIC's two alleles name the rs12979860 base (reference C, variant T, GRCh38 plus strand); its guideline is retired and the database has no recommendation text, so the entry is the genotype alone.

CYP3A4 (E-846): CPIC defines no alleles for it; *22 (rs35599367) and *20 (rs67666821) are read from `data/pgx_definitions/published_genes_allele_definitions.json`
(`tools/builders/build_pgx_published_definitions.py`, each tied to its paper) and shown with the function that paper reports, labeled Estimated (literature). No recommendation.

CYP4F2 (CPIC warfarin guideline, Johnson 2017, PMID 28198005). CPIC's CYP4F2 table says: "CYP4F2 diplotype to phenotype translation is not applicable to the warfarin guideline"
(`data/cpic_cc0/diplotype_tables.json`): it defines no phenotype and no allele function. This module therefore names the DIPLOTYPE read at CPIC's own defining positions
(`pgx.definition_calls`, definitions in `data/pgx_definitions/extra_genes_allele_definitions.json`, CC0) and states that CPIC gives no phenotype for it. It writes no
recommendation of its own and changes no dose in the tables: the entry's phenotype code is "IND" so no reader that tiers drugs by phenotype uses it.

CYP4F2 WARFARIN LINE (E-883, project go-ahead 2026-12-05). CPIC does give one CYP4F2 dosing sentence, in the non-African-ancestry recommendation (item 4 of the 2017 update, "OPTIONAL"). When a *3 allele is read, the
entry carries CPIC's sentence VERBATIM in `cpic_dosing` with its ancestry condition and citation, and the warfarin drug row prints what the one display policy gives for it (`report/pages/pgx.py`, `core/pgx_display_policy.py`: the pointer to the guideline by default). No number is computed: CPIC gives 5-10% and
says nothing separate for two *3 alleles, so none is made up. The sentence is CPIC's, from `cpic_data/PA166104949.json` (CPIC warfarin guideline annotation).
"""
from __future__ import annotations

from typing import Any

from pgx import definition_calls

GENES: tuple[str, ...] = ("CYP4F2", "CFTR", "IFNL3", "CYP3A4")
#: CPIC's own words (Johnson 2017, PMID 28198005, as printed in its warfarin guideline annotation): the condition they are given under, and item 4 of that recommendation, unchanged.
CPIC_CYP4F2_CONDITION = "In patients who self-identify as non-African ancestry"
CPIC_CYP4F2_SENTENCE = "If the CYP4F2*3 (i.e., rs2108622, c.1297A, p.433Met) allele is also detected, increase the dose by 5-10%. This recommendation is also considered OPTIONAL."
CPIC_CYP4F2_CITATION = "CPIC guideline for warfarin, 2017 update (Johnson 2017, PMID 28198005)"
#: Genes whose CPIC table does define a result. It is carried in `cpic_phenotype` for display and NEVER in `phenotype`/`phenotype_code`, which stay Indeterminate/IND so that no drug row,
#: tier or "For your phenotype" marker reads it: the existing drug output (ivacaftor included) is byte-identical with or without the entry.
HAS_RESULT = {"CFTR": "CPIC's CFTR result (ivacaftor guideline, Clancy 2014, PMID 24598717) describes ivacaftor response in people with cystic fibrosis; it is not a finding about carrier status"}
NO_PHENOTYPE = {"CYP3A4": ("CPIC defines no CYP3A4 alleles, phenotype or recommendation (its database lists only level C gene-drug pairs), so no phenotype and no recommendation is shown; "
                           "each allele carries the function its own paper reports, labeled Estimated (literature)"),
                "IFNL3": ("CPIC's IFNL3 (IL28B) guideline for peginterferon alfa regimens (Muir et al., PMID 24096968) is retired, and CPIC's database holds no recommendation or "
                          "phenotype rows for it, so only the rs12979860 genotype is shown, as CPIC's allele names; no recommendation is shown"),
                "CYP4F2": "CPIC defines no CYP4F2 phenotype: its diplotype-to-phenotype translation is not applicable to the warfarin guideline (Johnson 2017, PMID 28198005)"}


def _sites_of(gene: str, allele: str) -> frozenset:
    return frozenset((int(s["position"]), str(s.get("allele"))) for s in ((definition_calls.genes().get(gene) or {}).get("alleles", {}).get(allele) or {}).get("sites", []))


def contained_in_unread(gene: str, diplotype: str | None, not_read: list[str]) -> str | None:
    """The first named allele whose defining sites are all part of an allele this input did not read (S1, 2026-12-06), or None.

    CPIC's CYP4F2 *4 is the *3 variant plus another; an input that reads only the shared site sees "*3" and cannot rule out *4, which needs the other site. Naming *3 there would be a statement about an allele the input did not settle (and
    a warfarin line keyed on *3 would show it). Such a diplotype is withheld, with the reason, and the alleles not read stay listed."""
    if not diplotype:
        return None
    unread = {a: _sites_of(gene, a) for a in not_read}
    for a in dict.fromkeys(diplotype.split("/")):
        mine = _sites_of(gene, a)
        if mine and any(mine < sites for sites in unread.values()):
            return a
    return None


def call(gene: str, snps_df: Any = None, reader: Any = None) -> dict[str, Any]:
    """One gene's entry: the named diplotype (or the pairs that fit), the alleles not read, and CPIC's statement that it defines no phenotype. Never raises for missing data."""
    c = definition_calls.call_gene(gene, snps_df, reader)
    out: dict[str, Any] = {"gene": gene, "method": c.get("method", "CPIC allele definitions read at every defining position"), "phenotype": "Indeterminate",
                           "phenotype_code": "IND", "diplotype": c.get("diplotype"), "cpic_note": NO_PHENOTYPE.get(gene, ""), "alleles_not_read": c.get("alleles_not_read", []),
                           "n_positions": c.get("n_positions"), "n_positions_read": c.get("n_positions_read"), "cpic_gene_version": c.get("cpic_gene_version"),
                           "source": c.get("source")}
    if gene in HAS_RESULT:
        res = c.get("cpic_results") or []
        out["cpic_phenotype"] = res[0] if len(res) == 1 and res[0] else None
        out["cpic_note"] = HAS_RESULT[gene]
        out["pair_results"] = c.get("pair_results", {})
    held = contained_in_unread(gene, out["diplotype"], out["alleles_not_read"])
    if held:
        out.update(diplotype=None, pairs=None, reason=f"{held} cannot be told from an allele that needs positions this input did not read, so no diplotype is named; the alleles not read are listed")
        c = {**c, "diplotype": None}
    fns = (definition_calls.genes().get(gene) or {}).get("functions")
    if fns and out["diplotype"]:
        out["published_function"] = {a: fns[a] for a in dict.fromkeys(out["diplotype"].split("/")) if a in fns}
    if gene == "CYP4F2" and out["diplotype"] and "*3" in out["diplotype"].split("/"):
        out["cpic_dosing"] = {"condition": CPIC_CYP4F2_CONDITION, "text": CPIC_CYP4F2_SENTENCE, "citation": CPIC_CYP4F2_CITATION, "star3_copies": out["diplotype"].split("/").count("*3")}
    for k in ("pairs", "unresolved_reason", "reason"):
        if k not in out and c.get(k):
            out[k] = c[k]
    return out


__all__ = ["GENES", "NO_PHENOTYPE", "call"]
