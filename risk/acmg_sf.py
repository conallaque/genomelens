# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ACMG Secondary Findings gene list, version 3.3: the one copy of it (2026-11-23, lane B, B7).

Moved here from `econ/research/acmg_secondary_findings.py`, which keeps the version's history, its citation and its
reporting rules and imports this list, so that `risk/clinical_variants.py` can label findings from the current
version: `risk` may not import `econ` (the layering ratchet), and the screen's label had stayed on an older 48-gene
map. The list's history, citation and reporting constraints stay with the econ module; what the SCREEN needs from the list
(each gene's inheritance and which variants the list reports) is kept here, below the gene list, with its sources.
"""
from __future__ import annotations

VERSION = "3.3"
PMID = "40568962"

#: THE LIST ITSELF, grouped as the source groups it.
#:
#: A NOTE ON THE SECTION TALLIES, because they look wrong and are not.
#: The source's per-section counts are smaller than the symbols listed
#: under them, because a section tallies gene-DISEASE rows while a gene
#: appearing against two diseases is listed once. The deduplicated union
#: is what matters and it is 84, which reconciles two independent ways:
#: it matches the count returned by the public-domain mirror, and
#: subtracting the three additions leaves exactly the previous total.
GENES_BY_SECTION: dict[str, tuple[str, ...]] = {
    "cancer_predisposition": (
        "APC", "RET", "BRCA1", "BRCA2", "PALB2", "SDHD", "SDHAF2",
        "SDHC", "SDHB", "MAX", "TMEM127", "BMPR1A", "SMAD4", "TP53",
        "MLH1", "MSH2", "MSH6", "PMS2", "MEN1", "MUTYH", "NF2", "STK11",
        "PTEN", "RB1", "TSC1", "TSC2", "VHL", "WT1"),
    "cardiovascular_disease_predisposition": (
        "FBN1", "TGFBR1", "TGFBR2", "SMAD3", "ACTA2", "MYH11", "PKP2",
        "DSP", "DSC2", "TMEM43", "DSG2", "RYR2", "CASQ2", "TRDN",
        "TNNT2", "LMNA", "FLNC", "TTN", "BAG3", "DES", "RBM20", "TNNC1",
        "PLN", "COL3A1", "LDLR", "APOB", "PCSK9", "MYH7", "MYBPC3",
        "TNNI3", "TPM1", "MYL3", "ACTC1", "PRKAG2", "MYL2", "KCNQ1",
        "KCNH2", "SCN5A", "CALM1", "CALM2", "CALM3"),
    "inborn_errors_of_metabolism": (
        "BTD", "CYP27A1", "GLA", "HFE", "OTC", "GAA", "ABCD1"),
    "other_disease_phenotypes": (
        "ACVRL1", "ENG", "TTR", "RYR1", "CACNA1S", "HNF1A", "RPE65",
        "ATP7B"),
}


def genes() -> tuple[str, ...]:
    """The deduplicated v3.3 list."""
    return tuple(sorted({g for sec in GENES_BY_SECTION.values() for g in sec}))


def is_on_current_list(gene: str) -> bool:
    """Membership in the CURRENT version, not a historical one."""
    return str(gene or "").upper() in _CURRENT


_CURRENT = frozenset(genes())


# ── what the list says about each gene, for the screen (2026-11-23, lane B, B7b) ─────────────────────────────────────────────────────
#: WHERE THESE FACTS COME FROM. Table 1 of the v3.3 policy statement (Lee et al., Genet Med 2025;27(8):101454; PMID 40568962; DOI
#: 10.1016/j.gim.2025.101454; PMC12318660), read in full text through the PubMed connector on 2026-11-23: each gene's inheritance and the
#: variants the list says to report. Only those facts are kept, no text. ClinGen's per-gene notes (CC0) say which variants are reportable for
#: the genes in UNCHECKED_RULES; the copy read was retrieved 2026-11-18 and holds the same 84 symbols as `genes()` (checked once; the hash
#: below identifies the copy).
SOURCES = {
    "policy_statement": {"pmid": PMID, "doi": "10.1016/j.gim.2025.101454", "pmc": "PMC12318660", "table": "Table 1",
                         "read": "2026-11-23, PMC full text through the PubMed connector"},
    "clingen_notes": {"url": "https://search.clinicalgenome.org/api/genes/acmg", "license": "CC0 1.0", "retrieved": "2026-11-18",
                      "bytes": 54071, "sha256": "d15fb7217689aac383b98922c0148b70362c4c410522dffee1d48157284f1468", "symbols": 84},
}

#: Genes whose inheritance is not autosomal dominant, with Table 1's code: AR autosomal recessive, XL X-linked, SD semidominant (LDLR, which
#: the screen places with the dominant genes). Every other gene on the list is AD.
_NOT_AD = {"AR": ("ATP7B", "BTD", "CASQ2", "CYP27A1", "GAA", "HFE", "MUTYH", "RPE65", "TRDN"),
           "XL": ("ABCD1", "GLA", "OTC"),
           "SD": ("LDLR",)}
INHERITANCE: dict[str, str] = {g: next((code for code, gs in _NOT_AD.items() if g in gs), "AD") for g in genes()}

#: The genes the list reports only with two pathogenic or likely pathogenic variants, "even when phase is undetermined" (Table 1, footnote
#: a). HFE is autosomal recessive too, but the list narrows it further, to one variant.
BIALLELIC: frozenset[str] = frozenset(g for g in _NOT_AD["AR"] if g != "HFE")

#: HFE p.C282Y (rs1800562, G>A on the plus strand): the only HFE result the list reports, and then only as a homozygote (Table 1, "HFE
#: p.C282Y homozygotes only"). (chromosome, position, ref, alt) in each build; checked against data/rsid_grch38_coordinates.tsv and against the
#: installed ClinVar tables, where it is a Pathogenic record at both.
HFE_C282Y: frozenset[tuple] = frozenset({("6", 26093141, "G", "A"), ("6", 26092913, "G", "A")})

#: ClinVar's molecular-consequence terms (Sequence Ontology; ClinVar writes a stop-gain as "nonsense") that make a TTN variant truncating. The
#: list reports only truncating TTN variants (Table 1, footnote f).
TRUNCATING_CONSEQUENCES = frozenset({"frameshift_variant", "nonsense", "stop_gained", "splice_donor_variant", "splice_acceptor_variant"})

#: What the list narrows beyond "all pathogenic and likely pathogenic", where the screen CANNOT check it. A finding in one of these genes says
#: so in its note instead of being counted as plainly reportable. Paraphrased from ClinGen's notes and Table 1's footnotes; the screen checks
#: only the rules named above (two variants, HFE, ABCD1, TTN truncating).
UNCHECKED_RULES: dict[str, str] = {
    "APC": "variants for classic or attenuated polyposis count; gastric-polyposis promoter variants do not",
    "APOB": "only missense variants tied to high cholesterol count; nonsense and frameshift variants do not",
    "LMNA": "variants with case-level evidence of cardiac disease count, and so do loss-of-function variants; missense variants never tied to "
            "cardiac disease do not",
    "MYH7": "variants tied to cardiomyopathy count; variants tied to skeletal myopathy do not",
    "PCSK9": "only gain-of-function variants count; loss-of-function variants do not",
    "RET": "only gain-of-function variants count; loss-of-function variants do not",
    "RYR1": "only variants tied to malignant hyperthermia count, not neuromuscular disease",
    "SMAD4": "variants for juvenile polyposis and hereditary hemorrhagic telangiectasia count; the four Myhre syndrome missense variants do not",
    "TGFBR1": "missense variants in the kinase domain count; truncating variants and receptor-domain missense variants do not",
    "TRDN": "only variants in exons 1 to 8 of transcript NM_001256021.1 count",
    "TTN": "only truncating variants in exons with a high percent-spliced-in value count (the screen checks the first, not the second)",
}


def inheritance(gene: str) -> str | None:
    """Table 1's inheritance code for a gene on the list (AD, AR, XL or SD), or None for a gene that is not on it."""
    return INHERITANCE.get(str(gene or "").upper())


def is_truncating(consequence: str | None) -> bool:
    """Whether a ClinVar molecular-consequence string (comma-separated terms) names a truncating consequence."""
    return any(t.strip() in TRUNCATING_CONSEQUENCES for t in str(consequence or "").split(","))


#: The genes the variant watch's coverage list held before v3.3: the screen's earlier 48-gene map, which carried CDH1 and EPCAM and lacked
#: 38 genes of the list. Kept so that what is priced or gated by coverage does not move with the relabeling: see
#: econ/adapters/facts.py::callable_genes.
COVERED_BEFORE_V33: frozenset[str] = frozenset({
    "APC", "APOB", "ATP7B", "BMPR1A", "BRCA1", "BRCA2", "CDH1", "COL3A1", "DSP", "EPCAM", "FBN1", "GLA", "KCNH2", "KCNQ1", "LDLR",
    "LMNA", "MLH1", "MSH2", "MSH6", "MUTYH", "MYBPC3", "MYH7", "NF2", "OTC", "PALB2", "PCSK9", "PKP2", "PMS2", "PTEN", "RET",
    "RYR1", "RYR2", "SCN5A", "SDHB", "SDHD", "SMAD4", "STK11", "TGFBR1", "TGFBR2", "TNNI3", "TNNT2", "TP53", "TPM1", "TSC1",
    "TSC2", "TTR", "VHL", "WT1"})
