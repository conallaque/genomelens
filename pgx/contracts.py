# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shapes of the `pgx` results that later pipeline stages read: the drug-gene calls, HLA and compound interactions.

Layer: L1 analysis. Types only: a `TypedDict` is an ordinary `dict` at run time, so these
contracts describe the values without changing them. Every key is optional (`total=False`). `tests/structure/
test_contracts_match_runs.py` checks each contract against the shapes recorded from real runs
(`validation/contract_shapes.json`); `CONNECTIONS.md` links each value to its contract.
"""
from __future__ import annotations

from typing import Any, TypedDict


class ActionableFinding(TypedDict, total=False):
    """One row of `actionable_findings`: a drug whose standard dosing a phenotype changes."""
    gene: str
    phenotype: str
    phenotype_class: str
    drug: str
    recommendation: str                # the guideline's recommendation for this phenotype
    guideline: str                     # the CPIC guideline it comes from
    coverage_caveat: str               # what a partial panel could not see at this gene ("" when nothing)


class PgxResult(TypedDict, total=False):
    """`pgx_result`: star-allele and phenotype calls per gene, from `pgx/core.py::analyze_pgx` (stage 7)."""
    per_gene: dict[str, dict[str, Any]]          # gene -> its call: phenotype, phenotype code and class, activity, variant calls
    actionable_findings: list[ActionableFinding] # genes with a PM, IM, UM, RM or POS phenotype and a drug recommendation for it
    n_genes_tested: int                          # genes in `per_gene`
    n_actionable_findings: int
    novelty_panels: list[dict[str, Any]]         # light-touch genotype lookups per section (`analyze_novelty_panels`); [] on failure
    database_findings: list[dict[str, Any]]      # drug-database matches (`analyze_drug_database`); [] on failure
    n_database_findings: int
    drug_database_source: str                    # "clinpgx", "cpic_cc0" or "" (none available in this build)
    drug_database_license_block: str             # why the licensed drug database may not be used in this build, or ""
    read_not_phenotyped: dict[str, bool]         # genotyped-but-not-phenotyped card genes (ABCG2) -> whether this genome has a result there (D2)
    drug_phenotypes: dict[str, dict[str, Any]]   # CPIC phenotype per gene the drug rows need and no gene card covers (G6PD, CYP2B6, NAT2, ABCG2, MT-RNR1), from the callset (D-A-308)
    drug_database_freshness: dict[str, Any]      # age and provenance of the drug database, or an explicit unknown
    hla_drug_calls: list[dict[str, Any]]         # the HLA drug-row calls from the T1K typing (B*57:01, B*58:01, B*15:02, A*31:01): state carried / not_carried / not_determined, label, floor, tag beside it; [] without a typing (RC9)


class HlaResult(TypedDict, total=False):
    """`hla_result`: clinically actionable HLA alleles imputed from tag SNPs (`pgx/hla.py::HLA_TAGS`), from `pgx/hla.py::
    analyze_hla` (stage 10); None when the stage caught a failure. A tag is a proxy, never an observed allele; where a
    direct typing from the reads covers an allele's locus (`hla_from_reads`), that row is answered by the typing and the
    tag result is kept beside it. Every key is present whenever the function returns."""
    alleles: list[dict[str, Any]]      # one row per curated allele: allele, status ("negative", "carrier (heterozygous)",
                                       # "homozygous", "untested", "no_tag_available"), dosage (copies, or None),
                                       # confidence, called and untested tags; direct-typed rows add typing_method "direct"
    direct_typing: dict[str, Any] | None  # source, alleles and n_answered of the direct typing; None without one
    carrier_alleles: list[str]         # the alleles with status "carrier (heterozygous)" or "homozygous"
    n_alleles_tested: int              # rows in `alleles`
    n_alleles_called: int              # rows not "untested" and not "no_tag_available"
    n_carrier_alleles: int             # rows in `carrier_alleles`
    transplant_context: str            # fixed explanatory text on HLA matching (not from this genome)
    infection_context: list[dict[str, Any]]  # fixed HLA-infection associations: hla, association (not from this genome)


class InteractionsResult(TypedDict, total=False):
    """`interactions_result`: multi-variant patterns (MTHFR, HFE, F5 and others), from `pgx/interactions.py::
    detect_interactions` (stage 7); None (stage 6's placeholder) when stage 7 caught a failure. Every key is present whenever the function
    returns."""
    findings: list[dict[str, Any]]     # patterns that fired: title, severity ("low", "moderate", "high"), variants,
                                       # interpretation, action
    withheld: list[dict[str, Any]]     # rules asked and not answerable (a missing input such as GSTM1 copy number):
                                       # title, reason, resolved_inputs, missing_input, what_would_resolve_it; not negatives
    n_withheld: int
    n_findings: int
    high_severity_count: int           # findings at severity "high"
    moderate_severity_count: int       # findings at severity "moderate"
