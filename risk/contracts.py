# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shapes of the `risk` results that later pipeline stages read: the carrier screen and the ClinVar variants.

Layer: L1 analysis. Types only: a `TypedDict` is an ordinary `dict` at run time, so these
contracts describe the values without changing them. Every key is optional (`total=False`). `tests/structure/
test_contracts_match_runs.py` checks each contract against the shapes recorded from real runs
(`validation/contract_shapes.json`); `CONNECTIONS.md` links each value to its contract.
"""
from __future__ import annotations

from typing import Any, TypedDict


class CarrierResult(TypedDict, total=False):
    """`carrier_result`: the carrier screen over the curated panel (`core/carrier_variants.py::CARRIER_VARIANTS`), from
    `risk/carrier.py::analyze_carriers` (stage 7). Each list holds panel records: the panel entry's own fields plus
    `dosage` (pathogenic copies, or None), `reason`, `genotype`, `carrier_state` and the clinical-layer fields. The
    dosage buckets answer "how many copies"; the clinical layer, not the bucket, is the clinical answer."""
    assay: str                         # the input's assay type (`core/assay.py`), or "unknown"
    read_callability: dict[str, Any]   # alignment input only: the panel positions read from the reads, as `core/reads.py::assess_carrier_callability` returns them (counts, and per rsID a state, reason and depth). Never priced (stage 16)
    affected: list[dict[str, Any]]     # two pathogenic copies (`carrier_state` "positive_homozygous")
    carriers: list[dict[str, Any]]     # one pathogenic copy (`carrier_state` "positive_heterozygous")
    not_carriers: list[dict[str, Any]] # read, no pathogenic copy (`carrier_state` "negative")
    untestable: list[dict[str, Any]]   # the locus is not in the callset (`reason` "not_in_callset")
    unresolved: list[dict[str, Any]]   # present but the dosage cannot be counted (indel, unorientable ...)
    untested: list[dict[str, Any]]     # every record with no dosage: `untestable` and `unresolved` together
    excluded: list[dict[str, Any]]     # panel rows not screened by decision (redundant or withdrawn), with the reason
    tested: list[dict[str, Any]]       # `affected` + `carriers` + `not_carriers`
    compound_states: list[dict[str, Any]]  # gene-level compound genotypes found among the positives
    n_affected: int
    n_carriers: int
    n_not_carriers: int
    n_untestable: int
    n_unresolved: int
    n_untested: int
    n_excluded: int
    n_tested: int                      # `n_affected` + `n_carriers` + `n_not_carriers`
    n_panel: int                       # panel rows screened: the panel size less `n_excluded`
    n_compound_states: int
    array_ppv_summary: dict[str, Any]  # array input only: the research values attached to positives, by class, and the panel entries that cannot be classed (`risk/array_ppv.py`)


class ClinicalVariantsResult(TypedDict, total=False):
    """`clinical_variants_result`: a VCF screened against the distilled ClinVar table, from `risk/clinical_variants.py::
    analyze_clinical_variants` (stage 12, VCF input only; None otherwise). Without a usable table it is `available`
    False with `reason` and `negative_disclaimer` only."""
    available: bool
    reason: str                        # why no screen ran, when `available` is False
    n_scanned: int                     # VCF records scanned
    n_indel_alleles_screened: int      # insertion and deletion alleles among them, each looked up in ClinVar like a substitution
    n_plp: int                         # pathogenic or likely pathogenic findings (`findings`)
    n_actionable: int
    n_carrier: int
    n_xlinked: int
    n_affected: int                    # affected-consistent findings, including possible compound heterozygotes
    n_vus_in_acmg: int                 # uncertain variants in the ACMG actionable genes
    n_excluded_0star: int              # zero-star records excluded from the findings
    zero_star_noted: list[dict[str, Any]]  # those zero-star records, in brief
    buckets: dict[str, list[dict[str, Any]]]  # findings by category ("carrier", "xlinked", "affected", ...)
    vus_in_acmg: list[dict[str, Any]]
    findings: list[dict[str, Any]]     # the P/LP findings: classification, zygosity, star confidence
    negative_disclaimer: str           # what an absence of findings does not mean
    disclaimer: str
    site_coverage: dict[str, Any]      # how much of the screened positions the callset covers
    assay_scope: str                   # the declared assay scope, or "UNKNOWN"
    assay_scope_note: str
    structural: dict                   # the provider's SV calls as they bear on the ACMG SF genes (`risk.acmg_structural.structural_summary`); absent when no SV file was read
    clinvar_date: str | None           # the ClinVar release the table was built from
    clinvar_stale: bool                # True when that release is older than the freshness threshold
    clinvar_subset_only: bool          # True when only the committed two-record sample subset answered
    coverage_note: str                 # set when `clinvar_subset_only`: this was not a genome-wide screen
    watchlist: dict[str, Any]          # uncertain and conflicting variants kept to notice a reclassification
    copy_number: dict[str, Any]        # added by stage 12 when an SMN copy-number file was read
    gene_status: list[dict[str, Any]]  # added by stage 12 (`pipeline/common.py::_write_variant_watch`): one row per ACMG
                                       # secondary-findings gene, what was found and how much of it the file read
    smn_statement: dict[str, Any]      # added by stage 12: the SMN1 copy-number state and its sentence


class PrsResult(TypedDict, total=False):
    """`prs_result`: the curated polygenic risk panels (`risk/prs.py::PRS_PANELS`), from `risk/prs.py::
    analyze_polygenic_scores` (stage 7); None (stage 6's placeholder) when stage 7 caught a failure. Each `panels` entry carries the panel's
    curated text and its `result`: status "computed" (z-score, percentile, tier, confidence, used and missing variants),
    "insufficient_data" (too few scorable variants, or a variant-only callset with no reference evidence) or
    "not_applicable" (a sex-specific panel and the other sex)."""
    inferred_sex: str | None           # "male", "female", or None when the calls do not decide it
    panels: dict[str, dict[str, Any]]  # panel name -> trait_short, description, reference, population_lifetime_risk,
                                       # high_tier_implication, and the panel's `result`
    headline_findings: list[tuple[str, dict[str, Any]]]  # (name, panel) for tier "Elevated" or "High" at moderate or
                                                          # high confidence; [] when none


class FamilyPlanningResult(TypedDict, total=False):
    """`family_planning_result`: what the carrier findings mean for future children, from `risk/family_planning.py::
    analyze_family_planning` (stage 14). Stage 13 saves it as None first; it stays None when stage 14 caught a failure.
    Every key is present whenever the function returns."""
    available: bool                    # True when any recessive, dominant or mtDNA finding exists, or a carrier result was read
    ancestry_assumption: str           # the partner ancestry the carrier frequencies assume ("European" by default)
    recessive_items: list[dict[str, Any]]  # recessive and semi-dominant carrier or affected findings: partner carrier
                                           # frequency, child two-copy risk (a probability, None without a curated frequency),
                                           # penetrance, partner test
    dominant_items: list[dict[str, Any]]   # dominant findings: transmission 0.5 per child, penetrance in words, outlook
    mtdna: dict[str, Any]              # sex ("M", "F" or "unknown"), haplogroup, transmission_note, pathogenic_variants,
                                       # screening_note
    hereditary_cancer: list[dict[str, Any]]  # the fixed partner-screening guidance by syndrome (not from this genome)
    n_recessive: int
    n_dominant: int
    n_actionable: int                  # recessive items with a child two-copy risk, plus every dominant item
    summary: str                       # the plain-words paragraph the report opens with
    assay_noun: str                    # how the input is named: "chip", "sequencing" or "input data"


class PhewasResult(TypedDict, total=False):
    """`phewas_result`: predicted quantitative traits and biomarkers (`risk/phewas.py::PHEWAS_TRAITS`), from
    `risk/phewas.py::analyze_phewas` (stage 10); None when the stage caught a failure. Each `traits` entry is the curated
    trait definition plus its `result`: status "ok" (percentile, tier, predicted value), "insufficient" or
    "not_applicable" (a sex-specific trait and the other sex)."""
    traits: dict[str, dict[str, Any]]  # trait name -> category, unit, mean, sd, reference, variants, and its `result`
    by_category: dict[str, list[str]]  # category -> the trait names in it
    headline: list[dict[str, Any]]     # traits at tier "Very high" or "Very low": trait, category, tier, percentile,
                                       # predicted_value (in `unit`), unit; [] when none
    n_traits: int                      # traits in `traits`
    n_scored: int                      # of those, status "ok"
