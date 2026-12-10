# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shapes of the `core` results that later pipeline stages read: QC, the tier-1 rows, and the genome table.

Layer: L0 foundation. Types only: a `TypedDict` is an ordinary `dict` at run time, so these
contracts describe the values without changing them. Every key is optional (`total=False`) because a producer leaves
some out on some paths. `tests/structure/test_contracts_match_runs.py` checks each contract against the shapes recorded
from real runs (`validation/contract_shapes.json`); `CONNECTIONS.md` links each value to its contract.
"""
from __future__ import annotations

from typing import Any, TypedDict


class SexContext(TypedDict, total=False):
    """How `inferred_sex` was settled (`pipeline/common.py::resolve_stated_sex`)."""
    state: str | None                  # "SEX_KNOWN_FEMALE", "SEX_KNOWN_MALE" or "SEX_UNRESOLVED" (`econ/totals/modeled_total.py::sex_state`)
    source: str | None                 # "verified_public_metadata", "genomic_inference", "read_depth_karyotype", "operator_stated_unverified", "conflict_withheld"
    detail: Any                        # the evidence behind `source` (the public source, or the genomic sex evidence)
    conflict: dict[str, str] | None    # the two disagreeing sources when they conflict; None otherwise


class QcResult(TypedDict, total=False):
    """`qc_result`: input quality and callability, from `core/qc.py::run_qc` (stage 7), then
    `resolve_stated_sex` (sex fields) and, for a one-sample copy of a multi-sample file, `_with_original_identity`."""
    file_path: str                     # the input file (the original file when a one-sample copy was analyzed)
    file_sha256: str                   # SHA-256 of that file, or "unavailable"
    file_hash: str                     # the first 16 hex digits of `file_sha256` (or "unavailable")
    file_format: str                   # the format the parser detected (chip export, VCF ...)
    analysed_sample: dict[str, Any]    # multi-sample input only: the analyzed column and the one-sample copy's hash
    total_snps: int                    # genotype rows parsed
    no_call_count: int                 # rows with no call
    callability_pct: float             # percent of rows with a call (0-100, two decimals)
    callable_genome: dict[str, Any]    # sequence input only: how much of the genome the file read (`core.qc.callable_genome`)
    autosomal_count: int               # rows on chromosomes 1-22
    x_count: int                       # rows on chrX
    y_count: int                       # rows on chrY
    mt_count: int                      # rows on the mitochondrial chromosome
    inferred_sex: str | None           # "male" or "female" once resolved; a sentence when two sources conflict; else the QC reading
    sex_evidence: dict[str, Any]       # what the QC sex reading rests on (parsed calls, or the VCF's non-PAR chrX)
    sex_context: SexContext            # how sex was finally settled; added by `resolve_stated_sex`
    sex_calls_counts: dict[str, int]   # the called Y and non-PAR X genotype counts the sex read used (y_hom, y_called, x_called, x_het); the second line of evidence for a sex-chromosome copy number
    sex_karyotype: dict[str, Any]      # the sex-chromosome constitution (core.sex_karyotype): karyotype, X and Y copies, ratios, confidence, label, basis; added by `resolve_stated_sex`
    x_copies: int | None               # the X copy number of that call; two or more make a heterozygous X genotype valid in either sex
    sex_source: str | None             # what the final sex rests on: "public_metadata", "measured" or "stated"; None if unresolved
    tier1_match_count: int             # curated tier-1 loci found in the genome
    db_size: int                       # curated tier-1 loci in the database
    tier1_match_pct: float             # `tier1_match_count` as a percent of `db_size` (one decimal)
    tier1_unplaced: list[dict[str, str]]  # VCF input only: curated rows absent by rsID with no genome position (rsid, gene, name)
    strand_flips: list[dict[str, str]]  # only when there was one: registered sites typed on the other strand and flipped to the plus strand at parse (rsid, gene, typed, read_as, plus_alleles, note)
    domain_coverage: dict[str, Any]    # callability per clinical domain, keyed by domain
    average_domain_callability: float  # mean of the domain callabilities, percent (one decimal)
    grade: str                         # input-quality grade shown on page one ("Excellent", "Good", ...)
    grade_class: str                   # the CSS class for that grade
    grade_note: str                    # what the grade does and does not vouch for
    panel_callability: dict[str, Any]  # callability of each curated panel (`core/qc.py::_panel_callability`)


class Tier1Row(TypedDict, total=False):
    """One row of `tier1_results` (a list): a curated tier-1 locus found in the genome, from `core/tier1.py::tier1_lookup`
    (stage 6)."""
    rsid: str
    gene: str
    variant_name: str                  # the curated name of the variant
    category: str                      # the report category the locus belongs to
    my_genotype: str | None            # the genotype read at the locus
    risk_allele: str                   # the curated risk allele
    risk_copies: int | None            # risk alleles counted; None for an insertion/deletion, or where the count is an estimate (`report/dosage.py`)
    significance: str                  # curated significance text
    summary: str                       # curated summary text
    recommendation: str                # curated recommendation text
    cross_references: list[Any]        # other categories that reference this locus
    chip_coverage_note: str | None     # curated note on chip coverage, if any
    source: str                        # "chip" or "imputed"
    evidence: str                      # how the genotype was established ("explicit", "reference_block", "confident_region", "reads")
    unresolved: bool                   # True when the locus cannot be oriented or is an indel: not a clean negative
    unresolved_reason: str             # why it is unresolved; "" when it is not
    r2: float | None                   # imputation quality for an imputed row; None otherwise
    identity_note: str                 # only on a curated row whose rsID is not the variant it names (core/curated_name_identity.py)
    risk_copies_estimated: bool        # only where tier 1 could not confirm a strand: the dosage is `expected_risk_copies`, not a count (E-182)
    expected_risk_copies: float        # P(plus) x copies if plus + P(other) x copies if other strand, three places (`core/tier1.py::strand_estimate`)
    strand_estimate: dict[str, Any]    # expected_copies, p_plus, copies_if_plus, copies_if_other, basis, source, flag, provenance (`core/provenance_labels.py`), reason
    not_interpreted: bool              # only where no value can honestly be given (a reference-equal hereditary row, an uncountable indel, a merged rsID): the genotype is shown (E-182)
    call_state: str                    # only "no_call": the file has no genotype at this position, the one state with no value (`core.tier1.NO_CALL_REASON`)
    read_state: str                    # a no-call row on a run with an alignment: what the reads show at the position (`core.tier1_reads`); the row stays a no-call
    read_estimate: dict                # a no-call indel row: the labeled Estimated reading of the read evidence (`core.indel_no_call_estimates`); the call stays a no-call
    read_call: dict                    # a locus counted from the reads where the callset had no genotype: label, depth, allele counts, statement (`evidence` is "reads")
    read_basis: str                    # that statement as the page prints it


# `snps_df`: the genome table (pandas), indexed by rsID, made in stage 2 (`core/tier1.py::parse_dna_file`) and extended
# in stage 4 (`core/genome_input.py::enrich_and_profile_vcf`) and stage 5 (imputation). Column -> (dtype kind, meaning);
# the dtype kind is the pandas `dtype.kind` letters allowed.
SNPS_DF_INDEX = "rsid"
SNPS_DF_COLUMNS: dict[str, tuple[str, str]] = {
    "chrom": ("O", "chromosome name, as text"),
    "pos": ("uifO", "position on the detected build (an object column once VCF rows are added)"),
    "genotype": ("O", "the two-allele genotype string; None for a row added from a reference block or unreconciled"),
    "source": ("O", "where the row came from: the parser's source, or 'wgs', 'wgs_refblock', 'wgs_unreconciled'"),
    "alt_dosage": ("uif", "VCF input only: copies of the ALT allele, a float column (0 for a reference-block row)"),
}
