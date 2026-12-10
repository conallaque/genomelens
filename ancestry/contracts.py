# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shapes of the `ancestry` results that later pipeline stages read: mtDNA and Y-DNA haplogroups, and ancestry.

Layer: L1 analysis. Types only: a `TypedDict` is an ordinary `dict` at run time, so these
contracts describe the values without changing them. Every key is optional (`total=False`). `tests/structure/
test_contracts_match_runs.py` checks each contract against the shapes recorded from real runs
(`validation/contract_shapes.json`); `CONNECTIONS.md` links each value to its contract.
"""
from __future__ import annotations

from typing import Any, TypedDict


class MtResult(TypedDict, total=False):
    """`mt_result`: the mtDNA haplogroup, from `ancestry/mt_haplogroup.py::analyze_mt_haplogroup` (stage 6)."""
    status: str                        # "called", "low_resolution", or "no_data" (too few markers, or a variant-only callset)
    not_callable_reason: str           # "no_data" only: "variant_only_callset" when the file lists only non-reference sites
    assay_noun: str                    # how the report names the input: "chip", "sequencing" or "input data"
    haplogroup: str                    # the call, or "Unknown"
    terminal_haplogroup: str           # the deepest node the marker walk reached
    haplogroup_path: str               # the walked path as text, root to terminal
    path: list[dict[str, Any]]         # the walked nodes, each with its haplogroup and marker status
    walk_status: str                   # how the walk ended ("no_data", "chip_gap" ...)
    confidence: str
    confidence_note: str               # derived (haplogroup-defining) markers matched, out of those expected
    under_resolved: bool               # True when the call stops above where the markers could have gone
    not_tested_branches: list[Any]     # branches below the call that the input does not test
    chip_gaps: list[Any]               # path nodes inferred across missing markers, not confirmed
    contradictions: list[Any]          # markers that disagree with the walked path
    n_branch_points: int               # nodes on the path below the root
    n_confirmed_branch_points: int     # of those, nodes with a confirmed marker
    matched_markers: list[Any]         # the curated markers found in the input
    n_markers_matched: int
    n_markers_derived: int             # matched markers carrying the derived (haplogroup-defining) allele
    n_markers_expected: int
    mt_snp_count: int                  # mtDNA rows in the input
    migration: str                     # curated migration text for the haplogroup
    ancient_dna: str                   # curated ancient-DNA text for the haplogroup
    further_testing: str               # curated advice on testing that would resolve further
    message: str                       # one-line summary for the console and the report
    # Only when an alignment is attached (`combine_with_reads`, decision D-040):
    source: str                        # "file" or "reads": where the call above came from
    file_message: str                  # source "reads" only: the file's own reason it could not call the lineage
    positions_read: int                # source "reads" only: panel positions read from the alignment
    full_haplogroup: dict[str, Any]    # the read scan's whole-genome call (HaploGrep 3): haplogroup, quality, tool, tree, within_call
    reported_haplogroup: str           # the call pages show: the whole-genome call when the reads support it, else the panel call
    reported_from: str                 # "whole_genome" or "panel"
    reported_note: str                 # plain words: the reason for the call shown, and why not the finer one when it is the panel's


class YResult(TypedDict, total=False):
    """`y_result`: the Y-DNA haplogroup, from `ancestry/y_haplogroup.py::analyze_y_haplogroup` (stage 6). The terminal
    haplogroup is always the deepest CONFIRMED node; markers inferred across chip gaps never drive the call. Early
    returns (`_empty`) carry only the first dozen keys."""
    status: str                        # "resolved", "partial", "under_resolved", or "no_y_data", "insufficient_y_data", "pre_ct"
    confidence: str                    # "none" on an early return
    confidence_label: str              # the confidence with its reason, e.g. "low: one derived marker, reached through 3 unread levels"
    confidence_note: str
    under_resolved: bool
    unaddressable_descendants: Any     # descendants below the call that no marker in the input can address
    y_snp_count: int                   # chrY rows in the input
    n_markers_confirmed: int
    n_markers_on_path: int
    haplogroup_path: str               # the path as text ("Unknown" on an early return)
    terminal_haplogroup: str           # the deepest confirmed node ("Unknown" on an early return)
    terminal_description: str
    terminal_migration: str | None     # curated migration text; None on an early return
    path: list[dict[str, Any]]
    chip_gaps: list[Any]               # nodes inferred across chip gaps (not confirmed)
    not_tested_branches: list[Any]
    contradictions: list[Any]
    further_testing: str
    message: str
    table_withheld: dict[str, Any]     # present only when the published tree was not read: the file's Y calls at its positions (`positions`, `megabases`) against the floor (`minimum_positions`, `minimum_megabases`)


class AncestryResult(TypedDict, total=False):
    """`ancestry_result`: from `ancestry/pca.py::analyze_ancestry` (stage 8): a full PCA against 1000 Genomes Phase 3
    when that reference is installed, otherwise the curated marker panel, which is shown as individual trait markers
    and makes NO ancestry call (`primary_population` None). `haplogroup_crosscheck` is added when Y or mtDNA calls exist."""
    available: bool
    reason: str                        # why no estimate could be made, when no marker was assessable
    method: str                        # which of the two methods ran, in words
    is_admixture_estimate: bool        # False on both paths
    is_ancestry_call: bool             # marker panel: False
    ancestry_call_suppressed: bool     # marker panel: True
    suppression_reason: str
    headline: str
    n_aims_used: int                   # ancestry-informative markers used
    n_aims_independent: int
    n_aims_redundant: int
    n_aims_palindromic: int
    n_aims_expected: int
    aim_coverage: dict[str, Any]       # how many panel markers the input could assess
    ascertainment_biased: bool         # True for a variant-only callset
    marker_best_affinity: str          # marker panel: the population the markers lean to (an affinity, not an identity)
    marker_affinity_proportions: dict[str, float]  # marker panel: affinity per superpopulation
    proportions: dict[str, float]      # PCA: proportion per superpopulation
    sorted_proportions: list[Any]      # (population, proportion) pairs, largest first
    primary_population: str | None     # PCA: the top population; marker panel: None by design
    runner_up_population: str | None
    evidence_margin_nats: float        # marker panel: log-likelihood margin between the top two populations
    ambiguous: bool                    # True when the top two are close
    confidence: str
    confidence_note: str
    used_aims: list[dict[str, Any]]    # marker panel: the markers used, for the per-marker table
    pc_coords: dict[str, float]        # PCA: the sample's principal-component coordinates
    variance_explained: dict[str, float]  # PCA: variance explained per component
    plot_png_b64: str                  # PCA: the projection plot as a base64 PNG
    haplogroup_crosscheck: dict[str, Any]  # how the autosomal result compares with the paternal and maternal lineages
