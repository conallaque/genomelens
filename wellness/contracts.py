# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shapes of the `wellness` results that later pipeline stages read: bloodwork, neurochemistry and immunogenetics.

Layer: L1 analysis. Types only: a `TypedDict` is an ordinary `dict` at run time, so these
contracts describe the values without changing them. Every key is optional (`total=False`). `tests/structure/
test_contracts_match_runs.py` checks each contract against the shapes recorded from real runs
(`validation/contract_shapes.json`); neither recorded run supplies bloodwork, so `BloodworkResult` is read from the
producer's code only.
"""
from __future__ import annotations

from typing import Any, TypedDict


class BloodworkResult(TypedDict, total=False):
    """`bloodwork_result`: supplied lab values compared with the genetic predictions, from `wellness/bloodwork.py::
    compare_bloodwork` (stage 10); None when no `--bloodwork` file is given. Two layers: `clinical` (every biomarker
    against clinical and functional ranges, by body system) and the comparison with PheWAS-derived predictions."""
    status: str                        # "ok", "no_matches", or "no_phewas" (the comparison could not run)
    n_labs_supplied: int
    n_matched: int                     # labs that a genetic prediction exists for
    n_confirmed: int                   # of those, where the lab agrees with the prediction
    n_partial: int
    n_diverged: int
    accuracy_pct: float                # (confirmed + half of partial) / matched, percent (one decimal)
    rows: list[dict[str, Any]]         # one comparison row per matched lab
    unmatched: list[str]               # the lab names with no prediction
    clinical: dict[str, Any]           # the clinical layer: ranges, panels, calculated markers, scores
    notes: str
    unread_keys: list[str]             # top-level keys of the labs JSON that changed nothing (an underscore key nothing reads, or a declaration in a form not read); only when there are any (E-951)
    declared_synthetic: str            # how the whole labs file was declared synthetic (`_synthetic_test_inputs: true`, or the `_synthetic` sentence); only when it was (E-951)


class NeurochemistryResult(TypedDict, total=False):
    """`neurochemistry_result`: common neurotransmitter-pathway variants (COMT, MAOA, BDNF, DRD2 and others), from
    `wellness/neurochemistry.py::analyze_neurochemistry` (stage 11); None when the stage caught a failure. Every key is
    present whenever the function returns; a locus the input does not type is left out of `findings`."""
    available: bool                    # True when at least one finding was made
    n_findings: int
    findings: list[dict[str, Any]]     # one per typed locus: category, name, gene, rsid, genotype, phenotype, mechanism,
                                       # action, confidence, citation, impact ("informative" or "neutral"; gates the economics)
    by_category: dict[str, list[dict[str, Any]]]  # category -> its findings
    categories: list[str]              # the categories with findings, in display order
    composite: dict[str, Any]          # COMT/MAOA/BDNF classes, stress and plasticity text, substance flags, the "Not reported" statements for what the module
                                       # will not predict, and `research_inferences`: one labeled entry per typed OXTR/FKBP5 locus with its pooled effect size and replication status


class ImmunogeneticsResult(TypedDict, total=False):
    """`immunogenetics_result`: infection-resistance and autoimmune variants (CCR5, FUT2, Duffy, PTPN22 and others), from
    `wellness/immunogenetics.py::analyze_immunogenetics` (stage 14); None when the stage caught a failure. Every key is
    present whenever the function returns; a locus the input does not type is left out of `findings`."""
    available: bool                    # True when at least one finding was made
    n_findings: int
    n_protective: int                  # findings with impact "protective"
    n_susceptible: int                 # findings with impact "susceptible"
    n_intermediate: int                # findings with impact "intermediate"
    findings: list[dict[str, Any]]     # one per typed locus: category, name, gene, rsid, genotype, impact, verdict,
                                       # mechanism, action, confidence, citation, historical (text, or None)
    by_category: dict[str, list[dict[str, Any]]]  # category -> its findings
    categories: list[str]              # the four fixed categories (viral, bacterial, parasitic, autoimmune), always all four
    headlines: list[dict[str, Any]]    # protective findings with strong wording, for the hero card
    historical_timeline: list[dict[str, Any]]  # findings with a historical note, as selection events: epoch, category,
                                               # driver, finding, verdict, impact, narrative
