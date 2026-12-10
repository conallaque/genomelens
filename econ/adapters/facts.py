# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`RunFacts`: what a research-model or audit adapter may know about the run, as plain values copied once.

Layer: L2 economics. Stage 21 (`pipeline/stages/research_economics.py`) builds one `RunFacts` from the run's results with
`facts_from_run` and hands the same object to every adapter. Every mutable value is DEEP-COPIED here, so no adapter can change a
production result in place (a later stage renders those results; a research model must not move them). The genome table
(`snps_df`) is the one value passed as it is, for the partner records only, and must be treated as read-only.

Absent is never negative: a field the run did not produce is None, an empty tuple or an empty mapping. `clinical_state` is the
run's `core.clinical_state_context.ClinicalStateContext`, which stage 21 builds at the orchestration layer (no econ module learns
a source format), with every field the run does not record left NOT_RECORDED or UNKNOWN, never negative.
"""
from __future__ import annotations

import copy
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any


@dataclass(frozen=True)
class RunFacts:
    """The run, as an adapter sees it. Names follow the Phase 9 inventory's input legend."""

    sex: str | None = None                      # the QC module's measured inference ("male", "female" or its sentence)
    sex_context: Any = None
    age: float | None = None                    # the age the run used, with `age_is_observation` saying whether it is the person's
    age_is_observation: bool = False
    age_source: str = ""                        # the provenance word the value-of-information module recorded
    build: str = ""                             # the genome build the intake detected
    input_type: str = ""                        # "wgs" or "chip"
    ancestry: str = ""                          # the estimated superpopulation, "" when none
    pgx_per_gene: Mapping[str, Any] = field(default_factory=dict)       # pgx_result["per_gene"]
    pgx_actionable: tuple[Any, ...] = ()                                 # pgx_result["actionable_findings"]
    hla: Mapping[str, Any] | None = None
    clinical_findings: tuple[Any, ...] = ()                              # the clinical-variants findings
    gene_status: tuple[Any, ...] = ()                                    # the variant watch's gene-by-gene status
    carrier: Mapping[str, Any] | None = None
    tier1_hits: tuple[Any, ...] = ()
    prs: Mapping[str, Any] | None = None
    modeled_total: Mapping[str, Any] = field(default_factory=dict)       # voi_result["modeled_total"]
    cascade: Mapping[str, Any] | None = None                             # voi_result["cascade_value"]
    economics_result: Mapping[str, Any] | None = None
    personal_econ: Mapping[str, Any] | None = None
    substitution_econ: Mapping[str, Any] | None = None
    reproductive_econ: Mapping[str, Any] | None = None
    labs: Mapping[str, float | None] = field(default_factory=dict)       # measured values only; None where not drawn
    current_drugs: tuple[str, ...] = ()
    planned_drugs: tuple[str, ...] = ()
    available_genes: frozenset[str] = frozenset()
    snps_df: Any = field(default=None, repr=False, compare=False)        # partner records only; read-only
    clinical_state: Any = field(default=None, compare=False)   # the run's ClinicalStateContext, or None
    seed: int | None = None                     # the run's --seed; adapters keep their own fixed seeds
    publishable: bool = False                   # declared synthetic or public-benchmark input


_COPIED = ("pgx_per_gene", "pgx_actionable", "hla", "clinical_findings", "gene_status", "carrier", "tier1_hits", "prs",
           "modeled_total", "cascade", "economics_result", "personal_econ", "substitution_econ", "reproductive_econ", "labs")


def facts_from_run(**plain_values: Any) -> RunFacts:
    """A `RunFacts` from plain values (the fields above, by name), every mutable value deep-copied. Pure: it reads nothing else."""
    kw = dict(plain_values)
    for name in _COPIED:
        if name in kw and kw[name] is not None:
            kw[name] = copy.deepcopy(kw[name])
    for name in ("pgx_actionable", "clinical_findings", "gene_status", "tier1_hits"):
        kw[name] = tuple(kw.get(name) or ())
    for name in ("current_drugs", "planned_drugs"):
        kw[name] = tuple(str(x) for x in kw.get(name) or ())
    kw["available_genes"] = frozenset(str(g) for g in kw.get("available_genes") or ())
    for name in ("pgx_per_gene", "modeled_total", "labs"):
        kw[name] = kw.get(name) or {}
    return RunFacts(**kw)


def callable_genes(pgx_per_gene: Mapping[str, Any] | None, gene_status: Any) -> frozenset[str]:
    """Genes this input can speak to: PGx genes typed at one or more defining variant, and genes the variant watch read at one or
    more site (the inventory's `genes`), among the genes the watch covered before ACMG SF v3.3.

    The watch now covers all 84 genes of the list (risk/acmg_sf.py), but a wider callable set books rows in the partner ledger that were
    withheld before (HFE's hemochromatosis management is the first: `econ/audit/frontier_ledger.py::build_ledger` gates its rows to these
    genes). What this returns therefore stays as it was; widening it is a change of the ledger and needs its own review."""
    from risk.acmg_sf import COVERED_BEFORE_V33
    out = {str(g) for g, r in (pgx_per_gene or {}).items() if (r or {}).get("callable_variants")}
    out |= {str(g.get("gene")) for g in gene_status or ()
            if isinstance(g, Mapping) and g.get("gene") in COVERED_BEFORE_V33 and (g.get("sites_read") or 0) > 0}
    return frozenset(out)
