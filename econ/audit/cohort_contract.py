# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Typed cohort-level contract over canonical per-genome economic results.

WHAT THIS IS NOT. It is not a second economics engine. Every monetary figure
here originates in an `econ.gateway.EconResolution` produced for a single
genome; this module selects, counts, and — where it is mathematically valid —
aggregates them. It never recomputes a net monetary benefit, re-derives an
attribution, or re-prices a pathway.

THE CENTRAL RULE. Individual conditional payoffs must not be added together
and called a cohort value. They refer to different beneficiaries, different
hypothetical futures, and in places mutually exclusive decisions. The engine
already states the individual-level version of this rule --
`EconResolution.present_value_nmb` is documented as "the only number a total
may add" -- and this module is that rule one level up.

HOW THE RULE IS ENFORCED. Not by a check inside a summation function, which a
later caller can route around, but at construction: a `CohortAggregate`
carries its `aggregation_basis`, `beneficiary_scope`, `realization_state` and
`cohort_size`, and `__post_init__` rejects combinations that are not
meaningful. An aggregate built from a mix of conditional and expected inputs
cannot be constructed at all, so there is no object for a renderer to print.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.cohort_contract` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.cohort_contract"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "cohort_contract", _sys.modules[__name__])

from dataclasses import dataclass, field
from typing import Any

from econ.partner.partner_summary import (COUNT, EXPECTED_PRESENT_VALUE,
                                  MODELED_CONDITIONAL, MODELED_EXPECTED,
                                  MONEY_CONDITIONAL, MONEY_EXPECTED,
                                  NOT_APPLICABLE, NOT_TIME_BASED,
                                  CONDITIONAL_ON_TRIGGER, NO_BENEFICIARY,
                                  _SCOPES)

# ── aggregation_basis ──────────────────────────────────────────────────────
#: How the cohort number was formed. Required on every cohort quantity,
#: because "median expected value" and "sum of expected values" are different
#: claims and a bare dollar figure does not distinguish them.
SUM_OF_EXPECTED = "sum_of_individual_expected_values"
MEDIAN_ACROSS_GENOMES = "median_across_genomes"
MEAN_ACROSS_GENOMES = "mean_across_genomes"
COUNT_OF_GENOMES = "count_of_genomes"
COUNT_OF_PATHWAYS = "count_of_pathways"
SHARE_OF_GENOMES = "share_of_genomes"
SHARE_OF_PATHWAYS = "share_of_pathways"

_BASES = frozenset({SUM_OF_EXPECTED, MEDIAN_ACROSS_GENOMES,
                    MEAN_ACROSS_GENOMES, COUNT_OF_GENOMES,
                    COUNT_OF_PATHWAYS, SHARE_OF_GENOMES, SHARE_OF_PATHWAYS})

#: Bases that produce money. Everything else produces a count or a share.
_MONEY_BASES = frozenset({SUM_OF_EXPECTED, MEDIAN_ACROSS_GENOMES,
                          MEAN_ACROSS_GENOMES})

#: The ONLY basis on which individual figures may be added.
#:
#: Conditional payoffs are excluded by construction. Two genomes' conditional
#: payoffs are not commensurable: each is a payoff under a different unrealized
#: trigger, and the events are neither independent nor mutually exclusive in
#: any stated way. Summing them produces a number with no referent.
_SUMMABLE_STATES = frozenset({MODELED_EXPECTED})

# ── per-genome analysis status ─────────────────────────────────────────────
SUCCESS = "success"
PARTIAL = "partial"
FAILED = "failed"
_STATUSES = frozenset({SUCCESS, PARTIAL, FAILED})


@dataclass(frozen=True)
class CohortAggregate:
    """One cohort-level quantity, with the semantics that make it readable.

    Inherits the five partner-facing fields from `econ.partner_summary.Metric`
    and adds the two a cohort number cannot be understood without: how it was
    aggregated, and over how many genomes.
    """

    key: str
    label: str
    value: float | int
    metric_type: str
    beneficiary_scope: str
    time_basis: str
    realization_state: str
    aggregation_basis: str
    cohort_size: int
    qualification: str
    limitations: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.aggregation_basis not in _BASES:
            raise ValueError(f"unknown aggregation_basis "
                             f"{self.aggregation_basis!r}")
        if self.beneficiary_scope not in _SCOPES:
            raise ValueError(f"unknown beneficiary_scope "
                             f"{self.beneficiary_scope!r}")
        if self.cohort_size < 0:
            raise ValueError("cohort_size cannot be negative")

        is_money = self.aggregation_basis in _MONEY_BASES
        if is_money and self.metric_type not in (MONEY_EXPECTED,
                                                 MONEY_CONDITIONAL):
            raise ValueError(
                f"{self.key}: {self.aggregation_basis} produces money, but "
                f"metric_type is {self.metric_type}")
        if not is_money and self.metric_type != COUNT:
            raise ValueError(
                f"{self.key}: {self.aggregation_basis} produces a count or "
                f"share, but metric_type is {self.metric_type}")

        # THE GUARD. Adding across genomes is only meaningful for expected
        # present values; a summed conditional payoff has no referent.
        if self.aggregation_basis == SUM_OF_EXPECTED \
                and self.realization_state not in _SUMMABLE_STATES:
            raise ValueError(
                f"{self.key}: refusing to sum across genomes in state "
                f"{self.realization_state}. Only {sorted(_SUMMABLE_STATES)} "
                f"may be added; a conditional payoff is a payoff under an "
                f"unrealized trigger and two of them are not commensurable.")

        # A money aggregate over zero genomes is a number about nothing.
        if is_money and self.cohort_size == 0:
            raise ValueError(f"{self.key}: money aggregate over an empty cohort")

        if self.realization_state in (MODELED_EXPECTED, MODELED_CONDITIONAL) \
                and not self.qualification.strip():
            raise ValueError(f"{self.key}: modeled aggregate needs a "
                             f"qualification")

        # A summed aggregate must name what makes summation defensible.
        if self.aggregation_basis == SUM_OF_EXPECTED and not self.limitations:
            raise ValueError(f"{self.key}: a summed aggregate must declare "
                             f"its limitations")

    @property
    def is_money(self) -> bool:
        return self.aggregation_basis in _MONEY_BASES


@dataclass(frozen=True)
class CohortGenomeSummary:
    """One genome's deidentified contribution to the cohort.

    Carries no genotype, no variant rows, no filename and no path. A cohort
    summary is an aggregate over decisions, not a repository of sequence.
    """

    study_id: str
    analysis_status: str
    source_type: str
    genome_build: str = "GRCh38"
    status_reason: str = ""
    n_findings: int = 0
    n_pathways: int = 0
    n_present_value: int = 0
    n_conditional: int = 0
    n_scenario: int = 0
    n_unpriced: int = 0
    present_value_nmb: float | None = None
    conditional_value_if_triggered: float | None = None
    benefit_ids: tuple[str, ...] = ()
    module_callability: dict[str, float] = field(default_factory=dict)
    evidence_gaps: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.analysis_status not in _STATUSES:
            raise ValueError(f"unknown analysis_status {self.analysis_status!r}")
        # A failure that does not say why is indistinguishable from a genome
        # that was quietly dropped.
        if self.analysis_status in (PARTIAL, FAILED) \
                and not self.status_reason.strip():
            raise ValueError(f"{self.study_id}: {self.analysis_status} with "
                             f"no reason")
        if self.analysis_status == FAILED and self.n_pathways:
            raise ValueError(f"{self.study_id}: a failed genome reported "
                             f"pathways")
        if len(set(self.benefit_ids)) != len(self.benefit_ids):
            raise ValueError(f"{self.study_id}: the same benefit id appears "
                             f"twice within one genome")

    @property
    def analyzed(self) -> bool:
        return self.analysis_status in (SUCCESS, PARTIAL)


@dataclass(frozen=True)
class CohortPathwaySummary:
    """One decision pathway, across the cohort."""

    pathway_label: str
    benefit_id: str
    mechanism: str
    beneficiary: str
    n_genomes: int
    value_state: str
    identity_status: str = ""
    genomic_attribution: str = ""
    expected_values: tuple[float, ...] = ()
    conditional_values: tuple[float, ...] = ()

    @property
    def prevalence(self) -> int:
        return self.n_genomes


@dataclass(frozen=True)
class CohortValueCategorySummary:
    """Pathways grouped by canonical economic state."""

    category: str
    n_pathways: int
    n_genomes: int
    share_of_pathways: float
    values: tuple[float, ...] = ()
    note: str = ""


@dataclass(frozen=True)
class CohortCallabilitySummary:
    """Per-module callability across the cohort.

    `structurally_complete` is separate from `callable_fraction` on purpose.
    A gene whose SNP loci are fully callable is not a gene whose diplotype is
    resolved when copy number is unmeasured, and reporting the first as the
    second is the CYP2D6 overstatement this field exists to prevent.
    """

    module: str
    n_genomes: int
    median_callable_fraction: float | None
    min_callable_fraction: float | None
    max_callable_fraction: float | None
    n_below_threshold: int
    threshold: float
    structurally_complete: int | None = None
    structural_note: str = ""

    @property
    def structurally_resolved_all(self) -> bool:
        """Whether every genome's diplotype is structurally resolved here.

        `None` means the question does not arise for this module. Zero means
        it arises and the answer is no -- which must not be rendered the same
        way as "not applicable", because a partner reading a blank cell next
        to 100% callability will read a resolved locus.
        """
        if self.structurally_complete is None:
            return True
        return self.structurally_complete >= self.n_genomes


@dataclass(frozen=True)
class CohortEvidenceGapSummary:
    """What stopped a pathway being valued, and how often."""

    gap_class: str
    n_pathways: int
    n_genomes: int
    unlocks: str = ""


@dataclass(frozen=True)
class CohortBeneficiarySummary:
    """Who the modeled value would accrue to."""

    beneficiary: str
    n_pathways: int
    n_genomes: int
    expected_value_total: float | None = None
    note: str = ""


@dataclass(frozen=True)
class CohortPilotSummary:
    """Everything the cohort partner report may render."""

    pilot_id: str
    cohort_size: int
    genomes: tuple[CohortGenomeSummary, ...]
    aggregates: dict[str, CohortAggregate]
    pathways: tuple[CohortPathwaySummary, ...]
    categories: tuple[CohortValueCategorySummary, ...]
    callability: tuple[CohortCallabilitySummary, ...]
    evidence_gaps: tuple[CohortEvidenceGapSummary, ...]
    beneficiaries: tuple[CohortBeneficiarySummary, ...]
    reconciliation: dict[str, Any] = field(default_factory=dict)

    def aggregate(self, key: str) -> CohortAggregate:
        return self.aggregates[key]


__all__ = [
    "CohortAggregate", "CohortGenomeSummary", "CohortPathwaySummary",
    "CohortValueCategorySummary", "CohortCallabilitySummary",
    "CohortEvidenceGapSummary", "CohortBeneficiarySummary",
    "CohortPilotSummary",
    "SUM_OF_EXPECTED", "MEDIAN_ACROSS_GENOMES", "MEAN_ACROSS_GENOMES",
    "COUNT_OF_GENOMES", "COUNT_OF_PATHWAYS", "SHARE_OF_GENOMES",
    "SHARE_OF_PATHWAYS", "SUCCESS", "PARTIAL", "FAILED",
]
