# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical report payload — one normalized view of every economic result.

WHY THIS EXISTS. The economics engine returns nested dictionaries whose keys
carry no semantics: ``inmb`` appears in the deterministic reference case, in the
probabilistic analysis, in the Markov cross-check and in the per-finding tables,
and it means something different in each. A renderer reading ``x["inmb"]`` has
no way to know which question that number answers, and the report has printed
two of them beside each other under one heading.

This module does *not* recompute anything. Every field is lifted from a payload
the engine already returned. What it adds is **naming**: each quantity arrives
at the renderer with its identity attached, so the renderer never has to infer
which economic concept it is holding.

The rules the schema enforces by construction:

* **Deterministic and probabilistic results are different fields.**
  ``reference_case.nmb`` and ``uncertainty.psa_mean_nmb`` are both correct and
  are not equal. They cannot be swapped, and neither can be labeled "net
  monetary benefit" without a qualifier.
* **The Markov model is a cross-check, not the answer.** It lives in
  ``structural_crosscheck`` with its own field names, so it cannot be rendered
  as the genome-specific reference case.
* **Per-finding and pooled values are separate collections.** The reference case
  pools correlated findings before crediting value; per-finding figures do not
  sum to it, and the schema does not let a renderer pretend otherwise.
* **Every whole-genome-sequencing quantity declares its basis.** Either it
  counts findings this genome actually contains
  (``AnalysisBasis.OBSERVED_FINDINGS``) or it is a population-average
  expectation for someone who has not been tested yet
  (``AnalysisBasis.PROSPECTIVE_EXPECTED_YIELD``). Mixing them in one figure is
  the defect the testing-decision page exists to avoid.

Calculation stays where it is. This is a boundary, not a replacement.
"""
from __future__ import annotations

import re

import copy
import dataclasses
import json
from collections.abc import Mapping
from dataclasses import dataclass, field
from enum import Enum
from typing import Any

from core import provenance_labels as _pl
from econ.qualification.identity import is_legacy as _identity_is_legacy
from econ.parameters.params import value as _param_value

__all__ = [
    "AdvancedAnalyses",
    "AnalysisBasis",
    "ConditionResult",
    "Corrections",
    "EconomicsReportPayload",
    "FindingEconomics",
    "PersonalView",
    "PricingPath",
    "Provenance",
    "ReferenceCase",
    "ReportMetadata",
    "StructuralCrossCheck",
    "TestingDecision",
    "Uncertainty",
    "build_report_payload",
    "payload_to_json",
]


class AnalysisBasis(str, Enum):
    """What kind of question a number answers. Never mix these in one figure."""

    OBSERVED_FINDINGS = "observed_findings"
    """Counted from findings this genome actually contains. Retrospective:
    the sequencing already happened and either found something or did not."""

    PROSPECTIVE_EXPECTED_YIELD = "prospective_expected_yield"
    """A population-average expectation for someone deciding whether to test.
    Says nothing about what any particular genome contains."""


class PricingPath(str, Enum):
    """Which code path priced a finding.

    The repository prices individual findings twice, through parameterizations
    that were never reconciled, and they disagree — see ``C3`` in
    ``docs/dev/econ-report-architecture.md``. Recording the path keeps the
    disagreement visible instead of letting whichever table renders last win.
    """

    CURATED_TABLE = "curated_per_finding_table"
    """``econ/health_economics.py`` — curated cost/value/QALY per category."""

    VOI_PARAMETRIC = "voi_parametric"
    """``econ/value_of_information.py`` — p_event x RRR x cost-of-illness."""

    CONDITION_POOLED = "condition_pooled"
    """``econ/engine.py`` — the reference case, after pooling."""


def _f(v, default: float = 0.0) -> float:
    try:
        if v is None:
            return default
        return float(v)
    except (TypeError, ValueError):
        return default


def _i(v, default: int = 0) -> int:
    try:
        if v is None:
            return default
        return int(v)
    except (TypeError, ValueError):
        return default


def _s(v, default: str = "") -> str:
    return default if v is None else str(v)


# Vocabulary the economics layer understands. Upstream modules emit strings
# outside it — the novel-variants module reports "higher" for its most confident
# predictions — and `_CONFIDENCE_CONC` in value_of_information.py silently
# defaults those to the moderate concentration. Normalizing here fixes the
# *display* and grouping only; the PSA spread is a calculation concern and is
# reported by the validator rather than changed here.
_CONFIDENCE_VOCABULARY = {"high", "moderate", "low"}
_CONFIDENCE_ALIASES = {
    "higher": "high", "very high": "high", "strong": "high",
    "medium": "moderate", "intermediate": "moderate",
    "lower": "low", "weak": "low", "very low": "low",
}


def normalize_confidence(v) -> str:
    raw = _s(v).strip().lower()
    if raw in _CONFIDENCE_VOCABULARY:
        return raw
    return _CONFIDENCE_ALIASES.get(raw, raw)


# ── metadata ──────────────────────────────────────────────────────────────────

@dataclass
class ReportMetadata:
    build_id: str = ""
    generated_at: str = ""
    input_type: str = ""
    input_label: str = ""
    is_synthetic: bool = False
    """Drives the synthetic-data banner. Read from metadata, never hard-coded
    into report prose."""
    analysis_horizon_years: float = 0.0
    perspective: str = "healthcare sector"
    currency: str = "USD"
    discount_rate: float = 0.0
    willingness_to_pay: float = 0.0
    sequence_evidence: dict | None = None
    """Caller identity, version, command line and declared capability for the
    callset this report was built from. Present so a negative finding can be
    traced to a caller that supports the claim; ``None`` when the input is not
    an indexed VCF, in which case no evidence state was assigned."""


# ── findings ──────────────────────────────────────────────────────────────────

@dataclass
class FindingEconomics:
    """One finding as priced by one pricing path.

    The same genomic finding may appear more than once in a payload with
    different ``pricing_path`` values and different numbers. That is a faithful
    representation of the current engine, not an error in this schema.
    """

    finding_id: str = ""
    economic_pathway_id: str = ""
    """The join key: one finding acting on one condition through one
    intervention. Built from semantic components, not display text."""
    pathway_id_is_legacy: bool = True
    """True when the id was slugified from display text because the producing
    extractor supplies no semantic components yet. Such ids change if the
    wording changes; no canonical monetized record may rely on one."""
    action_id: str = ""
    condition_id: str = ""
    display_name: str = ""
    gene: str = ""
    zygosity: str = ""
    """The call's copy number as the ClinVar finding row states it (heterozygous, homozygous, hemizygous), carried so a rare-disease value reads the
    person's own copies (E-23); empty where the finding has none."""

    @property
    def short_name(self) -> str:
        """A compact label that does not truncate mid-word.

        Finding names carry qualifiers in brackets and after dashes — "CYP2C19
        Intermediate Metabolizer (IM) (clopidogrel)". Chips and narrow columns
        cut those to "CYP2C19 Intermediate Metabolizer (IM) (clopi", which reads
        as a rendering fault. Cut at the first structural boundary instead.
        """
        # the engine's state suffix ("carrier -- recessive") is no part of a label: dropped first, so a chip never ends "carrier --…"
        s = re.sub(r"\s+--\s+\S.*$", "", (self.display_name or "").strip())
        for sep in (" \u2014 ", " - ", " ("):
            if sep in s:
                head = s.split(sep, 1)[0].strip()
                if len(head) >= 6:
                    s = head
                    break
        if len(s) > 34:
            s = s[:34].rsplit(" ", 1)[0].rstrip(" ,;:-\u2014") + "\u2026"
        return s
    variant: str = ""
    category: str = ""
    condition: str = ""
    action_summary: str = ""
    action_caveat: str = ""
    """A qualifier the pathway attaches to its action — e.g. that a predicted
    variant needs confirming before anything follows from it."""
    evidence_confidence: str = ""
    """Normalized to high / moderate / low for display and grouping."""
    raw_evidence_confidence: str = ""
    """Exactly what the producing module said, before normalization. Retained so
    a vocabulary mismatch stays visible instead of being smoothed away."""
    provenance_tier: str = ""
    pricing_path: PricingPath = PricingPath.CURATED_TABLE

    expected_qaly_gain: float = 0.0
    medical_cost_averted: float = 0.0
    intervention_cost: float = 0.0
    pgx_basis: str = ""
    """'pair_specific' when PGX_CEA holds this gene-drug pair, else 'generic_fallback'.

    A real whole genome surfaced five PGx findings — carbamazepine, codeine,
    warfarin, tacrolimus, irinotecan — none of which PGX_CEA covers, so all
    five were priced off the generic actionable-PGx flag and printed an
    identical figure.
    Identical numbers on five distinct findings read as a collapse bug. They are
    one construct applied five times, and the page has to say so.
    """
    intervention_cost_basis: str = ""
    """'gene_specific', or the marker for the registered fallback.

    Eleven findings share the registered $500 default because no gene-specific
    cost of acting exists for them. That is one declared, sensitivity-varied
    parameter, not eleven independent estimates, and the page has to say which
    it is — otherwise risk-reducing surgery and passive symptom awareness read
    as though they were separately costed at the same price.
    """
    # Which tier the baseline risk came from: a gene anchor, a registered
    # condition parameter, or `baseline_event_probability` -- an assumption-tier
    # default carrying no citation. Held on the engine row since the effect and
    # penetrance bases were added, and never mapped here, so a sourced
    # penetrance and an uncited stand-in reached the reader identically.
    penetrance_basis: str = ""
    effect_size_basis: str = ""
    qaly_basis: str = ""
    net_cash: float = 0.0
    """medical_cost_averted - intervention_cost. Actual modeled money."""

    canonical_expected_nmb: float | None = None
    """THE ONE DOLLAR FIGURE THE MAIN REPORT SHOWS.

    Registry-backed parametric expected net monetary benefit: decomposable into
    explicit probabilities, effect sizes, costs and utilities; able to
    participate in probabilistic sensitivity analysis; responsive to
    willingness-to-pay, adherence and horizon. ``None`` when no parametric
    pathway exists for this finding yet — in which case the finding still
    renders, with "not yet standardized" in place of a value. A missing
    standardized figure must never hide a genomic result."""

    economic_value_basis: str = ""
    """``parametric_expected_nmb`` when canonical_expected_nmb is populated."""

    legacy_curated_value: float | None = None
    """AUDIT ONLY — never rendered beside the canonical figure.

    The per-finding total from the curated tables. Tracing it (see C3 in
    docs/dev/econ-report-architecture.md) showed it is not an alternative NMB
    for the same quantity: ``outcome_value`` is already an expected cost averted
    (p_rx x p_adr x rrr x adr_cost), and the curated path then multiplies it —
    and the QALY gain — by the *genotype prevalence*, the probability that a
    random person carries a variant this person is known to carry. So it is
    neither a gross event value nor an expected NMB but a mixture containing a
    conditioning error, which is why it may not carry a generic
    ``economic_value`` label."""

    legacy_curated_value_basis: str = ""
    """``curated_prevalence_weighted_mixture``."""
    hypothetical: dict | None = None
    """OWNER, 2026-10-21: a refused row's figure on the model's own assumptions
    (econ.value_of_information.hypothetical_terms): value, the inputs it used,
    the defaults it fell back to, and why the row is not counted. Labeled
    "Hypothetical, based on assumptions"; never this genome's value and never
    in any total."""

    health_economic_value: float | None = 0.0
    """Deprecated in the main report. Retained so existing renderers keep
    working during migration; the findings-first pages read
    ``canonical_expected_nmb``. None where the row carries no value: every
    production construction site now sets it, so a refused or unpriced row
    no longer states 0 beside a canonical value of None."""

    monetized_qaly_value: float = 0.0
    """expected_qaly_gain x willingness-to-pay. The health half of
    health_economic_value, separated so a renderer can keep cash and monetized
    health visually distinct."""

    event_probability: float | None = None
    effect_size: float | None = None
    adherence: float | None = None
    horizon_years: float | None = None
    pool_target: str = ""
    """Which condition pool this finding was routed to, when the pricing path
    records one. The only key that links a finding to ``ConditionResult``."""

    # LEFT AS True, DELIBERATELY, AND GUARDED BY A TEST INSTEAD.
    #
    # Flipping this to False is the obvious fix -- a finding should earn the
    # claim that it is priced -- and it was tried. It changes the meaning of
    # roughly a hundred existing test fixtures that construct a finding
    # without the flag and reasonably assume it is priced, and it silently
    # alters which branch several renderers take. Three tests failed on real
    # behavior changes, not fixture noise.
    #
    # The defect was never the default in the abstract: it was that ONE
    # production site inherited it without deciding. That site now derives
    # the flag (see `_row_monetized` below), and
    # `tests/unit/test_monetized_is_derived.py` asserts no production site
    # may construct a finding without deciding. A test enforces the
    # invariant without redefining the field for every existing caller.
    is_monetized: bool = True
    reason_not_monetized: str = ""
    value_withheld_by_policy: bool = False
    """True when the model REFUSED to price this, false when it COULD NOT.

    "Reproductive outcomes are deliberately not monetized" and "the source
    record reached the valuation step without cost" are different statements.
    Only the first makes it a contradiction for another path to price the same
    gene: a PGx gene legitimately carries one priced drug-level finding and a
    second, different drug whose record is incomplete. The withheld-vs-priced
    check read any stated reason as a refusal and reported four false
    contradictions on exactly that pattern.
    """
    is_hypothetical_or_awareness: bool = False
    is_wgs_only: bool = False
    wgs_only_variants: int = 0
    """How many sequencing-only variants this row stands for.

    Usually 1. The predicted-variant rollup row represents many, so counting
    rows and counting variants give different answers and the difference has to
    be explicit: the page reports variants, the payload lists rows.
    """
    sources: list[str] = field(default_factory=list)


@dataclass
class ConditionResult:
    condition: str = ""
    n_contributing_findings: int = 0
    contributing_findings: list[str] = field(default_factory=list)
    baseline_risk: float = 0.0
    naive_additive_rrr: float = 0.0
    """What summing the findings independently would have claimed."""
    pooled_efficacy_rrr: float = 0.0
    """After correlated-signal pooling, still at trial efficacy."""
    adherence_adjusted_rrr: float = 0.0
    """After real-world adherence. This is what the reference case uses."""
    adherence: float = 1.0
    adherence_archetype: str = ""
    cost_averted: float = 0.0
    qaly_gain: float = 0.0
    nmb: float = 0.0
    sources: list[str] = field(default_factory=list)


# ── the headline results ──────────────────────────────────────────────────────

@dataclass
class ReferenceCase:
    """The canonical genome-specific deterministic result. One per report."""

    available: bool = False
    """Whether any finding entered the pooled model -- the engine's flag,
    carried rather than inferred from the numbers. An empty pool still yields
    a CEA, the test cost with nothing set against it, which is not a result.
    False by default, so a constructor that forgets to set it withholds the
    figures instead of publishing that CEA as one. When False, every result
    field below is None."""
    unavailable_reason: str = ""
    strategy: str = ""
    incremental_cost: float | None = 0.0
    incremental_qalys: float | None = 0.0
    medical_cost_averted: float | None = 0.0
    intervention_cost: float | None = 0.0
    test_cost: float = 0.0
    nmb: float | None = 0.0
    """Deterministic point estimate. NOT the PSA mean — see
    ``Uncertainty.psa_mean_nmb``, which is a different quantity."""
    icer: float | None = None
    #: The same four quantities before the reporting round. Display uses the
    #: rounded fields above; any arithmetic that has to RECONCILE -- a causal
    #: decomposition of a change into its named components -- must use these,
    #: because a residual smaller than the rounding step is invisible in the
    #: rounded ones and a decomposition cannot be called exact without them.
    incremental_cost_exact: float | None = 0.0
    incremental_qalys_exact: float | None = 0.0
    nmb_exact: float | None = 0.0
    icer_exact: float | None = None
    icer_note: str = ""
    dominance_status: str = ""
    wtp: float = 0.0
    horizon_years: float = 0.0
    discount_rate: float = 0.0
    marginal_cost_fraction: float = 0.0


@dataclass
class PersonalView:
    """The individual's own sheet. Answers a different question from the
    reference case: what the listed findings are worth one by one, before
    pooling.

    NO CROSS-ITEM TOTALS. Every money, QALY and ratio field below was a sum
    across the sheet's items, and every item is UNRESOLVED in the canonical
    set: its constants carry no registered source and no comparator or
    attribution is modeled. A total across unqualified items is not a quantity
    (§33), so these fields are None and `totals_withheld_reason` says why. On
    the §62 reference scenario they had published $9,223 "health-economic
    value" and a 13.2 value per testing dollar beside a qualified headline of
    NOT AVAILABLE. The items themselves are in `findings` and in
    `qualified_economics.results`, each with its state; the only total is
    `qualified_economics.reconciliation.headline_value`."""

    medical_cost_avoided: float | None = None
    intervention_cost: float | None = None
    net_cash: float | None = None
    qaly_gain: float | None = None
    monetized_qaly_value: float | None = None
    total_health_economic_value: float | None = None
    horizon_years: float = 0.0
    mean_adherence: float | None = None     # None: no findings, so no mean (E-134)
    n_items: int = 0
    n_not_monetized: int = 0
    n_records_considered: int = 0
    scope_disclosure: str = ""
    """The sheet's own statement of how narrow this total is. Carried in the
    payload, not only in the HTML, so a machine reader of
    economics-payload.json cannot take ``total_health_economic_value`` for a
    person-specific figure -- which is exactly what the sheet used to invite by
    labeling it "of acting on your results". On the GIAB trio this total was a
    bit-identical $5,937 across three genomes."""
    verdict: str = ""
    """Withheld (empty). It was the sheet's verdict on the cross-item totals --
    "cost-saving from the downstream-management perspective only..." -- a
    conclusion drawn from a sum that is not a quantity."""
    canonical_total_expected_nmb: float | None = None
    """Withheld. It summed the standardized pathways' expected NMB, each of
    them UNRESOLVED; with no standardized pathway it published 0, a total of
    nothing stated as a measured zero. The count survives below."""
    n_findings_standardized: int = 0
    n_findings_not_standardized: int = 0
    legacy_curated_total: float | None = None
    """Withheld, for the same reason as `total_health_economic_value`, which
    it duplicated."""

    value_per_dollar_of_testing: float | None = None
    """Withheld. It divided the unqualified cross-item total by the test cost
    (13.2 on the reference scenario), so a ratio with no quantity above it."""
    totals_withheld_reason: str = ""
    """Why every total above is None, stated in the payload so a machine
    reader does not take an absent total for a zero one."""
    calculated_sums: dict = field(default_factory=dict)
    """The sheet's own cross-item sums, CALCULATED and carried apart from the fields above (owner, 2026-11-29, "fix ALL hidden values that are
    calculated": the sum is shown, marked, not hidden). The fields above stay None, so a machine reader that takes `total_health_economic_value`
    for a quantity still finds none; this dict carries the engine's own arithmetic (`personal_terms`) with its provenance label and the reason
    it is not a headline: each item is UNRESOLVED, so the sum is not a quantity the program stands behind and it is never added to the
    reference-case result or to any total."""


@dataclass
class TestingDecision:
    """Chip vs whole-genome sequencing.

    Every field is tagged with the basis it was computed on. The two bases
    answer different questions and are never summed.
    """

    __test__ = False    # not a pytest class; the name only looks like one

    no_testing_cost: float = 0.0
    chip_cost: float = 0.0
    wgs_cost: float = 0.0
    incremental_chip_to_wgs_cost: float = 0.0

    # ── prospective: before testing, averaged over a population ──
    prospective_expected_yield: float = 0.0
    prospective_number_needed_to_sequence: int | None = None
    prospective_value_per_finding: float = 0.0
    prospective_gross_expected_value: float = 0.0
    prospective_net_expected_value: float = 0.0
    #: The two parts of `prospective_gross_expected_value` (the engine rounds each, so they can differ from the gross by a dollar):
    #: the secondary-findings part (incremental yield times the value of one acted-on finding) and the pharmacogenomic part (an
    #: assumption-tier per-person value times the share the array does not already cover).
    prospective_secondary_findings_value: float = 0.0
    prospective_pgx_incremental_value: float = 0.0
    #: {"secondary_findings": {"label", "basis"}, "pharmacogenomics": {"label", "basis"}}: the words for each part
    #: (`WGS_COMPONENT_PROVENANCE` below). Empty on a payload built without the split, which prints no part rows.
    prospective_component_provenance: dict = field(default_factory=dict)
    prospective_basis: AnalysisBasis = AnalysisBasis.PROSPECTIVE_EXPECTED_YIELD

    # ── observed: what this genome actually contains ──
    observed_wgs_only_findings: int = 0
    #: None when findings are present and none is priced (a count beside a
    #: zero would read as a measured nil); 0.0 only where no sequencing-only
    #: finding exists, which is a real zero.
    observed_wgs_only_value: float | None = 0.0
    observed_basis: AnalysisBasis = AnalysisBasis.OBSERVED_FINDINGS

    worth_it: bool = False
    #: The market prices the report's banner prints: panels bought one by one
    #: against one consolidated run. Prices, not values -- carried here so the
    #: payload holds every figure the artifacts display.
    market_price_a_la_carte: float | None = None
    market_price_consolidated: float | None = None
    #: The six panels the à-la-carte total adds up, `{"name", "price"}` each: the commercial-cost section lists them, so the payload holds them.
    market_price_items: list[dict[str, Any]] = field(default_factory=list)
    #: The three totals of the market-price registry (sum of typical prices, overlap-removed, range sums), prices only, so the payload holds every figure the commercial-cost section prints (`econ/market_prices.py`).
    market_price_totals: dict[str, float] = field(default_factory=dict)
    #: The price of the test the value-of-information analysis charges (an array $100, a genome $599: `voi["test_cost"]`), which the commercial-cost
    #: section names. None when the run holds no such figure.
    charged_test_cost: float | None = None
    strategies: list[dict[str, Any]] = field(default_factory=list)
    caveat: str = ""


@dataclass
class Uncertainty:
    psa_available: bool = False
    """When False, every figure below is None: a probability of 0.0 would
    read as "cost-effective in 0 of N simulations", which is a result."""
    probability_claims_qualified: bool = False
    """Whether the pooled NMB these probabilities describe is itself
    evidence-qualified (`econ.qualified_surface.claim_qualified`). The
    figures below are carried for reconciliation either way; no artifact
    STATES a probability of cost-effectiveness, a share of cost-saving
    draws or a number needed to screen unless this is True, because each is
    a claim about a result that is otherwise unresolved."""
    psa_iterations: int = 0
    n_parameters_varied: int = 0
    psa_mean_nmb: float | None = 0.0
    """Mean across simulations. Differs legitimately from
    ``ReferenceCase.nmb``; both are correct."""
    psa_mean_incremental_cost: float | None = 0.0
    psa_mean_incremental_qalys: float | None = 0.0
    nmb_ci_low: float | None = 0.0
    nmb_ci_high: float | None = 0.0
    probability_cost_effective: float | None = 0.0
    probability_cost_saving: float | None = 0.0
    ceac: list[dict[str, Any]] = field(default_factory=list)
    tornado: list[dict[str, Any]] = field(default_factory=list)
    evpi: dict[str, Any] = field(default_factory=dict)
    evppi: dict[str, Any] = field(default_factory=dict)
    requested_seed: int | None = None
    """What the caller asked for; ``None`` when no seed was supplied."""
    effective_seed: int | None = None
    """The seed that actually initialized the draws. A stochastic result that
    cannot name its seed can be neither reproduced nor shown to be stable
    under a different Monte Carlo realization."""
    note: str = ""
    hema: dict[str, Any] = field(default_factory=dict)
    """The HEMA 2026 uncertainty outputs for the pooled reference case
    (econ/hema.py): net health benefit, the probability each option is best
    with the expected loss of choosing it, EVPI on the same draws, stability,
    scenarios and the uncertainty assessment. Rendered by
    report/uncertainty_report.py; its probability and expected-loss figures
    obey `probability_claims_qualified` like every other probability claim."""


@dataclass
class Corrections:
    """The chain that turns an optimistic raw estimate into the reference case.
    Every step here is a documented reduction."""

    #: None, never 0.0, when no finding entered the pool (`explanation` then
    #: carries the pool's reason): a zero here would read as "nothing to
    #: correct", a measured zero, when nothing was computed. The constructor's
    #: 0.0 default is for a hand-built instance only.
    naive_cost_averted: float | None = 0.0
    pooled_cost_averted: float | None = 0.0
    duplicate_signal_removed: float | None = 0.0
    duplicate_signal_pct: float | None = 0.0
    efficacy_cost_averted: float | None = 0.0
    #: The condition-pooling step of the bridge, naive minus pooled-at-trial-
    #: efficacy. Carried so the findings-first sheet prints a payload value
    #: instead of subtracting two of them itself.
    condition_pooling_removed: float | None = 0.0
    effectiveness_cost_averted: float | None = 0.0
    adherence_reduction: float | None = 0.0
    adherence_qaly_reduction: float | None = 0.0
    adherence_pct_of_benefit_lost: float | None = 0.0
    marginal_cost_fraction: float = 0.0
    midpoint_discount_factor: float = 0.0
    explanation: str = ""


@dataclass
class Provenance:
    registry_n_parameters: int = 0
    registry_n_published: int = 0
    registry_n_derived: int = 0
    registry_n_assumption: int = 0
    registry_pct_sourced: float = 0.0
    """Denominator is the registry only. Do not present beside
    ``model_pct_resolvable`` without labeling both denominators."""
    model_n_total_known: int = 0
    model_pct_resolvable: float = 0.0
    model_pct_attributed_or_better: float = 0.0
    model_pct_unsourced: float = 0.0
    unresolved_sources: list[dict[str, Any]] = field(default_factory=list)
    declared_assumptions: list[dict[str, Any]] = field(default_factory=list)
    scope_note: str = ""
    weighted_provenance: None = None
    """TODO(design): a sensitivity-weighted evidence score, so parameters that
    drive large NMB swings count for more than parameters that barely move the
    result. Deliberately not implemented here: any defensible weighting needs
    new registry parameters, and ``tests/unit/test_econ_params.py`` asserts
    ``pct_sourced >= 75.0`` with the live value at 75.4% — one unsourced
    addition fails CI. Raw provenance categories are retained instead."""


@dataclass
class StructuralCrossCheck:
    """The Markov cohort model.

    NOT the genome-specific reference case. It runs generic cohort parameters
    through a state-transition structure to check that the reference case's
    midpoint discounting is not badly wrong about timing. Its incremental QALYs
    are an order of magnitude larger because it models a different cohort over a
    different horizon. Belongs in the appendix.
    """

    available: bool = False
    is_reference_case: bool = False
    markov_incremental_cost: float = 0.0
    markov_qaly_gain: float = 0.0
    markov_incremental_life_years: float = 0.0
    markov_ly_evidence_qualified: bool | None = None
    """None means the legacy engine's quarantine marker was ABSENT, which is
    an error rather than a default: a life-year figure whose provenance
    cannot be established must not be rendered."""

    markov_ly_basis: dict[str, Any] = field(default_factory=dict)
    markov_nmb: float = 0.0
    markov_icer: float | None = None
    markov_verdict: str = ""
    standard_care: dict[str, Any] = field(default_factory=dict)
    genomic_guided: dict[str, Any] = field(default_factory=dict)
    validation: list[dict[str, Any]] = field(default_factory=list)
    note: str = ""
    source: str = ""


@dataclass
class AdvancedAnalyses:
    budget_impact: dict[str, Any] = field(default_factory=dict)
    societal: dict[str, Any] = field(default_factory=dict)
    equity: dict[str, Any] = field(default_factory=dict)
    health_capital: dict[str, Any] = field(default_factory=dict)
    real_options: dict[str, Any] = field(default_factory=dict)
    risk_preferences: dict[str, Any] = field(default_factory=dict)
    behavioral: dict[str, Any] = field(default_factory=dict)
    privacy_welfare: dict[str, Any] = field(default_factory=dict)
    genomic_corrections: dict[str, Any] = field(default_factory=dict)
    cohort_projection: dict[str, Any] = field(default_factory=dict)


@dataclass
class EconomicsReportPayload:
    metadata: ReportMetadata = field(default_factory=ReportMetadata)
    person_inputs: dict[str, Any] = field(default_factory=dict)
    """Person attributes and where each value came from.

    Age, wealth and ancestry can each be a value the MODEL chose rather than
    anything the person supplied. Published here with provenance attached so a
    downstream artifact can refuse to state a default as a fact about someone
    -- age especially, since it sets the horizon of every discounted quantity
    and therefore conditions every dollar figure in the report."""
    reference_case: ReferenceCase = field(default_factory=ReferenceCase)
    personal_view: PersonalView = field(default_factory=PersonalView)
    findings: list[FindingEconomics] = field(default_factory=list)
    condition_results: list[ConditionResult] = field(default_factory=list)
    testing_decision: TestingDecision = field(default_factory=TestingDecision)
    uncertainty: Uncertainty = field(default_factory=Uncertainty)
    corrections: Corrections = field(default_factory=Corrections)
    provenance: Provenance = field(default_factory=Provenance)
    structural_crosscheck: StructuralCrossCheck = field(
        default_factory=StructuralCrossCheck)
    advanced: AdvancedAnalyses = field(default_factory=AdvancedAnalyses)
    plain_language: dict[str, Any] = field(default_factory=dict)
    """The engine's plain-language translation layer: number-needed-to-screen
    per condition, what would change the answer, the share of the result that
    rests on judgment. Carried through as-is; its own probability wording is
    NOT used, because it renders 0.9987 as "about 100 of every 100 runs"."""
    methods: list[str] = field(default_factory=list)
    """Method statements the engine emits for the appendix."""
    qualified_economics: dict[str, Any] = field(default_factory=dict)
    modeled_total: dict[str, Any] = field(default_factory=dict)
    """The modeled value of every finding (econ.modeled_total), beside -- never
    inside -- the qualified total: each row with its basis, what was left out
    and why, and how much of the figure rests on default assumptions.
    MODELED AND UNRESOLVED by construction (owner decision, 2026-09-24)."""
    """THE canonical qualified economic result set, from
    `econ.qualified_surface.collect`.

    The same object `report/renderers.py::build_qualified_economics_html`
    renders, so JSON and HTML cannot disagree about a value, a benefit
    identity, a qualification or a headline-eligibility flag. Before this
    field existed the two artifacts were built from separate paths — the
    call-graph audit measured `report.html` never calling
    `build_report_payload` — and there was no invariant that could even be
    stated, let alone tested."""

    value_of_information: dict[str, Any] = field(default_factory=dict)
    """`econ.qualified_surface.voi_state`: whether a dollar value of
    information is established, and the one statement every artifact prints
    for it. Carried because the AI prompt, the chat context and the HTML each
    formatted the raw ex-post mean themselves."""
    engine_validation: list[dict[str, Any]] = field(default_factory=list)
    """Checks the engine ran on itself, carried through unchanged."""
    report_validation: list[dict[str, Any]] = field(default_factory=list)
    """Filled by ``report.validate.validate_payload``."""
    hypothetical_rows: list[dict[str, Any]] = field(default_factory=list)
    """OWNER, 2026-10-21 ("this is what it hypothetically could've been based on assumptions"): every finding the audit refused AFTER
    it had carried a curated figure, with that figure, the inputs it rested on, its source and why it is not counted. Labeled
    "Hypothetical, based on assumptions"; never this genome's value, never in any total. Built by `hypothetical_rows_from`."""
    reproductive_risk_costs: dict[str, Any] = field(default_factory=dict)
    external_checks: dict[str, Any] = field(default_factory=dict)
    """What the engine's models have been checked against, at the strength each check has (`econ.validation_record`): the models that
    reproduce a source's printed outputs, those cross-checked against a published model by others, and how many are externally
    validated (none). A constant of the engine, carried so every document states the same record."""
    gene_coverage: dict[str, Any] = field(default_factory=dict)
    """What this input could and could not show about the genes whose findings carry a priced decision (`risk.variant_watch`'s
    gene-by-gene status, with the genes the engine prices): the basis of "what better calling would add"."""
    projected_values: dict[str, Any] = field(default_factory=dict)
    #: the model-grade table for the run's research-tier rows (econ/qualification/grade_labels.py), the appendix behind each row's one-line label
    model_grades: list[dict[str, Any]] = field(default_factory=list)
    """OWNER, 2026-10-21 ("if it's not able to be computed, it should say not able to be computed ... next to it ... the
    assumption-based or projected health economic value"): every uncounted finding's sound side and projected side, and the projected
    personal total, from `econ.projected_value`. Never the evidence headline."""
    """OWNER, 2026-10-21 ("all reproductive risks that are identified in a person show the cost, even if it's assumption"): one
    costed row per identified reproductive risk, from `econ.reproductive_risk_costs`. Per pregnancy, for a prospective child; never
    in any total."""
    research_models: dict[str, Any] = field(default_factory=dict)
    """OWNER, PHASE 9: the research-model rows for this genome (`econ/adapters/registry.py::run_all`, stage 21), each beside its
    reason: the values, the models that do not apply and why, those not computed and why, and the model notes. Copied, never
    computed here; `in_any_total` is False on the face of the record, and no total, headline or projected value reads it. The run
    log's timings are left out. Built by `research_models_section`."""
    gene_detection_values: dict[str, Any] = field(default_factory=dict)
    """RC9 M-01: one disposition for each of the gene-detection screen's 62 conditions (`econ.totals.gene_detection_values.dispositions`): a labeled value, a
    value priced under another route of this report, or the specific reason there is none. Copied, never recomputed here; in no total."""
    model_audit: dict[str, Any] = field(default_factory=dict)
    """OWNER, PHASE 9: the model-audit entries (`{"schema": "model_audit/1", "entries": [...]}`) the main report's appendix shows:
    they describe GenomeLens's models, not the person."""

    # ── convenience views the renderer would otherwise have to derive ──

    def findings_by_path(self, path: PricingPath) -> list[FindingEconomics]:
        return [f for f in self.findings if f.pricing_path == path]

    @property
    def monetized_findings(self) -> list[FindingEconomics]:
        return [f for f in self.findings if f.is_monetized]

    @property
    def unmonetized_findings(self) -> list[FindingEconomics]:
        return [f for f in self.findings if not f.is_monetized]

    def findings_page_groups(self) -> list[tuple[str, list[FindingEconomics]]]:
        """Findings ordered for the findings-first page.

        CLINICAL SEMANTICS OUTRANK DOLLARS. Grouping comes first and sorting
        second, so a low-confidence wellness result cannot appear above a
        high-confidence prescribing finding on the strength of a modeled dollar
        estimate. Within a group, ordering is by canonical expected NMB
        descending; findings with no standardized value sort last but are never
        dropped, because a missing dollar figure must not hide a genomic result.
        """
        groups: dict[str, list[FindingEconomics]] = {
            "Medication & prescribing": [],
            "Risk & prevention": [],
            "Lower-confidence & exploratory": [],
            "Reported, not costed": [],
        }
        for f in self.findings:
            conf = (f.evidence_confidence or "").lower()
            cat = (f.category or "").lower()
            name = (f.display_name or "").lower()
            is_pgx = ("pharmacogenom" in cat or "pgx" in cat
                      or f.economic_pathway_id.startswith("pgx:")
                      or "metabolizer" in name or "function" in name)
            if not f.is_monetized:
                groups["Reported, not costed"].append(f)
            elif is_pgx and conf == "high":
                groups["Medication & prescribing"].append(f)
            elif conf in ("high", "moderate"):
                groups["Risk & prevention"].append(f)
            else:
                groups["Lower-confidence & exploratory"].append(f)

        def key(f: FindingEconomics) -> tuple[int, float]:
            # None sorts after every number, regardless of sign.
            if f.canonical_expected_nmb is None:
                return (1, 0.0)
            return (0, -f.canonical_expected_nmb)

        return [(name, sorted(items, key=key))
                for name, items in groups.items() if items]


# ── builder ───────────────────────────────────────────────────────────────────



def _has_value(it: dict) -> bool:
    """Whether this record carries an actual monetary figure.

    `is_monetized` must never be true while every value field is empty: the
    report renders the flag and the figure in different places, so a stale flag
    shows a reader a finding that claims a value it cannot display.
    """
    for k in ("net", "avoided", "qaly_value"):
        v = it.get(k)
        if v is not None and float(v) != 0.0:
            return True
    return False


def _iv_charged(row: dict, curated_fallback: float) -> float:
    """The intervention cost the model actually charged for this pathway."""
    v = row.get("intervention_charged")
    return float(v) if v is not None else float(curated_fallback)


# Engine condition keys are identifiers, not prose. Some read acceptably
# ("Type 2 Diabetes"), some are slugs ("opioid_toxicity", "graft_rejection"),
# and one is a deliberate placeholder ("Pathogenic") standing for "a pathogenic
# variant with no condition-specific anchor registered". `condition_id` keeps
# the raw key because joins depend on it; `condition` is what a reader sees,
# and it was declared and then never assigned at any of the three construction
# sites below — so every finding in every report carried condition="".
_CONDITION_LABELS: dict[str, str] = {
    "CAD": "Coronary artery disease",
    "T2D": "Type 2 diabetes",
    "Alzheimer": "Alzheimer's disease",
    "Depression": "Major depression",
    "SubstanceUse": "Substance use disorder",
    "Autoimmune": "Autoimmune disease",
    "Urologic": "Urologic disease",
    "IronOverload": "Hereditary hemochromatosis",
    "Parkinsons": "Parkinson's disease",
    "Colorectal": "Colorectal cancer",
    "BreastOvarian": "Breast / ovarian cancer",
    "Celiac": "Celiac disease",
    # NAMED AS A FALLBACK, NOT AS A DISEASE. Rendering this as the bare word
    # "Pathogenic" made a real finding look as though its condition had been
    # replaced by a placeholder. It had not — no anchor exists, and saying so
    # is more honest than borrowing a neighboring condition's economics.
    "Pathogenic": "Pathogenic variant \u2014 no condition-specific anchor",
}


def _condition_label(key: str) -> str:
    """Human-readable condition for display. Empty in, empty out."""
    k = (key or "").strip()
    if not k:
        return ""
    if k in _CONDITION_LABELS:
        return _CONDITION_LABELS[k]
    if "_" in k:                       # slug from a pgx pathway
        return k.replace("_", " ").capitalize()
    return k                           # already prose


def hypothetical_rows_from(economics_result: Mapping[str, Any] | None) -> list[dict]:
    """The refused curated rows' preserved figures (econ/health_economics.py keeps `curated_outcome_value` and `curated_qaly_gain`
    when a gate zeroes a row), each with its assumptions and the reason it is not counted. Rows the audit refused because they would
    count a finding twice carry no hypothetical value: that is a structural refusal, not an assumption."""
    from econ.pathways.pathway import NOT_PRICED_REASONS
    out = []
    for f in (economics_result or {}).get("findings_with_economics") or ():
        cv = f.get("curated_outcome_value")
        if cv in (None, "") or _f(cv) == 0 or _f(f.get("outcome_value")) != 0:
            continue
        basis = _s(f.get("registry_basis"))
        why = _s(f.get("not_valued_reason")) or NOT_PRICED_REASONS.get(basis, basis)
        if any(w in why.lower() for w in ("twice", "double-count", "double count")):
            continue
        assumptions = [(n, f.get(k)) for n, k in (("prevalence weight", "prevalence"), ("cost of acting (USD)", "intervention_cost"),
                                                 ("QALY gain", "curated_qaly_gain"), ("evidence grade", "evidence"),
                                                 ("confidence", "confidence"))
                       if f.get(k) not in (None, "")]
        out.append({"label": "Hypothetical, based on assumptions", "finding": _s(f.get("finding")), "category": _s(f.get("category")),
                    "value": round(_f(cv), 2), "qaly": f.get("curated_qaly_gain"), "benefit": _s(f.get("clinical_benefit")),
                    "assumptions": [{"name": n, "value": v} for n, v in assumptions], "source": _s(f.get("src")),
                    "basis": basis, "why_not_counted": why, "kind": "curated"})
    out.sort(key=lambda h: -h["value"])
    return out


def _model_grades(modeled_total) -> list:
    from econ.qualification import grade_labels
    return grade_labels.for_run(modeled_total)


def _projected_values(economics_result, modeled_total, findings=None, read_scan_values=None) -> dict:
    from econ.totals.projected_value import projected_values
    return projected_values(economics_result, dict(modeled_total or {}), findings,
                            extra_entries=(read_scan_values or {}).get("entries"))


def _cohort_with_declined_figures(cohort: dict, projected: dict) -> dict:
    """THE COHORT VIEW'S DECLINED ROWS TAKE THEIR PER-PERSON FIGURE FROM THIS REPORT'S OWN PROJECTED ENTRIES (E-133): the cohort view was
    built before the decision models ran and cannot tell a finding they value, or measured at zero, from one they do not."""
    from econ.totals.projected_value import with_declined_figures
    return with_declined_figures(cohort, (projected or {}).get("entries"))


def _report_metadata(meta_in: dict, voi_result: Mapping[str, Any], cea: dict, wtp: float) -> ReportMetadata:
    """The run's metadata: build stamp, input, horizon, perspective, discount rate and threshold."""
    # build_stamp() returns a dict; accept either it or a plain string so the
    # caller does not have to know which.
    stamp = meta_in.get("build_id")
    if isinstance(stamp, dict):
        build_id = _s(stamp.get("marker") or stamp.get("commit"))
        stamped_at = _s(stamp.get("generated_at"))
    else:
        build_id, stamped_at = _s(stamp), ""

    md = ReportMetadata(
        build_id=build_id,
        generated_at=_s(meta_in.get("generated_at")) or stamped_at,
        input_type=_s(voi_result.get("input_type") or meta_in.get("input_type")),
        input_label=_s(meta_in.get("input_label")),
        is_synthetic=bool(meta_in.get("is_synthetic", False)),
        analysis_horizon_years=_f(cea.get("horizon_years")),
        perspective=_s(meta_in.get("perspective"), "healthcare sector"),
        discount_rate=_f(cea.get("discount_rate") or voi_result.get("discount_rate")),
        willingness_to_pay=wtp,
        sequence_evidence=(meta_in.get("sequence_evidence")
                           if isinstance(meta_in.get("sequence_evidence"), dict)
                           else None),
    )
    return md


def _reference_case(cea: dict, pool_available: bool, pool_reason: str, wtp: float) -> ReferenceCase:
    """The pooled reference case, with every result field None when no pool ran."""
    def _result(key: str) -> float | None:
        """A pooled result field: None, never a number, without a pool."""
        return _f(cea.get(key)) if pool_available else None

    ref = ReferenceCase(
        available=pool_available,
        unavailable_reason=pool_reason,
        strategy=_s(cea.get("strategy")),
        incremental_cost=_result("incremental_cost"),
        incremental_qalys=_result("incremental_qaly"),
        medical_cost_averted=_result("cost_averted"),
        intervention_cost=_result("intervention_cost"),
        test_cost=_f(cea.get("test_cost")),
        nmb=_result("inmb"),
        icer=(None if not pool_available or cea.get("icer") is None
              else _f(cea.get("icer"))),
        incremental_cost_exact=_result("incremental_cost_exact"),
        incremental_qalys_exact=_result("incremental_qaly_exact"),
        nmb_exact=_result("inmb_exact"),
        icer_exact=(None if not pool_available or cea.get("icer_exact") is None
                    else _f(cea.get("icer_exact"))),
        icer_note=_s(cea.get("icer_note")) if pool_available else "",
        dominance_status=_s(cea.get("verdict")) if pool_available else "",
        wtp=wtp,
        horizon_years=_f(cea.get("horizon_years")),
        discount_rate=_f(cea.get("discount_rate")),
        marginal_cost_fraction=_f(cea.get("marginal_cost_fraction")),
    )
    return ref


def _personal_view(personal_econ: Mapping[str, Any]) -> PersonalView:
    """The personal sheet's counts and scope statement, with its cross-item totals withheld."""
    # THE SHEET'S CROSS-ITEM TOTALS ARE NOT CARRIED. `total_net`,
    # `total_avoided`, `net_cash`, `value_to_cost_ratio` and the verdict drawn
    # from them are sums across items the canonical set classifies as
    # UNRESOLVED; the counts and the scope statement are not totals and stay.
    pv = PersonalView(
        horizon_years=_f(personal_econ.get("horizon_years")),
        mean_adherence=(None if personal_econ.get("mean_adherence") is None else _f(personal_econ.get("mean_adherence"))),
        n_items=_i(personal_econ.get("n_items")),
        n_not_monetized=_i(personal_econ.get("n_not_monetized")),
        n_records_considered=_i(personal_econ.get("n_records_considered")),
        scope_disclosure=_s(personal_econ.get("scope_disclosure")),
        totals_withheld_reason=(
            "not totaled: every personal-sheet item and every standardized "
            "pathway is UNRESOLVED, and a sum across unqualified items is not "
            "a quantity; each item is listed with its state, and the only "
            "total is qualified_economics.reconciliation.headline_value"),
        calculated_sums=calculated_sums_of(personal_econ),
    )
    return pv


#: The engine's own cross-item arithmetic (`econ.totals.health_economics.personal_terms`), field by field, in the order the sheet prints them.
_SUM_FIELDS = ("total_net", "net_low", "net_high", "total_qaly_value", "total_qaly", "total_avoided", "total_intervention", "net_cash",
               "downstream_cash_impact", "full_program_cash_impact", "testing_cost", "cash_roi", "value_to_cost_ratio")


def calculated_sums_of(personal_econ: Mapping[str, Any]) -> dict:
    """The personal sheet's sums as the engine computed them, with the label and the reason they are not a headline; empty when the sheet has no items."""
    from core import provenance_labels as _pl
    if not _i(personal_econ.get("n_items")) or personal_econ.get("total_net") is None:
        return {}
    out: dict[str, Any] = {k: personal_econ.get(k) for k in _SUM_FIELDS if personal_econ.get(k) is not None}
    out.update(
        n_items=_i(personal_econ.get("n_items")),
        range_basis=_s(personal_econ.get("range_basis")),
        range_note=_s(personal_econ.get("range_note")),
        label=_pl.CALCULATED_FROM_PUBLISHED,
        basis=("the personal sheet's own arithmetic over its items, each of which is UNRESOLVED: a sum across unresolved items is not a quantity the "
               "program stands behind, so it sits in no headline and is never added to the reference-case result or to any total"))
    return out


def _curated_totals(items: list[dict]) -> tuple[float, float, float, float]:
    """Avoided cost, intervention cost, QALYs and net summed over one pathway's curated records."""
    return (sum(_f(i.get("avoided")) for i in items),
            sum(_f(i.get("intervention")) for i in items),
            sum(_f(i.get("qaly")) for i in items),
            sum(_f(i.get("net")) for i in items))


def _parametric_finding(pid: str, r: dict, cur: list[dict], wtp: float, _refusal: str | None,
                        nmb: float | None, _row_monetized: bool, c_iv: float,
                        c_net: float) -> FindingEconomics:
    """The canonical record for one pathway the parametric model prices."""
    return FindingEconomics(
        is_monetized=_row_monetized,
        reason_not_monetized=(_refusal or ""),
        finding_id=_s(r.get("label")),
        economic_pathway_id=pid,
        pathway_id_is_legacy=_identity_is_legacy(pid),
        display_name=_s(r.get("label")),
        evidence_confidence=normalize_confidence(r.get("confidence")),
        raw_evidence_confidence=_s(r.get("confidence")),
        # Carried, not recomputed. econ/finding_provenance.py resolves
        # the tier where evidence supports one and says `unresolved`
        # where it does not; the payload must not upgrade that.
        provenance_tier=_s(r.get("provenance_tier")),
        pricing_path=PricingPath.VOI_PARAMETRIC,
        gene=_s(r.get("gene")),
        condition_id=_s(r.get("condition")),
        condition=_condition_label(_s(r.get("condition"))),
        # Declared since this dataclass existed and never once assigned, so
        # every published finding reported its net benefit while withholding
        # the baseline risk and effect size that produced it.
        event_probability=(None if r.get("p_event") is None
                           else _f(r.get("p_event"))),
        effect_size=(None if r.get("rrr") is None else _f(r.get("rrr"))),
        expected_qaly_gain=_f(r.get("dqaly")),
        medical_cost_averted=_f(r.get("dcost_averted")),
        # Cost to act comes from the pathway that was actually priced. It
        # used to be taken from the curated twin, so a parametric finding
        # with no twin reported $0 while the model had charged its full
        # intervention. That is the one wrong direction for this field:
        # free-to-act inflates net benefit for any reader doing their own
        # arithmetic off the page.
        intervention_cost=_iv_charged(r, c_iv),
        intervention_cost_basis=_s(r.get("intervention_basis")),
        penetrance_basis=_s(r.get("penetrance_basis")),
        effect_size_basis=_s(r.get("rrr_basis")),
        qaly_basis=_s(r.get("qaly_basis")),
        pgx_basis=_s(r.get("pgx_basis")),
        net_cash=_f(r.get("dcost_averted")) - _iv_charged(r, c_iv),
        # Declared and never assigned on this path, so every parametric
        # finding published monetized_qaly_value=$0 while its canonical NMB
        # already contained that money — the page failed its own arithmetic
        # (Factor V Leiden: $2,579 averted - $500 to act = $2,079 cash
        # against a $2,273 NMB, with the missing $194 of monetized health
        # printed as zero). This adds no money: the engine builds the row as
        # nmb = dqaly * wtp + dcost_averted - intervention (see
        # `_finding_nmb` in econ/value_of_information.py), so
        # net_cash + monetized_qaly_value == canonical_expected_nmb
        # identically, and naming the health half only splits a total that
        # was already right.
        #
        # `wtp` is the threshold this payload publishes as
        # metadata.willingness_to_pay, and it is the same threshold the
        # rows were priced at: the VOI module builds nmb_rows and its
        # pooled CEA from one local, surfaced here as `wtp_base` and
        # `cea["wtp"]`. Deliberately NOT a second WTP local — a per-finding
        # threshold that could disagree with the declared one is the same
        # two-fields-for-one-fact defect as the rest of this file. Same
        # accessor as expected_qaly_gain above, so the two cannot drift.
        monetized_qaly_value=_f(r.get("dqaly")) * wtp,
        canonical_expected_nmb=nmb,
        hypothetical=(r.get("hypothetical") if _refusal else None),
        economic_value_basis=("" if _refusal
                              else "parametric_expected_nmb"),
        legacy_curated_value=(c_net if cur else None),
        legacy_curated_value_basis=(
            "curated_prevalence_weighted_mixture" if cur else ""),
        # ONE ROW, ONE ANSWER. `nmb or 0.0` wrote 0 here on the rows
        # whose canonical_expected_nmb is None, so a refused pathway
        # carried "no value" and "a value of $0" at once.
        health_economic_value=nmb,
        is_wgs_only=bool(r.get("wgs_only", False)),
        # The curated record's display name IS the record's
        # `clinical_benefit` — "Avoid clopidogrel non-response / stent
        # thrombosis (MACE)" — which is the decision this finding bears on.
        # Its `basis` describes the *method* ("Avoided adverse event x
        # probability of relevant exposure"), which is not what belongs in
        # an action column.
        # Prefer the curated record's clinical benefit; fall back to the
        # action the parametric pathway itself declares. The renderer never
        # supplies one.
        action_summary=(_s(cur[0].get("finding")) if cur
                        else _s(r.get("action"))),
        action_caveat=_s(r.get("action_caveat")),
        category=_s(cur[0].get("category") if cur else ""),
        adherence=(_f(cur[0].get("adherence"))
                   if cur and cur[0].get("adherence") is not None else None),
    )


def _curated_only_findings(personal_econ: Mapping[str, Any], findings: list[FindingEconomics], seen: set[str]) -> None:
    """Append the curated-only pathways, folding a display-name orphan into its parametric twin."""
    # 2. Curated-only pathways. No standardized value exists, so none is
    #    invented — but the genomic finding still renders.
    # MIGRATION FALLBACK. Some curated items are synthesized inside
    # analyze_personal_economics from module results that never passed through
    # _econ_record, so they carry no pathway id — the carrier-derived "PTPN22
    # R620W carrier" row is one. Without a fallback the page renders PTPN22
    # twice: once canonical, once unstandardized. Matching on display name is
    # display-dependent and therefore explicitly a migration measure, not an
    # identity scheme; it folds the orphan in as a legacy value rather than
    # emitting a second row for one finding.
    by_name = {f.display_name.strip().lower(): f for f in findings
               if f.display_name}
    for it in (personal_econ.get("items") or []):
        pid = _s(it.get("economic_pathway_id"))
        if pid and pid in seen:
            continue
        name_key = _s(it.get("finding")).strip().lower()
        twin = by_name.get(name_key)
        if twin is not None and twin.canonical_expected_nmb is not None:
            # ACCUMULATE, do not overwrite or skip. PTPN22 carries two curated
            # records — the carrier row and the symptom-awareness row — and the
            # pathway's legacy total is both of them. Setting only the first
            # reported $174 against a pathway the curated sheet valued at
            # $5,800, which understates exactly the gap this table exists to
            # show.
            twin.legacy_curated_value = (
                (twin.legacy_curated_value or 0.0) + _f(it.get("net")))
            twin.legacy_curated_value_basis = (
                "curated_prevalence_weighted_mixture")
            continue
        key = pid or f"unkeyed:{_s(it.get('finding'))}"
        if key in seen:
            continue
        seen.add(key)
        c_av, c_iv = _f(it.get("avoided")), _f(it.get("intervention"))
        findings.append(FindingEconomics(
            finding_id=_s(it.get("finding")),
            economic_pathway_id=key,
            pathway_id_is_legacy=bool(it.get("pathway_id_is_legacy", True)),
            display_name=_s(it.get("finding")),
            category=_s(it.get("category")),
            # Real identity, carried from the source record rather than
            # re-derived from the display name. Every finding used to arrive
            # here with gene="" and condition_id="", so the validator's
            # gene-keyed checks had nothing to key on and two records for one
            # gene were indistinguishable from two findings.
            gene=_s(it.get("gene")),
            condition_id=_s(it.get("condition")),
            condition=_condition_label(_s(it.get("condition"))),
            variant=_s(it.get("variant")),
            is_wgs_only=bool(it.get("wgs_only", False)),
            # The DECISION, not the method. `basis` describes how the figure
            # was computed ("avoided adverse event x probability of relevant
            # exposure"), which is not what a reader scanning page 2 needs in a
            # column headed by the decision. `action` carries the clinical
            # benefit the finding actually bears on.
            action_summary=_s(it.get("action")) or _s(it.get("basis")),
            evidence_confidence=normalize_confidence(it.get("confidence")),
            raw_evidence_confidence=_s(it.get("confidence")),
            # Carried, not recomputed. Patching only the VOI site left the
            # curated sites shipping an empty tier, which is how "0 of 34"
            # survived a fix that was supposed to close it.
            provenance_tier=_s(it.get("provenance_tier")),
            pricing_path=PricingPath.CURATED_TABLE,
            expected_qaly_gain=_f(it.get("qaly")),
            medical_cost_averted=c_av,
            intervention_cost=c_iv,
            net_cash=c_av - c_iv,
            monetized_qaly_value=_f(it.get("qaly_value")),
            canonical_expected_nmb=None,
            economic_value_basis="not_yet_standardized",
            legacy_curated_value=_f(it.get("net")),
            legacy_curated_value_basis="curated_prevalence_weighted_mixture",
            health_economic_value=_f(it.get("net")),
            adherence=(None if it.get("adherence") is None
                       else _f(it.get("adherence"))),
            pool_target=_s(it.get("pool_target")),
            # DERIVED, NOT ASSERTED. This was a literal True, so a finding whose
            # value had been withheld upstream still arrived flagged as
            # monetized — HFE reported is_monetized=True with
            # canonical_expected_nmb=None after NOT_VALUED withheld its figure.
            # The dollar amount was correctly gone and the flag still claimed
            # there was one, which is the same class of contradiction as every
            # other defect in this file: two fields describing one fact,
            # maintained separately.
            is_monetized=_has_value(it),
        ))


def _unpriced_curated_findings(personal_econ: Mapping[str, Any], findings: list[FindingEconomics], seen: set[str]) -> None:
    """Append the curated findings that deliberately carry no dollar figure."""
    # 3. Findings deliberately carrying no dollar figure.
    #
    # A finding that another path already priced is NOT one of these. The same
    # record reaches the curated path without `prevalence`/`cost` and is
    # correctly refused a value there, but it already has one from the
    # parametric path — so emitting it here published a second row asserting
    # the report cannot value what it valued two pages earlier. The sample
    # carried 23 such rows against 8 genuinely unvaluable findings, and they
    # inflated the "reported without a value" headline by a factor of four.
    for nm in (personal_econ.get("not_monetized") or []):
        _pid = _s(nm.get("economic_pathway_id"))
        if _pid and _pid in seen:
            continue
        findings.append(FindingEconomics(
            finding_id=_s(nm.get("id") or nm.get("finding")),
            economic_pathway_id=_pid,
            pathway_id_is_legacy=(_identity_is_legacy(_pid) if _pid else True),
            display_name=_s(nm.get("finding") or nm.get("label")),
            category=_s(nm.get("category")),
            gene=_s(nm.get("gene")),
            condition_id=_s(nm.get("condition")),
            condition=_condition_label(_s(nm.get("condition"))),
            action_summary=_s(nm.get("action")) or _s(nm.get("decision")),
            evidence_confidence=_s(nm.get("confidence")),
            # Not monetized -> `unresolved`, never blank. See the sibling
            # site below: a blank tier reads as an oversight, and this file
            # had four construction sites of which only one carried it.
            provenance_tier=_s(nm.get("provenance_tier")) or "unresolved",
            pricing_path=PricingPath.CURATED_TABLE,
            canonical_expected_nmb=None,
            economic_value_basis="not_monetized",
            # No value, not the dataclass's 0.0.
            health_economic_value=None,
            is_monetized=False,
            reason_not_monetized=_s(nm.get("reason")),
            value_withheld_by_policy=bool(
                nm.get("withheld_by_policy", False)),
            is_hypothetical_or_awareness=True,
        ))


def _voi_declined_findings(voi_result: Mapping[str, Any], findings: list[FindingEconomics]) -> None:
    """Append the findings the value-of-information layer declined to price."""
    # 4. Findings the value-of-information layer declined to price.
    #
    # SILENTLY DROPPED UNTIL NOW. `unvalued_findings` was populated on every
    # run and read by nothing in `report/`, so a finding the model deliberately
    # declined to price disappeared from the document instead of appearing
    # without a figure. Withholding a number is a decision the reader is
    # entitled to see; withholding the finding is just a missing finding, and
    # it is the failure mode this report exists to avoid.
    _seen_names = {(f.display_name or "").strip().lower() for f in findings}
    for uv in (voi_result.get("unvalued_findings") or []):
        # BOTH KEYS. Three of the five append sites in value_of_information
        # write "finding" and two write "label"; reading only one silently
        # dropped every Path C record — 180 predicted-pathogenic variants from
        # the first real genome reached this loop and none of them survived it.
        _label = _s(uv.get("label") or uv.get("finding"))
        if not _label or _label.strip().lower() in _seen_names:
            continue
        _seen_names.add(_label.strip().lower())
        findings.append(FindingEconomics(
            finding_id=_label,
            display_name=_label,
            zygosity=_s(uv.get("zygosity")),
            category=_s(uv.get("category")),
            pricing_path=PricingPath.VOI_PARAMETRIC,
            # An unmonetized finding still has a provenance ANSWER: there is
            # no pricing provenance because there is no price. Blank read as
            # "we forgot"; `unresolved` reads as "we checked".
            provenance_tier="unresolved",
            canonical_expected_nmb=None,
            economic_value_basis="not_monetized",
            health_economic_value=None,
            is_monetized=False,
            reason_not_monetized=_s(uv.get("reason")),
            value_withheld_by_policy=bool(uv.get("intentional")),
            # Declared and never written on this path, so every finding in
            # every report read False - including the genome-wide predicted
            # variants, which are exactly the findings an array cannot report.
            # The testing-decision page reads this field and nothing else, so
            # its observed column returned 0 for every genome, always.
            is_wgs_only=bool(uv.get("wgs_only", False)),
            wgs_only_variants=int(uv.get("wgs_only_count", 0) or 0),
            is_hypothetical_or_awareness=True,
        ))


def _merged_findings(economics_result: Mapping[str, Any], voi_result: Mapping[str, Any], personal_econ: Mapping[str, Any],
                     wtp: float) -> list[FindingEconomics]:
    """The findings, one record per economic pathway, in the four pricing paths' order."""
    # ── findings: ONE record per economic pathway ────────────────────────────
    #
    # The report used to carry two dollar figures for the same finding —
    # $4,452 and $490 for CYP2C19 — because two pricing paths built separate
    # lists and both rendered. Merging on `economic_pathway_id` makes that
    # impossible to reproduce: a pathway priced by both paths becomes one
    # record whose canonical value is the parametric one and whose curated
    # figure is demoted to an audit field.
    #
    # Registry-backed parametric expected NMB is canonical because it
    # decomposes into explicit probabilities, effect sizes, costs and
    # utilities; participates in the probabilistic sensitivity analysis; and
    # responds correctly to willingness-to-pay, adherence and horizon. The
    # curated figure does none of those things and additionally conditions on
    # genotype prevalence — the chance a random person carries a variant this
    # person is known to carry.

    parametric: dict[str, dict] = {}
    parametric_order: list[str] = []
    for r in (voi_result.get("nmb_rows") or []):
        pid = _s(r.get("economic_pathway_id")) or f"unkeyed:{_s(r.get('label'))}"
        parametric[pid] = r
        parametric_order.append(pid)

    curated: dict[str, list[dict]] = {}
    for it in (personal_econ.get("items") or []):
        pid = _s(it.get("economic_pathway_id"))
        if pid:
            curated.setdefault(pid, []).append(it)

    findings: list[FindingEconomics] = []
    seen: set[str] = set()

    # 1. Pathways the parametric model prices. Canonical.
    # THE REFUSAL IS CANONICAL STATE, READ FROM THE UPSTREAM ROW. The
    # parametric table is rebuilt from an explicit key list and does not
    # carry the refusal, so a refused finding arrived here as nmb 0 --
    # indistinguishable from a modeled zero.
    from econ.pathways.pathway import economic_refusal
    _upstream: dict[str, dict] = {}
    for _uf in (economics_result.get("findings_with_economics") or []):
        _k = _s(_uf.get("economic_pathway_id"))
        if _k:
            _upstream.setdefault(_k, _uf)

    for pid in parametric_order:
        r = parametric[pid]
        seen.add(pid)
        cur = curated.get(pid) or []
        c_av, c_iv, _c_q, c_net = _curated_totals(cur)
        # Either signal refuses: the upstream row's canonical state, or the
        # inert flag the parametric table now carries. The pathway-id join
        # alone fails open for a row whose id is missing or unmatched.
        _refusal = (economic_refusal(_upstream.get(pid) or {})
                    or ("refused upstream: this pathway carries no value"
                        if r.get("econ_inert") else None))
        nmb = None if _refusal else _f(r.get("nmb"))
        # DERIVED FROM CANONICAL STATE. The previous derivation ended in
        # `or nmb is not None`, and `_f` never returns None, so the flag was
        # a constant True: CCR5, OPRM1, vitamin D, HFE H63D and MEFV all
        # reached the report claiming a value, and printed "$0" as their
        # expected NMB. Monetized now means: not refused, and a value exists.
        _row_monetized = _refusal is None and (_has_value({
            "net": _f(r.get("dcost_averted")) - _iv_charged(r, c_iv),
            "avoided": _f(r.get("dcost_averted")),
            "qaly_value": _f(r.get("dqaly")) * wtp,
        }) or bool(nmb))
        findings.append(_parametric_finding(pid, r, cur, wtp, _refusal, nmb, _row_monetized,
                                            c_iv, c_net))

    _curated_only_findings(personal_econ, findings, seen)
    _unpriced_curated_findings(personal_econ, findings, seen)
    _voi_declined_findings(voi_result, findings)
    return findings


def _count_standardized(pv: PersonalView, findings: list[FindingEconomics]) -> None:
    """Record on the personal view how many findings are standardized and how many are not."""
    # Counts over the merged findings. The per-pathway SUM is not stated: each
    # standardized pathway is UNRESOLVED, so their total is not a quantity.
    _std = [f for f in findings if f.canonical_expected_nmb is not None]
    _unstd = [f for f in findings
              if f.canonical_expected_nmb is None and f.is_monetized]
    pv.n_findings_standardized = len(_std)
    pv.n_findings_not_standardized = len(_unstd)


def _condition_results(pooled: dict) -> list[ConditionResult]:
    """One pooled result per condition, as the engine's condition pools report it."""
    conditions = [
        ConditionResult(
            condition=_s(c.get("condition")),
            n_contributing_findings=_i(c.get("n_findings")),
            # `labels`, the key ConditionPool.to_dict writes. Reading
            # `findings` -- which it never writes -- left this empty in every
            # payload, so which findings entered each pool could not be
            # checked from the payload at all.
            contributing_findings=list(c.get("labels") or []),
            baseline_risk=_f(c.get("baseline_risk")),
            naive_additive_rrr=_f(c.get("naive_additive_rrr")),
            pooled_efficacy_rrr=_f(c.get("pooled_efficacy_rrr",
                                          c.get("combined_rrr"))),
            adherence_adjusted_rrr=_f(c.get("combined_rrr")),
            adherence=_f(c.get("adherence"), 1.0),
            adherence_archetype=_s(c.get("adherence_archetype")),
            cost_averted=_f(c.get("cost_averted")),
            qaly_gain=_f(c.get("qaly_gained")),
            nmb=_f(c.get("inmb")),
            sources=list(c.get("sources") or []),
        )
        for c in (pooled.get("conditions") or [])
    ]
    return conditions


#: The provenance label and basis of each part of the gross expected value of sequencing (project, 2026-11-29: "fix ALL hidden values that are
#: calculated"; inventory HV-29). Both parts were computed and only their sum was printed, so a reader could not tell how much of the expected
#: value rests on an unsourced assumption. The pharmacogenomic part is an ASSUMPTION-tier parameter with no citation (`pgx_value_per_person`,
#: registered "UNSOURCED" on purpose), so it is `Estimated`, never `Calculated from published data`: a test pins the registry's tier, so sourcing
#: it later forces this label to be reviewed. Held here, in the report layer, because the engine imports nothing from the product.
WGS_COMPONENT_PROVENANCE: dict[str, dict[str, str]] = {
    "secondary_findings": {
        "label": _pl.CALCULATED_FROM_PUBLISHED,
        "basis": ("the share of actionable inherited findings an array misses, times the modeled value of acting on one "
                  "(registered penetrance, risk reduction and cost of illness)")},
    "pharmacogenomics": {
        "label": _pl.ESTIMATED,
        "basis": ("an unsourced per-person value of pharmacogenomic information, registered as an assumption (the one published bound, "
                  "a Dutch CYP2D6 cost-effectiveness study, PMID 28033366, suggests it is optimistic), times the share an array does "
                  "not already cover")},
}


def wgs_component_provenance(wgs: Mapping[str, Any] | None) -> dict:
    """The labels of the parts a WGS decision result carries; empty for a result without the split, which then prints no part rows."""
    w = wgs or {}
    if w.get("secondary_findings_value") is None or w.get("pgx_incremental_value") is None:
        return {}
    return {k: dict(v) for k, v in WGS_COMPONENT_PROVENANCE.items()}


def _testing_decision(frontier_result: dict, voi_result: Mapping[str, Any], wgs: dict) -> TestingDecision:
    """Market prices, comparator strategy costs and the chip-to-WGS sequencing decision."""
    # Comparator prices come from the strategy frontier. `voi_result["price"]`
    # is a different thing entirely — it prices GenomeLens's own panels against
    # buying the equivalent tests a la carte — so reading chip/WGS cost from it
    # silently produced $0.
    # a frontier computed from the function's placeholder defaults is never
    # a result: no strategy row reaches a report (release review, 2026-09-28)
    strategies = ([] if frontier_result.get("illustrative") else
                  list(frontier_result.get("all_strategies")
                       or frontier_result.get("strategies") or []))

    def _strategy_cost(*names: str) -> float:
        for s in strategies:
            label = str(s.get("name") or s.get("strategy") or "").lower()
            if any(n in label for n in names):
                return _f(s.get("cost"))
        return 0.0

    _mprice = voi_result.get("price") or {}
    td = TestingDecision(
        market_price_a_la_carte=(None if _mprice.get("a_la_carte_total") is None
                                 else _f(_mprice.get("a_la_carte_total"))),
        market_price_consolidated=(None if _mprice.get("consolidated") is None
                                   else _f(_mprice.get("consolidated"))),
        market_price_items=[{"name": str(i.get("name")), "price": _f(i.get("price")), **{k: _f(i[k]) for k in ("low", "high") if i.get(k) is not None}}
                            for i in _mprice.get("items") or [] if isinstance(i, dict)],
        market_price_totals={k: _f(v) for k, v in (_mprice.get("totals") or {}).items() if isinstance(v, int | float)},
        charged_test_cost=(None if voi_result.get("test_cost") is None else _f(voi_result.get("test_cost"))),
        no_testing_cost=_strategy_cost("no test", "no-test", "baseline"),
        chip_cost=_strategy_cost("chip", "array", "genotyp"),
        wgs_cost=_strategy_cost("whole-genome", "whole genome", "wgs", "sequenc"),
        strategies=strategies,
        incremental_chip_to_wgs_cost=_f(wgs.get("incremental_cost")),
        prospective_expected_yield=_f(wgs.get("expected_incremental_yield")),
        prospective_number_needed_to_sequence=(
            None if wgs.get("number_needed_to_sequence") is None
            else _i(wgs.get("number_needed_to_sequence"))),
        prospective_value_per_finding=_f(wgs.get("value_per_finding")),
        prospective_gross_expected_value=_f(wgs.get("gross_expected_value")),
        prospective_net_expected_value=_f(wgs.get("net_expected_value")),
        prospective_secondary_findings_value=_f(wgs.get("secondary_findings_value")),
        prospective_pgx_incremental_value=_f(wgs.get("pgx_incremental_value")),
        prospective_component_provenance=wgs_component_provenance(wgs),
        observed_wgs_only_findings=_i(wgs.get("n_wgs_only_findings")),
        # PRESENT AND UNPRICED IS NOT A ZERO. A count of sequencing-only
        # findings beside 0.0 reads as a measured nil; with no priced finding
        # the value is not computed. A genome with none present keeps its 0.0.
        observed_wgs_only_value=(
            None if _i(wgs.get("n_wgs_only_findings"))
            and not _f(wgs.get("retrospective_value"))
            else _f(wgs.get("retrospective_value"))),
        worth_it=bool(wgs.get("worth_it", False)),
        caveat=_s(wgs.get("caveat")),
    )
    return td


def _uncertainty(voi_result: Mapping[str, Any], pooled: dict, psa: dict, pool_available: bool,
                 pool_reason: str) -> Uncertainty:
    """The pooled PSA summary, None or empty wherever the pooled PSA did not run."""
    # NO FALLBACK TO THE UNPOOLED CURVE. `voi_result["ceac"]` belongs to the
    # per-finding table, a different model; beside an absent pooled PSA it
    # restored a cost-effectiveness curve for a strategy nothing entered.
    psa_ok = pool_available and bool(psa.get("available", False))

    def _draw(key: str) -> float | None:
        return _f(psa.get(key)) if psa_ok else None

    def _evppi() -> dict:
        """EVPPI BY REGRESSION ON THE POOLED PSA'S OWN DRAWS where that PSA ran (L1-04, 2026-11-19), shaped by analyze_evppi
        from the decision layer's result; else the per-finding level's stated refusal."""
        dec = pooled.get("decision") or {}
        if psa_ok and (dec.get("evppi_summary") or {}).get("available"):
            from econ.voi.value_of_information import analyze_evppi
            return analyze_evppi([], decision=dec)
        return dict(voi_result.get("evppi") or {})

    unc = Uncertainty(
        psa_available=psa_ok,
        psa_iterations=_i(psa.get("n_iterations")) if psa_ok else 0,
        n_parameters_varied=(_i(psa.get("n_parameters_varied")) if psa_ok
                             else 0),
        psa_mean_nmb=_draw("mean_inmb"),
        psa_mean_incremental_cost=_draw("mean_incremental_cost"),
        psa_mean_incremental_qalys=_draw("mean_incremental_qaly"),
        nmb_ci_low=_draw("inmb_ci_low"),
        nmb_ci_high=_draw("inmb_ci_high"),
        probability_cost_effective=_draw("p_cost_effective"),
        probability_cost_saving=_draw("p_cost_saving"),
        ceac=list(pooled.get("ceac") or []) if pool_available else [],
        tornado=list(pooled.get("tornado") or []) if pool_available else [],
        evpi=dict(voi_result.get("evpi") or {}),
        evppi=_evppi(),
        requested_seed=voi_result.get("requested_seed"),
        effective_seed=voi_result.get("effective_seed"),
        note=(_s(psa.get("note")) if psa_ok
              else pool_reason or _s(psa.get("reason") or psa.get("note"))),
        hema=(dict(pooled.get("hema") or {}) if psa_ok else
              {"available": False,
               "reason": ((pooled.get("hema") or {}).get("reason") or pool_reason
                          or "the pooled PSA did not run")}),
    )
    return unc


def _corrections(dc: dict, adh: dict, cea: dict, pool_available: bool, pool_reason: str) -> Corrections:
    """The risk-scale composition and adherence corrections, None without a pool."""
    def _pooled_internal(v):
        """A pooled internal: None, never 0.0, without a pool."""
        return _f(v) if pool_available else None

    corr = Corrections(
        naive_cost_averted=_pooled_internal(dc.get("naive_cost_averted")),
        pooled_cost_averted=_pooled_internal(dc.get("pooled_cost_averted")),
        duplicate_signal_removed=_pooled_internal(dc.get("inflation_removed")),
        duplicate_signal_pct=_pooled_internal(dc.get("pct_removed")),
        efficacy_cost_averted=_pooled_internal(adh.get("efficacy_cost_averted")),
        condition_pooling_removed=(
            _f(dc.get("naive_cost_averted"))
            - _f(adh.get("efficacy_cost_averted")) if pool_available else None),
        effectiveness_cost_averted=_pooled_internal(adh.get("effectiveness_cost_averted")),
        adherence_reduction=_pooled_internal(adh.get("value_lost_to_non_adherence")),
        adherence_qaly_reduction=_pooled_internal(adh.get("qaly_lost_to_non_adherence")),
        adherence_pct_of_benefit_lost=_pooled_internal(adh.get("pct_of_benefit_lost")),
        marginal_cost_fraction=_f(cea.get("marginal_cost_fraction")),
        midpoint_discount_factor=_f(cea.get("midpoint_discount_factor")),
        explanation=(_s(dc.get("explanation")) if pool_available
                     else pool_reason),
    )
    return corr


def _provenance(prov: dict, pooled: dict) -> Provenance:
    """Parameter-registry and model source coverage, carried from the pooled provenance."""
    pr = Provenance(
        registry_n_parameters=_i(prov.get("n_parameters")),
        registry_n_published=_i(prov.get("n_published")),
        registry_n_derived=_i(prov.get("n_derived")),
        registry_n_assumption=_i(prov.get("n_assumption")),
        registry_pct_sourced=_f(prov.get("pct_sourced")),
        model_n_total_known=_i(prov.get("n_total_known")),
        model_pct_resolvable=_f(prov.get("model_pct_resolvable")),
        model_pct_attributed_or_better=_f(prov.get("model_pct_attributed_or_better")),
        model_pct_unsourced=_f(prov.get("model_pct_unsourced")),
        unresolved_sources=list(prov.get("unresolved_sources") or []),
        declared_assumptions=list(pooled.get("declared_assumptions") or []),
        scope_note=_s(prov.get("scope")),
    )
    return pr


def _structural_crosscheck(markov: dict) -> StructuralCrossCheck:
    """The Markov structural cross-check, which is never the reference case."""
    sx = StructuralCrossCheck(
        available=bool(markov.get("available", False)),
        is_reference_case=False,
        markov_incremental_cost=_f(markov.get("incremental_cost")),
        markov_qaly_gain=_f(markov.get("incremental_qaly")),
        markov_incremental_life_years=_f(markov.get("incremental_life_years")),
        markov_ly_evidence_qualified=markov.get(
            "life_years_evidence_qualified"),
        markov_ly_basis=dict(markov.get("life_years_basis") or {}),
        markov_nmb=_f(markov.get("nmb_at_wtp")),
        markov_icer=(None if markov.get("icer") is None
                     else _f(markov.get("icer"))),
        markov_verdict=_s(markov.get("verdict")),
        standard_care=dict(markov.get("standard_care") or {}),
        genomic_guided=dict(markov.get("genomic_guided") or {}),
        validation=list(markov.get("validation") or []),
        note=_s(markov.get("note")),
        source=_s(markov.get("src")),
    )
    return sx


def _advanced_analyses(voi_result: Mapping[str, Any], pooled: dict, economics_result: Mapping[str, Any]) -> AdvancedAnalyses:
    """The advanced analyses, each carried as the engine reported it."""
    adv = AdvancedAnalyses(
        budget_impact=dict(voi_result.get("budget_impact") or {}),
        societal=dict(pooled.get("dual_perspective") or {}),
        equity=dict(voi_result.get("longevity") or {}),
        health_capital=dict(voi_result.get("health_capital") or {}),
        real_options=dict(voi_result.get("real_option") or {}),
        risk_preferences=dict(voi_result.get("utility") or {}),
        behavioral=dict(voi_result.get("behavioral") or {}),
        privacy_welfare=dict(voi_result.get("information_economics") or {}),
        genomic_corrections=dict(voi_result.get("genomic_corrections") or {}),
        cohort_projection=dict(economics_result.get("payer_impact") or {}),
    )
    return adv


def _qualified_economics(economics_result: Mapping[str, Any], voi_result: Mapping[str, Any], personal_econ: Mapping[str, Any],
                         substitution_econ: dict | None, reproductive_econ: dict | None,
                         unc: Uncertainty) -> dict:
    """The canonical qualified set, collected with the HTML renderer's arguments; marks the PSA claims' status."""
    # THE canonical qualified set, built by the SAME function the HTML
    # renderer calls WITH THE SAME ARGUMENTS. One converter is necessary
    # and was not sufficient: the two call sites passed different
    # argument lists, so the JSON omitted the replacement-testing and
    # reproductive surfaces the HTML carried. A shared function called
    # differently is two result sets.
    from econ.qualification.qualified_surface import collect as _collect_qualified

    _qset = _collect_qualified(
        economics_result=economics_result, voi_result=voi_result,
        substitution_econ=substitution_econ,
        reproductive_econ=reproductive_econ,
        personal_econ=personal_econ)
    qualified = _qset.as_dict()
    # The same predicate the hero uses, read from the same canonical set.
    from econ.qualification.qualified_surface import POOLED_NMB_ID, claim_qualified
    unc.probability_claims_qualified = claim_qualified(_qset, POOLED_NMB_ID)
    return qualified


def build_report_payload(
    economics_result: Mapping[str, Any] | None = None,
    voi_result: Mapping[str, Any] | None = None,
    personal_econ: Mapping[str, Any] | None = None,
    frontier_result: dict | None = None,
    *,
    metadata: dict | None = None,
    #: THE TWO SURFACES THE JSON ARM USED TO OMIT. Without them
    #: `collect()` built a different result set here than in the HTML
    #: renderer, so `evidence_qualified_total` was computed over
    #: different inputs in the two artifacts -- while the comment below
    #: claimed the shared converter made drift impossible. Same
    #: function, different arguments: the guarantee was nominal.
    substitution_econ: dict | None = None,
    reproductive_econ: dict | None = None,
    reproductive_risk_costs: dict | None = None,
    gene_coverage: dict | None = None,
    #: the read-level scans' values (econ/pathways/read_scan_value.py, decision D-041), joined to the projected values: shown beside
    #: their reasons, never in the evidence-supported total
    read_scan_values: dict | None = None,
    #: the research models and the model audit (econ/adapters, stage 21): copied into `research_models` and `model_audit`
    research_econ: Mapping[str, Any] | None = None,
    gene_detection_values: Mapping[str, Any] | None = None,       # the stage's dispositions (econ.totals.gene_detection_values), copied
) -> EconomicsReportPayload:
    """Normalize the engine's outputs into one typed payload (the report stage).

    Reads only. Recomputes nothing. Where the engine reports a quantity, that
    quantity is carried through unchanged; where the engine reports two
    quantities that a renderer might confuse, they land in differently named
    fields.

    Inputs: the health-economics result, the value-of-information result (its
    pooled model, per-finding rows and analyses), the personal sheet, the
    strategy frontier, run metadata, and the surfaces the qualified set also
    reads. Output: an `EconomicsReportPayload`, which `payload_to_json` writes
    as the report's JSON. Each section is built by one helper above.
    """
    economics_result = economics_result or {}
    voi_result = voi_result or {}
    personal_econ = personal_econ or {}
    frontier_result = frontier_result or {}
    meta_in = metadata or {}

    pooled = (voi_result.get("pooled_economics") or {})
    # THE ENGINE'S FLAG, NOT AN INFERENCE FROM THE NUMBERS. With no finding in
    # the pool, `cea` below still holds the test cost against nothing, which
    # is indistinguishable from a result once it is copied into fields.
    pool_available = bool(pooled.get("available"))
    pool_reason = ("" if pool_available else
                   _s(pooled.get("unavailable_reason") or pooled.get("reason"),
                      "no pooled model was produced"))
    cea = pooled.get("cea") or {}
    dc = pooled.get("risk_scale_composition") or {}
    adh = pooled.get("adherence") or {}
    prov = pooled.get("provenance") or {}
    psa = pooled.get("psa") or {}
    wgs = pooled.get("wgs_decision") or {}
    markov = voi_result.get("markov") or {}

    wtp = _f(cea.get("wtp") or voi_result.get("wtp_base"), _param_value("wtp_per_qaly"))

    md = _report_metadata(meta_in, voi_result, cea, wtp)
    ref = _reference_case(cea, pool_available, pool_reason, wtp)
    pv = _personal_view(personal_econ)
    findings = _merged_findings(economics_result, voi_result, personal_econ, wtp)
    _count_standardized(pv, findings)
    conditions = _condition_results(pooled)
    td = _testing_decision(frontier_result, voi_result, wgs)
    unc = _uncertainty(voi_result, pooled, psa, pool_available, pool_reason)
    corr = _corrections(dc, adh, cea, pool_available, pool_reason)
    pr = _provenance(prov, pooled)
    sx = _structural_crosscheck(markov)
    adv = _advanced_analyses(voi_result, pooled, economics_result)
    qualified = _qualified_economics(economics_result, voi_result, personal_econ,
                                     substitution_econ, reproductive_econ, unc)
    from econ.qualification.qualified_surface import voi_state as _voi_state

    _hyp_rows = hypothetical_rows_from(economics_result)
    findings = withhold_public_donor_directives(findings)
    _pvals = _projected_values(economics_result, voi_result.get("modeled_total"), findings, read_scan_values)
    adv.cohort_projection = _cohort_with_declined_figures(adv.cohort_projection, _pvals)
    return EconomicsReportPayload(
        hypothetical_rows=_hyp_rows, reproductive_risk_costs=dict(reproductive_risk_costs or {}),
        external_checks=_external_checks(), gene_coverage=dict(gene_coverage or {}),
        projected_values=_pvals,
        model_grades=_model_grades(voi_result.get("modeled_total")),
        metadata=md, person_inputs=dict(voi_result.get("person_inputs") or {}),
        reference_case=ref, personal_view=pv, findings=findings,
        condition_results=conditions, testing_decision=td, uncertainty=unc,
        corrections=corr, provenance=pr, structural_crosscheck=sx, advanced=adv,
        plain_language=dict(pooled.get("plain") or {}),
        methods=list(voi_result.get("methods") or []),
        qualified_economics=qualified,
        modeled_total=dict(voi_result.get("modeled_total") or {}),
        value_of_information=_voi_state(voi_result),
        engine_validation=list(pooled.get("validation") or []),
        research_models=research_models_section(research_econ),
        model_audit=model_audit_section(research_econ),
        gene_detection_values=copy.deepcopy(dict(gene_detection_values or {})),
    )


#: the research result's keys that are the run log's, never the payload's (wall-clock times would make every run differ)
_RUN_LOG_ONLY = ("audits", "timings", "budget_seconds", "elapsed_seconds")
RESEARCH_SECTION_CAVEAT = ("Research models, not clinically supported: each value is shown beside its reason and is never added "
                           "to any total or headline.")


def research_models_section(research_econ: Mapping[str, Any] | None) -> dict[str, Any]:
    """The payload's `research_models`: the research result (copied) without its audits and run-log fields, with its counts, the
    section caveat and `in_any_total` False. {} when the run produced no research result."""
    if not research_econ:
        return {}
    out = {k: copy.deepcopy(v) for k, v in research_econ.items() if k not in _RUN_LOG_ONLY}
    out["caveat"] = RESEARCH_SECTION_CAVEAT
    out["counts"] = {k: len(research_econ.get(k) or ()) for k in ("rows", "not_applicable", "not_computed", "model_notes")}
    out["in_any_total"] = False
    return out


def model_audit_section(research_econ: Mapping[str, Any] | None) -> dict[str, Any]:
    """The payload's `model_audit`: the audit entries, copied. {} when the run produced no research result."""
    if not research_econ:
        return {}
    return {"schema": "model_audit/1", "entries": copy.deepcopy(list(research_econ.get("audits") or ()))}


def _external_checks() -> dict:
    from econ.qualification.validation_record import build
    return build()


def gene_coverage_from(clinical_variants_result) -> dict:
    """The gene-by-gene status the variant watch put on the clinical-variants result, with the genes the engine prices: {} when the
    result carries none (the run did not read ClinVar)."""
    gs = (clinical_variants_result or {}).get("gene_status") or []
    if not gs:
        return {}
    from econ.totals.modeled_total import CARRIER_VALUES
    reads = bool((((clinical_variants_result or {}).get("site_coverage") or {}).get("reads") or {}).get("available"))
    keys = ("gene", "state", "sites_read", "pathogenic_sites", "share_read") + (("sites_read_vcf", "sites_read_bam") if reads else ())
    return {"genes": [{k: g.get(k) for k in keys} for g in gs],
            "priced_decision_genes": sorted({g for cv in CARRIER_VALUES for g in cv.genes}),
            **({"reads_available": True} if reads else {})}


#: Categories whose curated action text is ADVICE TO THE PERSON (a lifestyle or supplement directive), not a clinical decision.
DIRECTIVE_CATEGORIES = frozenset({"Wellness Genetics"})


def withhold_public_donor_directives(findings: list, provenance=None) -> list:
    """V1 PUBLIC POLICY, AT THE SOURCE (final audit, 2026-10-22): no curated lifestyle or supplement directive is made about a public
    donor ("Limit caffeine ... Protect 7-9 h sleep window" printed for GIAB and PGP genomes). For a declared public benchmark or synthetic
    input, such a row keeps its name, category and evidence grade, and its directive is withheld. A personal input is unchanged."""
    if provenance is None:
        try:
            from core.input_provenance import current
            provenance = current()
        except ImportError:
            return findings
    if not getattr(provenance, "publishable", False):
        return findings
    return [dataclasses.replace(f, action_summary="") if f.category in DIRECTIVE_CATEGORIES and f.action_summary else f for f in findings]


# ── serialization ─────────────────────────────────────────────────────────────

def _default(o: Any) -> Any:
    if isinstance(o, Enum):
        return o.value
    if dataclasses.is_dataclass(o) and not isinstance(o, type):
        return dataclasses.asdict(o)
    return str(o)


def payload_to_json(payload: EconomicsReportPayload, *, indent: int = 2) -> str:
    """Serialize the payload. Enums become their string values, so the JSON is
    readable without the schema in hand."""
    return json.dumps(dataclasses.asdict(payload), indent=indent, default=_default)
