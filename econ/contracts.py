# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shapes of the `econ` results that later pipeline stages read: the per-finding economics, the value of
information, and the personal economic sheet.

Layer: L2 economics. Types only: a `TypedDict` is an ordinary `dict` at run time, so these
contracts describe the values without changing them. Every key is optional (`total=False`). Money is US dollars as the
producing module computes it; the modules do not share one price year (`econ/README.md`), so none is claimed here.
`tests/structure/test_contracts_match_runs.py` checks each contract against the shapes recorded from real runs
(`validation/contract_shapes.json`); `CONNECTIONS.md` links each value to its contract. `voi_result` is described at
the top level only; each of its sections is its own dict.
"""
from __future__ import annotations

from typing import Any, TypedDict


class EconomicsResult(TypedDict, total=False):
    """`economics_result`: one economic row per finding, from `econ/totals/health_economics.py::
    analyze_health_economics` (stage 17). Stage 20 rewrites some rows in place (`econ/qualification/
    per_finding_reconcile.py::reconcile`) and sets `per_finding_reconciled`."""
    status: str                        # "success", "no_findings", or "error" (then only `error`, an empty list, the disclaimer)
    error: str                         # the exception text when `status` is "error"
    n_findings: int                    # rows in `findings_with_economics`
    findings_with_economics: list[dict[str, Any]]  # the per-finding rows, highest ROI first, after deduplication
    high_confidence: list[dict[str, Any]]           # the rows whose `confidence` is "high"
    disclaimer: str
    dedup_keyed_on_display_string: list[dict[str, Any]]  # rows deduplicated on a display string, not an identity
    n_dedup_display_fallbacks: int
    n_canonical_identity: int          # rows whose `identity_state` is "canonical"
    identity_contract_note: str
    dedup_note: str
    n_economic_rows: int               # rows counted by the qualification funnel
    result_qualification_counts: dict[str, int]  # rows per result-level qualification state
    qualified_coverage_funnel: dict[str, int]    # findings interpreted, then established per dimension, then qualified
    n_fully_qualified: int             # rows qualified as EVIDENCE_QUALIFIED
    n_partially_supported: int
    n_not_bookable: int                # rows whose result is not bookable
    fully_qualified_coverage: float    # `n_fully_qualified` / `n_economic_rows` (0-1, four decimals)
    coverage_interpretation_rule: str  # why a low coverage figure does not mean a low-risk genome
    warfarin_genotypes: dict[str, Any]  # the called warfarin genotypes, read from the per-gene summary: VKORC1 as AA/GA/GG, CYP2C9 as the diplotypes its activity score fits (E-885)
    pgx_shared_cost_allocation: dict[str, Any]  # PGx only: the one shared reading cost split across pathways
    n_registry_valued: int             # rows valued from the condition registry
    n_curated_valued: int              # rows valued from the curated tables
    n_signal_only: int                 # rows shown without a value
    n_hypothetical: int                # rows valued under a stated hypothetical
    n_pgx_value_withheld: int          # PGx rows whose curated value a published CEA refutes
    pgx_dollars_withheld: int          # the curated outcome value withheld from those rows, in dollars
    pgx_qaly_withheld: float           # the curated QALY gain withheld from those rows
    pgx_value_withheld: list[dict[str, Any]]  # each withheld row: the figures withheld, the evidence tier, the reason
    identity_assertion_coverage: dict[str, Any]  # what share of booked value carries a verified identity assertion
    clinic_dashboard: dict[str, Any]   # the same economics scaled to a clinic population (`scale_to_clinic`)
    payer_impact: dict[str, Any]       # the same economics scaled to a payer population (`scale_to_payer`)
    per_finding_reconciled: int        # rows stage 20 rewrote from the modeled total


class VoiResult(TypedDict, total=False):
    """`voi_result`: the pooled value-of-information analysis, from `econ/voi/value_of_information.py::
    analyze_value_of_information` (stage 18). If none of the findings can be modeled, it is `available` False with `reason`,
    `candidate_information`, `decision_analysis` and `disclaimer` only. Stage 18 then adds `personalized`."""
    available: bool
    reason: str                        # why nothing was modeled, when `available` is False
    requested_seed: int | None         # the seed the caller asked for (None when not asked)
    effective_seed: int                # the seed that initialized the random draws
    candidate_information: list[dict[str, Any]]  # what a measurement not yet taken would be worth
    decision_analysis: dict[str, Any]
    input_type: str                    # the input's kind (chip, VCF ...); `test_cost` is set from it (`test_cost_for`)
    wtp_base: float                    # willingness to pay per QALY, dollars
    wtp_range: tuple[float, float]     # the low and high willingness to pay used in sensitivity (0.5x and 1.5x the threshold)
    discount_rate: float               # annual discount rate (0.03 is 3%)
    test_cost: float                   # the cost of the test, dollars
    n_findings: int                    # findings priced
    nmb_rows: list[dict[str, Any]]     # the priced rows: net monetary benefit per finding
    voi_expost_point: int              # the point estimate of the value of the information held, dollars (discounted)
    voi_expost_undiscounted: int       # the same, undiscounted
    marginal_chip_to_wgs: int          # the part of that value only whole-genome input adds, dollars
    chip_value_point: int              # the part a chip could deliver, dollars
    price: dict[str, Any]              # the price panel
    methods: list[str]                 # the methods text
    disclaimer: str
    psa_available: bool                # False when the probabilistic sensitivity analysis could not run
    voi_expost_mean: int               # PSA: mean of the simulated values, dollars
    voi_ci_low: int                    # PSA: 2.5th percentile, dollars
    voi_ci_high: int                   # PSA: 97.5th percentile, dollars
    prob_cost_effective: float         # PSA: share of draws with a positive total value (0-1)
    var_95: int                        # PSA: value at risk at 95%, dollars
    cvar_95: int                       # PSA: conditional value at risk at 95%, dollars
    ceac: list[dict[str, Any]]         # PSA: the cost-effectiveness acceptability curve
    ce_plane: list[Any]                # PSA: the cost-effectiveness plane points
    tornado: list[dict[str, Any]]      # PSA: one-way sensitivity rows
    health_capital: dict[str, Any]     # the health-capital view (`analyze_health_capital`)
    real_option: dict[str, Any]        # the value of waiting versus testing now (`analyze_real_option`)
    risk_adjusted: dict[str, Any]      # risk-adjusted summaries of the value distribution; `available` False if they failed
    evpi: dict[str, Any]               # expected value of perfect information (`analyze_evpi`)
    utility: dict[str, Any]            # the expected-utility view (`analyze_utility`)
    markov: dict[str, Any]             # the Markov cohort model's results
    budget_impact: dict[str, Any]      # budget impact from the Markov model
    welfare: dict[str, Any]            # the local-versus-centralized welfare comparison (`analyze_welfare_comparison`)
    information_economics: dict[str, Any]  # the insurance and information economics (`analyze_insurance_economics`)
    evppi: dict[str, Any]              # expected value of partial perfect information (`analyze_evppi`)
    behavioral: dict[str, Any]         # the behavioral-economics view (`analyze_behavioral`)
    longevity: dict[str, Any]          # longevity sensitivity
    penetrance_correction: dict[str, Any]  # the penetrance posterior, when computed
    genomic_corrections: dict[str, Any]    # the genetics corrections applied before pricing, summarized
    carrier_panel_prior: dict[str, Any]    # the carrier-panel prior from runs of homozygosity
    modeled_total: dict[str, Any]      # the modeled total and its cited and assumed inputs (`econ/totals/modeled_total.py`)
    pooled_economics: dict[str, Any]   # the pooled reference case
    cascade_value: dict[str, Any]      # value to relatives (family cascade)
    employer_value: dict[str, Any]     # the employer perspective
    degraded_components: list[dict[str, Any]]  # sections that failed: component and error
    unvalued_findings: list[dict[str, Any]]    # findings that reached the analysis but were not valued, with why
    n_unvalued: int
    n_unvalued_intentional: int        # of those, the ones left unvalued on purpose
    unmapped_categories: list[str]     # categories with an unvalued finding and no mapping (an oversight)
    priced_table_empty_reason: str     # why the priced table is empty, when it is
    fully_computed: bool               # True when no section failed and nothing was left unmapped
    person_inputs: dict[str, Any]      # the person's inputs the analysis used
    personalized: dict[str, Any]       # added by stage 18: the cohort result personalized for the report


class PersonalEconomics(TypedDict, total=False):
    """`personal_econ`: the personal 10-year economic sheet, from `econ/totals/health_economics.py::
    analyze_personal_economics` (stage 20)."""
    available: bool                    # True when at least one item was priced
    n_items: int
    horizon_years: float               # the personal horizon in years, read from the registry (10.0)
    items: list[dict[str, Any]]        # the priced items
    not_monetized: list[dict[str, Any]]  # records considered but not priced, with their state
    n_not_monetized: int
    n_records_considered: int
    scope_disclosure: str              # how many of the modeled records the sheet reflects
    adherence_applied: bool            # True when any item's adherence is below 1
    efficacy_net: int                  # net value before the adherence adjustment, dollars
    adherence_drag: int                # value lost to adherence, dollars
    mean_adherence: float | None       # mean adherence across items (0-1); None when there are no items (E-134)
    pooling_applied: bool
    pooled_targets: list[Any]
    n_pooled_targets: int
    total_avoided: int                 # medical costs avoided, dollars
    total_qaly: float                  # QALYs gained
    total_qaly_value: int              # those QALYs at `value_per_qaly`, dollars
    total_intervention: int            # intervention costs, dollars
    total_net: int                     # net monetary benefit, dollars
    net_low: int                       # an illustrative -50% of `total_net`, not a confidence bound
    net_high: int                      # an illustrative +50% of `total_net`, not a confidence bound
    range_basis: str                   # "illustrative_multiplier"
    range_note: str
    gross_benefit: int                 # dollars
    net_cash: int                      # dollars
    downstream_cash_impact: int        # cash impact of downstream management, excluding the test's cost, dollars
    full_program_cash_impact: int      # the same including the test's cost, dollars
    testing_cost: int                  # the cost of the analysis, dollars
    cash_roi: float | None
    value_to_cost_ratio: float | None
    is_cost_saving: bool
    is_cost_saving_downstream_only: bool
    cash_perspective_note: str
    verdict: str
    top_preventable: str | None        # the finding with the largest avoided cost; None with no items
    analysis_cost: int                 # dollars
    roi: float | None
    value_per_analysis_dollar: float | None  # health-economic value per dollar of analysis (the same figure as `roi`)
    value_per_analysis_dollar_label: str
    value_per_analysis_dollar_basis: str
    value_per_qaly: float              # the willingness to pay per QALY used, dollars in the price year (to the cent)
    disclaimer: str


class ResearchRowDict(TypedDict, total=False):
    """One research-model row (`econ/adapters/rows.py::ResearchRow.as_dict`): a value for this genome beside its reason, or why
    there is none. Never in a total or a headline."""
    adapter: str                       # the adapter's key ("pediatric", "lifetime.dpyd_composed_mortality")
    source_module: str                 # the econ module the value comes from
    model_key: str                     # "pediatric:rpe65"
    decision_key: str | None           # the production row this row adds to (it never repeats that row's value)
    label: str
    genes: list[str]
    quantity: str                      # NMB_PERSON, NMB_FULL_COST, NMB, QALY, COST, PROBABILITY, FREQUENCY, COUNT or STATE
    value: float | None
    units: str
    low: float | None                  # the interval, of the kind `interval_kind` names
    high: float | None
    interval_kind: str
    price_year: int | None             # the price year of a dollar quantity (always `params.PRICE_YEAR`)
    perspective: str                   # "person (insurer's cost not netted)", "healthcare payer", ... or ""
    payer_cost: float | None           # beside a person-perspective value: the insurer's cost it leaves out
    nmb_full_cost: float | None        # beside a person-perspective value: the net benefit at full cost
    status: str                        # computed, conditional, held_not_supported, not_applicable, not_computed, describes_model
    caveat: str                        # the model's own reason, shown beside the value
    basis: str
    reason: str                        # why a not-applicable, not-computed or model-note row shows no value
    sources: list[str]
    model_grade: str                   # the model-grade line printed under the value
    model_grade_level: str
    headline_refused: str | None       # `modeled_total.NOT_HEADLINED_REASON` for a row the engine never headlines
    alternative_to: str | None         # a re-pricing of this production decision: economics report only
    main_report: bool                  # shown in the main report's "Other modeled values"
    kind: str                          # "research" or "alternative"
    population: bool                   # a population-level value (never on the main report)
    applicability_scope: str           # for a not-applicable row: "person" (this genome) or "model" (any genome today)
    modules: list[str]                 # the adapter's declared modules
    modules_used: list[str]            # the modules that ran for this row (none for a pre-registered stub)
    details: list[dict[str, Any]]      # further lines (drivers, scenarios, components), each with its figures
    display: dict[str, str]            # the exact text shown for the value, interval and costs
    figures: list[float]               # every number the row prints
    research_caveat: str               # `rows.RESEARCH_CAVEAT`, on every row with a value


class AuditEntryDict(TypedDict, total=False):
    """One model-audit result (`econ/adapters/rows.py::AuditEntry.as_dict`) for the main report's appendix: it describes
    GenomeLens's models, not the person."""
    adapter: str
    source_module: str
    title: str
    summary: str
    figures: list[dict[str, Any]]      # counts, shares and price-year dollar figures, each with its label
    table: dict[str, Any] | None       # columns, rows (text only), caption, collapsible
    status: str                        # computed, not_computed or not_applicable
    scope: str                         # "describes the models" or "...; counts scoped to this run"
    reason: str
    modules: list[str]
    modules_used: list[str]


class ResearchEconomicsResult(TypedDict, total=False):
    """`research_econ_result`: every research-model row and model-audit entry for the run, from `econ/adapters/registry.py::
    run_all` (stage 21). Rendered beside their reasons; read by no total, headline or AI prompt. `timings`, `budget_seconds` and
    `elapsed_seconds` are for the run log and are never published (the payload's `research_models` leaves them out)."""
    schema: str                        # "research_econ/1"
    rows: list[ResearchRowDict]        # rows with a value (computed, conditional or held)
    not_applicable: list[ResearchRowDict]
    not_computed: list[ResearchRowDict]
    model_notes: list[ResearchRowDict]  # rows that describe the model, not this genome
    audits: list[AuditEntryDict]
    modules_used: list[str]            # every econ module that ran for these rows and entries
    timings: dict[str, float]          # seconds per adapter
    budget_seconds: float
    elapsed_seconds: float
