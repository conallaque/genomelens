# Payer, perspective and reimbursement — scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## Premise corrected

The brief said the engine "has no notion of who pays." That is ~80%
right, and the 20% changes the recommendation. **Two payer-grade
registries already exist:**

- `econ/cost_utility_registry.py` — a `MonetaryKind` enum
  (`SUBMITTED_CHARGE` / `ALLOWED_AMOUNT` / `PROGRAM_PAYMENT` /
  `ESTIMATED_COST`) in `MonetaryKind`, `PlaceOfService`,
  `CostWindow`, DRG and CPT codes, Medicare FFS Part A/B
  sourcing in `_CMS_INPT`.
- `econ/shared_cost_registry.py` — a `Perspective` enum
  whose `may_pool_with` returns an empty tuple (*"Nothing pools with
  anything"*), CMS Clinical Lab Fee Schedule rows with CPT 81220–81223
  in `COSTS`, a `rebase()` deflator, and an `UNPRICED`
  dict that refuses to zero out genetic counseling.

**Neither reaches the headline.** `shared_cost_registry` is imported
only by its own test — and is **absent from `MILESTONE_MODULES`**
(`tests/unit/test_no_unwired_econ_modules.py` (`MILESTONE_MODULES`)), so the repo's own
anti-dead-code guard does not cover the one module that solves this
problem. `cost_utility_registry` reaches only
`tools/audit/economics_dossier.py`.

**So the top recommendations are wiring, not construction.**

## The headline sums three different payers' money

`econ/voi/value_of_information.py` (`_finding_nmb`) — `nmb = dqaly * wtp + dcost - interv`

| Term | Whose money | Evidence |
|---|---|---|
| `dqaly * wtp` | **Societal decision threshold** — $100k/QALY, Neumann NEJM 2014 | `econ/voi/value_of_information.py` (`WTP`) |
| `dcost` | **Health-system direct medical cost** — average COI × 0.60 | `econ/voi/value_of_information.py` (`_finding_nmb`, `MARGINAL_COST_FRACTION`); anchors `econ/parameters/params.py` (`_REGISTRY`) |
| `interv` | **Patient self-pay / retail cash price** | `econ/voi/value_of_information.py` (`_finding_nmb`); `econ/parameters/params.py` (parameter `intervention_cost_standard`) (*"US self-pay office-visit prices"*), parameter `intervention_cost_pgx` (*"US generic drug cash prices (GoodRx)"*) |
| `test_cost` | **Consumer DTC list price** | `econ/voi/value_of_information.py` (`test_cost_for`); `econ/parameters/params.py` (parameters `cost_wgs`, `cost_chip`) |

On `TEST_COST` specifically: `{"chip": 100.0, "wgs": 300.0}` is
unambiguously a **consumer** price, and the engine says so — but only in
the registry, not at the point of use. `econ/parameters/params.py` (parameter `cost_wgs`): *"Consumer
30x whole-genome sequencing **promotional** price; market price, not a
costed estimate of production."* **No payer pays either figure.** There
is no CPT/PLA code and no allowed amount anywhere near this constant.

### The failure is a misdeclaration, not a mismatch

The report tells the reader, at `econ/audit/report_checks.py` (`model_framework`) and
`econ/methods/engine.py` (`cheers_checklist`), that the perspective is **"Healthcare
sector (reference case)"**, and the impact inventory at
`econ/methods/engine.py` (`impact_inventory`) lists test and intervention cost as *"included"*.

A healthcare-sector reference case requires `PROGRAM_PAYMENT` or
`ALLOWED_AMOUNT`. The engine feeds it DTC list prices and GoodRx cash
prices.

> These are not too high or too low — they are a **different
> `MonetaryKind`**, and this repo's own registry exists to forbid
> exactly that substitution: `econ/parameters/cost_utility_registry.py` (`MonetaryKind`) (*"These
> differ by about 12x"*) and its module docstring (the kidney-transplant example:
> $336,427 submitted charge vs $26,489 Medicare payment on the same
> admission).

**The repo applies this discipline outward and never inward.**
`econ/parameters/external_cea.py` (`EXTERNAL_CEAS`) refuses to report a genotype-guided TCA
figure without naming its perspective, because *"+581 from the
healthcare perspective against −1,644 from the societal one…
Reporting one without naming it would let a perspective choice
masquerade as a finding."* `econ/pathways/pgx/usual_care_comparator.py` (`COMPARATOR_ARMS`)
refuses a Dutch figure at an unstated price year. **The engine will not
import a foreign number whose perspective is unstated, and its own
numerator mixes three.**

There is no perspective switch. `econ/totals/health_economics.py` (`cash_perspectives`) switches **scope** (whether test cost is inside the
boundary), not **whose costs** (`cash_perspectives`). `econ/pathways/pathway.py` (`Money`) declares
`perspective: str = "healthcare_sector"` as a dataclass default that
nothing validates against the provenance of the amount it wraps.

## Coverage: zero representation, one correct exception

Grep for `prior_auth`, `prior authoriz`, `reimburse`, `formulary`,
`copay`, `coinsurance`, `deductible`, `out_of_pocket` across all `*.py`
returns **zero substantive hits**. "Coverage" in this codebase means
*assay* coverage (`core/assay.py` (`_NOT_COVERED`)) or *model* coverage
(`econ/audit/coverage_ledger.py` (`STAGES`)). **There is no field in which a
coverage determination could be recorded.**

**The one genuine exception is handled correctly.**
`econ/research/shared_cost_registry.py` (`UNPRICED`) and
`econ/pathways/open_pathway_adjudication.py` (`ADJUDICATIONS`) record that CPT 96040 has no row
in the CY2026 fee schedule and that 99401–99404 carry *status N,
non-covered*, and use that **to refuse to price** — listing genetic
counseling as `UNPRICED` rather than zero. That is the shape the rest
should take.

Four pathways whose modeled benefit is contingent on access the model
assumes:

1. **Genetic counseling** — priced at `econ/parameters/params.py` (parameter `cost_genetic_counseling`) ($400,
   self-pay) while `econ/research/shared_cost_registry.py` (`UNPRICED`) simultaneously
   records that **no Medicare payment amount exists** for the
   counseling codes. The clearest internal contradiction on this axis.
2. **Diabetes Prevention Program** — `econ/parameters/params.py` (parameter `cost_dpp_program`), $3,000.
3. **Partner carrier screening** — `econ/parameters/params.py` (parameter `cost_partner_carrier_panel`) ($300 self-pay)
   vs `econ/research/shared_cost_registry.py` (`COSTS`) (CPT 81220, **$556.60**, CMS
   CLFS CY2026, `MEDICARE_ADMINISTERED_RATE`). **Two prices for one
   event, ~1.9× apart, and the headline reads the self-pay one.**
4. **Confirmatory testing** — `econ/parameters/params.py` (parameter `intervention_cost_predicted_variant`), $800, tier
   `assumption`, note says *"No standard pathway exists."*

**"Realisable vs theoretical benefit" — NEEDS_PARAMETER_WORK, not
READY.** The structural argument is good: `adherence_pharmacological`
(`econ/parameters/params.py` (parameter `adherence_pharmacological`)) is WHO 2003 *persistence* and scales both effect
and ongoing cost; coverage denial gates *initiation* and **shifts** cost
to the patient rather than removing it. But WHO's 50% does not separate
cost-driven discontinuation from forgetfulness or side effects, so
`P(covered) × adherence` compounds two haircuts **whose overlap is not
recoverable from the cited source**. Writing that product would convert
missing evidence into a number.

## Population-scale outputs already shipping in a single-person report

| Output | Verdict |
|---|---|
| `budget_impact()` (`econ/methods/markov.py`, called with **zero arguments** at `econ/voi/value_of_information.py` (`analyze_value_of_information`), rendered at `report/pages/economics/voi.py` (`build_voi_html`)) | **REJECT — its presence is the defect** |
| `scale_to_payer()` (`econ/totals/health_economics.py`) | KEEP — the scope note saves it, barely |
| `employer_value` (`econ/voi/value_of_information.py` (`analyze_value_of_information`)) | KEEP as framing; REJECT any claim it is an employer estimate |
| `population_evpi()` (`econ/methods/decision.py`) | KEEP — closest to defensible |

**`budget_impact()` is the sharp one.** Called with no arguments, a
personal genome report publishes a 5-year budget impact for a
**1,000,000-member plan** at `eligible_fraction=0.08`,
`actionable_fraction=0.20`, `annual_offset_per_actionable=900.0`. Every
one is a bare default literal **outside the `_p()` registry**, so
`econ/parameters/params.py` (`assumption_burden()`) cannot see any of them — **the
report's own "% of the model that rests on judgment" figure excludes
the entire BIA.** The output is arithmetically independent of the genome
it is attached to: run it on anyone and the PMPM is identical. The
module is methodologically sound in isolation, which makes shipping it
unparameterised worse, not better.

**The repo already knows how to do this correctly.**
`econ/audit/cohort_contract.py` (module docstring) enforces the rule **at construction** —
a `CohortAggregate` carries `aggregation_basis`, `beneficiary_scope`,
`realization_state`, `cohort_size`, and `__post_init__` rejects
combinations that are not meaningful, so *"there is no object for a
renderer to print."* One module refuses to be built wrong; the other
defaults to it.

**Genuinely a different product:** population screening program
design, risk-pool and adverse-selection pricing, employer benefit
design, plan-level BIA.
`econ/voi/value_of_information.py` (`analyze_insurance_economics`) already handles the
adverse-selection/GINA material correctly — qualitatively, with no
number attached — and that is the right treatment, not a gap.

## What an HTA reviewer would reject, ranked

**Not charged, because the engine gets them right:** half-cycle
correction **is** implemented (`econ/voi/value_of_information.py` (`_annuity_pv`), trapezoidal with the
terminal half-weight explicitly added after being found missing;
`econ/methods/markov.py` (`run_markov`); Simpson's 1/3 at `econ/methods/engine.py` (`run_markov`)); rate→probability is
`1 − exp(−rΔt)` (`econ/methods/markov.py` (`_gompertz_mortality`)); the PSA-pinning bug is historical,
fixed and guarded; discounting is 3% on both costs and QALYs with
0/3/5% sensitivity.

1. **Declared perspective contradicted by its own inputs.** A reviewer
   stops here: the reference case as declared does not exist anywhere in
   the model.
2. **Lifetime penetrance priced against a horizon model — in one arm
   only, after the repo diagnosed and fixed it in the other.**
   `econ/methods/penetrance_horizon.py` (module docstring) states the defect verbatim, and
   `to_horizon` is wired into `econ/totals/health_economics.py` (`_clinical_variant_findings`). Grep for it in
   `value_of_information.py` returns **nothing** — `p_event` there is
   raw `_gene_penetrance()` multiplied by lifetime COI.
3. **No price-year normalization on the headline.** 2026 retail prices
   added to COI anchors dated 2005–2024. Disclosed
   (`econ/methods/engine.py` (`cheers_checklist`)), tooled (`econ/research/shared_cost_registry.py` (`UNMEASURED_UTILITIES`),
   BLS series in `INDEX_VALUES`), **unwired**.
4. **Two cost registries, one event, and the headline reads the weaker
   one.** See partner screening above.
5. **`test_cost` enters the PSA as a fixed scalar** — `econ/voi/value_of_information.py` (`_psa`)
   subtracts a constant inside every draw, while `econ/parameters/params.py` (parameter `cost_wgs`)
   declares `low=200.0, high=999.0`. **The largest and most certain cash
   outlay is the one parameter the interval does not cover.**
6. **The VOI tornado swings only λ and the discount rate**
   (`econ/voi/value_of_information.py` (`_tornado`)), while the docstring promises a tornado over
   "uncertain parameters." Penetrance, RRR, COI, marginal-cost fraction
   and intervention cost never appear. The pooled arm's registry-backed
   tornado is better; the headline ships the weaker.
7. **Budget impact published from unregistered literals.**
8. **Uncertainty declared as partly illustrative** —
   `econ/audit/report_checks.py` (`model_framework`): *"Illustrative ±50% band; PSA where
   registered."*
9. **`MARGINAL_COST_FRACTION = 0.60` is a bare module constant**
   (`econ/voi/value_of_information.py` (`MARGINAL_COST_FRACTION`)) — no tier, no distribution, never varies in the PSA,
   and it multiplies the entire cost-offset side of every finding.

## Ranked additions

**READY (wiring, no new evidence):** R1 — stop declaring a perspective
the inputs cannot support: either re-declare it honestly as *"mixed:
societal threshold, health-system offsets, patient self-pay outlays"*
or re-source the intervention side to `PROGRAM_PAYMENT` rows. **Highest
value, costs nothing.** R2 — add a `MonetaryKind` field to `Param` and
refuse to sum across kinds; the taxonomy exists, and the enforcement
pattern exists at `econ/research/shared_cost_registry.py` (`Perspective.may_pool_with`) and
`econ/qualification/quantity_contract.py` (`AdditivityClass`). R3 — wire `shared_cost_registry` into
`MILESTONE_MODULES` or delete it. R4 — apply
`penetrance_horizon.to_horizon` in the VOI arm, or say loudly that the
VOI arm is a lifetime model. R5 — route `test_cost` through its
registered distribution. R6 — add an `UNPRICED`-style refusal for
`intervention_cost_standard`, whose own `scope_note` already admits the
CMS link *"names no CPT code and no amount, so nobody can check $500
against it."*

**NEEDS_PARAMETER_WORK:** N1 coverage field on `CostItem`, populated
only where a determination is retrievable — **do not populate by
inference from "it's a common test."** N2 realisable-vs-theoretical.
N3 price-year normalization (several parameters may not be deflatable
at all under the module's own rule at ). N4 register
`MARGINAL_COST_FRACTION` with a distribution — requires deciding
whether its stated 0.50–0.70 range is a defensible interval or a
rhetorical one, and the comment itself says *"a DOCUMENTED ASSUMPTION,
not a fitted value."*

**NOT_SUPPORTABLE:** X1 plan-level BIA / risk pools / employer benefit
design — different product; the current `budget_impact()` output should
be removed from the personal report or gated behind an explicit
population mode. X2 **any** coverage probability, prior-auth approval
rate or out-of-pocket estimate — *"absent is not zero, but absent is
also not 0.7."* X3 genetic-discrimination valuation — already correctly
non-numeric.

## Not established

Whether the mixed-perspective VOI headline (`report/pages/economics/voi.py` (`build_voi_html`)) and
the framework declaration (`report/econ_report.py` (`_page_back_matter`)) land in the same
rendered artifact — both reachable from `pipeline.py`, but no single
build was traced, and item 1's severity depends on it. And whether any
coverage determination exists for DTC WGS or the priced interventions —
no evidence either way in this repo, and the scan did not go outside it.
