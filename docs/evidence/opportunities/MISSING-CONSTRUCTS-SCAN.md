# Missing economic constructs — scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## The finding that reframes the rest

`EconomicConstruct` is not this engine's inventory of economic
thinking. It is a **gate with exactly one production doorway**:
`econ/qualification/qualified_surface.py` (`_pgx_identity`) and `_refusal_identity` are the only two sites in
non-test code that construct an `EconomicIdentity`. (Two others exist
and are quarantined by design: `econ/qualification/double_counting.py` (`_legacy_credit_records`), role
`LEGACY_COMPATIBILITY`; and a probe at `econ/audit/portfolio_closure.py` (`_surface_delegates_to_the_ledger`).)

Everything else this engine computes — **EVPI** (`econ/methods/decision.py` (`evpi`)),
**EVPPI** (`evppi`), **population EVPI** (`population_evpi`), **budget impact**
(`econ/methods/markov.py` (`budget_impact`)), **distributional CEA** (`econ/methods/decision.py` (`distributional_cea`),
`econ/methods/frontier.py` (`distributional_cea`)), **the dual perspective** (`econ/methods/engine.py` (`dual_perspective`)),
**real options** (`econ/voi/value_of_information.py` (`analyze_real_option`)), the efficiency
frontier, subgroup analysis, **employer value** (`econ/voi/value_of_information.py` (`analyze_value_of_information`)) —
emits a **bare dict that never acquires a construct**. It is therefore
structurally invisible to `aggregate_credits`
(`econ/qualification/double_counting.py`): not checked for duplicate credit, not
subtotalled, not guarded against being added to anything.
`additive_with` cannot refuse a quantity it never sees.

> The answer to "what value is invisible because there is no structure
> to hold it" is mostly **not** "constructs nobody thought of". It is
> "constructs that are computed, reachable and rendered, but sit
> outside the type system that exists to keep economic quantities
> honest."

## Construct space: defined vs produced

| Construct | Defined | Produced by a reachable producer |
|---|---|---|
| `COST_OFFSET_ONLY` | `econ/qualification/double_counting.py` (`EconomicConstruct`) | YES — `econ/qualification/qualified_surface.py` (`from_pgx_rows`, `from_replacement_testing`) |
| `INCREMENTAL_COST_ONLY` | `EconomicConstruct` | YES — `from_pooled_economics`, `from_prevent` |
| `NET_MONETARY_BENEFIT_QALY_BASED` | `EconomicConstruct` | YES — `from_pooled_economics`, `from_prevent` |
| `NET_MONETARY_BENEFIT_LIFE_YEAR_BASED` | `EconomicConstruct` | **NO — defined, never produced** |
| `COST_CONSEQUENCE_UNCOMBINED` | `EconomicConstruct` | YES — `from_reproductive` |
| `VALUE_OF_INFORMATION_EX_POST` | `EconomicConstruct` | **INSTANTIATED BUT NEVER VALUED** — `from_voi` builds it via `_refusal_identity` with `value=None` |
| `HEALTH_QUANTITY_NOT_MONETISED` | `EconomicConstruct` | YES — `from_pooled_economics`, `from_prevent` |
| `NET_CASH_FLOW_NO_HEALTH_TERM` | `EconomicConstruct` | YES — `from_pgx_rows` |

**The life-year row is a deliberate refusal, not an oversight.** Life
years exist as quantities but are typed `HEALTH_QUANTITY_NOT_MONETISED`,
and `econ/research/reproductive_state.py` (`_life_year_refusal`) refuses a life-year figure by name
because its evidence tier is `MISSING`. Producing it would create a
systematically larger NMB with no quality weighting. Leave it unproduced.

**The VOI row is the load-bearing one.** The only VOI record that
enters the aggregation authority is a *refusal carrying no number*,
while the actual VOI figures live in the payload with no construct.

## Perspective: implemented, then defeated four ways

**The Second Panel dual reference case is genuinely implemented.**
`econ/methods/engine.py` (`dual_perspective`) reports healthcare-sector and societal side by
side with an explicit impact inventory (`impact_inventory`), productivity from
`econ/parameters/params.py` (parameter `productivity_annual`), caregiving from parameters `caregiving_hours_annual_dementia` and `caregiver_replacement_wage`, and
`tests/unit/test_econ_engine.py` (`test_healthcare_perspective_excludes_productivity`) enforces that the healthcare arm
excludes productivity. Better than assumed.

But there are **four incompatible spellings of the perspective
dimension** — `econ/research/shared_cost_registry.py` (`Perspective`), `econ/lifetime/outputs.py` (`Perspective`),
`econ/lifetime/brca1/decision_problem.py` (`Perspective`), and a bare `str` on `Money`
at `econ/pathways/pathway.py` — and **`EconomicIdentity` has no perspective field
at all** (`econ/qualification/double_counting.py` (`EconomicIdentity`)).

> A healthcare-sector NMB and a societal NMB have the same construct,
> the same credit key, the same cluster key. And `econ/methods/engine.py` (`dual_perspective`)
> computes the societal figure as `healthcare_cost_averted +
> societal_extra` — **the societal number contains the healthcare
> number.** They are nested, not disjoint: the most plausible-looking
> double-count available.

**The societal arm is societal-minus-patient.** Zero hits across
`econ/ core/ report/ risk/` for patient out-of-pocket, cost-sharing,
copay, coinsurance, deductible, patient time, or transportation.

### `MARGINAL_COST_FRACTION` exists three times; one copy has an interval

Intent and direction are correct — it scales averted cost by 0.60
because averting a case frees marginal, not average, cost
(`econ/voi/value_of_information.py` (`MARGINAL_COST_FRACTION`), cited to Drummond 2015), and it only ever reduces
claimed savings. But:

- `econ/parameters/params.py` (parameter `marginal_cost_fraction`) — registry entry, `beta, low=0.40, high=0.80`.
  Sampled by `run_psa` and swept by `tornado`.
- `econ/voi/value_of_information.py` (`MARGINAL_COST_FRACTION`) — module-level constant `0.60`, used in `_finding_nmb`.
  **A module constant is not reachable by `ep.overridden`**, so this
  copy is fixed at 0.60 through every PSA iteration and every tornado
  sweep.
- `econ/totals/health_economics.py` (`_PREDIAB_PROGRESSION_10YR`) — imports it with a hardcoded `0.60`
  fallback.

On the VOI parametric path a parameter that moves every cash figure by
roughly ±33% across its own documented range never appears in any
interval. `tests/unit/test_cost_honesty.py` (`test_lowering_marginal_fraction_lowers_averted_cost`) monkeypatches it,
which tests responsiveness, not propagation.

**Stale prose:** `report/reconcile.py` (module docstring) states "the
pharmacogenomics branch does not" apply the fraction. `econ/voi/value_of_information.py` (`_finding_nmb`)
applies it, and `tests/unit/test_discounting_consistency.py` (`test_the_pgx_branch_applies_the_marginal_cost_fraction`) guards
it. The prose describes a pre-fix state.

## The seven assessments

**(a) Ex-ante VOI — PRESENT but UNTYPED, and deliberately refused for a
named subset.** EVPI/EVPPI/population EVPI are computed and reachable
(`econ/methods/decision.py` (`evpi`) ← `econ/voi/value_of_information.py` (`analyze_value_of_information`) ← `analyze.py`), and
`wgs_marginal_value` (`econ/voi/value_of_information.py` (`analyze_value_of_information`)) answers "is sequencing worth
buying" prospectively. The distinction is even **named** — in the wrong
layer: `AnalysisBasis` (`report/payload.py`) has
`OBSERVED_FINDINGS` and `PROSPECTIVE_EXPECTED_YIELD` with the docstring
*"Never mix these in one figure"* — but it is a display-layer field with
**no arithmetic guard**, and `EconomicConstruct` has only the ex-post
member. The rule is a docstring in one module and a type in another,
and the two are not connected. Genuine refusal machinery exists for a
subset (`econ/audit/monetization.py` (`audit`), `econ/research/exposure_reconstruction.py` (`audit`))
and should be preserved.

**(b) Option value — two constructs, two answers. Do not merge.**
Option to *defer purchase* is PRESENT (`econ/voi/value_of_information.py` (`analyze_real_option`), untyped
dict). *Re-interpretation yield* is DELIBERATELY REFUSED —
`MechanismStatus.OPTION_VALUE_UNMODELED` (`econ/qualification/value_mechanism.py`),
with `is_zero_estimate` returning `False` so absent is correctly not
zero. Endorse the refusal.

**(c) Disutility of uncertainty — ABSENT, and the neighboring gap is
worse.** A grep of `econ/` for
`false_positive|overdiagnos|overtreat|biopsy|harm` returns **nothing**.
The only `complication_cost` is a *disease* complication being averted.
So surveillance benefit is booked without surveillance harm: no
false-positive workup, no overdiagnosis, no biopsy complication, no
risk-reducing-surgery morbidity. Against "benefits may not be counted
without corresponding harms" this **outranks VUS anxiety**, and unlike
VUS anxiety it has a real sourceable literature.

**(d) Personal utility / non-health value — ABSENT.** Real literature,
genuinely contested, no agreed QALY mapping.

**(e) Equity and transportability — machinery present, economic
counterpart absent.** Two DCEA implementations (`econ/methods/decision.py` (`distributional_cea`),
`econ/methods/frontier.py` (`distributional_cea`)), and `econ/methods/frontier.py` (`distributional_cea`) reports the honest
headline that the PRS-portability benefit gap dwarfs any equity weight.
Three problems: the cohort is **invented** (`_EUR_QALY = 0.120` at
`econ/methods/frontier.py` (`distributional_cea`) is an unsourced constant labeled "Illustrative";
`baseline_health` hardcoded in `distributional_cea`); it runs on a synthetic
five-group default, not this genome; and **`r2_retained_fraction` has
no economic counterpart on the live path** — `prs_portability`
(`risk/genomic_statistics.py`) has one non-test caller and surfaces
only in `report/pages/economics/voi.py` (`build_voi_html`), a *display* path. The ancestry
penalty reaches prose and a synthetic demo, not the person's NMB.

**(f) Budget impact — present, single implementation, invoked twice
with different inputs.** `econ/methods/markov.py` (`budget_impact`) is ISPOR-convention, and
`econ/methods/decision.py` (`budget_impact`) explicitly delegates to it, its docstring
recording why a duplicate was removed: *"Two budget-impact analyses in
one report would give a payer two answers to one question."* That
deduplication is defeated one level up: `econ/voi/value_of_information.py` (`analyze_value_of_information`) calls it with no
arguments (default test cost) while `econ/methods/decision.py` (`analyze_decision_layer`) calls it with
`per_person_cost=test_cost + intervention_cost`. **Two BIA figures on
different per-person costs survive into one result object.** And BIA
carries no construct, so nothing prevents its net cash figure being read
alongside an NMB.

**(g) Time horizon and discounting — the reported path cannot express a
lifetime model; a lifetime model exists and is not wired in.** Reported
path: `horizon_years_personal = 10.0` (`econ/parameters/params.py`, tier
`assumption`) and a **single midpoint discount scalar** — `disc = 1.0 /
(1.0 + rate) ** (horizon / 2.0)` (`econ/methods/engine.py`). Every averted event
is placed at year 5. Partial supersession exists (`econ/methods/engine.py` (`MarkovResult`)
state-transition to age 100 for the top three conditions; `markov.py`).
But `econ/lifetime/` — cycle correction, identified life tables with
SHA-256 provenance (`econ/lifetime/outputs.py` (`Provenance`)), a BRCA1 decision problem with a
`MortalityStructure` enum forbidding the combination of
incidence-mediated and direct-HR routes (`econ/lifetime/brca1/decision_problem.py` (`MortalityStructure`))
— is imported **only from `tools/` and `tests/`**. Neither `pipeline.py`
nor `analyze.py` imports it. A parallel, better-built, unwired subsystem.

## Ranked additions

### READY

**R1. `VALUE_OF_INFORMATION_EX_ANTE` — new construct member.** The
quantity exists, is reachable, and already carries Monte-Carlo
dispersion. It cannot be folded into the ex-post member: that answers
"what was the testing decision worth given what was found", this
answers "what is it worth before we look" — mapping them together lets a
population-prior expectation and a this-genome realization land in one
`fsum`. Nor `NET_MONETARY_BENEFIT_QALY_BASED`: EVPI is bounded by the
loss from decision error, not by the health gain. `credit_key`:
`("intervention:sequencing_vs_no_testing",
"outcome:management_decision_correctness")`. **Why not summable:** EVPI
is the value of *removing* uncertainty, NMB the value of *acting under*
it; for anyone whose management would not change, EVPI is zero and NMB
is not — adding them books the same averted event twice for every
non-flipping decision.

**R2. `perspective` as a sixth field on `EconomicIdentity`.** Not a
construct — a missing *dimension*. One canonical enum replacing the
four. Test: two records identical but for perspective must **not** raise
in `assert_unique_credit` (they are legitimately different quantities)
*and* must land in separate subtotals; a subtotal mixing perspectives
must raise, as `MixedUnitSubtotal` (`econ/qualification/double_counting.py`) does for
units.

**R3. `BUDGET_IMPACT_NET_CASH` — new member, after fixing the double
invocation.** Not `NET_CASH_FLOW_NO_HEALTH_TERM`: that is per-person
lifetime net cash with a benefit inside it; BIA is population-level,
undiscounted, short-horizon, and answers a different question.
Prerequisite, not optional: reconcile `econ/voi/value_of_information.py` (`analyze_value_of_information`) with
`econ/methods/decision.py` (`analyze_decision_layer`).

### NEEDS_PARAMETER_WORK

**N1. Screening and intervention harms** — structurally the highest-value
gap given the house rule. Sourceable, but no number exists in the repo
today. **N2. Patient out-of-pocket and patient time** — note the
interaction with R2: OOP is a *transfer* from the payer perspective and
a *cost* from the patient one, so it must not be added to the
healthcare-sector arm. **N3. DCEA on the person's own results** —
machinery sound, inputs invented. **N4. Ancestry transportability as an
economic quantity** — and the right expression is a *wider interval*,
not a *smaller point*; converting an ancestry penalty into a
deterministic discount would be exactly the forbidden move. **N5. Wire
`econ/lifetime/` in, or state in the report that the horizon is ten
years and the lifetime model is not what produced the headline.**

### NOT_SUPPORTABLE

**X1. Personal utility / non-health value** — no agreed elicitation, no
QALY mapping, estimates varying by an order of magnitude; adding it
would convert missing evidence into a number *and* add benefit with no
harm. **X2. Disutility of uncertainty** — same, plus the published
anxiety effects are mostly transient on instruments that do not map to
utilities. **Build N1 first: same ethical concern, far better
evidence.** **X3. Re-interpretation option value** — already refused
with a stated reason; endorse it.

## Not established

- Whether `report/reconcile.py` (module docstring) being stale is known.
- Whether `econ/lifetime/` is unwired deliberately or by omission.
- Whether `frontier.distributional_cea` reaches the rendered report.
- None of this was verified by execution; all read from source.
