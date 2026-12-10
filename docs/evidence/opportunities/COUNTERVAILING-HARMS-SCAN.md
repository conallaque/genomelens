# Countervailing harms — scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## A correction to the standing premise

The premise carried into this scan was: *`EconomicIdentity` has one
`clinical_outcome_id`, `COMPONENT` shares its parent's credit key, so
there is no structure for an opposing outcome.*

**The first half is confirmed. The second half is wrong, and being
wrong about it strengthens the blocker rather than weakening it.**

Confirmed: `econ/qualification/double_counting.py` (`EconomicIdentity`) — five fields, one
`clinical_outcome_id`. `EconomicIdentity.credit_key` is
`(intervention_id, clinical_outcome_id)`.
`CreditRecord.dedup_key` returns the parent's `cluster_key` with
`component_id` **appended**, and the comment in `CreditRecord` says it
outright: *"Two components of one parent legitimately share the
parent's credit key."* A COMPONENT is a part-of, never an opposite-of.

**But the opposing-outcome structure exists one layer away.**
`econ/research/multi_outcome.py` (`Direction`) defines
`Direction.BENEFIT | HARM | RESOURCE`; it defines `Outcome` with
`cost`, `utility_loss`, `mortality`; `PATHWAYS` registers **six PGx
pathways with named harms**.

> Every single harm row carries `cost=None, utility_loss=None,
> mortality=None, modeled=False`. The only thing `PathwayOutcomes`
> does with them is return a `Completeness` enum that gates
> tier eligibility via `econ/audit/validation_profile.py` (`profile_for`).

**A declarative harm registry that never subtracts a dollar.**

## Every minus sign in the engine is a resource cost

The complete enumeration of subtractions:

| Subtraction | Line | What is subtracted |
|---|---|---|
| `nmb = dqaly * wtp + dcost - interv` | `econ/voi/value_of_information.py` (`_finding_nmb`) | intervention cost |
| `inc_cost = tot_intervention + test_cost - tot_cost_averted` | `econ/methods/engine.py` (`evaluate_pools`) | cost side |
| `w*cost_pv + w*qaly_pv*wtp - dec` | `econ/pathways/reproductive/reproductive_canonical.py` (`ReproductiveRecord.evaluate`) | decision cost |
| `d_cost = b.expected_cost - a.expected_cost` | `econ/research/conditional_pgx_model.py` (`build`) | test cost |

**Four subtractions, four resource terms, zero harms.**

The engine's downward mechanisms — pooling penalty
(`econ/methods/engine.py` (`ConditionPool._combine`)), adherence (`Finding.effective_rrr`, `marginal_cost_fraction`)
(`econ/parameters/params.py` (parameter `marginal_cost_fraction`)) — are **haircuts on a benefit that remains ≥ 0**, not
harms. None can carry a negative.

### The `qaly_loss_*` parameters are inverted

Thirteen `qaly_loss_*` parameters exist (`econ/parameters/params.py` (`_REGISTRY`)) and they reach a reported
total — but they are the **per-case disease burden of the averted
event**. At `econ/methods/engine.py` (`evaluate_pools`) a *larger* `qaly_loss` makes the headline
**bigger**. They are not disutilities of acting.

Same inversion in the reproductive record:
`econ/pathways/reproductive/reproductive_canonical.py` (`CFTR_RECORD`) carries a `qaly_loss`, and in the
reachable path `evaluate()` it enters as `+ w * qaly_pv * wtp`
(`ReproductiveRecord.evaluate`). The `waterfall()` reader is **not
reachable** — its only callers are tests.

### Harm constants that exist and are read by nothing

`econ/parameters/cost_utility_registry.py` (`UTILITIES`) holds genuinely negative EQ-5D
decrements (−0.0409 MI, −0.0524 stroke). `COSTS` holds real harm
costs — GI-bleed admission **$14,272.86**, breast biopsy $325.27,
breast MRI $203.46. Grepped repo-wide, both are read only by
`tests/` and `tools/audit/economics_dossier.py`. Producers call
`ep.value(...)` against `params.py`, and the full `params.py` key dump
contains **zero harm-side keys**.

`VUS` matches **zero files in `econ/`**. The econ layer has no VUS
concept at all.

## Structural non-negativity: YES — but weaker than the blocker claims

There are **three** producers in **two** guarantee classes.

**Class A — non-negative BY CONSTRUCTION (one producer).**
`econ/methods/engine.py` (`evaluate_pools`): `cases_averted = p0 * rrr`, `qaly_gained =
cases_averted * qloss * disc`. Every factor clamped or provably
positive — `p0` via `max(0, min(1, ...))` in `ConditionPool.baseline_risk`; `rrr` inputs
pre-clamped in `Finding.efficacy_rrr` and `Finding.effective_rrr` so `_combine` cannot
return negative **despite having no lower clamp of its own**; `qloss`
positive; `disc` strictly positive.

**Class B — non-negative BY DATA ONLY (two producers).**
`econ/totals/health_economics.py` (`_pgx_findings`) — the line the blocker cites — and
`econ/voi/value_of_information.py` (`_finding_nmb`). **There is no clamp anywhere
in either expression.** Non-negativity holds because every authored
constant in `PGX_ECONOMICS` and `PGX_CEA` happens to be positive. An
authored negative `rrr` would flow straight through to a published
number. Same at `econ/research/conditional_pgx_model.py` (`build`).

The repo has its own name for this at `econ/qualification/double_counting.py` (`RefusalGround`):
**"safety by ordering, not by construction."**

> Blocker 8's phrase *"structurally non-negative"* overstates the
> guarantee **for exactly the producer it cites.**

Plain answer: **yes, the totals are one-sided by construction.** A
benefit term can only ever be ≥ 0, so no harm can offset it *inside*
that term; only a resource cost outside the product pulls a total down.
For two of the three producers that is a property of the current
parameter file, not of the code.

One more: `math.fsum` at `econ/qualification/double_counting.py` (`aggregate_credits`) would sum a negative
`CreditRecord.value` without complaint. **The credit ledger is not what
blocks harms; the producers are** — and the producers compute their own
totals outside that ledger. Two accounting layers, and the asymmetry
lives in the lower one regardless of the ledger's state.

## The harms that should be there, ranked by headline impact

**Tier 1 — attached to pathways that carry live numbers**

**(c) Pharmacogenomic avoidance — the harm of not using first-line.**
First, and not close: PGx is the only class whose values reach a
reported total. `econ/research/multi_outcome.py` (module docstring) states the case itself —
*"Escalating antiplatelet therapy reduces ischemic events and RAISES
bleeding."* Six of six registered pathways carry `Direction.HARM` rows
that are dropped. Clopidogrel excess bleeding has an **in-repo
citation** (TAILOR-PCI HR 1.22, 95% CI 0.60–2.51, `PATHWAYS`,
PMID 32840598). Irinotecan dose-reduction efficacy loss and tacrolimus
nephrotoxicity are *citation not established* — and the repo says so
too. Plus the **drug-cost differential** (`PATHWAYS`), a resource harm
also dropped.

**Tier 2 — can carry value through `econ/methods/engine.py` (`evaluate_pools`), but do not today**

**(b) Enhanced surveillance.** `coi_breast_ovarian` and
`coi_colorectal` are wired at `econ/methods/engine.py` (`COI_KEY_TO_PARAM`), so this class is one
registered `Finding` away from a headline number. The repo has the
*costs* and **none** of the utilities.

**(f) Overdiagnosis of indolent disease.** Ranked here because it is
the single largest structural criticism of any screening CEA, and
`qaly_loss_cancer = 2.5` (`econ/parameters/params.py`) is applied to every averted
"case" with **no indolent fraction**. No overdiagnosis concept exists
anywhere in `econ/`.

**(a) Risk-reducing surgery.** Clinically Tier 1; fourth on headline
impact because nothing in `econ/` prices a risk-reducing mastectomy or
BSO at all. The utility gap is *explicitly registered*:
`econ/parameters/cost_utility_registry.py` (`UTILITY_GAPS`) — `"post_mastectomy": "not found"`.
`UTILITIES` records that only background all-cause mortality is
registered, so operative mortality has no home either.

**Tier 3 — no valued pathway to attach to.** (d) Incidental findings —
`acmg_secondary_findings.py` prices nothing. (e) VUS — last **only**
because the econ layer has no VUS concept to attach a harm to; arguably
the most serious *absence* while being the least headline-moving today.

## The computed asymmetry — clopidogrel

All inputs from this tree. `p_rx = 0.10`, `p_adr = 0.20`, `rrr = 0.50`,
`adr_cost = $30,000`, `qaly_gain = 0.35`
(`econ/totals/health_economics.py`); MACE 0.059 → 0.040 and bleeding
0.016 → 0.019 (`econ/research/multi_outcome.py` (`PATHWAYS`)); `gi_bleed_index_with_mcc =
$14,272.86` (`econ/parameters/cost_utility_registry.py` (`COSTS`)).

**Benefit as reported:** `0.10 × 0.20 × 0.50 × $30,000 = $300.00` per
person tested (`econ/totals/health_economics.py` (`_pgx_findings`)); `0.0035 QALY → $350 @ WTP`
(`_pgx_findings`). Averted MACE per person tested: **0.010**.

**The harm term**, from the same trial the engine's own harm row cites:
bleeds per MACE averted = `0.003 / 0.019 = 0.1579`. Applied to 0.010
averted events → **0.001579 excess bleeds per person tested**.

```
0.001579 × $14,272.86  =  $22.54  per person tested
0.1579 × $14,272.86 / $30,000  =  7.51%
```

**This ratio is invariant to discount rate and to
`marginal_cost_fraction`** — both multiply benefit and harm
identically, so they cancel. It holds on the `econ/voi/value_of_information.py` (`_finding_nmb`) path as well
as the raw `econ/totals/health_economics.py` (`_pgx_findings`) path.

Three caveats that belong in the number, not beside it:

1. **Denominator.** Against `coi_mace = $85,000` (`econ/parameters/params.py`) the
   same harm is 2.65%. $30,000 was used because that is the constant
   that reaches the reported figure. **The repo carries two anchors for
   one event class.**
2. **The engine's `rrr = 0.50` is more optimistic than the trial
   supplying the harm ratio** (TAILOR-PCI is ~32% RRR), so applying
   that trial's harm:benefit ratio to a larger-RRR benefit if anything
   **understates** the harm share.
3. **GI bleed only.** `econ/parameters/cost_utility_registry.py` (`COSTS`) states
   intracranial hemorrhage is not separable — one Medicare DRG covers
   hemorrhage and infarction together. **$22.54 is a lower bound.**

**The QALY side is a refusal, not an omission.**
`econ/parameters/cost_utility_registry.py` (`UTILITY_GAPS`) — `"major_bleed": "not found; anemia is
not a substitute"`. `econ/research/shared_cost_registry.py` (`UNMEASURED_UTILITIES`) — *"NO
SEVERITY-GRADED MAJOR-BLEEDING UTILITY EXISTS."* The nearest is a
generic −0.031 with no severity grading and no episode duration, and
without duration a QALY cannot be formed. Sweeping duration from 1
month to 1 year moves total harm only from 3.67% to 4.85% of gross
benefit — **the cost side dominates, so 7.51% is not rescued by the
missing utility, merely incomplete.**

> **The engine's reported clopidogrel value is at least 7.5% too high
> on the cost side** — before any bleeding disutility, before ICH, and
> before the drug-cost differential.

**Independent check, from the engine's own external reference.**
`econ/parameters/external_cea.py` (`EXTERNAL_CEAS`) records the published VHA evaluation at
`delta_qaly = 0.0027` **with bleeding harm explicitly modeled**
(`EXTERNAL_CEAS` — *"3 bleeds caused against 27 myocardial infarctions and 8
deaths averted"*), against the engine's harm-free **0.0035**
(`econ/totals/health_economics.py` (`_pgx_findings`)). The engine's own external reference is
**23% lower than its internal producer, and it is the one that counts
harms.**

## The structural change: two designs critiqued

### Design A — a `COUNTERVAILING` aggregation role — **reject**

Narrow, touching one enum and `_role_mode_exclusion`
(`econ/qualification/double_counting.py`). But it puts direction in the **wrong
dimension**: `AggregationRole` answers *"what is this record PERMITTED
to do"* (`AggregationRole`) — a permission. Direction is a property of the
*outcome*.

The consequence breaks the one-credit rule concretely: a COUNTERVAILING
record needs its own `clinical_outcome_id` (bleeding ≠ MACE), so it gets
a **different `credit_key`** — at which point it is an independent
record that merely happens to be negative, with nothing tying it to the
benefit it opposes. Delete the benefit row and the harm row survives as
a free-floating negative. Reusing `parent_result_id` would smuggle
COMPONENT semantics into a role that explicitly is not COMPONENT.

Second defect: it cannot represent **two** harms from one intervention.
Two COUNTERVAILING records on one pair collide in
`assert_unique_credit` exactly as two PRIMARYs would.

### Design B — a signed quantity — **reject**

Zero schema change, works mechanically. But `econ/qualification/quantity_contract.py` (`SignConvention`)
defines `SignConvention.BENEFIT_POSITIVE` and `COST_POSITIVE`, and
`sign_conflicts` exists precisely because **the same sign
already means opposite things across constructs in this codebase**.
`NPV_BENEFIT_MINUS_SPEND` (`CONTRACTS`) documents it in capitals:
*"POSITIVE IS A SAVING, the opposite of the incremental-cost
convention."* A negative value in a `COST_POSITIVE` construct is a
*saving*; in a `BENEFIT_POSITIVE` construct it is a *harm* — and the
two are indistinguishable where `fsum` runs.

Note the precision: the rule is *"direction is declared, never inferred
from a numeric sign."* That does **not** forbid negative values — it
forbids sign carrying the meaning. A design can have both a declared
`direction` and a signed magnitude.

### Recommended — `outcome_components[]`

Generalize `clinical_outcome_id` into a list, each component carrying
its own `clinical_outcome_id`, `direction`, `quantity` and
`aggregation_role`. The only design satisfying all four constraints:

- **One credit per consequence survives** — the credit key stays
  `(intervention_id, parent_outcome)`; components are distinguished
  within the parent, the same move `dedup_key` already makes with
  `component_id`. No loosening of `assert_unique_credit`.
- **N harms per intervention** — a list, not a field.
- **Direction is declared**, surviving the `SignConvention` ambiguity.
- **The typed object already exists** — `multi_outcome.Outcome`
  (`AdditivityClass`) already carries `direction`, `cost`, `utility_loss`,
  `mortality`. The narrowest real change is **wiring an existing typed
  object into the credit layer**, not inventing a new one.

### The half that is easy to miss

**The schema change is necessary and NOT sufficient.**
`econ/totals/health_economics.py` (`_pgx_findings`) and `econ/methods/engine.py` (`evaluate_pools`) have **no harm term to
carry** even once a slot exists. Fixing `EconomicIdentity` alone would
produce an engine that *can* represent harms and still reports the same
one-sided numbers. Three producers need a second event class, and
`econ/research/multi_outcome.py` (module docstring) already documents that all ten PGx pathways have
exactly one.

And the binding constraint is not structural at all: it is
**parameters**. `econ/parameters/cost_utility_registry.py` (`UTILITY_GAPS`),
`econ/research/shared_cost_registry.py` (`UNPRICED`) and `econ/parameters/cost_utility_registry.py` (`UTILITIES`)
record, in the repo's own words, that the major-bleeding utility, the
severity-graded bleeding utility, the post-mastectomy utility, and
excess/post-event mortality are all absent **after documented search**.

> A `COUNTERVAILING` slot filled with `None` would move the engine from
> *silently one-sided* to *visibly one-sided* — a real improvement in
> honesty and no improvement at all in the number.
