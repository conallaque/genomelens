# METHODS-AUDIT — GenomeLens health-economics engine

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Auditor role:** HEOR methodologist. Read-only on code — no `.py` was modified.
**Date:** 2026-09-16
**Scope:** `econ/value_of_information.py`, `econ/decision.py`, `econ/engine.py`,
`econ/params.py`, `econ/producer_attribution.py`, `econ/double_counting.py`,
`econ/psa.py`, `econ/markov.py`, `econ/cascade_value.py`, `econ/value_ledger.py`.

Findings are separated into **definitely wrong** / **defensible but undocumented** /
**matter of taste**, plus an explicit **passes** section. Nothing is promoted across
categories for rhetorical effect: a defensible-but-undocumented item is a *reporting*
defect, and calling it an error makes the genuinely wrong items cheaper to dismiss.

Every numeric magnitude quoted in §3 was **recomputed** by replicating the relevant
arithmetic from the transcribed constants in a standalone script, not estimated. One
first-pass figure (the reproductive entry's share of `voi_exante_point`) was wrong by
a factor of two on mental arithmetic and is corrected in §3.4 to the computed value.

---

## 0. Evidence log

Every claim below rests on a line that was read, not inferred.

| # | Site | What is there |
|---|---|---|
| E1 | `value_of_information.py:1287` | `nmb = dqaly * wtp + dcost - interv` |
| E2 | `value_of_information.py:44` | `WTP = {"low": 50_000, "base": 100_000, "high": 150_000}` — comment "Neumann NEJM 2014" |
| E3 | `value_of_information.py:1281` | `dcost = p * rrr * coi * MARGINAL_COST_FRACTION * disc` (COI arm) |
| E4 | `value_of_information.py:1271` | `dcost = exp_events * adr_cost * MARGINAL_COST_FRACTION * disc` (PGx arm) |
| E5 | `value_of_information.py:1273` / `:1283` | `interv = f.get("intervention", 100.0) * p_rx` / `interv = f.get("intervention", 500.0)` |
| E6 | `value_of_information.py:47` | `TEST_COST = {"chip": 100.0, "wgs": 300.0}` — "consumer chip vs WGS promo" |
| E7 | `value_of_information.py:145-153` | `MARKET_PRICE_ITEMS`, `CONSOLIDATED_PRICE` — "what these tests cost to *buy* — PRICE, not value" |
| E8 | `params.py:790` | `intervention_cost_standard` = 500.0, tier `assumption`, "US **self-pay** office-visit prices" |
| E9 | `params.py:823` | `intervention_cost_pgx` = 100.0, tier `derived`, "US generic drug **cash prices (GoodRx)**, retail observation" |
| E10 | `params.py:803` | `intervention_cost_monogenic` = 1500.0, retiered `derived`→`assumption` because ACMG SF v3.2 "is a gene list and contains no costs" |
| E11 | `params.py:184` | `wtp_per_qaly` = 100_000, **`dist="fixed"`**, low 50k / high 150k |
| E12 | `params.py:195` | `discount_rate` = 0.03, `dist="fixed"`, Second Panel (PMID:27623463) |
| E13 | `params.py:204` | `marginal_cost_fraction` = 0.60, `dist="beta"`, 0.40–0.80, Drummond 4th ed ch.7 |
| E14 | `value_of_information.py:94` | `MARGINAL_COST_FRACTION = 0.60` — a **second, non-registry copy**, not sampled |
| E15 | `params.py:334-337` | `coi_alzheimer`: "Lifetime **formal care** cost … **excluding** the substantially larger unpaid-caregiving component, which is carried separately in the societal perspective" |
| E16 | `params.py:723-726` | `coi_parkinsons`: "Excludes the indirect and non-medical burden … which **does not belong in a healthcare-sector perspective**" |
| E17 | `params.py:355-357` | `coi_substance_use`: "**only the healthcare share is taken here**" |
| E18 | `params.py:316-319` | `coi_mace`: "national aggregate CVD costs divided across event counts" — **does not say which aggregate** |
| E19 | `params.py:344-347` | `coi_depression`: "Per-person share of the US MDD burden" — **does not say direct-medical share** |
| E20 | `params.py:1007-1013` | `coi_celiac`: includes "the documented **gluten-free food premium**" (patient out-of-pocket) |
| E21 | `params.py:415-422` | `coi_pathogenic_generic` = 100_000, **tier `derived`**, citation ACMG SF v3.2 (PMID:37347242) |
| E22 | `value_of_information.py:13` | docstring: COI is "lifetime **direct + indirect**, sourced" |
| E23 | `value_of_information.py:80-91` | `MARGINAL_COST_FRACTION` note: COI figures "contain … long-term care, **lost productivity**" |
| E24 | `engine.py:1051-1101` | `dual_perspective()` — healthcare-sector + societal side by side, societal additions **itemized** |
| E25 | `engine.py:1104-1136` | `impact_inventory()` — Second Panel counted/not-counted table, 8 rows |
| E26 | `engine.py:1130-1132` | inventory row: "Reproductive decisions … **not counted** / not counted / **Deliberately never monetized**" |
| E27 | `engine.py:1144-1168` | `cheers_checklist` default perspective "**Healthcare sector (reference case)**, societal reported alongside"; outcomes "QALYs and **healthcare-sector** costs" |
| E28 | `engine.py:622` | per-condition `"inmb": qaly_gained * wtp + cost_averted - intervention` |
| E29 | `engine.py:630-633` | `inc_cost = tot_intervention + test_cost - tot_cost_averted` → `CEAResult(...)` |
| E30 | `engine.py:583` | `disc = 1.0 / (1.0 + rate) ** (horizon / 2.0)` — midpoint factor |
| E31 | `value_of_information.py:164-190` | `_annuity_pv` — trapezoidal `0.5 + Σ_{1..n} v^t − 0.5·v^n` |
| E32 | `value_of_information.py:1246-1248` | `disc = _annuity_pv(h,rate)/max(1e-9,h) if f.get("horizon") else **1.0**` |
| E33 | `value_of_information.py:2242` | `_exante` catalog entry `("PGx actionable flag", 0.90, {"kind":"pgx","pgx_key":"PGx-generic"})` — **no `horizon`** |
| E34 | `value_of_information.py:2249-2251` | `_exante` entry `("Recessive carrier (reproductive)", 0.60, {...})` — monetized |
| E35 | `value_of_information.py:1215-1216` | `_REQUIRED_COI_FIELDS = ("p_event","rrr","qaly","coi_key")` — **`horizon` not required** |
| E36 | `value_of_information.py:1422`, `:1735`, `:1773` | `test_cost = TEST_COST.get(input_type, ...)` → `evaluate_pools(test_cost=…)` → `analyze_decision_layer(test_cost=…)` |
| E37 | `decision.py:64-83` | `_inmb_draws` → `ee.evaluate_pools(rebuild(), wtp=wtp, test_cost=test_cost)["cea"]["inmb"]` |
| E38 | `decision.py:104-106` | `evpi` = `E[max(0,INMB)] − max(0,E[INMB])`, clamped ≥0 |
| E39 | `decision.py:176-183` | `incident = population/max(1,years)`; `pv = Σ_{t=0}^{years-1} v^t`; `evpi_pp * incident * pv` |
| E40 | `decision.py:499-509` | `population_evpi(v["evpi_per_person"])` with **bare defaults**; `share_of_evpi = min(1.0, evppi/evpi)` |
| E41 | `decision.py:332-356` | `budget_impact(..., per_person_offset=…)` → `markov.budget_impact(plan_members, test_cost, horizon_years)` — **offset dropped** |
| E42 | `decision.py:527-529` | `budget_impact(per_person_cost=test_cost + intervention_cost)` — **no offset passed** |
| E43 | `params.py:1156-1197` | `draw()` — beta/gamma/lognormal, `se = (high-low)/3.92`, **then `max(low, …)`, `min(high, …)`** |
| E44 | `params.py:1144-1152` | `sampleable()` — only `dist in ("beta","gamma","lognormal")`; `fixed` never sampled |
| E45 | `value_of_information.py:1259-1282` | PSA samples `p`,`rrr`,`coi` (COI arm) and `p_adr`,`rrr`,`adr_cost` (PGx arm). **`qaly` and `p_rx` are never sampled.** |
| E46 | `value_of_information.py:1258-1259` | PGx arm hardcodes `confidence="high"` for `p_adr` and `rrr` — **all six `PGX_CEA` entries incl. `PGx-generic`** |
| E47 | `value_of_information.py:1293-1310` | `_CONFIDENCE_CONC = {"high":200,"moderate":50,"low":10}`; `_gamma(cv=0.4)` |
| E48 | `psa.py:30-40` | `SampledParameter.draw` → `rng.uniform(low,high)` default, `rng.triangular` opt-in — **no beta/gamma** |
| E49 | `producer_attribution.py:57-64` | `MIXED_NMB_PERSPECTIVE` cites `params.py:757,790`; comment says "**four** producers … so the four entries cannot drift apart" |
| E50 | `producer_attribution.py:21-30` / `:217,231,245,260,277` | docstring says "**FIVE** of the nine producers"; **five** `blocked_by=` entries |
| E51 | `params.py:757` | **a blank line** (between `actionable_rrr_t2d` and `actionable_rrr_alzheimer`) |
| E52 | `producer_attribution.py:338-361` | `audit_producer_registry` AST-checks module path + function name **only**; never reads `blocked_by` |
| E53 | `markov.py:135-164,203` | explicit `half_cycle: bool = True`, `w = 0.5 if (t==0 or t==cycles-1)`, flag echoed in output |
| E54 | `engine.py:299-314` | `ConditionPool.intervention_cost` = `max(per-finding cost) × adherence()` |
| E55 | `double_counting.py:145-165` | `cluster_value` returns `None` when the rank winner carries no value — refuses runner-up fallback |
| E56 | `value_ledger.py:112-171` | `harm_caveat` — reported, not enforced; `bookable` no longer consults it; bias direction stated in advance |
| E57 | `params.py:595-600` + `decision.py:612-613` | `pgx_value_per_person` = 250.0, tier `assumption`, **deliberately uncited**; `pgx_incremental = 250 × (1 − pgx_cov)` |

---

## 1. The mixed-perspective NMB — diagnosis

### 1.1 Where the registry is right

`MIXED_NMB_PERSPECTIVE` (E49) is **substantively correct and the single most valuable
statement in the econ layer**. The NMB at E1 does assemble arithmetic belonging to
more than one decision-maker, and the inference it draws — that nothing derived from
it can declare a perspective — follows directly from the governing standards. A
reference case *is* the specification of whose costs and whose consequences are
counted (Sanders GD et al., *JAMA* 2016;316:1093-1103, PMID:27623463); CHEERS 2022
item 6 requires the perspective to be stated **and justified** (Husereau D et al.,
*Value Health* 2022;25:3-9). A numerator assembled from two inventories satisfies
neither. Declaring `Perspective.UNSTATED` and refusing headline eligibility is the
right call and a stronger one than most published genomic CEA makes.

### 1.2 Five ways the diagnosis is imprecise — each one changes the fix

**(a) λ is not a payer and does not belong in the perspective census.**
The registry counts the $100k/QALY threshold as one of the three mixed payers. It is
not an inventory item at all — a cost-effectiveness threshold is a **decision rule**,
the price at which the *stated* decision-maker trades money for health, supplied from
outside the model. That is why `engine.dual_perspective` (E24) correctly uses the
*same* λ to monetize health in **both** the healthcare-sector and the societal
column, and why ISPOR-SMDM Modeling Good Research Practices Task Force-6 (Briggs AH
et al., *Value Health* 2012;15:835-842) keeps λ out of the probabilistic
distribution. The code already agrees: `wtp_per_qaly` is `dist="fixed"` and
`sampleable()` never draws it (E11, E44). Neumann/Cohen/Weinstein (*NEJM*
2014;371:796-797, PMID:25162885) is a commentary on *conventional US thresholds* —
payer/health-sector conventions — so E2's inline "societal WTP threshold" label is
itself the mislabel.

**Consequence: the numerator contains two inventories, not three payers.** The real
defect is narrower and therefore fixable: `dcost` is denominated in what a *health
system* spends on a case, while `interv` (and `test_cost`) are denominated in what a
*consumer* pays at retail. λ is innocent.

**(b) There is a fourth term, and it is the most obviously misplaced one.**
`TEST_COST` (E6) — a consumer chip price and a "WGS promo" — is passed into
`evaluate_pools(test_cost=…)` and into `analyze_decision_layer(test_cost=…)` on the
live path (E36), entering `inc_cost` at E29 and therefore sitting **inside the exact
numerator `decision.evpi` differentiates**. The repo already knows these are prices
and not costs: `MARKET_PRICE_ITEMS` is labeled "what these tests cost to *buy* —
PRICE, not value" (E7). It is the easiest term to reassign and it is not named in the
blocking string at all.

**(c) The cost arm is *mostly* one inventory, and the three statements about it
disagree.** E22 ("direct + indirect"), E23 ("lost productivity"), and E15 ("formal
care … caregiving excluded") cannot all be true. The values actually used come from
the registry, and reading all thirteen `coi_*` notes settles it:

- **Ten are unambiguously formal-healthcare** — and `coi_parkinsons` (E16) and
  `coi_substance_use` (E17) say so in perspective language, explicitly stripping the
  indirect component out of a societal-cost source. That is exactly right.
- **`coi_mace` (E18) and `coi_depression` (E19) are indeterminate from their own
  notes.** Tsao 2023 reports a direct ($251.4bn) and an indirect ($170.9bn) CVD
  aggregate; the note says only "national aggregate CVD costs divided across event
  counts" and does not say which. Greenberg 2021's MDD total is majority workplace
  cost; the note says "per-person share of the US MDD burden". Nobody can classify
  these two from the code.
- **`coi_celiac` (E20) is explicitly mixed**: it includes a gluten-free food premium,
  which is patient out-of-pocket, not healthcare-sector.

So the audit string's "health-system cost offset" is *closer to the truth than the
module's own docstring* (E22), and the fix on the cost side is small — three
parameters, not a rebuild. The reportable defect is that **no machine-readable
inventory tag exists on any `coi_*` param**, so the classification is recoverable
only by reading thirteen prose notes, three of which do not answer.

**(d) Three of the five blocked producers never read `value_of_information.py:1287`.**
`decision.evpi`, `decision.evppi` and `decision.population_evpi` take their INMB from
`engine.evaluate_pools(...)["cea"]["inmb"]` (E37) — i.e. from **E28/E29 in
`engine.py`**. The defect *class* is identical (same λ, same registry COI, same
retail `intervention_cost_*`, plus `test_cost`), but the *site* is different.
**Repairing `value_of_information.py:1287` alone would unblock two of five producers
while the registry reported the root cause as closed.** There are two sites.

**(e) The blocking string's own citations are stale, and the self-audit cannot see
it.** `params.py:757` (E51) is a blank line; the prices live at `:790`, `:803`,
`:823`. `audit_producer_registry` (E52) validates module paths and function names via
AST and never touches `blocked_by`, so the docstring's promise that the registry is
"checked against the source on every call" does not cover the one string the design
centralized "so the … entries cannot drift apart" (E49). It drifted — and the same
comment says "four" where the docstring and the code say five (E50).

---

## 2. The decomposition

### 2.1 Design principle

The Second Panel does not ask for *one* perspective. It asks for **two internally
consistent reference cases** — healthcare sector and societal — each with its own
complete inventory, reported side by side, with an impact inventory showing exactly
what moved between them (Sanders 2016, PMID:27623463). GenomeLens **already declares
that structure**: `cheers_checklist` names "Healthcare sector (reference case),
societal reported alongside" (E27), `dual_perspective` computes both with the
societal additions itemized so a reader who rejects caregiving valuation can subtract
it (E24), and `impact_inventory` publishes the counted/not-counted table (E25).

**So this is a re-wiring of existing machinery, not a new build.** Nothing below
requires a new model. It requires three terms to be re-denominated at two sites, one
new reference case to be named, and the inventory to become data instead of prose.

### 2.2 The four terms and where each one goes

Current, at both sites (E1 and E28/E29):

```
NMB = ΔQALY·λ  +  ΔCost_averted  −  C_intervention        [per person]
inc_cost       =  C_intervention + C_test − ΔCost_averted [portfolio]
```

| Term | Current denomination | Inventory it belongs to |
|---|---|---|
| **T0** `λ` (E2, E11) | $100k/QALY, Neumann 2014 | **none — decision rule.** Identical in every reference case. Retag as `DECISION_RULE`; **no numeric change**. |
| **T1** `ΔQALY` (E1) | QALYs | **patient health — in every reference case** (E25 row 3). Monetized only at λ. |
| **T2** `ΔCost_averted` (E3, E4) | `COI × mcf × disc` | **formal healthcare** for 10/13 COI params. `coi_mace`, `coi_depression` indeterminate; `coi_celiac` part patient-OOP. |
| **T3** `C_intervention` (E5, E8, E9, E10) | **consumer retail / self-pay** — CMS-PFS-shaped but priced self-pay; GoodRx cash prices | **patient out-of-pocket.** Wrong inventory for a healthcare-sector reference case. |
| **T4** `C_test` (E6, E36) | **consumer retail** — chip price, "WGS promo" | **patient out-of-pocket.** Wrong inventory for a payer reference case; not named in the blocking string. |

**The mismatch is T2 against {T3, T4}.** That is the whole defect, and it is one
sentence long once λ is removed from the census.

### 2.3 Reference case A — Healthcare sector (the already-declared reference case)

*Target: `Perspective.HEALTHCARE_SECTOR`.*

| Term | Action |
|---|---|
| T0 λ | unchanged |
| T1 ΔQALY | unchanged |
| T2 | unchanged for the 10 direct-medical params. **`coi_mace`**: re-derive from the direct-medical CVD aggregate specifically, or retier to `assumption` and exclude from the reference case. **`coi_depression`**: same, using the direct-medical share rather than the total burden. **`coi_celiac`**: split the gluten-free food premium out into the societal add-on. |
| T3 | Replace retail self-pay with **payer allowed amounts**. `intervention_cost_standard` → a named office/outpatient E&M CPT code × visit count over the horizon × the CMS PFS national payment amount for a stated year — *which is verbatim what the parameter's own `scope_note` already specifies as its closing condition*. `intervention_cost_pgx` → the **payer-paid** drug-cost differential between index and substitute agent (e.g. a NADAC/Part-D unit-cost delta), not a GoodRx cash price. `intervention_cost_monogenic` → CPT-coded confirmatory test (CLFS) + specialist E&M (PFS) + surveillance, at allowed amounts. |
| T4 | Replace the consumer promo price with the **payer-paid** genomic-test rate (the CLFS national limitation amount for the relevant 81xxx/PLA code), for a stated year. |

**Declarable claim:** *"Healthcare-sector reference case, US payer, λ = $100,000/QALY,
3% real discounting of costs and effects, 20–30-year horizon, 2026 USD."*

### 2.4 Reference case B — Societal

*Target: `Perspective.SOCIETAL`. Built by **adding itemized layers** to A, never by
substitution — that is what makes it auditable.*

- All of A, **plus**
- productivity: already implemented — `qaly_gained × productivity_annual × 0.35`
  (E24), with the working-life share stated rather than assumed to be 1;
- unpaid caregiving: already implemented — dementia cases averted × hours × replacement
  wage (E24);
- the indirect components split out of `coi_mace` / `coi_depression` in A, now added
  back **as named line items** rather than buried in a per-case anchor;
- the `coi_celiac` food premium, and patient out-of-pocket T3/T4 — which in a societal
  perspective are real resource use regardless of who writes the cheque;
- patient time and travel: currently "not counted" in both columns (E25 row 4) with
  "no defensible per-person estimate available here". Keep the refusal; say so under
  CHEERS item 13.

**Declarable claim:** *"Societal reference case; additions to the healthcare-sector
case itemized in the impact inventory and individually subtractable."*

### 2.5 Reference case C — Consumer / self-pay (new, and the honest home for the current numerator)

This is the part of the decomposition that saves work rather than creating it. **T3
and T4 are not wrong numbers. They are right numbers for a different decision-maker**
— a person deciding whether to buy a DTC test and pay out of pocket for the follow-up.
For a consumer-genomics product that is arguably the *primary* decision, and naming
it is what lets the retail prices survive instead of being deleted.

Its inventory:

```
NMB_consumer = ΔQALY·λ  +  ΔCost_averted × patient_cost_share  −  C_intervention(retail)  −  C_test(retail)
```

- T3, T4: **unchanged** — already consumer prices.
- T2: **must shrink.** An insured US consumer does not capture the full averted COI;
  they capture their cost-sharing on it. This needs a new parameter
  (`patient_cost_share_of_allowed`) — sourceable from employer-survey cost-sharing
  data, or declared as scenario bounds if not. **Applying the full COI here is the
  one substantive error reference case C would introduce if built carelessly**, and
  it is the term that currently makes the mixed numerator look larger than any single
  perspective would support.
- λ: unchanged in form. A consumer's own WTP is not the social threshold, so C should
  report at λ **and** flag that a consumer-perspective threshold is a different
  object — but using the same λ with that caveat is defensible and preserves
  comparability across A/B/C.

**Declarable claim:** *"Consumer self-pay perspective; out-of-pocket prices, averted
cost at patient cost-share only."*

### 2.6 What each blocked producer is then entitled to claim

| Producer | Site it actually reads | Post-decomposition | Entitled claim | Residual block |
|---|---|---|---|---|
| `decision.evpi` | **`engine.py:628-633`** (not VOI:1287) | A, B or C — one per run, declared | "EVPI per person, *stated* reference case, λ = $100k/QALY, 2026 USD" | none from perspective; the `draw()` clamp (§3.1) still biases it |
| `decision.evppi` | same | inherits its parent's reference case | per-parameter EVPPI in that reference case, ranked | inner-loop bias + `share_of_evpi` clamp (§3.8) |
| `decision.population_evpi` | inherits `evpi_per_person` | inherits | population EVPI over an **incident** cohort, discounted, for a stated population | population semantics undocumented (§4.6) |
| `value_of_information.real_option` | `voi_now` ← `_finding_nmb` (E1) | inherits from the NMB handed to it | option value of deferring, same reference case | **stays scenario-only.** `REAL_OPTIONS` (`cost_decline`, `knowledge_growth`, `vol`) are unsourced constants. Its own `blocked_by` already says this. Unmixing does not touch it. |
| `value_of_information.employer_value` | `_finding_nmb` (E1), aggregated | **not fixed by unmixing** | nothing yet | an employer inventory is a **different term set**, not a re-partition: employer-paid share of medical spend (not full COI), employer-paid test cost, absenteeism/presenteeism, turnover. None of these is in the model. |

**So the five-way block is really 3 + 1 + 1.** Three producers unblock by
re-denominating T3/T4 **at one site (`engine.py`)**. `real_option` unblocks on
perspective and remains scenario-only for an unrelated, already-declared reason.
`employer_value` is **not a perspective-mixing problem at all** — it is an undeclared
inventory wearing a perspective label, and its honest disposition is *build the
employer inventory, or drop the "employer" framing and report the quantity as what it
is (an aggregated per-person NMB)*. Folding it into a five-way fix would produce a
number labeled "employer" whose terms nobody scoped.

### 2.7 Making it enforceable rather than documented

The reason E15/E22/E23 came to disagree is that the impact inventory (E25) and the
parameters are **two independent sources of truth**. Four changes close that:

1. **Add `inventory` to `Param`** — `FORMAL_HEALTHCARE | PATIENT_OOP | PRODUCTIVITY |
   INFORMAL_CARE | DECISION_RULE | NOT_COUNTED`. Then **generate
   `impact_inventory()` from the registry** instead of hand-writing it. The thirteen
   COI notes and four intervention prices become machine-readable, and the three
   contradictory prose statements become impossible to write.
2. **Split `MonetaryKind`** into `ALLOWED_AMOUNT` / `RETAIL_CASH_PRICE` / `CHARGE` /
   `LIST_PRICE`. All four intervention params and `TEST_COST` are currently
   `ESTIMATED_COST`, which **cannot express the defect the audit found** — the type
   system is why this had to be caught in prose.
3. **Extend `audit_producer_registry`** to resolve `file:line` citations inside
   `blocked_by`. It already parses the AST; asserting that a cited line falls inside a
   cited symbol is a few lines, and it is the check that would have caught
   `params.py:757`.
4. **Thread one `perspective` argument from the top** so a run produces A, B or C and
   the CHEERS perspective string is *derived* from it rather than hardcoded (E27).
   Today the reference case is asserted in a checklist and contradicted in the
   arithmetic.

---

## 3. Definitely wrong

Ranked by whether it would change a published number.

**3.1 `params.draw()` clamps every draw to the same `[low, high]` it used as a 95% CI
to derive the SE.** `params.py:1156-1197` (E43): `se = (high − low)/3.92`, then
`out = max(low, out)`, `out = min(high, out)`. The realized distribution is therefore
neither beta nor gamma but a truncated-and-spiked version of one, with a point mass at
each bound and ~5% of mass discarded **by construction** — because the bounds were
read as a 95% interval in the first place. Each marginal's tails are compressed, and
the tails are the region EVPI is computed from — EVPI is driven by the draws that flip
the sign of INMB. So the bias on EVPI is **downward**, and its size is **not
quantified here**: it is not simply the ~5% of truncated mass, but it is also not
measured, and I am not claiming a magnitude I did not compute. (Worst case observed:
`intervention_cost_pgx`, v = 100, range [0, 600] → gamma shape 0.43, ~4% of mass
piling at exactly 600, i.e. a point mass where the density should be thinning.) The
fix is to sample untruncated and either widen the declared range or state the
truncation as a modeling choice.

**3.2 `_exante`'s highest-weighted catalog entry is undiscounted.** The fail-open at
`:1248` (E32) returns `disc = 1.0` when `horizon` is absent, and `horizon` is **not in
`_REQUIRED_COI_FIELDS`** (E35). All four `_collect` branches do set it — but
`_exante`'s `("PGx actionable flag", 0.90, {"kind":"pgx","pgx_key":"PGx-generic"})`
(E33) does **not**. So its averted cost and QALY are undiscounted while the other
three entries are discounted over 30/30/5 years, **inside a single expectation**.
Magnitude (recomputed from the transcribed constants, not asserted): that entry's NMB
is **$162.0** undiscounted vs **$115.0** at the intended 20-year default
(`disc = 0.7550`) — **+40.9%** on the entry, and **+3.9%** on `voi_exante_point`
($1,139.7 as-is vs $1,097.4 corrected, before `test_cost`). The level error is modest;
the *inconsistency within one expectation* is the real defect, and it runs one way
(inflating). The offending entry is `kind="pgx"`, so it is validated against
`_REQUIRED_PGX_FIELDS`, not the COI tuple — **adding `horizon` to
`_REQUIRED_COI_FIELDS` alone would leave the defect live.** Either add it to both
tuples, or give the `_exante` entry an explicit horizon and remove the `else 1.0`
fallback so a missing horizon can no longer silently mean "undiscounted".

**3.3 QALY loss is never sampled in the VOI PSA.** E45: the COI arm samples `p`,
`rrr`, `coi`; the PGx arm samples `p_adr`, `rrr`, `adr_cost`. **`qaly` and `p_rx` are
held at point values on every path** — even though `qaly_loss_*` parameters carry
gamma distributions in the registry. For the hereditary-cancer archetype
`ΔQALY·λ ≈ $20,900` of an NMB of ≈$32,800, i.e. **~64% of the number**. The published
95% interval therefore excludes the dominant term. Understates uncertainty, and
understates EVPI for the same reason as 3.1.

**3.4 The published impact inventory contradicts a live monetized term.**
`impact_inventory` tells the reader reproductive decisions are "**deliberately never
monetized**" (E26). `_exante` monetizes a recessive-carrier reproductive pathway at
prevalence 0.60 (E34). Recomputed contribution: NMB $343.7 × 0.60 = **$206.2, or
18.1% of `voi_exante_point`** — the second-largest of the four entries, behind
hereditary cancer at 57.6%. One of the two statements must change. This is a
CHEERS-facing disclosure contradicted by the arithmetic it describes, which is the
specific failure mode an impact inventory exists to prevent.

**3.5 `coi_pathogenic_generic` ($100,000) is tier `derived` citing a gene list.**
E21: the citation is ACMG SF v3.2 (PMID:37347242) — **the identical source-genre
mismatch for which `intervention_cost_monogenic` was explicitly retiered
`derived`→`assumption` twelve lines earlier in the same file** (E10), with the
reasoning spelled out: "It is a gene list and contains no costs." A gene list
establishes scope, not price. This is the fallback COI for any actionable monogenic
finding without its own cost anchor — i.e. the most-reached one — and it is a
$100,000 figure carrying a provenance tier it has not earned. The precedent for the
fix already exists in the file: move to `assumption`, keep ACMG SF v3.2 as
`scope_citation`.

**3.6 `MARGINAL_COST_FRACTION` exists twice, and the two surfaces have different
uncertainty sets over the same parameter.** `params.py:204` holds it as `dist="beta"`,
0.40–0.80, "Varied 0.4–0.8 in PSA" (E13). `value_of_information.py:94` holds a bare
`0.60` (E14), and that is what `:1271` and `:1281` multiply by. **Verified:
`value_of_information.py` never calls `ep.value("marginal_cost_fraction")` — zero
occurrences in the file.** The consequence is sharper than duplication:

- `engine.evaluate_pools:579` reads `ep.value("marginal_cost_fraction")`, so
  `ep.overridden(draw)` inside `decision._inmb_draws` **does** vary it — the
  decision-layer EVPI correctly propagates that uncertainty.
- `_finding_nmb` reads the module constant, which `ep.overridden` cannot reach, so the
  **VOI surface's own PSA interval is structurally blind to it**.

Two published intervals over the same quantity, differing in which parameters they
characterize, with nothing on either saying so. This is the same defect class as the
COI duplication the module docstring says was already fixed — "ONE SOURCE OF TRUTH …
Five of the twelve had already drifted" (`:60-69`) — recurring on the single parameter
that scales the entire cash arm.

**3.7 `decision.budget_impact` drops `per_person_offset`.** E41: the signature accepts
it; the delegation passes only `plan_members`, `test_cost`, `horizon_years`. Any
caller supplying an offset gets a **cost-only** budget-impact analysis. E42 shows
`analyze_decision_layer` never passes one, so today's published BIA is cost-only by
construction — costs in, no offsets. ISPOR BIA good practice requires both arms
(Sullivan SD et al., *Value Health* 2014;17:5-14). The docstring's claim that
`markov_model` "follows the ISPOR BIA conventions properly" is true of the delegate
and false of the call.

**3.8 `share_of_evpi = min(1.0, evppi/evpi)` clamps away the exact diagnostic the
code says it built.** E40. The `evppi` implementation carries a careful comment about
having once reported "$2,299 of partial information value against an EVPI of $0, a
mathematical impossibility (EVPPI is bounded above by EVPI)" — and then the caller
silently clamps the ratio at 1.0. EVPI (n = 1200) and the EVPPI grand mean
(90 outer × 30 inner; 25 × 12 in fast mode) are **separate estimators**, so residual
violations are expected — and expected *upward*, because a two-level Monte Carlo
estimator of `E_φ[max(0, Ê[INMB|φ])]` inherits an upward bias from inner-loop noise
through the convexity of `max` (the reason regression-based EVPPI superseded two-level
MC: Strong M, Oakley JE, Brennan A, *Med Decis Making* 2014; and Brennan et al. on
two-level Monte Carlo). With `n_inner = 12` that bias is not hypothetical. **Report
the violation; do not clamp it.**

**3.9 Stale citations inside the one string written to prevent drift.** E49/E51:
`params.py:757` is a blank line; the prices are at `:790` and `:823`. E50: "four
producers" against five entries. `audit_producer_registry` (E52) cannot catch either
because it never reads `blocked_by`. Near-zero numeric impact; material credibility
impact, because this is the string an external reviewer would check first.

---

## 4. Defensible but undocumented

**4.1 Three sampling engines, three conventions for the same uncertainty.**
- `params.draw` (E43): beta/gamma/lognormal from a declared `dist`, range→SE, clamped.
- `value_of_information._beta/_gamma` (E47): beta at a fixed concentration keyed to a
  3-level `confidence` label; gamma at a fixed CV of 0.4.
- `psa.py::SampledParameter.draw` (E48): **uniform** by default, triangular opt-in.

`psa.py`'s default is the one that is wrong *for the parameter type*: a uniform over a
published 95% interval places equal density at the extremes and truncates the true
tails — precisely what ISPOR-SMDM Task Force-6 (Briggs 2012) advises against, which
recommends beta for probabilities and utilities and gamma or lognormal for costs.
`hfe_psa` passes `triangular`, which is better; the **class default** governs any
future caller. The same underlying uncertainty yields three different intervals
depending on which surface reports it, and no module says the others exist.

**4.2 `_CONFIDENCE_CONC = {high: 200, moderate: 50, low: 10}`** (E47) is monotone in
the right direction and behaves sensibly (at mean 0.2: sd ≈ 0.028 / 0.056 / 0.12). But
the ordinal→concentration map is unsourced, and concentration is **independent of the
mean**, so a beta on a near-boundary mean gets a very different effective CV than one
near 0.5. Fine as a declared convention; it is not declared.

**4.3 PGx `p_adr` and `rrr` are hardcoded `confidence="high"`** (E46) for all six
`PGX_CEA` entries — **including `PGx-generic`, whose `src` is literally "generic
actionable PGx flag"**. The least-evidenced entry receives the tightest distribution
(concentration 200). This sits close to the definitely-wrong column; it is here
because `PGX_CEA` is a curated table with per-entry sources and the intent
(HLA-B\*57:01/abacavir and DPYD genuinely *are* high-confidence) is legible. The fix
is per-entry confidence, and `PGx-generic` should be `low`.

**4.4 Two discounting conventions for the same construct.** `engine.py:583` (E30)
uses a midpoint factor `(1+r)^(−h/2)` = 0.744 at h = 20, r = 3%.
`value_of_information.py:1246` (E32) uses mean-of-annuity `_annuity_pv(h,r)/h` =
0.755. Both are defensible approximations of "an event at an unmodelled time in the
horizon"; they differ by ~1.5%, and neither module acknowledges the other. Numerically
immaterial; a reporting defect under CHEERS item 19, and the kind of thing that makes
a replication attempt fail.

**4.5 `_annuity_pv` is a present-value factor for a *stream*, used as a mean discount
factor for a *point event*.** Those coincide only under **uniform event arrival** over
the horizon. The assumption is nowhere stated. (The trapezoidal formula itself is
algebraically correct — I verified
`0.5 + Σ_{1..n} v^t − 0.5 v^n = 0.5 + Σ_{1..n−1} v^t + 0.5 v^n`, the standard
half-cycle-corrected form, and the code comment's error magnitudes for the missing
terminal half-weight are consistent with it.)

**4.6 `population_evpi` semantics.** The **scaling is right** (see §5). What is
undocumented is what `population` *means*: cumulative arrivals over the horizon, or a
prevalent stock? `incident = population/years` is only correct under the first
reading, and the docstring's "people reaching the decision each year" describes
`incident`, not `population`. `analyze_decision_layer:501` (E40) then calls it with
**bare defaults** (1,000,000 / 10 years), so the published population-EVPI figure has
no stated provenance for its own denominator.

**4.7 `_exante` is labeled "EVSI-style"** (`:2239`) but computes a prevalence-weighted
expected NMB over a four-item catalog. EVSI is the expected value of *sample*
information for a study of stated design (Ades AE, Lu G, Claxton K, *Med Decis Making*
2004). The "-style" hedge is honest, but the name invites a reviewer to check it
against the wrong formula. "Expected net benefit of testing an unselected person"
is what it is.

**4.8 The COI inventory is prose, not data** (E15–E20). Ten of thirteen notes read
unambiguously formal-healthcare, two are indeterminate, one is explicitly mixed. The
*intent* is consistently healthcare-sector and in two cases stated in perspective
language. The defect is that nothing machine-readable records it, which is how E22 and
E23 came to describe the same dictionary two contradictory ways.

**4.9 EVPPI of a `dist="fixed"` parameter is structurally 0**, reported as 0 with no
note: `params.draw` returns the point value for a fixed dist, so every conditional
mean is identical and `expected_max − max(0, grand_mean) = 0`. Correct arithmetic,
misleading presentation — "resolving the discount rate is worth $0" reads as a finding
rather than as "this parameter carries no distribution."

**4.10 Countervailing-harm disclosure rather than enforcement** (E56 — the project's
decision, and I am not relitigating it). The `harm_caveat` docstring states the bias
direction **in advance**, which is the correct disclosure and better than most
published work manages. What is missing from the *published* surface is the
**magnitude**: a one-sided benefit's bias is bounded only by the unmodelled harm, and
neither a bound nor a scenario is offered. The standard practice for one-sided
evidence is a scenario analysis showing what harm size would reverse the conclusion —
which is also the cheapest possible version of the enforcement that was removed, and
it does not suppress the surface.

**4.11 `pgx_value_per_person` = $250 (E57).** The registry handling is exemplary: tier
`assumption`, **deliberately** uncited with the reason stated, `scope_citation`
bounding the quantity without establishing it, and a note naming exactly what would
settle it. The undocumented part is downstream — `decision.py:613` computes
`pgx_incremental = 250 × (1 − pgx_cov)` and no `ValuationStatus` travels with the
result, so a number the registry calls unsourced multiplies into a published
incremental figure that carries no such marking.

---

## 5. Passes — stated, because "this is right" is an audit output

- **Discount rate, and cost/effect consistency.** 3% real, `dist="fixed"`, sourced to
  the Second Panel (PMID:27623463, present in the repo), applied to **both** `dcost`
  and `dqaly` on **both** branches (`:1271-1282`), with 0/3/5% carried as a
  sensitivity. This matches the stated reference case. **The prompt's 1.5% contrast is
  not a discrepancy the code has:** ICER's value framework discounts costs and
  outcomes at 3%, so 3% is consistent with both US reference cases; the 1.5% figure
  belongs to NICE practice in specified long-horizon circumstances, against a 3.5%
  NICE reference case. There is nothing to reconcile here, and no half of a rate pair
  is missing.
- **Half-cycle correction.** Present and correct in both places it belongs:
  `markov.py:135-164` (E53) applies `w = 0.5` at the first and last cycle and echoes
  `half_cycle_correction` in its output; `_annuity_pv` implements the trapezoidal form
  correctly (verified algebraically). The `markov.py` model also carries a Simpson's
  1/3 within-cycle correction, which is the stronger option.
- **EVPI is the expected loss under current uncertainty.** `E[max(0, INMB)] −
  max(0, E[INMB])` (E38) is exactly EVPI for a two-strategy decision against a
  zero-net-benefit comparator. `_inmb_draws` advances a single seeded RNG rather than
  reseeding per iteration, so the draws are independent. And the docstring's
  interpretation — a near-zero EVPI means the uncertainty does not *straddle the
  decision*, not that the model is precise — is correct and is the sentence most
  published VOI sections omit.
- **Population EVPI is scaled by an incident, not prevalent, population.** E39:
  `incident = population/years`, multiplied by a discounted annuity over the horizon.
  This is the standard incident-cohort formulation (Claxton & Posnett's population-EVPI
  framing; Briggs, Claxton & Sculpher, *Decision Modeling for Health Economic
  Evaluation*, ch. 7). **The common and material error the audit brief asked about is
  not present.** The residual issue is documentation only (§4.6).
- **λ is excluded from the PSA.** `wtp_per_qaly` is `dist="fixed"` (E11) and
  `sampleable()` admits only beta/gamma/lognormal (E44), so the threshold is never
  sampled — correct per ISPOR-SMDM TF-6 (Briggs 2012). Threshold uncertainty belongs
  in the CEAC and the 50/100/150k sensitivity, and that is where it is.
- **Distribution families are right wherever `params.draw` is the engine**: beta for
  probabilities and fractions, gamma for costs and QALY losses, lognormal available.
  And `sampleable()` **refuses** to sample a parameter carrying neither a distribution
  nor a range — "pretending to know a spread is the same error as pretending to know a
  value" is the correct instinct, and it is rarer than it should be.
- **EVPPI's grand mean comes from the same draws as the conditional means**, with the
  reasoning recorded. That is the specific bug that makes naive EVPPI exceed EVPI, and
  it is fixed at the estimator (the remaining issue is the *caller's* clamp, §3.8).
- **Double counting: the approach is sound, and better than the field's norm.**
  `double_counting.py` keys collisions on **`(intervention, outcome)`, not on the
  gene** — which is the correct unit, for the reason the docstring gives: six findings
  that all say "lower this person's LDL" are one economic opportunity in a person with
  one cardiovascular system. Per-gene deduplication cannot find the ischemic-stroke
  pathway colliding with the coronary cluster through statin intensification *and*
  with the hypertension cluster through blood-pressure control; a `(intervention,
  outcome)` ledger can. `cluster_value` returning **`None` rather than the
  runner-up's figure** (E55) when the rank winner carries no registered value is the
  right refusal — falling back would attribute polygenic economics to a monogenic
  pathway. And the legacy nine round figures are quarantined into a role that
  structurally cannot aggregate, with the stated reason that "$260,000 is the more
  dangerous of the two, because it arrives wearing the word *deduplicated*". That
  reasoning is correct.
- **The refusals generally.** `missing_pathway_fields` raising rather than defaulting;
  `cascade_value.py` declining while uptake, P(actionable|carrier) and value per
  actionable relative are unsourced; the cascade figure labeled
  `basis: "proband_nmb_scaled"`, `is_relative_arm_valuation: False`,
  `additive_to_any_total: False` with its own text saying it "must never be added to
  anything"; `MIXED_NMB_PERSPECTIVE` itself. Most published genomic economic
  evaluations would not survive the gates this engine applies to itself, and that is
  the context in which everything in §3 should be read.

---

## 6. Matter of taste

**6.1 `MARGINAL_COST_FRACTION = 0.60` applied uniformly** to every COI arm. The
Drummond ch.7 argument is about hospital **fixed capacity**; it applies with different
force to long-term care, outpatient visits and drug spend, and essentially not at all
to productivity loss (if any survives in `coi_mace`/`coi_depression`). A uniform 0.6
is a defensible conservative default, the direction is stated, the instruction "do not
tune it upward to make outputs look better" is in the source, and the registry varies
it 0.4–0.8. Per-condition fractions would be more defensible and less transparent.
(The *duplication* of the constant is a separate, real defect — §3.6.)

**6.2 Winner-take-all clusters vs. an incremental term.** `credited()` awards the
cluster to the highest evidence rank and `suppressed()` findings contribute zero extra
value. The docstring concedes a confirming polygenic score "may change intensity or
timing" — a non-zero increment the model sets to zero. Zero is the conservative and
defensible choice; an explicit small incremental term would be the more complete one.
Taste, and the conservative direction is the right default.

**6.3 The real-options reversal argument.** "Sequence once and you can re-analyze for
free forever, so interpretation growth accrues to the early tester too — it is *not* a
reason to wait", against a depreciating underlying asset. This is a genuinely good
piece of reasoning and I believe it is right. It is also a modeling **stance** rather
than a sourced result, and `vol = 0.45` is described as "from the PSA dispersion"
while being a literal constant.

**6.4 `intervention_cost = max(per-finding cost) × adherence`** (E54) rather than the
sum. Correct in direction — acting on four correlated signals for one condition is one
course of action — and scaling cost by adherence symmetrically with benefit is right
("costing the full course while crediting only the adhered fraction of the benefit
would be the mirror-image error"). `max` versus "most expensive plus a marginal
increment for the others" is taste.

---

## 7. If only five things get fixed

Ranked by number-movement per unit of work, which is what the brief asked for — not by
how much of the argument each one protects.

1. **Pass `per_person_offset` through `decision.budget_impact`** (§3.7) — a one-line
   delegation fix, and the only finding here where the *currently published* number is
   simply wrong rather than biased: today's BIA counts costs and no offsets by
   construction.
2. **Sample `qaly` in the VOI PSA** (§3.3) — the term worth 63.7% of NMB in the
   hereditary-cancer archetype currently carries no uncertainty at all, so both the
   reported interval and every EVPI derived from it are understated. The gamma
   distributions already exist in the registry.
3. **Give `_exante`'s PGx entry an explicit `horizon` and delete the `else 1.0`
   fallback** (§3.2) — computed at +40.9% on that entry and +3.9% on
   `voi_exante_point`. *Note the fix is not "add `horizon` to `_REQUIRED_COI_FIELDS`":
   the offending entry is `kind="pgx"`, so it is validated against
   `_REQUIRED_PGX_FIELDS`. Either tuple alone leaves the live defect in place.*
4. **Route `MARGINAL_COST_FRACTION` through the registry in
   `value_of_information.py`** (§3.6) — deletes the second copy and makes the VOI
   interval characterize the same parameter set the decision-layer interval already
   does.
5. **Re-denominate T3/T4 at `engine.py`** (§2.3) — unblocks three of five producers and
   lets the already-built `dual_perspective` carry a declarable label. Larger than the
   four above, and the one that decides whether any of this can be published with a
   perspective attached.

Next in line, and cheap: **un-clamp `params.draw`** (§3.1), **report rather than clamp
`share_of_evpi`** (§3.8), **retier `coi_pathogenic_generic`** (§3.5), and **reconcile
`impact_inventory` with `_exante`** (§3.4). The last two are disclosure defects an
external reviewer would find in ten minutes, in a repo whose credibility rests on its
refusals.
