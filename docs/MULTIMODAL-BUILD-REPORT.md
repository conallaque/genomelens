# GenomeLens — multimodal clinical state build

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Report against the 21-section mandate. Written incrementally as each section
landed. **No new clinical citations were sourced** (no web access); every
number below comes from evidence already registered in this repository, from
a direct measurement of this codebase, or is explicitly labeled synthetic.

---

## 1. Mortality-default defect and fix

*Headings are numbered against the **final-report list** (items 1–21).
Sections prefixed `Mandate §` answer a mandate section whose number means
something different in that list, and are placed where they read best.
Combined headings such as "4 & 11" cover an integration item and its result
item together, because separating the mechanism from its output would have
meant describing the same table twice.*

**The defect.** `econ/engine.py::run_markov` carried
`excess_mortality_rr: float = 1.5` as a bare function default. It appears in
no registry, carries no citation and no tier, and it is one of only **two**
channels through which that model can produce a survival gain.

Measured — this parameter is the *sole* survival mechanism:

| excess mortality RR | ΔLY | ΔQALY |
|---|---|---|
| 1.0 | **+0.0000** | +0.4146 |
| 1.5 | +0.2163 | +0.5552 |
| 3.0 | +0.5997 | +0.8044 |

**It reached production.** `incremental_analysis` called `run_markov` twice
without passing the argument at all, and that function is reached from
`econ/decision.py:380` and `econ/value_of_information.py:1737`. The resulting
`life_years_gained` was rendered with no provenance of any kind.

**The fix.** Three routes, exactly one evidence-qualified:

| route | tier | may back ΔLY |
|---|---|---|
| `evidence_qualified_pathway="…"` | `published` / `derived` | **yes** |
| `excess_mortality_rr=` / `mortality=` | `synthetic` | no |
| nothing supplied | `legacy_default` | no |

Design decisions that matter:

* the gate routes through `econ/survival_evidence.py`, **not**
  `econ/params.py`. `params.value()` returns a bare float and cannot enforce
  a tier, so a future assumption-tier registration would have opened it.
* `MortalityInput` replaces the float, because a float cannot carry
  provenance and therefore no amount of care at the call site could make the
  *output* self-describing.
* `MarkovResult.evidence_qualified` is a **computed property**
  (`mortality.evidence_qualified and not warnings`), never caller-supplied,
  so a caller cannot forget it.
* combining an evidence pathway with a hand-passed value raises — otherwise a
  synthetic number could wear an evidence-qualified label.

**A bug found while testing the fix:** `registered_mortality` selected the
mortality multiplier by *registration order*, so a pathway carrying both an
excess-mortality ratio and a post-event mortality rate returned whichever a
curator happened to add first. Now selected by declared preference order over
measure type.

Production output now reads:

```
life_years_gained                 0.0759
life_years_evidence_qualified     false
life_years_basis.tier             legacy_default
life_years_caveat                 NOT EVIDENCE-QUALIFIED: … Model arithmetic,
                                  not a survival claim.
```

---

## 2. Canonical survival engine status

Full detail in [`docs/SURVIVAL-ENGINE-CANONICAL.md`](SURVIVAL-ENGINE-CANONICAL.md).

**Canonical:** `data/LifeTable_USA_Mx_2015.csv` + `econ/engine.py::run_markov`
for baseline mortality, age/sex mortality and competing mortality. Cohort
closure verified to 2.22e-16 over 51 cycles; competing risk confirmed real
(preventing an event at 80 is worth ~⅓ of preventing it at 40).

**Legacy, quarantined, NOT deleted:** `econ/markov.py`. It is genuinely
production-reachable — its life-years render into `report.html` through
`report/renderers.py::build_voi_html`. Until this pass, the only thing
stopping that number being read as a genomic survival claim was a renderer
**label** and a `Severity.INFO` finding: honest by convention, enforced by
nothing.

Why it cannot be canonical:
* closed-form Gompertz (`a=1e-4`, `b=0.085`) yields ≈0.20/yr at age 110
  against the vendored table's **0.56768** — understating old-age mortality
  ~3× and **inflating** life-years;
* 26 policy-bearing hardcoded numbers, none registered, tiered or cited;
* two silently **desynced** from the registry — `utility_well` 0.90 vs
  `utility_healthy` 0.85; `utility_disease` 0.68 vs `utility_post_event` 0.70
  — plus a trapezoidal-vs-Simpson's method desync.

Quarantine: literal `life_years_evidence_qualified: False` on every result, a
`life_years_basis` naming the canonical engine, an
`assert_not_evidence_qualified()` that raises when the marker is **absent**
(the real risk being an engine swapped behind a consumer that trusts the old
shape), and `report/validate.py` escalated **INFO → ERROR**. All markers are
**additive**; nothing was renamed, because `tools/cea_excel_export.py:414`
and `report/payload.py:1199` read the existing keys.

`budget_impact` is deliberately not quarantined — it claims dollars, not
survival.

### Degradations made loud (all measured)

| condition | class | measured |
|---|---|---|
| life-table file missing | warning | 17.84 LY vs 19.12 — **6.7%**, previously invisible |
| unparseable rows / age gaps | warning | partial corruption was silent while total absence was loud |
| unrecognized `sex` | warning | silently became `Total`; `econ/decision.py` builds a sex-stratified table |
| `start_age < 18` | warning | clamped to 18; G6PD and PKU are pediatric-onset |
| horizon past the table | warning | flat 2% against a real 0.568 — **inflates** LY |
| empty horizon | warning | produced a clean 0.0 ΔLY that read as "no benefit" |
| horizon truncated at 100 | *note* | 0.011 LY from age 50 — deliberate, not disqualifying |

---

## 3. `ClinicalStateContext` design

`core/clinical_state_context.py`. A **superset composed over what already
existed**, not a replacement. `core/use_context.py::ClinicalUseContext` is
what `econ/gateway.py::resolve_economic_pathway` already consumes; replacing
it would mean rewriting the one place where context already changes an
economic answer. So `to_use_context()` hands the existing gateway exactly the
object it expects, and `from_use_context()` lifts the other way.

Measured against the old object, what was genuinely missing:

| modality | before | now |
|---|---|---|
| diagnoses | `tuple[str, ...]` — a bare string | `Diagnosis` + `DiagnosisStatus` (active/history/resolved/suspected/ruled-out/unknown), onset & resolved dates, code + system |
| vitals | absent | `VitalSign` / `VitalsSet`, dated, repeated values kept |
| family history | absent | `FamilyHistoryEntry` + `Relation` (with `.degree`), `FamilyHistory.strength_for()` |
| reproductive | `family_planning`, `pregnant` | `ReproductiveContext` incl. `PartnerTestingStatus` |
| temporal | labs dated; no analysis date | `TemporalContext.analysis_date` |
| medications | current/contemplated/past | `Medication` adds dose, route, start/end dates |
| labs | `MeasurementSet` | unchanged — it was already right |

**The invariant every field obeys:** unknown is not negative. Each modality
distinguishes "not recorded" from "recorded as absent", and only the second
supports a negative.

**Temporal asymmetry**, the reason the object exists: the genome is fixed;
every other modality changes. `MODALITIES` / `MUTABLE_MODALITIES` encode
that, and `TemporalContext.analysis_date` makes staleness reproducible —
without it, a stored result re-run a year later silently reclassifies a
fresh lab as stale and changes the answer with no input change.

---

## Mandate §4. Multimodal data changes clinical state

The required flow is implemented as:

```
genomic evidence + multimodal context
    -> econ/expression_state.py::resolve_expression   (canonical state)
    -> decision opportunity
    -> usual-care counterfactual
    -> economics (or a refusal with a reason)
```

Generic first: `ExpressionSpec` / `ExpressionMarker` / `ExpressionState`
describe **any** genotype → biomarker → organ-damage ladder. HFE is the first
*instance*, not the implementation. The same spec shape fits FH/LDL-C,
alpha-1 antitrypsin and Wilson disease.

---

## 4 & 11. Lab integration — HFE as the reference implementation

**Two defects fixed.**

*Benefit-ID collision.* `tools/hfe_state_demo.py` carried
`benefit:hfe:iron_overload` against the canonical
`benefit:hfe_hh1_management` in `econ/hfe_iron_pathways.py:268`. Dedup
throughout this repo is exact string equality on a tuple containing the id,
so two spellings share no bucket and **both survive** — the failure mode
`econ/cross_modal.py` documents, where one HFE homozygote booked \$1,560
twice. Now one id, asserted at import.

*Demo side channel.* The four states were four hand-written dictionaries;
nothing read a measurement, and no production path could reach the file. Now
each state is **resolved** from a `ClinicalStateContext` by the same
`resolve_expression` production calls, from four contexts differing in labs
and diagnoses alone — identical genotype, age and sex, asserted in a test.

| labs | resolved state | benefit id |
|---|---|---|
| none drawn | `expression_unresolved` | `benefit:hfe_hh1_management` |
| ferritin 120, TSAT 28 | `not_currently_expressing` | same |
| ferritin 920, TSAT 71 | `biochemical_expression` | same |
| ferritin 210, TSAT 33 **+ cirrhosis** | `organ_involvement` | same |

The fourth row is the interesting one: the labs really are **normal** and the
state is still organ involvement, because a *treated* patient has normal iron
studies and established cirrhosis. Organ evidence outranks biochemistry.

Also pinned: a partially measured panel is unresolved, not normal (ferritin
is `required`); a stale normal resolves but says so; staleness is measured
against the declared analysis date, so one blood draw is not timeless.

---

## 10. Temporal / recomputation architecture

`core/contextual_recompute.py`. `recompute_contextual_state(old, new,
pathways)` recomputes exactly the pathways whose **declared** modalities
moved.

Dependencies are declared, not inferred: a runtime tracker would be correct
only for the code paths a given input happened to exercise, so a pathway that
reads medications only when a lab is abnormal would look
medication-independent until the day it mattered.

Measured on three pathways with labs changing:

```
changed modalities  ('labs',)
recomputed          ('pathway:hfe',)
reused              ('pathway:pgx', 'pathway:repro')
genome_reinterpreted  False
pathway:hfe   expression_unresolved -> biochemical_expression
```

Two guards: `assert_genome_untouched()` refuses a "context update" that also
moved the genome (two things changing at once destroys the attribution the
product sells), and diffing two different `sample_id`s raises.

`recomputed` is deliberately not `state_changed` — a ferritin that arrives
and confirms what was already believed triggers a recomputation and moves
nothing, and reporting that as a change would manufacture churn.

---

## Mandate §18. Evidence-qualified ΔLY status — unchanged

**NO.** No pathway in this repository can produce an evidence-qualified
genomic ΔLY, and nothing in this pass weakened that. The gate
(`evaluate_dly_readiness`) is now *passable* — proven with an explicitly
synthetic registration — which matters, because a gate that cannot open is a
wall and proves nothing. No real pathway passes it.

Synthetic survival arithmetic remains available for model testing and is
marked `synthetic` everywhere it appears.

---

## Mandate §19. Future data sources

`core/context_adapters.py`. A `ModalityAdapter` protocol plus
`DictContextAdapter`, the reference implementation over plain dicts.

The boundary is **one-way and enforced by test**: no module in `core/` or
`econ/` imports an adapter (`test_no_core_or_econ_module_imports_an_adapter`).
Domain rules therefore never learn that a medication arrived as FHIR
`MedicationStatement.status == "active"`.

Mapping tables are **data, not branches**, so a new source adds rows. An
unmapped token raises `AdapterError` rather than defaulting — because every
plausible default is a negative, and "not recorded" is not "recorded as
absent".

Planned, deliberately not implemented (writing a FHIR adapter against no FHIR
sample would encode untestable guesses): FHIR R4 Observation /
MedicationStatement / Condition / FamilyMemberHistory, HL7v2 ORU, CSV lab
exports, HealthKit vitals, structured questionnaires.

---

## 5 & 12. Medication integration — PGx actionability

`econ/pgx_medication_context.py`. **CYP2C19 / clopidogrel**, and the choice
was forced, not preferred: `econ/pgx_triggers.py` documents in its own
docstring — quoting CPIC and DPWG directly — that standard care *already*
genotypes before the drug for abacavir/HLA-B\*57:01, DPYD/fluoropyrimidines
and TPMT/thiopurines. For those three, medication context changes little
because usual care tests anyway. Clopidogrel is the one of the four with
genuine genomic-first incremental value.

Three cases, **byte-identical genotype** (shared object, `is`-checked), and
`modality_diff` confirms `("medications",)` is the only thing that moved:

| | A — not recorded | B — clopidogrel ACTIVE | C — HISTORICAL |
|---|---|---|---|
| canonical state | `conditional_on_medication` | `currently_actionable` | `conditional_on_medication` |
| decision | future / current unknown | **current** | historical only |
| exposure | 0.0232, labeled POPULATION_AVERAGE — *not* individual | 1.0, OBSERVED_CURRENT | forward UNSUPPORTED, OBSERVED_PAST_ONLY |
| timing | 5.0 y population mid-horizon, df 0.8626 | 0.0 y, df 1.0 | unresolved, df None |
| comparator | usual care does nothing differently today | live prescription left unchanged; 47% of tested carriers stay on clopidogrel | none — no prescription left to redirect |
| value status | CONDITIONAL_OPTION, **not booked** | BOOKABLE, \$6,250 total management value | RETROSPECTIVE_CONTEXT, **not booked** |
| genomic incremental | **null** | **null** | **null** |
| benefit id | `benefit:pgx:clopidogrel` | same | same |

**The payoff is identical in all three states.** That is the finding, not a
limitation: context decides whether a payoff is *live*, not how large it is.
All four required channels — current actionability, exposure probability,
timing, value category — move; the genotype does not.

**Where economics is null, and why:**
* `genomic_incremental_value` is null in **all three**, B included.
  `CLOPIDOGREL_COUNTERFACTUAL.real_world_uptake` is UNSOURCED — only a 0–78%
  span exists — so no share of the decision can be attributed to sequencing.
  Claiming the total would assert usual care never genotypes, which the
  registry explicitly declines to claim.
* Case A's expected value is **REFUSED**: the only available exercise
  probability is 0.0232 over US adults 20+, and age/sex/CV risk are
  unrecorded. The module deliberately does *not* publish
  0.0232 × 6250 × 0.8626 = \$125 — that would manufacture an individual
  forecast from a population rate.
* Case C is **UNSUPPORTED**: `CLOPIDOGREL_TRIGGER` models a *first* MI and
  its own note excludes recurrent MI, so nothing registered prices
  retrospective explanation.

Nothing in the module is a new number — audited, and the \$6,250 derives from
the registered `DRUG_GENE_PATHWAYS` chain rather than appearing as a literal.

### A live upstream defect this surfaced — now fixed

`econ/gateway.py::_check_context` computed `drug_in_play()` → YES/NO/UNKNOWN
and then **discarded the distinction one line later**, emitting the identical
reason `"clopidogrel exposure"` for an unrecorded drug, a drug positively
recorded as never taken, and a drug taken years ago. Three different facts
reached the consumer as one, and only the second supports a negative
conclusion while only the third explains a past adverse event.

Fixed at the gateway — the production consumption point, not layered over:

```
A not recorded  unknown  no clopidogrel exposure is recorded — unrecorded,
                         which is not the same as absent
B active        yes      clopidogrel is in play
C historical    no       clopidogrel was taken in the past and is not in play
                         now — historical exposure, not a live decision
D never taken   no       clopidogrel is positively recorded as not in play
```

The agent's pin test, written to fail loudly if the gateway ever learned the
difference, did exactly that and is now a regression test.

### HEOR categories medication context modifies

**Modified (5):** treatment exposure (the core channel), intervention
eligibility, comparator (three genuinely different usual-care arms),
time horizon, population definition (Case A's figure is a statement about US
adults 20+, not this person).

**Not modified (5), stated affirmatively so the claim is falsifiable:**
baseline risk (`p_event` 0.20 constant), transition probability, utility
(QALY loss 0.35 constant), cost (payoff identical), beneficiary (`individual`
throughout, one benefit id).

---

## 6 & 13. Diagnosis integration — changing baseline state, not labels

`econ/discovery_modifiers.py`. Direction and magnitude are **orthogonal
axes**: a `DiscoveryModifier` carries a `ModifierDirection`
(INCREASE / DECREASE / NO_EFFECT / INDETERMINATE) against a `ModifierTarget`,
and separately a `Quantification` (QUANTIFIED only when a `Magnitude` with a
tier and a parameter id is attached).

Synthetic baseline: usual care discovers at 10 y, p=0.50.

| diagnosis status | usual-care T | p | **genomic discovery NMB** | management NMB |
|---|---|---|---|---|
| no diagnosis | 10.0 | 0.50 | **\$38,577** | \$45,094 |
| **ACTIVE** | 0.0 | 1.00 | **\$0** | REFUSED |
| HISTORY | 0.0 | 1.00 | \$0 | REFUSED |
| RESOLVED | REFUSED | REFUSED | REFUSED | \$45,094 |
| SUSPECTED | REFUSED | REFUSED | REFUSED | \$45,094 |
| UNKNOWN | REFUSED | REFUSED | REFUSED | \$45,094 |

**The flagship result.** An already-diagnosed condition drives genomic
discovery value to exactly zero — there is nothing left to discover — while
management need is *not* reduced. ACTIVE and SUSPECTED **cross**: one
resolves discovery and refuses management, the other does the reverse. A
collapsed implementation cannot produce that crossing, which is what makes it
a separability proof rather than an assertion.

The quantification for ACTIVE is `definitional`, not an invented effect size:
P(usual care detects a condition it has already diagnosed) = 1 is an
identity. That distinction is what lets this row be quantified while family
history is not.

Arithmetic detail worth recording: detection factors multiply the **miss**
probability, `p' = 1 − (1−p)·f`, so bounds come free, the map is monotone,
and `f = 0` absorbs — already-diagnosed needs no special case anywhere.

---

## 8 & 14. Family-history integration — modifying the counterfactual

Same module, same mechanism, opposite quantification status.

| family history | usual-care T | p | genomic discovery NMB |
|---|---|---|---|
| CONFIRMED_ABSENT | 10.0 | 0.50 | \$38,577 |
| NOT_RECORDED | 10.0 | 0.50 | \$38,577 **+ unverified-absence caveat** |
| **STRONG** | **REFUSED** | **REFUSED** | **REFUSED** (3 named blockers) |
| STRONG + *synthetic* f=0.5 | 5.0 | 0.75 | **\$25,719** |

**No numeric reduction is hardcoded.** With a strong pedigree the magnitude
is UNSUPPORTED and the three missing parameters are named. The **direction is
still reported** — discovery time DECREASE, detection probability INCREASE —
so a consumer learns "usual care would probably find this sooner, and we
cannot yet say how much sooner." Silently passing the unmodified baseline
through would have reported the no-family-history answer as if it applied
here, which is worse than refusing.

The last row uses an **explicitly synthetic** factor purely to prove the
mechanism can produce a number and that the number moves in the declared
direction: a 33.3% fall in genomic value from a pedigree alone.

NOT_RECORDED and CONFIRMED_ABSENT give the same figure — correct, since the
baseline *is* the no-modifier population — but are distinguished by
`assumes_unverified_absence` and an explicit caveat. Unknown is not negative.

---

## 7. Vital-sign architecture — a bridge that refuses to carry traffic

`econ/absolute_risk_bridge.py`. The distinction the module exists to hold:

```
genomic relative risk   IS NOT   absolute clinical risk
```

Registry inventory, measured against all 72 entries in `econ/params.py`:

| concept | registered |
|---|---|
| baseline event probability, unconditioned | 3 (all assumption/derived) |
| absolute risk conditioned on a **lab** | 1 (`prediabetes_progression_10yr`) |
| absolute risk conditioned on a **vital sign** | **0** |
| risk-equation coefficient vector | **0** |
| baseline stratified by age or sex | **0** |
| treatment status as effect modifier | **0** |

So the bridge is built and it refuses. Two refusals that are **programmatically
distinguishable**, not just differently worded — `RiskBlocker` carries
`is_input_blocker` / `is_equation_blocker`, `EquationStatus` is a separate
axis, and the two messages share no vocabulary:

* no data → blockers `('missing_inputs', 'no_registered_equation')`, primary
  `MISSING_INPUTS` (inputs win, because that is what a person can act on);
* **complete** data → blockers `('no_registered_equation',)` exactly,
  `missing_inputs == ()`. "We have your blood pressure; we do not have a
  calibrated equation."
* a registered *assumption-tier* equation → `EQUATION_NOT_EVIDENCE_QUALIFIED`.
  Registration records provenance; it does not confer it.

**Treatment status as an effect modifier** is a required input, not a
footnote — equations of this family literally take `bpTx` as an argument. A
systolic 118 on three antihypertensives and an untreated 118 do not compare
equal, and `unknown_treatment_with_controlled_value` is tri-state: True when
treatment is unrecorded and the value looks controlled (the classic
calculator error), None when no registered range exists to judge it. BMI and
waist have no range in the catalog, so their judgment is `None` rather than
`False` — collapsing that would have made the treatment flag silently never
fire on BMI.

---

## 9 & 15. Reproductive-context integration

`econ/reproductive_state.py`. Same carrier finding throughout; only the
reproductive context moves.

| context | state | decision | value standing | residual risk |
|---|---|---|---|---|
| no reproductive context | `future_conditional` | revisit if plans change | `latent_future` (rank 2) | unchanged |
| actively planning, partner **untested** | `partner_testing_indicated` | **offer partner carrier testing** | `current_decision` (rank 4) | unchanged |
| partner **negative on a named panel** | `residual_risk_after_negative_panel` | weigh residual risk | `reduced_after_partner_negative` (**rank 3 — down from 4**) | **reduced_not_eliminated** |

**Partner-negative reduces standing rank 4 → 3.** More data, less value —
the required direction, achieved without any number moving.

`value_status` is **REFUSED on all three rows**: no QALY and no ΔLY is
manufactured anywhere, as the brief requires. The residual risk is expressed
as a *direction* (`reduced_not_eliminated`) because no panel detection rate
is registered, and the enum is named `NEGATIVE_ON_PANEL` rather than
`negative` precisely so that a negative can never read as elimination. An
**unnamed** panel cannot support a residual-risk claim at all.

Preserved throughout: one benefit id
(`benefit:reproductive:cftr_partner_screening`), beneficiary
`prospective_child`, and `additive_to_reference_case: false` on every row —
reproductive value never sums into the individual's reference case.

---

## Mandate §11. State, decision and value kept apart

Every multimodal result in this pass exposes the six required fields —
finding, context, canonical state, decision opportunity, usual-care
comparator, value status — and `econ/value_transition.py` makes
"state moved, value did not" a **first-class typed outcome**
(`PATHWAY_RESOLVED`) rather than a fallback string.

That matters because it is the *commonest* honest result here. Four of the
six benchmark rows are exactly that. Building it as a fallback would have let
it be mistaken for a failure.

A defect found while building this: the classifier originally returned
`UNCHANGED` whenever the tracked number held steady, so a row whose clinical
state had visibly moved printed "nothing moved" directly beside the
transition it had just described. `state_moved` is now derived from the
states themselves rather than taken on trust from the caller.

---

## 16. Multimodal benchmark

`tools/multimodal_benchmark.py`. One synthetic person, one modality at a
time, each layer applied with `with_modality(...)` **to the immediately
preceding context** — and the harness asserts the genome is byte-identical on
every row, plus that each layer moves **exactly one** modality. Six
independently-built contexts would prove nothing; that assertion is what
makes this a proof.

| input layers | key state | usual-care comparator | economic status | **why the result changed** |
|---|---|---|---|---|
| BASE (genome only) | HFE `expression_unresolved` | finds it in 10.0 y, p=0.45 | PGx \$6,250 not bookable | baseline |
| + LABS | HFE → `biochemical_expression` | unchanged | unchanged | **state changed, economics did not** |
| + MEDICATION | PGx → `current` | unchanged | unchanged | **state changed, economics did not** |
| + DIAGNOSIS | — | **0.0 y, p=1.00** | unchanged | **DECREASED — genomic lead time 10.0 y → 0.0 y** |
| + FAMILY HISTORY | — | **direction known, magnitude UNSUPPORTED** | unchanged | **VALUE RETRACTED — lead time was 0.0 y and is now unstatable** |
| + REPRODUCTIVE | repro → `partner_testing_indicated` | unchanged | repro `current_decision` | state changed, economics did not |
| + PARTNER NEGATIVE | repro → `residual_risk_after_negative_panel` | unchanged | repro `reduced_after_partner_negative` | state changed, economics did not |

**Monotonicity audit: 0 increases, 2 decreases, 4 neutral. Contains a
reduction: yes. Contains a retraction: yes.**

Two harness bugs were found and fixed by building this, both mine:

* the harness first tracked the PGx payoff, which is constant by
  construction — so the row where usual-care discovery collapsed from ten
  years to zero was classified **UNCHANGED**. The benchmark's headline
  finding was being reported as nothing happening. It now tracks the
  **genomic lead time**, which is the product's actual thesis quantity.
* the family-history layer originally recorded colorectal cancer while the
  tracked condition was hemochromatosis, so the modifier was inert and the
  row looked like evidence that family history does nothing.

An observation, not a defect: refusal is **per channel and sticky**. Once
family history adds an unquantified modifier to the discovery-time channel,
the composite magnitude stays UNSUPPORTED even alongside a *definitional*
diagnosis modifier that would otherwise determine it. That is the
conservative choice and it costs a computable answer in a case where the
answer is arguably determined. Worth revisiting; not changed here.

---

## 17. HEOR parameter categories, by modality

| category | labs | medications | diagnoses | family history | vitals | reproductive |
|---|---|---|---|---|---|---|
| population definition | | ✓ | ✓ | ✓ | ✓ | |
| baseline risk | ✓ | | ✓ | ✓ | ✓ *(no registered support)* | |
| intervention eligibility | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| **comparator** | ✓ | ✓ | **✓** | **✓** | ✓ | ✓ |
| treatment exposure | | **✓** | ✓ | | ✓ | |
| transition probability | ✓ | | ✓ | ✓ | ✓ *(not registered)* | |
| utility | | | | | | |
| cost | | | | | *(live path, unregistered — see blockers)* | |
| time horizon | | ✓ | | | | |
| beneficiary | | | | | | **✓** |

The column that matters is **comparator**: every modality touches it, which
is what makes this a counterfactual engine rather than a richer medical
report. Utility and cost are almost entirely untouched — correctly, since
moving them would require effect sizes nobody sourced.

Stated affirmatively where a modality does **not** modify a category, so the
claim is falsifiable: medication context leaves baseline risk, transition
probability, utility, cost and beneficiary unchanged — the PGx payoff is
identical in all three states, and only its *bookability* moves.

---

## 18. Coverage-funnel changes

`econ/model_coverage.py` gains eight ordered stages — finding, clinical
state, multimodal context, decision, comparator, health effect, economic,
survival evidence — and reports the **first unmet** one as the binding
constraint. Reporting "no survival evidence" for a pathway that never had a
clinical state is true and useless.

The new status that matters is **`context_incomplete`**, distinct from
`modelled_low_incremental_value`:

```
CONTEXT INCOMPLETE — this pathway is waiting on labs, not on evidence.
This is not a low-value finding; it is an unanswered question, and the
answer is collectable.
```

`blocked_on_collectable_data` splits pathways blocked on a blood draw from
pathways blocked on a literature gap. That distinction decides whether the
honest message is "get a blood test" or "the literature does not support this
yet" — the same class of error as the Run 03 headline this module was built
to fix.

`ConfidenceProfile` carries the eight required dimensions **separately**.
There is deliberately no `.score` and no `.overall`: averaging would let
strong genomic evidence compensate for absent survival evidence, and they do
not trade off. `counterfactual_quality` is a string, not a boolean, because
absent / assumed / derived / sourced are four states and "assumed" is the
interesting middle.

---

## 19. Remaining evidence blockers

### 1. A live absolute-risk equation outside the provenance system

**The most serious finding of this pass, and it was not in the mandate.**

`wellness/bloodwork.py:1161` holds `_PREVENT_ASCVD_10YR` — a full
twenty-coefficient AHA PREVENT 2023 table — and `prevent_ascvd_10yr()` at
:1179. It appears **zero times** in `econ/params.py`: no tier, no
uncertainty range, invisible to `assumption_burden()`. It is not a
`SurvivalParam` either, so it carries no study design and no ascertainment
flag.

Its output is not decorative:

```python
# econ/health_economics.py, "Blood-work derived"
p = prevent / 100.0
avoided = p * _MACE_COST * _STATIN_RRR
qaly    = p * _MACE_QALY * _STATIN_RRR
add("Cardiovascular", f"10-yr ASCVD risk {prevent:.1f}% …",
    avoided, qaly, _STATIN_COST_10YR, "high" if prevent >= 7.5 else "moderate", …)
```

It books dollars **and** QALYs, and sets a confidence label off a 7.5%
threshold. `tools/chat.py:173` prints the percentage to the user directly.

The in-file comment attributes it to Khan et al., Circulation 2024 — but
also says the coefficients were transcribed from a third-party R package
encoding (`preventr v0.11.0 sysdata.rda`) and an open-source implementation,
**not from the paper's own table**. So they cannot be checked against the
citation they carry.

So the honest statement about vitals is not "this repo has no ASCVD
equation." It is worse: **a vital sign already moves money here, through an
equation in no registry whose coefficients cannot be verified against their
stated source.** `econ/absolute_risk_bridge.py` refuses with this fact
recorded as `PREVENT_ASCVD_2023_UNREGISTERED` rather than pretending the
gap is empty.

Not fixed in this pass: verifying twenty coefficients against a primary
source requires the source, and there is no web access. It is a
registration-and-verification task, not a code task.

### 2. Survival evidence — unchanged, and the registry is empty

`econ/survival_evidence.py::registry_size()` is **0** in production; only
test files call `register`. `EVENT_INCIDENCE` is a declared measure type with
zero registrations. The work is "start the registry", not "add a row".

Per `docs/evidence/first-dly-pathway-manifest.md`, `post_event_mortality` is
missing for all four candidate pathways and
`intervention_effect_on_mortality` is missing or unsuitable for three of
four. Lynch has the strongest real-world mortality literature and the
codebase contains none of it.

### 3. To make the discovery modifiers QUANTIFIED

Family history, **per strength tier** (referral criteria differ, so the
tiers are not interchangeable):
`usual_care_detection_probability_given_referral_threshold_family_history`,
`usual_care_time_to_detection_ratio_given_...`, the MODERATE and WEAK
analogues, and `residual_familial_risk_beyond_genotype_given_...` — the last
requiring a family-based cohort reporting residual RR *after* conditioning on
measured genotype.

Diagnoses: `usual_care_time_to_rediscovery_after_resolved_diagnosis`,
`usual_care_time_to_diagnosis_during_an_open_workup` +
`usual_care_workup_closure_probability`,
`usual_care_probability_of_reinvestigation_after_a_negative_workup` (which
settles a **sign**, not just a magnitude), and
`starting_state_distribution_in_prevalent_active_disease`.

One of them is not a study at all: `diagnosis_status.tense_unrecorded` is a
**record query** — resolve the tense in the source system.

### 4. To make the absolute-risk bridge crossable

A calibrated equation registered at published tier with its coefficient
source, calibration cohort and horizon, **plus** an external validation for
the population this product serves; an age/sex-stratified baseline incidence
as a `SurvivalParam`; a transportable baseline for the relative-risk route;
a medication-list **completeness assertion**; a behavioral modality
(smoking is currently proxied from the diagnosis list, and the proxy
announces itself); and reference ranges for `bmi` and `waist_cm`, which are
in `VITAL_KINDS` but not in the biomarker catalog.

### 5. A second live double-book — FOUND AND FIXED in this pass

Recorded here because it was a *live* defect, not a future one.
`ValueMechanism.REPRODUCTIVE.beneficiary` returned
`prospective_offspring_and_couple` while `econ/reproductive_value.py:263,379`
emitted `prospective_child`. Both were rendered
(`report/econ_report.py:177-178`) and both were in live use.

Measured, not inferred — `tools/coverage_frontier_v5.py` built its
reproductive `LedgerRow` with mechanism `REPRODUCTIVE` and beneficiary
`prospective_child`, so **the row contradicted its own mechanism**:

```
benefit_id : benefit:reproductive:cftr_partner_screening
row says   : beneficiary='prospective_child'
mechanism  : reproductive -> .beneficiary='prospective_offspring_and_couple'
DISAGREE   : True
```

Dedup keys on `(benefit_id, arm, beneficiary)` in three places —
`gateway.py:610`, `gateway.py:773`, `value_ledger.py:127` — so two spellings
under one benefit id share no bucket and both survive. Exactly the failure
`econ/cross_modal.py` documents costing \$1,560, and exactly the class of
defect already fixed for HFE earlier in this pass.

`prospective_offspring_and_couple` was the more precise label — the couple
does benefit — but precision that double-books is worse than a coarser label
that dedups, and `prospective_child` was dominant across production and five
existing test assertions. Four regression tests now pin it: no benefit id may
carry two beneficiary spellings, no ledger row may contradict its own
mechanism, the reproductive beneficiary is never `individual`, and the
renderer must hold a display label for whatever the canonical spelling is.

### 6. `econ/markov.py` utilities remain desynced from the registry

`utility_well` 0.90 vs registry `utility_healthy` 0.85; `utility_disease`
0.68 vs `utility_post_event` 0.70; trapezoidal half-cycle correction against
the registry's Simpson's 1/3. The legacy engine's cross-check still renders
into `report.html`, so **a reader of that document currently sees QALYs
computed from two different utility sets in one report.** Quarantined for
survival claims, but the utility desync is a separate defect and is not
fixed here — rebinding changes a rendered figure and needs its own review.

### 7. Structural gaps, named by the agents that worked around them

* `econ/attribution_v2.py::_simulate` hardcodes `p_well = 1.0`, so a
  prevalent-disease cohort cannot be expressed. That is the sole reason
  `EXISTING_DISEASE_STATE` can never be quantified today.
* `core/clinical_state_context.py` has no medication-list completeness flag,
  so a negative medication list can never be a usable negative. (The
  diagnosis analogue — `problem_list_reviewed` — **was** added in this pass.)
* No behavioral modality (smoking, alcohol, activity).

---

## 20. Tests

**Full suite: 13 failed, 2432 passed, 5 skipped.** The 13 are exactly the
deliberately-red genomic curation tests — 12 in
`test_hereditary_condition_determinism.py`, 1 in
`test_curated_source_coverage.py` — unchanged and unfixed. Baseline before
this pass was 2196 passing, so **236 net new tests** — 232 in eleven new
files (measured: `git diff e8481cd --name-only --diff-filter=A -- tests/`
then counting `def test_`), plus four beneficiary regression tests appended
to `test_multimodal_coverage.py`.

| file | n | covers |
|---|---|---|
| `test_mortality_quarantine.py` | 22 | the uncited default cannot reach an evidence claim; synthetic stays marked; assumption-tier blocked; the gate is passable; every degradation path |
| `test_expression_state_multimodal.py` | 17 | four lab states; missing ≠ normal; stale ≠ missing; one benefit id; staleness against the declared analysis date; suspected ≠ established |
| `test_pgx_medication_context.py` | 22 | historical ≠ active; unknown ≠ negative; genotype identical; payoff identical, bookability moves; gateway regression |
| `test_discovery_modifiers.py` | 38 | discovery collapse; management separable; ACTIVE/SUSPECTED crossing; per-channel refusal; direction survives refusal; order-independence |
| `test_absolute_risk_bridge.py` | 31 | unmeasured ≠ normal; the two refusals distinguished; RR never converted to absolute; treated ≠ untreated at the same value |
| `test_reproductive_state.py` | 22 | three transitions; partner-negative reduces; unnamed panel refuses; no QALY manufactured; not additive |
| `test_contextual_recompute.py` | 17 | selective recomputation; genome untouched; recomputed ≠ changed; verified vs assumed diagnosis absence |
| `test_value_transition.py` | 16 | five directions; retraction ≠ decrease to zero; no vacuous monotonicity pass |
| `test_multimodal_coverage.py` | 16 | context-incomplete ≠ low value; binding stage is the first unmet; no combined score |
| `test_context_adapters.py` | 19 | absence never becomes a negative; unmapped tokens refuse; one-way boundary enforced |
| `test_multimodal_benchmark.py` | 16 | genome is the control; one modality per layer; contains a reduction and a retraction |

Mandate-required tests, all present: hardcoded mortality default cannot
satisfy the ΔLY gate · synthetic stays synthetic · context unknown ≠ negative
· normal lab ≠ missing lab · active ≠ historical medication · diagnosis known
reduces discovery attribution · family history modifies the comparator ·
reproductive planning modifies decision state · partner negative modifies
residual state · context updates recompute state · more modalities do not
necessarily increase NMB · one benefit id preserved across state changes.

---

## 21. Commits

All local. **Nothing was pushed.** Every staged diff was scanned for DNA
sequences (`[ACGT]{12,}`) and every scan returned zero.

```
648efeb  ignore local wgs benchmark artifacts
4c74fc4  quarantine the uncited mortality default and add the canonical multimodal context
a9f3389  quarantine legacy survival output and add the generic expression ladder
21df24b  resolve hfe demo states from real labs and unify the benefit id
6b2ad24  add selective context recomputation and multimodal coverage semantics
eca90f6  add source-format adapters and document the canonical survival engine
582d3e9  start the multimodal build report
f22c1b2  distinguish value retraction from decrease and audit monotonicity
3570fd7  add medication context to pgx valuation
0f7a5f5  distinguish unrecorded from negative medication exposure at the gateway
5471b51  record the medication context result
8d1be1a  add diagnosis and family history discovery modifiers
d903746  add absolute risk bridge for vitals
efdea28  add the one-modality-at-a-time multimodal benchmark
90d8604  add reproductive context decision-state resolution
7cc0cc2  separate established disease from an open workup
```

---

# THE NINE QUESTIONS

### DOES GENOMELENS NOW HAVE A CANONICAL MULTIMODAL CLINICAL STATE?
**YES.** `core/clinical_state_context.py` carries all seven modalities as
typed objects, bridges losslessly to the `ClinicalUseContext` the production
gateway already consumes, and is the input to every resolver built in this
pass. Evidence: `tools/multimodal_benchmark.py` drives six resolvers from one
object; the adapter boundary is enforced by test.

### DOES BLOODWORK CHANGE VALUE?
**PARTIALLY.** It changes *state* decisively and through the production
resolver: four iron states from four lab sets, identical genotype
(`test_expression_state_multimodal.py`). In the HFE demo the state change
moves the economics — C \$9,900 → D \$1,800 — but those are registry-tier
**placeholder** figures, not sourced estimates. Labs change what is true and
what should be done; the dollar consequence rests on synthetic inputs.

### DOES MEDICATION CONTEXT CHANGE PGx ACTIONABILITY/VALUE?
**PARTIALLY.** Actionability: **yes, decisively** — A/B/C differ in decision
state, exposure basis, timing and value category on an identical genotype,
and only B is bookable. Value magnitude: **no** — the payoff is \$6,250 in
all three states and `genomic_incremental_value` is null in all three,
because `real_world_uptake` is UNSOURCED. Context decides whether a payoff is
live, not how large it is.

### CAN DIAGNOSES CHANGE GENOMIC ATTRIBUTION?
**YES.** An ACTIVE diagnosis drives genomic discovery NMB from \$38,577 to
exactly **\$0** while leaving management need untouched, and the
quantification is *definitional* rather than an invented effect size. ACTIVE
and SUSPECTED cross on which channel resolves. This is the one multimodal
question that gets an unqualified yes.

### CAN FAMILY HISTORY CHANGE THE USUAL-CARE COUNTERFACTUAL?
**PARTIALLY.** The direction is produced, reported and tested — discovery
time down, detection probability up, genomic increment down. The
**magnitude is UNSUPPORTED** and the three missing parameters are named,
because no registered figure exists and inventing one is the error this
codebase exists to refuse. With an explicitly synthetic factor the mechanism
produces a 33.3% reduction, proving the machinery works and is waiting only
on evidence.

### DOES REPRODUCTIVE CONTEXT CHANGE THE DECISION PATHWAY?
**YES.** Three distinct decision states from one carrier finding: revisit if
plans change → **offer partner carrier testing** → weigh residual risk. One
benefit id, `additive_to_reference_case: false` throughout, and no QALY or
ΔLY manufactured on any row.

### CAN CONTEXT CHANGES ALTER VALUE WITHOUT RE-INTERPRETING THE GENOME?
**YES.** `recompute_contextual_state` recomputes only pathways whose declared
modalities moved, returns `genome_reinterpreted=False` as an assertable
value, and `assert_genome_untouched` refuses a "context update" that also
moved the genome. Measured: labs change → HFE recomputes
(`expression_unresolved` → `biochemical_expression`), PGx and reproductive
reuse their cached state, genomic findings byte-identical.

### CAN A MULTIMODAL INPUT REDUCE VALUE AS WELL AS INCREASE IT?
**YES.** The benchmark's monotonicity audit over seven cumulative layers:
**0 increases, 2 decreases**, one of them a full **retraction**. Concretely:
a known diagnosis takes genomic lead time 10.0 y → 0.0 y; a strong family
history withdraws a previously stated magnitude entirely; a partner-negative
result lowers reproductive value standing from rank 4 to rank 3. Retraction
is structurally distinct from a decrease to zero — a decrease leaves a
summable figure, a retraction is `is_bookable_after == False`.

### CAN AN UNCITED MORTALITY DEFAULT REACH AN EVIDENCE-QUALIFIED ΔLY?
**NO.** `excess_mortality_rr = 1.5` now resolves to a `MortalityInput` with
tier `legacy_default`; `MarkovResult.evidence_qualified` is a computed
property requiring an evidence-tier input *and* a clean run; the gate routes
through `SurvivalEvidence` rather than `params.py` so tier is enforceable;
assumption-tier is rejected even when every concept is registered; passing
1.5 by hand yields tier `synthetic`; and combining an evidence pathway with a
hand-passed value raises. The legacy `econ/markov.py` carries a literal
`life_years_evidence_qualified: False`, and `report/validate.py` now raises
**ERROR**, not INFO, if a life-year figure reaches the payload unmarked.

**And no evidence-qualified genomic ΔLY exists.** The gate is *passable* —
demonstrated with an explicitly synthetic registration, because a gate that
cannot open proves nothing — but no real pathway passes it, and the
production survival registry is empty.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
