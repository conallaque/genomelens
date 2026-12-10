# Economic opportunity audit — GenomeLens

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-18. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Inventory and disposition assessment, 2026-09-18. **No implementation.**

Scope inspected: `econ/` (114 modules, ~50,000 lines), `econ/params.py`,
`econ/value_ledger.py`, `econ/value_of_information.py`, `econ/psa.py`,
`econ/health_economics.py`, `econ/cascade_value.py`, `econ/expression_state.py`,
`econ/absolute_risk_bridge.py`, `econ/eligibility_surfaces.py`,
`econ/precision_gate.py`, `econ/report_payload.py`.

---

## 0. The three findings that govern every disposition below

**F1 — The parameter registry already separates sourced intervals from
stipulated ones, and nothing downstream honors that split consistently.**
`econ/params.py` holds 74 parameters: 55 carry both an interval and a citation,
16 carry an interval with **no citation**, 3 carry no interval. `econ/psa.py`
states the correct rule outright — *"a distribution may only be sampled where
the SOURCE gives a range... inventing a plus-or-minus-20% band around an
unsourced point estimate would produce a confidence interval on a guess"* — and
routes uncited parameters to labeled scenario bounds instead.
`econ/value_of_information.py` does not follow that rule: `_beta` and `_gamma`
manufacture spreads from `_CONFIDENCE_CONC = {high: 200, moderate: 50, low: 10}`
and a fixed `cv = 0.4`, neither sourced. The module already documents the
consequence for its own EVPI — the figure moves \$0 / \$12 / \$208 / \$411 as
that single constant goes 200 / 50 / 10 / 5 — and has withdrawn its robustness
verdict accordingly, while continuing to report the number.

This is the binding constraint on the entire request. **EVSI is strictly more
prior-dependent than EVPI**: EVPI depends on the prior only through the spread,
whereas EVSI depends on how much a *finite sample of stated size* moves the
posterior, which is a function of the prior's shape and scale together. An EVSI
computed over `_CONFIDENCE_CONC` would not be a weak estimate; it would be a
measurement of the constant.

**Gate adopted for every EVSI candidate in this audit:** the parameter the
candidate study would resolve must have a **cited interval** in `params.py`, or
an external conjugate prior with a published source. 16 parameters fail this
today, including `actionable_rrr`, `baseline_event_probability`,
`intervention_cost_standard` and `predictor_ppv_no_clinvar`.

**F2 — Absolute risk cannot currently be individualized, and the repository
already says so.** `econ/absolute_risk_bridge.py` is titled *"Vitals -> absolute
risk: the bridge, and why it currently carries nothing"* and records that
turning a genomic relative risk into an absolute risk requires a transportable
baseline, absence of effect modification, and a matching reference group — *"None
of those three is registered anywhere in this repository."* The registry holds
three unconditioned, generic baseline event probabilities, all of them uncited.

Consequence: every pathway that multiplies a relative risk by a baseline is
`POPULATION_AVERAGE_APPLIED_TO_INDIVIDUAL`, not individualized, regardless of how
much phenotype is available. This blocks most of section 4 of the brief and all
of the personalized-screening work in section 10 until a calibrated absolute-risk
model with a cited baseline is registered.

**F3 — The architecture is already decision-shaped in most places, and the
gaps are specific rather than general.** `value_ledger.LedgerRow` already carries
`total_management_value` **and** `genomic_incremental_value` as separate fields,
plus `counterfactual`, `counterfactual_probability`, `overlap_exclusions`,
`component_ids`, `trigger_probability`, `expected_present_value` and
`discount_factor`. `reconcile()` proves reported totals equal the sum of rows.
`ValueMechanism` already enumerates `FUTURE_OPTION`, `FAMILY_CASCADE`,
`REPRODUCTIVE`, `REPLACEMENT_TESTING`, `DIAGNOSTIC_ODYSSEY`; `MechanismStatus`
already has `SUPPRESSED_AS_OVERLAP` and `COUNTERFACTUAL_NOT_ESTABLISHED`;
`ValueRealizationState` already has `CONDITIONAL_ON_PHENOTYPE` and
`SCENARIO_ONLY`. Beneficiary arms are already kept apart and
`total_individual_present_value` already refuses cascade and reproductive rows.

Much of sections 2, 13 and 14 of the brief is therefore **already built**. What
is missing is narrower and is stated in §2 below.

---

## 1. Inventory — every pathway that can produce a monetary quantity

`health_economics.py` exposes 21 finding producers. Grouped by economic object:

| Economic pathway | Decision being valued | Inputs | Current output | Individualized? | Additive? | Overlap group | Evidence basis | Main methodological risk |
|---|---|---|---|---|---|---|---|---|
| PGx — actionable gene/drug | Change or avoid a drug given a CPIC-actionable phenotype | genotype, drug list | `cost`, `outcome_value` per pair | `PARTIALLY_INDIVIDUALIZED` — genotype is the person's; prescribing probability is population | SEPARATE_ARM per gene, gated by `_qualified` | `pgx:<gene>` | CPIC/DPWG + published PGx CEA | Realized vs future-option value are not separated; one gene serving several drugs risks repeat booking |
| PGx — top drugs | Same, for the person's actual medication list | genotype, medication exposure | per-drug records | `PARTIALLY_INDIVIDUALIZED` | SEPARATE_ARM | `pgx:<gene>` | as above | Overlaps the gene-level arm by construction |
| Carrier / reproductive | Partner testing, reproductive planning | carrier genotype | partner-panel + counseling cost, reproductive NMB | `SCENARIO_ONLY` | SEPARATE_ARM (beneficiary = prospective child) | `reproductive:<gene>` | published carrier frequencies | Beneficiary is not the sequenced person; correctly excluded from individual total |
| Cascade | Testing a relative, then acting on the result | proband variant | per-link chain × ΔNMB | `SCENARIO_ONLY` | SEPARATE_ARM (beneficiary = relative) | `cascade:<variant>` | P(carrier)=0.5 published; **uptake UNSOURCED** | Already fails closed via `unresolved_links()`; family composition not fabricated |
| Monogenic / ACMG SF | Surveillance or risk-reducing action on a pathogenic variant | genotype | penetrance × COI × RRR | `POPULATION_AVERAGE_APPLIED_TO_INDIVIDUAL` | ADDITIVE within individual arm | `monogenic:<gene>` | ACMG SF v3.2, penetrance literature | Penetrance is ascertainment-inflated; `ascertainment_shrinkage` is cited but generic |
| PRS / expanded PGS | Nothing explicit — books a value on a tier | PRS percentile, tier | `cost`, `outcome_value` from `PRS_ECONOMICS` | `NOT_SUPPORTABLE` | currently ADDITIVE | `prs:<panel>` | none for the decision | **Gated only on `tier in (Elevated, High)`. No ancestry gate, no calibration check, no absolute-risk step, no action difference.** See §6 |
| APOE | Risk-factor modification | rs429358 + rs7412 | COI × RRR | `POPULATION_AVERAGE_APPLIED_TO_INDIVIDUAL` | ADDITIVE | `apoe` | published penetrance | Requires both sites; already refuses partial resolution |
| Replacement testing | Avoiding a clinical test the genome substitutes for | genotype, test catalog | avoided test cost | `PARTIALLY_INDIVIDUALIZED` | SEPARATE_ARM | `replacement:<test>` | list prices | Counterfactual — would the test have been ordered at all? |
| Expression state (HFE, FH, A1AT, Wilson) | Whether a genetic risk is currently *expressing* | genotype **+ bloodwork** | changes realization state; **no money of its own** | n/a | n/a — modifier, not a row | modifies the parent pathway | measured labs | The one place genome×bloodwork already interacts correctly. See §3 |
| Diagnostic odyssey | Shortening a diagnostic pathway | symptoms (absent) | not booked | n/a | n/a | — | — | Correctly `NOT_APPLICABLE_ASYMPTOMATIC` |
| Future option | Value of holding information before a later decision | genotype | `FutureOptionValue`, largely `OPTION_VALUE_UNMODELED` | n/a | UNKNOWN | — | — | Must not be summed with realized value |

**The specific instance of the failure mode named in the brief** — a monetary
value attached to a *finding* where the economic object should be a *decision* —
is `_prs_findings`. It books `cost` and `outcome_value` for any panel whose tier
is Elevated or High. There is no comparator, no action, and no statement of what
would be done differently. Every other pathway names an action.

---

## 2. Three-object separation — what exists, what is missing

| Object | Status | Evidence |
|---|---|---|
| **A. Value of action** | **Built.** `total_management_value` on every ledger row, with an explicit `counterfactual` and `counterfactual_probability`. | `value_ledger.LedgerRow` |
| **B. Value of information** | **Partly built, and mislabelled.** `genomic_incremental_value` is an *attribution of realized action value* to the genome — it answers "how much of this action's value is owed to the genotype", not "how much does resolving this uncertainty change which action is chosen". A true decision-theoretic EVPI exists in `analyze_evpi` and is correctly specified, but runs on manufactured priors (F1). **No EVSI was computed anywhere in GenomeLens** at the time of this audit — the term appeared only as "EVSI-style" in two docstrings. (Superseded: an EVSI object now exists in `econ/decision_economics.py`, and every pathway reports it unestimable against a named blocker. The absence was of a *computation*, never of the concept.) | `value_ledger.py`, `value_of_information.py:2485` |
| **C. Value of future options** | **Enumerated, not modeled.** `ValueMechanism.FUTURE_OPTION` and a `FutureOptionValue` dataclass exist; the dominant status is `OPTION_VALUE_UNMODELED`. Correctly kept out of totals. | `value_mechanism.py:174` |

**Missing and worth building:** a formal information-value object distinct from
`genomic_incremental_value`, so that "the genotype explains 60% of this action's
value" and "resolving this uncertainty is worth \$X" are different rows with
different `value_type`. The brief's `INFORMATION_VALUE` category does not yet
exist in the ledger.

---

## 3. Genome × bloodwork — where the same decision is touched by both

`econ/expression_state.py` is the only place the two already meet, and it meets
them correctly: it is a generic genotype → biochemistry → organ-damage ladder
reading real measurements, explicitly built to be reusable across HFE,
familial hypercholesterolemia, alpha-1 antitrypsin and Wilson disease. It
changes the **realization state** of a pathway and therefore whether value is
bookable — and `econ/value_transition.py` enforces the right direction, that
more data must be able to make the number *smaller* (normal iron studies remove
active-management value).

What it does **not** do is compute an information value. The ladder answers "is
this risk expressing?"; it does not answer "what was it worth to learn that?"

Candidate decisions where both modalities bear on one decision, assessed:

| Domain | Genotype input | Bloodwork input | Shared decision | Verdict |
|---|---|---|---|---|
| Iron overload (HFE) | C282Y/H63D — present | ferritin, transferrin sat, ALT — present, 86 ferritin references | Start/defer phlebotomy | **Strongest candidate.** Both modalities present, ladder already resolves the state, `actionable_rrr_iron_overload` and `coi_iron_overload` both cited with intervals |
| Familial hypercholesterolemia | LDLR/APOB/PCSK9 | LDL-C, ApoB — present (41 ApoB, 28 LDL references) | Statin intensity / cascade | **Second candidate**, but needs a cited FH-specific absolute-risk baseline (F2) |
| Glycemic progression | T2D PRS, MODY genes | HbA1c — thin (7 references) | Metformin / DPP referral | `prediabetes_progression_10yr` and `dpp_rrr` are both cited with intervals; HbA1c coverage too thin to act on today |
| Kidney | APOL1 | eGFR present, **urine ACR absent** | Nephrology referral, RAASi | Blocked: KDIGO risk is a 2-D grid and one axis is missing |
| Lp(a) | LPA | **absent entirely** | Add-on lipid therapy | Blocked: analyte not collected |

**Attribution.** `IV_G|B` and `IV_B|G` are both computable once a joint decision
model exists, and they will not sum to the joint value — the decision is a
`max`, so the attribution is order-dependent by construction. Shapley attribution
over two players reduces to averaging the two orderings and is cheap, but it
should not be implemented before a single valid joint decision model exists;
otherwise it would be a precise division of an undefended quantity. Recommend:
**report both conditional orderings and the joint value, expose the gap, do not
impute a split.**

---

## 4. Individualization classification (machine-readable)

Proposed field `individualization_level`, one of `INDIVIDUALIZED`,
`PARTIALLY_INDIVIDUALIZED`, `POPULATION_AVERAGE_APPLIED_TO_INDIVIDUAL`,
`SCENARIO_ONLY`, `NOT_SUPPORTABLE`.

Current honest assignment, given F2: **nothing in GenomeLens is
`INDIVIDUALIZED`.** Genotype is the person's, but every conversion from relative
to absolute risk uses a generic, uncited baseline. The highest attainable grade
today is `PARTIALLY_INDIVIDUALIZED`, and only where the genotype itself selects
the action (PGx, expression-state ladders) rather than scaling a population risk.

---

## 5. EVSI feasibility — candidates against the F1 gate

| Question | Sourced prior? | Result model? | Action can change? | Verdict |
|---|---|---|---|---|
| Is phlebotomy worth starting given genotype + iron studies? | Yes — `actionable_rrr_iron_overload` [0.4,0.9] Niederau; `coi_iron_overload` [1e4,1.2e5] Adams; `qaly_loss_iron_overload` Sullivan | Repeat ferritin is measurable with published within-person variation | Yes — treat / defer / re-measure | **Feasible** |
| Does confirmatory genotyping change management before an intervention? | Partly — `predictor_ppv_no_clinvar` has an interval but **no citation** | Yes — confirm/refute is binary | Yes | **Research first** — prior is stipulated |
| Would another HbA1c alter the prevention decision? | Yes — `prediabetes_progression_10yr` [0.2,0.55] Tabák; `dpp_rrr` [0.48,0.66] Knowler | Needs within-person HbA1c variance — not registered | Yes | **Research first** — needs a cited measurement-error term |
| Does Lp(a) add decision value beyond current lipids? | n/a | Analyte not collected | — | **Reject for now** — no input |
| Is WGS worth it over chip? | `chip_detection_share_monogenic` cited; `chip_pgx_coverage` **uncited** | Yes | Yes | **Scenario only** |

**Retesting/monitoring intervals (brief §7):** requires within-person biological
variation, analytical measurement error, and a progression model. None of the
three is registered in `params.py` for any analyte. Disposition:
`RESEARCH_FIRST`. Assuming a trajectory to produce an interval recommendation
would be exactly the failure the brief forbids.

---

## 6. The one thing I would fix before adding anything

`_prs_findings` books money on a tier with no ancestry gate, no calibration
requirement and no named action. Polygenic scores are the least transportable
quantity in the report — a score derived in a European-ancestry cohort has
materially different calibration elsewhere — and this is the pathway with the
weakest decision model and no gate. It is also the clearest instance of the
brief's own stated concern: value attached to a finding where the economic
object should be a decision.

Recommended disposition: **`KEEP_NON_MONETIZED`** until a calibrated
absolute-risk model, an ancestry gate, and an actual screening-policy difference
exist. This *reduces* the headline number, which is the correct direction.

---

## 7. Opportunity audit

| Candidate economic opportunity | Existing support | Required decision | Genome inputs? | Bloodwork inputs? | Missing inputs | Evidence strength | Individualizable? | EVSI feasible? | Double-count risk | Disposition |
|---|---|---|---|---|---|---|---|---|---|---|
| Re-found EVPI/EVPPI on sourced intervals | `analyze_evpi`/`analyze_evppi` correct in form; `psa.py` has the right rule | n/a — infrastructure | n/a | n/a | none | High — the rule is already written and violated | n/a | Prerequisite for all EVSI | Removes a defect | **IMPLEMENT_NOW** |
| HFE iron overload, genome × bloodwork joint action value | `expression_state.py` ladder, `hfe_iron_pathways.py`, 3 cited params | Start phlebotomy / defer / no action | Yes — C282Y/H63D | Yes — ferritin, transferrin sat, ALT | none for action value | High — Niederau, Adams, Sullivan all cited with intervals | `PARTIALLY_INDIVIDUALIZED` | Not yet — needs a cited repeat-ferritin result model | Medium — must suppress the monogenic HFE arm | **IMPLEMENT_NOW** |
| Cascade family value | `cascade_value.py` per-link chain, already fails closed | Test a relative, then act | Yes | n/a | **cascade uptake citation only** | High once sourced — uptake is well studied | `SCENARIO_ONLY` | No | Low — separate beneficiary arm | **IMPLEMENT_NOW** |
| PGx realized vs future-option split | PGx arms exist; `FUTURE_OPTION` enumerated | Which object is being booked | Yes | n/a | prescribing probabilities P(drug d at t) | Split: high. Option value: low | `PARTIALLY_INDIVIDUALIZED` | No | **High — this is the fix** | **IMPLEMENT_AS_SCENARIO** (split now, option value quarantined) |
| HFE EVSI on a repeat ferritin | ladder + cited action params | Re-measure before committing | Yes | Yes | within-person ferritin variation; P(transient elevation) | Decision model high; result model uncited | `PARTIALLY_INDIVIDUALIZED` | Yes, once the result model is cited | Low | **RESEARCH_FIRST** |
| Familial hypercholesterolemia joint model | `lipid_pathways.py`, LDL/ApoB present | Statin intensity, cascade | Yes | Yes | FH-specific cited absolute-risk baseline | Moderate–high | `POPULATION_AVERAGE_APPLIED_TO_INDIVIDUAL` until F2 resolved | Later | Medium | **RESEARCH_FIRST** |
| Glycemic progression / MODY | `prediabetes_progression_10yr`, `dpp_rrr` cited | Metformin vs DPP referral | Partly | HbA1c thin (7 refs) | HbA1c coverage, measurement error | Moderate | `PARTIALLY_INDIVIDUALIZED` | Later | Low | **RESEARCH_FIRST** |
| Retesting / monitoring intervals | none | When to re-measure | — | — | within-person variation, analytical error, progression model | None registered | — | Not yet | — | **RESEARCH_FIRST** |
| Kidney (APOL1 + eGFR/ACR) | eGFR present | Referral, RAASi | Yes | **ACR absent** | urine ACR | Moderate | — | No | Low | **RESEARCH_FIRST** |
| Lp(a) | none | Add-on lipid therapy | LPA | **absent** | the analyte itself | Moderate | — | No | Low | **RESEARCH_FIRST** |
| Personalized screening from PRS | `_prs_findings` books money | Screening policy A vs B | Yes | n/a | calibrated absolute risk, ancestry gate, policy difference | **None for the decision** | `NOT_SUPPORTABLE` | No | High | **KEEP_NON_MONETIZED** |
| Diagnostic odyssey | correctly not booked | Shorten diagnosis | Yes | n/a | symptoms / HPO terms | n/a on an asymptomatic genome | — | No | — | **KEEP_NON_MONETIZED** |
| Future reanalysis option value | `FUTURE_OPTION` enumerated | Hold WGS for later reinterpretation | Yes | n/a | justified probability distributions | None | — | No | High | **KEEP_NON_MONETIZED** |
| WGS-over-chip marginal VOI | `analyze_real_option` | Upgrade assay | Yes | n/a | `chip_pgx_coverage` uncited | Mixed | — | Scenario only | Medium | **IMPLEMENT_AS_SCENARIO** |
| Shapley attribution of G vs B | none | Split joint value | — | — | a valid joint decision model first | n/a | n/a | n/a | — | **REJECT for now** |

---

## 8. The three strongest, and why these three

Chosen on evidence quality, decision-model validity, use of real GenomeLens
inputs, double-count risk and auditability — not on the size of the number. Two
of the three *reduce or constrain* reported value.

### (1) Re-found EVPI/EVPPI on sourced intervals — retire `_CONFIDENCE_CONC` from VOI

**Decision modeled.** None directly; this makes every downstream information
value defensible and is a hard prerequisite for any EVSI.

**Current inputs.** `econ/params.py` 55 cited intervals; `econ/psa.py`'s existing
sampling discipline.

**Missing inputs.** None.

**Equation.** Unchanged in form —
`EVPI = E_θ[max_a NB(a,θ)] − max_a E_θ[NB(a,θ)]` — but θ is drawn from the
cited `low`/`high` intervals via the `psa.py` route, and any pathway whose
parameters lack citations returns `SCENARIO_ONLY` instead of a number.

**Evidence required.** Already present. The 16 uncited-interval parameters
become explicit scenario bounds rather than silent distributions.

**Overlap risks.** None — replaces a number, adds none.

**EVSI relevant.** Prerequisite. No EVSI should be built until this lands.

**Validation.** Oracle available: for a two-action, single-uncertain-parameter
pathway with a uniform prior on a cited interval, EVPI has a closed form and can
be computed by the same enumeration/quadrature approach used in the Strong
oracle. Mutation-test that swapping a cited interval for a manufactured one
changes the answer and is refused.

**Tests.** EVPI ≥ 0; EVPI ≥ EVPPI(any subset); pathways with uncited parameters
return `SCENARIO_ONLY` and never a dollar figure; the `_CONFIDENCE_CONC`
sensitivity documented at `value_of_information.py:2528` no longer reproduces.

**Disposition: `IMPLEMENT_NOW`.**

#### Delivered — 2026-09-18

`econ/voi_priors.py` (new) resolves each uncertain quantity in a pathway to a
registry parameter and samples it only when `tier != "assumption"` and a
`low`/`high` interval is present. `_finding_nmb` gained a `registry_draw`
route that takes precedence over the legacy `rng` route, so the two spreads can
never be mixed into one number. `analyze_evpi` now runs on that route.
`analyze_evppi` was left alone: it already refuses, correctly, because the only
parameter it can stratify on is willingness-to-pay, and `econ/decision.py::evppi`
already provides genuine two-level EVPPI over registry parameters.

The gate is the repository's own taxonomy rather than a new rule. Across the
registry, `tier == "assumption"` coincides exactly with "interval carries no
citation" — "uncited but not assumption" is empty — and a test now asserts that
alignment holds, since the proxy is only meaningful while it does.

**What the change actually did to the number**

| | |
|---|---|
| EVPI before, manufactured `_CONFIDENCE_CONC` spreads | \$148.5, sd \$2.3 over 25 seeds |
| EVPI after, cited intervals only | \$0.02–\$0.08 depending on interval shape |
| Reported | `0` — every licensed shape rounds to zero, so the rounded figure is shape-invariant; the raw readings are published in `evpi_by_shape` |

EVPI here is a **rare-event quantity**: the decision turns over in roughly two
draws in ten thousand, so at the default few-thousand draws the reading is
determined mainly by whether the tail was sampled at all. The payload therefore
carries a paired Monte Carlo standard error beside each shape reading and an
`evpi_is_resolvable` flag, and at n=1,200 it reports `resolvable: false` rather
than a number. At n=60,000 the readings resolve to pennies with a
standard error of the same order — the exact pair depends on the seed, which is
the point, and is why no figure is published. Publishing a four-decimal figure with no
standard error would have invited precisely the error this change removes —
reading a noise realization as a measurement. The rounded report is `0` in both
cases, so the quantity is simultaneously real, measurable and negligible: three
claims the old payload could not tell apart.

Two payload-shape notes for anyone serializing this result. `evpi_by_shape` is
keyed by shape to a **dict** — `{"evpi", "mcse", "resolvable"}` — not to a bare
float; and `_small_by_threshold` no longer means `evpi < 0.02 * nb_current`. That
0.02 was an unsourced dial of exactly the kind this step removed, and with EVPI
now measured in pennies against a six-figure net benefit it evaluated `True`
unconditionally — deciding nothing while looking like it decided something. It
now means "not separable from zero at this sample size, or zero after rounding",
both computed from quantities already in the payload.

**Coverage is partial, and that is the result.** 27 of 52 decision-relevant
quantities (4 per pathway × 13) carry a citable interval. `qaly` and `coi` are
covered for 12 of 13 pathways; `p_event` for 1 and `rrr` for 2 — that is, the two
quantities that actually decide whether acting beats not acting are the two the
registry barely covers. A near-zero EVPI here therefore means **under-determined,
not robust**, and `decision_robust` stays `None` for that reason rather than the
old one. Pinning a parameter removes decision reversals; it does not rule them out.

**The durable claim is distribution-free.** Net benefit is multilinear and
strictly increasing in each registry quantity, so its extremes over the cited
interval box sit at corners and two evaluations settle sign-stability exactly,
with no distribution assumed: **12 of 13 pathways keep the same recommended
action across their entire cited box; Alzheimer does not.** This is reported
ahead of the dollar figures because the dollar figures are the fragile ones —
they move by a factor of three to four between a beta and a uniform on the *same* interval, and the
registry licenses bounds, not shapes. A point value is published only while every
licensed shape rounds to it; otherwise the payload declares it set-identified and
withholds it.

**Celiac is the sharp finding.** It sits nearest the decision boundary of all 13
(NMB \$33 at point estimate) and is the one pathway with 0 of 4 quantities
carrying a citable interval — it is `SCENARIO_ONLY`. The registry is silent
exactly where the decision is most marginal, and the retired \$148 figure was
produced almost entirely by manufactured spreads on Celiac and Urologic, the two
smallest-NMB pathways. `SCENARIO_ONLY` pathways still contribute their point
value to net benefit, as they should — pinning removes a pathway's *information*
value, not its value — but they contribute nothing to EVPI and are named in the
payload.

**Tests.** `tests/unit/test_voi_registry_priors.py`, 18 tests. The load-bearing
one mutates `_CONFIDENCE_CONC` across 5 / 10 / 1000 and asserts the payload is
byte-identical, with a paired positive control proving the dial still moves the
*legacy* sampler — so the mutation test is checking a live wire, not a dead one.
Sign-stability asserts the measured structure (exactly one unstable pathway, not
"none"), with a positive control that widening a cited interval destabilises a
stable pathway. `0 ≤ EVPPI ≤ EVPI` is checked per quantity using a Jensen gap
paired on a single sample.

**Two predictions in this document were wrong, and are corrected here.** First,
I expected coverage to be so thin that EVPI would be unreportable; it is 27/52,
partial rather than absent, so gating is per-pathway as specified and twelve
pathways keep real numbers. Second, I expected registry-gated EVPI to be exactly
zero; Alzheimer can be driven negative at the joint lower corner of `rrr`, `qaly`
and `coi`, so it is small but positive. Relatedly, every *single*-parameter EVPPI
is zero while EVPI is positive — the decision-relevant uncertainty is irreducibly
joint, and no individual parameter is worth resolving on its own.

**Parked, not fixed here.** `params.draw` clamps draws to `[low, high]` after
deriving the SE from that same interval as a 95% range, so ~5% of draws pile onto
the boundary and shift the sampled mean (−1.16% measured on
`actionable_rrr_alzheimer`). It feeds production `hfe_psa` via
`report_payload.py:106`. Out of scope for this change; raised separately.

### (2) HFE iron overload — the genome × bloodwork joint decision

**Decision modeled.** Given HFE genotype and current iron studies: start
therapeutic phlebotomy, defer, or take no action.

**Current inputs.** C282Y/H63D genotype; ferritin, transferrin saturation, ALT
(the most densely covered analytes in the repository); the generic
`expression_state.py` ladder that already resolves the four states from real
measurements; `value_transition.py`, which already enforces that normal iron
studies *remove* active-management value.

**Missing inputs.** None for the action value.

**Equation.**
`ΔNMB_action = [λ·ΔQALY(phlebotomy | state) − ΔCost(phlebotomy | state)]`
evaluated at the state the measurements resolve, with
`IV_G|B = NMB(best | G,B) − NMB(best | B)` and
`IV_B|G = NMB(best | G,B) − NMB(best | G)` reported as **two conditional
orderings plus the joint value**, with the gap exposed and no split imputed.

**Evidence required.** All three cited with intervals today:
`actionable_rrr_iron_overload` [0.4, 0.9] (Niederau, long-term survival),
`coi_iron_overload` [1e4, 1.2e5] (Adams, hemochromatosis screening),
`qaly_loss_iron_overload` (Sullivan EQ-5D catalog).

**Overlap risks.** Medium and specific: the existing monogenic HFE arm must be
suppressed via `overlap_exclusions` when the joint row books, or the same
phlebotomy benefit is counted twice. This is the single guard to mutation-test.

**EVSI relevant.** Not yet — see (below) the repeat-ferritin question, which is
`RESEARCH_FIRST` for want of a cited within-person variation term. The action
model should land first and is independently useful.

**Validation.** Build the joint decision model as a small enumerated decision
problem (four resolved states × three actions), giving an exact NMB per cell;
verify the ladder's state assignment against the published diagnostic thresholds
already used by `expression_state.py`; mutation-test that swapping the ladder's
state changes the chosen action.

**Tests.** State→action mapping pinned per state; normal iron studies must
produce *zero* active-management value (the `value_transition.py` invariant);
overlap guard fires if the monogenic arm books simultaneously; `IV_G|B + IV_B|G
≠ joint` asserted, so the non-additivity is visible rather than assumed away.

**Disposition: `IMPLEMENT_NOW`.**

#### Delivered — 2026-09-18

`econ/hfe_joint_decision.py` (new) enumerates four expression states × three
actions, prices what the evidence supports, and names a distinct blocker for
every cell it cannot price.

**The spec above was wrong on its central claim, and the correction is the
result.** It said "**Missing inputs.** None for the action value." Two inputs
are missing, and finding the second changed the deliverable.

**What `HfeIronModel` was doing.** Its net benefit is

`p_clinical · (coi + λ·qaly_loss) · rrr · df − surveillance_cost`

and `rrr` is *phlebotomy's* treatment effect — Niederau 1996 measured survival
in patients **treated by phlebotomy**. So the expression books the benefit of
treating while charging only the \$28.84 annual laboratory cost of
surveillance. The treatment's own cost is absent because `phlebotomy_cost` is
`None`. The module names that parameter as unresolved but still publishes
`scenario_range()` and `observed_expression_range()` from it, so those figures
are **upper bounds on net benefit, not estimates of it**, and nothing in the
payload distinguishes the two.

**The fix needs no new evidence.** Set net benefit to zero and solve for the
cost, and the published number *is already the answer*: the most a course of
phlebotomy may cost before management stops paying. Relabelling it removes the
omission without adding an assumption, and a test pins the identity so the claim
stays honest — no new evidence entered, an omission was named.

Because the course length is sourced (Mousavi 2015, PMID 26380265, stratified by
sex and baseline ferritin), the threshold can be stated **per session**, which is
the form a price is actually quoted in:

| | breakeven total | sessions | max \$/session |
|---|---|---|---|
| male, ferritin < 1000 | \$17,835 | 16.0 | **\$1,114.72** |
| male, ferritin > 1000 | \$17,835 | 34.0 | **\$524.57** |
| female, ferritin < 1000 | \$726 | 12.3 | **\$59.02** |
| female, ferritin > 1000 | \$726 | 32.7 | **\$22.20** |

**This is why the module refuses to pool across sex.** The one CPT 99195 figure
the module encountered and rejected — \$87.01, a commercial aggregator — sits
*below* both male thresholds by a factor of 6 to 13 and *above* both female ones.
At population penetrance the decision is comfortable for men and does not clear
for women, so a pooled penetrance would not blur the number, it would change the
recommendation for both groups. The figure is used only to show that the missing
parameter is decision-relevant; it is not adopted as an input.

**Three states are unpriceable, for three different reasons.** Collapsing them
into one "unavailable" flag would imply a single fix where three are needed:

| state | blocked on | what would settle it |
|---|---|---|
| `GENOTYPE_ONLY_UNRESOLVED` | — priced | Allen 2008, 28.4% male / 1.2% female |
| `BIOCHEMICAL_EXPRESSION` | the **probability** | P(organ involvement \| biochemical expression); the effect transfers fine — raised ferritin without organ damage is Niederau's own population |
| `ORGAN_INVOLVEMENT` | the **effect** | Niederau's cohort was explicitly non-cirrhotic and non-diabetic, so its rrr is borrowed from a population that excluded these patients. The probability here is 1.0 by observation |
| `NOT_CURRENTLY_EXPRESSING` | a **third probability** | P(future expression \| currently normal) — not either penetrance rung, and absent from the repository |

**`IV_G|B` and `IV_B|G` are blocked, and the spec's non-additivity test is
withdrawn rather than weakened.** Both conditionals need net benefit under one
input alone, which requires the probability that the other input would have been
obtained anyway. `counterfactual_detection_probability` is `None` on *both* arms,
and `treatment_spec` gives the direction without a magnitude: abnormal iron
studies prompt an iron-overload workup including HFE genotyping with no prior
genomic result, so where the labs are already abnormal the genome largely
confirms what the chemistry had reached. With both conditionals blocked, the
planned `IV_G|B + IV_B|G ≠ joint` test has nothing to assert, so it is dropped.
No proxy is substituted: an imputed split would be a made-up attribution of a
real joint value.

**The spec's "state→action mapping pinned per state" item is withdrawn too.**
It presumed priceable action cells. Every action cell came back `BLOCKED`, so
there is no mapping to pin and manufacturing one would mean inventing the price
this whole change refuses to invent. What the enumeration produced instead is
the *blocker taxonomy* above — which is the more useful object, because it says
which missing item to go and find.

**Normal iron studies retract the threshold rather than zeroing it.** Wired to
`value_transition.py`: the transition is `VALUE_RETRACTED`, not a decrease to
zero, because a zero can be summed into a portfolio total and a retraction
cannot. The test asserts both halves — that the retraction is unbookable and
that a decrease to zero would *stay* bookable, which is why the distinction has
to be made.

**The overlap guard was the item the spec called "the single guard to
mutation-test", and it holds.** Four components book against one
`benefit:hfe_hh1_management`: the surveillance arm, the treatment arm, the
expression ladder, and the legacy mendelian pathway that books \$6,625 alone.
`overlap_claimants()` reads the four real definitions rather than returning the
shared constant four times — which would have agreed with itself whatever the
specs said — and a positive control patches one spec to diverge and asserts the
guard notices.

**Tests.** `tests/unit/test_hfe_joint_decision.py`, 18 tests, including: the
breakeven is unmoved by injecting any phlebotomy price (0, \$87.01, \$5,000);
each of `rrr`, `complication_cost` and `qaly_loss` moves it, so none is
decorative; the male/female ratio recovers Allen's 0.284/0.012 = 23.67 to within the 2-dp rounding on each figure; unknown sex is
refused rather than pooled; the three blockers are asserted to be three distinct
reasons; and no blocked cell ever carries a number.

**Parked, not fixed here.** `scenario_range()` computes over a probability
stand-in of [0.0625, 0.60] while the sourced endpoint is [0.012, 0.284] — the
stand-in exceeds the sourced maximum by 2.1×, so the \$145,545 top of the
published range is not bracketed by the evidence, and the docstring describes
the error in the wrong direction at the high end. Separately, the
`phlebotomy_cost_source` text ends in a duplicated paragraph that misdescribes
the \$87.01 unit price as a "course figure". Both raised as their own tasks;
folding either into this change would have obscured both.

### (3) Cascade — source the one missing parameter

**Decision modeled.** A first-degree relative is offered testing; if positive,
they act.

**Current inputs.** `cascade_value.py` already implements the correct per-link
chain — `P(carrier) = 0.5` (published) × uptake × P(action) × ΔNMB — already
refuses to return a value while any link is unresolved (`unresolved_links()`),
and already provides declared `scenario_range` bounds. This is **not** the
`proband NMB × n relatives` proxy the brief warns about.

**Missing inputs.** Exactly one: `cascade_uptake`, currently `UNSOURCED`.

**Equation.** Already written and correct:
`Σ_r P(carrier_r) × P(uptake_r) × P(action_r) × ΔNMB_r` minus testing,
counseling and confirmation costs.

**Evidence required.** A cited cascade-testing uptake interval. This is a
well-studied quantity with published series; it is the cheapest defensible
expansion in the repository because the machinery is already built and already
validated — one sourced parameter converts an entire pathway from unbookable to
bookable.

**Overlap risks.** Low. Beneficiary is the relative, and
`total_individual_present_value` already refuses cascade rows, so it cannot leak
into the individual headline.

**EVSI relevant.** No. This is action value.

**Validation.** The chain is enumerable, so an exact expected value is available
as an oracle. Family composition must stay declared rather than fabricated —
assert that the number of relatives is an input, never a default.

**Tests.** Unsourced uptake continues to return no value; the sourced version
sits inside the existing declared `scenario_range`; cascade value never enters
the individual arm; the proxy and the proper calculation can never both book.

**Disposition: `IMPLEMENT_NOW`.**

#### Delivered — 2026-09-18 — and the stated task was the wrong one

**Sourcing `cascade_uptake` would have made this model wrong.** Not incomplete —
wrong, by a factor of about two.

`expected_reachable_relatives` is no longer unsourced: it carries 1.33 from Kerr
2017 (PMID 28387827). Verified against the paper's own abstract:

> "For each mutation-positive index case, 1.33 relatives were **tested**,
> resulting overall in a rate of 0.31 tested relatives per tested index case."

The denominator is relatives *tested*. Uptake is already inside that numerator,
and Kerr reports no separate uptake proportion — it does not need to. The chain
nonetheless multiplied by `cascade_uptake` as a required sixth link, so sourcing
one and setting it in good faith would have discounted the arm a second time.

The module's own prose already said this while its arithmetic contradicted it:
the comment beside the figure reads "the observed count of relatives who present
for testing, not the number who are eligible." Producer and consumer disagreed
inside one file.

**Two further corrections to the spec above.** It says "**Missing inputs.**
Exactly one: `cascade_uptake`", and that "one sourced parameter converts an
entire pathway from unbookable to bookable." Three links were unresolved, not
one. Removing the uptake link leaves two — `P(actionable state | relative
carries the variant)` and `value per actionable relative` — so the pathway stays
unbookable either way. The spec also describes family size as unsourced; it was
closed by Kerr before this step began.

**The fix.** `relatives_are_uptake_inclusive` is a property of the *citation*,
not a modeling switch, and lives beside `relatives_source` so the claim and its
evidence cannot drift apart. Setting it together with a usable `cascade_uptake`
raises in `__post_init__` — the same pattern the class already uses to refuse
`beneficiary="individual"` — so the double count is unconstructable rather than
merely unused. `unresolved_links` then drops the uptake link because the source
answered it, not because a flag said so.

`scenario_range()` carried the identical defect wearing different clothes: it
applied a stipulated `uptake=(0.15, 0.70)` band regardless of whether
`cascade_uptake` had ever been set, so the scenario path double-discounted even
while the point estimate was refusing to compute. Its uptake band now defaults
to unity for an uptake-inclusive count, and passing a non-unit band to one
raises.

**The field is not deleted.** It is correct for a pathway whose relatives figure
counts *eligible* rather than tested relatives, and `SETTLE_CONDITIONS` already
specifies what such a figure must report — denominator of relatives invited,
naming the country and contact model, because programs that contact relatives
directly and programs that rely on the proband are not comparable.

**Tests.** `tests/unit/test_cascade_uptake_double_count.py`, 11 tests. The
enumerated oracle the spec promised is in `tests/unit/_cascade_chain_oracle.py`,
importing nothing from `econ`: it brute-forces all 2ⁿ carrier patterns and every
actionable count within each, so it never forms the product being checked, and
an extra multiplicand appears as a constant-factor mismatch. A paired mutation
control confirms the comparison can fail — it reconstructs the double-counted
figure and asserts the model is exactly 2× it at uptake 0.5. Blocker identity is
asserted rather than blocker count, so "fewer blockers" cannot be achieved by
dropping the wrong one.

---

## 10. Parked defects — raised during implementation, not fixed here

Each was found while implementing one of the three opportunities and deliberately
kept out of that change, because folding a second correctness claim into a commit
obscures both. Recorded here as well as raised, so they survive a fresh session.

| # | defect | found during | why it matters |
|---|---|---|---|
| 1 | `econ/params.py::draw` clamps draws to `[low, high]` after deriving the SE from that same interval as a 95% range, so ~5% of draws pile on a boundary and shift the sampled mean (−1.16% measured on `actionable_rrr_alzheimer`) | step 1 | feeds production `hfe_psa` via `report_payload.py:106`; a PSA whose mean does not reproduce the deterministic point estimate fails a standard ISPOR-SMDM reporting check |
| 2 | `HfeIronModel.scenario_range()` computes over p ∈ [0.0625, 0.60] while the sourced endpoint is [0.012, 0.284] — an overestimate at **both** ends, and the docstring describes the high end backwards | step 2 | the published \$145,545 upper figure is not bracketed by the repository's own cited penetrance |
| 3 | `phlebotomy_cost_source` ends in a duplicated paragraph that misdescribes the \$87.01 per-session unit price as a "course figure", contradicting the same paragraph's argument | step 2 | documentation only, no number moves |
| 4 | Four clinical questions remain unresolved: MLH1 rs63750449 and BTD rs80338686 store the GRCh38 reference base as the risk allele; the BRCA1 insertion rs80357906 cannot carry a single-base risk allele; and the REF-orientation guard's category scope is undecided | earlier | these are 6 of the 7 long-standing red tests; they need a clinical decision, not a code change |

Items 1–3 are raised as separate tasks. Item 4 needs the repository owner.

## 11. A pattern in this document, not three unrelated slips

The **Missing inputs** field was wrong in all three implemented opportunities,
and wrong in the same direction each time — it understated what was missing
because it was written from reading each module's *declared* blockers rather
than its arithmetic.

| # | spec said | actually |
|---|---|---|
| 1 | coverage too thin to report EVPI | 27 of 52 quantities licensed; partial, so twelve pathways keep real numbers |
| 2 | "None for the action value" | `phlebotomy_cost` absent while its benefit was booked; three states unpriceable for three different reasons |
| 3 | "Exactly one: `cascade_uptake`" | three links unresolved, and sourcing that one would have double-counted |

The audit's inventory was reliable; its readiness assessment was not. A module
that names a parameter as unresolved has told you what it *knows* it is missing,
which is not the same as what it is missing — the HFE cost and the cascade
double-count were both visible only by reading the expression against its
sources. Any future opportunity assessment in this document should be treated as
a hypothesis to check against the arithmetic, not a finding.

---

## 9. Recommended alongside: one removal

`_prs_findings` should move to `KEEP_NON_MONETIZED` pending a calibrated
absolute-risk model, an ancestry gate and a demonstrated screening-policy
difference. It is the only pathway that books money without naming an action,
and polygenic scores are the least transportable quantity in the report. This
lowers the headline figure, which is the correct direction when the alternative
is a number with no decision behind it.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
