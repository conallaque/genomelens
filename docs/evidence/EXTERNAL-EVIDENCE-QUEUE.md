# External evidence queue

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Every blocker in this repository that **cannot be closed by writing code**.
Each needs a primary source read by a human with web access. The point of
this file is to make the next research pass targeted rather than
exploratory: each row names the exact parameter, what currently stands in for
it, and what breaks downstream while it is missing.

Nothing here is a guess at the answer. Where a source is already named in the
codebase, it is named here so it can be **verified** rather than re-found.

Priority key — **P0** produces a wrong or unverifiable number that reaches a
user today · **P1** blocks a claim the product is built to make · **P2**
improves an estimate that is currently honest about its limits.

---

## ~~P0-1 · AHA PREVENT 2023 coefficients~~ — **CLOSED 2026-09-11**

**Resolved. All 40 coefficients verified against the primary source.** Khan
SS et al., *Circulation* 2024;149:430–449, Supplemental Table S12.A, matched
by exact float equality with zero mismatches; the transformation chain
reproduces the worked example in Supplemental Appendix 4 to every printed
digit. Full retrieval log, provenance grading of every source, and the
coefficient table: `docs/evidence/PREVENT-PRIMARY-SOURCE.md`.

Both behaviors this item demanded an explanation for are **properties of the
published equation**, not transcription errors:

* **age protective** on 5.2% of a 15,360-profile grid — PREVENT carries six
  negative age×risk-factor interactions which, on an adverse profile, sum to
  −0.826 against a main age effect of +0.720, for a net age slope of −0.106.
* **statin raising the estimate** above ~163 mg/dL non-HDL-C — the sign flips
  at exactly `−statin / statinNonHdlC`, i.e. 162.5 mg/dL (F) and 164.6 (M).
  The `statin` term is observational and marks a treated high-baseline
  patient.

One genuine discrepancy was found and **fixed**: the mg/dL→mmol/L constant
was `1/38.67` where the paper and the authors' own `AHAprevent` v1.0.0 both
use `×0.02586`. Worst-case impact 1.1×10⁻⁴ percentage points — clinically
nil, but enough to miss the published worked example in its last printed
digit, which is now the repository's regression oracle.

**Monetization remains withheld, for a different reason**, now stated as
`PREVENT_EVIDENCE_STATE = "RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"`. See
P0-2 — verifying the equation did not verify the dollars, and
`econ/prevent_chain.py` measures exactly which links still block.

### Residual gap (not blocking)

The publisher-hosted copy of the supplement has still not been opened. The
workbook used was a vendored copy in a third-party repository, authenticated
four ways — embedded authorship metadata naming a PREVENT co-author with a
three-month pre-publication editing history, sheet structure matching the
captions the paper cites, agreement with the authors' own R package, and
agreement with four reimplementations of unrelated lineage. PMC serves a
proof-of-work bot challenge on the direct download path, which was **not**
solved. A human can close this in one click from
`https://pmc.ncbi.nlm.nih.gov/articles/PMC10910659/` and diff it byte for
byte.

---

## P0-7 · PREVENT downstream economic linkage — the three blocking links

Measured, not asserted: `econ/prevent_chain.py` models the eight links between
a risk percentage and a dollar. After the risk equation was verified, exactly
**three** remain unbookable, and they were **predicted in advance** to remain
so — verifying the equation moved the weakest link and unblocked nothing.

Ranked by live economic impact: all three gate the same withheld figure, so
none is individually more urgent than the others. The chain is worth its
weakest link, so **all three must pass before any PREVENT ΔQALY, ΔCost or NMB
may be booked.**

### P0-7a · risk reclassification — `UNRESOLVED`, and the load-bearing one

| | |
|---|---|
| **module** | `econ/prevent_chain.py` link 2 (`risk_reclassification`) |
| **parameter** | `reclassification_yield` — tier `missing`, no registry entry |
| **current source** | none. **No reclassification analysis exists in this repository.** |
| **current qualification** | `UNRESOLVED` — the chain's weakest link |
| **assumption it rests on** | that a changed percentage changes a decision |
| **downstream effect** | gates everything. If PREVENT moves nobody across a threshold they were not already on the right side of, the entire economic arm is worth **zero** regardless of how good the risk equation is. This is the link that decides whether PREVENT has any economic value at all. |
| **exact evidence needed** | a net-reclassification analysis of PREVENT against the comparator actually in use (PCE, or no formal scoring), reporting the **proportion of patients whose treatment decision changes** — not the NRI statistic alone, which is a discrimination measure and not a decision yield |
| **priority** | **P0** |

### P0-7b · intervention eligibility — `UNRESOLVED`

| | |
|---|---|
| **module** | `econ/prevent_chain.py` link 3 (`intervention_eligibility`) |
| **parameter** | `ascvd_threshold_7_5pct` — tier `missing`, unregistered |
| **current source** | a bare literal. The 7.5% cut is a **guideline choice, not an estimate**, so it is definitional rather than measurable — but it is unregistered, so PSA and the tornado cannot see it and no scenario analysis can vary it. |
| **current qualification** | `UNRESOLVED` |
| **the specific defect** | the same 7.5% was used as a **CONFIDENCE** label as well as a **TREATMENT** threshold. That does not follow: a higher-risk patient's estimate is not more trustworthy than a lower-risk patient's. A clinical threshold reused as an epistemic one. |
| **downstream effect** | determines who is eligible, so it scales the whole arm. Miscast as confidence, it also mislabelled qualification. |
| **exact evidence needed** | none external. This is a **registration and semantics task**: register the threshold as `definitional` with its guideline citation, and delete the confidence reuse. Cheap, and it does not need a literature search. |
| **priority** | **P0**, and the cheapest of the three |

### P0-7c · absolute risk reduction — `ASSUMPTION_DRIVEN`

| | |
|---|---|
| **module** | `econ/prevent_chain.py` link 5 (`absolute_risk_reduction`) |
| **parameter** | `arr_composition` — tier `assumption` |
| **current source** | multiplicative composition, stated as an assumption |
| **current qualification** | `ASSUMPTION_DRIVEN` |
| **assumption it rests on** | that relative and absolute scales compose — i.e. **no effect modification by baseline risk**. A trial-average RRR is not a conditional effect, and applying one at a specific risk level is the step being assumed. |
| **downstream effect** | sets the magnitude of every averted event, hence ΔQALY, ΔCost and NMB. Unlike the two above it produces a number, which is why it is the most dangerous of the three: it looks computed. |
| **exact evidence needed** | either (a) published evidence that statin RRR is constant across baseline risk in primary prevention, which would license the composition, or (b) a risk-stratified RRR. CTT reports subgroup analyses by baseline risk — that is the place to look, and the value must come from the source rather than from this note. |
| **priority** | **P0** |

**Not listed as blockers, and deliberately:** `treatment_effect`, `qaly_effect`,
`cost_effect` and `net_monetary_benefit` are all `PARTIALLY_SUPPORTED` —
sourced and registered, with intervals not propagated into the chain. They are
real gaps and they are not what is stopping the booking.

---

## ~~P0-6 · PREVENT input-domain guards~~ — **CLOSED 2026-09-11**

**Implemented, and the scope was three times larger than this item stated.**
This entry named three constrained inputs (TC, HDL-C, SBP). Reading
`AHAprevent` v1.0.0 found **ten**, plus two facts that guessing would have got
wrong:

* **eGFR** is constrained to `> 0` (`AHA_prevent_equations.R:379`), **not** to
  its 60/90 spline knots. The knots are a functional form, not a domain — an
  eGFR of 15 is in-domain and must be computed.
* **BMI**'s 18.5–40 bound applies **only to the heart-failure model**
  (`:388`). Enforcing it on ASCVD would have refused valid estimates.

Also found: `prevent_ascvd_10yr` normalized sex with `(sex or "").upper()[:1]`,
so `"Fnord"` became `"F"` and was silently scored as female. A prefix match on
an unrecognized token is a guess wearing a normalization's clothes.

Now in `econ/prevent_domain.py`, every bound carrying the source line it came
from, with refusal rather than clipping — nothing is extrapolated or replaced
by a boundary value, because the published source specifies no such handling.
Refusals carry a **typed** reason (`missing` / `unknown` / `out_of_domain` /
`invalid_type` / `biologically_impossible`) and name the offending field and
value. 40 tests in `tests/unit/test_prevent_domain.py`.

The two tests that previously RECORDED the gap — asserting out-of-domain input
was computed rather than refused — have been flipped, which is what they were
written for.

---

## P0-6-HISTORICAL · the original entry, kept for the record

| | |
|---|---|
| **module** | `wellness/bloodwork.py::prevent_ascvd_10yr` |
| **parameter** | not a parameter — the applicability domain of the published model |
| **why required** | Khan et al. fitted on adults aged 30–79 with total cholesterol 130–320 mg/dL, HDL-C 20–100 mg/dL and SBP 90–200 mmHg. The authors' own `AHAprevent` v1.0.0 returns `NA` outside every one of those ranges (`AHA_prevent_equations.R:355-372`). |
| **current behavior** | Measured, not assumed: this repository computes a number for all of them. The age bound is checked at the call site only; the three biomarker bounds are unguarded anywhere. Pinned as current behavior by `test_out_of_range_biomarkers_are_currently_unguarded`. |
| **downstream consequence** | A verified equation extrapolated outside its derivation cohort is still an extrapolation, and it is currently indistinguishable in the output from an in-domain estimate. |
| **source type needed** | None — the ranges are published and already retrieved. This is a code decision, not an evidence gap. |
| **priority** | **P0**, and cheap |

Deliberately not bundled with the coefficient fix: adding guards changes live
output from a number to a refusal, which is a behavior change on the risk
display path and belongs in its own commit with its own tests.

**Also circular and must be replaced:** the test that validates these
coefficients was written against the *same non-primary source*, so it cannot
detect a transcription error inherited from it.

## P0-2 · The PREVENT economic chain, link by link

Verifying the risk equation does **not** validate the chain hanging off it.
Each link needs its own source:

```
risk equation → risk reclassification → intervention eligibility →
treatment effect → absolute risk reduction → QALY effect → economic effect
```

| link | current basis | needed |
|---|---|---|
| treatment effect | `statin_rrr_primary` 0.27, published (CTT) | confirmation the RRR applies **at the risk level being multiplied**, not as a cohort average |
| event cost | `coi_mace` \$85,000, derived | whether it is **incremental** or total, and its currency year |
| QALY effect | `qaly_loss_mace` 1.5, derived | the horizon it is stated over, against this model's 10-year window |
| confidence label | `"high" if risk >= 7.5` | **remove or re-derive.** 7.5% is a *clinical treatment threshold* reused as an *epistemic* one, so a higher-risk patient's estimate is labeled more trustworthy than a lower-risk patient's, which does not follow |

## P1-1 · Survival evidence — the registry is empty

`econ/survival_evidence.py::registry_size()` is **0** in production; only
test files call `register`. `EVENT_INCIDENCE` is a declared measure type with
zero registrations. This is "start the registry", not "add a row".

Per `docs/evidence/first-dly-pathway-manifest.md`, `post_event_mortality` is
missing for all four candidate pathways, and
`intervention_effect_on_mortality` is missing or unsuitable for three of the
four.

| pathway | missing | source type | priority |
|---|---|---|---|
| **Lynch / MMR** | penetrance by gene+age+sex (population-based, not clinic-ascertained); age-specific CRC hazard in carriers; CRC mortality **by stage at diagnosis**; mortality reduction from surveillance **distinct from incidence reduction**; usual-care stage distribution | prospective or registry-linked cohort; the mechanism is **stage shift**, so a stage-structured model is also needed — the current three-state well/event/dead cannot express it | **P1** |
| **HFE** | biochemical→clinical penetrance in an unselected population; post-event mortality | population cohort. `actionable_rrr_iron_overload` (0.70, derived, Niederau 1996, PMID:8613000) is survival normalization in a **clinically ascertained** cohort — the ascertainment critique this repo already makes of its own sources | P1 |
| **BRCA / RRSO** | mortality effect of risk-reducing surgery | `brca2_penetrance_population` is published and population-based (Kuchenbaecker 2017, PMID:28632866) — the right shape. Penetrance alone builds nothing | P1 |
| **FH / LDLR** | a **mortality** endpoint | `statin_rrr_primary` is published (CTT, PMID:22607822) but its endpoint is **major vascular events, not mortality**. Substituting one for the other is the precise error the manifest exists to prevent | P2 — the repo separately declares this pathway LAB_DECISIVE, so genomic attribution is near zero regardless |

## P1-2 · Family-history magnitudes

`econ/discovery_modifiers.py` produces the **direction** (usual-care
discovery sooner, detection more likely) and refuses the magnitude. Five
parameters, **per strength tier** — referral criteria differ, so the tiers
are not interchangeable:

1. `usual_care_detection_probability_given_referral_threshold_family_history`
2. `usual_care_time_to_detection_ratio_given_referral_threshold_family_history`
3. the MODERATE analogues of 1–2 (one first-degree relative, any age)
4. the WEAK analogues (second/third-degree only)
5. `residual_familial_risk_beyond_genotype_given_*` — residual RR **after
   conditioning on measured genotype**

*Source type:* prospective or registry-linked cohorts of referral-threshold
pedigrees **without** genomic testing, against matched no-family-history
controls; time-to-diagnosis as an AFT or median ratio. **Priority P1.**

## P1-3 · Diagnosis-status counterfactuals

Needed to quantify what is currently direction-only:

* `usual_care_time_to_rediscovery_after_resolved_diagnosis`
* `usual_care_time_to_diagnosis_during_an_open_workup` +
  `usual_care_workup_closure_probability`
* `usual_care_probability_of_reinvestigation_after_a_negative_workup` —
  this one settles a **sign**, not merely a magnitude
* `starting_state_distribution_in_prevalent_active_disease`

**Not a study:** `diagnosis_status.tense_unrecorded` is a record query —
resolve the tense in the source system.

## P1-4 · PGx quantitative counterfactual inputs

`genomic_incremental_value` is null for CYP2C19/clopidogrel in **every**
medication state, because `CLOPIDOGREL_COUNTERFACTUAL.real_world_uptake` is
UNSOURCED — only a 0–78% span exists.

**Needed:** a national or health-system CYP2C19 pre-prescription genotyping
rate for clopidogrel. Until then, claiming the total would assert that usual
care never genotypes, which the registry explicitly declines to claim.

Also: `CLOPIDOGREL_TRIGGER` models a **first** MI and its own note excludes
recurrent MI, so nothing prices retrospective explanation for a patient with
past exposure.

## P2-1 · An absolute-risk equation this repo may register

`econ/absolute_risk_bridge.py` refuses because **no** registered baseline is
conditioned on a vital sign and **no** coefficient vector is registered.

Needed: a calibrated equation with its coefficient source, calibration
cohort and horizon, **plus** an external validation for the population this
product serves; an age/sex-stratified baseline incidence registered as a
`SurvivalParam` with `measure_type=event_incidence`; and a transportable
baseline for the relative-risk route.

## P2-2 · Reproductive residual risk

`PartnerTestingStatus.NEGATIVE_ON_PANEL` reduces residual risk and cannot
eliminate it. The posterior is REFUSED because **no panel detection rate is
registered anywhere**. What survives without a source is arithmetic: a
negative cannot raise a carrier probability, so the prior (0.04 for CFTR,
registered) is a strict upper bound.

**Needed:** detection rate / analytical sensitivity for the specific panel,
from the laboratory's own validation. An **unnamed** panel cannot support a
residual-risk figure at all.

## P2-3 · Reference ranges and a missing modality

* `bmi` and `waist_cm` are in `VITAL_KINDS` but have **no reference range**
  in `wellness/bloodwork.py`'s catalog, so their interpretation is `None`.
* **No behavioral modality exists** (smoking status, pack-years, quit
  date). Smoking is currently proxied from the diagnosis list, and the proxy
  announces itself.
* No **medication-list completeness assertion**, so a negative medication
  list can never be a usable negative.

## P2-4 · `econ/markov.py` utility desync

`utility_well` 0.90 against registry `utility_healthy` 0.85;
`utility_disease` 0.68 against `utility_post_event` 0.70; trapezoidal
half-cycle correction against the registry's Simpson's 1/3.

**Not an external-evidence item** — the registry already holds the right
values and the fix is a code change. Listed because the legacy cross-check
still renders, so **a reader of `report.html` currently sees QALYs computed
from two different utility sets in one document.**

---

## Ordering for the next web-enabled pass

1. ~~**P0-1**~~ — **done.** Verified against Khan 2024; see above. It did
   **not** unblock P0-2, which is the useful finding: the four economic
   links were never waiting on the equation.
2. **P0-2** — the four economic links, in particular deleting or re-deriving
   the 7.5% confidence label.
3. **P1-1 Lynch** — the strongest real-world mortality literature of any
   candidate pathway, and the codebase contains none of it. It is the
   shortest credible route to the **first evidence-qualified ΔLY**.
4. **P1-4** — one number (the CYP2C19 testing rate) unblocks genomic
   attribution on the one PGx pathway with genuine genomic-first value.
