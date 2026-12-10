# Economic integrity + multimodal hardening

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Report against the 21-item deliverable list. **No new clinical citations
were sourced** — no web access — and nothing was invented. Every number below
is measured from this codebase or explicitly labeled synthetic.

---

## 1. Starting baseline (verified, not assumed)

| | |
|---|---|
| HEAD | `605d7a1` |
| working tree | clean |
| ahead of `private/main` | 42 |
| ahead of public | 0 — public push URL is `DISABLED-use-genomelens-public-clone` |
| full suite | **13 failed, 2432 passed, 5 skipped** |
| the 13 | 12 in `test_hereditary_condition_determinism.py`, 1 in `test_curated_source_coverage.py` |

Matches what was reported. Verified before relying on it.

## 2. Canonical `EconomicBenefitIdentity`

`econ/benefit_identity.py`. **Measured first**: across every benefit id
reachable from the spec constructors and the live ledger, `benefit_id` was
already a function of `(arm, beneficiary, mechanism)`. So the contract makes
an existing invariant unbreakable rather than changing the data model.

The declaration is deliberately **one field, not five**:

```
benefit_id  ->  mechanism            declared once, by its producer
mechanism   ->  (arm, beneficiary)   DERIVED from the typed enum
```

`canonical_arm` and `canonical_beneficiary` are **properties, not fields** —
a field could be constructed holding a value that contradicts the mechanism,
which is the bug. Arm and beneficiary therefore have no string to get wrong.

The one remaining way to contradict yourself — declaring one id under two
mechanisms — raises and **names both declaring sites**, because a
first-writer-wins registry is order-dependent and parallel agents have
already shown order is not stable here.

Enforced at construction in `LedgerRow.__post_init__` and
`BenefitClaim.__post_init__`, not at report time: by report time the
contradictory object exists and the site that built it is out of scope.

## 3. Beneficiary / arm drift audit

Full table: [`docs/evidence/IDENTITY-DRIFT-AUDIT.md`](evidence/IDENTITY-DRIFT-AUDIT.md) (663 lines).

**784 distinct benefit ids**, against a first-pass sample of 16 — 768 missed.
The split matters more than the total:

| | count |
|---|---|
| ids whose producer declares arm + beneficiary + mechanism | **22** |
| ids declaring **no mechanism anywhere** | **762** (750 `benefit:ctx:*`, 11 `benefit:hla:*`, 2 literals) |

`benefit_id → (arm, beneficiary, mechanism)` **holds across all 22**, and 9
of those have two or more independent producers that agree — a real test
rather than a tautology. `benefit:hfe_hh1_management` agrees across six
sites. For the other 762 the question cannot yet be asked.

**4 raw beneficiary strings → 4 canonical concepts, 1:1.** No synonym
clusters: a grep for `patient`/`proband`/`self`/`insurer` as beneficiary
values returns nothing, because `ValueMechanism.beneficiary` is a derived
property and most producers never write the string.

## 4. Dedup redesign — and the reachability inversion

**The audit inverted the premise.** All four dedup sites the brief named are
**unreachable from `pipeline.py`**, the only path that writes `report.html`:
`BenefitClaim` is never constructed outside tests, `ValueLedger.add` is
reached only from the frontier tools, `resolve_overlaps`' sole non-test
caller passes `[]`, and `resolve_economic_pathway` has no production caller.

The dedup that **actually runs** is a fifth site,
`econ/health_economics.py`'s `seen_conditions` loop, and it is the weakest:
it keys on the benefit id **alone** — no arm, no beneficiary, no mechanism —
and falls back to a **display string** when no canonical id is declared.

That fallback is the exact mechanism `econ/cross_modal.py` records costing
\$1,560. Removing it would be worse — an undeclared record would then never
dedup at all — so it stays, and every use is now **counted and reported** as
`dedup_keyed_on_display_string` / `n_dedup_display_fallbacks`, with a note
stating that a display key is not an identity.

**So the answer to "should `benefit_id` imply arm/beneficiary" is yes, and
it now does — but the live path does not consult arm or beneficiary at all.**
The typed guard is readiness work for the second-generation engine; the live
path got instrumentation.

## 5. HFE identity cleanup

One pathway owner, one benefit id (`benefit:hfe_hh1_management`), one
beneficiary (`individual`), one current state across all four lab states —
verified in `test_expression_state_multimodal.py`, and the audit found this
id agrees across **six independent producing sites**, the best-attested in
the repo.

Two further id-stability defects found and fixed:

* `core/hla_state.py` interpolated a free-text drug caption raw, producing
  **`benefit:hla:HLA-B*15:02:carbamazepine, oxcarbazepine`** — a production
  identifier containing a comma and a space, which also moves if anyone
  rewords the caption. The drug is now slugified; the **allele is
  deliberately not**, since `HLA-B*57:01` is canonical nomenclature and
  normalizing it would break the id the transport layer already uses.
  `...:abacavir` is unchanged.
* `risk/carrier.py` joined `canonical_ids` without `sorted()`. Sorted at
  source today, so the two agreed — but the id is a dedup key and nothing
  enforced it. Now sorted at the join.

## 6. PREVENT end-to-end audit

Full audit: [`docs/evidence/PREVENT-AUDIT.md`](evidence/PREVENT-AUDIT.md) (842 lines).

`wellness/bloodwork.py:1161` holds **40 coefficients no provenance mechanism
can see**. They were transcribed from the `preventr` R package
(v0.11.0 `sysdata.rda`) rather than Khan et al. *Circulation* 2024 — the
paper they cite — **so they cannot be checked against their own citation**.
The test that validates them was written against that same non-primary
source, which makes it **circular**.

Two measured behaviors reached the dollars:

| behavior | measured |
|---|---|
| **age is protective** on 5.2% of a 15,360-profile plausible covariate grid | identical labs, F, TC 280 / HDL 40 / SBP 160 / eGFR 45, diabetic, smoker: age 30 → **33.6%**, age 79 → **23.2%** |
| **being on a statin raises the estimate** above ~163 mg/dL non-HDL-C, and the econ layer then booked a **larger** statin benefit | statin=0 → 16.975% / \$1,010 avoided; statin=1 → 18.161% / **\$1,081** |

Neither is necessarily a transcription error — PREVENT genuinely carries
negative age interactions, and an observationally estimated `statin` term
genuinely marks a treated high-baseline person. **The defect is that this
repository cannot tell a faithful implementation from a mis-transcribed one,
and booked money either way.**

**Independently reproduced:** the three economic constants had *registered
twins the code did not read*. Zeroing `statin_rrr_primary` in the registry
left the booked avoided cost **unchanged at \$3,895.76** — so the PSA and the
tornado were **structurally blind** to this entire pathway.

## 7. PREVENT qualification decision — **Option B**

Risk display allowed; QALY and dollar booking blocked.
`PREVENT_EVIDENCE_STATE = "UNVERIFIED_IMPLEMENTATION"`.

Chosen on **measured** blast radius, not prediction:

| option | added failures | cost |
|---|---|---|
| A — suppress at source | 2 (both tests *of the removed feature*) | user loses the most clinically useful number on the page |
| **B — display risk, block money** | **1** | one line: `assert "Cardiovascular" in cats` |
| C — synthetic/research mode only | not costed; no such mode exists | new machinery |

B is also the option consistent with existing behavior: **the row is
already silently absent in production whenever eGFR cannot be derived**, so
every downstream consumer already survives it. Verified structurally —
renderers and payload builders *iterate*, totals are `sum()`, and
`not_monetized` is a first-class, already-rendered output.

The three literals are now **lazy registry accessors**, so a registry change
propagates and PSA is no longer blind.

## 8. PREVENT downstream chain

Each link needs its own evidence status; verifying the equation validates
none of the rest. See the queue's **P0-2**. The 7.5% cut is flagged
specifically: it is a **clinical treatment threshold reused as an epistemic
confidence label**, so a higher-risk patient's estimate was labeled *more
trustworthy* than a lower-risk patient's, which does not follow.

## 9 & 10. Modifier composition and precedence — saturation, not a ladder

The brief proposed a precedence ordering. **I did not implement one**,
because a narrower rule gets the required behavior and cannot weaken
refusals elsewhere.

Both composed channels are products, and `Magnitude.__post_init__` requires
every factor finite and `>= 0`:

```
discovery time     t    = base · f₁ · f₂ · …
detection miss     miss = (1 − base) · f₁ · f₂ · …
```

A factor of exactly **0** therefore makes the product 0 for *every*
admissible value of the remaining factors, known or unknown. The channel is
**determined**, and refusing it would refuse to state a value that cannot be
anything else. This is arithmetic, not policy.

| context | discovery time | p(detect) | |
|---|---|---|---|
| baseline | 10.0 | 0.45 | |
| strong family history only | UNSUPPORTED | UNSUPPORTED | **refusal preserved** |
| active diagnosis only | 0.0 | 1.00 | saturated |
| **both** | **0.0** | **1.00** | **determined despite the unknown** |

`test_the_determination_holds_for_EVERY_admissible_unknown_factor` proves it
by quantifying over the unknown factor rather than asserting the rule, and
probes **by construction** — offering candidate factors and keeping the ones
the direction guard accepts — because the admissible range is not what it
looks like: on the detection channel the factor multiplies the *miss*
probability, so "increase detection" needs a factor **below** 1.

## 11. Diagnosis / family-history interaction

An existing test asserted the old refusal and is now updated with the reason.
The resolution is labeled `DETERMINED BY SATURATION` and still **names the
unresolved parameter** — a determined value must not look like an estimated
one.

## 12. Multimodal state audit — four collapses found and closed

An enum can hold two distinct members and still collapse: if every boolean
property puts them in the same bucket, the distinction survives only while
someone remembers to read `status` directly.

**The audit itself had to be fixed first** — `dir()` on an Enum returns only
member names, so a `dir()`-based scan finds zero properties and the whole
audit passes vacuously. `test_the_helper_actually_finds_properties` guards
that.

Four genuine collapses, all the same defect — *nobody asked* indistinguishable
from *asked, and no*:

| enum | collapsed pair | predicate added |
|---|---|---|
| `MedicationStatus` | `NOT_RECORDED` ~ `NEVER_TAKEN` | `is_recorded`, `absence_is_verified` |
| `DiagnosisStatus` | `UNKNOWN` ~ `RULED_OUT` | `is_recorded` |
| `PartnerTestingStatus` | `NOT_RECORDED` ~ `NOT_TESTED` | `is_recorded` |
| `ReproductivePlanning` | `NOT_RECORDED` ~ `NOT_PLANNING` | `is_recorded` |

The last is the sharpest: an unasked question looked like a declined one, so
a carrier finding would have been filed as permanently irrelevant to someone
nobody had spoken to.

## 13. Economic result qualification

`econ/result_qualification.py`. Six levels — REFUSED, UNRESOLVED,
ASSUMPTION_DRIVEN, SYNTHETIC, PARTIALLY_SUPPORTED, EVIDENCE_QUALIFIED —
**derived from the weakest input, never asserted**. There is deliberately no
`qualification=` parameter: a caller who could set it would.

The central rule, tested first: **a result does not become evidence-qualified
because all of its fields are non-null.** A value with no declared inputs is
UNRESOLVED, not qualified. A synthetic run caps every result however good its
inputs. An undeclared transportability caps at PARTIALLY_SUPPORTED — the
Niederau problem. `binding_input` names what is holding each result down.

## 14. Live ledger audit — 12 rows

| check | result |
|---|---|
| contradictory identity | **0** |
| duplicate / split identity | **0** |
| missing provenance on a booked row | **0** |
| booked despite "NOT a valid substitute" | **0** |
| booked despite `unsourced` evidence | **0** |
| rows carrying a genomic incremental value | **3 of 12** |

The three: `benefit:pgx:cyp2c19_clopidogrel` \$73.37,
`benefit:pgx:dpyd_fluoropyrimidine` \$38.91,
`benefit:replace:cyp2c19_clopidogrel` \$4.55. Every other row carries a
*conditional* payoff with an explicit `blocked_reason` and no booked value —
which is the correct shape.

The unverified-risk-equation flag applies to PREVENT, which lives in
`health_economics`, not the ledger.

## 15. Low risk vs low coverage — preserved

Four states intact. Run 03 still classifies **LIMITED** at 0.0 full
coverage, and the headline still carries *"a small figure here does not
indicate a low-risk genome"*. A PREVENT pathway classifies as
`pathway_unresolved` blocked at the **economic** stage — evidence-incomplete,
**not** fully modeled.

## 16. External evidence queue

[`docs/evidence/EXTERNAL-EVIDENCE-QUEUE.md`](evidence/EXTERNAL-EVIDENCE-QUEUE.md).
Nine items, P0–P2, each with module, exact parameter, current fallback,
downstream consequence, source type, and the primary source to verify where
one is already named.

## 17. Multimodal benchmark after the fixes

Run in **two orders**, because saturation changes what is observable.

**Mandate order** (diagnosis before family history) — 0 increases, **1
decrease**, 5 neutral, 0 retractions:

| layer | transition |
|---|---|
| + LABS | pathway_resolved |
| + MEDICATION | pathway_resolved |
| **+ DIAGNOSIS** | **decreased** — lead time 10.0y → 0.0y |
| + FAMILY HISTORY | unchanged — *correctly* inert; the channel is already pinned |
| + REPRODUCTIVE | pathway_resolved |
| + PARTNER NEGATIVE | pathway_resolved |

**Family-history-first order** — 1 increase, **1 decrease**, 4 neutral,
**1 retraction**:

| layer | transition |
|---|---|
| **+ FAMILY HISTORY** | **value_retracted** — 10.0y becomes unstatable |
| **+ DIAGNOSIS** | **value_established** — re-determined at 0.0 by saturation |

Neither order is monotonic. The genome is byte-identical on every row and
each layer moves exactly one modality, both asserted.

## 18. Second-generation readiness — **NOT_READY**

| gate | state |
|---|---|
| identity invariants | **partial** — enforced on the typed sites; the live path keys on id alone and still falls back to a display string for 762 of 784 ids |
| PREVENT evidence | **blocked** — coefficients unverifiable without the primary source |
| result qualification | **built, not wired** — `QualifiedResult` exists; no production path emits one yet |
| modifier precedence | **resolved** — saturation, proved not asserted |

One of four clear. Promotion would ship an engine whose live dedup cannot
see the identity contract the promotion is premised on.

## 19. Tests

**13 failed, 2516 passed, 5 skipped** — the same 13 intentionally-red
genomic tests, unchanged. **+84** from this tranche's baseline of 2432.

| file | n |
|---|---|
| `test_benefit_identity.py` | 19 |
| `test_result_qualification.py` | 16 |
| `test_state_collapse_audit.py` | 15 |
| `test_prevent_gating.py` | 12 |
| `test_live_dedup_identity.py` | 10 |
| `test_modifier_precedence.py` | 9 |
| updates to `test_multimodal_benchmark.py`, `test_discovery_modifiers.py`, `test_health_economics.py` | 3 new |

Every mandate-required regression is present.

## 20. Commits

Ten, all local, all by the main agent per the no-parallel-commit rule. Every
staged diff scanned for DNA (`[ACGT]{12,}`) and personal-file markers; every
scan returned zero.

## 21. Remaining P0 / P1 / P2

**P0**
1. PREVENT coefficients unverifiable against Khan 2024 — monetization
   withheld, risk still displayed.
2. The live dedup keys on id alone and falls back to a display string;
   **762 of 784 ids declare no mechanism**, so the typed contract cannot
   reach them.
3. The 7.5% clinical threshold is still used as a confidence label.

**P1**
4. Survival registry is empty in production; no evidence-qualified ΔLY
   exists.
5. Family-history and diagnosis magnitudes are direction-only.
6. `genomic_incremental_value` null for all PGx states — `real_world_uptake`
   unsourced.
7. `QualifiedResult` is not yet emitted by any production path.
8. Three ids for the abacavir decision; four decisions, nine ids.

**P2**
9. `econ/markov.py` utility desync — a reader of `report.html` sees QALYs
   from two different utility sets in one document.
10. `attribution_v2._simulate` hardcodes `p_well = 1.0`, so a prevalent-disease
    cohort is inexpressible.
11. No behavioral modality; no medication-list completeness assertion; no
    reference ranges for `bmi`/`waist_cm`.

---

# THE SIX QUESTIONS

### CAN ONE BENEFIT ID STILL RESOLVE TO MULTIPLE BENEFICIARY/ARM BUCKETS?
**PARTIALLY.** Not through any typed producer: `LedgerRow` and
`BenefitClaim` raise at construction, arm and beneficiary are derived
properties with no settable field, and a second mechanism for one id raises
naming both sites. But the **live** dedup keys on the id alone and never
consults arm or beneficiary, and **762 of 784 ids declare no mechanism**, so
for 97% of the population the contract has nothing to check. The honest
answer is no through the guarded doors, and the guarded doors are not the
ones production uses.

### CAN UNVERIFIED PREVENT COEFFICIENTS PRODUCE EVIDENCE-QUALIFIED ECONOMICS?
**NO.** Monetization is withheld at source with
`evidence_state = "UNVERIFIED_IMPLEMENTATION"` and `withheld_by_policy =
True`; the row moves to `not_monetized`, a first-class rendered output. The
risk percentage is still shown. The reason names Khan et al. 2024 as the
source to check against. `ResultQualification` maps
`unverified_implementation` to UNRESOLVED, which is not bookable.

### CAN A DEFINITIVE DIAGNOSIS RESOLVE GENOMIC DISCOVERY VALUE EVEN WHEN ANOTHER MODIFIER IS UNKNOWN?
**YES.** Active diagnosis + strong family history resolves to discovery time
**0.0** and detection **1.00** while the family-history magnitude remains
UNSUPPORTED. It is arithmetic, not precedence — a zero factor absorbs a
product whose every factor is constrained finite and non-negative — and it is
proved by quantifying over the unknown factor. Family history **alone** still
refuses, so conservative refusal is not weakened.

### CAN MULTIMODAL CONTEXT BOTH INCREASE AND DECREASE VALUE?
**YES.** Neither benchmark order is monotonic. A known diagnosis takes
genomic lead time 10.0y → 0.0y; a strong family history withdraws a stated
magnitude entirely; a definitive fact then re-establishes it at zero. Across
both orders: 1 increase, 2 decreases, 1 retraction, 9 state-changes with no
value change.

### CAN GENOMELENS STILL DISTINGUISH LOW RISK FROM LOW MODEL COVERAGE?
**YES.** The four states are intact, Run 03 still classifies LIMITED, and
the headline still carries *"a small figure here does not indicate a low-risk
genome."* PREVENT pathways classify as `pathway_unresolved` blocked at the
economic stage rather than as fully modeled — so gating PREVENT removed
value from the total **without** making the genome look lower-risk.

### IS THE SECOND-GENERATION ENGINE READY FOR LIVE DUAL-RUN?
**NO.** One of four gates is clear. Identity invariants hold on the typed
sites but not on the live path; PREVENT is blocked on evidence that needs a
primary source; result qualification is built but wired to nothing. Only
modifier precedence is resolved.

---

**NEXT EXTERNAL EVIDENCE TARGET:**
**Verify the 40 AHA PREVENT 2023 coefficients in `wellness/bloodwork.py:1161`
against the coefficient table in Khan SS et al., *Circulation*
2024;149:430–449** — the only number reaching a user that cannot be checked
at all, the one whose validating test is circular, and the unblocker for the
four economic links downstream of it.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
