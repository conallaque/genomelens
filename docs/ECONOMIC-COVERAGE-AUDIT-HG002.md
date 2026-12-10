# Economic coverage audit — HG002

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Question asked:** find every dollar/QALY/cost consequence the evidence allows,
and make the engine prove why anything left unvalued cannot yet be valued.

**Answer, up front:** the binding constraint is not unimplemented evidence. All
five currently-standardized pathways apply the *same two assumption-tier
defaults*, differing only in event probability. Expanding coverage on that
machinery would multiply the model's single most influential assumption across
ten more findings — a larger headline number and a less defensible one. The
defensible move is to disclose that dependence and to raise pathways out of it
one at a time with derived, sourced effects.

Input: HG002 / NA24385, GIAB v4.2.1 truth set, GRCh38, callable-region mask
enabled. Engine commit `3c3f759`.

---

## The central finding

The canonical value for each pathway is computed at
`econ/health_economics.py:2788` as:

```
cases        = baseline_event_probability x actionable_rrr
cost_averted = cases x <pathway cost-of-illness>
qaly_gain    = cases x <pathway QALY loss>
```

So each figure multiplies a **pathway-specific** cost-of-illness anchor by two
**generic** terms. The tiers, read from the registry rather than inferred:

| Parameter | Value | Tier | Scope |
|---|---|---|---|
| `coi_depression`, `qaly_loss_depression` | — | **derived** | pathway-specific |
| `coi_parkinsons`, `qaly_loss_parkinsons` | — | **derived** | pathway-specific |
| `coi_celiac`, `qaly_loss_celiac` | — | assumption | pathway-specific |
| `penetrance_celiac_given_dq` | — | assumption | pathway-specific override |
| `baseline_event_probability` | — | **assumption** | generic, all pathways |
| `actionable_rrr` | 0.30 | **assumption** | generic, all pathways |
| `intervention_cost_standard` | $500 | **assumption** | generic, all pathways |

`actionable_rrr` carries a documented rationale — "chosen to sit near the
measured statin primary-prevention effect (0.27)" — and is varied in PSA over
0.03–0.35. `intervention_cost_standard` carries a `scope_citation` to the CMS
Physician Fee Schedule with an honest `scope_note` recording that the link is a
search tool, not a rate.

**The resolution of the provenance question.** The blank `provenance_tier` and
empty `sources` observed in the output records are a **propagation defect**, not
absent evidence: `report/payload.py:881` reads a `provenance_tier` key that the
canonical record never writes. The parameters themselves are registered, tiered
and documented.

So these are **explicit, disclosed model assumptions** — not anonymous
fallbacks and not placeholders. The correct characterization is:

> Each canonical pathway anchors its **magnitude** in an evidence-derived
> cost-of-illness estimate (3 of 5 pathways) and its **attribution** — how much
> of that burden acting on the genome actually averts — in a generic,
> documented, PSA-varied assumption of 0.30.

**Consequence for the audit's objective.** Because the effect size is generic
and assumption-tier, routing the other ten PGx and risk records through the
same calculation would multiply the model's single most influential assumption
across ten more findings: a larger headline and a weaker claim. That is the
trade the instruction prohibits. What the result *does* justify is:

1. propagating parameter provenance into every canonical record, so the
   dependence is visible rather than blank;
2. labeling each pathway evidence-anchored or default-dependent;
3. disclosing the split in the public headline instead of presenting one
   undifferentiated "canonical NMB".

All three are implemented — see §H.

### The codebase already shows what a fully derived pathway costs

`econ/hfe_iron_pathways.py` carries `actionable_rrr_iron_overload = 0.70`,
**tier `derived`**, sourced to Niederau's long-term survival cohort and scoped
to phlebotomy begun before cirrhosis or diabetes. It decomposes genotype →
biochemical expression → clinical involvement rather than collapsing three
penetrances into one number.

And it still **refuses to emit a point estimate**, because two of its
parameters cannot be sourced. One properly derived pathway, and it declines to
produce a dollar figure. That is the price of replacing `actionable_rrr` with
pathway-specific evidence, per pathway.

## A. Disposition of all 22 HG002 records

Dispositions use the requested taxonomy. `MONETIZABLE_NOW` is reserved for
records that could be valued on *sourced, derived* parameters — not on the
generic assumption.

| # | Finding | Gene | Canonical | Route | Disposition | Why |
|---|---|---|---|---|---|---|
| 1 | OPRM1 A118G — opioid/naltrexone response | OPRM1 | **$683** | `neurochem:oprm1` | **SCENARIO_ONLY** (currently valued) | Valued, but on `actionable_rrr` 0.30 + $500 default; low confidence; no sources recorded |
| 2 | LRRK2 G2019S — Parkinson's early intervention | LRRK2 | **$539** | `metal:lrrk2` | **SCENARIO_ONLY** (currently valued) | Same defaults. No disease-modifying therapy exists for PD; "early intervention" benefit is not trial-supported |
| 3 | COMT Val158Met — psychiatric medication | COMT | **$302** | `neurochem:comt` | **SCENARIO_ONLY** (currently valued) | Same defaults. CPIC assigns COMT no prescribing actionability |
| 4 | Celiac-permissive HLA haplotype (DQ2.5/DQ8) | HLA-DQA1/DQB1 | **−$65** | `haplotype:…:celiac` | **CONDITIONAL_MONETIZATION** | Only moderate-confidence record. Negative: serology cost exceeds modeled benefit at 3% event probability. Honest negative |
| 5 | Vitamin B12 status — deficiency prevention | — | **−$220** | `wellness_trait:nutrition` | **CONDITIONAL_MONETIZATION** | Negative on the same defaults; a wellness trait carrying a dollar figure at all is the weakest of the five |
| 6 | COMT worrier (legacy) | — | legacy $4,170 | `unkeyed:…` | **REFUSE (as headline)** | Legacy-curated, unreconciled with parametric; 13.8× the canonical COMT figure for the same variant |
| 7 | Wellness genetics (1 pooled finding) | — | legacy $1,767 | `unkeyed:…` | **REFUSE (as headline)** | Same; pooled and unkeyed |
| 8 | NAT2 slow acetylator — occupational cancer | NAT2 | — | `detox:nat2` | **NEEDS_MORE_EVIDENCE** | Awareness only. No intervention changes occupational exposure by genotype |
| 9 | CYP2D6 IM (codeine / antidepressants) | CYP2D6 | — | `pgx:cyp2d6:codeine…` | **CONDITIONAL_MONETIZATION** | CPIC-actionable and the strongest unvalued candidate — but conditional on an actual prescription; see §Undervaluation |
| 10 | Elevated type-2-diabetes polygenic risk | — | — | `prs:type_2_diabetes` | **NEEDS_MORE_EVIDENCE** | PRS-guided prevention has no trial showing incremental benefit over standard risk scoring |
| 11 | VKORC1 high warfarin sensitivity | VKORC1 | — | `pgx:vkorc1:warfarin:bleeding` | **CONDITIONAL_MONETIZATION** | Genuine CEA literature exists (warfarin PGx) — conditional on warfarin initiation, which this input cannot establish |
| 12 | CYP3A5 non-expressor (tacrolimus) | CYP3A5 | — | `pgx:cyp3a5:tacrolimus…` | **CONDITIONAL_MONETIZATION** | Applies only to transplant recipients. Population gate fails for an unselected genome |
| 13 | PTPN22 R620W — autoimmune awareness | PTPN22 | — | `carrier:ptpn22:…` | **REFUSE** | Engine: "identity is identity_conflict: the biological event this would value is not established" |
| 14 | Celiac susceptibility (second allele) | HLA-DQB1 | — | `carrier:hla_dqb1:…` | **NOT_ECONOMICALLY_APPLICABLE** (correctly blocked) | Engine: "pathway is owned by the 'gut' route; the 'carrier' route may report this finding but must not value it a second time" — **double-count protection working**; record 4 already prices this condition |
| 15 | OPRM1 — opioid-response variant | OPRM1 | — | `addiction:oprm1` | **NOT_ECONOMICALLY_APPLICABLE** | Same variant as record 1 under a second route. Valuing it would double-count |
| 16 | CRHR1 — stress-axis variant | CRHR1 | — | `addiction:crhr1` | **NEEDS_MORE_EVIDENCE** | No established management change |
| 17 | CYP2C19 — amitriptyline | CYP2C19 | — | `pgx:cyp2c19` | **CONDITIONAL_MONETIZATION** | Top-prescribed panel, awareness-only; conditional on prescription |
| 18 | CYP2D6 — atomoxetine | CYP2D6 | — | `pgx:cyp2d6` | **NOT_ECONOMICALLY_APPLICABLE** | Overlaps record 9 (same gene, different drug); pricing both risks double-counting the same diplotype |
| 19 | CYP3A5 — tacrolimus | CYP3A5 | — | `pgx:cyp3a5` | **NOT_ECONOMICALLY_APPLICABLE** | Same gene **and same drug** as record 12 |
| 20 | CYP2C9 — warfarin | CYP2C9 | — | `pgx:cyp2c9` | **CONDITIONAL_MONETIZATION** | Pairs with VKORC1 for warfarin dosing; conditional on initiation |
| 21 | VKORC1 — warfarin sodium | VKORC1 | — | `pgx:vkorc1` | **NOT_ECONOMICALLY_APPLICABLE** | Same gene and drug as record 11 |
| 22 | Reproductive genetics — 2 carrier conditions | — | — | (unkeyed) | **REPRODUCTIVE_ONLY** | Engine: "valuing one would price a prospective child and embed one set of reproductive preferences as if it were universal." Testing cost shown; benefit deliberately withheld |

---

## B. Why the 15 unmonetized records are not monetized

Twelve of fifteen share one reason verbatim:

> "No second, curated dollar figure is published for this finding. The curated
> per-condition model is not reconciled with the parametric one — where both
> can be computed **they disagree by two to three orders of magnitude** — so
> the parametric figure is the report's answer, and where that is absent no
> figure is invented."

Records 8, 9, 10, 11, 12, 15, 16, 17, 18, 19, 20, 21.

The remaining three carry specific policy reasons: identity conflict (13),
route ownership / double-count protection (14), and the reproductive ethical
refusal (22).

All fifteen carry `is_hypothetical_or_awareness = True` with
`qaly = 0.0, cost_averted = 0.0, intervention_cost = 0.0` — they hold **no
economic inputs at all**, so there is nothing to monetize without constructing
new parameters.

## C. Gap attribution (the requested A–G classification)

| Cause | Records | Count |
|---|---|---|
| **B. Evidence exists but not implemented** — curated↔parametric reconciliation gap | 8, 9, 10, 11, 12, 15, 16, 17, 18, 19, 20, 21 | 12 |
| **C. Population/indication applicability fails** | 12, 19 (transplant-only); 9, 11, 17, 20 (require a prescription) | 6 (overlapping) |
| **F. Double-count protection correctly blocks** | 14, 15, 18, 19, 21 | 5 |
| **D. Belongs in a separate arm** | 22 (reproductive) | 1 |
| **A. Economics genuinely do not exist** | 8, 10, 13, 16 | 4 |
| **G. Real wiring gap** | none identified | 0 |

The headline gap — 22 records, 5 canonical pathways — is **not** a wiring
failure. It is the reconciliation gap (B) plus correct indication gating (C)
and correct double-count suppression (F).

## D. What was NOT implemented, and why that is the finding

Five records are genuinely CPIC-actionable pharmacogenomics with real
cost-effectiveness literature: CYP2D6 (9), VKORC1 (11), CYP2C19 (17), CYP2C9
(20), and the CYP3A5 transplant pathway (12). Warfarin pharmacogenomics in
particular has a substantial published CEA base.

They remain unvalued because **every one is conditional on a prescription or a
clinical indication that a genome alone cannot establish.** HG002 is an
unselected reference genome with no medication list and no transplant status.
Valuing "what CYP2C9/VKORC1 guidance would be worth *if* this person started
warfarin" produces a conditional expectation, not a genome-specific result, and
folding it into the canonical total would misrepresent a conditional as
realized value.

The defensible route for these is a **conditional/scenario arm** reported
separately with its trigger stated — not inclusion in the canonical NMB. That
is an implementation this audit recommends and deliberately does not ship
inside the same total.

## E. Undervaluation and overvaluation found

**Overvaluation — two instances, both material:**

1. **Legacy COMT $4,170 vs canonical COMT $302 for the same variant** — a 13.8×
   disagreement between two routes pricing one finding. The legacy figure is
   the larger and is the one that reached the public sheet's headline for
   months. Already mitigated by scope disclosure; the underlying
   non-reconciliation stands.
2. **Wellness and low-confidence records carry dollar figures at all.** Four of
   five canonical pathways are `low` confidence, and Vitamin B12 status — a
   wellness trait — carries a $220 magnitude. The strongest evidence in the set
   (moderate-confidence Celiac) produces the *smallest* absolute figure.

**Undervaluation — one confirmed, and it is not fixable here:**

The conditional PGx pathways above are worth more than $0 in expectation. But
the honest representation is a separate conditional arm, not a larger canonical
total. Recording this as "undervaluation" without that distinction would be the
error this audit exists to avoid.

**No evidence-supported increase to any existing value was identified.**

## F. Coverage taxonomy (mathematically reconciled)

Replacing "2 of 22" with a denominator that actually explains itself. Each
record appears in exactly one class:

```
22 modeled economic records for HG002

  5  standardized canonical pathways      -> reach the canonical total ($1,239)
       of which 4 are low-confidence and all 5 rest on assumption-tier
       effect size (0.30) and intervention cost ($500)
  2  legacy-curated only                  -> unreconciled; not the headline
  6  conditional on prescription/indication -> real evidence, wrong denominator
                                              for an unselected genome
  5  blocked by double-count protection    -> already priced by another route
  1  reproductive, deliberately unmonetized
  3  no established economic pathway
 ---
  22
```

`5 + 2 + 6 + 5 + 1 + 3 = 22`.

Public phrasing: *"GenomeLens economically characterizes 5 of 22 modeled
records for this genome as standardized pathways, values 2 more only in a
narrow legacy subset, identifies 6 as conditional on a clinical indication this
input cannot establish, suppresses 5 as already priced elsewhere, and refuses 4
outright."*

## G. Recommended next work, in priority order

1. **Raise the five canonical pathways out of assumption-tier.** Derive
   per-pathway effect sizes and intervention costs, following the
   `actionable_rrr_iron_overload` precedent. Until then the canonical total is
   an assumption applied five times, and the report should say so.
2. **Build the conditional PGx arm** — separately reported, trigger stated,
   never summed into the canonical total.
3. **Reconcile or retire the curated per-condition model.** A second pricing
   route disagreeing by 2–3 orders of magnitude is the root cause of 12 of the
   15 non-monetizations.
4. Do **not** expand canonical coverage using `actionable_rrr`.

## What this audit did not do

It did not add a dollar figure to any record. That is the result, not an
omission: every unvalued record now has a stated reason, and the valued ones
have a disclosed dependence they did not previously carry.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
