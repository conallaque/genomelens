# Payer coverage reality — what is actually reimbursed for genomic testing in the US

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Written 2026-09-16. Read-only on code: nothing in `econ/`, `core/` or `pgx/`
was edited to produce this. No commit, no push.

## Why this document exists

`docs/evidence/opportunities/PAYER-REIMBURSEMENT-SCAN.md` ends with an
explicitly unresolved item:

> whether any coverage determination exists for DTC WGS or the priced
> interventions — no evidence either way in this repo, and the scan did not
> go outside it.

This document goes outside it. The scan established that the engine declares
a **healthcare-sector reference case** (`econ/report_checks.py:88`,
`econ/engine.py:1144-1145,1161`) while feeding it consumer list prices and
cash prices. That is a *monetary-kind* defect. The question this document
answers is one layer beneath it:

> **Is the service reimbursed at all?**

If it is not, then no substitution of `MonetaryKind` fixes the figure, because
there is no program payment to substitute. A modeled benefit for a test no
payer covers is a self-pay claim wearing a payer label.

---

## Status vocabulary — and the rule that keeps it honest

Four statuses, never collapsed:

| Status | Means |
|---|---|
| **COVERED** | A retrievable policy affirmatively covers the service. |
| **COVERED-WITH-CONDITIONS** | Covered only if stated criteria are met (indication, prior testing, phenotype, prior authorization). The conditions are part of the finding. |
| **NOT COVERED** | A retrievable policy affirmatively excludes it, or labels it investigational / not medically necessary. |
| **NO POLICY FOUND** | No retrievable determination either way. |

**The operational rule.** A policy that affirmatively covers *diagnostic*
WES/WGS and is **silent** on asymptomatic screening is `NO POLICY FOUND` for
screening — not `NOT COVERED`. To write `NOT COVERED` anywhere in this
document, a quoted exclusion of general-population screening, asymptomatic
testing, or DTC testing is required. Without that rule the synthesis drifts
into precisely the conflation this repo guards against.

**Every dollar figure carries two labels**: its **price year**, and the
**source's own perspective / monetary kind**. A CLFS amount is Medicare FFS
*program payment*, not "what a payer pays" in general — commercial plans
negotiate off the schedule, not at it.

---

# Part 1 — Internal anchors, audited

These findings need no external evidence. They are arithmetic on numbers
already in the tree, and they are reported first because a document about
invented parameters should audit its own house before citing anyone else's.

## 1.1 DEFECT — `$917.08` for CPT 81418 is a sum of three single-gene codes, cited to a fee schedule

`docs/evidence/ECONOMIC-EVIDENCE-REGISTRY.md:135` asserts:

> US proxy CPT 81418 $917.08 (2025 USD) — a ~7× gap, run as scenario
> … | Fragoulakis 2025; **CMS CLFS** |

From `CLFS_2025` (`econ/attribution_model.py:50-57`):

```
291.36 (81225 CYP2C19) + 450.91 (81226 CYP2D6) + 174.81 = 917.08   exact
```

This is not a transcription of a published rate for panel code 81418. It is a
**constructed sum of three separately-priced single-gene codes, presented as a
panel rate with a fee-schedule citation.**

It is worse than a wrong number, because it is **unauditable by construction**:
`81232` (DPYD), `81335` (TPMT) and `81346` (TYMS) all read `174.81` in the same
table, so the third term has **three equally valid decompositions** and no
reader can recover which codes were summed.

Consequence, and why this is not a footnote: `$917.08` is the numerator of the
registry's **"~7× gap"** against Fragoulakis's €124/patient. The gap claim
inherits the defect. A panel code exists precisely because panel pricing is
*not* the sum of its components — bundling is the point of the code.

> **This is the 65%-invented-parameter defect class appearing inside a document
> written to fix it.**

**What would settle it:** the published CMS Clinical Laboratory Fee Schedule
national limitation amount for CPT 81418, for a stated effective period — or a
finding that 81418 carries no published CLFS rate, which is equally decisive
and would mean the registry line must be withdrawn rather than corrected.
→ Part 2.4.

## 1.2 The repo holds two different prices for CPT 81418, from two source types

| Value | Location | Monetary kind | Price year | Source type |
|---|---|---|---|---|
| **$917.08** | `ECONOMIC-EVIDENCE-REGISTRY.md:135` | asserted "CLFS" | 2025 | **constructed sum** (§1.1) |
| **$898.42** | `econ/cost_utility_registry.py:167-174` | `PROGRAM_PAYMENT` | **2024** | CMS Medicare Physician and Other Practitioners by Geography and Service, national, **n = 12,331** |

They differ by $18.66 — close enough that the coincidence hides the fact that
**only one of them is an observed payment**.

The registry entry is the better number and should displace the other. An
observed mean Part B program payment over 12,331 claims is a stronger basis for
"what payers actually pay" than any fee schedule, because a schedule states an
*allowable* and a claims file states an *outcome*. Its own caveat is already
the right one:

> THREE TO SIX TIMES the $150-$300 test costs the PGx tables assume. Those are
> not Medicare-observed prices.

**And it carries a coverage finding the repo has not yet read off it.**
n = 12,331 paid Medicare claims for CPT 81418 in data year 2024 is **direct
empirical evidence that Medicare pays for multi-gene panel PGx at non-trivial
volume.** Paid-claims counts are stronger evidence of *realized* coverage than
a policy document, because a policy states intent and a claim states what
happened. This constrains how strongly Part 3 can be phrased.

Caveat that must travel with it: the dataset name is the Physician and Other
Practitioners file, so the figure is a **Part B practitioner/supplier-billed**
payment, and `place_of_service=OFFICE`. It is not the CLFS amount and must not
be relabelled as one.

## 1.3 CREDIT — the replacement-cost module is the one built correctly, and it reconciles

`econ/test_substitution.py` is the "replacement cost" arm named in the task's
rigor point 4. It is the strongest economic module audited here, and its
totals reconcile exactly:

| Component | CPT codes | Sum |
|---|---|---|
| Read-level (needs a BAM) | 81226 ($450.91) + 81379 ($335.38) | **$786.29** |
| Callset-level | 81225 ($291.36) + 81227 + 81231 + 81247 + 81335 (4 × $174.81) | **$990.60** |
| Total | 7 assays | **$1,776.89** |

`$990.60` is the callset-only subtotal — which resolves the probe fixture
`substitution_econ={"total_usd": 990.6, "basis": "CLFS"}` at
`core/personal_readiness.py:237` and `tests/unit/test_cross_output_consistency.py:43`.
**It is reproducible from the table and therefore auditable.** `$1,776.89`
matches the module docstring's own `$1,777`. No defect here.

What the module does right, and which the headline VOI arm does not:

- `conditional_on_indication: True` on every return, with the condition stated
  in prose: *"if these assays were clinically indicated, sequencing supplies
  them", not "your genome is worth $1,777"*.
- Refuses non-WGS input outright (`substitution_value:111-125`) rather than
  failing open — contrast `voi.py:1422`, where an `input_type` of `"wes"`
  silently takes the WGS price (`TEST-CHOICE-DECISION-FRAME.md`).
- Reported alongside the cost-utility result and **never added to it**, with
  the double-counting reason stated.
- Separates the part a BAM adds over a callset, so the read-level premium is
  visible rather than assumed.

**But it asks, in its own header, for exactly the verification this document
was commissioned to supply:**

```
_CLFS_TIER = "published_fee_schedule_unverified_transcription"
# UNVERIFIED AGAINST THE CLFS FILE: these rates were reported by a review of
# the schedule effective 2025-04-01 through 2026-03-31 and have not been
# re-read from the source file on this machine.
```

Verification status → Part 2.4.

## 1.4 The avoided-assay credit needs TWO conditions, and the engine enforces one

`econ/attribution_model.py:399-443` credits a sequenced genome with the cost of
an assay it did not have to buy: CPT 81225 ($291.36), 81232 ($174.81),
81335 ($174.81), 81381 ($169.90).

For that credit to be a **payer** saving, both must hold:

1. **Coverage** — the payer would have paid for that assay in that indication.
   A test the patient would have self-funded, or not had at all, produces no
   payer saving when it is avoided. → Part 2 and Part 3.
2. **Substitutability** — a sequence-derived diplotype is *accepted in place of*
   the CLIA single-gene assay. **If a confirmatory assay is still ordered, the
   avoided cost is zero regardless of coverage.**

Condition 2 is the one nothing in the tree enforces, and it collides with this
repo's own evidence. `ECONOMIC-EVIDENCE-REGISTRY.md` records confirmatory
testing as *"a cost, never a benefit"*, citing Tandy-Connor et al.,
*Genet Med* 2018;20:1515 (PMID 29565420) — **40% of DTC raw-data variants were
false positives on clinical-grade retest.** So:

> The avoided-assay credit and the confirmation cost are **the same event
> counted twice with opposite signs.** A finding that requires orthogonal
> confirmation before anyone acts on it cannot simultaneously be credited with
> having replaced the confirming assay.

The weakest case is the **largest credit**. CPT 81226 (CYP2D6, $450.91) is the
biggest single line in both the attribution table and the replacement-cost
table, and CYP2D6 is exactly where short-read WGS is least able to substitute:
whole-gene deletions (*5), duplications (*1xN) and 2D6/2D7 hybrids.
`test_substitution.py` states this correctly as its rationale for
`requires_reads=True` — but `requires_reads` asserts that *reads are necessary*,
not that they are **sufficient**. `docs/evidence/OPPORTUNITY-WGS-PGX.md` still
carries "CYP2D6 structural / CNV" as `UNSOURCED` on every axis, so the
sufficiency claim is **UNSOURCED** in the repo's own ledger.

**What would settle it:** a published concordance study of short-read
WGS-derived CYP2D6 star-allele calls against an orthogonal reference method
(e.g. long-read or TaqMan CNV), reporting per-allele sensitivity including
duplications and hybrids; plus any CLIA/CAP or payer requirement that a
PGx result acted upon be produced by a validated clinical assay.

## 1.5 Two different HLA codes for one construct

| Module | Code | Description | Rate |
|---|---|---|---|
| `econ/attribution_model.py:443` | **81381** | HLA class I typing, one allele, high resolution | $169.90 |
| `econ/test_substitution.py` | **81379** | HLA class I, **complete**, high resolution | $335.38 |

These may be legitimately different scopes — one allele (e.g. `HLA-B*57:01`
alone, the abacavir question) versus complete class I typing. Recorded because
the ~2× spread between them is doing unexamined work in whichever surface reads
each, and because the engine's HLA pathways are single-allele questions
(`HLA-B*57:01`/abacavir, `HLA-B*58:01`, `HLA-A*31:01`, `HLA-B*15:02`), which
argues for 81381 in both places. Not a defect on this evidence; a
reconciliation item.

## 1.6 `TEST_COST` — the replacement-cost price the engine actually ships

`econ/value_of_information.py:47`:

```python
TEST_COST = {"chip": 100.0, "wgs": 300.0}   # consumer chip vs WGS promo
```

Undated, and a **promotional** price by its own comment. `params.py:235-241`
labels it *"market price, not a costed estimate of production"* and registers
`low=200.0, high=999.0` — while `voi.py:2196` subtracts the point value as a
fixed scalar inside every PSA draw, so the largest and most certain cash outlay
is the one parameter the interval does not cover.

A dated market price is required. → Part 5.

---

# Part 2 — Medicare

*Awaiting external evidence.*

## 2.1 The statutory bar on screening — the determinant for every preventive pathway

UNSOURCED pending retrieval. The question: Medicare's "reasonable and
necessary" limitation (Social Security Act §1862(a)(1)(A)) and whether a
*screening* genomic test in an asymptomatic person can be covered absent a
specific statutory benefit category.

This is the single most consequential cell in this document. If screening is
statutorily excluded absent a benefit category, then **every preventive
pathway in the engine has zero Medicare value by construction**, and a
Medicare-anchored figure for a preventive benefit is indefensible regardless
of clinical evidence.

## 2.2 National Coverage Determinations

UNSOURCED pending retrieval. NCD 90.2 (Next Generation Sequencing) — scope,
somatic versus germline, and **whether its germline arm requires a cancer
diagnosis.** That is the discriminating question: if it does, the asymptomatic
preventive pathway has no NCD basis at all.

## 2.3 Local Coverage Determinations / MolDX

UNSOURCED pending retrieval.

## 2.4 Clinical Laboratory Fee Schedule — verification of every internal rate

UNSOURCED pending retrieval. Codes to verify, and the internal values they
must be checked against:

| Code | Internal value | Where asserted |
|---|---|---|
| 81418 | $917.08 / $898.42 | §1.1, §1.2 — **the decisive one** |
| 81225 | $291.36 | `attribution_model`, `test_substitution` |
| 81226 | $450.91 | both |
| 81227 | $174.81 | `test_substitution` |
| 81231 | $174.81 | `test_substitution` |
| 81232 | $174.81 | `attribution_model` |
| 81247 | $174.81 | `test_substitution` |
| 81335 | $174.81 | both |
| 81346 | $174.81 | `attribution_model` |
| 81379 | $335.38 | `test_substitution` |
| 81381 | $169.90 | `attribution_model` |
| 81220 / 81221 | $556.60 / $97.22 | `open_pathway_adjudication.py:303-305` |
| 81415/81416/81417, 81425/81426/81427 | none — **WES/WGS have no price anywhere in the tree** | `TEST-CHOICE-DECISION-FRAME.md` |
| 96040, 99401–99404 | recorded as unpriced / status N | `shared_cost_registry.py:196-209` |

## 2.5 Population mismatch — Medicare rates anchoring a population Medicare does not insure

Independent of any coverage determination, and worth stating plainly because it
is structural rather than evidentiary:

**Medicare insures people 65+ and certain disabled beneficiaries. The engine
models a consumer-sequenced adult** — typically decades younger, and typically
commercially insured or uninsured. Every CLFS-anchored figure in the tree is
therefore a price from a program that **does not insure the modeled person**.

This is a distinct defect from the monetary-kind defect. Using a Medicare rate
as a proxy for a commercial allowed amount is a *defensible, disclosable*
choice; using it while declaring a healthcare-sector reference case for a
40-year-old is a **population** substitution on top of a perspective one. The
two compound.

---

# Part 3 — Commercial payers

*Awaiting external evidence.*

---

# Part 4 — Pharmacogenomics: guidance is not coverage

*Awaiting external evidence.* The structural claim, to be tested:

CPIC issues clinical guidance conditioned on a genotype **already being
available** — it is explicitly not a testing recommendation and not a coverage
statement. Payer policy decides whether the genotype is ever generated at
someone else's expense. **The gap between the two is the finding**, and the
engine currently sits inside that gap: `DRUG_GENE_PATHWAYS`
(`econ/pgx_pathways.py:153-249`) is built on CPIC-grade clinical logic and
priced with CMS-grade dollars, with no object anywhere recording whether the
assay is reimbursable.

Note the engine already does one thing right here, which any finding must not
overstate: every pathway carries a `context_requirement` naming the drug
(`pgx_pathways.py:290-298`), so value is conditional on a live prescribing
decision rather than on the gene. That is structurally the *reactive* case —
which, per §1.2's 12,331 paid claims, is the case most likely to be covered.

---

# Part 5 — Self-pay market price versus reimbursed rate

*Awaiting external evidence.* Required: a dated list price and a dated
promotional price for consumer 30x WGS, to replace the undated `$300` in
`TEST_COST`; the same for a genotyping array against `$100`; and the
self-pay-versus-CLFS spread for PGx panels, where §1.2 already shows an
internal 3–6× inconsistency.

---

# Part 6 — Constraints on realisable value

## 6.1 Coverage with evidence development, prior authorization

*Awaiting external evidence.*

## 6.2 The timing mismatch — why a payer figure legitimately differs from a societal one

A preventive genomic benefit accrues over **decades**: penetrance is lifetime,
and the engine discounts over a lifetime horizon at 3%. A US payer's
relationship with an enrollee lasts a **few years**. A benefit realized in
year 25 accrues to whichever plan holds the member in year 25 — not to the one
that paid for the test in year 0.

This is not an argument that the societal figure is wrong. It is an argument
that **a payer-perspective figure and a societal figure should differ, and that
the difference is a real feature of the US financing structure rather than a
modeling artifact.** A payer-perspective preventive figure computed over a
lifetime horizon is not a payer-perspective figure; it is a societal figure
with a payer label — the same class of error as §1.1, at a different scale.

This cuts in a specific direction the engine should record: it makes the
**PGx** pathways the most defensible payer-perspective content in the tree
(exposure and benefit land inside a plausible enrollment window, conditional on
a live prescribing decision) and the **preventive/penetrance** pathways the
least.

**Deliberately UNSOURCED.** Quantifying the mismatch requires a median
enrollment-tenure figure, and there is no number here because none has been
retrieved. **What would settle it:** a published distribution of continuous
enrollment duration — candidates are the KFF Employer Health Benefits Survey,
MEPS Insurance Component, or CMS Medicare Advantage disenrollment/plan-switching
statistics — each with its own year and population. Per this repo's own rule at
`PAYER-REIMBURSEMENT-SCAN.md` (X2), *"absent is not zero, but absent is also
not 0.7"*: no churn-adjusted figure should be written until that distribution
is in hand.

---

# Part 7 — What this means for the engine

*Completed once Parts 2–6 land.*

---

# UNSOURCED register

| # | Claim that cannot yet be made | What would settle it |
|---|---|---|
| U1 | CPT 81418 published CLFS rate | CMS CLFS file, stated effective period (§1.1) |
| U2 | Every rate in §2.4 | same |
| U3 | Medicare coverage of screening in asymptomatic adults | SSA §1862(a)(1)(A) + benefit-category analysis |
| U4 | NCD 90.2 germline scope | NCD 90.2 current version |
| U5 | WGS-derived CYP2D6 star-allele sufficiency | concordance study vs orthogonal method (§1.4) |
| U6 | Dated market price for consumer 30x WGS | vendor list + promotional price, dated (§1.6) |
| U7 | Enrollment-tenure distribution for churn | KFF EHBS / MEPS-IC / CMS MA statistics (§6.2) |
