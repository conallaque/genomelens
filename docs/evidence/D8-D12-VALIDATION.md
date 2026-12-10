# D8–D12 validation pass

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-14. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Five gates, each decided independently. The headline result is that
**no pathway passes all six** dimensions, and the best reaches four.
That is the honest state of this evidence base, and it was previously
invisible because several of these gates did not exist and one was
derived from another.

---

## D8 — attribution independence

**Before.** Attribution was computed from the comparator: the same
boolean fed both dimensions, so they were perfectly collinear.

**Defect.** Attribution could never fail while a comparator held. That
is exactly backwards. Attribution is the dimension that fails *while*
the comparator is valid and the quantity is genuinely incremental —
because usual care often reaches the same management by another route,
and reaches it in time.

**Fix.** `AttributionDecision` with five states, keyed on the economic
pathway and decided from **timing**: when genomic information arrives,
when usual care would learn the same thing, and whether that gap falls
before or after the preventable event.

**Effect.** {"ESTABLISHED": 1, "PARTIAL": 2, "REFUTED": 3, "UNESTABLISHED": 1}

The decisive case is transplant dosing: **management changes and the
outcome does not.** Therapeutic monitoring corrects exposure within
days, so the genotype advances the same correction by a margin two
trials and a cohort found does not reach rejection. That row was
previously indistinguishable from one where the genotype does the work.

A refusal never generalizes across pathways sharing a gene.

---

## D9 — comparator admissibility

**Before.** A registry hit qualified whatever the pathway reported. One
lookup branch had a genre check and the other had none.

**Defect.** A null trial and a societal-perspective twenty-week study
were both positioned to certify positive figures.

**Fix.** Twelve dimensions, eleven statuses, and a hard split between
what a price adjustment can fix and what it cannot. A null result is
decided first — it has not measured a difference and cannot certify one.

**Effect.** {"DIFFERENT_POPULATION": 2, "NULL_RESULT": 2, "NON_TRANSFERABLE": 1, "NOT_COMPARABLE": 1, "DIFFERENT_COMPARATOR": 1}

**Arms that may promote the strongest qualification: 0.**

---

## D10 — transportability

**Before.** Published was treated as applicable.

**Fix.** `TransportabilityDecision` separating rebasable dimensions
(price year, currency, fee schedule) from structural ones (comparator,
denominator, outcome, population, perspective, horizon). Calling the
second kind a rebasing is how a different model gets presented as the
same model in other units.

**Note.** `REBASABLE` is not `DIRECT`. The screening evaluation's price
year is unstated, so the adjustment cannot be performed — let alone
validated — and it does not promote.

---

## D11 — precision

**Before.** A point estimate arrived as a number with a citation,
whatever its interval.

**Fix.** Three questions asked separately: does the interval cross the
null, can plausible uncertainty reverse the economic direction, and how
many events is it built on.

**Effect.** {"CROSSES_NULL": 2, "WIDE_BUT_DIRECTIONAL": 2, "TIGHT": 1}

Two findings worth stating. The anticoagulation bleeding estimate rests
on **two events against eight** — dramatic ratio, ten events total, and
the fragility does not show in the ratio. And the thiopurine economic
evaluation's corners span **−$1,469 to +$1,682**: its sign can change
under its own published intervals, so it is not robust whatever its
center says.

A wide interval that still excludes the null is reported as supporting a
**direction and not a magnitude**, which is more useful than refusing.

---

## D12 — harm completeness

**Before.** The schema had one event class per pathway. No field for a
countervailing harm, a second event, a drug-cost differential,
monitoring or switching. Ten of ten were one-sided **by construction**,
so their deltas were upper bounds and no amount of parameter sourcing
could have fixed it.

**Fix.** Multiple `Outcome` entries per pathway with an explicit
direction, and a completeness gate.

**Effect.** {"MODEL_ONE_SIDED": 5, "MODEL_COMPLETE": 1}

The clearest case: escalating antiplatelet therapy reduces ischemic
events and **raises** bleeding — the trial's bleeding hazard ratio moved
the wrong way at 1.22. Pricing only the favorable direction is not
conservative; it is wrong in a known direction, and the size of the
error is the harm omitted.

---

## Joint effect across the pathways

{
  "benefit:pgx:clopidogrel": 0,
  "benefit:pgx:warfarin_dosing": 0,
  "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine": 1,
  "benefit:pgx:abacavir": 4,
  "benefit:pgx:tacrolimus_dosing": 0,
  "benefit:pgx:irinotecan_dosing": 0,
  "benefit:pgx:codeine_antidepressant_metabolism": 0,
  "benefit:pgx:simvastatin_myopathy_avoidance": 0
}

**Binding gate frequency:** {"comparator": 8, "transportability": 8, "attribution": 7, "precision": 7, "model_completeness": 7, "effect": 6}

**Terminal statuses:** {"EVIDENCE_GAP": 4, "VALIDATED_REFUSAL": 3, "VALIDATED_SCENARIO": 1}

---

## Remaining blockers

The two gates blocking every pathway are **comparator admissibility**
and **transportability** — not effect evidence. That is a different
problem from the one this engine started with, and a more tractable one:
it needs a US-perspective evaluation matching the decision problem, not
a new trial.

Screening before abacavir is closest at four of six. Its effect is the
strongest in the portfolio, its attribution is established on timing
grounds, its precision is tight and its harms are modeled. What it
lacks is an admissible comparator and a performed rebasing.
