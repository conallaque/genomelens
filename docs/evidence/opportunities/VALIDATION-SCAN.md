# Validation and transportability — scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## Premise corrected

`econ/parameters/params.py` — `TIERS = ("published", "derived", "assumption")`.
**Three values, not four.** `Param.validate` rejects
anything else, so the registry fails to load if a fourth appears.
`unresolved` is a **finding**-level tier only
(`econ/qualification/finding_provenance.py` (`UNRESOLVED`, `FINDING_TIERS`)), described there as *"Mirrors
econ.params.TIERS, plus the explicit refusal."*

So parameters at tier `unresolved` number **0 by construction,
provably** — not merely empirically.

## Parameter accounting, recounted by AST

Method: parsed `econ/params.py` with `ast`, located the `_REGISTRY`
literal, read `tier` as the **4th positional argument**
(field order in `Param`). A line-grep cannot do this — `grep -c
'tier="'` returns 0 because tier is never passed by keyword.
Distinctness is guaranteed by the duplicate-key raise in `PARAMS`.

| Tier | Count | Share |
|---|---:|---:|
| `published` | 10 | 13.9% |
| `derived` | 46 | 63.9% |
| `assumption` | 16 | 22.2% |
| **Total** | **72** | |

Sourced = **77.8%**, against a ≥75.0% gate
(`tests/unit/test_econ_params.py` (`test_most_of_the_model_is_sourced`)) — **2.8pp of margin**. The
assumption gate allows ≤17 and the count is 16 — **one slot of slack**.

### The second denominator, which is the one that matters

Reporting only the above commits the error the module exists to
prevent. `econ/parameters/params.py` (`assumption_burden`) says so: quoting registry coverage
alone is *"a true statement about a subset, phrased so it reads as a
statement about the whole."*

Recounted the same way over the curated tables:

| Curated-table state | Fields | Share |
|---|---:|---:|
| `resolvable` (PMID/DOI/ISBN/URL) | 134 | 44.4% |
| `attributed` (real citation, identifier unverified) | **168** | **55.6%** |
| `missing` | 0 | 0% |

`README.md:102` states "134 of 306". The `resolvable` count matches
**exactly**; the denominator is 302 vs 306 — within the static
parser's known undercount, and **not reconciled**.

**Whole-model:**

| | Count | Share of 374 |
|---|---:|---:|
| Resolvable | 190 | **50.8%** |
| Attributed only, not mechanically followable | **168** | **44.9%** |
| Unsourced | 16 | 4.3% |

> Two taxonomies are in play and do not map onto each other:
> `published/derived/assumption` grades **authority**;
> `resolvable/attributed/missing` grades **followability**. Do not
> convert between them.
>
> The registry-only sourced share is 77.8%; the whole-model
> **resolvable** share is **50.8%**, and **168 of 374 known figures
> (44.9%) carry an author-year attribution no reader can mechanically
> follow.** That gap — not the assumption count — is the real exposure.

### Two defects found while counting

**(i) A shape bug puts 8 priced figures outside the audit.**
`audit_curated_tables` tests `isinstance(entry, dict)`.
`APOE_E4_ECONOMICS` (`econ/totals/health_economics.py`) and
`VO2MAX_ECONOMICS` are **flat single records**, so every value
is a scalar and the test is False for all — each contributes 0. Each
carries 4 audited fields, and both are consumed by pricing code at
`_apoe_findings` and `_exercise_longevity_findings`. Same species as the defect the `_curated_tables`
docstring already describes ("51 curated figures silently left the
provenance audit and the reported coverage rose because the
denominator shrank").

**(ii) `enforce_no_overclaim` has no production call site.**
`econ/qualification/finding_provenance.py` (`enforce_no_overclaim`) exists to stop a report claiming
provenance completeness it cannot show. A full-repo grep finds it only
at its definition, in its tests, and in a doc note. `resolve_tier` *is*
wired (`econ/totals/health_economics.py` (`_econ_record`)), and `report/payload.py` (`build_report_payload`)
default tiers to `"unresolved"`. **The gate is built, tested, and not
installed.**

## The replication repository

`~/heor-model-replication` reproduces **three** published cohort
state-transition models: DARTH Sick-Sicker intro
(doi:10.1177/0272989X221103163, Table 5), DARTH time-dependent
(doi:10.1177/0272989X221121747, Table 3), and `heemod`/DMHEE HIV
(Briggs/Claxton/Sculpher OUP 2006, **doubly anchored** to Chancellor
1997 *Pharmacoeconomics* 12(1):54-66).

**Exactly, at printed precision.** Tolerances pre-registered in a file
separate from the model *"so that no parameter can quietly drift toward
its own target"* — cost ±$1, QALY ±0.0005 ("half of the last printed
digit"), ICER ±$1. The harness asserts dominance status, both
incremental components, cohort conservation to 1e-12, death absorbing,
trace shape, and convention facts a close-but-wrong model would fail
(effects undiscounted while costs discount at 6%; transition
probabilities from raw counts not rates; treatment effect expiring
after exactly two cycles).

**The discrepancy it found** is the reference standard for "a failure
you report rather than tune away": Table 2 prints `c_trtB` = $12,000
while the prose, the analysis script and the table's own PSA
distribution all imply $13,000 — and only $13,000 reproduces Table 5.
Verified against the authors' LaTeX source and pinned by a test.

### Shared with GenomeLens: three precise exceptions

1. **One function-level cross-check** — `tests/unit/test_econ_engine.py` (`test_within_cycle_weights_match_the_published_implementation`)
   asserts `engine.simpson_weights(n) == approx(cstm.wcc.gen_wcc(n))`.
   It **skips** when the repo is absent, and **skips on CI**.
2. **Shared vendored data, byte-identical** — `LifeTable_USA_Mx_2015.csv`
   has the same sha256 in both repos, matching
   `econ/lifetime/dataset_registry.py` (`DATASETS`).
3. **One shared convention citation** — `econ/parameters/params.py` (parameter `cycle_correction`) cites the
   same paper `darth2023_timedep` replicates.

**The structural asymmetry that governs everything:** `cstm/solver.py`
is a **general matrix solver** over arbitrary state counts. GenomeLens
has no equivalent — `econ/methods/engine.py` (`run_markov`) is a hard-wired
**three-state scalar recursion**, and `econ/markov.py` is a *second,
independent* three-state model using **different conventions**
(trapezoidal + Gompertz vs Simpson's 1/3 + US life table).

### One overclaim to flag

`README.md:103` lists as a **GenomeLens feature row**: *"Validated
against published models … the one claim here that is not
self-assessed."* Those models were reproduced by `cstm/` in a
**different codebase** sharing one skipped weight check with this one.
In a GenomeLens capability table that row transfers credibility the
engine has not earned. `README.md:75-79` and `:102` are scrupulous —
they name the CI skip explicitly. **Row 103 is the weak one.**

## Targets, ranked

**The constraint that dominates:** every candidate requires **≥4
states**, and GenomeLens has no general solver. "Reproduce published
CEA X through this engine's own machinery" costs a new general matrix
solver *for all of them equally*.

1. **DARTH Sick-Sicker** — not on the brief's list; strongest anyway.
   The engine already implements the exact within-cycle convention
   (`econ/methods/engine.py` (`simpson_weights`), transcribed from `darthtools::gen_wcc`
   *including its deliberate 1-indexed asymmetry*) and vendors the exact
   life table.
2. **CYP2C19 antiplatelet (VHA)** — recorded at `econ/parameters/external_cea.py` (`EXTERNAL_CEAS`),
   but the published result is **not a point ICER**: "dominant in 97.1%
   of simulations". Convincing means reproducing sign *and* dominance
   frequency.
3. **HLA-B\*57:01 abacavir (Schackman 2008)** — a clean point ICER
   ($36,700/QALY, 3%/3%) — but conditional on a **$4/month** drug price
   gap and not robust to current pricing (`EXTERNAL_CEAS`).
4. **FH (Kazi 2016)** — point ICER $503,000/QALY, flagged
   `PRICE-OBSOLETE` in `EXTERNAL_CEAS`. For **cascade** screening specifically,
   citation not established.
5. **Lynch universal tumor screening** — low, on the repo's own
   evidence: `econ/pathways/cancer/lynch_surveillance.py` (module docstring) says the incremental question
   is unanswered and borrowing the one management CEA *"would import a
   comparator nobody faces."*
6. **BRCA1/2 population screening** — the spec's every numeric cell
   reads `PENDING`, and there is a structural mismatch: the spec is a
   *timing-of-information* contrast, a population CEA is
   screening-vs-none in an unselected population.
7. **Expanded carrier screening** — **would not pursue.** Its primary
   outcome is avoided affected births, which this engine refuses to
   price by design. Validating against it would mean abandoning a stated
   ethical constraint to win a methodological argument. **Saying so
   publicly is itself a credibility asset.**

## What validation would and would not prove

- **Face validity** — conferred by reviewers, not arithmetic. No target
  changes it.
- **Internal validity** — already established in both repos.
- **Cross-validity** — **this is what every target would actually
  establish.**
- **External validity** — **none of the targets establish this, and
  this is the sharpest point.** A published model is another *model*,
  not data. Reproducing its printed ICER is **cross-validity wearing
  external validity's clothes.** The only genuine external-validity work
  in hand is at component level, and
  `econ/lifetime/dataset_registry.py` (`DATASETS`) already records
  `external_ex_validated=False` because the file carries no
  life-expectancy column.
- **Predictive validity** — untouched, and remains open regardless.

### The honest core

> A perfect Sick-Sicker reproduction would exercise the solver, the
> within-cycle correction, the discounting and the ICER arithmetic —
> **using DARTH's parameters, not GenomeLens's.** None of the 16
> assumptions and none of the 168 attributed-only figures enter it.
>
> **"Your parameters are illustrative" survives a perfect replication
> completely untouched. What dies is "your arithmetic is
> illustrative."**

The brief's premise mis-targets. Replication defends the *engine*. The
parameter charge is answered only by resolving parameters — clerical
work, not modeling. The repo already computes the work queue, ordered
by leverage: `unresolved_sources` (`econ/parameters/params.py` (`audit_curated_tables`)) surfaced through
`assumption_burden`.

And the attack is already written down inside the repository:
`econ/methods/markov.py` (module docstring) — *"Both are illustrative teaching-grade models
with transparent parameters, not submissions."*

## The cheapest credible win

**A two-implementation cross-validation: `econ/markov.py` against
`econ/engine.py`**, one clinical question, identical inputs, decomposing
any gap into (a) within-cycle convention (Simpson's 1/3 vs trapezoidal)
and (b) mortality source (US life table vs Gompertz).

**Why it beats the alternatives:** it requires **no new solver**. Both
implementations already exist and already run. Every Step-3 target
instead requires a general ≥4-state solver — a build, not a check. And
the three best-instrumented published targets each fail the
clean-point-target test for reasons the repo itself records.

**Acceptance criterion, pre-registered before running.** Because the two
use **different conventions by design**, the pass condition is
explicitly **not equality**:

1. Identical **sign** on ΔCost and ΔQALY.
2. Identical adopt/reject verdict at all three WTP thresholds
   ($50k/$100k/$150k).
3. ICERs within **10% of the larger** — not arbitrary:
   `cstm/wcc.py` records that within-cycle method choice alone
   moves totals by several percent, and the mortality difference adds to
   it. A band tighter than the sum of known convention effects would be
   engineered to fail.

**FAIL — report, do not tune:** any sign disagreement, any WTP-verdict
flip, or >10% ICER difference. Precedent: the `c_trtB` discrepancy was
documented, sourced to the authors' manuscript, and pinned by a test —
not reconciled by adjusting a parameter. **Explicitly forbidden
remedy:** changing either implementation's convention to close the gap.
The conventions are the independent variable.

**What it does not buy:** cross-validity and internal validity only.
Nothing about the 16 assumptions, nothing about the 168
attributed-only figures, nothing about external or predictive validity.
Publishing it as more would be the precise overclaim
`enforce_no_overclaim` was written to block — which is currently not
installed on any production path.
