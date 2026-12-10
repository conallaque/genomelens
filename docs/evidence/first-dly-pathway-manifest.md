# Evidence manifest: candidates for the first evidence-qualified ΔLY

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Produced before writing any ΔLY model, per the tranche requirement. Every row
is mapped from an **existing** `econ/params.py` entry or the vendored life
table. Nothing here is a new citation; where a concept has no registry entry,
the row says MISSING rather than supplying one.

## Candidate ranking

Scored on the evidence chain a survival model actually consumes, not on the
size of the achievable number.

| # | pathway | baseline mort. | penetrance | event incidence | post-event mort. | interv. effect ON MORTALITY | usual-care detection | transportability | gate |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **HFE iron overload** | AVAILABLE | MISSING | assumption only | **MISSING** | derived, ascertainment-prone | not sourced | poor | **PARTIAL** |
| 2 | BRCA RRSO | AVAILABLE | **published** | MISSING | **MISSING** | **MISSING** | not sourced | good | PARTIAL |
| 3 | FH / LDLR statin | AVAILABLE | MISSING | published (EVENTS) | **MISSING** | **UNSUITABLE** — endpoint is events | n/a | good | PARTIAL |
| 4 | Lynch CRC surveillance | AVAILABLE | MISSING | MISSING | **MISSING** | **MISSING** | not sourced | best in principle | **UNSUPPORTED** |

### Why each falls short

**HFE — ranked first, and still not sufficient.** It holds the only
survival-adjacent source in the entire registry:
`actionable_rrr_iron_overload` (0.70, tier `derived`, Niederau 1996,
PMID:8613000). Three problems. Niederau reports *survival normalization in a
clinically ascertained cohort*, not a randomized mortality reduction. The
cohort is people who **presented clinically**, while GenomeLens applies
findings to a presymptomatic genomic population — the ascertainment critique
this repo already makes of its own Ladabaum and LRRK2 sources. And the
registry itself concedes at `coi_iron_overload` that *most C282Y homozygotes
never express*, so penetrance is doing enormous work and is unregistered.

**BRCA — the best-attributed single parameter.**
`brca2_penetrance_population` is tier `published` (Kuchenbaecker 2017,
PMID:28632866) and population-based, which is exactly the right shape. But
penetrance alone builds nothing: there is no registered mortality effect for
risk-reducing surgery anywhere in the codebase.

**FH — published effect, wrong endpoint.** `statin_rrr_primary` is the only
tier-`published` intervention effect in the registry (CTT, PMID:22607822),
and its endpoint is **major vascular events, not mortality**. Marked
UNSUITABLE rather than MISSING: substituting an events RRR for a mortality
RRR is the precise error this manifest exists to prevent. The repo separately
declares this pathway LAB_DECISIVE — LDL-C triggers treatment without the
genotype — so genomic attribution would be near zero regardless.

**Lynch — best real-world evidence, nothing registered.** Colonoscopic
surveillance in Lynch carriers has the strongest mortality literature of any
candidate, and the codebase contains **none of it**. `gene_anchors.py` carries
`rrr: 0.50` as a bare uncited literal whose `src` string sources penetrance
and cost only. Registering it properly is a genuine evidence task, not a
code task.

## What IS available — and it is more than expected

| concept | status | source |
|---|---|---|
| baseline all-cause mortality | **AVAILABLE** | `data/LifeTable_USA_Mx_2015.csv`, ages 0–110, Female/Male/Total. Real CDC/HMD table, not a Gompertz approximation. |
| competing risk | **AVAILABLE** | `econ/engine.py::run_markov` — three-state cohort against the life table with Simpson's 1/3 within-cycle correction. Its docstring gives the reason: "preventing a disease at 78 credits the full QALYs of someone who would have died at 76 anyway." |
| discount rate, horizon | AVAILABLE | registry |
| utilities | AVAILABLE | 14 entries, Sullivan EQ-5D |
| costs | AVAILABLE | 25 entries |

**Two Markov implementations exist and only one is fit for this.**
`econ/markov.py` uses a closed-form Gompertz with hardcoded, unregistered
parameters and produced the 0.3218 figure already disqualified. `econ/engine.py`
uses the real life table, registry parameters and competing mortality. Any
evidence-qualified ΔLY must be built on `engine.py`.

## The universal blocker

`post_event_mortality` is **MISSING for all four candidates**, and
`intervention_effect_on_mortality` is missing or unsuitable for three of four.

These are the two quantities through which earlier treatment can extend life
at all. Without them, a trajectory model produces arithmetic, not evidence —
which is exactly the state the previous tranche diagnosed.

## What would close the gap for ONE pathway

Not one parameter. For Lynch, the strongest evidence base:

1. `penetrance` — CRC risk by gene, age and sex in a population-based
   (not clinic-ascertained) cohort
2. `event_incidence` — age-specific annual CRC hazard in carriers
3. `post_event_mortality` — CRC-specific mortality by stage at diagnosis
4. `intervention_effect_on_mortality` — mortality reduction from
   surveillance, distinct from the incidence reduction
5. `usual_care_detection` — stage distribution and time to diagnosis without
   surveillance, with provenance

Plus a stage-structured model, since the mechanism by which surveillance
saves lives is **stage shift**, not incidence reduction alone — and the
current three-state well/event/dead structure cannot express that.

That is a coherent evidence package and a model-structure change, not an
insertion.
