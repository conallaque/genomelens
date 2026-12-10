# Utility decrements for the QALY term — sourced values with distributions

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-16. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Status: COMPLETE** for the conditions in scope. Part 1 = repo-side findings
(checkable against files). Part 2 = literature rows (checkable against PMIDs).
Part 3 = coverage summary, unsourced register, and ranked next actions.

Date: 2026-09-16
Scope: read-only evidence document. **No `.py` file was edited to produce it**, and
nothing here has been applied to the engine.

**Nothing in this document is an invented value.** Every number is either transcribed
from a named source's own table (with the retrieval method stated) or is an explicitly
labeled arithmetic derivation from such numbers, shown with its inputs. Where no value
could be sourced, the row says `UNSOURCED` and names the study design that would settle
it. Seven conditions are left unsourced rather than filled.

---

## 0. Why this document exists

`docs/evidence/METHODS-AUDIT.md` §3.3 (finding E45) established that the QALY term
carries **63.7% of net monetary benefit** (`ΔQALY·λ ≈ $20,900` of an NMB of ≈$32,800)
and is **never sampled in the VOI probabilistic sensitivity analysis**. The engine's
credible interval is therefore structurally blind to its single largest term.

Closing that gap needs per-condition utility decrements **with distributions**. This
file supplies the candidate evidence and, more importantly, the methodological
qualifiers that decide whether a value may be used at all.

## 0.1 Three quantities that are routinely conflated — and are conflated here

| # | quantity | units | what it needs |
|---|---|---|---|
| A | **Health-state utility** | dimensionless, 0–1 (dead–full health) | an instrument + a valuation set |
| B | **Utility decrement** | dimensionless difference | A + **an explicit referent it is subtracted from** |
| C | **QALY loss per case** | QALYs | B + **a duration** + **a discounting decision** |

`qaly_loss_*` in `econ/params.py` is quantity **C**. Every literature row in §2 below
supplies **A** or **B**. **They are not drop-in replacements.**

> **STANDING CAVEAT — read before using any row in §2.**
> The rows in §2 are utilities and annual decrements (A/B). Converting one into the
> registry's current `QALYs per case` units requires a duration and a discounting
> decision **that this document does not supply**. Substituting a §2 value directly
> into a `qaly_loss_*` slot would be a unit mismatch, wrong by the whole
> horizon/discount factor. The honest fix is to restructure the parameter into
> (annual decrement × modeled duration × discount factor), so each of the three
> inputs carries its own provenance and its own distribution.

---

# Part 1 — Repo-side findings (complete)

These are claims about files in this repository, checkable by opening them. They do not
depend on any literature search.

## 1.0 THE PMID IN ALL THIRTEEN CITATIONS POINTS AT THE WRONG PAPER

Every parameter listed in §1.1 carries the citation string:

```
citation="PMID:16855125 doi:10.1177/0272989X06290495"
```

**The PMID and the DOI are not the same paper.** Resolved against the NCBI
E-utilities API (`esummary.fcgi?db=pubmed&id=16855125,16855129`):

| identifier | resolves to |
|---|---|
| **PMID:16855125** | Tiller K, et al. **"A randomized controlled trial of a decision aid for women at increased risk of ovarian cancer."** *Med Decis Making* 2006;**26**:360–72. doi:10.1177/0272989X06290486 |
| **doi:10.1177/0272989X06290495** | Sullivan PW, Ghushchyan V. "Preference-Based EQ-5D index scores for chronic conditions in the United States." *Med Decis Making* 2006;**26**:410–20. → **PMID:16855129** |

The **DOI is correct**; the **PMID is wrong**, off by four digits, and lands on a
*different article in the same issue of the same journal*.

**Why this is worse than a typo.** The registry docstring justifies the citation field
on the grounds that "Citations are given as PMID/DOI/ISBN so they resolve outside this
repository." This one resolves — and it resolves to a paper whose study population is
**"131 women with a family history of breast and/or ovarian cancer or of hereditary
nonpolyposis colorectal cancer"** (verbatim from the abstract). That is *precisely* the
BRCA/Lynch population this engine models.

So a reviewer spot-checking `qaly_loss_cancer`'s PMID lands on a decision-aid RCT in
BRCA and Lynch families and has every reason to think they have found the right paper.
**The error is camouflaged by being topically perfect and methodologically irrelevant.**
An automated check of the kind `Param.validate()` performs — "does this entry carry a
citation?" — passes. So would a human check that stopped at the title.

**Correct citation, for all thirteen parameters:**

> Sullivan PW, Ghushchyan V. Preference-Based EQ-5D index scores for chronic conditions
> in the United States. *Med Decis Making* 2006;26(4):410–20.
> **PMID:16855129** doi:10.1177/0272989X06290495

*(Recorded here only. Per the read-only constraint on this task, no `.py` file was
edited — this needs a separate one-line fix in `econ/params.py`, 13 occurrences.)*

## 1.1 HEADLINE: every `qaly_loss_*` cites a source of the wrong genre

**Thirteen** utility/QALY-loss parameters cite **one** source, and the same one
(correct identifiers per §1.0):

> Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores for Chronic
> Conditions in the United States. *Med Decis Making* 2006;26:410–20.
> **PMID:16855129** doi:10.1177/0272989X06290495

Parameters citing it (`econ/params.py`): `qaly_loss_mace` (1.5), `qaly_loss_t2d` (2.0),
`utility_healthy` (0.85), `utility_post_event` (0.70), `qaly_loss_dementia` (4.0),
`qaly_loss_depression` (1.2), `qaly_loss_autoimmune` (1.8),
`qaly_loss_substance_use` (1.5), `qaly_loss_urologic` (0.4),
`qaly_loss_iron_overload` (1.0), `qaly_loss_cancer` (2.5),
`qaly_loss_pathogenic_generic` (2.2), `qaly_loss_parkinsons` (3.0).

**The problem is not that the source is bad — it is a well-regarded catalog.** The
problem is that it is a catalog of **cross-sectional EQ-5D index scores and marginal
decrements by condition** (quantity A/B). It supplies **one of the three inputs** a
`QALYs per case` figure needs. The duration and the discounting appear **nowhere** in
the parameter records.

This matters against the registry's *own* stated contract. From the `params.py`
docstring, tier `derived` means:

> Computed from the cited source by a stated arithmetic step

All thirteen parameters above are tiered `published` or `derived`, and
`Param.validate()` enforces that `derived` carries a note "stating the derivation
step". The notes say things like *"applied across expected years with disease"* and
*"across an expected number of episode-years within the horizon"* — **without stating
the years.** An unstated multiplier is not a stated arithmetic step. The derivation
cannot be reproduced, disagreed with, or re-derived at a different discount rate.

**So: these are `assumption`-tier numbers wearing a `derived` tier's citation.** The
citation is real and the number is not read off it. This is precisely the
"source-genre mismatch [that] survives an audit that appears to pass" that
`Param.scope_citation` was introduced to prevent — the mechanism exists in the
dataclass and was not applied to the largest term in the model.

**Falsifiable, and how to falsify it:** open PMID:16855125 and look for a table of
QALYs lost per case over a horizon. If one exists for these conditions, this finding
is wrong. If the paper reports only index scores and marginal decrements, it stands.

## 1.2 One parameter does the work of two anchors, across most of the gene list

`qaly_loss_cancer` = 2.5 QALYs, noted as *"Treated solid-tumor cancer across stages,
stage-weighted; applied to the colorectal and breast/ovarian anchors."*

Per `econ/gene_anchors.py`, that single number is the QALY term for **both**
`coi_key: "BreastOvarian"` (BRCA1, BRCA2, PALB2) and `coi_key: "Colorectal"` (MLH1,
MSH2, MSH6, PMS2) — i.e. the majority of the monetized gene anchors. "Stage-weighted"
implies a weighting; no stage distribution and no weights are recorded.

This is structurally the same defect the registry congratulates itself for having
fixed. The comment above the per-condition block says the parameters were once
*"all pointing at `qaly_loss_mace`"* and that *"one placeholder doing the work of seven
conditions dominated the tornado."* That fix split seven conditions apart but left
breast/ovarian and colorectal — which have materially different utility profiles,
treatment burdens and survivorship durations — sharing one constant. **The single
highest-leverage number in the model is still a shared placeholder.**

## 1.3 `utility_post_event` is a subtraction whose referent is not verified

`utility_healthy` = 0.85 (`dist="beta"`, range 0.78–0.92), noted as the *"US population
mean EQ-5D index for adults without the modeled condition"*.

`utility_post_event` = 0.70 (`dist="beta"`, range 0.55–0.82), noted as *"Well-state
utility less the published decrement for established cardiovascular disease"* — i.e.
0.85 − 0.15.

For that subtraction to be coherent, **the decrement's referent in the source must be
the same population mean the model uses as its well state.** If Sullivan reports a
decrement relative to a regression-adjusted comparator (people without *that*
condition, adjusted for age/sex/comorbidity) rather than relative to an unadjusted
population mean of 0.85, the subtraction mixes two referents and the 0.70 is not the
quantity claimed. See §2 for the source check.

This is the cleanest illustration of the task's rule: **a decrement must state what it
is subtracted from.** Here the code performs the subtraction and the note names the
minuend, but nothing records whether the source's own referent matches.

## 1.4 THREE different samplers, three different spread semantics

This is two separate defects and they should not be merged.

**(a) `econ/params.py::draw()` (lines 1156–1197) is methodologically correct in shape
but derives its spread from a stipulated range.**

It genuinely respects `dist`: beta via method-of-moments
(`common = v(1−v)/var − 1`), gamma via `shape = (v/se)²`, lognormal. Good. But **no
`qaly_loss_*` parameter sets `se`**, so every one falls through to:

```
se = (float(param.high) - float(param.low)) / 3.92   # 95% CI -> SE
```

This reads `low`/`high` as a published 95% CI. For the `qaly_loss_*` family those
bounds are **judgment** (e.g. `qaly_loss_cancer` 0.8–6.0; `qaly_loss_celiac` is tiered
`assumption` outright). So the distribution's *shape* is principled and its *width* is
stipulated — a correctly-shaped distribution fitted to an invented interval. The
docstring's own framing, "Where only a range is published, it is read as an
approximate 95% interval", is doing real work only when the range is in fact published.

Two further consequences worth noting:
- `draw()` then **clamps** output to `[low, high]`. A truncated beta/gamma is not the
  distribution declared, and METHODS-AUDIT §3.1 already flags "the `draw()` clamp
  (§3.1) still biases it".
- Reading a range as a ±1.96σ interval when it was written as a plausible-values
  range systematically **overstates** σ.

**(b) `econ/psa.py::SampledParameter.draw` ignores `dist` entirely.**

```python
def draw(self, rng: random.Random) -> float:
    if self.dist == "triangular":
        return rng.triangular(self.low, self.high, self.point)
    return rng.uniform(self.low, self.high)
```

Only `"triangular"` is honored. A parameter declared `dist="beta"` in `params.py` is
drawn **uniform** here. This is E48 in METHODS-AUDIT, and it is the ISPOR-SMDM Task
Force-6 concern (Briggs AH, et al. *Med Decis Making* 2012;32:722–32,
PMID:22990087 doi:10.1177/0272989X12458348): a uniform puts equal mass at the bounds
as at the center, which for a utility bounded on [0,1] asserts a belief nobody holds.
This module is otherwise the most methodologically careful file in the package — its
docstring states the exact principle being violated elsewhere:

> "Inventing a plus-or-minus-20% band around an unsourced point estimate would produce
> a confidence interval on a guess, which is worse than no interval at all because it
> looks like evidence."

**(c) `econ/value_of_information.py` does not read `params.py` at all — it manufactures
spreads.**

The VOI PSA loop (`_finding_nmb`, lines ~1253–1282) samples via local helpers:

```python
def _beta(rng, mean, conc=50.0, confidence=""):   # _CONFIDENCE_CONC = {high:200, moderate:50, low:10}
def _gamma(rng, mean, cv=0.4):
```

The spread comes from a hardcoded concentration (200/50/10) or a hardcoded CV of 0.4 —
**not from any published SE.** The repo says so itself at `value_of_information.py:2529`:

> "`_beta` and `_gamma` manufacture the spreads this EVPI is computed over from
> `_CONFIDENCE_CONC` — 200 / 50 / 10 — which nothing sources. Vary that constant alone
> and EVPI moves $0 at 200, $12 at 50, $208 at 10, $411 at 5, and the verdict flips
> between 50 and 10."

**This is the load-bearing warning for the §3.3 fix.** METHODS-AUDIT recommendation #2
is "Sample `qaly` in the VOI PSA — the term worth 63.7% of NMB". If that fix is
implemented by adding `qaly = _beta(rng, qaly, confidence=conf)` or
`_gamma(rng, qaly)` to the loop, **the 63.7% term acquires a manufactured interval** and
the model gains a confidence interval on a guess for its largest component. A
manufactured spread is the same defect class as an invented point estimate. The fix is
only worth making if the spread comes from a published SE — which is what §2 is for.

## 1.5 A note the repo gets exactly right, and should be the template

`qaly_loss_celiac` (0.6, tier `assumption`) carries:

> "DISTRIBUTION CORRECTED beta -> gamma. A beta is bounded above at 1.0, so the
> declared upper bound of 1.5 was unreachable: no draw could ever land there. Worse,
> fitting a beta to this mean and spread gives both shape parameters below 1, which is
> a U-SHAPED density piling mass at the extremes — the opposite of the intended spread
> around 0.6."

This is the right reasoning and it generalizes: **the distribution must match the
parameter's support.** It also settles a question the task raises. Because
`qaly_loss_*` is in QALYs (support `[0, ∞)`, can exceed 1), **gamma is correct for
those and beta would be wrong.** Beta is correct for the §2 rows, which are utilities
and decrements on [0,1]. The two families need different shapes, and conflating "this
is a QALY parameter" with "this is a utility parameter" is what makes the choice look
ambiguous.

**Recommended shapes, by parameter type:**

| parameter type | support | shape | fit from |
|---|---|---|---|
| health-state utility | [0,1] | **beta** | published mean + SE, method of moments |
| utility decrement | [0,1] difference | **beta** on the utility, propagate the difference | mean + SE of each state |
| annual decrement × duration | [0,∞) | **gamma** | CV from published SE, not a stipulated range |
| `qaly_loss_*` as currently structured | [0,∞) | **gamma** (already correct) | **needs a published SE — currently has none** |

Method of moments for a beta from a published mean μ and SE σ:
`α = μ((μ(1−μ)/σ²) − 1)`, `β = α(1−μ)/μ`. Valid only when `σ² < μ(1−μ)`.
**Where a source gives only a range, do not back-solve an SE from it** — that is
defect 1.4(a). Record "range only; insufficient to parameterize beta" instead.

## 1.6 The PGx utilities are already adjudicated as unsourced — do not re-litigate

`econ/pgx_cea_resolution.py` already establishes, in the repo's own voice, that no PGx
utility in this model traces to a source. Its `KEYS` table records both registries'
values side by side:

| key | `qaly_here` | `qaly_other_registry` | ratio | provenance |
|---|---|---|---|---|
| `HLA-B*57:01/abacavir` | 0.30 | 0.50 | 1.67× | `UNSOURCED_AND_DISPUTED` |
| `CYP2C19/clopidogrel` | 0.20 | 0.35 | 1.75× | `UNSOURCED_AND_DISPUTED` |
| `TPMT-NUDT15/thiopurine` | 0.25 | 0.40 | 1.60× | `UNSOURCED_AND_DISPUTED` |
| `SLCO1B1/simvastatin` | 0.05 | 0.15 | 3.00× | `UNSOURCED_AND_DISPUTED` |
| `DPYD/fluoropyrimidine` | 0.40 | — | — | `UNSOURCED` (pathway never reviewed) |
| `PGx-generic` | 0.08 | — | — | `UNSOURCED` (an average, not a pathway) |

Its argument is the genre argument, made independently and correctly:

> "every probability agrees exactly, every utility differs [...] while BOTH cite the
> same source in every case. Identical values prove a shared origin; divergent ones
> prove those parameters were not read off that origin. They cannot have been, because
> of GENRE: a cost-effectiveness analysis reports its own cost inputs but CONSUMES a
> utility from elsewhere, and a CPIC dosing guideline contains neither costs nor
> utilities at all."

**Consequence already accepted by the code:** *"NO PHARMACOGENOMIC PATHWAY IN THIS
TABLE PRICES ANYTHING."* The three PGx conditions in scope are handled in §3 as
`UNSOURCED` with a named settling condition, not searched for a value to defend.

Note also, for `CYP2C19/clopidogrel`, the module's own effect-side finding: *"Its
registered 0.50 relative risk reduction is the figure TAILOR-PCI was POWERED to detect
and did not find."* A utility decrement for "clopidogrel non-response" is downstream of
an effect the trial did not demonstrate.

---

# Part 2 — Literature rows

**IN PROGRESS — being filled in incrementally. Do not read the absence of a row as a
finding about the literature.**

## 2.0 The instrument and valuation set behind the source the repo already cites

Verified against the companion paper (Sullivan PW, Ghushchyan V. "Mapping the EQ-5D
Index from the SF-12: US General Population Preferences in a Nationally Representative
Sample." *Med Decis Making* 2006;26:401–9. **PMID:16855128**
doi:10.1177/0272989X06290496,
[PMC2713176](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713176/)) — PMID confirmed by
DOI lookup against the NCBI API, not assumed:

- **Instrument: EQ-5D-3L, DIRECTLY self-administered** to MEPS respondents by
  self-administered questionnaire in the 2000 and 2002 panels. **It was not mapped from
  SF-12.** The SF-12 mapping algorithm is what the companion paper *produces*, for use
  by other researchers on datasets that lack the EQ-5D — it is not how the catalog's
  own scores were obtained.
  > This is worth stating because the opposite is a common and reasonable assumption
  > about MEPS-derived utilities, and it was the assumption held when this document was
  > started. Checking it at the source reversed it. Any row citing the catalog may
  > say "EQ-5D-3L, directly administered" — but a row citing a *different* MEPS-based
  > utility study may well be mapped, and must say so.
- **Valuation set: US (D1 model), Shaw JW, Johnson JA, Coons SJ. "US valuation of the
  EQ-5D health states: development and testing of the D1 valuation model."
  *Med Care* 2005;43:203–20. PMID:15725977.** US community preferences, TTO-based,
  multistage probability sample of the US adult civilian non-institutional population.
  **This is the tariff every US row in this document is on**; any row from a different
  tariff (Dolan UK in §2.5, multi-country in §2.4, Indonesia in §2.6) is marked as such.
- **Sample:** MEPS 2000 n=14,286 + MEPS 2002 n=23,647 → **combined n=37,933** with
  valid EQ-5D data (the catalog paper reports n=38,678 adults).
- **US general population mean EQ-5D-3L index = 0.868.** No SE or CI given in the
  main text.

### 2.0.1 Consequence: `utility_healthy = 0.85` does not match its cited source

Two distinct mismatches, both material:

1. **Numeric.** The source's US population mean is **0.868**, not 0.85. The repo's
   declared range 0.78–0.92 does contain 0.868, but the point estimate is not the
   figure the cited paper reports.
2. **Semantic, and the more serious of the two.** The repo note claims 0.85 is the
   "US population mean EQ-5D index for adults **without the modeled condition**". The
   0.868 figure is the mean of the **whole** adult sample — which *includes* people with
   chronic conditions. These are different quantities. A condition-free mean would be
   *higher* than 0.868, so 0.85 errs in the direction of understating the well state,
   which **understates** every decrement taken from it and therefore **understates**
   QALY gains. Direction of error: conservative for the intervention.

### 2.0.2 Consequence: the §1.3 referent mismatch is confirmed

Sullivan's marginal disutilities are estimated by **regression, adjusting for
sociodemographic characteristics and comorbidity burden**. The referent of a Sullivan
marginal disutility is therefore an **adjusted** comparator — a person like the case but
without that condition — **not the unadjusted population mean**.

`utility_post_event = utility_healthy − decrement` = 0.85 − 0.15 therefore **subtracts a
regression-adjusted marginal effect from an unadjusted (and mis-stated) population
mean.** The two referents are not the same, so 0.70 is not the quantity the note claims
it is. This is the exact error the task warns about: *a decrement must state what it is
subtracted from*, and here what it is subtracted from is not what the source subtracted
it from.

**The fix is structural, not numeric:** use the source's own *adjusted* predicted
utilities for the with-condition and without-condition states as a matched pair from the
same regression, rather than pairing one paper's population mean with another
regression's marginal effect.

## 2.1 The catalog's own tables, read directly

Full text obtained at [PMC2634296](https://pmc.ncbi.nlm.nih.gov/articles/PMC2634296/).
Values below are transcribed from the article's own Table 1 and Table 3 by parsing the
table markup, **not** from an abstract or a secondary citation. Table 3's column order
is, verbatim from its header row:

```
ICD-9 Classification | n | Mean Age | NCC 25% | NCC 50% | NCC 75% |
Mean EQ-5D | EQ-5D 25% | EQ-5D 50% | EQ-5D 75% |
Disutility of Condition | Condition Standard Error | Statistical Significance
```

Method: **CLAD** (censored least absolute deviations). The paper chooses CLAD over OLS
and Tobit because 46% of the sample reported EQ-5D = 1.0 and both homoskedasticity and
normality were rejected — *"only CLAD estimates are theoretically unbiased."* It also
records that **OLS coefficients average 60% larger and Tobit 143% larger than CLAD**, so
the choice of estimator moves these decrements by more than a factor of two. Any row
taken from here must say CLAD.

Referent for a "Disutility of Condition": the coefficient on a condition dummy in a
regression *"controlling for age, comorbidity, gender, race, ethnicity, income, and
education."* **It is a regression-adjusted marginal effect, not a contrast against the
population mean** (this is the §1.3 / §2.0.2 finding, now confirmed from the source's
own wording).

### 2.1.1 Table 1 — age-specific US population utilities (SEs are credible and usable)

This table is the most immediately adoptable thing in the entire search. It gives
**age-specific** US population mean EQ-5D-3L with **standard errors of the mean**.

| health state | utility | SE as published | n | instrument | valuation set | distribution |
|---|---|---|---|---|---|---|
| US adults 18–29 | **0.922** | **0.0019** | 7,990 | EQ-5D-3L, self-administered | US Shaw 2005 D1 | beta OK |
| US adults 30–39 | **0.901** | **0.0021** | 7,867 | " | " | beta OK |
| US adults 40–49 | **0.871** | **0.0024** | 8,052 | " | " | beta OK |
| US adults 50–59 | **0.842** | **0.0028** | 6,242 | " | " | beta OK |
| US adults 60–69 | **0.823** | **0.0034** | 3,980 | " | " | beta OK |
| US adults 70–79 | **0.790** | **0.0036** | 2,981 | " | " | beta OK |
| US adults ≥80 | **0.736** | **0.0062** | 1,566 | " | " | beta OK |
| US adult females (all ages) | **0.854** | **0.0017** | 20,980 | " | " | beta OK |
| US adult males (all ages) | **0.880** | **0.0015** | 17,698 | " | " | beta OK |

All: **undiscounted, cross-sectional, US, includes people with chronic conditions.**
Source: Sullivan & Ghushchyan, *Med Decis Making* 2006;26:410–20, **PMID:16855129**,
doi:10.1177/0272989X06290495, Table 1.

**Correction to a figure circulating in secondary summaries.** An automated summary of
this paper reported "overall population mean EQ-5D = 0.854". **0.854 is the FEMALE
subgroup mean**, per Table 1's own row labels. The overall figure is **0.868** (from the
companion paper, n=37,933). Reading the table directly was what caught this; it is the
same class of error as §1.0 and it is why every row here was transcribed from markup.

**Why this matters for `utility_healthy = 0.85`:** the model uses one age-invariant well
state, but the source shows the US well state falling **0.922 → 0.736 across adulthood,
a spread of 0.186** — an order of magnitude larger than any single condition's CLAD
disutility in Table 3. For a genomics model where age at onset is the whole point
(BRCA1 in a 35-year-old vs. an LRRK2 carrier at 65), **an age-invariant well state is a
bigger modeling error than any of the decrement values.** These nine rows let the well
state be made age-specific with published SEs, today.

### 2.1.2 Table 3 — condition disutilities (values usable, published SEs are NOT)

| condition (ICD-9 label, verbatim) | unadjusted mean EQ-5D | CLAD disutility | SE as published | n | mean age | maps to repo param |
|---|---|---|---|---|---|---|
| 174 Malig Neo Female Breast | 0.803 | **−0.0156** | 0.0002 | 201 | 64 | `qaly_loss_cancer` (breast half) |
| 311 Depressive Disorder Nec | 0.732 | **−0.0625** | 0.0001 | 3,086 | 48 | `qaly_loss_depression` |
| 296 Affective Psychoses | 0.693 | **−0.0897** | 0.0002 | 247 | 42 | `qaly_loss_depression` (severe/bipolar alt.) |
| 410 Acute Myocardial Infarct | 0.704 | **−0.0409** | 0.0002 | 244 | 62 | `qaly_loss_mace` |
| 413 Angina Pectoris | 0.695 | **−0.0412** | 0.0002 | 228 | 69 | CAD |
| 414 Oth Chr Ischemic Hrt Dis | 0.738 | **−0.0336** | 0.0002 | 183 | 66 | CAD / `utility_post_event` |
| 436 CVA (stroke) | 0.650 | **−0.0524** | 0.0001 | 340 | 68 | `qaly_loss_mace` (stroke arm) |
| 428 Heart Failure | 0.636 | **−0.0635** | 0.0002 | 284 | 71 | MACE sequela |
| 272 Dis of Lipoid Metabolism | 0.810 | **−0.0049** | 0.0001 | 3,433 | 61 | **FH — see §2.2** |
| 250 Diabetes Mellitus | 0.751 | **−0.0351** | 0.0001 | 2,778 | 60 | `qaly_loss_t2d` |
| 714 Oth Inflamm Polyarthrop | 0.662 | **−0.0844** | 0.0002 | 231 | 59 | `qaly_loss_autoimmune` (RA exemplar) |
| 592 Renal/Ureteral Calculus | 0.832 | **−0.0159** | 0.0001 | 299 | 49 | `qaly_loss_urologic` |
| 797 Senility w/o Psychosis | 0.545 | **−0.1997** | 0.0002 | 131 | 82 | nearest proxy to `qaly_loss_dementia`; **not** a dementia diagnosis |

All rows: EQ-5D-3L self-administered, **US Shaw 2005 D1 valuation set**, CLAD, adjusted
for age/comorbidity/gender/race/ethnicity/income/education, **undiscounted**,
cross-sectional, **annual (not lifetime)**, all statistically significant (`*`).

> ### THE PUBLISHED SEs IN TABLE 3 CANNOT PARAMETERIZE THE PSA
>
> The SE column is genuinely labeled "Condition Standard Error" — so these *are* the
> published SEs, not p-values. But look at what they imply:
>
> | condition | disutility | SE | implied t |
> |---|---|---|---|
> | Breast cancer (n=201) | −0.0156 | 0.0002 | **78** |
> | Depressive disorder (n=3,086) | −0.0625 | 0.0001 | **625** |
> | Acute MI (n=244) | −0.0409 | 0.0002 | **205** |
>
> A t-statistic of 78 on a dummy variable covering 201 people is not credible. Whatever
> these SEs are, they are not the sampling standard errors of the CLAD coefficients as a
> PSA needs them.
>
> **This is the decisive finding for the METHODS-AUDIT §3.3 fix.** Fitting a beta by
> method of moments (`α = μ((μ(1−μ)/σ²)−1)`, `β = α(1−μ)/μ`) to the published pairs
> gives, computed explicitly:
>
> | parameter | μ | σ | α | β |
> |---|---|---|---|---|
> | depression decrement | 0.0625 | 0.0001 | 366,211 | 5,493,163 |
> | breast cancer decrement | 0.0156 | 0.0002 | 5,989 | 377,926 |
> | acute MI decrement | 0.0409 | 0.0002 | 40,110 | 940,569 |
>
> Shape parameters in the hundreds of thousands are a spike with essentially zero
> width. Sampling the 63.7%-of-NMB term from *that* would make the
> engine's credible interval **collapse**, and the report would then claim high
> precision on its largest and least certain component. **That is worse than the
> current state**, where the term is at least visibly not sampled. `econ/psa.py`'s own
> docstring names the failure: a confidence interval on a guess "is worse than no
> interval at all because it looks like evidence."
>
> **What would settle it:** the paper states *"The complete set of regression
> coefficients for all ICD-9 codes is available online at the journal's Web site,
> mdm.sagepub.com."* That supplement, or a bootstrap re-estimation on the MEPS
> 2000/2002 public-use files (HC-050/HC-070, EQ-5D in the SAQ), would give defensible
> SEs. **Until then, Table 3 supplies defensible POINT estimates and no defensible
> spread**, and the honest PSA input is a stipulated-and-labeled scenario range, per
> the rule `econ/psa.py` already states.

### 2.1.3 Conditions the repo values that are ABSENT from the catalog it cites

Checked by parsing all 97 data rows of Table 3. **Absent:**

| condition | ICD-9 that would carry it | repo parameter citing this source anyway |
|---|---|---|
| **Colorectal / colon cancer** | 153, 154 | `qaly_loss_cancer` — explicitly *"applied to the colorectal and breast/ovarian anchors"* |
| **Ovarian cancer** | 183 | `qaly_loss_cancer` (breast/**ovarian** anchor) |
| **Parkinson's disease** | 332 | `qaly_loss_parkinsons` |
| **Celiac disease / malabsorption** | 579 | `qaly_loss_celiac` (already tiered `assumption`, so no false citation) |
| **Dementia / Alzheimer's** | 331, 290 | `qaly_loss_dementia` |
| **Hereditary hemochromatosis** | 275.0 | `qaly_loss_iron_overload` |
| **Substance-use disorder** | 303–305 | `qaly_loss_substance_use` |

**This sharpens §1.1 from a genre objection into a coverage fact.** For colorectal,
ovarian, Parkinson's, dementia, iron overload and substance use, the cited source
**does not contain the condition at all** — so the citation cannot be supporting the
value even in principle, whatever derivation were supplied. Of the conditions the
`qaly_loss_*` family claims from this paper, only **breast cancer, depression, MACE,
T2D, autoimmune (RA proxy) and urologic** are actually in it.

**A trap worth naming:** Table 3 *does* contain `ICD-9 620 Noninflam Dis Ovar/Adnex`
(mean 0.859, disutility −0.0044). That is a **benign** ovarian/adnexal disorder, **not
ovarian cancer.** A keyword search for "ovar" in this table returns a value that would
understate ovarian cancer by more than an order of magnitude. It is not used here.

Likewise `ICD-9 797 Senility w/o Psychosis` is not a dementia diagnosis, and
`ICD-9 569 Oth Intestinal Disorders` is not colorectal cancer.

## 2.2 Familial hypercholesterolemia — the one row where the repo's structure is right

`ICD-9 272 Dis of Lipoid Metabolism`: disutility **−0.0049**, the **second smallest** in
the whole catalog among significant rows.

This is the correct and important answer, not a disappointing one: **hyperlipidemia is
close to asymptomatic, so it carries almost no direct utility decrement.** The health
loss in FH is **entirely** in the MACE events it causes. Therefore:

- **Do not** assign FH a utility decrement of its own. Doing so would double-count
  against the MACE decrement.
- The FH pathway should be valued as *(excess lifetime MACE risk) × (MACE decrement ×
  duration)*, with the decrement taken from the MI/angina/CVD rows above.
- `econ/params.py` appears to do this correctly already — there is no `qaly_loss_fh`,
  and FH routes through MACE. **Record this as a design decision that is right, and
  guard it**: a future "add FH utility decrement" change would be a regression.

Direction of error if ignored: adding an FH-specific decrement **overstates** benefit.

## 2.3 Colorectal cancer — CONTESTED. Instrument choice moves it more than the value itself

The catalog the repo cites has no colorectal row (§2.1.3), so this had to be sourced
independently. Two defensible sources exist and **they disagree by more than the
parameter is worth.**

| health state | utility | uncertainty as published | instrument | valuation / country | source |
|---|---|---|---|---|---|
| Stage I–III CRC, >1 yr post-surgery | **0.90** | meta-regression base case; **no SE in abstract**; component effects P<0.001–0.008 | **self-administered TTO** | direct TTO elicitation, **26 studies, mixed countries** | Djalalov S, et al. "A Review and Meta-analysis of Colorectal Cancer Utilities." *Med Decis Making* 2014;34:809–18. **PMID:24903121** |
| Stage IV CRC | **0.71** — **DERIVED HERE**, not published: `0.90 − 0.19`. The paper publishes the **coefficient −0.19**, not the level. | decrement **−0.19**, P<0.001 | " | " | " |
| Elicitation at 3 mo vs >1 yr post-surgery | **−0.05** | P=0.008 | " | " | " |
| Stage I rectal / stage I–II colon | **0.74** (median 0.75) | **no SE published** | **Standard Gamble** | **US** (Indiana), n=81 | Ness RM, Holmes AM, Klein R, Dittus R. "Utility valuations for outcome states of colorectal cancer." *Am J Gastroenterol* 1999;94:1650–7. **PMID:10364039** |
| Stage III colon | **0.67** (median 0.75) | " | SG | US, n=81 | " |
| Stage II/III rectal, no ostomy | **0.59** (median 0.60) | " | SG | US, n=81 | " |
| Stage II/III rectal, **with ostomy** | **0.50** (median 0.55) | " | SG | US, n=81 | " |
| Stage IV colon or rectal | **0.25** (median 0.20) | " | SG | US, n=81 | " |

### The disagreement, stated numerically

| comparison | Djalalov (TTO meta) | Ness (US SG) | gap |
|---|---|---|---|
| early-stage CRC | 0.90 | 0.74 | **0.16** |
| stage IV CRC | 0.71 | 0.25 | **0.46** |

**A 0.46 utility gap on stage IV is larger than most whole-condition decrements in this
document.** It is driven by instrument (TTO vs SG — SG reliably yields lower values for
severe states because it prices risk of death) and by respondent frame (Djalalov pools
patient self-ratings; Ness interviewed post-adenoma patients valuing *described
hypothetical* states).

**Therefore: do not pick one.** Per the task's instruction to flag rather than choose,
`qaly_loss_cancer`'s colorectal half is **CONTESTED**. The defensible move is to carry
both as a scenario range and report the CRC pathway's value as an interval that
*includes* the instrument disagreement, because that disagreement is real epistemic
uncertainty and not sampling noise.

### Direction-of-error guidance, if one must be chosen

- Djalalov **0.90** is the better-evidenced (6,546 respondents, 351 utilities,
  meta-regression) and **errs toward understating** benefit (high utility → small
  decrement → small QALY gain). It is also **mixed-country**, so using it alongside
  Sullivan's US-tariff rows mixes valuation approaches.
- Ness **US SG** is valuation-consistent with a US payer perspective and errs toward
  **overstating** benefit, and rests on **n=81 from 1999**.
- Djalalov's base case is a **meta-regression prediction for a specific covariate
  profile** (stage I–III, >1 yr post-surgery, self-administered TTO) — not a raw pooled
  mean. Quoting it without that profile misstates it.

**What would settle it:** the Djalalov full text's regression table (SEs for each
coefficient), and a US-tariff EQ-5D study in CRC survivors. A US EQ-5D-5L CRC cohort
with the Pickard 2019 US value set would be the ideal and, as far as this search
reached, does not exist in a form that reports SEs.

## 2.4 Parkinson's disease — a genuinely usable value with a published CI

| health state | utility | uncertainty as published | instrument | valuation / country | source |
|---|---|---|---|---|---|
| Parkinson's disease, pooled across severity | **0.60** | **95% CI 0.55–0.65**; **I² = 99.81%** | **EQ-5D** (3L and 5L pooled) | **mixed — 79 studies, multi-country tariffs** | Bhanupriya R, Haridoss M, Lakshmi GS, Bagepally BS. "Health-related quality of life in Parkinson's disease: systematic review and meta-analysis of EuroQol (EQ-5D) utility scores." *Qual Life Res* 2024;33:1781–93. **PMID:38581635** |
| PD caregivers | 0.71 | 95% CI 0.61–0.81; I² = 94.88% | EQ-5D | mixed | " |
| PD by Hoehn & Yahr stage | **0.733 → −0.106** across H&Y 1→5 | linear mixed model, n=1,823 observations | **EQ-5D-3L** | **Sweden** (PARKreg) | Norlin JM, Kellerborg K, Odin P. *PharmacoEconomics* 2021;39:1141–9. **PMID:34231134** |

**This is the only condition in this document with a published 95% CI**, which makes it
the only one where a beta can be honestly parameterized:

- SE derived from the CI: `(0.65 − 0.55) / 3.92 = **0.0255**`
- Method of moments: **beta(α = 220.7, β = 147.1)** — a real distribution with real
  width, unlike the degenerate spikes from Sullivan's SEs in §2.1.2.

**Three caveats, all material:**

1. **I² = 99.81% is essentially total heterogeneity.** The CI is a confidence interval
   on the *mean of a wildly heterogeneous set*, not a credible interval for "the" PD
   utility. It understates the uncertainty a decision-maker faces. The meta-regression
   found **disease duration negatively correlated with utility (P<0.05)**, so a single
   pooled value is averaging over disease stage — exactly the aggregation the repo's own
   comment criticizes for `qaly_loss_mace`.
2. **Mixed valuation sets.** 79 studies across many countries and both EQ-5D-3L and
   EQ-5D-5L. Using this alongside Sullivan's US-Shaw-D1 rows **mixes valuation sets** —
   the specific error the task names. It must be declared, not silently combined.
3. **Norlin's H&Y range goes negative (−0.106).** Utilities below zero mean states
   valued as worse than dead. A **beta distribution cannot represent this** — beta's
   support is [0,1]. Any severity-stratified PD model needs a shifted/scaled beta or a
   different family. This is the §1.5 support-matching principle biting again, in the
   opposite direction from the celiac case.

**Converting to a decrement (and why it must be labeled):**
Against the age-matched US referent from §2.1.1 (PD mean onset ~60):

| referent | value | PD utility | decrement |
|---|---|---|---|
| US adults 60–69 (Sullivan Table 1) | 0.823 | 0.60 | **0.223** |
| US adults 70–79 (Sullivan Table 1) | 0.790 | 0.60 | **0.190** |

> **This subtraction mixes valuation sets** (US Shaw D1 minus multi-country pooled) and
> is recorded here as an explicit, labeled derivation — **not** as a sourced decrement.
> It is shown because a decrement is what the model needs and because stating the
> mixture openly is better than a value whose referent is unrecorded. It is the
> **best defensible substitute**, and it errs in an **unknown** direction because the
> tariff mixture's sign is not determinable without knowing the study weights.

Note the **repo's `qaly_loss_parkinsons` = 3.0 QALYs** implies, at a 0.22 annual
decrement, roughly **13–14 undiscounted years** of disease — which is plausible for PD
but is nowhere stated in the parameter. That unstated duration is precisely the §1.1
defect, now quantified for one condition.

## 2.5 Celiac disease — sourced, but UK tariff, and the state structure is the finding

`qaly_loss_celiac` = 0.6 QALYs is currently tiered `assumption` with no citation (which
is honest). A sourced alternative exists:

Norström F, Myléus A, Nordyke K, et al. "Is mass screening for celiac disease a wise
use of resources? A health economic evaluation." *BMC Gastroenterol* 2021;21:159.
**PMID:33836647**, PMC8034082.

| health state | utility (age-dependent range) | uncertainty as published | instrument | valuation set | notes |
|---|---|---|---|---|---|
| A — symptom-free, undiagnosed | **0.81–0.94** | **no SD/CI in main text** | EQ-5D-3L | **UK, Dolan tariff** | age-specific; supplementary Table S1 |
| B — symptomatic, undiagnosed | **0.69–0.87** | " | EQ-5D-3L | UK Dolan | the state the model's benefit comes from |
| C — under clinical evaluation, undiagnosed | **0.56–0.78** | " | EQ-5D-3L | UK Dolan | lowest state |
| D — diagnosed, compliant with gluten-free diet | **0.81–0.94** | " | EQ-5D-3L | UK Dolan | **identical to state A** |
| E — diagnosed, non-compliant | **0.79–0.89** | " | EQ-5D-3L | UK Dolan | |

Underlying data: the ETICS school screening (13,279 children screened, 240 diagnosed)
plus a Swedish Celiac Association survey of **1,031 adults**.

**Three things this settles:**

1. **The valuation set is UK (Dolan), not US.** Mixing it with Sullivan's US Shaw-D1
   rows is the named error. Declare or convert; do not blend silently.
2. **State A = State D (0.81–0.94).** The model asserts **no utility gain from
   diagnosing symptom-free celiac disease.** This is a direct, sourced endorsement of
   the logic already in `penetrance_celiac_given_dq` (0.03) — only the symptomatic
   fraction can generate value. The implied decrement is
   **State D − State B ≈ 0.07–0.12**, i.e. the *diagnosis* benefit, and it applies
   **only to symptomatic undiagnosed cases.**
3. **Discounting: the source discounts QALYs at 3%** (reporting €40,105/QALY discounted
   vs €31,948/QALY undiscounted). **The state utilities themselves are undiscounted
   weights** — it is the aggregation that is discounted. So the *utilities* above are
   safe to import; the €/QALY figures are not.

**Direction of error:** the repo's 0.6 QALYs against a sourced annual decrement of
0.07–0.12 implies ~5–9 years of symptomatic undiagnosed disease. Plausible, but unstated
— the same §1.1 defect. Note also that the repo's `qaly_loss_celiac` applies to
*untreated* celiac, whereas the sourced decrement is *diagnosis benefit in symptomatic
cases*, so they are not the same quantity.

## 2.6 Severe cutaneous adverse reactions — U2 is now SOURCED (with a large caveat)

§3 previously recorded SCAR as absent from the literature reachable here. **That was
wrong and is corrected:** a direct EQ-5D-5L measurement exists.

Perwitasari DA, Febriana SA, Tristiana RS. "Quality of Life of Drug Reaction with
Eosinophilia and Systemic Symptom (DRESS) and Stevens-Johnson Syndrome (SJS) and/or
Toxic Epidermal Necrolysis (TEN) Patients." *Patient Prefer Adherence* 2021;15:329–35.
**PMID:33623374**, PMC7894792.

| health state | utility | uncertainty as published | instrument | valuation / country | n |
|---|---|---|---|---|---|
| **DRESS** | **0.61** | **no SE/CI**; between-group p<0.01 | **EQ-5D-5L** | Indonesia (Yogyakarta) | 58 total |
| **SJS** | **0.08** | " | EQ-5D-5L | " | " |
| **SJS/TEN overlap** | **0.03** | " | EQ-5D-5L | " | " |

(EQ-VAS for the same groups: 73.36 / 57.93 / 50.00.)

**Caveats, and they dominate the value:**

- **These are near-zero utilities — states valued as barely better than dead.** That is
  credible for acute TEN and it means the *decrement* is ~0.8–0.9 against any plausible
  referent. But it is an **acute, cross-sectional measurement**: SJS/TEN resolves or
  kills over days-to-weeks. **A decrement of 0.85 is worth ~0.016 QALYs over a week and
  ~0.85 QALYs over a year.** Duration is the entire parameter. Importing 0.85 without a
  duration would overstate the pathway by one to two orders of magnitude.
- **n=58, single center, Indonesia.** The valuation set is not US. Small sample, no SEs.
- **Utility below the beta-fitting comfort zone:** μ=0.03 with no published SE cannot be
  fitted; and a beta on a decrement of 0.9 is near its boundary.
- **The acute episode is not the whole burden.** Yang CW, Cho YT, Chen KL, et al.
  "Long-term Sequelae of Stevens-Johnson Syndrome/Toxic Epidermal Necrolysis."
  *Acta Derm Venereol* 2016;96:525–9. **PMID:26582440** — in 102 admitted patients,
  **cutaneous sequelae 44.1% and ocular sequelae 44.1%**, plus irreversible CKD, ILD and
  new autoimmune disease in a handful. So the correct structure is
  **(acute decrement × short duration) + (sequelae decrement × long duration)**, and the
  sequelae utilities are **not** sourced by anything found here.

**Verdict: adoptable as a labeled substitute for the acute state only**, with the
duration and the sequelae both flagged as unsourced. It errs toward **understating** the
pathway if sequelae are omitted, and toward **massively overstating** it if the acute
decrement is applied over a long horizon.

## 2.7 Abacavir — the repo's cited source says something different from the repo's label

`PGX_CEA["HLA-B*57:01/abacavir"]` carries `"src": "Schackman 2008 — cost-saving"`.

The paper: Schackman BR, Scott CA, Walensky RP, Losina E, Freedberg KA, Sax PE. "The
cost-effectiveness of HLA-B*5701 genetic screening to guide initial antiretroviral
therapy for HIV." *AIDS* 2008;22:2025–33. **PMID:18784465**, PMC2648845.

What it actually reports:

- HLA-B*5701 testing added **0.04 quality-adjusted months** at an incremental cost of
  **$110**, giving **$36,700/QALY** versus no testing.
- Conclusion, verbatim in substance: testing is cost-effective **only if**
  abacavir-based treatment is as effective as, and costs less than, tenofovir-based
  treatment.
- **QALYs and costs are discounted at 3% per annum.**

**Three findings:**

1. **"Cost-saving" misdescribes the source.** $36,700/QALY is cost-*effective* at a
   $100k threshold; it is not cost-saving. Cost-saving means dominant — negative
   incremental cost — and the paper reports **+$110**. A reader auditing the PGx arm on
   the strength of the word "cost-saving" would be misled about the strongest pathway in
   the portfolio (per `pgx_cea_resolution.py`, abacavir is *"the only one"* whose effect
   gate passes).
2. **The paper's effect size is 0.04 quality-adjusted months ≈ 0.0033 QALYs** at the
   strategy level. This is **not** directly comparable to the repo's `qaly: 0.30`, which
   is a per-event decrement before `p_rx × p_adr × rrr` is applied — so this is not a
   90× discrepancy claim. But it does **bound** the pathway: whatever decrement and
   probabilities are used, a US model of this pathway produced ~0.003 QALYs per person
   screened, and the repo's pathway should be checkable against that order of magnitude.
3. **The paper's QALYs are already discounted at 3%.** `econ/params.py` sets
   `discount_rate = 0.03`. **Importing a discounted QALY figure from this paper into the
   engine would discount it twice.** This is the task's explicit warning, and it is live
   here because the abacavir row is the one PGx pathway whose effect is supported.

**This does not source the 0.30.** Consistent with `pgx_cea_resolution.py`, the utility
remains `UNSOURCED_AND_DISPUTED`. Schackman is a CEA: it **consumes** a utility from
elsewhere. What would settle it is Schackman's own utility input (the CEPAC model's
HIV-state utilities and its HSR decrement) traced to *its* upstream source.

## 2.8 Ovarian cancer — NOT SOURCED, and the gap is real

No usable value was found.

- **Absent from the catalog the repo cites** (§2.1.3). The `ICD-9 620 Noninflam Dis
  Ovar/Adnex` row is a benign condition and must not be used.
- **Absent from the cancer-stage systematic review** (Eur J Health Econ 2021,
  PMC8526485): searched for ovarian explicitly — *"No data reported ... The document
  does not include studies specifically reporting health state utility values stratified
  by stage for ovarian cancer."*
- The BRCA1/BRCA2/PALB2 anchors therefore rest, for their ovarian component, on
  `qaly_loss_cancer` = 2.5, a **solid-tumor average** with no ovarian-specific evidence
  behind it.

**Best defensible substitute:** use the breast-cancer decrement (§2.1.2,
ICD-9 174, −0.0156, US Shaw D1) for the breast component and **declare the ovarian
component unsourced**, rather than letting one 2.5-QALY constant cover both. Ovarian
cancer has markedly worse stage-at-diagnosis and survival than breast, so a
breast-derived value **understates** ovarian burden — i.e. substituting breast for
ovarian is **conservative** for the BRCA pathways.

**What would settle it:** a prospective EQ-5D cohort in ovarian cancer patients with a
US value set (Shaw D1 for 3L, or Pickard 2019 for 5L), reporting means and SEs by
FIGO stage and by treatment phase. As far as this search reached, it does not exist in
that form.

## 2.9 Breast cancer — the catalog value is implausibly small and needs a cross-check

`ICD-9 174 Malig Neo Female Breast`: CLAD disutility **−0.0156**, unadjusted mean EQ-5D
**0.803** against a female population mean of **0.854** (§2.1.1).

### The age trap — and why it vindicates the CLAD estimate

It is tempting to say: the unadjusted gap is `0.854 − 0.803 = 0.051`, so the "real"
decrement is 0.051 and the CLAD −0.0156 is an artifact of over-adjustment.
**That reasoning is wrong, and Table 1 contains the refutation.**

The **breast-cancer group has mean age 64**. The **0.854 female mean is all-ages, mean
age 46** (Table 1). So most of the 0.051 gap is the *age gradient*, not the cancer.
Using the age-matched decade from §2.1.1:

| referent | value | breast group | implied decrement |
|---|---|---|---|
| US female, **all ages** (mean age 46) | 0.854 | 0.803 | **0.051** ← confounded by age |
| **US adults 60–69** (age-matched) | **0.823** (SE 0.0034) | 0.803 | **0.020** |
| CLAD fully-adjusted (age + comorbidity + SES) | — | — | **0.0156** |

**0.051 overstates the age-matched decrement by 2.55×.** And the age-matched raw gap
(**0.020**) converges closely on the fully-adjusted CLAD estimate (**0.0156**) — the
residual being comorbidity, income and education. **That convergence is evidence the
CLAD adjustment is doing what it should**, not over-adjusting.

**So the breast-cancer decrement really is small (~0.016–0.020 annually), and any
pairing against an unmatched well state inflates it.** This is the clearest single
demonstration in this document of why "a decrement must state what it is subtracted
from" is not pedantry: the same source yields 0.016, 0.020 or 0.051 depending purely on
the referent, a **3.3× spread** with no new data.

| option | well state | decrement | sound? |
|---|---|---|---|
| A | covariate-matched predicted utility (needs the online supplement) | **−0.0156** (CLAD) | **yes** — preferred |
| B | **US adults 60–69 = 0.823** (SE 0.0034), age-matched | **−0.020** (derived here) | **yes**, for an age-64 cohort |
| B′ | US female all-ages = 0.854 | −0.051 | **NO — age-confounded, 2.55× too large** |
| C (**current repo**) | 0.85 (unsourced, mis-attributed) | from a 2.5-QALY constant | **no** |

Caveat on option B: Table 1 reports age bands and sex **separately**, with no age×sex
cross-tabulation, so an exactly age-*and*-sex-matched referent is not available from the
published table. Females run ~0.014 below the all-adult mean, so a sex-matched referent
would make the decrement **smaller** than 0.020, not larger. What would settle it: the
age×sex cell from the MEPS 2000/2002 public-use files, or the paper's online supplement.

### The same check applied to `utility_post_event` (0.85 → 0.70)

The repo's implied decrement for "established cardiovascular disease" is **0.15**.
Against the catalog's own cardiac rows:

| catalog row | disutility | repo's 0.15 is |
|---|---|---|
| 414 Oth Chr Ischemic Hrt Dis | 0.0336 | **4.5× larger** |
| 410 Acute Myocardial Infarct | 0.0409 | **3.7× larger** |
| 436 CVA (stroke) | 0.0524 | **2.9× larger** |
| 428 Heart Failure | 0.0635 | **2.4× larger** |

**The repo's implied CVD decrement exceeds every cardiac row in the catalog it cites,
including heart failure, by at least 2.4×.** Since `utility_post_event` feeds the MACE
state and `qaly_loss_mace` anchors the CAD/FH path — ranked third by NMB share — this
is the same class of finding as the breast-cancer pairing and should be corrected
alongside it. Direction of error: **overstates** MACE-averting benefit.

Cross-check attempted and **not** resolved: no US-tariff EQ-5D breast-cancer cohort with
published SEs was located. The stage-stratified review (PMC8526485) offers breast values
but from **China (EQ-5D-3L), Korea (SG), Taiwan (SG/TTO), Sweden (TTO/EQ-5D-3L)** and one
**US Standard Gamble** study (Schleinitz 2006: stage IV vs I disutility −0.265; vs II
−0.195; vs III −0.142) — **none with SEs, and none on the US EQ-5D tariff.**

---

# Part 3 — Coverage summary and `UNSOURCED` register

## 3.1 What this document supplies, by condition

| condition | repo param | status | best sourced value | has published uncertainty? | valuation set |
|---|---|---|---|---|---|
| US well state, **age-specific** | `utility_healthy` | **SOURCED, PSA-ready** | 0.922→0.736 by decade | **YES — SE 0.0019–0.0062** | US Shaw D1 |
| Breast cancer | `qaly_loss_cancer` | **SOURCED (point)** | **−0.0156** (CLAD) or −0.020 vs **age-matched** 0.823. **NOT −0.051** (age-confounded, §2.9) | SE published but **not credible** (§2.1.2) | US Shaw D1 |
| Colorectal cancer | `qaly_loss_cancer` | **CONTESTED** | 0.90 (TTO meta) vs 0.74/0.25 (US SG) | no SEs; **0.46 instrument gap** | mixed / US |
| Ovarian cancer | `qaly_loss_cancer` | **UNSOURCED (U1)** | — | — | — |
| MACE / CAD | `qaly_loss_mace`, `utility_post_event` | **SOURCED (point)** | MI −0.0409; angina −0.0412; CVD −0.0336; stroke −0.0524; HF −0.0635 | SE published, not credible | US Shaw D1 |
| FH / hyperlipidemia | (none — correct) | **SOURCED, and repo structure is right** | −0.0049 | SE published, not credible | US Shaw D1 |
| Depression | `qaly_loss_depression` | **SOURCED (point)** | −0.0625 (ICD-9 311) | SE published, not credible | US Shaw D1 |
| Parkinson's | `qaly_loss_parkinsons` | **SOURCED with real CI** | 0.60 utility | **YES — 95% CI 0.55–0.65** (but I²=99.8%) | **mixed, multi-country** |
| Celiac | `qaly_loss_celiac` | **SOURCED (point)** | decrement 0.07–0.12 (D vs B) | no SD/CI | **UK Dolan** |
| SCAR / SJS-TEN | none in repo | **SOURCED — ACUTE EPISODE ONLY** | SJS 0.08; SJS/TEN 0.03; DRESS 0.61. **⚠ These are acute-phase (days–weeks) states. Do NOT import as chronic utilities — see §2.6; sequelae unsourced (U8)** | no SEs, n=58 | Indonesia |
| Abacavir HSR | `PGX_CEA` 0.30 | **UNSOURCED (U2)** | — | — | — |
| Clopidogrel non-response | `PGX_CEA` 0.20 | **UNSOURCED (U3)** — and not a health state | — | — | — |
| Lynch-spectrum (endometrial etc.) | `Colorectal` anchor | **UNSOURCED (U4)** | — | — | — |
| Dementia | `qaly_loss_dementia` | **UNSOURCED (U5)** — absent from cited source | proxy only: −0.1997 "Senility w/o Psychosis" | not credible | US Shaw D1 |
| Iron overload | `qaly_loss_iron_overload` | **UNSOURCED (U6)** — absent from cited source | — | — | — |
| Substance use | `qaly_loss_substance_use` | **UNSOURCED (U7)** — absent from cited source | — | — | — |
| Autoimmune (RA exemplar) | `qaly_loss_autoimmune` | **SOURCED (point)** | −0.0844 (ICD-9 714) | SE published, not credible | US Shaw D1 |
| Urologic | `qaly_loss_urologic` | **SOURCED (point)** | −0.0159 (ICD-9 592) | SE published, not credible | US Shaw D1 |
| T2D | `qaly_loss_t2d` | **SOURCED (point)** | −0.0351 (ICD-9 250) | SE published, not credible | US Shaw D1 |

**Headline counts.** Of the conditions the engine values: **11 now have a defensible
sourced point estimate with a named instrument and valuation set**, **2 have a
genuinely usable published uncertainty estimate** (age-specific US well state;
Parkinson's), **1 is contested between two defensible sources**, and **7 remain
unsourced**. **No condition has both a US-tariff decrement AND a credible SE** — which
is the direct answer to the question the methods audit asked.

## 3.2 `UNSOURCED` register — what would settle each

| # | condition | current repo value | why no value is supplied | what would settle it |
|---|---|---|---|---|
| U1 | **Ovarian cancer** | inside `qaly_loss_cancer` = 2.5 | absent from the cited catalog; absent from the stage-stratified systematic review (§2.8). The `ICD-9 620` row is a **benign** condition and is a trap. | Prospective EQ-5D cohort in ovarian cancer with a **US** value set (Shaw D1 / Pickard 2019), means + SEs by FIGO stage and treatment phase. Substitute meanwhile: breast decrement, which **understates** ovarian. |
| U2 | **Abacavir hypersensitivity** (HLA-B*57:01) | 0.30 vs 0.50, disputed 1.67× | `pgx_cea_resolution.py` adjudicates `UNSOURCED_AND_DISPUTED`. Genre: Schackman 2008 is a CEA — it **consumes** a utility. Its own reported effect is 0.04 QALY-months, **discounted at 3%** (§2.7). | Schackman's utility *input* (CEPAC HIV-state utilities + HSR decrement) traced to its upstream source, with instrument, valuation set and SE. HSR is acute (days–weeks): the right parameter is an **episode** QALY decrement, not a chronic state utility. |
| U3 | **Clopidogrel non-response** (CYP2C19 LOF) | 0.20 vs 0.35, disputed 1.75× | `UNSOURCED_AND_DISPUTED`, **and the effect is unsupported** — the registered 0.50 RRR is what TAILOR-PCI was powered to detect and did not find. | **Structural, not a literature gap: "non-response" is not a health state and should not carry a utility.** Route it to the MACE decrement (§2.1.2) times a defensible excess-event probability. A utility of its own double-counts against MACE. |
| U4 | **Lynch-spectrum extracolonic cancers** (endometrial, ovarian, gastric, urothelial) | folded into the `Colorectal` anchor | MLH1/MSH2/MSH6/PMS2 carry `coi_key: "Colorectal"`, but Lynch confers substantial endometrial and other risk. No endometrial utility was sought or found; the colorectal value is doing duty for a multi-site syndrome. | Site-specific utilities for endometrial and urothelial cancer on a **US** tariff with SEs, plus a site-weighted aggregation using PLSD (Dominguez-Valentin 2020) site incidences — which the repo already cites for penetrance. |
| U5 | **Dementia** | `qaly_loss_dementia` = 4.0 | ICD-9 331/290 **absent** from the cited catalog. Nearest row is `797 Senility w/o Psychosis` (−0.1997) which is **not a dementia diagnosis** and is drawn from n=131 at mean age 82. | A US-tariff EQ-5D or HUI3 study in diagnosed Alzheimer's/dementia by severity, with SEs — plus a **proxy-respondent** flag, since self-reported EQ-5D in moderate-severe dementia is unreliable. |
| U6 | **Hereditary hemochromatosis / iron overload** | `qaly_loss_iron_overload` = 1.0 | ICD-9 275.0 **absent** from the cited catalog. | EQ-5D in clinically expressed HH (cirrhosis, arthropathy, cardiomyopathy) with SEs. Thin literature expected: most C282Y homozygotes never express, so cohorts are small and selected. |
| U7 | **Substance-use disorder** | `qaly_loss_substance_use` = 1.5 | ICD-9 303–305 **absent** from the cited catalog. | Substance-specific utilities with SEs; a single "condition class" decrement is not defensible across alcohol/opioid/stimulant disorders. |
| U8 | **SJS/TEN long-term sequelae** | none | acute utilities now sourced (§2.6), but **44.1% cutaneous and 44.1% ocular sequelae** (PMID:26582440) have **no utility values** located. | Utility study in SJS/TEN survivors ≥1 year post-episode, ideally EQ-5D with a US tariff and SEs. |

## 3.3 Recommended next actions, ranked by effect on the 63.7% term

1. **Fix the PMID in 13 citations** (§1.0). One-line change, removes a camouflaged
   mis-citation. Zero numeric effect, large integrity effect.
2. **Make the well state age-specific** using §2.1.1 — nine published values with
   credible SEs, available today. This is the **only** fully PSA-ready block in this
   document, and the 0.922→0.736 age gradient is larger than any single condition's
   decrement.
3. **Re-pair the breast-cancer decrement with an AGE-MATCHED referent** (§2.9): use the
   CLAD −0.0156, or −0.020 against the age-matched 60–69 decade mean of 0.823. **Do not
   use −0.051 against the all-ages female mean of 0.854** — that is age-confounded and
   2.55× too large. Currently the largest anchor group rests on an internally
   inconsistent pairing; the fix makes the decrement *smaller*, not larger.
   Apply the same check to `utility_post_event`, whose implied 0.15 CVD decrement
   exceeds every cardiac row in the cited catalog by ≥2.4× (§2.9).
4. **Do NOT implement METHODS-AUDIT §3.3 by sampling `qaly` from Sullivan's published
   SEs** (§2.1.2). It would collapse the credible interval and manufacture false
   precision on the largest term. Until real SEs exist, sample `qaly` from a
   **stipulated, labeled scenario range** and say so — consistent with `econ/psa.py`'s
   own stated rule.
5. **Restructure `qaly_loss_*` into (annual decrement × duration × discount factor)**
   so each input carries its own provenance and distribution. This is the only change
   that makes the 63.7% term auditable, and it is what §1.1 shows is currently missing.
6. **Split `qaly_loss_cancer`** into breast and colorectal (§1.2, §2.3). One constant
   covering both is a shared placeholder on the majority of gene anchors.
7. **Route clopidogrel to MACE and delete its standalone utility** (U3) — a structural
   fix that removes a double-count rather than sourcing a number.
8. **Fix `psa.py::SampledParameter.draw` to honor `dist`** (§1.4b) and **stop
   manufacturing spreads in `value_of_information._beta/_gamma`** (§1.4c). Both are
   prerequisites for any of the above to reach the reported interval.
