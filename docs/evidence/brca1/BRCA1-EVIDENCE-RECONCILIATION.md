# BRCA1 evidence reconciliation

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Two specialists were run independently — one clinical genetics /
oncology / epidemiology, one HEOR / decision science / biostatistics —
with deliberately different remits. This records where they agreed,
where they disagreed, and what the primary source settled.

**They agreed on the decisive question and reached it by different
routes**, which is the strongest form of confirmation available here.

---

## Q1 — Age-specific penetrance: is there an accessible source?

| | |
|---|---|
| **Clinical specialist** | **YES.** PMID 32676552 (PMC7353955), full text, Table 2: BRCA1 breast and ovarian cumulative risk at ages 30/40/50/60/70/80 with intervals. Two further accessible age-banded sources found (PMID 42530926, PMID 38333895). |
| **HEOR specialist** | Reported the primary source's age bands as inaccessible (supplement not served by the full-text endpoint) and treated the cumulative-to-80 figure plus the stated incidence plateau as what was retrievable. |
| **Primary source** | The clinical specialist located a *different* source, not a better route to the same one. No disagreement on fact. |
| **Code implication** | `econ/lifetime/brca1/penetrance.py`, curves `BREAST` and `OVARIAN`. |
| **Decision** | **PASS.** Use PMID 32676552. |
| **Validation consequence** | The paywall no longer caps the tier. Two other things do — see Q1b and Q5. |

### Q1b — The finding that actually mattered: the three sources are not interchangeable

The clinical specialist established that the candidates differ in how
they handle risk-reducing surgery, and that this — not ascertainment
quality — decides admissibility:

| Source | Surgery handling | Verdict |
|---|---|---|
| **32676552** | follow-up **censored at oophorectomy** | **CHOSEN.** The only curve a surgery effect may be applied to. |
| 42530926 | **not censored** — incidence already net of surgery received | **REJECTED as penetrance** despite *better* ascertainment. Multiplying it by a surgery effect counts the surgery twice. Also prints a cumulative value outside its own interval. |
| 38333895 | not stated | **REJECTED as base case** despite the *best* ascertainment (88% population/hospital series). East Asian population; its own authors require recalibration to local incidence. Retained as an external check on the age *gradient*. |

Picking the best-ascertained curve and multiplying it by a surgery
effect would have been a category error, and it is the error a
quality-ranked source list invites.

**Recorded validity flag:** PMID 32676552's own study table classifies
its largest contributing cohort as population-based, while that
cohort's abstract reports 94% family-clinic ascertainment. Family
ascertainment inflates penetrance, so the pooled estimate is weighted
by a study whose ascertainment the pooling misdescribes — biasing
**upward**. Recorded in `limitations`, not corrected.

---

## Q2 — The mortality hazard ratio: what causal contrast is it?

**Both specialists reached the same classification independently.**

| | |
|---|---|
| **Clinical specialist** | "Not a randomized RRM-vs-surveillance effect… a time-varying within-cohort contrast among women *who already knew their genotype*." Noted two contradictory confidence intervals and **two contradictory adjustment sets printed in the same paper**. |
| **HEOR specialist** | "Unambiguously NO… surgery versus intensive surveillance among women already known to be BRCA1 carriers and already under specialist follow-up." Forced by four textual facts: eligibility required an existing DNA result; observation began at that result; the authors state all women were counseled and aware; the comparator was annual MRI from 25 with ~97% attendance. |
| **Primary source** | Confirms both. No disagreement. |
| **Decision** | `SURGERY_VS_SURVEILLANCE_AMONG_KNOWN_CARRIERS`. **INADMISSIBLE as a quantitative input.** |
| **Code implication** | `econ/lifetime/brca1/mortality_hr_audit.py`. `admissible_as_input` is empty. |

### The decomposition that settles the magnitude

The HEOR specialist computed cause-specific crude rates from the
paper's own Tables 1 and 3 (BRCA1, per 1000 person-years):

| Cause | surgical | surveillance | rate ratio |
|---|---|---|---|
| all causes | 1.504 | 4.413 | 0.341 |
| breast cancer | 0.150 | 1.698 | 0.089 |
| **non-breast-cancer** | **1.354** | **2.716** | **0.499** |
| ovarian cancer | 0.752 | 1.613 | 0.466 |
| other malignancy | 0.602 | 1.103 | 0.545 |

**Bilateral mastectomy cannot halve ovarian-cancer mortality.** Of the
all-cause rate difference, **46.8% is not attributable to breast
cancer** — it is differential oophorectomy uptake (77% vs 57%, four
years younger), birth cohort (1970 vs 1967), and the healthy-user
selection the authors concede.

Time-dependent exposure coding removed the immortal-time artifact —
correctly, and worth crediting. It did nothing to confounding by
indication. This decomposition does not appear in the literature: 145
citing articles were screened and no re-analysis was found.

**Breast-cancer-specific HR 0.06 (0.01–0.46)** is the only endpoint
with a plausible causal reading, and it rests on **one death**. An
interval spanning a factor of 46 is not a parameter. Admitted as a
`DIRECTIONAL_PLAUSIBILITY_CHECK` only.

**Interval discrepancy, recorded not resolved:** Results text and
Table 3 state 0.20–0.80; the abstract states 0.20–0.90. No erratum
indexed. Both specialists flagged it independently. Implies log-scale
standard errors of ~0.354 vs ~0.384.

---

## Q3 — Background versus excess cancer mortality

| | |
|---|---|
| **HEOR specialist** | Structure A (incidence-mediated) only, with six grounded reasons. Found a published **partitioned hybrid** (PMID 38334999) applying a direct all-cause RRSO effect restricted to cancer-free women — and was careful that this is *not* naive double counting, while noting the parameter still embeds cancer signal. |
| **Clinical specialist** | Independently supplied the decisive input: MRI surveillance cuts BRCA1 breast-cancer **mortality** (HR 0.20, 0.10–0.43) while leaving **incidence** unchanged (HR 1.12, 0.88–1.43). |
| **Decision** | `GENERAL_POPULATION_PLUS_EXCESS`, Structure A only. `NAIVE_ADDITIVE_DOUBLE_COUNTED` is forbidden in production. |
| **Code implication** | `BackgroundMortalityTreatment`, four named variants each declaring the evidence form it requires. |
| **Validation consequence** | Bias measured, not assumed — see below. |

**Measured bias.** `tools/brca1_background_bias.py` sweeps the share of
background all-cause hazard that *is* breast/ovarian cancer death,
because that share is not vendored. Worst ΔLY bias across ages 30–60
and shares 0–8%: **+0.0120 years, 1.5% of the delta**. At a 0% share
the treatments coincide, which checks the sweep itself. The bias is
small at plausible shares but grows linearly, so the choice cannot be
made without sourcing the share.

**The incidence/mortality dissociation is now a hard constraint.** A
model that routes the MRI mortality effect through incidence, or
applies an incidence effect to mortality, is wrong by construction —
and the clinical specialist's figures make that detectable.

---

## Q4 — Which effects may be used at all

| Effect | Decision | Basis |
|---|---|---|
| RRM → breast **incidence** | **USE.** 2 vs 162 per 10,000 person-years (PMID 41931296, Swedish nationwide, full text) | Note: occult cancers found at surgery were assigned to the no-surgery arm, which widens the contrast. |
| RRM → residual breast risk | **USE, non-zero.** 2 per 10,000 person-years | Never model as elimination. |
| RRSO → **ovarian incidence** | **REFUSE.** Only "80–95%" as-cited, no interval, no design | The headline preventive effect for the deadlier cancer, and it is unsourced. |
| RRSO → all-cause mortality | Available: BRCA1 **HR 0.28 (0.20–0.38)**, reported separately from BRCA2 (PMID 38421677) | Structure B only; not used in base case. |
| **RRSO → breast incidence in BRCA1** | **REFUSE — model as zero.** Two retrieved meta-analyses conflict: OR 0.62 (0.51–0.75) against RR 0.89 (0.68–1.17) for BRCA1. The immortal-time-aware analysis finds **no** effect, and reports a reanalysis moving HR 0.53 (0.29–0.96) → 0.50 (0.20–1.25) once surgery is time-dependent | Do not average conflicting meta-analyses. The older claim does not survive bias correction. |
| MRI → breast-cancer mortality | Available: **HR 0.20 (0.10–0.43)** | Blocked downstream — see Q5. |
| MRI → stage shift | **REFUSE.** No comparator-based estimate with an interval | The available stage distribution is single-arm descriptive. |
| Perioperative mortality, either surgery | **REFUSE.** Not reported anywhere retrieved | No surgical death probability may be modeled. |
| Screening specificity | **REFUSE.** Not retrieved in carriers | No false-positive cost or disutility stream. |

---

## Q5 — Two blockers that survive, and one that changes the claim

### Cancer survival by stage: NOT_FOUND

Neither specialist retrieved stage-specific survival for breast or
ovarian cancer. Registry access is credential-gated. **This blocks the
entire screening arm**: without a stage→survival link, a stage shift
cannot be converted into life-years, so the MRI mortality effect
cannot be reached through the structure the model requires.

### The undetected-carrier fraction is an uncited quotation

The figures "~70% of affected and ~95% of unaffected BRCA carriers
remain unidentified in the US" appear only **as cited** in a retrieved
paper, with no interval, no denominator and no year. This is the
parameter that most determines GenomeLens's incremental value. The
`AscertainmentMixture` therefore remains **scenario-only**.

### The claim is lead time, not detection

The clinical specialist's most consequential finding. Median age at
clinical genetic testing in a nationwide cohort is **43.7 years**;
median age at first breast cancer diagnosis in a carrier registry is
**42 years**. **These distributions overlap almost entirely.** Under
usual care a carrier's result and her cancer arrive at about the same
time.

So GenomeLens's defensible claim is **lead time**, and a model
comparing "result at 30" against "no result ever" overstates benefit
by construction. This vindicates requiring `AscertainmentMixture` —
and shows that getting its weights wrong is not a second-order error.

A further selection signal from the same cohort: median age at testing
was **37.1 years** among women who chose surgery and **50.6 years**
among those who did not, a 13.5-year gap. Any model attributing the
surgery benefit to the surgery alone inherits that confounding.

---

## Cross-cutting: the two key sources are not independent evidence

The HEOR specialist found that the chosen penetrance pooling draws on
the same national cohort (HEBON) that produced the mortality hazard
ratio. They share participants, ascertainment and follow-up.
Sampling them as independent inputs would overstate the total
independent information in the model — an additional reason not to run
Structures A and B together.
