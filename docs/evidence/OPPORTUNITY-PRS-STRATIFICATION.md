# OPPORTUNITY — Polygenic risk scores + clinical biomarkers for risk-stratified screening

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Status:** COMPLETE for this scan. 12 PMIDs machine-verified via NCBI eutils; every
unretrieved identifier is flagged as such in §10; every numeric parameter is either
cited, labeled `DERIVED` (my arithmetic, §7), or labeled `UNSOURCED` with the document
that would settle it. Open retrieval queue in §11.
**Scan date:** 2026-09-16
**Analyst role:** HEOR / health economics
**Lane:** Polygenic only. Sibling scans cover WGS-only pharmacogenomics
(`OPPORTUNITY-WGS-PGX.md`), monogenic genome+labs (`OPPORTUNITY-GENOME-PLUS-LABS.md`),
and structural/screening economics (`OPPORTUNITY-STRUCTURAL-AND-SCREENING.md`).
Monogenic (BRCA1/2, Lynch) pathways are OUT of scope here except where a PRS is layered
on top of a monogenic-negative result.

**Prime directive for this document:** every numeric parameter carries a citation
(PMID / DOI / ICER report) or the literal token `UNSOURCED` plus the specific document
that would settle it. A prior audit of this repo found ~65% of economic parameters were
invented. Nothing is invented here.

---

## 0. Scope, and the four things that decide the answer

The economic question is never "does the PRS predict?" It is:

1. **Incremental over the incumbent risk tool.** For CAD the incumbent is
   PCE/QRISK; for breast it is Gail/Tyrer-Cuzick/BOADICEA + density; for T2D it is
   HbA1c/FPG/FINDRISC. A PRS that predicts well in isolation but reclassifies few
   people across a decision threshold has near-zero economic value. Report
   reclassification / NRI, not AUC deltas.
2. **The comparator must be age-based screening, not no screening.** Risk-stratified
   screening is a *reallocation* of a service that already exists. Comparing stratified
   screening to "no screening" inflates the ICER numerator and denominator in the
   favorable direction and is the single most common way these models flatter
   themselves.
3. **Countervailing harm is quantifiable, and in this lane it points in BOTH
   directions.** This is the one place where the sibling HBOC finding must *not* be
   carried over naively, and I initially got it wrong. In PRS-stratified cancer
   screening, de-escalating the low-risk group does two opposite things:
   - it **loses mortality benefit** (fewer cancers found early in the de-escalated arm);
   - it **averts overdiagnosis**, which every model in this lane scores as a QALY *gain*.

   Both are quantified in the published models, and the net sign is determined almost
   entirely by the assumed **overdiagnosis disutility**. Concretely (Pashayan 2018, §2):
   risk-stratified screening at the 70th-percentile threshold prevents **9.6% fewer
   breast-cancer deaths** than age-based screening, and *still* gains **+443 QALYs**,
   because it averts **71.4% of overdiagnoses**. Flip the overdiagnosis disutility toward
   zero and that result inverts. So "PRS-stratified screening gains QALYs" is not a
   finding about PRS; it is a finding about how the model prices overdiagnosis.

   **The sibling HBOC number is a different mechanism and must not be reused here.**
   The −90 QALYs per 100,000 from a 5% absolute fall in mammography among non-carriers
   (Guzauskas et al., *JAMA Netw Open* 2020, **PMID 33119106** — verified via eutils) is
   a **behavioral spillover**: people whose protocol did *not* change reduce uptake
   after a reassuring genetic result. PRS de-escalation is a **protocol change**. The
   true analogue — does a low PRS suppress screening adherence *beyond* the protocol
   change, e.g. in the high-risk band, or after the trial ends? — is `UNSOURCED`. The
   study that would settle it: adherence measured by assigned risk band in MyPeBS or
   WISDOM, or a discrete-choice / prospective cohort measuring post-disclosure
   mammography uptake against pre-disclosure baseline stratified by PRS decile. Until
   that exists, GenomeLens must not attach a spillover QALY decrement to PRS
   de-escalation, and must not assume it is zero either.

   The age-dependence lesson from the same sibling source **does** carry: Guzauskas gives
   ICER **$87,700/QALY at age 30 vs $268,200 at age 45**, so age-agnostic genomic
   screening figures can be wrong by ~3x. Every PRS figure in this document therefore
   carries its cohort entry age.
4. **Portability is a first-class constraint, not a caveat.** See §5.

---

## 0.5 The single most important sentence in this document

**Every cost-effectiveness result in the PRS-stratified screening lane is modeling.
There is no reported trial evidence on the cost-effectiveness of PRS-stratified
screening for any cancer, and the two randomized trials that could eventually inform it
test screening strategy, not cost-effectiveness, and have not reported their primary
endpoints.**

The anchor for this is a systematic review, not my own count:

> Dixon P, Keeney E, Taylor JC, Wordsworth S, Martin RM. "Can polygenic risk scores
> contribute to cost-effective cancer screening? A systematic review." *Genet Med*
> 2022 Aug;24(8):1604–1617. doi:10.1016/j.gim.2022.04.020. **PMID 35575786**.

Its findings, as printed:

- **10 studies**, covering **3 cancers**: prostate (n=5), colorectal (n=3), breast (n=2).
- **9 of 10 scored >75/100** on the Quality of Health Economic Studies checklist — this
  is not a low-quality literature.
- **8 of 10 concluded** PRS-informed screening was likely more cost-effective than the
  alternatives.
- And the reviewers' own conclusion nonetheless: *"it is unclear if polygenic risk
  stratification will contribute to cost-effective cancer screening given the absence of
  robust evidence on the costs of polygenic risk stratification, the effects of
  differential ancestry, potential downstream economic sequalae, and how large volumes
  of polygenic risk data would be collected and used."*

A literature in which 80% of high-quality studies are positive and the systematic
reviewers still say "unclear" is a literature whose positivity is a property of the
models' shared structural assumptions, not of accumulated evidence. Treat the direction
as a hypothesis, not a finding.

**Trial status (verified 2026-09-16):**

- **MyPeBS** (EU Horizon 2020, launched 2019, 6 countries) randomizes women 40–70 1:1
  to standard organized screening vs risk-stratified screening, with risk from
  self-reported factors + mammographic density + **PRS313**, using Mammorisk®/BCSC-derived
  or Tyrer-Cuzick. Risk bands: low <1%, average 1–1.66%, high ≥1.67–<6%, very high ≥6%.
  Primary endpoint is **4-year incidence of stage 2+ breast cancer** (a non-inferiority
  question). **Primary endpoint not reported as of this scan** — published MyPeBS output
  to date is qualitative/acceptability work (e.g. PMID 39221884) and a genotyping-logistics
  abstract (Ann Oncol 2022, S0923-7534(22)00531-2).
- **WISDOM** (US) — status `UNSOURCED` in this scan; ClinicalTrials.gov NCT02620852 would
  settle enrollment and reporting status. Do not assert it either way.

Two consequences, both binding on how GenomeLens may use this lane:

1. Even if MyPeBS reports non-inferiority on stage 2+ incidence, that is an
   **effectiveness** result. It would not supply an ICER; a de-novo CEA would still be
   required, and its cost inputs would still be the weak link Dixon identifies.
2. Any GenomeLens figure in this lane must be labeled as derived from a model, with
   that model's jurisdiction and price year attached. There is no "the evidence says"
   available here.

---

## 1. Repo state — what GenomeLens already has and does not wire up

**Confirmed by code read (read-only; no `.py` touched):**

`risk/genomic_statistics.py` lines 295–340 define:

```
PORTABILITY = {
    "european": 1.00, "south_asian": 0.65, "hispanic_latino": 0.55,
    "east_asian": 0.50, "african": 0.25,
}
```

documented as "relative predictive accuracy (R² retained) of a EUR-derived PRS in
other populations", cited in-file to Martin (2019) Nat Genet; Wang (2020);
Privé (2022) AJHG. `prs_portability()` feeds the reduced R² through
`liability_threshold_risk()`, which correctly pulls the absolute-risk estimate back
toward the population base rate.

**Import graph (verified):**

| Consumer | Imports PORTABILITY / prs_portability? |
|---|---|
| `tools/cohort_simulator.py:50` | YES (with a hardcoded fallback dict at :52) |
| `econ/frontier.py:308` | YES (lazy import) |
| `econ/value_of_information.py:1611,1643` | YES (lazy `import risk.genomic_statistics as _gstat`) |
| `report/renderers.py` | **NO** |
| `analyze.py` | **NO** |

So the portability correction exists and is statistically sound, but the two modules
that produce user-facing output never call it. **Consequence for this scan:** any PRS
economic figure this repo surfaces through the report path is implicitly
European-calibrated. That is an ancestry-specific claim whether or not the report says
so.

### 1.1 The corrected path is largely unreachable — resolved, and it is worse than stated

`econ/frontier.py` contains two exports. Tracing which one production calls:

- `pipeline.py:2125` imports **only** `cost_effectiveness_frontier` from `econ.frontier`
  — *not* `distributional_cea`. `cost_effectiveness_frontier()` does not touch
  `PORTABILITY`.
- `econ/frontier.py:282 distributional_cea()` — the function that *does* consume
  `PORTABILITY` — has no production caller. Grep finds it referenced only inside
  `econ/frontier.py` itself and in `tests/unit/`. The separate
  `econ/decision.py:411 distributional_cea()` (a different function, same name) is the
  one wired into `econ/decision.py:540`, and it takes caller-supplied group QALYs; it
  does not import `PORTABILITY`.
- `tools/cohort_simulator.py:605–615` states in its own docstring that the market-level
  analyses including "distributional CEA" are "deliberately NOT included here".

So the only production-reachable consumer of the portability table is
`econ/value_of_information.py:1611,1643`. The ancestry-equity analysis that the table
was built for is **dead code in the shipped path.**

### 1.2 A second, sharper defect in `econ/frontier.py:distributional_cea`

Lines 304–330 derive per-ancestry QALY gains as:

```
_EUR_QALY = 0.120   # base QALY gain at full (European) portability
qaly_gain = _EUR_QALY * PORTABILITY.get(<ancestry>, ...)
```

Two problems, and the second is the analytically interesting one.

1. `_EUR_QALY = 0.120` carries no citation. The surrounding comment self-labels the
   block "Illustrative", which is honest, but it means the number is `UNSOURCED`. The
   document that would settle it: a per-person incremental-QALY estimate from a PRS
   stratified-screening CEA in a comparable population — e.g. the Pashayan life-table
   model (§2), from which a per-woman QALY increment could be derived. Note that the
   published breast models report QALY gains *far* smaller than 0.120 per person
   (see §2), so 0.120 is probably an order of magnitude too high as well as unsourced.
2. **The scaling is linear in retained R², and it should not be.** QALY gain from a
   *stratification* decision is driven by how many people cross a decision threshold,
   not by R² itself. Shrinking a liability-scale score's informativeness compresses the
   risk distribution toward the base rate, and the tail mass beyond a fixed threshold
   falls faster than linearly in R². A linear discount therefore **understates** the
   equity gap. See §7 for the arithmetic. This matters in the direction that flatters
   the tool, which is the direction a defect audit should care about most.

---

## 2. Breast cancer — PRS-stratified mammography

**Verdict: the strongest pathway in this lane, and the only one I can defend — but as an
*overdiagnosis-reduction* intervention, not a mortality intervention, and only for
European-ancestry cohorts. Defensible to model; not defensible to present as a
mortality benefit.**

### 2.1 Pashayan 2018 — full extraction

Pashayan N, Morris S, Gilbert FJ, Pharoah PDP. "Cost-effectiveness and Benefit-to-Harm
Ratio of Risk-Stratified Screening for Breast Cancer: A Life-Table Model."
*JAMA Oncol* 2018;4(11):1504–1510. doi:10.1001/jamaoncol.2018.1901. **PMID 29978189**.

| Dimension | Value as printed |
|---|---|
| **Perspective** | UK National Health Service |
| **Currency / price year** | GBP. **NO EXPLICIT PRICE YEAR.** Analysis conducted July 2016 – September 2017. Publication year 2018 is *not* a price year. Treat the price year as `UNSOURCED`; the paper's cost-source appendix (NHS Reference Costs edition used) would settle it. Any inflation adjustment of these figures must state the assumed base year as an assumption |
| **Usual-care comparator** | **Both are reported, correctly.** Primary comparison vs no screening; secondary comparison vs **age-based screening (mammography every 3 years, ages 50–69)** — which *is* the actual NHS program, unlike the prostate case in §4 |
| Discount rate | 3.5%/yr |
| Time horizon | Age 50 → 85 (35 years) |
| Population | UK; **364,500 women entering at age 50** |
| Risk model | Polygenic risk profile from GWAS, **310 breast cancer susceptibility loci**; log-normal risk distribution, log-additive interaction |
| **Risk-distribution variance (base case)** | **0.43** — described as "the mid value between variance based on the known loci and on all the potential variants in the genome" |
| Scenarios | 99 risk-threshold scenarios. 70th percentile → 30% of women screened; 32nd percentile → ~68% screened; 1st percentile → ~99% screened |

**Age-based screening vs no screening:** ICER **£21,854/QALY**; +£41.9 m; **+1,916
QALYs**; **3,819 overdiagnosed cases**; **1,913 deaths prevented**. (Implied
benefit-to-harm ratio 3,819/1,913 = **2.0 overdiagnoses per death prevented**.)

**Risk-stratified at 70th percentile vs age-based screening:**
- **£537,985 (US $720,900) less** in cost
- **+443 QALYs**
- **75 (71.4%) fewer** overdiagnosed cases
- **23 (9.6%) FEWER breast-cancer deaths prevented** — i.e. a real mortality loss
- **Benefit-to-harm ratio 0.99** (down from 2.0)
- Highest net monetary benefit at £20,000/QALY, with **72% probability of being
  cost-effective**

**Risk-stratified at 32nd percentile vs age-based screening:** £20,066 (US $26,888) less;
+450 QALYs; 27 (26.7%) fewer overdiagnoses; 7 (2.9%) fewer deaths prevented.

### 2.2 Three things that must travel with these numbers

**(i) The QALY gain is tiny per person, and it indicts the repo's parameter.**
`DERIVED — my arithmetic over two figures from the same paper, not a published
per-person estimate:` 443 QALYs ÷ 364,500 women = **0.0012 QALYs per woman** for the
incremental value of PRS stratification over the existing NHS program. Even the
*entire* screening program's gain (1,916 QALYs ÷ 364,500) is only **0.0053 QALYs per
woman**.

`econ/frontier.py:319` assumes `_EUR_QALY = 0.120` "base QALY gain at full (European)
portability" for PRS. That is **~100× larger** than the incremental figure derived above
and **~23× larger** than the whole-program figure. The repo's parameter is not merely
`UNSOURCED` — it is implausible by two orders of magnitude against the best-quality
study in the field. This is a concrete instance of the class of defect the prior audit
found.

**Pre-empting the obvious objection: "0.120 isn't just breast screening."** Correct — the
in-code comment scopes it only as "PRS value by ancestry", with no disease named. If it
is intended to **aggregate** PRS value across multiple diseases, then (a) that scope must
be stated in the code, and (b) **each disease component must be sourced separately**,
because the aggregate is otherwise unauditable. And the objection does not rescue the
number: 0.120 QALYs per person still exceeds the best-documented per-person incremental
gain in **any** published PRS cost-effectiveness analysis by roughly two orders of
magnitude — including Martikainen's T2D figure of **+0.022 QALYs** (§6.1), which is the
largest per-person PRS increment anywhere in this document and is still **5.5× smaller**
than 0.120. There is no disease in this lane, and no plausible sum over this lane, that
reaches 0.120.

**(ii) The mortality sign is negative and the QALY sign is positive.** 9.6% fewer deaths
prevented, +443 QALYs. Both are true simultaneously, and the QALY result exists *only*
because averted overdiagnosis is scored as a gain large enough to outweigh the mortality
loss. The benefit-to-harm ratio moving 2.0 → 0.99 is the honest description of what PRS
stratification buys: it roughly halves the overdiagnosis cost of screening, and it costs
you about a tenth of the mortality benefit. **Presenting this as "PRS-stratified
screening saves lives" would invert the paper's own mortality finding.**

**(iii) The base-case PRS is better than any PRS that exists.** Variance 0.43 is
explicitly the *midpoint between the known loci and all potential genome-wide variants*
— i.e. a partly hypothetical future PRS, not the 2018 (or 2026) measured 310-SNP score.
The results are therefore an optimistic bound. A sensitivity analysis at the
known-loci-only variance is the number a payer would want, and I could not extract it
here: `UNSOURCED` — the paper's own sensitivity table would settle it.

### 2.3 A published methodological challenge exists and must be cited alongside

This result has been formally contested in the literature. Do not cite Pashayan 2018
without these:

- "Concerns About Methods Used in Modeling Study of Risk-Stratified Screening for Breast
  Cancer" — **PMID 35050325**, *JAMA Oncol* 2022;8(3):483–484,
  doi 10.1001/jamaoncol.2021.7311 (correspondence). Content not extracted in this scan;
  **its specific objections are `UNSOURCED`.** See the anomaly note in §10 — the PubMed
  record's first-author field is inconsistent with it being a third-party critique, so
  retrieve the full correspondence (letter *and* any reply) before relying on §2.
- **Duffy SW**, "Risk stratification in breast screening: A word of caution,"
  *J Med Screen* 2019;26(2):57–58 — **PMID 30449245**.
- **Esserman LJ**, "Precision risk-based screening might maximize benefit and minimize
  harm," *Nat Rev Clin Oncol* 2018;15(11):661–662 — **PMID 30218030** (the
  counter-position).

The existence of a formal methods challenge plus a "word of caution" commentary, both in
the peer-reviewed record, is why §0.5's "modeling, not evidence" framing is not
excessive caution.

### 2.4 Corroborating and non-transportable: Singapore

A second breast PRS CEA exists in a non-European setting: a polygenic risk-tailored
breast screening CEA in **Singapore** (PMC8066868), reported as cost-saving versus the
current mammogram-only program "while causing no additional harm". I did not extract
its perspective, price year or comparator in this scan — `UNSOURCED` pending full
extraction, and it must not be quoted until it is. It is flagged here because it is the
only identified CEA in this lane conducted in a majority-East-Asian population, which
makes it the single most valuable outstanding retrieval for §7.

### 2.5 Trial evidence

None reported. MyPeBS (§0.5) is the randomized test of this exact strategy, uses PRS313
plus density plus Tyrer-Cuzick, and has not reported its primary endpoint. Its endpoint
is **stage 2+ incidence non-inferiority** — note that a non-inferiority design implicitly
accepts the mortality trade-off Pashayan quantifies, and is powered to rule out a *large*
loss, not to confirm the ~10% loss the model predicts.

## 3. Colorectal cancer — PRS-stratified colonoscopy/FIT

**Verdict: AGAINST at current PRS performance and current test prices — and this is the
one pathway where the published model says so itself, with explicit break-even
conditions. Worth re-examining only if those conditions are met.**

### 3.1 Naber 2019/2020 (MISCAN-Colon) — full extraction

Naber SK, Kundu S, Kuntz KM, Dotson WD, Williams MS, Zauber AG, et al.
"Cost-Effectiveness of Risk-Stratified Colorectal Cancer Screening Based on Polygenic
Risk: Current Status and Future Potential." *JNCI Cancer Spectr* 2019/2020;4(1):pkz086.
doi:10.1093/jncics/pkz086. **PMID 32025627**.

| Dimension | Value as printed |
|---|---|
| **Perspective** | **Modified societal** — direct medical costs plus patient time costs for patient *and escort*; excludes travel and productivity losses |
| **Currency / price year** | **2014 US dollars** (explicit), CPI-updated |
| **Usual-care comparator** | **Uniform colonoscopy screening at ages 50, 60 and 70** for everyone |
| Model | MISCAN-Colon (CISNET microsimulation) |
| Discount rate | 3%/yr, costs and effects |
| Time horizon | From age 40 **until death** |
| Population | US cohort of **40-year-olds**, average risk, US life expectancy |
| PRS performance assumed | **AUC 0.60** in the base case |
| Polygenic test cost assumed | **$200 per person** |
| Stratified design space | Colonoscopy start age varied 40–60, end age 70–85, interval 1–20 years, optimized per risk group |
| Optimized strategy at current performance | From **once-only colonoscopy at age 60** for the lowest-risk group to **six colonoscopies at ages 40–80** for the highest-risk group |

**Base-case result:** risk-stratified screening cost **$59,000 more per 1,000 persons
(= $59 per person)** than uniform screening while delivering **the same health benefit
(85 QALYs per 1,000 in both arms)**. Equal effect, higher cost — i.e. **dominated**.

**The three break-even conditions the authors state.** Risk-stratified screening could
become cost-effective if any of:
1. PRS discrimination rises **beyond AUC 0.65** (from 0.60);
2. the polygenic test price falls to **less than $141** (from $200, 2014 USD); or
3. risk-stratified screening produces a **5% increase in screening participation**.

`RECONCILIATION NEEDED` — my extraction also returned a set of figures labeled
"$69,000 per QALY (AUC 0.60), $65,000 (0.65), $56,700 (0.70), $46,000 (0.75), $38,500
(0.80)". These cannot be ICERs of stratified vs uniform screening, because the base case
reports *equal* QALYs (an equal-effect, higher-cost strategy has no finite positive
ICER). They are most likely threshold/optimization values. **Do not carry these five
numbers into GenomeLens** until read off the published table directly.

### 3.2 Condition 3 is the sign-flipping analogue the brief asked me to find

This is the answer to the brief's prompt about the HBOC mammography-uptake effect.

The sibling scan's finding: a **5% absolute fall** in mammography uptake among
non-carriers costs **−90 QALYs per 100,000** (PMID 33119106) — a behavioral parameter
large enough to flip a conclusion.

Naber's condition 3 is the exact mirror image: a **5% increase in screening
participation** is, on its own, sufficient to turn a **dominated** strategy into a
cost-effective one. Same variable, same magnitude, opposite direction, and it moves the
verdict across the decision boundary.

**What that means, and it is the most important methodological conclusion in this
document:** the CRC result is not primarily a finding about polygenic risk. It is a
finding about **screening participation**, a behavioral parameter that the PRS
influences only incidentally and in an unknown direction. Risk stratification could
plausibly *raise* participation (a personalized, higher-risk message is more motivating)
or *lower* it (a reassuring low-risk result licenses non-attendance, which is precisely
the HBOC mechanism). **The sign of the dominant parameter is unknown.** `UNSOURCED` —
the study that would settle it: participation measured by assigned risk band in a
randomized risk-stratified CRC screening program, against a concurrent uniform-invitation
control. Until that exists, any CRC PRS economic claim is a claim about behavior dressed
as a claim about genomics, and GenomeLens must not make it.

### 3.3 The comparator trap: colonoscopy versus FIT

My initial comparator framing was too narrow, and getting this wrong inverts the answer.
Naber's comparator is **uniform colonoscopy at 50/60/70** — a US-style program. But in
much of the world, and increasingly in US organized programs, usual care is **annual or
biennial FIT**, which is far cheaper per round.

The second CRC study identifies exactly this: **Cenin DR** et al.,
"Cost-Effectiveness of Personalized Screening for Colorectal Cancer Based on Polygenic
Risk and Family History," *Cancer Epidemiol Biomarkers Prev* Jan 2020;29(1):10–21,
doi 10.1158/1055-9965.EPI-18-1123, **PMID 31748260** (eutils-verified). At a WTP of
**$50,000/QALY**, its optimal *uniform* strategy was **annual FIT from ages 50–74**,
while its optimal *personalized* strategy was annual and biennial FIT for most risk
groups, with **5-yearly colonoscopy from age 50 reserved for the highest-risk group**.
Perspective, price year and country for this study are `UNSOURCED` in this scan — it was
identified but not fully extracted, and must not be quoted numerically until it is.

The structural point stands regardless: **against a FIT comparator, PRS stratification
has much less to work with**, because FIT is cheap enough that uniform application is
already near-efficient, and because FIT is itself a repeated biomarker measurement that
partially substitutes for risk prediction. Against a colonoscopy comparator there is more
theoretical headroom (colonoscopy is expensive and carries procedural risk), and Naber
shows that even *there* it does not pay at AUC 0.60 and $200.

**Any GenomeLens CRC PRS figure must state which comparator it assumes.** A figure
derived against uniform colonoscopy is not transportable to a FIT-based program.

### 3.4 Countervailing harm — the best-quantified in this lane

Naber quantifies colonoscopy complications explicitly, which is why CRC is the pathway
where harm is least hand-waved:

- **Event types modeled:** serious gastrointestinal events (perforation, bleeding,
  transfusion), other gastrointestinal events, and cardiovascular events, via
  age-specific rate formulas.
- **Disutility: 0.0027–0.0055 QALYs per complication** (stated as 2–4 days at utility 0.5).
- **Cost:** average CMS payment by complication type, weighted by hospitalization
  frequency data.

Note the direction this cuts: because risk-stratified screening sends the highest-risk
group to **six colonoscopies between ages 40 and 80**, it *increases* procedural exposure
in that group. Complication risk rises with age and with procedure count. So in CRC the
escalation arm carries quantified iatrogenic harm — unlike breast, where the escalation
arm's harm is mainly false positives and the de-escalation arm carries the harm. This is
a genuine structural difference between the two cancers and it should not be smoothed
over by a shared "risk-stratified screening" template.

## 4. Prostate cancer — PRS-stratified PSA

**Verdict: AGAINST. Not because the model is bad — it is the best-executed study in this
lane — but because the comparator it beats does not exist in any health system, and the
comparison it reports is not the incremental comparison a payer needs.**

### 4.1 Callender 2019 — full extraction

Callender T, Emberton M, Morris S, Eeles R, Kote-Jarai Z, Pharoah PDP, Pashayan N.
"Polygenic risk-tailored screening for prostate cancer: A benefit–harm and
cost-effectiveness modeling study." *PLOS Med* 2019.
doi:10.1371/journal.pmed.1002998.

| Dimension | Value as printed |
|---|---|
| **Perspective** | Health service (UK NHS) |
| **Currency / price year** | GBP, **2016 prices** (explicit); unit costs from *Unit Costs of Health and Social Care* and NHS Reference Costs |
| **Comparators** | Three arms: (a) no screening, (b) **age-based** quadrennial PSA, ages 55–69, (c) risk-tailored screening with a PRS-determined start age |
| Discount rate | 3.5%/yr |
| Time horizon | 35-year follow-up; cohort followed to age 90 |
| Population | Hypothetical cohort of **4.48 million men in England**, aged 55–69 |
| PRS | **>160 common variants**; loci explain ~37% of familial relative risk; polygenic variance 0.68; **AUC 0.72** |
| Risk thresholds tested | 10-year absolute risk of 2%, 4%, 5%, 7%, 10% |
| Coverage at 5% threshold | Screens **11.4%** of men at age 55, rising to **50.5%** by age 69 |
| Background risk | 10-year absolute risk rises 2.6% → 7.1% between ages 55 and 69 |

**Age-based screening vs no screening:** 39,272 prostate-cancer deaths prevented;
**94,831 overdiagnosed cancers**; **2.4 overdiagnoses per death averted**; 16,416 QALYs
gained; £574 m ($746 m); **ICER £34,952/QALY ($45,437)**.

**Risk-tailored at 4% threshold vs no screening:** 64,384 overdiagnosed cancers (about
**one-third fewer** than age-based); cost-effective in **48.4%** of simulations at
£20,000/QALY and **57.4%** at £30,000/QALY.

**Risk-tailored at 5% threshold:** **ICER £19,598 ($25,478)**; **41.6% reduction in
overdiagnosis** vs age-based; **8.5% fewer prostate-cancer deaths averted**.

**Risk-tailored at 10% threshold:** ICER **£14,862 ($19,320)**; 26,791 overdiagnosed.

Authors' headline: at all thresholds studied, risk-tailored screening had higher net
monetary benefit, a lower ICER, and fewer overdiagnosed cancers than age-based screening.

`RECONCILIATION NEEDED` — my extraction returned "9,695 deaths averted" at the 4%
threshold and "14,507 deaths prevented" at the 10% threshold. A *more* restrictive
threshold cannot avert *more* deaths, so at least one of those two figures is
misattributed in my extraction (the overdiagnosis figures, 64,384 at 4% vs 26,791 at 10%,
are directionally consistent). **Do not carry either deaths-averted figure into
GenomeLens until read off the published tables directly.** The overdiagnosis figures and
the ICERs above are internally consistent and are safe to carry with their price year.

### 4.2 Why this is an AGAINST — three reasons, in increasing severity

**(i) The comparator does not exist.** The arm that risk-tailored screening beats is
"quadrennial PSA screening, ages 55–69". **No health system runs that program.** The
UK has never had an organized prostate screening program; UK usual care is
no-screening with PSA available on informed request. US usual care is *opportunistic*
PSA under a shared-decision-making recommendation. So the model's age-based arm is a
counterfactual construct, not usual care, in either jurisdiction. Beating a program
nobody operates is not a payer-relevant result.

**(ii) The usual-care arm has to be estimated empirically, and none of these models did
that.** Because US PSA use is opportunistic and driven by individual clinician-patient
decisions, usual care has no stipulated uptake, interval or age range. That does **not**
make it unmeasurable: observed testing rates by age can be estimated from NHANES or
claims data, and the CISNET prostate models do exactly this. So the correct statement is
not that a PRS-stratified PSA ICER is unfalsifiable — it is that **an empirically
estimated usual-care arm is required, and Callender's comparator is a stipulated
program rather than a measured pattern of care.** That is a methodological AGAINST, and
it is also a specifiable remedy: re-run against an empirically estimated opportunistic-PSA
arm and the comparison becomes meaningful. Nobody in this literature has done so.

**(iii) The reported comparison is not the incremental comparison.** The paper compares
strategies by their respective ICERs *against a common no-screening baseline*
(£34,952 for age-based, £19,598 for risk-tailored at 5%). That is not the same as the
incremental ICER *between* them. At the 5% threshold the risk-tailored arm averts **8.5%
fewer deaths** than age-based — it is **less effective and cheaper**. That is a
southwest-quadrant (decremental) move, where a "lower ICER vs baseline" does not license
adoption; it must be assessed as whether the cost saved per QALY *forgone* exceeds the
threshold, which is a different and more demanding test. The 4% threshold arm is claimed
to dominate (more QALYs, less cost) and would not have this problem, but it is the arm
that is cost-effective in only 48.4% of simulations at £20,000/QALY — i.e. a coin flip.

The honest summary: the best study in this lane shows PRS stratification buys a real and
large **reduction in overdiagnosis** (one-third to 41.6%) at the price of a small loss of
mortality benefit, measured against a program that does not exist. That is a valuable
scientific finding and a non-usable economic one.

### 4.3 Countervailing harm — quantifiable, and unusually well quantified here

Overdiagnosis is the dominant harm in prostate screening and Callender quantifies it
directly: **2.4 overdiagnosed cancers per prostate-cancer death averted** under age-based
screening. This is the rare case where the harm is measured in the same model as the
benefit, so the benefit-to-harm trade is explicit rather than a caveat. Any GenomeLens
prostate PRS figure that reports QALYs without the overdiagnosis count is incomplete by
the standard this literature has already set.

## 5. CAD — coronary PRS + lipids/Lp(a)/hs-CRP for statin allocation

**Verdict: AGAINST, and this is my most confident negative. The brief asked whether the
honest answer is "very little" — it is, and the two head-to-head studies were published
back-to-back in the same issue of JAMA. This is not a contested literature at the
decision threshold; it is a contested literature about discrimination in isolation, which
is not the economic question.**

### 5.1 The two head-to-head studies, in full

**Mosley JD, Gupta DK, Tan J, Yao J, Wells QS, Shaffer CM, Kundu S, Robinson-Cohen C,
Psaty BM, Rich SS, Post WS, Guo X, Rotter JI, Roden DM, Gerszten RE, Wang TJ.**
"Predictive Accuracy of a Polygenic Risk Score Compared With a Clinical Risk Score for
Incident Coronary Heart Disease." *JAMA* 2020;323(7):627–635.
doi:10.1001/jama.2019.21782. **PMID 32068817**.

- Population: **4,847 adults of white European ancestry** aged 45–79 in ARIC (mean age
  62.9, 56.4% women) and **2,390** in MESA (mean age 61.8, 52.2% women), 1996–2015.
  696 (14.4%) and 227 (9.5%) incident CHD events.
- PRS was associated with CHD: **HR per SD 1.24 (95% CI 1.15–1.34)** in ARIC,
  **1.38 (95% CI 1.21–1.58)** in MESA.
- **Discrimination added to the pooled cohort equations: none.** Change in C statistic
  **−0.001 (95% CI −0.009 to 0.006)** in ARIC; **0.021 (95% CI −0.0004 to 0.043)** in
  MESA. Neither significant.
- **Reclassification at the 7.5% 10-year risk threshold: none.** **NRI 0.018 (95% CI
  −0.012 to 0.036)** in ARIC; **0.001 (95% CI −0.038 to 0.076)** in MESA.
- Calibration: not significantly improved in either cohort.
- Authors' conclusion: a PRS "may not enhance risk prediction in a general, white
  middle-aged population."

**Elliott J, Bodinier B, Bond TA, Chadeau-Hyam M, Evangelou E, Moons KGM, Dehghan A,
Muller DC, Elliott P, Tzoulaki I.** "Predictive Accuracy of a Polygenic Risk
Score-Enhanced Prediction Model vs a Clinical Risk Score for Coronary Artery Disease."
*JAMA* 2020;323(7):636–645. doi:10.1001/jama.2019.22241. **PMID 32068818**.

- Population: UK Biobank; case-control tuning sample of 15,947 prevalent CAD cases +
  matched controls; **evaluation cohort n = 352,660** (mean age 55.9, 58.2% women),
  **6,272 incident CAD events** over a median 8 years.
- C statistics: **PRS alone 0.61 (0.60–0.62)**; **pooled cohort equations 0.76
  (0.75–0.77)**; **both combined 0.78 (0.77–0.79)**; **ΔC = 0.02 (95% CI 0.01–0.03)**.
- At the **7.5%** risk threshold, NRI from adding PRS to PCE: **+4.4% (95% CI 3.5–5.3)
  for cases** and **−0.4% (95% CI −0.5 to −0.4) for non-cases**; **overall NRI 4.0%
  (95% CI 3.1–4.9)**.
- Authors' conclusion: "a statistically significant, yet modest, improvement… improved
  risk stratification for only a small proportion of individuals… warrants further
  investigation before clinical implementation."

### 5.2 Reading these correctly — this is the §3-of-the-brief point

Report the **NRI at the treatment threshold**, never the AUC delta. On that measure:

| Cohort | Overall NRI at 7.5% threshold | Significant? |
|---|---|---|
| ARIC (US, white European ancestry) | 0.018 | No |
| MESA (US, multi-ethnic) | 0.001 | No |
| UK Biobank (Elliott) | 0.040 | Yes |

The single best estimate available is therefore an **overall NRI of ~4%**, in UK
Biobank — a volunteer cohort with well-documented healthy-volunteer selection and
predominantly European ancestry — and **null** in two US cohorts. Note also that
Elliott's non-case NRI is **negative**: the PRS moves a small number of people who will
*not* have an event into the treat-eligible category. The 4.0% net figure already
includes that harm, and it is the only net figure that should be quoted.

"Contested discriminatory gain" is the right characterization of the *statistical*
literature (Khera 2018, Inouye 2018, Riveros-Mckay 2021 report larger effects, generally
on discrimination or on extreme-tail relative risk rather than on threshold
reclassification against PCE — **`UNSOURCED` in this scan; not extracted, do not cite
from this document**). But it is not contested at the decision threshold in the two
studies designed specifically to test incremental value against the guideline tool, and
those are the two studies that answer the economic question.

### 5.3 Why the economics is worse than the statistics

Even a genuine 4% NRI would struggle economically, for a reason that has nothing to do
with prediction:

**Statins are cheap, generic, and well-tolerated, so the economically efficient response
to uncertainty is to treat more people, not to predict better.** When the intervention's
cost and harm are both low, the value of information about who needs it is
correspondingly low — a precision tool has to beat "just widen the indication", and a
tool costing more than the drug it allocates cannot. The specific generic atorvastatin/
simvastatin acquisition cost is `UNSOURCED` here; the CMS NADAC (National Average Drug
Acquisition Cost) file or the Medicare Part D Drug Spending Dashboard would settle it,
and either should be pulled before this argument is quantified. **I decline to state a
dollar-per-month figure from memory.**

Consequently: **no CEA of PRS-guided statin allocation showing cost-effectiveness
against a PCE/QRISK-based strategy was identified in this scan.** `UNSOURCED` —
the search that would settle it is a targeted review of CAD-PRS economic evaluations
with PCE or QRISK as the comparator arm (note that Dixon 2022's systematic review, §0.5,
covered *cancer* screening only, so it does not speak to CAD). Absent such a study,
GenomeLens has no defensible number for this pathway at all.

### 5.4 Biomarkers: do not re-derive Lp(a) here

The brief frames this as "coronary PRS plus measured lipids/Lp(a)/hs-CRP".
**`OPPORTUNITY-GENOME-PLUS-LABS.md` §2.3 already adjudicated Lp(a)** and concluded it is
"NOT a genome-plus-labs pathway, and worth building anyway". That judgment stands and is
not re-litigated here. The relevant observation for *this* lane is narrower and it
strengthens the AGAINST:

A measured **Lp(a)** level is a single-analyte blood test that captures a
largely-monogenic-flavored, high-effect-size risk factor directly, and a measured
**lipid panel** and **hs-CRP** are already inputs to (or established add-ons to) the
incumbent equations. So the biomarkers in this pathway are *substitutes* for the PRS, not
complements: they measure the realized phenotype the PRS is trying to predict. Adding a
genome-wide CAD PRS on top of measured lipids + Lp(a) + hs-CRP has **less** headroom than
adding it on top of PCE alone, and PCE alone already leaves it with a 4% NRI at best.

### 5.5 Countervailing harm

Low and mostly not quantifiable in this pathway, which is itself part of the argument
against it. Statin harms (myopathy, incident diabetes) are real but small; the material
harm from PRS-guided allocation is **withholding** statins from people reclassified
*downward* — and because Elliott's non-case NRI is negative and the case NRI is only
+4.4%, the reclassification is small in both directions, so both the benefit and the harm
are small. A tool that moves almost nobody cannot do much good or much damage. That is
the correct reason to decline it: not that it is dangerous, but that it is inert and not
free.

## 6. T2D — PRS + HbA1c/FPG for DPP targeting (Martikainen 2022 pivotal)

**Verdict: AGAINST, as the brief specifies the pathway. The pivotal CEA is real, is
well-conducted, and does not test the question asked.**

### 6.1 Martikainen 2022 — full extraction

Martikainen J, Lehtimäki A-V, Jalkanen K, Lavikainen P, Paajanen T, Marjonen H,
Kristiansson K, Lindström J, Perola M. "Economic evaluation of using polygenic risk
score to guide risk screening and interventions for the prevention of type 2 diabetes
in individuals with high overall baseline risk." *Front Genet* 2022.
**PMID 36186460** — verified via NCBI eutils esummary (Front Genet, 15 Sep 2022,
first author Martikainen J). DOI 10.3389/fgene.2022.880799.

| Dimension | Value as printed |
|---|---|
| **Perspective** | **Societal**, explicitly excluding direct non-medical costs (e.g. travel) |
| **Currency / price year** | EUR, **2021 price level**, adjusted with the Statistics Finland health care price index. Price year stated explicitly — better practice than most of this literature |
| **Usual-care comparator** | **FINDRISC-only** screening, among people already identified at 10–20% 10-year T2D risk. PRS is layered on top of that subgroup |
| Time horizon | Lifetime |
| Discount rate | 3%/yr, costs and QALYs, from year 2 onward |
| Population / ancestry | **Finnish**, aged 30–79, no T2D at baseline; mean age 61.5 y, 63.9% men; ~313,000 of 2.97 m Finnish adults (2017) meet the risk criterion |
| Model type | Individual-level state-transition, probabilistic |
| Base case | **−€253 per person** (cost saving) and **+0.022 QALYs per person** → reported as **dominant** |
| Decision uncertainty | P(cost-effective) at WTP **€0/QALY = 63.0%**; **EVPI €243** per person |
| Reclassification | **12.4 percentage points** of individuals moved from "high risk" to "very high risk" |
| Ancestry caveat (authors') | Results "may be limited to Finnish population" because of lack of PRS transferability between ethnic groups |

### 6.2 Why this does not answer the brief's question

The brief asks: *is targeting by PRS cost-effective versus targeting by biomarker
alone?* Martikainen's comparator is **FINDRISC**, which is a questionnaire — age, BMI,
waist circumference, physical activity, diet, antihypertensive use, and a
**self-reported history** of high blood glucose. It is not a measured HbA1c or fasting
plasma glucose.

So the study establishes *PRS incremental over a questionnaire*. It does not establish
*PRS incremental over a measured biomarker*. These are different decision problems and
the second is much harder to win.

`UNSOURCED` — I could not source **any** CEA in which measured HbA1c or FPG is the
incumbent stratifier and PRS is the add-on, for DPP targeting. The document that would
settle it: a cost-utility analysis, or at minimum a reclassification analysis, in which
the base-case arm allocates DPP by HbA1c/FPG and the comparator arm adds PRS, reporting
net reclassification at the DPP-eligibility threshold. Absent that, "PRS improves DPP
targeting over biomarkers" is an unevidenced claim, and this repo must not carry a
number for it.

### 6.3 The structural bar, and why it is close to unclearable

DPP eligibility **is already defined by** a biomarker. US National DPP entry requires
HbA1c 5.7–6.4%, FPG 100–125 mg/dL, 2-h OGTT 140–199 mg/dL, or prior gestational
diabetes (CDC Diabetes Prevention Recognition Program Standards — `UNSOURCED` as a
CEA-usable citation; the current CDC DPRP Standards and Operating Procedures document
would settle the exact thresholds and their revision date).

HbA1c is a **downstream integrator** of genetic liability plus adiposity plus behavior
plus age. Once the phenotype has been measured, the genotype's incremental information
*about that same phenotype* is largely redundant by construction. PRS adds most where
the phenotype has not yet declared itself — in young adults — and that is precisely the
group in whom DPP is not the indicated intervention and the payback horizon is 30+
years, which discounting then flattens.

This is not a "more research needed" position. It is a structural argument that the
expected incremental value is small, and it explains why the one good CEA in the field
chose a questionnaire comparator rather than a biomarker one.

### 6.4 The decision-uncertainty critique, from the paper's own numbers

The base case is labeled dominant, but:

- P(cost-saving) is **63.0%** — i.e. a ~37% chance the strategy costs more.
- **EVPI = €243/person** against an expected saving of **€253/person**.

Expected value of perfect information almost exactly equal to the expected benefit means
the *information* about this decision is worth about as much as the *decision*. Quoting
"dominant, −€253, +0.022 QALYs" in a summary table without the 63% / €243 pair would be
exactly the flattering extraction this document exists to prevent. If GenomeLens ever
cites Martikainen, it must carry all four numbers.

### 6.5 Non-transportability, for two independent reasons

Finland is a population-bottleneck isolate with distinctive allele frequencies and LD
structure. Transporting this result to a US multi-ancestry population fails on:

(a) **cost vectors** — Finnish societal-perspective costs at 2021 EUR price level, with
Finnish DPP delivery costs and a single-payer structure, do not map to US prices; and
(b) **the PRS itself** — performance differs by ancestry (§7), and the authors say so.

Either one alone blocks re-use of the −€253 figure. Together they make it a
Finland-only number.

## 7. Portability as a binding economic constraint

This is the section with the most original content, and it needs almost no external
literature — it follows from the repo's own portability table plus liability-threshold
arithmetic. Everything numeric in this section is **`DERIVED`: my own arithmetic over an
in-repo table. It is not a literature parameter and must never be cited as one.**

### 7.1 The mechanism: portability decay collapses the tails, not just the confidence

The standard framing — "PRS are less accurate in non-European ancestries, so treat the
estimate with caution" — is economically wrong, because it describes the problem as
*uncertainty*. It is not uncertainty. It is **attenuation toward the base rate**, which
`risk/genomic_statistics.py:prs_portability()` already implements correctly.

For a screening decision the relevant quantity is not accuracy but **how many people
cross a threshold**. On the liability scale, if a PRS explains R² of liability variance,
the predicted-liability component has SD r = √R². A fixed clinical risk threshold is a
fixed cut *t* on predicted liability, so the fraction of the population classified
high-risk is 1 − Φ(t/r). Reducing R² by a factor *f* reduces r by √f, which multiplies
the standardized cut by 1/√f and pushes the classified fraction down a **Gaussian tail**.

### 7.2 The table — how much the escalation group shrinks

Using the repo's own `PORTABILITY` retained-R² fractions (`european` 1.00, `south_asian`
0.65, `hispanic_latino` 0.55, `east_asian` 0.50, `african` 0.25), with the threshold set
at a given percentile of the European distribution.

**Read the cells precisely — this is a scoped quantity, not a population risk estimate.**
Each cell is **the fraction of the group whose PRS-attributable liability shift exceeds
the same cut, holding population prevalence equal across groups**, with the shrink factor
in brackets. It is *not* the fraction clearing a fixed absolute-risk threshold, because
that additionally depends on each group's baseline prevalence, which is **not** equal for
these cancers. The prevalence term is named and unquantified here; **SEER incidence by
race/ethnicity** would source it.

**Which way the prevalence correction runs is not uniform, and must be stated per
cancer:**

- **Higher** non-European baseline incidence **softens** the collapse — more of the group
  clears a fixed absolute-risk cut on base rate alone. **Prostate cancer in
  African-ancestry men is the clear case** (substantially higher incidence and mortality),
  so the true figure there is nowhere near the tabulated 0.05%.
- **Lower** non-European baseline incidence **worsens** it.

**And the prostate case is a worse equity failure than the one tabulated, not a milder
one.** If a large share of African-ancestry men clear the threshold on elevated baseline
incidence while the PRS retains only 25% of its R², then the escalation decision is being
driven predominantly by **ancestry-linked prevalence** with the genotype contributing
almost nothing. You would be running what is functionally race-based screening under a
genomic label, at genomic cost, with the genomic component inert. That is a distinct
failure mode and arguably the most objectionable one in this document.

| Threshold (EUR top…) | European | South Asian | Hispanic/Latino | East Asian | African |
|---|---|---|---|---|---|
| 30% | 30.0% (1.0×) | 25.8% (1.2×) | 24.0% (1.3×) | 22.9% (1.3×) | **14.7% (2.0×)** |
| 20% | 20.0% (1.0×) | 14.8% (1.3×) | 12.8% (1.6×) | 11.7% (1.7×) | **4.6% (4.3×)** |
| 10% | 10.0% (1.0×) | 5.6% (1.8×) | 4.2% (2.4×) | 3.5% (2.9×) | **0.52% (19.3×)** |
| 5% | 5.0% (1.0×) | 2.1% (2.4×) | 1.3% (3.8×) | 1.00% (5.0×) | **0.050% (99.7×)** |
| 2% | 2.0% (1.0×) | 0.54% (3.7×) | 0.28% (7.1×) | 0.18% (10.9×) | **0.002% (1000×)** |

**A robustness result worth stating: this table is invariant to the assumed base R².**
The algebra is one line. With the cut placed at the European *p*-th percentile,
t = z_p·r_E, and r_A = √f·r_E, so

  **t / r_A = z_p·r_E / (√f·r_E) = z_p / √f**

— the base R² cancels exactly. Verified numerically at base R² = 0.10 (the
`genomic_statistics` default) and at 0.43 (Pashayan's base-case variance): the table is
identical to three decimal places. **So the collapse factors do not depend at all on how
good you think the PRS is — only on the retained fraction and the threshold percentile.**
This is the most reusable result in the section: it means no amount of PRS improvement
narrows the ancestry gap, as long as the improvement is discovered in European cohorts.

### 7.3 Where the superlinearity begins, stated falsifiably

For African ancestry, R² falls **4×** (1.00 → 0.25). The escalation group falls:

- **2.0×** at a top-30% threshold — *sublinear*, the loss is milder than the R² loss;
- **4.3×** at top-20% — *approximately linear*, the crossover;
- **19.3×** at top-10% — *superlinear*;
- **99.7×** at top-5% — **25× worse than the R² loss**.

So the correct claim is precise rather than sweeping: **portability decay is
approximately linear in R² at moderate thresholds and becomes violently superlinear at
the extreme thresholds where PRS-based escalation actually operates.** PRS screening
proposals cluster in the top 5–10% (that is the whole selling point — find the small
group at genuinely elevated risk), which is exactly the regime where the collapse is
one-to-two orders of magnitude.

This corrects the repo. `econ/frontier.py:319–330` scales the per-ancestry QALY gain
**linearly** in the retained fraction (`_EUR_QALY * PORTABILITY[...]`), i.e. it assumes
the 2.0×–4.3× regime. At a top-5% escalation threshold the true factor is ~100×. **The
repo's equity analysis understates the ancestry gap by roughly 25-fold, in the direction
that flatters the tool.**

**The two errors do not offset — they compound.** `DERIVED:`

| | Repo value | Derived analogue | Overstatement |
|---|---|---|---|
| European ancestry | 0.120 × 1.00 = **0.120** | Pashayan per-woman increment **0.0012** | **~100×** |
| African ancestry | 0.120 × 0.25 = **0.030** | 0.0012 × (0.05%/5%) = **0.000012** | **~2500×** |

For European ancestry there is nothing to offset — the scaling factor is 1.00 by
construction, so the 0.120 overstatement stands at its full ~100×. For African ancestry
the magnitude error (~100×) and the linear-scaling error (~25×) multiply to roughly
**2500×**. The repo's equity analysis is therefore most wrong exactly where being wrong
matters most.

### 7.4 The two regimes, and why the repo is in the dangerous one

Everything above assumes the threshold is applied to a **portability-corrected absolute
risk**. Whether that happens determines which of two very different failure modes you get.

**Regime A — correct implementation (recalibrate to absolute risk, then threshold).**
The escalation group shrinks as tabulated. You pay the per-person test cost across the
whole population and reclassify almost nobody. Benefit → 0, cost unchanged. The strategy
is **dominated** by age-based screening: strictly more expensive, no better. This is
*waste*, and it is the regime in which `prs_portability()` puts you. Note what this means
economically: **no test price makes PRS screening cost-effective in an African-ancestry
population at a top-5% threshold**, because testing costs scale with the population
screened while benefit scales with the ~0.05% reclassified. Naber's break-even test price
of **$141 (2014 USD)** for CRC is a European-calibrated figure; under this mechanism the
ancestry-specific break-even price falls toward zero or below.

**Regime B — CONDITIONAL ON IMPLEMENTATION: threshold on the raw PRS percentile, with no
portability correction.**

**Scope check, because this document must not claim a shipped defect it cannot back.**
I verified by grep over `analyze.py` and `report/renderers.py`:

- `percentile` — 35 hits in `renderers.py`, 0 in `analyze.py`; `polygenic` — 32 and 8.
  So the report path **does** compute and display PRS percentiles to the user.
- `screening_interval`, `start_age`, `mammograph`, `colonoscop`, `stratif` — **0 hits in
  both files.**

**So GenomeLens does not currently convert a PRS percentile into a screening
recommendation at all.** There is no screening-interval, start-age, or modality logic in
the report path. Regime B is therefore a **design warning about what happens if someone
wires this up** — not a harm the tool is currently doing. `renderers.py:1797–1801` already
carries a "a percentile is a rank, not a probability" caveat and directs the reader to a
lifetime-context figure, and `:2194` records a deliberate refusal to invent percentiles
without PGS scoring files. That is reasonable discipline.

The **live** gap is narrower and should be stated as exactly what it is: the report
displays uncorrected PRS percentiles **with no ancestry-informativeness caveat**, while
`prs_portability()` — which exists and is correct — is never called on that path. A
percentile is ancestry-invariant by construction (it is a rank against a reference), but
how much it *means* is not, and the report does not say so.

In Regime B, should it ever be built, the groups **do not shrink** — you would still
escalate the top 5% and de-escalate the bottom 30% of an African-ancestry population, but
on a score retaining 25% of its R². You would therefore incur:

- the **full test cost**, and
- the **full de-escalation mortality loss** (Pashayan's −9.6% of deaths prevented, or
  worse, because the de-escalated group is much less genuinely low-risk), while
- capturing only a **fraction of the overdiagnosis-aversion benefit** that made the
  European QALY arithmetic come out positive.

**Regime B is not waste — it is a net harm. It is not currently live, and it is the thing
that must not be built without a portability correction on the same code path.**
Pashayan's +443
QALYs survived a real mortality loss only because 71.4% of overdiagnoses were averted.
Degrade the score's ability to identify who is genuinely low-risk and that benefit term
shrinks while the mortality-loss term does not. The net QALY figure can go negative. I
cannot compute *where* it crosses zero without rebuilding the life table, and I will not
guess: `UNSOURCED` — the analysis that would settle it is Pashayan's life-table model
re-run with the polygenic risk-distribution variance scaled by the retained fraction
(0.43 → 0.11 for African ancestry), reporting net QALYs and the benefit-to-harm ratio.
**That is a tractable, high-value piece of work and it is the single most useful thing
anyone could do with this document.**

This is the analogue of the sibling scan's sign-flip, and it is stronger: the HBOC case
flips on a behavioral parameter that must be assumed, whereas this one flips on a
mechanism the repo has already implemented and then failed to wire into the output path.

### 7.5 Two disciplines on §7

1. **Everything in §7.2–7.4 is `DERIVED`, not sourced.** It is liability-threshold
   arithmetic applied to an in-repo table. The *table* is sourced (Martin 2019 Nat Genet;
   Wang 2020; Privé 2022 AJHG, per the module docstring — **note: these three citations
   are as recorded in `risk/genomic_statistics.py` and I did not independently verify
   them against PubMed in this scan; they are `UNVERIFIED`**). The *arithmetic on it* is
   mine and must be labeled as a modeling assumption wherever it appears.
2. **The five discrete buckets are a coarsening.** Privé (2022) models portability decay
   as **continuous in genetic distance** (PC-based), not as a five-category lookup. Real
   populations are admixed, and an individual's expected retained accuracy is a continuous
   function of their position in PC space, not a bucket label. The repo's discrete dict is
   a usable approximation whose error is largest exactly where it matters most — for
   admixed individuals (e.g. African-American, with variable European admixture
   proportions), who fall between buckets and for whom the bucket assignment can be
   arbitrary. Do not present a bucketed retained-fraction as an individual-level estimate.

### 7.6 The literature agrees that this is unresolved, not merely caveated

Dixon 2022's systematic review (§0.5) names **"the effects of differential ancestry"** as
one of four named reasons it is "unclear if polygenic risk stratification will contribute
to cost-effective cancer screening". Note also from the extractions above:

- **Callender 2019** (prostate): no explicit ancestry/portability statement identified.
- **Pashayan 2018** (breast): no explicit ancestry/portability statement identified.
- **Naber 2019** (CRC): no explicit ancestry/portability statement identified.
- **Martikainen 2022** (T2D): *does* state the limitation — "due to the lack of
  transferability of PRS between different ethnic groups, the results of our study may be
  limited to Finnish population."

**Three of the four pivotal CEAs in this lane do not address ancestry at all.** Their
ICERs are therefore European-ancestry-specific whether or not they say so. This is not a
criticism I am importing; it is the review's own conclusion, and the silence in the
primary studies is verifiable from the extractions in §2–§4.

## 8. Recommended AGAINST

Five pathways. The first two are the primary recommendations against; the remaining
three are secondary but real.

### 8.1 PRIMARY — CAD: PRS-guided statin allocation. AGAINST.

**Reason 1 — the incremental value is null-to-modest at the decision threshold, in the
two studies designed to measure exactly that.** Overall NRI at the 7.5% threshold:
**0.018 (ns)** in ARIC, **0.001 (ns)** in MESA (PMID 32068817), **0.040 (95% CI
0.031–0.049)** in UK Biobank (PMID 32068818). The ΔC statistic is −0.001 to +0.02. The
Elliott authors' own words: "improved risk stratification for only a small proportion of
individuals… warrants further investigation before clinical implementation."

**Reason 2 — the economics is adverse even if the statistics were better.** Statins are
generic, cheap and well-tolerated, so the efficient response to residual risk uncertainty
is to widen the indication, not to buy a test. A risk-stratification tool must cost less
than the treatment it reallocates; a genome-wide PRS reallocating a generic statin cannot
clear that bar. (Specific acquisition cost deliberately left `UNSOURCED` — CMS NADAC file
or Medicare Part D Drug Spending Dashboard would settle it. Pull it before quantifying.)

**Reason 3 — the biomarkers are substitutes, not complements.** Lipids and hs-CRP are
already inputs to or established add-ons for the incumbent equations, and Lp(a) is a
single high-effect-size analyte measurable directly. Adding a PRS on top of *measured*
lipids + Lp(a) + hs-CRP has less headroom than adding it on top of PCE alone, and PCE
alone caps it at ~4% NRI.

**Reason 4 — no supporting CEA exists.** No cost-effectiveness analysis of PRS-guided
statin allocation against a PCE- or QRISK-based comparator was identified in this scan.
Dixon 2022's systematic review covered *cancer* screening only, so the field's one
high-quality review does not even reach this pathway.

**What would change my mind:** an NRI at the treatment threshold above ~15% in a
population-representative (not volunteer) cohort, *plus* a CEA with PCE/QRISK as the
comparator arm. Neither exists.

### 8.2 PRIMARY — PRS-stratified screening in non-European-ancestry populations, as currently implementable. AGAINST.

This is the scan-specific recommendation and the most important one.

**In Regime A (portability-corrected):** the escalation group collapses by **19×–100×**
at the top-10%–top-5% thresholds where these programs operate (§7.2, derived). Test
cost is incurred across the whole population; benefit accrues to ~0.05%–0.5% of it. The
strategy is **dominated** by age-based screening, and *no test price fixes it* — the
per-person cost scales with everyone screened while benefit scales with the few
reclassified.

**In Regime B (raw percentile thresholds with no portability correction — NOT currently
shipped; see the grep evidence in §7.4):** it is worse than dominated. You escalate and
de-escalate the same *proportions* on a score retaining 25% of its R², so you take the
full de-escalation mortality loss (Pashayan: −9.6% of breast-cancer deaths prevented)
while capturing only part of the overdiagnosis-aversion benefit that made the European
QALY arithmetic positive in the first place. **The net QALY sign can invert.** Where it
inverts is `UNSOURCED` and the settling analysis is specified in §7.4. This is a
constraint on any future implementation, not a description of current behavior.

**Prostate is a partial exception and a worse one** — see §7.2: where non-European
baseline incidence is materially higher, the group does not shrink as tabulated, and the
escalation decision ends up driven by ancestry-linked prevalence with the genotype inert.

**Supporting external evidence, not just my arithmetic:** Dixon 2022 (PMID 35575786)
names "the effects of differential ancestry" as one of four reasons the field's
conclusions do not yet hold, and three of the four pivotal CEAs (Pashayan, Callender,
Naber) contain **no ancestry statement at all** (§7.6).

**What would change my mind:** an ancestry-specific CEA with a population-specific PRS
(not a EUR-derived score with a correction factor applied), of which the Singapore breast
study (§2.4, PMC8066868) may be the only extant example — hence its retrieval priority.

### 8.3 SECONDARY — Prostate: PRS-stratified PSA screening. AGAINST, on comparator grounds.

Callender 2019 is the best-executed study in this lane, and it still cannot support a
payer decision:

- **The comparator does not exist.** Its age-based arm is quadrennial PSA at ages 55–69.
  No health system operates that program. UK usual care is no organized screening; US
  usual care is opportunistic PSA under shared decision-making.
- **The usual-care arm was never empirically estimated.** Opportunistic PSA screening has
  no stipulated uptake, interval or age range, but it *is* measurable from observed
  testing rates (NHANES, claims) — CISNET prostate models do this. Callender instead
  stipulates a program. **The comparison is therefore against an assumption, not against
  care as delivered**, and the remedy is specifiable: re-run against an empirically
  estimated opportunistic-screening arm.
- **The reported comparison is not the incremental one.** Strategies are compared by
  their ICERs against a common no-screening baseline (£34,952 age-based vs £19,598
  risk-tailored at the 5% threshold, 2016 GBP). But at that threshold the risk-tailored
  arm averts **8.5% fewer deaths** — less effective and cheaper, a decremental
  (southwest-quadrant) move for which "a lower ICER vs baseline" does not license
  adoption. The one arm claimed to dominate (4% threshold) is cost-effective in only
  **48.4%** of simulations at £20,000/QALY.

The scientific finding — PRS stratification cuts overdiagnosis by one-third to 41.6% —
is real and valuable. The economic claim is not usable.

### 8.4 SECONDARY — CRC: PRS-stratified colonoscopy at current performance and price. AGAINST.

The published model says so. Naber 2019 (PMID 32025627): **+$59 per person (2014 USD) for
identical health benefit** versus uniform colonoscopy at 50/60/70 — dominated. The
authors' own break-even conditions (AUC >0.65 vs 0.60 assumed; test price <$141 vs $200
assumed; or a 5% participation increase) are the falsifiable test, and none is currently
met on the first two.

And the third condition is the reason this is an AGAINST rather than a "wait": the whole
result turns on a **screening-participation** parameter whose **sign is unknown** (§3.2).
Stratification might raise attendance or, by the HBOC reassurance mechanism, lower it.
A conclusion that hinges on an unmeasured behavioral parameter of unknown direction is
not a conclusion.

Additionally: against a **FIT** comparator rather than colonoscopy, the headroom is
smaller still (§3.3), and FIT is the usual-care arm in most organized programs.

### 8.5 SECONDARY — T2D: PRS for DPP targeting. AGAINST as framed.

Martikainen 2022 is a good study of a different question. It compares PRS + **FINDRISC**
against FINDRISC alone — a questionnaire, not a measured biomarker. **No CEA in which
measured HbA1c/FPG is the incumbent and PRS is the add-on could be sourced** (§6.2).

The structural bar is close to unclearable: **DPP eligibility is *defined by* HbA1c/FPG**,
and HbA1c is a downstream integrator of genetic liability plus everything else. Once the
phenotype is measured, the genotype's incremental information about that same phenotype is
largely redundant by construction.

Even taken on its own terms the result is weak: "dominant" at −€253 and +0.022 QALYs, but
**P(cost-saving) = 63.0%** and **EVPI = €243** against an expected saving of €253 — the
information about the decision is worth as much as the decision. And it is Finland-only
twice over (cost vectors; bottleneck-isolate PRS performance).

### 8.6 AGAINST, specifically inside this repo

**Do not ship `econ/frontier.py`'s `_EUR_QALY = 0.120` in any user-facing figure.** It is
`UNSOURCED`, and §2.2 shows it is **~100× larger** than the per-woman incremental QALY
gain derivable from the best study in the field (0.0012 QALYs/woman) and **~23× larger**
than the entire screening program's gain (0.0053 QALYs/woman). Combined with the
linear-in-R² scaling error (§7.3, ~25× understated for African ancestry), this function
would produce figures that are simultaneously far too optimistic in magnitude and far too
optimistic about equity. It is currently unreachable from `pipeline.py` (§1.1), and the
report path emits no screening recommendations at all (§7.4) — **those two absences are
the only things preventing this from being a live defect, and neither is a deliberate
control. Wiring either one up without first fixing both the magnitude and the scaling
would ship the Regime B harm described in §7.4.**

---

## 9. Defensible summary table

Nothing in this table is a GenomeLens output. These are published model results with
their provenance attached, plus my verdict on whether the pathway can carry an economic
claim.

| # | Pathway | Best evidence | Perspective | Price year | Usual-care comparator | Headline result | Quantified harm | Population / ancestry | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **Breast: PRS-stratified mammography** | Pashayan 2018, PMID 29978189 | UK NHS | **`UNSOURCED`** (analysis run 2016–17; 2018 is not a price year) | **Age-based, 3-yearly, 50–69** (the real NHS program) | vs age-based at 70th pctile: −£537,985, **+443 QALYs**, **71.4% fewer overdiagnoses**, **9.6% FEWER deaths prevented**, B:H 2.0→0.99, 72% P(CE) at £20k | Yes — overdiagnosis and mortality loss both counted in-model | UK, 364,500 women entering at **age 50**; ancestry not stated | **DEFENSIBLE as an overdiagnosis-reduction intervention only.** Not a mortality benefit. EUR-only |
| 2 | **Prostate: PRS-stratified PSA** | Callender 2019, PLOS Med, doi 10.1371/journal.pmed.1002998 | UK NHS | **2016** (explicit) | Quadrennial PSA 55–69 — **a program that exists nowhere** | ICER £19,598/QALY at 5% threshold vs no screening; **41.6% less overdiagnosis** but **8.5% fewer deaths averted**; 48.4% P(CE) at 4% threshold | Yes — **2.4 overdiagnoses per death averted** under age-based | England, 4.48 m men **aged 55–69**; ancestry not stated | **AGAINST** — comparator does not exist and none is definable; decremental comparison misreported as lower ICER |
| 3 | **CRC: PRS-stratified colonoscopy** | Naber 2019, PMID 32025627 (MISCAN-Colon) | Modified societal | **2014 USD** (explicit) | **Uniform colonoscopy at 50/60/70** | **+$59/person for equal QALYs → dominated.** Flips if AUC>0.65, test<$141, or **+5% participation** | Yes — best quantified in lane: **0.0027–0.0055 QALYs per complication**, CMS costs | US 40-year-olds; ancestry not stated | **AGAINST** at current AUC 0.60 / $200. Verdict hinges on a behavioral parameter of unknown sign |
| 4 | **CRC vs FIT comparator** | PMID 31748260 | `UNSOURCED` | `UNSOURCED` | **Annual FIT 50–74** | Optimal personalized = FIT for most, 5-yearly colonoscopy from 50 for highest risk, at $50k/QALY | Not extracted | `UNSOURCED` | **AGAINST / not usable** until extracted. Flagged because it shows the comparator inverts the problem |
| 5 | **T2D: PRS for DPP targeting** | Martikainen 2022, PMID 36186460 | **Societal** (excl. non-medical) | **2021 EUR** (explicit, Statistics Finland index) | **FINDRISC questionnaire only** — *not* a measured biomarker | −€253, +0.022 QALYs, "dominant"; but **P(CE)=63.0%**, **EVPI €243**; 12.4 pp reclassified | Not quantified | **Finland**, 30–79, mean age 61.5; authors state results may be Finland-limited | **AGAINST as framed** — wrong comparator for the question; structural redundancy with HbA1c |
| 6 | **CAD: PRS for statin allocation** | Mosley 2020 PMID 32068817; Elliott 2020 PMID 32068818 | n/a (prediction studies, not CEAs) | n/a | **Pooled cohort equations** | **NRI at 7.5%: 0.018 ns (ARIC), 0.001 ns (MESA), 0.040 (UKB).** ΔC −0.001 to +0.02 | Low and largely unquantifiable — the tool moves almost nobody | ARIC/MESA US; UK Biobank (volunteer cohort); Mosley explicitly **white European ancestry** | **AGAINST** — smallest incremental value, cheapest comparator intervention, and **no CEA exists at all** |
| 7 | **Any of 1–6 in non-EUR ancestry** | `DERIVED` (§7) + Dixon 2022 PMID 35575786 | — | — | — | PRS-attributable escalation group shrinks **19×–100×** at top-10%–top-5% thresholds, prevalence held equal | De-escalation harm does **not** shrink in the uncorrected regime | Non-European ancestries | **AGAINST** — dominated (Regime A) or net-harmful (Regime B, **conditional on implementation**, §7.4). Prostate is a distinct and worse case (§7.2) |

### 9.1 What I can defend, stated as narrowly as it deserves

1. **Breast PRS-stratified mammography, for European-ancestry women entering screening at
   age 50, against the real age-based program, framed as buying a ~70% reduction in
   overdiagnosis at the cost of ~10% of the mortality benefit** (Pashayan 2018,
   PMID 29978189). Price year `UNSOURCED`; base-case PRS variance partly hypothetical
   (0.43 = midpoint of known loci and all genome-wide variants); a formal methods
   challenge exists in the record (PMID 35050325). Defensible to *model*, with all four
   of those qualifications attached.
2. **The portability arithmetic in §7**, as derived and labeled — the escalation-group
   collapse factors (scoped to PRS-attributable liability shift with prevalence held
   equal), the algebraic proof of their invariance to base R², and the location of the
   linear→superlinear crossover between the top-20% and top-10% thresholds. The
   corollary is the durable part: **no amount of PRS improvement narrows the ancestry gap
   so long as the improvement is discovered in European cohorts.**
3. **The repo defects, all verified by code read or grep:**
   - `PORTABILITY` reaches production only via `econ/value_of_information.py`; the
     equity function built to use it (`econ/frontier.py:282`) has no production caller
     (§1.1).
   - `_EUR_QALY = 0.120` is `UNSOURCED` and ~100× larger than the best published
     per-person increment; it exceeds even the largest per-person figure in this document
     (Martikainen's +0.022) by 5.5× (§1.2, §2.2).
   - The linear-in-R² ancestry scaling understates the equity gap by ~25× at operating
     thresholds; combined with the magnitude error it is ~2500× off for African ancestry
     (§7.3).
   - **The one live, shipped gap:** the report path displays uncorrected PRS percentiles
     with no ancestry-informativeness caveat, while `prs_portability()` exists, is
     correct, and is never called there (§7.4).
4. **What I explicitly do NOT claim:** that GenomeLens currently emits harmful
   PRS-stratified screening advice. It does not — grep finds zero screening-interval,
   start-age or modality logic in `analyze.py` or `report/renderers.py` (§7.4). Regime B
   is a constraint on future implementation.
5. **Nothing else.** Five of the six pathways are AGAINST, and the sixth is defensible
   only with its sign corrected and its ancestry scope stated.

### 9.2 Modeling versus trial evidence — the one-line answer

**100% modeling.** Dixon 2022 (PMID 35575786) found 10 economic evaluations, all models,
across 3 cancers; 9/10 were high-quality and 8/10 were positive, and the reviewers still
concluded it is "unclear" whether PRS stratification contributes to cost-effective
screening. The randomized trials (MyPeBS; WISDOM, status `UNSOURCED`) test **screening
strategy**, not cost-effectiveness, and MyPeBS's primary endpoint — 4-year stage 2+
incidence, a non-inferiority question — **has not reported**. There is no trial-based
cost-effectiveness evidence in this lane for any cancer.

---

## 10. Citation audit

Machine-verified via NCBI eutils `esummary`/`efetch` during this scan:

| PMID | Verified as | Used in |
|---|---|---|
| 36186460 | Martikainen J, *Front Genet*, 15 Sep 2022 | §6 |
| 33119106 | Guzauskas GF, *JAMA Netw Open*, 1 Oct 2020 | §0 |
| 35575786 | Dixon P, *Genet Med* 2022;24(8):1604–17 | §0.5, §7.6, §8.2, §9.2 |
| 32068817 | Mosley JD, *JAMA* 2020;323(7):627–35 | §5, §8.1 |
| 32068818 | Elliott J, *JAMA* 2020;323(7):636–45 | §5, §8.1 |
| 29978189 | Pashayan N, *JAMA Oncol* 1 Nov 2018;4(11):1504–10, doi 10.1001/jamaoncol.2018.1901 | §2, §9.1 |
| 32025627 | Naber SK, *JNCI Cancer Spectr* Feb 2020;4(1):pkz086 (epub 14 Oct 2019), doi 10.1093/jncics/pkz086 | §3 |
| 31748260 | **Cenin** DR, *Cancer Epidemiol Biomarkers Prev* Jan 2020;29(1):10–21, doi 10.1158/1055-9965.EPI-18-1123 | §3.3 |
| 30449245 | **Duffy** SW, *J Med Screen* Jun 2019;26(2):57–58, doi 10.1177/0969141318813387 | §2.3 |
| 30218030 | **Esserman** LJ, *Nat Rev Clin Oncol* Nov 2018;15(11):661–62, doi 10.1038/s41571-018-0093-0 | §2.3 |
| 39221884 | **McWilliams** L, *Psychol Health* Jan 2026;41(1):125–47 (epub 2 Sep 2024), doi 10.1080/08870446.2024.2395856 | §0.5 |

**One anomaly, flagged rather than smoothed over.** PMID 35050325 verifies as
"Concerns About Methods Used in Modeling Study of Risk-Stratified Screening for Breast
Cancer," *JAMA Oncol* 1 Mar 2022;8(3):483–484, doi 10.1001/jamaoncol.2021.7311 — but
esummary returns the **first author as Pashayan**, which is anomalous for a letter
critiquing Pashayan's own model. The likely explanation is that the record indexes the
authors' *Reply* rather than the critique, or that letter and reply share indexing. **The
critique's actual objections are therefore still `UNSOURCED` in this scan.** Retrieve the
full correspondence before relying on §2 — and note that if a formal reply exists, both
sides must be cited.

Not eutils-verified (not a PubMed identifier, or not retrieved):

| Identifier | Claimed as | Used in |
|---|---|---|
| doi 10.1371/journal.pmed.1002998 | Callender T, *PLOS Med* 2019 — retrieved from publisher full text, PMID not confirmed | §4 |
| PMC8066868 | Singapore breast PRS CEA — identified in search results only, **not retrieved**, no PMID confirmed | §2.4 |
| NCT02620852 | WISDOM trial — **not retrieved**, status asserted nowhere | §0.5 |

Khera 2018 / Inouye 2018 / Riveros-Mckay 2021 are named in §5.2 as leads only, carry no
numbers in this document, and are **not verified**.

In-repo citations reproduced from `risk/genomic_statistics.py` and **`UNVERIFIED`**:
Martin (2019) *Nat Genet*; Wang (2020); Privé (2022) *AJHG*.

---

## 11. Retrieval queue, in priority order

1. **Re-run Pashayan's life table with variance scaled by the retained fraction**
   (0.43 → 0.11 for African ancestry). This is the analysis that would establish where the
   net-QALY sign inverts in Regime B (§7.4). Highest value in this document.
2. **SEER incidence by race/ethnicity** for breast, colorectal and prostate — to quantify
   the prevalence term that §7.2 names but leaves unquantified. Needed before any
   absolute-risk-threshold claim is made per ancestry, and specifically to size the
   prostate case where the correction runs the other way.
3. **Full extraction of PMC8066868** (Singapore breast PRS CEA) — the only identified CEA
   in a majority-non-European population.
4. **PMID 35050325** — the formal methods challenge to Pashayan 2018, plus any reply.
   Must be read before pathway 1 is relied on; see the indexing anomaly in §10.
5. **Pashayan 2018 cost appendix** — to establish the price year, currently `UNSOURCED`.
6. **Callender 2019 published tables** — to reconcile the deaths-averted figures flagged
   in §4.1.
7. **Naber 2019 published tables** — to reconcile the five per-QALY figures flagged in §3.1.
8. **CDC DPRP Standards** — to source DPP eligibility thresholds (§6.3).
9. **CMS NADAC / Part D dashboard** — generic statin acquisition cost (§5.3, §8.1).
10. **ClinicalTrials.gov NCT02620852** — WISDOM status.
11. **An empirically estimated opportunistic-PSA usual-care arm** (NHANES or claims-based
    testing rates by age), which would make the prostate comparison meaningful (§4.2).
