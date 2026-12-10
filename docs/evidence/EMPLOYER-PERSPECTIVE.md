# Employer-perspective inventory for genomic testing — feasibility assessment

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Producer under assessment:** `value_of_information.employer_value`
(`econ/value_of_information.py:2035-2109`; attribution spec
`econ/producer_attribution.py:261-277`; rendered at `report/renderers.py:7202`).
**Date:** 2026-09-16.
**Verdict:** **DROP THE LABEL.** Reasons in §9. The row can still be *validated* — as
a `blocked_by` refusal naming this document as its reason (§9.1).

## Why this document exists

`docs/evidence/METHODS-AUDIT.md:284` concluded that `employer_value` is **not** a
perspective-mixing defect like its four sibling blocked producers. The siblings
unblock by re-denominating existing terms at one site (`engine.py`). This one cannot,
because an employer inventory is a **genuinely different term set** — nothing
currently in the model. The audit's disposition:

> *build the employer inventory, or drop the "employer" framing and report the
> quantity as what it is (an aggregated per-person NMB).*

This document establishes which, **by trying to build it**. Six candidate terms were
chased to primary sources. Four have sourceable unit *prices*. **None has a sourceable
*quantity* for any GenomeLens pathway.** That asymmetry is the finding.

## What the producer computes today

It reads `total_expost` — the engine's own ex-post NMB — and a
`cost_component_net_of_test = sum(dcost_averted) - test_cost`. It is already honest
about what it is not: it carries the strings "This is NOT recoverable cash" and "Only
the cost component … bears on claims", and
`tests/unit/test_employer_total_is_not_one_sided.py` pins
`employer_value.total_nmb == voi_expost_point` so a benefit-only figure cannot
reappear.

So the defect is **not** arithmetic and **not** one-sidedness. The defect is the word
*employer*: every term in the figure is a societal / healthcare-sector term. An
employer bears neither the whole of `dcost_averted` nor any of `ΔQALY·λ`.

### Six in-repo facts that constrain any build (each read directly from source)

1. **The attribution wiring has never been exercised against real output.**
   `econ/producer_attribution.py:265` declares
   `value_key="employer_value.gross_value"`. The producer emits `gross_benefit`
   (`econ/value_of_information.py:2099`) and **never writes `gross_value`** anywhere
   in the tree. The unit test hand-builds the phantom key —
   `tests/unit/test_producer_attribution.py:37-38`:
   `{"employer_value": {"gross_value": 5100.0}}` — so the probe passes against a
   fixture no code path produces. **This is a live bug independent of the perspective
   question**, and it means this row is not "validated" today in the minimal sense
   that its declared value key resolves against real output.
2. **The engine already refuses to call this an employer figure.** The spec declares
   `perspective=Perspective.UNSTATED` (`producer_attribution.py:267`). The word
   "employer" survives only in the `producer_id`, in
   `intervention_id="employer_sponsored_testing"`, and in rendered prose.
3. **`Perspective.EMPLOYER` exists but is undefined.**
   `econ/economic_attribution.py:113` lists `EMPLOYER = "EMPLOYER"` with **no `#:`
   docstring**, while all five siblings have one. `nests_with()` knows exactly one
   overlap pair (SOCIETAL / HEALTHCARE_SECTOR). See §7 for the edges a build adds.
4. **The repo's only productivity machinery is QALY-denominated and partly
   unregistered.** `econ/engine.py:1068`:
   `productivity_gain = qaly_gained * productivity * 0.35`, where
   `productivity_annual = 55_000.0` (`econ/params.py:912`) and **`0.35` is a bare
   literal outside the `_p()` registry** — therefore invisible to
   `params.py:1418 assumption_burden()`. Same defect class
   `PAYER-REIMBURSEMENT-SCAN.md` flagged for `budget_impact()`.
5. **That wage base does not match its own citation.** `params.py:912` cites
   "BLS Occupational Employment and Wage Statistics, national median annual wage, all
   occupations", `year=2024`. The OEWS all-occupations row in the current release
   (**May 2025**) reads: median **hourly** wage **$24.51** (≈ $50,981 at 2,080 h) and
   **mean annual** wage **$69,770**. **$55,000 is neither.**

   *Scope of this finding, stated precisely:* the release checked was May 2025 and the
   citation says 2024, so this is **"not traceable to the current release"**, not yet
   a confirmed `NO-SOURCE` in the sense `PRICE-YEAR-RESOLUTION.md` set (that standard
   required a quoted sentence from the cited edition). **The May 2024 OEWS
   all-occupations table should be checked before the finding is recorded as
   `NO-SOURCE`.** Either way, any absenteeism term would inherit this wage base, which
   is why it appears here at all.
6. **No absence, friction, or patient-time parameter exists.** `grep` for
   `friction|patient_time|time_cost` over `econ/params.py` returns nothing. And
   `econ/external_cea.py:117`'s **"20 weeks" is the TOPIC trial's time horizon**
   (Sluiter et al., *J Crohns Colitis* 2019, PMID 30698675), **not** a friction
   period. Do not mistake one for the other.

---

## 1. Perspective law: employer ≠ societal ≠ healthcare sector

Verified against the **full text** of Sanders et al., *JAMA* 2016;316(10):1093-1103
(PMID 27623463 — resolved; title and pagination confirmed):

- Verbatim: *"All cost-effectiveness analyses should report 2 reference case
  analyses: one based on a health care sector perspective and another based on a
  societal perspective."* **An employer perspective is neither**, so it can never be
  a reference case here. It is a restricted-payer view requiring separate declaration
  and justification.
- Productivity, verbatim: *"it is recommended that the productivity consequences
  related to changes in health status be reflected in the numerator of
  cost-effectiveness ratios for reference case analyses conducted under the societal
  perspective, while recognizing the possibility that the uncertainty about how
  productivity and the effects of morbidity on leisure activities are captured in
  preference-based measures could lead to double counting."*
- Impact inventory (Table 1): **Productivity — "Labor market earnings lost"** sits in
  the societal column and reads **"NA" for the healthcare sector**. Friction costs
  appear only as a checklist row, *"Other (eg, friction costs)"*, societal column.

> **Correction placed on the record.** A page-summarizing tool returned **fabricated
> quotations** claiming the Second Panel *"recommends the friction cost method … over
> the human capital approach"* and that patient time should be *"valued and included"*
> in those words. The full PDF contains the string `friction` **exactly once**, in the
> inventory row above. **Do not cite the Second Panel as endorsing friction cost.**
> Logged because that summarizer would otherwise have supplied this document with a
> plausible-looking sourced sentence that is false. A second near-miss: PMID 17408339,
> recalled as a productivity-measurement review, resolves to a paper on childhood
> immunization rates in managed care. Every PMID below was resolved through NCBI
> E-utilities and its title checked.

**Structural consequence.** The societal productivity term already in the repo
(`engine.py:1068`) is **QALY-denominated**. An employer absence term is
**day-denominated**. The employer term therefore **cannot be carved out of** the
existing societal term, and adding both creates an unquantifiable overlap with each
other *and* with `ΔQALY·λ` — the exact double count the Second Panel names.

---

## 2. Term-by-term table

Price year is stated separately from publication year throughout. "Ratio" means the
figure is a dimensionless share, for which a price year is not defined — but its
**vintage** still is, and is given.

| # | Term | Value | Price year | Source | Verdict |
|---|---|---|---|---|---|
| **E-1a** | Employer share of **premium**, single coverage | dollars: **$9,325** premium − **$1,440** worker = **$7,885** employer. KFF's *published* worker share: **16%** | **2025** | KFF *Employer Health Benefits Survey 2025*, Summary of Findings (27th EHBS), pp. 7-9 | **SOURCED** — see note below on the two percentages |
| **E-1b** | Employer share of **premium**, family coverage | dollars: **$26,993** − **$6,850** = **$20,143** employer. KFF's *published* worker share: **26%** | **2025** | KFF EHBS 2025, Summary of Findings, pp. 7-9 | **SOURCED** |
| **E-1c** | Covered workers in **self-funded** plans | **67%** overall; 80% at 200+ workers; 27% at 10-199 (plus 37% level-funded at small firms) | 2025 (share, not a price) | KFF EHBS 2025, Summary of Findings, p. 10 | **SOURCED** |
| **E-1d** | Employer share of a **marginal averted claim** — the term the model actually needs | **not a scalar** (≈0 inside the deductible → →1 above the OOP max) | 2025 inputs | KFF EHBS 2025 cost-sharing section: deductible **$1,886** (88% of single-coverage workers have one), hospital coinsurance **20%**, office-visit coinsurance **19%**, universal OOP max | **UNSOURCED AS A PARAMETER — wrong shape.** Settling document: the enrollee's own **Summary of Benefits and Coverage**. See §3 |
| **E-2** | **Absence days** attributable to an averted event, per GenomeLens pathway | **none adoptable** | — | Goetzel 2004 (PMID 15076658) covers 10 chronic conditions, none of GenomeLens's 15; Drolet 2005 (PMID 16186583) is the closest — Quebec, 1996-97 cohort, breast cancer, incremental absence **5.6 vs 1.7 months** (chemo 9.5 vs 5.4) | **UNSOURCED for 15/15 pathways.** See §4 — this is the decisive row |
| **E-3** | Valuation method + **US friction period** | **56 days** (2020); range 45.9 (2010) – 71.4 (2021); non-European mean 61.0 (SD 9.4) | labor-market year 2020 (not a dollar figure) | Hanly, Ortega Ortega, Pearce, de Camargo Cancela, Soerjomataram, Sharp. *PharmacoEconomics* 2023;41(9):1093-1101. **PMID 37036642** | **SOURCED.** Recommend **friction cost** — §5 |
| **E-4** | **Presenteeism** | — | — | Ospina, Dennett, Waye, Jacobs, Thompson. *Am J Manag Care* 2015;21(2):e171-85. **PMID 25880491**: *"evidence for criterion validity is virtually absent … selection of instruments … depends on weak forms of validity"* | **REJECT.** See §6 |
| **E-5** | **Turnover / replacement cost** as share of salary | **21%** median of annual salary (27 case studies); full range **5.8% – 213%**; **16%** for jobs under $30,000/yr | ratio; **vintage 1992-2007**, published 2012, **no price year stated and no rebasing to a common year** | Boushey H, Glynn SJ. *There Are Significant Business Costs to Replacing Employees.* Center for American Progress, Nov 2012 — 30 case studies from 11 research papers | **UNIT COST WEAKLY SOURCED (gray lit, unrebased); QUANTITY UNSOURCED** — see §6 |
| **E-6** | **Employee time cost of testing** — unit time | **60 min mean (53 min median)** patient-care time per genetic-counseling session; 44 min (41 median) in intervention arms | time, not a price | Glanton E, Kocher M, Bostrom M, Erlandson B, Zierhut H. *J Genet Couns* 2025;34(3):e1999. **PMID 39663197** | **UNIT TIME SOURCED; the employer-relevant multiplier (fraction during paid work hours) is UNSOURCED** |
| **E-7** | **Horizon** — employee tenure | **3.9 years** median, Jan 2024 (lowest since Jan 2002); ages 25-34 **2.7 y**; ages 55-64 **9.6 y** | not a price | BLS, *Employee Tenure in 2024* (CPS supplement, Jan 2024; USDL release) | **SOURCED, BUT WRONG QUANTITY** — BLS publishes **elapsed** tenure, not **expected remaining** tenure. See §4.3 |
| — | IBI aggregate employer cost of poor health | not retrieved | — | Integrated Benefits Institute press material cites ~$575B / 1.5bn lost days (and an earlier $530B / 1.4bn days on 2017 BLS data). **The IBI site failed TLS handshake during this assessment and the underlying benchmarking dataset is members-only.** | **NOT RETRIEVED — do not cite.** Aggregate anyway; see §4.1 |

---

## 3. E-1: the premium split is not the parameter the model needs

**First, a note on the two percentages, because this repo notices exactly this.** The
dollar subtraction gives a worker share of 15.4% for single coverage
($1,440 / $9,325) and 25.4% for family ($6,850 / $26,993). KFF separately publishes
**16%** and **26%**. These are not the same statistic: KFF's percentages are
**averages of firm-level contribution shares**, while the subtraction is a **ratio of
averages**, and the two do not coincide. Quote one or the other with its definition —
do not present the subtraction as if it reproduced KFF's published percentage.

E-1a/b answer *who funds the premium*. The model needs a different quantity: **when a
claim is averted, what fraction does the employer stop paying?** Three reasons the
premium share is the wrong multiplier:

1. **Premium ≠ allowed spend.** The premium carries administrative load and stop-loss.
   And for the 67% of covered workers in self-funded plans (E-1c) there is no premium
   at all — KFF's figure for them is a premium *equivalent*, an accounting construct.
   KFF states the mechanism directly: self-funded firms "pay for the health services
   of enrollees directly from their own funds rather than through the purchase of
   health insurance."
2. **The worker's premium contribution is fixed in the short run.** Averting one claim
   does not change the payroll deduction. The correct short-run multiplier is
   `1 − (enrollee cost-sharing on that service)`; the premium split enters only
   through long-run re-rating. Applying both haircuts double-discounts; applying the
   premium haircut alone is the wrong one.
3. **Cost-sharing is non-linear in claim size, and that is decisive here.** With an
   average single-coverage deductible of **$1,886**, coinsurance of **19-20%**, and a
   universal out-of-pocket maximum, the employer's marginal share of an averted claim
   is `(claim − enrollee liability)/claim` — **≈0 for a claim inside the deductible**
   and **→1 for a catastrophic claim** once the OOP maximum binds.

> **Sharpest E-1 finding: a single scalar `employer_paid_share` is the wrong shape.**
> GenomeLens's monogenic pathways avert high-cost claims, where the employer bears
> nearly all. Its PGx pathways avert smaller claims, where the employer may bear
> almost none. A scalar would be biased in **opposite directions** on the two arms —
> i.e. it would not be conservative, it would be wrong twice.

The honest form is a two-tier multiplier with the boundary set from the OOP maximum,
reported as bounds — which requires the individual's benefit design. **That is data
GenomeLens does not have and should not ask for.** Peterson-KFF's mean cost-sharing of
**$869 per enrollee (2023)** for large-employer plans is a population average and
useless as a marginal multiplier, for the same non-linearity reason.

---

## 4. E-2: the decisive row — pathway coverage is zero

`docs/evidence/D15-36-PATHWAY-LEDGER.json` carries 36 rows over **15 distinct
economic pathways**:

- **PGx (8):** clopidogrel, abacavir, warfarin dosing, thiopurines, tricyclic dosing,
  simvastatin myopathy, tacrolimus dosing, irinotecan dosing
- **Monogenic (2):** FH lipid management, HBOC management
- **Preventive (1):** ASCVD primary prevention
- **Other (4):** survival/life-years, meta/value-of-information, replace/testing,
  reproductive/CFTR partner screening

**Count: 0 of 15 has an adoptable employer-side absence quantity.** An adoptable
quantity must be (a) *incremental* to a matched comparator, (b) *US*, or at least
denominated in something convertible to US employer liability, and
(c) *attributable to the averted event* rather than to the underlying disease.

**What was searched vs what was reasoned about** — stated explicitly, because an
unsearched zero would be the one self-inflicted wound available in a document whose
thesis is "never assert what you have not sourced":

| Pathways | Status | What the search returned |
|---|---|---|
| HBOC management (1) | **searched** | Drolet 2005, PMID 16186583 — §4.2 |
| FH lipid management, ASCVD primary prevention (2) | **searched** | Post-AMI return-to-work literature — §4.2b. Closest miss in the inventory |
| All 15, via the general employer literature | **searched** | Goetzel 2004, PMID 15076658 — §4.1 |
| The 8 PGx pathways | **reasoned about, not individually searched** | Blocked upstream by the employment-status argument in §4.3; a per-pathway absence search is moot while labor-force participation in those populations is unsourced |
| Survival/life-years, VOI, replace/testing, CFTR partner screening (4) | **reasoned about** | Not clinical-event pathways; no absence construct applies |

### 4.1 Why the canonical employer literature does not reach these pathways

Goetzel et al. 2004 (**PMID 15076658**, *J Occup Environ Med* 46(4):398-412) is the
canonical US employer absence/presenteeism synthesis. Its ten conditions are
prevalent chronic conditions in working populations — the abstract names hypertension
($392 per eligible employee per year), heart disease ($368), depression and other
mental illnesses ($348), arthritis ($327). **Not one is a hereditary-cancer syndrome,
a pharmacogenomic adverse-drug-reaction event, or a monogenic finding.** The one
partial bridge is "heart disease", which touches FH lipid management and ASCVD primary
prevention — but Goetzel's figure is a *prevalence-weighted burden per eligible
employee*, not an *absence-days-per-averted-event* quantity, so it cannot be
attributed to a genomic finding without inventing the attribution step. **Goetzel's
abstract states no price year**; the underlying "large medical/absence database" years
are not given there either, so the price year is `UNVERIFIED` even for the figures it
does publish.

IBI's aggregate figures are the other obvious employer source; they are aggregate
national totals, not per-condition-per-event quantities, and the retrievable material
is press summaries over a members-only benchmarking dataset. **Not cited above.**

### 4.2 The closest real quantity, and why it is still not adoptable

Drolet et al. 2005 (**PMID 16186583**, *CMAJ* 173(7):765-71) is population-based, has
a matched never-had-cancer comparator, and reports an **incremental** absence:
geometric mean total duration **5.6 months vs 1.7 months** at one year
(85% vs 18% absent ≥4 weeks), and **9.5 vs 5.4 months** with adjuvant chemotherapy.
That is the right *construct* for E-2 and it maps to HBOC management. It is still not
adoptable:

- **Jurisdiction, and the objection that actually binds.** Two different objections
  are available here and only one of them is sound. The unsound one is cash-flow:
  *"in the US much of that absence would be unpaid FMLA leave, so it costs the
  employer nothing."* That confuses a **wage transfer** (who pays the worker during
  the absence) with a **production loss** (what the employer forgoes by not having
  the post filled). Friction costing — recommended in §5 — values the production
  loss, which is **not** zeroed by the wages being unpaid. Using the FMLA argument
  here would contradict §5.

  The objection that binds is **endogeneity of the measured duration to the leave
  regime**: a 5.6-vs-1.7-month gap observed under a generous statutory sick-leave
  system is not transportable as a *US duration*, because how long people stay away
  is partly a function of what staying away costs them. The days themselves are the
  regime-dependent quantity, before any question of who pays for them.
- **Vintage.** Women first treated November 1996 – August 1997. Breast-cancer therapy
  has changed materially since.
- **Direction of the model.** GenomeLens's HBOC pathway *averts or downstages* the
  cancer; Drolet measures absence *after* a diagnosis. Using it requires a further
  unsourced step mapping risk reduction onto absence avoided.

### 4.2b The closest miss: the MI arm (FH lipid management, ASCVD primary prevention)

This is the arm where general-working-population absence data is most plausibly
transportable, so it was searched rather than dismissed. Two studies bracket it, and
between them they show exactly where the shape breaks:

- **Days, but not US.** Stendardo M, Bonci M, Casillo V, et al. *PLoS One*
  2018;13(12):e0208842 (**PMID 30543689**). 102 patients employed at the time of AMI,
  urgent coronary angioplasty, University-Hospital of Ferrara, March 2015 – December
  2016. **Median sick-leave days 44 (IQR 33-88)**; 78.5% had not returned to work at
  day 30, 40.8% at day 60, 7.3% at day 365. Italy, n=102, and **no matched
  comparator**, so not incremental.
- **US, but not days.** Dreyer RP, Xu X, Zhang W, et al. *Circ Cardiovasc Qual
  Outcomes* 2016;9(2 Suppl 1):S45-52 (**PMID 26908859**). The VIRGO cohort: 1,680 AMI
  patients aged 18-55 who were working full time (≥35 h) before the event. It reports
  **return to work at 12 months (89% of men, 85% of women)** — a **proportion, not a
  duration**. There is no absence-days quantity in it to adopt.

**One genuinely useful finding falls out of this.** The Italian median of **44
sick-leave days sits below the 56-day US friction period** (E-3). For absences shorter
than the friction period, friction cost and human capital **coincide** — Koopmanschap
1995: *"during the friction period the indirect costs are estimated in the same way as
for short-term absence."* So on the MI arm the method controversy of §5 simply does not
bite. That is the strongest single piece of good news in this inventory, and it is
still not enough: the duration is non-US and non-incremental, the employer-borne
fraction is unsourced, and the FH/ASCVD benefit stream is itself long-horizon (lipid
primary prevention accruing over decades), so §4.3 applies to it in full.

*Settling document for this arm specifically:* a US cohort reporting **incremental
absence days** after an AMI against a matched employed comparator — i.e. the Drolet
design applied to AMI in a US claims-plus-absence dataset. Not found.

### 4.3 The pincer: employment status and horizon are anti-correlated across the set

The 15 pathways split into two groups, and **each group fails a different test**:

- **Monogenic / preventive (HBOC, FH, ASCVD prevention).** The at-risk person *is*
  working age, so the employment test passes. The horizon test fails, and the primary
  source the repo already cites says why. Kuchenbaecker et al., *JAMA* 2017
  (**PMID 28632866** — the source behind `brca2_penetrance_population`,
  `params.py`), verbatim: *"Breast cancer incidences increased rapidly in early
  adulthood until ages 30 to 40 years for BRCA1 and until ages 40 to 50 years for
  BRCA2 carriers, then remained at a similar, constant incidence (20-30 per 1000
  person-years) until age 80 years."*

  A **constant incidence plateau running to age 80** is the definition of a
  long-tailed, back-loaded event stream. The averted events are spread across roughly
  four decades, so the share landing inside a **3.9-year** tenure window is small by
  the *structure of the hazard*, not by assumption — and most of it also falls outside
  the repo's own `horizon_years_personal = 10.0` (`params.py:938`, tier `assumption`)
  before any employer haircut is applied.
- **PGx (8 of 15).** The averted event is near-term, so the horizon is fine. But the
  at-risk populations are **selected on already being seriously ill**: post-ACS/PCI
  (clopidogrel), transplant (tacrolimus), metastatic colorectal chemotherapy
  (irinotecan), IBD on thiopurines, HIV (abacavir). Their labor-force participation
  and their employer-paid-absence eligibility are per-pathway parameters with **no
  source**, and there is no reason to assume the general working-population values.

**There is no pathway for which both tests pass.** That is the specific finding that
sinks the producer — not general scepticism about employer perspectives.

**Quantifying the horizon haircut, using only the repo's own cited parameters.**
With `discount_rate = 0.03` (`params.py:194`, Second Panel, PMID 27623463) and
`horizon_years_personal = 10.0`, the share of a **uniform** 10-year averted-cost
stream falling inside a 3.9-year tenure window is
`a(3.9)/a(10) = 3.6294/8.5302 = ` **0.43** (0.30 for the 25-34 cohort's 2.7-year
tenure; 0.97 for the 55-64 cohort's 9.6 years).

> **This is an illustrative bound over three cited inputs, not a candidate `_p()`
> entry.** Do not register it.

And the bound is generous twice over:

1. GenomeLens's monogenic streams are **not uniform** — they run on the constant
   incidence plateau to age 80 documented above (PMID 28632866). For a stream
   concentrated beyond year 10, the fraction inside a 3.9-year window approaches
   **0**, and the 10-year reporting horizon has already truncated most of it before
   the employer haircut is applied at all.
2. **BLS publishes *elapsed* tenure, not *expected remaining* tenure.** Substituting
   one for the other is a length-biased-sampling error and is itself a parameter
   invention. So **even the horizon haircut cannot be computed from a source.**
   Settling document: a CPS/JOLTS job-tenure hazard or separation-rate analysis
   yielding expected remaining tenure by age. Not retrieved here.

---

## 5. E-3: human capital vs friction cost — a first-class decision

**Recommendation: friction cost, for an employer perspective specifically.** The
reasoning is not "guidelines prefer it" (see below — that claim is false for the
Second Panel). It is that the friction logic *is* the employer's accounting identity:
the employer's production loss ends when the post is refilled, and the refilling itself
is the replacement cost (E-5). Under human capital, the analysis would credit the
employer with production it would never have paid for, over years in which the
employee is not on its payroll — which is the same error as the horizon mismatch in
§4.3, entered a second time.

Sourced inputs and the honest caveats:

- **US friction period: 56 days (2020)**, from Hanly et al. 2023 (**PMID 37036642**),
  derived from the OECD short-term labor situation database 2010-2021 supplemented
  with JOLTS (a stratified random sample of 20,700 establishments), as vacancy
  duration plus four weeks for advertising and training. Range **45.9 days (2010) to
  71.4 days (2021)**; COVID-19 lengthened it. This supersedes the older position that
  only Dutch friction periods exist — **a citable US friction period is now
  available.**
- **The method choice is material, and sourced as such.** Hanly et al.: US
  productivity costs were *"over a third lower using the study-specific friction
  period (56 days) compared with the conventionally assumed 90-day friction period
  applied in the literature as a default measure."* So both the *method* and the
  *period* move the answer by a third or more. Do not treat either as a detail.
- **No guideline consensus.** Krol, Brouwer & Rutten, *PharmacoEconomics*
  2013;31(7):537-49 (**PMID 23620213**), verbatim: *"the jury is still out regarding
  whether the human capital approach or the friction cost approach is the most
  appropriate valuation method"*, and *"a consensus has not been reached on either the
  inclusion of productivity costs in economic evaluations or the methods used to
  produce productivity cost estimates."* The Second Panel does **not** recommend
  friction cost (§1). Dutch guidance mandates it; US guidance does not.
- **For short absences the choice is a no-op.** Koopmanschap, Rutten, van Ineveld &
  van Roijen, *J Health Econ* 1995;14(2):171-89 (**PMID 10154656**): indirect costs
  occur during the friction period, and *"during the friction period the indirect
  costs are estimated in the same way as for short-term absence."* Their Netherlands
  1990 estimates were *"considerably lower than estimates based on the traditional
  human capital approach."* So the method choice bites only on **long** absences and
  on mortality — which is where GenomeLens's largest putative absence term sits.
- **Unit ambiguity to resolve before any use.** Whether the published 56-day friction
  period is calendar or working days must be read off the Methods, not assumed. Do not
  convert it without checking.

**Why this makes the arm smaller, not larger.** Drolet's incremental breast-cancer
absence of 3.9 months is roughly **85 working days**. A 56-day friction cap truncates
it on *either* reading of the unit (≈40 working days if calendar, 56 if working).

*That truncation is a methodological choice, not arithmetic* — capping at the friction
period asserts that a replacement was hired, which for a months-long absence
ending in **return to the same post** is precisely what is in dispute. Koopmanschap's
rationale is that after the friction period the worker "will be replaced by a
previously unemployed person"; an absence-with-return is a different event from a
separation, and friction costing handles it by assuming the employer bridges the gap.
State the assumption if this is ever implemented.

The conclusion survives either way: the single largest absence quantity available
anywhere in this inventory is cut by a third to a half **before** the §4.3 horizon
fraction (0.43 at best, approaching 0 for the monogenic streams) and **before** the §3
marginal-employer-share multiplier. Compounded, the employer arm is small by
construction — which is the legitimate finding the task anticipated.

---

## 6. E-4 and E-5: presenteeism and turnover

**E-4 Presenteeism — REJECT, and note the direction of the error.** Ospina et al. 2015
(**PMID 25880491**) appraised 23 instruments against COSMIN across 40 measurement-
property studies: the strongest evidence is for the Stanford Presenteeism Scale (6-item),
the Endicott Work Productivity Scale and the Health and Work Questionnaire, but
*"evidence for criterion validity is virtually absent"* and *"the selection of
instruments for use in primary studies depends on weak forms of validity."* Krol 2013
concurs: *"which instrument provides the most accurate estimates has not been
established."*

The reason to reject rather than bound it: Goetzel 2004 found presenteeism costs
*higher than medical costs in most cases*, representing **18% to 60% of all costs**
for its ten conditions. So including presenteeism would let the **least-validated term
dominate the total**. Adding it makes the employer figure larger and less defensible in
the same move — the exact pattern `METHODS-AUDIT.md` exists to catch.

**E-5 Turnover — unit cost weakly sourced, quantity unsourced.** Boushey & Glynn 2012
(Center for American Progress) pooled **30 case studies from 11 research papers**:
median **21% of annual salary** across 27 case studies, **16%** for jobs paying under
$30,000, full range **5.8% to 213%**. The report's own source line reads: *"Author's
analysis of 30 case studies on the cost of turnover from 1992 through 2007."* So it is
gray literature, its inputs span **1992-2007**, and it states **no price year and no
rebasing**. A share-of-salary ratio is at least scale-free, which is why it is quoted
here at all — but its vintage must be declared with it.

The binding problem is the other side. For the employer to save a replacement cost,
**genomic testing must prevent a separation.** That requires averting a death or a
disabling event *in an employee who would otherwise have separated for that reason* —
a quantity for which there is no evidence base in genomics, and which is swamped by
voluntary quits in any real turnover figure. This is structurally identical to the
problem `econ/cascade_value.py` already refuses to default on: a sourced unit value
multiplied by an unsourced quantity is not a sourced product. **E-5 must not be
implemented.** Settling document: an employer-linked mortality/disability separation
analysis attributing separations to specific averted clinical events. None found.

**E-6 Employee time cost of testing.** The unit time is sourced — Glanton et al. 2025
(**PMID 39663197**) report mean **60 min** (median 53) patient-care time per genetic
counseling session across 25 studies, 44 min (median 41) in intervention arms. Two
multipliers are not sourced: the **fraction occurring during paid work hours** (only
those hours are an employer cost; evenings and PTO are not), and the **wage rate** —
which would inherit the untraceable `$55,000` base of §fact-5. Note also that this is
the one inventory term with the **wrong sign** for the producer's rhetorical purpose:
it is a cost the employer bears *for* testing, and a validated employer inventory must
carry it.

---

## 7. What BUILD would cost the attribution layer

`Perspective.EMPLOYER` (`economic_attribution.py:113`) is presently a bare enum
member. `nests_with()` encodes exactly one overlap pair. A built employer inventory
introduces at least three overlap edges the credit layer cannot express:

1. **Employer productivity ⊂ societal productivity.** The employer captures a subset
   of the national production loss — the friction-period portion falling on its own
   payroll. Summing an employer arm with the existing `engine.py:1068` societal
   productivity term double-counts, and the overlap is unquantifiable because the two
   are denominated differently (§1).
2. **Employee cost-sharing is `PATIENT_OUT_OF_POCKET`, not employer.** The
   complement of E-1d belongs to the patient perspective the repo already defines,
   and `PAYER-REIMBURSEMENT-SCAN.md` already needs `patient_cost_share_of_allowed`
   for reference case C. E-1 and reference case C are **the same parameter viewed
   from opposite sides**, so any work here should be done once, in C — not twice.
3. **Employer-paid claims ⊂ `HEALTHCARE_SECTOR`.** A share of a healthcare-sector
   quantity is not a new perspective; it is a payer decomposition, and it nests.

So BUILD is not "add five params". It is: extend `Perspective`, extend `nests_with()`
to a partial order with three new edges, and add a `value_key` that does not yet
resolve (§fact-1). That is credit-layer surgery for a term set whose quantities are
all unsourced.

**Also note the test constraint.** `test_employer_total_is_not_one_sided.py` pins
`employer_value.total_nmb == voi_expost_point`. Any built inventory must be a **new
key alongside**, never a redefinition of `total_nmb`, or that guard silently inverts
from protection to falsification. (Stated only; this assessment is read-only on code.)

---

## 8. Equity and legal: inadvisable independent of computability

GINA Title II (Pub. L. 110-233; EEOC regulations at **29 CFR Part 1635**) makes it
unlawful for an employer to request, require, or purchase genetic information about
employees, subject to a narrow voluntary-wellness-program exception. The regulatory
state of that exception is currently **unsettled**:

- The 2016 GINA wellness **incentive** provision, **29 CFR 1635.8(b)(2)(iii)**, was
  **vacated effective 1 January 2019** following *AARP v. EEOC* (D.D.C.), and the EEOC
  formally removed it (*Federal Register*, 20 December 2018, "Removal of Final GINA
  Wellness Rule Vacated by Court").
- Replacement proposals issued **7 January 2021** (de minimis incentives only) were
  **withdrawn on 12 February 2021** under the incoming administration's regulatory
  freeze. **No operative EEOC incentive standard has replaced them.**

**Precise framing, not overclaim.** GenomeLens computing a figure inside an
individual's own report is **not itself a GINA violation** — the individual holds
their own genetic information. The sharper objection is this: **the producer's output
is framed for the one party the statute exists to keep from holding it**, and a
per-employee ROI number is precisely the artifact that would be used to justify an
employer acquiring or acting on that information. The adverse-selection corollary is
that a credible per-employee figure also prices the *avoidance* of high-risk
employees, and GINA does not cover life, disability, or long-term-care insurance at
all.

**Conclusion of this section:** even if every quantity in §2 were sourced, publishing a
per-employee employer ROI from a personal genome report would be inadvisable. This is
an independent sufficient reason, and the task explicitly invited it.

---

## 9. Recommendation: **DROP THE LABEL**

Not BUILD, and not BUILD-NARROWED. The reasons, ordered by how load-bearing they are:

1. **Prices without quantities.** Four terms have sourceable unit values (E-1a/b/c
   KFF 2025; E-3 friction period Hanly 2023; E-5 ratio Boushey & Glynn 2012 with
   1992-2007 vintage; E-6 unit time Glanton 2025). **Zero terms have a sourceable
   quantity.** A sourced price times an unsourced quantity is an invented parameter
   wearing a citation — the precise failure mode the 2026-08-20 audit found in 65% of
   this repo's economic parameters.
2. **Pathway coverage is 0 of 15** (§4). The gap is not "the literature is thin"; it is
   that the employer-absence literature is keyed to prevalent chronic conditions while
   GenomeLens is keyed to hereditary syndromes and ADR events.
3. **The pincer is structural** (§4.3). Monogenic pathways pass the employment test
   and fail the horizon test; PGx pathways pass the horizon test and fail the
   employment test. No pathway passes both, so there is no narrow slice to retreat to
   — which is exactly why **BUILD-NARROWED is unavailable**.
4. **The one term with a genuine build case (E-1) is not shaped like a parameter**
   (§3) and, where it is, it is **the same parameter as reference case C's
   `patient_cost_share_of_allowed`** viewed from the other side (§7.2). Do that work
   once, in C.
5. **BUILD costs credit-layer surgery** (§7), for an inventory that would then have to
   refuse on every quantity.
6. **Legal/equity makes it inadvisable regardless** (§8).
7. **Even the *cost* side is counterfactual to the product.** The spec declares
   `intervention_id="employer_sponsored_testing"` (`producer_attribution.py:268`), but
   GenomeLens prices testing and follow-up at **self-pay retail** — that is the whole
   substance of reference case C in `PAYER-REIMBURSEMENT-SCAN.md`, and
   `MIXED_NMB_PERSPECTIVE` itself names "a self-pay retail intervention price
   (params.py:757,790)" as one of its three mixed payers. So an employer inventory
   would have to model an employer paying for a test the engine prices as retail
   self-pay. The intervention being valued **does not exist in the model**. That is
   not an unsourced quantity; it is a counterfactual program, and it closes the last
   escape hatch for BUILD.

### 9.1 How this row still gets VALIDATED

**Use the producer layer's own disposition channel, not the pathway ledger's.**
`employer_value` is a `ProducerSpec`, not one of the 36 ledger rows, so
`terminal_class` / `identity_source` is the wrong vocabulary for it. The producer layer
disposes of a refused producer through **`blocked_by`** (`ProducerSpec.blocked_by`,
`producer_attribution.py:87`), written once as a module-level constant *"so the four
entries cannot drift apart"* (`producer_attribution.py:55-62`). A `blocked_by` with a
named reason **is** the producer layer's validated refusal.

**And the current `blocked_by` is attributed to the wrong reason.** Line 277 reads:

```
blocked_by=MIXED_NMB_PERSPECTIVE
+ "; the employer framing is declared, the inputs are not"
```

`MIXED_NMB_PERSPECTIVE` is the constant for the *four sibling* producers — and
`METHODS-AUDIT.md:289` says in terms that `employer_value` is *"not a
perspective-mixing problem at all."* So this producer currently borrows its
siblings' block reason, and unmixing the siblings would remove that prefix and leave
only the tail. The tail — *"the employer framing is declared, the inputs are not"* —
is already almost exactly this document's conclusion, which is encouraging, but it is
a clause appended to the wrong constant rather than a reason of its own.

Ordered recommendations:

1. **Fix the phantom key first — it is a bug either way.** `value_key` at
   `producer_attribution.py:265` names `employer_value.gross_value`; the producer
   emits `gross_benefit`. Repoint it, and delete the hand-built `gross_value` fixture
   at `tests/unit/test_producer_attribution.py:37-38` so the probe stops passing
   against a key nothing produces.
2. **Give this producer its own `blocked_by` constant.** A new module-level constant
   alongside `MIXED_NMB_PERSPECTIVE` — e.g. `EMPLOYER_INVENTORY_ABSENT` — stating:
   the employer perspective requires a different term set (employer-borne share of
   averted claims, absence, presenteeism, turnover, employee test time); every unit
   price is sourceable and **every quantity is unsourced**; pathway coverage is 0 of
   15; see `docs/evidence/EMPLOYER-PERSPECTIVE.md`. Then **drop
   `MIXED_NMB_PERSPECTIVE` from this spec**, so unmixing the siblings does not
   silently unblock this one.
3. **Retire the word "employer" from the producer's identity.** Rename the
   `producer_id` to what it computes (an aggregated per-person NMB restatement), and
   change `intervention_id` from `employer_sponsored_testing`. Keep the existing "NOT
   recoverable cash" prose — it is the only correct sentence in the current output.
4. **Document `Perspective.EMPLOYER`** with a `#:` comment pointing here — "reserved;
   no inventory exists; see EMPLOYER-PERSPECTIVE.md" — or remove the member. An
   undocumented enum value is an invitation to populate it.
5. **Do NOT register** `employer_paid_share`, absence-days, presenteeism, or
   turnover parameters. Each would be a sourced price over an unsourced quantity.
6. **Fix the unrelated-but-adjacent finding while it is visible:** `0.35` at
   `engine.py:1068` is outside the `_p()` registry and therefore excluded from
   `assumption_burden()`, and `productivity_annual = $55,000` does not match its OEWS
   citation (§fact-4, §fact-5). That defect is in the **societal** arm and is live
   today regardless of this verdict.

### 9.2 What would reopen BUILD-NARROWED

All three, jointly — any one alone is insufficient:

- **(a)** A US, incremental, **employer-liability-denominated** absence quantity for
  at least one of the 15 pathways. *Settling document:* an employer claims-plus-absence
  linked analysis — IBI's *Health and Productivity Benchmarking* dataset, or a
  Merative MarketScan Health and Productivity Management absence-linked study. Neither
  is publicly retrievable; IBI's site failed TLS handshake during this assessment.
- **(b)** An **expected remaining tenure** estimate by age (not BLS elapsed tenure).
  *Settling document:* a CPS/JOLTS job-tenure hazard or separation-rate analysis.
- **(c)** The enrollee's **benefit design** (deductible, coinsurance, OOP maximum) to
  make E-1d computable. *Settling document:* the individual's Summary of Benefits and
  Coverage.

(c) is per-person financial data a consumer genomics product should not collect. So
**DROP is a structural conclusion, not a scheduling one.**

---

## Appendix: PMID verification log

Every PMID in this document was resolved through NCBI E-utilities `efetch` and its
title, journal, year and pagination checked against the citation as written. Verified:
**27623463** (Second Panel, *JAMA* 2016;316(10):1093-103), **15076658** (Goetzel,
*JOEM* 2004;46(4):398-412), **10154656** (Koopmanschap, *J Health Econ*
1995;14(2):171-89), **16186583** (Drolet, *CMAJ* 2005;173(7):765-71), **37036642**
(Hanly, *PharmacoEconomics* 2023;41(9):1093-1101), **23620213** (Krol,
*PharmacoEconomics* 2013;31(7):537-49), **25880491** (Ospina, *Am J Manag Care*
2015;21(2):e171-85), **39663197** (Glanton, *J Genet Couns* 2025;34(3):e1999),
**30698675** (Sluiter, *J Crohns Colitis* 2019 — quoted only via
`econ/external_cea.py`), **28632866** (Kuchenbaecker, *JAMA* 2017), **30543689**
(Stendardo, *PLoS One* 2018;13(12):e0208842), **26908859** (Dreyer, *Circ Cardiovasc
Qual Outcomes* 2016;9(2 Suppl 1):S45-52). Rejected: **17408339**, recalled as a
productivity-measurement review, resolves to a paper on childhood immunization rates
in managed care; **not cited**.

Non-PubMed sources are named by report and year with page references: KFF EHBS 2025
Summary of Findings; BLS *Employee Tenure in 2024*; BLS OEWS May 2025 national
release; Center for American Progress, Boushey & Glynn 2012; Peterson-KFF Health
System Tracker; *Federal Register* 2018-12-20 (GINA wellness rule removal).

## Changelog

- 2026-09-16 — file opened; producer located; in-repo constraints verified.
- 2026-09-16 — §1 perspective law settled from Second Panel full text; fabricated
  friction-cost "quote" from a page summarizer caught and logged.
- 2026-09-16 — E-1a/b/c sourced from KFF EHBS 2025 primary PDF; §3 establishes the
  needed quantity is not the premium share and is not a scalar.
- 2026-09-16 — E-3 sourced: a **US** friction period exists (56 days, Hanly 2023).
  E-4 rejected on Ospina 2015. E-5, E-6, E-7 sourced on the price side only.
- 2026-09-16 — §4 pathway-coverage count completed: **0 of 15**. §4.3 pincer and
  horizon arithmetic added. Verdict **DROP THE LABEL** with the validation route in
  §9.1.
- 2026-09-16 — review pass. §4 now separates *searched* from *reasoned about*; §4.2b
  added after actually searching the MI arm (Stendardo PMID 30543689, Dreyer PMID
  26908859) rather than dismissing it. §4.2's Quebec objection restated on
  duration-endogeneity grounds after the earlier cash-flow version was found to
  contradict §5's friction-cost recommendation. §9.1 corrected to the producer
  layer's own `blocked_by` channel — the pathway ledger's `terminal_class` vocabulary
  does not apply to a `ProducerSpec` — and the finding added that this spec currently
  borrows `MIXED_NMB_PERSPECTIVE`, the constant `METHODS-AUDIT.md:289` says is *not*
  its problem. OEWS finding softened to "not traceable to the current release" pending
  a May 2024 check. Friction-cap truncation labeled a methodological choice. §9.7
  added: the declared intervention is counterfactual to the product's own pricing.
