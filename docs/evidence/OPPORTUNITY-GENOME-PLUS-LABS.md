# Economic pathways that require BOTH a genome and clinical bloodwork

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Scope: identify pathways where genotype alone is insufficient, labs alone are
insufficient, and the **combination** changes management and therefore carries
quantifiable economic value. Rank by **defensibility, not headline dollar
value**. Every monetary and probabilistic figure below carries a citation that
was fetched and read in the session that produced this document, or is marked
`UNSOURCED` with the specific document that would settle it.

Read-only analysis. No `.py` file was modified.

---

## 0. The premise was already half-built — read this before proposing anything

The brief treated "genome + labs" as an unexplored vein. It is not unexplored;
it is **specified and partly instantiated, and blocked on parameters rather
than on structure.** Anyone acting on this document should start from what
exists:

| Existing asset | What it already does |
|---|---|
| `econ/expression_state.py` | The five-state genotype→biochemistry→organ ladder. Names HFE, FH, alpha-1 antitrypsin and Wilson disease as instances of one shared shape. Enforces the invariant that an **unmeasured** marker resolves to `GENOTYPE_ONLY_UNRESOLVED` and must never decay to `NOT_CURRENTLY_EXPRESSING` |
| `econ/incremental_information.py` | `IncrementalInformationRole`: `GENOME_DECISIVE` / `LAB_DECISIVE` / `JOINTLY_REQUIRED` / `GENOME_MODIFIES_RISK`. Declared per pathway, **never inferred** from whether labs happen to be present |
| `econ/hfe_iron_pathways.py` | HFE priced as a two-arm decision, with `phlebotomy_cost = None` explicitly labeled the last blocking parameter |
| `econ/hfe_induction_course.py` | Therapeutic-phlebotomy **course length** as a log-normal distribution over seven published strata |
| `econ/cascade_value.py` | Cascade structure present; `cascade_uptake`, `probability_actionable_if_carrier` and `relatives_source` all `UNSOURCED` and deliberately not defaulted |
| `wellness/bloodwork.py` (~:1012-1021) | A live genotype×lab interaction layer for HFE×iron, APOE×LDL/ApoB and TCF7L2×glucose — which emits **narrative text only** and no economics |

Three consequences follow, and they reshape the task:

1. **This document should be read as a parameter-sourcing exercise, not an
   ideas list.** The highest-value contribution is closing a named `UNSOURCED`
   field, not adding a pathway.
2. **Use the existing vocabulary.** The `IncrementalInformationRole` enum is a
   sharper instrument than the brief's "avoided testing vs improved outcomes"
   split, and it already answers it. Every row below is assigned one of its
   four values rather than a new coinage.
3. **The ladder is not yet enforcing on the economic surface.** The only
   production consumer that renders the ladder,
   `econ/genome_bloodwork_view.py`, states at line 10 that *"Every panel below
   is invented for illustration"* and computes no economics. Meanwhile the
   known live defect in which HFE C282Y prices a reproductive finding at
   **$2,247** through a category-string bypass is precisely the failure the
   ladder exists to prevent: that figure is booked **with no reference to
   whether ferritin was ever measured.** The defect is therefore evidence for
   the thesis, not merely a hazard to route around. **No number in this
   document derives from it.**

---

## 1. Ranked table

Ranked by defensibility. Defensibility here is decided by two things that can
be *verified* rather than judged: **(a)** is the required analyte ingestable by
this engine today, and **(b)** does a published economic evaluation exist for
the *joint* decision — not for the genotype alone and not for the lab alone.

| # | Pathway | Perspective of the best available source | Price year | Usual-care comparator | Countervailing harm | Required analyte (units) — ingestable? | Role (`IncrementalInformationRole`) | Verdict |
|---|---|---|---|---|---|---|---|---|
| **1** | **HFE hereditary hemochromatosis** — C282Y/C282Y + ferritin + TSAT | Payer (German statutory ambulatory care), Rogowski 2009 | **UNVERIFIED** (EUR; publication 2009 ≠ price year) | **Sequential lab-then-genotype** and genotype-alone both modeled explicitly — a rare case where the comparator is published, not assumed | Unnecessary phlebotomy in the ~71% of male and ~99% of female homozygotes who never develop iron-overload disease; ferritin false-positives from inflammation, alcohol, fatty liver | `ferritin` (ng/mL) ✅, `transferrin_sat` (%) ✅ — both registered, both on a standard iron panel | `JOINTLY_REQUIRED` | **MODEL. Highest defensibility.** Two parameters block it |
| **2** | **FH cascade** — LDLR/APOB/PCSK9 + measured LDL-C | Healthcare sector (95% of 21 studies), Marquina 2024 | **2022 US$** (cost-adapted); Kerr 2017 is **2014-15 GBP** | No screening, in most included studies; some compared against current practice | Statin initiation in a mis-assigned relative; lifelong treatment cost is the dominant ICER driver | `ldl` (mg/dL) ✅, `apob` (mg/dL) ✅ | `JOINTLY_REQUIRED` **for the relative**; `GENOME_MODIFIES_RISK` for the index case | **MODEL, but re-scope.** Value lives in the cascade arm, not the proband |
| **3** | PGx gated on renal/hepatic function — diplotype + eGFR/LFTs | — | — | — | Under-dosing from an over-conservative combined adjustment; harm direction not established | `egfr` ✅, `alt`/`ast`/`ggt`/`alkaline_phosphatase`/`bilirubin`/`albumin` ✅ | `GENOME_DECISIVE` (genotype) **compounded**, not `JOINTLY_REQUIRED` | **DEFER.** Infrastructure is the best in the repo; the joint-gate economics are `UNSOURCED` |
| **4** | Alpha-1 antitrypsin deficiency — SERPINA1 Pi\*Z/Pi\*S + serum AAT + LFTs | Not a CEA (diagnostic-yield study), Scarlata 2020 | n/a | Clinically-triggered screening at AAT < 1 g/L | Emphysema/liver anxiety in Pi\*MZ heterozygotes whose lifetime risk is modest | **serum AAT (g/L) ❌ NOT INGESTABLE** — no registered analyte | `JOINTLY_REQUIRED` in principle | **DO NOT MODEL YET.** Blocked on ingestion, not evidence |
| **5** | G6PD deficiency — genotype + enzyme activity before oxidative drugs | Brazilian public health system, Brito-Sousa 2022 | **UNVERIFIED** (US$, malaria-endemic setting) | Routine (unscreened) primaquine strategy | Withholding curative radical cure on a false-positive; the mirror harm of false reassurance | **G6PD enzyme activity (U/g Hb) ❌ NOT INGESTABLE** | `JOINTLY_REQUIRED` (X-linked mosaicism means neither alone suffices in females) | **DO NOT MODEL as an economic pathway.** Safety-flag only |
| **6** | Thrombophilia — Factor V Leiden / prothrombin G20210A + D-dimer | EGAPP Working Group, 2011 | n/a — no CEA | Secondary prophylaxis decided by the **index event**, identically with and without the variant | Anticoagulant hemorrhage in asymptomatic relatives; EGAPP judges net harm *possible* | **`d_dimer` ❌ NOT INGESTABLE** (absent repo-wide) | `LAB_DECISIVE` at best | **RECOMMEND AGAINST.** See §5 |
| **7** | MTHFR + homocysteine | ACMG Practice Guideline, 2013 (addendum 2020) | n/a — no CEA | **Zero testing** — the guideline advises against ordering the genotype at all | Downstream workup and supplementation triggered by a non-finding | `homocysteine` (µmol/L) ✅ **ingestable — which makes this worse** | None assignable | **RECOMMEND AGAINST, most strongly of all.** See §5 |

**Lp(a) is deliberately NOT in this table.** It has the strongest published CEA
of any candidate examined and it is a real, closeable gap in this engine — but
on inspection the genome contributes **nothing** to the decision, so it is not
a genome-plus-labs pathway at all. Listing it among them would invite exactly
the wrong conclusion from a reader who scans only the table. It is written up
separately in **§2.3**, and the recommendation there is to build it.

---

## 2. Per-pathway detail

### 2.1 HFE hereditary hemochromatosis — rank 1

**Why it ranks first.** Not for the dollar figure. It ranks first because it is
the only candidate where a published economic evaluation models *the ordering
of the two modalities against each other*, and finds the ordering decisive.

Rogowski 2009 (PMID 19182214, doi:10.1177/0272989X08327112) built a
probabilistic decision-analytic model for male Caucasians aged 30 and compared
three strategies:

| Strategy | Incremental cost-effectiveness |
|---|---|
| Sequential (genotype **if** transferrin saturation elevated), male offspring of HH patients | **€41,000 / life-year gained** |
| Sequential, population-wide | **€124,000 / LYG** |
| Genotypic (C282Y) screening | **€161,000 / LYG** |

*"All other strategies were subject to simple or extended dominance."*

This is the quantitative core of the entire genome-plus-labs thesis and it
points in a direction the brief did not anticipate: **genotype-first is the
worst of the three.** The lab gates the genotype, not the other way round. The
paper also finds that *"conducting the DNA test after the first elevated TS
result is more cost-effective than waiting for a second TS result."*

Three caveats that must travel with those numbers:

- **Endpoint is LYG, not QALY.** Not directly comparable to any
  cost-per-QALY threshold used elsewhere in this repo.
- **Price year UNVERIFIED.** `UNSOURCED` — settled by the cost section of
  Rogowski 2009 itself (Med Decis Making 2009;29(2):224-38). The publication
  year is not a price year. Do not enter these figures into any engine table
  until the cost year is read off the paper.
- **Perspective is the German statutory ambulatory reimbursement scheme.** A
  payer perspective in a system with different relative prices. Mixing it into
  a numerator with US CLFS-derived costs is exactly the perspective-mixing
  defect this repo already knows about.

Supporting: Hoxha 2024 (PMID 38279979, doi:10.1007/s41669-023-00463-6), a
systematic review of 39 papers, concludes that *"either phenotype or genotype
screening were cost effective compared with no screening"* — useful as
corroboration, useless for a parameter, because "compared with no screening" is
not this engine's comparator.

**Penetrance — sourced, and the reason genotype alone over-calls.** Allen 2008
(PMID 18199861, doi:10.1056/NEJMoa073286), 31,192 persons of northern European
descent followed ~12 years, 203 C282Y homozygotes: documented
iron-overload-related disease in **28.4% (95% CI 18.8–40.2) of men** and
**1.2% (95% CI 0.03–6.5) of women**. The engine already cites this correctly.
The female estimate is the single strongest argument in this document: a
genotype-only report tells ~99 of every 100 female homozygotes about a disease
they will not get, and **only ferritin discriminates.**

**Countervailing harm — quantifiable, and already bounded.** Unnecessary
phlebotomy burden is not a hand-wave; its magnitude is published. Mousavi 2015
(PMID 26380265, doi:10.1155/2015/241784), 196 confirmed C282Y homozygotes (124
male, 72 female), gives the number of phlebotomies to iron depletion across
**seven** sex-and-baseline-ferritin strata. The values below are read off
`econ/hfe_induction_course.py::STRATA` (:94-114), which already encodes the
source faithfully — that file, not a transcription in this document, is the
authority:

| Stratum | Mean | SD | Observed range |
|---|---|---|---|
| Male, all | 21.7 | 14.8 | — |
| Male, ferritin < 1000, Hb ≥ 150 g/L | 14.3 | 5.2 | 6–35 |
| Male, ferritin < 1000, Hb < 150 g/L | 18.8 | 8.1 | 8–35 |
| Male, ferritin > 1000, Hb ≥ 150 g/L | 26.7 | 11.3 | 7–52 |
| Male, ferritin > 1000, Hb < 150 g/L | **39.1** | 22.2 | 14–94 |
| Female, ferritin > 1000, Hb ≥ 138 g/L | 20.7 | 10.3 | 12–32 |
| Female, ferritin > 1000, Hb < 138 g/L | 37.3 | 13.9 | 23–68 |

Counts are non-normal and the source analyses them on the log scale; log count
regresses on log ferritin, baseline hemoglobin and age with R² 0.636 (men) and
0.528 (women), and one extra unit is required per 42 µg/L (men) or 33 µg/L
(women) of baseline ferritin. Maintenance thereafter is **3–4 phlebotomies per
year**, from the ACG guideline and corroborated by a trial arm reporting 3.3/yr.
Note the module's two calibration facts, both of which cut *against* an
inflated benefit: the counts are an **upper bound** because the cohort de-ironed
to ferritin < 50 while the guideline targets 50–100; and **ferritin-based
prediction overstates iron burden** — men averaged 5.2 g removed against 7.5 g
predicted.

*(The guideline citation carried by that module — Kowdley et al., Am J
Gastroenterol 2019;114:1202-1218 — is reproduced as the repo records it and was
**not independently verified in this session**.)*

**So the count is closed. What blocks the pathway is two other things.**

1. **Therapeutic phlebotomy unit price — `UNSOURCED`.** The procedure is CPT
   **99195** (therapeutic phlebotomy). Third-party billing aggregators
   circulate both Medicare and commercial-payer rates for this code. **No
   figure from any of them was verifiable to a primary source in this
   session** — the aggregator page, when fetched, displayed no Medicare amount
   at all and only linked out to a lookup tool. **No candidate number is
   recorded here deliberately**, so that it cannot be copied forward as though
   it were sourced.
   **Document that would settle it:** the CMS Medicare Physician Fee Schedule
   Relative Value File (`PPRRVU`) for the chosen year, or the CMS PFS Look-Up
   Tool, for HCPCS/CPT 99195, national payment amount, non-facility. Record the
   fee-schedule year as the price year.
2. **The usual-care comparator — `UNSOURCED`, and this is the larger blocker.**
   `econ/hfe_induction_course.py` states it plainly in its own docstring:
   *"the rate of incidental ferritin testing in people never identified as
   homozygotes is unpublished, so the usual-care arm cannot be
   parameterized."* Without it, attributable value is **UNRESOLVED, not zero** —
   many C282Y homozygotes are found through an incidentally raised ferritin or
   a raised ALT, with no genomic input at all. **Document that would settle
   it:** a population-based study reporting the rate of ferritin or iron-studies
   ordering, and the resulting HH diagnosis rate, in an unscreened primary-care
   population. No such study was located in this session.

**Which lab analytes, precisely.** `ferritin` (ng/mL; µg/L equivalently) and
`transferrin_sat` (%, = serum iron / TIBC). Both are registered biomarkers in
`wellness/bloodwork.py` — ferritin at :720 with an HFE gene link at :723,
transferrin saturation at :960-963. `iron` and `tibc` are also registered, so
TSAT is derivable when not reported directly. **Both sit on a routine iron
panel**, which is the reason this pathway is realistic rather than aspirational:
no new test needs to be ordered for most people who have had anemia worked up.
`HFE_SPEC` in `econ/expression_state.py` correctly marks `ferritin` as
`required=True` and `transferrin_sat` as not required.

---

### 2.2 Familial hypercholesterolemia cascade — rank 2

**The evidence base here is the richest of any candidate**, and it is the one
place where a fetched source directly closes a named `UNSOURCED` field in this
repo.

Marquina 2024 (PMID 38265575, doi:10.1007/s40273-023-01347-7) — 21 studies, 62
strategies, **costs adapted to 2022 US$**, **95% of studies used a healthcare
perspective in the base case**:

| Strategy | % of studies cost-effective (healthcare perspective) | Cost-adapted ICER range (2022 US$) |
|---|---|---|
| Cascade screening (23 strategies) | **78%** | dominant to **$104,877** |
| Opportunistic (13) | 85% | $4,959 – $41,705 |
| Systematic (11) | 80% | $2,763 – $69,969 |
| Population-wide (15) | 60% | $1,484 – $223,240 |

*"Cascade screening resulted in the largest health benefits per person
tested."* The most common ICER driver in sensitivity analysis was **the
long-term cost of lipid-lowering treatment** — which means this pathway's
answer moves with drug price, not with test price. That is a useful warning for
an engine whose instinct is to model test costs.

**The parameter that closes a repo blocker.** Kerr 2017 (PMID 28387827,
doi:10.1093/eurheartj/ehx111), a Markov model built on **actual UK cascade
service data**:

- ICER **£5,806**; net marginal lifetime cost per relative tested **£2,781**
- **Costs expressed in 2014-15 UK pounds** — verified from the paper's full
  text, not inferred from the 2017 publication date
- 23% of 6,396 index cases were mutation-positive
- **1.33 relatives tested per mutation-positive index case**
- **0.31 tested relatives per tested index case** overall
- If relatives tested per index case rose to **3.2** (the NICE 2008
  projection), ICER falls to **£2,280** and lifetime cost to £1,092
- More than 80% of lifetime costs were diagnosis-related and incurred in year 1

`econ/cascade_value.py:176` currently holds `relatives_source` as *"UNSOURCED,
and deliberately not defaulted."* **Kerr 2017 supplies it**, with the crucial
property that the observed value (0.31–1.33) is roughly a tenth to a half of
the planning projection (3.2) — so anyone who had defaulted this parameter to a
guideline figure would have overstated cascade value by a large factor. The
refusal to default was correct and is now vindicated by the number.

`cascade_uptake` and `probability_actionable_if_carrier` remain `UNSOURCED`.
Kerr 2017 reports a *yield* (relatives tested per index case), which is not the
same quantity as *uptake* (proportion of contacted relatives who consent).
**Do not substitute one for the other** — it is the same class of error as the
`prevalence` ≠ `p_event` confusion already documented in this repo's defect
queue. **Document that would settle it:** the per-service uptake denominators
underlying the UK FH cascade services described in Kerr 2017, or a national
cascade program report that publishes contacted-versus-consented counts.

**The honest re-scope, and it matters.** A measured LDL-C of 300 mg/dL triggers
high-intensity lipid management on its own, in any competent pathway. For the
**index case**, therefore, the genotype is `GENOME_MODIFIES_RISK` at best —
it may justify a tighter target, earlier initiation, or PCSK9-inhibitor
eligibility, but it does not create the decision to treat. The genuinely
`JOINTLY_REQUIRED` decision is the **relative's**: a first-degree relative has
a 50% prior, and it is the *pair* (their inherited variant plus their own
measured LDL-C) that establishes their indication. Both the Dutch Lipid Clinic
Network and Simon Broome criteria are constructed this way — they score a
measured LDL-C together with DNA and/or family history, so neither modality
alone completes the diagnosis. **The exact point allocation is `UNSOURCED`
here; the primary criteria documents would settle it** and should be read before
any scoring logic is implemented.

**Countervailing harm.** Quantifiable in principle and unquantified here:
lifelong statin exposure initiated in a relative who is subsequently
reclassified. Note that Marquina 2024 identifies long-term lipid-lowering cost
as the dominant ICER driver, so the harm and the cost driver are the same
object.

**Analytes:** `ldl` (mg/dL, registered) and `apob` (mg/dL, registered). Both
appear on routine and advanced lipid panels respectively; ApoB is **not** on a
standard panel in most US labs without specific ordering.

`econ/lipid_pathways.py` currently rests on a single citation — PMID 22607822
(Cholesterol Treatment Trialists' Collaboration 2012) — which supplies a
treatment effect, not a screening-strategy ICER. The two Marquina/Kerr sources
above are the screening-side evidence it lacks.

---

### 2.3 Lp(a) — NOT a genome-plus-labs pathway, and worth building anyway

**Unranked, by decision.** This section exists because the brief asked whether
`LPA` genotype plus a measured Lp(a) is a defensible joint pathway. The answer
is **no** — but the investigation turned up the strongest CEA of any candidate
here and a real unclosed gap in this engine, so the finding is a recommendation
rather than a dead end. What it recommends is **not** a genome-plus-labs
pathway.

This is the candidate the brief flagged as most novel, and it is a genuine gap:
**`econ/` contains no Lp(a) representation whatsoever.** A case-insensitive
grep across `econ/*.py` for `lp_a`, `lpa` and `lipoprotein(a)` returns exactly
one hit — a gene-name regex in `econ/identity.py:54`. Meanwhile
`wellness/bloodwork.py:616-619` registers `lp_a` fully, with units mg/dL, a
threshold of 30, a critical flag at 50, and the note *"Measure once in a
lifetime."* So Lp(a) is **ingested and interpreted but never monetized** — a
different and more tractable gap than "the analyte is unavailable."

**A defensible CEA now exists.** Morton 2025 (PMID 41101894,
doi:10.1016/j.atherosclerosis.2025.120447): multi-state microsimulation Markov
model, 10,000 UK Biobank individuals aged 40–69 without CVD, testing those
*not* already classified high-risk by age, diabetes or SCORE-2; those with
Lp(a) ≥ 105 nmol/L (50 mg/dL) treated as high risk and started on a statin plus
blood-pressure lowering; comparator standard of care.

- **1,807 of 10,000** had treatment modified by the test result
- 217 QALYs gained (Australia), 255 (UK)
- ICER **12,134** (Australia, cost-effective) and **−3,491** (UK, cost-saving)
- **Price year 2023 AUD / GBP**
- **Healthcare perspective** in the base case; **societal perspective reported
  separately** — Lp(a) testing saved **$85 (AU) and £263 (UK) per person**
- Cost-saving in every country in the cost-adaptation analysis

The perspectives are reported separately rather than blended, which is exactly
the discipline this repo requires.

**Why it is excluded from the ranked table despite a stronger headline.** The CEA evaluates
**Lp(a) measurement**, and the benefit mechanism is risk reclassification
leading to statin and antihypertensive initiation. The genotype contributes
nothing to that decision: Lp(a) concentration is itself the risk factor, is
largely genetically determined, and is measured directly and cheaply. Under
this repo's own taxonomy that is `LAB_DECISIVE` — which
`econ/incremental_information.py` defines as carrying **NO incremental genomic
value.** Ranking Lp(a) among the genome-plus-labs pathways because it is the
unexplored one would be exactly the error the enum was written to prevent.

**The recommendation is therefore narrow and worth doing:** monetize the
*measurement*, book it as `LAB_DECISIVE`, and let the `LPA` genotype contribute
nothing to the numerator. That is a real addition to the engine, and it is
honest about which modality earned it.

**Two hazards.**

- **Unit mismatch, live.** The repo registers `lp_a` in **mg/dL** with a
  threshold of 30. The CEA operates in **nmol/L** with a threshold of 105. The
  source supplies its own conversion — 105 nmol/L ≈ 50 mg/dL — so the
  conversion is sourced, but the thresholds are *different quantities*: the
  repo's 30 mg/dL flag is not the CEA's treatment threshold. Assays are not
  interconvertible by a single factor in general; this one is usable only
  because the paper states the pairing.
- **Therapy efficacy is not established.** Morton 2026 (PMID 42526419,
  doi:10.1016/j.atherosclerosis.2026.121850) is a **threshold-price HTA
  conducted explicitly *"in the absence of phase III cardiovascular outcome
  trials"***, with risk reductions derived from Mendelian randomization rather
  than trial evidence. It reports the maximum annual price at which
  Lp(a)-lowering therapy would be cost-effective — $250 AUD / £150 in primary
  prevention, ≥$6,000 AUD / £5,500 in secondary; 2023 AUD/GBP; 5% (AU) and
  3.5% (UK) discounting. **This is a conditional price ceiling, not a
  demonstrated benefit.** Do not model Lp(a)-lowering *drug* value in this
  engine. The statin-and-BP reclassification pathway in Morton 2025 stands on
  its own and does not depend on any Lp(a)-targeting agent.

---

### 2.4 Pharmacogenomics gated on renal or hepatic function — rank 3, defer

Structurally the strongest candidate in the repo: `econ/pgx_pathways.py` holds
canonical decision identities, `econ/conditional_pgx_model.py` already
implements `P(trigger) × value(action | trigger)` with costed arms, and every
required analyte is ingestable — `egfr`, `creatinine`, `alt`, `ast`, `ggt`,
`alkaline_phosphatase`, `bilirubin`, `albumin`, all registered, all on a
routine CMP.

**And yet it should be deferred, for a reason worth stating precisely.** This
is *not* a `JOINTLY_REQUIRED` pathway. A CYP2C19 or CYP2D6 diplotype is
`GENOME_DECISIVE` on its own — nothing in a metabolic panel identifies a poor
metabolizer, which is the enum's own worked example. Renal and hepatic function
then **compound** the dose adjustment. Compounding is a real clinical effect
and a real economic one, but it is a *second-order interaction on an
already-valued pathway*, not a new pathway — and modeling it as a new pathway
risks double-booking against benefit ids that `econ/pgx_pathways.py` already
emits.

**No CEA for the joint gate was located in this session.** The economics of
"diplotype-guided dosing *plus* renal adjustment versus diplotype-guided dosing
alone" is `UNSOURCED`. **Documents that would settle it:** the relevant CPIC
guideline's renal/hepatic dosing section for the specific drug-gene pair, paired
with a published CEA that models the interaction rather than the main effect.
Note the repo's own standing lesson here: a **CPIC dosing guideline cannot be
the source of a cost or a utility** — it sources a dosing action only.

---

### 2.5 Alpha-1 antitrypsin deficiency — rank 4, blocked on ingestion

The clinical logic is genuinely `JOINTLY_REQUIRED`, and one fetched source
makes the complementarity concrete rather than assumed.

Scarlata 2020 (PMID 32324154, doi:10.1515/cclm-2020-0071), 21,094 subjects
screened: **46% of subjects carrying a Pi\*M variant had an AAT plasma level
above the 1 g/L threshold.** So the serum level alone misses roughly half of
variant carriers, and the genotype alone cannot say whether the deficiency is
biochemically expressed. Neither modality is sufficient — which is the exact
shape this document is looking for. The same paper reports detection rates of
50.5% for a composite algorithm (α1-globulin fraction, with AST/ALT/ESR/CRP
gating) versus 18.9% for clinically-based screening.

The same paper is also the reason this ranks fourth. Its opening sentence:
*"Available screening procedures for the detection of α1-antitrypsin-deficient
(AATD) mutations have suboptimal cost-effectiveness ratios."* The source that
establishes the complementarity also declines to establish the economics.

**Hard blocker: the analyte is not ingestable.** A repo-wide grep across
`wellness/`, `core/` and `econ/` finds **no registered biomarker** for serum
AAT under any spelling (`aat_level`, `alpha_1_antitrypsin`, `alpha1`). The only
hit for "alpha-1 antitrypsin" is prose in `econ/reproductive_value.py`, a
carrier context. Serum AAT is also **not on a routine panel** — it requires
specific ordering, and definitive assessment requires Pi phenotyping or
genotyping in addition to the quantitative level. Note that
`econ/expression_state.py` names alpha-1 as an intended instance of the ladder,
so the spec anticipates this pathway; only the ingestion and the parameters are
missing.

**Countervailing harm, unquantified:** Pi\*MZ heterozygotes told about
emphysema and liver disease risk that is, for most of them, modest. This
population is large relative to Pi\*ZZ, so the harm is broad even if shallow.

---

### 2.6 G6PD deficiency — rank 5, safety flag only, not an economic pathway

The biology is the cleanest `JOINTLY_REQUIRED` case in this whole document:
X-linked, and in heterozygous females random X-inactivation means **genotype
does not predict enzyme activity** — a heterozygote can have near-normal or
near-absent activity. Genotype alone cannot clear a female for an oxidative
drug, and this is a false-reassurance hazard rather than merely an information
gap. *(A peer session in this workspace is working on "unguarded G6PD false
reassurance." This section is deliberately confined to the economics and
touches no shared file.)*

**But it does not support an economic pathway in this engine's setting.** The
only CEA located is Brito-Sousa 2022 (PMID 35324892,
doi:10.1371/journal.pntd.0010325): quantitative G6PD screening before
primaquine in *Plasmodium vivax* patients in two municipalities of the Brazilian
Amazon.

- Perspective: **Brazilian public health system**
- ICER: **US$495 per primaquine-associated hospitalization avoided**
- **The endpoint is not a QALY**, so it cannot enter any cost-per-QALY
  comparison in this repo
- Price year **UNVERIFIED**; benchmark used was Brazilian GDP per capita of
  US$6,822
- Setting: malaria-endemic, with a specific drug exposure that a US
  consumer-genomics user overwhelmingly does not face

Transferring this to a US context would require a different exposure
probability, a different drug list, a different cost vector and a QALY
endpoint. That is a new CEA, not an adaptation.

**Blocker: the analyte is not ingestable.** No registered `g6pd_activity`
biomarker exists; the only mention of G6PD activity is prose in
`wellness/immunogenetics.py`. Units would be **U/g Hb**. It is **not** on a
routine panel, and — importantly — activity is falsely normalized during acute
hemolysis or after transfusion, so a single normal value does not clear the
patient. `reticulocyte` count, which is one of the markers needed to detect
that confound, is also unregistered.

**Recommendation:** keep G6PD as a categorical safety flag with an explicit
"genotype does not establish enzyme activity" caveat. Assign it **no dollar
figure**. The value of a correct refusal here is real but is not an ICER.

---

## 3. Required lab analytes — what the engine can and cannot ingest

Verified by grep against `wellness/bloodwork.py` and, for absences, across
`wellness/`, `core/` and `econ/`.

**Present and registered** (usable today): `ferritin`, `transferrin_sat`,
`iron`, `tibc`, `ldl`, `apob`, `lp_a`, `homocysteine`, `egfr`, `creatinine`,
`alt`, `ast`, `ggt`, `alkaline_phosphatase`, `bilirubin`, `albumin`,
`hemoglobin`, `hematocrit`, `mcv`, `rdw`, `crp`, `hba1c`, `fasting_glucose`,
`triglycerides`, `total_cholesterol`, `platelets`, `wbc`, `lymphocytes`.

**Absent — and each absence blocks a specific candidate:**

| Analyte | Units | Blocks | On a typical panel? |
|---|---|---|---|
| **serum AAT** | g/L | Alpha-1 antitrypsin deficiency (§2.5) | No — specific order; definitive assessment also needs Pi phenotyping |
| **G6PD enzyme activity** | U/g Hb | G6PD (§2.6) | No — specific order; falsely normal during hemolysis/post-transfusion |
| **D-dimer** | ng/mL FEU | Thrombophilia (§5.1) | No — ordered on clinical suspicion, not screening |
| **reticulocyte count** | % or ×10⁹/L | G6PD confound detection | Sometimes on an extended CBC; not on a basic CBC |

Two observations that matter more than the lists:

- **Ingestability tracks defensibility almost perfectly here.** The two
  top-ranked pathways need only analytes that appear on a routine iron panel
  and a routine lipid panel. The three lowest-ranked need analytes that must be
  specifically ordered — meaning their genuine "both modalities required" claim
  is also a claim that the user must go and buy a second test, which changes
  the economics from *use what exists* to *induce new spending*. Those are
  different products.
- **`lp_a` is the one case of ingestion without monetization.** That is a
  strictly easier gap to close than any of the four above, because no new
  ingestion path is needed.

Also note the staleness dimension, which `econ/expression_state.py` already
handles via `max_marker_age_days = 365`: a ferritin from four years ago
resolves the ladder but the result must say the evidence is old. Any new spec
should set this per-analyte rather than inherit the default — an Lp(a) is
near-static for life (hence "measure once in a lifetime"), while a ferritin is
not.

---

## 4. Avoided testing versus improved outcomes — kept separate

The brief asks that value from **avoided testing** be flagged separately from
value from **improved outcomes**. The repo's `IncrementalInformationRole`
already draws this line, and more sharply. Assignments:

| Pathway | Role | Where the value claim actually comes from |
|---|---|---|
| HFE, confirmed biochemical expression | `JOINTLY_REQUIRED` | **Improved outcomes** — phlebotomy before organ damage. This is the state early detection is *for* |
| HFE, markedly abnormal ferritin already present | `LAB_DECISIVE` | **Neither.** The labs were already driving to an iron workup including HFE genotyping. Incremental genomic value ≈ 0, and booking the full pathway benefit here is the failure mode `econ/incremental_information.py` was written to stop |
| HFE, young homozygote with normal ferritin | `JOINTLY_REQUIRED` | **Improved outcomes**, via decades of lead time no lab would have produced. The strongest version of the claim |
| FH relative in a cascade arm | `JOINTLY_REQUIRED` | **Improved outcomes** (earlier statin initiation). Note Kerr 2017: >80% of lifetime costs are diagnosis-related and fall in year 1 — so this is emphatically *not* an avoided-testing story |
| FH index case with LDL-C 300 | `GENOME_MODIFIES_RISK` | **Partial at best** — intensity and target, not the decision to treat |
| Lp(a) measurement | `LAB_DECISIVE` | **Improved outcomes** from reclassification — but attributable to the *lab*, not the genome |
| Sequential HFE screening (Rogowski) | — | **Avoided testing**, and it is the *genotype* that gets avoided: gating the DNA test on an elevated TSAT is what moves €161,000/LYG to €124,000/LYG |
| PGx + renal/hepatic gate | `GENOME_DECISIVE`, compounded | Improved outcomes; the interaction increment is `UNSOURCED` |

The Rogowski row is the one genuine avoided-testing finding in this document,
and it runs opposite to the direction a genomics engine would prefer: **the
economical move is to avoid genotyping people whose labs are normal.** An
engine that already holds the genome cannot capture that saving — the test is
sunk. What it *can* capture is the mirror image: using the labs it already has
to avoid asserting a finding the labs contradict.

---

## 5. Weak or absent evidence — pathways I recommend AGAINST modeling

### 5.1 Thrombophilia (Factor V Leiden, prothrombin G20210A) + D-dimer — AGAINST

The brief asked for scepticism here. The evidence is worse than sceptical: a
formal evidence-review body **recommends against the testing itself.**

EGAPP Working Group, Genet Med 2011;13(1):67-76 (PMID 21150787,
doi:10.1097/GIM.0b013e3181fbe46f) found **adequate evidence to recommend
against** routine FVL and/or prothrombin 20210G>A testing in:

1. adults with idiopathic VTE — because *"longer term secondary prophylaxis to
   avoid recurrence offers similar benefits to patients with and without one or
   more of these mutations"*;
2. asymptomatic adult family members, for considering primary prophylactic
   anticoagulation — *"Potential benefits are unlikely to exceed potential
   harms."*

Overall certainty of those findings: **moderate**. Certainty of net health
benefit where evidence was insufficient: **low**.

**Why this kills the pathway economically, not just clinically.** The
association is real — EGAPP reports heterozygous FVL OR 1.56 for VTE
recurrence, homozygous 2.65, compound heterozygous 6.69, and for family members
of index cases OR 3.49 (het) and 17.84 (homozygous). A risk ratio is not a
decision. **Anticoagulation duration is determined by the index clinical event,
identically with and without the variant** — so the genotype changes no
management, and a pathway that changes no management has no incremental value
regardless of how large its odds ratio is. `LAB_DECISIVE` at best, and arguably
no role at all.

The countervailing harm is also unusually concrete: **anticoagulant-induced
hemorrhage in asymptomatic relatives whose absolute risk of a first VTE is
low.** EGAPP judges net harm *possible*, not merely uncertain. An engine that
monetized this pathway would be monetizing a harm.

Secondary blocker, sufficient on its own: **`d_dimer` is absent repo-wide** —
no registered analyte under any spelling. And D-dimer is a rule-out test
ordered on clinical suspicion of an acute event; it is not a screening analyte
and would never appear on a wellness panel. There is no world in which this
engine holds a meaningful D-dimer.

*Scope note:* EGAPP's recommendations do not extend to patients with other
thrombotic risk factors such as combined oral contraceptive use, because the
evidence review focused on idiopathic VTE. That is the one residual opening —
and it is an opening for a *clinical* conversation, not for a CEA, because no
CEA of it was located.

### 5.2 MTHFR + homocysteine — AGAINST, and most strongly of all

**No economic pathway exists, and the reason is stronger than "weak
evidence."** A professional body advises against ordering the genotype at all.

ACMG Practice Guideline: *lack of evidence for MTHFR polymorphism testing.*
Hickey SE, Curry CJ, Toriello HV. Genet Med 2013;15(2):153-6 (PMID 23288205,
doi:10.1038/gim.2012.165); addendum Genet Med 2020;22(12):2125 (PMID 32533132,
doi:10.1038/s41436-020-0843-0).

The guideline states that recent meta-analyses have **disproven** the
association between hyperhomocysteinemia and coronary heart disease risk, and
between MTHFR polymorphism status and venous thromboembolism risk, and
concludes that MTHFR polymorphism testing *"has minimal clinical utility and,
therefore should not be ordered as a part of a routine evaluation for
thrombophilia."* The 2020 addendum did not reverse this.

**Why this is the worst row in the table, not merely the weakest.** Work
through the mandatory fields:

- **Usual-care comparator: zero testing.** The genotype should not be ordered.
  This is the one case where the comparator is not "unresolved for lack of a
  study" but *affirmatively established as no test*.
- **Therefore there is no avoided-testing value either.** You cannot book a
  saving from displacing a test that should never have been ordered. Both
  economic claims available to this engine — improved outcomes and avoided
  testing — are closed off simultaneously. This is the distinction the brief
  asked to be kept separate, and here both sides are zero for *different*
  reasons.
- **Countervailing harm is the whole of the effect**: downstream workup,
  methylated-folate supplementation, and patient anxiety generated by a result
  that predicts nothing. Unquantified, and the direction is unambiguous.
- **`homocysteine` (µmol/L) IS a registered analyte, and MTHFR appears seven
  times in `wellness/bloodwork.py`.** This is what makes it dangerous rather
  than merely useless: the engine has both halves and could compute the
  pathway today. The correct action is an **explicit refusal registered in
  `NOT_VALUED` with this guideline as the stated reason** — a deliberate
  abstention, distinguishable from an oversight, which is the distinction
  `econ/value_of_information.py::_not_valued_reason` exists to preserve.

A caveat, for accuracy rather than rescue: measured homocysteine retains
limited utility in specific contexts, and the ACMG consensus statement on
factor V Leiden testing notes that homocysteine measurement may be more
informative than MTHFR genotyping. That is an argument for the **lab without
the gene** — the opposite of a genome-plus-labs pathway.

### 5.3 Two further things this document could not source

- **HFE therapeutic phlebotomy unit price.** §2.1. Settled by the CMS PFS
  Relative Value File for CPT 99195.
- **The HFE usual-care comparator** — the rate of incidental ferritin testing
  in unidentified homozygotes. §2.1. No source located. Until it exists, HFE
  attributable value is **UNRESOLVED, not zero**, and the pathway should not
  emit a headline dollar figure. This is the single most consequential gap in
  this document, because it blocks the otherwise best-evidenced pathway in the
  engine.

---

## 6. What to do next, in order

1. **Source CPT 99195** from the CMS PFS Relative Value File and record the
   fee-schedule year as the price year. Closes `phlebotomy_cost` in
   `econ/hfe_iron_pathways.py`. Smallest task, named blocker.
2. **Enter Kerr 2017's cascade yield** (0.31 tested relatives per tested index
   case; 1.33 per mutation-positive index case; **2014-15 GBP**) into
   `econ/cascade_value.py::relatives_source`. Do **not** let it populate
   `cascade_uptake` — different quantity.
3. **Read the cost year off Rogowski 2009** before any of its EUR/LYG figures
   enter a table. Also record that its endpoint is LYG, not QALY.
4. **Monetize `lp_a` as `LAB_DECISIVE`** using Morton 2025 (2023 AUD/GBP,
   healthcare and societal reported separately). Do not credit the `LPA`
   genotype. Do not model Lp(a)-lowering drug value.
5. **Register MTHFR/homocysteine in `NOT_VALUED`** with PMID 23288205 as the
   stated reason — an explicit abstention, not an omission.
6. **Register thrombophilia in `NOT_VALUED`** with PMID 21150787.
7. **Gate the HFE economic surface on `ExpressionState`.** The ladder exists,
   the spec is correct, and no production econ path currently consumes it —
   which is why a category-string bypass can price an HFE finding at $2,247
   without ever asking whether ferritin was measured.

Item 7 is the structural one. Items 1–3 are parameters. Items 5–6 are refusals,
and in this repo a well-cited refusal is a deliverable.

---

## 7. Sources

All fetched and read in the session that produced this document, via NCBI
E-utilities. Price years and perspectives are as stated in the source; where a
source does not state a price year this document says so rather than inferring
one from the publication date.

| Source | Identifier | Used for |
|---|---|---|
| Allen KJ, Gurrin LC, Constantine CC, et al. Iron-overload-related disease in HFE hereditary hemochromatosis. *N Engl J Med* 2008;358(3):221-230 | PMID 18199861 · doi:10.1056/NEJMoa073286 | HFE penetrance: 28.4% men (CI 18.8–40.2), 1.2% women (CI 0.03–6.5) |
| Rogowski WH. The cost-effectiveness of screening for hereditary hemochromatosis in Germany: a remodeling study. *Med Decis Making* 2009;29(2):224-238 | PMID 19182214 · doi:10.1177/0272989X08327112 | Sequential vs genotypic vs phenotypic screening; €41k/€124k/€161k per LYG. Payer perspective. **Price year unverified** |
| Hoxha M, Malaj V, Zappacosta B. Health Economic Evaluations of Hemochromatosis Screening and Treatment: A Systematic Review. *Pharmacoecon Open* 2024;8(2):147-170 | PMID 38279979 · doi:10.1007/s41669-023-00463-6 | Corroboration across 39 papers |
| Mousavi SA, Mahmood F, Aandahl A, et al. Relationship of Baseline Hemoglobin Level with Serum Ferritin, Postphlebotomy Hemoglobin Changes, and Phlebotomy Requirements among HFE C282Y Homozygotes. *Biomed Res Int* 2015;2015:241784 | PMID 26380265 · doi:10.1155/2015/241784 | Phlebotomy course length by stratum, n=196; log-scale distribution |
| Kerr M, Pears R, Miedzybrodzka Z, et al. Cost effectiveness of cascade testing for familial hypercholesterolemia. *Eur Heart J* 2017;38(23):1832-1839 | PMID 28387827 · doi:10.1093/eurheartj/ehx111 | ICER £5,806; £2,781 per relative tested; cascade yield 0.31 / 1.33 vs NICE 3.2. **Costs in 2014-15 GBP** (verified from full text) |
| Marquina C, Morton JI, Lloyd M, et al. Cost-Effectiveness of Screening Strategies for Familial Hypercholesterolemia: An Updated Systematic Review. *Pharmacoeconomics* 2024;42(4):373-392 | PMID 38265575 · doi:10.1007/s40273-023-01347-7 | 21 studies / 62 strategies; **2022 US$**; healthcare perspective in 95%; cascade cost-effective in 78%, dominant to $104,877 |
| Morton JI, Kronenberg F, Daccord M, et al. Lp(a) testing for the primary prevention of cardiovascular disease in high-income countries: a cost-effectiveness analysis. *Atherosclerosis* 2025;409:120447 | PMID 41101894 · doi:10.1016/j.atherosclerosis.2025.120447 | Lp(a) testing ICER 12,134 AUD / −3,491 GBP; **2023 AUD/GBP**; healthcare + societal reported separately |
| Morton JI, Kronenberg F, Santos RD, et al. Lp(a) testing and treatment with Lp(a)-lowering therapies… a preliminary health technology assessment. *Atherosclerosis* 2026;420:121850 | PMID 42526419 · doi:10.1016/j.atherosclerosis.2026.121850 | Threshold price only, **absent phase III CVOTs**; 2023 AUD/GBP; 5%/3.5% discounting |
| EGAPP Working Group. Recommendations…: routine testing for Factor V Leiden (R506Q) and prothrombin (20210G>A) mutations… *Genet Med* 2011;13(1):67-76 | PMID 21150787 · doi:10.1097/GIM.0b013e3181fbe46f | Recommend **against**; secondary prophylaxis benefit equal with and without the variant |
| Hickey SE, Curry CJ, Toriello HV. ACMG Practice Guideline: lack of evidence for MTHFR polymorphism testing. *Genet Med* 2013;15(2):153-156 | PMID 23288205 · doi:10.1038/gim.2012.165 | Recommend **against** MTHFR genotyping |
| Bashford MT, Hickey SE, Curry CJ, Toriello HV; ACMG Professional Practice and Guidelines Committee. Addendum. *Genet Med* 2020;22(12):2125 | PMID 32533132 · doi:10.1038/s41436-020-0843-0 | Confirms the 2013 position stands |
| Scarlata S, Santangelo S, Ferrarotti I, et al. Electrophoretic α1-globulin for screening of α1-antitrypsin deficient variants. *Clin Chem Lab Med* 2020;58(11):1837-1845 | PMID 32324154 · doi:10.1515/cclm-2020-0071 | 46% of Pi\*M carriers had AAT above the 1 g/L threshold; screening CEA ratios described as suboptimal |
| Brito-Sousa JD, Peixoto HM, Devine A, et al. Real-life quantitative G6PD screening in Plasmodium vivax patients in the Brazilian Amazon: A cost-effectiveness analysis. *PLoS Negl Trop Dis* 2022;16(3):e0010325 | PMID 35324892 · doi:10.1371/journal.pntd.0010325 | Only G6PD CEA located; Brazilian public health perspective; US$495 per hospitalization avoided (**not a QALY**) |

**Explicitly NOT sourced** — listed so no one mistakes absence for zero:
CPT 99195 unit price; HFE usual-care incidental-ferritin-testing rate; FH
`cascade_uptake` and `probability_actionable_if_carrier`; Dutch Lipid Clinic
Network / Simon Broome exact point allocations; the PGx renal/hepatic joint-gate
increment; price years for Rogowski 2009 and Brito-Sousa 2022.

One further figure was deliberately excluded: a cascade-screening ICER of
$49,630/QALY attributed to Wang M et al., *Glob Health Res Policy*
2024;9(1):38 (PMID 39327612) appeared in a search summary but was **not
verified against the abstract or full text** in this session. It is omitted
rather than cited.
