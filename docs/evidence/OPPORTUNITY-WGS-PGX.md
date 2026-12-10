# Pharmacogenomic pathways that 30x WGS makes modellable

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Scan date 2026-09-16. Read-only on code: nothing in `econ/` or `pgx/` was
edited. Every monetary and frequency figure below carries a citation or
the word **UNSOURCED**. Where a figure is UNSOURCED, the document that
would settle it is named.

---

## What this scan is, and the objection it pre-empts

**Almost nothing here is a new `credit_key`.** Three of the four
candidates land on decision ids that already exist:

| Candidate | Existing decision id | State today |
|---|---|---|
| CYP2D6 structural variation | `benefit:pgx:codeine_antidepressant_metabolism` | in `LUMPED_DECISIONS`, so not PRIMARY-admissible |
| HLA typing from sequence | `benefit:pgx:abacavir` | the **only** `MODEL_COMPLETE` entry in `econ/multi_outcome.py` |
| DPYD full-gene | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | declared `DrugGenePathway`, identity PARTIAL |

So these are **identity and capability upgrades to pathways already
declared**, not new bookings. That distinction matters because
`docs/evidence/opportunities/PGX-SCAN.md` correctly refuses panel-level
preemptive PGx on exactly the ground that it collides with three
existing keys. A scan that then proposed new PGx credits without
checking the same thing would be applying a rule it had just invoked
against someone else.

**One item is genuinely new reachable value:** the CYP2D6 **ultrarapid**
stratum. `pgx/core.py` `um_caveat` states UM is "NOT ASSESSED", and
`unreachable_phenotypes` confirms the activity score cannot enter the UM
band because the baseline is 2.0 and no duplication can raise it. That
stratum is unreachable today, so pricing it is new value rather than a
re-book — **but it lands on the lumped id, so it cannot be PRIMARY until
the lump is split.**

---

## The two uncited constants this scan exists to replace

Both routes that could express "what does sequencing add for PGx"
currently answer from a number with no citation.

**Route 1 — prospective.** `econ/decision.py:609-610`:

```python
pgx_value_per_person = 250.0        # modest, and mostly captured already
pgx_incremental = pgx_value_per_person * (1.0 - pgx_cov)
```

`250.0` is a **bare literal**. It is not routed through `ep.value()`, so
it carries no tier, no note and no source, and it would not appear in a
parameter-coverage audit at all. `pgx_cov` is `chip_pgx_coverage`
(`econ/params.py:577`), tier `"assumption"`, and it is passed **no
`source=` and no `citation=`** — while its immediate neighbors
`wgs_yield_acmg_secondary` (`:548`) and `chip_detection_share_monogenic`
(`:561`) both carry both fields. Uncited in a table where uncitedness is
structurally visible.

> The engine's entire prospective answer to "what does WGS add for
> pharmacogenomics" is **$250 × (1 − 0.85) = $37.50 per person**, from
> two numbers with no citation between them.

`chip_pgx_coverage`'s own note concedes the point: *"CYP2D6 in particular
is poorly resolved by both technologies."* That is an accurate statement
about arrays and a **false** one about 30x WGS — see candidate 1.

**Route 2 — retrospective.** `econ/value_of_information.py:278` sets
`"wgs_only": False` on every finding built by the PGx branch. As
`docs/evidence/TEST-CHOICE-DECISION-FRAME.md` established, `wgs_only` is
a hardcoded literal that `input_type` never touches. So:

> PGx contributes exactly **$0** to `marginal_chip_to_wgs`, by literal,
> for every genome including a 30x one.

Two routes, two uncited constants, both asserting that sequencing adds
approximately nothing for pharmacogenomics. Neither is a measurement.
Every candidate below is an attempt to replace one of them with
something sourced.

---

## Ranked by defensibility

**Ranking basis, stated so the order is auditable:** rank is by how well
the claim *"this becomes modellable specifically because the input is 30x
WGS rather than a consumer array"* is supported — which requires the
array to genuinely fail, not merely the engine's current implementation
of an array. CYP2D6 ranks first because **no array, with any imputer,
resolves CYP2D6-CYP2D7 hybrid structures or gene copy number**; the
advantage is unconditional. HLA ranks second because its advantage is
**conditional on ancestry and allele** — a properly imputed array already
matches sequencing for `HLA-B*57:01` in Europeans (see below). Dollar
value plays no part in the ordering, and the best-sourced economic figure
in this scan (candidate 1) points the *unfavorable* way.

| # | Candidate | Perspective | Price year | Usual-care comparator | Countervailing harm | Population scope | Class |
|---|---|---|---|---|---|---|---|
| 1 | **CYP2D6 structural variation** — CNV, \*5 deletion, \*1xN/\*2xN duplication, CYP2D6-2D7 hybrids → correct activity score + UM stratum | Dutch healthcare-**insurer** (source CEA); repo is healthcare-sector — **do not mix** | **2014**, EUR (explicit in source) | care as usual, no genotyping (source CEA); in-repo comparator is a 4-SNP panel | UM: avoid codeine → under-analgesia or another opioid's risk. PM: non-response. Upgrade *increases* the actionable stratum, so more alternative prescribing. **Not quantifiable** | frequencies sourced but **cohort-limited**; ancestry-stratified figures exist only in a **preprint** | **(b)** one missing input |
| 2 | **HLA class I typing from sequence** — identity repair on `benefit:pgx:abacavir`; from-zero unlock for B\*15:02 / A\*31:01 | healthcare-sector, but the form is **replacement cost** — a different decision problem, see below | n/a for capability; **UNSOURCED** for confirmatory-typing price | single tag SNP today (`pgx/hla.py`); best-practice array comparator is HIBAG, not a tag | false-negative reassurance → unavoided reaction; false-positive → needless regimen substitution. **Not quantifiable** without a PPV | **ancestry-stratified, sourced** (HLA-B concordance 0.71–0.84 Gambian vs 100% sens/spec B\*57:01 European) | **(b)** one missing input |
| 3 | **Full-gene star-allele calling** — CYP2C9 \*8/\*11, CYP3A5 \*6/\*7, CYP2C19 \*3, UGT1A1 \*6/\*36/\*37 | healthcare-sector (intended) | **UNSOURCED** | fixed tag-SNP panel per `pgx/state.py` | reclassification runs both ways: some NM→IM (new action), some IM→NM (action withdrawn). Direction of net harm **unknown** | equity-critical and **only partly sourced** | **(b)/(c)** split by gene |
| 4 | **DPYD full-gene** incl. `c.557A>G` and HapB3 | — | — | — | — | African-ancestry-specific, **sourced** | **RECORDED, NOT PROPOSED** — user deferral |
| — | UGT2B17, GSTM1/GSTT1, SULT1A1 CNV | — | — | — | — | — | **REFUSED** — no CPIC guideline |

---

## 1. CYP2D6 structural variation

**Why WGS specifically, and this part is solidly sourced.** CYP2D6
phenotype depends on whole-gene deletion (\*5), duplication and
multiplication (\*1xN, \*2xN), and CYP2D6-CYP2D7 hybrid and tandem
structures (\*13, \*36, \*68) — none of which a defining-SNP panel can
see, and none of which an imputation reference panel recovers either,
because the object is a rearranged gene structure rather than a haplotype
of biallelic markers. `pgx/state.py:82-99` already declares this in full
and calls CYP2D6 "THE GENE THAT MOST NEEDS THIS DECLARATION", noting that
a \*4 heterozygote could be \*4/\*1, \*4/\*5 (a poor metabolizer) or
\*4/\*2xN with **identical SNPs**.

WGS resolves it. Cyrius, run on WGS, achieved **96.5%** star-allele
concordance against an orthogonal truth set of 144 samples versus
**86.6%** for Aldy and **83.8%** for Stargazer; on star alleles
**containing structural variants** the figures were **94.2% / 86.5% /
75.0%**; and CPIC-method **phenotype** concordance was **97.9%** versus
89.6% and 90.3% (Chen X, Shen F, Gonzaludo N, Malhotra A, Rogert C, Taft
RJ, Bentley DR, Eberle MA. Cyrius: accurate CYP2D6 genotyping using
whole-genome sequencing data. *Pharmacogenomics J.* 2021;21(2):251-261.
**PMID 33462347**, doi:10.1038/s41397-020-00205-5). The same paper states
CYP2D6 is responsible for the metabolism of **~21% of clinically used
drugs**. Reporting standards for these structures are set out in Turner
AJ, Nofziger C, Ramey BE, *et al.* PharmVar Tutorial on CYP2D6 Structural
Variation Testing and Recommendations on Reporting. *Clin Pharmacol
Ther.* 2023;114(6):1220-1237. **PMID 37669183**, doi:10.1002/cpt.3044.

**Which CPIC-actionable drugs this changes management for.** CPIC
assigns CYP2D6 phenotype from an **activity score**, and an activity
score is exactly what copy number changes: a duplicated functional allele
multiplies its contribution, and a \*5 deletion contributes zero. CPIC
guidelines keyed on CYP2D6 phenotype cover **codeine and tramadol**
(opioids), **tamoxifen**, **atomoxetine**, **ondansetron and
tropisetron**, and the **tricyclic antidepressants** — the last of which
the engine already books under
`benefit:pgx:codeine_antidepressant_metabolism`. The ultrarapid band is
the one that matters most and the one the engine cannot reach: CPIC
advises against codeine or tramadol in ultrarapid metabolizers because of
severe-toxicity risk at label dosing, and UM arises from duplication.

**How much reclassification is at stake.** In 104,509 US samples,
structural variants were present in **13,693 (13.1%)** of patients and
made up **7%** of 209,018 alleles; **68%** of those SVs were no-function
and **72%** no-or-decreased function, against **38%** for single-copy
alleles; \*5 alone was **3.4%** and normal-function duplications
(\*1xN/\*2xN/\*35xN) **1.85%** (Del Tredici AL, Malhotra A, Dedek M,
Espin F, Roach D, Zhu G, Voland J, Moreno TA. *Front Pharmacol.*
2018;9:305. **PMID 29674966**, doi:10.3389/fphar.2018.00305).

**Two limits on that figure, both material.** It is a **clinical referral
cohort**, not a population sample — the authors acknowledge selection
bias — and the assay was **targeted TaqMan qPCR with a CNV module, not
WGS**. So 13.1% is *not* a population estimate of how often a 30x genome
would reclassify. Also **54.1% of the cohort had ethnicity not
reported**, so it cannot be ancestry-stratified.

Ancestry-stratified WGS figures do exist — 20.8% of 479,144 UK Biobank
genomes carrying CYP2D6 structural variation, with predicted ultrarapid
metabolism **4.5% in Africans versus 0.32% in East Asians** — but the
only version I could locate is a **medRxiv preprint, not peer-reviewed**
(doi:10.1101/2024.07.23.24310892). I searched for a journal version and
found none as of this scan date. **Do not promote a parameter out of
it.** Recorded because the order-of-magnitude ancestry spread is the kind
of thing `chip_pgx_coverage`'s flat 0.85 silently denies.

**The economics, and the finding is unfavorable.** Only one CYP2D6 CEA I
found states a price year, and its verdict cuts against the proposition:
Berm EJJ, Gout-Zwart JJ, Luttjeboer J, Wilffert B, Postma MJ. *PLoS One.*
2016;11(12):e0169065. **PMID 28033366**, doi:10.1371/journal.pone.0169065
—

| Field | Value |
|---|---|
| Perspective | Dutch healthcare **insurer** |
| Currency / **price year** | EUR, **2014** (stated, not inferred from publication year) |
| Comparator | care as usual, no genotyping |
| Horizon | **12 weeks** |
| Test cost, base case | **€190** (€38 × 5 amplifications) |
| Base-case ICER | **€1,333,000 / QALY** |
| Threshold | **€40**/test → €50,000/QALY; **€35**/test → dominant |
| Assay modeled | \*2, \*3, \*4, **\*5, and gene duplications** |

Three things follow, and the third is the actual opportunity.

1. **At a realistic test price, CYP2D6 genotyping was not
   cost-effective** for nortriptyline. This is the best-sourced economic
   statement in the scan and it is negative. It should be reported before
   any upside.
2. **The published CEA's intervention arm already includes CNV.** So the
   WGS advantage is *not* "adds CNV to a CEA that lacked it". The
   comparator is already CNV-aware, priced at €190 across five
   amplifications.
3. **The WGS argument is therefore an assay-cost argument, and it can be
   made entirely inside the source's own one-way sensitivity analysis.**
   On a genome already sequenced for other reasons, the marginal cost of
   CYP2D6 structural calling is compute plus caller, not five
   amplifications. The source itself publishes the crossing points: €40 →
   €50,000/QALY, €35 → dominant. Reading the model at a lower assay cost
   is a **scenario the authors parameterized**, not a number I invented.

   **Do not report this as a transported ICER.** It is a Dutch insurer
   perspective in 2014 EUR over a 12-week horizon for one drug; the repo
   is healthcare-sector US, and `econ/multi_outcome.py`'s whole premise is
   that mixing perspectives in one numerator is a known defect here. And
   the marginal cost is **not zero** — compute, caller license, and
   analytical validation are real and **UNSOURCED**.

### The cost attribution is a modeling choice, and it has a registry

Point 3 depends on charging the genome's acquisition cost somewhere other
than this pathway. That is a **joint-cost attribution decision**, not a
free assumption, and the repo already has machinery for it that any
scenario must be routed through rather than around:

- `econ/shared_test_cost.py` exists precisely to stop each PGx pathway
  charging its own test cost — its docstring records that the ten
  registered genes summed to **$2,100 of testing charged to one person**
  for information that arrived in a single run — and it names the
  situation this scenario occupies: **`GENOME_ALREADY_AVAILABLE`**, where
  *"Acting on it costs interpretation and a consult, not a new"* test.
- `econ/shared_cost_registry.py` supplies US unit costs at a single
  declared reference year of **2025**, chosen as the most recent complete
  calendar year with a published annual average in both CPI-U Medical
  Care and the hospital PPI — which is also the deflator that a rebasing
  of the 2014 EUR figure would have to argue against.

So the honest form of the scenario is: **`GENOME_ALREADY_AVAILABLE`,
interpretation-and-consult cost only, rebased to the registry's 2025
reference year** — with the rebasing itself UNSOURCED until someone does
it explicitly. Stating it this way converts the argument from asserted to
routed.

### The missing input, in the repo's own words

`core/capabilities.py:128` declares CNVs `UNSUPPORTED` and pre-empts the
obvious shortcut: *"Generic CNV support, when built, will NOT constitute
a CYP2D6 star-allele caller: that locus needs haplotype and copy-number
interpretation together."* So the missing input is **Cyrius-class CYP2D6
calling**, not CNV support in general.

**The license position is more awkward than it first looks.**
`core/caller_licensing.py` already registers Cyrius: **Apache-2.0 at the
v1.1.1 pin (PERMISSIVE)**, but **PolyForm Strict 1.0.0 at the default
branch (RESTRICTED)**, whose grant *"excludes distributing the software or
making changes or new works based on it, for every user including
noncommercial ones."* The module's `upgrade_is_hazardous` property
evaluates **True** for Cyrius. The honest classification is a
**frozen-pin dependency with no upgrade path** — a different and worse
risk class than "permissive dependency", and it matters more than usual
because GenomeLens is public. Aldy is worse: the same file records three
independent bars, any one fatal.

The enabling substrate does exist: `pipeline.py:616-707` ingests
read-level evidence via `--bam`, and `core/capabilities.py:78-80` notes
SMN1 and chrM already have depth telemetry. Note also that
`pgx/core.py`'s `um_caveat` — *"cannot be detected from SNV/indel data at
any sequencing depth"* — is **true as written** and easy to misread: it is
a statement about SNV/indel *representation*, not about 30x WGS, which
carries the read depth that makes copy number callable.

---

## 2. HLA class I typing from sequence

**Why WGS specifically.** HLA alleles are callable *from sequence* at
30x. The engine does not do this. `pgx/hla.py` is titled "HLA Imputation
via Tag SNPs" and calls `HLA-B*57:01` from a single marker, `rs2395029`
(HCP5). `core/capability_matrix.py` already concedes the consequence:
*"every call is a tag proxy or untypeable — there is no direct typing"*,
and `pgx/state.py:188` carries `identity_status="identity_partial"` for
`HLA-B*57:01`. The `DrugGenePathway` note says the abacavir pathway is
*"Held back only by identity"*.

**The counterpoint that decides the ranking, not a footnote to it.**
Best-practice *array* imputation is already near-perfect for this allele
in Europeans: HIBAG reports **100% sensitivity and specificity for
B\*57:01 and B\*58:01 with call rates >95%** in European-ancestry samples
(Zheng X, Shen J, Cox C, Wakefield JC, Ehm MG, Nelson MR, Weir BS.
*Pharmacogenomics J.* 2014;14(2):192-200. **PMID 23712092**,
doi:10.1038/tpj.2013.18). The task's criterion is *modellable
specifically because the input is WGS rather than an array* — and for the
flagship allele in Europeans, an array with a proper imputer already
clears the bar. The engine's disadvantage is large only because **it uses
a single tag SNP rather than a reference-panel imputer**, which is a gap
against array best practice, not against arrays as a technology. That is
why this candidate ranks second rather than first.

**So the claim has to be narrowed to what the citations carry.** The WGS
gain is:

- **≈0 for `HLA-B*57:01` in Europeans** against best-practice imputation;
- **material for HLA-B in African ancestry.** In a Gambian population,
  HLA-B is the worst-imputed class I locus: HIBAG **0.71**, SNP2HLA
  **0.51**, CookHLA **0.17**, Minimac4 **0.84**; with the H3Africa
  reference panel HIBAG reaches **0.81** for HLA-B against 0.93 for
  HLA-A and 0.97 for HLA-C (Nanjala R, Mbiyavanga M, Hashim S, de
  Villiers S, Mulder N. Assessing HLA imputation accuracy in a West
  African population. *PLoS One.* 2023;18(9):e0291437. **PMID 37768905**,
  doi:10.1371/journal.pone.0291437). That paper contains **no direct
  European comparison**, so the European-vs-African contrast above is
  assembled across two papers with different designs and must be reported
  that way, not as a single sourced figure;
- **a genuine from-zero unlock for `HLA-B*15:02` and `HLA-A*31:01`.**
  `pgx/hla.py` carries `"tags": []` for both. Not a degraded call — no
  call at all. The file's own comment records that a previously shipped
  A\*31:01 tag was a Japanese marker under a European label and was
  removed. Both are CPIC-actionable for carbamazepine, and both become
  callable from sequence.

That third bullet is the strongest single statement in the scan about
WGS-specific reachability — it is an unlock from nothing, not an accuracy
improvement — and it is also the narrowest.

- **Perspective:** healthcare-sector. **But the economic form is
  replacement cost, and that is a different decision problem.** The
  natural object here is the avoided confirmatory HLA typing that the
  report currently tells every positive to go and buy.
  `docs/evidence/TEST-CHOICE-DECISION-FRAME.md` classifies exactly this
  as its **Decision 3** — *"what would this information cost otherwise"*,
  market price of equivalent tests — and notes it is *"a different
  construct entirely"*, registered in `econ/double_counting.py` as
  `VALUE_OF_INFORMATION_EX_POST` with the comment *"A different decision
  problem."* So it may **not** be added beside a CEA-route benefit. It is
  a legitimate figure reported in its own construct, and booking it into
  the same numerator would be the construct-mixing the repo already
  names. Recorded here because the least-assumption-laden form is also
  the one most easily mis-added.
- **Price year:** **UNSOURCED.** I found no citable US price for
  confirmatory `HLA-B*57:01` typing. *Would settle it:* the CMS Clinical
  Laboratory Fee Schedule entry for CPT 81381 (HLA class I typing, one
  allele) for a stated year — which would then need rebasing to
  `shared_cost_registry.py`'s 2025 reference year.
- **Usual-care comparator:** must be stated as **two** comparators, and
  they give different answers — (i) the engine's single tag SNP, against
  which sequence typing is a large gain; (ii) best-practice array
  imputation, against which the gain is ≈0 in Europeans and material in
  African ancestry. Reporting only (i) would flatter the proposal, and it
  is the reason the ranking is what it is.
- **Countervailing harm:** false-negative reassurance leading to an
  unavoided hypersensitivity reaction, and false-positive leading to a
  needless antiretroviral substitution. **Not quantifiable here.**
  `econ/multi_outcome.py` already records that PREDICT-1's positive
  predictive value was 47.9%, so fewer than half of screen-positives
  would have reacted; converting the tag-vs-typing accuracy delta into an
  event-rate delta needs a PPV *for the tag*, which I could not source.
- **Population scope:** ancestry-stratified and **sourced** — the one
  candidate where the equity direction is evidenced rather than asserted.

**Feasibility note already in the repo:** `core/capability_matrix.py`
names the permissive route — *"T1K (MIT), Kourami or OptiType (both
BSD-3-Clause) — so no GPL subprocess question arises."* Unlike candidate
1, this route has **no license hazard**.

**What this does not fix.** `PGX-SCAN.md` classifies
`abacavir_schackman` as `NOT_COMPARABLE` under
`econ/comparator_admissibility.py`. Repairing identity does **not** make
the external CEA transportable. The claim here is a clean identity repair
on an existing complete pathway, not clean economics.

---

## 3. Full-gene star-allele calling for the remaining CPIC genes

`pgx/state.py` already enumerates, per gene, the clinically significant
alleles the current panel cannot see, and flags the equity consequence
itself: CYP2C9 \*8 and \*11 *"matter disproportionately in African
ancestry; their absence is an equity issue in the phenotype call, not just
a coverage statistic"*; CYP3A5 \*6 and \*7 are *"non-expressor alleles
common in African ancestry"*; CYP2C19 \*3 is carried *"at appreciable
frequency in East Asian populations"*. UGT1A1 is worse than a coverage
gap — \*28 is a **TA-repeat length polymorphism** called from a tag, which
`pgx/state.py:177-181` describes as *"a repeat-expansion problem wearing a
SNP's clothes"*, and \*36/\*37 are other lengths at the same locus that a
tag cannot distinguish.

**This candidate is not detection-blocked, and that distinguishes it from
candidate 1.** CYP2C9 \*8/\*11, CYP3A5 \*6/\*7 and CYP2C19 \*3 are
**SNVs** — already present in a 30x VCF the pipeline ingests today, and
`core/capabilities.py` marks the SNV class `SUPPORTED`. What is missing is
a **panel extension plus diplotype logic plus a price**, not a caller.
The WGS advantage here is therefore the plainest kind: a fixed chip panel
omits these positions and a genome contains them.

**The quantification the task asked for, I could not deliver.** The task
asked for the fraction of actionable diplotypes missed by tag-SNP panels
where a citation supports it. I have that for **CYP2D6** (candidate 1) and
for **DPYD c.557A>G** (candidate 4). For CYP2C9, CYP3A5, CYP2C19 and
UGT1A1 I did not find a citable per-gene missed-diplotype fraction
comparing a fixed panel against full-gene sequencing in this scan. *Would
settle it:* the PharmVar allele-frequency tables per gene per population
joined to CPIC's diplotype-to-phenotype tables — which
`pgx/core.py:130-138` already notes are **not in the repository** and
warns must not be "corrected" against CPIC until a diplotype layer exists.

- **Perspective:** healthcare-sector intended; no source attached yet.
- **Price year:** **UNSOURCED** — no CEA identified for these increments.
- **Usual-care comparator:** the fixed tag-SNP panel declared per gene in
  `pgx/state.py`.
- **Countervailing harm:** reclassification runs **both** ways. Some NM→IM
  calls create a new dose action; some IM→NM calls **withdraw** one that
  was previously taken. The net direction is **unknown**, which is a
  stronger statement than "small" and should not be smoothed into one.
- **Population scope:** this is the most equity-critical candidate and the
  least sourced. Carrier frequencies vary by roughly an order of magnitude
  across the named ancestries, and `chip_pgx_coverage`'s single 0.85
  charges every genome the same coverage assumption — the same
  stratum-gate violation `PGX-SCAN.md` identified in `HLA_ECONOMICS` for
  HLA-B\*58:01, and that `econ/value_of_information.py:912-919` already
  refuses for CAD-PRS.

**Class: (b) for CYP2C9/CYP3A5/CYP2C19** — the missing input is a
diplotype layer plus PharmVar/CPIC tables and a price. **Class: (c) for
UGT1A1 \*28/\*36/\*37** — a repeat-length call is not a small-variant
call, and 30x short-read WGS does not straightforwardly resolve a
TA-repeat count; this needs a repeat caller, and
`core/caller_licensing.py` shows ExpansionHunter carries the same
frozen-pin hazard as Cyrius.

---

## 4. DPYD full-gene — recorded, not proposed

`PGX-SCAN.md` records that **the user has deferred DPYD work**. That
deferral is respected here: this is recorded because WGS is what
technically unblocks it, and it is **not** offered as a recommendation.

WGS full-gene DPYD is the cleanest technical unlock in the scan. It
resolves **HapB3 (rs56038477)**, which `pgx/state.py:199-218` declares
unidentifiable and which is one of the four EMA-recommended variants — and
an activity score is refused outright if an unverified allele would
contribute.

It also reaches a variant the engine does not test at all and that the
task specifically asked about: **`c.557A>G` (rs115232898, p.Y186C)**, a
decreased-function allele assigned CPIC activity value **0.5**, with a
**46% reduction** in PBMC DPD activity in heterozygous carriers, carried
at **3–5% in African-ancestry populations** (MAF **0.032** African
American, **0.045** African, **0.006** admixed American). Source: CPIC
guideline for dihydropyrimidine dehydrogenase genotype and fluoropyrimidine
dosing, 2017 update — Amstutz U *et al.*, *Clin Pharmacol Ther.* 2018,
**doi:10.1002/cpt.911** (DOI verified; **PMID 29152729 inferred from
CPIC's own publication filename and not independently confirmed on PubMed
in this session**).

This is the sharpest ancestry-equity finding available: a CPIC-recognized
decreased-function allele, at 3–5% carrier frequency in African-ancestry
patients, absent from the engine's DPYD panel, for a drug whose toxicity
can be fatal.

- **Population scope:** African-ancestry-specific and **sourced**.
- Remaining fields: deliberately not filled, per the deferral.

---

## Refusals, with reasons

**UGT2B17, GSTM1/GSTT1, SULT1A1 — refused on actionability, not
detection.** These are genuine WGS-resolvable CNV loci, and the task named
them. I searched for a CPIC guideline or level for each and found
**none**. Without a guideline-indicated drug decision there is no
comparator and no alternative action, which is precisely the condition
`econ/pgx_pathways.py:63-65` declares disqualifying: *"A PGx pathway with
no alternative action is not a pathway."* The repo has already reached the
same conclusion from the detection side — `core/snp_registry.py:743` calls
the GSTM1/GSTT1 SNP proxies a *"research-grade proxy"* against a
*"DELETION (CNV), not this SNP"*, and `wellness/detox.py:30` says the
same. Resolving these loci correctly on WGS would convert a research-grade
proxy into a measurement, which is a **reporting** upgrade with no economic
pathway behind it. `NoValueReason` terms: actionability, not identity and
not evidence.

**Tamoxifen / CYP2D6 — the economic literature is absent, not
unfavorable.** Of 63 studies retrieved on the costs and benefits of
CYP2D6 genotyping in tamoxifen management, **none met the inclusion
criteria of being an economic evaluation comparing tamoxifen with an
aromatase inhibitor with CYP2D6 genotyping**; two modeling studies
partially addressed the question but lacked cost data (Fleeman N, Saborido
CM, Payne K, *et al.* The Clinical Effectiveness and Cost-Effectiveness of
Genotyping for CYP2D6 for the Management of Women with Breast Cancer
Treated with Tamoxifen: A Systematic Review. *Health Technol Assess.*
2011;15(33). NIHR Journals Library; finding verified from NCBI Bookshelf
NBK99695. **PMID 21906462 taken from a search-result URL and not
independently confirmed on PubMed in this session** — the substantive
finding above is verified, the identifier is not). `PGX-SCAN.md` already
classifies this pair `NOT_SUPPORTABLE`; this scan adds that the reason is
an empty economic literature, which is closable in principle. Note this
is a 2011 review, so it establishes absence as of then, not now.

---

## Classification summary

**(a) Modellable now from public sources:** **none.** Candidates 1 and 2
each need a caller the pipeline does not have. Candidate 3 needs no new
caller — its variants are SNVs already in the VCF — but it still needs a
diplotype layer and a price, and a pathway with no priceable increment is
not modellable. Claiming otherwise would be the failure this document
exists to avoid.

**(b) Modellable with one specific missing input:**

| Candidate | The one missing input |
|---|---|
| 1 — CYP2D6 structural | **Cyrius-class CYP2D6 calling** (not generic CNV support), at a pin whose license is archived, **plus** a US healthcare-sector CEA or an explicit rebasing of Berm 2014 EUR to the 2025 registry year |
| 2 — HLA from sequence | a sequence-based class I caller (T1K / Kourami / OptiType, all permissive) **plus** a citable confirmatory-typing price, reported in the replacement-cost construct |
| 3 — CYP2C9 / CYP3A5 / CYP2C19 | a diplotype layer plus PharmVar allele definitions and CPIC diplotype tables, none of which are in the repo, plus a price |

**(c) Not modellable, and why:**

| Candidate | Why |
|---|---|
| UGT1A1 \*28/\*36/\*37 | a TA-repeat length is not a small-variant call; needs a repeat caller, and short-read 30x does not straightforwardly resolve repeat count |
| UGT2B17, GSTM1/GSTT1, SULT1A1 | no CPIC guideline → no comparator → not a pathway |
| Tamoxifen / CYP2D6 | no eligible economic evaluation existed as of the 2011 HTA review |
| CYP2D6 **incremental** dollar value | **no CEA compares CNV-resolved calling against tag-SNP calling.** See below |

---

## What I could not source, and why

**1. The incremental economic value of correct CYP2D6 activity-score
assignment versus a chip's tag-SNP guess.** This is the central question
the task asked and **I could not source it.** I searched for economic
evaluations of CYP2D6 copy-number and structural-variant genotyping and
found CEAs that compare *genotyping against no genotyping* — never
*CNV-resolved genotyping against tag-SNP genotyping*. The comparator that
would isolate the WGS advantage does not appear in the literature I
reached. **This is a finding, not a search failure**, and it is why
candidate 1 is class (b) and not (a). *Would settle it:* a CEA whose
intervention arm is full-gene CYP2D6 calling with structural resolution
and whose comparator arm is a fixed tag-SNP panel, with a stated price
year and perspective. Absent that, the defensible output is the
**reclassification fraction with its citation** (PMID 29674966, with its
cohort caveats) and an explicit **UNSOURCED** on the dollar.

**2. Any price for confirmatory HLA typing.** Needed for candidate 2's
replacement-cost figure. *Would settle it:* CMS Clinical Laboratory Fee
Schedule for CPT 81381, stated year.

**3. Per-gene missed-actionable-diplotype fractions** for CYP2C9, CYP3A5,
CYP2C19 and UGT1A1. Have it for CYP2D6 and DPYD; not for these. *Would
settle it:* PharmVar frequency tables joined to CPIC diplotype tables, per
population.

**4. A peer-reviewed ancestry-stratified CYP2D6 structural-variant
frequency.** The 479,144-genome UK Biobank figures (20.8% SV carriers; UM
4.5% African vs 0.32% East Asian) exist **only as a medRxiv preprint**.
*Would settle it:* the journal version, or TOPMed WGS CYP2D6 allele
frequencies by ancestry.

**5. A PPV for the engine's HLA tag SNPs**, which is what would convert
the imputation-accuracy delta into an event-rate delta and let a harm be
modeled rather than merely named.

**6. Price years for the repo's own PGx `act_cost` figures.** $100, $150,
$200, $250 in `econ/pgx_pathways.py` carry none. Not a WGS question, but it
blocks every transport attempt downstream of this scan.

**7. A US healthcare-sector perspective for any CYP2D6 CEA.** The only
price-year-bearing CEA found is a Dutch insurer analysis over 12 weeks.

**8. The marginal cost of structural calling on an already-sequenced
genome** — compute, caller license and analytical validation. Asserted to
be far below five PCR amplifications; **not sourced**, and it is the
quantity the whole candidate-1 scenario turns on.

### Citations transported rather than verified

`PGX-SCAN.md` cites `PMID 41902937` (a 2026 *Breast Cancer Res Treat* DPYD
analysis) and `PMID 35668003`. **Neither was independently verified in
this session** and neither is relied on above. Anything transported from
that file should be marked as cited-there, not laundered into new
evidence.

Two identifiers in this document are flagged at their point of use:
Amstutz 2018 (**DOI verified, PMID inferred** from CPIC's filename) and
the tamoxifen HTA review (**finding verified from NCBI Bookshelf, PMID
taken from a search-result URL**).

A CYP2D6 CEA for maternal postpartum pain (**PMID 28696420**) reports an
ICER of **CAD $10,433 per adverse event averted** — a **different
denominator** from cost per QALY, with a price year I did not verify. It
is recorded here and deliberately **not used** above, because pooling a
per-ADE-averted figure with QALY-denominated results is the same class of
error as mixing perspectives.

---

## NOT YET INVESTIGATED

Scan stopped on budget, not on completion. These were in scope and are
**not** refusals — no conclusion of any kind should be read into them:

| Item | State |
|---|---|
| **TPMT / NUDT15 full-gene calling** | **NOT YET INVESTIGATED.** `pgx/state.py` declares TPMT \*2/\*4 and NUDT15 \*2/\*4/\*5/\*6 untested, and notes TPMT \*3A is defined by **two variants in cis** so a single tag assumes the haplotype — a phase problem WGS plus a diplotype layer could address. No frequency or economic search was run. |
| **SLCO1B1 \*15 vs \*17 discrimination** | **NOT YET INVESTIGATED.** `pgx/state.py:154` names it as the untested item and says it needs the \*1B variant **in phase**. Whether 30x short-read WGS resolves that phase is unestablished here. |
| **CYP2C19 \*35 and other untested alleles** | **NOT YET INVESTIGATED.** Listed at `pgx/state.py:103`; only \*3 was discussed above. |
| **SULT1A1 CNV** | Grouped into the actionability refusal with UGT2B17 and GSTM1/GSTT1 on the shared ground that no CPIC guideline was found. **The search was for CPIC status only** — no SULT1A1-specific literature review was done. |
| **CPIC Level B pairs** | **NOT YET INVESTIGATED.** `PGX-SCAN.md` records that only Level A was ever pulled. A WGS-specific Level B pair would not have been seen by either scan. |
| **Whether any WGS-based preemptive PGx panel CEA exists** | **NOT YET INVESTIGATED.** Searches targeted CYP2D6 and HLA specifically. A panel-level WGS CEA, if one exists, would bear directly on the two uncited constants — though `PGX-SCAN.md`'s triple-count objection to panel-level credit would still apply. |

## What to do next

**The single highest-value unfinished item is not in the table above.**
It is to settle the two constants in
[the section on uncited constants](#the-two-uncited-constants-this-scan-exists-to-replace):
`pgx_value_per_person = 250.0` (`econ/decision.py:609`, a bare literal
outside the parameter registry entirely) and `chip_pgx_coverage = 0.85`
(`econ/params.py:577`, tier `"assumption"`, no `source=`, no
`citation=`).

Why this outranks every candidate here: **those two numbers are already
pricing all of them.** Any pathway added while they stand is added on top
of a $37.50 figure that no citation supports, and the prior audit finding
that 65% of economic parameters were invented is not improved by adding
well-sourced pathways above an uncited multiplier.

The cheapest defensible action is a **refusal, not a search**: route
`pgx_value_per_person` through `econ/params.py` so it acquires a tier and
becomes visible to a coverage audit, and either attach a source to
`chip_pgx_coverage` or replace it with an explicit
`NoValueReason`-style refusal. That is a one-parameter change with no new
literature required, and it converts an invisible assumption into a
declared one.

Second priority, if capability work is wanted instead: **`HLA-B*15:02`
and `HLA-A*31:01`**, which `pgx/hla.py` cannot call at all (`"tags": []`)
and which a permissively licensed sequence caller would unlock from zero.
It is the only item in this scan with no license hazard and no
imputation-parity counterargument.

---

## Bottom line for a hostile reviewer

The engine currently answers "what does 30x WGS add for
pharmacogenomics" with **$37.50** on the prospective route and **$0** on
the retrospective route, from three uncited artifacts: a bare `250.0`
literal, an `"assumption"`-tier `0.85` with no source field, and a
hardcoded `wgs_only = False`.

The **capability** claim that WGS resolves what an array cannot is well
sourced, and it is strongest where it is unconditional: 94.2% concordance
on structural star alleles versus 75–86% for array-era callers (PMID
33462347), structural variants in 13.1% of a large cohort (PMID 29674966).
Where it is conditional it must be said so — HLA-B imputation falls to
0.71 in West African samples (PMID 37768905) but is already 100%
sensitive and specific for `HLA-B*57:01` in Europeans (PMID 23712092), so
the honest HLA claim is ancestry-specific plus a from-zero unlock for two
alleles the engine cannot call at all.

The **economic** claim is not sourced. The single CYP2D6 CEA with a stated
price year (PMID 28033366, 2014 EUR, Dutch insurer, 12-week horizon) found
genotyping **not** cost-effective at €190 per test, and its assay arm
**already included duplications** — so the WGS story is an assay-cost
argument available only inside that paper's own threshold analysis, in the
wrong currency, price year, perspective and horizon for this repo, and
resting on a marginal cost nobody has measured.

**The most defensible next step is not a new pathway.** It is to replace
`pgx_value_per_person = 250.0` and `chip_pgx_coverage = 0.85` with either
a sourced pair or an explicit refusal — because every candidate in this
scan is currently being implicitly priced by those two numbers, and
neither of them is a measurement.
