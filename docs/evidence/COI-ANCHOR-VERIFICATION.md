# COI anchor verification — price year and source genre for every `coi_*` parameter

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-16. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

> **2026-11-06, decision D-039.** The price years below now sit in the registry (`Param.price_year`, with the quoted basis in
> `price_year_basis`), and the engine restates each anchor once where it uses it. Three verdicts moved, each on text this audit
> did not have: `coi_alzheimer` is 2022 (the full 2023 report: "$392,874 in 2022 dollars"; "All cost estimates were inflated
> to year 2022 dollars"); and `coi_urologic` is 2009 (the Methods chapter of NIH Publication No. 12-7865: "All expenditures
> ... were reported in 2009 dollars"; the $25,000 itself is still not located). `coi_mace` stays as typed under this
> audit's rule that a data period is not a price year; reading the unadjusted MEPS 2018-2019 spending as 2019 dollars
> ($101,057.66) is left to the author. `coi_iron_overload` and `coi_pathogenic_generic` stay as typed.

**Status: COMPLETE — all 13 `coi_*` parameters verified.** Date: 2026-09-16.
Read-only audit: **no `.py` file was modified by this audit, and this audit ran no git write
command.** Note for the record: a concurrent commit in this repo (`5a6b91d`, authored as the
repo owner) swept a **mid-write 360-line snapshot** of this file into history alongside
unrelated `.py` changes. The complete version is this working-tree file; the committed
snapshot predates the 36-row reconciliation and is stale.

Every price year in this document is **quoted from the cited source's own text**, retrieved in
this session via NCBI E-utilities and Europe PMC. No price year is inferred from a publication
year, and no price year is attached to a figure the source does not contain. Where a source
states none, the verdict is `YEAR-UNSTATED` — a correct answer, not a gap.

**Verdicts: 7 `VERIFIED` · 3 `YEAR-UNSTATED` · 2 `SOURCE-GENRE-MISMATCH` · 1 `NO-SOURCE`.**

**Two headline corrections for whoever commissioned this.** (1) The registry route is real and
live in code — but it reaches only **10 of the canonical 36** economic result rows, and those
10 are already terminal for structural reasons no price year can fix, so anchor verification
is *not* the path to 36/36. (2) The seven verified anchors carry **six different base years
(2005–2022)**, none declared anywhere, so they cannot currently be summed. Both are developed
in full below.

## What is being verified

A price-year audit found that provenance for the curated economic tables runs through
the **registry** (`econ/params.py`), not through the tables themselves: the
`GENE_ANCHORS[BRCA1]` `outcome_value` of $150,000 is exactly `coi_breast_ovarian`
in `econ/params.py`. If that is the real provenance route, then every dollar figure a
curated table hands to the model inherits its source, its **price year**, and its
**perspective** from a `coi_*` registry entry. This document checks that inheritance for
all 13 `coi_*` parameters.

Three things are checked per parameter, and they are different questions:

1. **Does the cited source exist and say what the entry claims?** (identity)
2. **Does the source state a price year?** — quoted verbatim, or `YEAR-UNSTATED`. The
   `year=` field in the registry is the *publication* year, which is NOT the price year
   and must never be used as one.
3. **Could a source of that genre carry a dollar figure at all?** A gene list, a clinical
   guideline or a prevalence/screening study cannot source a cost, however real its PMID.

Verdicts: `VERIFIED` (source and price year both confirmed from the source itself) /
`YEAR-UNSTATED` / `SOURCE-GENRE-MISMATCH` / `NO-SOURCE`.

### Where the line sits between a price year and a data period

Two rows turn on this distinction, so the rule is stated rather than left implicit.
A **price year** is a statement about the currency the costs are expressed in; a **data
period** is a statement about when the underlying utilization was observed. Only the first
answers "what dollars is this?".

- `coi_substance_use` → **`VERIFIED`**. Sacks describes an explicit **price projection**: the
  components were "projected to 2010 based on incidence … **and price** (e.g., inflation rate
  in cost of medical care)". Costs were actively re-expressed in 2010 terms, which is a price
  year even though the phrase "2010 dollars" never appears. This is a weaker evidentiary class
  than Birnbaum's parenthetical "(in 2005 dollars)" or Mariotto's "Costs are reported in 2019
  U.S. dollars", and is flagged as such in the row.
- `coi_mace` → **`YEAR-UNSTATED`**. Tsao gives "$407.3 billion **in 2018 to 2019**" — a
  **survey window** (the MEPS years the estimate is drawn from), with no statement that costs
  were expressed in or adjusted to any year's dollars. Nothing was re-expressed; a two-year
  span is not a currency.

## Code-side inventory (complete, read from `econ/params.py`)

All 13 `coi_*` entries, as they stand in the registry:

> ### ⚠ Do not rely on line numbers in this document — use the param key
>
> `econ/params.py` was **edited concurrently by other work three times while this audit ran**,
> and every edit shifted the `coi_*` block downward: `coi_mace` moved 315 → 341, `coi_celiac`
> 1006 → 1040 → 1066, `intervention_cost_monogenic` 803 → 837 → 863. Line numbers below are
> those observed at the **final** check; they will drift again.
>
> None of the concurrent edits touched a `coi_*` line (verified each time:
> `git diff econ/params.py | grep -c coi_` → **0**), so no finding here is affected. But it
> means a line reference is not a safe way to locate one of these entries — **the param key
> is the stable identifier, and every finding below is keyed on it.**

| # | param key | line (drifts — see warning) | value | tier | `citation=` | `year=` (publication, **not** price year) |
|---|---|---|---|---|---|---|
| 1 | `coi_mace` | 341 | $85,000 | derived | PMID:36695182 | 2023 |
| 2 | `coi_t2d` | 351 | $85,000 | derived | PMID:37909353 | 2024 |
| 3 | `coi_alzheimer` | 360 | $200,000 | derived | PMID:36918389 | 2023 |
| 4 | `coi_depression` | 369 | $55,000 | derived | PMID:33950419 | 2021 |
| 5 | `coi_substance_use` | 380 | $60,000 | derived | PMID:26477807 | 2015 |
| 6 | `coi_autoimmune` | 390 | $95,000 | derived | PMID:19908947 | 2010 |
| 7 | `coi_urologic` | 401 | $25,000 | derived | NIDDK URL (no PMID) | 2012 |
| 8 | `coi_iron_overload` | 412 | $40,000 | derived | PMID:15858186 | 2005 |
| 9 | `coi_colorectal` | 422 | $120,000 | derived | PMID:32229578 | 2020 |
| 10 | `coi_breast_ovarian` | 431 | $150,000 | derived | PMID:32229578 | 2020 |
| 11 | `coi_pathogenic_generic` | 441 | $100,000 | derived | PMID:37347242 | 2023 |
| 12 | `coi_parkinsons` | 779 | $150,000 | derived | PMID:32665974 | 2020 |
| 13 | `coi_celiac` | 1066 | $14,000 | assumption | **none** | none |

Note that `year=` above is the **publication** year. It is reproduced here only to show that
it is *not* the price year: for the seven anchors whose source states a price year, **`year=`
never equals it**.

## The registry route: confirmed live (this is what makes the audit load-bearing)

Checked in code before any verdict was written, because the route had two possible
mechanisms and only one of them makes registry provenance real:

- **`econ/engine.py:99-124`** defines `COI_KEY_TO_PARAM`, mapping each `coi_key` to
  `(cost param, qaly-loss param)`. All **13** `coi_*` params appear there, one-to-one with
  13 `coi_key`s — no anchor is orphaned and no `coi_key` is uncosted.
- **`econ/engine.py:324-326`**, `ConditionPool.coi_cost()`:
  `entry = COI_KEY_TO_PARAM.get(self.coi_key); return ep.value(entry[0]) if entry else 0.0`.
  The live cost of illness is read **from the registry**, not from the curated table row.
- **`econ/engine.py:1006-1010`** (the Markov/CEA path) resolves the same way and returns
  `{"available": False, "reason": "no costed anchor for condition ..."}` when the `coi_key`
  is unmapped.
- `GENE_ANCHORS[...]["outcome_value"]` is consumed by **`econ/dual_run.py:167-185`**
  `reconcile_rows(..., legacy_key="outcome_value")` — i.e. as the **legacy** comparator in
  the reconciliation table, not as the live cost.

**So the route is real:** curated row → `coi_key` → `COI_KEY_TO_PARAM` → `coi_*` registry
param → dollar figure. `GENE_ANCHORS[BRCA1]`'s `outcome_value` $150,000 equals
`coi_breast_ovarian` because it is the legacy twin of the live registry value.

**One correction to the premise, and it matters for the supply goal.** The route carries
whatever provenance the registry entry has — it does not manufacture any. `GENE_ANCHORS[BRCA1]`'s
own `src` is `"Manchanda et al. (2015) J Clin Oncol"` (`econ/gene_anchors.py:73`), which is
neither Mariotto nor the registry's citation. Routing through the registry therefore
*replaces* the table's stated source rather than agreeing with it, and the replacement is
only as good as the registry entry. An anchor that is `SOURCE-GENRE-MISMATCH` or `NO-SOURCE`
propagates that defect to every row beneath it just as efficiently as a verified one
propagates its price year.

Rows that route to each anchor (`coi_key` → curated rows) are given in the supply table
further down.

## Finding 1 — the PMID on `coi_breast_ovarian` is wrong, and so is the one on `coi_colorectal`

*(The brief located this at `econ/params.py:412`. That was correct when the brief was written;
after concurrent edits the two bad citations now sit at lines 428 and 438, and line 412 is
`coi_iron_overload`. Locate them by `grep -n 32229578 econ/params.py`, not by line number.)*

Verified independently of any prior in-repo document, via NCBI E-utilities and Europe PMC:

| PMID | what it actually is |
|---|---|
| **32229578** (the one in the file) | Layer JH, Christy M, Placek L, Unutmaz D, Guo Y, Davé UP. "LDB1 Enforces Stability on Direct and Indirect Oncoprotein Partners in Leukemia." *Mol Cell Biol* 2020;40(12), doi:10.1128/MCB.00652-19, PMC7261719. A molecular-biology paper on protein stability in leukemia. **Contains no costs of any kind.** |
| **32522832** (the correct one) | Mariotto AB, Enewold L, Zhao J, Zeruto CA, Yabroff KR. "Medical Care Costs Associated with Cancer Survivorship in the United States." *Cancer Epidemiol Biomarkers Prev* 2020;29(7):1304-1312, **doi:10.1158/1055-9965.EPI-19-1534** |

The **DOI** written on both entries (`10.1158/1055-9965.EPI-19-1534`) resolves to the
correct Mariotto paper; only the PMID is wrong. So `32229578 → 32522832` is the fix, and
**the same wrong PMID appears twice**: line 412 (`coi_breast_ovarian`, the one flagged) and
`coi_colorectal` as well, which was not previously flagged. Both need the fix.

Because the DOI is right and identifies the intended source unambiguously, this is a
citation-hygiene defect, not a missing source — it does not by itself invalidate either row.

## Verification table (the deliverable)

Price years are quoted **from the source itself**. Where the column says *(none stated)*,
none was found — the `year=` field in `params.py` is a **publication** year and is never
carried into this column. Rows marked *(withheld)* are rows where the cited paper contains
no cost of any kind; attaching a price year to those is the laundering this audit exists to
prevent.

| param key | value | tier | cited source (as verified) | source's stated price year (quoted) | perspective the source used | verdict |
|---|---|---|---|---|---|---|
| `coi_mace` | $85,000 | derived | Tsao CW et al. *Heart Disease and Stroke Statistics—2023 Update*. Circulation 2023;147(8):e93-e621. PMID 36695182 **resolves correctly** | *(none stated)* — the cost chapter gives a **data period**, not a price year: **"The average annual direct and indirect cost of CVD in the United States was an estimated $407.3 billion in 2018 to 2019."** No inflation or currency-year statement located; the PubMed abstract contains no dollar amount at all | **Mixed by construction.** The headline aggregate combines direct and indirect; direct alone is separately stated: **"The estimated direct costs of CVD in the United States increased from $103.5 billion in 1996 to 1997 to $251.4 billion in 2018 to 2019."** **No per-case or per-event MI/stroke cost appears anywhere in the chapter** | **YEAR-UNSTATED** |
| `coi_t2d` | $85,000 | derived | Parker ED, Lin J, Mahoney T, et al. *Economic Costs of Diabetes in the U.S. in 2022*. Diabetes Care 2024;47(1):26-43. PMID 37909353 **resolves correctly** | **"The inflation-adjusted direct medical costs of diabetes are estimated to rise 7% from 2017 and 35% from 2012 calculations (stated in 2022 dollars)."** → **2022 USD** | **Total burden, components separable**: "$412.9 billion, including $306.6 billion in direct medical costs and $106.3 billion in indirect costs" (indirect = disability, presenteeism, premature mortality). The registry's direct-medical reading is supported by the source's own per-capita figure: **"approximately $12,022 is attributable to diabetes"** | **VERIFIED** |
| `coi_alzheimer` | $200,000 | derived | Alzheimer's Association. *2023 Alzheimer's disease facts and figures*. Alzheimers Dement 2023. PMID 36918389 **resolves correctly** | *(none stated)* — figures carry a reference year only: **"Total payments in 2023 for health care, long-term care and hospice services for people age 65 and older with dementia are estimated to be $345 billion."** and **"Unpaid dementia caregiving was valued at $339.5 billion in 2022."** No currency-year or inflation statement. **No per-case lifetime cost appears in the abstract**, and the full report is not in PMC (PMCID: none), so the $200,000 could not be located in the accessible source text | **Payer-side aggregate, caregiving valued separately** — which is consistent with the note's claim to exclude it: "Average per-person Medicare payments for services to beneficiaries age 65 and older with AD or other dementias are almost three times as great as payments for beneficiaries without these conditions, and Medicaid payments are more than 22 times as great." | **YEAR-UNSTATED** |
| `coi_depression` | $55,000 | derived | Greenberg PE, Fournier AA, Sisitsky T, et al. *The Economic Burden of Adults with Major Depressive Disorder in the United States (2010 and 2018)*. Pharmacoeconomics 2021. PMID 33950419 **resolves correctly**; PMC8097130, open access | **"Costs were adjusted to $US, year 2020 values, using the medical care index of the Consumer Price Index."** → **2020 USD**. Note this is **neither** 2018 (the title's data year) **nor** 2021 (the `year=` field) | **Societal / total burden, explicitly**: "Direct costs, suicide-related costs, and workplace costs", where "Workplace costs incurred by individuals with MDD included attention to both absenteeism due to missed days of work and presenteeism due to reduced productivity while at work." A **direct-only per-case figure does exist**: "incremental direct cost per case of individuals with MDD … ranged from $3,393 to $12,288 annually in 2018" | **VERIFIED** |
| `coi_substance_use` | $60,000 | derived | Sacks JJ, Gonzales KR, Bouchery EE, Tomedi LE, Brewer RD. *2010 National and State Costs of Excessive Alcohol Consumption*. Am J Prev Med 2015. PMID 26477807 **resolves correctly** | **"the 26 cost components used to assess the cost of excessive drinking in 2006 were projected to 2010 based on incidence (e.g., change in number of alcohol-attributable deaths) and price (e.g., inflation rate in cost of medical care)."** with **"Excessive drinking cost the U.S. $249.0 billion in 2010, or about $2.05 per drink."** → **2010 USD** (the price basis is explicitly projected to 2010) | **Societal total, with a payer split**: 26 cost components spanning health care, lost productivity, criminal justice and motor-vehicle crashes; **"Government paid for $100.7 billion (40.4%) of these costs."** Health care is one component among many, and the paper reports an **attributable population** total, not a per-case cost of a substance-use disorder | **VERIFIED** |
| `coi_autoimmune` | $95,000 | derived | Birnbaum H, Pike C, Kaufman R, Marynchenko M, Kidolezi Y, Cifaldi M. *Societal cost of rheumatoid arthritis patients in the US*. Curr Med Res Opin 2010. PMID 19908947 **resolves correctly** | **"Societal costs of RA in the US are $19.3 billion and $39.2 billion (in 2005 dollars) without and with intangible costs, respectively."** → **2005 USD** (the oldest price year in the set — 20 years stale) | **Societal, explicitly and by name**: "total annual societal costs of RA (direct, indirect, and intangible)", allocated "33% of the total cost … to employers, 28% to patients, 20% to the government, and 19% to caregivers". Intangible costs were valued from "legal system jury awards". A healthcare-only component is separable: **"Annual excess health care costs of RA patients were $8.4 billion"** | **VERIFIED** |
| `coi_urologic` | $25,000 | derived | Litwin MS, Saigal CS (eds). *Urologic Diseases in America*, NIH Publication 12-7865 — cited as a **NIDDK landing-page URL**, with no PMID, DOI or ISBN | *(none stated)* — the cited page is a **landing page**: it contains no cost figures or dollar amounts and states no year of costs. It links chapters of **differing vintages** (original 2012 chapters; a "Healthcare Expenditures" chapter last updated 2025), so the citation does not even identify **which edition** the $25,000 came from | Not stated on the cited page. (The compendium itself is a legitimate healthcare-expenditure source **in genre**, so this is not a genre mismatch — it is an unresolvable citation) | **YEAR-UNSTATED** |
| `coi_iron_overload` | $40,000 | derived | Adams PC, Reboussin DM, Barton JC, et al. *Hemochromatosis and iron-overload screening in a racially diverse population*. N Engl J Med 2005. PMID 15858186 **resolves correctly** — and it is the **HEIRS screening/prevalence study** | *(withheld — the source contains no costs)* | **n/a — no economic analysis.** The abstract is entirely genotype prevalence, serum ferritin and transferrin saturation: "Of the 99,711 participants, 299 were homozygous for the C282Y mutation." Verified against the full abstract: **no dollars, no cost components, no perspective** | **SOURCE-GENRE-MISMATCH** |
| `coi_colorectal` | $120,000 | derived | Mariotto AB, Enewold L, Zhao J, Zeruto CA, Yabroff KR. *Medical Care Costs Associated with Cancer Survivorship in the United States*. Cancer Epidemiol Biomarkers Prev 2020;29(7):1304-1312. **The PMID in the file (32229578) is WRONG** → correct **PMID 32522832**; the DOI in the file is correct | **"Costs are reported in 2019 U.S. dollars."** → **2019 USD** | **Medicare fee-for-service payer, age ≥65**: "survivors aged ≥65 years diagnosed with cancer between 2000 and 2012 from the Surveillance, Epidemiology, and End Results (SEER)-Medicare database"; "Annualized average cancer-attributable costs for medical care (Medicare Parts A and B) and oral prescription drugs (Medicare Part D) were estimated by subtracting costs between patients with cancer and matched controls." Formal healthcare — but specifically Medicare FFS and 65+, **not** all-payer/all-ages | **VERIFIED** (price year and source), with a citation defect to fix |
| `coi_breast_ovarian` | $150,000 | derived | Same paper. **The same wrong PMID sits on `econ/params.py:412`** → **32522832** | **"Costs are reported in 2019 U.S. dollars."** → **2019 USD** | Same as above: SEER-Medicare, Medicare FFS payer, age ≥65 | **VERIFIED** (price year and source), with a citation defect to fix |
| `coi_pathogenic_generic` | $100,000 | derived | Miller DT, Lee K, Abul-Husn NS, et al. *ACMG SF v3.2 list for reporting of secondary findings in clinical exome and genome sequencing: **A policy statement of the American College of Medical Genetics and Genomics (ACMG)***. Genet Med 2023. PMID 37347242 **resolves correctly** — and it is a **gene list / policy statement** | *(withheld — gene list, contains no costs)* | **n/a — no economic analysis.** The abstract is ACMG policy boilerplate ("Clinicians are encouraged to document the reasons for the use of a particular procedure or test, whether or not it is in conformance with this statement…"); **no dollar amount appears** | **SOURCE-GENRE-MISMATCH** |
| `coi_parkinsons` | $150,000 | derived | Yang W, Hamilton JL, Kopil C, et al. *Current and projected future economic burden of Parkinson's disease in the U.S.* npj Parkinsons Dis 2020;6:15. PMID 32665974 **resolves correctly**; PMC7347582, open access | **"These projections represent the future economic burden in real 2017 dollars."** → **2017 USD**; cost tables are labeled "in 2017 $s", and the base estimate is itself a 2017 estimate: "We estimated a U.S. prevalence of approximately one million individuals with diagnosed Parkinson's disease in 2017 and a total economic burden of $51.9 billion." (underlying claims are 2015–2016 Optum/Medicare data inflated to 2017) | **Total burden, components separable — and the registry note takes only the medical one**: "The total burden of PD includes direct medical costs of $25.4 billion and $26.5 billion in indirect and non-medical costs." Per-patient direct medical is published: **"$25,558 vs. $24,439"** (per-PWP indirect/non-medical vs direct medical) | **VERIFIED** — the best-documented anchor in the set |
| `coi_celiac` | $14,000 | **assumption** | **none** — the entry carries no `source=` and no `citation=` at all (the `coi_celiac` entry) | *(left empty on purpose. Dated celiac costing studies exist, but quoting one here would attach real provenance to a figure it does not contain — see the candidate-replacement section instead)* | **n/a — no source.** The note declares the judgment openly: "No single costing study is being followed, so this is declared as judgment." | **NO-SOURCE** (correctly self-declared; the `assumption` tier is honest and the registry's own gate catches it) |

### Verdict summary — 13 of 13

| verdict | count | params |
|---|---|---|
| **`VERIFIED`** | **7** | `coi_t2d` (2022 USD), `coi_depression` (2020), `coi_substance_use` (2010), `coi_autoimmune` (2005), `coi_colorectal` (2019), `coi_breast_ovarian` (2019), `coi_parkinsons` (2017) |
| **`YEAR-UNSTATED`** | **3** | `coi_mace`, `coi_alzheimer`, `coi_urologic` |
| **`SOURCE-GENRE-MISMATCH`** | **2** | `coi_iron_overload` (screening/prevalence study), `coi_pathogenic_generic` (gene list) |
| **`NO-SOURCE`** | **1** | `coi_celiac` |

**Seven verified anchors carry six distinct price years — 2005, 2010, 2017, 2019 (×2), 2020,
2022 — and not one equals the `year=` field beside it.** The anchors are individually datable but
collectively **unrebased**, so a model that sums them reports a dollar total in no year at
all. The good news is that rebasing is now mechanical rather than blocked: every verified
row has a quotable base year to rebase *from*. Doing it is a prerequisite for calling any
derived row "validated in a declared 2026 USD frame".

---

## Supply table: what each anchor unblocks, and what it would take

Routing was read from `econ/engine.py:99-124` (`COI_KEY_TO_PARAM`),
`econ/gene_anchors.py` (`GENE_ANCHORS`), `econ/health_economics.py:2631-2690` (`_COI_ROUTES`),
`risk/carrier.py:942-1048` (`CARRIER_COI_KEY`) and `econ/value_of_information.py:660-820`.

**Scope of this table: curated-table figures and routing patterns, not the canonical 36 rows.**
The reconciliation against the 36 is the section immediately after, and it reaches a different
(narrower) conclusion. Read both.

| anchor | verdict | curated figures / routes it anchors | does verifying it validate those curated figures? |
|---|---|---|---|
| `coi_mace` | YEAR-UNSTATED | **The largest block by far.** `GENE_ANCHORS`: LDLR, APOB, PCSK9. `_COI_ROUTES`: `coronary-artery-disease`, `ischemic-stroke`, `hypertension polygenic`, `atrial-fibrillation`, `ldlr`, `pcsk9`, `apob`, `scn5a`, `kcnq1`, `kcnh2`, `myh7`, `mybpc3`, `extreme-tier lipid`, `extreme-tier cardiovascular`, `factor v leiden`, and `apoe` (deliberately, per the comment at `health_economics.py:2648-2652`) | **No.** No price year, no per-case figure in the source, and the aggregate the note divides is unspecified between $407.3bn (direct+indirect) and $251.4bn (direct only) — a **1.6× fork** that changes every figure above. (It is the binding constraint on the *curated* CV figures; it is **not** what blocks canonical rows F17–F22, which are refused for structurally-zero-increment reasons — see the next section) |
| `coi_breast_ovarian` | **VERIFIED (2019 USD)** | `GENE_ANCHORS`: BRCA1, BRCA2, PALB2. `_COI_ROUTES`: `brca1`, `brca2`, `breast-cancer` | **Yes, on price year and source** — once the PMID is fixed and the figure is rebased from 2019 USD. Caveat to declare: the source frame is Medicare FFS, age ≥65 |
| `coi_colorectal` | **VERIFIED (2019 USD)** | `GENE_ANCHORS`: MLH1, MSH2, MSH6, PMS2. `_COI_ROUTES`: `mlh1`, `msh2`, `msh6`, `pms2`, `lynch` | **Yes**, same terms and same caveat |
| `coi_t2d` | **VERIFIED (2022 USD)** | `_COI_ROUTES`: `type-2-diabetes`, `extreme-tier glucose` | **Yes.** The strongest row in the set: explicit price year *and* the note's $12k per-capita step is quotable from the source |
| `coi_parkinsons` | **VERIFIED (2017 USD)** | `CARRIER_COI_KEY`: Gaucher Type 1 and Type 2/3 Parkinson's-risk entries; VOI routing | **Yes**, and the note's arithmetic ($25.4bn direct, ~$25k/patient-year) is quotable from the source verbatim |
| `coi_autoimmune` | **VERIFIED (2005 USD)** | `CARRIER_COI_KEY`: "Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')"; VOI `autoimmun` | **Price year yes, perspective no.** The source is explicitly societal; use the separable "$8.4 billion" healthcare component. Also 2005 USD is 20 years stale |
| `coi_depression` | **VERIFIED (2020 USD)** | VOI routing: `depress`, `mood` | **Price year yes, perspective no.** Source is societal (workplace + suicide costs); the note does not restrict to direct medical, so as written the anchor inherits productivity costs |
| `coi_substance_use` | **VERIFIED (2010 USD)** | VOI routing (`coi`, `SubstanceUse`) | **Price year yes, unit no.** The source is a population-attributable societal total, not a per-case COI |
| `coi_alzheimer` | YEAR-UNSTATED | `_COI_ROUTES`: `alzheimer` | **No.** No price year and no per-case lifetime figure in the accessible source. Replacement below fixes both |
| `coi_urologic` | YEAR-UNSTATED | `_COI_ROUTES`: `prostate`, `kidney-stone`, `overactive-bladder` | **No.** The citation is a landing page spanning editions from 2012 to 2025; a reader cannot check the figure |
| `coi_iron_overload` | **GENRE MISMATCH** | `_COI_ROUTES`: `hemochromatosis`, `hfe c282y`; `CARRIER_COI_KEY`: "Hereditary Hemochromatosis (HH, type 1)" | **No.** The cited paper contains no costs at all |
| `coi_pathogenic_generic` | **GENRE MISMATCH** | `_COI_ROUTES`: `tp53`, `ret `, `rb1`, `chek2`, `cystic fibrosis`, `chronic-kidney-disease`, `atp7b`, `wilson`; `CARRIER_COI_KEY`: the CHEK2 multi-site entry. **The widest fallback in the model** | **No.** A gene list cannot source a dollar figure |
| `coi_celiac` | **NO-SOURCE** | `_COI_ROUTES`: `celiac`; `CARRIER_COI_KEY`: "Celiac Disease Susceptibility" | **No** — but it is honestly tiered `assumption`, so it is *declared*, not hidden. Replacement below would let it be promoted |

### The single most useful thing in this table

**`coi_mace` anchors more curated routes than any other anchor — at least 19, including every
monogenic hypercholesterolemia gene, every arrhythmia gene and the APOE finding — and it is
the one anchor whose source states no price year and publishes no per-case figure.** Among the
`coi_*` anchors it is the highest-value target for the curated tables by a wide margin. A
verified replacement with an explicit price year is named below.

Note carefully what the counts above are: `_COI_ROUTES` substring patterns, `GENE_ANCHORS`
genes and VOI keyword routes. **They are curated-table figures, not the canonical 36 economic
result rows.** Those are a different object, and the next section reconciles against it —
with a result that contradicts the premise this audit was commissioned under.

---

## Reconciliation against the canonical 36 rows — the premise does not hold

Read from the project's own closure audit, `docs/evidence/ECONOMIC-36-PATHWAY-CLOSURE.json`
(36 rows, `finding_id` F01–F36) and `ECONOMICS-BACKLOG-36.json`.

The brief for this audit stated: *"every `coi_*` anchor you can verify with a stated price year
validates every curated row that derives from it. That is the route to 36/36."* Checked against
the canonical row set, **that is not the case**, and the reason is structural rather than
evidentiary.

### Only 10 of the 36 rows can reach a `coi_*` anchor at all

`rows_by_mechanism` from the backlog: **pharmacogenomic 16, monogenic 10, (unset) 5,
individual_health 3, replacement_testing 1, reproductive 1.**

Only the **10 monogenic rows** route through `COI_KEY_TO_PARAM`:

| rows | finding | anchor |
|---|---|---|
| **F17–F22** (6) | LDLR / APOB / PCSK9 familial hypercholesterolemia | `coi_mace` |
| **F23–F26** (4) | BRCA1 / BRCA2 pathogenic variant | `coi_breast_ovarian` |

**The other 26 rows never touch a `coi_*` parameter.** So the registry route caps at
**10 of 36** — verifying all thirteen anchors perfectly leaves 26 rows exactly where they are.
This is the ceiling the advisor's `health_economics.py:2628-2630` comment implies
(*"Findings with no anchor keep the curated figure and are counted separately"*), made
numeric.

### Six of my seven VERIFIED anchors anchor zero canonical rows

The canonical 36 contains **no** Lynch/colorectal, type-2-diabetes, dementia, Parkinson's,
rheumatoid-arthritis, depression, alcohol, celiac, hemochromatosis or urologic row. So of the
seven anchors verified above, exactly **one — `coi_breast_ovarian` — anchors any canonical row
(4 of them)**. `coi_colorectal`, `coi_t2d`, `coi_depression`, `coi_substance_use`,
`coi_autoimmune` and `coi_parkinsons` validate **zero** rows of the 36. Their verification is
real work with real value for the curated tables and for the registry's sourced-share gate,
but it does not move the 36-row count.

### And the 10 that do route are blocked upstream of cost

Verifying an anchor cannot fix a row whose defect is not the anchor:

- **F17–F22 (6 rows), `refusal_reason` verbatim:** *"STRUCTURALLY ZERO INCREMENT, not a missing
  model. A concentration at or above the threshold begins high-intensity therapy WITHOUT
  calculating risk, so the variant crosses no threshold the phenotype has not already
  crossed."* No cost-of-illness figure, at any price year, makes a structurally zero increment
  numeric. **Fixing `coi_mace` does not unblock these six.**
- **F23–F26 (4 rows):** `terminal_class: VALIDATED_SCENARIO`, `blockers: []`,
  `next_actions: ["NONE_TERMINAL"]`, and all four of `delta_ly/delta_qaly/delta_cost/nmb_estimable`
  are `false`. Terminal as scenarios, not pending a price year.
- **F30–F32 (ASCVD primary prevention):** *"The risk equation's predictor list is CLOSED and
  contains no genetic term, so reclassification cannot occur arithmetically."*
- The closure audit's own `blocker_frequency` is **`{"TRANSPORTABILITY": 10, "UNCERTAINTY": 10}`**.
  **Price year is not a recorded blocker for any of the 36.**

### Where the price-year question *does* bear on the 36

The 8 rows that are currently numeric (`by_terminal_class: {"VALIDATED_CONDITIONAL": 8}`) are
**F01–F04 and F07–F10 — all pharmacogenomic**. They are priced off **hardcoded literals in
`econ/pgx_pathways.py`**:

```
act_cost=250.0, p_event_given_exposure=0.20,
relative_risk_reduction=0.50, event_cost=30_000.0,
```

with `event_cost` values of 30_000, 20_000, 25_000, 25_000, 25_000. These sit **outside
`econ/params.py` entirely** — no `Param` record, no tier, no `citation=`, no price year, and
therefore outside the registry's validation gate and outside this audit's scope. They carry a
`source=` string (Kazi 2014, Schackman 2008, Deenen 2016) but nothing that resolves a dollar
year.

**So the honest priority for the 36-row goal inverts the brief:** the `coi_*` anchors govern
the curated tables and 10 monogenic rows that are blocked for non-economic reasons, while the
only 8 numeric rows are priced by un-registered literals. If the objective is defensible
numeric output across the 36, the next audit should be `econ/pgx_pathways.py`, not another pass
over `econ/params.py`.

*(Adjacent observation, unverified and outside this audit's scope: `pgx_pathways.py:165` cites
"Kazi et al. (2014) Ann Intern Med" while `docs/evidence/PRICE-YEAR-RESOLUTION.md` records an
already-caught "Kazi 2017 JAMA Cardiol" mis-citation elsewhere in the repo. Whether these are
two different papers or the same mis-citation recurring is worth one check, but it is a PGx
figure, not a `coi_*` figure, and I did not resolve it.)*

---

## Best available replacements (each with a verified, quoted price year)

Named because a noted mismatch validates nothing while a sourced replacement validates rows.
**Every price year below is quoted from the source's own abstract**, verified in this session.
Values are *candidates for re-derivation through the registry*, not figures to paste onto the
existing numbers.

### 1. `coi_mace` — highest priority

> Tajeu GS, Ruiz-Negrón N, Moran AE, Zhang Z, Kolm P, Weintraub WS, Bress AP, Bellows BK.
> *Cost of Cardiovascular Disease Event and Cardiovascular Disease Treatment-Related
> Complication Hospitalizations in the United States.* Circ Cardiovasc Qual Outcomes
> 2024;17(3):e009999. **PMID 38328916, doi:10.1161/CIRCOUTCOMES.123.009999.**
>
> Price year, quoted: **"All costs are reported in 2021 US dollars."**
> Perspective/basis, quoted: **"Nationally representative costs were derived using publicly
> available inpatient hospital discharge data from the 2012-2018 National Inpatient Sample."**
> Charges converted via charge-to-cost ratios plus a published professional-fee ratio.

This source was **built for exactly this use**: "We aimed to develop standardized, nationally
representative CVD events … hospitalization costs for use in cost-effectiveness analyses."
It gives per-event means by age, sex and survival status. Two caveats to declare: it costs the
**index hospitalization**, not acute-plus-first-year, so a first-year follow-on component is
still needed; and the per-event MI and stroke means live in the paper's tables, not the
abstract, so they must be read from the tables rather than inferred.

### 2. `coi_alzheimer` — replaces both the missing price year and the missing per-case figure

> Jutkowitz E, Kane RL, Gaugler JE, MacLehose RF, Dowd B, Kuntz KM. *Societal and Family
> Lifetime Cost of Dementia: Implications for Policy.* J Am Geriatr Soc 2017;65(10):2169-2175.
> **PMID 28815557, PMC5657516, doi:10.1111/jgs.15043.**
>
> Price year and figure, quoted: **"From time of diagnosis (mean age 83), discounted total
> lifetime cost of care for a person with dementia was $321,780 (2015 dollars)."**
> Payer decomposition, quoted: **"Families incurred 70% of the total cost burden ($225,140),
> Medicaid accounted for 14% ($44,090), and Medicare accounted for 16% ($52,540)."**

This is strictly better than the current citation for three reasons: it is **per-case**, it is
**lifetime**, and it is **decomposed by who pays** — so a healthcare-sector reference case and
a societal one can both be built from one dated source. Note that the public-payer share
(Medicare $52,540 + Medicaid $44,090 — **that addition is arithmetic performed here, not a
figure the paper states**) is far below the registry's current $200,000, while the societal
lifetime total is above it. The current $200,000 sits between the two with no stated
derivation, which is precisely the gap this replacement closes.

### 3. `coi_iron_overload` — genre-correct replacement

> Elsaid MI, John T, Li Y, Koduru S, Ali SZ, Catalano C, Narayanan N, Rustgi VK. *Health Care
> Utilization and Economic Burdens of Hemochromatosis in the United States: A Population-Based
> Claims Study.* J Manag Care Spec Pharm 2019;25(12):1377-1386.
> **PMID 31778618, doi:10.18553/jmcp.2019.25.12.1377.**
>
> Figures, quoted: **"an increase in the per-patient total health care costs ($20,023 vs.
> $16,905; P < 0.0001)"** and **"hemochromatosis cases incurred $2,732 more in total unadjusted
> costs compared with controls."**
> Basis, quoted: **"Truven Health MarketScan Commercial Claims database from 2010 to 2015."**
>
> **Price year: NOT stated in the abstract.** Claims span 2010–2015; no currency-year or
> inflation sentence appears.

This is a real cost study of the right disease with the right unit (per patient, commercial
payer), so it cures the genre mismatch. It does **not** yet cure the price year — that must be
read from the full text before the figure is used, and if the full text states none, the
replacement is `YEAR-UNSTATED` rather than `VERIFIED`. Said plainly so nobody promotes it on
the strength of having a PMID.

### 4. `coi_celiac` — would let a declared assumption become a sourced anchor

> Mearns ES, Taylor A, Boulanger T, Craig KJ, Gerber M, Leffler DA, Drahos J, Sanders DS,
> Lebwohl B. *Systematic Literature Review of the Economic Burden of Celiac Disease.*
> PharmacoEconomics 2019;37(1):45-61. **PMID 30221333, doi:10.1007/s40273-018-0707-5.**
>
> Figure and price year, quoted: **"Direct annual excess costs to a US payer per diagnosed CD
> patient totaled $US6000 (2013 value) more than for a person without CD, chiefly due to
> outpatient care."**
> Perspective: **US payer**, explicitly.

Two honest caveats. First, this is the excess cost of a **diagnosed** patient, whereas the
registry note prices the **undiagnosed or poorly-managed** state — related but not the same
quantity. Second, it implies a materially larger figure than the current assumption
($6,000/yr payer-side against a $14,000 ten-year total), so adopting it would **raise** the
anchor, not lower it; the present $14,000 is conservative relative to the literature. It is
also payer-perspective, so it excludes the gluten-free food premium the note currently folds
in — adopting it would resolve the mixed-perspective defect at the same time.

### 5. `coi_pathogenic_generic` — the fix is structural, not a new citation

*(Minor correction to the brief that prompted this audit: the `intervention_cost_monogenic`
precedent is **not** "twelve lines earlier" — it sits at line 837, roughly 420 lines **after**
`coi_pathogenic_generic` at 415, in the interventions block rather than the cost-of-illness
block. The two are the same defect in different sections, not neighbors.)*

The precedent is already in the file at the **`intervention_cost_monogenic`** entry,
where `intervention_cost_monogenic` was retiered for this exact defect with the reasoning
spelled out: *"The citation is ACMG SF v3.2, which is a GENE LIST. It establishes which genes
are in scope for reporting and contains no costs at all, so it cannot source a dollar value."*
Apply the identical treatment:

1. **Retier** `derived` → `assumption`.
2. **Move** `citation="PMID:37347242 …"` into **`scope_citation=`**.
3. **Add** a `scope_note` saying the ACMG SF v3.2 list establishes *which findings* the cost
   applies to and contains no costs.

One extra observation that the `intervention_cost_monogenic` case did not have: this note's own
derivation is **"set near the middle of the costed ACMG-gene conditions above"** — i.e. the
$100,000 is derived from **sibling registry parameters**, not from any paper. So it inherits
the price years of `coi_breast_ovarian` (2019), `coi_colorectal` (2019) and the rest —
**plural and unreconciled**. Even after retiering, it cannot carry a single price year until
its siblings are rebased to one. That makes it the *last* anchor to fix, not the first.

### 6. `coi_urologic` — citation repair, not replacement

*Urologic Diseases in America* is a legitimate healthcare-expenditure compendium; the defect is
that the citation points at a **landing page** spanning chapters from 2012 to 2025. The repair
is to cite the **specific chapter and edition** actually used (the "Healthcare Expenditures"
chapter, or the "Urinary Stone Disease" chapter for the `kidney-stone` route) and quote that
chapter's own expenditure year. No new source is needed; a resolvable one is.

---

## The perspective split, verified against the sources (not against the notes)

The methods audit read all 13 **notes** and found 10 unambiguously formal-healthcare, with
`coi_mace` and `coi_depression` indeterminate and `coi_celiac` explicitly mixed. Checked
against what the **sources** actually did, that split does not survive — because the two are
different objects. The notes describe an *extraction intent*; the column here describes the
*study's own frame*.

| the methods audit's classification | what the source actually is |
|---|---|
| 10 × "unambiguously formal healthcare" | **Only 2 of the 13 cited sources are payer-perspective per-case cost studies**: Mariotto 2020 for `coi_colorectal` and `coi_breast_ovarian` (SEER-Medicare, Parts A/B/D, age ≥65). One more (`coi_alzheimer`, AA Facts & Figures) is a **payer-side aggregate** that does separate unpaid caregiving, so the note's exclusion claim is supported in kind — but it publishes no per-case figure. |
| `coi_t2d`, `coi_parkinsons`, `coi_substance_use`, `coi_autoimmune` counted as formal healthcare | All four cite **total-burden studies** that report direct-medical and indirect/productivity components side by side. Three of the four notes *name* the direct-medical component and the sources *do* publish it separately (`$306.6bn`; `$25.4bn`; `$8.4bn`), so the extraction is defensible — but the perspective belongs to the **note**, not the source. `coi_autoimmune`'s source is titled *"Societal cost…"* and values intangibles from **jury awards**. |
| `coi_depression` "indeterminate" | **Sharper than indeterminate.** The source is unambiguously societal — "Direct costs, suicide-related costs, and workplace costs" including presenteeism — and the note does *not* restrict to direct medical. An indeterminate note over a societal source defaults to **societal**. The fix is available in the same paper: "incremental direct cost per case … $3,393 to $12,288 annually in 2018". |
| `coi_mace` "indeterminate — does not say which aggregate" | **Correct, and the ambiguity is quantified**: $407.3bn (direct + indirect) versus $251.4bn (direct only), both "in 2018 to 2019". A **1.6× fork** on the anchor that carries the most rows. |
| `coi_celiac` "explicitly mixed" | **Correct.** And since the entry has no source at all, the mixing is pure judgment rather than an extraction error. |
| (not flagged) `coi_iron_overload`, `coi_pathogenic_generic` | **Cannot be classified at all.** Both cited papers contain no economics, so there is no perspective to assign. Counting them among the 10 formal-healthcare params classified a *note about a paper that has no costs*. |

**Net:** the honest statement is not "10 of 13 are formal healthcare." It is **"10 of 13 notes
assert a healthcare-only extraction, from sources that are mostly total-burden studies, two of
which contain no costs at all."** The intent is consistent and mostly defensible; the
*declarable perspective* is not yet earned, and for `coi_mace` the unresolved choice moves the
number by 62%.

---

## What this audit does and does not license

**Does:** seven anchors now have a quoted price year from their own source, and the routing
that carries them to curated rows is confirmed live in code. For those seven, rebasing to a
single declared year is mechanical.

**Does not:** a verified price year is **not** a validated row. Three things still stand
between these anchors and "36/36 defensible":

1. **Rebasing.** Seven anchors, seven different base years (2005–2022), none declared. Any
   sum across them is currently in no price year at all.
2. **The derivation step.** Most notes state the *kind* of derivation ("carried over a typical
   post-diagnosis horizon, discounted") without the **arithmetic**. `coi_t2d` at $85,000 from
   $12,022/yr implies roughly an eight-year discounted horizon; the note does not say eight.
   A price year does not validate an unstated horizon.
3. **Two anchors that cannot be rebased at all** (`coi_iron_overload`,
   `coi_pathogenic_generic`) and one with no source (`coi_celiac`). These three cannot be
   validated by rebasing — they need the replacements named above, or honest `assumption`
   tiering and exclusion from the reference case.

4. **The route's ceiling.** Only 10 of the canonical 36 rows reach a `coi_*` anchor, and all
   10 are terminal for structural or transportability reasons that no price year touches.
   Anchor verification is necessary for the curated tables and for the registry's sourced-share
   gate; it is **not** sufficient for, or even on the critical path to, 36/36.

A row whose anchor is verified, rebased and whose derivation arithmetic is stated is
defensible. A row whose anchor merely carries a PMID is not, and the two genre mismatches found
here are the proof: both carry real, correctly-resolving PMIDs, and one of them
(`coi_iron_overload`) would pass any audit that asks only whether a citation resolves.
