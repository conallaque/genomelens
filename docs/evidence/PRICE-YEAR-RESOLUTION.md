# Price-year resolution for the thirteen curated monetary entries

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-16. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

> **2026-11-06, decision D-039.** `Param` now has the separate, documented `price_year` field this document asked for below
> (with `price_year_basis` quoting the source), and the registry's dollar parameters are restated from it where they are
> used. It is set only where the source states a price year; see `docs/evidence/COI-ANCHOR-VERIFICATION.md`.

**Status: COMPLETE.** All thirteen entries resolved. No price year was entered
without a quoted sentence, and none was guessed.

**Date:** 2026-09-16

## Why this document exists

All thirteen curated monetary entries — ten in `econ/gene_anchors.py`
(`GENE_ANCHORS`) and three in `econ/health_economics.py`
(`HLA_ECONOMICS`) — fail one gate in `econ/economic_attribution.py`:

```
PRICE_YEAR_NOT_DECLARED: a monetary figure (ESTIMATED_COST) must declare its
price year; this engine adds 2026 retail prices to cost-of-illness anchors
dated 2005-2024
```

`econ/producer_attribution.py::probe_curated_gaps` states why the engine
refuses to infer one:

> the curated tables carry no price year, and a publication year is not one: a
> 2015 paper may report 2012 dollars

## THE HEADLINE FINDING: price year is not the binding constraint

The gate asks a narrow question — *what cost year is this figure in?* Resolving
the citations answers a prior and more damaging one: **for all thirteen entries,
the cited source does not contain the monetary figure.** A number that was never
extracted from a source has no price year to declare, and no index can rebase
it.

`PRICE_YEAR_NOT_DECLARED` implies a clerical fix: read the Methods, enter the
year, pass the gate. The actual finding is `NO-SOURCE` on all thirteen, which is
a **stronger** refusal and is **not closable by declaration**.

> **Operational consequence.** Do not close this gate by adding a `price_year`
> field to `CuratedEntryFacts` rows. Doing so would let all thirteen entries
> through a gate that is currently, correctly, stopping them — and it would
> convert thirteen visibly-unattributed figures into thirteen
> apparently-attributed ones. That is a net loss of information.

The table's own field documentation already says as much. `econ/gene_anchors.py`
describes the monetary fields as:

> ``cost`` / ``outcome_value`` / ``clinical_benefit`` / ``src``
>     Curated display economics for the report: what acting costs, the
>     **order-of-magnitude** value of the averted outcome, the plain-language
>     action, and the citation.

"Order-of-magnitude value" is not an extraction. And the provenance note above
`GENE_ANCHORS` describes these fields as inherited wholesale from another table
rather than read off papers:

> `cost`, `outcome_value`, `clinical_benefit` and `src` are carried over from
> the ACMG table, which is the one that held curated display economics.

### The structural tell: shared costs, laddered outcomes

Across the thirteen, `cost` takes exactly four distinct values ($2,000 / $1,500
/ $500 / $3,000 in `GENE_ANCHORS`; a flat $150 for all three HLA alleles) while
`outcome_value` descends in a tidy severity ladder. Three examples:

- `cost: 2_000` is identical for BRCA1, BRCA2 **and PALB2** — three rows citing
  **two different papers**, one of which (Antoniou 2014) contains no economics
  at all. One value cannot have been extracted from both.
- MLH1/MSH2/MSH6/PMS2 share one citation pair and yield **four different**
  `outcome_value`s: 100,000 / 100,000 / 80,000 / 60,000. Four values from one
  source is not extraction.
- All three HLA rows carry `cost: 150` while citing a New Zealand, a UK and a
  Taiwanese analysis respectively — three countries, three currencies, one
  number.

### Five mis-citations found along the way

This audit was not hunting citation errors, but the price-year question forces
you to actually resolve each citation, and five do not resolve as written. They
are the same class of defect as the Kazi 2017 mis-citation the repo already
caught and recorded in `gene_anchors.py`.

| # | citation as written | what it actually is |
|---|---|---|
| 1 | "Manchanda et al. (2015) **J Clin Oncol**" (BRCA1, BRCA2) | **Wrong journal.** *J Natl Cancer Inst* 2015;107(1):dju380, PMID 25435542 |
| 2 | "Stamp et al. (2016) **Intern Med J** — HLA-B*58:01 CEA" (HLA-B\*58:01) | **No such paper located** in four searches (three by allele string, one asterisk-free by author + drug + "cost-effectiveness"): no 2016 *Internal Medicine Journal* HLA-B\*58:01 CEA by Stamp, and no New Zealand HLA-B\*58:01 CEA by any author |
| 3 | "Chen et al. (2011) **Pharmacogenomics** — HLA-B*15:02 screening **CEA**" (HLA-B\*15:02) | **Wrong genre** (established): Chen P et al., *N Engl J Med* 2011;364(12):1126-1133 is a prospective clinical screening study, **not** an economic evaluation. **Journal: no *Pharmacogenomics* 2011 HLA-B\*15:02 CEA located** in three searches — a nonexistence claim, weaker than the genre finding |
| 4 | "Kazi 2017 JAMA Cardiol" | Already caught and documented in the code. Listed to show the pattern is recurrent |
| 5 | `econ/params.py:412` `citation="PMID:32229578 ..."` for `coi_breast_ovarian` | **Wrong PMID.** The DOI on the same line is correct; PMID 32229578 is an unrelated leukemia paper. Mariotto 2020 is **PMID 32522832** |

Mis-citation #5 is in the parameter registry rather than the curated tables, but
it is load-bearing here — see *The path that does close the gate* below.

### The laundering trap this document deliberately avoids

For a `NO-SOURCE` row the *cited paper* may well state a cost year. Ladabaum
2011 states one very clearly. **The "source's stated price year" column is left
empty anyway**, and those quotes are filed separately under *Recoverable dated
substitutes*.

Attaching a real cost year to a number the paper does not contain is exactly how
an invented figure acquires the appearance of attribution and passes the gate.
The column describes the **figure's** provenance, not the **citation's**
bibliography. This is the same distinction `econ/params.py` already draws
between `citation` and `scope_citation`:

> SEPARATE FROM `citation` ON PURPOSE. An audit that asks only "does this entry
> carry a PMID?" counts a gene list as sourcing a dollar value, which is how a
> source-genre mismatch survives an audit that appears to pass.

Mis-citation #3 is precisely a source-genre mismatch, caught here.

## The rule this document follows

**No price year is entered without the sentence that states it.** A prior audit
of this repo found 65% of its economic parameters invented; an unresolved row is
the correct output and a plausible fabrication is the failure mode.

| verdict | meaning |
|---|---|
| `RESOLVED` | the source is identified, contains the figure, AND states its price year in quotable text |
| `SOURCE-FOUND-YEAR-UNSTATED` | the right source is identified and contains the figure; it states no cost year where I looked |
| `NO-SOURCE` | the cited work does not contain the monetary figure, so it has no price year to lend. Not a clerical gap |
| `SUPERSEDED` | the source states a year and contains a figure, but that figure has since been invalidated (e.g. an input price that has moved) |

**Where I looked is recorded**, a convention this repo sets at
`docs/evidence/OPPORTUNITY-STRUCTURAL-AND-SCREENING.md:27`. Sources read as
**full text** (open access via PMC): Ladabaum 2011 (PMC3793257), Manchanda 2015
(PMC4301704). Sources read as **abstract/indexed record only** (paywalled, full
text not obtained): Plumpton 2015, Kazi 2016, Mariotto 2020, Antoniou 2014,
ten Broeke 2018, Dominguez-Valentin 2020, Nherera 2010. For those, "no cost year
stated" means *not stated in the abstract*, and the Methods may still carry one.

## Already established elsewhere — not redone here

- **Kerr 2017** (PMID 28387827): costs in **2014-15 GBP**, verified from full
  text. Supplies a cascade *yield* (a count), not a monetary figure, so price
  year is **not applicable** to its use here.
- **Rogowski 2009** (PMID 19182214): German payer CEA, price year
  **UNVERIFIED** — flagged, not guessed.
- LDLR/APOB/PCSK9 **penetrances** are UNSOURCED, with
  `PENETRANCE_SOURCING_LEADS` naming PMID 34788414 as NOT YET READ. Out of
  scope here.

---

## Resolution table

`current figure` gives both monetary fields the gate blocks; the engine stores
both as **USD** (`unit="USD"` in `attribute_curated_entry`). A **source
currency** column is included because a price year without a currency is half a
declaration, and the thirteen split three ways: **five cite GBP analyses**
(BRCA1, BRCA2, LDLR, APOB, HLA-A\*31:01), **five cite a USD analysis**
(MLH1, MSH2, MSH6, PMS2 via Ladabaum; PCSK9 via Kazi), and **three cite no
economics at all or a source that cannot be identified** (PALB2,
HLA-B\*15:02, HLA-B\*58:01).

| entry | current figure | cited source in code | source currency | source's stated price year | quoted evidence for that year | verdict |
|---|---|---|---|---|---|---|
| GENE_ANCHORS[BRCA1] | cost $2,000; outcome_value $150,000 | "Manchanda et al. (2015) J Clin Oncol" — **mis-cited**; actually *J Natl Cancer Inst* 107(1):dju380, PMID 25435542 | **GBP**, UK/NHS | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[BRCA2] | cost $2,000; outcome_value $140,000 | as BRCA1 (same mis-citation) | **GBP**, UK/NHS | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[PALB2] | cost $2,000; outcome_value $120,000 | Antoniou et al. (2014) NEJM 371(6):497-506, PMID 25099575 | **n/a — contains no economics** | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[MLH1] | cost $1,500; outcome_value $100,000 | Dominguez-Valentin 2020 Genet Med (penetrance); **Ladabaum 2011 Ann Intern Med, PMID 21768580 (surveillance costs)** | USD (Ladabaum) | *(withheld — figure not in source; Ladabaum's own year is quoted below)* | — | **NO-SOURCE** |
| GENE_ANCHORS[MSH2] | cost $1,500; outcome_value $100,000 | as MLH1 | USD (Ladabaum) | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[MSH6] | cost $1,500; outcome_value $80,000 | as MLH1 | USD (Ladabaum) | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[PMS2] | cost $1,500; outcome_value $60,000 | ten Broeke 2018 JCO (penetrance); **Ladabaum 2011 (surveillance costs)** | USD (Ladabaum) | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[LDLR] | cost $500; outcome_value $200,000 | Nherera et al. (2010) Curr Med Res Opin, PMID 20014994 — self-labeled "Pathway evidence" | **GBP** (per code note) | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[APOB] | cost $500; outcome_value $180,000 | as LDLR | **GBP** (per code note) | *(withheld — figure not in source)* | — | **NO-SOURCE** |
| GENE_ANCHORS[PCSK9] | cost $3,000; outcome_value $200,000 | Kazi et al. (2016) JAMA, PMID 27533159 | USD | *(withheld for the stored figures)* | Abstract states **no** analysis-wide cost year; Methods date one input: "The model incorporated 2015 annual PCSK9 inhibitor costs of $14,350" | **NO-SOURCE** for the stored figures; cited pathway ICER **SUPERSEDED** |
| HLA_ECONOMICS[HLA-B*58:01] | cost $150; outcome_value $45,000 | "Stamp et al. (2016) Intern Med J — HLA-B*58:01 CEA" — **no such paper located** | unknown | *(withheld — source unidentifiable)* | — | **NO-SOURCE** |
| HLA_ECONOMICS[HLA-A*31:01] | cost $150; outcome_value $35,000 | Plumpton et al. (2015) Epilepsia 56(4):556-563, PMID 26046144 — **citation resolves correctly** | **GBP**, UK | *(withheld — figure not in source)* | Abstract reports "£12,808 per QALY gained" and states **no** cost year; full text paywalled, Methods not read | **NO-SOURCE** |
| HLA_ECONOMICS[HLA-B*15:02] | cost $150; outcome_value $60,000 | "Chen et al. (2011) Pharmacogenomics — HLA-B*15:02 screening CEA" — **mis-cited**; actually *N Engl J Med* 364(12):1126-1133, and **not a CEA** | **n/a — contains no economics** | *(withheld — figure not in source)* | — | **NO-SOURCE** |

**Thirteen of thirteen: `NO-SOURCE`.** Zero `RESOLVED`. One additional
`SUPERSEDED` finding attaches to PCSK9's cited pathway ICER (not to its stored
figures).

---

## Recoverable dated substitutes

Quotable, dated figures found while resolving the citations. Filed **separately
from the table on purpose**: these are candidate replacements to be re-derived
into the engine through the parameter registry, **not** price years to be pinned
onto the existing figures.

| quantity | value | price year, quoted verbatim | source |
|---|---|---|---|
| Colonoscopy, base case (range $516–$774) | **$645** | "All costs are in 2010 U.S. dollars." (Appendix Table 2) and "Our principal model outputs were life expectancy and costs in 2010 U.S. dollars, discounted by 3% annually." (Methods) | Ladabaum 2011, PMID 21768580, PMC3793257. Third-party payer, 3% discount |
| Medical care cost of cancer survivorship (the basis of `coi_breast_ovarian` / `coi_colorectal`) | see paper | **"Costs are reported in 2019 U.S. dollars."** | Mariotto 2020, *Cancer Epidemiol Biomarkers Prev* 29(7):1304-1312, **PMID 32522832** (the PMID in `params.py:412` is wrong; the DOI there is right) |
| Population BRCA screening costs, UK | see paper | "All costs are reported at 2010 prices and where required have been converted using the Hospital and Community Health Service Index." (Methods > Costs) | Manchanda 2015, PMID 25435542, PMC4301704. **GBP, NHS** — needs conversion as well as rebasing |
| HLA-A\*31:01 screening ICER, UK | £12,808/QALY | **no cost year in the abstract**; Methods not read (paywalled) | Plumpton 2015, PMID 26046144 |

### The size of the gap for the MMR rows

Ladabaum 2011 is cited for "surveillance costs" and is the **only**
`GENE_ANCHORS` citation that is genuinely a US CEA reporting USD with an
explicitly stated cost year. Its colonoscopy cost is **$645 in 2010 USD**. The
engine stores **$1,500** — a 2.3× gap that no price-year adjustment spans
(2010→2026 medical inflation is nowhere near 130%). And Ladabaum reports its
outputs as ICERs per life-year gained ($36,200/LYG), not as a per-case cost of
illness, so it cannot be the origin of the $100,000/$80,000/$60,000
`outcome_value` ladder either.

---

## The path that does close the gate: route through the registry, not the tables

This is the most useful structural finding in the audit.

`GENE_ANCHORS[BRCA1]`'s `outcome_value` of **$150,000** is *exactly* the
registry's `coi_breast_ovarian` anchor at `econ/params.py:405`
(`150_000.0`, sourced to Mariotto). BRCA2 ($140,000) and PALB2 ($120,000) then
step down from it. So the curated ladder was anchored on a registry value and
hand-stepped — not extracted from Manchanda.

The registry anchor, unlike the curated table, has a **real dated source**:
Mariotto 2020 states *"Costs are reported in 2019 U.S. dollars."* That is a
quotable, declarable price year.

Two implications:

1. **The gate should be closed by making the curated tables stop carrying
   independent money.** `gene_anchors.py` already does exactly this for the QALY
   decrement, and says why:

   > There is deliberately no ``qaly_gain`` here. The QALY decrement comes from
   > the registry through ``coi_key``. A per-gene QALY literal is what allowed
   > the two tables to drift apart in the first place.

   `cost` and `outcome_value` are the same defect the same docstring diagnoses,
   one field over. `outcome_value` is a cost-of-illness quantity and `coi_key`
   already selects a registry-backed cost of illness. The fix is structural
   (delete the literals, read the registry), not declarative (add a
   `price_year`).

2. **But `Param.year` cannot discharge the gate as it stands.**
   `econ/params.py:115` declares a bare `year: int | None = None` with **no
   stated semantics** — unlike `citation` and `scope_citation`, which carry
   explicit contracts. For `coi_breast_ovarian`, `year=2020` is Mariotto's
   **publication** year; the paper's **price** year is 2019. By this repo's own
   rule — *"a publication year is not a price year"* — reading `year` off the
   registry to close `PRICE_YEAR_NOT_DECLARED` would reintroduce the exact
   inference the gate exists to refuse, and would be wrong by one year in this
   very case. `Param` needs a separate, documented `price_year` field before the
   registry route is safe.

---

## Deflator recommendation

**Use the CMS/BEA Personal Health Care (PHC) price index. Not the CPI
medical-care component, and not all-items CPI.**

The authoritative review is Dunn A, Grosse SD, Zuvekas SH, *Adjusting Health
Expenditures for Inflation: A Review of Measures for Health Services Research in
the United States*, **Health Serv Res** 2018;53(1):175-196 (PMID 27873305,
PMC5785315). Its recommendations, quoted:

> "The Personal Health Care (PHC) index or the PCE health-by-function index is
> generally preferred to adjust total medical expenditures for inflation."

> "The CPI medical care index is preferred for the adjustment of consumer
> out-of-pocket expenditures for inflation."

> "The gross domestic product implicit price deflator or the overall Personal
> Consumption Expenditures (PCE) index is preferable to the Consumer Price Index
> (CPI-U) to adjust for general inflation, in most cases."

### Why PHC is the right one *for this engine specifically*

1. **It matches the declared perspective.** Every curated entry declares
   `Perspective.HEALTHCARE_SECTOR` in `econ/producer_attribution.py`, and the
   quantities are total medical expenditures across all payers (a cost of
   illness, a surveillance program cost). CPI-M is a *consumer out-of-pocket*
   index built on a fixed urban-consumer basket; it excludes most of the
   payer-side transactions that constitute these figures. Deflating a
   healthcare-sector quantity with a consumer index is a perspective mismatch of
   the same kind the engine already refuses elsewhere.
2. **The direction of the error is not neutral.** CPI-M has historically grown
   faster than the PHC index. Using CPI-M would therefore systematically
   **inflate** rebased costs, which **overstates cost offsets** and pushes the
   headline benefit number up. That is the exact direction this repo's audit
   culture guards against, so the wrong index here is not merely imprecise, it
   is biased toward the flattering answer. *(Stated as a documented general
   tendency; the specific gap for any given year pair should be computed from
   the published series, not assumed.)*
3. **All-items CPI is wrong twice over** — health prices have diverged
   persistently from economy-wide consumption, and per Dunn even *general*
   inflation is better handled by the GDP deflator or PCE than by CPI-U.

### Four constraints on applying it

1. **`NO-SOURCE` rows are not deflation candidates at all.** All thirteen
   entries are currently in that state. They are **re-derivation** candidates.
   Nothing in this section should be read as implying the gate closes by
   deflating what is already there — you cannot rebase a number that has no
   base. The deflator recommendation becomes operative only *after* a figure is
   re-derived from a dated source.
2. **Non-USD sources: deflate first, convert second.** This applies to a
   specific named five — BRCA1, BRCA2 (Manchanda, GBP), LDLR, APOB (Nherera,
   GBP) and HLA-A\*31:01 (Plumpton, GBP). The correct order is: deflate **in the
   source currency** to
   the target year using *that country's* health-specific deflator (for the UK
   sources, the NHS Cost Inflation Index / the Hospital & Community Health
   Service index Manchanda itself names), **then** convert to USD at the target
   year using a **PPP** rate rather than a market exchange rate. Converting
   first and then deflating with a US index gives a materially different answer
   and is the common error.
3. **PCSK9 is a repricing problem, not a rebasing one — and is the worked
   example of when deflation is the wrong tool.** The code already records that
   the cited ICER rests on a 2015 wholesale cost of $14,350/year and that list
   prices were cut sharply in 2018-19. No index represents a single
   administered input price being cut by fiat; a deflator describes broad price
   change, and applying one here would carry the obsolete price forward while
   appearing to update it. Hence the `SUPERSEDED` verdict rather than a
   rebasable one.
4. **Do not double-adjust Ladabaum.** Ladabaum 2011 states it "updated to 2010
   U.S. dollars by using the medical component of the Consumer Price Index" — so
   its $645 *already embeds* a CPI-M adjustment internally. Take the figure as
   stated at its declared 2010 USD base and rebase forward once with PHC; do not
   attempt to unwind the source's own internal adjustment.

### Target year

**Harmonize to the most recent year with published *final* National Health
Expenditure data, and state that year explicitly in every entry** — rather than
hard-coding a year in advance. The gate's own message refers to "2026 retail
prices"; the NHE/PHC series lags the current year, so 2026 will not have a
published final index and a 2026 target would force exactly the kind of
extrapolation this document exists to prevent. Which year currently has final
data is a fact to be looked up at implementation time, not asserted here.

---

## Per-entry detail

### GENE_ANCHORS[LDLR] and GENE_ANCHORS[APOB] — NO-SOURCE from the code alone

These two need no literature fetch; the `src` field decides it:

> "UNSOURCED penetrance. Pathway evidence: Nherera et al. (2010) Curr Med Res
> Opin (PMID 20014994) — FH statin-intensity MANAGEMENT CEA. Nherera 2011
> (PMID 21685482) is cascade SCREENING and is not a management comparator."

1. The citation is self-labeled **"Pathway evidence"** — a statement that the
   paper establishes the pathway exists, not that it supplied these numbers.
2. Nherera 2010 is a **UK analysis reporting GBP** (the repo's own note quotes
   "GBP 11,103/QALY"). A GBP CEA cannot source a USD figure without a stated
   conversion, and no conversion, exchange-rate date, or PPP basis is recorded.
3. `cost: 500` is **identical** across LDLR and APOB while `outcome_value`
   differs (200,000 vs 180,000) — a shared cost and a differing outcome value,
   from a paper reporting neither, is a hand-set ladder.

### GENE_ANCHORS[BRCA1], GENE_ANCHORS[BRCA2] — NO-SOURCE

The citation as written (*J Clin Oncol*) does not resolve; the paper is in
*J Natl Cancer Inst* (PMID 25435542). Once identified, it still cannot be the
source:

- It is a **UK NHS analysis in GBP** ("All costs are reported at 2010 prices…"),
  reporting an ICER of **−£2,079/QALY**. The engine stores USD.
- It is a **population-screening** CEA: its decision problem is whether to offer
  testing to all Ashkenazi Jewish women aged 30+, not what a lifetime of
  breast/ovarian cancer costs one affected person. It produces no per-case
  lifetime cost of the kind `outcome_value` claims to hold.
- `cost: 2_000` is shared with PALB2, whose citation contains no economics.
- `outcome_value: 150_000` is exactly the registry anchor (see above).

### GENE_ANCHORS[PALB2] — NO-SOURCE

Antoniou et al., *Breast-cancer risk in families with mutations in PALB2*, NEJM
2014;371(6):497-506 (PMID 25099575). The citation resolves and is genre-correct
for **penetrance** — it is the source of the 0.40 figure, and
`producer_attribution.py` already correctly flags it as
`family_clinic_ascertained`. It contains **no cost, dollar, QALY, or
cost-effectiveness content of any kind**: its outputs are relative and
cumulative risks (e.g. "35% (95% CI, 26 to 46) by 70 years of age"). It
therefore cannot supply `cost: 2_000` or `outcome_value: 120_000`, and has no
price year to lend.

### GENE_ANCHORS[MLH1] / [MSH2] / [MSH6] / [PMS2] — NO-SOURCE

The `src` strings assign roles explicitly ("Dominguez-Valentin — PLSD carrier
penetrance; Ladabaum — surveillance costs"), so the money is Ladabaum's to
supply. It does not supply it: $645 vs the stored $1,500, and ICERs per
life-year rather than a per-case cost of illness. See *The size of the gap for
the MMR rows*. Ladabaum's own price year is cleanly stated and is recorded under
*Recoverable dated substitutes* — the single most useful by-product of this
audit for the colorectal pathway.

### GENE_ANCHORS[PCSK9] — NO-SOURCE for stored figures; cited ICER SUPERSEDED

The code's own note records the substance, and it is worth keeping distinct from
a price-year problem because **no deflator can fix it**:

> That ICER is built on a 2015 wholesale PCSK9 inhibitor cost of $14,350/year.
> List prices were cut sharply in 2018-19, so the figure cannot be reused
> without repricing.

Verified against the source record: Kazi 2016 (PMID 27533159, JAMA) reports
"$503,000 per QALY gained" for heterozygous FH and "incorporated 2015 annual
PCSK9 inhibitor costs of $14,350". One correction to the code's note: the
abstract states **no analysis-wide price year**. The "2015" dates a model
*input* (the drug cost), which is not the same as a declared cost year for the
analysis — so "2015 USD" as written in `gene_anchors.py` is itself a mild
over-claim, of exactly the genre this gate polices. The full text is paywalled
and its Methods may declare one.

Separately, the stored `cost: 3_000` and `outcome_value: 200_000` are not Kazi's
figures at all — Kazi reports an ICER, not a $3,000 action cost or a $200,000
averted-event value — so the stored numbers are `NO-SOURCE` independent of the
supersession.

### HLA_ECONOMICS[HLA-B*58:01] — NO-SOURCE (source unidentifiable)

No 2016 *Internal Medicine Journal* HLA-B\*58:01 cost-effectiveness analysis by
Stamp could be located in four searches, nor any New Zealand
HLA-B\*58:01 CEA by any author. Three of those searches used the allele string
(where the `*` behaves as a Europe PMC wildcard and degrades recall, so they are
weak evidence on their own); the fourth avoided it entirely —
`AUTH:"Stamp" AND allopurinol AND "cost-effectiveness"`, which returned two
hits, neither in *Internal Medicine Journal*, neither from 2016, and neither an
HLA-B\*58:01 CEA. Stamp LK has published on allopurinol
hypersensitivity (PMID 32265121, PMID 29272508) but as **reviews**, not economic
evaluations. Because the source cannot be identified, no currency and no price
year can be established, and the $150 / $45,000 are unattributable.

Note this row already carries a separate, independent defect recorded in
`docs/evidence/opportunities/PGX-SCAN.md`: it charges a flat $45,000 to every
genome with no ancestry stratum gate, while the US analysis (PMID 27916277)
reports ICERs from $64,190 to $183,720 across ancestry groups. The price-year
gate is not the only thing stopping this entry, and it should not be the only
thing fixed.

### HLA_ECONOMICS[HLA-A*31:01] — NO-SOURCE

**The one citation in the whole set that resolves exactly as written**:
Plumpton CO et al., *Cost-effectiveness of screening for HLA-A\*31:01 prior to
initiation of carbamazepine in epilepsy*, Epilepsia 2015;56(4):556-563 (PMID
26046144). It is a real CEA, correctly attributed, on the right allele and the
right drug.

It still cannot source the stored figures: it is a **UK analysis in GBP**
reporting "£12,808 per QALY gained", and the engine stores $150 / $35,000 USD —
an ICER is not an action cost or an averted-event value, and GBP is not USD. The
abstract states no cost year; the paper is not open access and its Methods were
not read, so **"no cost year" here means "not in the abstract"**. This is the
one row where obtaining the full text could upgrade the source to
`RESOLVED`-for-rebasing — but only after the stored figures are re-derived from
it, since they are not in it now.

### HLA_ECONOMICS[HLA-B*15:02] — NO-SOURCE

Two claims here, deliberately held to different confidence levels.

**Established — the genre is wrong.** The Chen 2011 HLA-B\*15:02 paper is
Chen P et al., *Carbamazepine-induced toxic effects and HLA-B\*1502 screening in
Taiwan*, **N Engl J Med** 2011;364(12):1126-1133 — a prospective clinical
screening study of ~4,800 patients, containing no economic evaluation. Calling
it a "CEA" in the `src` string is a **source-genre mismatch**: the citation
looks like economic provenance and is not. This is the finding that matters, and
it is the defect `params.py` explicitly warns about.

**Weaker — the journal.** No *Pharmacogenomics* 2011 HLA-B\*15:02
cost-effectiveness analysis was located in three searches, the last being the
asterisk-free `AUTH:"Chen" AND carbamazepine AND "cost-effectiveness" AND
PUB_YEAR:2011`, which returned **zero** hits. That is a nonexistence claim from
absence of evidence, so it is recorded as "not located" rather than "does not
exist". *Pharmacogenomics* is a plausible 2011 venue for such an analysis.

**Neither uncertainty touches the verdict.** Even a real Chen 2011 Taiwanese CEA
would report TWD and an ICER — not a $150 action cost or a $60,000
averted-event value — so `NO-SOURCE` holds on either reading.

Real CEAs for this allele do exist and would be the place to start a
re-derivation (each with its own currency and price year to verify):
Rattanavipapong 2013 *Epilepsia* (Thailand), Dong 2012 *Neurology* (Singapore),
Choi 2019 *Epilepsia* PMID 31158306 (**US**, Asian-ancestry patients — the only
US-perspective one found, and therefore the strongest candidate for this
engine). None has been read; they are named as leads, not sources, per the
`PENETRANCE_SOURCING_LEADS` convention already in `gene_anchors.py`.

---

## Recommended next actions

1. **Do not add `price_year` to the thirteen `CuratedEntryFacts` rows.** The
   gate is doing its job; the figures are unsourced, not undeclared.
2. **Fix the five mis-citations** — including `params.py:412`'s wrong PMID
   (32229578 → **32522832**), which is a one-character-class error on a
   load-bearing registry anchor.
3. **Add a documented `price_year` field to `Param`**, separate from `year`, and
   populate it from quoted source text (`coi_breast_ovarian` /
   `coi_colorectal` → **2019**, per Mariotto's "Costs are reported in 2019 U.S.
   dollars."). This is the only route that ends with a declarable price year.
4. **Delete `cost` and `outcome_value` from the curated tables** and read the
   cost of illness from the registry via `coi_key`, exactly as `qaly_gain` was
   already removed for the same reason. This closes the gate structurally rather
   than by declaration.
5. **Obtain full text for Plumpton 2015 and Kazi 2016** — the two paywalled
   sources whose Methods could still yield a stated cost year.
6. **Read Choi 2019 (PMID 31158306)** as the US-perspective candidate for
   HLA-B\*15:02, and treat the HLA-B\*58:01 row as a
   withdrawal-or-gate decision rather than a repricing one.
