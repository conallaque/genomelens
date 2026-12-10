# CMS fee-schedule rates for the engine's cost parameters

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-16. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Date:** 2026-09-16. **Read-only on code** — nothing in `econ/` was modified.

**Status:** CLFS, PFS-professional, OPPS and ASC rows **RESOLVED with a stated
fee-schedule year**. Remaining gaps are named, with the document that settles
each one.

> **Read the ⚠ warning at the head of §A before using any CLFS rate.** The CLFS
> *schedule* year is CY2026, but the CLFS *price* year is not 2026 — CMS's rates
> for 2020–2026 all rest on private-payer data collected in the first half of
> **2016**, carried forward nominally. Treating a §A figure as a 2026-dollar
> price and inflating it would be the exact error this document exists to
> prevent. PFS/OPPS/ASC rows in §B and §C are genuinely CY2026-dollar amounts
> and are not affected.

## What this closes

Several parameters in `econ/params.py` carry a `scope_citation` naming a CMS fee
schedule and a `scope_note` saying, in the field's own words, that the schedule
is *where the rate should be looked up but has not been*.
`intervention_cost_standard` is explicit:

> The CMS Physician Fee Schedule is where this SHOULD be sourced. The link is a
> SEARCH TOOL, not a rate: it names no CPT code and no amount, so nobody can
> check $500 against it. Closing this needs a named office/outpatient E&M code,
> a visit count over the horizon, and the national amount for a stated year.

`docs/evidence/METHODS-AUDIT.md` rows T3/T4 state the same closing condition.
This document supplies the **code**, the **amount**, the **year**, and the
**setting**. It does **not** supply the visit/interval counts — those are
separate modeling choices and are flagged as still unsourced where they bite.

---

## Primary sources used

| source | CMS product | release / rule | fee-schedule year |
| --- | --- | --- | --- |
| `PUF_CLFS_CY2026_Q3V1.csv` (from `26CLABQ3.zip`) | Clinical Laboratory Fee Schedule Public Use File | CY2026 Q3, updated for July 2026, CR 14476, 2,206 records | **CY2026** |
| `PPRRVU2026_Jul_nonQPP.csv`, `PPRRVU2026_Jul_QPP.csv` (from `RVU26C.zip`) | National Physician Fee Schedule Relative Value File, July release, released 06/30/2026 | **CY2026** |
| `RVU26C.pdf` (same zip) | status-code / PC-TC indicator definitions | CY2026 |
| `GPCI2026.csv` (same zip) | Addendum E, final CY2026 GPCIs by locality | CY2026 |
| CMS API `data.cms.gov/data-api/v1/dataset/6fea9d79-…/data` | Medicare Physician & Other Practitioners — by Geography and Service | claims **data year 2024** |
| Boston Scientific *Endoscopy 2026 Procedural Payment Guide* (`ENDO-519905-AK`) | secondary compilation of the CY2026 addenda — used **only** for OPPS/ASC facility rates | **CY2026** |

- CLFS: https://www.cms.gov/medicare/payment/fee-schedules/clinical-laboratory-fee-schedule-clfs/files
- PFS RVU: https://www.cms.gov/medicare/payment/fee-schedules/physician/pfs-relative-value-files
- CY2026 PFS final rule (CMS-1832-F): https://www.cms.gov/newsroom/fact-sheets/calendar-year-cy-2026-medicare-physician-fee-schedule-final-rule-cms-1832-f
- CY2026 OPPS/ASC final rule (CMS-1834-FC): https://www.cms.gov/newsroom/fact-sheets/calendar-year-2026-hospital-outpatient-prospective-payment-system-opps-ambulatory-surgical-center
- Endoscopy guide: https://www.bostonscientific.com/content/dam/bostonscientific/Reimbursement/Gastroenterology/pdf/GI_Procedural_Reimbursement_Guide.pdf

**Deliberately NOT used as rate sources:** PayerPrice, MedFeeSchedule, AAPC,
state-Medicaid lab fee schedules, colonoscopy-cost aggregator sites. Several of
those were retrieved during this work and gave **mutually contradictory**
figures (one asserted "$169 non-facility" for 45378, which is the *facility*
professional amount mislabelled). None is cited below.

### Genre label on the one secondary source

The OPPS and ASC facility rates come from the Boston Scientific guide, which
states its own provenance:

> "Centers for Medicare and Medicaid Services. CMS Hospital Outpatient & ASC CY
> 2026 - CMS-1834-FC - November 2025 release - Addendums B (OPPS) & Addendum AA
> (ASC)"

and its scope:

> "All rates shown are 2026 Medicare national averages; actual rates will vary
> geographically and/or by individual facility." — "Effective: 1JAN2026 Expires:
> 31DEC2026"

**It was validated before use.** Its physician-fee column reproduces, to the
dollar, the amounts computed independently from the primary CMS RVU file:

| code | guide, in-facility / in-office | computed here from `PPRRVU2026_Jul_nonQPP.csv` |
| --- | --- | --- |
| 45380 | $178 / $480 | $177.69 / $479.97 |
| 45385 | $223 / $500 | $223.45 / $500.01 |
| 45384 | $203 / $539 | $203.41 / $539.42 |

Three independent exact matches on the column I *can* verify is the basis for
trusting the OPPS/ASC columns I cannot. It remains a **secondary** source:
the primary settling document is CY2026 OPPS Addendum B / ASC Addendum AA.

> **Sequestration.** The guide states: *"Rates referenced in this guide do not
> reflect Sequestration… a 2% across-the-board reduction to ALL Medicare
> rates."* Every figure in this document is therefore a **pre-sequestration
> allowed amount**. Sequestration reduces the *program payment*, not the
> allowed amount, so this is the correct quantity for a CEA — but do not
> reconcile these against observed remittances without accounting for it.

---

## Three quantities that are not the same

| quantity | definition | use in this document |
| --- | --- | --- |
| **charge** | what the provider bills. No fixed relation to payment. | **never used as a rate.** Reported once, in §E, only to show the gap |
| **allowed amount** | the maximum the payer recognizes = program payment + beneficiary coinsurance/deductible. **This is what a fee schedule publishes.** | **every rate in §A–§C is an allowed amount** |
| **paid amount** | what the payer actually transferred (allowed minus beneficiary liability, minus sequestration). ≈80% of allowed for most Part B services. | **never used as a rate.** Shown in §E only for contrast |

A healthcare-sector-perspective CEA wants the **allowed amount** — the full
resource price. The CLFS `RATE` column and a PFS total-RVU × CF calculation both
give that. Nothing below is the 80% program-payment figure that MAC look-up
tools commonly display alongside it.

For the record, from the CMS claims API for 45378 (data year 2024, national,
facility place of service): submitted **charge** $1,419.27, **allowed**
$242.24, **paid** $186.64. A 5.9× spread between charge and allowed on one
code, in one file, is the reason the distinction is being belaboured.

---

## How the PFS national amounts were obtained

CMS publishes **no dollar column** in the PPRRVU file. The national amount is
the standard CMS calculation with all three geographic indices at 1.000:

```
national allowed amount = TOTAL RVU x CONVERSION FACTOR
```

The conversion factor is read from the `CONV FACTOR` column of the files
themselves, not recalled:

| CY2026 conversion factor | value | read from |
| --- | --- | --- |
| **non-qualifying APM** (most practitioners) | **$33.4009** | `PPRRVU2026_Jul_nonQPP.csv`, uniform across 19,356 rows |
| **qualifying APM (QP)** | **$33.5675** | `PPRRVU2026_Jul_QPP.csv`, uniform across 11,909 rows |

CY2026 is the first year with two statutory conversion factors (CMS-1832-F).
**All PFS figures below use the non-QPP factor $33.4009** — the lower of the
two, and the one applying to most practitioners. Multiply by 1.00499
(= 33.5675 / 33.4009) for the QP variant.

> **That multiplier was verified, not assumed.** It is only valid if the RVUs
> are identical across the two files, which the differing row counts (19,356 vs
> 11,909) leave open. Checked: the non-facility and facility TOTAL RVUs match on
> **9,670 of 9,670 shared codes**, including 99213, 99214, 45378, 45380 and
> G0105. The two files differ in coverage, not in RVUs, so the conversion factor
> is the only difference and a scalar multiplier is correct.

> **Genre label for every PFS row: `derived-from-primary`.** RVUs and the
> conversion factor are verbatim from the CMS file; the dollar figure is one
> documented multiplication, reproducible from the file. It is **computed, not
> quoted**, and it is **national / not locality-adjusted** (GPCI = 1.000).
> `GPCI2026.csv` shows PE GPCI ranging 0.859 (Arkansas) to 1.096 (Bakersfield),
> so locality amounts sit roughly ±10% around these. The three exact matches
> against the independently-compiled guide above are the check on the method.

---

# §A. Clinical Laboratory Fee Schedule — CY2026 (genetic testing)

Rates verbatim from the `RATE` column of `PUF_CLFS_CY2026_Q3V1.csv`. All carry
`EFF_DATE = 20260101` and pricing `INDICATOR = N`.

> **`INDICATOR = N` means nationally priced.** The PUF read-me defines column 5
> as the "National or local pricing indicator". Of 2,206 records, 2,127 are `N`
> and 79 are `L` (local / contractor-priced). **Every code below is `N`** — one
> national rate, not locality-adjusted, not contractor-priced.
>
> **Facility vs non-facility does not exist on the CLFS.** That distinction is a
> PFS construct reflecting practice-expense RVUs. A CLFS rate is one number
> regardless of where the specimen was drawn. The setting column says
> `n/a — CLFS` rather than inventing an answer.

> ## ⚠ CRITICAL — the CLFS **schedule year is CY2026 but the price year is not**
>
> Every row below is on the **CY2026** fee schedule. That is **not** the same as
> the dollar figures being 2026 dollars, and the difference matters more here
> than anywhere else in this document.
>
> `EFF_DATE = 20260101` carries no information about when the amount was set —
> the PUF read-me says so: *"All codes will have a '20260101' effective date per
> the first quarter of the new CLFS (unless otherwise specified)."*
>
> The CMS CLFS page states how the amounts are actually set and that they have
> **not been re-set for seven years**:
>
> > "We pay for most clinical diagnostic laboratory tests (CDLTs) based off the
> > weighted median of private payor rates (fee schedule). Typically, we update
> > the payment rates using private payor rates every 3 years. This is based on
> > The Protecting Access to Medicare Act (PAMA)."
>
> CMS's own effective-year table shows **every year from 2020 through 2026
> resting on the same inputs**: data collection period **January 1 – June 30,
> 2016**, reporting period January 1 – May 30, 2017. Successive statutes
> deferred the update; CMS states *"There's no phase-in reduction in 2026"* and
> that a 0% reduction was applied for CY2025 *"so that a CDLT that isn't an ADLT
> won't be reduced compared to the payment amount for that test in CY 2024."*
> The next reset arrives with the CY2027 schedule, from a January – June 2025
> collection period.
>
> **Operational consequence — this is the trap this whole document exists to
> avoid.** For a CDLT priced off the weighted median, the CY2026 dollar figure
> is a **first-half-2016 private-payer weighted median carried forward
> nominally**. Do **not** treat it as a 2026-dollar price and inflate it to a
> target year: that double-counts a decade of medical inflation on a figure that
> never received any.
>
> **Which codes this applies to is code-specific and is NOT asserted here.**
> Molecular codes that were **gapfilled or crosswalked** rather than
> median-priced had their amounts set in the year of their determination, which
> is later than 2016 for most of the 81xxx and all of the PLA codes below.
> Corroborating signal, not proof: a state schedule retrieved during this work
> lists 81425 at **$5,031.20 with "effective 1/1/2019"** — the CY2026 PUF gives
> the **identical** $5,031.20, consistent with a nominal freeze since a ~2019
> gapfill determination rather than a 2016 median.
>
> **Settling document, per code:** the CLFS **Preliminary/Final Payment
> Determination** for that code (gapfill or crosswalk), which states the year
> the amount was established. Until that is read for a given code, record the
> row as *"CY2026 schedule year; price year not established — either H1-2016
> private-payer median or the code's gapfill year."* Every §A row should be read
> with that qualifier attached.

| what | code | rate (allowed, national) | year | setting | source | engine param served |
| --- | --- | --- | --- | --- | --- | --- |
| Whole **genome** sequence analysis | **81425** | **$5,031.20** | **CY2026** | n/a — CLFS, national (`N`) | `PUF_CLFS_CY2026_Q3V1.csv` | `cost_wgs` — payer-paid counterpart |
| Genome, each comparator genome (add-on) | **81426** | **$2,709.95** | **CY2026** | n/a — CLFS, national | same | trio costing (not modeled) |
| Genome **re-evaluation** of existing sequence | **81427** | **$2,337.65** | **CY2026** | n/a — CLFS, national | same | reanalysis / `value_of_knowing_earlier` |
| Whole **exome** sequence analysis | **81415** | **$4,780.00** | **CY2026** | n/a — CLFS, national | same | WES comparator arm |
| Exome, each comparator exome (add-on) | **81416** | **$12,000.00** | **CY2026** | n/a — CLFS, national | same | **see note 1 before use** |
| Exome re-evaluation | **81417** | **$320.00** | **CY2026** | n/a — CLFS, national | same | reanalysis |
| **Hereditary colon cancer** panel, ≥5 genes (Lynch) | **81435** | **$1,303.95** | **CY2026** | n/a — CLFS, national | same | `intervention_cost_monogenic`, MMR confirmatory |
| Hereditary breast cancer panel, ≥5 genes | **81432** | **$1,303.95** | **CY2026** | n/a — CLFS, national | same | `intervention_cost_monogenic`, BRCA panel |
| Severe inherited conditions panel (expanded carrier) | **81443** | **$2,448.56** | **CY2026** | n/a — CLFS, national | same | `cost_partner_carrier_panel` |
| BRCA1/2 full sequence **+ full dup/del** | **81162** | **$1,824.88** | **CY2026** | n/a — CLFS, national | same | `intervention_cost_monogenic`, BRCA confirmatory |
| BRCA1/2 full sequence only | **81163** | **$468.00** | **CY2026** | n/a — CLFS, national | same | sequencing-only variant |
| BRCA1/2 full dup/del only | **81164** | **$584.23** | **CY2026** | n/a — CLFS, national | same | dup/del-only variant |
| BRCA1 full sequence | **81165** | **$282.88** | **CY2026** | n/a — CLFS, national | same | single-gene confirmation |
| BRCA1 full dup/del | **81166** | **$301.35** | **CY2026** | n/a — CLFS, national | same | single-gene confirmation |
| BRCA2 full dup/del | **81167** | **$282.88** | **CY2026** | n/a — CLFS, national | same | single-gene confirmation |
| BRCA1/2 **three founder variants** (185delAG, 5385insC, 6174delT) | **81212** | **$440.00** | **CY2026** | n/a — CLFS, national | same | the CPT analogue of the FDA-authorized 3-variant consumer BRCA report behind `chip_detection_share_monogenic` |
| BRCA1 known familial variant | **81215** | **$375.25** | **CY2026** | n/a — CLFS, national | same | `cascade_value` |
| BRCA2 known familial variant | **81217** | **$375.25** | **CY2026** | n/a — CLFS, national | same | `cascade_value` |
| **PGx panel**, ≥6 genes incl. CYP2C19 + CYP2D6 **with dup/del** | **81418** | **$917.08** | **CY2026** | n/a — CLFS, national | same | PGx arm test cost |
| CYP2D6 common variants | **81226** | **$450.91** | **CY2026** | n/a — CLFS, national | same | PGx single-gene |
| CYP2D6 common **+ select rare** variants | **0070U** | **$676.37** | **CY2026** | n/a — CLFS, national | same | SV-resolved CYP2D6 arm |
| CYP2C19 common variants | **81225** | **$291.36** | **CY2026** | n/a — CLFS, national | same | PGx, clopidogrel |
| CYP2C9 common variants | **81227** | **$174.81** | **CY2026** | n/a — CLFS, national | same | PGx, warfarin |
| DPYD common variants | **81232** | **$174.81** | **CY2026** | n/a — CLFS, national | same | PGx, fluoropyrimidine |
| TPMT + NUDT15 | **0034U** | **$466.17** | **CY2026** | n/a — CLFS, national | same | PGx, thiopurine |
| Psychiatric PGx panel, 15 genes | **0345U** / **0175U** | **$1,336.09** (both) | **CY2026** | n/a — CLFS, national | same | PGx panel, psychiatric |
| MLH1 full sequence | **81292** | **$675.40** | **CY2026** | n/a — CLFS, national | same | Lynch gene-specific confirmation |
| MSH2 full sequence | **81295** | **$381.70** | **CY2026** | n/a — CLFS, national | same | Lynch gene-specific confirmation |
| MSH6 full sequence | **81298** | **$641.85** | **CY2026** | n/a — CLFS, national | same | Lynch gene-specific confirmation |
| PMS2 full sequence | **81317** | **$676.50** | **CY2026** | n/a — CLFS, national | same | Lynch gene-specific confirmation |
| Microsatellite instability | **81301** | **$348.56** | **CY2026** | n/a — CLFS, national | same | tumor-screening arm |

**Note 1 — 81416 at $12,000.** This is verbatim from the CY2026 `RATE` column,
not a transcription slip. It is an order of magnitude above its own base code
81415 ($4,780) while describing an *additional* comparator exome. An add-on
priced above its base is the signature of a gapfill artifact, not a resource
estimate. Reported accurately; **plausibility flagged, not resolved.** Settling
document: the CY2026 CLFS gapfill/crosswalk payment determination for 81416.

**Codes checked and absent from the CY2026 CLFS** (no CLFS rate exists to
quote): **81436** (hereditary colon cancer dup/del panel), **81433**
(hereditary breast dup/del panel), **81479** (unlisted molecular pathology —
contractor-priced by design), **0029U**, **0031U**. Settling document for
81436/81433: the CY2026 CLFS gapfill determination, or their `L`-indicator
contractor pricing.

---

# §B. Physician Fee Schedule — CY2026 (office visits)

`derived-from-primary`: TOTAL RVU (verbatim) × $33.4009 (verbatim). National,
GPCI = 1.000. Allowed amounts.

| what | code | **non-facility** allowed | **facility** allowed | year | status | engine param served |
| --- | --- | --- | --- | --- | --- | --- |
| Office/outpatient, **established**, low (20 min) | **99213** | **$95.19** | **$57.45** | **CY2026** | A — active | `intervention_cost_standard` |
| Office/outpatient, **established**, moderate (30 min) | **99214** | **$135.61** | **$84.50** | **CY2026** | A | `intervention_cost_standard` |
| Office/outpatient, established, high (40 min) | **99215** | **$192.39** | **$125.59** | **CY2026** | A | `intervention_cost_standard` |
| Office/outpatient, established, straightforward (10 min) | **99212** | **$59.45** | **$31.06** | **CY2026** | A | low-intensity monitoring |
| Office/outpatient, **new**, low (30 min) | **99203** | **$117.57** | **$71.48** | **CY2026** | A | first contact, routine |
| Office/outpatient, **new**, moderate (45 min) | **99204** | **$177.36** | **$116.90** | **CY2026** | A | first specialist contact after a finding |
| Office/outpatient, **new**, high (60 min) | **99205** | **$236.81** | **$160.32** | **CY2026** | A | first specialist contact, complex |
| Cognitive assessment + care plan | **99483** | **$292.93** | **$169.68** | **CY2026** | A | dementia pathway |
| Lung-cancer-screening shared decision-making visit | **G0296** | **$28.72** | **$22.38** | **CY2026** | A | nearest CMS analogue of a *genomic* shared-decision visit |

**Setting is not cosmetic here.** 99213 non-facility is **1.66×** the facility
amount, because the non-facility rate absorbs the practice expense of the
office. Acting on a genomic finding is a community-clinic pathway, so the
**non-facility** amount is the correct one; using facility would understate by
~40%.

## Codes with NO payable CMS PFS rate — these are findings, not gaps

| what | code | CY2026 PPRRVU status | meaning |
| --- | --- | --- | --- |
| **Genetic counseling, each 30 min** | **96041** | **B = Bundled** (`+` in the not-used-for-payment column) | RVUs listed (1.65 total, both settings) but CMS states for status B: *"If RVUs are shown, they are not used for Medicare payment… payment for them is subsumed by the payment for the services to which they are incident."* **No separately payable Medicare rate for genetic counseling exists.** Do not multiply 1.65 × CF and present the result as a rate. |
| Genetic counseling, 15 min (S-code) | **S0265** | **I = Not valid for Medicare purposes** | commercial-payer code; Medicare does not price it |
| Genetic counseling (predecessor) | **96040** | **absent from the CY2026 file** | superseded by 96041 |
| Office/outpatient **consultation** | 99242–99245 | **I = Not valid for Medicare purposes** | Medicare has not recognized consultation codes since 2010. RVUs appear but cannot be paid. **Do not price a specialist referral with these.** |
| Preventive medicine **counseling**, individual | 99401–99404 | **N = Non-covered** | not covered by Medicare |
| All molecular-pathology codes (81162, 81425, 81435, 81418 …) | — | **X = Statutory Exclusion**, all RVUs 0.00 | CMS: *"not in the statutory definition of 'physician services'… Examples are ambulance services and clinical diagnostic laboratory services."* The PFS file **confirming** that §A (CLFS) is the right schedule for every genetic test |

---

# §C. Colonoscopy — CY2026, decomposed by component and setting

**A colonoscopy is not one fee-schedule line.** It is a professional component
(PFS) plus a facility component (OPPS if hospital outpatient, ASC fee schedule
if an ambulatory surgery center, and *nothing separate* if done in an office,
because the non-facility PE already contains it). Quoting a PFS facility amount
as "the CMS colonoscopy rate" would report ~12% of the real HOPD figure under an
authoritative-looking label.

## C.1 Professional component (PFS, CY2026, national, derived-from-primary)

| what | code | non-facility | facility | year | status |
| --- | --- | --- | --- | --- | --- |
| **Colorectal screening colonoscopy, HIGH-RISK individual** | **G0105** | **$378.10** | **$164.67** | **CY2026** | A |
| Diagnostic colonoscopy | **45378** | **$378.10** | **$164.67** | **CY2026** | A |
| Colorectal screening colonoscopy, not high risk | **G0121** | **$378.43** | **$165.00** | **CY2026** | A |
| Colonoscopy with **biopsy** | **45380** | **$479.97** | **$177.69** | **CY2026** | A |
| Colonoscopy with **snare polypectomy** | **45385** | **$500.01** | **$223.45** | **CY2026** | A |
| Colonoscopy with hot-biopsy polypectomy | **45384** | **$539.42** | **$203.41** | **CY2026** | A |
| Colorectal screening, flexible sigmoidoscopy | **G0104** | **$214.77** | **$53.44** | **CY2026** | A |
| Moderate sedation, endoscopic, ≥5 yrs | **G0500** | **$66.47** | **$5.34** | **CY2026** | A |

> **G0105 is the code for a Lynch-syndrome carrier**, not 45378 and not G0121.
> G0105 is *"Colorectal cancer screening; colonoscopy on individual at high
> risk"*. A known pathogenic MMR variant is the textbook high-risk indication.
> G0105 and 45378 carry **identical RVUs** in the CY2026 file (work 3.18,
> facility PE 1.34, MP 0.41), so they price the same — but the code choice is
> load-bearing for coverage and cost-sharing, not for the rate.

## C.2 Facility component (CY2026 OPPS and ASC, national average)

| setting | APC | CY2026 facility allowed | applies to | source |
| --- | --- | --- | --- | --- |
| **Hospital outpatient (OPPS)** | **5312** — Level 2 Lower GI | **$1,223** | 45380, 45384, 45385, 45379, 45338, 44389, 44392, 44394, 45305, 45309, 45315, 45332 | CY2026 OPPS Addendum B via the validated guide |
| **ASC** | 5312 | **$657** | same code set | CY2026 ASC Addendum AA via the same guide |
| Hospital outpatient (OPPS) | **5311** — Level 1 Lower GI | **$950** | 45331, 45333, 44386 | same |
| ASC | 5311 | **$510** | same | same |
| Hospital outpatient (OPPS) | **5313** — Level 3 Lower GI | **$2,836** | 45390, 45349 (EMR), 45307, 45308 | same |
| ASC | 5313 | **$1,433** | same | same |
| **Office / non-facility** | — | **$0 separate** | — | the non-facility PE RVU already contains the facility resource; the §C.1 non-facility amount is the complete figure |

## C.3 All-in per-procedure allowed amount, CY2026

Professional (§C.1) + facility (§C.2). This is the number a CEA actually wants.

| procedure | setting | professional | facility | **all-in allowed, CY2026** | status |
| --- | --- | --- | --- | --- | --- |
| Colonoscopy **with biopsy** (45380) | **hospital outpatient** | $177.69 | $1,223 (APC 5312) | **$1,400.69** | resolved |
| Colonoscopy with biopsy (45380) | **ASC** | $177.69 | $657 (APC 5312) | **$834.69** | resolved |
| Colonoscopy with biopsy (45380) | **office** | $479.97 | — | **$479.97** | resolved |
| Colonoscopy **with snare polypectomy** (45385) | hospital outpatient | $223.45 | $1,223 | **$1,446.45** | resolved |
| Colonoscopy with snare polypectomy (45385) | ASC | $223.45 | $657 | **$880.45** | resolved |
| Colonoscopy with snare polypectomy (45385) | office | $500.01 | — | **$500.01** | resolved |
| **High-risk screening colonoscopy (G0105), no polyp found** | **office / non-facility** | $378.10 | — | **$378.10** | **resolved** |
| High-risk screening colonoscopy (G0105) | hospital outpatient | $164.67 | **UNSOURCED** | **UNSOURCED** | see below |
| High-risk screening colonoscopy (G0105) | ASC | $164.67 | **UNSOURCED** | **UNSOURCED** | see below |

**The one remaining colonoscopy gap, stated precisely.** The guide is a
therapeutic-endoscopy document; it does not carry rows for diagnostic-only
45378 or the screening G-codes, so **the OPPS/ASC APC assignment for G0105 and
45378 is not sourced here.** Do not assume APC 5312 for them — that is the
assumption this whole document exists to refuse.

- **Settling document:** CY2026 OPPS **Addendum B** (CMS-1834-FC, November 2025
  release) for the HOPD rate and status indicator, and CY2026 ASC **Addendum AA**
  for the ASC rate. Look up G0105 and 45378 by HCPCS; Addendum B gives the APC
  and the payment rate on the same row.
- **Best defensible dated substitute meanwhile:** use **45380 all-in
  ($1,400.69 HOPD / $834.69 ASC / $479.97 office, CY2026)**. Justification, and
  its direction of bias: a Lynch surveillance colonoscopy that finds nothing is
  billed as a screening code, but surveillance in MMR carriers frequently finds
  and removes adenomas, at which point the biopsy/polypectomy code *is* the
  billed code. So 45380 is the representative service. Using it for every
  procedure is **anti-conservative, and the overstatement is unbounded on the
  facility side until Addendum B is read.** The *professional* gap is only
  $13.02 (45380 facility $177.69 − G0105 facility $164.67) — but the facility
  component is precisely what is unsourced: if G0105 maps to APC **5311**
  ($950) rather than 5312 ($1,223), the substitute overstates by roughly
  **$286**. **Do not quote $13.02 as the error bound.** The engine's own
  `lynch_surveillance.py` already makes the finding/no-finding distinction, with
  separate `COLONOSCOPY_COST` and `COLONOSCOPY_WITH_POLYPECTOMY_COST`.
- **Cost-sharing note, kept separate rather than silently reconciled.** Medicare
  waives the deductible and coinsurance on screening colonoscopy (G0105/G0121),
  and where a screening becomes diagnostic (modifier PT) applies a reduced
  coinsurance — 15% for dates of service through 2026, phasing to zero by
  1 Jan 2030. This changes the **beneficiary's** share, not the **allowed
  amount**. The allowed amounts above are unaffected. Source: CMS Medicare
  Claims Processing Manual / MLN MM12656.

## C.4 The $1,500 / $645 question — and a units error in the sibling scan

`econ/gene_anchors.py` stores `cost: 1_500` for MLH1, MSH2, MSH6 and PMS2.
`docs/evidence/PRICE-YEAR-RESOLUTION.md` found Ladabaum 2011 gives **$645 in
stated 2010 USD** ("All costs are in 2010 U.S. dollars", Appendix Table 2) and
compared the two directly, concluding the stored figure is 130% too high.

**Those two numbers are not the same quantity.** The code's own
`clinical_benefit` field for MLH1 reads *"Annual colonoscopy from age 25 +
aspirin"* — a **program cost over a horizon**. Ladabaum's $645 is **one
procedure**. A single per-procedure rate cannot replace $1,500, and a
substitution that treats it as if it could would be wrong by whatever the
interval-and-horizon multiplier is. The next agent should not make that swap.

Dated per-procedure colonoscopy figures now available, on one scale:

| figure | amount | price year | what it is | source |
| --- | --- | --- | --- | --- |
| Ladabaum 2011 base case (range $516–774) | $645 | **2010 USD** | per procedure, third-party payer | PMID 21768580; year quoted in `PRICE-YEAR-RESOLUTION.md` |
| Kastrinos 2021, carried in `lynch_surveillance.py` as `COLONOSCOPY_COST` | $979.14 | **2019 USD** | per procedure, Medicare-based | PMID 33839100; `econ/lynch_surveillance.py:103`, comment *"2019 Medicare rates"* |
| Kastrinos 2021, `COLONOSCOPY_WITH_POLYPECTOMY_COST` | $1,203.00 | **2019 USD** | per procedure with polypectomy | `econ/lynch_surveillance.py:104` |
| **This document, 45380 all-in HOPD** | **$1,400.69** | **CY2026** | per procedure, Medicare allowed | §C.3 |
| **This document, G0105 all-in office** | **$378.10** | **CY2026** | per procedure, Medicare allowed | §C.3 |

$645 (2010) → $979 (2019) → $1,401 (2026) is a coherent series once each figure
carries its year, which is the point the sibling scan was making about
publication year ≠ price year.

**The finding: `cost: 1_500` cannot be adjudicated against any per-procedure
rate, including the ones in this document.** $1,400.69 no more validates it than
$645 invalidates it. A program cost over a horizon and a single-procedure
allowed amount have different denominators, so any numerical agreement between
them is a coincidence, not a confirmation. It would be a cheap and quotable
error to write that the CY2026 HOPD figure "lands within 7% of the stored
value", and this document declines to write it.

What the stored value is actually missing is not a rate but **two numbers that
no fee schedule can supply**: the surveillance **interval** and the **horizon**.
Supply those and the per-procedure rates above become sufficient:

```
program cost = per-procedure all-in rate x (horizon years / interval years)
               + aspirin chemoprevention cost over the horizon
```

Neither factor is sourced in the repo, and `econ/lynch_surveillance.py` records
that the interval literature gives **no** incremental benefit from annual over
longer intervals (Engel 2018, PMID 30063918) — so the interval cannot be read
off effectiveness evidence either. Until both are specified, $1,500 is
unadjudicated.

**The defect that does stand on its own, unchanged by any of this:** the figure
is attributed to Ladabaum 2011, which per `PRICE-YEAR-RESOLUTION.md` does not
contain it; it is described as an annual-surveillance-plus-aspirin program
cost while carrying no interval and no horizon; and it has no price year. Those
are three separate provenance defects, none of which is repaired by substituting
a different number. **Do not swap in $645** — that would import a 2010 price
year into a parameter the engine mixes with 2026 dollars, and would attach a
per-procedure quantity to a program-cost field, making the provenance worse
while making the entry look sourced.

---

# §D. What each flagged parameter can now adopt

Each row gives the code, amount, year, setting — and names what is still missing
so nothing reads as more closed than it is.

### `intervention_cost_standard` — stored $500, tier `assumption`

Its `scope_note` demands three things: a named E&M code, **a visit count over
the horizon**, and a national amount for a stated year. Two are now supplied.

- **Supplied:** 99213 **$95.19** or 99214 **$135.61**, **non-facility**,
  **CY2026**, national. Allowed amounts.
- **Still UNSOURCED: the visit count.** $500 ÷ $135.61 ≈ 3.7 visits, or
  ÷ $95.19 ≈ 5.3 visits, over the horizon. Whether the right number is 1/yr,
  1/2yr or 4 total is a modeling choice with no rate attached, and this
  document does not settle it. **Do not retier this parameter to `derived` on
  the strength of the rate alone** — the count is half the product, and a
  `derived` tier would assert a provenance the count does not have.
- Settling document for the count: a guideline specifying follow-up frequency
  for the finding class being priced, or a costed care pathway.
- Genre correction achieved regardless: the stored $500 is a **self-pay retail**
  figure (per METHODS-AUDIT T3), and these are **payer allowed amounts** — the
  right inventory for a healthcare-sector reference case.

### `intervention_cost_monogenic` — stored $1,500, tier `assumption`

Its description is "confirmatory testing, specialist referral and enhanced
surveillance". All three components now have CY2026 allowed amounts:

| component | code | CY2026 allowed | setting |
| --- | --- | --- | --- |
| confirmatory test, Lynch | 81435 | $1,303.95 | CLFS national |
| confirmatory test, BRCA | 81162 | $1,824.88 | CLFS national |
| specialist referral | 99204 | $177.36 | PFS non-facility |
| enhanced surveillance, 1 colonoscopy | 45380 all-in HOPD | $1,400.69 | OPPS 5312 + PFS facility |

A Lynch pathway of one confirmatory test + one specialist visit + one
colonoscopy is $1,303.95 + $177.36 + $1,400.69 = **$2,882.00 in CY2026 allowed
amounts** — about **1.9× the stored $1,500**. Presented as an arithmetic
consequence of four sourced rates, **not** as a recommended parameter value:
how many surveillance procedures fall inside the horizon is unsourced, and
`intervention_cost_monogenic` may or may not be intended to include them.
- Retain the existing ACMG SF v3.2 `scope_citation` — it establishes *which
  genes*, and this document does not change that.

### `cost_genetic_counseling` — stored $400, tier `derived`, cited to an NSGC patient FAQ

- **Finding: no CMS rate exists.** 96041 is status **B = Bundled**; licensed
  genetic counselors have no Medicare benefit category. This is a substantive
  finding, not a lookup failure.
- **Best defensible dated substitute: 99214 non-facility, $135.61, CY2026** —
  the moderate-complexity established visit a 30-minute counseling encounter is
  billed under, matching 96041's 30-minute unit. **Substantially more
  conservative** than the stored $400, and a payer allowed amount rather than a
  self-pay price.
- Label it as a substitute for *the encounter*, never as "the CMS rate for
  genetic counseling", which does not exist.

### `cost_wgs` — stored $300, tier `derived`, consumer promo price

- **Payer-paid counterpart: 81425, $5,031.20, CLFS national, CY2026.**
- These are **not interchangeable and the gap is 16.8×.** $300 is a
  direct-to-consumer retail price for a non-clinical product; $5,031.20 is the
  Medicare allowed amount for a clinical-grade, CLIA-reported diagnostic genome
  with interpretation. METHODS-AUDIT T4 asks for the payer-paid rate, and this
  is it. Whichever the model uses, the **perspective must be stated**, because
  the choice moves the answer by more than an order of magnitude.

### `intervention_cost_pgx` — stored $100, tier `derived`, GoodRx cash price

- **Out of scope for PFS and CLFS, deliberately no row manufactured.** This
  parameter is a *drug substitution* cost, and drug acquisition is priced under
  neither fee schedule. METHODS-AUDIT T3 already specifies the right source: a
  **NADAC or Part D unit-cost differential** between index and substitute agent.
- What §A *does* supply is the **PGx test** cost, a different quantity: 81418
  **$917.08**, CLFS national, CY2026 — relevant to the PGx arm's test cost, not
  to the cost of acting.

### `cost_partner_carrier_panel` — stored $300, tier `derived`

- **81443, $2,448.56, CLFS national, CY2026** — 8.2× the stored retail figure.
  Same retail-vs-allowed genre gap as `cost_wgs`.

### `chip_detection_share_monogenic` — supporting evidence, not a cost

- **81212 (three BRCA founder variants), $440.00, CLFS national, CY2026** is the
  CPT analogue of the FDA-authorized three-variant consumer report this
  parameter is built on. It prices the narrow test against 81162's $1,824.88 for
  full sequence + dup/del. Useful as corroboration of the scope argument; it
  does **not** source the 0.10 detection share, which stays `derived`.

---

# §E. Cross-checks, and one discrepancy left open

## Claims-derived allowed amounts, data year 2024 (national)

From the CMS API, "Medicare Physician & Other Practitioners — by Geography and
Service". **Genre: claims-derived average allowed amount, professional component
only, DY2024** — a different quantity from a CY2026 fee-schedule amount, and
locality/modifier-blended rather than national-standardized.

| code | place of service | avg submitted **charge** | avg **allowed** | avg **paid** | n services |
| --- | --- | --- | --- | --- | --- |
| 45378 | facility | $1,419.27 | **$242.24** | $186.64 | 287,069 |
| 45378 | office | $1,484.67 | **$281.26** | $211.86 | 16,075 |

Two things this establishes:

1. **Setting share.** 287,069 facility services against 16,075 office services
   — colonoscopy is overwhelmingly a facility procedure. So the HOPD/ASC all-in
   figures in §C.3, not the office figure, are the ones that should carry weight
   in a surveillance model.
2. **An unreconciled gap, stated rather than smoothed.** DY2024 average allowed
   for 45378 in a facility is **$242.24**; the CY2026 national PFS facility
   amount computed here is **$164.67** — the claims average is 47% higher.
   Candidate explanations, none asserted: (a) different fee-schedule year —
   CY2024 RVUs and conversion factor differ from CY2026, and the CY2026 rule
   applied an efficiency adjustment to work RVUs; (b) the claims mean blends
   modifier and multiple-procedure variants; (c) claims reflect actual locality
   GPCIs rather than 1.000. **Settling document: the CY2024 PPRRVU file**
   (`RVU24x.zip`) — compute 45378's CY2024 facility amount and see whether (a)
   accounts for it. Until then this is an open item, not a correction to either
   figure.

## Method check on the PFS derivation

Three exact matches (45380, 45385, 45384) between amounts computed here from the
primary RVU file and amounts independently compiled in the CY2026 endoscopy
guide from CMS-1832-F Addendum B. The derivation method is sound.

## A genre trap checked and avoided

The CMS API dataset "Medicare Outpatient Hospitals — by Geography and Service"
(DY2024) was queried for the colonoscopy codes and **returned nothing** for
45378, 45380, 45385, G0105 and G0121. Inspection of all 3,341 national rows
shows the file covers **comprehensive APCs only**, and its amounts are
**claim-level bundles**: APC 5313 shows average allowed $2,692.11 against
average submitted charges of $19,229.73. Had the APC-level $2,692 been lifted
out as "the CMS colonoscopy facility rate" it would have been wrong by roughly
**2.2×** against **APC 5312's $1,223**, which is where the colonoscopy codes
actually sit — and wrong in kind as well as in magnitude, because it is a
whole-claim aggregate rather than a procedure rate. (It happens to fall within
5% of APC 5313's $2,836, which is the coincidence that makes the trap
dangerous: 5313 is the *EMR* tier, not the screening tier.) Recorded because
the near-miss is instructive.

---

# §F. Everything still unavailable, with its settling document

| item | status | document that settles it |
| --- | --- | --- |
| OPPS + ASC facility rate for **G0105** and **45378** specifically | **UNSOURCED** (substitute supplied: 45380, APC 5312) | CY2026 OPPS **Addendum B** (CMS-1834-FC) and ASC **Addendum AA**, by HCPCS |
| **Visit count over the horizon** for `intervention_cost_standard` | **UNSOURCED** — not a rate question | a guideline or costed care pathway specifying follow-up frequency for the finding class |
| Surveillance **interval and horizon** behind `gene_anchors` `cost: 1_500` | **UNSOURCED** — not a rate question | the engine's own protocol choice; `econ/lynch_surveillance.py` records that the interval literature shows **no** incremental benefit from annual over longer intervals (Engel 2018, PMID 30063918) |
| Plausibility of **81416** at $12,000 | reported accurately, plausibility flagged | CY2026 CLFS gapfill / crosswalk payment determination for 81416 |
| CLFS rate for **81436**, **81433** | **not on the CY2026 CLFS** | CY2026 CLFS gapfill determination, or contractor pricing if `L`-indicator |
| Drug-cost differential for `intervention_cost_pgx` | **out of scope for PFS/CLFS** | NADAC or Part D unit-cost delta between index and substitute agent |
| DY2024 claims allowed $242.24 vs CY2026 derived $164.67 for 45378 | **open** | CY2024 PPRRVU file (`RVU24x.zip`) |
| **Locality-adjusted** amounts (all PFS rows are national, GPCI = 1.000) | by design | `GPCI2026.csv` Addendum E — apply the target locality's PW/PE/MP GPCIs |
| **Price year of every §A CLFS amount** (schedule year CY2026; price year either H1-2016 private-payer median or the code's gapfill year) | **open — see the §A warning** | the code-specific CLFS Preliminary/Final Payment Determination |
| Price year of `bia_annual_offset_per_actionable` ($900/person/yr, `assumption`, **no `year=`**) | **out of scope here** — its `scope_citation` is "ISPOR BIA Task Force", a methods reference, not a fee schedule | a budget-impact study reporting a per-person offset with a stated price year |

## Parameter sweep re-run at the end of this work

`econ/params.py` was **edited by a concurrent session while this document was
being written** (a new `bia_annual_offset_per_actionable` appeared, shifting line
numbers). The tier / `scope_citation` sweep was therefore re-run against the
final state of the file. Result: **only two parameters carry a
fee-schedule-shaped `scope_citation` demand**, and both are addressed in §D —
`intervention_cost_standard` (CMS PFS search URL) and
`intervention_cost_monogenic` (ACMG gene list, which METHODS-AUDIT T3 says
should become CLFS + PFS). The one newly-added monetary parameter,
`bia_annual_offset_per_actionable`, names a methods task force rather than a fee
schedule, so no CMS rate is owed to it — though it carries **no price year at
all**, which is a defect of the same family and is logged above.

No other cost parameter in the current file names a fee schedule. The
enumeration is complete as of the final state of `econ/params.py`.

## Rules this document followed

- Every rate carries its **fee-schedule year**. No publication year is presented
  as a price year.
- Every rate states its **setting** and whether it is national or
  locality-adjusted.
- Every rate is labeled **allowed amount**, and charge and paid amounts appear
  only where explicitly identified as such.
- **No rate and no year was invented.** Where a figure was unavailable it is
  labeled and the settling document named. Where an exact quantity was
  unavailable but a defensible dated substitute existed, the substitute is given
  **with its year and its direction of bias**, and labeled as a substitute.
- No `.py` file was modified; nothing was committed or pushed.
