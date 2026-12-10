# Economic Evidence Registry

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-13. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Sourced parameters for finding classes that previously carried no economic
model. Every number carries its citation, currency and price year. Nothing
here has been silently normalized across price years or discount rates.

**Status: RESEARCHED, NOT YET IMPLEMENTED.** These are inputs for the economic
layer, recorded so the decision trail survives. Implementation is gated on the
disposition work.

---

## The finding that reframes several classes

`HFE` heterozygotes and mild variants have **no defensible personal-health
economic pathway**, and this is a positive finding rather than a gap.

Pilling et al., *BMJ* 2019;364:k5222 (PMID 30651232), n=451,243, 7-year
follow-up: C282Y homozygous men reached OR 411.1 for hemochromatosis and
15.7% developed ≥1 core incident condition against 5.0% of non-carriers.
**C282Y heterozygotes showed no excess morbidity (p=0.78).** C282Y/H63D
compound heterozygotes did not survive multiple-testing correction.

Every hemochromatosis cost-effectiveness analysis in the literature prices the
**C282Y-homozygote** pathway. Building one for a heterozygote would require
inventing the baseline risk the largest cohort study reports as absent.

| Class | Defensible? | Disposition |
|---|---|---|
| HFE C282Y het / H63D / S65C | **No** | no actionable pathway |
| HFE C282Y/H63D compound het | Partial | modifier only; one-off iron studies as a **cost** |
| Recessive carrier, personal arm | **No** | value lives in the reproductive arm |
| Recessive carrier, reproductive arm | **Yes** | priced, dominant |
| Cascade testing, dominant actionable | **Yes** | priced |
| Confirmatory testing | Cost only | never carries benefit |
| PGx, per drug–gene pair | **Yes** | conditional on exposure |

---

## MEFV and recessive carriers — the evidence runs against a personal pathway

Eurofever/PRINTO classify a single pathogenic MEFV variant as a
**non-confirmative genotype**. Cam et al., *Rheumatology* 2025;64:5726
(PMID 40512183): of 84 heterozygous carriers on colchicine who attempted
discontinuation, **72 (85.7%) remained off therapy** over 3.46±1.98 years.

ACMG is explicit that *reproductive decision-making is the established metric
for clinical utility of population carrier screening* (Gregg et al.,
*Genet Med* 2021;23:1793, PMID 34285390).

Heterozygote personal-health implications must be **whitelisted gene by gene**
(GBA1, HBB, dominant-acting cancer genes), never assumed by class.

---

## Reproductive arm — priced

Schofield D, et al., *Eur J Hum Genet* 2025;33(9):1180–1187,
doi:10.1038/s41431-025-01835-8.

| Parameter | Value | Source |
|---|---|---|
| Intervention | 569-condition couple-based expanded carrier screening | Schofield 2025 |
| Comparator | no screening / 3-gene / 300-condition panels | Schofield 2025 |
| Perspective | health service **and** societal, reported separately | Schofield 2025 |
| Horizon | lifetime, single birth cohort | Schofield 2025 |
| Detection | 159.2 affected fetuses per 100,000 vs 55.2 (guideline panel), n=346,790 | Haque, *JAMA* 2016;316:734, PMID 27533158 |
| Uptake | 50% base case (SA 25/34/69/75%) | Schofield 2025 |
| Cost | **A$805/couple, 2021–22 AUD** | Schofield 2025 |
| QALY | 78,974 total lifetime QALYs of the expanded panel's birth cohort (95% CI 68,649–91,242; Table 1, which prints 78.9 thousand): a TOTAL, not a gain, though the paper's text calls it one. The gains are about 10.0 thousand against no screening (68.9), 9.4 thousand against the 3-gene panel (69.5) and 0.6 thousand against the 300-condition panel (78.3); the table's life-years fall (113,253 to 102,817) while its QALYs rise, a convention the paper does not define | Schofield 2025, Table 1 |
| Discount | 5% (AU convention) | Schofield 2025 |
| Result | **cost-saving** at the base price against all three comparators (the 3-gene panel's cost difference, A$1.70 against A$1.71 billion, is inside the printed rounding). At a test price 75% higher the ICER against the 300-condition panel is A$68,377 per QALY, above the A$50,000 threshold, so it is already not cost-effective there (against the 3-gene panel A$9,718 per QALY; against no screening still cost-saving). The table's "−75%" row applies −25% (109.8 = 0.75 × 146.6 million) | Schofield 2025, Table 2 and p. 1184 |

**Gate:** value = P(reproductive intent) × P(partner carrier, same gene). Zero
expected value without reproductive intent — this is couple-conditional, not a
property of the sequenced person.

---

## Cascade testing — priced, for dominant actionable findings only

| Parameter | FH | Lynch / population |
|---|---|---|
| Uptake | 40% combined contact (95% CI 37–42) | 70% inform × 20% tested = **14% effective** |
| Yield | 44.76% (range 30–60.5); 1.65 new cases per index | 50% carrier (38–63) |
| Cost | **£536 per index family** | assay $250 (188–313), **2020 USD** |
| ICER | **£13,996/QALY** | **£11,008/QALY** (Lynch, NICE DG27) |
| Discount | 3.5% | 3% |

Qureshi N, et al., *Health Technol Assess* 2023, doi:10.3310/CTMD0148.
Guzauskas GF, et al., *Ann Intern Med* 2023;176(5):585–595, doi:10.7326/M22-0846.
Snowsill, *HTA* 2017;21(51), PMID 28895526.

**Supports:** autosomal dominant, high penetrance, actionable (FH, Lynch,
HBOC, ACMG SF). **Does not support:** HFE mild variants, recessive carriers
(that is a reproductive cascade), VUS, low-penetrance alleles.

For a C282Y-homozygote proband the sibling parameter is **1/4 homozygous**,
not the 0.50 used for dominant conditions.

---

## Confirmatory testing — a cost, never a benefit

Tandy-Connor et al., *Genet Med* 2018;20:1515, PMID 29565420: **40% of
variants in direct-to-consumer raw data were false positives** on
clinical-grade retest.

Apportionment: `E[value] = P(true positive) × V(downstream) − C(confirm)/P(true positive)`.
The screening arm absorbs every confirmation, including the negatives. At
PPV 0.60, each confirmed HFE true positive costs $65.36/0.60 ≈ **$109 (2025 USD)**.

---

## PGx — the exposure probability that was missing

This is the parameter whose absence left the comparator unestablished on every
economic result.

Chanfreau-Coffinier C, et al., *JAMA Netw Open* 2019;2(6):e195345,
PMID 31173123. n=7,769,359, 6-year window: **54.8% received ≥1 CPIC Level A
drug; 37.9% were newly prescribed one.** New starts are the correct pre-emptive
parameter — only new prescriptions are guidable.

Per-drug new-start rates: tramadol 11.9%, simvastatin 6.9%, codeine 6.8%,
clopidogrel 4.4%, citalopram 3.4%, warfarin 2.6%.

**Generalisability caveat that must travel with the number:** the VHA cohort is
older and 90.4% male. Treat 37.9%/6y as an **upper bound** for a
consumer-genomics population and widen sensitivity downward.

| Parameter | Value | Source |
|---|---|---|
| Effect | ~30% reduction in odds of clinically relevant ADRs | Swen et al., *Lancet* 2023;401:347–356 |
| Cost | €124/patient (2017–20 EUR); US proxy CPT 81418 $917.08 (2025 USD) — a ~7× gap, run as scenario | Fragoulakis 2025; CMS CLFS |
| ICER | **€12,020/QALY** (95% CI 10,957–13,356) | Fragoulakis V, et al., *eClinicalMedicine* 2025;91:103686 |
| Test cost excluded (sunk genome) | **cost-saving ≈ €103.6/patient** | Fragoulakis 2025 |

Counterweight: Morris SA, et al., *Clin Pharmacol Ther* 2022;112:1318–1328 —
of 108 studies 71% cost-effective, **20% not**. Failures cluster where exposure
probability is low.

**Structural point:** the genome is already sequenced, so genotyping is sunk.
The marginal question is
`E[value] = P(exposed) × P(actionable diplotype) × ΔADR × (cost + disutility averted)`,
priced **per drug–gene pair** — exposure varies by an order of magnitude across
pairs, so a lump PGx score is not meaningful.

---

## ABCA3 — incidence sourced, cost a labeled default (2026-09-30; cost 2026-10-30)

Implemented in `econ/reproductive_information.CONDITION_EVIDENCE` and shown
beside the partner-testing line. ABCA3 is now in
`risk/clinical_variants._RECESSIVE_CARRIER_GENES`; before that an ABCA3
heterozygote was reported as inheritance unknown and never reached partner
testing.

**Incidence — the repository table and the literature disagree.**

| Estimate | Figure | Basis | Source |
|---|---|---|---|
| Repository table | heterozygotes 0.071% (96 variants); ~1 in 7.9 million affected | ClinVar P/LP with review criteria only | Gruzin 2025, PMID 40677268 |
| European descent | ~1 in 3,100 (carriers 3.6%) | Hardy–Weinberg from a Missouri newborn cohort only (the same paper's ESP data run higher: carriers 5.0% European, 3.9% African); counts computationally predicted variants, so likely an overestimate | Wambach JA et al., *Pediatrics* 2012;130:e1575, PMID 23166334 |
| African descent | ~1 in 18,000 (carriers 1.5%) | as above | as above |
| US births | ~1 in 40,000; ~100 infants a year | secondary: a review citing a textbook chapter and gnomAD | Nevel RJ et al., *NeoReviews* 2025, PMID 40306683 |

The partner figure keeps the table's value and states the published ones
beside it. Whether a carrier should be shown a published figure instead is
a project decision, made 2026-10-01 for v1.1: the table's value is kept, with the published estimates and the disagreement stated beside it. The partner and post-negative-test figures are not withheld.

**Outcomes, conditional on disease.** Wambach JA et al., *Am J Respir Crit
Care Med* 2014, PMID 24871971: 185 children with biallelic disease referred
to two centers; 81% presented at birth; by age one, 62% had died and 10% had
a lung transplant, and every null/null child had one or the other. A
referred, severe cohort, so these are not population rates. Since
2026-10-30 two of them are the shares in the labeled cost below (149 of 185
presented with respiratory symptoms at birth; 17 of 185 had a transplant by
age one), checked against the full text.

**Cost — a labeled default, a floor (project, 2026-10-30: "Apply a labeled
default", under the 2026-10-15 rule that everything has a cost).** No ABCA3
cost of illness is published, so the cost is built from US prices of the two
first-year hospital events, each at the share of affected children who had
it (`CONDITION_EVIDENCE["ABCA3"]["cost_of_condition"]`):

| Part | Share | US price | 2024 USD |
|---|---|---|---|
| Newborn stay with respiratory distress syndrome | 0.81 (Wambach 2014: 149 of 185) | $55,000 mean hospital cost, 2011, 31.3 days, 75,100 stays (HCUP Statistical Brief #163, Table 2; charges converted by cost-to-charge ratios) | $77,478.36 (CPI-U medical) |
| Lung transplant | 0.09 (Wambach 2014: 17 of 185) | $186,440.33 CY2024 Medicare national average total payment, MS-DRG 007, 639 discharges (data.cms.gov) | $186,440.33 |
| **First-year hospital cost per affected child** | | | **$79,537.10** |

The transplant share was 0.10 until decision D-002 (2026-10-30) corrected it to match its count; the cost was then
$81,401.50.

It is a floor: the HCUP stay is mostly preterm infants (a term infant with the
condition usually stays longer); Medicare's transplant payment is
adult-weighted and leaves out organ acquisition; care after the first year,
later-onset disease and physician fees are not priced. It is labeled
"Hypothetical, based on assumptions", is the cost of a prospective child's
condition, and enters no total; the carrier is given no value.

Nearest proxy, not used: Seidl E et al., *Thorax* 2022;77:781, PMID 35149583
(chILD-EU; 445 children, 10 countries). Direct medical cost is €19,818 per
patient **per 3 months**, measured over the quarter before registry entry
(the most expensive one), valued at German unit costs with base year 2015,
drugs excluded, all-cause childhood ILD. The authors state the results
"cannot be used to estimate the overall economic burden in anyone's
jurisdiction."

**Rejected.** An unpublished ABCA3 cost-of-illness estimate (about $99M a
year in the US) whose line items do not sum, whose incidence citation is an
immunology journal, and which applies 60 ICU days to every biallelic
genotype.

---

## Price-year and discount-rate warning

Five incompatible bases are in play: CMS CLFS 2025 USD; Guzauskas 2020 USD at
3%; Fragoulakis 2017–20 EUR undiscounted over 18 months; Schofield 2021–22 AUD
at 5%; Qureshi/Snowsill GBP at 3.5%.

Discount rates differ by jurisdiction — an Australian QALY at 5% is not
interchangeable with a US one at 3%. **No figure above has been normalized.**
Any combination must inflate and PPP-convert explicitly, and say so.
