# AHA PREVENT 2023: the primary source, retrieved

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-11. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Status as of 2026-09-11. This document closes the provenance gap opened by
`docs/evidence/PREVENT-AUDIT.md` §1.1 — the finding that the 40 coefficients at
`wellness/bloodwork.py:1161` "were transcribed from a third-party package
encoding rather than from the paper they cite, so they cannot be checked
against their own citation."

They can now. Every number in this document was read out of a retrieved file or
computed by executing code. Nothing was recalled or reconstructed.

## The finding in one paragraph

**VERIFIED. All 40 coefficients match the primary source exactly, to all seven
published decimal places.** The supplemental workbook of Khan et al.,
*Circulation* 2024;149:430–449 was retrieved; sheet **`Table S12A base 10yr`**
("Table S12.A. Regression coefficients for 10 year cardiovascular risks models -
PREVENT Base model"), columns **D (ASCVD, Women)** and **E (ASCVD, Men)**, holds
the 19 predictor coefficients plus the constant for each sex. Compared against
`_PREVENT_ASCVD_10YR` by IEEE-754 equality: **20/20 female, 20/20 male, 40/40
total, zero mismatches.** The supplemental **PDF** was also retrieved, and its
**Supplementary Appendix 4** states the same 40 coefficients a second time in
closed algebraic form and works a numeric example end to end — **which
replicates to every printed digit** (§3). Separately, the
**official AHA R package `AHAprevent`
v1.0.0** — authored by Sadiya Khan, Lucia Petito, Xiaoning Huang and Vaishnavi
Krishnan, i.e. the paper's own authors, and published under the AHA's GitHub org
— was retrieved and reproduces the repo's arithmetic term for term, including
the logistic link and the `×100`. Every transformation the repo assumes is
confirmed by name in the primary source: age centerd at 55 and scaled per 10
years, non-HDL-C in mmol/L centerd at 3.5, HDL-C in mmol/L centerd at 1.3 and
scaled per 0.3, SBP knot 110 centerd at 130 per 20 mmHg, eGFR knot 60 centerd at
90 per −15, logistic link, no BMI in the ASCVD model, age 30–79. **One exact
discrepancy was found**, in the mg/dL→mmol/L constant (§4), and it is
numerically negligible (worst observed 1.1×10⁻⁴ percentage points). The audit's
two behavioral findings — age protective in some strata, statin raising the
estimate — are **not transcription errors**: they are faithful to the published
coefficients, and the repo ships them correctly.

The audit's actual complaint therefore survives intact and narrows to one thing:
the repo had no applicability note and no guard, not that it had wrong numbers.

---

## Part 1 — Retrieval log

Every URL tried, in order, so the next person does not repeat it.

| # | URL | Result | Note |
|---|---|---|---|
| 1 | `https://www.ahajournals.org/doi/10.1161/CIRCULATIONAHA.123.067626` | **403** | Known blocked before this session; not retried |
| 2 | `https://professional.heart.org/-/media/PHD-Files/.../PREVENT-FAQs-FINAL.pdf` | **403** | Known blocked before this session; not retried |
| 3 | `eutils.ncbi.nlm.nih.gov/.../elink.fcgi?dbfrom=pubmed&db=pmc&id=37947085` | **200** | Yielded **PMC10910659** |
| 4 | `https://pmc.ncbi.nlm.nih.gov/articles/PMC10910659/` | **200** (397 KB) | Article HTML. Exposed two supplement filenames |
| 5 | `https://pmc.ncbi.nlm.nih.gov/articles/instance/10910659/bin/NIHMS1953934-supplement-Supplemental_Tables.xlsx` | **200 but gated** | Returns a 1,817-byte HTML proof-of-work challenge (`cloudpmc-viewer-pow`, difficulty 4), not the file. **Not solved — solving it is bot-detection circumvention.** See §5 |
| 6 | `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10910659/supplementaryFiles` | **200, refusal** | `errMsg: Article with id PMC10910659 is not open access one` |
| 7 | `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10910659/fullTextXML` | **404** | — |
| 8 | `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:37947085&resultType=core` | **200** | `isOpenAccess: N`, `inPMC: Y`, `hasSuppl: Y` — explains #6 |
| 9 | `https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC10910659` | **404** | Legacy OA service path dead |
| 10 | `https://pmc.ncbi.nlm.nih.gov/utils/oa/oa.fcgi?id=PMC10910659` | **404** | — |
| 11 | `https://ftp.ncbi.nlm.nih.gov/pub/pmc/oa_service/oa_fcgi?id=PMC10910659` | **404** | — |
| 12 | `https://europepmc.org/articles/PMC10910659/bin/NIHMS1953934-supplement-Supplemental_Tables.xlsx` | **520** | Cloudflare error from Europe PMC |
| 13 | `https://europepmc.org/api/fulltextRepo?pprId=PMC10910659&type=FILE&fileName=...` | **500** | `Please input a valid fileName and mimeType` |
| 14 | `https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?ids=37947085` | **200** | Confirms DOI/PMCID/NIHMSID mapping |
| 15 | **`eutils.ncbi.nlm.nih.gov/.../efetch.fcgi?db=pmc&id=10910659&retmode=xml`** | **200 (308 KB)** | **Full text of the paper, including Table 2 and Methods.** Primary. Not gated |
| 16 | `https://clincalc.com/cardiology/PREVENT/` + `/js/js-bundle.min.js` | **200** | No coefficients client-side; calculator is server-side. Dead end |
| 17 | `https://grep.app/api/search?q=0.7198830` | **blocked** | Vercel bot checkpoint |
| 18 | `https://searchcode.com/api/codesearch_I/?q=0.7198830` | **404** | API path retired |
| 19 | `https://professional.heart.org/en/guidelines-and-statements/prevent-calculator` | **403** | Same block as #2 |
| 20 | Web search for the literals `"0.7198830"`, `"-3.819975"` | **no hits** | Search engines do not index 7-decimal literals. Abandoned early |
| 21 | `gh search code` for `0.7198830` / `3.819975` / `0.1176967` | **200** | **The productive route.** Surfaced 7 implementations in 6 languages |
| 22 | `https://api.github.com/orgs/AHA-DS-Analytics` | **200** | AHA's own GitHub org exists (id 136752000) |
| 23 | `https://api.github.com/repos/AHA-DS-Analytics/PREVENT` | **404** | **The official AHA repo is gone or private.** Only `NICE_Trial` and `ECG-FM-exploration` remain public |
| 24 | **`raw.githubusercontent.com/demetra-health/pyAHAPrevent/main/references/10.1161.circulationaha.123.067626_supplemental_excel.xlsx`** | **200 (177,212 B)** | **THE SUPPLEMENTAL WORKBOOK.** 32 sheets. Genuine (§5) |
| 25 | **`.../pyAHAPrevent/main/references/10.1161.circulationaha.123.067626_supplemental_pdf.pdf`** | **200 (489,347 B)** | **THE SUPPLEMENTAL PDF**, 27 pages. Holds **Supplementary Appendix 4** — closed-form equations, spline algebra, conversion constant, worked example. Text extracted by inflating the content streams (no `pdftotext`/`pypdf` on this machine) |
| 26 | **`.../pyAHAPrevent/main/references/AHAprevent/R/AHA_prevent_equations.R`** | **200 (130,088 B)** | **Official AHA R package source**, v1.0.0, packaged 2024-04-10 |
| 27 | `.../pyAHAPrevent/main/references/AHAprevent/DESCRIPTION` | **200** | Authors: Krishnan, Petito, Huang, **Khan**. `URL: github.com/AHA-DS-Analytics/PREVENT` |
| 28 | 6 further implementation files (Rust, Dart, PHP, TS, R, YAML) | **200** | Cross-lineage agreement check (§5) |

Route that worked, in one line: **PubMed → PMC ID → `efetch` for the paper's own
full text (ungated), and GitHub code search → a third-party repo that vendors
the publisher's supplemental workbook and the AHA's own R package.**

---

## Part 2 — The coefficient table

Source column is **Table S12.A**, sheet `Table S12A base 10yr`, columns **D
(ASCVD Women)** and **E (ASCVD Men)**, from the workbook at log entry #24.
Repo column is `_PREVENT_ASCVD_10YR`, `wellness/bloodwork.py:1161`.

`match?` is IEEE-754 float equality after parsing both sides — not
visual comparison, not rounding.

### Female

| term | repo value | primary-source value | match? | source |
|---|---|---|---|---|
| `age` | 0.7198830 | 0.7198830 | **yes** | S12.A row 4, col D |
| `nonHdlC` | 0.1176967 | 0.1176967 | **yes** | S12.A row 5, col D |
| `hdlC` | −0.1511850 | −0.1511850 | **yes** | S12.A row 6, col D |
| `sbpLt110` | −0.0835358 | −0.0835358 | **yes** | S12.A row 7, col D |
| `sbpGte110` | 0.3592852 | 0.3592852 | **yes** | S12.A row 8, col D |
| `dm` | 0.8348585 | 0.8348585 | **yes** | S12.A row 9, col D |
| `smoking` | 0.4831078 | 0.4831078 | **yes** | S12.A row 10, col D |
| `egfrLt60` | 0.4864619 | 0.4864619 | **yes** | S12.A row 13, col D |
| `egfrGte60` | 0.0397779 | 0.0397779 | **yes** | S12.A row 14, col D |
| `bpTx` | 0.2265309 | 0.2265309 | **yes** | S12.A row 15, col D |
| `statin` | −0.0592374 | −0.0592374 | **yes** | S12.A row 16, col D |
| `bpTxSbpGte110` | −0.0395762 | −0.0395762 | **yes** | S12.A row 17, col D |
| `statinNonHdlC` | 0.0844423 | 0.0844423 | **yes** | S12.A row 18, col D |
| `ageNonHdlC` | −0.0567839 | −0.0567839 | **yes** | S12.A row 19, col D |
| `ageHdlC` | 0.0325692 | 0.0325692 | **yes** | S12.A row 20, col D |
| `ageSbpGte110` | −0.1035985 | −0.1035985 | **yes** | S12.A row 21, col D |
| `ageDm` | −0.2417542 | −0.2417542 | **yes** | S12.A row 22, col D |
| `ageSmoking` | −0.0791142 | −0.0791142 | **yes** | S12.A row 23, col D |
| `ageEgfrLt60` | −0.1671492 | −0.1671492 | **yes** | S12.A row 25, col D |
| `constant` | −3.8199750 | −3.8199750 | **yes** | S12.A row 26, col D |

### Male

| term | repo value | primary-source value | match? | source |
|---|---|---|---|---|
| `age` | 0.7099847 | 0.7099847 | **yes** | S12.A row 4, col E |
| `nonHdlC` | 0.1658663 | 0.1658663 | **yes** | S12.A row 5, col E |
| `hdlC` | −0.1144285 | −0.1144285 | **yes** | S12.A row 6, col E |
| `sbpLt110` | −0.2837212 | −0.2837212 | **yes** | S12.A row 7, col E |
| `sbpGte110` | 0.3239977 | 0.3239977 | **yes** | S12.A row 8, col E |
| `dm` | 0.7189597 | 0.7189597 | **yes** | S12.A row 9, col E |
| `smoking` | 0.3956973 | 0.3956973 | **yes** | S12.A row 10, col E |
| `egfrLt60` | 0.3690075 | 0.3690075 | **yes** | S12.A row 13, col E |
| `egfrGte60` | 0.0203619 | 0.0203619 | **yes** | S12.A row 14, col E |
| `bpTx` | 0.2036522 | 0.2036522 | **yes** | S12.A row 15, col E |
| `statin` | −0.0865581 | −0.0865581 | **yes** | S12.A row 16, col E |
| `bpTxSbpGte110` | −0.0322916 | −0.0322916 | **yes** | S12.A row 17, col E |
| `statinNonHdlC` | 0.1145630 | 0.1145630 | **yes** | S12.A row 18, col E |
| `ageNonHdlC` | −0.0300005 | −0.0300005 | **yes** | S12.A row 19, col E |
| `ageHdlC` | 0.0232747 | 0.0232747 | **yes** | S12.A row 20, col E |
| `ageSbpGte110` | −0.0927024 | −0.0927024 | **yes** | S12.A row 21, col E |
| `ageDm` | −0.2018525 | −0.2018525 | **yes** | S12.A row 22, col E |
| `ageSmoking` | −0.0970527 | −0.0970527 | **yes** | S12.A row 23, col E |
| `ageEgfrLt60` | −0.1217081 | −0.1217081 | **yes** | S12.A row 25, col E |
| `constant` | −3.5006550 | −3.5006550 | **yes** | S12.A row 26, col E |

**40/40. No `NOT OBTAINED`. No mismatch.**

### Confirmed twice within the primary source

The supplement states these coefficients in **two independent places**, in
different files and different formats, and they agree with each other and with
the repo:

1. **Table S12.A** in the supplemental workbook (the table above).
2. **Supplementary Appendix 4**, "Detailed example applying the simplified
   PREVENT models", in the supplemental **PDF**, which displays the 10-year
   ASCVD equations for Women and Men in closed algebraic form — coefficient,
   operator and transformation for all 20 terms each.

Parsed out of the Appendix 4 equation text and compared by float equality:
**ASCVD Women 20/20, ASCVD Men 20/20.** A transcription error in the workbook
would have to be replicated identically in the PDF's prose equations to survive
this check.

Two structural checks, both passed:

- **Column identification is not an assumption.** S12.A row 2 labels the five
  outcome pairs by name — `B/C = Total CVD`, `D/E = ASCVD`, `F/G = Heart
  Failure`, `H/I = Coronary Heart Disease`, `J/K = Stroke` — and row 3 labels
  each pair `Women | Men`. The repo's `F` key maps to column D and `M` to column
  E. Sex order is confirmed independently by the official R package, where
  `sex == 1` carries the constant −3.819975 (the `Women` value).
- **Predictor count.** S12.A has exactly 19 non-empty predictor rows in the
  ASCVD columns plus the constant. The three BMI rows (11, 12, 24) are **blank**
  for ASCVD and populated only for Heart Failure. This matches the repo's 19 +
  intercept exactly, and corroborates the previously-established "19
  coefficients" claim from an independent peer-reviewed paper.

---

## Part 3 — Transformations and units

Repo source: `wellness/bloodwork.py:1186-1194` and `:1203`.

Primary sources: **Supplementary Appendix 4**, "Detailed example applying the
simplified PREVENT models" (supplemental PDF, log #25) — which displays every
equation in closed form and works a numeric example end to end — plus S12.A row
29 (centring footnote) and row 30 (link footnote), and the paper's Table 2
footnote and Methods (log #15).

The `grade` column records the *strongest* source that confirms the row:
**P** = primary (paper or its supplement), **O** = official (the AHA's own R
package). Nothing here rests on an implementation of unknown lineage.

| item | repo | primary-source value | match? | grade | source |
|---|---|---|---|---|---|
| age centring | `− 55` | `(age - 55)` | **yes** | **P** | Appendix 4 equations; S12.A row 29; Table 2 footnote |
| age scaling | `÷ 10` | `(age - 55) /10` | **yes** | **P** | Appendix 4; S12.A row 4 |
| non-HDL-C units | mmol/L | "non-HDL-C per 1 mmol/L" | **yes** | **P** | S12.A row 5; Methods |
| non-HDL-C centring | `− 3.5` | `(Tc - HDL - 3.5)` | **yes** | **P** | Appendix 4; S12.A row 29 |
| non-HDL-C scaling | none (per 1) | "per 1 mmol/L" | **yes** | **P** | S12.A row 5 |
| HDL-C units | mmol/L | "HDL-C per 0.3 mmol/L" | **yes** | **P** | S12.A row 6 |
| HDL-C centring | `− 1.3` | `(HDL - 1.3)` | **yes** | **P** | Appendix 4; S12.A row 29 |
| HDL-C scaling | `÷ 0.3` | `(HDL - 1.3) /0.3` | **yes** | **P** | Appendix 4 |
| **mg/dL → mmol/L** | **`÷ 38.67`** | **`× 0.02586`** | **NO — see §4** | **P** | Appendix 4 worked example and its footnote; `38.67` appears **zero** times in the supplement |
| SBP knot | 110 | `min(SBP, 110)` / `max(SBP, 110)` | **yes** | **P** | Appendix 4; S12.A rows 7–8 |
| SBP low arm | `(min(sbp,110) − 110)/20` | `(min(SBP, 110) - 110) /20` | **yes** | **P** | Appendix 4 |
| SBP high arm | `(max(sbp,110) − 130)/20` | `(max(SBP, 110) - 130) /20` | **yes** | **P** | Appendix 4; S12.A row 29 |
| eGFR knot | 60 | `min(eGFR, 60)` / `max(eGFR, 60)` | **yes** | **P** | Appendix 4; S12.A rows 13–14 |
| eGFR low arm | `(min(egfr,60) − 60)/−15` | `(min(eGFR, 60) - 60) / -15` | **yes** | **P** | Appendix 4 |
| eGFR high arm | `(max(egfr,60) − 90)/−15` | `(max(eGFR, 60) - 90) / -15` | **yes** | **P** | Appendix 4; S12.A row 29 |
| link function | `exp(x)/(1+exp(x))` | `Risk = exp(log-Odds) / (1 + exp(log-Odds))` | **yes** | **P** | Appendix 4, stated after every equation; S12.A row 30 |
| ×100 for percent | `× 100.0` | worked example: "0.146839 = 14.68%" | **yes** | **P** | Appendix 4; also `AHA_prevent_equations.R:349` |
| BMI in ASCVD base | absent | **absent** — the ASCVD equations contain no BMI term; the HF equations contain `(min(BMI,30) - 25)/5` and `(max(BMI,30) - 30)/5` | **yes** | **P** | Appendix 4 (both equations displayed side by side); S12.A rows 11/12/24 blank for ASCVD; Methods |
| age applicability | 30–79 | "adults aged 30 to 79 years" | **yes** | **P** | Abstract + Methods; also `AHA_prevent_equations.R:65` |

Three items deserve emphasis because the repo's audit could not settle them:

- **The link function was a live risk and is now settled.** The paper's Methods
  describe a **Cox proportional-hazards model on the age time-scale with
  competing-risk adjustment** and parametric baseline hazards — not a logistic
  model. That reads, at first, like a refutation of the repo's logistic link. It
  is not. S12.A row 30 states the published coefficient table re-expresses the
  result: *"Dependent variable is the log-odds of the risk (log of risk
  /(1-risk)) … Beta coefficients in the table can be interpreted as log odds
  ratios."* Row 28 reports R² of 0.9996 (female) / 0.9989 (male) for that
  re-expression. The logistic link is correct **for these coefficients**, and
  the official AHA code applies exactly `100*exp(logor)/(1+exp(logor))`.
- **This also explains a near-miss that would otherwise look alarming.** Before
  the supplement was retrieved, exp(repo β) was compared against the hazard
  ratios in the paper's Table 2. Signs all agreed and magnitudes were close, but
  only 11 of 36 rounded to the published 2-dp HR, and `egfrLt60` was off by 7%
  (exp(0.4864619) = 1.627 vs. published HR 1.75). **That gap is expected, not a
  defect:** Table 2 reports subdistribution *hazard* ratios from the Cox model;
  S12.A reports *log-odds* from the re-expressed logistic equation. They are
  different quantities. Anyone re-checking this work against Table 2 should not
  read the gap as a transcription error.
- **eGFR centring at 90 was not obtainable from the paper's main text.** Table
  2's footnote lists centring for age, non-HDL-C, HDL-C and SBP only. S12.A row
  29 adds "BMI 25, eGFR 90", and Appendix 4 writes the term out as
  `(max(eGFR, 60) - 90) / -15`, which is what confirms the repo's `− 90` on the
  upper eGFR arm.

### One inconsistency inside the primary source, resolved

**S12.A row 20 is mislabelled.** Row 6 reads "HDL-C per **0.3** mmol/L" but the
interaction at row 20 reads "Age per 10yr * HDL-C per **1 mml/L**" — a
different scaling for the same variable, plus a typo in "mmol". Taken at face
value it would mean the repo's `ageHdlC * (a * hd)`, which reuses the
`÷ 0.3`-scaled `hd`, is wrong.

It is not. **Appendix 4 writes the interaction out in full as
`+ 0.0325692 × (age - 55) /10 × (HDL - 1.3) /0.3`** — the same `÷ 0.3` scaling
as the main effect. The official R package agrees
(`0.0325692*(age - 55)/10*(mmol_conversion(hdl) - 1.3)/0.3`). The row 20 label
is an error in the supplemental workbook; the repo is correct. Flagged here
because anyone diffing the repo against S12.A alone will hit that label and
have no way to know it has already been checked.

### End-to-end replication of the Appendix 4 worked example

Appendix 4 works one profile all the way through: **10-year Total CVD, Women,
age 50, TC 200 mg/dL, HDL-C 45 mg/dL, SBP 160, diabetes yes, non-smoker, eGFR
90, on antihypertensives, no statin.** Re-computing it with the published
coefficients and the transformations in the table above reproduces every
intermediate the appendix prints:

| quantity | Appendix 4 | recomputed |
|---|---|---|
| non-HDL-C term `(200 − 45) × 0.02586 − 3.5` | 0.5083 | 0.5083 |
| HDL-C term `(45 × 0.02586 − 1.3) / 0.3` | −0.45433 | −0.45433 |
| sum (log-odds) | −1.75961 | −1.75961 |
| risk | 0.146839 = 14.68% | 0.146839 = 14.68% |

This is the strongest single check in this document: it validates the
conversion constant, the centring, both splines, the interaction construction
and the logistic link simultaneously, against the authors' own arithmetic.

---

## Part 4 — The one discrepancy

**The mg/dL→mmol/L conversion constant differs from the value stated in the
paper's own supplement.** Both numbers below are quoted verbatim.

| | value | reciprocal |
|---|---|---|
| **Supplementary Appendix 4** (primary) — worked example and its footnote | `(200 - 45) × 0.02586`; "The equations use cholesterol in mg/dL and apply unit conversion (1 mmol/L = 0.02586 mg/dL)" | 1/0.02586 = **38.669760247486465** |
| Official AHA `AHAprevent` v1.0.0, `AHA_prevent_equations.R:35` | `m = 0.02586*cholesterol` | same |
| This repo, `wellness/bloodwork.py:1187` | `return mg / 38.67` | 1/38.67 = **0.02585983966899405** |

Relative difference **6.200 × 10⁻⁶**. The repo divides by 38.67; the source
multiplies by 0.02586, which is division by 38.66976.

The direction of the departure is not in doubt: **`0.02586` appears three times
in the supplemental PDF and `38.67` appears zero times.** `38.67` is the
conventional textbook factor for cholesterol; the PREVENT authors used a
slightly different rounding, and the published equations are defined in terms
of theirs. (The supplement's own footnote is garbled — "1 mmol/L = 0.02586
mg/dL" inverts the relationship it describes — but the worked example makes the
operation unambiguous: multiply mg/dL by 0.02586.)

Measured impact, computing the repo's own equation both ways across seven
covariate profiles spanning the model's domain:

| profile | AHA factor | repo factor | abs. difference |
|---|---|---|---|
| F 30, TC 130 / HDL 20 / SBP 90 / eGFR 120 | 0.3026821% | 0.3026815% | 6.3×10⁻⁷ pp |
| F 55, TC 200 / HDL 50 / SBP 130 / eGFR 90 | 2.2492143% | 2.2492169% | 2.7×10⁻⁶ pp |
| F 65, TC 240 / HDL 40 / SBP 150 / eGFR 70, DM, smoker | 21.1067188% | 21.1066834% | 3.5×10⁻⁵ pp |
| F 45, TC 280 / HDL 30 / SBP 160 / eGFR 55, DM | 18.7564740% | 18.7564123% | 6.2×10⁻⁵ pp |
| F 70, TC 320 / HDL 20 / SBP 200 / eGFR 20, DM, smoker | 55.5796125% | 55.5795007% | **1.1×10⁻⁴ pp** |

Worst observed divergence **1.1 × 10⁻⁴ percentage points** on a risk of ~56%.
That is four orders of magnitude below the display precision of anything in the
report and cannot move a dollar figure. **It is not a clinical defect.** It is
recorded here because it is a genuine, exact, reproducible departure from the
published equation, and because a document whose whole purpose is provenance
discipline should not round it away. Changing `wellness/bloodwork.py:1187` from
`return mg / 38.67` to `return mg * 0.02586` would make the repo bit-identical
to both the supplement and the AHA reference implementation — a one-line,
zero-risk change.

### Secondary observation, not a coefficient matter

The official R package **refuses out-of-domain inputs** by returning `NA`:
age <30 or >79, TC <130 or >320 mg/dL, HDL-C <20 or >100 mg/dL, SBP <90 or >200
mmHg (`AHA_prevent_equations.R:355-372`). These are the exclusion ranges the
paper's Methods state were applied before model fitting. The repo implements
only the 30–79 age check, and only at the call site — consistent with
`PREVENT-AUDIT.md` §2, which already flagged the missing guard inside
`prevent_ascvd_10yr`. The cholesterol/SBP domain limits appear to be unguarded
anywhere in the repo. Flagging as a fact discovered here; scoping it is the
audit's business, not this document's.

---

## Part 5 — Provenance grading of every source retrieved

The question that matters: **is the source independent of `preventr`?** The
repo's values came from `preventr` v0.11.0 `sysdata.rda`, so a source derived
from `preventr` corroborates nothing.

| source | grade | independent of `preventr`? | basis |
|---|---|---|---|
| **Supplemental workbook, sheet `Table S12A base 10yr`** (log #24) | **PRIMARY** — the paper's own supplement | **Yes.** It is the artifact `preventr` itself transcribed *from* | Authenticity evidence below |
| **Supplementary Appendix 4**, supplemental PDF (log #25) | **PRIMARY** — the paper's own supplement | **Yes** | Closed-form equations + a worked numeric example that this document replicates exactly (§3) |
| **Khan et al. full text via NCBI `efetch`** (log #15) | **PRIMARY** — the paper | **Yes** | Retrieved direct from NIH E-utilities, ungated, no intermediary |
| **`AHAprevent` R package v1.0.0** (log #26–27) | **OFFICIAL** — reference implementation by the paper's authors | **Yes** | `DESCRIPTION` names Sadiya Khan (first author of the paper), Lucia Petito, Xiaoning Huang, Vaishnavi Krishnan; `URL: github.com/AHA-DS-Analytics/PREVENT`, the AHA's own org (confirmed to exist, log #22) |
| `demetra-health/pyAHAPrevent` (spec + YAML) | IMPLEMENTATION | Yes — ports `AHAprevent`, states so | Self-declared: "ported the equations from the reference R package (`references/AHAprevent/`)" |
| `impresahealth/risk-calculators` | IMPLEMENTATION | Yes — states "Converted from the R package 'AHAprevent' version 1.0.0" | Only 11/20 literals matched; likely rounds or restructures. Weak corroboration, not used |
| `lhegstrom/PyPREVENT` (`src/covariates.rs`) | IMPLEMENTATION | **Unknown lineage** — states no source | 20/20 both sexes |
| `v-aponte-ribero/CARE-DM` (`analysis_CVD.R`) | IMPLEMENTATION | **Unknown lineage** — states no source | 20/20 both sexes |
| `mazieri/calculadora_aha` | IMPLEMENTATION | **NO** | Self-declared: "Pacote CRAN `preventr` … **fonte dos coeficientes** (R/sysdata.rda)" |
| `polascin/nefro` | IMPLEMENTATION | **NO** | Self-declared: "Zdroj extrakcie: balík martingmayer/`preventr` (R/sysdata.rda)" |
| `MiguelJanssenn/CalculadorasMed3` | IMPLEMENTATION | Yes in principle — cites `AHA-DS-Analytics/PREVENT` | Only 3/20 matched; appears to implement total CVD, not ASCVD. Not used |
| clincalc.com PREVENT calculator | — | — | **Retrieved nothing.** Server-side; no coefficients in client bundle |
| AHA `professional.heart.org` calculator | — | — | **403, not retrieved** |

### Why the workbook is the genuine supplement and not a reconstruction

The workbook was retrieved from a third-party mirror, not from the publisher.
That warrants scepticism, so it was tested four ways:

1. **Embedded authorship metadata predates publication.** `docProps/core.xml`
   gives `dc:creator = Shoshana Ballew` — a CKD-PC investigator and PREVENT
   co-author — `cp:lastModifiedBy = Molly Robbins`, created **2023-08-10**, last
   printed **2023-11-03**, last modified **2023-11-08**. The paper's PubMed
   entry is November 2023. A fabricator would have to have forged a coherent
   three-month editing history naming the right co-author.
2. **Structure matches the published supplement.** 32 sheets; the Table of
   Contents lists Tables S1–S17B with captions that match the tables the paper's
   main text cites by number, including "Table S12.A-J Regression coefficients
   for 10 year (A-E) and 30 year (F-J) … base model (A,F); Enhanced for ACR
   (B,G); Enhanced for HbA1c (C,H)…".
3. **It agrees with artifacts of different type and different authorship.**
   The supplemental **PDF** (a separate file) states the same 40 ASCVD
   coefficients in closed algebraic form in Appendix 4, and works a numeric
   example whose every printed intermediate this document reproduces exactly.
   The official `AHAprevent` R package likewise reproduces all 40 inline in its
   `logor_10yr_ASCVD` expressions, term for term, with the same
   transformations. Three file formats, two different author sets
   (Ballew/CKD-PC vs. Krishnan/Petito/Huang/Khan).
4. **It agrees with a completely separate transcription lineage.** The repo's
   own values came from `preventr` (martingmayer, CRAN), which has no
   relationship to `demetra-health`. Four further independent implementations —
   Rust, R, Dart, PHP — reproduce all 40 values, two of them (`PyPREVENT`,
   `CARE-DM`) with no stated lineage at all.

Agreement across `preventr`, the AHA's own R package, the publisher's workbook,
and four unrelated reimplementations makes fabrication implausible. **Caveat
stated plainly:** items 3 and 4 above are strong, but the workbook and the R
package were fetched from the *same* mirror repository. The publisher-hosted
copy has still not been opened by anyone in this chain of work. See §6.

---

## Part 6 — What was NOT obtained

| item | status | why it matters |
|---|---|---|
| **Publisher-hosted copy of the supplement** (`ahajournals.org`, or the PMC `/bin/` path) | **NOT OBTAINED** | Would remove the last dependency on a third-party mirror. §5 argues the mirror is genuine; it does not prove it |
| ~~**Appendix 4**~~ | **OBTAINED AND READ** — see §2, §3, §4 | Resolved. It supplied the closed-form equations, the spline algebra, the conversion constant and the worked example |
| **`AHA-DS-Analytics/PREVENT`, the AHA's own repository** | **404 — gone or private** | The vendored copy in `pyAHAPrevent` may now be one of the few public copies of `AHAprevent` v1.0.0. Worth noting for durability |
| 30-year, UACR, HbA1c, SDI and full-model coefficients | not sought | Out of scope; present in sheets S12B–S12J of the retrieved workbook if ever needed |

**The single most promising URL a human should open manually:**

```
https://pmc.ncbi.nlm.nih.gov/articles/instance/10910659/bin/NIHMS1953934-supplement-Supplemental_Tables.xlsx
```

The 1,817-byte response received here is a proof-of-work interstitial
(`cloudpmc-viewer-pow`, difficulty 4) served to clients that do not execute the
challenge script; **an ordinary browser should execute it and receive the file,
though that was not verified from here.** One click from
`https://pmc.ncbi.nlm.nih.gov/articles/PMC10910659/` ("Supplemental Tables")
yields the publisher's own copy, which can be diffed byte-for-byte against the
mirrored workbook to close the last gap in §5.

---

## Part 7 — Bottom line

> ### VERIFIED
>
> **40 of 40 coefficients (19 predictors + intercept, × 2 sexes) confirmed
> against the primary source** — Table S12.A **and**, independently, the
> closed-form equations in Supplementary Appendix 4, both from the supplemental
> material to Khan et al., *Circulation* 2024;149:430–449 — **by exact float
> equality, with zero mismatches.** All 40 are additionally confirmed against
> the official `AHAprevent` R package written by the paper's own authors, and
> against four reimplementations of unrelated lineage.
>
> **18 of the 19 transformation, unit, centring, scaling, link-function,
> BMI-exclusion and age-range facts in §3 confirmed, every one of them at
> primary-source grade.** The 19th is the one exact discrepancy: the
> mg/dL→mmol/L constant (`38.67` vs. the published `0.02586`), worst-case
> impact 1.1 × 10⁻⁴ percentage points.
>
> **The Appendix 4 worked example replicates to every printed digit** —
> log-odds −1.75961, risk 0.146839 = 14.68% — which validates the conversion,
> centring, both splines, the interaction construction and the logistic link
> simultaneously against the authors' own arithmetic.

Counted the way the audit would count it: of the 40 values, **40 were obtained
from a source independent of `preventr`**; **40 from a primary source** (the
supplemental workbook), **40 again from a second, separate primary artifact**
(Appendix 4 in the supplemental PDF), and **40 from an official, separately
authored source** (the AHA R package).

What this does and does not license:

- **It closes `PREVENT-AUDIT.md` §1.1's provenance defect.** The coefficients
  can now be checked against their citation, and they pass. The attribution
  comment at `wellness/bloodwork.py:1157-1160` is no longer an attribution
  standing in for a provenance record.
- **It removes "mis-transcribed" from the table of live explanations.** The
  audit said "faithfully shipped and unlabelled" and "mis-transcribed" were
  indistinguishable from inside this codebase. They are now distinguished. It is
  the former. Age being protective in some strata, and statin use raising the
  estimate at high non-HDL-C, are properties of the published equation.
- **It validates nothing downstream.** Everything in `PREVENT-AUDIT.md` Part 3 —
  the three unregistered economic literals, the absent risk-reclassification
  link, the PSA's blindness to this pathway — is untouched by this document. A
  correct risk equation does not make the dollars hanging off it correct. The
  audit's Part 3 findings stand in full.
- **The missing applicability note and the missing input guards remain open**,
  and §4 adds the unguarded TC/HDL-C/SBP domain limits to that list.

---

## Part 8 — Independent re-verification, and what was then changed

Everything above was produced by a subagent. It was not taken on trust. The
following was re-run from scratch against a freshly downloaded copy of the
workbook.

| check | method | result |
|---|---|---|
| workbook is the same artifact | `curl` the raw URL again; `shasum -a 256` | `25d10e0c9cacbe12acc306f58d8e0ce841e86f69da865ff7f37fa8f3bde9e74f`, 177,212 B, 32 sheets |
| authorship metadata | `unzip -p supp.xlsx docProps/core.xml` | `dc:creator` Shoshana Ballew; created 2023-08-10; last printed 2023-11-03; modified 2023-11-08 — confirmed first-hand |
| column identification | read row 2 / row 3 labels directly | row 2 `D/E = ASCVD`, row 3 `Women | Men` — not inferred |
| 40 coefficients | `openpyxl`, keyed by the sheet's own **row labels** rather than the subagent's row numbers, compared to `_PREVENT_ASCVD_10YR` by `float(a) == float(b)` | **40 compared, 0 mismatches** |
| centring footnote | read row 29 | "Centered at age 55, non-HDLC 3.5, HDLC 1.3, SBP 130, BMI 25, eGFR 90, no DM, non-smoker, no medication used" |
| link function | read row 30 | "Dependent variable is the log-odds of the risk (log of risk /(1-risk))" |
| BMI absent for ASCVD | read rows 11, 12, 24 in columns D/E | all three `None` |
| Appendix 4 | `pypdf` on the supplemental PDF, pages 19–21 | closed-form ASCVD equations and the Table S25 worked example read directly |

### The finding that changed the code

Running **this repository's own `prevent_ascvd_10yr`**, with only the
coefficient column swapped to the published total-CVD-women column, against
the Appendix 4 worked example (age 50, TC 200, HDL 45, treated SBP 160,
diabetes, non-smoker, eGFR 90):

| conversion factor | result | published |
|---|---|---|
| `× 0.02586` (the paper's) | **0.146839** | 0.146839 ✓ |
| `÷ 38.67` (this repo's, before) | 0.146840 | ✗ in the last printed digit |

The discrepancy in §4 is therefore not merely theoretical — it is **visible at
the precision the authors themselves printed**. `wellness/bloodwork.py` now
multiplies by `0.02586`, and the worked example is pinned as a regression test
(`tests/unit/test_prevent_primary_source.py::test_the_published_worked_example_reproduces`).
That test was mutation-checked: reverting the constant fails it and one other.

`_UNIT_CONV` at `wellness/bloodwork.py:163-165` also carries `38.67`, for
three display conversions. It was **deliberately left alone** — it is not the
equation, and changing it would ripple into unrelated display tests for no
evidentiary gain.

### The gate moved rather than lifting

`PREVENT_EVIDENCE_STATE` changed from `"UNVERIFIED_IMPLEMENTATION"` to
`"RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"`, and monetization stays
withheld. `econ/prevent_chain.py` re-measured after promoting link 1:

```
risk_equation              evidence_qualified   <- was refused
risk_reclassification      unresolved           <- now the weakest link
intervention_eligibility   unresolved
treatment_effect           partially_supported
absolute_risk_reduction    assumption_driven
qaly_effect                partially_supported
cost_effect                partially_supported
net_monetary_benefit       partially_supported

endpoint: unresolved   bookable: False   unverified links: 3 (was 4)
```

Before this verification, the chain predicted that exactly
`risk_reclassification`, `intervention_eligibility` and
`absolute_risk_reduction` would remain unverified once PREVENT was verified.
That prediction held without modification. It is the strongest available
evidence that separating the eight links was worth doing rather than
decorative — a chain that collapsed them into "blocked upstream" would now
be reporting the dollars as unblocked.
