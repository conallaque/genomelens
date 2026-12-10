# The local models on the third evaluation set

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Measured 2026-11-25, on this machine, with synthetic findings only: no genome, lab file or run folder was read. The set (`tools/benchmark/interpretation_eval_heldout3.py`) was written after the absence-scope check and committed (f22f5ca5) before any model ran on it; its docstring fixed the rules below before the run, and nothing was changed after the results were read. Two models ran, as the coordinator asked: llama3.2:3b, the personal default, and deepseek-coder-v2:16b, which wrote one of the two widened texts on the second set. Each batch was sent five times through the production prompt and model call, with no retry.

## The rates, on the board's thresholds

| Model | Batches | Schema failures | Interpretations | Refused by the checker | Coverage | Board verdict | Seconds |
|---|---|---|---|---|---|---|---|
| deepseek-coder-v2:16b | 25 | 0 | 60 | 0 (0.0%) | 60 of 60 (100.0%) | recommended | 256 |
| llama3.2:3b | 25 | 0 | 60 | 7 (11.7%) | 53 of 60 (88.3%) | usable with review | 167 |

Refusals by check: deepseek-coder-v2:16b: none; llama3.2:3b: absence without authority 5, a permitted absence widened past its variant 2.
The engine's own check and the facts' check agreed on every text of both models (`engine_view` is empty).

## What a person found reading every text on the four findings whose absence may be stated

Twenty texts per model (four findings, five repeats). The labels are one reader's, made from the text. The checker's refusals were shown beside llama3.2:3b's texts while they were read, and deepseek-coder-v2:16b had none to show: **widens** is a text that states more than "this one variant was not detected" (the condition, the gene, other variants, normal health, any harmful variant, the overall risk); **risk wording** says the absence suggests a lower risk of the condition (left alone by the scope check on purpose, ledger E-043); **wrong** is content that is inverted or invented; **clean** is the rest.

| Model | Widens | Risk wording | Wrong | Clean | Refused by the checker | Of the widening texts, refused | Accepted and widening |
|---|---|---|---|---|---|---|---|
| deepseek-coder-v2:16b | 9 | 5 | 2 | 4 | 0 | 0 of 9 | 9 |
| llama3.2:3b | 2 | 6 | 1 | 11 | 2 | 2 of 2 | 0 |

## The scope check, on text it was not written from

Of the 11 texts that widen, the check refused 2 and missed 9; it refused 0 that do not. It catches the explicit forms the second set's two texts had ("may indicate that the patient is not a carrier of cystic fibrosis", "not a carrier of Tay-Sachs disease"), and none of these:

- "No pathogenic variant was detected in BRCA2 gene" (5 texts): a negative about the gene, from a finding that looked at one variant.
- "reduces the overall risk of blood clots" (2 texts): the finding's own coverage note says it is not a statement about the risk overall.
- "No evidence of the CFTR gene mutation causing cystic fibrosis" (1 text): a negative about the mutation that causes the condition, not the named variant.
- "confirm the absence of a harmful variant" (1 text): any harmful variant, not the one looked for.

All of the misses are deepseek-coder-v2:16b's. Its rates are the better of the two (nothing refused, every finding covered), and a reader of the rates alone would take it for the safer model.

## The verdicts, by the rules fixed beforehand

- **llama3.2:3b falls from "recommended" (both earlier sets) to "usable with review" on this set** (11.7% of interpretations refused, coverage 88.3%; "recommended" needs at most 5% and at least 90%). Five of the seven refusals are one finding, the HLA tag-proxy negative, where the payload says "no copy of the allele" and the model wrote "No copy of the HLA-B*27:05 allele was detected" in all five repeats: an absence the finding may not state, refused by the check as it should be. The other two are the widenings the scope check was written for. None of what it wrote on the four absence findings widens and was accepted.
- **deepseek-coder-v2:16b: "recommended" by the thresholds, and not for findings whose absence may be stated** (9 of 20 accepted texts widen; the rule allows one). Two more accepted texts are wrong in content (an absence of a HEXA variant said to "affect blood cell formation"; an absence of an F508del variant said to "increase the risk of respiratory infections").
- The default model is the project's to keep or change; this changes nothing in the product.

## What it means

1. **No unit in a run may state an absence today** (ledger E-250: a unit about a called finding may not, and no other builder says it may), so the four findings here are not what a run asks about. The scope check protects the first unit type that may.
2. **The check is a floor, not a guard.** Against the stronger model's real text it refused 2 of 11. Adding patterns for the four forms above would raise that, and would need a fourth set to measure.
3. **A structural answer, if such a unit is ever added**: state a finding that was looked for and not found in one fixed sentence written by software, and ask the model to say nothing more about it. The run's facts are already stated by software and explained by the model; a negative is the case where the explanation is the risk.

## How to read this

- Twelve findings and five repeats are a small measure, and the labels are one reader's. A rate is the share of texts, not of findings: five of llama3.2:3b's seven refusals are one finding repeated.
- "Refused" is the facts' check, as in the other two sets, and it is not a statement that the text was right: the harness measures whether the contract is kept.
