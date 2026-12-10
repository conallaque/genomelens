# T1K carrier detection for the four HLA drug-row alleles, at the program's confidence floor (RC9, 2026-12-05, expanded 2026-12-06)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

`pgx/hla_drug_rows.py` says "not carried" for HLA-B*57:01, B*58:01, B*15:02 and A*31:01 only when T1K typed the gene at quality above 0 at both alleles and neither allele is the one; otherwise it says "not determined from reads". Because "not carried" is a negative statement on a safety row, this
records T1K's carrier detection on public genomes: of the people who carry the allele, how many T1K found, whether any carrier was called "not carried", and how often a non-carrier was called "not carried". The counts behind it are `validation/hla_drug_alleles_t1k_2026-12-05.json` (with the sample list and populations); the tool is `tools/benchmark/validate_hla_drug_alleles.py`.

Truth is the 1000 Genomes HLA types (Abi-Rached et al. 2018), computed from exome data by PolyPheMe, not laboratory-typed, so a disagreement is "disagrees with the computed type". Ninety-nine public 30x genomes, the list fixed before any reads were typed (`choose_expanded`): 20 carriers of each of the four alleles and 20 people who carry none of the four. HLA-B*15:02 (20 of 20) and HLA-B*58:01 (18 of 20) carriers are East and
Southeast Asian (CHS, CDX, KHV), where the alleles are common; B*57:01 carriers 2 of 20 and A*31:01 carriers 3 of 20 are East Asian; half of the 20 non-carriers are East Asian. Only the MHC reads of each public CRAM were fetched. One chosen carrier, HG00620, has no CRAM on the public mirror (HTTP 404), so nothing was typed for it; it was replaced before any call by HG02186, the first
East Asian B*15:02 carrier by sample id whose CRAM exists (noted in the JSON).

| Allele | Carriers present | Found as carried | Sensitivity (95% lower bound) | Not determined | Carrier called "not carried" | Non-carriers | Called "not carried" | Specificity (95% lower bound) | Non-carrier called "carried" |
|---|---|---|---|---|---|---|---|---|---|
| HLA-B*57:01 | 20 | 20 | 100% (86.1%) | 0 | 0 | 79 | 79 | 100% (96.3%) | 0 |
| HLA-B*58:01 | 20 | 20 | 100% (86.1%) | 0 | 0 | 79 | 79 | 100% (96.3%) | 0 |
| HLA-B*15:02 | 20 | 20 | 100% (86.1%) | 0 | 0 | 79 | 79 | 100% (96.3%) | 0 |
| HLA-A*31:01 | 20 | 20 | 100% (86.1%) | 0 | 0 | 79 | 79 | 100% (96.3%) | 0 |

Every carrier present was found, no carrier was called "not carried" and no non-carrier was called a carrier; all 99 genomes were typed with confidence at these loci. The bounds are exact one-sided 95% (Clopper-Pearson): with 20 of 20 found, the true sensitivity is at least about 86% with 95% confidence.

## What this does not show

The truth is computed, not laboratory-typed. Twenty carriers per allele bound the miss rate at about 14% (one-sided 95%), not at zero, and B*57:01 and A*31:01 carriers are mostly of European ancestry, so those two rows say little about East Asian carriers (2 and 3 carriers). It adds to the earlier 12-genome T1K check against the same truth (71 of 72 class I alleles matched at two fields, `validation/hard_gene_validation_2026-10-20.json`).
The program's "not determined from reads" answer is what a gene typed below the floor, or a read that could not be made, gets, so a failure to type is never read as an all-clear.
