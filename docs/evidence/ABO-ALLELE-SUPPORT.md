# ABO: what this panel can and cannot distinguish

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-13. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Verified 2026-09-13. The polarity of rs8176719 is conclusively resolved; the
SCOPE of what that resolves is narrower than the phenotype vocabulary suggests,
and this table is the difference.

## Variants typed

| rsID | Event | Role |
|---|---|---|
| rs8176719 | c.261delG, exon 6 frameshift | common **O1** determinant |
| rs8176746 | exon 7 missense | A vs B backbone |
| rs8176747 | exon 7 missense | A vs B backbone |
| rs7853989 | exon 7 | A/B tag, evidence display |
| rs8176743 | exon 7 | A/B tag, evidence display |

## Allele support

| ABO allele / phenotype | Required variant(s) | Supported here | Direct WGS evidence | Phasing required | Ambiguity | Status |
|---|---|---|---|---|---|---|
| O1 (common) | c.261delG | **Yes** | Yes — dosage at rs8176719 | No for homozygote | none at 2 copies | SUPPORTED |
| A backbone | exon 7 c.796 / c.803 | **Yes** | Yes | see note | A vs B resolvable | SUPPORTED |
| B backbone | exon 7 c.796 / c.803 | **Yes** | Yes | see note | A vs B resolvable | SUPPORTED |
| A/B (group AB) | both backbones present | **Yes** | Yes | No | none | SUPPORTED |
| **O2** | **c.802G>A (rs41302905)** | **No** | **Not typed** | n/a | presents as A or B | **NOT SUPPORTED** |
| **O3** | retains c.261 G; further exon 7 | **No** | **Not typed** | n/a | presents as A or B | **NOT SUPPORTED** |
| A2 and other subtypes | subtype-specific exon 7 | No | Not typed | n/a | presents as A | NOT SUPPORTED |

## The consequence, stated plainly

`common_o1_deletion_copies == 0` means **neither allele carries the common O1
deletion**. It does *not* mean neither allele is O. O2 and O3 retain the G at
c.261 and are invisible at this locus, so an A/O2 individual is indistinguishable
here from A/A.

The code therefore caps confidence at *moderate* for a homozygous-backbone call
and reports the genotype as `A/A or A/(non-O1 O)`. The predicted phenotype is
unchanged and remains the most likely answer; what changed is that the genotype
no longer asserts more than the evidence carries.

## Phasing

A and B backbones are called from dosage at exon 7 positions. Where both an A
and a B signal are present the model reports AB; where a single backbone is
present alongside one O1 deletion the trans arrangement is the only one
consistent with the dosages, so no phase assumption is made. No cis/trans
inference is made anywhere that dosage does not force it.

## Scope of the claim

This is a genomic ABO genotype and a predicted blood-group phenotype. It is not
serologic typing and does not establish transfusion compatibility. Blood-bank
determination is a laboratory test on a current sample, and nothing here
substitutes for it.
