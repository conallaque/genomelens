# Read-backed phasing: how often the reads and the 1000 Genomes phased panel disagree (RC9, 2026-12-05)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

`core/read_phasing.py` phases two heterozygous single-base variants from the fragments of an alignment that cover both: at least 3 informative fragments, at most 10% of them disagreeing, odds of about 100 to 1, and `unknown` otherwise. This note records how it
compares with the 1000 Genomes phased panel on public high-coverage genomes. The counts behind it are `validation/read_phasing_accuracy_2026-12-05.json`; the tool is `tools/benchmark/validate_read_phasing.py`. Public data only; no setting was tuned on any result.

| Set | Samples | Pairs | Phased | Coverage | Disagree with the panel | Rate |
|---|---|---|---|---|---|---|
| Development | 75 | 32,972 | 15,482 | 47.0% | 50 | 0.32% |
| Held-out | 41 | 15,824 | 7,490 | 47.3% | 14 | 0.19% |

A pair is every two heterozygous SNVs of the 2019 phased panel (20190312 biallelic SNV and INDEL, statistically phased) within 1,000 bases of each other, inside the defining-site span of six genes (UGT1A1, SLCO1B1, TPMT, NUDT15, CYP2C9, CYP2B6) plus 2 kb. The development set is
the 93 GeT-RM development samples (75 have a high-coverage CRAM in the 1000 Genomes index); the held-out set is the 55 held-out samples (41 have one). The unseen 24 were not read.

By distance, development then held-out: up to 150 bases 98.2% phased with 0.24% disagreeing, and 97.6% with 0.29%; 151 to 400 bases 92.0% with 0.34%, and 93.1% with 0.16%; 401 to 1,000 bases 10.6% with 0.50%, and 10.9% with 0.0%. A fragment rarely spans more than 400 bases, so the
rest stay `unknown`, never a guess. By gene the development disagreement rates are SLCO1B1 0.23%, CYP2B6 0.32%, CYP2C9 0.62%, TPMT 0.68%, NUDT15 0% and UGT1A1 0% (few pairs); held-out SLCO1B1 0.08%, CYP2B6 0.55%, CYP2C9 0.13%, TPMT 0.22%, NUDT15 0% and UGT1A1 1 of 21.

## What the disagreements are

The panel is itself statistically phased, so a disagreement is "disagrees with the panel", not by itself a read error. The disagreements were re-scored against the 3,202-sample high-coverage panel, which was phased with family information (trio-aware): 19 could be settled there (both
variants carried as phased heterozygous records), and in 16 of the 19 that panel sides with the reads. The rest, 37 of the 50 development disagreements and 8 of the 14 held-out ones, are not carried in the trio-aware panel and stay unexplained. Counting every unexplained case against
the reads, the disagreement rate is at most 0.25% (development) and 0.13% (held-out); the confirmed read errors are far fewer. Pairs 3 bases apart or less (multi-base changes the panel stores as two SNVs): 291 phased and 1 wrong in development, 126 and 0 in held-out. The errors cluster by
locus and sample (SLCO1B1 near chr12:21.18 and 21.23 Mb, CYP2C9 near chr10:94.94 Mb) and do not fall with more fragments, which fits panel phasing errors, not mapping artifacts; no site mask is proposed.

## What it does not cover

* Repeat-count sites. UGT1A1 `*80` against the TA repeat (111 pairs on the 93 development samples, truth from the trio-aware panel's haplotypes over the repeat window): 8 phased, 4 of the 8 wrong, each on 3 to 6 fragments, and none of the 16 trio children phased. A repeat's length is often
  one unit off in a read (stutter). Read phase from a repeat site is not used for any call.
* Clean insertions and deletions are untested and are not used either.
* Pairs the reads leave `unknown` are not errors; they are pairs the program does not resolve.
