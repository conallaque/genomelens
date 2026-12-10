# Mitochondrial panel against the whole-genome haplogroup, on public founders

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The mitochondrial panel's call against the whole-genome haplogroup, on public 1000 genomes founders; consistency with a classifier, not a measure of the panel's accuracy.

Sources: public 1000 Genomes phase 3 mitochondrial calls (ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz); a HaploGrep 3 table (hg3.txt). 2495 founders compared (0 left out for a missing call, pedigree or HaploGrep row). Panel positions: 20. HaploGrep 3 with phylotree-rcrs@17.3; a whole-genome call is called confident at quality 0.90 or more.

File check: 20 of 20 panel positions are covered by a record in the file (3 by a multi-base record, read position by position); the file's reference base differs from the engine's rCRS table at 0; samples left out for two different bases at one position: 0.

## Is the whole-genome haplogroup inside the clade the panel named (an independent test)

| Group | Founders | Panel made no call | Named a clade holding the haplogroup | Named a clade that does not | Wrong, of those it called |
|---|---|---|---|---|---|
| all | 2495 | 735 of 2495 (29.5%; 27.7% to 31.3%) | 1582 of 2495 (63.4%; 61.5% to 65.3%) | 178 of 2495 (7.1%; 6.2% to 8.2%) | 178 of 1760 (10.1%; 8.8% to 11.6%) |
| quality >= 0.90 | 2272 | 715 of 2272 (31.5%; 29.6% to 33.4%) | 1388 of 2272 (61.1%; 59.1% to 63.1%) | 169 of 2272 (7.4%; 6.4% to 8.6%) | 169 of 1557 (10.8%; 9.4% to 12.5%) |
| AFR | 656 | 529 of 656 (80.6%; 77.4% to 83.5%) | 17 of 656 (2.6%; 1.6% to 4.1%) | 110 of 656 (16.8%; 14.1% to 19.8%) | 110 of 127 (86.6%; 79.6% to 91.5%) |
| AMR | 349 | 136 of 349 (39.0%; 34.0% to 44.2%) | 196 of 349 (56.2%; 50.9% to 61.3%) | 17 of 349 (4.9%; 3.1% to 7.7%) | 17 of 213 (8.0%; 5.0% to 12.4%) |
| EAS | 505 | 49 of 505 (9.7%; 7.4% to 12.6%) | 450 of 505 (89.1%; 86.1% to 91.5%) | 6 of 505 (1.2%; 0.5% to 2.6%) | 6 of 456 (1.3%; 0.6% to 2.8%) |
| EUR | 498 | 11 of 498 (2.2%; 1.2% to 3.9%) | 448 of 498 (90.0%; 87.0% to 92.3%) | 39 of 498 (7.8%; 5.8% to 10.5%) | 39 of 487 (8.0%; 5.9% to 10.8%) |
| SAS | 487 | 10 of 487 (2.1%; 1.1% to 3.7%) | 471 of 487 (96.7%; 94.7% to 98.0%) | 6 of 487 (1.2%; 0.6% to 2.7%) | 6 of 477 (1.3%; 0.6% to 2.7%) |

Where the clade named does not hold the haplogroup (top-level lineage of the whole-genome call, then the panel's call):

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| L | X | 101 |
| J | M | 50 |
| L | R | 12 |
| L | W | 4 |
| A | X | 3 |
| Y | R | 2 |
| F | M | 1 |
| U | M | 1 |
| N | W | 1 |
| F | HV | 1 |
| N | R | 1 |
| U | K | 1 |

## The engine's own comparison (`within_call`)

| Group | Founders | Consistent | Inconsistent | Not comparable | Panel made no call | Consistent, of the comparable |
|---|---|---|---|---|---|---|
| all | 2495 | 1093 of 2495 (43.8%; 41.9% to 45.8%) | 54 of 2495 (2.2%; 1.7% to 2.8%) | 1348 of 2495 (54.0%; 52.1% to 56.0%) | 735 of 2495 (29.5%; 27.7% to 31.3%) | 1093 of 1147 (95.3%; 93.9% to 96.4%) |
| quality >= 0.90 | 2272 | 929 of 2272 (40.9%; 38.9% to 42.9%) | 52 of 2272 (2.3%; 1.8% to 3.0%) | 1291 of 2272 (56.8%; 54.8% to 58.9%) | 715 of 2272 (31.5%; 29.6% to 33.4%) | 929 of 981 (94.7%; 93.1% to 95.9%) |
| AFR | 656 | 13 of 656 (2.0%; 1.2% to 3.4%) | 1 of 656 (0.1%; 0.0% to 0.9%) | 642 of 656 (97.9%; 96.5% to 98.7%) | 529 of 656 (80.6%; 77.4% to 83.5%) | 13 of 14 (92.9%; 68.5% to 98.7%) |
| AMR | 349 | 22 of 349 (6.3%; 4.2% to 9.4%) | 6 of 349 (1.7%; 0.8% to 3.7%) | 321 of 349 (92.0%; 88.6% to 94.4%) | 136 of 349 (39.0%; 34.0% to 44.2%) | 22 of 28 (78.6%; 60.5% to 89.8%) |
| EAS | 505 | 148 of 505 (29.3%; 25.5% to 33.4%) | 2 of 505 (0.4%; 0.1% to 1.4%) | 355 of 505 (70.3%; 66.2% to 74.1%) | 49 of 505 (9.7%; 7.4% to 12.6%) | 148 of 150 (98.7%; 95.3% to 99.6%) |
| EUR | 498 | 447 of 498 (89.8%; 86.8% to 92.1%) | 39 of 498 (7.8%; 5.8% to 10.5%) | 12 of 498 (2.4%; 1.4% to 4.2%) | 11 of 498 (2.2%; 1.2% to 3.9%) | 447 of 486 (92.0%; 89.2% to 94.1%) |
| SAS | 487 | 463 of 487 (95.1%; 92.8% to 96.7%) | 6 of 487 (1.2%; 0.6% to 2.7%) | 18 of 487 (3.7%; 2.4% to 5.8%) | 10 of 487 (2.1%; 1.1% to 3.7%) | 463 of 469 (98.7%; 97.2% to 99.4%) |

## Where the engine's own comparison finds a disagreement

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| J | M | 50 |
| U | M | 1 |
| N | W | 1 |
| N | R | 1 |
| U | K | 1 |

## Not comparable at the panel's depth (the most common)

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| other | Unknown | 693 |
| other | R | 279 |
| other | M | 225 |
| other | X | 104 |
| N | Unknown | 35 |
| I | Unknown | 7 |
| other | W | 4 |
| other | HV | 1 |

## How to read this

- The first table uses a clade table written in this tool (the standard PhyloTree backbone), not the engine's own map, so it can say "wrong" where the engine's comparison says "not comparable". A clade named is a coarse claim: R is consistent with every R lineage, and H with every H subclade.
- In the engine's own comparison, consistent means its test found the whole-genome haplogroup inside the panel's call.
- Not comparable is a limit of the comparison (the engine's comparison tree does not hold the lineage, or the panel made no call), not a failure of the panel.
- HaploGrep 3 is the reference only because the program already trusts it. The file's calls were made from consensus sequences, so their errors are in both.
- Founders only, so a mother and her children are not counted as separate lineages.
