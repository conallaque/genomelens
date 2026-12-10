# Mitochondrial panel against the whole-genome haplogroup, on public founders

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The mitochondrial panel's call against the whole-genome haplogroup, on public 1000 genomes founders; consistency with a classifier, not a measure of the panel's accuracy.

Sources: public 1000 Genomes phase 3 mitochondrial calls (ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz); a HaploGrep 3 table (hg3.txt); read-scan results (mito_scans.jsonl). 2495 founders compared (0 left out for a missing call, pedigree or HaploGrep row). Panel positions: 20. HaploGrep 3 with phylotree-rcrs@17.3; a whole-genome call is called confident at quality 0.90 or more.

File check: 20 of 20 panel positions are covered by a record in the file (3 by a multi-base record, read position by position); the file's reference base differs from the engine's rCRS table at 0; samples left out for two different bases at one position: 0.

## Is the whole-genome haplogroup inside the clade the panel named (an independent test)

| Group | Founders | Panel made no call | Named a clade holding the haplogroup | Named a clade that does not | Wrong, of those it called |
|---|---|---|---|---|---|
| all | 2495 | 850 of 2495 (34.1%; 32.2% to 35.9%) | 1632 of 2495 (65.4%; 63.5% to 67.2%) | 13 of 2495 (0.5%; 0.3% to 0.9%) | 13 of 1645 (0.8%; 0.5% to 1.4%) |
| quality >= 0.90 | 2272 | 828 of 2272 (36.4%; 34.5% to 38.4%) | 1438 of 2272 (63.3%; 61.3% to 65.2%) | 6 of 2272 (0.3%; 0.1% to 0.6%) | 6 of 1444 (0.4%; 0.2% to 0.9%) |
| AFR | 656 | 633 of 656 (96.5%; 94.8% to 97.7%) | 17 of 656 (2.6%; 1.6% to 4.1%) | 6 of 656 (0.9%; 0.4% to 2.0%) | 6 of 23 (26.1%; 12.6% to 46.5%) |
| AMR | 349 | 144 of 349 (41.3%; 36.2% to 46.5%) | 202 of 349 (57.9%; 52.6% to 62.9%) | 3 of 349 (0.9%; 0.3% to 2.5%) | 3 of 205 (1.5%; 0.5% to 4.2%) |
| EAS | 505 | 51 of 505 (10.1%; 7.8% to 13.0%) | 451 of 505 (89.3%; 86.3% to 91.7%) | 3 of 505 (0.6%; 0.2% to 1.7%) | 3 of 454 (0.7%; 0.2% to 1.9%) |
| EUR | 498 | 11 of 498 (2.2%; 1.2% to 3.9%) | 486 of 498 (97.6%; 95.8% to 98.6%) | 1 of 498 (0.2%; 0.0% to 1.1%) | 1 of 487 (0.2%; 0.0% to 1.1%) |
| SAS | 487 | 11 of 487 (2.3%; 1.3% to 4.0%) | 476 of 487 (97.7%; 96.0% to 98.7%) | 0 of 487 (0.0%; 0.0% to 0.8%) | 0 of 476 (0.0%; 0.0% to 0.8%) |

Where the clade named does not hold the haplogroup (top-level lineage of the whole-genome call, then the panel's call):

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| L | X | 6 |
| A | X | 3 |
| N | W | 1 |
| F | HV | 1 |
| N | R | 1 |
| U | K | 1 |

## The engine's own comparison (`within_call`)

| Group | Founders | Consistent | Inconsistent | Not comparable | Panel made no call | Consistent, of the comparable |
|---|---|---|---|---|---|---|
| all | 2495 | 1142 of 2495 (45.8%; 43.8% to 47.7%) | 3 of 2495 (0.1%; 0.0% to 0.4%) | 1350 of 2495 (54.1%; 52.1% to 56.1%) | 850 of 2495 (34.1%; 32.2% to 35.9%) | 1142 of 1145 (99.7%; 99.2% to 99.9%) |
| quality >= 0.90 | 2272 | 978 of 2272 (43.0%; 41.0% to 45.1%) | 1 of 2272 (0.0%; 0.0% to 0.2%) | 1293 of 2272 (56.9%; 54.9% to 58.9%) | 828 of 2272 (36.4%; 34.5% to 38.4%) | 978 of 979 (99.9%; 99.4% to 100.0%) |
| AFR | 656 | 13 of 656 (2.0%; 1.2% to 3.4%) | 0 of 656 (0.0%; 0.0% to 0.6%) | 643 of 656 (98.0%; 96.6% to 98.8%) | 633 of 656 (96.5%; 94.8% to 97.7%) | 13 of 13 (100.0%; 77.2% to 100.0%) |
| AMR | 349 | 28 of 349 (8.0%; 5.6% to 11.3%) | 0 of 349 (0.0%; 0.0% to 1.1%) | 321 of 349 (92.0%; 88.6% to 94.4%) | 144 of 349 (41.3%; 36.2% to 46.5%) | 28 of 28 (100.0%; 87.9% to 100.0%) |
| EAS | 505 | 148 of 505 (29.3%; 25.5% to 33.4%) | 2 of 505 (0.4%; 0.1% to 1.4%) | 355 of 505 (70.3%; 66.2% to 74.1%) | 51 of 505 (10.1%; 7.8% to 13.0%) | 148 of 150 (98.7%; 95.3% to 99.6%) |
| EUR | 498 | 485 of 498 (97.4%; 95.6% to 98.5%) | 1 of 498 (0.2%; 0.0% to 1.1%) | 12 of 498 (2.4%; 1.4% to 4.2%) | 11 of 498 (2.2%; 1.2% to 3.9%) | 485 of 486 (99.8%; 98.8% to 100.0%) |
| SAS | 487 | 468 of 487 (96.1%; 94.0% to 97.5%) | 0 of 487 (0.0%; 0.0% to 0.8%) | 19 of 487 (3.9%; 2.5% to 6.0%) | 11 of 487 (2.3%; 1.3% to 4.0%) | 468 of 468 (100.0%; 99.2% to 100.0%) |

## Where the engine's own comparison finds a disagreement

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| N | W | 1 |
| N | R | 1 |
| U | K | 1 |

## Not comparable at the panel's depth (the most common)

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| other | Unknown | 806 |
| other | R | 266 |
| other | M | 224 |
| N | Unknown | 35 |
| other | X | 9 |
| I | Unknown | 7 |
| J | Unknown | 1 |
| U | Unknown | 1 |
| other | HV | 1 |

## The read scan against the consensus sequence

The read scan (mutserve, then HaploGrep 3, from alignment reads of public genomes at 8,191 to 22,918 times depth) called 72 of 80 samples; 43 of those are in the consensus file (29 are not, and 8 were not assessed). Against HaploGrep 3 on the same people's consensus sequences:

- identical haplogroup: 43 of 43 (100.0%; 91.8% to 100.0%)
- same top-level lineage: 43 of 43 (100.0%; 91.8% to 100.0%)

## Markers the engine requires of a node, and who carries them

| Node | Marker | Required | Founders in the clade carrying it | Founders outside it carrying it |
|---|---|---|---|---|
| M (594 in the clade, 1901 outside) | T489C | no | 594 | 52 |
| M (594 in the clade, 1901 outside) | C10400T | yes | 594 | 0 |
| R (1007 in the clade, 1488 outside) | C12705T | yes | 1005 | 1 |
| R (1007 in the clade, 1488 outside) | T16223C | no | 1000 | 29 |

## Markers the engine excludes a node on, and who carries them

| Node | Excluding marker | Founders in the clade carrying it | Founders outside it carrying it | African (L) founders carrying it |
|---|---|---|---|---|
| X (10 in the clade, 2485 outside, 675 African) | A10398G | 0 | 1401 | 667 |
| W (25 in the clade, 2470 outside, 675 African) | A10398G | 0 | 1401 | 667 |

## How to read this

- The first table uses a clade table written in this tool (the standard PhyloTree backbone), not the engine's own map, so it can say "wrong" where the engine's comparison says "not comparable". A clade named is a coarse claim: R is consistent with every R lineage, and H with every H subclade.
- In the engine's own comparison, consistent means its test found the whole-genome haplogroup inside the panel's call.
- Not comparable is a limit of the comparison (the engine's comparison tree does not hold the lineage, or the panel made no call), not a failure of the panel.
- HaploGrep 3 is the reference only because the program already trusts it. The file's calls were made from consensus sequences, so their errors are in both.
- Founders only, so a mother and her children are not counted as separate lineages.
