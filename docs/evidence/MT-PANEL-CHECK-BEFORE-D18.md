# Mitochondrial panel against the whole-genome haplogroup, on public founders

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The mitochondrial panel's call against the whole-genome haplogroup, on public 1000 genomes founders; consistency with a classifier, not a measure of the panel's accuracy.

Sources: public 1000 Genomes phase 3 mitochondrial calls (ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz); a HaploGrep 3 table (hg3.txt); read-scan results (mito_scans.jsonl). 2495 founders compared (0 left out for a missing call, pedigree or HaploGrep row). Panel positions: 20. HaploGrep 3 with phylotree-rcrs@17.3; a whole-genome call is called confident at quality 0.90 or more.

File check: 20 of 20 panel positions are covered by a record in the file (3 by a multi-base record, read position by position); the file's reference base differs from the engine's rCRS table at 0; samples left out for two different bases at one position: 0.

## Is the whole-genome haplogroup inside the clade the panel named (an independent test)

| Group | Founders | Panel made no call | Named a clade holding the haplogroup | Named a clade that does not | Wrong, of those it called |
|---|---|---|---|---|---|
| all | 2495 | 736 of 2495 (29.5%; 27.7% to 31.3%) | 1633 of 2495 (65.5%; 63.6% to 67.3%) | 126 of 2495 (5.1%; 4.3% to 6.0%) | 126 of 1759 (7.2%; 6.0% to 8.5%) |
| quality >= 0.90 | 2272 | 716 of 2272 (31.5%; 29.6% to 33.5%) | 1439 of 2272 (63.3%; 61.3% to 65.3%) | 117 of 2272 (5.1%; 4.3% to 6.1%) | 117 of 1556 (7.5%; 6.3% to 8.9%) |
| AFR | 656 | 529 of 656 (80.6%; 77.4% to 83.5%) | 18 of 656 (2.7%; 1.7% to 4.3%) | 109 of 656 (16.6%; 14.0% to 19.7%) | 109 of 127 (85.8%; 78.7% to 90.8%) |
| AMR | 349 | 136 of 349 (39.0%; 34.0% to 44.2%) | 202 of 349 (57.9%; 52.6% to 62.9%) | 11 of 349 (3.1%; 1.8% to 5.5%) | 11 of 213 (5.2%; 2.9% to 9.0%) |
| EAS | 505 | 49 of 505 (9.7%; 7.4% to 12.6%) | 451 of 505 (89.3%; 86.3% to 91.7%) | 5 of 505 (1.0%; 0.4% to 2.3%) | 5 of 456 (1.1%; 0.5% to 2.5%) |
| EUR | 498 | 11 of 498 (2.2%; 1.2% to 3.9%) | 486 of 498 (97.6%; 95.8% to 98.6%) | 1 of 498 (0.2%; 0.0% to 1.1%) | 1 of 487 (0.2%; 0.0% to 1.1%) |
| SAS | 487 | 11 of 487 (2.3%; 1.3% to 4.0%) | 476 of 487 (97.7%; 96.0% to 98.7%) | 0 of 487 (0.0%; 0.0% to 0.8%) | 0 of 476 (0.0%; 0.0% to 0.8%) |

Where the clade named does not hold the haplogroup (top-level lineage of the whole-genome call, then the panel's call):

| Whole-genome lineage | Panel call | Founders |
|---|---|---|
| L | X | 101 |
| L | R | 12 |
| L | W | 4 |
| A | X | 3 |
| Y | R | 2 |
| N | W | 1 |
| F | HV | 1 |
| N | R | 1 |
| U | K | 1 |

## The engine's own comparison (`within_call`)

| Group | Founders | Consistent | Inconsistent | Not comparable | Panel made no call | Consistent, of the comparable |
|---|---|---|---|---|---|---|
| all | 2495 | 1143 of 2495 (45.8%; 43.9% to 47.8%) | 3 of 2495 (0.1%; 0.0% to 0.4%) | 1349 of 2495 (54.1%; 52.1% to 56.0%) | 736 of 2495 (29.5%; 27.7% to 31.3%) | 1143 of 1146 (99.7%; 99.2% to 99.9%) |
| quality >= 0.90 | 2272 | 979 of 2272 (43.1%; 41.1% to 45.1%) | 1 of 2272 (0.0%; 0.0% to 0.2%) | 1292 of 2272 (56.9%; 54.8% to 58.9%) | 716 of 2272 (31.5%; 29.6% to 33.5%) | 979 of 980 (99.9%; 99.4% to 100.0%) |
| AFR | 656 | 14 of 656 (2.1%; 1.3% to 3.5%) | 0 of 656 (0.0%; 0.0% to 0.6%) | 642 of 656 (97.9%; 96.5% to 98.7%) | 529 of 656 (80.6%; 77.4% to 83.5%) | 14 of 14 (100.0%; 78.5% to 100.0%) |
| AMR | 349 | 28 of 349 (8.0%; 5.6% to 11.3%) | 0 of 349 (0.0%; 0.0% to 1.1%) | 321 of 349 (92.0%; 88.6% to 94.4%) | 136 of 349 (39.0%; 34.0% to 44.2%) | 28 of 28 (100.0%; 87.9% to 100.0%) |
| EAS | 505 | 148 of 505 (29.3%; 25.5% to 33.4%) | 2 of 505 (0.4%; 0.1% to 1.4%) | 355 of 505 (70.3%; 66.2% to 74.1%) | 49 of 505 (9.7%; 7.4% to 12.6%) | 148 of 150 (98.7%; 95.3% to 99.6%) |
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
| other | Unknown | 693 |
| other | R | 280 |
| other | M | 224 |
| other | X | 104 |
| N | Unknown | 35 |
| I | Unknown | 7 |
| other | W | 4 |
| J | Unknown | 1 |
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

## How to read this

- The first table uses a clade table written in this tool (the standard PhyloTree backbone), not the engine's own map, so it can say "wrong" where the engine's comparison says "not comparable". A clade named is a coarse claim: R is consistent with every R lineage, and H with every H subclade.
- In the engine's own comparison, consistent means its test found the whole-genome haplogroup inside the panel's call.
- Not comparable is a limit of the comparison (the engine's comparison tree does not hold the lineage, or the panel made no call), not a failure of the panel.
- HaploGrep 3 is the reference only because the program already trusts it. The file's calls were made from consensus sequences, so their errors are in both.
- Founders only, so a mother and her children are not counted as separate lineages.
