# The Y caller against the published Y haplogroups of 1,233 1000 Genomes men (D27, Lane D, 2026-11-26)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

**Of the 798 men whose published most derived SNP the engine's tree can place, the call reaches that SNP's clade or goes deeper for 783 (98.1%), stops above it for 11 (1.4%), and names a different branch of the same major lineage for 4 (0.5%). It names a different major lineage for 0 (0.0%).** The other 435 cannot be judged: 416 published SNPs are in neither the tree nor the table, 7 have a name the tree files under another lineage, 12 got no call (the caller's tree starts at CT, so the African A and B lineages get `pre_ct`). Tree and table of this result: with E-258 and E-260.

## The same men, called by more than one version of the code

| Relation | main defd9a36, batch 3 | with E-258 and E-260 |
|---|---|---|
| reached_or_deeper | 726 | 783 |
| shallower | 68 | 11 |
| disagrees_same_lineage | 4 | 4 |
| disagrees_other_lineage | 0 | 0 |
| snp_name_conflict | 7 | 7 |
| snp_not_in_tree | 416 | 416 |
| no_call | 12 | 12 |

Groups whose counts differ between the versions (men reached or deeper / shallower, in each):

* **R1a**: main defd9a36, batch 3: 0 / 58; with E-258 and E-260: 57 / 1

## What was measured

Each of the 1,233 males of the 1000 Genomes phase 3 chrY call set (`ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz`, SHA-256 `971a7411ac67b413b221842e89c09eccf59d5ddb62a0b7f386725b2c40c4e4cf`, GRCh37) was called by the engine's own reader and Y caller, on a file built from the call set (its alt calls and its reference calls, single-base SNVs). The published haplogroup of each man is from the 1000 Genomes Y chromosome group's table (`1000Y.sample_level_haplogroup_calls.ver5.txt`, 55,875 bytes, SHA-256 `a7975573a1aa2d708ee09d1a11aa3d6feb4efe6ac3db3db5bdba5069d512df42`): the most derived known SNP they observed, a high-level group and a granular name in the 2014 ISOGG nomenclature.

The comparison is by that SNP, not by the clade names: SNP names are stable across nomenclature versions and clade names are not (O3 of 2014 is O2 now). The SNP is looked up in the engine's tree and table, and a man is `reached_or_deeper` when its clade is on his called path, `shallower` when it lies below his terminal clade, `disagrees_same_lineage` or `disagrees_other_lineage` when it is neither (the same first letter or not), and not judged when the SNP is not in the tree or table, when the tree files its name under another lineage than the published table does (a name used for two SNPs), or when the caller made no call.

| Relation | Men | Share of the judged |
|---|---|---|
| reached_or_deeper | 783 | 98.1% |
| shallower | 11 | 1.4% |
| disagrees_same_lineage | 4 | 0.5% |
| disagrees_other_lineage | 0 | 0.0% |
| snp_not_in_tree (not judged) | 416 | |
| snp_name_conflict (not judged) | 7 | |
| no_call (not judged) | 12 | |

## By the published high-level group

| Group | Men | reached or deeper | shallower | same lineage, other branch | other lineage | not judged |
|---|---|---|---|---|---|---|
| E1b | 297 | 222 | 0 | 2 | 0 | 73 |
| R1b | 215 | 125 | 8 | 0 | 0 | 82 |
| O3 | 111 | 77 | 0 | 0 | 0 | 34 |
| R1a | 84 | 57 | 1 | 0 | 0 | 26 |
| O2 | 75 | 69 | 0 | 0 | 0 | 6 |
| J2 | 61 | 56 | 0 | 0 | 0 | 5 |
| Q1a | 42 | 40 | 0 | 0 | 0 | 2 |
| H1 | 40 | 0 | 0 | 0 | 0 | 40 |
| I1 | 31 | 22 | 0 | 0 | 0 | 9 |
| R2 | 29 | 0 | 0 | 0 | 0 | 29 |
| L1 | 27 | 27 | 0 | 0 | 0 | 0 |
| N1 | 25 | 15 | 0 | 0 | 0 | 10 |
| D2 | 20 | 0 | 0 | 0 | 0 | 20 |
| E1a | 20 | 10 | 0 | 0 | 0 | 10 |
| C5 | 17 | 0 | 0 | 0 | 0 | 17 |
| G2 | 17 | 9 | 0 | 0 | 0 | 8 |
| I2 | 17 | 11 | 1 | 0 | 0 | 5 |
| O1 | 17 | 17 | 0 | 0 | 0 | 0 |
| J1 | 15 | 13 | 1 | 0 | 0 | 1 |
| H0 | 12 | 0 | 0 | 0 | 0 | 12 |
| C3 | 9 | 0 | 0 | 0 | 0 | 9 |
| T | 8 | 4 | 0 | 0 | 0 | 4 |
| H | 7 | 0 | 0 | 0 | 0 | 7 |
| N | 7 | 0 | 0 | 0 | 0 | 7 |
| E2 | 5 | 3 | 0 | 2 | 0 | 0 |
| B2 | 4 | 0 | 0 | 0 | 0 | 4 |
| C1 | 4 | 0 | 0 | 0 | 0 | 4 |
| A1a | 3 | 0 | 0 | 0 | 0 | 3 |
| B | 3 | 0 | 0 | 0 | 0 | 3 |
| Q1b | 3 | 3 | 0 | 0 | 0 | 0 |
| A0 | 2 | 0 | 0 | 0 | 0 | 2 |
| G1 | 2 | 2 | 0 | 0 | 0 | 0 |
| H2 | 2 | 0 | 0 | 0 | 0 | 2 |
| F | 1 | 0 | 0 | 0 | 0 | 1 |
| K2 | 1 | 1 | 0 | 0 | 0 | 0 |

## The men called in another major lineage (0)

None.

## The men called on another branch of the same major lineage (4)

| Man | Population | Published SNP | Published group | Published name | Our terminal | Status | Confidence |
|---|---|---|---|---|---|---|---|
| HG01112 | CLM | L792 | E1b | E1b1b1b2a1d | E1b1b1b2a1a5 | resolved | low |
| HG01455 | CLM | L792 | E1b | E1b1b1b2a1d | E1b1b1b2a1a5 | resolved | low |
| NA19035 | LWK | M200 | E2 | E2b1a | E2b1a1d | resolved | high |
| NA19380 | LWK | M200 | E2 | E2b1a | E2b1a1c | resolved | high |

## The men with no call (12)

| Man | Population | Published SNP | Published group | Published name | Our terminal | Status | Confidence |
|---|---|---|---|---|---|---|---|
| HG00553 | PUR | M109 | B2 | B2a1a | A or B | pre_ct | none |
| HG01890 | ACB | L1038 | A0 | A0b | A or B | pre_ct | none |
| HG02588 | GWD | M181 | B | B | A or B | pre_ct | none |
| HG02613 | GWD | M31 | A1a | A1a | A or B | pre_ct | none |
| HG02645 | GWD | M31 | A1a | A1a | A or B | pre_ct | none |
| HG02666 | GWD | M31 | A1a | A1a | A or B | pre_ct | none |
| HG02982 | GWD | L1073 | A0 | A0a1 | A or B | pre_ct | none |
| HG03225 | MSL | M181 | B | B | A or B | pre_ct | none |
| HG03376 | MSL | M181 | B | B | A or B | pre_ct | none |
| NA19043 | LWK | M109 | B2 | B2a1a | A or B | pre_ct | none |
| NA19384 | LWK | M112 | B2 | B2b | A or B | pre_ct | none |
| NA19454 | LWK | M109 | B2 | B2a1a | A or B | pre_ct | none |

## The hand-written backbone, read in the men published under each node

A marker that defines a node is derived in every man under it. Each of the backbone's 74 markers was read in the men the published table puts under its node (those whose published SNP is a marker of the node or of a clade below it), on the same call set. A site with no record is one where every man reads the reference (the hg19 base says whether that is the marker's ancestral allele). **13 markers are derived in under half of the men of their node** (nodes of at least 4 men):

| Node | Marker | Men under the node | Derived | Ancestral | No record | hg19 base | Withheld in the tree of this result |
|---|---|---|---|---|---|---|---|
| E | M156 | 239 | 0 | 239 | yes | T (ancestral) | yes |
| E | M155 | 239 | 0 | 239 | yes | G (ancestral) | yes |
| E | M66 | 239 | 0 | 239 | yes | A (ancestral) | yes |
| I | M161 | 34 | 0 | 34 | yes | G (ancestral) | yes |
| IJ | P123 | 104 | 0 | 104 | yes | T (ancestral) | yes |
| J | M289 | 70 | 0 | 70 | yes | G (ancestral) | yes |
| J | M280 | 70 | 0 | 70 | yes | G (ancestral) | yes |
| NO | CTS11667 | 178 | 0 | 178 | yes | G (ancestral) | yes |
| O | M297 | 163 | 0 | 163 | yes | A (ancestral) | yes |
| R1a | M64.2 | 58 | 0 | 58 |  | A (ancestral) | yes |
| R1a | M87 | 58 | 0 | 58 | yes | T (ancestral) | yes |
| R1b | M228.1 | 133 | 0 | 133 |  | T (ancestral) | yes |
| T | M320 | 4 | 0 | 4 | yes | T (ancestral) | yes |

## What it does not say

* It does not say the call is right where the published SNP is not in the tree or the table, or deeper than the published SNP: the published SNPs are from 2014, and a man's call can be deeper and right.
* The published haplogroups are themselves calls from the same low-coverage data (with phylogenetic imputation for part of them), not a truth from sequencing each man deeply; a disagreement can be the published call's.
* It measures GRCh37 variant-only call sets built from one public panel. Chip data, GRCh38 data and whole-genome files with their own noise are not covered (D8d's evidence page has the 18 men on both builds).
* The per-man calls are a recorded run result; this repository cannot re-run them without the public files. The tool re-derives the table and the backbone scan from the calls and the public files.

## Reproduce

`python -m tools.benchmark.y_vs_published --run --phase3 PHASE3.vcf.gz --out MEN.jsonl` (about a second a man), then `python -m tools.benchmark.y_vs_published --published FILE --phase3 PHASE3.vcf.gz --hg19 chrY.fa.gz --men LABEL=MEN.jsonl [--men LABEL=MEN2.jsonl] --write`.

