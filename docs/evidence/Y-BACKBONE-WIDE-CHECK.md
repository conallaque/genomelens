# Do the six withheld backbone votes ever read derived in the men of their clade? The wider check (E-258, Lane D, 2026-11-26)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

**None of the 1,347 genomes (1,233 men of phase 3 and 114 PGP genomes) reads derived at the coordinate the caller uses for any of the six markers E-258 withholds; among them are 330 E, 79 J and 207 O men.** The markers the nodes keep as controls separate their clades perfectly in the same genomes. So withholding takes away no vote that ever read derived.

## The question

A marker that defines a clade is derived in every man of it. E-258 found six hand-written backbone markers whose vote reads ancestral in the 18 public men whose lineage lies under their node, and withheld the votes (`_BACKBONE_EXCLUDED`). Eighteen men is thin, so this asks it of every public man the project can read. What is tested is the vote at the coordinate and alleles the caller reads: a vote that is ancestral in the men of its clade is wrong whether the marker does not define the clade or the coordinate is not the marker's.

## The men

* **1000 Genomes phase 3 chrY call set** (`ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz`, 5,656,911 bytes, SHA-256 `971a7411ac67b413b221842e89c09eccf59d5ddb62a0b7f386725b2c40c4e4cf`): 1,233 men at 62,042 sites, GRCh37, one haploid genotype each. Its strict accessible mask is `20141020.chrY.strict_mask.fasta.gz` (497,880 bytes, SHA-256 `8a8ec0d273043236e991c2f9fc7979878022622dc1ffbc39a52a3ac8cee163bf`); the reference is hg19 `chrY.fa.gz` (8,276,338 bytes, SHA-256 `2e3f11467afb1c3890a48d89db9f2a4811d715f10fd6ec202ab55e4e19b1a81f`).
* **114 public PGP whole-genome VCFs** on the run machine (GRCh37). The runner's cohort has 50 genomes. Its 30 PGP genomes are all among these (4 E, 1 J, 2 O men); its 20 others (the 14 parents' extracts from 1000 Genomes, the GIAB benchmark VCFs of HG003, HG004, HG006 and HG007, and the Platinum VCFs of NA12877 and NA12878) have no Y contig. All 114 PGP genomes have Y records; a variant-only VCF has no record where a man reads the reference. Women are in this set and are placed in no clade.

A man is placed in E, J or O by how many of the published table's markers of that clade he carries (lifted to GRCh37, strand-unambiguous SNVs, homozygous or haploid for the derived allele): at least 10 of one clade and at most a fifth as many of the next. None of the six withheld markers is a position of the table, so none of them places a man; M304 and M1530 are (the table names a marker there), counted once among the dozens that place a man.

| Set | Men | E | J | O | Others | Fewest markers of its clade a placed man carries (E / J / O) | Most E, J or O markers any other man carries | Largest second-highest count of a placed man |
|---|---|---|---|---|---|---|---|---|
| Phase 3 | 1,233 | 322 | 76 | 203 | 632 | 306 / 125 / 60 | 7 | 5 |
| PGP genomes | 114 | 8 | 3 | 4 | 99 | 403 / 189 / 95 | 7 | 4 |

## The markers

The last two columns give the men of the marker's own node who read the derived allele, of all men placed in it. A phase 3 position with no record is one where no man was called different from the reference; the mask column says whether the call set could have seen a difference there (P passes the strict mask and the 101 bases around it must pass too; any other letter is a base the mask excludes, where a control may sit and the call set has a record all the same), the next column how many sites of the call set lie within 1,000 bases either side, and the hg19 base whether that reference is the marker's ancestral allele. `Placed independently` names who else puts the marker at this position: dbSNP, through the marker's rsID, or the published table.

| Marker | Node | Role | GRCh37 position | Ancestral to derived | Placed independently | hg19 base | Strict mask | Call-set sites within 1 kb | Phase 3 records | Phase 3: derived in its node | PGP: derived in its node |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M156 | E | withheld | 21,717,227 | T to C | no | T | P | 11 | 0 | 0 of 322 | 0 of 8 |
| M155 | E | withheld | 21,736,331 | G to A | no | G | P | 8 | 0 | 0 of 322 | 0 of 8 |
| M66 | E | withheld | 21,881,573 | A to C | dbSNP rs2032627, same position | A | P | 5 | 0 | 0 of 322 | 0 of 8 |
| M289 | J | withheld | 21,878,708 | G to A | dbSNP rs13447368, same position | G | P | 7 | 0 | 0 of 76 | 0 of 3 |
| M280 | J | withheld | 21,878,762 | G to A | dbSNP rs13447367, same position | G | P | 7 | 0 | 0 of 76 | 0 of 3 |
| M304 | J | control | 22,749,853 | A to C | dbSNP rs13447352, same position; the table | A | P | 12 | 1 | 76 of 76 | 3 of 3 |
| M297 | O | withheld | 22,746,689 | A to G | dbSNP rs13447345, same position | A | P | 11 | 0 | 0 of 203 | 0 of 4 |
| M1530 | O | control | 7,060,243 | G to A | the table | G | Z (not all around) | 18 | 1 | 203 of 203 | 4 of 4 |

## What it says

* The six withheld markers are M156 (E), M155 (E), M66 (E), M289 (J), M280 (J), M297 (O). The call set has no record at any of them, although each lies in the accessible genome with other sites of the call set beside it, so no phase 3 man was called different from the reference there. The hg19 base is the marker's ancestral allele at every marker read, so that reference reading is the ancestral one.
* The controls: M304 is derived in 76 of 76 J men of phase 3 and 3 of 3 PGP J men, and in no other genome; M1530 is derived in 203 of 203 O men of phase 3 and 4 of 4 PGP O men, and in no other genome. The data can tell a marker that defines a node from a vote that does not.
* Where the coordinate comes from: 4 of the 6 withheld markers (M66, M289, M280, M297) are also placed by dbSNP through their rsIDs at the backbone's own GRCh37 position, with the same alleles, so for them the coordinate is not in doubt. M156 and M155 have no rsID and are not in the table: only the hand-written coordinate places them.

## What it does not say

* Which clade, if any, each of the six markers defines, or whether the backbone's coordinate is the marker's: none is re-assigned and no coordinate is corrected. For M156 and M155 a wrong coordinate is not excluded. The remedy is the same either way: the vote the caller casts at that coordinate is withheld.
* What a real chip does with them: no public chip with an E, J or O man was available.
* Whether every PGP genome was called at the six positions: a genome with no record there may have no call. The phase 3 call set, whose mask passes at all six, is the stronger half of the evidence.
* That no man anywhere is derived at them: a marker private to a lineage none of these men belong to would read ancestral in all of them.

## Reproduce

Fetch the three public files above, then `python -m tools.benchmark.y_backbone_wide_check --phase3 PHASE3.vcf.gz --mask MASK.fasta.gz --hg19 chrY.fa.gz --genomes RESULTS.jsonl --write`, where `RESULTS.jsonl` has one line per genome from `gzip -dc G.vcf.gz | awk -F'\t' '$1=="Y"||$1=="chrY"' | python -m tools.benchmark.y_backbone_wide_check --genome NAME`. `tests/unit/test_y_backbone_wide_check.py` re-derives the phase 3 block when `GENOMELENS_PHASE3_CHRY`, `GENOMELENS_Y_STRICT_MASK` and `GENOMELENS_HG19_CHRY` name the three files; the PGP block and the cohort facts are recorded run results.

