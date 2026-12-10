# The Y table on GRCh37: the lift, and what it does to a call (D8d and D8e, 2026-11-26)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The Y table carries GRCh38 positions only, so on a GRCh37 file the caller read the hand-written backbone and nothing else. D8d lifts the table's 72,407 positions through the UCSC hg38-to-hg19 chain (72,380 lift, each checked against the hg19 base) and reads them on a GRCh37 file as D8c does on GRCh38. Of 18 public men, the GRCh37 call (with reference calls) is the GRCh38 call for 16, deeper on the same lineage for 0, shallower on the same lineage for 2, and diverges for 0. The lift also let a woman's mis-mapped Y calls reach the table (a lineage 27 levels deep from 2 derived markers), so D8c's floor (500 table positions over 10 megabases), which guarded only the rows the reader back-fills, now also applies where the caller reads the table: she is `partial` again. The floor is conservative on these callsets: 3 of 6 PGP men clear it and are read through the table, 3 do not and keep the call main gave them (E-256). D8e gives the backbone's 13 markers without a GRCh38 address one, and E-258 withholds six backbone votes that read ancestral in men of their own clade: together they move 6 of the 18 men's GRCh38 calls to the depth the GRCh37 path reaches, and no stop above the GRCh37 call remains.

## The lift

Each of the table's 72,407 GRCh38 positions is lifted through the UCSC `hg38ToHg19` chain (SHA-256 `14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1`) and kept only where the hg19 base is an allele of a marker at the position (hg19 `chrY.fa.gz`, SHA-256 of the upper-case sequence `4caacbbc868386c35fbbfdeab5480157306e2ce6f47fa21eb35e15e8d9643dcc`). **72,380 lift**; 1 is in no block of the chain, 26 carry a base that is neither allele (dropped, not guessed), and 0 fall to the other rules (other contig or strand, ambiguous, two positions to one, no base).

Round trip: the hand-written backbone has 10 markers whose coordinate in each build is also a table position. The lift of that position equals their GRCh37 coordinate in **10 of 10**.

Reference bases: the table's rule is the ancestral allele of the first row at a position, except where a sidecar lists it. GRCh38 lists 457 of 72,417 positions; GRCh37 lists 431 of 72,390 (all donor line). The two references carry a different base at 34 positions the two share. The positions offered are the table's and the backbone's own coordinates (D8e).

## The backbone on GRCh38 (D8e)

Thirteen of the hand-written backbone's 74 markers (M5576 and M5577 at CT, M3690 at CF, M2313 and CTS11667 at NO, M1530 at O, M232 at N, P326, PF5525 and PF5531 at LT, M3242 at G, M155 and M156 at E) had no GRCh38 address, so a GRCh38 file could not read the backbone levels they define. Their GRCh37 coordinates are now lifted through the same chain read the other way, each kept only where the GRCh38 base is one of the marker's alleles (13 of 13 are), and the two reference-base sidecars list the three that carry the derived allele on the reference. That moved 3 of the men's GRCh38 calls (the O men, from K2). Reading every backbone node on each man's own path then showed three nodes whose markers read ancestral in men of their own clade, which excluded the branch; E-258 withholds those six votes, and moved 3 more (the two E men, from CT, and the J man, from IJ). No GRCh37 call moves, and on all 18 men the GRCh38 call is now the GRCh37 call or one level deeper.

The coordinates file holds 20 rows: 7 lifted through Ensembl's endpoint (2026-09-12) and 13 made from the chain read the other way. Where the published table independently names a lifted position, it is in the same clade with the same alleles: 3 of 3 (M1530 and CTS874 at O, M3242 and PF2849 at G, M232 and M2188 at N).

| Man | GRCh37 call | GRCh38 call before | GRCh38 call after | Moved by |
|---|---|---|---|---|
| HG01882 | E1a2a1b1a | CT | E1a2a1b1a | E-258 |
| HG01885 | E1b1a1a1a2a1a3a1c | CT | E1b1a1a1a2a1a3a1c | E-258 |
| HG00403 | O2a1b1a1a1a1f2b | K2 | O2a1b1a1a1a1f2b | D8e |
| HG00406 | O1b1a2c | K2 | O1b1a2c | D8e |
| HG00409 | O2a2b1a1a1a1 | K2 | O2a2b1a1a1a1a | D8e |
| HG01589 | J2a2 | IJ | J2a2 | E-258 |

Every node of the hand-written backbone, read on each man's GRCh38 gVCF, that reads ancestral or in conflict although the node is on the man's own path (his GRCh37 call) is listed here. A marker that defines a clade is derived in every man of it, so a node that reads ancestral for a man of its clade has a marker that does not define it (E-258, withheld on `lane-d/E258-y-backbone-withheld`):

| Node | Man | His GRCh37 call | The node reads | Markers (reference-block or explicit call; – ancestral, ✓ derived) |
|---|---|---|---|---|
| E | HG01882 | E1a2a1b1a | ancestral | M66:A–, M155:G–, M156:T– |
| E | HG01885 | E1b1a1a1a2a1a3a1c | ancestral | M66:A–, M156:T– |
| J | HG01589 | J2a2 | ancestral | M304:C✓, M280:G–, M289:G– |
| O | HG00403 | O2a1b1a1a1a1f2b | conflict | M297:A–, M1530:A✓ |
| O | HG00406 | O1b1a2c | conflict | M297:A–, M1530:A✓ |
| O | HG00409 | O2a2b1a1a1a1 | conflict | M297:A–, M1530:A✓ |

The same check on the tree that withholds those six votes lists no node: of the 17 men with a GRCh37 call, none has a backbone node on his own path that reads ancestral or in conflict.

## 18 public men, both builds

For each of 18 public 1000 Genomes men, two GRCh37 files are built from the phase 3 chrY genotype file and called through the engine's own reader and Y caller: the records where he carries the ALT allele only (what a variant-only callset looks like), and those plus the reference calls the phase 3 file keeps for every site that varies in the cohort (about 60,000 records: closer to a whole-genome callset, but not a gVCF's blocks). The call is compared with the one the D8c path makes from his own DRAGEN gVCF (GRCh38). `same` is the same terminal clade; `a_deeper` and `b_deeper` mean one terminal lies on the other's path (a different reach, not a disagreement); `diverge` means the paths split. Tree: D8d with the floor. Alt-only versus GRCh38: b_deeper 1, no_call 13, same 4. The same tool on the tree before the floor was added made the same 54 calls and every one is identical: the floor changes none of them.

| Man | Alt records | GRCh37, alt only | GRCh37, with reference calls | GRCh38 gVCF | With reference calls versus GRCh38 |
|---|---|---|---|---|---|
| HG00096 | 118 | (insufficient_y_data) | R1b1a1b1a1a2c1a1f1 | R1b1a1b1a1a2c1a1f1a2 | b_deeper |
| HG00101 | 849 | I1a2a1a1d1a1b1a | I1a2a1a1d1a1b1a | I1a2a1a1d1a1b1a | same |
| HG00103 | 113 | (insufficient_y_data) | R1b1a1b1a1a2c1a2b2a | R1b1a1b1a1a2c1a2b2a | same |
| HG01879 | 98 | (insufficient_y_data) | R1b1a1b1a1a2a | R1b1a1b1a1a2a | same |
| HG01882 | 1165 | E1a2a1b1a | E1a2a1b1a | E1a2a1b1a | same |
| HG01885 | 1166 | E1b1a1a1a2a1a3a1c | E1b1a1a1a2a1a3a1c | E1b1a1a1a2a1a3a1c | same |
| HG00553 | 1552 | (pre_ct) | (pre_ct) | (pre_ct) | same |
| HG00637 | 122 | (insufficient_y_data) | R1b1a1b1a1a2a1a1a1a | R1b1a1b1a1a2a1a1a1a | same |
| HG00640 | 259 | (insufficient_y_data) | R1b1a2a1a | R1b1a2a1a | same |
| HG00403 | 727 | (partial) | O2a1b1a1a1a1f2b | O2a1b1a1a1a1f2b | same |
| HG00406 | 711 | (partial) | O1b1a2c | O1b1a2c | same |
| HG00409 | 782 | (partial) | O2a2b1a1a1a1 | O2a2b1a1a1a1a | b_deeper |
| HG00105 | 109 | (insufficient_y_data) | R1b1a1b1a1a2c1a4b5a1a | R1b1a1b1a1a2c1a4b5a1a | same |
| HG00107 | 114 | (insufficient_y_data) | R1b1a1b1a1a2a | R1b1a1b1a1a2a | same |
| HG00108 | 97 | (insufficient_y_data) | R1b1a1b1a1a1b1a | R1b1a1b1a1a1b1a | same |
| HG01583 | 844 | (partial) | F | F | same |
| HG01586 | 489 | (insufficient_y_data) | R | R | same |
| HG01589 | 768 | J2 | J2a2 | J2a2 | same |

18 men. GRCh37 with reference calls versus GRCh38: b_deeper 2, same 16.
GRCh37 alt only versus GRCh38: b_deeper 1, no_call 13, same 4.

## The PGP genomes of the change audit

The seven genomes of the change audit whose Y call changed (public PGP whole-genome VCFs, GRCh37), through the Y step of a run (parse, enrich as stage 4 does, call the Y haplogroup) from four trees: v1.11, main `d9940651` before D8d, D8d without the floor (the tree as it stood when the woman was found) and D8d. The sex call is the engine's own (`core.qc.sex_from_vcf`, from non-PAR chrX heterozygosity). The floor's counts are those of the frame the caller reads; the file's own readable calls at table positions (single allele, FILTER PASS or '.') are beside them. A cell reads the terminal clade, then in brackets the path markers confirmed out of the path markers and the confidence, or the status where nothing was confirmed.

| Genome | chrX sex call | v1.11 | main before D8d | D8d without the floor | D8d | Table positions read (floor 500 over 10 megabases) |
|---|---|---|---|---|---|---|
| hu833E7E | male (0.14) | N1a1a1a1a1a1a1a7b (4 of 24, low) | N (2 of 8, moderate) | N1a1a1a1a1a1a1a4f (16 of 24, low) | N1a1a1a1a1a1a1a4f (16 of 24, low) | 616 over 22 (cleared); the file's own readable calls 646 over 22 |
| hu85ADFB | male (0.15) | R1a1a1b1a2a2a1b (2 of 22, low) | R1 (1 of 9, low) | R1a1a1b1a1a1a1a3b (15 of 24, low) | R1 (1 of 9, low) | 398 over 22 (withheld); the file's own readable calls 414 over 22 |
| hu92B588 | male (0.13) | R1a1a1b1a2a1a1a1i1 (2 of 25, low) | R1 (1 of 9, low) | R1b1a1b1a1a2c1a1m (5 of 21, low) | R1 (1 of 9, low) | 67 over 15 (withheld); the file's own readable calls 76 over 15 |
| huB4DBD7 | male (0.13) | R1a1a1b1a2a1a1a1i1 (2 of 25, low) | R1 (1 of 9, low) | R1b1a1b1a1a2c1a3 (4 of 20, low) | R1 (1 of 9, low) | 69 over 16 (withheld); the file's own readable calls 79 over 17 |
| hu9AF7CC | male (0.12) | E1a (1 of 4, low) | Unknown (partial) | E1b1b1a1a1c1a (12 of 14, low) | E1b1b1a1a1c1a (12 of 14, low) | 873 over 22 (cleared); the file's own readable calls 915 over 22 |
| huC8266A | male (0.13) | I1a1a1b5a1 (4 of 15, low) | I1 (3 of 7, moderate) | I1a2a2a4b2c1 (12 of 17, low) | I1a2a2a4b2c1 (12 of 17, low) | 630 over 22 (cleared); the file's own readable calls 659 over 22 |
| huAA16BD | female (0.64) | G2a2b2b1a1a2a1 (2 of 17, low) | Unknown (partial) | E1b1a1a1a1c1a1a3a1d1b1b1a2 (2 of 27, low) | Unknown (partial) | 69 over 9 (withheld); the file's own readable calls 101 over 10 |

The audit's other three women, hu3F7E26 (chrX heterozygous fraction 0.66, 47,010 chrY records in the VCF), hu715C3F (chrX heterozygous fraction 0.60, 46,227 chrY records in the VCF), huAF3C63 (chrX heterozygous fraction 0.59, 27,504 chrY records in the VCF), have no Y row in the frame under either tree (their ID column has no rsIDs, and the reader withholds the rows below the floor): `no_y_data` before D8d, with D8d, and with the floor.

## What this does not show

* The 18 men are clean callsets (phase 3 genotypes, DRAGEN gVCFs). They show that the lift and the table agree across builds where the data are good, and say nothing about the noisy whole-genome regime of the PGP VCFs, where D8d changes outputs most.
* There is no ground truth for the PGP genomes. The page compares builds and trees; it does not say which call is right. Where D8d's call is deeper than main's it is deeper because the table is read, and the rows that are read carry the contradictions of a noisy callset (single-marker minority votes) and a low confidence.
* The floor is the one D8c pinned (500 table positions over 10 megabases), measured on four women's and three men's gVCFs. On these VCFs the woman has 69 positions in the frame and the men have 67, 69, 398, 616, 630, 873: no floor separates them, and 3 of the 6 men are withheld. The engine's own chrX call separates the sexes cleanly in these files (0.64 against 0.12 to 0.15); using it beside the floor is the follow-up (E-256).
* One woman has Y calls in her frame and three have none: no rate can be drawn from four.
* Chips are not held to the floor, and D8d changes them: a GRCh37 chip export now reads the table at its Y probes' positions. No public chip file with a man's Y was on hand, so that is untested on real chip data; the repository's synthetic golden genome has 5 Y rows and reads "insufficient Y data" on main and on D8d, through the real stages.
* 27 of 72,407 table positions do not lift (1 is in no block of the chain; the others carry an hg19 base that is neither allele): the markers there are not read on GRCh37 and are read on GRCh38.
* The backbone's E, J and O nodes carried markers that read ancestral in men of those clades (the table on this page); E-258 withholds those six votes. On these 18 men alone (two E men, one J man, three O men) the evidence would be thin, so the wider check (`docs/evidence/Y-BACKBONE-WIDE-CHECK.md`) asks it of the 1,233 men of the phase 3 call set and 114 PGP genomes and finds none derived at the coordinate the caller reads for any of the six. A marker that defines a clade is derived in every man of it, which is what makes one man enough to refute a vote at a coordinate; it does not show which clade the marker does define, or that the coordinate is the marker's (M155 and M156 are placed by the hand-written coordinate alone).
* A heterozygous Y genotype still votes with its first allele in this tree: the floor does not touch it, and it may account for some of the contradictions in the PGP rows. It is E-254, fixed on its own branch (`lane-d/E254-y-het-calls`) for batch 3, and the PGP rows above were made without it.
