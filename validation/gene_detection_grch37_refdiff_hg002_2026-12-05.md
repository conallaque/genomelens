# Gene-detection screen on GRCh37, bases the assemblies spell differently (ledger E-852, follows E-850), 2026-12-05

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

**Rule** (coordinator, consistent with E-716): a call at a position where GRCh37's reference base is not the registry's is read in the INPUT's own terms and translated to the registry's allele; it is not matched by raw reference letter.
Against the registry, GRCh37's base becomes an allele like any other: a record with REF = GRCh37's base and ALT = the registry's base is the registry's reference allele (no variant); a genotype 0/0 against GRCh37 is two copies of the
registry's alt allele, and is read only where the file vouches (a gVCF reference block at depth 20 or more, or a declared callable region). A variant-only file says nothing about an absent record, so such a position is counted under
`skipped.assembly_difference_unread` and no genotype is made up. The ClinVar screening table is read in the file's terms; the snapshot, which is the registry's, names and classifies the allele.

**Genes.** 137 of 140 genes now lift (a gene needs every exon inside one mapped piece, which gives it one offset); 19 carry at least one such base (9 of them in an exon: APOB, DSP, F5 (rs6025's own base), FBN1, FREM2, G6PD, RBM20, SLC39A4, TTN).
GDF2, HNF1B and SLC46A1 have no one-piece mapping and are still not read; their conditions (pulmonary arterial hypertension, HNF1B) print "not assessed" with the reason.

**Public HG002, DeepVariant callsets (variant-only), GRCh37 against GRCh38.**

| measure | result |
|---|---|
| conditions screened | 62 on both builds |
| conditions with the same status | 60 of 62 (the other 2 name GDF2 and HNF1B, not lifted) |
| genes read on GRCh37 | 96 of 98 |
| non-intronic variants on the 96 genes | 560 in the union, 555 in both with the same name, type and zygosity |
| ClinVar attention tier | 33 rows; identical except G6PD c.*357G>A (see below) |

Differences, all explained: **G6PD** shows c.*357G>A and c.1311T>C homozygous on GRCh38 and not on GRCh37. Both sit on bases GRCh37 spells differently, the person is homozygous for the registry's alt there (hemizygous, male), which on GRCh37
is "reference", and the GRCh37 callset is variant-only, so it wrote nothing: counted as unread (6 positions in G6PD, 1 in NOTCH2), not read as clear.
**NOTCH2** shows three GRCh37-only calls (c.112G>A and c.137A>G, both PASS, depth 36 and 34, allele fraction 0.5; and a 5' UTR insertion at genotype quality 4). The GRCh38 callset writes no record within 40 bases of the first two. The 41 bases around each
of those sites occur unchanged at two other places on chromosome 1 in GRCh38 (about 146.19 and 148.64 Mb, the NOTCH2NL paralogs), so short reads there map ambiguously. That is the likely reason GRCh37 calls het where GRCh38 calls nothing; the paralogs'
own alleles in this person were not examined, so it is a probable cause, not a proven one. Intronic counts differ by 0 to 2 per gene elsewhere (different callers and alignments).

Tests (tests/unit/test_gene_detection_grch37_e850.py): for every screened gene with an exon base like this, hom-ref on GRCh37 (a reference block) equals the registry's alt allele on GRCh38 (same HGVS c., same zygosity); a GRCh37 record carrying the registry's
base is no variant (homozygous) and one copy (heterozygous); a variant-only file leaves the position unread.

## Paralog-region marks (ledger E-853)

`data/gene_detection/paralog_regions.json` marks stretches of the exon windows where the genome has another near-identical copy (exact 24-base words with 2 to 10 copies over chr1-22, X, Y, M; half the nearby words must repeat). 58 of the registry's genes
have at least one (PKD1 and PMS2 and VWF with their pseudogenes, NOTCH2 with the NOTCH2NL genes, among them). A call there is kept, flagged "paralog region; may be mismapped", `paralog_region` true and `call_confidence` "Low".
On public HG002: GRCh37 marks 65 of 12,660 calls (17 of 558 non-intronic, none in the attention tier), GRCh38 marks 48 of 12,598. All three GRCh37-only NOTCH2 non-intronic calls (c.112G>A, c.137A>G, the 5' UTR insertion) are marked, which fits the paralog explanation above
without proving it. Limits: only exact words, so a paralog that differs every dozen bases is not marked; words with more than 10 copies (Alu, L1) are ignored; nothing outside the exon windows is scanned. An absent mark is not a claim that the stretch is unique.
