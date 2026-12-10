# Gene-detection screen on GRCh37 against GRCh38, public HG002 (ledger E-850, closes E-795), 2026-12-05

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Same person, two public DeepVariant callsets (GRCh37 and GRCh38 alignments of the same reads), `analyze_gene_detection(section="all")`. Inputs are public HG002 only.

| measure | GRCh37 | GRCh38 |
|---|---|---|
| ran | yes (was "Not run") | yes |
| conditions screened | 62 | 62 |
| genes screened | 98 (88 read, 10 not lifted) | 98 |
| conditions with the same status | 53 of 62 | |
| conditions not assessed on GRCh37 | 9 (each names a gene with no GRCh37 lift) | 0 |

**Genes not lifted (14 of 140).** A coding base the two assemblies spell differently (APOB, DSP, F5, FBN1, FREM2, G6PD, RBM20, SLC39A4, TTN), no mapping for the gene (GDF2, HNF1B, SLC46A1) or exon windows that do not share one mapped segment (FOXP3, WAS). Their conditions (factor V Leiden, G6PD deficiency, familial hypercholesterolemia, Marfan, TTN dilated cardiomyopathy, PKP2-ARVC, pulmonary arterial hypertension, HNF1B, FREM2) print "not assessed" with the gene and the reason. They are not read and not called clear.

**On the 88 genes read on both builds.** Non-intronic variants: 489 in the union, 486 in both with the same name, type and zygosity. The ClinVar attention tier (29 rows) is identical gene by gene. Intronic counts differ by 0 to 2 per gene (callers and alignments differ) except NOTCH2 (223 against 50). The three GRCh37-only non-intronic NOTCH2 variants (c.112G>A, c.137A>G and a 5' UTR insertion, all heterozygous) were not traced to a cause; NOTCH2's exon coordinates and protein check out on GRCh37, so a lift error is not what the checks show, and the near-identical NOTCH2NL paralogs are a candidate explanation that was not tested.

A flank base the assemblies spell differently is not named against the registry: a record there is counted in the gene's `skipped.assembly_difference` and left out (LDLR c.1060+7T>C was the case that showed it).
