# Ancestry PCA panel experiment

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

What an ancestry pca panel can reach on public founders, markers chosen on a training half and scored on the other half.

Files: ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz, ALL.chr21.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz, ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz. People: 1254 to choose markers and fit the PCA, 1250 scored (AFR 330, AMR 173, EAS 252, EUR 251, SAS 244). 347,427 candidate markers; markers at least 100,000 bases apart.

## Match with the recorded group, by panel size

| Markers | Overall | Without AMR | AFR | AMR | EAS | EUR | SAS | Not ambiguous | Ambiguous |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 988 of 1250 (79.0%; 77% to 81%) | 903 of 1077 (83.8%; 82% to 86%) | 99% | 49% | 86% | 77% | 68% | 718 of 778 (92.3%; 90% to 94%) | 270 of 472 (57.2%; 53% to 62%) |
| 200 | 1119 of 1250 (89.5%; 88% to 91%) | 1038 of 1077 (96.4%; 95% to 97%) | 99% | 47% | 98% | 97% | 90% | 951 of 1021 (93.1%; 91% to 95%) | 168 of 229 (73.4%; 67% to 79%) |
| 400 | 1178 of 1250 (94.2%; 93% to 95%) | 1061 of 1077 (98.5%; 98% to 99%) | 99% | 68% | 100% | 97% | 97% | 1034 of 1047 (98.8%; 98% to 99%) | 144 of 203 (70.9%; 64% to 77%) |
| 800 | 1210 of 1250 (96.8%; 96% to 98%) | 1072 of 1077 (99.5%; 99% to 100%) | 99% | 80% | 100% | 100% | 99% | 1104 of 1118 (98.8%; 98% to 99%) | 106 of 132 (80.3%; 73% to 86%) |

## The program's own function on the same people

`ancestry.pca._try_full_pca` was run on 40 test people with a reference built from the training half: it gave the same call as this tool's arithmetic for **40 of 40**, and labeled **40 of 40** calls "high" confidence, although its own result flags **18 of them ambiguous** (a margin under 0.15).

## How to read this

- Markers were chosen on the training half only, so the test half is not used twice. The 12-marker fallback scored 88.8% on the same kind of split (`ANCESTRY-FALLBACK-CHECK.md`).
- A panel chosen on a few chromosomes shows what such a panel can do. It is not the panel to ship: that one should span the genome and sit on common arrays.
- The program's path calls "high" confidence whenever the reference file exists, whatever the margin; the ambiguous columns show what that label would be hiding.
