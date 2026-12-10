# Ancestry PCA panel experiment

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

What an ancestry pca panel can reach on public founders, markers chosen on a training half and scored on the other half.

Files: ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz, ALL.chr21.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz, ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz. People: 1254 to choose markers and fit the PCA, 1250 scored (AFR 330, AMR 173, EAS 252, EUR 251, SAS 244). 347,427 candidate markers; markers at least 250,000 bases apart.

## Match with the recorded group, by panel size

| Markers | Overall | Without AMR | AFR | AMR | EAS | EUR | SAS | Not ambiguous | Ambiguous |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 1007 of 1250 (80.6%; 78% to 83%) | 919 of 1077 (85.3%; 83% to 87%) | 99% | 51% | 94% | 80% | 64% | 698 of 756 (92.3%; 90% to 94%) | 309 of 494 (62.5%; 58% to 67%) |
| 200 | 1149 of 1250 (91.9%; 90% to 93%) | 1043 of 1077 (96.8%; 96% to 98%) | 99% | 61% | 100% | 96% | 92% | 989 of 1016 (97.3%; 96% to 98%) | 160 of 234 (68.4%; 62% to 74%) |
| 390 | 1213 of 1250 (97.0%; 96% to 98%) | 1070 of 1077 (99.4%; 99% to 100%) | 99% | 83% | 100% | 100% | 98% | 1081 of 1098 (98.5%; 98% to 99%) | 132 of 152 (86.8%; 81% to 91%) |

## The program's own function on the same people

`ancestry.pca._try_full_pca` was run on 40 test people with a reference built from the training half: it gave the same call as this tool's arithmetic for **40 of 40**, and labeled **40 of 40** calls "high" confidence, although its own result flags **17 of them ambiguous** (a margin under 0.15).

## How to read this

- Markers were chosen on the training half only, so the test half is not used twice. The 12-marker fallback scored 88.8% on the same kind of split (`ANCESTRY-FALLBACK-CHECK.md`).
- A panel chosen on a few chromosomes shows what such a panel can do. It is not the panel to ship: that one should span the genome and sit on common arrays.
- The program's path calls "high" confidence whenever the reference file exists, whatever the margin; the ambiguous columns show what that label would be hiding.
