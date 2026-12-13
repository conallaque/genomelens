# `ancestry/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Ancestry and lineage: AIM-based population inference, Y-DNA and mtDNA haplogroups, local ancestry painting, deep ancestry, the ancestry narrative.

| | |
|---|---|
| Layer | L1 analysis (see `ARCHITECTURE.md`) |
| May import | `core` only. |
| Start with | `pca.py`, `y_haplogroup.py`, `mt_haplogroup.py`, `local.py`, `deep.py`, `story.py` |

## Modules

<!-- BEGIN GENERATED: module table -->

19 modules. Status comes from `validation/production_reachability.json`; regenerate after any move.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `aim_evidence.py` | 153 | production | What the genome says at an ancestry-informative marker, asked of the canonical locus layer. |
| `ancient_dna.py` | 373 | production | Ancient-DNA comparison: a genome's Y-DNA and mtDNA lineages and a gene-level marker panel beside Viking-age |
| `ancient_dna_data.py` | 190 | production | The curated ancient-DNA reference data: loading, counts, allele trajectories and the marker identity gate. |
| `ancient_dna_reads.py` | 396 | production | Genotypes for the ancient-DNA page from the reads or the VCF, each labeled with where it came from. |
| `archaic_pack.py` | 257 | not classified | The optional archaic-segment table (Sprime calls, Browning et al. 2018) and a person's alleles at it. Population-history information only. |
| `contracts.py` | 112 | production | The shapes of the `ancestry` results that later pipeline stages read: mtDNA and Y-DNA haplogroups, and ancestry. |
| `deep.py` | 538 | production | Deep Ancestry — archaic + ancient-population + sub-continental + migration |
| `local.py` | 327 | production | Local Ancestry Deconvolution (Chromosome Painting) |
| `mt_haplogroup.py` | 1,502 | production | mtDNA Haplogroup Analysis Module |
| `mt_node_rules.py` | 28 | production | Which mtDNA nodes need a marker of their own, and which one a marker rules out (D17 and D18, 2026-11-24). |
| `pc_call.py` | 82 | production | The ancestry call from the installed principal-component panel (RC4b-2 / G5, 2026-12-02). |
| `pc_callset.py` | 125 | production | The ancestry panel's SNPs read straight from a whole-genome VCF or gVCF (RC4b-2 / G5 follow-up, 2026-12-02). |
| `pc_local.py` | 113 | production | Local ancestry from the 1000G panel's 30,000 SNPs: one call per 5 Mb window (RC4b-2 / G5, 2026-12-02). |
| `pc_model.py` | 176 | production | The principal-component model of ancestry: fit on a reference genotype matrix, project one person onto it, classify the projection (X1, 2026 |
| `pc_panel.py` | 159 | production | The reference panel for the principal-component model: its file, its SNP table, and a person's genotypes at its SNPs (X1, 2026-11-27). |
| `pc_projection.py` | 115 | production | One person's position among the reference: their principal-component coordinates, read from the program's genotype frame (X1, 2026-11-27). |
| `pca.py` | 814 | production | PCA-Based Ancestry Estimation |
| `story.py` | 619 | production | Ancestral Story — AI-narrated deep-history of who you are |
| `y_haplogroup.py` | 1,245 | production | Y-DNA Haplogroup Analysis Module |

<!-- END GENERATED: module table -->
