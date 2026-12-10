# Public-truth checks (lane E, T1)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Sample-level accuracy checks of the program's calls against public truth sets. Public genomes only (1000 Genomes 30x, GIAB HG002): no person's data,
no run folder. Truth tables here are small and each says where it came from; the raw downloads are not in the repository.

| File | What | Source | License as stated |
|---|---|---|---|
| `getrm_pgx.tsv` | GeT-RM consensus genotypes (CYP2B6, CYP2C9, CYP2C19, CYP2D6, CYP3A5, DPYD, NAT2, NUDT15, SLCO1B1, TPMT, UGT1A1, VKORC1) for the 182 samples in the 1000 Genomes 30x set | CDC GeT-RM consolidated PGx and HLA table V4 (2025-01-22) | none stated on the CDC page (a US government publication); the cell lines are Coriell's |
| `getrm_smn.tsv` | GeT-RM SMN1/SMN2 consensus copy numbers and the g.27134T>G marker, 15 samples, 9 in the 30x set | Prior et al., J Mol Diagn 2021;23:103-110 | none stated |
| `pharmvar_star_sites.json` | which of the program's defining sites each PharmVar star of six genes carries (core, and only some suballeles) | PharmVar public download (GRCh38 tables), 6.2.29 | CC BY-SA 4.0 (PharmVar database content), licensed separately from the program; PharmVar's Terms of Use, Section 3: research purposes only, no sale of the data. See `pharmvar_star_sites.LICENSE.md`. Only star-to-site membership for the program's own sites is kept |
| `cpic_phenotypes.json` | CPIC's phenotype for each GeT-RM diplotype that is a plain pair of CPIC allele names | CPIC database API | CC0 1.0 |
| `thresholds.json`, `known_findings.json` | the per-output pass thresholds (a ratchet at the measured value, each with its basis) and the discordances already in the error ledger | this lane | n/a |
| `results/*.json` | the measured results, committed with the program commit they were measured on | this lane | n/a |

The CDC page refuses scripted requests, so the two GeT-RM files were copied from a research session's download (2026-12-04 06:14); their SHA-256 and size are in
each table's provenance line. The other truth files read but not committed (SHA-256 in the results): the 1000 Genomes HLA types (Abi-Rached et al. 2018; computed by
PolyPheMe on exomes, **not lab-typed**), the 1000Y ver5 Y haplogroup calls (Poznik et al. 2016), and GIAB HG002 v5.0q (NIST).

## Re-measuring

```
python3 -m tools.benchmark.public_truth_build  --getrm XLSX --smn-pdf PDF --ped g1k_3202_ped.txt [--fetch]      # the truth tables
python3 -m tools.benchmark.public_truth_pgx    --samples ... --cache DIR                                       # PGx and HLA-B*57:01 tag, region slices of DRAGEN gVCFs
python3 -m tools.benchmark.public_truth_smn    --ref FA --cram-urls JSON --cache DIR                           # SMN, region slices of the 30x CRAMs
python3 -m tools.benchmark.public_truth_cyp2d6 --run --ref FA --cram-urls JSON --cache DIR [--shard K/N]       # CYP2D6 (Cyrius), about 10 minutes a sample
python3 -m tools.benchmark.public_truth_y      --run --published 1000Y.txt --cache DIR [--shard K/N]
python3 -m tools.benchmark.public_truth_hla    --run --truth HLA.txt --cache DIR [--shard K/N] [--stride 3]
python3 -m tools.benchmark.hg002_concordance   --truth-vcf V5.vcf.gz --confident-bed V5.bed --out-dir DIR --scope with-xy --truth-label v5.0q
python3 -m tools.benchmark.public_truth_report --cache DIR ... --write-thresholds                               # the results, the thresholds, the concordance table
```
Caches go under a `.nosync` folder, never the shared reference store. Every runner writes each sample's result as it finishes and skips finished samples on a restart.
`tests/unit/test_public_truth_scoring.py` runs the scoring rules on synthetic samples; `tests/unit/test_public_truth_results.py` checks the committed results against the
thresholds and replays the production star-allele caller on the committed per-site genotypes.

## Reproducing the official PGx scoreboard (GenomeLens and PharmCAT, GeT-RM development and held-out sets)

The official scoreboard (`results/scoreboard.json`, `scoreboard.md`) scores 148 GeT-RM samples (93 development, 55 held-out) from their DRAGEN 3.7.6 hg38 gVCF slices. It is reproduced from this checkout alone:

```
# 1. GenomeLens, production path, over the cached slices (a few minutes; writes only OUT/pgx/; take the heavy-run lock first)
python3 -m tools.benchmark.public_truth_run SLICE_CACHE OUT                  # SLICE_CACHE holds slices/<sample>.*.gvcf.gz and all.bed
# 2. PharmCAT v3.4.0 outputs are reused, not rerun: OUT/pharmcat -> the PharmCAT results directory (public_truth_pharmcat.run_sample made them); copy all.bed to OUT
# 3. score both tools with the same rules, E-960 applied
python3 -m tools.benchmark.public_truth_scoreboard --final --cache OUT --program-commit SHA --sealed-dir DIR_OUTSIDE_THE_REPO \
    --out-json SCRATCH.json --out-md SCRATCH.md [--dpyd-table data/pgx_haplotypes/dpyd_haplotypes.json --ped g1k_3202_ped.txt --seed-extra SEALED_IDS.txt --setup-manifest MANIFEST.json]
```
Compare the printed totals with `sets.development.total` and `sets.heldout.total` in `results/scoreboard.json`: the measured totals are withheld from this release until after presentation (ISPOR 2027, May 23-26),
so compare them with your own run of the official scoreboard when it is published. The stricter check is that each `OUT/pgx/<sample>.json` equals the official run's after dropping the `source` and timing keys.
Per-sample rows go only to `--sealed-dir`; the sealed unseen-v2 sample list (`--seed-extra`) and the unseen v1 manifest are kept out of the repository, so the leakage check skips what it cannot read and says so.
`--out-json` and `--out-md` default to the committed files: pass scratch paths unless you mean to replace the committed scoreboard. The unseen sets are carried frozen from `results/scoreboard_preview.json`.
