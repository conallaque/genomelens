# Public genotypes for the outcome-targets ledger

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

These files let `tests/unit/test_outcome_targets_ledger.py` recompute the CAD polygenic-percentile entries of
`data/validation/outcome_targets.json` on every run. They are public data from the 1000 Genomes Project, not anyone's
personal data.

- `cad14_1000g_phase3.tsv.gz`: one line per site of the CAD panel in `risk/prs.py` (14 sites, GRCh37). Each line holds the
  rsID, the reference and alternative alleles, then the phased genotype of every sample, in the order of the samples file.
- `cad14_1000g_phase3_samples.txt.gz`: the 2,504 sample IDs, in column order.
- `integrated_call_samples_v3.20130502.ALL.panel.gz`: the release's sample panel (population and superpopulation).

**Source.** IGSR, 1000 Genomes phase 3 release 20130502 (the genotype VCFs and the sample panel), read with `bcftools`
at the 14 sites on 2026-11-18 for the HEOR and real-world-evidence review of that date. The data are available without
embargo; cite the 1000 Genomes Project Consortium, "A global reference for human genetic variation", Nature 2015.
