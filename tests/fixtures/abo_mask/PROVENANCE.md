# ABO region of the public GIAB HG006 benchmark, with its confident regions

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Used by tests/unit/test_abo_tile_counts_what_the_page_prints.py. Public data (Genome in a Bottle, NIST), cut 2026-12-02 to chr9:133,250,000-133,280,000 (GRCh38), the ABO gene and its flanks.

| File | Cut from | Source SHA-256 |
|---|---|---|
| HG006_ABO_region.vcf | HG006_GRCh38_1_22_v4.2.1_benchmark.vcf.gz (`bcftools view -r chr9:133250000-133280000`; contig lines of alt, unplaced and decoy sequences dropped) | dde81deeebbd2601421ca3682f98b06987dbd3aef80b6a1a379ab77adfc96805 |
| HG006_ABO_region.bed | HG006_GRCh38_1_22_v4.2.1_benchmark.bed (intervals on chr9 that overlap the window, clipped to it) | 1140193050a4b9aa6bc4a057ff0dfc1b27613384a8400f9125cab6279df05510 |

Both from the NIST v4.2.1 GRCh38 benchmark files of the GIAB release under https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/ChineseTrio/HG006_NA24694_father/ (the copies the cohort runner uses; hashes above).
The slice holds the O-allele insertion (chr9:133257521 T>TC, 0/1) and no record at rs8176746, rs8176747 or rs7853989, which lie inside the confident regions.
