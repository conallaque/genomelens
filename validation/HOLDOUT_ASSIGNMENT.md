# PUBLIC_HOLDOUT_001 — assignment record

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-21. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Written and committed BEFORE any of this participant's data was parsed.**
The commit timestamp of this file is the evidence for that ordering; it is
the whole point of recording the assignment separately.

```
PUBLIC_HOLDOUT_001 = Open Humans member (id withheld from this release)
assigned_at_code_commit = 8f70a65d9c11fc4a78b39715c3c1c16c0fa799b4
assignment_is_permanent = true
```

## Files assigned

| file | type | status at assignment |
|---|---|---|
| `PUBLIC_HOLDOUT_001_gVCF_genome_illumina_blood_2015.zip` | Illumina whole-genome **gVCF** | never downloaded |
| `PUBLIC_HOLDOUT_001_HealthRecord_2014.pdf` | hospital health record | downloaded during cohort discovery, **never parsed** |
| `Whole_Exome_Blood_Files_...zip` | whole-exome | never downloaded |

## Prior contact, declared

The health-record PDF was downloaded during the Open Humans discovery
sweep that produced the DEV cohort. It was **never opened, parsed, or read**,
and no result from it informed any code change. Its only contribution was
its existence in a file listing, which is what made this participant
identifiable as a candidate.

Downloading a file is contact and is declared here rather than omitted.
The contamination that disqualified `PUBLIC_002` was different in kind:
its parsed output was inspected and code was then changed in response.
Nothing of that sort has happened here.

## Why this participant is the right holdout

The gVCF matters. Both DEV genomes are variants-only callsets, so an
absent locus is genuinely unknown and no registry variant could be
resolved. A gVCF carries reference blocks, which is the callability
evidence needed to distinguish "homozygous reference" from "not observed"
— the distinction §6 of the brief turns on.

## Contract

1. The frozen production parser and pipeline run first.
2. The complete first result is preserved before any code changes.
3. If a defect appears, `FIRST_HOLDOUT_RUN` is kept unchanged and the
   defect is classified before anything is fixed.
4. This participant is never reassigned to DEV.
