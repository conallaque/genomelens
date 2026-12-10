# PUBLIC_END_TO_END_001 — assignment record

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-21. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Written and committed BEFORE either file's results were parsed.** Only
two things were checked to establish eligibility, and neither reads a
result:

1. whether the laboratory document mentions hormone analytes at all
   (keyword counts: testosterone 7, estradiol 6, DHEA 6, free T 2);
2. whether the genotyping file contains a line for each registry locus
   (presence counts only — no genotype was read).

```
PUBLIC_END_TO_END_001   = Open Humans member (id withheld from this release)
assigned_at_commit      = 99fcc3069873be9e3fee115a29f241bb44ec7ca4
assignment_is_permanent = true
```

| file | role |
|---|---|
| `DirectLabs Results.pdf` | measured hormone phenotype |
| `23andMe-genotyping.txt` | genotype at the registry loci |

Same-person pairing: both published under one Open Humans member account,
returned against the same `user.id` by the public-data API.

## The genome is an ARRAY, and that is a real limitation

This is **not** a whole-genome sample, and it is not being counted as one.
The paired-WGS cohort contract rejects arrays, for a good reason: an array
covers a few hundred thousand pre-selected sites, so *absence* of a variant
reflects the chip's design rather than the person.

What makes this admissible for a **locus-level** question is narrower: the
brief accepts "an explicit variant call at the locus", and an array does
make an explicit call at a site it genotypes. All three registry loci have
a line in this file.

So the claim available from this sample is:

> at these specific loci, this person's genotype was directly called

and emphatically **not**:

> this person carries no other hormone-relevant variants

Nothing may be concluded from a locus the chip does not carry. Array calls
also lack the depth and quality fields a sequencing callset provides, so
confidence is lower than for the holdout's gVCF.

## Contract

1. The frozen pathway runs first.
2. The complete first result is preserved before any code change.
3. The registry is **not** modified to fit this sample. If the measured
   analytes and the admitted variants do not line up, that is the finding.
