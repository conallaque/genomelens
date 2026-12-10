# PUBLIC_PHENOAGE_COMPLETE_001 — assignment record

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-21. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Committed **before** this sample's PhenoAge completeness was examined.

```
PUBLIC_PHENOAGE_COMPLETE_001 = Open Humans member (id withheld from this release)
file                         = DirectLabs Results.pdf
assigned_at_commit           = 82c33cbc0e9f5a7dd6ee2e6e2c9e5cbd0f7e0000 (see git log)
assignment_is_permanent      = true
```

## Why this candidate

Its "Tests Requested" line names a CMP14 panel, a CBC with differential
and platelets, and a C-reactive protein — between them the chemistry,
haematology and inflammation analytes Levine PhenoAge requires. That is a
statement about which panels were ORDERED, read off the requisition line,
not about which results came back or what they were.

## NOT BLIND, and declared

This document was already parsed in stage 3 for its hormone panel, and its
hormone values appear in a committed artifact. It is therefore **not a
blind sample for PhenoAge purposes**, and no claim of blindness is made
for it.

What the assignment still buys is the thing that matters: the sample is
fixed before its PhenoAge completeness is known, so it cannot be swapped
for another if the result is uninteresting. Prior exposure was to a
disjoint set of analytes — the hormone panel shares no marker with the
nine PhenoAge inputs.

## Contract

1. Only genuinely measured values. No synthetic completion.
2. No cross-person combination.
3. No cross-date combination unless the source supports one draw.
4. The first run is preserved before any code change.
5. If any required input is absent, the outcome is PHENOAGE_UNAVAILABLE
   with the missing list, and the validation dimension stays NO.
