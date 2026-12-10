# Provenance

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](DISCLAIMER.md) and [LICENSE](LICENSE) Sections 18–20.

## Authorship

GenomeLens is an independently developed project by Conall R. Aque. Its license states the authorship as
follows (LICENSE Section 24.1, quoted as written):

> GenomeLens was developed by Conall Aque with substantial AI-assisted engineering under his direction,
> selection, arrangement, review and modification. Licensor asserts copyright only in qualifying
> human-authored expression, original selection, coordination and arrangement, human modifications, and
> other material in which Licensor lawfully holds or is authorized to license the relevant rights. No claim
> is made to solely AI-generated material lacking legal protection, third-party material or unprotectable
> scientific knowledge.

In practice, this means:

- **Human direction, selection and arrangement:** the author decided what the program does, which methods,
  models, conditions, parameters and sources it includes, how it is organized, and how its reports are
  structured, and reviewed what was built.
- **Review and approval:** the author reviewed and approved every decision, including those made in
  automated sessions, and directed a change wherever he disagreed.
- **AI-assisted engineering:** much of the code, the automated checks and the documents were produced with
  AI software tools working under that direction.
- **Human modifications:** the author's own changes to that material.
- **Third-party material:** data, programs and text made by others, under their own terms
  ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md), [docs/USE-RIGHTS.md](docs/USE-RIGHTS.md)).
- **Uncertain status:** some material may not be protected by copyright; no claim is made to it beyond what
  the law allows (LICENSE Section 24.2).

No employer, school or other organization owns, sponsors or endorses GenomeLens (LICENSE Section 6.2).

## Data in this repository

**No personal genome, genotype file or health record of the author is included in this repository.**

The test fixtures and benchmark material are synthetic, or come from public sources:

- **Genome in a Bottle (GIAB):** public reference samples from NIST (for example slices of HG002).
- **1000 Genomes Project:** public reference genotypes.
- **GeT-RM:** public pharmacogenomic reference-material results, used for the optional benchmark.
- **Personal Genome Project (PGP):** public participant data, used as test fixtures.

**Withheld from this release:** the Open Humans participant laboratory values and participant identifiers,
and the consumer genome traces. They are not in the repository or its history.

## History

The release repository starts with a fresh history; earlier development history is not included. An
earlier public portfolio repository (2026) carried an all-rights-reserved notice and granted no license; it
did not contain the engine.

Copyright © 2026 Conall R. Aque. All rights reserved except as expressly granted.
