# License notice for `pharmvar_star_sites.json`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

**This file is licensed separately from the program and stays under CC BY-SA 4.0 (ShareAlike).**

- **Attribution:** PharmVar, www.pharmvar.org
- **Adapted:** defining sites extracted from the PharmVar CYP2C9, CYP2C19, CYP2D6, CYP3A5, NUDT15 and SLCO1B1 downloads of
  2026-12-04 (PharmVar release 6.2.29; each download's URL, size and SHA-256 are in the file's `provenance` block).
  The file keeps only which of the program's own defining sites each PharmVar star allele carries.
- **License:** Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA 4.0),
  https://creativecommons.org/licenses/by-sa/4.0/. PharmVar states: "The PharmVar database content is licensed under a
  Creative Commons Attribution-ShareAlike 4.0 International license."
- **Research-only use (PharmVar Terms and Conditions, Section 3, https://www.pharmvar.org/terms-and-conditions):** users
  agree "to only use the data for research purposes and not with any intent to offer all or any part of the data for sale
  as a commercial item."

The file's own `provenance.license` field says "no license stated on the download". That field was written when the file
was built. The terms above are PharmVar's site terms, read on 2026-12-08.

Only the optional GeT-RM benchmark uses this file (`tools/benchmark/public_truth_score.py`). The program's drug-gene
calls do not read PharmVar data; they use CPIC definitions (CC0) and positions from published papers.

To refresh it to a newer PharmVar release, run
`python3 -m tools.benchmark.public_truth_build --getrm GETRM.xlsx --smn-pdf SMN.pdf --ped g1k_3202_ped.txt --fetch`
(see the README's Verification section). A refreshed file stays under the same terms.
