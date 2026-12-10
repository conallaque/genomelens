# Checking an install

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

The checks to run after installing GenomeLens, in the order that finds a fault cheapest, each with the line that says it passed and what to do when it does not. They are the program's own checks, chained: nothing here is a new tool. They show that this copy runs, on the committed synthetic genome (a small consumer-array file made for testing: no person's data), as the build ran. They do not show that the results are right for anyone: no model in the program has been validated against observed outcomes ([Intended use](INTENDED_USE.md), [Limitations](LIMITATIONS.md)). Like those pages, this is a draft for the author and for counsel.

Run each command from the program's folder, with the Python the program was installed with, and one analysis at a time on a machine.

## 1. The environment and the reference data

`python setup.py --check` reads the environment and writes nothing (every other setup action ends by writing the inventory of what is installed). **Passed** when every line under "Required packages" starts with `OK` and every reference asset you need is marked `[ok]`. An asset that is not there is marked `[MISSING]` and names the flag that downloads it (`--genome`, `--clinvar`, `--alphamissense`, `--gnomad`, `--pgs`). Java and the optional packages serve optional features (imputation, the ancestry plot).

## 2. The program loads and the privacy rules hold

`python -m tools.dev.gate --only privacy,gitignore,entry` runs three steps: the privacy guard over every tracked file, the repository's data-file rules, and an import of the program's modules. **Passed** when it ends with `3 of 3 steps passed` and the path of its report, and exits 0. It needs a git checkout, because it checks the tracked files.

## 3. The tests

`python -m tools.dev.gate` runs every check the repository's CI workflow makes, with the core tier of the tests (`--tier smoke` is the quickest, `--tier full` the whole suite, `--list` shows the steps). **Passed** when it ends with `N of N steps passed` and exits 0. Its report (`ci-<commit>.md` and `.json` in the folder `--out` names) is the record that it was run, and on which commit.

## 4. The synthetic genome, end to end, against its recorded result

`python -m tools.dev.golden check` runs the committed synthetic genome through `analyze.py` with the local model off, blanks the fields that change with every run (timestamps, the build's commit, the ClinVar release date and row count) and compares the checksums of every output file with the record. **Passed** when it prints `identical: N files match validation/golden/synthetic_no_ai.sha256`. About 40 seconds. A copy with no reference data uses `--bare` and its own record. The summary and professional reports have records of their own once they are seeded: `python -m tools.dev.golden check --report-mode summary`, and `professional`; with no record yet it says how to seed one and runs nothing. `CHANGED:` followed by file names means the outputs differ from the record: rerun the previous commit with `--keep` and compare.

## 5. The rehearsal of the personal command, offline

`python -m tools.synthetic_release_candidate` runs the command intended for a person's own file, on invented inputs: the same execution mode, privacy gate and private output folder. **Passed** when its `execution mode` line says `personal_local`, its `inference` line `local` and its `run dir gitignored` line `True`. `tests/unit/test_offline_personal_run.py` repeats it with every connection that leaves the machine blocked and recorded.

## 6. Before the first run on a real file

`python -m tools.personal_run_preflight --genome PATH` checks privacy and configuration and never opens the genome (it checks that the path exists, its format and its index). **Passed** when it ends with `READY_FOR_PERSONAL_RUN`. `NOT_READY_FOR_PERSONAL_RUN` follows a list of blockers, each a reason and what to do: for example, with no local model running it says so, and a run with `--no-ai` needs none.

## 7. Which public benchmark inputs are installed

`python -m core.benchmarks` lists each public benchmark input and whether it is installed. It downloads nothing and searches no folder: it looks in the places it prints.

## After a data refresh

When the ClinVar tables are refreshed (`python setup.py --clinvar`), the record of step 4 blanks the release date and the row count, so a refresh alone does not fail it; any other difference is a change in behavior.

## What this does not show

- **That the results are right for any person.** The checks show that the program runs and reproduces its own recorded output on invented data.
- **That the reference data is current**, only that it is present. `economics-payload.json` (`reference_versions`) says which ClinVar release and which guideline snapshots a run read; the report does not print them yet.
- **Use on a real genome**, which is the operator's own, outside these checks, and which the data-handling page ([Data handling](DATA_HANDLING.md)) describes.

## Checks

`tests/unit/test_install_check_e32.py` holds this page to the code: each command names a module that exists and flags it defines, each line that says a step passed is printed by the tool that prints it, the gate's step names and tiers and the golden tool's modes are the tools', and the setup check is read-only.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
