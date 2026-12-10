# Accessibility checks

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

What has been checked so that a person who uses a keyboard, a screen reader or large text can read the reports, what has not, and how to repeat the checks. It claims no conformance with WCAG or with any other standard: WCAG's success criteria are the yardstick of some checks below and nothing more. Like [INTENDED_USE.md](INTENDED_USE.md) and [LIMITATIONS.md](LIMITATIONS.md), it is a draft for the author and for counsel.

## Checked by tests on every run

- **The structure of the main report in each of its three modes** (`tests/unit/test_report_landmarks_e25.py`): one `h1`, which is the title; one `main` landmark between the header and the footer; nothing in the body outside a landmark; every block tag closed; heading levels that never skip going down; links in running text underlined; every box that scrolls sideways reachable by keyboard.
- **Text contrast of the report's own colors** in the light scheme, the dark scheme and on paper (`tests/unit/test_contrast_e6.py`, `tests/unit/test_print_dark_e14.py`).
- **Print fit**: no table, word or header runs off the printed page (`tests/unit/test_print_overflow_e4.py`, `tests/unit/test_print_header_fit_e18.py`, `tests/unit/test_print_coverage_table_e19.py`).
- **The exported PDF** is tagged, carries its language and has an outline of its headings (`tests/unit/test_pdf_accessible_e27.py`).

## Checked by an automated pass (repeatable; the test suite runs it only when `GENOMELENS_AXE_JS` names a copy of axe-core)

`python -m tools.dev.a11y_axe --axe PATH/axe.min.js --out result.json RUN_FOLDER` loads each page of a run in Chromium, in the light scheme and then the dark one, runs axe-core on it and groups what it finds by rule: the rule's impact, the pages it fires on and its nodes in each scheme. axe-core is not vendored: pass the copy from your own install, or leave `--axe` out and name the copy in `GENOMELENS_AXE_JS`. The exit code is 1 when a rule of impact `serious` or `critical` fires that `--allow` does not name (`--fail-on` moves the threshold); a release script can run it on the three modes of a synthetic run, and `tests/unit/test_a11y_axe_e28.py` does when `GENOMELENS_AXE_JS` is set: it builds the main report in each mode and requires that nothing but text contrast fires.

Measured on 2026-11-26 with axe-core 4.10.3 on the committed synthetic chip's main reports: a run of the batch-3 build before the structure fix, and fresh renders of all three modes after it (the structure fix, with the tagged PDF). Nodes are counted in the light scheme and then the dark one:

| Main report | Before the structure fix | After |
|---|---|---|
| comprehensive | no `h1`, no `main` (297 nodes outside any landmark), 5 links told apart by color alone, 1 box that scrolls with no keyboard access; text contrast 15 and 30 nodes | text contrast, 15 and 30 nodes |
| professional | the same four, with 3 links; text contrast 2 and 19 | text contrast, 2 and 19 |
| summary | the same four, with 4 links and no scrolling box; text contrast 0 and 6 | text contrast, 0 and 6 |

The program's own contrast measure, made independently, counts 14 and 29, 2 and 19, and 0 and 6 on the same pages. The text left is a set of inline colors in other modules' page builders. The other 20 pages of a comprehensive run are not in the table: 16 have no `main` landmark, the emergency card has no `h1`, six skip a heading level, and text contrast fails on 17 of them (688 nodes in the light scheme, 939 in the dark one); `start_here.html` has no finding. They belong to the modules that write them.

## Not checked

- **Use with a screen reader** (VoiceOver, NVDA, JAWS) or with the keyboard alone, by a person. The tests and the pass above find what a program can recognize; they say nothing about how a page sounds or how it feels to move through.
- **Zoom and reflow** at 200 and 400 percent, and text spacing.
- **Whether a table's header cells name its columns in a way that reads well aloud**: axe finds a missing header, not a poor one.
- **Whether a chart or figure's text alternative says what the figure shows**: axe finds an unnamed one.
- **How the tagged PDF reads in a screen reader**: its tags, language and outline are tested; its reading order is not.
- **The WeasyPrint PDF backend**, which is tried first where it runs and does not run on the machine where this was made, so its PDF may lack the tags.
- **The pages other than the main report**, as above.

## Repeating the pass

1. Render the committed synthetic chip in the mode you want, for example `python analyze.py data/test_genome.txt --no-ai --pdf --report-mode summary --output OUT/report.html` (the three modes are `summary`, `professional` and `comprehensive`).
2. Run the tool on the output folder with the path to your copy of axe-core; add `--allow color-contrast` to see only the structure rules.
3. Read the summary it prints: a rule, its impact, the pages and the nodes in each scheme. `--out` keeps the raw result, with a sample of the nodes of each rule.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
