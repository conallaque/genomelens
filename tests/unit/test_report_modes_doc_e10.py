# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E10 (the coordinator's ruling of 2026-11-25): the report modes are documented, and the document cannot drift from the code.

`docs/REPORT_MODES.md` says what each mode keeps, how to ask for one and how long each prints; `docs/USAGE.md` has one short section that points at it.
The section table in the document is checked against `REPORT_MODES` and the parts of the report (the code is the record: change one and the other
fails, and the failure prints the table the code gives, ready to paste between the two markers). The mode names, the flag, the default and the two cover
lines the document quotes are checked against `core.report_modes`, and each page count in the document must say whether it was measured or estimated, so
an estimate cannot read as a measurement. No genome is read."""
from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

from core import report_modes as modes

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "REPORT_MODES.md"
USAGE = ROOT / "docs" / "USAGE.md"
START, END = "<!-- sections-table:start -->", "<!-- sections-table:end -->"
#: the two sections of the report with no entry in `_SECTION_LINKS` (the category tables have no contents link; the interpretation is written into the page)
OTHER_LABELS = {"categories": "Category tables (every variant, by category)"}
INTERPRETATION_ROW = "Interpretation by the local AI (only when that step runs)"


def expected_table() -> str:
    """The section table as the code gives it: every section of every part in order, and whether each mode holds it."""
    with contextlib.redirect_stdout(io.StringIO()):
        from report import assemble as a
    order = modes.MODES
    assert "pgx_actionable" in a.REPORT_MODES["summary"] and "pgx_compact" in a.REPORT_MODES["professional"] and "pgx" in a.REPORT_MODES["comprehensive"], (
        "the pharmacogenomics row below names one form of the section for each mode")
    rows = ["| Section | Summary | Professional | Comprehensive |", "|---|---|---|---|"]
    for number, (_part_id, title, _note, groups) in enumerate(a._PARTS, 1):
        rows.append(f"| **Part {number}: {title}** | | | |")
        for _group, keys in groups:
            for key in keys:
                if key in a._COMPACT_BLOCKS:
                    continue                                 # one row for the section, below
                if key == "pgx":
                    rows.append("| Pharmacogenomics | short block (what applies to you) | table (a row for every finding) | full section |")
                    continue
                label = a._SECTION_LINKS[key][1] if key in a._SECTION_LINKS else OTHER_LABELS[key]
                rows.append(f"| {label} | " + " | ".join("yes" if key in a.REPORT_MODES[m] else "no" for m in order) + " |")
    rows.append(f"| {INTERPRETATION_ROW} | " + " | ".join("yes" if "batched_interpretation" in a.REPORT_MODES[m] else "no" for m in order) + " |")
    return "\n".join(rows)


def _doc() -> str:
    return DOC.read_text(encoding="utf-8")


def test_the_section_table_is_what_the_code_keeps():
    text = _doc()
    assert text.count(START) == 1 and text.count(END) == 1 and text.index(START) < text.index(END)
    held = text[text.index(START) + len(START):text.index(END)].strip()
    assert held == expected_table(), f"docs/REPORT_MODES.md is out of step with REPORT_MODES; between the markers it must read:\n{expected_table()}"


def test_the_document_names_each_mode_the_flag_and_the_default():
    text = _doc()
    for mode in modes.MODES:
        assert f"`{mode}`" in text, mode
    assert "--report-mode" in text
    assert re.search(rf"`{modes.DEFAULT_MODE}`[^.\n]*default|default[^.\n]*`{modes.DEFAULT_MODE}`", text), "the document says which mode is the default"
    for flag_use in re.findall(r"--report-mode[ =](\S+)", text):
        assert flag_use.strip("`.,;|") in (*modes.MODES, "summary|professional|comprehensive"), flag_use


def test_the_cover_lines_the_document_quotes_are_the_ones_the_program_prints():
    text = _doc()
    for mode, line in modes.NOTES.items():
        assert line in text, f"the {mode} cover line"


def test_each_page_count_says_whether_it_was_measured_or_estimated():
    text = _doc()
    rows = {m: re.search(rf"^\| `{m}` \|.*$", text, re.M) for m in modes.MODES}
    for mode, row in rows.items():
        assert row, mode
        assert re.search(r"\((measured|estimate)\)", row.group(0)), f"the page count of the {mode} mode says neither measured nor estimate: {row.group(0)}"


def test_usage_has_one_short_section_that_points_at_the_document():
    text = USAGE.read_text(encoding="utf-8")
    heads = [m for m in re.finditer(r"^### Choosing a report mode\s*$", text, re.M)]
    assert len(heads) == 1
    rest = text[heads[0].end():]
    nxt = re.search(r"^#{1,3} ", rest, re.M)
    section = rest[:nxt.start()] if nxt else rest
    assert "REPORT_MODES.md" in section and "--report-mode" in section
    for mode in modes.MODES:
        assert f"`{mode}`" in section, mode
    assert len([ln for ln in section.strip().splitlines() if ln.strip()]) <= 14, "a short section"
