# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E12 (Lane E's pilot-readiness ranking, item 2): `docs/LIMITATIONS.md` lists what the program does not do, with its numbers, and a test recomputes them.

A partner's reviewer asks where the program stops being reliable. The limits are real and measured but were scattered across the report, the glossary and the
audit appendix. The register keeps one row for each limit with what it means for a reader, the number on the committed synthetic chip and where the report
shows it. Every number is recomputed here from the program (the panel callability of the chip, the pharmacogenomic call of CYP2D6, the lists of pages with no
grade), every statement of fact is tied to the text or the code that makes it, and the panel table is compared with the program's own on every run (it fails
and prints the table to paste when the program moves). Synthetic inputs only."""
from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "LIMITATIONS.md"
START, END = "<!-- panel-table:start -->", "<!-- panel-table:end -->"


@pytest.fixture(scope="module")
def chip():
    """The committed synthetic chip's panel callability and pharmacogenomic call, as the program computes them."""
    with contextlib.redirect_stdout(io.StringIO()):
        from core import qc
        from pgx.core import analyze_pgx
        from pipeline.common import parse_dna_file
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        return {"panels": qc._panel_callability(df), "pgx": analyze_pgx(df)}


def expected_panel_table(panels: dict) -> str:
    rows = ["| Panel | Answered | Asked | Percent answered |", "|---|---|---|---|"]
    for p in sorted(panels["panels"], key=lambda p: (-p["callable_pct"], p["panel"])):
        rows.append(f"| {p['panel']} | {p['called']} | {p['requested']} | {p['callable_pct']:g}% |")
    rows.append(f"| **All panels** | **{panels['total_called']}** | **{panels['total_requested']}** | **{panels['answered_pct']:g}%** |")
    return "\n".join(rows)


def _doc() -> str:
    return DOC.read_text(encoding="utf-8")


def _flat(text: str) -> str:
    return " ".join(text.split())


def test_the_panel_table_is_what_the_program_computes_for_the_chip(chip):
    text = _doc()
    assert text.count(START) == 1 and text.count(END) == 1 and text.index(START) < text.index(END)
    held = text[text.index(START) + len(START):text.index(END)].strip()
    want = expected_panel_table(chip["panels"])
    assert held == want, f"docs/LIMITATIONS.md is out of step with the chip's panel callability; between the markers it must read:\n{want}"


def test_the_first_limit_quotes_the_totals_the_coverage_block_prints(chip):
    panels = chip["panels"]
    text = _flat(_doc())
    assert f"{panels['total_called']} of {panels['total_requested']} panel loci" in text and f"({panels['answered_pct']:g}%)" in text
    assert panels["source_type"] == "array"


def test_cyp2d6_from_an_array_is_flagged_for_copy_number_and_ultrarapid_status(chip):
    gene = chip["pgx"]["per_gene"]["CYP2D6"]
    assert gene["um_caveat"] and gene["structural_status"], "the program flags both on the chip, as the second limit says"
    text = _flat(_doc())
    assert "ultrarapid status not assessed" in text and "copy number not assessed" in text


def test_the_pages_with_no_grade_are_counted_as_the_program_lists_them():
    from report import evidence_banners as eb
    text = _flat(_doc())
    assert f"{len(eb.UNGRADED_SECTIONS)} report sections and {len(eb.UNGRADED_PAGES)} pages" in text
    assert eb.LIFESTYLE_LINE.split(";")[0].lower() in text.lower()


def test_the_statements_of_fact_are_ones_the_texts_and_the_code_make():
    text = _flat(_doc())
    readme = _flat((ROOT / "README.md").read_text(encoding="utf-8"))
    glossary = _flat((ROOT / "GLOSSARY.md").read_text(encoding="utf-8"))
    assert "validated against observed outcomes" in text and "no external validation against observed outcomes" in readme
    assert "No model has been validated against observed outcomes" in glossary
    assert "preliminary" in text and "January 31, 2027" in text and "still preliminary" in readme and "January 31, 2027" in readme
    header = _flat(re.sub(r"<[^>]+>", " ", (ROOT / "report" / "assemble.py").read_text(encoding="utf-8").split('<div class="disc">', 1)[1].split("</div>", 1)[0]))
    assert "curated-variant approximations, not full clinical-grade PGS" in header and "curated-variant approximations" in text
    sources = "\n".join(p.read_text(encoding="utf-8", errors="replace") for d in ("report", "econ") for p in (ROOT / d).rglob("*.py"))
    for words in ("Not established", "none supported", "A measured zero"):
        assert words in sources and words in text, words
    with contextlib.redirect_stdout(io.StringIO()):
        from report import assemble
    part = next(p for p in assemble._PARTS if p[0] == "part-exploratory")
    assert "none of it is a clinical finding" in part[2]
    assert "none of it is a clinical finding" in text
    assert [p[0] for p in assemble._PARTS].index("part-exploratory") + 1 == 5 and 'Part 5, "Exploratory research"' in text


def test_every_limit_has_its_four_columns_and_a_place_in_the_report():
    rows = [ln for ln in _doc().splitlines() if re.match(r"\| \d+ \|", ln)]
    assert len(rows) >= 8
    for row in rows:
        cells = [c.strip() for c in row.strip("|").split("|")]
        assert len(cells) == 5 and all(cells), row
