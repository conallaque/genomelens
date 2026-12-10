# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P1-3): the coverage of the analysis is on page one, and four questions are kept apart.

The review's synthetic-chip example: 100% of the rows in the file have a call, a "Fair" input grade, and yet only 31 of the 276 panel loci
the program asked about were answered (11.2%). The data-quality section said so, deep in the report. Page one now carries one block with four
separate questions (input file quality, analytical coverage, confidence in findings, clinical confirmation) and the panel-by-panel table,
every number read from a record the run already holds. Each test fails on the code at batch 1 (0f5603ad), which had no such block.
Synthetic inputs only (the committed chip)."""
from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

import pytest

from report import assemble
from report.pages.coverage import build_coverage_html

ROOT = Path(__file__).resolve().parents[2]

PANELS = [  # the panel records of the committed chip, as `core.panel_callability.summarize` returns them
    {"panel": "ABO / blood type", "requested": 4, "called": 0, "callable_pct": 0.0},
    {"panel": "Genetic longevity proxy", "requested": 9, "called": 3, "callable_pct": 33.3},
    {"panel": "PGx", "requested": 25, "called": 3, "callable_pct": 12.0},
    {"panel": "PRS/PGS", "requested": 77, "called": 7, "callable_pct": 9.1},
    {"panel": "PheWAS", "requested": 96, "called": 11, "callable_pct": 11.5},
    {"panel": "Supplements", "requested": 16, "called": 5, "callable_pct": 31.2},
    {"panel": "Y-DNA", "requested": 49, "called": 2, "callable_pct": 4.1},
]
QC = {"grade": "Fair", "grade_class": "qc-grade-fair", "grade_note": "Moderate coverage. Some risk scores will be incomplete.",
      "callability_pct": 100.0, "total_snps": 200028,
      "panel_callability": {"panels": PANELS, "total_requested": 276, "total_called": 31, "answered_pct": 11.2, "source_type": "array"}}
COUNTS = {"guideline": 1, "established": 0, "observational": 14, "preliminary": 0, "insufficient": 2}
CONFIRM = {"variants": 3, "drug_gene": 2, "specialist": 1}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).strip()


def test_the_block_keeps_the_four_questions_apart_and_adds_no_score():
    html = build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM, quality_section=True)
    rows = re.findall(r"<tr><th scope='row'>([^<]+)</th>", html)
    assert rows == ["1. Input file quality", "2. Analytical coverage", "3. Confidence in findings", "4. Clinical confirmation"]
    assert "never added into one score" in html
    assert not re.search(r"overall (score|grade)|combined|composite", _text(html), re.I)


def test_the_numbers_are_the_records_the_review_quoted():
    text = _text(build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM))
    assert "Fair" in text and "100% of the 200,028 rows in the file have a call" in text
    assert "31 of 276 requested panel loci answered (11.2%)" in text
    for p in PANELS:                                                    # panel by panel, as the review's table lists them
        assert f"{p['panel']} {p['callable_pct']:g}% {p['called']} of {p['requested']}" in text


def test_the_panels_are_listed_from_most_to_least_answered():
    html = build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM)
    names = re.findall(r"<tr><td>([^<]+)</td><td class='qc-grade-\w+'>", html)
    assert names == ["Genetic longevity proxy", "Supplements", "PGx", "PheWAS", "PRS/PGS", "Y-DNA", "ABO / blood type"]


def test_confidence_counts_use_the_five_phrases_of_the_one_hierarchy():
    from core import evidence_hierarchy as eh
    text = _text(build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM))
    assert "17 recommendation lines:" in text
    for phrase, n in zip(eh.PHRASES, COUNTS.values(), strict=True):
        assert f"{phrase} {n}" in text


def test_the_confirmation_row_says_what_read_the_file_and_never_calls_it_diagnostic():
    chip = _text(build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM))
    assert "3 high-significance variant findings" in chip and "2 drug-gene findings with a guideline recommendation" in chip
    assert "1 reason to see a specialist" in chip and "a consumer genotyping array" in chip and "not a diagnostic test" in chip
    wgs = {**QC, "panel_callability": {**QC["panel_callability"], "source_type": "wgs"}}
    assert "a whole-genome sequencing file" in _text(build_coverage_html(wgs, grade_counts=COUNTS, confirm=CONFIRM))
    assert "nothing on this file calls for a decision" in _text(
        build_coverage_html(QC, grade_counts=COUNTS, confirm={"variants": 0, "drug_gene": 0, "specialist": 0}))


def test_a_run_without_panel_records_says_not_measured_rather_than_a_number():
    bare = {k: v for k, v in QC.items() if k != "panel_callability"}
    html = build_coverage_html(bare, grade_counts=COUNTS, confirm=CONFIRM, quality_section=True)
    assert "not measured for this run" in html and "panel by panel" not in html and 'href="#quality-control"' not in html
    assert build_coverage_html(None) == "" and build_coverage_html({}) == ""


def test_the_link_to_data_quality_is_there_only_when_that_section_is():
    assert 'href="#quality-control"' in build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM, quality_section=True)
    assert 'href="#quality-control"' not in build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM, quality_section=False)


# ── in the whole report ──────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def chip_report():
    """The committed synthetic chip's main report, with the QC result the pipeline computes for it."""
    with contextlib.redirect_stdout(io.StringIO()):
        from core import qc as qcmod
        from pgx.core import analyze_pgx
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        path = str(ROOT / "data" / "test_genome.txt")
        df = parse_dna_file(path)
        db = load_snp_database()
        tier1, apoe = tier1_lookup(df, db)
        qc = qcmod.run_qc(df, filepath=path, tier1_match_count=len(tier1), file_format="23andme", db_size=len(db))
        html = assemble.build_html_report(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None,
                                          dna_filepath=path, no_ai=True, model="none", pgx_result=analyze_pgx(df), qc_result=qc)
    return html, qc, tier1


def test_page_one_holds_the_block_under_the_tiles_and_before_the_key_findings(chip_report):
    # F1 (Lane F, 2026-11-27): the block comes first in the summary, right under the decision tiles, so how much of the file could be read
    # is on the first screen before any finding is listed (the external review's P1; it followed the key findings from E5 to F1)
    html, qc, _ = chip_report
    assert html.count('id="coverage"') == 1
    assert html.index('class="stats dt-tiles"') < html.index('id="coverage"') < html.index('id="key-findings"') < html.index('id="recommendations"')
    assert html.index('id="part-summary"') < html.index('id="coverage"') < html.index('id="part-economics"')
    block = _text(html[html.index('id="coverage"'):html.index("</section>", html.index('id="coverage"'))])
    pc = qc["panel_callability"]
    assert f"{pc['total_called']} of {pc['total_requested']} requested panel loci answered ({pc['answered_pct']:g}%)" in block
    assert f"{qc['grade']}" in block and "have a call" in block


def test_the_contents_link_to_the_block_and_the_link_lands(chip_report):
    html, _, _ = chip_report
    contents = html[html.index('<nav class="toc rc-nav"'):html.index("</nav>")]
    assert "<a href='#coverage' class='nl'>Coverage and confidence</a>" in contents


def test_the_confidence_counts_are_the_grades_of_the_recommendation_lines(chip_report):
    html, _, tier1 = chip_report
    block = html[html.index('id="coverage"'):html.index("</section>", html.index('id="coverage"'))]
    n_lines = len(re.findall(r'<li data-rec="variant">', html[html.index('id="recommendations"'):]))
    m = re.search(r"(\d+) recommendation lines?:", _text(block))
    assert m, "the block names how many recommendation lines it counted"
    # every line the summary lists is a line the block counted; the block may count more (the lists are cut at 12 and 10 on the page)
    assert int(m.group(1)) >= n_lines
    nums = [int(x) for x in re.findall(r"(?:Discuss with clinician|Potentially relevant finding|Informational|Exploratory|Cannot assess) "
                                       r"<strong>(\d+)</strong>", re.sub(r"</?span[^>]*>", "", block))]      # F1: each grade name is drawn as its pill
    assert len(nums) == 5 and sum(nums) == int(m.group(1))


def test_the_confirmation_counts_equal_the_decision_tiles(chip_report):
    html, _, _ = chip_report
    tiles = dict((label, int(n)) for n, label in re.findall(r'<div class="stat-n">(\d+)</div><div class="dt-l">([^<]+)', html)
                 if label in ("High-significance variant findings", "Drug-gene findings with a guideline recommendation",
                              "Reasons to see a specialist"))
    block = _text(html[html.index('id="coverage"'):html.index("</section>", html.index('id="coverage"'))])
    for label, n in tiles.items():
        singular = {"High-significance variant findings": "high-significance variant finding",
                    "Drug-gene findings with a guideline recommendation": "drug-gene finding with a guideline recommendation",
                    "Reasons to see a specialist": "reason to see a specialist"}[label]
        if n:
            assert f"{n} {singular}" in block or f"{n} {singular}s" in block or f"{n} {label.lower()}" in block, (label, n)
        else:
            assert singular not in block.replace(label.lower(), "")


def test_a_report_built_without_a_qc_result_has_no_block_and_no_dead_link():
    with contextlib.redirect_stdout(io.StringIO()):
        html = assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                          dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none")
    assert 'id="coverage"' not in html and "#coverage" not in html


def test_the_block_is_one_of_the_sections_of_the_summary_part():
    summary = assemble._PARTS[0]
    assert summary[0] == "part-summary" and "coverage" in summary[3][0][1]
    assert assemble._SECTION_LINKS["coverage"] == ("#coverage", "Coverage and confidence")
