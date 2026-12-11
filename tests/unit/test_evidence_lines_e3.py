# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P0-3), the printed lines: every recommendation line of the main report carries a grade.

The Actionable Recommendations Summary lists the curated recommendation of each variant the person carries. The grade of each is assigned
from the records the run holds (a pharmacogenomic guideline for the person's phenotype, a ClinVar finding, the program's own record that no
guideline supports an action on the genotype) and shown beside the curated text, which is unchanged (in the public release a
medicine category's line prints the guideline pointer in its place, DRUG-HIDE-01). The nutrition page, whose genotype-led
lines carry no grade of their own, opens with the grade the program's record gives them.

Each test fails on the code at batch 1 (0f5603ad), where no line carried a grade. Synthetic inputs only (the committed chip)."""
from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

import pytest

from core import evidence_hierarchy as eh

ROOT = Path(__file__).resolve().parents[2]

REVIEWER_PHRASES = ("Discuss with clinician", "Potentially relevant finding", "Informational", "Exploratory", "Cannot assess")


@pytest.fixture(scope="module")
def chip():
    """The committed synthetic chip (data/test_genome.txt, not a person), read as the pipeline reads it."""
    with contextlib.redirect_stdout(io.StringIO()):
        from pgx.core import analyze_pgx
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        db = load_snp_database()
        tier1, apoe = tier1_lookup(df, db)
        pgx = analyze_pgx(df)
    return df, tier1, apoe, pgx


@pytest.fixture(scope="module")
def report(chip):
    from report.assemble import build_html_report
    df, tier1, apoe, pgx = chip
    with contextlib.redirect_stdout(io.StringIO()):
        return build_html_report(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None,
                                 dna_filepath=str(ROOT / "data" / "test_genome.txt"), no_ai=True, model="none", pgx_result=pgx)


def _items(report: str):
    sec = report[report.index('id="recommendations"'):]
    sec = sec[:sec.index("</section>")]
    # F1 (Lane F) wraps each line in a head and a body for the screen's finding rows; without the wrappers a line is exactly what it was
    return [re.sub(r'<span class="rec-(?:head|colon|body)">|</span>(?=</span>|<span class="rec-body">|$)', "", it)
            for it in re.findall(r'<li data-rec="variant">(.*?)</li>', sec, re.S)]


def _grade_of(item: str) -> str:
    m = re.search(r'data-evidence="([a-z]+)"', item)
    return m.group(1) if m else ""


def test_every_recommendation_line_carries_a_phrase_of_the_hierarchy(report):
    items = _items(report)
    assert len(items) >= 8, "the synthetic report has recommendation lines to grade"
    for it in items:
        assert _grade_of(it) in {r.key for r in eh.RUNGS}, it[:200]
        assert any(f">{p}<" in it for p in REVIEWER_PHRASES), it[:200]


def test_the_lines_the_reviewer_named_are_not_graded_above_informational(report):
    """COMT, caffeine (CYP1A2, ADORA2A), autoimmune screening (PTPN22) and diet (FTO, TCF7L2, LCT, TNF, IL6): no guideline directs
    a genotype-specific action on them, and the program records that."""
    by_gene = {re.match(r"\s*<strong>([^<(]+)", it).group(1).strip() if it.lstrip().startswith("<strong>")
               else re.match(r"\s*([A-Za-z0-9\-/]+)", it).group(1): _grade_of(it) for it in _items(report)}
    named = [g for g in ("COMT", "CYP1A2", "ADORA2A", "PTPN22", "FTO", "TCF7L2", "LCT", "TNF", "IL6") if g in by_gene]
    assert {"COMT", "PTPN22"} <= set(named) and len(named) >= 6, by_gene
    for g in named:
        assert by_gene[g] == "observational", (g, by_gene[g])


def test_a_pharmacogenomic_line_with_a_guideline_for_the_persons_phenotype_says_discuss_with_clinician(chip, report):
    pgx_genes = {a["gene"] for a in chip[3].get("actionable_findings") or []}
    assert pgx_genes, "the synthetic chip has an actionable pharmacogenomic finding"
    graded = {}
    for it in _items(report):
        m = re.match(r"\s*(?:<strong>)?([A-Za-z0-9\-]+)", it)
        graded[m.group(1)] = _grade_of(it)
    hit = [g for g in pgx_genes if g in graded]
    assert hit, (pgx_genes, graded)
    assert all(graded[g] == "guideline" for g in hit)


def test_the_curated_recommendation_text_is_unchanged(report):
    # DRUG-HIDE-01 (public release): a medicine category's line prints the guideline pointer in place of its curated advice;
    # every other line is the curated text, unchanged
    import json

    from report.pgx_cards import DRUG_ADVICE_CATEGORIES, DRUG_TEXT_POINTER
    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    texts = {v["recommendation"] for v in db.values() if v.get("category") not in DRUG_ADVICE_CATEGORIES} | {DRUG_TEXT_POINTER}
    items = _items(report)
    for it in items:
        body = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", it.split("</span>")[-1] if "</span>" in it else it))
        assert any(re.sub(r"\s+", " ", t)[:60].replace("&", "&amp;") in body or re.sub(r"\s+", " ", t)[:60] in body for t in texts), body[:120]
    medicine = {re.sub(r"\s+", " ", v["recommendation"])[:60] for v in db.values()
                if v.get("category") in DRUG_ADVICE_CATEGORIES and v.get("recommendation")}
    printed = " ".join(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", it)) for it in items)
    assert not [t for t in medicine if t in printed or t.replace("&", "&amp;") in printed]
    assert DRUG_TEXT_POINTER in printed          # the synthetic chip carries a medicine-category finding (CYP2C19)


# ── the nutrition page: genotype-led diet lines with no grade of their own ───────────────────────────────────────────────
def test_the_nutrition_page_opens_with_the_grade_of_its_genotype_led_lines():
    from report.evidence_banners import nutrition_banner, with_nutrition_banner
    page = "<html><body><h1>Personalized Nutrition Plan</h1><p>rs9939609 (FTO) AT: better response to lower-carb diet</p></body></html>"
    out = with_nutrition_banner(page)
    assert out.index('class="evi-banner"') < out.index("<h1")
    assert 'data-evidence="observational"' in out and ">Informational<" in out
    assert "Food4Me" in out and "PMID" in out                              # the program's own record, with its sources
    assert out.replace(nutrition_banner(), "") == page                      # nothing else on the page changed
    assert with_nutrition_banner(out) == out                                # idempotent
    assert with_nutrition_banner("<body>x</body>").index("evi-banner") < with_nutrition_banner("<body>x</body>").index("x</body>")


def test_the_real_nutrition_page_of_the_synthetic_chip_carries_the_banner(chip):
    from report.evidence_banners import with_nutrition_banner
    from wellness.nutrition import analyze_nutrition, render_nutrition_html
    with contextlib.redirect_stdout(io.StringIO()):
        html = render_nutrition_html(analyze_nutrition(chip[0]), file_label="test_genome.txt")
    out = with_nutrition_banner(html)
    assert out.count('class="evi-banner"') == 1 and ">Informational<" in out
    assert out.index('class="evi-banner"') < out.index("Personalized Nutrition Plan</h1>") + 40


def test_every_what_to_do_line_of_the_category_tables_carries_a_phrase_too(report, chip):
    """The category tables repeat each variant's curated recommendation under "Recommendation & context": a recommendation line as much
    as the summary list is, and the same grade applies to it."""
    lines = re.findall(r'<div class="rec-line" data-rec="variant">(.*?)</div>', report, re.S)
    assert len(lines) >= 10, "the synthetic report has category recommendation lines"
    for ln in lines:
        assert _grade_of(ln) in {r.key for r in eh.RUNGS}, ln[:200]
        assert any(f">{p}<" in ln for p in REVIEWER_PHRASES), ln[:200]
    # every "What to do" line is a graded one: none is left bare
    bare = [m for m in re.findall(r'<div class="rec-line"><span class="rec-label">What to do</span>(.*?)</div>', report, re.S)]
    assert not bare, bare[:2]
    # a variant's two lines (the summary list and its category row) carry the same grade
    summary = {re.match(r"\s*(?:<strong>)?([A-Za-z0-9\-]+)", it).group(1): _grade_of(it) for it in _items(report)}
    rows = re.findall(r"<td><strong>([A-Za-z0-9\-]+)</strong></td>.*?<div class=\"rec-line\" data-rec=\"variant\">(.*?)</div>", report, re.S)
    for gene, ln in rows:
        if gene in summary:
            assert _grade_of(ln) == summary[gene], (gene, _grade_of(ln), summary[gene])
