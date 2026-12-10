# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gene-detection section as a reader gets it: through the real report builder and the real writer filter.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON.

Per the audit lessons: a hand-built result passes while production is broken, so the result here is the screen's own output, and the page is
the report builder's own output. The wiring checks are static because a full pipeline run is minutes long; the full runs were made by hand
on three real inputs and are recorded in validation/production_reachability.json.
"""
from __future__ import annotations

import ast
import html as _html
import inspect
import re
from pathlib import Path

import pytest

from report import renderers
from report.gene_detection_html import build_gene_detection_html
from report.reader_text import reader_text
from risk.gene_detection import analyze_gene_detection
from tools.dev.pipeline_source import run_source

ROOT = Path(__file__).resolve().parent.parent.parent
HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr17,length=83257441>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
PATH_A = ("43124027", "ACT", "A")           # c.68_69del, pathogenic, three stars
LP_ONE = ("43045712", "T", "G")            # c.5558A>C, likely pathogenic, one star
BENIGN = ("43071077", "T", "C")            # c.4837A>G


def _vcf(tmp_path, *variants):
    p = tmp_path / "t.vcf"
    p.write_text(HDR + "".join(f"chr17\t{v[0]}\t.\t{v[1]}\t{v[2]}\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n" for v in variants))
    return str(p)


def _screen(tmp_path, *variants):
    return analyze_gene_detection(_vcf(tmp_path, *variants), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None)


def _page(res):
    return renderers.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                       dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none", economics_result={},
                                       gene_detection_result=res)


def _visible(html: str) -> str:
    out = re.sub(r"<(style|script)[^>]*>.*?</\1>", " ", html, flags=re.S | re.I)
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", out)))


def _section(html: str) -> str:
    i = html.index('id="condition-detection"')
    return html[i:html.index("</section>", i)]


def test_a_pathogenic_result_renders_the_spec_table_in_the_real_report(tmp_path):
    html = _page(_screen(tmp_path, PATH_A))
    assert 'id="condition-detection"' in html and "#condition-detection" in html            # section and its navigation link
    sec = _section(html)
    assert 'data-status="pathogenic_detected"' in sec and 'data-pathogenic="TRUE"' in sec
    text = _visible(sec)
    for needle in ("17:43124027 ACT>A", "c.68_69del", "p.Glu23Valfs*17", "Frameshift", "RCV", "VCV000017662", "Pathogenic",
                   "reviewed by expert panel", "Pathogenic?", "heterozygous"):
        assert needle in text, f"missing from the rendered section: {needle}"


def test_the_none_sentence_and_its_limits_are_on_the_page_together(tmp_path):
    sec = _section(_page(_screen(tmp_path, BENIGN)))
    text = _visible(sec)
    assert "No pathogenic BRCA1 variant detected." in text
    assert "not 'no risk'" in text                                                          # the negative-result statement
    assert "Assay scope: WGS" in text and "cannot see" in text.lower()


def test_one_review_star_is_never_rendered_as_a_clean_result(tmp_path):
    sec = _section(_page(_screen(tmp_path, LP_ONE)))
    text = _visible(sec)
    assert "No pathogenic BRCA1 variant detected." not in text
    assert "2-star" in text and "under two review stars" in text


def test_an_unavailable_screen_renders_a_not_run_block_and_never_the_negative_sentence():
    res = {"available": False, "reason": "This section needs GRCh38 coordinates and the file's build was read as 'grch37'.",
           "negative_note": "No result here means 'no pathogenic variant was found by this screen', not 'no risk'.",
           "assay_scope": "UNKNOWN", "assay_scope_note": ""}
    text = _visible(_section(_page(res)))
    assert "Not run." in text and "GRCh38" in text and "No pathogenic BRCA1 variant detected." not in text


def test_no_screen_means_no_section_and_no_navigation_entry():
    html = _page(None)
    assert 'id="condition-detection"' not in html and "#condition-detection" not in html


def test_the_section_sits_after_the_clinical_variants_screen_it_deepens(tmp_path):
    html = renderers.build_html_report(
        tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz", no_ai=True,
        model="none", economics_result={},
        clinical_variants_result={"available": True, "n_scanned": 10, "n_plp": 0, "n_actionable": 0, "n_carrier": 0, "n_affected": 0,
                                  "n_vus_in_acmg": 0, "buckets": {}, "vus_in_acmg": [], "findings": [], "assay_scope": "WGS",
                                  "assay_scope_note": "", "negative_disclaimer": "n", "disclaimer": "d"},
        gene_detection_result=_screen(tmp_path, BENIGN))
    assert html.index('id="clinical-variants"') < html.index('id="condition-detection"')


def test_no_code_identifier_reaches_the_visible_text(tmp_path):
    for variants in ((PATH_A,), (LP_ONE,), (BENIGN,)):
        text = _visible(_section(_page(_screen(tmp_path, *variants))))
        assert not re.findall(r"\b[A-Z][A-Z0-9]{2,}(?:_[A-Z0-9]+)+\b", text)                  # no ALL_CAPS_SNAKE constants
        assert not re.findall(r"\b[a-z]+(?:_[a-z]+){2,}\b", text), "a snake_case identifier is visible"
        assert "None" not in text.split() and "nan" not in text.lower().split()


def test_the_writer_filter_leaves_the_meaning_of_the_section_alone(tmp_path):
    sec = _section(_page(_screen(tmp_path, PATH_A, LP_ONE)))
    after = reader_text(sec)
    assert 'data-pathogenic="TRUE"' in after and "TRUE" in _visible(after)
    assert _visible(after).count("FALSE") == _visible(sec).count("FALSE")


def test_html_special_characters_in_data_are_escaped(tmp_path):
    res = _screen(tmp_path, PATH_A)
    res["conditions"]["brca1"]["attention"][0]["clinvar"]["conditions"] = "<script>alert(1)</script>"
    res["conditions"]["brca1"]["name"] = "BRCA1 <b>x</b>"
    html = build_gene_detection_html(res)
    assert "<script>alert(1)</script>" not in html and "&lt;b&gt;" in html


# ── wiring ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_report_builder_takes_the_result_and_the_pipeline_passes_it():
    assert "gene_detection_result" in inspect.signature(renderers.build_html_report).parameters
    tree = ast.parse(run_source())
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "build_html_report"]
    assert calls and any("gene_detection_result" in [k.arg for k in c.keywords] for c in calls)
    assert any(isinstance(n, ast.Call) and getattr(n.func, "id", "") == "analyze_gene_detection" for n in ast.walk(tree))


def test_a_failed_screen_is_reported_on_the_page_not_dropped():
    """A broad except that only logs leaves the section absent, and an absent section reads as nothing to report. The pipeline's handler
    must put an unavailable result with a reason where the section would have been."""
    src = run_source()
    i = src.index("Gene-detection screen (condition-level detail")
    block = src[i:i + 2600]
    assert 'except Exception as e:' in block and '"available": False' in block and "nothing here says anything" in block


def test_the_result_is_written_beside_the_report_through_the_emission_boundary():
    src = run_source()
    assert 'writer_id="pipeline.gene_detection"' in src and '"gene_detection.json"' in src
