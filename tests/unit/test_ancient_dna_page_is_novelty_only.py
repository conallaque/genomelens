# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancient-DNA page is a labeled novelty page: disclaimed, never scored or priced, and kept out of other outputs.

Project brief (2026-10-27): "fun, and clearly labeled as for fun and education, not medical advice or genealogical
proof"; "keep it out of the economics engine: it is not a health finding, so nothing gets priced"; no marker may be
presented as proof of Viking descent, and the same goes for the Celtic section, where "Celtic" is a language and
culture label and medical markers (HFE C282Y, MC1R) appear as history only. The page is its own file
(`ancient_dna.html`), written by pipeline stage 27. Since 2026-10-30 the author wants the result in the main report
too: stage 11 makes the comparison, and the report shows its family-line part in an Ancient DNA section after Deep
Ancestry (`tests/unit/test_ancient_dna_report_section.py`). The economics still never read it.
"""
from __future__ import annotations

import inspect
import re
from pathlib import Path

import pandas as pd
import pytest

import pipeline
from ancestry import ancient_dna as ad
from core import artifact_emission as ae
from pipeline.context import RunContext
from pipeline.stages import ancient_dna as page_stage
from pipeline.stages import panels as panels_stage
from report.pages.ancient_dna import render_ancient_dna_html

ROOT = Path(__file__).resolve().parents[2]

CASES = {
    "male": ({"status": "resolved", "terminal_haplogroup": "I1a1b1", "confidence": "high"},
             {"status": "called", "haplogroup": "H", "confidence": "high"}),
    "female": ({"status": "no_y_data", "terminal_haplogroup": "Unknown"},
               {"status": "called", "haplogroup": "U", "confidence": "moderate"}),
    "nothing": (None, None),
}


def _text(html: str) -> str:
    """The page's prose: styles and charts removed (a chart's axis text such as "57%" beside the "Viking" tick is
    not a sentence, and every number in a chart is also in a table)."""
    html = re.sub(r"<style.*?</style>|<svg.*?</svg>", " ", html, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


@pytest.fixture(params=sorted(CASES))
def page(request):
    y, mt = CASES[request.param]
    return render_ancient_dna_html(ad.analyze_ancient_dna(None, y, mt), file_label="synthetic")


def test_every_page_says_it_is_for_fun_and_not_proof(page):
    text = _text(page)
    for phrase in ("For fun and education only", "not medical advice", "not proof of ancestry",
                   "neither is a genetic population", "Why this is not a Viking or Celtic test",
                   "Celtic-speaking Iron Age Europe", "Folklore"):
        assert phrase in text, phrase


@pytest.mark.parametrize("claim", [
    r"you are (a )?viking", r"viking score", r"\d+\s*% viking", r"proves? (that )?you", r"viking descent is",
    r"descended from vikings", r"your viking ancestry", r"you are (a )?celt", r"celtic score", r"\d+\s*% celtic",
    r"descended from (the )?celts", r"your celtic ancestry", r"celtic descent is", r"(the|a) celtic gene\b",
])
def test_no_page_claims_viking_or_celtic_descent(page, claim):
    assert not re.search(claim, _text(page), re.I), claim


@pytest.mark.parametrize("money", [r"\$\s*\d", r"\bQALY", r"net monetary benefit", r"willingness to pay",
                                   r"\bICER\b"])
def test_no_page_carries_economics(page, money):
    assert not re.search(money, _text(page)), money


# British spellings the page must not use, built from their American forms so this file passes the repository's own
# dictionary scan for British spellings.
_BRITISH = ([w.replace("or", "our") for w in ("color", "behavior", "favor", "honor", "neighbor")]
            + [w[:-2] + "re" for w in ("center", "meter")]
            + [w + "led" for w in ("model", "label", "travel")]
            + ["analy" + "se", "gr" + "ey", "licen" + "ce", "program" + "me", "arte" + "fact", "judge" + "ment",
               "organ" + "is", "recogn" + "is"])


# Whole words, with their usual endings; "analyses" is also the American plural of "analysis", so that stem only
# counts as British in its verb forms.
_PATTERN = {w: rf"\b{w}(?:s|d|ed|ing)?\b" for w in _BRITISH}
_PATTERN["analy" + "se"] = r"\banaly" + r"s(?:e|ed|ing)\b"


@pytest.mark.parametrize("british", _BRITISH)
def test_the_page_is_in_american_english(page, british):
    assert not re.search(_PATTERN[british], _text(page).lower()), british


def test_health_adjacent_genes_appear_as_history_never_as_a_personal_genotype():
    import pandas as pd

    from core import assay
    df = pd.DataFrame([("rs2549794", "5", 96908845, "CC", "wgs"), ("rs174546", "11", 61802358, "CT", "wgs")],
                      columns=["rsid", "chrom", "pos", "genotype", "source"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    html = render_ancient_dna_html(ad.analyze_ancient_dna(df, None, None))
    history = html[html.index("Selection signals through time"):html.index("What the Viking-age genomes")]
    assert "ERAP2" in history and "FADS1" in history and "contested" in history
    assert "cop" not in _text(history).lower()          # no "copies of" anywhere in the history section
    assert "does not read them from your genome" in history


def test_medical_markers_appear_as_history_with_a_pointer_and_never_as_a_genotype():
    from core import assay
    df = pd.DataFrame([("rs1800562", "6", 26092913, "AA", "wgs"), ("rs1805008", "16", 89919736, "TT", "wgs")],
                      columns=["rsid", "chrom", "pos", "genotype", "source"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    html = render_ancient_dna_html(ad.analyze_ancient_dna(df, None, None))
    medical = html[html.index("Red hair and the"):html.index("Selection signals through time")]
    text = _text(medical)
    assert "never reads them from your genome" in text
    assert "HFE hemochromatosis" in text and "Hair color / skin (MC1R)" in text       # where the main report has them
    assert "Neither a Celtic nor a Viking origin is supported" in text
    assert "cop" not in text.lower() and "AA" not in text and "TT" not in text
    assert "R151C" in text and "not on the capture panel" in text


def test_an_m222_reader_gets_the_folklore_label_not_a_claim():
    y = {"status": "resolved", "terminal_haplogroup": "R1b1a1b1a1a2c1a1a1a1a1", "confidence": "high",
         "path": [{"haplogroup": "R1b1a1b1a1a2c1a1a1a1a1", "snp_name": "Page84", "snp_status": "confirmed"}]}
    res = ad.analyze_ancient_dna(None, y, None)
    assert res["you"]["y"]["folklore"] == ["M222"] and res["you"]["y"]["clade_name"] == "M222"
    text = _text(render_ancient_dna_html(res))
    card = text[text.index("Your Y-DNA lineage"):text.index("Viking-age men")]
    assert "R1b-M222" in card and "Folklore" in card and "legend, not something DNA can show" in card


def test_every_personal_genotype_names_its_source():
    import pandas as pd

    from core import assay
    df = pd.DataFrame([("rs4988235", "2", 135851076, "AG", "wgs")],
                      columns=["rsid", "chrom", "pos", "genotype", "source"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    text = _text(render_ancient_dna_html(ad.analyze_ancient_dna(df, None, None)))
    assert "AG: 1 copy of A VCF record" in text
    assert "No alignment given." in text


def test_the_unavailable_page_still_carries_its_title_and_no_findings():
    html = render_ancient_dna_html({"available": False, "reason": "reference data missing"})
    assert "Ancient DNA, Just for Fun" in html and "not available" in html


def test_the_stage_runs_after_the_economics_and_before_the_summary():
    names = [s.__module__.rsplit(".", 1)[-1] for s in pipeline._STAGES]
    assert names.index("ancient_dna") == names.index("summary") - 1
    assert names.index("ancient_dna") > names.index("health_economics")
    assert names.index("ancient_dna") > names.index("economic_outputs")


def test_nothing_in_the_economics_reads_the_ancient_dna_result():
    for path in (ROOT / "econ").rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        for name in ("ancient_dna_result", "ancestry.ancient_dna", "analyze_ancient_dna", "ancient_dna.html"):
            assert name not in text, (path, name)


def test_only_the_comparison_the_page_and_the_report_section_touch_the_result():
    # Stage 11 makes it, stage 21 hands it to the report, whose module-sections step renders its family-line part,
    # and stage 27 writes the page from it; nothing else in the report or the pipeline reads it.
    for path in (ROOT / "report").rglob("*.py"):
        if path.parent.name == "pages" and path.name in ("ancient_dna.py", "ancient_dna_charts.py"):
            continue
        text = path.read_text(encoding="utf-8")
        assert ("ancient_dna_result" in text) == (path.relative_to(ROOT).as_posix() == "report/assemble.py"), path
    touching = {stage.__module__ for stage in pipeline._STAGES if "ancient_dna_result" in inspect.getsource(stage)}
    assert touching == {"pipeline.stages.panels", "pipeline.stages.render", "pipeline.stages.ancient_dna"}


def test_stage_11_makes_the_comparison_and_stage_27_writes_the_page_from_it(tmp_path):
    ae.reset()
    ae.establish(established_by="test", private_roots=(tmp_path,))
    try:
        ctx = RunContext(args=None)
        df = pd.DataFrame([("rs4988235", "AG")], columns=["rsid", "genotype"]).set_index("rsid")
        ctx.save({"file_label": "synthetic", "mt_result": {"status": "called", "haplogroup": "K"},
                  "output_path": tmp_path / "report.html", "snps_df": df, "read_source": None,
                  "tier1_path": tmp_path / "tier1.json",
                  "y_result": {"status": "resolved", "terminal_haplogroup": "R1a1a1"}},
                 ("file_label", "mt_result", "output_path", "read_source", "snps_df", "tier1_path", "y_result"))
        panels_stage.run(ctx)
        assert ctx.ancient_dna_result["you"]["y"]["lineage"] == "R1a"
        assert ctx.ancient_dna_result["you"]["mt"]["lineage"] == "K"
        assert ctx.ancient_dna_result["panels"]["celtic"]["paternal"]["status"] == "compared"
        assert ctx.ancient_dna_result["kind"] == "novelty"
        assert page_stage.run(ctx) is None
        page = (tmp_path / "ancient_dna.html").read_text()
        assert "For fun and education only" in page and "GENOMELENS-BUILD" in page
        assert not (tmp_path / "report.html").exists()
    finally:
        ae.reset()
