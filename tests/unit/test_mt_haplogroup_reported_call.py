# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The maternal lineage the report shows when an alignment is attached. 2026-11-12.

When a whole-genome read scan names a deeper subclade with no contamination at high depth (the tests use H1a1), every maternal-lineage surface of the
report then said "H": the mtDNA section's headline and badge, the deep-ancestry timeline, the ancestry cross-check card, the
story chapter and the ancient-DNA page. `combine_with_reads` kept the 20-position panel's call in `haplogroup` (which the
comparisons need) and attached the whole-genome call as `full_haplogroup`, which only one small line read. The fix states the call
to show once (`reported_haplogroup`), with the reason in plain words whenever it stays at the panel's coarser call.

Synthetic inputs only: three rCRS-allele rows that the panel calls H, and a mutserve/HaploGrep-style read scan."""
from __future__ import annotations

import re
from types import SimpleNamespace

import pandas as pd
import pytest

from ancestry import ancient_dna_reads as vr
from ancestry.ancient_dna import _mt_personal
from ancestry.deep import build_haplogroup_timeline
from ancestry.mt_haplogroup import analyze_mt_haplogroup, reported_mt_haplogroup
from ancestry.pca import haplogroup_geographic_prior
from ancestry.story import build_ai_story_prompt, build_template_story
from core.mito_reads import MIN_DEPTH_FOR_CALLS, MitoScan
from pipeline.stages import tier1
from report.pages.ancient_dna import _maternal_html
from report.pages.haplogroups import build_mtdna_html

PROV = {"mutserve": "v2.0.3", "haplogrep3": "v3.3.2", "haplocheck": "v1.3.3", "tree": "phylotree-rcrs@17.3"}


def _scan(**kw) -> MitoScan:
    base = {"haplogroup": "H1a1", "haplogroup_quality": 0.94, "contamination": "NO", "mean_depth": 12000.0,
            "provenance": PROV}
    return MitoScan("called", (), **{**base, **kw})


def _file_h():
    """The panel calls H from three rCRS-allele rows (the rCRS is itself an H mitochondrion)."""
    df = pd.DataFrame([("rs28358580", "MT", 12705, "C"), ("rs193302980", "MT", 14766, "C"), ("rs2854122", "MT", 7028, "C")],
                      columns=["rsid", "chrom", "pos", "genotype"])
    out = analyze_mt_haplogroup(df)
    assert out["haplogroup"] == "H" and out["status"] == "called"
    return out


FILE_NO_DATA = {"status": "no_data", "haplogroup": "Unknown", "confidence": "low",
                "message": "The maternal lineage was not callable from this input.", "mt_snp_count": 0}
READS_H = {"status": "called", "haplogroup": "H", "confidence": "moderate", "positions_read": 19, "n_markers_expected": 20,
           "n_markers_matched": 19, "n_markers_derived": 4, "mt_snp_count": 19, "assay_noun": "sequencing", "path": [],
           "message": "mtDNA haplogroup called as H (moderate confidence) from 4 derived / 19 matched markers."}
FILE_U = {"status": "called", "haplogroup": "U", "confidence": "high", "message": "mtDNA haplogroup called as U.", "path": []}


def _headline(html: str) -> str:
    return re.search(r'<div class="mtdna-call">([^<]*)</div>', html).group(1)


def _badge(html: str) -> str:
    return re.search(r'<span class="mtdna-badge [^"]*">([^<]*)</span>', html).group(1)


@pytest.fixture
def reads_call_h(monkeypatch):
    monkeypatch.setattr(vr, "mt_from_reads", lambda rs: dict(READS_H))


def test_the_reported_run_shows_the_whole_genome_call_on_every_surface():
    out = tier1._with_reads(_file_h(), SimpleNamespace(), _scan())
    assert out["haplogroup"] == "H"                               # the panel call the comparisons use is unchanged
    assert out["reported_haplogroup"] == "H1a1" and out["reported_from"] == "whole_genome"
    assert reported_mt_haplogroup(out) == "H1a1"
    html = build_mtdna_html(out)
    assert _headline(html) == "H1a1" and "H1a1" in _badge(html)
    assert "20-position marker panel" in html and "falls within H" in html and "match quality 94%" in html

    assert build_haplogroup_timeline(None, out)["mt"]["haplogroup"] == "H1a1"         # deep-ancestry timeline
    assert haplogroup_geographic_prior(None, out)["maternal"]["haplogroup"] == "H1a1"  # ancestry cross-check card
    story = build_template_story(None, out, None, None, None)
    assert any("Maternal Line (H1a1" in c["title"] for c in story["chapters"])
    assert "mtDNA (maternal line): H1a1" in build_ai_story_prompt(None, out, None, None, None)

    empty = {"distribution": [], "n_classified": 0, "n_individuals": 0, "status": "not_compared"}
    panels = {"viking": {"maternal": dict(empty)}, "celtic": {"maternal": dict(empty)}}
    you = _mt_personal(out, None)
    assert you["lineage"] == "H" and you["reported"] == "H1a1"            # compared at H, shown as H1a1
    page = _maternal_html({"you": {"mt": you}, "panels": panels})
    assert '<div class="vk-call">H1a1</div>' in page and "compared at H" in page


def test_a_file_that_cannot_call_and_reads_that_can_still_headline_the_whole_genome_call(reads_call_h):
    out = tier1._with_reads(dict(FILE_NO_DATA), SimpleNamespace(), _scan())
    assert out["source"] == "reads" and out["haplogroup"] == "H" and out["reported_haplogroup"] == "H1a1"
    assert _headline(build_mtdna_html(out)) == "H1a1"


def test_no_panel_call_at_all_is_not_shown_as_no_mtdna_data(monkeypatch):
    monkeypatch.setattr(vr, "mt_from_reads", lambda rs: None)
    out = tier1._with_reads(dict(FILE_NO_DATA), SimpleNamespace(), _scan())
    assert out["status"] == "no_data" and out["reported_haplogroup"] == "H1a1"
    html = build_mtdna_html(out)
    assert "No mtDNA Data" not in html and _headline(html) == "H1a1"
    assert "could not call" in out["reported_note"]


@pytest.mark.parametrize("scan, file_result, reason", [
    (_scan(contamination="YES"), None, "possible mix of two mitochondrial genomes"),
    (_scan(mean_depth=MIN_DEPTH_FOR_CALLS - 1), None, f"below the {MIN_DEPTH_FOR_CALLS}x"),
    (_scan(), FILE_U, "does not fall within U"),
    (MitoScan("not_assessed", reason="Java 17 is not installed"), None, "Java 17 is not installed"),
    (None, None, "could not start"),
])
def test_a_coarser_call_says_why_in_plain_words(scan, file_result, reason):
    file_result = dict(file_result) if file_result else _file_h()
    out = tier1._with_reads(file_result, SimpleNamespace(), scan)
    panel = file_result["haplogroup"]
    assert out["reported_haplogroup"] == panel and out["reported_from"] == "panel"
    assert reason in out["reported_note"]
    html = build_mtdna_html(out)
    assert _headline(html) == panel and reason in html
    assert build_haplogroup_timeline(None, out)["mt"]["haplogroup"] == panel


def test_a_run_without_an_alignment_is_unchanged():
    plain = _file_h()
    assert "reported_haplogroup" not in plain and reported_mt_haplogroup(plain) == "H"
    html = build_mtdna_html(plain)
    assert _headline(html) == "H" and "whole mitochondrial genome" not in html.lower().replace("full mitochondrial", "")
