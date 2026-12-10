# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancient-DNA page never skips a heading level (E-326, axe 4.10.3 on the comprehensive render, 2026-11-26).

The "Red hair" and "Selection signals through time" sections put each marker's chart under an h4 directly beneath the section's h2, so a screen reader's heading list jumped from level 2 to level 4. The charts' heading
is now a parameter of `report.pages.ancient_dna_charts.trajectories` (`h4` under a section's own h3, `h3` directly under its h2). SYNTHETIC genotypes only.
"""
from __future__ import annotations

import re
from itertools import pairwise

import pandas as pd

from ancestry import ancient_dna as ad
from core import assay
from report.pages import ancient_dna_charts as ch
from report.pages.ancient_dna import render_ancient_dna_html

#: a whole-genome frame that holds a medical marker (MC1R R160W) and a selection-signal marker (FADS1), so both sections that held the skipped level are on the page
FRAME = pd.DataFrame([("rs1805007", "16", 89919709, "CT", "wgs"), ("rs174546", "11", 61802358, "CT", "wgs"), ("rs2549794", "5", 96908845, "CC", "wgs")],
                     columns=["rsid", "chrom", "pos", "genotype", "source"]).set_index("rsid")


def _headings(html: str) -> list[tuple[int, str]]:
    body = re.sub(r"<style.*?</style>|<svg.*?</svg>", " ", html, flags=re.S)
    return [(int(m.group(1)), re.sub(r"<[^>]+>", "", m.group(2)).strip()) for m in re.finditer(r"<h([1-6])[^>]*>(.*?)</h\1>", body, flags=re.S)]


def _page() -> str:
    df = FRAME.copy()
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    return render_ancient_dna_html(ad.analyze_ancient_dna(df, None, None))


def test_no_heading_is_more_than_one_level_below_the_one_before_it_and_the_page_starts_at_h1():
    hs = _headings(_page())
    assert hs and hs[0][0] == 1
    skips = [(a[1], b[1]) for a, b in pairwise(hs) if b[0] > a[0] + 1]
    assert skips == [], skips


def test_the_markers_of_the_two_sections_that_follow_an_h2_directly_are_h3_and_the_traits_section_keeps_its_h4():
    page = _page()
    hs = dict((t, lvl) for lvl, t in _headings(page))
    assert hs["Red hair (MC1R R160W)"] == 3 and hs["Fatty-acid metabolism (FADS1)"] == 3
    assert hs["Lactase persistence (digesting milk as an adult)"] == 4, "the traits section has an h3 of its own above its charts"


def test_the_headings_of_a_set_of_charts_are_the_level_the_caller_names():
    marker = {"trait": "A trait", "gene": "G", "rsid": "rs1", "effect_allele": "A", "timeline": {}}
    assert "<h4>" not in ch.trajectories([marker]) and "<h3>" not in ch.trajectories([marker, marker], h="h3"), "a marker with no timeline has no chart, so no heading"
