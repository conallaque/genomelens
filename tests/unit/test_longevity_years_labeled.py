# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-512: the longevity "+N years vs European mean" is labeled Estimated with its basis, says its ancestry scope, and the computed
note that the telomere score is a subset of the longevity composite is printed.

The figure is z x 2.5, a rough mapping with no printed source for this panel; it stays (the project's rule) and is labeled as the
assumption it is, citing the study it leans on (Timmers 2019, PMID 30642433).
"""
from __future__ import annotations

import html as _html
import re

import pandas as pd

from core import provenance_labels as pl
from report.pages.polygenic import build_genetic_age_html
from wellness import genetic_age as ga


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _result() -> dict:
    g = {v[0]: v[1] + v[1] for v in ga.LONGEVITY_VARIANTS}
    return ga.analyze_genetic_age(pd.DataFrame({"genotype": g}))


def test_the_years_figure_carries_its_label_basis_and_scope():
    r = _result()
    assert r["available"] and r["longevity_years_basis"]
    assert "2.5 years per standard deviation" in r["longevity_years_basis"] and "PMID 30642433" in r["longevity_years_basis"]
    assert "European" in r["longevity_years_scope"]
    t = _text(build_genetic_age_html(r))
    assert "years vs European mean" in t and pl.ESTIMATED in t and "PMID 30642433" in t and r["longevity_years_scope"] in t


def test_the_component_note_is_printed():
    r = _result()
    assert r["component_note"] in _text(build_genetic_age_html(r))
