# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-507: the trait-genetics notes say what the report computes.

Height was reported three ways: the biomarker profile's marker score with a predicted value in cm, the 4-variant tendency under
Trait predictions, and a note saying no number is given. The methodology note said no trait PGS scoring files are available while
PGS Catalog files are scored, and the cognition note sat beside a printed educational-attainment marker score. The figures stay (the
project rule: no gate withholds a calculated score); the notes now name them for what they are.
"""
from __future__ import annotations

import re

import pandas as pd

from report.pages.polygenic import build_polygenic_traits_html
from risk import phewas, traits
from risk import polygenic_traits as pt

FALSE_CLAIMS = (
    "can't give you a trustworthy number",
    "no trait PGS scoring files are available",
    "No polygenic percentiles are computed",
)


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def _section() -> str:
    r = pt.analyze_polygenic_traits(pd.DataFrame({"genotype": {"rs713598": "GG", "rs12913832": "AG"}}))
    return _text(build_polygenic_traits_html(r))


def test_the_section_makes_none_of_the_false_no_score_claims():
    text = _section()
    for claim in FALSE_CLAIMS:
        assert claim not in text, claim


def test_the_height_note_names_both_small_panel_figures_and_their_variant_counts():
    note = next(n for n in pt.analyze_polygenic_traits(pd.DataFrame({"genotype": {}}))["polygenic_notes"] if n["trait"] == "Height")
    words = note["why_no_number"] + " " + note["honest_statement"]
    n_profile = len(phewas.PHEWAS_TRAITS["Height"]["variants"])
    assert f"{n_profile}-variant marker score" in words and "cm" in words and "biomarker profile" in words
    assert f"{len(traits._HEIGHT_SNPS)}-variant height tendency" in words and "Trait predictions" in words


def test_the_cognition_and_personality_notes_name_the_marker_scores_printed_elsewhere():
    notes = {n["trait"]: n for n in pt.analyze_polygenic_traits(pd.DataFrame({"genotype": {}}))["polygenic_notes"]}
    cog = next(v for k, v in notes.items() if k.startswith("Cognitive"))
    per = next(v for k, v in notes.items() if k.startswith("Personality"))
    assert "educational-attainment marker score" in cog["why_no_number"] and "not a cognition score" in cog["why_no_number"]
    assert "risk-tolerance marker score" in per["honest_statement"]


def test_the_four_variant_height_tendency_points_to_the_other_height_figure():
    df = pd.DataFrame({"genotype": {rs: ea + ea for rs, ea in traits._HEIGHT_SNPS}})
    r = traits._trait_height_polygenic(df)
    assert "biomarker profile" in r["detail"] and "different" in r["detail"]
