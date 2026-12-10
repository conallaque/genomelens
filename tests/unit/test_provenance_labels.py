# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The four provenance labels (project, 2026-11-29): one vocabulary, in one place, rendered the same way everywhere.

The words are the project's, so they are pinned here: a change to them is a decision, not a refactor. The renderer is held to the display rules the
inventory of hidden values set: readable without hover (no `title`), never in a closed fold, the basis in small text beside the label.
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

from core import provenance_labels as pl
from report.components.provenance_label import label_html, label_text

ROOT = Path(__file__).resolve().parents[2]


def test_the_four_labels_are_the_owners_words():
    assert pl.PUBLISHED == "Published"
    assert pl.DERIVED_FROM_PUBLISHED == "Derived from published"
    assert pl.COMPUTED_NOT_PUBLISHED == pl.CALCULATED_FROM_PUBLISHED == "Calculated from published data"      # the project's rewording, 2026-11-29
    assert pl.ESTIMATED == "Estimated"
    assert pl.LABELS == (pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.COMPUTED_NOT_PUBLISHED, pl.ESTIMATED)


def test_every_label_has_a_meaning_and_a_machine_name_and_no_two_share_one():
    assert set(pl.MEANING) == set(pl.LABELS) == set(pl.SLUG)
    assert len(set(pl.SLUG.values())) == len(pl.LABELS)
    assert all(m.endswith(".") and len(m) > 20 for m in pl.MEANING.values())


def test_a_text_that_is_not_a_label_is_refused_not_passed_as_a_fifth():
    assert pl.is_label("Estimated") and not pl.is_label("estimated") and not pl.is_label("Model output")
    with pytest.raises(ValueError):
        pl.slug("Model output, not evidence-qualified")
    with pytest.raises(ValueError):
        label_html("Computed")
    with pytest.raises(ValueError):
        label_text("Hypothetical", "a basis")


def test_the_label_renders_with_its_basis_in_small_text_and_nothing_hidden():
    out = label_html(pl.COMPUTED_NOT_PUBLISHED, "model output on an assumed standard deviation")
    assert ">Calculated from published data</span>" in out
    assert '<small class="prov-basis"' in out and "model output on an assumed standard deviation</small>" in out
    assert 'data-prov="computed"' in out
    # readable without hover, and not behind a fold
    assert "title=" not in out and "<details" not in out and "<summary" not in out and "display:none" not in out
    # a color is never the only carrier of the meaning: the label is words, and no color is set here (the page's own contrast rules apply)
    assert "color" not in out


def test_a_label_without_a_basis_is_just_the_label_and_the_basis_is_escaped():
    assert "prov-basis" not in label_html(pl.PUBLISHED)
    out = label_html(pl.PUBLISHED, "Ference 2012 <b>J Am Coll Cardiol</b> & PMID 23083789")
    assert "<b>" not in out and "&lt;b&gt;" in out and "&amp; PMID 23083789" in out


def test_each_label_has_its_own_data_attribute():
    seen = {label_html(label).split('data-prov="')[1].split('"')[0] for label in pl.LABELS}
    assert seen == {"published", "derived", "computed", "estimated"}


def test_the_plain_text_form_is_the_label_then_the_basis():
    assert label_text(pl.ESTIMATED) == "Estimated"
    assert label_text(pl.ESTIMATED, "P(plus) 0.5, no frequency evidence") == "Estimated: P(plus) 0.5, no frequency evidence"


def test_the_vocabulary_module_imports_nothing_so_every_layer_may_use_it():
    tree = ast.parse((ROOT / "core" / "provenance_labels.py").read_text(encoding="utf-8"))
    imports = [n for n in ast.walk(tree) if isinstance(n, ast.Import | ast.ImportFrom)]
    assert [getattr(n, "module", None) for n in imports] == ["__future__"]
