# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HV-12, HV-57, HV-58: values that were only in a tooltip are printed as visible text (the project's rule of 2026-11-29: every calculated value
is visible; a tooltip is unreachable by touch, by keyboard and in print)."""
from __future__ import annotations

from core import evidence_hierarchy as eh


def test_the_lower_grades_print_their_basis_and_the_top_two_keep_it_in_the_tooltip():
    for rung in eh.RUNGS:
        html = eh.badge_html(eh.Grade(rung, "src", "the basis of this grade"))
        shown = '<small class="evi-basis"' in html
        assert shown == (rung.key in eh.VISIBLE_BASIS), rung.key
        assert 'title="' in html
    assert {"observational", "preliminary", "insufficient"} == eh.VISIBLE_BASIS
    assert '<small class="evi-basis"' not in eh.badge_html(eh.Grade(eh.INSUFFICIENT, "s", "b"), show_basis=False)


def test_a_refused_rows_reason_is_whole():
    reason = "x" * 400
    g = eh.grade_variant({"unresolved": True, "unresolved_reason": reason, "gene": "G"})
    assert g.basis == reason and reason in eh.badge_html(g).split("</span>", 1)[1]


def test_the_economics_qualification_reason_is_printed():
    from report.pages.economics.tables import _qualification_cell
    html = _qualification_cell({"result_qualification": "evidence_qualified", "result_qualification_reason": "r" * 300}, "high")
    assert f'<div class="econ-sub econ-why">why: {"r" * 300}</div>' in html


def test_the_drug_gene_grid_prints_each_cells_guideline_text():
    import inspect

    from report.pages import pgx
    src = inspect.getsource(pgx)
    assert '<ul class="ag-notes">' in src and "Hover a cell for the guideline text" not in src
