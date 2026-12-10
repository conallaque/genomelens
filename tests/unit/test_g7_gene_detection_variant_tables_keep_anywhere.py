# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 (H-13): the gene-detection variant tables carry `gd-vars`, so the print rule that keeps words whole in prose tables (the condition summary, the "not read" table) leaves their long HGVS strings on `anywhere` (2026-12-03). Measured on a public genome's PDF: split header fragments ("Inheritanc / e", "moderat / e") 15 to 0."""
from __future__ import annotations

from report.gene_detection_html import build_gene_detection_html


def test_the_variant_tables_are_marked_and_the_prose_tables_are_not():
    import inspect

    import report.gene_detection_html as g
    src = inspect.getsource(g)
    assert src.count('class="gd-table gd-vars"') == 2
    assert 'class="gd-table" style' in inspect.getsource(__import__("report.urologic_detection_html", fromlist=["x"])), "the urologic summary and not-read tables stay plain gd-table: prose"


def test_an_unavailable_section_still_renders():
    assert "Not run" in build_gene_detection_html({"available": False, "reason": "x"})
