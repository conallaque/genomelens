# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 presentation, chunk 2 (2026-12-03): raw keys and internal paths in the printed report (E-12 / P-16 / H-29 / N-04), none in AI text or a recommendation string.

Found by scanning the visible text of a rendered report for snake_case keys and repository paths. A reader of the report has no repository: `plausible_future` is "expected, with the chance of exposure", a file path under `data/` or `risk/` points
nowhere, and an identifier such as `pgx_pathways.SECONDARY_DECISIONS` is the code's, not the reader's. What a file saved beside the report is called (gene_detection.json, variant_watch.json, economic_analysis.html) stays: those exist for the reader.
"""
from __future__ import annotations

from econ.pathways.pgx import pgx_value_qualification as pvq
from report import model_grade_line
from report.pages.economics import tables
from risk import hard_gene_readings

PATH_MARKERS = ("data/pediatric_registry", "risk/carrier_clinical.py", "pgx_pathways.SECONDARY_DECISIONS")


def test_the_model_grade_intro_names_no_repository_file():
    assert not any(m in model_grade_line.INTRO for m in PATH_MARKERS)
    assert "sign-off is recorded" in model_grade_line.INTRO and "None of these models has been validated" in model_grade_line.INTRO


def test_the_gba_model_pointer_names_no_source_file():
    ptr = hard_gene_readings.MODEL_POINTERS["GBA"]
    assert "risk/carrier_clinical.py" not in ptr and "has nothing to enter it in" in ptr


def test_the_pgx_qualification_text_names_no_code_identifier():
    import inspect
    assert "pgx_pathways.SECONDARY_DECISIONS" not in inspect.getsource(pvq)


def test_the_finding_routing_table_prints_the_exposure_basis_in_words():
    html = tables.build_finding_routing_html()
    assert html, "the routing table renders"
    assert "plausible_future" not in html and "hypothetical<" not in html
    assert "Expected, with the chance of exposure" in html
