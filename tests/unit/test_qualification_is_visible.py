# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§19: the semantic distinction must reach a reader, not just the JSON.

`DISPLAY_LABEL` plus `display_label()` is necessary and not sufficient. A
dict of distinct phrases proves the phrases differ; it proves nothing about
whether anyone sees one. These tests render real economics HTML and assert
the phrase is in it.

The cell this replaces rendered `confidence` alone — a bespoke
"high"/"moderate" string. The live call-graph audit found a row shipping
`confidence: "high"` beside `provenance_tier: "unresolved"` and the words
"carries no citation", with nothing combining them. The reader saw "high".
"""
from __future__ import annotations

import pytest

from econ import health_economics as he
from econ.economic_result import DISPLAY_LABEL
from econ.result_qualification import ResultQualification as R
from report.renderers import _qualification_cell, build_economics_html

PM = {"phenotype": "Poor Metabolizer"}


@pytest.fixture(scope="module")
def html():
    r = he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)
    out = build_economics_html(r)
    assert out and len(out) > 1000, "the fixture must render something"
    return out


def test_the_qualification_phrase_reaches_the_rendered_report(html) -> None:
    assert "UNRESOLVED" in html


def test_the_binding_reason_reaches_the_reader(html) -> None:
    """Not only the status. "UNRESOLVED" without "which dimension" gives a
    reader nothing to act on."""
    assert "comparator" in html


def test_the_roi_confidence_signal_is_kept_but_subordinate(html) -> None:
    """The two say different things and conflating them was the defect, so
    `confidence` is demoted rather than deleted."""
    assert "ROI confidence" in html


def test_a_styling_class_exists_for_every_qualification() -> None:
    """A distinction rendered in identical gray is not a disclosure."""
    from report import renderers
    import inspect
    css = renderers.source_text()
    for q in R:
        assert f".econ-qual-{q.value}" in css, q.value


@pytest.mark.parametrize("status", [q.value for q in R])
def test_each_status_renders_its_own_phrase(status) -> None:
    cell = _qualification_cell({"result_qualification": status,
                                "result_qualification_reason": "because"},
                               "high")
    assert DISPLAY_LABEL[R(status)] in cell
    assert f"econ-qual-{status}" in cell


def test_an_unqualified_row_renders_as_unqualified_not_confident() -> None:
    """The failure this guards: a row with no result-level qualification
    must not inherit the old confident-looking badge."""
    cell = _qualification_cell({"confidence": "high"}, "high")
    assert "UNQUALIFIED" in cell
    assert DISPLAY_LABEL[R.EVIDENCE_QUALIFIED] not in cell


def test_an_unknown_status_string_does_not_render_as_qualified() -> None:
    cell = _qualification_cell({"result_qualification": "made_up"}, "high")
    assert "UNQUALIFIED" in cell
    assert DISPLAY_LABEL[R.EVIDENCE_QUALIFIED] not in cell


def test_the_renderer_does_not_infer_status_from_the_confidence_field() -> None:
    """Passing confidence="high" must not produce an evidence-qualified
    badge. The renderer looks the phrase up from the derived status."""
    cell = _qualification_cell({"result_qualification": "unresolved",
                                "result_qualification_reason": "x"}, "high")
    assert DISPLAY_LABEL[R.UNRESOLVED] in cell
    assert DISPLAY_LABEL[R.EVIDENCE_QUALIFIED] not in cell
