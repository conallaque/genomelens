# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): the choices every dollar figure rests on are stated together, in one box.

The perspective, the time horizon, the discount rate and the value of a QALY were stated in a methods list, in the uncertainty notes and in
the dossier's reporting-standards table, so a reader had to assemble the frame the numbers sit in. The box at the head of the canonical
economics states them with the price year, read from the SAME facts as the reporting-standards table, so the two cannot disagree. Each test
fails on the code before (E5): no such box existed. Synthetic inputs only (the economics reference scenario)."""
from __future__ import annotations

import inspect
import re

import pytest

from report.pages.economics.frame import build_analysis_frame_html, frame_rows


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import build
    return build()


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).strip()


def test_the_box_states_the_five_choices_with_the_numbers_of_the_payload(built):
    text = _text(build_analysis_frame_html(built["payload"]))
    assert "How this analysis is framed" in text
    assert "Perspective Healthcare sector" in text
    assert "Time horizon 10 years (the pooled reference case)" in text
    assert "Discount rate 3% a year" in text
    assert "Value of a QALY (willingness to pay) $118,891 per QALY" in text
    assert "Price year and index BLS CPI-U medical care to 2026" in text


def test_every_cell_is_the_reporting_standards_tables_own_statement_not_a_second_derivation(built):
    from report.economic_cheers import alignment
    payload = built["payload"]
    own = {r["element"]: r["genomelens"] for r in alignment(payload)}
    rows = dict(frame_rows(payload))
    assert rows["Perspective"] == own["Perspective"] and rows["Time horizon"] == own["Time horizon"]
    assert rows["Discount rate"] == own["Discount rate"] and rows["Value of a QALY (willingness to pay)"] == own["Threshold"]
    assert rows["Price year and index"] == own["Inflation index"]


def test_a_choice_the_payload_does_not_state_reads_not_stated_never_a_default():
    from report.payload import EconomicsReportPayload
    text = _text(build_analysis_frame_html(EconomicsReportPayload()))
    assert "Discount rate Not stated in this payload" in text and "Time horizon Not stated in this payload" in text
    assert "3%" not in text and "10 years" not in text


def test_no_payload_no_box():
    assert build_analysis_frame_html(None) == ""


def test_the_box_has_one_id_and_every_figure_in_it_is_an_allowed_price(built):
    from tools.audit.econ_parity import figures, price_allowlist
    html = build_analysis_frame_html(built["payload"])
    assert html.count('id="analysis-frame"') == 1
    allow = price_allowlist(built)
    got = figures(html)
    assert got, "the box prints the value of a QALY"
    for f in got:
        assert float(round(abs(f["value"]))) in allow, f


def test_stage_23_puts_the_box_in_front_of_the_canonical_economics():
    from pipeline.stages import consistency
    src = inspect.getsource(consistency)
    assert "build_analysis_frame_html" in src
    assert src.index("_canon_sec = _frame(econ_payload) + _canon_sec") < src.index("CANONICAL_ECON_SLOT, _canon_sec")
