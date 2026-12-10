# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pages that show a reproductive figure say it is a lower bound (route 09, lane B, B11, 2026-11-24).

A figure that charges every averting couple the price of IVF with embryo testing, the costliest route, is a LOWER BOUND on the net value, and a reader of the page cannot see that from the number. Three places carry it:
the canonical display object (`separate_arms._scenario_display`), the family page's basis prose (`report.pages.family._repro_basis_prose`) and the economic report's reproductive page. The statement carries no
dollar amount where a rendered dollar figure would have to trace to the payload; the economic report prints the price from the payload (`avert_cost`).

SYNTHETIC records and the engine's own constants.
"""
from __future__ import annotations

import re

import pytest

from econ.pathways.reproductive import ivf_pgt_cost as ivf
from econ.pathways.reproductive.reproductive_canonical import CANONICAL_RECORDS, scenarios
from pipeline.stages.separate_arms import _scenario_display
from report.pages.family import _repro_basis_prose


def _display(genes):
    sc = {g: scenarios(CANONICAL_RECORDS[g]) for g in genes}
    lows = [v["_range"]["low"] for v in sc.values()]
    highs = [v["_range"]["high"] for v in sc.values()]
    return _scenario_display(sc, min(lows), max(highs), CANONICAL_RECORDS)


@pytest.mark.parametrize("genes", [["CFTR"], ["SERPINA1"], ["CFTR", "HBB", "PAH", "SMN1", "SERPINA1"]])
def test_the_display_object_carries_the_statement_whenever_a_record_charges_the_cost_of_acting(genes):
    assert _display(genes)["acting_cost_note"] == ivf.DISPLAY_NOTE


def test_the_statement_has_no_dollar_sign_so_no_rendered_figure_has_to_trace_to_it():
    assert "$" not in ivf.DISPLAY_NOTE and "lower bound" in ivf.DISPLAY_NOTE and "costliest" in ivf.DISPLAY_NOTE


def test_the_family_page_prose_says_it_and_still_says_what_it_said_before():
    prose = _repro_basis_prose({"display": _display(["CFTR"])})
    assert ivf.DISPLAY_NOTE in prose
    assert "No single reference case is currently defensible" in prose and "A range is shown rather than a point estimate" in prose


def test_a_display_without_the_note_renders_exactly_as_before():
    d = _display(["CFTR"])
    d.pop("acting_cost_note")
    assert ivf.DISPLAY_NOTE not in _repro_basis_prose({"display": d})


def test_the_economic_report_says_it_and_prints_the_price_from_the_payload():
    from econ.report_payload import build_payload
    from report.econ_report import render_econ_report
    p = build_payload()
    txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", render_econ_report(p)))
    assert "This figure is a lower bound" in txt and "the costliest of the routes that avert one" in txt
    assert f"${p.reproductive['avert_cost']:,.0f} for one live birth" in txt, "the price shown is the payload's"
    assert p.reproductive["avert_cost_detail"]["tier"] == "derived_from_published" and p.reproductive["avert_cost_basis"] == ivf.BASIS
