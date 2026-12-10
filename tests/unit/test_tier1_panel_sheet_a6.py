# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A6 (2026-11-23; route 07): the Tier 1 panel program sheet, from Guzauskas 2023's printed figures.

The source: Guzauskas GF et al., Ann Intern Med 2023;176(5):585-595, PMID 37155986, read in the NIH author manuscript
PMC11791829. Its printed USD 413 at age 30 is the assay price at which the ICER reaches USD 100,000 per QALY. The sheet
recomputes it with `max_justifiable_test_price` from three other printed totals, never from USD 413 itself:

    k      = (C500 - C100) / (500 - 100) = (57.8 - 19.6) million / 400 = USD 95,500 per assay dollar per 100,000
    other  = C250 - 250 x k               = 33.9 million - 23.875 million = 10.025 million     (Table 3, base case)
    net(0) = 495 x 100,000 - other        = 39.475 million
    price  = net(0) / k                   = 413.35

Each total is printed rounded (costs to USD 0.1 million, QALYs to whole QALYs), so a recomputation from them can land
anywhere in USD 411.88 to 414.83; 413 is inside. If every one of the 100,000 paid the full price (each assay dollar
adding USD 100,000), the break-even would be 406.00 (405.00 to 407.00), outside it: that reading fails, and a test pins
that it does. The article does not say why k is less than the cohort; the break-even does not depend on the reason. The
USD 250 follow-up is per identified proband (Methods, "Cost and Quality-of-Life Parameters"), so it is in the cost other
than the assay. No genome is read.
"""
from __future__ import annotations

import csv
import dataclasses
import io
import math
from html.parser import HTMLParser

import pytest

from econ.lifecourse import population as pop
from econ.parameters import params as ep
from econ.program import tier1_panel as tp
from econ.totals import modeled_total as mt
from report.program_sheet import render_program_sheet

BREAK_EVEN_LABEL = "MODEL-DERIVED BREAK-EVEN VALUE, NOT PRODUCT PRICING ADVICE"


def _fig(key, figs=None):
    return next(f for f in (figs or tp.figures()) if f.key == key)


class _Cells(HTMLParser):
    """The page's figure cells: {(key, column): text}."""
    def __init__(self):
        super().__init__()
        self.cells, self._at, self._buf = {}, None, []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "td" and "data-key" in a:
            self._at, self._buf = (a["data-key"], a["data-col"]), []

    def handle_endtag(self, tag):
        if tag == "td" and self._at:
            self.cells[self._at] = "".join(self._buf)
            self._at = None

    def handle_data(self, data):
        if self._at:
            self._buf.append(data)


# ── the printed USD 413, recomputed ─────────────────────────────────────────────────────────────────────────────────
def test_the_break_even_reproduces_the_printed_413_within_its_rounding():
    t = tp.terms()
    assert t.per_assay_dollar == pytest.approx(95_500) and t.other_cost == pytest.approx(10_025_000)
    be = tp.break_even(t)
    assert be["break_even_test_price"] == pytest.approx(413.3508, abs=1e-3)
    lo, hi = tp.rounding_range()
    assert lo == pytest.approx(411.88, abs=0.01) and hi == pytest.approx(414.83, abs=0.01)
    assert lo <= _fig("threshold.30").value <= hi
    assert _fig("recomputed.reproduces").text.startswith("reproduced")


def test_the_printed_413_is_not_an_input():
    """Move the printed 413 and nothing the recomputation gives moves with it."""
    printed = tp._printed()
    moved = tuple(dataclasses.replace(f, value=999.0) if f.key == "threshold.30" else f for f in printed)
    assert tp.terms(moved) == tp.terms(printed)
    assert tp.rounding_range(moved) == tp.rounding_range(printed)
    assert _fig("recomputed.reproduces", tp._derived(moved)).text.startswith("not reproduced")


def test_charging_every_one_of_the_100000_does_not_reproduce_it():
    every = tp.terms(charge_everyone=True)
    assert every.per_assay_dollar == every.cohort == 100_000
    assert tp.break_even(every)["break_even_test_price"] == pytest.approx(406.0)
    lo, hi = tp.rounding_range(charge_everyone=True)
    assert (lo, hi) == pytest.approx((405.0, 407.0))
    assert not lo <= 413 <= hi
    assert "Does not reproduce the printed USD 413" in _fig("recomputed.everyone_charged").note


def test_the_break_even_is_the_population_modules_own(monkeypatch):
    calls = []
    real = pop.max_justifiable_test_price
    monkeypatch.setattr(pop, "max_justifiable_test_price", lambda inp: calls.append(inp) or real(inp))
    be = tp.break_even(tp.terms())
    assert calls and be["label"] == BREAK_EVEN_LABEL
    assert BREAK_EVEN_LABEL in _fig("recomputed.break_even").note


@pytest.mark.parametrize("share", [0.0005, 0.015, 0.2, 1.0])
def test_the_unprinted_split_into_carriers_cannot_move_the_break_even(share):
    t = tp.terms()
    got = pop.max_justifiable_test_price(tp.program_inputs(t, 0.0, carrier_share=share))["break_even_test_price"]
    assert got == pytest.approx(tp.break_even(t)["break_even_test_price"], rel=1e-12)


def test_the_follow_up_is_per_identified_proband_and_not_in_the_test_price():
    f = _fig("in.followup")
    assert f.value == 250.0 and "per identified proband" in f.label
    assert f.text == "For identified probands, we assumed an additional cost of $250"
    assert tp.program_inputs(tp.terms(), 250.0).followup_cost_per_actionable == 0.0
    assert "For identified probands, we assumed an additional cost of $250" in render_program_sheet()


# ── ages, thresholds and prices ─────────────────────────────────────────────────────────────────────────────────────
def test_the_ages_are_the_five_printed_and_the_engines_one_copy():
    figs = tp.figures()
    ages = {int(f.key.split(".")[1]) for f in figs if f.key.startswith("age.") and f.key.endswith(".icer")}
    assert ages == {20, 30, 40, 50, 60}
    for a in ages:
        assert _fig(f"age.{a}.icer", figs).value == mt.HEREDITARY_PANEL_ICER[a]
    assert _fig("age.limit", figs).value == mt.HEREDITARY_PANEL_MAX_AGE_AT_100K == 43
    assert tp.LABEL is mt.HEREDITARY_PANEL_LABEL
    assert not [f.key for f in figs if "Figure 2" in f.where], "nothing is read off the source's Figure 2"


def test_the_40_and_50_threshold_prices_are_shown_as_printed_and_not_recomputed():
    for a, v in ((40, 290.0), (50, 166.0)):
        f = _fig(f"threshold.{a}")
        assert f.value == v and f.basis == tp.PRINTED and "not recomputed" in f.note
        with pytest.raises(ValueError, match="age 30 alone"):
            tp.at_test_price(250.0, age=a)


def test_the_price_line_meets_the_printed_icers():
    for price, printed in ((100.0, 39_700.0), (250.0, 68_600.0), (500.0, 116_800.0)):
        r = tp.at_test_price(price)
        assert abs(r["icer"] - printed) / printed < 0.005, (price, r["icer"])
        assert r["basis"].startswith("between")
    assert tp.at_test_price(tp.break_even(tp.terms())["break_even_test_price"])["icer"] == pytest.approx(100_000, abs=0.01)
    assert tp.at_test_price(600.0)["basis"].startswith("beyond")
    for bad in (-1.0, math.nan, math.inf):
        with pytest.raises(ValueError):
            tp.at_test_price(bad)


def test_a_requested_test_price_adds_its_rows():
    keys = {f.key for f in tp.figures(test_prices=(300.0,))}
    assert {"price.300.icer", "price.300.net"} <= keys
    assert "price.300.icer" not in {f.key for f in tp.figures()}


# ── restatement ─────────────────────────────────────────────────────────────────────────────────────────────────────
def test_dollars_are_restated_by_the_index_alone():
    f = mt.price_factor(2020)
    assert tp.factor() == f and f > 1
    py = ep.price_year()
    for r in tp.rows():
        if r["unit"] in tp.MONEY_UNITS and r["value"] != "":
            assert r[f"value_{py}"] == round(r["value"] * f, 2), r["key"]
        else:
            assert r[f"value_{py}"] == "" and r[f"shown_{py}"] == "", r["key"]
    assert _fig("frame.threshold").value * f == pytest.approx(114_202.84, abs=0.01)
    # a restatement scales the ICER and the threshold alike, so every verdict stays the source's
    thr = _fig("frame.threshold").value
    for a in (20, 30, 40, 50, 60):
        below = _fig(f"age.{a}.icer").value <= thr
        assert below == (a <= 40)
        assert _fig(f"age.{a}.verdict").text.startswith("below" if below else "above")


# ── one table, two renderings ───────────────────────────────────────────────────────────────────────────────────────
def test_the_page_and_the_csv_come_from_one_table():
    py = ep.price_year()
    data = list(csv.DictReader(io.StringIO(tp.csv_text())))
    assert [r["key"] for r in data] == [f.key for f in tp.figures()]
    parser = _Cells()
    parser.feed(render_program_sheet())
    cells = parser.cells
    on_page = {r["key"] for r in data if r["on_page"] == "yes"}
    assert {k for k, _ in cells} == on_page
    for r in data:
        if r["on_page"] != "yes":
            continue
        assert cells[(r["key"], "shown")] == r["shown"], r["key"]
        # a wording figure has one cell across the value columns; its range and restated value are empty
        assert cells.get((r["key"], "range"), "") == r["range_shown"], r["key"]
        assert cells.get((r["key"], "restated"), "") == r[f"shown_{py}"] + r[f"range_{py}"], r["key"]
    assert "recomputed.per_carrier" not in on_page


def test_every_figure_says_where_it_comes_from():
    for f in tp.figures():
        assert f.where.strip(), f.key
        if f.basis == tp.PRINTED:
            assert f.where.split(",")[0].split(" ")[0] in ("Table", "Results", "Methods", "Abstract"), f.key
        else:
            assert f.arithmetic.strip(), f.key


def test_the_page_carries_the_owners_label_the_break_even_label_and_source_amounts_in_usd():
    page = render_program_sheet()
    assert mt.HEREDITARY_PANEL_LABEL in page and BREAK_EVEN_LABEL in page
    assert "USD 68,600 per QALY" in page and "$68,600" not in page
    assert "PMID 37155986" in page and "PMC11791829" in page
    note = _fig("in.adherence").note
    assert "not the USD 250 follow-up cost" in note


def test_the_page_and_the_csv_pass_the_partner_disclosure_scan():
    from tools.audit import partner_disclosure_scan as pds
    for artifact in (render_program_sheet(test_prices=(300.0,)), tp.csv_text(test_prices=(300.0,))):
        assert pds.scan(artifact) == [], [str(x) for x in pds.scan(artifact)]


# ── the writer ──────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_writer_writes_the_page_and_the_csv(tmp_path, capsys):
    from tools.release import build_tier1_panel_sheet as w
    assert w.main(["--out", str(tmp_path / "sheet"), "--test-price", "300"]) == 0
    page = (tmp_path / "sheet" / w.HTML_NAME).read_text(encoding="utf-8")
    table = (tmp_path / "sheet" / w.CSV_NAME).read_text(encoding="utf-8")
    assert "price.300.icer" in page and "price.300.icer" in table
    with pytest.raises(SystemExit):
        w.main(["--out", str(tmp_path / "refused"), "--test-price", "-5"])
    assert not (tmp_path / "refused").exists()
