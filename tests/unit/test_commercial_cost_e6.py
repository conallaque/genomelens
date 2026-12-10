# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): the retail price comparison has a section of its own, and the two prices of "the test" are explained.

The report printed a green "Market-price equivalent" tile ("$1,600 of testing for $599") among its economic results and repeated the
comparison in a box of the value-of-information section, so a price sat beside values; and the analysis charged $100 (a genotyping array)
while the comparison used $599 (a genome), with nothing to say why. The section "Commercial cost" now holds the comparison alone, says which
test the analysis charges, and says what kind of number each price is; the tile and the box are gone. Each test fails on the code before
(0f5603ad, E5). Synthetic payloads only."""
from __future__ import annotations

import inspect
import re

from econ.voi.value_of_information import _price_panel
from report import assemble
from report.pages.commercial_cost import build_commercial_cost_html

PRICE = _price_panel()                   # E-927: the sourced 2026 market price of each test or analysis, from the registry
ITEMS = PRICE["items"]


def _voi(input_type="chip", test_cost=100.0, sunk=True) -> dict:
    return {"available": True, "input_type": input_type, "test_cost": test_cost, "price": PRICE,
            "modeled_total": {"sequencing_sunk": sunk}}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).strip()


def test_the_section_lists_every_category_the_three_totals_and_the_one_genome_run():
    html = build_commercial_cost_html(_voi())
    text = _text(html)
    assert len(ITEMS) == 26
    for i in ITEMS:
        assert f"{i['name']}" in text and f"${i['price']:,.0f}" in text
    assert "Sum of every category's typical price $9,437 $6,985 to $18,650" in text
    assert "The same with overlapping categories removed $7,075 $5,161 to $14,908" in text
    assert "One whole-genome run in their place" in text and "$599" in text
    assert 'id="commercial-cost"' in html


def test_a_chip_file_is_charged_the_array_price_and_the_section_says_why_it_is_not_the_genome_price():
    text = _text(build_commercial_cost_html(_voi("chip", 100.0)))
    assert "a consumer genotyping array at $100" in text
    assert "It is not the $599 of the genome in the comparison below" in text and "did not come from a genome" in text


def test_a_genome_file_is_charged_the_genome_price_the_comparison_uses():
    text = _text(build_commercial_cost_html(_voi("wgs", 599.0)))
    assert "a whole-genome sequence at $599" in text and "the same genome price the comparison below uses" in text
    assert "It is not the" not in text


def test_a_sunk_test_is_said_not_to_be_charged_in_the_modeled_total():
    assert "does not charge the test at all" in _text(build_commercial_cost_html(_voi(sunk=True)))
    assert "does not charge the test at all" not in _text(build_commercial_cost_html(_voi(sunk=False)))


def test_the_section_says_a_price_is_not_a_value_and_what_kind_of_price_each_figure_is():
    text = _text(build_commercial_cost_html(_voi()))
    assert "A price is not a value" in text and "nothing in it is added to any value" in text
    assert "US self-pay or cash list prices" in text and "typical price is the median" in text
    assert "(list price, 2026)" in text                                  # the registry's year, on both test prices
    assert "assumed list prices" not in text and "no source for them" not in text


def test_nothing_is_built_without_a_result_or_a_price_comparison():
    assert build_commercial_cost_html(None) == "" and build_commercial_cost_html({}) == ""
    assert build_commercial_cost_html({"available": False, "price": PRICE}) == ""
    assert build_commercial_cost_html({"available": True, "price": {}}) == ""


def test_the_hero_banner_has_no_retail_tile_any_more():
    ctx = assemble.ReportContext({})
    ctx.save({"voi_result": _voi(), "economics_result": None, "personal_econ": None, "reproductive_econ": None,
              "substitution_econ": None},
             ("voi_result", "economics_result", "personal_econ", "reproductive_econ", "substitution_econ"))
    assemble._step_hero_banner(ctx)
    hero = _text(ctx._hero_html)
    assert "Market-price equivalent" not in hero and "$1,600" not in hero and "of testing for" not in hero


def _call(fn, **given):
    return fn(**{**{name: "" for name, p in inspect.signature(fn).parameters.items() if p.default is inspect.Parameter.empty
                    or isinstance(p.default, str)}, **given})


def test_the_section_is_the_last_of_the_economics_part_and_the_contents_link_it():
    out = _call(assemble._report_sections, voi_html="<VOI/>", commercial_cost_html="<CC/>", apoe_html="<APOE/>")
    assert out.index('id="part-economics"') < out.index("<VOI/>") < out.index("<CC/>") < out.index('id="part-health"')
    page = _call(assemble._table_of_contents, voi_html="<x/>", commercial_cost=True)
    economics = page[page.index("2 · Economics"):page.index("3 · Health and medicines")]
    assert "href='#commercial-cost'" in economics and "Commercial cost" in economics
    assert assemble._SECTION_LINKS["commercial_cost"] == ("#commercial-cost", "Commercial cost")


def test_the_economics_page_lifts_the_section_when_the_report_has_it():
    import pipeline.common as common
    src = inspect.getsource(common)
    assert '_section(report_html, "commercial-cost")' in src and 'id="econ-commercial"' in src




def test_a_weak_figure_says_so_in_its_own_row_and_only_the_estimate_carries_the_badge():
    """E-35 and E-927: the HLA price is an estimate and carries the Estimated label in its own cell; the other weak figures say what is weak in small type under the name."""
    html = build_commercial_cost_html(_voi())
    row = lambda name: html[html.index(name):html.index("</tr>", html.index(name))]   # noqa: E731
    assert 'data-prov="estimated"' in row("HLA drug-hypersensitivity typing")
    assert html.count('data-prov="estimated"') == 1
    assert "Assistance price" in row("Cardiovascular genetic panel")
    assert "2023 price" in row("Newborn and pediatric genomic screen") and "2023 price" in row("Keratoconus genetic risk test")
    assert "Serology kit, not genotyping" in row("Blood group (ABO and RhD)")
    assert "Some sources are review sites" in row("Polygenic risk score report") and "One source" in row("Polygenic risk score report")
