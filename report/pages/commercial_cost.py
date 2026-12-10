# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The commercial-cost section: what this testing costs to BUY, kept apart from what it is worth (external review, 2026-11-24, P2).

Layer: L3 presentation. The report showed a green "Market-price equivalent" tile ("$1,600 of testing for $599") among its economic results,
and the value-of-information section carried the same comparison in a box, so a price sat beside values and two prices for "the test"
appeared on one page: $100 in the analysis, $599 in the comparison. This section holds the retail comparison alone, says which test the
analysis charges and why that is not the genome price, and states what kind of number each price is. Nothing here is added to any value.

Every figure comes from a record the run holds: the value-of-information payload's `price` (since E-927, the sourced 2026 market price of each test or analysis bought separately from `econ/market_prices.py`: typical price, range, number of offerings, price year and the flags
that mark a weak figure, the three totals, and the consolidated genome price), its `input_type` and `test_cost` (the test the analysis charges), the modeled total's `sequencing_sunk`, and the parameter registry's year for the two test prices. No seller is named: the
per-offering source list is kept in the program's notes."""
from __future__ import annotations

from collections.abc import Mapping
from html import escape as _esc

from core.format import money as _money
from econ.parameters import params as _params

#: what each input type is, in the sentence on the test the analysis charges (`voi["input_type"]`)
_TEST = {"chip": "a consumer genotyping array", "wgs": "a whole-genome sequence"}


def _provenance(key: str) -> str:
    """The registry's price year of one test price, as a short phrase: " (list price, 2026)" (nothing when the registry has no such key)."""
    try:
        year = str(getattr(_params.get(key), "year", "") or "").strip()
    except KeyError:        # a key the registry does not hold costs the phrase, not the section
        return ""
    return f" (list price, {_esc(year)})" if year else ""


def _what_the_analysis_charges(voi: Mapping, mt: Mapping, consolidated: float) -> str:
    input_type, charged = str(voi.get("input_type") or ""), voi.get("test_cost")
    if charged is None:
        return ""
    test = _TEST.get(input_type, "the test")
    key = {"chip": "cost_chip", "wgs": "cost_wgs"}.get(input_type, "")
    text = (f"<p><strong>What the analysis charges.</strong> The value-of-information model subtracts the price of the test that produced "
            f"this file, once: {test} at <strong>{_money(charged)}</strong>{_provenance(key) if key else ''}.")
    if input_type == "wgs":
        text += " That is the same genome price the comparison below uses."
    elif abs(float(charged) - consolidated) > 0.5:
        text += (f" It is not the {_money(consolidated)} of the genome in the comparison below: this file did not come from a genome, so "
                 "the analysis does not charge for one.")
    text += "</p>"
    if mt.get("sequencing_sunk"):
        text += ("<p>The modeled total of the findings does not charge the test at all: the file already exists, so its price is "
                 "sunk and cannot change what acting on a finding is worth.</p>")
    return text


#: the short words printed in small type under a category whose figure is weak; the long forms are the registry's own `flag_texts`
_FLAG_WORDS = {"estimate": "Estimate", "assistance_price": "Assistance price", "price_2023": "2023 price", "serology_kit": "Serology kit, not genotyping",
               "review_site": "Some sources are review sites", "single_source": "One source"}


def _range(i: Mapping) -> str:
    lo, hi = i.get("low"), i.get("high")
    return _money(lo) if lo == hi else f"{_money(lo)} to {_money(hi)}"


def _category_row(i: Mapping, texts: Mapping) -> str:
    from core import provenance_labels as _pl
    from report.components.provenance_label import label_html as _label
    flags = [f for f in (i.get("flags") or []) if f in _FLAG_WORDS]
    # a figure built from no US self-pay price is labeled ESTIMATED in the table itself; every other weakness is said in small print under the name
    badge = " " + _label(_pl.ESTIMATED, str(texts.get("estimate") or "estimate")) if "estimate" in flags else ""
    small = "".join(f"<br><small class='cc-flag' title='{_esc(str(texts.get(f, '')))}'>{_esc(_FLAG_WORDS[f])}</small>" for f in flags if f != "estimate")
    return (f"<tr><td>{_esc(str(i.get('name')))}{small}</td><td>{_money(i.get('price') or 0)}{badge}</td><td>{_range(i)}</td>"
            f"<td>{_esc(str(i.get('offerings', '')))}</td><td>{_esc(str(i.get('price_year', '')))}</td></tr>")


def _totals_html(price: Mapping, one: float) -> str:
    t = price.get("totals") or {}
    if not t:
        return ""
    removed = "".join(f"<li>{_esc(str(r['name']))} ({_money(r['price'])}): {_esc(str(r['reason']))}</li>" for r in t.get("overlap_removed") or [])
    rows = (f"<tr><th scope='row'>Sum of every category's typical price</th><td><strong>{_money(t['typical_sum'])}</strong></td><td>{_money(t['range_low'])} to {_money(t['range_high'])}</td></tr>"
            f"<tr><th scope='row'>The same with overlapping categories removed</th><td><strong>{_money(t['conservative_typical'])}</strong></td><td>{_money(t['conservative_low'])} to {_money(t['conservative_high'])}</td></tr>"
            f"<tr><th scope='row'>One whole-genome run in their place{_provenance('cost_wgs')}</th><td><strong>{_money(one)}</strong></td><td></td></tr>")
    return ('<h3 class="cc-h3">Totals, each next to the one-genome price</h3>'
            '<div class="tbl-wrap"><table class="cc-tbl"><thead><tr><th>Total</th><th>Typical</th><th>Range (all low, all high)</th></tr></thead><tbody>' + rows + "</tbody></table></div>"
            f"<p class='cc-note'>{_esc(str(price.get('overlap_rule') or ''))} Removed here ({_money(t.get('overlap_removed_sum') or 0)} in all):</p><ul class='cc-removed'>{removed}</ul>"
            f"<p class='cc-note'>{_esc(str(price.get('alternative_note') or ''))} That reading gives {_money(t.get('alternative_typical') or 0)}.</p>")


def build_commercial_cost_html(voi: Mapping | None) -> str:
    """The section, or "" when the run holds no value-of-information result or no price comparison."""
    if not voi or not voi.get("available"):
        return ""
    price = voi.get("price") or {}
    total, one = price.get("a_la_carte_total"), price.get("consolidated")
    if total is None or one is None:
        return ""
    total, one = float(total), float(one)
    items = [i for i in (price.get("items") or []) if isinstance(i, Mapping)]
    texts = price.get("flag_texts") or {}
    rows = "".join(_category_row(i, texts) for i in items)
    gap = ""
    if total > one > 0:
        gap = (f"<p>Bought one by one at their typical prices, these tests list at {_money(total)}; one whole-genome run lists at {_money(one)}. "
               "The two cover different ground: a genome does not replace every test in the list, which is why the overlap-removed total is shown as well.</p>")
    return ('<section class="cc-section" id="commercial-cost"><h2>Commercial cost: what this testing costs to buy</h2>'
            '<p class="cc-intro">A price is not a value. This section compares list prices only; nothing in it is added to any value in '
            "this report, and no figure here says what any laboratory will charge you.</p>"
            + _what_the_analysis_charges(voi, voi.get("modeled_total") or {}, one)
            + '<h3 class="cc-h3">What each test or analysis would cost if bought separately</h3>'
            '<div class="tbl-wrap"><table class="cc-tbl"><thead><tr><th>Test or analysis</th><th>Typical price</th><th>Range found</th><th>Offerings</th><th>Price year</th></tr></thead><tbody>'
            + rows + "</tbody></table></div>" + _totals_html(price, one) + gap
            + f'<p class="cc-note">Prices are US self-pay or cash list prices read from seller and review pages on {_esc(str(price.get("researched") or "2026-12-06"))}; the typical price is the median of the offerings found, '
            "and a sale or member price counts as the low end of a range. Sale prices change often, so check a live page before relying on one. The genome price is the registry's list price, a retail observation, not a cost of producing a genome. "
            "Figures in small type are weaker than the rest: an estimate, an assistance price, a 2023 price, a serology kit, review-site sources or a single source. The list of offerings behind each figure is kept in the program's notes.</p></section>\n")
