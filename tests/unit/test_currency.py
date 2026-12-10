# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""econ/parameters/currency.py: one convention for a foreign or past-year cost, every rate read from its publisher and pinned.

The project's rule (2026-10-15): everything has a cost -- where no US figure exists, a figure from another health system is
converted at a stated exchange rate and labeled as a transfer.
"""
from __future__ import annotations

import pytest

from econ import currency as cx


def test_the_rates_are_the_federal_reserves_annual_averages():
    """Spot values as the G.5A releases print them."""
    assert cx.usd_per_unit("GBP", 2025) == 1.3192
    assert cx.usd_per_unit("EUR", 2020) == 1.141
    assert cx.usd_per_unit("CAD", 2020) == pytest.approx(1 / 1.3422)
    assert cx.usd_per_unit("CNY", 2020) == pytest.approx(1 / 6.9042)
    assert cx.usd_per_unit("USD", 1999) == 1.0
    for cur in ("GBP", "EUR", "CAD", "AUD", "NZD", "CNY", "CHF", "DKK", "SEK", "JPY"):
        for year in range(2005, 2026):
            assert cx.usd_per_unit(cur, year) > 0, (cur, year)


def test_the_engines_typed_rates_agree_with_the_pinned_table():
    """The rates other modules typed in before this one existed must be the publisher's, or the two would disagree for one
    currency-year. (The NZD 2018 rate in a pediatric note was 0.6938; G.5A prints 0.6929, and the note now says so.)"""
    from econ import brca2_male_prostate as bp
    from econ import modeled_total as mt
    assert bp.USD_PER_GBP_2022 == cx.usd_per_unit("GBP", 2022)
    assert mt.CAD_PER_USD_2020 == pytest.approx(1 / cx.usd_per_unit("CAD", 2020))
    assert "1.1410 USD per EUR" in mt.EUR_PER_USD_NOTE and cx.usd_per_unit("EUR", 2020) == pytest.approx(1.1410)
    import inspect
    from econ import pediatric_models as pm
    src = inspect.getsource(pm)
    assert "fx = 1.3192" in src and cx.usd_per_unit("GBP", 2025) == 1.3192
    assert "x 0.6929" in src and "0.6938" not in src


def test_the_price_index_is_the_engines_own():
    """One series, two places: econ/modeled_total.CPI_MEDICAL_CARE restates US costs elsewhere in the engine, and the
    converter must move a converted cost by the same index or the two would disagree for one year."""
    from econ.modeled_total import CPI_MEDICAL_CARE
    for year, value in CPI_MEDICAL_CARE.items():
        assert cx.us_medical_index(year)[0] == pytest.approx(value, abs=0.06), year


def test_a_year_past_the_index_is_not_restated():
    """A figure from a year the index does not hold (past 2026, its newest, partial year) stays as typed, labeled, rather than
    being moved by an index that does not exist. (2025 used to be such a year; it is held now, as an 11-month partial year, and is
    restated: see the next test.)"""
    c = cx.to_usd(1000.0, "USD", 2027)
    assert c.inflator == 1.0 and "not restated" in c.label
    assert c.value == pytest.approx(1000.0, abs=0.01)


def test_a_partial_year_is_restated_and_labeled_partial():
    """2025 (11 months) and 2026 (January to September) are in the one CPI series; a 2025 figure is moved to the price year by the
    ratio of those two partial-year means, and the label says the indexes are partial (decision D-038)."""
    c = cx.to_usd(1000.0, "GBP", 2025)
    assert c.inflator == pytest.approx(cx.us_medical_index(2026)[0] / cx.us_medical_index(2025)[0])
    assert c.inflator == pytest.approx(592.570 / 580.102)
    assert "not restated" not in c.label and "2025 index from 11 months" in c.label and "2026 index from 9 months" in c.label
    assert c.value == pytest.approx(1000 * 1.3192 * c.inflator, abs=0.01)


def test_the_price_index_is_cpi_u_medical_care():
    v, note = cx.us_medical_index(2024)
    assert v == pytest.approx(563.841, abs=0.001) and note == ""
    v25, note25 = cx.us_medical_index(2025)
    assert "11 months" in note25, "October 2025 was not collected"
    assert cx.inflate_usd(100.0, 2024, 2024) == 100.0
    assert cx.inflate_usd(100.0, 2016, 2024) > 100.0


def test_one_order_market_rate_then_us_index():
    c = cx.to_usd(1000.0, "GBP", 2019)
    assert c.value == pytest.approx(1000 * 1.2768 * cx.us_medical_index(cx.TARGET_YEAR)[0] / cx.us_medical_index(2019)[0], abs=0.01)
    assert c.method == "market" and c.is_transfer and c.country == "GBR"
    assert "Federal Reserve G.5A 2019" in c.label and "not a US price" in c.label
    assert c.value_ppp == pytest.approx(1000 / cx.ppp("GBR", 2019) * c.inflator, abs=0.01)


def test_a_us_figure_is_only_moved_in_time():
    c = cx.to_usd(363.0, "USD", 2020)
    assert not c.is_transfer and not c.lower_bound
    assert c.value == pytest.approx(363 * c.inflator, abs=0.01)


def test_a_lower_price_system_is_labelled_a_lower_bound():
    """Market-rate conversion from a system whose prices are below the US's understates the US cost of the same care."""
    c = cx.to_usd(8357.0, "EUR", 2022, country="NLD")
    assert c.value_market < c.value_ppp and c.lower_bound and "LOWER BOUND" in c.label


def test_ppp_is_the_flip():
    m = cx.to_usd(1000.0, "GBP", 2019)
    p = cx.to_usd(1000.0, "GBP", 2019, method="ppp")
    assert p.value == m.value_ppp and p.value_market == m.value


def test_a_euro_conversion_by_ppp_names_its_country():
    with pytest.raises(ValueError, match="euro area has no single PPP"):
        cx.to_usd(100.0, "EUR", 2020, method="ppp")


def test_an_unknown_year_is_refused_not_guessed():
    with pytest.raises(KeyError):
        cx.to_usd(100.0, "GBP", 1990)


def test_a_transferred_registry_cost_keeps_its_trail():
    """A converted cost enters the registry at the target year with the conversion attached, so the audit can list it and a
    reader can recover the original figure, the rate and the PPP sensitivity."""
    from econ import cost_utility_registry as r
    c = r.transferred("x", 1000.0, "GBP", 2019, r.MonetaryKind.ESTIMATED_COST, r.CostWindow.INDEX_ADMISSION,
                      "UK adults", "a UK source", country="GBR")
    assert c.price_year == cx.TARGET_YEAR and c.is_transfer
    assert c.value == cx.to_usd(1000.0, "GBP", 2019).value
    assert c.transfer.amount == 1000.0 and c.transfer.currency == "GBP" and c.transfer.price_year == 2019
    assert "not a US price" in c.caveat
    assert "transferred_costs" in r.audit()
