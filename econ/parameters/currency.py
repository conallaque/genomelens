# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A cost from another country or another year, in target-year US dollars, by one stated convention.

THE PROJECT'S RULE (2026-10-15): everything has a cost. Where no US figure exists for an event, the best-matched figure from
another health system is used, converted at a stated exchange rate and labeled as a transfer, rather than leaving the cost
"not established" while a real figure exists. Where no figure exists at all, the gap stays: this converts real figures, it
does not invent them. A US price is still preferred whenever one exists (a Medicare payment, a US cost study).

THE CONVENTION, ONE ORDER FOR EVERY FIGURE:
  1. convert at the SOURCE price year's annual-average market rate (Federal Reserve G.5A), into US dollars of that year;
  2. move those dollars to the target year with the US CPI-U medical-care index (BLS CUUR0000SAM).
`method="ppp"` replaces step 1 with the source country's GDP purchasing-power parity for that year (World Bank PA.NUS.PPP).
PPP is the usual choice for transferring health costs (the CCEMG-EPPI-Center cost converter, which DEFLATES to the target year
first and then converts by PPP: this module converts at the source year's PPP and then applies the US index, so its PPP figure is
a sensitivity of its own, not the CCEMG figure; review F16); the author chose exchange rates, so the market rate is the base and PPP
is carried as the sensitivity on every converted figure. A market-rate
conversion from a lower-price health system understates what the same care costs in the US, so a transfer is labeled a
LOWER BOUND whenever its PPP figure is higher.

WHAT CONVERSION DOES NOT FIX. Currency and price year only. A converted figure keeps its source's perspective, discount
rate, comparator, endpoint and case mix, and each converted cost says which country and setting it describes.

All rates and indexes are read from data/econ/currency_conversion.json, which pins what each publisher printed on the
retrieval date.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.currency` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.currency"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "currency", _sys.modules[__name__])

import json
import pathlib
from dataclasses import dataclass
from functools import lru_cache

from econ.parameters import params as _params

DATA = pathlib.Path(__file__).resolve().parents[2] / "data" / "econ" / "currency_conversion.json"

#: The engine's target price year: the registry's one price year (`params.PRICE_YEAR`), shared with the willingness to pay.
TARGET_YEAR = _params.price_year()

#: Default country for a currency's PPP. The euro has no single PPP, so a euro conversion names its country.
PPP_COUNTRY = {"GBP": "GBR", "CAD": "CAN", "NZD": "NZL", "AUD": "AUS", "CNY": "CHN", "DKK": "DNK", "SEK": "SWE",
               "CHF": "CHE", "JPY": "JPN", "NOK": "NOR", "KRW": "KOR", "USD": "USA"}


@lru_cache(maxsize=1)
def _data() -> dict:
    return json.loads(DATA.read_text(encoding="utf-8"))


def usd_per_unit(currency: str, year: int) -> float:
    """US dollars per unit of `currency`, annual average for `year` (Federal Reserve G.5A)."""
    if currency == "USD":
        return 1.0
    try:
        r = _data()["exchange_rates"]["rates"][currency][str(year)]
    except KeyError as e:
        raise KeyError(f"no G.5A annual average for {currency} in {year}") from e
    return r["rate"] if r["unit"] == "usd_per_unit" else 1.0 / r["rate"]


def _release(currency: str, year: int) -> str:
    if currency == "USD":
        return ""
    rel = _data()["exchange_rates"]["rates"][currency][str(year)]["release"]
    return _data()["exchange_rates"]["releases"][rel]


def ppp(country: str, year: int) -> float:
    """Local currency units per international dollar, GDP basis (World Bank PA.NUS.PPP)."""
    try:
        return float(_data()["ppp"]["values"][country][str(year)])
    except KeyError as e:
        raise KeyError(f"no World Bank PPP for {country} in {year}") from e


def us_medical_index(year: int) -> tuple[float, str]:
    """CPI-U medical care, annual average, and a note when it is a partial year."""
    idx = _data()["us_medical_price_index"]
    if str(year) in idx["annual_average"]:
        return float(idx["annual_average"][str(year)]), ""
    if str(year) in idx.get("partial", {}):
        p = idx["partial"][str(year)]
        return float(p["value"]), f"{year} index from {p['months']} months"
    raise KeyError(f"no CPI-U medical care annual average for {year}")


def cpi_medical_care() -> dict[int, float]:
    """The one US medical-care price index the engine uses: every annual average the data file holds, and the partial years
    (a year with fewer than 12 published months is labeled so in the file and by `us_medical_index`)."""
    idx = _data()["us_medical_price_index"]
    table = {int(y): float(v) for y, v in idx["annual_average"].items()}
    table.update({int(y): float(p["value"]) for y, p in idx.get("partial", {}).items()})
    return dict(sorted(table.items()))


def usd(amount: float, price_year: int) -> float:
    """`amount` US dollars stated in `price_year`, in the price year's dollars (rounded to the cent): the way a figure typed in
    one year's dollars joins a table that is in the price year (decision D-038)."""
    return round(inflate_usd(amount, price_year), 2)


def inflate_usd(amount: float, from_year: int, to_year: int = TARGET_YEAR) -> float:
    """US dollars of `from_year` in `to_year` dollars, by CPI-U medical care."""
    a, _ = us_medical_index(from_year)
    b, _ = us_medical_index(to_year)
    return amount * b / a


@dataclass(frozen=True)
class Converted:
    """One converted figure and everything needed to check it."""

    value: float
    """Target-year US dollars, by `method`."""
    amount: float
    currency: str
    price_year: int
    target_year: int
    method: str
    rate: float
    """US dollars per unit applied at the source year: the market rate, or 1/PPP."""
    inflator: float
    """CPI-U medical care, target year over source year."""
    country: str
    value_market: float
    value_ppp: float | None
    """Both bases, whichever `method` chose, so the sensitivity travels with the figure."""
    label: str
    sources: tuple[str, ...]

    @property
    def is_transfer(self) -> bool:
        """A figure from another health system, as opposed to a US figure moved in time."""
        return self.currency != "USD"

    @property
    def lower_bound(self) -> bool:
        """True when the market-rate figure is below the PPP one: the source system's prices are lower than the US's, so the
        market conversion understates the US cost of the same care."""
        return (self.is_transfer and self.method == "market" and self.value_ppp is not None
                and self.value_market < self.value_ppp)


def to_usd(amount: float, currency: str, price_year: int, *, country: str | None = None,
           target_year: int = TARGET_YEAR, method: str = "market") -> Converted:
    """`amount` of `currency` at `price_year`, in `target_year` US dollars. See the module docstring for the convention."""
    if method not in ("market", "ppp"):
        raise ValueError(f"method must be 'market' or 'ppp', not {method!r}")
    if currency == "EUR" and method == "ppp" and not country:
        raise ValueError("a euro conversion by PPP must name its country: the euro area has no single PPP")
    country = country or PPP_COUNTRY.get(currency, "")
    fx = usd_per_unit(currency, price_year)
    # A YEAR THE INDEX DOES NOT HOLD IS NEVER MOVED SILENTLY (review F15). A partial year (2025: 11 months, 2026: January to
    # September) is held, labeled partial in the data file and in the note below; a year past the newest one is refused as a target
    # and left unrestated as a source, and says so.
    idx_years = {int(y) for y in _data()["us_medical_price_index"]["annual_average"]}
    idx_years |= {int(y) for y in _data()["us_medical_price_index"].get("partial", {})}
    last_known = max(idx_years)
    if target_year not in idx_years:
        raise ValueError(f"target_year {target_year} is past the price index's newest year, {last_known}: a figure cannot be moved to it "
                         f"(review F15; it used to return an unrestated figure labeled as the target year)")
    if price_year > last_known:
        inflator, note_from, note_to = 1.0, (f"not restated: the price index's newest year is {last_known}"), ""
    else:
        idx_from, note_from = us_medical_index(price_year)
        idx_to, note_to = us_medical_index(target_year)
        inflator = idx_to / idx_from
    market = amount * fx * inflator
    try:
        ppp_value = (amount / ppp(country, price_year) * inflator) if country else None
    except KeyError:
        ppp_value = None
    if method == "ppp" and ppp_value is None:
        raise KeyError(f"no PPP for {country or currency} in {price_year}")
    value = market if method == "market" else ppp_value
    rate = fx if method == "market" else 1.0 / ppp(country, price_year)
    partial = "; ".join(n for n in (note_from, note_to) if n)
    if currency == "USD":
        label = (f"US${amount:,.2f} ({price_year}) moved to {target_year} dollars by CPI-U medical care "
                 f"(x{inflator:.4f})" + (f"; {partial}" if partial else ""))
    else:
        how = (f"the Federal Reserve G.5A {price_year} annual average ({fx:.4f} USD/{currency})" if method == "market"
               else f"the World Bank {price_year} GDP PPP for {country} ({ppp(country, price_year):.4f} {currency} per "
                    f"international $)")
        other = (f"; PPP would give ${ppp_value:,.0f}" if method == "market" and ppp_value is not None
                 else f"; the market rate would give ${market:,.0f}" if method == "ppp" else "")
        label = (f"{currency} {amount:,.2f} ({price_year}, {country or 'country not stated'}) converted at {how}, "
                 f"then moved to {target_year} by CPI-U medical care (x{inflator:.4f}): ${value:,.0f}{other}. A "
                 f"transfer from another health system, not a US price"
                 + (f"; {partial}" if partial else ""))
    sources = tuple(s for s in (
        _release(currency, price_year) if currency != "USD" else "",
        "BLS CPI-U medical care CUUR0000SAM",
        ("World Bank PA.NUS.PPP" if ppp_value is not None and currency != "USD" else "")) if s)
    if currency != "USD" and method == "market" and ppp_value is not None and market < ppp_value:
        label += "; a LOWER BOUND: the source system's prices are below the US's"
    return Converted(value=round(value, 2), amount=amount, currency=currency, price_year=price_year,
                     target_year=target_year, method=method, rate=rate, inflator=inflator, country=country,
                     value_market=round(market, 2), value_ppp=None if ppp_value is None else round(ppp_value, 2),
                     label=label, sources=sources)
