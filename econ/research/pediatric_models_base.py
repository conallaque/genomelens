# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Helpers the pediatric research models share: the discount rate, the threshold, present-value factors and the parameter record.

`R` is the 3% annual discount rate, `LAMBDA` the engine's willingness to pay per QALY (`wtp_per_qaly`), `annuity` and `_disc` the
present values at birth of a yearly stream and of one amount at an age, `nmb` the net monetary benefit, and `_P` a parameter tagged
with its tier, basis and price year. Each was moved here unchanged from `pediatric_models` (2026-11-16).

Layer: research (tools only). `econ/research/pediatric_models.py` and the two modules that add models to its tables,
`pediatric_models_wave1` (rare-disease wave 1) and `pediatric_models_hh` (hereditary hemochromatosis), import these from here.
Neither satellite imports `pediatric_models`: it imports them near its end and calls each one's `register` with itself, so the
three form no import cycle. `pediatric_models` re-exports every name, so `from econ.research.pediatric_models import R, annuity`
works as before. Nothing here reads or writes a model table.
"""
from __future__ import annotations

from econ.parameters.params import value as _param_value

R = 0.03
LAMBDA = _param_value("wtp_per_qaly")


def annuity(years: float, start: float = 0.0, r: float = R) -> float:
    """Present value at birth of 1 per year paid from `start` to `years` (end-year)."""
    f = lambda n: (1 - (1 + r) ** -n) / r
    return f(years) - (f(start) if start else 0.0)


def nmb(qaly: float, cost: float) -> float:
    return qaly * LAMBDA - cost


def _P(value, tier, basis, price_year=None):
    p = {"value": value, "tier": tier, "basis": basis}
    if price_year is not None:
        p["price_year"] = price_year
    return p


def _disc(age, r=R):
    return (1 + r) ** (-age)
