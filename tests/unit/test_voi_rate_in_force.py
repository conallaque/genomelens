# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The per-finding value-of-information layer reads the discount rate in force, not the import-time one.

Product code varies the rate at run time with `params.overridden(...)` (the tornado's discount arms, the HEMA discount
scenarios), and commit 86c66c59 made the pooled reference case read it at call time. The per-finding layer
(`econ/voi/value_of_information.py`, `econ/methods/cohort_simulator.py`) used the module constant, read once at import, so
under a whole-build override the rows were prepared at the overridden rate while everything else stayed at 3%. Synthetic
inputs only.
"""
from __future__ import annotations

import pytest

import econ.params as ep
from econ.voi import value_of_information as voi
from tools.demo.econ_reference_scenario import POOLED_GENE, build

OVERRIDE = 0.05


@pytest.fixture(scope="module")
def under_override():
    """One build under the override, with every rate handed to the per-finding NMB recorded."""
    seen: list[float] = []
    real = voi._finding_nmb

    def spy(f, wtp, rate, *args, **kwargs):
        seen.append(float(rate))
        return real(f, wtp, rate, *args, **kwargs)

    voi._finding_nmb = spy
    try:
        with ep.overridden({"discount_rate": OVERRIDE}):
            b = build(pooled_gene=POOLED_GENE)
    finally:
        voi._finding_nmb = real
    return b, seen


def test_the_accessor_follows_an_override_and_the_constant_stays_the_import_time_value():
    base = voi._discount_rate()
    with ep.overridden({"discount_rate": OVERRIDE}):
        assert voi._discount_rate() == OVERRIDE
    assert voi._discount_rate() == base == voi.DISCOUNT_RATE


def test_every_per_finding_row_uses_the_overridden_rate(under_override):
    _b, seen = under_override
    assert seen, "the per-finding layer ran no finding"
    # The tornado's own discount arms pass 5% and 0% explicitly; nothing may fall back to the import-time rate.
    assert voi.DISCOUNT_RATE not in seen, "a per-finding call used the import-time rate under the override"
    assert OVERRIDE in seen and set(seen) <= {OVERRIDE, 0.0}, f"rates seen: {sorted(set(seen))}"


def test_per_finding_rows_and_the_pooled_reference_case_state_the_same_rate(under_override):
    b, _seen = under_override
    v = b["voi_result"]
    assert v["discount_rate"] == OVERRIDE
    assert v["pooled_economics"]["cea"]["discount_rate"] == OVERRIDE
    assert "5% on both costs and QALYs" in " ".join(v["methods"])
