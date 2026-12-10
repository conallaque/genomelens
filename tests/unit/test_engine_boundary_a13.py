# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A13 (2026-11-23; route 08): the engine's own copies are the product's, and the numbers did not move.

The boundary (`tests/structure/test_engine_boundary.py`) keeps `core` and `risk` out of the engine. Two things the engine used to
read from them it now holds itself, and a copy is trusted only while a test says it is the same:

  - `econ/methods/display.py::money`, the engine's copy of `core.format.money`, which `hema` prints through;
  - `econ/methods/ancestry_portability.py::PORTABILITY`, the engine's copy of `risk.genomic_statistics.PORTABILITY`, which the
    distributional analysis and the cohort simulator read.

And two maps moved into the engine from the per-finding model (`BASELINE_PARAM_FOR_COI`, `RRR_PARAM_FOR_COI`): the model keeps its
old names for the same dicts, so a test that changes one still changes both. Synthetic values only; no genome is read.
"""
from __future__ import annotations

from decimal import Decimal

import pytest

from core import format as core_format
from econ.methods import ancestry_portability, cohort_simulator, display, engine, frontier, hema
from econ.parameters import voi_priors
from econ.voi import value_of_information as voi
from risk import genomic_statistics

GRID = [
    0, 1, -1, 0.4, 0.5, 1.5, 2.5, -0.5, -0.49, 0.09, -0.09, 0.005, 0.0049, 0.00049, 0.004, 1234.5, -216, 999999.5, 1e12, 1e-9, -1e-9,
    12.5, -12.5, 0.995, 99.995, Decimal("12.345"), Decimal("-0.001"), "12.5", "1,234", "", "nan", None, True, False,
    float("nan"), float("inf"), -float("inf"), [], {},
]


@pytest.mark.parametrize("missing", ["—", "not computed", ""])
def test_the_engines_money_is_the_products_money_over_a_grid(missing):
    for v in GRID:
        assert display.money(v, missing=missing) == core_format.money(v, missing=missing), repr(v)


def test_the_engines_money_default_and_the_cases_its_history_is_about():
    assert display.MISSING == core_format.MISSING
    assert display.money(None) == core_format.MISSING
    assert display.money(-216) == "-$216"                       # the sign leads (it once printed `$-216`)
    assert display.money(0.5) == "$1" and display.money(1.5) == "$2" and display.money(2.5) == "$3"    # half rounds up
    assert display.money(0.09) == "$0.09" and display.money(-0.49) == "-$0.49"                          # never a false zero
    assert display.money(float("nan"), missing="n/a") == "n/a"


def test_hema_prints_its_money_through_the_engines_copy():
    assert hema.fmt_money(1234.5) == "$1,235" and hema.fmt_money(-216) == "-$216" and hema.fmt_money(None) == "not computed"
    assert hema._money is display.money
    assert [hema.fmt_money(v) for v in GRID] == [core_format.money(v, missing="not computed") for v in GRID]


def test_the_engines_portability_table_is_the_products():
    assert ancestry_portability.PORTABILITY == genomic_statistics.PORTABILITY
    assert set(ancestry_portability.PORTABILITY) == {"european", "south_asian", "hispanic_latino", "east_asian", "african"}


def test_both_engine_analyses_read_that_one_table():
    assert frontier.PORTABILITY is ancestry_portability.PORTABILITY
    assert cohort_simulator.PORTABILITY is ancestry_portability.PORTABILITY


def test_the_distributional_analysis_prices_each_group_off_the_table(monkeypatch):
    groups = {g["group"]: g["qaly_gain"] for g in frontier.distributional_cea()["groups"]}
    table = ancestry_portability.PORTABILITY
    assert groups["European ancestry"] == pytest.approx(0.12 * table["european"], abs=1e-3)
    assert groups["African ancestry"] == pytest.approx(0.12 * table["african"], abs=1e-3)
    assert groups["Hispanic/Latino"] == pytest.approx(0.12 * table["hispanic_latino"], abs=1e-3)
    monkeypatch.setitem(table, "african", 0.5)                  # the table is read, not copied again
    moved = {g["group"]: g["qaly_gain"] for g in frontier.distributional_cea()["groups"]}
    assert moved["African ancestry"] == pytest.approx(0.06, abs=1e-3) and moved["African ancestry"] != groups["African ancestry"]


def test_the_two_condition_maps_are_one_dict_in_the_engine_and_in_the_per_finding_model():
    assert voi._BASELINE_PARAM_FOR_COI is engine.BASELINE_PARAM_FOR_COI
    assert voi._RRR_PARAM_FOR_COI is engine.RRR_PARAM_FOR_COI
    assert engine.RRR_PARAM_FOR_COI == {"T2D": "actionable_rrr_t2d", "Alzheimer": "actionable_rrr_alzheimer"}
    assert "IronOverload" not in engine.RRR_PARAM_FOR_COI       # deliberately unmapped (the comment beside it says why)
    assert engine.BASELINE_PARAM_FOR_COI == {"Parkinsons": "baseline_event_probability_parkinsons",
                                            "Alzheimer": "baseline_event_probability_dementia",
                                            "Celiac": "penetrance_celiac_given_dq"}


def test_the_adherence_audit_reads_the_map_the_model_reads(monkeypatch):
    """Changing the model's name for the map changes what the engine's audit sees: one dict, not two that agree today."""
    assert engine.adherence_citation_collisions() == []
    monkeypatch.setitem(voi._RRR_PARAM_FOR_COI, "Depression", "actionable_rrr_t2d")
    monkeypatch.setitem(engine.ADHERENCE_BY_COI_KEY, "Depression", "adherence_lifestyle")
    assert any("Depression" in f for f in engine.adherence_citation_collisions())


def test_the_registry_prior_resolver_reads_the_engines_maps():
    keys = voi_priors._registry_keys_for("Alzheimer")
    assert keys["rrr"] == "actionable_rrr_alzheimer" and keys["p_event"] == "baseline_event_probability_dementia"
    assert keys["coi"] == engine.COI_KEY_TO_PARAM["Alzheimer"][0] and keys["qaly"] == engine.COI_KEY_TO_PARAM["Alzheimer"][1]
    assert voi_priors._registry_keys_for("CAD")["rrr"] is None and voi_priors._registry_keys_for(None)["p_event"] is None
