# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A11 (2026-11-23): an alternative model's scenarios stay in the selection record (the D-045 follow-up).

Decision D-045 made the engine's Lynch model an assumption-tier row, so Guzauskas's published row is selected where the engine's
model was before. The record took scenarios only from counted rows, so the engine model's high-effect scenario dropped out of it
the moment it stopped being counted. `one_per_decision` now lists the scenario of every alternative MODEL (a row that lost the
selection) as an entry of its own, labeled as the alternative model's scenario, flagged not defensible and never in a total.

The one thing that must not move is the highest-defensible scenario: it reads any scenario entry that is not flagged, so every new
entry carries the flag, and the real cases below are pinned to the figures main gave before the change. Alternative STRATEGIES are
not covered (the follow-up names models), and a test says so.

Synthetic rows and the public production-input fixtures only.
"""
from __future__ import annotations

import copy
import html
import re

import pytest

from econ.parameters import params as ep
from econ.totals import modeled_total as MT

WTP = float(ep.value("wtp_per_qaly"))

#: `highest_defensible_scenario` on main, before the change, for the cases below (uplift; the decisions' components are unchanged too)
MAIN_UPLIFT = {"mlh1_man_46": 1237.45, "hu4AE0F2": 1721.6, "hu9B70F8": 859.17, "HG007": 0.0, "HG03372": 0.0, "NA12878": 0.0,
               "huFE0257": 0.0}


def _row(name, strategy, status, nmb, **extra):
    return dict({"decision": name, "decision_key": "d", "strategy": strategy, "label": name, "status": status, "nmb": nmb,
                 "inputs": [], "priority": 1}, **extra)


def _two_models(**lose):
    win = _row("model_a", "s", MT.STATUS_DERIVED, 100.0)
    out = _row("model_b", "s", MT.STATUS_DEFAULT, 150.0, scenario_value=400.0, scenario_assumption="a higher effect", **lose)
    return MT.one_per_decision([win, out])[2][0]


def _scenarios(rec):
    return [c for c in rec["considered"] if c["role"] == MT.ROLE_SCENARIO]


# ── the entry ───────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_scenario_of_an_alternative_model_stays_in_the_record():
    rec = _two_models(scenario_not_defensible="five biases")
    assert [(c["decision"], c["role"]) for c in rec["considered"]] == [
        ("model_a", MT.ROLE_SELECTED), ("model_b", MT.ROLE_ALT_MODEL), ("model_b", MT.ROLE_SCENARIO)]
    (s,) = _scenarios(rec)
    assert s["value"] == 400.0 and s["status"] == "SCENARIO" and s["in_total"] is False
    assert s["scenario_of"] == MT.ROLE_ALT_MODEL
    assert s["reason"] == "the alternative model's scenario, not the selected model's: a higher effect"


def test_every_such_entry_is_flagged_not_defensible_with_or_without_the_rows_own_flag():
    (own,) = _scenarios(_two_models(scenario_not_defensible="five biases"))
    assert own["not_defensible"] == MT.ALT_MODEL_SCENARIO_NOT_DEFENSIBLE + " (its own flag: five biases)"
    (none,) = _scenarios(_two_models())
    assert none["not_defensible"] == MT.ALT_MODEL_SCENARIO_NOT_DEFENSIBLE


def test_an_alternative_model_with_no_scenario_adds_nothing_and_the_selected_row_is_not_duplicated():
    win = _row("model_a", "s", MT.STATUS_DERIVED, 100.0, scenario_value=250.0, scenario_assumption="its own")
    lose = _row("model_b", "s", MT.STATUS_DEFAULT, 150.0)
    rec = MT.one_per_decision([win, lose])[2][0]
    assert _scenarios(rec) == []             # the selected row's own scenario joins later, in `build`, as before


def test_alternative_strategies_are_not_covered():
    """The follow-up names alternative models. A row that is another STRATEGY keeps no scenario entry here."""
    a = _row("s1", "s1", MT.STATUS_DERIVED, 100.0)
    b = _row("s2", "s2", MT.STATUS_DERIVED, 50.0, scenario_value=300.0, scenario_assumption="x")
    rec = MT.one_per_decision([a, b])[2][0]
    assert {c["role"] for c in rec["considered"]} == {MT.ROLE_SELECTED, MT.ROLE_ALT_STRATEGY}


# ── what must not move ──────────────────────────────────────────────────────────────────────────────────────────────
def _mt_with(rec):
    return {"selection": [rec], "conditional": []}


def test_the_highest_defensible_scenario_never_reads_the_new_entry():
    rec = _two_models(scenario_not_defensible="five biases")
    sh = MT.highest_defensible_scenario(_mt_with(rec), additive=True, not_summed_reason="")
    assert [c["value"] for c in sh["components"]] == [150.0]            # the model's base value, never its 400 scenario
    assert sh["uplift"] == 50.0


def test_the_flag_is_what_keeps_it_out():
    """Without the flag the same entry would be offered as a defensible alternative (400, an uplift of 300): the flag is load-bearing."""
    rec = copy.deepcopy(_two_models())
    for c in _scenarios(rec):
        del c["not_defensible"]
    sh = MT.highest_defensible_scenario(_mt_with(rec), additive=True, not_summed_reason="")
    assert [c["value"] for c in sh["components"]] == [400.0] and sh["uplift"] == 300.0


def _stripped_equal(mt) -> bool:
    other = copy.deepcopy(mt)
    for r in other["selection"]:
        r["considered"] = [c for c in r["considered"] if not c.get("scenario_of")]
    sh = MT.highest_defensible_scenario(other, additive=True, not_summed_reason="")
    return sh["components"] == mt["scenario_high"]["components"] and sh["uplift"] == mt["scenario_high"]["uplift"]


def _lynch(age=46):
    from test_selection_provenance_2026_09_26 import _b, _coi
    return _b([_coi("MLH1")], sex="male", age=age)


def test_the_scenario_high_of_an_mlh1_man_is_what_main_gave():
    mt = _lynch()
    assert len(_scenarios(next(r for r in mt["selection"] if r["decision_key"] == "colorectal_surveillance"))) == 1
    assert mt["scenario_high"]["uplift"] == pytest.approx(MAIN_UPLIFT["mlh1_man_46"], abs=0.005)
    assert _stripped_equal(mt)


@pytest.mark.parametrize("sid", ["HG007", "HG03372", "NA12878", "hu4AE0F2", "hu9B70F8", "huFE0257"])
def test_the_scenario_high_of_each_public_fixture_is_what_main_gave(sid):
    from test_release_pass3_2026_09_28 import _mt
    mt = _mt(sid)
    assert mt["scenario_high"]["uplift"] == pytest.approx(MAIN_UPLIFT[sid], abs=0.005)
    assert _stripped_equal(mt)
    n = sum(1 for r in mt["selection"] for c in r["considered"] if c.get("scenario_of"))
    assert n == (1 if sid == "hu4AE0F2" else 0)       # the MSH2 man's engine model is the one alternative with a scenario
    assert all(c["not_defensible"] and c["in_total"] is False
               for r in mt["selection"] for c in r["considered"] if c.get("scenario_of"))


# ── what the page says ──────────────────────────────────────────────────────────────────────────────────────────────
def test_the_page_labels_it_as_the_alternative_models_scenario_not_counted():
    from report.renderers import render_modeled_total_section
    mt = _lynch()
    page = render_modeled_total_section({"modeled_total": mt})
    text = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", page[page.index("How each decision was valued"):])))
    assert "the alternative model's scenario, not the selected model's" in text
    assert "Alternative inputs (scenario)" in text and "74,025" in text.replace("$", "") and "not counted" in text
