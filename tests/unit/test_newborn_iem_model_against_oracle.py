# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E45b: the newborn MSUD/IEM model (`econ/program/newborn_iem.py`) against the independent oracle, through a thin adapter.

The oracle (`_newborn_iem_oracle.py`, E45) was written from Chen's and Bessey's printed numbers before this model was read. The adapter (`_newborn_iem_adapter.py`) turns the model's public results into the oracle's
claims: 267 labeled claim sets, one for every arm, panel-sensitivity scenario, gain per extra case and threshold the model prints. These tests then ask four things.

1. Does every claim pass the oracle, or is it a recorded choice with its reason? (`RECORDED_CHOICES`: each is a defensible modeling choice, not an error.)
2. Does the model type the same constants as the oracle's independent transcription of the same tables, and do Martens's printed sums hold?
3. Do the headline numbers, rebuilt from the papers' counts with only the model's three priced inputs, equal the model's, and do the worked numbers in the project's formulas document follow from them?
4. Does the harness catch a slip? Each of four slips is put into a copy of the model, and the harness must flag it.

The whole file is skipped where the model is not in the checkout.
"""
from __future__ import annotations

import dataclasses
import json
import re
from pathlib import Path

import pytest

nm = pytest.importorskip("econ.program.newborn_iem", reason="the newborn model is not in this checkout")

from tests.unit import _newborn_iem_adapter as adapter  # noqa: E402
from tests.unit import _newborn_iem_oracle as oracle  # noqa: E402

REGISTRY = Path(__file__).resolve().parents[2] / "data" / "pediatric_registry" / "registry.json"
OVERLAP_ALL = "frame: rules at complete overlap (the model's other outer bound)"
#: findings the oracle makes on the model that are defensible modeling choices, keyed by (claim-set label, key, verdict), each with its reason
RECORDED_CHOICES = {
    (OVERLAP_ALL, "rules.either.false_positives_per_100k", oracle.OFF_DERIVED):
        "the model shows complete overlap of the two tests' false positives as the lower outer bound of A1 beside its default of none; the flowchart implies none, so the bound is conservative and unsupported, not wrong",
    (OVERLAP_ALL, "rules.both.false_positives_per_100k", oracle.OFF_DERIVED):
        "the same bound for A2 (both-positive): the model shows the panel's seven false positives as the upper bound beside its default of none",
}


@pytest.fixture(scope="module")
def sets():
    return adapter.claim_sets()


def _non_passing(sets):
    out = []
    for label, claims in sets:
        for finding in oracle.compare(claims):
            if not finding.passes:
                out.append((label, finding))
    return out


def test_the_claim_sets_reach_every_part_of_the_model(sets):
    labels = [label for label, _ in sets]
    assert len(sets) >= 250
    assert sum(1 for x in labels if x.startswith("MSUD")) >= 90                  # 6 scenarios, 3 panel arms, 5 thresholds
    assert sum(1 for x in labels if x.startswith("group")) >= 150
    for key in ("base", "50000", "100000", "120000", "150000"):
        assert any(f"threshold {key}" in x for x in labels), key
    for arm in ("A1", "A2", "A3"):
        assert any(f", {arm}," in x for x in labels), arm
    assert any(x.startswith("frame") for x in labels)


def test_everything_the_model_claims_passes_the_oracle_or_is_a_recorded_choice(sets):
    unexplained = [(label, f) for label, f in _non_passing(sets) if (label, f.key, f.verdict) not in RECORDED_CHOICES]
    assert not unexplained, "\n" + "\n".join(f"{label}: {f.verdict} {f.key}: {f.detail}" for label, f in unexplained[:12])


def test_every_recorded_choice_still_occurs(sets):
    seen = {(label, f.key, f.verdict) for label, f in _non_passing(sets)}
    stale = [k for k in RECORDED_CHOICES if k not in seen]
    assert not stale, f"recorded choices that no longer occur (remove them): {stale}"


def _as_tuple(x):
    return tuple(x) if isinstance(x, tuple | list) else (x,)


def _constants_that_differ():
    return [(name, mine, theirs) for name, mine, theirs in adapter.constants_compared() if _as_tuple(mine) != _as_tuple(theirs)]


def test_the_model_types_the_same_constants_as_the_oracle():
    assert not _constants_that_differ(), _constants_that_differ()


def test_the_registry_row_names_the_sontag_counts_the_model_types():
    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    row = next(r for r in registry["conditions"] if r["id"] == "ped107")
    basis = " ".join(p["basis"] for p in row["calculation"]["parameters"])
    assert f"{nm.val('msud_cases_counted')} MSUD per {nm.val('msud_births_counted'):,} US births" in basis
    assert "0/22" in basis and "days 4-6" in basis                              # the classic miss count and the onset the model uses


def test_martens_printed_arithmetic_and_the_models_use_of_it():
    checks = adapter.martens_checks()
    components, printed = checks["MSUD work-up: its three components against the printed total (Table 5)"]
    assert components == printed == 2180.0
    saving, printed_saving = checks["MSUD saving a year: 13 avoided in 2.5 years at EUR 2,180 against the printed EUR 11,336"]
    assert saving == pytest.approx(printed_saving)
    # the paper's own heel-puncture total is one euro below the sum of its components, and the model follows the components
    four, printed_total = checks["heel puncture: its four components against the printed total of EUR 272 (Table 3)"]
    assert (four, printed_total) == (273.0, 272.0)
    three, total_less_lab = checks["redraw without the laboratory: its three components against the printed total less EUR 94"]
    assert (three, total_less_lab) == (179.0, 178.0)
    redraw_factor, workup_factor = checks["the model's two euro-to-dollar factors (the redraw and the work-up) against each other"]
    assert redraw_factor == pytest.approx(workup_factor, rel=1e-4)               # both converted the same way (to the cent)
    assert 203.0 < nm.val("c_redraw") < 204.0 and 2478.0 < nm.val("c_fp") < 2480.0


def _model_numbers():
    run = nm.run()
    scenario = next(s for s in run["msud"] if s["sensitivity"] == 1.0 and s["in_time"])
    best = next(a for a in scenario["arms"] if a["arm"] == "A1")
    a0p = next(a for a in run["msud"][0]["arms"] if a["arm"] == "A0p")
    row = run["group"]["by_gain"][-1]
    a1 = run["group"]["arms"]["A1"]["none"]
    return {
        "life_3": run["life_expectancy"]["years"], "life_1_5": nm.life_expectancy(0.015), "n_classic": run["cases"]["classic"], "n_variant": run["cases"]["variant"],
        "gain_classic": run["outcomes"]["gains"]["classic"], "gain_variant": run["outcomes"]["gains"]["variant"],
        "q_classic_early": run["outcomes"]["qalys"]["classic"]["early"], "q_classic_late": run["outcomes"]["qalys"]["classic"]["late"],
        "q_variant_early": run["outcomes"]["qalys"]["variant"]["early"], "q_variant_late": run["outcomes"]["qalys"]["variant"]["late"],
        "bessey_increment_1_5": run["outcomes"]["check"]["rebuilt_incremental"], "bessey_screened_1_5": run["outcomes"]["check"]["rebuilt_screened"],
        "bessey_unscreened_1_5": run["outcomes"]["check"]["rebuilt_unscreened"],
        "msud_extra_cases": best["delta_early"], "msud_dq": best["delta_qalys"], "msud_dc": best["delta_cost"], "panel_level_cost": best["panel_level_cost"],
        "redraw_per_birth": nm.panel_cost_per_birth(), "msud_price_120000": best["thresholds"]["120000"]["price"], "msud_price_150000": best["thresholds"]["150000"]["price"],
        "msud_ceiling_120000": best["thresholds"]["120000"]["ceiling"], "msud_icer_at_zero": best["icer"]["value"],
        "fp_old": run["fp_per_n"]["old"], "fp_new": run["fp_per_n"]["new"], "a0p_saving": -a0p["delta_cost"],
        "group_cases": run["group"]["counts"]["cases"], "group_unaffected": run["group"]["counts"]["unaffected"], "group_fp_a0": run["group"]["arms"]["A0"]["none"]["false_positives"],
        "group_fp_a1": a1["false_positives"], "group_extra": a1["delta_early"], "group_dfp": a1["delta_false_positives"], "group_dc": a1["delta_cost"],
        "group_gstar_120000": nm.breakeven_gain("A1", 120_000.0), "group_icer_classic_gain": nm.icer_at_price(row["arms"]["A1"]["none"], 0.0)["value"],
        "group_price_120000_at_classic_gain": row["arms"]["A1"]["none"]["thresholds"]["120000"]["price"],
    }


def test_headline_numbers_rebuilt_from_the_papers_equal_the_models():
    mine, model = adapter.independent_numbers(), _model_numbers()
    life_dependent = {"life_3", "life_1_5", "gain_classic", "gain_variant", "q_classic_early", "q_classic_late", "q_variant_early", "q_variant_late", "bessey_increment_1_5",
                      "bessey_screened_1_5", "bessey_unscreened_1_5", "msud_dq", "msud_ceiling_120000", "msud_price_120000", "msud_price_150000", "msud_icer_at_zero",
                      "group_icer_classic_gain", "group_price_120000_at_classic_gain"}
    assert set(model) <= set(mine), sorted(set(model) - set(mine))
    for name, value in model.items():
        # life years differ by 0.014% between the oracle's table walk and the engine's, so everything built on them does too; the rest is arithmetic on counts
        tolerance = 3e-4 if name in life_dependent else 1e-9
        assert mine[name] == pytest.approx(value, rel=tolerance), (name, mine[name], value)


@pytest.mark.parametrize(("k", "n"), [(2, 23), (17, 23), (21, 23), (0, 22), (0, 1)])
def test_the_models_wilson_interval_equals_the_oracles(k, n):
    assert nm.wilson_interval(k, n) == pytest.approx(oracle.wilson_interval(k, n), abs=1e-12)
    assert round(100 * nm.wilson_interval(2, 23)[1], 1) == 26.8                  # the model's docstring says 26.0; Chen prints 26.80 for 2 of 23 (Table 3, false-negative rate)


def _bold_numbers(section: str) -> list[float]:
    return [(-1.0 if sign else 1.0) * float(number.replace(",", "")) for sign, number in re.findall(r"\*\*(-?)\$?([\d,]+(?:\.\d+)?)[^*]*\*\*", section)]


def _document_mismatches(text: str, mine: dict[str, float]) -> list[str]:
    """Every worked number in the formulas document that does not follow from the numbers rebuilt from the papers."""
    sections = dict(zip(re.findall(r"\n### (F\d+)\. ", text), re.split(r"\n### F\d+\. ", text)[1:], strict=True))
    expected = {
        "F1": [mine["n_classic"], mine["n_variant"]],
        "F3": [mine["q_classic_early"], mine["q_classic_late"], mine["q_variant_early"], mine["q_variant_late"]],
        "F4": [mine["gain_classic"], mine["gain_variant"]],
        "F5": [mine["bessey_increment_1_5"], mine["bessey_screened_1_5"], mine["bessey_unscreened_1_5"]],
        "F7": [mine["msud_dq"]],
        "F9": [-mine["a0p_saving"]],
        "F10": [mine["redraw_per_birth"]],
        "F11": [mine["msud_price_120000"]],
        "F12": [mine["group_gstar_120000"]],
        "F15": [mine["group_icer_classic_gain"], mine["msud_icer_at_zero"]],
    }
    problems = []
    for name, values in expected.items():
        printed = _bold_numbers(sections[name])
        if len(printed) != len(values):
            problems.append(f"{name}: the document's layout changed ({len(printed)} bold numbers, expected {len(values)}); update the extractor")
            continue
        problems += [f"{name}: the document prints {got}, the papers give {want:.6g}" for got, want in zip(printed, values, strict=True)
                     if got != pytest.approx(want, rel=2e-3, abs=2e-6)]
    return problems


def test_the_formulas_document_worked_numbers_follow_from_the_papers():
    doc = pytest.importorskip("tools.dev.newborn_model_formulas", reason="the formulas generator is not in this checkout")
    assert not _document_mismatches(doc.render(), adapter.independent_numbers())


def test_a_changed_number_in_the_formulas_document_is_caught():
    doc = pytest.importorskip("tools.dev.newborn_model_formulas", reason="the formulas generator is not in this checkout")
    text, mine = doc.render(), adapter.independent_numbers()
    printed = _bold_numbers(re.split(r"\n### F\d+\. ", text)[4])                   # F4: the two gains
    assert len(printed) == 2
    changed = text.replace(f"**{printed[0]:.3f}**", f"**{printed[0] * 1.01:.3f}**", 1)    # one percent off
    assert changed != text
    assert any(p.startswith("F4") for p in _document_mismatches(changed, mine))


# --------------------------------------------------------------------------------------------------------------------
# the harness must catch a slip put into the model
# --------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def slipped(monkeypatch):
    """Put one slip into the model, clear its cached result, and give the cache back clean afterwards."""
    def put(name, replacement):
        monkeypatch.setattr(nm, name, replacement)
        nm.run.cache_clear()
    yield put
    nm.run.cache_clear()


def _threshold_without_the_panel_rerun(delta_q, delta_c, *, panel_level_cost=0.0):
    """The break-even price without the (1 + q_fail) factor: the panel's re-run after a failed sample is forgotten."""
    out = {}
    for name, lam in (("base", nm.val("wtp")), *((f"{int(t):d}", t) for t in nm.THRESHOLDS)):
        nmb = lam * delta_q - delta_c
        out[name] = {"lambda": lam, "nmb": nmb, "ceiling": nmb / nm.N, "price": (nmb - nm.N * panel_level_cost) / nm.N}
    return out


def _slip_the_threshold(put):
    put("thresholds_for", _threshold_without_the_panel_rerun)


def _slip_the_panel_adds_no_false_positives(put):
    real = nm.group_counts
    put("group_counts", lambda: {**real(), "f_g": 0.0})     # the either rule then has MS/MS's 376 alone: the failure mode of reading the overlap as complete


def _slip_one_input(put, key, value):
    modified = tuple(dataclasses.replace(i, value=value) if i.key == key else i for i in nm.inputs())
    put("inputs", lambda: modified)


SLIPS = [
    # (what slipped, how to put it in, the key that must be flagged, its verdict, whether a typed constant then differs from the oracle's)
    ("the threshold forgets the panel re-run", _slip_the_threshold, "c_star", oracle.MISMATCH, False),
    ("the panel adds no false positives to the either rule", _slip_the_panel_adds_no_false_positives, "rules.either.false_positives_per_100k", oracle.OFF_DERIVED, False),
    ("the classic first-month mortalities are swapped", lambda put: _slip_one_input(put, "mortality_classic", (0.26, 0.08)), "bessey.classic.quality_factor_early", oracle.MISMATCH, True),
    ("a panel false-positive count typed as 8 for 7", lambda put: _slip_one_input(put, "group_panel_fp_tn", (8, 29_424)), "rules.panel.false_positives_per_100k", oracle.VIOLATES_BOUND, True),
]


@pytest.mark.parametrize(("name", "put_in", "key", "verdict", "constant_differs"), SLIPS, ids=[s[0] for s in SLIPS])
def test_a_slip_in_the_model_is_flagged_by_the_oracle(slipped, name, put_in, key, verdict, constant_differs):
    assert not _constants_that_differ()
    put_in(slipped)
    flagged = [f for _label, f in _non_passing(adapter.claim_sets())]
    hits = [f for f in flagged if f.key.endswith(key) and f.verdict == verdict]
    assert hits, f"{name}: no {verdict} finding on {key}; got {sorted({(f.key, f.verdict) for f in flagged})[:8]}"
    assert bool(_constants_that_differ()) is constant_differs, name
