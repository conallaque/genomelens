# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A16 (2026-11-23; route 08): a published model rebuilt through the cohort solver, against what its source prints.

DARTH's Sick-Sicker introductory tutorial (Alarid-Escudero et al., Med Decis Making 2023;43(1):3-20, PMID 35770931, read in full from
PubMed Central, PMC9742144) prints a four-state model's cohort trace, costs, QALYs and incremental analysis. `econ.audit.published_models`
rebuilds it from the printed inputs through `econ.methods.cohort_solver`; the ledger (`data/validation/outcome_targets.json`) records
the comparison. This file holds the TARGETS apart from the ledger, typed here from the paper, so that a ledger edited to flatter the model
would disagree with them, and it pins the result as found, including the one that missed.

A reproduction is verification (D-031): it shows the solver computes what the source's code computes. It says nothing about the source's
parameters and it is not an external validation. Nothing is tuned toward a target.
"""
from __future__ import annotations

from decimal import ROUND_HALF_UP, Decimal

import pytest

from econ.audit import outcome_targets as ot
from econ.audit import published_models as pm
from econ.methods import cohort_solver as cs
from econ.qualification import validation_record as vr

# Table 3 (cycles 0 to 5, strategies SoC and A: the same matrix), Tables 4 and 5, as printed.
TABLE_3 = [(1.000, 0.000, 0.000, 0.000), (0.859, 0.139, 0.000, 0.002), (0.792, 0.189, 0.014, 0.005),
           (0.755, 0.206, 0.032, 0.008), (0.729, 0.208, 0.052, 0.011), (0.707, 0.206, 0.072, 0.015)]
COST = {"Standard of care": 151_580, "Strategy A": 284_805, "Strategy B": 259_100, "Strategy AB": 378_875}
QALY = {"Standard of care": 20.711, "Strategy A": 21.499, "Strategy B": 22.184, "Strategy AB": 23.137}
INCREMENTS = {"Strategy B": ("Standard of care", 107_521, 1.473, 72_988), "Strategy AB": ("Strategy B", 119_775, 0.952, 125_764)}
DOMINATED = {"Strategy A"}


def printed(x: float, places: int) -> Decimal:
    """What a table prints: half away from zero, at the stated number of decimals (Decimal, so no float artifacts)."""
    return Decimal(repr(x)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def d(x) -> Decimal:
    return Decimal(repr(x))


def test_the_papers_code_inputs_reproduce_every_printed_number():
    r = pm.sick_sicker_intro(c_trtB=13_000.0)
    for name in pm.SICK_SICKER_STRATEGIES:
        assert printed(r["strategies"][name]["cost"], 0) == d(COST[name]).quantize(Decimal(1)), name
        assert printed(r["strategies"][name]["qaly"], 3) == d(QALY[name]), name
    for name in ("Standard of care", "Strategy A"):
        for t, row in enumerate(TABLE_3):
            assert [printed(float(x), 3) for x in r["traces"][name][t]] == [d(v) for v in row], (name, t)
    inc = {row["strategy"]: row for row in r["incremental"]["increments"]}
    assert set(inc) == set(INCREMENTS)
    for name, (vs, cost, qaly, icer) in INCREMENTS.items():
        assert inc[name]["vs"] == vs
        assert printed(inc[name]["cost"], 0) == d(cost).quantize(Decimal(1)), name
        assert printed(inc[name]["qaly"], 3) == d(qaly), name
        assert printed(inc[name]["icer"], 0) == d(icer).quantize(Decimal(1)), name
    assert {n for n, s in r["incremental"]["status"].items() if s == "D"} == DOMINATED
    assert r["conservation_error"] < 1e-13


def test_table_2_as_printed_does_not_reproduce_the_costs_that_depend_on_treatment_b():
    """Table 2 prints treatment B at $12,000; the prose and the code say $13,000. Read as printed, the model misses exactly the
    four printed numbers that depend on that input and no others: recorded as found, not adjusted."""
    r = pm.sick_sicker_intro(c_trtB=12_000.0)
    wrong = []
    for name in pm.SICK_SICKER_STRATEGIES:
        if printed(r["strategies"][name]["cost"], 0) != d(COST[name]).quantize(Decimal(1)):
            wrong.append(f"{name}: total cost")
        assert printed(r["strategies"][name]["qaly"], 3) == d(QALY[name]), name           # effects do not depend on a cost
    inc = {row["strategy"]: row for row in r["incremental"]["increments"]}
    for name, (_vs, cost, qaly, icer) in INCREMENTS.items():
        if printed(inc[name]["cost"], 0) != d(cost).quantize(Decimal(1)):
            wrong.append(f"{name}: incremental cost")
        assert printed(inc[name]["qaly"], 3) == d(qaly)
        if printed(inc[name]["icer"], 0) != d(icer).quantize(Decimal(1)):
            wrong.append(f"{name}: ICER")
    assert sorted(wrong) == sorted(["Strategy AB: total cost", "Strategy B: incremental cost", "Strategy B: ICER", "Strategy B: total cost"])
    # the AB-against-B increment holds either way: both arms pay for treatment B, so its price cancels
    assert printed(inc["Strategy AB"]["cost"], 0) == d(119_775).quantize(Decimal(1))
    assert abs(r["strategies"]["Strategy B"]["cost"] - 259_100) == pytest.approx(9_981, abs=1.0)        # 12,000 against 13,000, discounted


def test_the_ledger_records_both_readings_as_found():
    by = {e["id"]: e for e in ot.load()}
    a, b = by["darth_sick_sicker_intro_table2_as_printed"], by["darth_sick_sicker_intro_prose_and_code_inputs"]
    assert (a["result"], b["result"]) == (ot.MISS, ot.PASS)
    assert a["kind"] == b["kind"] == ot.VERIFICATION and a["independent"] is False and b["independent"] is False
    assert (a["observed"]["checked"], a["observed"]["matched"]) == (66, 62)
    assert (b["observed"]["checked"], b["observed"]["matched"]) == (66, 66) and b["observed"]["mismatches"] == []
    assert sorted(m["quantity"] for m in a["observed"]["mismatches"]) == sorted([
        "Strategy B: total cost", "Strategy AB: total cost", "Strategy B against Standard of care: incremental cost",
        "Strategy B against Standard of care: ICER"])
    assert a["quantity"]["args"] == {"c_trtB": 12000.0} and b["quantity"]["args"] == {"c_trtB": 13000.0}
    for e in (a, b):                                                                      # the targets in the ledger are the paper's
        t = e["target"]["printed"]
        assert t["cost"] == COST and t["qaly"] == QALY and t["trace"]["Standard of care"] == [list(r) for r in TABLE_3]
        assert [(i["strategy"], i["vs"], i["cost"], i["qaly"], i["icer"]) for i in t["incremental"]] == [
            (n, v, c, q, i) for n, (v, c, q, i) in INCREMENTS.items()]
        assert {n for n, s in t["status"].items() if s == "D"} == DOMINATED


def test_nothing_was_counted_as_a_validation():
    """A reproduction is verification (D-031): neither entry is a validation, and `research_grade.VALIDATIONS` stays empty."""
    from econ.audit import research_grade as rg
    assert dict(rg.VALIDATIONS) == {}
    assert ot.research_grade_validations() == {} or all(e["kind"] == ot.CROSS_VALIDITY for e in ot.research_grade_validations().values())
    assert ot.record_counts()["externally_validated_against_observed_outcomes"] == 0


def test_the_validation_record_counts_the_pass_and_names_the_miss():
    b = vr.build()
    assert b["counts"]["reproduced_against_source_outputs"] == 2                         # the HFE model and this one; the miss is not counted
    s = b["statement"]
    assert s.startswith("Two models reproduce their sources' printed outputs (HFE C282Y, de Graaff 2017; the DARTH Sick-Sicker introductory "
                        "tutorial")
    # A20 (2026-11-24): the pediatric TP53 model run on Kunst 2022's own inputs joins the three DARTH misses, a fourth recorded as found
    assert "Four comparisons of a rebuilt model with its source did not reproduce every printed number and are recorded as found" in s
    assert "with Table 2's treatment B cost as printed" in s and "the first-cycle matrix its text prints does not" in s
    assert "No model has been externally validated" in s


# ── the recomputation is not vacuous ────────────────────────────────────────────────────────────────────────────────────
def _entry(eid: str) -> dict:
    return next(e for e in ot.load() if e["id"] == eid)


def test_a_model_that_drops_the_within_cycle_correction_would_miss(monkeypatch):
    """The pass is not a tautology: with the weights replaced by ones the same inputs no longer reproduce the printed costs."""
    import numpy as np
    monkeypatch.setattr(cs, "within_cycle_weights", lambda n, method: np.ones(n + 1))
    fresh = ot.recompute(_entry("darth_sick_sicker_intro_prose_and_code_inputs"))
    assert fresh["result"] == ot.MISS and fresh["observed"]["matched"] < fresh["observed"]["checked"]


def test_a_model_that_forgets_to_discount_would_miss(monkeypatch):
    import numpy as np
    monkeypatch.setattr(cs, "discount_factors", lambda n, rate, cycle_length=1.0: np.ones(n + 1))
    assert ot.recompute(_entry("darth_sick_sicker_intro_prose_and_code_inputs"))["result"] == ot.MISS


def test_a_one_cent_change_in_a_printed_input_is_seen_at_the_printed_precision():
    base = ot.recompute(_entry("darth_sick_sicker_intro_prose_and_code_inputs"))
    assert base["result"] == ot.PASS
    shifted = ot.recompute({**_entry("darth_sick_sicker_intro_prose_and_code_inputs"),
                            "quantity": {"function": "econ.audit.outcome_targets:darth_sick_sicker_intro", "args": {"c_trtB": 13_010.0}}})
    assert shifted["result"] == ot.MISS                                                   # $10 a year on treatment B moves a printed dollar


def test_an_unknown_input_is_refused():
    with pytest.raises(ValueError, match="unknown Sick-Sicker input"):
        pm.sick_sicker_intro(c_trtb=1.0)


# ── the incremental analysis, on cases with known answers ──────────────────────────────────────────────────────────────────
def test_strong_dominance_extended_dominance_and_icers_on_cases_worked_by_hand():
    a = pm.incremental_analysis({"S0": {"cost": 0.0, "qaly": 0.0}, "S1": {"cost": 100.0, "qaly": 0.1}, "S2": {"cost": 200.0, "qaly": 1.0}})
    assert a["status"] == {"S0": "ND", "S1": "D", "S2": "ND"} and a["frontier"] == ["S0", "S2"]      # S1's ICER of 1000 beats S2's 200
    assert [(r["strategy"], r["vs"], r["cost"], r["qaly"], r["icer"]) for r in a["increments"]] == [("S2", "S0", 200.0, 1.0, 200.0)]
    b = pm.incremental_analysis({"X": {"cost": 10.0, "qaly": 1.0}, "Y": {"cost": 20.0, "qaly": 0.9}, "Z": {"cost": 30.0, "qaly": 2.0}})
    assert b["status"] == {"X": "ND", "Y": "D", "Z": "ND"}                                 # Y costs more and does less than X
    c = pm.incremental_analysis({"A": {"cost": 0.0, "qaly": 0.0}, "B": {"cost": 100.0, "qaly": 1.0}, "C": {"cost": 400.0, "qaly": 2.0}})
    assert c["frontier"] == ["A", "B", "C"] and [round(r["icer"]) for r in c["increments"]] == [100, 300]


def test_round_to_rounds_half_away_from_zero_as_a_printed_table_does():
    assert pm.round_to(2.5, 0) == 3.0 and pm.round_to(-2.5, 0) == -3.0 and pm.round_to(0.125, 2) == 0.13
    assert pm.round_to(284_804.51, 0) == 284_805.0 and pm.round_to(107_520.54, 0) == 107_521.0


# ── DARTH Sick-Sicker, time-dependent (the second tutorial) ────────────────────────────────────────────────────────────
# Targets typed from the paper (PMID 36112849; PMC9844995): Table 3, and the first-cycle matrix the text prints, in R's digits.
TD_COST = {"Standard of care": 116_374, "Strategy A": 218_789, "Strategy B": 202_536, "Strategy AB": 296_300}
TD_QALY = {"Standard of care": 18.879, "Strategy A": 19.636, "Strategy B": 20.199, "Strategy AB": 21.097}
TD_INCREMENTS = {"Strategy B": ("Standard of care", 86_162, 1.320, 65_288), "Strategy AB": ("Strategy B", 93_764, 0.898, 104_461)}
TD_MATRIX = {("H", "H"): "0.8491385", ("H", "S1"): "0.1498480", ("H", "D"): "0.001013486", ("S1", "H"): "0.4984813",
             ("S1", "S1"): "0.3938002", ("S1", "S2"): "0.1046811", ("S1", "D"): "0.003037378", ("S2", "S2"): "0.9899112",
             ("S2", "D"): "0.010088764"}


def matrix_matches(first) -> dict[tuple[str, str], bool]:
    S = pm.SICK_SICKER_STATES
    return {k: printed(float(first[S.index(k[0])][S.index(k[1])]), len(s.split(".")[1])) == Decimal(s) for k, s in TD_MATRIX.items()}


def test_every_number_of_the_second_tutorials_table_3_is_reproduced_with_the_prose_inputs():
    r = pm.sick_sicker_time_dependent(c_trtB=13_000.0)
    for name in pm.SICK_SICKER_STRATEGIES:
        assert printed(r["strategies"][name]["cost"], 0) == d(TD_COST[name]).quantize(Decimal(1)), name
        assert printed(r["strategies"][name]["qaly"], 3) == d(TD_QALY[name]), name
    inc = {row["strategy"]: row for row in r["incremental"]["increments"]}
    for name, (vs, cost, qaly, icer) in TD_INCREMENTS.items():
        assert inc[name]["vs"] == vs
        assert printed(inc[name]["cost"], 0) == d(cost).quantize(Decimal(1)), name
        assert printed(inc[name]["qaly"], 3) == d(qaly), name
        assert printed(inc[name]["icer"], 0) == d(icer).quantize(Decimal(1)), name
    assert {n for n, s in r["incremental"]["status"].items() if s == "D"} == DOMINATED
    assert r["conservation_error"] < 1e-13


def test_the_four_mortality_entries_of_the_printed_matrix_agree_so_the_life_table_is_the_papers():
    ok = matrix_matches(pm.sick_sicker_time_dependent()["first_matrix_soc"])
    assert [k for k, v in ok.items() if v and k[1] == "D"] == [("H", "D"), ("S1", "D"), ("S2", "D")]
    assert ok[("S2", "S2")]
    assert sorted(k for k, v in ok.items() if not v) == sorted([("H", "H"), ("H", "S1"), ("S1", "H"), ("S1", "S1"), ("S1", "S2")])


def test_the_printed_matrix_is_what_reading_the_rates_as_probabilities_gives_and_table_3_is_not():
    """The text's matrix and the paper's Table 3 cannot both come from one parameterization. Reading the annual rates 0.15, 0.5 and
    0.105 as per-cycle probabilities reproduces all nine printed matrix entries; converting them as the introductory tutorial does
    reproduces Table 3. Neither reading is chosen to pass: both are computed, and the ledger records the first as the model."""
    diag = pm.sick_sicker_time_dependent(read_rates_as_probabilities=True, c_trtB=13_000.0)
    assert all(matrix_matches(diag["first_matrix_soc"]).values())
    assert printed(diag["strategies"]["Standard of care"]["cost"], 0) != Decimal(TD_COST["Standard of care"])
    assert printed(diag["strategies"]["Standard of care"]["qaly"], 3) == Decimal("19.142")
    assert pm.sick_sicker_time_dependent(c_trtB=13_000.0)["strategies"]["Standard of care"]["qaly"] == pytest.approx(18.8792, abs=1e-4)


def test_table_2_as_printed_misses_the_four_costs_that_depend_on_treatment_b_in_the_second_tutorial_too():
    r = pm.sick_sicker_time_dependent(c_trtB=12_000.0)
    wrong = [n for n in pm.SICK_SICKER_STRATEGIES if printed(r["strategies"][n]["cost"], 0) != d(TD_COST[n]).quantize(Decimal(1))]
    assert wrong == ["Strategy B", "Strategy AB"]
    inc = {row["strategy"]: row for row in r["incremental"]["increments"]}
    assert printed(inc["Strategy B"]["icer"], 0) != Decimal(65_288) and printed(inc["Strategy AB"]["icer"], 0) == Decimal(104_461)


def test_the_ledger_records_the_second_tutorial_as_found():
    by = {e["id"]: e for e in ot.load()}
    a, b = by["darth_sick_sicker_time_dependent_table2_as_printed"], by["darth_sick_sicker_time_dependent_prose_inputs"]
    assert (a["result"], b["result"]) == (ot.MISS, ot.MISS)                           # the strict rule: every printed number
    assert (a["observed"]["checked"], a["observed"]["matched"]) == (27, 18) and (b["observed"]["checked"], b["observed"]["matched"]) == (27, 22)
    assert sorted(m["quantity"] for m in b["observed"]["mismatches"]) == sorted(
        f"first-cycle transition probability {s} to {t}" for s, t in (("H", "H"), ("H", "S1"), ("S1", "H"), ("S1", "S1"), ("S1", "S2")))
    assert b["observed"]["dominated"] == ["Strategy A"]
    for e in (a, b):
        t = e["target"]["printed"]
        assert t["cost"] == TD_COST and t["qaly"] == TD_QALY
        assert {(s, k): v for s, row in t["first_matrix"].items() for k, v in row.items()} == TD_MATRIX
    assert b["miss_name"] and "first-cycle matrix" in b["miss_name"]


def test_the_corrected_pmid_of_the_second_tutorial_is_the_one_recorded_everywhere_it_is_cited():
    """`data/PROVENANCE.md`, the life-table provenance file and the registry's `cycle_correction` once gave PMID 35924564, which PubMed
    cannot resolve; the tutorial is PMID 36112849 (doi 10.1177/0272989X221121747, PMC9844995)."""
    import json
    from pathlib import Path

    from econ.parameters import params as ep
    root = Path(__file__).resolve().parents[2]
    assert "36112849" in ep.PARAMS["cycle_correction"].citation and "35924564" not in ep.PARAMS["cycle_correction"].citation
    assert "35924564" not in (root / "data/PROVENANCE.md").read_text(encoding="utf-8")
    prov = json.loads((root / "data/econ/us_life_table.provenance.json").read_text(encoding="utf-8"))
    assert "36112849" in prov["method_reference"] and "35924564" not in prov["method_reference"]
