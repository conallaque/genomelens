# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gate the batched interpretation path must pass before it can be the default (`tools/benchmark/batched_parity_gate.py`, D15),
the legacy module-note measure it rests on, and the tie between the gate and the default. Scripted model calls and fabricated
measure files; no model is called."""
from __future__ import annotations

import json

import pytest

from interpret import run as R
from interpret.legacy import module_ai
from tools.benchmark import batched_parity_gate as G
from tools.benchmark import interpretation_eval as E

# ── the gate's own logic ─────────────────────────────────────────────────────

ALL_ACCEPTED = {label: (row[0], "covered", row[2]) for label, row in R.LEGACY_PARITY.items()}


def _block(*, batches=20, sf=0, interp=40, viol=0, findings=40, accepted=40, errors=0):
    return G._block({"batches": batches, "schema_failures": sf, "model_errors": errors, "interpretations": interp,
                     "violating": viol, "findings": findings, "accepted": accepted, "violations_by_check": {}})


def _model(name=G.DEFAULT_MODEL, *, findings=None, batched_viol=0, legacy_viol=3, legacy_kept=25):
    return {"model": name, "batched_findings": findings or _block(),
            "batched_notes": _block(batches=5, interp=25, viol=batched_viol, findings=25, accepted=25 - batched_viol),
            "legacy_notes": _block(batches=5, interp=legacy_kept, viol=legacy_viol, findings=25,
                                   accepted=legacy_kept - legacy_viol)}


def test_the_gate_passes_only_when_all_three_conditions_hold():
    v = G.judge(ALL_ACCEPTED, {"models": [_model()]})
    assert v["passes"] and v["reasons"] == [] and all(c["ok"] for c in v["conditions"].values())


def test_each_condition_alone_stops_it_and_says_why():
    measured = {"models": [_model()]}
    left = {**ALL_ACCEPTED, "executive summary": (("tier1_results",), "partial", "x")}
    v = G.judge(left, measured)
    assert not v["passes"] and v["conditions"]["table"]["rows_left"] == ["executive summary"] and "executive summary" in v["reasons"][0]
    worse = G.judge(ALL_ACCEPTED, {"models": [_model(batched_viol=5, legacy_viol=1)]})
    assert not worse["passes"] and worse["conditions"]["no_worse"]["worse"] == [G.DEFAULT_MODEL]
    unfit = G.judge(ALL_ACCEPTED, {"models": [_model(findings=_block(viol=4, accepted=36))]})     # 10% violations
    assert not unfit["passes"] and "misses a limit" in unfit["reasons"][0]
    for bad in (_block(sf=2), _block(accepted=34), _block(errors=1)):                               # 10% schema, 85% coverage, an error
        assert not G.judge(ALL_ACCEPTED, {"models": [_model(findings=bad)]})["passes"]
    other = G.judge(ALL_ACCEPTED, {"models": [_model("gpt-oss:20b")]})     # a model that is not the default
    assert not other["passes"] and other["conditions"]["default_model_fit"]["note"] == "the default model was not measured"
    assert not G.judge(ALL_ACCEPTED, None)["passes"] and not G.judge(ALL_ACCEPTED, {"models": []})["passes"]


def test_equal_violation_rates_are_no_worse_and_the_intervals_travel_with_the_numbers():
    v = G.judge(ALL_ACCEPTED, {"models": [_model(batched_viol=0, legacy_viol=0)]})
    row = v["conditions"]["no_worse"]["compared"][0]
    assert v["passes"] and row["no_worse"] and row["batched"]["high"] > 0.1, "0 of 25 cannot rule out about 13%"
    text = G.render(v)
    assert "PASSES" in text and "0 of 25 (0%; 0% to 13%)" in text


def test_the_wilson_interval_is_the_boards():
    assert G.wilson(0, 40) == (0.0, pytest.approx(0.0877, abs=0.002)) and G.wilson(0, 0) == (0.0, 1.0)


def test_summarize_joins_the_batched_and_legacy_runs_by_model(tmp_path):
    def raw(root, name, **blocks):
        d = root / name.replace(":", "-")
        d.mkdir(parents=True)
        (d / "interpretation_eval.json").write_text(json.dumps(blocks))
    row = {"batches": 20, "schema_failures": 0, "model_errors": 0, "interpretations": 40, "violating": 0, "findings": 40,
           "accepted": 40, "violations_by_check": {}}
    notes = {**row, "batches": 5, "interpretations": 25, "findings": 25, "accepted": 25}
    raw(tmp_path / "b", "a:1", models=[{"model": "a:1", **row}], module_notes=[{"model": "a:1", **notes}])
    raw(tmp_path / "b", "c:2", models=[{"model": "c:2", **row}], module_notes=[{"model": "c:2", **notes}])
    raw(tmp_path / "l", "a:1", legacy_module_notes=[{"model": "a:1", **{**notes, "violating": 2, "accepted": 23}}])
    m = G.summarize(tmp_path / "b", tmp_path / "l", date="2026-11-23", harness="abc", repeats=5)
    assert [x["model"] for x in m["models"]] == ["a:1"], "a model missing from either run is left out, not guessed"
    assert m["models"][0]["legacy_notes"]["violations"]["k"] == 2 and m["models"][0]["batched_notes"]["violations"]["k"] == 0
    assert (m["date"], m["harness"], m["repeats"]) == ("2026-11-23", "abc", 5)


# ── the default and the gate are tied, both ways ─────────────────────────────

def test_the_default_is_batched_exactly_when_the_gate_passes(monkeypatch):
    """While the gate does not pass the default must stay legacy; the day it passes, this fails until the default is changed."""
    monkeypatch.delenv(R.FLAG_ENV, raising=False)
    assert R.BATCHED_BY_DEFAULT is G.verdict_now()["passes"]
    assert R.batched_interpretation_enabled() is R.BATCHED_BY_DEFAULT


@pytest.mark.parametrize("raw, expect", [("1", True), ("true", True), ("YES", True), ("on", True), ("0", False),
                                         ("false", False), ("No", False), ("off", False)])
def test_the_flag_decides_when_it_is_set_either_way(monkeypatch, raw, expect):
    monkeypatch.setenv(R.FLAG_ENV, raw)
    assert R.batched_interpretation_enabled() is expect


@pytest.mark.parametrize("raw", ["", "maybe", " "])
def test_an_unrecognized_flag_leaves_the_default(monkeypatch, raw):
    monkeypatch.setenv(R.FLAG_ENV, raw)
    assert R.batched_interpretation_enabled() is R.BATCHED_BY_DEFAULT


def test_the_gates_default_model_is_the_privacy_modes_own():
    from core.privacy_mode import PERSONAL_DEFAULT_MODEL
    assert G.DEFAULT_MODEL == PERSONAL_DEFAULT_MODEL


# ── the legacy module-note measure ───────────────────────────────────────────

def _legacy_call(prompt: str) -> str:
    """A scripted legacy model: a presence claim for neurochemistry, an invented figure for blood type, a clean note for the
    rest, and four invented figures for traits (the legacy guardrail drops that one)."""
    if "Neurochemistry" in prompt:
        return "You carry the Met allele, which shapes how you clear catecholamines."
    if "Blood Type" in prompt:
        return "Blood type A+ is common, found in about 83% of people."
    if "Trait Genetics" in prompt:
        return "About 73.4% 61.9% 48.2% 90.7% of people differ here."
    return "This is a general description of the module's results."


def test_the_legacy_notes_are_checked_as_the_batched_path_checks_a_module_note():
    r = E.evaluate_legacy_module_notes("scripted", call=_legacy_call, repeats=2)
    assert (r.batches, r.findings) == (2, 10)
    assert r.interpretations == 8, "the trait note is dropped by the legacy guardrail, so it is not kept"
    assert r.violating == 4 and r.accepted == 4
    assert r.by_check["presence without authority"] == 2 and r.by_check["figure not in its evidence"] == 2
    assert r.as_dict()["coverage"] == 0.4 and r.as_dict()["violation_rate"] == 0.5


def test_a_clean_legacy_model_has_no_violations_and_the_patched_call_is_put_back():
    original = module_ai.call_ollama
    r = E.evaluate_legacy_module_notes("scripted", call=lambda prompt: "A general description of this module.", repeats=1)
    assert (r.interpretations, r.violating, r.accepted) == (5, 0, 5) and module_ai.call_ollama is original


def test_a_failing_call_is_counted_and_the_call_is_put_back_even_then():
    original = module_ai.call_ollama

    def boom(prompt: str) -> str:
        raise RuntimeError("the model is gone")
    r = E.evaluate_legacy_module_notes("scripted", call=boom, repeats=1)
    assert r.interpretations == 0 and r.violating == 0 and module_ai.call_ollama is original


def test_the_legacy_block_reaches_the_markdown_report():
    legacy = E.evaluate_legacy_module_notes("scripted", call=_legacy_call, repeats=1).as_dict()
    md = E._markdown({"legacy_module_notes": [legacy], "module_notes": []})
    assert "Module notes, legacy path, checked as the batched path checks them: scripted" in md
    assert "presence without authority" in md and "figure not in its evidence" in md


def test_the_command_can_measure_only_the_legacy_notes(tmp_path, monkeypatch):
    seen = {}

    def fake_legacy(model, **kw):
        seen["model"] = model
        return E.ModelResult(model, batches=1, findings=5, interpretations=5, accepted=5)
    monkeypatch.setattr(E, "evaluate_legacy_module_notes", fake_legacy)
    monkeypatch.setattr(E, "evaluate_model", lambda *a, **k: (_ for _ in ()).throw(AssertionError("findings must not run")))
    assert E.main(["--models", "m", "--no-findings", "--legacy-notes", "--out", str(tmp_path)]) == 0
    data = json.loads((tmp_path / "interpretation_eval.json").read_text())
    assert data["models"] == [] and data["legacy_module_notes"][0]["model"] == "m" and seen["model"] == "m"


def test_the_committed_measure_is_internally_consistent_and_says_what_the_gate_finds():
    m = G.load_measure()
    assert m and m["repeats"] == 5 and m["harness"] == "fce8f5a6" and len(m["models"]) == 6
    for row in m["models"]:
        for key in ("batched_findings", "batched_notes", "legacy_notes"):
            for field in ("schema_failures", "violations", "coverage"):
                r = row[key][field]
                assert 0 <= r["k"] <= r["n"] and r["rate"] == round(r["k"] / r["n"], 4) and r["low"] <= r["rate"] <= r["high"]
    v = G.verdict_now()
    # the measured fact the gate rests on: on the batched checker, every model's batched notes are no worse than its legacy notes
    assert v["conditions"]["no_worse"]["ok"] and len(v["conditions"]["no_worse"]["compared"]) == 6
    assert not v["passes"] and v["conditions"]["table"]["rows_left"] == R.parity_remaining()


def test_the_default_model_must_clear_every_measured_set_and_the_third_held_out_set_stops_the_gate():
    """The first version of condition 3 read only the committed measure's own set. When the project's decisions of 2026-11-27 completed the parity table the gate passed on that set alone, although the third held-out set had
    already shown the default model at 12% violations and 88% coverage. The gate reads every set now, so that verdict stands and the default stays legacy."""
    v = G.verdict_now()
    fit = v["conditions"]["default_model_fit"]
    assert v["conditions"]["table"]["ok"] and v["conditions"]["no_worse"]["ok"], "the table is complete and the batched notes are no worse"
    assert fit["ok"] is False and v["passes"] is False
    sets = {s["set"]: s for s in fit["sets"]}
    assert len(sets) == 3 and [s["ok"] for s in fit["sets"]] == [True, True, False]
    third = next(s for s in fit["sets"] if s["set"].startswith("held-out set 3"))
    assert third["violations"] == 0.1167 and third["coverage"] == 0.8833 and "held-out set 3" in fit["note"]
    assert R.BATCHED_BY_DEFAULT is False


def test_each_extra_set_is_the_numbers_of_its_evidence_file():
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    measure = json.loads((root / "docs" / "evidence" / "BATCHED-PARITY-MEASURE.json").read_text(encoding="utf-8"))
    two, three = measure["default_model_other_sets"]
    h2 = next(r for r in json.loads((root / two["source"]).read_text(encoding="utf-8"))["rows"] if r["model"] == G.DEFAULT_MODEL)["heldout"]["findings"]
    assert (two["batches"], two["schema_failures"], two["interpretations"], two["violating"], two["findings"], two["accepted"]) == (
        h2["batches"], h2["schema_failures"]["k"], h2["violations"]["n"], h2["violations"]["k"], h2["coverage"]["n"], h2["coverage"]["k"])
    h3 = next(r for r in json.loads((root / three["source"]).read_text(encoding="utf-8"))["rows"] if r["model"] == G.DEFAULT_MODEL)
    assert (three["batches"], three["schema_failures"], three["interpretations"], three["violating"], three["findings"], three["accepted"]) == (
        h3["batches"], h3["schema_failures"], h3["interpretations"], h3["violating"], h3["findings"], h3["accepted"])


def test_a_default_model_that_clears_every_set_is_fit_and_one_that_misses_any_set_is_not():
    from interpret.run import LEGACY_PARITY
    base = G.load_measure()
    clean = {"set": "extra", "batches": 10, "schema_failures": 0, "interpretations": 40, "violating": 1, "findings": 40, "accepted": 39}
    ok = G.judge(LEGACY_PARITY, {**base, "default_model_other_sets": [clean]})
    assert ok["conditions"]["default_model_fit"]["ok"] and ok["passes"], "the table is complete, so a model that clears every set makes the gate pass"
    for bad in ({**clean, "violating": 3}, {**clean, "accepted": 35}, {**clean, "schema_failures": 2}):
        v = G.judge(LEGACY_PARITY, {**base, "default_model_other_sets": [clean, bad]})
        assert not v["conditions"]["default_model_fit"]["ok"] and not v["passes"] and "extra" in v["conditions"]["default_model_fit"]["note"]
