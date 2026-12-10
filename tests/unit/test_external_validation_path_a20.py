# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A20 (2026-11-24): the path from verification to external validation for the ten pediatric models without a reproduction.

`data/pediatric_registry/validation_comparators.json` gives each of ten models a `path` record: the rung it has reached, the next
rung, what a fresh search found, what is missing and what the author could supply. The one check that could be run in a source's
configuration is a ledger entry (`tp53_on_preempt_inputs`). These tests pin three things: that the records are complete and say
only what the ledger holds, that the ledger entry is recomputed (not typed) and cannot be mistaken for a validation, and that the
recomputation is not vacuous (a different model, or a different setting, gives a different result). Synthetic and published
figures only.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from econ.audit import outcome_targets as ot
from econ.audit import research_grade as rg
from econ.qualification import grade_labels as GL
from econ.qualification import validation_record as vr

TEN = {"apc", "cpvt", "glut1", "long_qt", "neonatal_diabetes", "retinoblastoma", "stickler", "tp53", "tsc", "vhl"}
FIELDS = ("rung_reached", "ledger_entry", "next_rung", "searched", "found_not_usable", "missing", "owner_could_supply")
ROOT = Path(__file__).resolve().parents[2]
PAYWALLED = ROOT / "docs" / "research" / "pediatric" / "PAYWALLED_REQUESTS.md"
ENTRY = "tp53_on_preempt_inputs"


def _doc() -> dict:
    return __import__("json").loads(GL.COMPARATORS.read_text(encoding="utf-8"))


def _paths() -> dict:
    return {m: e["path"] for m, e in _doc()["models"].items() if "path" in e}


def _texts(rec: dict) -> list[str]:
    return [str(rec[k]) for k in ("searched", "missing", "owner_could_supply", "rung_reached")] + list(rec["found_not_usable"])


def _entry() -> dict:
    return next(e for e in ot.load() if e["id"] == ENTRY)


# ── the records are complete, and say only what the ledger holds ─────────────────────────────────────────────────────────────
def test_exactly_the_ten_models_have_a_path_and_each_is_complete():
    paths = _paths()
    assert set(paths) == TEN and set(_doc()["path_ladder"]["models"]) == TEN
    for m, rec in paths.items():
        assert all(k in rec for k in FIELDS), m
        assert rec["next_rung"] == "cross_validity", m
        assert rec["searched"].startswith("2026-11-24, PubMed"), m
        assert isinstance(rec["found_not_usable"], list) and rec["found_not_usable"], m
        assert rec["missing"].strip() and rec["owner_could_supply"].strip(), m


def test_the_ladder_names_four_rungs_and_puts_none_of_the_ten_above_the_first():
    text = _doc()["path_ladder"]["_what_this_is"]
    for rung in ("Rung 1, verification", "Rung 2, cross validity", "Rung 3, external validity", "Rung 4, predictive validity"):
        assert rung in text
    assert "None of the ten is above rung 1." in text
    for m, rec in _paths().items():
        assert rec["rung_reached"] in ("none", "verification (a recorded miss)"), m


def test_a_path_names_a_rung_only_when_the_ledger_holds_the_entry_for_it():
    ids = {e["id"] for e in ot.load()}
    for m, rec in _paths().items():
        if rec["rung_reached"] == "none":
            assert rec["ledger_entry"] == "", m
        else:
            assert rec["ledger_entry"] in ids, m
            assert rec["rung_reached"].startswith("verification"), m
    assert {m for m, rec in _paths().items() if rec["ledger_entry"]} == {"tp53"}


def test_the_text_obeys_the_comparator_ledgers_rules():
    """The rules `test_model_grade_labels` pins for the comparator and the reason: a PMID is a number, no dollar amount (it must trace to
    the payload; a source's figures belong in the ledger), and nothing reads as a validation."""
    claims = re.compile(r"(?<!not )(?<!externally )(?<!not externally )\bvalidated\b(?! against observed)", re.I)
    for m, rec in _paths().items():
        for t in _texts(rec):
            assert not re.search(r"\$\s?\d", t), (m, t[:80])
            assert not claims.search(t), (m, t[:80])
            for pmid in re.findall(r"PMIDs? ([^)\s;,]+)", t):
                assert pmid.isdigit(), (m, pmid)


def test_every_text_the_owner_is_asked_for_is_on_the_owners_list():
    """One list for the author (`PAYWALLED_REQUESTS.md`): each PMID a path asks him to supply, or names as missing, is on it."""
    listed = set(re.findall(r"PMID (\d{7,8})", PAYWALLED.read_text(encoding="utf-8")))
    for m, rec in _paths().items():
        for pmid in re.findall(r"\b(\d{7,8})\b", rec["owner_could_supply"]):
            assert pmid in listed, (m, pmid)


def test_the_grade_table_carries_the_path_for_the_ten_and_for_no_other_model():
    for r in GL.table():
        if r["level"] == GL.SCENARIO:
            continue
        has = "path" in (r["comparator"] or {})
        assert has == (r["model"] in TEN), r["model"]


# ── the one check that could be run: recomputed, a miss, and not a validation ───────────────────────────────────────────────
def test_the_tp53_entry_is_the_comparator_ledgers_cross_check_recomputed_and_recorded_as_a_miss():
    e = _entry()
    fresh = ot.recompute(e)
    assert fresh["result"] == e["result"] == ot.MISS
    obs = e["observed"]
    assert obs["deaths_averted"] == pytest.approx(15.42, abs=0.005) and obs["life_years"] == pytest.approx(407.0, abs=0.05)
    text = GL._comparators()["tp53"]["why_not_a_validation"]
    # the comparator ledger typed "+10.2%" and "+12.7%" and "-9.8%" on 2026-11-02; the ledger now computes them
    assert f"{obs['gap_deaths_averted']:+.1%}" in text and f"{obs['gap_life_years']:+.1%}" in text
    assert f"{obs['gap_life_years_at_the_models_own_later_cancer_factor']:+.1%}" in text


def test_the_miss_survives_the_printed_integers_rounding_for_life_years_but_not_for_deaths():
    """Stated, not hidden: against the favorable edge of each printed integer the deaths gap is inside 10% and the life-years gap is not."""
    obs = _entry()["observed"]
    assert abs(obs["gap_deaths_averted_at_the_printed_roundings_favorable_edge"]) < 0.10 < abs(obs["gap_deaths_averted"])
    assert abs(obs["gap_life_years_at_the_printed_roundings_favorable_edge"]) > 0.10


def test_the_entry_is_verification_not_cross_validity_and_cannot_enter_the_research_grade_ledger():
    e = _entry()
    assert e["kind"] == ot.VERIFICATION and e["independent"] is False and "research_grade_model" not in e
    assert ENTRY not in {v["id"] for v in ot.research_grade_validations().values()}
    assert dict(rg.VALIDATIONS) == {} and not any(g.validated for g in rg.grades().values())
    assert ot.record_counts()["externally_validated_against_observed_outcomes"] == 0


def test_the_miss_is_named_in_the_validation_record_and_not_counted_as_a_reproduction():
    b = vr.build()
    assert b["counts"]["reproduced_against_source_outputs"] == 2          # the HFE model and DARTH's introductory tutorial; a miss is not counted
    assert "Li-Fraumeni TP53 newborn screening (the pediatric model), run on Kunst 2022's own inputs" in b["statement"]
    assert "No model has been externally validated" in b["statement"]


# ── the recomputation is not vacuous ──────────────────────────────────────────────────────────────────────────────────────────
def _args(**over) -> dict:
    a = dict(_entry()["quantity"]["args"])
    a.update(over)
    return a


def _run(**over) -> dict:
    return ot.recompute({**_entry(), "quantity": {**_entry()["quantity"], "args": _args(**over)}})


def test_the_models_own_settings_would_give_a_different_answer():
    """Left at the model's own uptake, usual-care recognition and stage shift, the same function gives far fewer deaths averted: the
    settings are what make this a check of the model's arithmetic on the source's inputs, and they are the ledger's, not the test's."""
    own = _run(settings={})
    assert own["observed"]["deaths_averted"] < 0.5 * _entry()["observed"]["deaths_averted"]
    assert own["result"] == ot.MISS


def test_a_wider_tolerance_would_have_passed_it_so_the_tolerance_rule_is_what_decides():
    assert _run(rel=0.13)["result"] == ot.PASS and _run(rel=0.10)["result"] == ot.MISS
    # both printed outputs must be inside the tolerance: at 11% the deaths gap (10.2%) is inside and the life-years gap (12.7%) is not
    assert _run(rel=0.11)["result"] == ot.MISS


def test_the_recomputer_reads_deaths_and_life_years_from_the_models_own_function(monkeypatch):
    """A stand-in model that returns exactly the printed figures per carrier passes, and one that averts nothing misses by a hundred
    percent: the harness reads deaths from the call that sets remaining life to one year from age 0, and life-years from the other."""
    from econ.research import pediatric_models as pm
    base = pm.MODELS["tp53"][1]

    def exact(p):
        return (14 / 894 if p["years_lost_child_cancer_death"]["value"] == 1 else 361 / 894), 0.0

    monkeypatch.setitem(pm.MODELS, "tp53", (exact, base, 11))
    ok = _run()
    assert ok["result"] == ot.PASS and ok["observed"]["gap_deaths_averted"] == pytest.approx(0.0, abs=1e-3)
    monkeypatch.setitem(pm.MODELS, "tp53", (lambda p: (0.0, 0.0), base, 11))
    zero = _run()
    assert zero["result"] == ot.MISS and zero["observed"]["gap_deaths_averted"] == -1.0
