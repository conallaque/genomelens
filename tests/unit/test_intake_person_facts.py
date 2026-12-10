# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Person facts stated at intake: sex (--sex) and drugs about to be started
or already taken (--planned-drugs, --current-drugs). Synthetic inputs only;
no intake value is ever stored in the repository.

A stated sex fills in only what the DNA cannot say. A stated start is
exposure 1, now, where the source values the decision in people starting the
drug; a drug already taken is past that start, so its value now is not
calculated. The antidepressant row stays off this path pending its audit.
"""
from __future__ import annotations

import json

import pytest

from core.qc import SEX_NOT_DETERMINABLE
from econ import modeled_total as MT
from econ.value_of_information import _evidence_haircut
from pipeline import intake_drugs, resolve_stated_sex

KW = dict(wtp=100_000.0, horizon=10.0, rate=0.03, mcf=0.5,
          cost_per_exposure=0.0)


def _one(genes, key, **kw):
    rows = MT.decision_rows(set(genes), **KW, **kw)
    (r,) = [x for x in rows if x["decision"] == key]
    return r


# ── sex ─────────────────────────────────────────────────────────────────
def test_a_measured_sex_wins_and_a_conflict_is_logged():
    said = []
    qc = resolve_stated_sex({"inferred_sex": "male"}, "female", said.append)
    assert qc["inferred_sex"] == "male" and qc["sex_source"] == "measured"
    assert any("SEX CONFLICT" in s for s in said)


def test_a_stated_sex_fills_in_only_what_the_dna_cannot_say():
    qc = resolve_stated_sex({"inferred_sex": SEX_NOT_DETERMINABLE}, "male",
                            lambda *_: None)
    assert qc["inferred_sex"] == "male" and qc["sex_source"] == "stated"
    qc = resolve_stated_sex({"inferred_sex": SEX_NOT_DETERMINABLE}, None,
                            lambda *_: None)
    assert qc["inferred_sex"] == SEX_NOT_DETERMINABLE and qc["sex_source"] is None
    assert resolve_stated_sex(None, "male", lambda *_: None) is None


def test_intake_lists_are_parsed_and_normalized():
    assert intake_drugs(" Clopidogrel, ,WARFARIN 5 mg ") == [
        "clopidogrel", "warfarin 5 mg"]
    assert intake_drugs(None) == [] and intake_drugs("") == []


# ── a stated start ──────────────────────────────────────────────────────
def test_a_stated_start_is_exposure_one_now_undiscounted():
    base = _one({"CYP2C9"}, "warfarin", age=55)
    r = _one({"CYP2C9"}, "warfarin", age=55, planned={"warfarin"})
    assert r["exposure"] == 1.0 and r["intake"] == "planned"
    assert r["nmb"] == pytest.approx(r["value_if_exposed"], abs=0.01)
    assert r["nmb"] > base["nmb"] and "stated at intake" in r["exposure_source"]
    names = {i["name"] for i in r["inputs"]}
    assert not names & {i.name for i in MT.DECISIONS["warfarin"].exposure_inputs}


def test_a_stated_start_still_needs_the_actionable_finding():
    """A per-carrier decision is owed only where a finding names the drug:
    a planned clopidogrel start with no clopidogrel finding prices nothing."""
    rows = MT.decision_rows({"CYP2C19"}, **KW, age=55, planned={"clopidogrel"})
    assert "clopidogrel" not in {x["decision"] for x in rows}
    r = _one({"CYP2C19"}, "clopidogrel", age=55, drugs={"clopidogrel"},
             planned={"clopidogrel"})
    assert r["exposure"] == 1.0
    # audit round 5: intake names the drug, not the indication, so the start
    # is valued as the source's population and labeled modeled
    assert MT.status_of(r["basis"], r["inputs"], r["nmb"]) == MT.STATUS_MODELLED


def test_a_stated_start_makes_a_not_calculated_row_calculable(monkeypatch):
    monkeypatch.delitem(MT._LIFETIME, "dpyd")
    before = _one({"DPYD"}, "dpyd", age=50, drugs={"capecitabine"})
    assert before["today_missing"] and before["nmb"] is None      # not calculated, never 0.0
    r = _one({"DPYD"}, "dpyd", age=50, drugs={"capecitabine"},
             planned={"capecitabine"})
    assert not r.get("today_missing")
    assert r["nmb"] > 0
    assert r["nmb"] == pytest.approx(r["value_if_exposed"], abs=0.01)


def test_a_planned_anesthetic_is_one_exposure_and_current_use_changes_nothing():
    r = _one({"RYR1"}, "ryr1_anesthesia", planned={"general anesthesia"})
    assert r["exposure"] == 1.0 and r["nmb"] > 0
    base = _one({"RYR1"}, "ryr1_anesthesia")
    c = _one({"RYR1"}, "ryr1_anesthesia", current={"sevoflurane"})
    assert c.get("intake") is None and c["nmb"] == base["nmb"]


def test_the_antidepressant_row_stays_off_the_intake_path():
    base = _one({"CYP2C19"}, "antidepressant_selection", age=50)
    for kw in ({"planned": {"citalopram"}}, {"current": {"citalopram"}}):
        r = _one({"CYP2C19"}, "antidepressant_selection", age=50, **kw)
        assert r["nmb"] == base["nmb"] and r.get("intake") is None


# ── a drug already taken ───────────────────────────────────────────────
def test_a_current_user_is_past_the_start_so_not_calculated():
    """This LOWERS the row for a current user (the population chance of a
    first start does not describe them); the report says why."""
    base = _one({"CYP2C9"}, "warfarin", age=55)
    r = _one({"CYP2C9"}, "warfarin", age=55, current={"warfarin"})
    assert base["nmb"] > 0
    assert r["nmb"] is None and r["today_missing"] and r["intake"] == "current"
    assert r["value_if_exposed"] == base["value_if_exposed"]
    assert "already taking" in r["today_reason"]


def _pgx(gene, drug):
    return {"kind": "pgx", "finding": f"{gene} ({drug})", "gene": gene,
            "drug": drug, "registry_basis": "curated",
            "cea_effect_status": "RANDOMISED_CONCURRENT",
            "cea_parameter_status": "COST_AND_UTILITY_SOURCED",
            "canonical_benefit_id": f"benefit:pgx:{drug}"}


def test_the_payload_carries_counts_and_rows_never_the_names_stated(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    # warfarin is priced only with both of its genes called (2026-09-26)
    out = MT.build(disease_rows=[], fwe_rows=[_pgx("CYP2C9", "warfarin"),
                                              _pgx("VKORC1", "warfarin")],
                   pgx_table={}, evidence_haircut=_evidence_haircut,
                   wtp=100_000.0, test_cost=599.0, age=55,
                   planned_drugs=["warfarin zzsyntheticmarker"],
                   current_drugs=["qqsyntheticmarker"])
    assert out["intake"] == {"planned_n": 1, "current_n": 1,
                             "planned_rows": ["warfarin"], "current_rows": []}
    blob = json.dumps(out)
    assert "zzsyntheticmarker" not in blob and "qqsyntheticmarker" not in blob
