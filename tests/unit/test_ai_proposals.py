# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The AI proposal channel (closure pass, 2026-09-28): validation, fixed
classification, fail-safe behavior. A stub stands in for the model; the
local-only gate is stubbed here and pinned in test_local_model_gate.py."""
import json

import pytest

from interpret import proposals as P


@pytest.fixture(autouse=True)
def _gate(monkeypatch):
    import core.local_model_gate as G
    monkeypatch.setattr(G, "enforce_local", lambda *a, **k: {"model": "stub", "digest": "d"})


PAYLOAD = {"modeled_total": {
    "decisions": [{"decision": "carrier_lynch", "label": "Lynch syndrome carrier identified",
                   "genes": ["MLH1"], "nmb": 40160.1}],
    "testing_strategy": [{"decision": "warfarin", "label": "Genotype-guided warfarin dosing",
                          "genes": ["CYP2C9"], "estimand": "per patient tested"}],
    "no_change_in_care": [{"gene": "COMT", "reason": "no CPIC guideline"}],
    "excluded": [{"label": "SLCO1B1 decreased function", "genes": ["SLCO1B1"],
                  "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "reason": "no anchor"},
                 {"label": "CYP21A2 calls", "genes": ["CYP21A2"], "method": "TECHNICALLY_UNRESOLVED",
                  "reason": "pseudogene"}]}}


def _obj(wid, pathway="finding -> decision -> outcome -> cost", decision="a decision", **kw):
    o = {k: "" for k in P.FIELDS}
    o.update(id=wid, clinical_relevance="moderate", confidence="medium", economic_model_exists="unknown",
             evidence_leads=[], missing_evidence=["treatment effect"], missing_context=[], gap_types=["cost"],
             candidate_decision=decision, proposed_economic_pathway=pathway, rationale="r")
    o.update(kw)
    return o


def _answer(units, **over):
    return json.dumps([_obj(u["wid"], **over.get(u["label"], {})) for u in units])


def test_the_units_carry_no_value_and_no_verdict_into_the_prompt():
    units = P.finding_units(PAYLOAD)
    pr = P.prompt_for(units)
    assert "40160" not in pr and "40,160" not in pr and "per patient tested" not in pr
    assert "NO_CHANGE" not in pr and "TESTING_STRATEGY" not in pr


def test_each_deterministic_state_gives_its_fixed_class():
    units = P.finding_units(PAYLOAD)
    res = P.run(PAYLOAD, model="stub", call=lambda p: _answer(units))
    by = {r["finding"]: r for r in res["rows"]}
    assert by["Lynch syndrome carrier identified"]["class"] == "A"
    assert by["Genotype-guided warfarin dosing"]["class"] == "D"
    assert "population-average evidence only" in by["Genotype-guided warfarin dosing"]["reason"]
    assert by["COMT"]["class"] == "D" and "no care change" in by["COMT"]["reason"]
    assert by["CYP21A2 calls"]["class"] == "D" and "technical uncertainty" in by["CYP21A2 calls"]["reason"]
    e = by["SLCO1B1 decreased function"]
    assert e["class"] == "E" and e["evidence_gap"]["gap_types"] == ["cost"]
    assert res["counts"]["C"] == 0 and res["counts"]["F"] == 0          # never promoted


def test_no_proposed_pathway_is_explanation_only_or_deterministic_only():
    units = P.finding_units(PAYLOAD)
    over = {u["label"]: {"proposed_economic_pathway": "", "candidate_decision": ""} for u in units}
    res = P.run(PAYLOAD, model="stub", call=lambda p: _answer(units, **over))
    by = {r["finding"]: r["class"] for r in res["rows"]}
    assert by["Lynch syndrome carrier identified"] == "B" and by["COMT"] == "G"


def test_a_stated_value_or_probability_is_rejected_at_validation():
    units = P.finding_units(PAYLOAD)
    over = {"SLCO1B1 decreased function": {"rationale": "saves $1,200 per patient"},
            "COMT": {"rationale": "penetrance about 40%"}}
    res = P.run(PAYLOAD, model="stub", call=lambda p: _answer(units, **over))
    by = {r["finding"]: r for r in res["rows"]}
    for k in over:
        assert by[k]["class"] == "D" and "may not supply" in by[k]["reason"]


def test_malformed_output_and_a_failing_model_fail_safe():
    res = P.run(PAYLOAD, model="stub", call=lambda p: "sorry, here is prose")
    assert res["complete"] is False and res["counts"]["A"] == 0
    assert all(r["ai_proposal"] is None for r in res["rows"])            # nothing fabricated

    def boom(p):
        raise TimeoutError("stalled")
    res = P.run(PAYLOAD, model="stub", call=boom)
    assert res["complete"] is False and "incomplete" in res["rows"][0]["reason"]
    assert not any(r.get("nmb") for r in res["rows"])                     # no $0 made up


def test_an_id_the_genome_does_not_have_is_refused():
    units = P.finding_units(PAYLOAD)
    bad = json.dumps([_obj("F9999")] + [_obj(u["wid"]) for u in units])
    good, probs = P.parse(bad, units)
    assert any("not a finding of this genome" in p for p in probs)
    assert {g["id"] for g in good} == {u["wid"] for u in units}
