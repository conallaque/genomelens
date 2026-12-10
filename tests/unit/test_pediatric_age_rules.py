# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit R2 F1: a registry pediatric value is per carrier identified at BIRTH; it must not stand, unchanged, for a child of any age.

The rule per row is derived from the row's own model (tools/build_pediatric_age_rules.py, data/pediatric_registry/age_rules.json). Registry
parameters are untouched. Engine tests drive one synthetic qualifying variant through the real path and change only the age."""
from __future__ import annotations

import json

import pytest

from econ import modeled_total as MT
from econ import pediatric_registry_values as prv
from tools import build_pediatric_age_rules as B
from test_pediatric_models import _run

RULES = prv.load_age_rules()
PED = {c.key: c for c in MT.CARRIER_VALUES if c.key.startswith("carrier_ped_")}


def _cid(key):
    return key.split("_")[2]


def test_the_rules_file_is_what_the_models_derive():
    assert B.main(["--check"]) == 0, "run: python3 -m tools.build_pediatric_age_rules"


def test_every_modelled_row_has_a_rule_and_every_wired_value_carries_it():
    modeled = {c["id"] for c in prv.load()["conditions"] if c["calculation"]["status"] == "modeled"}
    assert len(modeled) == 58 and set(RULES) == modeled
    assert {_cid(k) for k in PED} <= modeled
    assert all(cv.age_rule == RULES[_cid(k)] for k, cv in PED.items())


def test_the_registry_values_are_untouched():
    """The rule restricts WHEN a value stands; no QALY, cost or parameter in the registry changed."""
    for cv in PED.values():
        assert [r[0] for r in cv.rows] == [0.0] and cv.source_ages == frozenset({0.0})


@pytest.mark.parametrize("key", sorted(PED))
def test_a_row_stands_to_its_own_age_and_not_a_day_past_it(key):
    cv, r = PED[key], RULES[_cid(key)]
    kind = r["kind"]
    if kind == "lead_window":
        assert cv.max_age == min(r["closes_at"], 18.0)
        assert MT._cv_within(cv, r["closes_at"] - 0.01) and not MT._cv_within(cv, r["closes_at"])      # exclusive: window 0 means no value
    elif kind in ("model_start", "newborn_only"):
        assert MT._cv_within(cv, r["valued_through"]) and not MT._cv_within(cv, r["valued_through"] + 0.01)
    elif kind == "childhood_independent":
        assert MT._cv_within(cv, 17.99) and not MT._cv_within(cv, 18.0)
    else:
        assert kind == "existing_max_age" and cv.max_age == r["valued_through"]


@pytest.mark.parametrize("key", sorted(PED))
def test_a_refused_child_is_told_why_and_the_birth_value_is_only_a_reference(key):
    cv, r = PED[key], RULES[_cid(key)]
    if r["kind"] in ("childhood_independent", "existing_max_age"):
        pytest.skip("no age-rule refusal below 18 for this kind")
    age = (r["closes_at"] if r["kind"] == "lead_window" else r["valued_through"] + 0.01)
    why, state = MT._age_refusal(cv, age)
    assert state in ("closed", "reduced") and "reference scenario only" in why and "never as this child's benefit" in why
    ref = MT._reference_at_birth(cv)
    assert ref["age"] == 0.0 and ref["qaly"] == cv.rows[0][1] and "not this child's value" in ref["label"]


def test_no_lead_window_row_has_a_sourced_age_so_every_closing_age_is_an_assumption():
    """All 39 scenario rows' usual_age/event_age are analyst assumptions: the tier says so (project decision)."""
    lw = [r for r in RULES.values() if r["kind"] == "lead_window"]
    assert len(lw) == 39 and all(r["tier"] == "analyst_assumption" for r in lw)


def _status(mt, cid):
    key = f"carrier_ped_{cid}"
    for lst in ("decisions", "conditional"):
        for d in mt.get(lst) or ():
            if d["decision"] == key:
                return "valued", d
    for e in mt.get("excluded") or ():
        if e.get("code") == "EXCL_AGE_MODEL_RANGE" and e.get("age_rule_state"):
            return e["age_rule_state"], e
    return "absent", None


# ── engine: one qualifying variant, only the age changes ───────────────────────────────────────────────────────────────────────────

def test_retinoblastoma_stands_for_a_newborn_result_and_is_withheld_for_an_older_child():
    s, d = _status(_run("RB1", "Retinoblastoma", 0.1), "ped044")
    assert s == "valued" and d["nmb"] == pytest.approx(108_809.37, abs=1)   # decision D-010 (enucleation loss 1.07): was 126,600; 2026 dollars (D-038): 91,520 x1.18891 (a pure QALY term: no cost is charged to the person)
    for age in (2, 5, 10, 15):
        s, e = _status(_run("RB1", "Retinoblastoma", age), "ped044")
        assert s == "reduced" and "not established" in e["reason"] and e["reference_at_birth"]["qaly"] == pytest.approx(0.9152)


def test_vhl_stands_to_the_age_surveillance_starts_and_is_withheld_after():
    assert _status(_run("VHL", "Von_Hippel-Lindau_syndrome", 5), "ped070")[0] == "valued"
    s, e = _status(_run("VHL", "Von_Hippel-Lindau_syndrome", 8), "ped070")
    assert s == "reduced" and "starts by 5 years" in e["reason"]


def test_marfan_and_hemochromatosis_do_not_lose_their_benefit_to_a_childhood_age():
    """Benefit arises at the model's own adult age (dissection at 43; recall at 30): identification before 18 does not change it."""
    for age in (0, 5, 10, 17.9):
        assert _status(_run("FBN1", "Marfan_syndrome", age), "ped017")[0] == "valued"
        assert _status(_run("HFE", "Hereditary_hemochromatosis", age, zyg="homozygous", sex="male"), "ped111")[0] == "valued"
    assert _status(_run("FBN1", "Marfan_syndrome", 18), "ped017")[0] == "absent"                  # the adult rows, not this one


def test_a_lead_window_row_is_valued_inside_its_window_with_the_caveat_and_closed_at_the_age_usual_care_acts():
    s, d = _status(_run("PAH", "Phenylketonuria", 0.4, zyg="homozygous"), "ped059")               # window closes at 0.5
    assert s == "valued"
    assert any(i["name"] == "effect not re-estimated for the child's age" for i in d["inputs"])
    s, e = _status(_run("PAH", "Phenylketonuria", 0.5, zyg="homozygous"), "ped059")
    assert s == "closed" and "adds no lead over usual care" in e["reason"]
    s, e = _status(_run("PAH", "Phenylketonuria", 5, zyg="homozygous"), "ped059")
    assert s == "closed" and e["reference_at_birth"]["qaly"] > 0


def test_the_existing_tp53_and_stickler_limits_are_kept():
    assert RULES["ped011"]["kind"] == RULES["ped022"]["kind"] == "existing_max_age"
    assert PED["carrier_ped_ped011"].max_age == 1.0 and MT._cv_within(PED["carrier_ped_ped011"], 1.0)


def test_the_birth_reference_never_enters_a_total():
    mt = _run("RB1", "Retinoblastoma", 5)
    assert "carrier_ped_ped044" not in {d["decision"] for d in mt.get("decisions", [])}
    assert not any(abs(float(mt.get(k) or 0.0)) > 0 for k in ("nmb", "evidence_supported_value"))
