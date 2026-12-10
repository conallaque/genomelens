# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HFE C282Y homozygotes: the de Graaff 2017 replication and the carrier row
built on it. Synthetic inputs only.

The replication must reproduce the source's published outputs before any
value is taken from it, and the value stays EXPECTED / MODELED because the
published outputs do not validate the treated arm (econ/hfe_degraaff2017.py).
"""
from __future__ import annotations

import pytest

from econ import hfe_degraaff2017 as H
from econ import modeled_total as MT
from econ.value_of_information import _evidence_haircut


def test_the_replication_reproduces_the_published_untreated_outputs():
    for sex in ("male", "female"):
        v = H.validation(sex)
        pub = v["published"]
        assert v["population_le"] == pytest.approx(pub["population_le"], abs=0.25)
        assert v["homozygote_le_untreated"] == pytest.approx(
            pub["homozygote_le"], abs=0.2)
        for got, want in zip(v["time_in_states_untreated"], pub["time_in_states"]):
            assert got == pytest.approx(want, abs=0.2)


def test_the_replication_reproduces_the_screening_cea_effect():
    """0.0068 x (0.40 - 0.03) x gain per man identified = QALY per man
    screened; the screening CEA's abstract implies 63 / 15,233."""
    v = H.validation("male")
    assert v["qaly_per_man_screened"] == pytest.approx(
        v["screening_cea_qaly_per_man_screened"], rel=0.02)


def test_dropouts_that_never_resume_do_not_reproduce_it():
    gain = (H.per_identified_qaly("male", 30, "dropout")
            / (1 - H.p_status_quo("male")))
    implied = H.PREVALENCE * H.SCREENING_CEA_NEWLY_IDENTIFIED * gain
    assert implied < 0.8 * H.SCREENING_CEA_QALY_PER_MAN


def test_the_carrier_rows_are_the_replication_output():
    # A19 (2026-11-24; review B3): two rows. De Graaff's published parameters are `carrier_hh_male_degraaff`; the row that leads,
    # `carrier_hh_male`, is the same model with its untreated Category 2 -> 3 move scaled by the one calibration factor and valued
    # at the engine's 3%.
    (cv,) = [c for c in MT.CARRIER_VALUES if c.key == "carrier_hh_male_degraaff"]
    for age, q, cost in cv.rows:
        assert q == round(H.per_identified_qaly("male", int(age)), 3)
        assert cost == 0.0
    qs = [q for _a, q, _c in sorted(cv.rows)]
    assert qs == sorted(qs, reverse=True), "a younger row must never be lower"
    (lead,) = [c for c in MT.CARRIER_VALUES if c.key == "carrier_hh_male"]
    k = H.calibrated_p23_scale()
    for age, q, cost in lead.rows:
        assert q == round(H.per_identified_qaly("male", int(age), discount=0.03, p23_scale=k), 3)
        assert cost == 0.0


def _hfe(**over):
    row = {"kind": "coi", "gene": "HFE",
           "label": "HFE C282Y homozygous — hemochromatosis monitoring",
           "condition": "Hereditary Hemochromatosis (HH, type 1)",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic",
           "econ_inert": True,
           "econ_status": "econ_needs_state_specific_pathway"}
    row.update(over)
    return row


def _carrier(sex, age, rows=None):
    return MT.carrier_rows(rows or [_hfe()], wtp=100_000.0, sex=sex, age=age)


@pytest.mark.parametrize("age", [30, 45])
def test_a_male_homozygote_is_valued_and_modelled_at_every_age(age):
    out, excluded, routed, _ = _carrier("male", age)
    # A19 (2026-11-24): the homozygote is priced by two models of the one decision (the calibrated row that leads, and de Graaff's
    # published parameters beside it), and each is valued and modeled at every age
    assert {r["decision"] for r in out} == {"carrier_hh_male", "carrier_hh_male_degraaff"} and not excluded
    for r in out:
        assert r["decision_key"] == "hfe_venesection"
        assert r["if_exposed_status"] == MT.STATUS_MODELLED
        (cv,) = [c for c in MT.CARRIER_VALUES if c.key == r["decision"]]
        q = cv.at(age)[1]
        assert r["nmb"] == pytest.approx(q * 100_000.0)
        names = {i["name"] for i in r["inputs"]}
        assert "treatment arm" in names
        # only the published-parameters row carries the source's own age (30); the calibrated row's value is the engine's at every age
        assert ("age extension" in names) == (r["decision"] == "carrier_hh_male_degraaff" and age != 30)


def test_a_female_homozygote_gets_no_value_and_says_why():
    out, excluded, routed, _ = _carrier("female", 45)
    assert not out
    assert len(excluded) == 2                      # one for each of the two models of the decision
    assert all("female utilities" in e["reason"] for e in excluded)


def test_an_unresolved_sex_is_conditional_on_being_male():
    """Release gate 2026-09-26: unresolved sex is not a man; the value is
    carried as conditional on the person being male, never priced."""
    rows, _, _, _ = _carrier(None, 45)
    assert len(rows) == 2 and all("male" in r["conditional_context"] for r in rows)


@pytest.mark.parametrize("row", [
    _hfe(label="HFE C282Y/H63D compound heterozygote"),
    _hfe(clinical_state="recessive_carrier"),
    _hfe(econ_status="econ_excluded_by_policy"),
])
def test_only_the_homozygote_the_source_models_is_claimed(row):
    out, excluded, routed, _ = _carrier("male", 30, [row])
    assert not out and not routed


def test_the_homozygote_reaches_the_decisions_and_never_the_evidence_total():
    kw = dict(disease_rows=[_hfe()], fwe_rows=[], pgx_table={},
              evidence_haircut=_evidence_haircut, wtp=100_000.0,
              test_cost=599.0, sex="male", age=30)
    out = MT.build(**kw)
    (d,) = [x for x in out["decisions"] if x["decision"] == "carrier_hh_male"]
    assert d["status"] not in MT.EVIDENCE_SUPPORTED
    assert "HFE C282Y homozygous — hemochromatosis monitoring" not in {
        e["label"] for e in out["excluded"]
        if e["reason"] == MT.EXCL_NO_MODEL}
    none = MT.build(**dict(kw, disease_rows=[]))
    assert out["evidence_supported_value"] == pytest.approx(
        none["evidence_supported_value"])
    assert out["research_value"] - none["research_value"] == pytest.approx(
        d["nmb"], abs=0.01)
