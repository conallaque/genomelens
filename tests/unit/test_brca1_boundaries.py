# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""BRCA1 boundary matrix through the modeled total.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON.
"""
from __future__ import annotations

import pytest

from econ import modeled_total as MT


def _out(sex, age):
    cand = [dict(kind="coi", gene="BRCA1", label="BRCA1 pathogenic (ClinVar)",
                 clinical_state="pathogenic", coi_key="BreastOvarian",
                 economic_pathway_id="x")]
    return MT.build(disease_rows=[], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, carrier_candidates=cand)


def _priced(out):
    return [d for d in out["decisions"] if d["decision"] == "carrier_hboc"]


def _codes(out):
    return {e.get("code") for e in out["excluded"] if e.get("code")}


@pytest.mark.parametrize("age", [0, 2, 10, 17])
def test_a_girl_is_deferred_not_priced(age):
    out = _out("female", age)
    assert not _priced(out) and MT.CODE_PEDIATRIC in _codes(out)


@pytest.mark.parametrize("age", [18, 29, 30, 40, 45])
def test_a_woman_within_the_source_range_is_priced(age):
    out = _out("female", age)
    assert _priced(out)
    assert not ({MT.CODE_PEDIATRIC, "EXCL_AGE_MODEL_RANGE"} & _codes(out))


@pytest.mark.parametrize("age", [46, 49, 50, 51, 60, 70, 80])
def test_an_older_woman_is_outside_the_model_not_clinically_irrelevant(age):
    out = _out("female", age)
    assert not _priced(out)
    ex = [e for e in out["excluded"] if e.get("code") == "EXCL_AGE_MODEL_RANGE"]
    assert ex and "not clinically irrelevant" in ex[0]["reason"]
    assert "actionable" in ex[0]["reason"]


@pytest.mark.parametrize("age", [18, 30, 50, 70])
def test_a_man_is_routed_not_dropped(age):
    out = _out("male", age)
    assert not _priced(out)
    assert any("man" in e["reason"] for e in out["excluded"])


def test_unknown_sex_is_conditional_not_priced():
    out = _out(None, 40)
    assert not _priced(out)
    assert any(c["decision"].startswith("carrier_hboc")
               for c in out.get("conditional", []))


def test_a_woman_with_no_age_is_valued_at_the_oldest_printed_age_as_research():
    out = _out("female", None)
    d = _priced(out)
    assert d and d[0]["status"] == MT.STATUS_MODELLED


def test_a_hand_recomputed_value_at_age_30_matches():
    """Guzauskas 2020 rows: $240 and 25/100,000... (econ.modeled_total
    CARRIER_VALUES). Per carrier: QALY gain / prevalence x WTP less cost."""
    out = _out("female", 30)
    want_q = (240.0 / 92_600.0) / 0.00495
    want_c = (240.0 - 200.0) / 0.00495
    f = MT.price_factor(2019)
    nmb = want_q * 1e5 - want_c * f
    assert _priced(out)[0]["value_if_exposed"] == pytest.approx(nmb, rel=1e-6)


@pytest.mark.parametrize("bad", ["abc", -1, 121, 3.5e3])
def test_the_command_line_refuses_an_invalid_age(bad):
    import argparse
    from cli import _bounded_age
    with pytest.raises(argparse.ArgumentTypeError):
        _bounded_age(str(bad))
