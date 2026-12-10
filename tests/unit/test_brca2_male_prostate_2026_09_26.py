# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""BRCA2 in a man: prostate screening from the UK NSC's commissioned model,
seven strategies of one decision, the highest expected NMB selected at the
engine's threshold (2026-09-26). Values are recomputed here from the printed
table, not read back from the engine."""
import pytest

from econ import brca2_male_prostate as BP
from econ import modeled_total as MT

WTP = 100_000.0
ROW = {"kind": "coi", "gene": "BRCA2", "label": "BRCA2 pathogenic variant (heterozygous)",
       "coi_key": "BreastOvarian", "condition": "BreastOvarian", "econ_inert": False,
       "clinical_state": ""}


def _b(sex, age):
    return MT.build(disease_rows=[ROW], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age)


def _expected(dc_gbp, dq):
    """Per man: QALYs at the threshold, less the NHS cost at the 2022 exchange
    rate restated to 2019 USD, less the disclosure charged once."""
    cost = dc_gbp * BP.USD_PER_GBP_2022 * MT.price_factor(2022)
    return dq * WTP - cost - 345.0 * MT.price_factor(2013)


def test_the_transcribed_table_reproduces_its_printed_net_benefit():
    assert BP.check_printed() == []


def test_a_man_of_45_gets_the_highest_nmb_strategy_and_every_other_is_listed():
    mt = _b("male", 45)
    want = {n: _expected(dc, dq) for n, a, dc, dq, _i in BP.SCENARIO1 if a >= 45}
    best = max(want, key=want.get)
    (d,) = [x for x in mt["decisions"] if x["decision_key"] == "prostate_screening"]
    assert d["label"].endswith(best) and d["nmb"] == pytest.approx(want[best], abs=0.05)
    assert d["status"] == MT.STATUS_MODELLED          # a UK gray-literature transfer
    (rec,) = [r for r in mt["selection"] if r["decision_key"] == "prostate_screening"]
    roles = [c["role"] for c in rec["considered"]]
    assert roles.count(MT.ROLE_SELECTED) == 1
    assert roles.count(MT.ROLE_ALT_STRATEGY) == len(want) - 1
    for c in rec["considered"]:
        if c["role"] == MT.ROLE_ALT_STRATEGY:
            name = c["label"].split(": ", 1)[1]
            assert c["nmb"] == pytest.approx(want[name], abs=0.05)
    # counted once: the research total is the selected strategy alone
    assert mt["research_value"] == pytest.approx(d["nmb"], abs=0.02)


def test_the_family_history_value_is_conditional_never_counted():
    mt = _b("male", 45)
    (c,) = [x for x in mt["conditional"] if "family_history" in x["decision"]]
    dc, dq, _i = BP.SCENARIO4_BIENNIAL_45_61
    assert c["value_if_context"] == pytest.approx(_expected(dc, dq), abs=0.05)
    assert "family history" in c["context"] and c["in_total"] is False


def test_a_later_age_leaves_only_the_strategies_that_still_start_ahead():
    mt = _b("male", 50)
    (rec,) = [r for r in mt["selection"] if r["decision_key"] == "prostate_screening"]
    names = {c["label"].split(": ", 1)[1] for c in rec["considered"]}
    assert names == {n for n, a, *_ in BP.SCENARIO1 if a >= 50}
    assert not [e for e in mt["excluded"] if e["reason"] == MT.EXCL_NO_VALUE_AT_AGE]


def test_a_woman_gets_no_prostate_row_and_no_spurious_exclusion():
    mt = _b("female", 45)
    assert not [d for d in mt["decisions"] if d["decision_key"] == "prostate_screening"]
    assert not [e for e in mt["excluded"] if e["reason"] == MT.EXCL_NO_VALUE_AT_AGE]
