# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacogenomic decision evidence table (2026-10-01).

The table records, per drug x gene x phenotype x indication, what the
published evidence supports. These tests hold it to its own rules and to
the engine it describes, and check that each rule actually fires."""
from __future__ import annotations

import copy

import pytest

import econ.totals.modeled_total as MT
from econ.audit import pgx_evidence as E


def _row(t, rid):
    (r,) = [x for x in t["decisions"] if x["id"] == rid]
    return r


def test_the_table_meets_its_own_rules():
    assert E.validate() == []


def _named():
    return {k for r in E.rows() for k in E.engine_decisions(r)}


def test_every_engine_drug_decision_has_a_row():
    assert set(MT.DECISIONS) <= _named(), sorted(set(MT.DECISIONS) - _named())


def test_every_named_engine_decision_exists():
    assert _named() <= set(MT.DECISIONS), sorted(_named() - set(MT.DECISIONS))


def test_reconciled_verdicts_keep_the_research_verdict_beside_them():
    for r in E.rows():
        if "agent_verdict" in r:
            assert r["agent_verdict"] != r["verdict"] and r.get("reconciliation")


@pytest.mark.parametrize("rid,edit,expected", [
    # a priced row may not use prevalence as a start probability
    ("dpyd_fluoropyrimidine_colon_stage3",
     lambda r: r["exposure"].update(measure="prevalence_only"), "prevalence"),
    # a priced row may not rest on leads alone
    ("dpyd_capecitabine_metastatic_breast",
     lambda r: [s.update(check="lead") for s in r["sources"]], "unverified leads"),
    # one assumption must be named
    ("clopidogrel_minor_stroke_tia_cyp2c19",
     lambda r: r.update(named_assumption=None), "names no assumption"),
    # without a start probability, the one assumption must be that probability
    ("clopidogrel_minor_stroke_tia_cyp2c19",
     lambda r: r["exposure"].update(measure="none_found"), "not the start probability"),
    # a zero must be zero and cite why
    ("opioids_codeine_tramadol_cyp2d6_pm_im",
     lambda r: r["value_if_prescribed"].update(usd=5), "zero verdict with value"),
    ("opioids_codeine_tramadol_cyp2d6_pm_im",
     lambda r: r.update(sources=[{"id": "PMID:27764192", "role": "exposure",
                                  "check": "agent"}]), "cites no verified"),
    # fully sourced means no assumption
    ("dpyd_fluoropyrimidine_colon_stage3",
     lambda r: r.update(named_assumption="something"), "names an assumption"),
    # a priced value carries a price year
    ("dpyd_fluoropyrimidine_colon_stage3",
     lambda r: r["value_if_prescribed"].update(price_year=None), "no price year"),
    # identifiers are PMIDs or DOIs
    ("tacrolimus_cyp3a5",
     lambda r: r["sources"][0].update(id="Smith 2020"), "not a PMID or DOI"),
])
def test_each_rule_fires(rid, edit, expected):
    t = copy.deepcopy(E.load())
    edit(_row(t, rid))
    problems = E.validate(t)
    assert any(expected in p for p in problems), problems


def test_the_panel_value_is_never_added_to_per_drug_rows():
    t = copy.deepcopy(E.load())
    assert t["panel"]["never_add_to_per_drug_rows"] is True
    t["panel"]["never_add_to_per_drug_rows"] = False
    assert any("never_add" in p for p in E.validate(t))


_ALL = "dpyd_fluoropyrimidine_colon_stage3"          # PRICEABLE_ALL_SOURCED
_ONE = "clopidogrel_minor_stroke_tia_cyp2c19"        # PRICEABLE_ONE_NAMED_ASSUMPTION
_CALLER = "tb_isoniazid_nat2_active"                  # NEEDS_CALLER (the CYP2D6 and HLA rows have callers now: RC9 M-11)
_NOPRICE = "statin_atorvastatin_slco1b1"             # NOT_PRICEABLE


@pytest.mark.parametrize("rid,edit,expected", [
    (_ALL, lambda r: r.update(engine_decision=7), "engine_decision must be"),
    (_ALL, lambda r: r.update(verdict="MAYBE"), "verdict 'MAYBE' not in"),
    (_ALL, lambda r: r.update(grade="EXCELLENT"), "grade 'EXCELLENT' not in"),
    (_ALL, lambda r: r["exposure"].update(measure="guess"), "exposure measure 'guess'"),
    (_ALL, lambda r: r.update(sources=[]), "no sources"),
    (_ALL, lambda r: r["sources"][0].update(check="vibes"), "check 'vibes' not in"),
    (_ALL, lambda r: r["value_if_prescribed"].update(usd=None), "fully sourced but no value"),
    (_ALL, lambda r: r["exposure"].update(measure="none_found"), "without a sourced start probability"),
    (_ONE, lambda r: r.update(named_assumption_kind="hunch"), "assumption kind 'hunch'"),
    (_ONE, lambda r: (r["value_if_prescribed"].update(usd=None), r.pop("value_pending", None)),
     "no value and no statement of what it awaits"),
    (_CALLER, lambda r: r.update(caller_needed=None), "names none"),
    (_NOPRICE, lambda r: r.update(reason=None), "gives no reason"),
])
def test_each_remaining_row_rule_fires(rid, edit, expected):
    t = copy.deepcopy(E.load())
    edit(_row(t, rid))
    problems = E.validate(t)
    assert any(expected in p for p in problems), problems


def test_table_level_rules_fire():
    """A row missing a required field, a duplicated id, and a v1 correction without a status or location."""
    t = copy.deepcopy(E.load())
    t["decisions"].append({"id": "half_a_row"})
    t["decisions"].append(copy.deepcopy(_row(t, _ALL)))
    t["v1_corrections"].append({"id": "loose", "status": "rumored", "where": ""})
    problems = E.validate(t)
    assert any(p.startswith("half_a_row: missing") for p in problems), problems
    assert any(p == f"{_ALL}: duplicate id" for p in problems), problems
    assert any("correction loose: status 'rumored'" in p for p in problems), problems
    assert any("correction loose: no location" in p for p in problems), problems


def test_a_row_whose_caller_exists_no_longer_says_it_needs_one_m11():
    """RC9 M-11: the table said "the allele is not callable" and "needs gene duplications ... a copy-number caller" for rows whose caller now exists (HLA
    class I typing from the reads, T1K; the CYP2D6 copy-number caller, Cyrius). Those rows name their real remaining blocker; the two with no caller yet
    (NAT2, CYP2B6) still say so; no prescribing text is among the fields touched."""
    from econ.audit import pgx_evidence as pe
    rows = {r["id"]: r for r in pe.rows()}
    for rid in ("gout_allopurinol_hlab5801", "epilepsy_carbamazepine_hlab1502", "epilepsy_carbamazepine_hlaa3101", "opioids_codeine_tramadol_cyp2d6_um",
                "antiemetics_ondansetron_cyp2d6_um", "ssri_paroxetine_cyp2d6", "tamoxifen_cyp2d6_im"):
        r = rows[rid]
        assert r["verdict"] != "NEEDS_CALLER" and not r.get("caller_needed") and "not callable" not in str(r.get("reason") or "")
    assert rows["gout_allopurinol_hlab5801"]["verdict"] == "PRICEABLE_ONE_NAMED_ASSUMPTION" and "T1K" in rows["gout_allopurinol_hlab5801"]["named_assumption"]
    assert sorted(i for i, r in rows.items() if r["verdict"] == "NEEDS_CALLER") == ["hiv_efavirenz_cyp2b6", "tb_isoniazid_nat2_active"]
    assert pe.validate() == []
