# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A10 (2026-11-23): rule 4 of the research-grade rule says what it checks, and `hfe` is not entered as validated.

Rule 4 was titled "EXTERNAL VALIDATION" and defined as "reproduces a published model's output". The repository's own validation
record keeps those apart (verification, cross validity, external validity), and decision D-031 (project, 2026-11-02) ruled that HFE's
reproduction of de Graaff 2017 is not an external validation: it reproduces the source the model was built from, so it shows the
code is right, not that the model predicts outcomes it was not fitted to. The rule now says what it checks: a CROSS-VALIDATION
against a published model the model was NOT built from. The machinery enforces it: the ledger feeds `VALIDATIONS` only from entries
marked independent, so the one reproduction on record cannot be entered, and `hfe` is not (D-031 stands; the comparator ledger finds
its own headline does not reproduce de Graaff either). Reader-facing wording is unchanged: no model is "validated".

Synthetic entries and the shipped records only.
"""
from __future__ import annotations

import json
import sys
import types

import pytest

from econ.audit import outcome_targets as ot
from econ.audit import research_grade as RG
from econ.qualification import grade_labels as GL


def _entry(**kw) -> dict:
    base = {"id": "synthetic_cross_check", "kind": ot.CROSS_VALIDITY, "independent": True, "research_grade_model": "hfe",
            "published": 100.0, "reproduce": "fake_a10:close"}
    return {**base, **kw}


# ── the wording ─────────────────────────────────────────────────────────────────────────────────────────────────────
def test_rule_four_is_a_cross_validation_and_says_what_is_not():
    doc = " ".join(RG.__doc__.split())
    assert "4. CROSS-VALIDATION AGAINST A PUBLISHED MODEL" in doc and "it was NOT built from" in doc
    assert "EXTERNAL VALIDATION:" not in doc and "4. EXTERNAL VALIDATION" not in doc
    assert "Reproducing the source a model was built from is verification" in doc and "decision D-031" in doc
    assert "Agreement with OBSERVED outcomes is external validation, which no rule here asks for" in doc


def test_the_reason_a_model_is_unvalidated_says_cross_validation():
    reasons = {r for g in RG.grades().values() if g.level == RG.UNVALIDATED for r in g.reasons}
    assert reasons == {"no cross-validation against a published model it was not built from yet"}
    assert not any("external validation" in r for g in RG.grades().values() for r in g.reasons)


def test_the_shipped_grade_file_carries_the_new_rule_and_reasons():
    shipped = json.loads((RG.ROOT / "data" / "pediatric_registry" / "research_grade.json").read_text(encoding="utf-8"))
    assert "4. CROSS-VALIDATION AGAINST A PUBLISHED MODEL" in shipped["rule"] and "EXTERNAL VALIDATION" not in shipped["rule"]
    assert {r for g in shipped["models"].values() for r in g["reasons"] if "validation" in r} == {
        "no cross-validation against a published model it was not built from yet"}


def test_what_a_reader_sees_is_unchanged():
    """The label already said "not externally validated" and, at the top level, "reproduces a published model's ...; not
    validated against observed outcomes". Both stay true, so neither moves."""
    lvl = {"level": GL.UNVALIDATED, "sign_crossing": []}
    assert GL.graded_line(lvl) == "Research-grade model, not externally validated."
    top = GL.graded_line({"level": GL.RESEARCH_GRADE, "sign_crossing": []})
    assert "reproduces a published model's" in top and "not validated against observed outcomes" in top


# ── the machinery enforces the rule ─────────────────────────────────────────────────────────────────────────────────
def test_an_independent_cross_validity_entry_may_enter():
    assert ot.research_grade_validations([_entry()]) == {"hfe": _entry()}
    assert ot.research_grade_validations([{"id": "x", "kind": ot.VERIFICATION, "independent": False}]) == {}   # names no model


@pytest.mark.parametrize("change, why", [
    ({"independent": False}, "independent False"),
    ({"kind": ot.VERIFICATION}, "kind 'verification'"),
    ({"kind": ot.EXTERNAL_VALIDITY}, "kind 'external_validity'"),
    ({"published": None}, ""),
])
def test_a_reproduction_of_the_models_own_source_cannot_be_entered(change, why):
    e = _entry(**change)
    if change == {"published": None}:
        del e["published"]
        why = "missing ['published']"
    with pytest.raises(ValueError, match="independent cross validity check") as err:
        ot.research_grade_validations([e])
    assert why in str(err.value) and "synthetic_cross_check" in str(err.value) and "D-031" in str(err.value)


def test_an_entered_validation_still_has_to_reproduce_within_tolerance(monkeypatch):
    fake = types.ModuleType("fake_a10")
    fake.close, fake.far = (lambda: 105.0), (lambda: 150.0)
    monkeypatch.setitem(sys.modules, "fake_a10", fake)
    for reproduce, ok in (("fake_a10:close", True), ("fake_a10:far", False)):
        monkeypatch.setattr(RG, "VALIDATIONS", ot.research_grade_validations([_entry(reproduce=reproduce)]))
        g = RG.grade("hfe")
        assert g.validated is ok and (g.level == RG.RESEARCH_GRADE) is ok


# ── hfe is not registered, and the records say why ──────────────────────────────────────────────────────────────────
def test_hfe_is_not_entered_as_validated():
    assert "hfe" not in RG.VALIDATIONS and RG.VALIDATIONS == {}
    g = RG.grades()["hfe"]
    assert g.level == RG.UNVALIDATED and not g.validated


def test_the_one_reproduction_on_record_is_the_source_the_model_was_built_from():
    entries = {e["id"]: e for e in ot.load()}
    hfe = entries["hfe_degraaff2017_reproduction"]
    assert hfe["kind"] == ot.VERIFICATION and hfe["independent"] is False and "research_grade_model" not in hfe
    assert not [e["id"] for e in entries.values() if e.get("research_grade_model")]


def test_the_comparator_ledger_finds_hfes_own_headline_does_not_reproduce_the_source():
    c = GL._comparators()["hfe"]
    assert c["verdict"] == "CROSS_CHECK_ONLY" and "does not reproduce it" in c["why_not_a_validation"]
