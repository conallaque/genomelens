# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The research-grade status is a computed rule over the built models, not a share of sourced parameters (econ/research_grade.py)."""
from __future__ import annotations

from econ import pediatric_models as PM
from econ import research_grade as RG


def test_every_model_gets_a_level_and_the_levels_partition_the_models():
    s = RG.summary()
    assert sum(s["counts"].values()) == len(PM.MODELS) == 29
    assert s["counts"][RG.RESEARCH_GRADE] == 0, "no model has a cross-validation against a published model it was not built from yet"


def test_nothing_is_research_grade_without_a_recorded_validation():
    for m, g in RG.grades().items():
        assert (g.level == RG.RESEARCH_GRADE) == (g.validated and not g.unsourced_drivers and not g.missing_price_year and g.psa), m


def test_a_validation_counts_only_when_its_reproduction_is_within_tolerance(monkeypatch):
    """Rule 4 recomputes: a recorded validation is checked against the published figure, never taken on trust."""
    import types, sys
    fake = types.ModuleType("fake_validation")
    fake.close, fake.far = (lambda: 105.0), (lambda: 150.0)
    monkeypatch.setitem(sys.modules, "fake_validation", fake)
    for reproduce, ok in (("fake_validation:close", True), ("fake_validation:far", False)):
        monkeypatch.setattr(RG, "VALIDATIONS", {"hfe": {"source": "test", "what": "test", "published": 100.0, "reproduce": reproduce}})
        g = RG.grade("hfe")
        assert g.validated is ok and (g.level == RG.RESEARCH_GRADE) is ok
        assert ok or any("beyond the 10% tolerance" in r for r in g.reasons)


def test_every_shipped_validation_reproduces_its_published_figure():
    for m in RG.VALIDATIONS:                    # none is recorded yet
        assert RG.validation_gap(m) <= RG.VALIDATION_TOLERANCE, m


def test_a_developmental_model_names_why():
    for m, g in RG.grades().items():
        assert g.reasons, m
        if g.level == RG.DEVELOPMENTAL:
            assert any(r.startswith(("unsourced drivers", "costs with no price year", "no full-cost PSA")) for r in g.reasons), m


def test_a_labelled_default_is_not_a_source():
    assert not RG.is_sourced({"tier": "derived", "basis": "visit 99214 $119.71 [web:cms]. A labeled default: the counts are the modeler's"})
    assert RG.is_sourced({"tier": "derived", "basis": "0.0038 / 0.063 (PMID 35668003)"})
    assert not RG.is_sourced({"tier": "derived", "basis": "arithmetic on two assumptions"})
    assert not RG.is_sourced({"tier": "assumption", "basis": "PMID 1"})


def test_sign_crossing_parameters_are_always_drivers():
    for m, g in RG.grades().items():
        assert set(g.sign_crossing) <= set(g.drivers), m


def test_the_discount_rate_is_a_convention_in_every_model_alike():
    for m, g in RG.grades().items():
        assert "disc" not in g.drivers, m


def test_the_shipped_status_file_is_the_rule_applied_to_the_shipped_models():
    import json
    shipped = json.loads((RG.ROOT / "data" / "pediatric_registry" / "research_grade.json").read_text(encoding="utf-8"))
    assert shipped["summary"]["counts"] == RG.summary()["counts"]
    assert {m: g["level"] for m, g in shipped["models"].items()} == {m: g.level for m, g in RG.grades().items()}


def test_the_five_weakest_models_were_raised_by_evidence_not_relabelling():
    """2026-10-16: CHI, NF1, Gaucher, HFI and HHT had the lowest sourced shares (0.36-0.46). Their new values are recorded in
    RESEARCHED_2026_10_16 with the sources fetched that day; a searched-only entry keeps its value and tier."""
    for m in ("chi", "nf1", "gaucher", "hfi", "hht"):
        rec = PM.RESEARCHED_2026_10_16[m]
        moved = {k: r for k, r in rec.items() if not r.get("searched_only")}
        assert moved, m
        for k, r in rec.items():
            if r.get("searched_only"):
                assert r["now"] == r["was"] and r["tier"] == r["was_tier"], (m, k)
                assert "searched 2026-10-16" in PM.MODELS[m][1][k]["basis"], (m, k)
