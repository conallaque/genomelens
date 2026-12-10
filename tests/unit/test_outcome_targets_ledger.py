# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A5 (2026-11-23; review Q6): the outcome-targets ledger, recomputed on every run.

Each entry of `data/validation/outcome_targets.json` compares a model output with a target outside the model. This module
recomputes every entry and fails when a stored value or result differs from the recomputation: a miss cannot grow, and a
pass cannot break, without the ledger changing. A miss is a recorded state, never an expected failure, and nothing is tuned
toward its target (D-031). The validation record's counts are computed from the ledger.

PUBLIC AND SYNTHETIC DATA ONLY: the CAD entries read 1000 Genomes phase 3 genotypes (data/validation/fixtures).
"""
from __future__ import annotations

import json

import pytest

from econ.audit import outcome_targets as ot
from econ.qualification import validation_record as vr

ENTRIES = ot.load()


def _same(stored, fresh):
    """Equal, with floats compared at the precision the ledger stores them."""
    if isinstance(stored, dict):
        return stored.keys() == fresh.keys() and all(_same(stored[k], fresh[k]) for k in stored)
    if isinstance(stored, list):
        return len(stored) == len(fresh) and all(_same(a, b) for a, b in zip(stored, fresh, strict=True))
    if isinstance(stored, float) or isinstance(fresh, float):
        return fresh == pytest.approx(stored, rel=1e-9, abs=1e-9)
    return stored == fresh


@pytest.mark.parametrize("entry", ENTRIES, ids=[e["id"] for e in ENTRIES])
def test_every_entry_recomputes_to_what_the_ledger_records(entry):
    fresh = ot.recompute(entry)
    assert fresh["result"] == entry["result"], (entry["id"], fresh["result"], entry["result"])
    assert _same(entry["observed"], fresh["observed"]), (entry["id"], fresh["observed"])


def test_every_entry_is_complete_and_its_kind_known():
    ids = [e["id"] for e in ENTRIES]
    assert len(ids) == len(set(ids)), "duplicate ids"
    for e in ENTRIES:
        assert e["kind"] in ot.KINDS and e["result"] in ot.RESULTS
        assert e["quantity"]["function"].startswith("econ.audit.outcome_targets:")
        assert e["source"]["citation"] and e["source"]["retrieved"] and e["tolerance_rule"]
        assert isinstance(e["independent"], bool)


def test_the_first_observed_outcome_entries_are_recorded_as_found():
    by = {e["id"]: e for e in ENTRIES}
    assert by["hfe_untreated_morbidity_melbourne"]["result"] == ot.MISS
    assert by["hfe_untreated_morbidity_melbourne"]["observed"]["value"] == pytest.approx(0.7235, abs=1e-4)
    assert by["hfe_untreated_mortality_ukbiobank"]["result"] == ot.CONSISTENT
    assert by["cad_prs_percentile_at_or_above_80"]["result"] == ot.MISS
    assert by["cad_prs_percentile_at_or_above_80"]["observed"]["EUR"]["share"] == pytest.approx(0.2584, abs=1e-4)
    assert all(by[k]["independent"] for k in ("hfe_untreated_morbidity_melbourne", "hfe_untreated_mortality_ukbiobank",
                                              "cad_prs_percentile_at_or_above_80", "cad_prs_percentile_at_or_above_95"))


def test_each_restated_adult_row_is_inverted_to_its_source_terms():
    rows = [e for e in ENTRIES if e.get("count_as") == "restated_values_inverted_to_source_terms"]
    assert {e["quantity"]["args"]["key"] for e in rows} == {"carrier_hboc", "carrier_fh", "carrier_lynch", "clopidogrel", "dpyd",
                                                           "prs_cad_statin"}
    by = {e["id"]: e["result"] for e in rows}
    # the CAD in-band decision carried no price year, so its 2019-dollar cost was not restated (the D-038 leak): a miss as found on 2026-11-23,
    # fixed on 2026-11-25 (E-102); it inverts to the source's printed terms like the other seven
    assert by["prs_cad_statin_restated_terms"] == ot.PASS
    assert set(by.values()) == {ot.PASS}


def test_a_restatement_applied_twice_would_be_caught(monkeypatch):
    """The inversion is not a tautology: if the engine's terms carried the cost restated twice, the inverted ICER would leave
    the source's rounding and the entry would miss."""
    from econ.totals import modeled_total as mt
    e = next(x for x in ENTRIES if x["id"] == "carrier_hboc_age30_restated_icer")
    real = mt._carrier_value_terms

    def twice(cv, row, caveats, **kw):
        t = real(cv, row, caveats, **kw)
        h = dict(t.health, dcost_2019=t.health["dcost_2019"] * mt.price_factor(cv.cost_year))
        return t._replace(health=h)

    monkeypatch.setattr(mt, "_carrier_value_terms", twice)
    assert ot.recompute(e)["result"] == ot.MISS


def test_the_validation_record_counts_come_from_the_ledger():
    b = vr.build()
    assert b["counts"] == ot.record_counts(ENTRIES)
    assert b["counts"]["externally_validated_against_observed_outcomes"] == 0
    assert [r["id"] for r in b["observed_outcomes"]] == [e["id"] for e in ENTRIES
                                                        if e.get("count_as") == "checked_against_observed_outcomes"]
    # A19 (2026-11-24): the calibrated HFE model's untreated mortality no longer reaches UK Biobank's interval, a fourth recorded miss
    assert "4 miss and 1 is consistent" in b["statement"]


def test_the_ledger_is_aggregate_only():
    """No sample identifier and no genotype in the ledger itself: the public genotypes stay in the fixtures."""
    raw = json.dumps(ENTRIES)
    assert "HG0" not in raw and "NA1" not in raw and "0|1" not in raw
