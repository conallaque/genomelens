# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PGX_TREE_SILENT_PARAMETER_DEFAULTS: a missing parameter is reported, not priced off a constant.

`_pgx_findings` read `p_rx`, `p_adr`, `rrr` and `adr_cost` with fallbacks of
0.10, 0.15, 0.50 and $10,000, so a row that lost a key was priced on numbers
nobody sourced and looked like any other row. `value_of_information` had the
same pattern on the other surface: a pathway without an `intervention` priced
at $100 (pgx) or $500 (coi), and an unknown `pgx_key` fell to the generic row.

Every current row declares everything, so nothing printed changes; the tests
below plant the missing key and pin the refusal, and pin that complete rows
are untouched.

Synthetic inputs only.
"""
from __future__ import annotations

import copy

import pandas as pd
import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ.pathway import economic_refusal

TREE = ("p_rx", "p_adr", "rrr", "adr_cost")
PM = {"phenotype": "Poor Metabolizer", "confidence": "high"}
IM = {"phenotype": "Intermediate Metabolizer", "confidence": "high"}


def _without(monkeypatch, gene, key):
    table = copy.deepcopy(he.PGX_ECONOMICS)
    del table[gene][key]
    monkeypatch.setattr(he, "PGX_ECONOMICS", table)


# ── the producer ─────────────────────────────────────────────────────────

def test_every_current_row_declares_the_whole_tree():
    """Why the defaults were latent, and the pin that says so."""
    for gene, row in he.PGX_ECONOMICS.items():
        for k in TREE:
            assert row.get(k) is not None, (gene, k)


@pytest.mark.parametrize("key", TREE)
def test_a_missing_tree_parameter_is_reported_not_priced(monkeypatch, key):
    old = {"p_rx": 0.10, "p_adr": 0.15, "rrr": 0.50, "adr_cost": 10_000}
    econ = he.PGX_ECONOMICS["CYP2C19"]
    chain = {**{k: econ[k] for k in TREE}, key: old[key]}
    would_have_booked = round(chain["p_rx"] * chain["p_adr"] * chain["rrr"]
                              * chain["adr_cost"])
    assert would_have_booked > 0, "vacuous: the old default priced nothing"
    _without(monkeypatch, "CYP2C19", key)
    (rec,) = he._pgx_findings({"CYP2C19": PM})
    assert rec["outcome_value"] is None and rec["qaly_gain"] is None
    assert rec["registry_basis"] == "actionable-unvalued"
    assert rec["missing_parameters"] == [key]
    assert "not a figure of zero" in rec["not_valued_reason"]
    assert key in rec["not_valued_reason"]
    assert rec["clinically_actionable"] is True
    assert "p_rx=0.1 " not in rec["evidence"] and "10,000" not in rec["evidence"]
    assert economic_refusal(rec)


def test_a_missing_parameter_is_not_booked_through_the_full_path(monkeypatch):
    _without(monkeypatch, "CYP2C19", "p_adr")
    res = he.analyze_health_economics({"pgx_summary": {"CYP2C19": PM}}, None)
    (row,) = res["findings_with_economics"]
    assert row["registry_basis"] == "actionable-unvalued"
    assert row["outcome_value"] is None and row["qaly_gain"] is None
    assert row["roi"] is None and row["npv_3year"] is None
    assert not row.get("result_bookable")
    assert he.analyze_personal_economics(res)["items"] == []
    for block in ("payer_impact", "clinic_dashboard"):
        assert not res[block].get("total_benefit")


def test_the_unvalued_row_never_displaces_a_valued_sibling(monkeypatch):
    """TPMT and NUDT15 share the thiopurine decision. A NUDT15 row that lost a
    key must not delete TPMT's valued row, in either order of arrival."""
    _without(monkeypatch, "NUDT15", "p_adr")
    for order in (("TPMT", "NUDT15"), ("NUDT15", "TPMT")):
        res = he.analyze_health_economics(
            {"pgx_summary": {g: IM for g in order}}, None)
        rows = res["findings_with_economics"]
        assert [r["gene"] for r in rows] == ["TPMT"], order
        assert rows[0]["registry_basis"] != "actionable-unvalued"
        assert rows[0]["outcome_value"] == round(
            he.PGX_ECONOMICS["TPMT"]["p_rx"] * he.PGX_ECONOMICS["TPMT"]["p_adr"]
            * he.PGX_ECONOMICS["TPMT"]["rrr"] * he.PGX_ECONOMICS["TPMT"]["adr_cost"])


def test_an_event_cost_declared_not_established_is_not_a_missing_parameter(monkeypatch):
    """`adr_cost_established: False` is the existing, typed way to say the cost has no
    source. That row keeps its health value and says its cost offset is not established."""
    table = copy.deepcopy(he.PGX_ECONOMICS)
    del table["SLCO1B1"]["adr_cost"]
    table["SLCO1B1"]["adr_cost_established"] = False
    monkeypatch.setattr(he, "PGX_ECONOMICS", table)
    (rec,) = he._pgx_findings({"SLCO1B1": {"phenotype": "Poor Function",
                                           "confidence": "high"}})
    assert rec["cost_offset_state"] == "NOT_ESTABLISHED"
    assert rec["outcome_value"] is None and rec["qaly_gain"] is not None
    assert rec.get("registry_basis") != "actionable-unvalued"
    assert "missing_parameters" not in rec


def test_a_genotype_that_changes_no_care_is_still_a_zero_delta(monkeypatch):
    """The tree is not needed to say the genotype changes nothing."""
    _without(monkeypatch, "CYP2C19", "p_rx")
    (rec,) = he._pgx_findings({"CYP2C19": {"phenotype": "Rapid Metabolizer",
                                           "confidence": "high"}})
    assert rec["decision_state"] == "ZERO_DECISION_DELTA"
    assert rec.get("registry_basis") != "actionable-unvalued"
    assert rec["not_valued_reason"].startswith("Valued at zero")


def test_complete_rows_are_priced_exactly_as_before():
    """The change touches only a row that lacks a key: every complete row is
    its own chain, rounded the way it always was."""
    checked = 0
    for gene, e in he.PGX_ECONOMICS.items():
        recs = he._pgx_findings({gene: PM})
        if not recs or recs[0].get("effect_not_measured"):
            continue
        # a gene that informs more than one declared decision has one more row per extra decision (lane B, B17); this is the gene's own row
        assert len(recs) == 1 + len(he.PGX_EXTRA_DECISION_ROWS.get(gene, ())), gene
        rec = recs[0]
        assert rec["outcome_value"] == round(
            e["p_rx"] * e["p_adr"] * e["rrr"] * e["adr_cost"]), gene
        assert rec["qaly_gain"] == round(
            e["p_rx"] * e["p_adr"] * e["rrr"] * e["qaly_gain"], 4), gene
        assert "missing_parameters" not in rec
        checked += 1
    assert checked >= 8, "vacuous"


# ── value of information ─────────────────────────────────────────────────

PGX_OK = {"kind": "pgx", "pgx_key": "HLA-B*57:01/abacavir",
          "confidence": "moderate", "horizon": 20, "intervention": 100.0}


def test_a_pgx_pathway_needs_an_intervention_and_a_known_key():
    assert voi.missing_pathway_fields(PGX_OK) == []
    assert voi.missing_pathway_fields(
        {k: v for k, v in PGX_OK.items() if k != "intervention"}) == [
        "intervention"]
    gaps = voi.missing_pathway_fields({**PGX_OK, "pgx_key": "NOT-A-KEY/drug"})
    assert len(gaps) == 1 and "NOT-A-KEY/drug" in gaps[0]
    # the generic row is a declared key, chosen by name, and stays usable
    assert voi.missing_pathway_fields({**PGX_OK, "pgx_key": "PGx-generic"}) == []


def test_a_coi_pathway_needs_an_intervention_too():
    coi = {"kind": "coi", "coi_key": "CAD", "p_event": 0.2, "rrr": 0.3,
           "qaly": 0.5, "intervention": 500.0}
    assert voi.missing_pathway_fields(coi) == []
    assert voi.missing_pathway_fields(
        {k: v for k, v in coi.items() if k != "intervention"}) == ["intervention"]


def test_pricing_an_incomplete_pathway_raises_instead_of_defaulting():
    bare = {k: v for k, v in PGX_OK.items() if k != "intervention"}
    with pytest.raises(ValueError, match="intervention"):
        voi._finding_nmb(bare, 100_000.0, 0.03)
    with pytest.raises(ValueError, match="not a row of PGX_CEA"):
        voi._finding_nmb({**PGX_OK, "pgx_key": "NOT-A-KEY/drug"}, 100_000.0, 0.03)


def test_a_complete_pathway_prices_as_it_did():
    """$100 was the default, so a pathway that carries its own $100 is the
    same number: the guard removes the fallback, not the arithmetic."""
    nmb, dcost, dqaly, interv = voi._finding_nmb(PGX_OK, 100_000.0, 0.03)
    c = voi.PGX_CEA["HLA-B*57:01/abacavir"]
    assert interv == pytest.approx(100.0 * c["p_rx"])
    assert dqaly > 0 and dcost > 0
    assert nmb == pytest.approx(dqaly * 100_000.0 + dcost - interv)


def test_an_incomplete_pathway_is_routed_to_the_unvalued_list(monkeypatch):
    """The routing at the boundary, end to end: reported, never priced."""
    bare = {k: v for k, v in PGX_OK.items() if k != "intervention"}
    bare.update(label="Incomplete pathway", econ_inert=False)
    monkeypatch.setattr(voi, "_collect", lambda *a, **k: [dict(bare)])
    out = voi.analyze_value_of_information(
        economics_result={"findings_with_economics": []},
        person={"sex": "male", "age": 50}, input_type="wgs", seed=1)
    assert out["n_findings"] == 0
    assert any(u.get("finding") == "Incomplete pathway"
               and "intervention" in u.get("reason", "")
               for u in out["unvalued_findings"])


def test_the_generic_row_is_not_what_an_unknown_key_falls_to():
    import inspect
    src = inspect.getsource(voi._finding_nmb)
    assert 'PGX_CEA.get(' not in src and '"PGx-generic"' not in src
    assert 'f.get("intervention"' not in src
