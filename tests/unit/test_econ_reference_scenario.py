# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§62: the synthetic reference scenario builds and carries every category.

The parity invariant over its artifacts lives in test_econ_parity.py; this
file pins the scenario itself, so a change that silently drops a category
fails here rather than making the parity check vacuous.
"""
from __future__ import annotations

import pytest

from econ.result_qualification import ResultQualification as R


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import build
    return build()


def test_every_surface_is_present(built):
    got = {s.value for s in built["qualified"].surfaces_present}
    assert {"pgx_findings", "pooled_economics", "value_of_information",
            "replacement_testing", "reproductive", "personal_items"} <= got


def test_the_categories_the_scenario_promises(built):
    rows = built["economics_result"]["findings_with_economics"]
    basis = {r.get("gene") or r.get("finding"): r.get("registry_basis")
             for r in rows}
    assert basis["HLA-B*58:01"] == "actionable-unvalued"
    assert basis["CCR5"] == "signal-only"
    assert basis["OPRM1"] == "source-genre-mismatch"
    states = {r.qualification.status for r in built["qualified"].results}
    assert {R.UNRESOLVED, R.REFUSED} <= states


def test_only_decision_model_rows_qualify(built):
    """The pooled model and every legacy surface still qualify nothing; the
    headline is the decision-model rows whose every input is sourced
    (2026-09-27), summed by the ledger, and nothing else."""
    q = built["qualified"]
    rec = q.reconciliation()
    assert rec["contributions"]
    assert all(c["benefit_id"].startswith("benefit:modeled:")
               for c in rec["contributions"])
    # the contributions the producer's own rows imply, independently of the
    # adapter: selected, every input sourced
    from econ.modeled_total import EVIDENCE_SUPPORTED
    mt0 = built["voi_result"]["modeled_total"]
    want = [d for d in mt0["decisions"] if d["status"] in EVIDENCE_SUPPORTED
            and d.get("nmb") is not None and not d.get("today_missing")]
    assert {c["benefit_id"] for c in rec["contributions"]} == {
        f"benefit:modeled:{d['decision']}" for d in want}
    assert rec["headline_value"] == pytest.approx(
        sum(float(d["nmb"]) for d in want), abs=0.01)
    mt = built["voi_result"]["modeled_total"]
    assert rec["headline_value"] == pytest.approx(
        mt["evidence_supported_value"], abs=0.01)


def test_the_scenario_is_synthetic(built):
    assert built["payload"].metadata.is_synthetic is True
