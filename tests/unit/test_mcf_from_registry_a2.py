# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A2 (2026-11-22): the marginal cost fraction read from the registry.

`value_of_information.MARGINAL_COST_FRACTION` was a typed 0.60 used by `_finding_nmb`, and `health_economics` fell back
to a second typed 0.60. Both now read the registry's `marginal_cost_fraction` (0.60, an assumption since D-045) at call
time. The point value stays 0.60, so no output moves. Which range stands is the project's decision and is not changed
here: the registry varies it 0.40-0.80 (beta) in the pooled PSA, while a code comment says ~50-70%.

SYNTHETIC INPUTS ONLY.
"""
from __future__ import annotations

import inspect

import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ import params as ep
from econ.methods import engine as ee

_COI = {"kind": "coi", "coi_key": "CAD", "p_event": 0.2, "rrr": 0.3, "qaly": 1.0, "intervention": 500.0, "horizon": 25,
        "haircut": 1.0}


def test_the_point_value_stays_the_registrys_0_60():
    assert ep.base("marginal_cost_fraction") == pytest.approx(0.60)
    assert voi.MARGINAL_COST_FRACTION == he._MARGINAL_COST_FRACTION == he._marginal_cost_fraction() == pytest.approx(0.60)


def test_no_typed_fraction_remains():
    assert "MARGINAL_COST_FRACTION = 0.60" not in inspect.getsource(voi)
    assert "_MARGINAL_COST_FRACTION = 0.60" not in inspect.getsource(he)


def test_finding_nmb_reads_the_registry_at_call_time():
    base = voi._finding_nmb(_COI, 100_000.0, 0.03)[1]
    with ep.overridden({"marginal_cost_fraction": 0.40}):
        low = voi._finding_nmb(_COI, 100_000.0, 0.03)[1]
    assert low == pytest.approx(base * 0.40 / 0.60)


def test_the_pgx_branch_reads_it_too():
    key = next(iter(voi.PGX_CEA))
    f = {"kind": "pgx", "pgx_key": key, "intervention": 200.0, "horizon": 10, "haircut": 1.0, "label": key}
    assert not voi.missing_pathway_fields(f), voi.missing_pathway_fields(f)
    base = voi._finding_nmb(f, 100_000.0, 0.03)[1]
    with ep.overridden({"marginal_cost_fraction": 0.80}):
        high = voi._finding_nmb(f, 100_000.0, 0.03)[1]
    if base:
        assert high == pytest.approx(base * 0.80 / 0.60)


def test_the_personal_sheet_reads_it_at_call_time():
    fake = {"findings_with_economics": [{"finding": "synthetic", "outcome_value": 100_000, "prevalence": 0.5,
                                         "qaly_gain": 2.0, "cost": 500, "confidence": "high"}]}
    base = he.analyze_personal_economics(fake)["total_avoided"]
    with ep.overridden({"marginal_cost_fraction": 0.40}):
        low = he.analyze_personal_economics(fake)["total_avoided"]
    assert base > 0 and low < base


def test_the_pooled_engine_already_samples_the_registrys_range():
    """What the project's question rests on: the pooled PSA already draws the fraction from the registry's beta."""
    p = ep.get("marginal_cost_fraction")
    assert (p.dist, p.low, p.high) == ("beta", 0.40, 0.80)
    pools = ee.pool_findings([ee.Finding(label="x", coi_key="CAD", p_event=0.2, rrr=0.3, haircut=1.0,
                                         intervention_cost=0.0, source_category="")])
    with ep.overridden({"marginal_cost_fraction": 0.40}):
        assert ee.evaluate_pools(pools)["cea"]["marginal_cost_fraction"] == pytest.approx(0.40)


def test_the_comment_states_the_registrys_range():
    """Decided by the coordinator on the project's delegation (2026-11-23): the registry's 0.40-0.80 stands."""
    src = inspect.getsource(voi)
    block = src[src.index("# MARGINAL vs AVERAGE COST"):src.index("MARGINAL_COST_FRACTION = _econ_params")]
    p = ep.get("marginal_cost_fraction")
    assert f"{p.low:.2f}-{p.high:.2f}" in block
    assert "THE RANGE IS THE REGISTRY'S" in block
