# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One clinical decision reached by two genomic routes is worth one payoff.

TPMT and NUDT15 are separate genes and separate findings, but thiopurine
dosing is ONE decision and they share `benefit:pgx:thiopurines_...`. A genome
carrying both deficiencies must not report that decision's payoff twice.

`EconResolution.claims_benefit` already guards this for present value. It
requires a non-None `nmb`, and a CONDITIONAL row has none by definition, so
conditional and scenario totals were summed per row and leaked the duplicate.
"""

from __future__ import annotations

import dataclasses

import pytest

from core.clinical_state import ParameterFit
from econ.gateway import resolve_all, total_present_value
from econ.pgx_pathways import PATHWAYS_BY_GENE, spec_for
from pgx.core import analyze_pgx
from pgx.state import resolve_pgx_state
from tools.synthetic_cohort import build_cohort


def _measured_nudt15(p):
    """NUDT15 as it would be if its dose-reduction effect had been measured
    at TPMT's 0.89. Since 2026-10-14 the real pathway is unpriced (no trial has
    measured the effect), so the real genome reaches the thiopurine decision
    through TPMT alone and the duplicate this file guards cannot arise from it.
    The supposition is what exercises the rule."""
    return dataclasses.replace(p, parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
                               relative_risk_reduction=0.89)


def _resolutions(study_id: str, *, nudt15_measured: bool = True):
    spec, df = next(c for c in build_cohort() if c[0].study_id == study_id)
    per_gene = analyze_pgx(df)["per_gene"]
    pairs = []
    for gene, pathways in PATHWAYS_BY_GENE.items():
        g = per_gene.get(gene)
        if not g:
            continue
        state = resolve_pgx_state(gene, phenotype=g.get("phenotype_code") or "",
                                  callset="synthetic", caller="synthetic")
        if state.finding is None:
            continue
        for p in pathways:
            if gene == "NUDT15" and nudt15_measured:
                p = _measured_nudt15(p)
            pairs.append((state.finding, spec_for(p)))
    return resolve_all(pairs)


def test_the_shared_benefit_case_is_present_in_the_fixture():
    """Anti-vacuity: without two routes to one benefit there is nothing to
    deduplicate and every assertion below would pass trivially."""
    ids = [r.economic_benefit_id for r in _resolutions("SYN-007")]
    assert len(ids) != len(set(ids)), (
        "no benefit id is reached by two routes in this genome, so the "
        "duplicate guard is untested")


def test_one_decision_reached_twice_is_counted_once():
    totals = total_present_value(_resolutions("SYN-007"))
    assert totals["n_conditional_routes_collapsed"] >= 1, (
        "no route was collapsed, so deduplication did not run")
    assert totals["n_conditional_benefits"] < totals["n_conditional"], (
        "distinct benefits should be fewer than conditional rows here")


def test_the_payoff_equals_the_distinct_benefit_total():
    """The discriminating number, computed independently of the engine."""
    rs = _resolutions("SYN-007")
    conditional = [r for r in rs if r.conditional
                   and r.conditional.value_if_triggered is not None]
    assert conditional, "vacuous: no conditional payoffs"

    # NO FLOOR AT ZERO, here or in the engine: clopidogrel's payoff is
    # negative since 2026-10-14, and a 0.0 default turned it into a zero.
    per_benefit: dict[str, float] = {}
    for r in conditional:
        v = float(r.conditional.value_if_triggered)
        k = r.economic_benefit_id
        per_benefit[k] = v if k not in per_benefit else max(per_benefit[k], v)
    expected = sum(per_benefit.values())
    naive = sum(float(r.conditional.value_if_triggered) for r in conditional)
    assert naive > expected, (
        "the naive per-row sum does not exceed the per-benefit sum, so this "
        "fixture cannot demonstrate the double count")

    assert total_present_value(rs)["conditional_value_if_triggered"] == \
        pytest.approx(expected)


def test_carrying_both_deficiencies_is_not_worth_more_than_carrying_one():
    """The behavioral statement of the bug.

    Thiopurine dosing is one decision. A genome that reaches it through both
    TPMT and NUDT15 has not acquired a second decision to make.
    """
    both = total_present_value(_resolutions("SYN-007"))
    tpmt_only = total_present_value(_resolutions("SYN-005"))
    assert both["conditional_value_if_triggered"] == pytest.approx(
        tpmt_only["conditional_value_if_triggered"])


def test_the_real_nudt15_route_carries_no_payoff_to_double_count():
    """As the pathways stand, NUDT15's effect is not established, so its
    route reports no conditional payoff at all, rather than a second one or a
    negative placeholder."""
    rs = _resolutions("SYN-007", nudt15_measured=False)
    nudt15 = [r for r in rs if r.finding_id == "pgx:NUDT15"]
    assert nudt15 and all(r.conditional is not None
                          and r.conditional.value_if_triggered is None
                          for r in nudt15)
    assert total_present_value(rs)["conditional_value_if_triggered"] == \
        pytest.approx(total_present_value(
            _resolutions("SYN-005"))["conditional_value_if_triggered"])
