# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report bypass, now closed — and the invariant that keeps it closed.

WHAT THIS FILE USED TO ASSERT. It pinned the defect: `report.html` was built
by `build_html_report`, which never called `build_report_payload`, so there
were two economics stacks with one schema between them and the schema-less one
had the PDF. Nine renderer functions emitted money or QALYs; five fired on a
realistic input; one consulted a qualification.

WHAT CHANGED. Producer output is now converted to `EconomicResult` objects by
`econ.qualified_surface.collect()` BEFORE rendering, and both
`report/renderers.py` and `report/payload.py` read that one function. The four
renderers that still build figures independently are SUPPRESSED in
PERSONAL_LOCAL rather than labeled — labeling a number nobody qualified was
explicitly the wrong fix.

`test_personal_readiness_tracks_the_bypass_in_both_directions` is the one that
must keep passing whatever happens next: a gate that reports READY while the
bypass is open is the single most dangerous failure mode here, because it is
the one that would get a real genome analyzed under a false assurance.
"""
from __future__ import annotations

import inspect

import pytest


# ── the qualified path is wired ──────────────────────────────────────────

def test_the_html_renderer_reads_the_canonical_collector() -> None:
    from report import renderers
    src = renderers.source_text()
    assert "qualified_surface" in src
    assert "build_qualified_economics_html" in src
    assert "{qualified_economics_html}" in src, (
        "the block is computed but never placed in the document")


def test_the_payload_carries_the_canonical_set() -> None:
    from report import payload
    src = inspect.getsource(payload)
    assert "qualified_surface" in src
    assert "qualified_economics" in src


def test_personal_mode_suppresses_the_independent_renderers() -> None:
    from report import renderers
    src = renderers.source_text()
    assert "PERSONAL_LOCAL" in src
    assert '_suppress' in src
    assert 'voi_html = ""' in src, (
        "the independently-computed VOI renderer is not suppressed")


def test_the_renderer_cannot_construct_a_figure() -> None:
    """§4: qualification attaches before rendering, so the renderer must
    have no producer to call and nothing to sum."""
    from report.renderers import build_qualified_economics_html
    src = inspect.getsource(build_qualified_economics_html)
    for forbidden in ("analyze_health_economics", "substitution_value",
                      "run_markov", "PGX_ECONOMICS", "sum("):
        assert forbidden not in src, forbidden
    assert list(inspect.signature(
        build_qualified_economics_html).parameters) == ["qualified"]


# ── the readiness gate tracks it, in both directions ─────────────────────

def test_personal_readiness_tracks_the_bypass_in_both_directions() -> None:
    """The invariant. Whichever way the code goes, the gate must agree with
    it — a false READY is the failure that matters."""
    import inspect as _i
    from core.personal_readiness import Verdict, evaluate_readiness
    from report import payload as pay
    from report import renderers as ren
    wired = ("qualified_surface" in ren.source_text()
             and "qualified_surface" in _i.getsource(pay)
             and "{qualified_economics_html}" in ren.source_text())
    check = next(c for c in evaluate_readiness(suite=(13, 2864, 14)).checks
                 if c.dimension == "report_bypass_closed")
    assert check.verdict is (Verdict.PASS if wired else Verdict.FAIL)


def test_the_surfaces_check_passes_and_names_what_it_measured() -> None:
    from core.personal_readiness import Verdict, evaluate_readiness
    check = next(c for c in evaluate_readiness(suite=(13, 2864, 14)).checks
                 if c.dimension == "all_economic_surfaces_qualified")
    assert check.verdict is Verdict.PASS
    assert "live surfaces" in check.detail
    for surface in ("pgx_findings", "pooled_economics",
                    "value_of_information", "replacement_testing",
                    "reproductive", "prevent_economics"):
        assert surface in check.evidence, surface


def test_an_unmeasured_dimension_blocks_rather_than_passes() -> None:
    from core.personal_readiness import Verdict
    assert Verdict.UNKNOWN.blocks is True
    assert Verdict.FAIL.blocks is True
    assert Verdict.PASS.blocks is False


def test_the_gate_cannot_be_forced_ready() -> None:
    from core.personal_readiness import evaluate_readiness
    sig = inspect.signature(evaluate_readiness)
    for bad in ("force", "override", "skip", "assume_ready", "ignore"):
        assert bad not in sig.parameters


@pytest.mark.parametrize("quantity", ["ΔLY", "ΔQALY", "ΔCost", "NMB",
                                      "VOI"])
def test_every_named_quantity_appears_in_the_canonical_set(quantity
                                                            ) -> None:
    """The seven surfaces the previous tranche reported as unqualified are
    now represented, quantity by quantity."""
    from econ import health_economics as he
    from econ.qualified_surface import collect
    econ = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype":
                                              "Poor Metabolizer"}}},
        snps_df=None)
    q = collect(economics_result=econ,
                voi_result={"pooled_economics": {"available": True, "cea": {
                    "inmb": -1.0, "incremental_qaly": 0.1,
                    "incremental_cost": 1.0}}},
                substitution_econ={"total_usd": 1.0, "basis": "x"},
                reproductive_econ={"display": {}}, personal_econ=econ)
    assert quantity in {r.quantity for r in q.results}, quantity
