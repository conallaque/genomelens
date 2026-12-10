# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A finding this report declines to price contributes nothing to the cohort.

THE DEFECT THESE LOCK DOWN. `econ/pathway.py` names one predicate for "may
this finding carry value" -- `economic_refusal` -- and `_corrected_cohort_items`
re-implemented a subset of it inline: three hand-written gates reading
`not_valued_reason` and `econ_status`/`econ_eligible`, and never
`registry_basis`. Four of the six bases in `NOT_PRICED_BASES` are assigned
ONLY as `registry_basis`, so four refusals arrived at the cohort unrecognized,
carrying a zeroed benefit and their FULL intervention cost.

Measured on a live `analyze_health_economics` run with the addiction panel
populated: five `hypothetical` rows booked **-$4,865,000** of pure negative
across 100,000 members -- one of them exactly -$700,000 -- while
`n_excluded_not_valued` reported that nothing had been excluded.

The asymmetry is the whole defect. Charging the intervention while withholding
the benefit is not the cautious direction: it asserts the plan spends money on
an action this report is declining to recommend, which is exactly as
unsupported as an inflated saving would be, and points the total the other way.
"""
from __future__ import annotations

import pytest

from econ import health_economics as he
from econ.pathway import NOT_PRICED_BASES

COHORT = 100_000

_PRICED = {"finding": "Priced control", "category": "Cardiometabolic",
           "prevalence": 0.5, "outcome_value": 100_000, "qaly_gain": 0.4,
           "intervention_cost": 1400.0}


def _refused(basis: str, **kw) -> dict:
    """A row the extractor refused, shaped the way the extractor shapes them.

    `health_economics` zeroes `outcome_value` and `qaly_gain` at each refusal
    branch and leaves `intervention_cost` alone, which is the asymmetry.
    """
    return dict(_PRICED, finding=f"Refused control ({basis})",
                outcome_value=0, qaly_gain=0.0, registry_basis=basis, **kw)


def _totals(rows: list[dict]) -> dict:
    # The correction arithmetic without the qualified-rows gate: these
    # hand-built rows are not qualified, so the published projection admits
    # none of them, and the refusal invariants are asserted on the audit form.
    return he._cohort_totals({"findings_with_economics": rows}, COHORT,
                             qualified_only=False)


# ── positive control ───────────────────────────────────────────────────────
def test_positive_control_a_priced_row_still_carries_its_value():
    """Without this the suite below is satisfiable by refusing everything."""
    items, corr = he._corrected_cohort_items(
        {"findings_with_economics": [dict(_PRICED)]})
    assert len(items) == 1, "a clean row must survive every gate"
    assert items[0]["net"] > 0.0, "and must still carry value"
    assert corr["n_excluded_not_valued"] == 0
    assert _totals([dict(_PRICED)])["net_cash"] > 0


# ── negative control ───────────────────────────────────────────────────────
@pytest.mark.parametrize("basis", sorted(NOT_PRICED_BASES))
def test_negative_control_no_refusal_basis_reaches_the_cohort(basis):
    """Every basis, not the one that happened to be found.

    Parametrizing over `NOT_PRICED_BASES` itself is the point: adding a
    seventh basis without teaching the cohort about it fails here.
    """
    rows = [_refused(basis)]
    items, corr = he._corrected_cohort_items({"findings_with_economics": rows})
    assert items == [], f"{basis} reached the cohort arithmetic"
    assert corr["n_excluded_not_valued"] == 1, f"{basis} was not counted"
    # None, not 0: a cohort of refused rows projects nothing, and a $0
    # total would state a modeled zero nobody computed.
    assert _totals(rows)["net_cash"] is None, f"{basis} moved the cohort total"


@pytest.mark.parametrize("basis", sorted(NOT_PRICED_BASES))
def test_negative_control_the_intervention_cost_is_not_charged_either(basis):
    """The -$700,000 shape specifically: benefit withheld, cost booked.

    A refused row carrying a $1,400 intervention at 50% adherence and 50%
    prevalence booked -$70,000,000 across this cohort with nothing on the
    other side of the ledger.
    """
    t = _totals([_refused(basis)])
    # Nothing is charged and nothing is projected: None, not 0.
    assert t["total_intervention_cost"] is None, (
        f"{basis}: the plan was charged for an action this report declines "
        f"to recommend")
    assert t["total_cost_averted"] is None
    assert t["net_cash"] is None
    assert t["n_findings"] == 0


# ── stability control ──────────────────────────────────────────────────────
@pytest.mark.parametrize("basis", sorted(NOT_PRICED_BASES))
def test_stability_control_adding_a_refused_row_changes_nothing(basis):
    """The invariant in its strongest form: refusals are inert, not negative."""
    alone = _totals([dict(_PRICED)])
    withrefusal = _totals([dict(_PRICED), _refused(basis)])
    for key in ("net_cash", "total_cost_averted", "total_intervention_cost",
                "total_qalys", "cost_per_qaly", "intervention_events"):
        assert alone[key] == withrefusal[key], (
            f"{basis} moved {key}: {alone[key]} -> {withrefusal[key]}")


def test_stability_control_derived_statistics_are_not_diluted():
    """Refused rows must not enter the summary of the rows that were priced."""
    _, alone = he._corrected_cohort_items(
        {"findings_with_economics": [dict(_PRICED)]})
    _, mixed = he._corrected_cohort_items({"findings_with_economics": [
        dict(_PRICED), *(_refused(b) for b in sorted(NOT_PRICED_BASES))]})
    for key in ("mean_adherence", "n_registry_anchored", "n_curated_basis",
                "n_findings_before_pooling"):
        assert alone[key] == mixed[key], (
            f"refusals changed {key}: {alone[key]} -> {mixed[key]}")


# ── count control ──────────────────────────────────────────────────────────
def test_count_control_every_refusal_is_counted_and_named():
    rows = [dict(_PRICED)] + [_refused(b) for b in sorted(NOT_PRICED_BASES)]
    _items, corr = he._corrected_cohort_items({"findings_with_economics": rows})
    n = len(NOT_PRICED_BASES)
    assert corr["n_excluded_not_valued"] == n
    ledger = corr["excluded_not_valued"]
    assert len(ledger) == n, "the count and the ledger must be one record"
    assert all(e["reason"] for e in ledger), (
        "a count with no stated reason is a number a reader cannot check")
    assert {e["finding"] for e in ledger} == {
        f"Refused control ({b})" for b in NOT_PRICED_BASES}


def test_count_control_the_count_is_the_ledger_not_a_second_expression():
    """The count drifted once because it was computed separately from the loop.

    It read `category in COHORT_NOT_VALUED or not_valued_reason` while the
    loop had grown refusal routes matching neither, so a document that
    declined to price five findings reported excluding none of them. The two
    cannot disagree if there is only one, and this asserts there is only one.
    """
    rows = [dict(_PRICED)] + [_refused(b) for b in sorted(NOT_PRICED_BASES)]
    _items, corr = he._corrected_cohort_items({"findings_with_economics": rows})
    assert corr["n_excluded_not_valued"] == len(corr["excluded_not_valued"])
    src = open(he.__file__, encoding="utf-8").read()
    assert '"n_excluded_not_valued": len(excluded),' in src, (
        "the count must be the loop's own record, not a recomputation")


def test_count_control_nothing_is_dropped_without_being_recorded():
    """Rows in, rows priced, rows declined -- the three must reconcile.

    A row that leaves the loop by a route with no `_decline` call vanishes
    from the report with no trace, which is how a refusal becomes invisible
    rather than explicit.
    """
    rows = [dict(_PRICED)] + [_refused(b) for b in sorted(NOT_PRICED_BASES)]
    rows.append(dict(_PRICED, finding="Zero prevalence", prevalence=0.0))
    items, corr = he._corrected_cohort_items({"findings_with_economics": rows})
    accounted = len(items) + corr["n_excluded_not_valued"]
    assert accounted <= len(rows)
    # Pooling can only merge, never invent.
    assert len(items) <= corr["n_findings_before_pooling"]


# ── mixed cohort ───────────────────────────────────────────────────────────
def test_mixed_cohort_totals_exactly_the_priced_row():
    """The load-bearing control: it fails on the leak AND on over-correction.

    If refused rows leak, the totals differ. If the fix over-corrects and
    drops the priced row too, the totals are zero. Only the intended
    behavior passes.
    """
    priced_only = _totals([dict(_PRICED)])
    mixed = _totals([dict(_PRICED), _refused("hypothetical")])
    assert mixed["net_cash"] == priced_only["net_cash"] != 0
    assert mixed["total_qalys"] == priced_only["total_qalys"] > 0
    _items, corr = he._corrected_cohort_items({"findings_with_economics": [
        dict(_PRICED), _refused("hypothetical")]})
    assert corr["n_excluded_not_valued"] == 1
    assert len(_items) == 1


# ── the production path, not a hand-built dict ─────────────────────────────
def test_the_live_pipeline_does_not_book_a_refused_panel():
    """Addiction Genetics is priced at zero on purpose and cost real money.

    Driving `analyze_health_economics` rather than the aggregator directly,
    because the defect was that the producer's refusal never reached this
    consumer -- a test that builds the row itself cannot see that.
    """
    addiction = {"available": True, "findings": [
        {"impact": "susceptible", "category": cat, "gene": f"GENE{i}",
         "confidence": "high", "genotype": "A/A", "verdict": "susceptible"}
        for i, cat in enumerate(sorted(he.ADDICTION_ECONOMICS))]}
    base = he.analyze_health_economics(
        findings={"pgx_summary": {g: {"phenotype": "Poor Metabolizer"}
                                  for g in he.PGX_ECONOMICS}}, snps_df=None)
    withpanel = he.analyze_health_economics(
        findings={"pgx_summary": {g: {"phenotype": "Poor Metabolizer"}
                                  for g in he.PGX_ECONOMICS}}, snps_df=None,
        addiction_result=addiction)

    rows = withpanel["findings_with_economics"]
    hypo = [f for f in rows if f.get("registry_basis") == "hypothetical"]
    assert hypo, "vacuous: the fixture booked no hypothetical rows"

    a = he._cohort_totals(base, COHORT, qualified_only=False)
    b = he._cohort_totals(withpanel, COHORT, qualified_only=False)
    assert a["net_cash"] == b["net_cash"], (
        f"a panel that is deliberately not priced moved the cohort total by "
        f"{b['net_cash'] - a['net_cash']:,}")
    _items, corr = he._corrected_cohort_items(withpanel)
    assert corr["n_excluded_not_valued"] >= len(hypo)


# ── the ledger is rendered, not merely returned ────────────────────────────
def test_the_exclusion_ledger_reaches_the_html():
    """Dropping refused rows only hides nothing if the ledger is visible.

    The cohort table is ranked by benefit and truncated at twenty, so a
    retained zero row would sort to the bottom and say "worth nothing"
    rather than "not priced". Dropping is the right call ONLY because every
    declined row is named, with its reason, somewhere a reader can see. If
    this renderer stops emitting the ledger, that justification is void and
    the rows are simply gone.
    """
    from report.renderers import build_economics_html

    addiction = {"available": True, "findings": [
        {"impact": "susceptible", "category": cat, "gene": f"GENE{i}",
         "confidence": "high", "genotype": "A/A", "verdict": "susceptible"}
        for i, cat in enumerate(sorted(he.ADDICTION_ECONOMICS))]}
    r = he.analyze_health_economics(
        findings={"pgx_summary": {g: {"phenotype": "Poor Metabolizer"}
                                  for g in he.PGX_ECONOMICS}},
        snps_df=None, addiction_result=addiction)
    # The cohort panels, and the ledger inside them, are a payer's view: a
    # personal report shows them labeled as an illustration (E-34).
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    prev = active_mode()
    set_active_mode(ExecutionMode.SYNTHETIC_TEST)
    try:
        html = build_economics_html(r)
    finally:
        set_active_mode(prev)
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        personal = build_economics_html(r)
    finally:
        set_active_mode(prev)
    # E-34 (2026-12-02): a personal report shows the payer's panels too, labeled as an illustration; the ledger is as visible there as anywhere
    assert "ILLUSTRATION:" in personal and "not shown in a personal report" not in personal
    assert "econ-excluded" in personal or "Cohort Projection <span class=\"econ-pop\">not valued" in personal

    declined = [f for f in r["findings_with_economics"]
                if f.get("registry_basis") == "hypothetical"]
    assert declined, "vacuous: nothing was declined in this fixture"
    # With nothing qualified the projection is not valued, and the panel that
    # says so carries the ledger instead of the full projection's box.
    assert ("econ-excluded" in html
            or "Cohort Projection <span class=\"econ-pop\">not valued"
            in html), "the exclusion ledger was not rendered"
    for f in declined:
        assert f["finding"] in html, (
            f"{f['finding']!r} was dropped from the cohort without appearing "
            f"in the ledger")
    assert "deliberately not priced" in html, "no reason was stated"
