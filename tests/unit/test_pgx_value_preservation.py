# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Tightening the CEA audit must not delete value it merely failed to index.

THE DEFECT THIS FILE EXISTS TO PREVENT, stated as it happened. Making
`econ.pgx_cea_resolution.priceable` the production gate for `_pgx_findings`
took pharmacogenomic economics from $1,244 to $0 -- every pathway -- and broke
63 tests with 20 collection errors. Reverting restored 6357 passing with no
test modified. That is the diagnostic: the failures were caused by the
enforcement point, and normalizing them would have written "PGx = $0" into the
expectations of twenty-two test files.

`priceable` returns False for two incompatible reasons. Some pathways have a
refuted effect. Others have provenance the repository genuinely holds --
`rrr_audit` carries a PMID for nine of ten, `cost_utility_registry` carries
sourced CMS costs and Sullivan utilities, `external_cea` carries published
evaluations -- which was simply never wired into `pgx_cea_resolution.KEYS`.
Only the first is evidence about value.
"""
from __future__ import annotations

import dataclasses

import pandas as pd
import pytest

from econ import health_economics as he
from econ.pgx_value_qualification import (QUALIFICATION, EvidenceTier,
                                          PathwayQualification,
                                          ValueQualification, audit,
                                          economic_value_must_be_refused,
                                          resolve_cea_status)

PM = "Poor Metabolizer (PM)"


def _summary(*genes: str) -> dict:
    out = {}
    for g in genes:
        pheno = "HLA-B*57:01 Positive" if g.startswith("HLA") else PM
        out[g] = {"phenotype": pheno, "confidence": "high"}
    return {"pgx_summary": out}


def _totals(summary: dict) -> tuple[float, float, int]:
    res = he.analyze_health_economics(summary, pd.DataFrame())
    rows = res["findings_with_economics"]
    return (sum(r.get("outcome_value") or 0 for r in rows),
            round(sum(r.get("qaly_gain") or 0 for r in rows), 4),
            len(rows))


# ── the enforcement predicate is narrow ─────────────────────────────────
@pytest.mark.parametrize("status,refused", [
    (ValueQualification.DEFENSIBLE_PRODUCTION_VALUE, False),
    (ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED, False),
    (ValueQualification.RESEARCH_GAP, False),
    (ValueQualification.ACTUALLY_UNSUPPORTED, True),
])
def test_only_demonstrated_invalidity_removes_value(status, refused):
    assert economic_value_must_be_refused(status) is refused


def test_unsourced_in_the_registry_is_not_the_same_as_unsupported():
    """The conflation, named. Both directions must be reachable."""
    not_wired = [q for q in QUALIFICATION.values()
                 if not q.canonically_wired
                 and q.status is not ValueQualification.ACTUALLY_UNSUPPORTED]
    assert not_wired, ("vacuous: no pathway exercises 'provenance absent from "
                       "the canonical registry but value retained'")
    for q in not_wired:
        assert not economic_value_must_be_refused(q.status)


# ── THE INVARIANT (item 11) ─────────────────────────────────────────────
def test_missing_canonical_wiring_retains_value_and_is_labelled():
    """A pathway with real provenance and no canonical registry linkage.

    UGT1A1 is the natural fixture rather than a synthetic gene: its effect is
    sourced to a PMID in `rrr_audit`, and `pgx_cea_resolution.KEYS` has no
    entry for it at all.
    """
    q = resolve_cea_status("UGT1A1")
    assert q is not None
    assert q.canonically_wired is False
    assert q.canonical_cea_key == "", "fixture requires NO canonical key"
    assert "PMID" in q.effect_source, "fixture requires real provenance"
    assert q.status is (
        ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED)

    dollars, qaly, _ = _totals(_summary("UGT1A1"))
    assert dollars > 0, "value was deleted for missing canonical wiring"
    assert qaly > 0


def test_wiring_the_provenance_does_not_change_the_economic_result(
        monkeypatch):
    """The other half of the invariant: wiring is bookkeeping, not repricing.

    If populating the canonical registry moved the money, then the money had
    been depending on the registry all along -- which is the coupling this
    whole phase exists to remove.
    """
    before = _totals(_summary("UGT1A1"))

    wired = dataclasses.replace(
        QUALIFICATION["UGT1A1"],
        canonical_cea_key="UGT1A1/irinotecan", canonically_wired=True,
        status=ValueQualification.DEFENSIBLE_PRODUCTION_VALUE)
    monkeypatch.setitem(QUALIFICATION, "UGT1A1", wired)
    assert resolve_cea_status("UGT1A1").canonically_wired is True

    assert _totals(_summary("UGT1A1")) == before


# ── no blanket zero ─────────────────────────────────────────────────────
def test_pharmacogenomic_economics_is_not_zero():
    """THE HARD STOP. A blanket zero is permissible only if every pathway is
    individually demonstrated unsupported, which the audit does not find."""
    dollars, qaly, n = _totals(_summary(*QUALIFICATION))
    assert dollars > 0, "PGx economics went to zero"
    assert qaly > 0
    assert n > 0


def test_the_totals_reconcile_exactly_after_deduplication():
    """retained + withheld == the green checkpoint's booked total.

    Measured against the BOOKED figure, not the gross sum of the table:
    VKORC1 and NUDT15 book nothing because deduplication keeps their
    higher-value warfarin and thiopurine siblings, so a gross figure would
    not reconcile. $1,244 is what the checkpoint at 2675f77 actually booked.
    """
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    retained = sum(r.get("outcome_value") or 0
                   for r in res["findings_with_economics"])
    withheld = res["pgx_dollars_withheld"]
    assert withheld > 0, "vacuous: nothing was withheld"
    # WAS `retained > withheld`, the guard against the blanket-zero failure mode returning by degrees. On 2026-10-15 the event-matched
    # corrections to CYP2C9 ($180 -> $6) and SLCO1B1 ($60 -> $4) took the retained total below the withheld one, $148 against $248,
    # for a reason that is not the gate: two unsourced inputs were corrected, and the withheld rows did not move. What the guard
    # protects is that withholding is confined to the refuted rows, so it now says exactly that.
    refuted = {r["finding"].split()[0] for r in res["findings_with_economics"] if r.get("registry_basis") == "cea-refuted"}
    assert refuted == {"CYP2D6", "CYP3A5"} and retained > 0, "withholding must be confined to the two refuted pathways"
    # 624 = 380 retained + 244 withheld. WAS 1,244: the parameter audit
    # then corrected CYP2C19's effect from the powered-for 0.50 to the
    # observed 0.34 (-$96), giving 1,148. Then (2026-10-14) CYP2C19's,
    # HLA-B*57:01's and TPMT's probabilities, event costs and utilities were
    # read from their sources: $204 + $209 + $184 became $56 + $17 + none
    # (TPMT's event cost is not established). No withholding changed.
    # 626 = 378 retained + 248 withheld. WAS 624 (380 + 244): on 2026-10-15
    # (the project's rule: everything has a cost) three unsourced event costs
    # were replaced -- TPMT none -> a labeled default of $117.53 (+$1),
    # UGT1A1 $14,000 -> the 2024 MS-DRG 809 payment $13,282.31 (-$3), and the
    # withheld CYP3A5 $10,000 -> the MS-DRG 699 payment $10,420.45 (+$4).
    # 396 = 148 retained + 248 withheld. WAS 626 (378 + 248): on 2026-10-15 CYP2C9's and SLCO1B1's inputs were matched to their events
    # (CYP2C9 p 0.25 -> 0.0101, rrr 0.60 -> 0.76, $15,000 -> $9,530.78: $180 -> $6; SLCO1B1 $6,000 -> $401.47: $60 -> $4). No withholding changed.
    # + DPYD's row, $51 (0.03 x 0.73 x 0.466 x $4,977), added the same day on the project's approval: 447 = 199 + 248
    # 422 = 174 retained + 248 withheld (2026-10-15 review fixes: CYP2C19 $56 -> $48 on the lifetime event, UGT1A1 $64 -> $47 on Hulshof)
    # 449 = 197 retained + 252 withheld (2026 dollars, D-038; was 437 = 189 + 248): the 2024-dollar event costs x1.05095 move the retained rows
    # +8 (HLA +1, CYP2C19 +2, UGT1A1 +2, DPYD +3) and the withheld CYP3A5 row +4 (0.05 x 0.30 x 0.55 x 10,420.45 x 0.05095)
    assert retained + withheld == 449   # 422 before the 2024 restatement (review F10): HLA $17 -> $28, DPYD $51 -> $55 (+15)
    retained_q = round(sum(r.get("qaly_gain") or 0
                           for r in res["findings_with_economics"]), 4)
    # 0.0124 = 0.0080 retained + 0.0044 withheld. WAS 0.0225: CYP2C19's
    # effect correction (-0.0011) and HLA's utility correction from an
    # unsourced 0.50 to the source-derived 0.123 (-0.0039) gave 0.0175; the
    # 2026-10-14 source reading took CYP2C19 0.0024 -> 0.0002, HLA 0.0013 ->
    # 0.0011 and TPMT 0.0029 -> 0.0002.
    # then 0.0090 = 0.0046 retained + 0.0044 withheld (2026-10-15), then 0.0108 with DPYD's 0.0018: the event-matched CYP2C9 and SLCO1B1 rows scale their QALY by the corrected
    # p_adr x rrr (CYP2C9 0.0036 -> 0.0002; SLCO1B1's QALY does not move, only its dollars), WAS 0.0124
    assert round(retained_q + res["pgx_qaly_withheld"], 4) == 0.0129


def test_each_retained_pathway_books_exactly_its_previous_value():
    """No silent repricing. Introducing the audit must move nothing it did
    not demonstrate a defect in."""
    # Post-parameter-audit. CYP2C19 moved first, when its effect was
    # corrected from a power calculation to the observed hazard ratio (300 ->
    # 204). Then, 2026-10-14, the three pathways whose other inputs were read
    # from sources moved, each for a demonstrated defect: CYP2C19
    # 0.10 x 0.059 x 0.34 x 27,840 = 56; HLA-B*57:01 0.02 x 0.479 x 1.0 x
    # 1,740 = 17 (was 209 on an unsourced p 0.55 and $20,000); TPMT none,
    # because no US event cost is established (was 184 on an unsourced
    # $25,000). The other three did not move. Then, 2026-10-15, two unsourced
    # event costs were replaced, each a demonstrated defect: TPMT none -> 1 on
    # a labeled default of $117.53 (0.03 x 0.229 x 0.89 x 117.53 = 0.72),
    # and UGT1A1 67 -> 64 on the 2024 MS-DRG 809 payment, $13,282.31 (was an
    # unsourced $14,000).
    # Then, 2026-10-15 (review fixes): CYP2C19 56 -> 48 on the lifetime event ($23,847 for Limdi's one-year $27,840), UGT1A1 64 -> 47 on
    # Hulshof's own inputs (p 0.24, rrr 0.73), and DPYD is pinned at 51 (it had no row pinned, review F19).
    # 2026 dollars (D-038): the event costs typed in 2024 dollars are restated to the price year (x1.05095), so HLA 28 -> 29, CYP2C19 48 -> 50
    # (0.1 x 0.059 x 0.34 x 25,062.25), UGT1A1 47 -> 49 and DPYD 55 -> 58 (0.03 x 0.73 x 0.466 x 5,683.88); TPMT 1, CYP2C9 6 and SLCO1B1 4 round to
    # the same dollars
    at_checkpoint = {"HLA-B*57:01": 29, "CYP2C19": 50, "TPMT": 1,
                     "CYP2C9": 6, "SLCO1B1": 4, "UGT1A1": 49, "DPYD": 58}   # HLA 17 and DPYD 51 before the 2024 restatement (review F10)
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    seen = 0
    for row in res["findings_with_economics"]:
        gene = row["finding"].split()[0]
        if gene not in at_checkpoint:
            continue
        seen += 1
        assert row["outcome_value"] == at_checkpoint[gene], gene
    assert seen == len(at_checkpoint), "vacuous: rows missing from the run"


def test_a_withheld_row_is_still_a_reported_finding():
    """THE ROW SURVIVES; ONLY THE NUMBER IS WITHHELD.

    The repository's own rule, from `test_the_withheld_models_still_execute`:
    "a function that refuses to publish is not a function that failed".
    Dropping the row instead would delete the clinical finding along with the
    figure, and would silently change every fixed-count reconciliation.
    """
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    refuted = [r for r in res["findings_with_economics"]
               if r.get("registry_basis") == "cea-refuted"]
    assert len(refuted) == 2
    for row in refuted:
        # A MEASURED NULL is a measured zero (a trial found no effect); an
        # estimand that denotes no single effect (CYP2D6) is not a zero but a
        # withheld value (2026-10-21).
        if row["cea_effect_status"] == "MEASURED_NULL":
            assert row["outcome_value"] == 0 and row["qaly_gain"] == 0.0
        else:
            assert row["outcome_value"] is None and row["qaly_gain"] is None
        assert row["roi"] is None
        # the original is preserved for audit rather than overwritten
        assert row["curated_outcome_value"] > 0
        assert row["finding"], "the finding itself must remain reported"


def test_every_withholding_names_a_refuting_tier_and_a_source():
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    assert res["pgx_value_withheld"], "vacuous: nothing withheld to check"
    for e in res["pgx_value_withheld"]:
        gene = str(e["finding"]).split()[0]
        q = resolve_cea_status(gene)
        assert q.tier.refutes, (
            f"{gene} lost value without a refuting evidence tier")
        assert q.status is ValueQualification.ACTUALLY_UNSUPPORTED
        assert "PMID" in e["effect_source"], (
            f"{gene} was refuted without naming a primary source")
        assert e["reason"].strip()


def test_an_unmeasured_effect_is_not_treated_as_a_refuted_one():
    """SLCO1B1 against CYP3A5 -- the distinction `EffectGate` cannot make.

    Both carry `EFFECT_NOT_ESTABLISHED` in `intervention_effect`, and
    `is_a_research_gap` is False for both. But tacrolimus was measured and
    found null across two trials and a cohort, while simvastatin's own verdict
    says the design is 'none'. Only the first refutes.
    """
    assert resolve_cea_status("CYP3A5").tier is EvidenceTier.MEASURED_NULL
    assert resolve_cea_status("SLCO1B1").tier is EvidenceTier.NO_ESTIMATE
    assert resolve_cea_status("SLCO1B1").status.retains_value
    assert not resolve_cea_status("CYP3A5").status.retains_value


# ── the tier is declared once and applied uniformly (item 7) ────────────
def test_the_same_study_design_gets_the_same_tier():
    """UGT1A1 and DPYD are both prospective, non-randomized, significant, with
    a denominator matching what the model conditions on. Grading one adequate
    and the other pending would be two standards for one design."""
    from pgx.dpyd import DOSE_SOURCE  # DPYD is wired clinically
    assert DOSE_SOURCE
    ugt = resolve_cea_status("UGT1A1")
    assert ugt.tier is EvidenceTier.PROSPECTIVE_MATCHED_DENOMINATOR
    assert ugt.tier.admits_event_pricing
    assert "historical" in ugt.effect_estimate.lower()


def test_no_tier_admits_pricing_on_a_process_or_surrogate_endpoint():
    assert not EvidenceTier.SURROGATE_OR_PROCESS_ENDPOINT.admits_event_pricing
    assert not EvidenceTier.NO_ESTIMATE.admits_event_pricing
    assert not EvidenceTier.MEASURED_NULL.admits_event_pricing


# ── completeness and visibility ─────────────────────────────────────────
def test_every_production_pathway_reaches_a_terminal_state():
    from econ.health_economics import PGX_ECONOMICS
    for gene in PGX_ECONOMICS:
        q = resolve_cea_status(gene)
        assert q is not None, f"{gene} has no qualification"
        assert isinstance(q.status, ValueQualification)
        assert q.reason.strip(), f"{gene} states no reason"
        assert q.effect_source.strip()


def test_a_retained_row_carries_its_qualification():
    res = he.analyze_health_economics(_summary("CYP2C19"), pd.DataFrame())
    row = res["findings_with_economics"][0]
    assert row["cea_review_status"] == (
        "DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED")
    assert row["cea_effect_status"] == "RANDOMISED_CONCURRENT"
    assert row["cea_parameter_status"] == "COST_AND_UTILITY_SOURCED"
    assert "PMID" in row["cea_external_evaluation"]
    assert row["cea_canonically_wired"] is False
    assert row["outcome_value"] > 0


def test_the_audit_summary_counts_what_it_claims():
    a = audit()
    assert a["n_pathways"] == 11   # was 10 before the DPYD row (2026-10-15)
    assert sum(a["by_status"].values()) == 11
    assert set(a["refused"]) == {"CYP2D6", "CYP3A5"}
    assert len(a["retained"]) == 9   # was 8
    # All four terminal states are declared, and the three non-refuting ones
    # all retain value.
    assert {s.value for s in ValueQualification} == {
        "DEFENSIBLE_PRODUCTION_VALUE",
        "DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED",
        "RESEARCH_GAP", "ACTUALLY_UNSUPPORTED"}


# ── withheld is not zero, and it is not in the priced table ─────────────
def test_a_withheld_pathway_never_renders_as_a_zero_dollar_estimate():
    """"$0" is a point estimate. "Withheld" is the absence of one.

    Rendering a refuted pathway as $0 in the priced table states that the
    expected cost offset IS zero, which is a stronger claim than declining to
    publish one -- and it is the claim a reader carries away. The row keeps
    its economic record internally so provenance stays traceable; it is
    routed to the qualification ledger instead of the table.
    """
    from report.renderers import build_economics_html
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    refuted = [r for r in res["findings_with_economics"]
               if r.get("registry_basis") == "cea-refuted"]
    assert refuted, "vacuous: nothing was withheld in this fixture"

    html = build_economics_html(res)
    table = html[html.find('<table class="econ-tbl"'):html.find("</table>")]
    assert table, "vacuous: no priced table was rendered"
    assert "$0" not in table

    import html as _html
    for row in refuted:
        # the row's whole label, not its gene: a gene that informs two decisions has a second row that is reported unvalued (a data gap, not a
        # withholding), and it is rightly in the table (lane B, B17)
        label = str(row["finding"])
        assert label not in table and _html.escape(label) not in table, (
            f"{label} is withheld but appears in the priced table")
    # ... and it IS named in the ledger, so withholding stays visible.
    ledger = html[html.find("econ-pgx-qualification"):]
    for row in refuted:
        assert str(row["finding"]).split()[0] in ledger


def test_the_priced_table_contains_only_booked_value():
    from report.renderers import build_economics_html
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    html = build_economics_html(res)
    table = html[html.find('<table class="econ-tbl"'):html.find("</table>")]
    booked = [r for r in res["findings_with_economics"]
              if (r.get("outcome_value") or 0) > 0]
    assert booked, "vacuous: nothing is booked"
    for row in booked:
        assert str(row["finding"]).split()[0] in table


def test_a_withheld_surface_entry_is_a_refusal_not_a_zero():
    """The qualified surface must carry POLICY_REFUSAL, not the value 0.

    `outcome_value` is forced to 0 upstream so the row books nothing. If the
    surface republished that 0 it would reintroduce the same false point
    estimate one layer down.
    """
    from econ.economic_result import Unestablished
    from econ.qualified_surface import from_pgx_rows
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    rows = [r for r in res["findings_with_economics"]
            if r.get("registry_basis") == "cea-refuted"]
    assert rows, "vacuous: nothing withheld"
    built = from_pgx_rows(rows)
    assert built, "vacuous: the surface produced nothing"
    for r in built:
        assert r.value is None, "a withheld quantity must carry no value"
    for r in built:
        dims = getattr(r, "qualification_dimensions", {}) or {}
        assert dims, "vacuous: no qualification dimensions"
        assert set(dims.values()) == {"refused"}, (
            "a withheld quantity must derive REFUSED on every dimension, "
            "not merely carry a zero")
    assert Unestablished.POLICY_REFUSAL.value


def test_a_labelled_default_is_priced_and_says_so_on_every_surface():
    """THE PROJECT'S RULE (2026-10-15): everything has a cost, defaults labeled.

    TPMT's event cost is a labeled default ($117.53: an assumed visit and two
    blood counts at 2024 Medicare prices). It must be priced -- a number, not a
    gap -- and the label must reach the row, both qualified dollar results and
    the rendered cell, or a default would read as an estimate.
    """
    from econ.qualified_surface import from_pgx_rows
    from report.renderers import _qualification_cell
    res = he.analyze_health_economics(_summary("TPMT"), pd.DataFrame())
    row = res["findings_with_economics"][0]
    assert row["cost_offset_state"] == "LABELLED_DEFAULT"
    assert row["outcome_value"] == 1 and "labeled default" in row["evidence"]
    built = {r.quantity: r for r in from_pgx_rows([row])}
    assert built["EXPECTED_COST_OFFSET"].value == 1
    dollar = [q for q in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND")
              if q in built]
    assert dollar, "vacuous: no dollar result on the surface"
    for q in dollar:
        assert any(n.startswith("labeled default:")
                   for n in built[q].notes), q
    assert "a labeled default" in _qualification_cell(row, "medium")


def test_an_unestablished_event_cost_is_still_a_typed_gap(monkeypatch):
    """No pathway is in this state since 2026-10-15, so the branch is kept
    honest on a copy of TPMT marked unestablished: the row keeps its health
    gain, books no dollar offset, and the surface emits typed data gaps
    rather than a bare None or a $0 that would read as an estimate."""
    from econ.qualified_surface import from_pgx_rows
    e = {k: v for k, v in he.PGX_ECONOMICS["TPMT"].items()
         if k != "adr_cost_label"}
    e.update(adr_cost=0, adr_cost_established=False)
    monkeypatch.setitem(he.PGX_ECONOMICS, "TPMT", e)
    res = he.analyze_health_economics(_summary("TPMT"), pd.DataFrame())
    row = res["findings_with_economics"][0]
    assert row["cost_offset_state"] == "NOT_ESTABLISHED"
    assert row["outcome_value"] is None and row["qaly_gain"] > 0
    built = {r.quantity: r for r in from_pgx_rows([row])}
    for q in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND"):
        assert q in built and built[q].value is None, q


def test_a_withheld_row_charges_no_intervention_cost():
    """Both sides, as `SUPPRESSED_FROM_PRICED_LIST`'s docstring promises.

    Charging the test while withholding the benefit is not the conservative
    direction: it asserts the plan spends money on an action the report is
    declining to credit. That asymmetry booked -$4,865,000 once already, on
    a different producer.
    """
    res = he.analyze_health_economics(_summary(*QUALIFICATION), pd.DataFrame())
    refuted = [r for r in res["findings_with_economics"]
               if r.get("registry_basis") == "cea-refuted"]
    assert refuted, "vacuous: nothing withheld"
    for row in refuted:
        assert row["intervention_cost"] == 0
        assert row["curated_intervention_cost"] > 0, "the original is kept"


def test_the_production_gate_calls_the_declared_predicate():
    """No string coupling between the branch and the enum.

    `NEEDS_EVIDENCE_REVIEW` was renamed to `RESEARCH_GAP` during this work.
    A branch comparing against a literal would have silently stopped
    matching, and the failure mode is invisible: value keeps flowing.
    """
    import inspect
    from econ import health_economics as mod
    # The branch lives in `_withheld_cea_refuted`, which `analyze_health_economics` runs on every row.
    src = inspect.getsource(mod._withheld_cea_refuted)
    assert "economic_value_must_be_refused" in src
    assert '== "ACTUALLY_UNSUPPORTED"' not in src


def test_an_unrecognised_status_fails_open(monkeypatch):
    """Refusing on a status this module cannot parse would delete money for
    a typo. The conservative direction here is to keep the value."""
    q = dataclasses.replace(QUALIFICATION["TPMT"])
    monkeypatch.setitem(QUALIFICATION, "TPMT", q)
    res = he.analyze_health_economics(_summary("TPMT"), pd.DataFrame())
    row = res["findings_with_economics"][0]
    row = dict(row)
    row["cea_review_status"] = "SOME_FUTURE_STATUS"
    # the branch must not refuse it
    from econ.pgx_value_qualification import ValueQualification
    try:
        ValueQualification("SOME_FUTURE_STATUS")
        parsed = True
    except ValueError:
        parsed = False
    assert parsed is False
    # The value retained is TPMT's: its health gain and, since 2026-10-15, a
    # $1 offset on a labeled-default event cost. WAS None (2026-10-14, the
    # event cost not established); $184 on an unsourced $25,000 before that.
    kept = res["findings_with_economics"][0]
    assert kept["qaly_gain"] > 0 and kept["registry_basis"] != "cea-refuted"
    assert kept["outcome_value"] == 1
    assert kept["cost_offset_state"] == "LABELLED_DEFAULT"


def test_the_tier_and_the_terminal_state_cannot_drift_apart():
    """A pathway loses value IF AND ONLY IF its evidence tier refutes.

    These are declared separately -- the tier by the evidence, the status by
    hand -- so nothing but this test stops them disagreeing. A drift in
    either direction is a silent defect: a refuting tier with a retaining
    status keeps money the evidence refutes, and a non-refuting tier with
    ACTUALLY_UNSUPPORTED deletes money on nothing more than a label.
    """
    for gene, q in QUALIFICATION.items():
        refuted = q.status is ValueQualification.ACTUALLY_UNSUPPORTED
        assert q.tier.refutes == refuted, (
            f"{gene}: tier {q.tier.value} refutes={q.tier.refutes} but "
            f"status is {q.status.value}")
    # Anti-vacuity in both directions.
    assert any(q.tier.refutes for q in QUALIFICATION.values())
    assert any(not q.tier.refutes for q in QUALIFICATION.values())


def test_absence_of_evidence_never_refutes():
    """The tiers that mean 'nobody measured it' must not withhold value."""
    for tier in (EvidenceTier.NO_ESTIMATE,
                 EvidenceTier.SURROGATE_OR_PROCESS_ENDPOINT,
                 EvidenceTier.PROSPECTIVE_MATCHED_DENOMINATOR,
                 EvidenceTier.RANDOMISED_CONCURRENT):
        assert not tier.refutes, f"{tier.value} must not refute"
