# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6 informs two pharmacogenomic decisions, opioid analgesia and tricyclic antidepressant dosing, and each has its own identity (route 05, lane B, B17, 2026-11-24).

B2 left them as ONE decision id, `benefit:pgx:codeine_antidepressant_metabolism`, declared as a union (same gene and mechanism; a different comparator, population and outcome). A finding for either was
booked under the same id, so a person with both could not be shown to have two decisions, and neither could be told apart in the ledger. They are now two ids with two identities, two curated rows, and
no arm that may promote either to primary credit. SYNTHETIC findings only.
"""
from __future__ import annotations

import pytest

from econ.audit import comparator_admissibility as CA
from econ.pathways.pgx import pgx_pathways as P
from econ.qualification import modeled_identity as MI
from econ.totals import health_economics as he

OPIOID, TCA = "benefit:pgx:codeine_tramadol_analgesia", "benefit:pgx:tricyclic_dosing"
RETIRED = "benefit:pgx:codeine_antidepressant_metabolism"


def rows(phenotype="Poor Metabolizer (PM)"):
    return he._pgx_findings({"CYP2D6": {"phenotype": phenotype, "confidence": "high"}})


def test_cyp2d6_is_two_declared_decisions_each_with_its_own_identity():
    assert P.DECISIONS_BY_GENE["CYP2D6"] == (OPIOID, TCA)
    assert P.DECISION_IDENTITY[OPIOID] != P.DECISION_IDENTITY[TCA]
    assert P.DECISION_IDENTITY[OPIOID] == ("genotype_guided_opioid_selection", "opioid_analgesic_failure_or_toxicity")
    assert P.DECISION_IDENTITY[TCA] == ("genotype_guided_tricyclic_dosing", "tricyclic_dose_related_toxicity_or_nonresponse")
    assert "CYP2D6" not in P.SECONDARY_BENEFIT_IDS                           # the one-decision view no longer holds it
    assert P.audit_decision_identity()["decisions_without_identity"] == []


def test_the_opioid_identity_is_the_one_the_modeled_total_already_uses():
    assert P.DECISION_IDENTITY[OPIOID] == MI.DECISION_PAIR["opioid_analgesia"]


def test_a_cyp2d6_finding_is_two_rows_booked_under_two_ids():
    got = {r["canonical_benefit_id"]: r for r in rows()}
    assert set(got) == {OPIOID, TCA}
    assert got[OPIOID]["drug"] == "codeine / tramadol" and got[TCA]["drug"] == "tricyclic antidepressants"
    assert got[OPIOID]["condition"] == "opioid_toxicity" and got[TCA]["condition"] == "tricyclic_toxicity"
    assert len({r["finding"] for r in got.values()}) == 2                    # two spellings, two benefits


def test_the_tricyclic_row_is_unvalued_and_names_what_is_missing_not_a_constant():
    tca = next(r for r in rows() if r["canonical_benefit_id"] == TCA)
    assert tca["outcome_value"] is None and tca["qaly_gain"] is None
    assert tca["registry_basis"] == "actionable-unvalued" and tca["valuation_state"] == "actionable_but_unvalued"
    assert set(tca["missing_parameters"]) == {"p_rx", "p_adr", "rrr", "adr_cost"} and "not a figure of zero" in tca["not_valued_reason"]


def test_a_normal_metabolizer_books_neither_row():
    assert rows("Normal Metabolizer") == []


def test_the_retired_lumped_id_resolves_to_nothing_and_still_fails_closed():
    """A row that still carries it has no identity and is still treated as lumped: it is not assigned to either successor."""
    assert P.decision_identity(RETIRED) is None and P.is_lumped(RETIRED) and P.is_lumped("benefit:pgx:codeine_antidepressants")
    assert P.RETIRED_LUMPED_DECISIONS[RETIRED] == (OPIOID, TCA)
    assert RETIRED not in P.DECISION_IDENTITY and RETIRED not in P.SECONDARY_DECISIONS and P.LUMPED_DECISIONS == {}
    assert not P.is_lumped(OPIOID) and not P.is_lumped(TCA) and P.is_lumped(RETIRED)
    assert P.canonical_decision("pathway:pgx:tricyclic_dosing") == TCA     # the clinical pathway spelling is the tricyclic decision, no longer the lump


def test_the_lumped_caption_no_longer_resolves_to_an_id():
    """The retired row said "codeine / antidepressants": it names both decisions, so it names neither."""
    assert he._canonical_pgx_benefit_id("CYP2D6", "codeine / antidepressants") == ""
    assert he._canonical_pgx_benefit_id("CYP2D6", "") == ""
    assert he._canonical_pgx_benefit_id("CYP2D6", "tramadol") == OPIOID
    assert he._canonical_pgx_benefit_id("CYP2D6", "nortriptyline") == he._canonical_pgx_benefit_id("CYP2D6", "tricyclic antidepressants") == TCA
    for undeclared in ("tamoxifen", "ondansetron", "paroxetine", "atomoxetine"):
        assert he._canonical_pgx_benefit_id("CYP2D6", undeclared) == "", undeclared


def test_neither_decision_has_a_comparator_that_may_promote_it():
    """No arm passes `may_promote`, so neither decision can be primary credit; the tricyclic trial is a null result."""
    assert CA.audit()["may_promote_strongest"] == []
    assert CA.classify("tricyclic_pgx_trial").value == "NULL_RESULT" and not CA.may_promote("tricyclic_pgx_trial")


def test_the_value_of_both_rows_is_still_withheld_in_the_analysis():
    res = he.analyze_health_economics(findings={"pgx_summary": {"CYP2D6": {"phenotype": "Poor Metabolizer (PM)", "confidence": "high"}}}, snps_df=None)
    got = {r["canonical_benefit_id"]: r for r in res["findings_with_economics"] if r["gene"] == "CYP2D6"}
    assert set(got) == {OPIOID, TCA}
    for r in got.values():
        assert r["outcome_value"] in (None, 0) and r["qaly_gain"] in (None, 0.0, 0)      # withheld, never a figure
    assert "each decision has its own identity" in (got[OPIOID].get("cea_reason") or "")


@pytest.mark.parametrize("phenotype", ["Poor Metabolizer (PM)", "Intermediate Metabolizer (IM)", "Ultrarapid Metabolizer (UM)"])
def test_every_actionable_phenotype_gives_one_row_per_decision(phenotype):
    assert sorted(r["canonical_benefit_id"] for r in rows(phenotype)) == sorted([OPIOID, TCA])


# ── one gene, one assay: the second row adds no test cost ───────────────────────────────────────

def test_the_gene_assay_is_charged_on_the_first_row_only():
    got = {r["canonical_benefit_id"]: r for r in rows()}
    assert got[OPIOID]["intervention_cost"] == 250 and got[TCA]["intervention_cost"] == 0


def _live_row(gene, cost=250):
    return {"gene": gene, "cea_review_status": "DEFENSIBLE_PRODUCTION_VALUE", "registry_basis": "curated", "intervention_cost": cost, "outcome_value": 100}


def test_a_gene_with_two_surviving_rows_books_its_share_of_the_shared_reading_once():
    """The shared reading is booked once over the surviving GENES and a gene's booking is split over its surviving rows, so a gene that informs two decisions
    neither takes two shares nor drops one: the rows sum to the portfolio figure, and the allocation record says the same."""
    rows_ = [_live_row("CYP2C19"), _live_row("CYP2C19", cost=0), _live_row("DPYD"), _live_row("TPMT")]
    result: dict = {}
    he._allocate_pgx_shared_cost(rows_, result)
    assert round(sum(r["intervention_cost"] for r in rows_), 2) == 200.00
    assert result["pgx_shared_cost_allocation"]["booked_total"] == 200.0
    assert round(sum(r["intervention_cost"] for r in rows_ if r["gene"] == "CYP2C19"), 2) == 66.67           # one gene's share of three
    assert all("split over the decisions" in r["intervention_cost_basis"] for r in rows_ if r["gene"] == "CYP2C19")
    assert all("split over the decisions" not in r["intervention_cost_basis"] for r in rows_ if r["gene"] != "CYP2C19")


def test_a_gene_with_one_surviving_row_is_booked_exactly_as_before():
    rows_ = [_live_row("CYP2C19"), _live_row("DPYD"), _live_row("TPMT")]
    he._allocate_pgx_shared_cost(rows_, {})
    assert [r["intervention_cost"] for r in rows_] == [66.67, 66.67, 66.66]


def test_a_gene_named_twice_is_one_assay_in_the_booking():
    from econ.parameters.shared_test_cost import pgx_booking
    booking, _ = pgx_booking(["A", "A", "B"], {"A": 250.0, "B": 250.0})
    assert set(booking) == {"A", "B"} and round(sum(booking.values()), 2) == 200.0


def test_the_tricyclic_row_is_in_the_priced_table_as_not_valued_and_the_withheld_opioid_row_is_in_the_ledger():
    import pandas as pd

    from report.renderers import build_economics_html
    res = he.analyze_health_economics({"pgx_summary": {"CYP2D6": {"phenotype": "Poor Metabolizer (PM)", "confidence": "high"}}}, pd.DataFrame())
    html = build_economics_html(res)
    table = html[html.find('<table class="econ-tbl"'):html.find("</table>")]
    assert "CYP2D6 Poor Metabolizer (PM) (tricyclic antidepressants)" in table and "not valued" in table and "$0" not in table
    assert "(codeine / tramadol)" not in table
    assert "codeine / tramadol" in html[html.find("econ-pgx-qualification"):]
