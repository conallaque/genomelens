# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA-B*58:01 with allopurinol is a declared decision with ONE authored causal pair (lane B, phase 3; follow-up 3 of B13 with B17).

THE GAP. B13 gave the HLA-B*58:01 findings row a stratified, priced value, and B17's CPIC list called it `findings_row_only`: no decision identity. Three places authored the decision's identity apart from each other and
disagreed: the modeled total said the outcome is `allopurinol_severe_cutaneous_reaction`, the producer attribution said `sjs_ten`, and the HLA row's own id (`benefit:hla:HLA-B*58:01:allopurinol`, keyed on allele and drug)
resolved to no pair at all, so the booking layer read it as "identity missing" and could never collide it with the modeled row of the same decision.

NOW: the decision `benefit:pgx:allopurinol` is declared in the PGx registry (an identity only, as for the other genes that have no pathway: no effect size is introduced; the effect is B13's stratified model), the HLA row's id is a
registered alias of it, the modeled total reads its pair from the registry, and the producer attribution states the same pair. Its two comparator arms stay unpromotable, so nothing earns primary credit, and the HLA row is
exactly as bookable as it was: not at all (the ledger credits nothing it has not adjudicated). SYNTHETIC inputs only.
"""
from __future__ import annotations

import pytest

from core.hla_state import canonical_hla_benefit_id
from core.person_attribute import observed
from econ.audit import comparator_admissibility as CA
from econ.pathways.pgx import cpic_level_a as C
from econ.pathways.pgx import pgx_pathways as P
from econ.qualification import modeled_identity as MI
from econ.qualification import qualified_surface as QS
from econ.totals import health_economics as he

ID = "benefit:pgx:allopurinol"
PAIR = ("genotype_guided_allopurinol_avoidance", "allopurinol_severe_cutaneous_reaction")
HLA_ID = "benefit:hla:HLA-B*58:01:allopurinol"
HLA = {"carrier_alleles": ["HLA-B*58:01"]}
PERSON = {"age": 55.0, "sex": "male"}


# ── the decision, in the PGx registry ───────────────────────────────────────────────────────────

def test_the_decision_resolves_by_gene_and_drug_and_by_gene_alone_but_not_for_another_drug():
    assert P.benefit_id_for("HLA-B*58:01", "allopurinol") == ID
    assert P.benefit_id_for("hla-b*58:01", "Allopurinol 300 mg") == ID
    assert P.benefit_id_for("HLA-B*58:01") == ID, "the gene informs exactly one declared decision"
    assert P.benefit_id_for("HLA-B*58:01", "carbamazepine") == "", "an undeclared drug of the gene is never booked under this decision"
    assert P.benefit_id_for("HLA-B*57:01", "allopurinol") == "", "and another allele is not this allele"


def test_the_decision_is_declared_with_drug_words_and_a_pair_and_nothing_else_about_its_effect():
    assert P.DECISIONS_BY_GENE["HLA-B*58:01"] == (ID,) and P.SECONDARY_DECISIONS[ID] == ("HLA-B*58:01",)
    assert P.DECISION_DRUG_TERMS[ID] == ("allopurinol",)
    assert P.decision_identity(ID) == PAIR
    audit = P.audit_decision_identity()
    assert ID in audit["decisions_declared"] and audit["decisions_without_identity"] == []
    assert ID not in audit["lumped"] and not P.is_lumped(ID)
    assert not [p for p in P.DRUG_GENE_PATHWAYS if p.economic_benefit_id == ID], "an identity: no pathway, so no effect size was introduced"


def test_the_hla_producers_id_is_a_registered_alias_of_the_decision_and_no_other_hla_id_is():
    assert canonical_hla_benefit_id("HLA-B*58:01", "allopurinol") == HLA_ID, "the producer's id and the alias key must stay in step"
    assert P.canonical_decision(HLA_ID) == ID and P.decision_identity(HLA_ID) == PAIR
    for other in ("benefit:hla:HLA-B*15:02:carbamazepine", "benefit:hla:HLA-A*31:01:carbamazepine", "benefit:hla:HLA-B*58:01:febuxostat"):
        assert P.canonical_decision(other) == other and P.decision_identity(other) is None, other


# ── one pair, everywhere it is authored ─────────────────────────────────────────────────────────

def test_the_three_places_that_author_the_pair_agree():
    from econ.attribution.producer_attribution import CURATED_FACTS
    (producer,) = [f for f in CURATED_FACTS if (f.table, f.key) == ("HLA_ECONOMICS", "HLA-B*58:01")]
    assert (producer.intervention_id, producer.clinical_outcome_id) == PAIR
    assert MI.DECISION_PAIR["allopurinol"] == PAIR == P.decision_identity(ID)


def test_the_modeled_total_reads_its_pair_from_the_registry_as_abacavirs_does():
    assert MI.DECISION_PAIR["abacavir"] == P.decision_identity("benefit:pgx:abacavir")
    assert MI.DECISION_PAIR["allopurinol"] == P.DECISION_IDENTITY[ID]


# ── the comparator arms stay unpromotable: an identity is not a credit ──────────────────────────

def test_both_allopurinol_comparator_arms_are_registered_for_the_decisions_pathway_and_neither_may_promote():
    arms = [a for a, check in CA.CHECKS.items() if check.pathway == ID.removeprefix("benefit:pgx:")]
    assert sorted(arms) == ["allopurinol_jutkowitz", "allopurinol_park"]
    assert not any(CA.may_promote(a) for a in arms)


def test_the_cpic_list_now_calls_the_pair_declared_and_gives_it_no_primary_credit():
    pair = next(p for p in C.pairs() if (p.gene, p.drug.lower()) == ("HLA-B", "allopurinol"))
    assert C.engine_state(pair) == C.DECLARED and C.decision_id(pair) == ID
    assert C.primary_credit_allowed(pair) is False
    assert C.coverage()["primary_credit"] == 0


def test_a_promotable_arm_would_open_primary_credit_so_the_gate_is_live_and_not_a_constant(monkeypatch):
    pair = next(p for p in C.pairs() if (p.gene, p.drug.lower()) == ("HLA-B", "allopurinol"))
    monkeypatch.setitem(CA.CHECKS, "synthetic_allopurinol_arm", CA.AdmissibilityCheck("synthetic_allopurinol_arm", "allopurinol", mismatches=(), is_null=False,
                                                                                      sign_flips_by_perspective=False, rebasing_validated=True, note="a made-up direct match"))
    assert C.primary_credit_allowed(pair) is True


# ── what the booking layer does with the row ────────────────────────────────────────────────────

def _ledger_rows(ancestry):
    rows = [r for r in he._hla_findings(HLA, ancestry=ancestry, person=PERSON) if r["gene"] == "HLA-B*58:01"]
    assert rows
    return rows, QS.QualifiedEconomics(QS.from_pgx_rows(rows)).as_dict()["results"]


@pytest.mark.parametrize("ancestry, valued", [(None, False), (observed("ancestry", "East Asian", "matched in the ancestry result"), True)])
def test_the_booking_layer_sees_the_hla_row_with_a_typed_reason_and_it_is_exactly_as_bookable_as_before(ancestry, valued):
    rows, results = _ledger_rows(ancestry)
    assert (rows[0]["outcome_value"] is not None) is valued
    assert results and {r["benefit_id"] for r in results} == {HLA_ID}
    for r in results:
        assert r["identity_source"] == "AUTHORITATIVE_MODEL_SPEC", "it was MISSING: no pair could be found for the row's id"
        assert "REFUSED_NO_CREDITABLE_ADJUDICATION" in str(r["identity"]), "nobody has adjudicated the decision, and the ledger says that, not that the causal chain was rejected"
        assert r["additive"] is False and r["bookable"] is False and r["headline_eligible"] is False
        assert r["economic_state"] == "UNRESOLVED"


def test_the_row_shares_its_decisions_pair_with_the_modeled_row_so_a_promotion_would_collide_instead_of_double_counting():
    """The registry gives the HLA row's id the pair the modeled total authors for the same decision; the role is what keeps the row out of the credit today."""
    assert P.decision_identity(HLA_ID) == MI.DECISION_PAIR["allopurinol"]
    assert QS._role_for_decision(HLA_ID).name == "NON_AGGREGATABLE"
