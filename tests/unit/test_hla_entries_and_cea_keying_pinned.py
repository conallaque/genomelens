# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The open-blockers entries that stay open, pinned so they cannot change unseen.

Four register entries are not repaired in code, and each rests on a fact that
could quietly stop being true. These tests state those facts, so the day one
changes the test fails and the register is read again:

  HLA_ECONOMICS_BOOKS_PER_EVENT_VALUES_AS_PER_CARRIER  closed 2026-09-23; no
      second table can book the three alleles, and the audit that closed it exists.
  HLA_ACTIONABLE_ROWS_UNVALUED  evidence-bound. Two of the three alleles are
      valued on the decision-model surface; A*31:01 has no model anywhere.
  HLA_STRATUM_GATE_NOT_ENFORCEABLE  the producer receives no ancestry.
  EXTERNAL_CEA_KEYED_BY_DRUG_NOT_DECISION  safe only while no gene maps to a
      pathway that two decisions share.

Synthetic inputs only.
"""
from __future__ import annotations

import inspect
from collections import Counter
from pathlib import Path

import econ.health_economics as he
from econ import modeled_total as MT
from econ.external_cea import EXTERNAL_CEAS, for_pathway
from econ.gene_to_pathway import _GENE_TO_PATHWAY, pathway_for_gene
from econ.monetization import Gate, evaluate
from econ.producer_attribution import CURATED_FACTS, scope_enforceability

ROOT = Path(__file__).resolve().parents[2]
ALLELES = ("HLA-B*58:01", "HLA-A*31:01", "HLA-B*15:02")


# ── HLA_ECONOMICS_BOOKS_PER_EVENT_VALUES_AS_PER_CARRIER ──────────────────

def test_the_audit_that_closed_the_per_carrier_booking_exists():
    text = (ROOT / "validation" / "hla_source_audit.md").read_text()
    assert "HLA_EVENT_VALUE_MISAPPLIED = PARTIALLY_CONFIRMED" in text


def test_no_other_curated_table_can_book_the_three_alleles():
    """The closed defect booked a flat value per carrier. The only other place a
    per-carrier PGx value lives is `PGX_ECONOMICS`, and it holds HLA-B*57:01 only."""
    assert not set(ALLELES) & set(he.PGX_ECONOMICS)
    assert "HLA-B*57:01" in he.PGX_ECONOMICS and "HLA-B*57:01" not in he.HLA_ECONOMICS
    for a in ALLELES:
        row = he.HLA_ECONOMICS[a]
        assert row["outcome_value"] is None and row["qaly_gain"] is None \
            and row["cost"] is None, a


# ── HLA_ACTIONABLE_ROWS_UNVALUED ─────────────────────────────────────────

def test_the_named_missing_inputs_are_the_whole_tree():
    """A*31:01 and B*15:02 lack the whole tree. B*58:01 has every input but the stratum (`hla_b5801_strata`), which is all its row names."""
    for a in ALLELES:
        want = he._B5801_MISSING if a == "HLA-B*58:01" else he._HLA_TREE_INPUTS
        assert tuple(he.HLA_ECONOMICS[a]["missing_parameters"]) == want
    assert len(he._HLA_TREE_INPUTS) == 6
    from econ.pathways.pgx.hla_b5801_strata import MISSING_STRATUM
    assert he._B5801_MISSING == (MISSING_STRATUM,)


def test_two_alleles_are_valued_by_a_decision_model_and_one_has_none():
    """Where the value of these actions lives. Not a per-carrier figure on the
    curated row: a decision model with its own exposure and sourced inputs.
    A*31:01 has none, so its row is the one place the gap is a real gap."""
    labels = {k: d.label for k, d in MT.DECISIONS.items()}
    assert "HLA-B*58:01" in labels["allopurinol"]
    assert "HLA-B*15:02" in labels["carbamazepine_b1502"]
    assert not any("A*31:01" in lab for lab in labels.values())


# ── HLA_STRATUM_GATE_NOT_ENFORCEABLE ─────────────────────────────────────

def test_the_hla_producer_now_receives_ancestry():
    r = scope_enforceability()["HLA_ECONOMICS"]
    assert r["consumer_found"] and r["consumer_parameters"] == ["hla_result", "ancestry", "person"]
    assert r["entries_declare_a_stratum"] and r["consumer_can_see_a_stratum"]
    assert r["declared_scope_is_enforceable"]
    params = inspect.signature(he.analyze_health_economics).parameters
    assert "ancestry" in params


def test_every_hla_row_declares_it_is_not_chargeable_without_a_stratum():
    facts = [f for f in CURATED_FACTS if f.table == "HLA_ECONOMICS"]
    assert {f.key for f in facts} == set(ALLELES)
    for f in facts:
        assert f.source_stratified and not f.applies_without_stratum, f.key


# ── EXTERNAL_CEA_KEYED_BY_DRUG_NOT_DECISION ──────────────────────────────

def test_the_two_carbamazepine_evaluations_are_two_decisions_under_one_key():
    """The conflation, stated: Plumpton (UK, A*31:01) and Choi (US, Asian
    ancestry, B*15:02) share the pathway "carbamazepine"."""
    evals = for_pathway("carbamazepine")
    assert {c.pmid for c in evals} == {"26046144", "31158306"}
    assert len({c.population for c in evals}) == 2
    assert {c.currency for c in evals} == {"GBP", "USD"}


def test_the_shared_pathways_are_exactly_the_two_known_ones():
    # A scenario is the same paper's variant of an evaluation already in the table, carried beside its base and never booked (`scenario_of`), so it is not a second decision on its pathway.
    shared = {p for p, n in Counter(c.pathway for c in EXTERNAL_CEAS.values() if not c.scenario_of).items()
              if n > 1}
    assert shared == {"allopurinol", "carbamazepine"}
    assert {k: c.scenario_of for k, c in EXTERNAL_CEAS.items() if c.scenario_of} == {"clopidogrel_vha_ticagrelor_at_prasugrel_price": "clopidogrel_vha"}   # a new scenario is a decision to read again
    # allopurinol's two are both B*58:01 (one decision); carbamazepine's are not
    assert all("HLA-B*58:01" in c.comparator for c in for_pathway("allopurinol"))
    assert not any("HLA-B*58:01" in c.comparator
                   for c in for_pathway("carbamazepine"))


def test_a_shared_pathway_fails_closed_and_books_nothing():
    for key in ("carbamazepine", "allopurinol"):
        v = evaluate()[key]
        assert Gate.COMPONENTS_PRESENT in v.failed
        assert v.conditional_nmb is None and not v.is_monetized
    assert "inventing its denominator" in evaluate()["allopurinol"].reason


def test_no_gene_maps_to_a_pathway_two_decisions_share():
    """The condition under which the keying is safe. `_registered_comparator`
    returns the FIRST evaluation of a gene's pathway, so a gene mapped to
    "carbamazepine" would be handed one allele's comparator for the other. When
    someone adds that mapping this fails, and the keying decision (allele and
    drug) is the project's to make first."""
    for allele in ALLELES + ("HLA-B*57:01",):
        if allele != "HLA-B*57:01":
            assert pathway_for_gene(allele) == "", allele
    assert not set(_GENE_TO_PATHWAY.values()) & {"allopurinol", "carbamazepine"}
    for a in ALLELES:
        assert he._registered_comparator({"gene": a}) == ("", ""), a
