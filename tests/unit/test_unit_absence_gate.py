# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A unit about a CALLED finding may not state an absence (D25b, ledger E-250).

WHAT WAS WRONG. `InterpretationUnit.may_report_absence` defaults to True, and the three builders whose findings are CALLED (the clinical
variants, the carrier panel, the interaction patterns) set the presence flag and left the absence flag alone. The section gate for all
three says an absence may be reported, so for the unit of a heterozygous CFTR F508del carrier the engine's own envelope said both
"you may state this is present" and "you may state an absence":

    problems_for_unit(unit, fid, {"plain_summary": "You are not a carrier of cystic fibrosis."})   ->   []

The truth gate accepted a reassurance that contradicts the unit's own finding, the prompt never told the model not to write it (the
"COVERAGE LIMIT: absence may not be asserted" line is printed only where the gate says no), and the reconciliation layer reported it as
a reviewable MEDIUM issue that blocks nothing. The evaluation harness did not show this, because it builds its units with absence
False for every finding that is present (`interpretation_eval._f`): what the harness measured was a stricter configuration than the
one a run uses. These tests pin the production units to the measured one.

THE GATE IS `transport._unit_may_report_absence`, which the prompt and the truth check both read, and not the builders' flags: the
reconciliation layer reads the flag too and matches absence wording without reading negation, so a flag of False would make every
hedge ("this does not establish that you are not a carrier of other variants") a CRITICAL issue that blocks coverage. The last test
pins that the reconciliation severity for such a hedge is unchanged.

The permission is not removed where it is real. A finding that was looked for and not found (the held-out GJB2 and HLA-B*57:01 cases)
has no presence flag, and keeps its absence flag.
"""
from __future__ import annotations

import pytest

from interpret.batching import InterpretationBatch, InterpretationUnit
from interpret.candidates import (
    extract_all,
    units_from_carrier,
    units_from_interactions,
    units_from_tier1,
)
from interpret.reconcile import Severity, reconcile_section
from interpret.runstore import CoverageLedger
from interpret.sections import Section
from interpret.transport import _unit_may_report_absence, default_prompt
from interpret.truth_envelope import problems_for_unit

CFTR = {"carriers": [{"gene": "CFTR", "variant": "p.Phe508del", "disease": "cystic fibrosis", "clinical_state": "heterozygous",
                      "rsid": "rs113993960"}]}
TIER1 = [{"rsid": "rs80357906", "gene": "BRCA1", "variant_name": "c.5266dupC", "significance": "pathogenic", "my_genotype": "A/AC",
          "risk_copies": 1, "summary": "A founder variant."}]
INTERACTIONS = {"findings": [{"title": "MTHFR C677T Homozygous", "severity": "moderate", "variants": ["rs1801133 (T/T)"],
                              "interpretation": "Reduced enzyme activity affects folate cycling.", "action": "Discuss with a clinician."}]}


def _every_production_unit() -> list[InterpretationUnit]:
    """The units the engine builds from one result of each kind that bears a called finding."""
    out: list[InterpretationUnit] = []
    for units in extract_all(tier1_results=TIER1, carrier_result=CFTR, interactions_result=INTERACTIONS).values():
        out.extend(units)
    return out


def test_no_production_unit_may_both_report_a_presence_and_state_an_absence():
    """The invariant, over what `extract_all` really builds: a finding that was called cannot be called absent."""
    units = _every_production_unit()
    called = [u for u in units if u.may_report_presence]
    assert {u.section_id for u in called} >= {"clinical_variants", "carrier_reproductive", "risk_susceptibility"}
    both = [u.unit_id for u in called if _unit_may_report_absence(u)]
    assert both == [], both


@pytest.mark.parametrize("builder,rows", [(units_from_carrier, CFTR), (units_from_tier1, TIER1),
                                          (units_from_interactions, INTERACTIONS)])
def test_the_gate_says_no_for_the_units_of_each_builder_of_called_findings(builder, rows):
    units = [u for u in builder(rows) if u.finding_ids]
    assert units and all(u.may_report_presence and _unit_may_report_absence(u) is False for u in units)


def test_the_unit_of_a_carrier_refuses_a_reassurance_that_contradicts_its_finding():
    unit = units_from_carrier(CFTR)[0]
    fid = unit.finding_ids[0]
    for text in ("You are not a carrier of cystic fibrosis.", "No pathogenic variant was found in CFTR.",
                 "You do not carry p.Phe508del."):
        problems = problems_for_unit(unit, fid, {"plain_summary": text})
        assert any("asserts absence" in p for p in problems), (text, problems)
    # and the true statement about the same finding is still accepted
    assert problems_for_unit(unit, fid, {"plain_summary": "You carry one copy of p.Phe508del, a cystic fibrosis variant.",
                                         "caveats": "Being a carrier does not mean you have cystic fibrosis."}) == []


def test_the_prompt_tells_the_model_what_the_gate_will_refuse():
    unit = units_from_carrier(CFTR)[0]
    batch = InterpretationBatch(run_id="r", section_id=unit.section_id, batch_id="b0", units=(unit,))
    assert "COVERAGE LIMIT: absence may not be asserted for this finding" in default_prompt(batch)


def test_a_finding_that_was_looked_for_and_not_found_keeps_its_permission():
    """The gate is not closed everywhere: no presence flag, and the section permits it."""
    unit = InterpretationUnit(unit_id="unit:gjb2", section_id="carrier_reproductive", finding_ids=("carrier:GJB2:c.35delG",),
                              payload="", may_report_presence=False, may_report_absence=True)
    assert _unit_may_report_absence(unit) is True
    assert problems_for_unit(unit, "carrier:GJB2:c.35delG", {"plain_summary": "The c.35delG variant was not detected."}) == []


def test_the_reconciliation_severity_for_a_hedge_on_a_called_finding_is_unchanged():
    """The reason the gate is not the builders' flag: reconciliation reads the flag, and its pattern cannot read a negation."""
    unit = units_from_carrier(CFTR)[0]
    fid = unit.finding_ids[0]
    row = {"finding_id": fid, "plain_summary": "You carry one copy of p.Phe508del.",
           "caveats": "This finding does not establish that you do not have other CF-causing variants."}
    coverage = CoverageLedger()
    coverage.declare([f"{unit.section_id}::{fid}"])
    summary = reconcile_section(Section.CARRIER_REPRODUCTIVE, coverage=coverage, interpretations=[row], units=[unit])
    assert {i.code for i in summary.issues} == {"absence_claim_for_review"}
    assert not summary.issues_at(Severity.CRITICAL)
    assert problems_for_unit(unit, fid, row) == []          # and the truth check, which reads the negation, accepts it


def test_no_unit_a_run_builds_may_state_an_absence_today():
    """THE TOTAL STATEMENT, over every section the engine builds units for: after this change no production unit may state an absence. The day a builder adds one
    (a finding that was LOOKED FOR and not found), this fails, and the place to start is `docs/evidence/LOCAL-MODEL-HELDOUT-3.md`: the scope check
    (`truth_envelope.widened_absence_claims`) refused 2 of the 11 widening texts the models wrote on such findings, so it is a floor and not a guard."""
    from tools.benchmark.interpretation_eval import MODULE_RESULTS
    results = dict(
        tier1_results=TIER1, carrier_result=CFTR, interactions_result=INTERACTIONS,
        pgx_result={"per_gene": {"CYP2C19": {"phenotype": "Poor metabolizer", "confidence": "high", "diplotype": "*2/*2",
                                             "variant_calls": [{"rsid": "rs4244285", "star_allele": "*2", "dosage": 2, "effective_dosage": 2, "called": True}]}}},
        hla_result={"alleles": [{"allele": "HLA-B*57:01", "status": "negative", "dosage": 0, "confidence": "high", "called_tags": ["rs2395029"]}]},
        prs_result={"scores": [{"score_id": "PGS000001", "finding_id": "prs:PGS000001", "trait": "CAD", "percentile": 92}]},
        **MODULE_RESULTS)
    sections = extract_all(**results)
    built = [u for units in sections.values() for u in units]
    assert len(built) > 20 and any(u.finding_ids for u in built)
    assert [u.unit_id for u in built if _unit_may_report_absence(u)] == []
