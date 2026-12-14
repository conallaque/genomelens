# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2C19 de-escalation stays a CONDITIONAL value (project, 2026-09-27).

The $1,062.52 is POPular Genetics' comparison: a patient with no
loss-of-function allele, having primary PCI where the default is ticagrelor
or prasugrel, moved to clopidogrel. Weighting it by a US exposure chain
(first MI x stent x the non-clopidogrel share) would apply the trial to
patients it did not enroll and promote it to an expected lifetime value; that
conversion was tried and reverted. These tests keep it conditional, eligible
only for the genotype the source supports, and out of every total.
"""
import pytest

from econ import modeled_total as MT
from econ.parameters import params as ep


def _build(phenotype, finding):
    fwe = [{"kind": "pgx", "gene": "CYP2C19", "drug": "clopidogrel",
            "phenotype": phenotype, "finding": finding}]
    return MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=float(ep.value("wtp_per_qaly")), test_cost=599.0,
                    alt_wtp=None, sex="male", age=45)


@pytest.mark.parametrize("phen,finding", [
    ("Rapid Metabolizer (RM)", "CYP2C19 Rapid Metabolizer (RM) (clopidogrel)"),
    ("Ultra-rapid Metabolizer (UM)", "CYP2C19 Ultra-rapid Metabolizer (UM) (clopidogrel)")])
def test_rapid_and_ultrarapid_get_the_conditional_value_only(phen, finding):
    out = _build(phen, finding)
    (c,) = [x for x in out["conditional"] if x["decision"] == "cyp2c19_p2y12_deescalation"]
    # the source's own arithmetic: 8.98 QALYs per 1,000 x the registered threshold plus 12
    # months' generic ticagrelor-minus-clopidogrel (4 x $41.13, NADAC 2026, already in the
    # model's 2026 price year: D-038; was 1,043.43 in 2019 dollars)
    assert c["value_if_context"] == pytest.approx(
        8.98 / 1000 * float(ep.value("wtp_per_qaly")) + 4 * 41.13 * MT.price_factor(2026), abs=0.01) \
        == pytest.approx(1232.16, abs=0.01)
    # genotype, intervention, population and comparator are all stated
    # closure pass 2026-09-28: the value belongs to every non-carrier of a
    # loss-of-function allele, normal metabolizers included
    assert "No CYP2C19 loss-of-function allele" in c["label"] and "clopidogrel instead of" in c["label"]
    assert "primary PCI" in c["context"] and "ticagrelor or prasugrel" in c["context"]
    assert "ticagrelor/prasugrel" in c["comparator"]
    assert c["in_total"] is False
    # NEVER exposure-weighted into an expected lifetime value
    assert not c.get("exposure") and c.get("nmb") is None
    for key in ("decisions", "alternatives", "other_beneficiaries"):
        assert not any("deescalation" in str(r.get("decision") or r.get("key") or "")
                       for r in out.get(key) or ()), key
    # the totals are the decision rows' own values, nothing from the conditional
    rows = sum(float(d.get("nmb") or 0) for d in out["decisions"])
    assert out["research_value"] + out["evidence_supported_value"] == pytest.approx(rows)


@pytest.mark.parametrize("phen,finding", [
    ("Intermediate Metabolizer (IM)", "CYP2C19 Intermediate Metabolizer (IM) (clopidogrel)"),
    ("Poor Metabolizer (PM)", "CYP2C19 Poor Metabolizer (PM) (clopidogrel)")])
def test_a_loss_of_function_carrier_is_not_eligible_for_deescalation(phen, finding):
    out = _build(phen, finding)
    assert not any(x["decision"] == "cyp2c19_p2y12_deescalation"
                   for x in out["conditional"])


def test_a_duplicate_claim_nothing_honours_is_rerouted_with_its_reason():
    """The cohort's top-drug rows name their drug only in the label. For a
    CYP2C19 rapid metabolizer the antidepressant decision never runs, so
    "hypothetical-panel duplicate" (counted elsewhere) was false in 17 of 50
    samples; the row is an actionable decision with no model (CPIC tricyclic
    guideline, optional recommendation)."""
    fwe = [{"kind": "pgx", "gene": "CYP2C19", "drug": "clopidogrel",
            "phenotype": "Rapid Metabolizer (RM)",
            "finding": "CYP2C19 Rapid Metabolizer (RM) (clopidogrel)",
            "not_valued_reason": "Valued at zero: the genotype does not change care.",
            "decision_state": "ZERO_DECISION_DELTA",
            "econ_status": "econ_not_actionable_at_this_genotype"},
           {"kind": "pgx", "gene": "CYP2C19", "drug": "", "registry_basis": "hypothetical",
            "finding": "CYP2C19 — top-drug actionable (amitriptyline)"}]
    out = MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="male", age=45)
    assert not any(d["decision"].startswith("antidepressant") for d in out["decisions"])
    (e,) = [x for x in out["excluded"] if "amitriptyline" in x["label"]]
    assert e["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"
    assert "PMID 27997040" in e["reason"] and e["drug"] == "amitriptyline"


@pytest.mark.parametrize("gene,drug,finding,phen,priced", [
    ("CYP3A5", "tacrolimus", "CYP3A5 Non-expressor (PM) (tacrolimus)", "Non-expressor (PM)", False),
    ("CYP3A5", "tacrolimus", "CYP3A5 Intermediate expressor (IM) (tacrolimus)", "Intermediate expressor (IM)", True),
    ("UGT1A1", "irinotecan", "UGT1A1 Intermediate Metabolizer (IM) (irinotecan)", "Intermediate Metabolizer (IM)", False),
    ("UGT1A1", "irinotecan", "UGT1A1 Poor Metabolizer (PM, *28/*28) (irinotecan)", "Poor Metabolizer (PM)", True)])
def test_the_phenotype_gate_decides_whether_a_drug_decision_starts(gene, drug, finding, phen, priced, monkeypatch):
    """CPIC tacrolimus: a non-expressor takes the standard dose. DPWG
    irinotecan: *1/*28 needs no action. Neither may start the decision
    (audit 2026-09-27: the gate existed but routing never consulted it)."""
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    out = MT.build(disease_rows=[], fwe_rows=[{"kind": "pgx", "gene": gene, "drug": drug,
                                               "finding": finding, "phenotype": phen}],
                   pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=1e5,
                   test_cost=599.0, alt_wtp=None, sex="male", age=45)
    assert (drug in {d["decision"] for d in out["decisions"]}) is priced
