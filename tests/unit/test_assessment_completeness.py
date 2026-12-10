# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Unexplained $0 is a defect (project, 2026-09-26): every unquantified row
names why, and a quantified subtotal beside open pathways is INCOMPLETE."""
import econ.health_economics as he
import econ.modeled_total as MT
from econ import monetization_state as MS
from tests.unit.test_sex_context_states import _build


def test_known_female_brca2_is_complete():
    a = _build("female")["assessment"]
    assert a["state"] == "COMPLETE" and a["n_unquantified"] == 0


def test_known_male_brca2_is_incomplete_actionable_not_zero():
    a = _build("male")["assessment"]
    assert a["state"] == "INCOMPLETE_ASSESSMENT"
    assert "ACTIONABLE_ECONOMICALLY_UNQUANTIFIED" in a["reasons"]
    # the finding counted once per open pathway: its breast pathway (no
    # economic anchor for men) and its prostate value in the family-history
    # context (the UK NSC's group), each once -- a conditional value is not
    # listed twice under its row label and its ledger key (2026-09-26)
    assert a["reasons"]["ACTIONABLE_ECONOMICALLY_UNQUANTIFIED"] == [
        "BRCA2 pathogenic variant (heterozygous)"]
    assert len(a["reasons"]["CONTEXT_UNRESOLVED"]) == 1
    assert a["n_unquantified"] == 2
    assert "not a conclusion" in a["sentence"]


def test_unresolved_sex_is_incomplete_context():
    a = _build(None)["assessment"]
    assert a["state"] == "INCOMPLETE_ASSESSMENT"
    assert "CONTEXT_UNRESOLVED" in a["reasons"]


def test_an_unclassified_row_is_named_a_defect():
    inv = {"rows": [{"where": "excluded", "label": "x", "state": MS.State.UNCLASSIFIED.value,
                     "value": None}]}
    a = MS.assessment({}, inv)
    assert "ROUTING_CALCULATION_OR_RENDERING_DEFECT" in a["reasons"]
    assert a["state"] == "INCOMPLETE_ASSESSMENT"


def test_the_real_producer_never_prices_isoniazid_from_a_detox_row():
    """Whole path: a SLOW acetylator from the detox module, with NAT2 never
    called by the PGx module, yields an awareness row and NO isoniazid
    decision (27 of 27 public genomes were priced before 2026-09-26)."""
    detox = {"available": True, "findings": [
        {"gene": "NAT2", "impact": "reduced-clearance", "trait": "NAT2",
         "result": "Predicted SLOW NAT2 acetylator.", "confidence": "moderate"}]}
    res = he.analyze_health_economics({"pgx_summary": {}}, None, detox_result=detox)
    fwe = res["findings_with_economics"]
    assert any("slow acetylator" in str(f.get("finding", "")).lower() for f in fwe)
    out = MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   sex="male", age=45, alt_wtp=None)
    assert "isoniazid" not in {d["decision"] for d in out["decisions"]}
    # ...and the decision it would change is recorded, never silently
    # dropped (audit 2026-09-27): technically unresolved, with its input
    (row,) = [e for e in out["excluded"] if "isoniazid" in e["label"]]
    assert row["method"] == "NOT_ASSESSABLE" and "PGx-grade NAT2" in row["reason"]
