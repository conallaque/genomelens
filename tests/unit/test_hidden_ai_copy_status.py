# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The AI prompt and the AI's candidate units never call an estimated or unread tier-1 row "normal" (hidden value HV-03, the AI part; the coordinator's ruling of 2026-11-29: an
estimated row reaches the AI as "probable carrier (p=...)", read through `effective_risk_copies()`). SYNTHETIC rows only.

The prompt read `(risk_copies or 0) == 0` and said "no risk allele (normal genotype)" for a row tier 1 refused (risk_copies 0, unresolved) and for a strand-estimated row (risk_copies None);
the candidate unit passed risk_copies with no flag.
"""
from __future__ import annotations

from interpret.legacy.categories import _build_category_prompt
from report.dosage import copy_status_text

EST = {"expected_copies": 0.7, "p_plus": 0.7, "copies_if_plus": 1, "copies_if_other": 0, "provenance": "Estimated", "basis": "allele frequency", "source": "gnomAD"}


def _row(**over) -> dict:
    r = {"rsid": "rs1", "gene": "CHEK2", "variant_name": "I157T", "my_genotype": "AG", "significance": "high", "summary": "s", "risk_copies": 1, "unresolved": False}
    r.update(over)
    return r


def test_each_state_gets_its_own_words_and_only_an_assessed_zero_is_normal():
    assert copy_status_text(_row(risk_copies=0)) == "no risk allele (normal genotype)"
    assert copy_status_text(_row(risk_copies=1)) == "1 copy of risk allele (heterozygous)" and copy_status_text(_row(risk_copies=2)).startswith("2 copies")
    est = copy_status_text(_row(risk_copies=None, strand_estimate=EST))
    assert est.startswith("estimated: about 0.70 copies") and "probable carrier (p=0.70)" in est and "not a call" in est and "normal" not in est
    refused = copy_status_text(_row(risk_copies=0, unresolved=True, unresolved_reason="the strand of this row is not established"))
    assert refused.startswith("not assessed") and "(the strand of this row is not established)" in refused and "not a normal result" in refused
    assert copy_status_text(_row(risk_copies=None)).startswith("not assessed")


def test_the_category_prompt_says_not_assessed_or_probable_carrier_never_normal_genotype_for_those_rows():
    prompt = _build_category_prompt("Cancer", [_row(rsid="rsA", risk_copies=0, unresolved=True), _row(rsid="rsB", risk_copies=None, strand_estimate=EST), _row(rsid="rsC", risk_copies=0)])
    lines = {ln.split(" | ")[0].strip("• ").strip(): ln for ln in prompt.splitlines() if ln.startswith("• ")}
    assert "not assessed" in lines["rsA"] and "normal genotype" not in lines["rsA"]
    assert "probable carrier (p=0.70)" in lines["rsB"] and "normal genotype" not in lines["rsB"]
    assert "no risk allele (normal genotype)" in lines["rsC"]


def test_the_candidate_unit_carries_the_state_in_words_and_the_unresolved_flag():
    from interpret.candidates import units_from_tier1
    units = units_from_tier1([_row(rsid="rsA", gene="CHEK2", risk_copies=0, unresolved=True), _row(rsid="rsB", gene="ATM", risk_copies=None, strand_estimate=EST)])
    payload = "\n".join(u.payload for u in units)
    chek2 = next(u.payload for u in units if u.unit_id.endswith("CHEK2"))
    atm = next(u.payload for u in units if u.unit_id.endswith("ATM"))
    assert "copy_status=not assessed" in chek2 and "unresolved=True" in chek2
    assert "probable carrier (p=0.70)" in atm and "normal genotype" not in payload
