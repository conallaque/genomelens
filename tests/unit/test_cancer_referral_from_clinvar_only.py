# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A cancer-genetics referral comes from the ClinVar screen's P/LP findings, never from a hard-coded benign polymorphism (RC7 D-A-300).

THE DEFECT. report/counseling.py fired "Moderate-penetrance cancer-susceptibility variant detected ... Urgency: Within 6 months" on any
carried copy of rs17879961 (CHEK2 I157T), rs1801516 (ATM D1853N) or rs1799966 (BRCA1 S1613G). ClinVar classes the last two Benign
(common polymorphisms; BRCA1 by the ENIGMA expert panel): about one European in three carries rs1799966. Meanwhile a reviewed P/LP
finding in an ACMG gene from the ClinVar screen got only "Confirm in an accredited lab before acting". Now the screen is the only
source of a cancer-genetics trigger, and its urgency follows the review stars. SYNTHETIC rows only.
"""
from __future__ import annotations

import pytest

from report.counseling import evaluate_counseling_triggers, with_screen_triggers


def _carrier(rsid, gene, name):
    return {"rsid": rsid, "gene": gene, "variant_name": name, "risk_copies": 1, "my_genotype": "AG", "risk_allele": "G"}


@pytest.mark.parametrize("rsid,gene,name", [("rs1799966", "BRCA1", "S1613G"), ("rs1801516", "ATM", "D1853N"),
                                            ("rs17879961", "CHEK2", "I157T")])
def test_a_carried_curated_polymorphism_alone_triggers_no_cancer_referral(rsid, gene, name):
    out = evaluate_counseling_triggers([_carrier(rsid, gene, name)], "E3/E3", {}, {}, {}, {})
    assert out["n_triggers"] == 0
    assert with_screen_triggers(out, {"buckets": {}}, None)["n_triggers"] == 0


def _finding(stars, bucket="actionable", gene="BRCA2"):
    return {"buckets": {bucket: [{"gene": gene, "chrom": "13", "pos": 32316462, "ref": "TG", "alt": "T", "zygosity": "heterozygous",
                                  "stars": stars, "interpretation": "pathogenic frameshift.", "condition": "hereditary breast cancer"}]}}


def test_a_reviewed_plp_finding_gets_a_timed_referral_and_counts_as_urgent():
    out = with_screen_triggers(evaluate_counseling_triggers([], "E3/E3", {}, {}, {}, {}), _finding(stars=3), None)
    (t,) = out["triggers"]
    assert t["urgency"] == "Within 3 months, once an accredited laboratory confirms the variant" and out["urgent_count"] == 1


def test_a_single_submitter_plp_finding_is_confirmed_first():
    out = with_screen_triggers(evaluate_counseling_triggers([], "E3/E3", {}, {}, {}, {}), _finding(stars=1), None)
    (t,) = out["triggers"]
    assert t["urgency"] == "Confirm in an accredited lab before acting" and out["urgent_count"] == 0


def test_a_chek2_plp_finding_from_the_screen_still_triggers_with_the_nccn_note():
    out = with_screen_triggers(evaluate_counseling_triggers([], "E3/E3", {}, {}, {}, {}), _finding(stars=2, bucket="dominant_risk",
                                                                                                   gene="CHEK2"), None)
    (t,) = out["triggers"]
    assert "CHEK2" in t["trigger"] and "PMID 37515473" in t["reason"]
