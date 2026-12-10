# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The monogenic comparator registry must not overstate what it holds."""

from econ.monogenic_comparator import (MANAGEMENT_ARMS,
                                       PALB2_LIFETIME_BREAST_RISK,
                                       arm_for, arms_for_gene,
                                       comparability_for,
                                       penetrance_disagreement_span)
from econ.usual_care_comparator import Comparability


def test_no_arm_is_transferable_without_rebasing():
    """Every arm is UK NHS, 2021 pounds, 3.5%/3.5% against a US 3%/3%
    engine. Honest state: citable evidence, not a US number to book."""
    assert not any(a.is_transferable_without_rebasing
                   for a in MANAGEMENT_ARMS.values())


def test_a_dominant_strategy_carries_no_icer():
    """A NEGATIVE ICER IS NOT A COST PER QALY.

    Wei 2024 reports -1942 for BRCA1 and -89 for BRCA2. Both mean the
    strategy is cheaper and more effective. Storing those as ratios would
    invite ranking on them, and BRCA2 would then look 22 times 'worse'
    than BRCA1 while both are dominant. Dominance is the finding.
    """
    for gene in ("BRCA1", "BRCA2"):
        arm = arms_for_gene(gene)[0]
        assert arm.dominant and arm.icer_per_qaly is None
    palb2 = arm_for("wei2024_palb2")
    assert palb2.icer_per_qaly == 2381.0 and not palb2.dominant


def test_only_management_evidence_is_admitted():
    """A testing-policy CEA prices FINDING the carrier. This engine's
    carrier is already found, so that ICER answers another question."""
    assert all(a.prices_a_management_decision
               for a in MANAGEMENT_ARMS.values())


def test_genes_without_a_management_arm_are_not_comparable():
    """The five MODEL_GAP genes must not silently borrow a breast arm."""
    for gene in ("LDLR", "APOB", "PCSK9"):
        assert comparability_for(gene) is Comparability.NOT_COMPARABLE
    assert comparability_for("PALB2") is Comparability.PARTIALLY_COMPARABLE


def test_the_palb2_penetrance_disagreement_is_preserved():
    """39.5% / 44% / 53% is a live disagreement, not noise to average.

    The span straddles the 29-42% range in which risk-reducing mastectomy
    becomes cost-effective, so collapsing it to a point estimate would
    decide the answer by choosing a citation.
    """
    lo, hi = penetrance_disagreement_span()
    assert (lo, hi) == (0.395, 0.53)
    assert len(PALB2_LIFETIME_BREAST_RISK) >= 3
    assert hi - lo > 0.10


def test_the_screening_only_model_cannot_source_economics():
    """Lowry 2022 is the most PALB2-specific model published and reports
    no costs and no QALYs. Source-genre mismatch is the failure mode."""
    entry = PALB2_LIFETIME_BREAST_RISK["lowry2022_carriers"]
    assert "NOT AN ECONOMIC EVALUATION" in entry["note"]
    assert entry["pmid"] == "35175286"
