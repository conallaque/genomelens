# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mortality hazard ratio is classified before anything can use it."""
from __future__ import annotations

import pytest

from econ.lifetime.brca1.mortality_hr_audit import (AUDITS, AdmissibleUse,
                                                    CausalContrast,
                                                    non_breast_cancer_share_of_gap,
                                                    stratum)


def test_no_estimate_is_admissible_as_a_quantitative_input():
    assert not [k for k, a in AUDITS.items() if a.may_drive_the_model]


def test_the_all_cause_estimate_is_inadmissible():
    a = AUDITS["brrm_all_cause_brca1"]
    assert a.admissible_use is AdmissibleUse.INADMISSIBLE
    assert not a.may_drive_the_model


def test_neither_estimate_is_an_information_effect():
    """Both are nested inside the informed arm: eligibility required an
    existing DNA result and observation began at that result."""
    for a in AUDITS.values():
        assert a.contrast is (
            CausalContrast.SURGERY_VS_SURVEILLANCE_AMONG_KNOWN_CARRIERS)
        assert not a.contrast.is_an_information_effect


def test_only_one_contrast_answers_the_genomelens_question():
    informative = [c for c in CausalContrast if c.is_an_information_effect]
    assert informative == [CausalContrast.GENOMIC_INFORMATION_TIMING_EFFECT]


def test_roughly_half_the_all_cause_gap_is_not_breast_cancer():
    """The arithmetic that disqualifies the all-cause estimate.
    Mastectomy cannot halve ovarian-cancer mortality."""
    share = non_breast_cancer_share_of_gap()
    assert 0.45 < share < 0.50, share


@pytest.mark.parametrize("cause,expected", [
    ("all_causes", 0.341), ("breast_cancer", 0.089),
    ("ovarian_cancer", 0.466), ("other_malignancy", 0.545)])
def test_the_cause_specific_rate_ratios_reproduce(cause, expected):
    assert stratum(cause).crude_rate_ratio == pytest.approx(expected,
                                                            abs=0.002)


def test_mastectomy_cannot_explain_the_non_breast_strata():
    """Ovarian and other-malignancy mortality both roughly halve. No
    mechanism of bilateral mastectomy produces that."""
    for cause in ("ovarian_cancer", "other_malignancy"):
        rr = stratum(cause).crude_rate_ratio
        assert 0.4 < rr < 0.6, (cause, rr)


def test_the_breast_specific_estimate_is_a_directional_check_only():
    a = AUDITS["brrm_breast_specific_brca1"]
    assert a.admissible_use is AdmissibleUse.DIRECTIONAL_PLAUSIBILITY_CHECK
    assert a.deaths_surgical == 1, "it rests on one death"
    assert a.interval_spans_a_factor_of == pytest.approx(46.0)


def test_the_confidence_interval_discrepancy_is_recorded_not_resolved():
    """The Results text and Table 3 say 0.20-0.80; the abstract says
    0.20-0.90. No erratum is indexed, so the model records both rather
    than silently picking one."""
    a = AUDITS["brrm_all_cause_brca1"]
    assert a.ci_high == 0.80
    assert a.ci_high_alternative == 0.90
    assert "ABSTRACT" in a.ci_discrepancy_note
    assert "No erratum" in a.ci_discrepancy_note


def test_every_estimate_states_its_reasoning():
    for a in AUDITS.values():
        assert len(a.reasoning) > 100, a.estimate_id
        assert a.pmid
