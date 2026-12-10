# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 H-19: about 350 predictor rows printed the same "Clinical significance is unknown." Each row now states its own evidence class (the
predictor and its call, what gnomAD established, and that it is not a ClinVar screen finding), so two rows read differently
when their evidence differs. The interpretation still says a prediction is not a diagnosis. SYNTHETIC rows -- NOT A REAL PERSON.
"""
from __future__ import annotations

from risk import novel_variants as NV


def _f(**kw):
    f = {"splice_hit": False, "predictor_category": "likely_pathogenic", "n_missense_hits": 1, "frequency_state": NV.CONFIRMED_RARE,
         "am_class": "likely_pathogenic", "am_score": 0.97}
    f.update(kw)
    return f


def test_the_bucket_of_a_row():
    assert NV.bucket_of(_f()) == NV.B_RARE
    assert NV.bucket_of(_f(frequency_state=NV.ABSENT_FROM_GNOMAD)) == NV.B_ABSENT
    assert NV.bucket_of(_f(frequency_state=NV.CONFIRMED_COMMON)) == NV.B_COMMON
    assert NV.bucket_of(_f(frequency_state=NV.FREQUENCY_UNRESOLVED)) == NV.B_UNRESOLVED
    assert NV.bucket_of(_f(splice_hit=True)) == NV.B_SPLICE
    assert NV.bucket_of(_f(predictor_category="uncertain", n_missense_hits=0)) == NV.B_UNCERTAIN


def test_each_row_states_its_evidence_class_not_a_constant():
    rare, absent = NV.interpretation_of(_f(), NV.B_RARE), NV.interpretation_of(_f(frequency_state=NV.ABSENT_FROM_GNOMAD), NV.B_ABSENT)
    for t in (rare, absent):
        assert "Clinical significance is unknown" not in t and "does not establish that this variant causes disease" in t
        assert "it is not among the ClinVar screen's findings above" in t and "pathogenic" not in t.lower()
    assert f"Evidence class: {NV.BUCKET_LABEL[NV.B_RARE]}" in rare and f"Evidence class: {NV.BUCKET_LABEL[NV.B_ABSENT]}" in absent
    assert rare != absent
    assert NV.interpretation_of(_f(mnv_note="Adjacent change."), NV.B_RARE).endswith("Adjacent change.")
