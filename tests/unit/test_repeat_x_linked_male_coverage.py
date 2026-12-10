# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A male's X-linked repeat locus is held to a haploid coverage floor (RC7 D-A-309 / H-30, 2026-12-02).

THE DEFECT. core/repeat_eh.translate_locus called a count low confidence below `MIN_COVERAGE` (20x). ExpansionHunter's coverage at an
X-linked locus in a male is haploid depth, about half the autosomal, so a 30x male's AR and FMR1 (about 15x) always read "thin or
wide-interval read support", the only two of 32 loci that did. The floor is halved for an X-linked locus in a male. SYNTHETIC results.
"""
from __future__ import annotations

from core import repeat_eh as eh
from core.repeat_calls import RepeatCallStatus as S

AR = {"LocusId": "AR", "LocusStructure": "(GCA)*", "ReferenceRegion": "chrX:67545316-67545385", "VariantType": "Repeat"}


def _result(cov, alleles="22", ci="22-22", span="(22, 10)"):
    var = {"Genotype": alleles, "GenotypeConfidenceInterval": ci, "CountsOfSpanningReads": span,
           "RepeatUnit": eh.TARGET_UNIT.get("AR", "GCA"), "VariantType": "Repeat"}
    return {"Coverage": cov, "ReadLength": 150, "AlleleCount": 1, "Variants": {"v1": var}}


def test_a_male_ar_count_at_haploid_depth_is_a_direct_call():
    assert eh.translate_locus(AR, _result(16.0), sex="male", tag="v5.0.0").status is S.DIRECT_REPEAT_CALL


def test_a_male_below_the_haploid_floor_is_still_low_confidence():
    assert eh.translate_locus(AR, _result(9.0), sex="male", tag="v5.0.0").status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE


def test_a_female_keeps_the_diploid_floor():
    r = _result(16.0, alleles="22/24", ci="22-22/24-24", span="(22, 10), (24, 9)")
    assert eh.translate_locus(AR, r, sex="female", tag="v5.0.0").status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE
    assert eh.translate_locus(AR, {**r, "Coverage": 30.0}, sex="female", tag="v5.0.0").status is S.DIRECT_REPEAT_CALL
