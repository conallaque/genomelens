# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 H-31: an allergy-registry indel locus the callset has no record for is read from the alignment when one is attached (2026-12-03). PUBLIC GENOME HG00096 reproduction.

FLG 3321delA printed "unresolved: no variant record starts at the indel's position (a reference block cannot exclude an indel)" on a run with a BAM. The reads can exclude it: with the alignment attached the
site is counted by the shared indel rule (`core.indel_reads`); without one, or when the reads cannot settle it, the locus stays unresolved with its old reason (plus why the reads could not).
"""
from __future__ import annotations

from risk.allergy_genetics import (
    STATE_DETECTED,
    STATE_NOT_DETECTED,
    STATE_UNRESOLVED,
    _indel_from_vcf,
)

V = {"rsid": "rs_flg", "type": "del", "chrom": "1", "vcf_pos": 152_000_000, "vcf_ref": "GA", "vcf_alt": "G"}


class _Src:
    def __init__(self, n_alt, depth, unverified=0):
        self.ev = {"indel_reads": n_alt, "depth": depth, "unverified_reads": unverified}

    def indel_support(self, chrom, pos, ref_len=1, flank=3, **kw):
        return dict(self.ev)


def _assess(state="screened_negative"):
    return lambda source, chrom, pos, rec, **kw: {"state": state, "reason": "r", "effective_depth": 40.0}


def test_no_record_and_no_alignment_stays_unresolved_as_before():
    r = _indel_from_vcf(V, None, "rs_flg", "3321delA", "DEL")
    assert r.state == STATE_UNRESOLVED and "cannot exclude an indel" in r.why


def test_the_reads_exclude_the_deletion():
    r = _indel_from_vcf(V, None, "rs_flg", "3321delA", "DEL", read_source=_Src(0, 40), assess=_assess())
    assert r.state == STATE_NOT_DETECTED and r.copies == 0 and "reads" in (r.source or "") and "40" in (r.source or "")


def test_the_reads_detect_one_copy():
    r = _indel_from_vcf(V, None, "rs_flg", "3321delA", "DEL", read_source=_Src(20, 40), assess=_assess())
    assert r.state == STATE_DETECTED and r.copies == 1


def test_reads_that_cannot_settle_it_leave_it_unresolved_with_both_reasons():
    r = _indel_from_vcf(V, None, "rs_flg", "3321delA", "DEL", read_source=_Src(8, 40), assess=_assess())
    assert r.state == STATE_UNRESOLVED and "cannot exclude an indel" in r.why and "between the bands" in r.why
