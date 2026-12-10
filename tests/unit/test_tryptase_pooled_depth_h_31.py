# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 H-31, second half: the pooled copy number of the tryptase genes TPSAB1 and TPSB2 from read depth, labeled Estimated and UNVALIDATED (2026-12-03; the coordinator's order).

Hereditary alpha-tryptasemia is an extra copy of the alpha-tryptase-encoding sequence at TPSAB1. The registry says no validated short-read method was found and asks for ddPCR; no public sample with a known tryptase copy number was found either. What the reads CAN give is the depth over TPSAB1 and
TPSB2 together (reads of the two near-identical genes are counted as one pool, mapping quality included, because the aligner places them at either), against unique-sequence windows 2 to 8 Mb away. A usual genome has four copies of the pool (two of each gene); each extra copy adds a
quarter. It cannot tell alpha from beta: five or more copies is CONSISTENT with an extra alpha copy, not specific for it, and a TPSB2 deletion hides one. The registry row and its text are unchanged.
"""
from __future__ import annotations

from core.tryptase_reads import BASELINE_RATIO, SPANS, estimate


class _Src:
    def __init__(self, ratio, ctl=0.3):
        self.ratio, self.ctl = ratio * BASELINE_RATIO, ctl

    def read_count(self, chrom, start, end, min_mq=30):
        in_pool = chrom == "16" and any(lo - 1 <= start and end <= hi + 1 for lo, hi in SPANS.values())
        wobble = 1 + 0.03 * (((start // 10_000) % 5) - 2) / 2
        return int((self.ctl * self.ratio if in_pool else self.ctl * wobble) * (end - start))


def test_four_five_and_six_copies_of_the_pool_are_told_apart():
    for ratio, state, copies in ((1.0, "four_copies_consistent", 4), (1.25, "five_copies_consistent", 5), (1.5, "six_or_more_consistent", 6), (0.5, "two_or_fewer_consistent", 2)):
        e = estimate(_Src(ratio))
        assert e["state"] == state and e["label"] == "Estimated" and e["validated"] is False, (ratio, e)
        assert abs(e["copies_estimate"] - copies) < 0.3 and e["raw_ratio"] > e["ratio"]


def test_between_the_bands_is_inconclusive_and_thin_depth_is_not_assessable():
    assert estimate(_Src(1.16))["state"] == "inconclusive" and estimate(_Src(1.38))["state"] == "inconclusive"
    assert estimate(_Src(1.0, ctl=0.004))["state"] == "not_assessable"


def test_the_statement_says_what_it_cannot_say():
    e = estimate(_Src(1.25))
    assert "cannot tell alpha from beta" in e["statement"] and "consistent with" in e["statement"] and "not validated" in e["statement"]
    assert "no public sample with a known copy number" in e["validation_note"]


# ── beside the allergy registry's TPSAB1 rows ─────────────────────────────────────────────────────────────────────────────────────────────────────

import pytest  # noqa: E402

from report.allergy_section import build_allergy_html  # noqa: E402
from risk.allergy_genetics import analyze_allergy_genetics  # noqa: E402


@pytest.fixture(scope="module")
def est():
    return estimate(_Src(1.25))


def test_the_tpsab1_rows_carry_the_estimate_and_stay_not_assessable(est):
    res = analyze_allergy_genetics(None, tryptase_estimate=est)
    rows = [e for e in res["entries"] if e["kind"] == "copy_number" and "TPSAB1" in e["genes"]]
    assert rows and all(r["state"] == "not_assessable" and r["read_estimate"]["state"] == "five_copies_consistent" for r in rows)
    other = [e for e in res["entries"] if e["kind"] != "copy_number"]
    assert not any("read_estimate" in e for e in other)
    assert not any("read_estimate" in e for e in analyze_allergy_genetics(None)["entries"])


def test_the_page_prints_the_statement_beside_the_status_and_says_it_is_not_validated(est):
    html = build_allergy_html(analyze_allergy_genetics(None, tryptase_estimate=est))
    assert "consistent with five copies" in html and "not validated" in html and "cannot tell alpha from beta" in html
