# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The coordinator's follow-up (2026-12-03, "estimate, don't refuse"): the five curated indel rows that stay no-calls show the read evidence that does exist, as a labeled Estimated reading, and stay no-calls.

GJB2 35delG (a run of six C), NOD2 1007fs (a run of three C) and MMP1 1G/2G (a run of two C) are one-base changes in runs: the evidence is the fraction of reads carrying the event, and the stated reason it is uncertain
is that slippage and alignment placement in a run make that fraction unreliable (an assumed 10% slippage floor and ceiling in the likelihood). ACE I/D (a 287-base Alu insertion, PMID 11985486) and CCR5 delta32 (a 32-base
deletion) are measured from the insert sizes of read pairs that span them (`core.repeat_insert_size`), because short reads soft-clip or under-call them (public HG00097: 0.18 of reads showed delta32). The call is untouched:
`call_state` stays "no_call", `risk_copies` stays None.
"""
from __future__ import annotations

import random

from core.indel_no_call_estimates import ESTIMATED_ROWS, attach_estimates_to_no_calls
from report.assemble import _unresolved_line


class _Src:
    def __init__(self, k=0, n=40, shift=0, pairs=40, seed=5, ploidy=None):
        self.k, self.n = k, n
        rng = random.Random(seed)
        self.span = [rng.gauss(430 + shift, 45) for _ in range(pairs)]
        self.ctl = [rng.gauss(430, 45) for _ in range(4000)]

    def indel_support(self, chrom, pos, ref_len=1, flank=3, **kw):
        return {"indel_reads": self.k, "depth": self.n, "unverified_reads": 0}

    def fragment_sizes(self, chrom, left, right, min_mq=30, **kw):
        self.last_kw = kw
        return list(self.span)

    def control_fragment_sizes(self, chrom, width, min_mq=30, **kw):
        return list(self.ctl)


def _row(rsid):
    return {"rsid": rsid, "call_state": "no_call", "my_genotype": "", "risk_copies": None, "risk_allele": "DEL"}


def test_exactly_the_five_rows_are_estimated():
    assert set(ESTIMATED_ROWS) == {"rs80338939", "rs2066847", "rs1799750", "rs1799752", "rs333"}


def test_a_run_row_shows_the_fraction_the_depth_the_genotype_probabilities_and_why_it_is_uncertain():
    rows = [_row("rs80338939")]
    assert attach_estimates_to_no_calls(rows, _Src(k=19, n=40)) == 1
    e = rows[0]["read_estimate"]
    assert e["label"] == "Estimated" and e["method"] == "read_fraction" and e["reads_with_event"] == 19 and e["depth"] == 40
    assert e["most_likely"] == "ref/alt" and e["posterior"]["ref/alt"] > 0.9 and abs(sum(e["posterior"].values()) - 1) < 1e-9
    assert "run of" in e["uncertain_because"] and rows[0]["call_state"] == "no_call" and rows[0]["risk_copies"] is None
    none = [_row("rs2066847")]
    attach_estimates_to_no_calls(none, _Src(k=0, n=40))
    assert none[0]["read_estimate"]["most_likely"] == "ref/ref"


def test_ccr5_is_estimated_from_insert_sizes_and_the_call_stays_a_no_call():
    ccr = [_row("rs333")]
    attach_estimates_to_no_calls(ccr, _Src(shift=0, pairs=40))
    assert ccr[0]["read_estimate"]["method"] == "insert_size" and ccr[0]["call_state"] == "no_call" and ccr[0]["risk_copies"] is None


def test_ace_comes_from_the_breakpoint_reads_and_prints_the_counts_behind_it(monkeypatch):
    """The project's request: a real call for the Alu, from the reads at its junctions (`core.ace_alu`), replacing the insert-size reading that over-called D/D."""
    import core.ace_alu as ace
    fake = {"label": "Estimated", "state": "estimated", "posterior": {"D/D": 0.0, "I/D": 0.98, "I/I": 0.02}, "most_likely": "I/D", "spanning_reads": 9, "left_junction_clips": 6, "right_junction_clips": 7,
            "coverage": 38.0, "call": "no call", "caveat": "c", "source": "s"}
    monkeypatch.setattr(ace, "estimate", lambda source: dict(fake))
    alu = [_row("rs1799752")]
    attach_estimates_to_no_calls(alu, _Src())
    e = alu[0]["read_estimate"]
    assert e["method"] == "breakpoint_reads" and e["most_likely"] == "I/D" and alu[0]["call_state"] == "no_call" and alu[0]["risk_copies"] is None
    line = _unresolved_line(alu[0])
    assert "9 reads span the empty site" in line and "13 reads are clipped" in line and "38x depth" in line and "I/D" in line and "A no call" in line
    assert "insert sizes" not in line


def test_a_row_with_a_genotype_or_not_in_the_list_is_untouched_and_too_thin_a_read_says_so():
    has = {"rsid": "rs333", "call_state": None, "my_genotype": "II"}
    assert attach_estimates_to_no_calls([has, _row("rs1")], _Src()) == 0 and "read_estimate" not in has
    thin = [_row("rs80338939")]
    attach_estimates_to_no_calls(thin, _Src(k=1, n=4))
    assert thin[0]["read_estimate"]["state"] == "not_assessable" and "4" in thin[0]["read_estimate"]["reason"]


def test_the_page_prints_it_beside_not_assessable_and_keeps_the_no_call_wording():
    r = _row("rs80338939")
    attach_estimates_to_no_calls([r], _Src(k=19, n=40))
    line = _unresolved_line(r)
    assert "Not assessable:" in line and "no genotype at this position" in line and "Estimated from the reads" in line and "19 of 40" in line and "A no call" in line
