# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 L16: a curated row with no genotype in the callset says what the reads show at that position (2026-12-03). PUBLIC GENOME HG00096 reproduction: "Curated loci that resolved to no usable call: 2x NO_CALL, 13x REFBLOCK".

The row stays a no-call (the callset has no genotype and nothing here invents one); beside "Not assessable: no genotype at this position" the page states the reads' own finding at the position, by the same
four states the carrier panel uses (no alternate allele at adequate depth, alternate allele seen, not assessable, not covered), with the depth behind it.
"""
from __future__ import annotations

from core.tier1_reads import attach_reads_to_no_calls
from report.assemble import _unresolved_line


class _Src:
    def __init__(self, state, reason, depth):
        self.s = (state, reason, depth)
        self.asked = []


def _assess(calls):
    def f(source, chrom, pos, rec, **kw):
        calls.append((chrom, pos, rec.ref, rec.alt))
        st, why, d = source.s
        return {"state": st, "reason": why, "effective_depth": d}
    return f


def _row(rsid="rs1799945", risk="G"):
    return {"rsid": rsid, "risk_allele": risk, "call_state": "no_call", "my_genotype": "", "unresolved": True, "unresolved_reason": "no genotype at this position", "risk_copies": None}


def test_a_no_call_row_gets_the_reads_statement_and_stays_a_no_call():
    calls = []
    rows = [_row(), {"rsid": "rs1", "call_state": None, "my_genotype": "AG"}]
    n = attach_reads_to_no_calls(rows, _Src("screened_negative", "no alternate allele in 31 usable reads", 31.0), assess=_assess(calls))
    assert n == 1 and calls == [("6", 26090951, "C", "G")]
    r = rows[0]
    assert r["call_state"] == "no_call" and r["my_genotype"] == "" and r["risk_copies"] is None, "nothing is invented"
    assert r["read_state"] == "screened_negative" and "31" in r["read_basis"] and "no alternate allele" in r["read_basis"]
    assert "read_basis" not in rows[1]


def test_the_page_prints_it_beside_not_assessable():
    r = _row()
    r["read_basis"] = "Reads: no alternate allele in 31 usable reads (31.0x)"
    line = _unresolved_line(r)
    assert "Not assessable:" in line and "no genotype at this position" in line and "Reads: no alternate allele in 31 usable reads" in line


def test_alternate_seen_and_not_assessable_are_stated_not_called():
    for st, word in (("alternate_observed", "alternate allele seen"), ("not_assessable", "not assessable from the reads")):
        rows = [_row()]
        attach_reads_to_no_calls(rows, _Src(st, "x", 12.0), assess=_assess([]))
        assert word in rows[0]["read_basis"] and rows[0]["call_state"] == "no_call"


def test_a_row_with_no_known_position_is_left_alone():
    rows = [_row(rsid="rsNOTAREALID")]
    assert attach_reads_to_no_calls(rows, _Src("screened_negative", "x", 30.0), assess=_assess([])) == 0 and "read_basis" not in rows[0]
