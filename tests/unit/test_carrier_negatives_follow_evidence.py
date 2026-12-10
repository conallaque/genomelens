# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The carrier negatives list holds only targets whose own evidence is a negative, and GBA1 is never one from a callset block (RC7 D-A-310/311).

THE DEFECTS (report/pages/carrier.py, risk/carrier.py):
  D-A-311  "No alternate allele detected, with adequate sequence evidence:" was built from the dose verdict, so it listed a target whose own state
           was "Variant detected" and six whose state was "cannot support a confident result"; a target with no state read as part of the next one.
  D-A-310  GBA L444P was "No alternate allele detected, with adequate sequence evidence" from a callset block, "Not covered" in the read check,
           and "not a clinical negative" from the GBA1/GBAP1 reader: three states for one target beside a pseudogene.
SYNTHETIC records only.
"""
from __future__ import annotations

import re

from core.findings import EvidenceState, LocusEvidence
from report.pages.carrier import build_carrier_html
from risk import carrier as C

_HEAD = "No alternate allele detected, with adequate sequence evidence:"


def _rec(gene, variant, state, rsid="rs1", dp=30):
    return {"gene": gene, "variant": variant, "rsid": rsid, "disease": "d", "inheritance": "AR", "evidence_state": state, "min_block_depth": dp}


def _negatives_line(html: str) -> str:
    m = re.search(re.escape(_HEAD) + r"(.*?)</div>", html, re.S)
    return m.group(1) if m else ""


def test_only_adequate_negatives_sit_under_the_negative_heading():
    carr = {"affected": [], "carriers": [], "unresolved": [], "untestable": [], "not_carriers": [
        _rec("HEXA", "c.1278insTATC", "negative_with_adequate_evidence"),
        _rec("PANEL", "row", "positive"),
        _rec("CFTR", "F508del", "unresolved"),
        _rec("ASPA", "E285A", None)]}
    html = build_carrier_html(carr)
    line = _negatives_line(html)
    assert "HEXA" in line and "PANEL" not in line and "CFTR" not in line and "ASPA" not in line
    assert "No copy counted, but the sequence evidence says: Variant detected:" in html
    assert "No copy counted, but the sequence evidence says: Sequence data present, but this caller" in html
    assert "ASPA E285A (MinDP 30; Sequence evidence not assessed)" in html        # a stateless item states that it has none


class _Reader:
    def at(self, chrom, pos, ref, alt):
        return LocusEvidence(assembly="GRCh38", chrom=chrom, pos=pos, ref=ref, alt=alt, variant_class="snv", evidence_source="reference_block",
                             min_block_depth=29, state=EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE, reason="hom-ref block")


def test_a_gba_block_is_never_an_adequate_negative(monkeypatch):
    monkeypatch.setattr(C, "_canonical_targets_by_rsid", lambda: {"rs421016": ("1", 155235252, "A", "G"), "rs9": ("7", 1, "A", "G")})
    recs = [{"gene": "GBA", "rsid": "rs421016", "variant": "L444P"}, {"gene": "HEXA", "rsid": "rs9", "variant": "x"}]
    C._attach_evidence(recs, _Reader())
    gba, hexa = recs
    assert gba["evidence_state"] == "unsupported_by_short_read" and gba["evidence_supports_negative"] is False
    assert "GBAP1" in gba["evidence_reason"]
    assert hexa["evidence_state"] == "negative_with_adequate_evidence"
    carr = {"affected": [], "carriers": [], "unresolved": [], "untestable": [], "not_carriers": [{**gba, "disease": "Gaucher", "inheritance": "AR"}]}
    html = build_carrier_html(carr)
    assert "GBA L444P" not in _negatives_line(html) and "Not reliably resolvable from 30x short-read data" in html


def test_the_read_check_points_a_gba_target_to_the_paralog_reader():
    carr = {"affected": [], "carriers": [], "unresolved": [], "untestable": [], "not_carriers": [_rec("GBA", "L444P", "unsupported_by_short_read", "rs421016")],
            "read_callability": {"n_positions": 1, "counts": {"not_covered": 1},
                                 "positions": {"rs421016": {"gene": "GBA", "state": "not_covered", "reason": "no reads"}}}}
    html = build_carrier_html(carr)
    assert "GBA1/GBAP1 paralog reader" in html.split('id="carrier-reads"', 1)[-1]
