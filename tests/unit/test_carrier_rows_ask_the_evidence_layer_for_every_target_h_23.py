# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 H-23 / H-24: every carrier-panel target asks the evidence layer about its locus (2026-12-03). PUBLIC GENOME HG00096 reproduction.

The reproduction printed HFE H63D (rs1799945, called CG) with "Sequence evidence not assessed" while the same page's read-callability block said 24 of 51 usable reads carry G. The row's evidence cell was blank
because `_canonical_targets_by_rsid` held coordinates for only 33 of 51 targets: the other 18 (HFE, F5, F2, HBB, ...) had no coordinate registered "for the evidence layer", though data/rsid_grch38_coordinates.tsv
(dbSNP, GRCh38, REF-verified) places every one of them. The fallback is used ONLY to ask the evidence layer about a locus; it decides no verdict and does not change which sites the callset path reads.
"""
from __future__ import annotations

from risk.carrier import CARRIER_VARIANTS, _attach_evidence, _canonical_targets_by_rsid

#: Targets that stay without an evidence coordinate on purpose, each with its reason: asking about the wrong ALT would print a false negative.
NO_EVIDENCE_COORDINATE = {
    "rs2476601": "PTPN22 R620W: the stored pathogenic allele (A) is the GRCh38 reference base, so there is no ALT to ask about until that panel row is corrected (data/allele_reconciliation.tsv)",
    "rs121964939": "BCKDHA: the target's pathogenic allele is declared UNRESOLVED",
}


def test_every_snv_target_has_a_coordinate_for_the_evidence_layer():
    t = _canonical_targets_by_rsid()
    missing = [e["rsid"] for e in CARRIER_VARIANTS if e["rsid"] not in t and e["rsid"] not in NO_EVIDENCE_COORDINATE]
    assert not missing, missing
    assert not [r for r in NO_EVIDENCE_COORDINATE if r in t], "an excluded target gained a coordinate: remove it from the list"


def test_hfe_h63d_and_c282y_use_the_verified_grch38_positions():
    t = _canonical_targets_by_rsid()
    assert t["rs1799945"] == ("6", 26090951, "C", "G")
    assert t["rs1800562"] == ("6", 26092913, "G", "A")


def test_an_hfe_row_gets_an_evidence_state_from_the_reader():
    class _Ev:
        class state:
            value = "positive"
            is_negative_claim = False
        reason = "x"
        depth = 51
        allele_fraction = 0.47
        genotype_quality = 99
        min_block_depth = None
        caller = "dragen"
        variant_class = "snv"
        class capability:
            local_assembly = False
        def as_dict(self):
            return {}

    class _Reader:
        def __init__(self): self.asked = []
        def at(self, *a):
            self.asked.append(a)
            return _Ev()

    rec = {"rsid": "rs1799945"}
    r = _Reader()
    _attach_evidence([rec], r)
    assert rec["evidence_state"] == "positive" and r.asked == [("6", 26090951, "C", "G")]
