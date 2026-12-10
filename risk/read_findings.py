# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""All the read-level scans of one run, interpreted together for the report, the payload and the economics. 2026-11-07.

`build(repeat_scan, mito_scan, chip_scan, gba_scan, hba_scan, pms2_scan)` returns {"available": bool, "repeats": ..., "mito": ..., "chip": ..., "hard_genes": ...} (the hard genes: P1.3,
2026-11-30, `risk/hard_gene_readings.py`); a scan that did not run is carried with its reason and is never read as
negative. `available` is False when no scan ran at all (a run with no alignment), and the report shows nothing then.
"""
from __future__ import annotations

from risk import mito_interpret, repeat_interpret


def build(repeat_scan, mito_scan, chip_scan, gba_scan=None, hba_scan=None, pms2_scan=None, karyotype=None, structural_scan=None) -> dict:
    ran = [s for s in (repeat_scan, mito_scan, chip_scan, gba_scan, hba_scan, pms2_scan, structural_scan) if s is not None]
    if not ran:
        return {"available": False}
    from risk import chip_interpret, hard_gene_readings, karyotype_finding
    out = {"available": True, "repeats": repeat_interpret.interpret(repeat_scan), "mito": mito_interpret.interpret(mito_scan),
           "chip": chip_interpret.interpret(chip_scan), "hard_genes": hard_gene_readings.build(gba_scan, hba_scan, pms2_scan),
           "karyotype": karyotype_finding.build(karyotype)}       # the sex-chromosome constitution, when it is not XX or XY (core.sex_karyotype)
    if structural_scan:                                        # E-850: whole-gene deletions counted from read depth, as cards (risk/structural_cards.py)
        from risk import structural_cards
        out["structural"] = structural_cards.build(structural_scan)
    return out
