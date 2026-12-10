# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 3's read-level scans: each scan fails alone, a missing alignment runs nothing, and the combined result and assay claims reach the stage's outputs. 2026-11-07."""
from __future__ import annotations

import argparse
from types import SimpleNamespace

from core.mito_reads import MitoScan, MtVariant
from core.repeat_calls import RepeatCall, RepeatCallStatus
from core.repeat_eh import RepeatScan
from pipeline import read_scans as rs
from risk import read_findings


def _log():
    lines = []
    return lines, lines.append


def _no_chip(monkeypatch):
    """Stands in for the clonal-hematopoiesis and SMN callers: these tests are about the other scans, and no tool is installed here."""
    import core.chip_reads as cr
    import core.smn_calls as sc
    monkeypatch.setattr(cr, "call_chip", lambda *a, **k: cr.ChipScan("not_assessed", reason="GATK is not installed"))
    monkeypatch.setattr(sc, "call_smn", lambda *a, **k: sc.SmnScan("not_assessed", reason="SMNCopyNumberCaller is not installed"))


def test_no_alignment_runs_nothing():
    lines, log = _log()
    assert rs.run_read_scans(argparse.Namespace(bam=None), None, log) == {"repeat_scan": None, "mito_scan": None, "chip_scan": None, "smn_scan": None, "structural_scan": None, "gba_scan": None, "hba_scan": None, "pms2_scan": None}
    assert rs.run_read_scans(argparse.Namespace(bam="x.bam"), None, log)["repeat_scan"] is None and lines == []


def test_a_scan_that_raises_does_not_stop_the_others(monkeypatch):
    import core.mito_reads as mr
    import core.repeat_eh as eh

    def boom(*a, **k):
        raise RuntimeError("tool exploded")
    monkeypatch.setattr(eh, "call_repeats", boom)
    _no_chip(monkeypatch)
    monkeypatch.setattr(mr, "call_mito", lambda *a, **k: MitoScan("called", (MtVariant(263, "A", "G", 1.0, 288, True),), haplogroup="H2a2a", mean_depth=300.0))
    lines, log = _log()
    ns = argparse.Namespace(bam="x.bam", reference=None)
    out = rs.run_read_scans(ns, SimpleNamespace(sex_ploidy={"X": 1.0}), log)
    assert out["repeat_scan"] is None and out["mito_scan"].usable
    assert any("repeat-expansion scan failed" in x for x in lines) and any("Mitochondrial DNA scanned" in x for x in lines)


def test_a_not_assessed_scan_is_logged_with_its_reason_and_kept(monkeypatch):
    import core.mito_reads as mr
    import core.repeat_eh as eh
    monkeypatch.setattr(eh, "call_repeats", lambda *a, **k: RepeatScan("not_assessed", reason="ExpansionHunter is not installed"))
    _no_chip(monkeypatch)
    monkeypatch.setattr(mr, "call_mito", lambda *a, **k: MitoScan("not_assessed", reason="Java 17 is not installed"))
    lines, log = _log()
    out = rs.run_read_scans(argparse.Namespace(bam="x.bam", reference=None), SimpleNamespace(sex_ploidy={}), log)
    assert not out["repeat_scan"].usable and not out["mito_scan"].usable
    assert any("not assessed (ExpansionHunter is not installed)" in x for x in lines) and any("not assessed (Java 17 is not installed)" in x for x in lines)
    res = read_findings.build(out["repeat_scan"], out["mito_scan"], None)
    assert res["available"] and not res["repeats"]["available"] and not res["mito"]["available"] and not res["chip"]["available"]
    assert "ExpansionHunter is not installed" in res["repeats"]["reason"]


def test_the_repeat_caller_gets_the_sex_the_reads_measure_else_the_command_line(monkeypatch):
    """core.reads.ReadSource.sex_ploidy is a PROPERTY (a dict). Calling it raised TypeError on a real alignment, which the stand-ins here, written as methods, had hidden."""
    import core.mito_reads as mr
    import core.repeat_eh as eh
    from core.reads import ReadSource
    assert isinstance(ReadSource.__dict__["sex_ploidy"], property)
    seen = []
    monkeypatch.setattr(eh, "call_repeats", lambda *a, **k: seen.append(k["sex"]) or RepeatScan("not_assessed", reason="stub"))
    monkeypatch.setattr(mr, "call_mito", lambda *a, **k: MitoScan("not_assessed", reason="stub"))
    _no_chip(monkeypatch)
    _, log = _log()
    rs.run_read_scans(argparse.Namespace(bam="x.bam", reference=None, sex="female"), SimpleNamespace(sex_ploidy={"X": 0.5}), log)
    rs.run_read_scans(argparse.Namespace(bam="x.bam", reference=None, sex="female"), SimpleNamespace(sex_ploidy={}), log)
    rs.run_read_scans(argparse.Namespace(bam="x.bam", reference=None), SimpleNamespace(sex_ploidy={}), log)
    assert seen == ["male", "female", None]


def test_a_run_without_scans_has_no_read_findings():
    assert read_findings.build(None, None, None) == {"available": False}


def test_a_usable_scan_builds_rows_and_a_carrier_card():
    scan = RepeatScan("called", (RepeatCall("HTT", "HTT", RepeatCallStatus.DIRECT_REPEAT_CALL, repeat_motif="CAG", allele_1_repeat_count=17, allele_2_repeat_count=45,
                                            pathogenicity_category=__import__("core.repeat_calls", fromlist=["x"]).RepeatCategory.PATHOGENIC, read_support=9),), sex="male")
    mito = MitoScan("called", (MtVariant(1555, "A", "G", 0.039, 279, False),), haplogroup="H2a2a", mean_depth=300.0)
    res = read_findings.build(scan, mito, None)
    row = res["repeats"]["rows"][0]
    assert row["flag"] == "attention" and "pathogenic range" in row["text"] and row["counseling_note"]
    assert res["mito"]["aminoglycoside"]["carrier"] and res["mito"]["aminoglycoside"]["variants"][0]["level"] == 0.039
