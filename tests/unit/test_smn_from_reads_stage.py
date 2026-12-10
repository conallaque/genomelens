# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SMN1 and SMN2 are read from the attached alignment when the provider gave no DRAGEN file (route 03, lane B, B15, 2026-11-24).

Stage 3 runs the pinned SMNCopyNumberCaller (`core/smn_calls.py`, validated on public genomes in B12) beside the CYP2D6, HLA, repeat, mitochondrial and clonal-hematopoiesis scans, and stage 12 reads
the result as the engine's SMN reading, the provider's DRAGEN file first and the reads second. The adapter is replaced by a stand-in here: what is tested is the wiring, above all that a
tool that cannot run, declines, or is not needed is never read as a normal copy number. SYNTHETIC: a made-up call and made-up files.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from core import smn_calls as S
from pipeline import read_scans as RS
from pipeline.common import _read_smn_input

TAG = "SMNCopyNumberCaller v1.1.2"


def call(copies=2, smn2=2, delta=0, caller=TAG):
    return S.SmnCall(smn1_cn=copies, smn2_cn=smn2, smn2_delta78_cn=delta, total_cn=None if copies is None else copies + smn2 + delta,
                     full_length_cn=None if copies is None else copies + smn2, is_sma=copies == 0, is_carrier=copies == 1, smn1_duplication=None,
                     file_format="smncopynumbercaller.tsv", sample="", caller=caller)


def scan(status="called", copies=2, reason=""):
    c = call(copies) if status != "not_assessed" else None
    return S.SmnScan(status, c, {"median_depth": 38.5, "coverage_mad": 0.071} if c else {}, reason)


def args(tmp_path, **kw):
    return SimpleNamespace(bam=str(tmp_path / "s.bam"), reference=None, smn_calls=None, dna_file=str(tmp_path / "sample.snp-indel.genome.vcf.gz"), **kw)


@pytest.fixture
def stand(monkeypatch):
    """Replaces `call_smn`; records how often it was asked."""
    box = SimpleNamespace(result=scan(), calls=0, error=None)

    def fake(bam, work, **kw):
        box.calls += 1
        if box.error:
            raise box.error
        return box.result
    monkeypatch.setattr(S, "call_smn", fake)
    return box


def test_a_called_scan_is_logged_and_read_as_the_engines_smn_reading(tmp_path, stand):
    logs = []
    got = RS.run_smn_scan(args(tmp_path), object(), logs.append)
    assert got is stand.result and stand.calls == 1
    assert any("SMN1 2, SMN2 2" in m and TAG in m and "38.5" in m for m in logs)
    assert got.engine_reading() == {"SMN1": {"copies": 2, "smn2_copies": 2, "caller": TAG, "file_format": "smncopynumbercaller.tsv", "no_call": False}}


def test_a_one_copy_carrier_is_read_as_one_copy(tmp_path, stand):
    stand.result = scan(copies=1)
    reading = RS.run_smn_scan(args(tmp_path), object(), lambda _m: None).engine_reading()
    assert reading["SMN1"]["copies"] == 1 and reading["SMN1"]["no_call"] is False


def test_a_tool_that_declines_is_a_no_call_that_says_so(tmp_path, stand):
    stand.result = S.SmnScan("no_call", call(None), {}, "SMNCopyNumberCaller made no confident SMN1 call")
    logs = []
    got = RS.run_smn_scan(args(tmp_path), object(), logs.append)
    assert got.engine_reading()["SMN1"] == {"copies": None, "smn2_copies": 2, "caller": TAG, "file_format": "smncopynumbercaller.tsv", "no_call": True}
    assert any("no call" in m and "stays unknown" in m for m in logs)


def test_a_tool_that_could_not_run_passes_nothing_on(tmp_path, stand):
    stand.result = S.SmnScan("not_assessed", None, {}, "the pinned SMNCopyNumberCaller is not installed")
    logs = []
    got = RS.run_smn_scan(args(tmp_path), object(), logs.append)
    assert got.engine_reading() is None and any("not assessed" in m and "not installed" in m for m in logs)


def test_a_scan_that_raises_never_stops_the_run(tmp_path, stand):
    stand.error = RuntimeError("boom")
    logs = []
    assert RS.run_smn_scan(args(tmp_path), object(), logs.append) is None
    assert any("WARNING" in m and "RuntimeError" in m and "not assessed" in m for m in logs)


def test_the_providers_dragen_file_comes_first_and_the_reads_are_not_run_again(tmp_path, stand):
    (tmp_path / "sample.smn.tsv").write_text("x")
    a = args(tmp_path)
    assert RS.provider_smn_file(a) == str(tmp_path / "sample.smn.tsv")
    assert RS.run_smn_scan(a, object(), lambda _m: None) is None and stand.calls == 0
    explicit = args(tmp_path)
    explicit.smn_calls = str(tmp_path / "named.tsv")
    assert RS.provider_smn_file(explicit) == str(tmp_path / "named.tsv")
    assert RS.run_smn_scan(explicit, object(), lambda _m: None) is None and stand.calls == 0


def test_no_alignment_runs_no_scans(tmp_path, stand):
    out = RS.run_read_scans(SimpleNamespace(bam=None), None, lambda _m: None)
    assert out == {"repeat_scan": None, "mito_scan": None, "chip_scan": None, "smn_scan": None, "structural_scan": None, "gba_scan": None, "hba_scan": None, "pms2_scan": None} and stand.calls == 0


# ── stage 12 reads the provider's file first and the reads second ───────────────────────────────

READING = {"SMN1": {"copies": 1, "smn2_copies": 2, "caller": TAG, "file_format": "smncopynumbercaller.tsv", "no_call": False}}
DRAGEN_TSV = ("#Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\tSMN2delta7-8_CN\tTotal_CN_raw\tFull_length_CN_raw\n"
              "sample\tFalse\tFalse\t3\t1\t0\t4.01\t4.0\n")


def test_with_no_provider_file_the_reading_from_the_reads_is_used_and_logged(tmp_path):
    logs = []
    assert _read_smn_input(args(tmp_path), logs.append, from_reads=READING) == READING
    assert any(TAG in m and "from the reads" in m and "SMN1 1" in m for m in logs)


def test_with_neither_there_is_no_reading_and_so_nothing_is_claimed(tmp_path):
    assert _read_smn_input(args(tmp_path), lambda _m: None) is None
    assert _read_smn_input(args(tmp_path), lambda _m: None, from_reads={}) is None
    assert _read_smn_input(args(tmp_path), lambda _m: None, from_reads={"SMN1": None}) is None


def test_the_providers_file_wins_over_the_reads(tmp_path):
    f = tmp_path / "named.tsv"
    f.write_text(DRAGEN_TSV)
    a = args(tmp_path)
    a.smn_calls = str(f)
    got = _read_smn_input(a, lambda _m: None, from_reads=READING)
    assert got["SMN1"]["copies"] == 3 and got["SMN1"]["caller"].upper().startswith("DRAGEN")


def test_a_provider_file_that_cannot_be_used_falls_back_to_the_reads_and_says_so(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("not an SMN table\n")
    a = args(tmp_path)
    a.smn_calls = str(bad)
    logs = []
    assert _read_smn_input(a, logs.append, from_reads=READING) == READING
    assert any("not used" in m for m in logs) and any("from the reads" in m for m in logs)
    assert _read_smn_input(a, lambda _m: None) is None            # and with no reads either, nothing


def test_the_stages_declare_what_they_pass_on():
    """The docstring lists are what `tools.dev.connections` reads; they must name the new value in both stages."""
    import pipeline.stages.clinical as clinical
    import pipeline.stages.reads as reads
    assert "smn_from_reads" in reads.run.__doc__.split("Writes:")[1]
    assert "smn_from_reads" in clinical.run.__doc__.split("Reads:")[1].split("Writes:")[0]
