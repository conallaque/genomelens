# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SMN1 and SMN2 copy number from the reads, by the pinned SMNCopyNumberCaller v1.1.2 (route 03, lane B, B12, 2026-11-24).

`call_smn` copies the tool's own regions out of an alignment, runs the pinned tool on the copy, and returns the same `SmnCall` the DRAGEN reader returns, so the engine reads one shape whichever tool made
it. The tests run it against a stand-in for the tool that writes output in the tool's own table and JSON layout (the layout is copied from `smn_caller.py` v1.1.2: `write_to_tsv` and the sample record), so the
logic around the tool is tested in milliseconds: which regions are copied, what is handed to the tool, and above all what happens when it does not run, declines, or fails its own coverage check. A copy number is
read as a copy number only from a clean run; everything else is "not assessed" or a no-call, never a normal gene count. The real tool is exercised on public genomes by tools/benchmark/validate_smn.py.

SYNTHETIC: a made-up tools folder, made-up regions and made-up tool output.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

from core import smn_calls as S
from core.caller_licensing import DEPENDENCIES, LicenceBucket
from core.external_callers import CallerRun, CallerStatus, write_marker
from core.read_slices import SliceError

TAG = "v1.1.2"
BED = ("chr5\t70049522\t70071755\tSMN2_Exon_1-6\texon16\t0.42\n"
       "chr5\t70072855\t70078755\tSMN2_Exon_7-8\texon78\t0.41\n"
       "chr1\t1000\t3000\tnorm_chr1_1\tnorm\t0.40\n"
       "chr22\t0\t500\tnorm_chr22_1\tnorm\t0.39\n")
HEADER = "Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\tSMN2delta7-8_CN\tTotal_CN_raw\tFull_length_CN_raw\tg.27134T>G_CN\tSMN1_CN_raw\n"


@pytest.fixture(autouse=True)
def _alignment_build_is_grch38(monkeypatch):
    """These tests build their own stand-in alignments, whose headers are not a real assembly's; the build check (core/read_build.py, RC9, ledger E-712) is tested in test_read_build_guard_rc9.py, so here the build reads as GRCh38."""
    monkeypatch.setattr("core.read_build.bam_build", lambda *a, **k: "grch38")
    monkeypatch.setattr("core.smn_calls.build_refusal", lambda *a, **k: None)      # the adapter's own binding too, so a test run that re-imported core.read_build cannot bypass the stand-in


def _tsv(smn1="2", smn2="1", d78="0", sma="False", carrier="False", total="3.02", full="3.05", g="0"):
    return HEADER + f"slice\t{sma}\t{carrier}\t{smn1}\t{smn2}\t{d78}\t{total}\t{full}\t{g}\t2,2,2,2,2,2,2,2\n"


def _json(mad=0.05, median=31.2, total=3.02, full=3.05):
    return json.dumps({"slice": {"Coverage_MAD": mad, "Median_depth": median, "Full_length_CN_raw": full, "Total_CN_raw": total, "SMN1_read_support": 60, "SMN2_read_support": 31,
                                 "SMN1_fraction": [0.66], "g27134TG_REF_count": 40, "g27134TG_ALT_count": 0, "Info": "PASS", "Confidence": "high"}})


class Stand:
    """Stands in for the slicer and for the tool, and records what each was given."""

    def __init__(self):
        self.tsv, self.json = _tsv(), _json()
        self.status, self.rc, self.tail = CallerStatus.RAN, 0, ""
        self.slice_error: Exception | None = None
        self.regions: list = []
        self.slice_kw: dict = {}
        self.argv: list = []
        self.write = True

    def extract(self, source, regions, out_bam, **kw):
        if self.slice_error:
            raise self.slice_error
        self.regions, self.slice_kw = list(regions), kw
        Path(out_bam).write_bytes(b"BAM")
        return {"reads": 1}

    def run(self, tool, argv, *, timeout=3600.0, java=False, cwd=None):
        self.argv = list(argv)
        out = Path(argv[argv.index("--outDir") + 1])
        if self.write and self.status is CallerStatus.RAN:
            out.mkdir(parents=True, exist_ok=True)
            if self.tsv is not None:
                (out / "smn.tsv").write_text(self.tsv)
            if self.json is not None:
                (out / "smn.json").write_text(self.json)
        return CallerRun(tool.name, tool.tag, self.status, returncode=self.rc, stderr_tail=self.tail)


@pytest.fixture
def world(tmp_path, monkeypatch):
    tools = tmp_path / "tools"
    root = tools / f"smn_copy_number_caller-{TAG}"
    (root / "data").mkdir(parents=True)
    (root / "LICENSE.txt").write_text("Apache License\nVersion 2.0, January 2004\n")
    (root / "data" / "SMN_region_38.bed").write_text(BED)
    (root / "smn_caller.py").write_text("# stand-in\n")
    write_marker(root, S.TOOL_KEY, TAG)
    stand = Stand()
    monkeypatch.setattr(S, "extract_slice", stand.extract)
    monkeypatch.setattr(S, "run_tool", stand.run)
    return type("W", (), {"tools": tools, "root": root, "stand": stand, "work": tmp_path / "work", "tmp": tmp_path})()


def _call(w, **kw):
    return S.call_smn("person.bam", w.work, tools_root=w.tools, **kw)


# ── the registry and the regions ──────────────────────────────────────────────────────────────────────────────────────────────

def test_the_tool_is_registered_at_a_permissive_pinned_tag_and_master_is_not_what_runs():
    d = DEPENDENCIES[S.TOOL_KEY]
    assert d.pinned_version == TAG and d.licence_at_pin == "Apache-2.0" and d.bucket_at_pin is LicenceBucket.PERMISSIVE
    assert d.upgrade_is_hazardous and "PolyForm Strict" in d.licence_at_default_branch


def test_the_regions_are_the_tools_own_widened_by_one_read_length(world):
    assert S.smn_regions(world.root) == [("chr5", 70049322, 70071955), ("chr5", 70072655, 70078955), ("chr1", 800, 3200), ("chr22", 0, 700)]


def test_the_slice_is_copied_in_the_tools_chr_naming_with_the_reference_for_a_cram(world):
    _call(world, reference="ref.fa", slice_workers=3)
    assert world.stand.regions == S.smn_regions(world.root)
    assert world.stand.slice_kw == {"naming": "ucsc", "reference": "ref.fa", "workers": 3}


# ── a clean run ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_clean_run_returns_the_copy_numbers_in_the_engines_shape(world):
    r = _call(world)
    assert r.status == "called" and r.usable and r.reason == ""
    assert r.engine_reading() == {"SMN1": {"copies": 2, "smn2_copies": 1, "caller": "SMNCopyNumberCaller v1.1.2", "file_format": "smncopynumbercaller.tsv", "no_call": False}}
    assert (r.call.smn2_delta78_cn, r.call.is_sma, r.call.is_carrier) == (0, False, False)


def test_the_samples_name_never_reaches_the_call_or_the_provenance(world):
    r = _call(world)
    assert r.call.sample == "" and "slice" not in json.dumps(r.engine_reading())
    assert r.provenance["tool"] == "SMNCopyNumberCaller" and r.provenance["tag"] == TAG and r.provenance["status"] == "ran"
    assert str(world.tmp) not in json.dumps(r.provenance) and str(world.tmp) not in json.dumps(r.qc)


def test_the_quality_figures_are_carried_as_numbers(world):
    q = _call(world).qc
    assert (q["median_depth"], q["coverage_mad"], q["total_cn_raw"], q["full_length_cn_raw"]) == (31.2, 0.05, 3.02, 3.05)
    assert q["smn1_read_support"] == 60 and q["smn2_read_support"] == 31 and q["g27134_cn"] == 0 and not q["uneven_coverage"]


def test_a_carrier_and_a_case_are_read_as_such(world):
    world.stand.tsv = _tsv(smn1="1", carrier="True")
    r = _call(world)
    assert r.engine_reading()["SMN1"]["copies"] == 1 and r.call.is_carrier is True and r.status == "called"
    world.stand.tsv = _tsv(smn1="0", sma="True", smn2="2")
    r = _call(world)
    assert r.engine_reading()["SMN1"]["copies"] == 0 and r.call.is_sma is True, "zero copies is a call, not a no-call"


def test_the_silent_carrier_marker_is_carried_in_the_quality_figures(world):
    world.stand.tsv = _tsv(smn1="2", g="1")
    assert _call(world).qc["g27134_cn"] == 1


def test_the_tool_is_run_with_the_pinned_script_the_assembly_and_a_manifest_naming_only_the_slice(world):
    _call(world, threads=3)
    argv = world.stand.argv
    assert argv[0] == sys.executable and argv[1] == str(world.root / "smn_caller.py")
    assert argv[2:4] == ["--manifest", argv[3]] and argv[4:10] == ["--genome", "38", "--prefix", "smn", "--outDir", argv[9]] and argv[10:] == ["--threads", "3"]


def test_nothing_is_left_behind_in_the_work_folder(world):
    _call(world)
    assert not list(world.work.glob("smn-*"))


# ── a tool that declines, or fails its own check ────────────────────────────────────────────────────────────────────────────────────

def test_a_no_call_is_carried_as_a_no_call_and_never_as_zero_copies(world):
    world.stand.tsv = _tsv(smn1="None")
    r = _call(world)
    assert r.status == "no_call" and not r.usable and "no confident SMN1 call" in r.reason
    assert r.engine_reading()["SMN1"]["copies"] is None and r.engine_reading()["SMN1"]["no_call"] is True


def test_a_slice_with_no_reads_in_the_smn_windows_is_a_no_call_with_no_nan_in_the_record(world):
    """The real tool, run through this adapter on a public slice that holds no SMN reads, made no SMN1 call and wrote NaN for its depths and a row of zero read counts. NaN is not a number a record
    can carry (it is not valid JSON), and the absence of reads is not zero copies."""
    world.stand.tsv = _tsv(smn1="None", smn2="None", d78="None", total="nan", full="nan", g="None")
    world.stand.json = _json(mad=float("nan"), median=float("nan"), total=float("nan"), full=float("nan"))
    r = _call(world)
    assert r.status == "no_call" and r.engine_reading()["SMN1"]["copies"] is None and r.engine_reading()["SMN1"]["no_call"] is True
    assert (r.qc["median_depth"], r.qc["coverage_mad"], r.qc["total_cn_raw"], r.qc["full_length_cn_raw"]) == (None, None, None, None)
    assert not r.qc["uneven_coverage"] and "NaN" not in json.dumps(r.qc)
    json.loads(json.dumps(r.qc), parse_constant=lambda c: pytest.fail(f"{c} is not valid JSON"))


def test_uneven_coverage_is_a_no_call_because_the_tool_itself_says_its_numbers_may_be_unreliable(world):
    world.stand.json = _json(mad=0.2)
    r = _call(world)
    assert r.status == "no_call" and not r.usable and "coverage check failed" in r.reason and "0.2" in r.reason
    assert r.engine_reading()["SMN1"]["copies"] is None and r.engine_reading()["SMN1"]["no_call"] is True
    assert r.qc["uneven_coverage"] and r.qc["coverage_mad"] == 0.2 and r.qc["total_cn_raw"] == 3.02, "the figures stay for the record"


def test_the_threshold_is_the_tools_own_and_a_value_at_it_is_not_flagged(world):
    assert S.MAD_THRESHOLD == 0.11
    world.stand.json = _json(mad=0.11)
    assert _call(world).status == "called"


# ── a tool that did not run ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_tool_that_is_not_installed_is_not_assessed_and_nothing_is_passed_on(tmp_path):
    r = S.call_smn("person.bam", tmp_path / "work", tools_root=tmp_path / "empty")
    assert r.status == "not_assessed" and not r.usable and "not installed at the pinned location" in r.reason
    assert r.engine_reading() is None and r.call is None


def test_a_tool_that_fails_is_not_assessed_with_its_error(world):
    world.stand.status, world.stand.rc, world.stand.tail = CallerStatus.FAILED, 1, "Traceback: statsmodels is missing"
    r = _call(world)
    assert r.status == "not_assessed" and "failed: Traceback: statsmodels is missing" in r.reason and r.engine_reading() is None


def test_a_slice_that_cannot_be_read_is_not_assessed(world):
    world.stand.slice_error = OSError("network")
    r = _call(world)
    assert r.status == "not_assessed" and r.reason == "could not read the SMN regions: OSError" and r.engine_reading() is None


@pytest.mark.parametrize("break_it", ["no_tsv", "no_json", "bad_json", "two_samples", "bad_tsv", "empty_tsv"])
def test_output_that_is_not_one_samples_result_is_not_assessed(world, break_it):
    if break_it == "no_tsv":
        world.stand.tsv = None
    elif break_it == "no_json":
        world.stand.json = None
    elif break_it == "bad_json":
        world.stand.json = "{not json"
    elif break_it == "two_samples":
        world.stand.json = json.dumps({"a": json.loads(_json())["slice"], "b": json.loads(_json())["slice"]})
    elif break_it == "bad_tsv":
        world.stand.tsv = "this is not a table\n"
    else:
        world.stand.tsv = HEADER
    r = _call(world)
    assert r.status == "not_assessed" and "unreadable SMNCopyNumberCaller output" in r.reason and r.engine_reading() is None


def test_a_synced_folder_is_refused_before_anything_is_written(world):
    target = Path.home() / "Desktop" / "smn-must-not-exist"
    with pytest.raises(SliceError, match="syncs to the cloud"):
        S.call_smn("person.bam", target, tools_root=world.tools)
    assert not target.exists()


# ── the DRAGEN reading is unchanged ─────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_dragen_reading_still_names_dragen_as_the_caller(tmp_path):
    f = tmp_path / "x.smn.tsv"
    f.write_text("#Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\tSMN2delta7-8_CN\tTotal_CN_raw\tFull_length_CN_raw\tSMN1_CN_raw\nS1\tFalse\tFalse\t2\t2\t0\t4.0\t4.0\t2\n")
    r = S.read_smn(str(f), "S1").engine_reading()["SMN1"]
    assert r["caller"] == "DRAGEN SMN caller" and r["file_format"] == "smn.tsv" and r["copies"] == 2


def test_the_tools_table_is_also_a_table_the_dragen_reader_reads_with_its_extra_column(tmp_path):
    f = tmp_path / "t.tsv"
    f.write_text(_tsv(smn1="3", smn2="0"))
    call = S.read_smn(str(f), "slice")
    assert (call.smn1_cn, call.smn2_cn, call.caller) == (3, 0, "DRAGEN SMN caller"), "the reader alone does not know which tool wrote it; parse_tool_output says so"
