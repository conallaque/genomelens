# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E31 (the batch integrator's request, 2026-11-26): the golden check can seed and compare a record for each report mode.

`tools/dev/golden.py` knew one report, the comprehensive one, so the two shorter reports a partner may be given (`summary`, `professional`) had no record that fails when they drift: the batch-3 render found the
summary's tables printing gene symbols split, and nothing guarded it. The tool now takes `--report-mode` on `check` and `record`: the comprehensive record keeps its names (`RECORD`, `BARE_RECORD`) and
its command, the others carry the mode in theirs (`validation/golden/synthetic_no_ai_summary.sha256`, `..._summary_bare.sha256`), the run adds `--report-mode`, and a `check` with no record yet says how to seed
it instead of failing after a run. The program itself is never run here; the opt-in checks at the end run it for a mode whose record exists (`GENOMELENS_GOLDEN=1`, as the other golden tests). Synthetic inputs only.
"""
from __future__ import annotations

import os
import types
from pathlib import Path

import pytest

from tools.dev import golden


@pytest.fixture
def checkout(tmp_path, monkeypatch):
    """A checkout with reference data (a folder under `reference/`), all records redirected into it."""
    ref = tmp_path / "reference"
    (ref / "clinvar").mkdir(parents=True)
    for name, value in (("REFERENCE", ref), ("ROOT", tmp_path), ("RECORD", tmp_path / "full.sha256"), ("BARE_RECORD", tmp_path / "bare.sha256")):
        monkeypatch.setattr(golden, name, value)
    return tmp_path


def test_the_record_of_each_mode_has_its_own_name_and_the_comprehensive_record_keeps_its_own():
    assert golden.MODES == ("comprehensive", "professional", "summary")
    assert golden.record_path() == golden.RECORD and golden.record_path("comprehensive", bare=True) == golden.BARE_RECORD
    names = {(m, b): golden.record_path(m, bare=b).name for m in ("professional", "summary") for b in (False, True)}
    assert names == {("professional", False): "synthetic_no_ai_professional.sha256", ("professional", True): "synthetic_no_ai_professional_bare.sha256",
                     ("summary", False): "synthetic_no_ai_summary.sha256", ("summary", True): "synthetic_no_ai_summary_bare.sha256"}


@pytest.mark.parametrize("mode", golden.MODES)
def test_the_run_asks_for_the_mode_and_the_comprehensive_command_is_unchanged(mode, tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(golden.subprocess, "run", lambda cmd, **kw: seen.append(cmd) or types.SimpleNamespace(returncode=0))
    golden.run(tmp_path / "run") if mode == "comprehensive" else golden.run(tmp_path / "run", mode)
    (cmd,) = seen
    assert cmd[1:4] == ["analyze.py", golden.GENOME, "--no-ai"] and "--output" in cmd
    if mode == "comprehensive":
        assert "--report-mode" not in cmd, "the comprehensive run is the command the existing record was made with"
    else:
        assert cmd[-2:] == ["--report-mode", mode]


def test_a_check_with_no_record_says_how_to_seed_it_and_runs_nothing(checkout, monkeypatch, capsys):
    monkeypatch.setattr(golden, "fresh_run", lambda *a: pytest.fail("the program ran"))
    assert golden.main(["check", "--report-mode", "summary"]) == 2
    out = capsys.readouterr().out
    assert "synthetic_no_ai_summary.sha256" in out and "record --report-mode summary" in out
    assert not (checkout / "validation").exists()


def test_a_mode_is_recorded_and_checked_against_its_own_record_only(checkout, monkeypatch, capsys):
    runs: dict[str, dict[str, str]] = {"professional": {"report.html": "<p>professional</p>", "economics.html": "<p>e</p>"}, "summary": {"report.html": "<p>summary</p>"}}
    called = []

    def fake(mode="comprehensive"):
        called.append(mode)
        return dict(runs[mode])
    monkeypatch.setattr(golden, "fresh_run", fake)
    assert golden.main(["record", "--report-mode", "professional"]) == 0
    record = checkout / "validation" / "golden" / "synthetic_no_ai_professional.sha256"
    text = record.read_text()
    assert text.startswith("# Normalized checksums of the synthetic no-AI run in professional mode (python -m tools.dev.golden record --report-mode professional)")
    assert set(golden.read_record(record)) == {"report.html", "economics.html"}
    assert not (checkout / "full.sha256").exists(), "the comprehensive record is not written by another mode"
    assert golden.main(["check", "--report-mode", "professional"]) == 0 and "identical: 2 files" in capsys.readouterr().out
    runs["professional"]["report.html"] = "<p>professional, changed</p>"
    assert golden.main(["check", "--report-mode", "professional"]) == 1 and "CHANGED: report.html" in capsys.readouterr().out
    assert golden.main(["check", "--report-mode", "summary"]) == 2, "summary has no record, whatever the professional one holds"
    assert called == ["professional", "professional", "professional"]


def test_the_comprehensive_mode_still_calls_the_run_the_old_way(checkout, monkeypatch):
    monkeypatch.setattr(golden, "fresh_run", lambda: {"report.html": "<p>c</p>"})        # the old, argument-free shape: the existing tests replace it this way
    assert golden.main(["record"]) == 0 and golden.read_record(checkout / "full.sha256") == {"report.html": golden.checksums({"report.html": "<p>c</p>"})["report.html"]}


@pytest.mark.skipif(os.environ.get("GENOMELENS_GOLDEN") != "1", reason="set GENOMELENS_GOLDEN=1 to run")
@pytest.mark.parametrize("mode", ["professional", "summary"])
def test_the_synthetic_run_of_each_other_mode_matches_its_record(mode):
    bare = not golden.reference_data_present()
    if not golden.record_path(mode, bare=bare).exists():
        pytest.skip(f"no {'bare ' if bare else ''}record for {mode} mode yet: python -m tools.dev.golden record --report-mode {mode}{' --bare' if bare else ''}")
    assert golden.main(["check", "--report-mode", mode] + (["--bare"] if bare else [])) == 0, f"the {mode} report changed; rerun the previous commit with `--keep` and diff"


def test_the_docstring_names_the_new_option():
    assert "--report-mode summary" in (golden.__doc__ or "") and Path(golden.__file__).name == "golden.py"
