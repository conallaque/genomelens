# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`genomelens batch` (milestone C8, 2026-11-23): `serve/batch.py`.

What is pinned here: a manifest and the options are checked whole before anything is made; each genome is one run of the
runs folder, run one at a time with its batch and label; `partner_batch.json` holds, per manifest line, the run's partner
record only when it passes the contract (else why not), never a genome's file name or path, and is written through the
emission boundary under the runs root; an interrupted batch keeps what finished; a batch is refused while a server holds
the runs folder; the result file stays out of git. The analysis is a stand-in process that writes a record (no genome is
read), except in the last test, which runs the committed synthetic genome (not a person) end to end.
"""
from __future__ import annotations

import contextlib
import io
import itertools
import json
import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

from core import artifact_emission as ae
from econ.partner import partner_export as px
from serve import batch, runs

ROOT = Path(__file__).resolve().parents[2]
GENOME = ROOT / "data" / "test_genome.txt"


@pytest.fixture(autouse=True)
def _boundary_state():
    """A batch establishes its classification in this process; put the boundary back as it was."""
    saved = (ae.establishment(), list(ae._LEDGER), list(ae._DENIALS))
    ae.reset()
    yield
    ae.reset()
    ae._ESTABLISHED = saved[0]
    ae._LEDGER.extend(saved[1])
    ae._DENIALS.extend(saved[2])


@pytest.fixture(scope="module")
def valid_record() -> dict:
    """A record the engine writes, from the committed synthetic cohort (no person)."""
    from econ.audit import cohort_pilot as cp
    from tools.synthetic_cohort import build_cohort
    spec, data = build_cohort()[0]
    with contextlib.redirect_stdout(io.StringIO()):
        return px.validate(px.genome_export(cp.analyze_genome(spec, data)))


FAKE = textwrap.dedent('''
    import json, pathlib, sys, time
    genome = pathlib.Path(sys.argv[1]).read_text().strip()
    out = pathlib.Path(next(a for a in sys.argv if a.startswith("--output=")).split("=", 1)[1]).parent
    print("Stage 1 of 2: reading", flush=True)
    if genome == "fail":
        sys.exit(1)
    if genome == "slow":
        time.sleep(120)
    if genome == "ok":
        record = json.loads(pathlib.Path(RECORD_PATH).read_text())
    else:
        record = {"schema_version": "genomelens_partner_v1.1"}
    (out / "partner_export.json").write_text(json.dumps(record))
    print("Stage 2 of 2: writing", flush=True)
''')


@pytest.fixture
def fake_analysis(tmp_path, monkeypatch, valid_record):
    """Runs a stand-in for analyze.py: by the genome file's text, it writes a valid record ("ok"), an invalid one ("bad"),
    exits 1 ("fail") or sleeps ("slow")."""
    record = tmp_path / "record.json"
    record.write_text(json.dumps(valid_record))
    script = tmp_path / "fake_analyze.py"
    script.write_text(FAKE.replace("RECORD_PATH", repr(str(record))))
    monkeypatch.setattr(runs, "run_command", lambda argv: [sys.executable, str(script), *argv])
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for kind in ("ok", "bad", "fail", "slow"):
        (genomes / f"{kind}.txt").write_text(kind)
    return genomes


def _manifest(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "manifest.tsv"
    path.write_text(textwrap.dedent(text).lstrip())
    return path


def _result(runs_dir: Path) -> dict:
    found = list((runs_dir / "batches").glob("batch-*/partner_batch.json"))
    assert len(found) == 1, found
    return json.loads(found[0].read_text())


# ── checked whole before anything is made ────────────────────────────────────

def test_every_manifest_problem_is_listed_and_nothing_is_made(tmp_path, fake_analysis, capsys):
    (tmp_path / "empty.txt").write_text("")
    (tmp_path / "reads.bam").write_text("x")
    (tmp_path / "labs.pdf").write_text("x")
    manifest = _manifest(tmp_path, f"""
        # a comment, then a blank line

        A\t{fake_analysis / 'ok.txt'}
        A\t{fake_analysis / 'bad.txt'}
        {tmp_path / 'missing.txt'}
        {tmp_path}
        empty.txt
        reads.bam
        labs.pdf
        x\ty\tz
        \t{fake_analysis / 'ok.txt'}
    """)
    entries, problems = batch.read_manifest(manifest)
    assert [e.line for e in entries] == [3]
    assert [p.split(":")[0] for p in problems] == [f"line {n}" for n in range(4, 12)]
    assert "already on line 3" in problems[0] and "no such file" in problems[1] and "a folder" in problems[2]
    assert "empty" in problems[3] and "no index" in problems[4] and "not a genome this command runs" in problems[5]
    runs_dir = tmp_path / "runs"
    assert batch.main([str(manifest), "--runs-dir", str(runs_dir)]) == 2
    assert "nothing was made" in capsys.readouterr().err and not runs_dir.exists()


def test_options_are_checked_by_the_pipelines_parser_before_any_run(tmp_path, fake_analysis):
    manifest = _manifest(tmp_path, f"{fake_analysis / 'ok.txt'}\n")
    for options, says in (({"age": "old"}, "age"), ({"no_such_option": 1}, "Unknown options"), ([1], "JSON object")):
        path = tmp_path / "options.json"
        path.write_text(json.dumps(options))
        _, problems = batch.read_options(path)
        assert len(problems) == 1 and says in problems[0], (options, problems)
        assert batch.main([str(manifest), "--options", str(path), "--runs-dir", str(tmp_path / "runs")]) == 2
    assert not (tmp_path / "runs").exists()
    assert batch.read_options(None) == ({}, [])


# ── a batch ──────────────────────────────────────────────────────────────────

def test_a_batch_keeps_each_record_that_passes_the_contract_and_says_why_the_others_have_none(tmp_path, fake_analysis,
                                                                                                 valid_record):
    runs_dir = tmp_path / "runs"
    manifest = _manifest(tmp_path, f"""
        S-1\t{fake_analysis / 'ok.txt'}
        {fake_analysis / 'fail.txt'}
        S-3\tgenomes/bad.txt
    """)
    assert batch.main([str(manifest), "--runs-dir", str(runs_dir)]) == 1
    result = _result(runs_dir)
    assert result["batch_version"] == batch.BATCH_VERSION and result["schema_version"] == px.SCHEMA_VERSION
    assert result["state"] == "finished" and result["finished"]
    assert result["counts"] == {"entries": 3, "records": 1, "without_record": 2, "not_run": 0}
    ok, failed, bad = result["entries"]
    assert (ok["line"], ok["label"], ok["state"], ok["exit_code"]) == (1, "S-1", "succeeded", 0)
    assert ok["record"] == json.loads(json.dumps(valid_record)) and "error" not in ok
    assert (failed["label"], failed["state"], failed["exit_code"]) == (None, "failed", 1) and "record" not in failed
    assert failed["error"] == "the run did not finish (failed, exit code 1)"
    assert bad["state"] == "succeeded" and "does not pass the contract" in bad["error"] and "record" not in bad
    # each line is a run of the runs folder, with its batch and label, run one at a time
    store = runs.RunStore(runs_dir)
    made = {r["id"]: r for r in store.all()}
    assert set(made) == {e["run_id"] for e in result["entries"]}
    assert {made[ok["run_id"]]["batch"]} == {r["batch"] for r in made.values()} == {result["batch_id"]}
    assert made[ok["run_id"]]["label"] == "S-1" and "label" not in made[failed["run_id"]]
    spans = sorted((r["started"], r["finished"]) for r in made.values())
    assert all(a[1] <= b[0] for a, b in itertools.pairwise(spans))
    # no genome's file name or path, and the runs folder's lock is given back
    text = json.dumps(result)
    assert not any(s in text for s in ("ok.txt", "fail.txt", "bad.txt", str(fake_analysis)))
    assert not (store.web / ".server.lock").exists()


def test_the_result_is_written_through_the_boundary_under_the_runs_root(tmp_path, fake_analysis):
    runs_dir = tmp_path / "runs"
    assert batch.main([str(_manifest(tmp_path, f"{fake_analysis / 'ok.txt'}\n")), "--runs-dir", str(runs_dir)]) == 0
    est = ae.establishment()
    assert est is not None and est.classification is ae.DataClassification.UNKNOWN
    rows = [r for r in ae.emission_records() if r.writer_id == batch.WRITER_ID]
    assert rows and {r.path for r in rows} == {str(next((runs_dir / "batches").glob("*/partner_batch.json")).resolve())}
    assert {(r.trust, r.classification, r.sensitivity) for r in rows} == {
        ("DECLARED_PRIVATE_ROOT", "UNKNOWN", "MAY_CONTAIN_GENOMIC_OR_HEALTH")}
    sites = ae.discover_write_sites(ROOT)
    assert {(s["func"], s["call"]) for s in sites["governed"] if s["file"] == "serve/batch.py"} == {("_write", "emit_text")}
    assert not [s for s in sites["bypasses"] + sites["excluded"] if s["file"] == "serve/batch.py"]
    folder = next((runs_dir / "batches").iterdir())
    assert oct(folder.stat().st_mode & 0o777) == "0o700"


def test_an_interrupted_batch_keeps_what_finished(tmp_path, fake_analysis, monkeypatch):
    runs_dir = tmp_path / "runs"
    manifest = _manifest(tmp_path, f"""
        A\t{fake_analysis / 'ok.txt'}
        B\t{fake_analysis / 'slow.txt'}
        C\t{fake_analysis / 'ok.txt'}
    """)
    real_wait, calls = batch.Batch._wait, []

    def wait(self, run_id):                     # Ctrl-C while the second genome runs
        calls.append(run_id)
        if len(calls) == 2:
            deadline = time.time() + 60
            while self.store.read(run_id)["state"] != "running" and time.time() < deadline:
                time.sleep(0.1)
            raise KeyboardInterrupt
        return real_wait(self, run_id)
    monkeypatch.setattr(batch.Batch, "_wait", wait)
    assert batch.main([str(manifest), "--runs-dir", str(runs_dir)]) == 130
    result = _result(runs_dir)
    assert result["state"] == "interrupted"
    first, second, third = result["entries"]
    assert first["state"] == "succeeded" and "record" in first
    assert second["state"] == "canceled" and second["error"] == "the batch was interrupted while this genome ran"
    assert (third["state"], third["run_id"]) == ("not run", None)
    assert result["counts"] == {"entries": 3, "records": 1, "without_record": 1, "not_run": 1}
    assert subprocess.run(["pgrep", "-f", str(fake_analysis / "slow.txt")], capture_output=True).returncode == 1


def test_a_batch_is_refused_while_a_server_holds_the_runs_folder(tmp_path, fake_analysis, capsys):
    runs_dir = tmp_path / "runs"
    store = runs.RunStore(runs_dir)
    (store.web / ".server.lock").write_text(f"{os.getppid()}\n")          # a live process that is not this one
    assert batch.main([str(_manifest(tmp_path, f"{fake_analysis / 'ok.txt'}\n")), "--runs-dir", str(runs_dir)]) == 2
    assert "another GenomeLens server or batch" in capsys.readouterr().err
    assert not (runs_dir / "batches").exists() and store.all() == []


def test_the_result_file_stays_out_of_git():
    from tools.dev import privacy_guard
    paths = [batch.RESULT_NAME, f"out/{batch.RESULT_NAME}", f"private_runs/batches/b/{batch.RESULT_NAME}"]
    assert {p for p, _ in privacy_guard.check(paths)} == set(paths)
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(paths), capture_output=True,
                          text=True)
    assert set(done.stdout.split()) == set(paths)


def test_a_batch_of_the_synthetic_genome_end_to_end(tmp_path):
    """The committed synthetic genome (not a person), through the real analysis, --no-ai."""
    runs_dir = tmp_path / "runs"
    manifest = _manifest(tmp_path, f"SYN-1\t{GENOME}\n")
    assert batch.main([str(manifest), "--runs-dir", str(runs_dir)]) == 0
    result = _result(runs_dir)
    (entry,) = result["entries"]
    assert (entry["label"], entry["state"], entry["exit_code"]) == ("SYN-1", "succeeded", 0)
    assert px.validate(entry["record"])["schema_version"] == px.SCHEMA_VERSION
    assert entry["record"]["price_basis"] == px.price_basis()
    run = runs.RunStore(runs_dir).read(entry["run_id"])
    assert run["progress"]["stage"] == run["progress"]["of"] == 29 and "--no-ai" in run["argv"]
    assert GENOME.name not in json.dumps(result) and str(GENOME.parent) not in json.dumps(result)
