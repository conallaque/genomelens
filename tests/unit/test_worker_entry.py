# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The runner starts each analysis through the worker entry point, never a script path (C10, 2026-11-23).

A bundled desktop app's executable is the app itself, with no separate Python and no `analyze.py` to point at, so the run
store's runner starts `serve/worker.py`: by module where there is a Python, by the program's own `worker` command where
the executable is the app (`sys.frozen`). What is pinned: the command in both forms, and that no form names a script;
`genomelens.py worker` hands its arguments to the worker, which runs `analyze.main` on them and lets its exit code end the
process; and, end to end, the committed synthetic genome (not a person) run by the real runner through the worker.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import pytest

import genomelens
from serve import runs, worker

GENOME = Path(__file__).resolve().parents[2] / "data" / "test_genome.txt"


def test_the_runner_starts_the_worker_by_module_or_through_the_apps_own_entry_point(monkeypatch):
    assert runs.worker_command(["g.txt", "--no-ai"]) == [sys.executable, "-m", "serve.worker", "g.txt", "--no-ai"]
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert runs.worker_command(["g.txt"]) == [sys.executable, "worker", "g.txt"]
    monkeypatch.delattr(sys, "frozen")
    assert not [part for part in runs.run_command(["g.txt"]) if part.endswith(".py")]


def test_the_worker_command_runs_one_analysis_on_its_arguments_and_keeps_its_exit_code(monkeypatch):
    import analyze
    seen = []
    monkeypatch.setattr(analyze, "main", lambda argv=None: seen.append(argv))
    assert genomelens.main(["worker", "g.txt", "--no-ai"]) == 0 and seen == [["g.txt", "--no-ai"]]

    def stops(argv=None):
        raise SystemExit(2)
    monkeypatch.setattr(analyze, "main", stops)
    with pytest.raises(SystemExit) as stop:
        worker.main(["g.txt"])
    assert stop.value.code == 2


def test_the_real_runner_runs_the_synthetic_genome_through_the_worker(tmp_path):
    store = runs.RunStore(tmp_path / "runs")
    runner = runs.Runner(store)
    try:
        run_id = store.create()["id"]
        store.add_path(run_id, str(GENOME))
        with store.lock:
            run, argv, errors, _ = store.prepare(run_id, {}, {})
            assert errors == []
            run.update(state="queued", argv=argv)
            store.save(run)
        runner.submit(run_id)
        deadline = time.time() + 600
        while store.read(run_id)["state"] not in ("succeeded", "failed", "canceled", "interrupted") and time.time() < deadline:
            time.sleep(0.5)
        run = store.read(run_id)
        log = store.log_tail(run_id)
        assert run["state"] == "succeeded", log[-2000:]
        assert "-m serve.worker" in log.splitlines()[0] and "analyze.py" not in log.splitlines()[0]
        assert run["progress"]["stage"] == run["progress"]["of"] == 29
        assert (store.folder(run_id) / "output" / "report.html").is_file()
    finally:
        runner.stop()
