# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Running again from the local page (`RunStore.again` in `serve/runs.py`, `POST /api/runs/<id>/again` in `tools/run/web.py`), tested on SYNTHETIC runs (made up here; no genome, nothing real).

What is pinned: a finished run becomes a new draft with its files and its options, nothing copied (an uploaded file is used where it is, in the earlier run's own folder, and a path keeps its path); a
file that is gone is left out and named; the new run compares with the run it repeats when that run has results; a report mode can be changed on the way and only a real one; the earlier run is
never changed; a run that has not finished cannot be repeated; the new draft starts like any other (its arguments are built and parsed by the pipeline's own parser); and the route needs the page's key.
"""
from __future__ import annotations

import json
import threading

import pytest
from test_local_web import as_json, call

from serve.runs import InputError, RunStore
from tools.run import web


@pytest.fixture
def store(tmp_path):
    return RunStore(tmp_path / "runs")


def finished_run(store, tmp_path, *, state="succeeded", results=True, options=None):
    """A finished run with an uploaded genome, a file given by its path, its index beside it and an earlier run it compared with."""
    run = store.create()
    folder = store.folder(run["id"])
    (folder / "inputs" / "genome.txt").write_text("rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAA\n")
    labs = tmp_path / "labs" / "labs.json"
    labs.parent.mkdir(exist_ok=True)
    labs.write_text("{}")
    if results:
        (folder / "output" / "tier1_results.json").write_text("{}")
    run.update(state=state, finished="2026-11-27T10:00:00", options=options if options is not None else {"age": "45", "sex": "male", "report_mode": "comprehensive", "pdf": True},
               inputs={"genome.txt": {"source": "upload", "role": "dna_file", "size": 99, "added": "t"},
                       "labs.json": {"source": "path", "role": "bloodwork", "path": str(labs), "size": 2, "notes": [], "added": "t"},
                       "earlier run web-20260101-000000-abcdef": {"source": "earlier run", "role": "compare", "path": "/somewhere/tier1_results.json"}},
               compare_run="web-20260101-000000-abcdef")
    store.save(run)
    return run["id"], labs


def test_a_finished_run_becomes_a_new_draft_with_its_files_and_its_options(store, tmp_path):
    old_id, labs = finished_run(store, tmp_path)
    new = store.again(old_id)
    assert new["id"] != old_id and new["state"] == "draft" and new["again_of"] == old_id and new["skipped"] == []
    assert new["options"] == {"age": "45", "sex": "male", "report_mode": "comprehensive", "pdf": True}
    assert set(new["inputs"]) == {"genome.txt", "labs.json"}                                       # the old run's own comparison input is not carried over
    genome = new["inputs"]["genome.txt"]
    assert (genome["source"], genome["role"], genome["from_run"]) == ("path", "dna_file", old_id)
    assert genome["path"] == str(store.folder(old_id) / "inputs" / "genome.txt") and genome["size"] == (store.folder(old_id) / "inputs" / "genome.txt").stat().st_size
    assert new["inputs"]["labs.json"]["path"] == str(labs) and new["inputs"]["labs.json"]["role"] == "bloodwork" and "from_run" not in new["inputs"]["labs.json"]
    assert new["compare_run"] == old_id                                                            # it compares with the run it repeats
    assert store.read(new["id"])["inputs"] == new["inputs"] and store.read(new["id"])["compare_run"] == old_id      # and that is what was saved


def test_nothing_is_copied_into_the_new_run(store, tmp_path):
    old_id, _ = finished_run(store, tmp_path)
    new = store.again(old_id)
    assert list((store.folder(new["id"]) / "inputs").iterdir()) == [] and list((store.folder(new["id"]) / "output").iterdir()) == []


def test_the_earlier_run_is_never_changed(store, tmp_path):
    old_id, _ = finished_run(store, tmp_path)
    before = (store.folder(old_id) / "run.json").read_bytes()
    new = store.again(old_id, "summary")
    new["options"]["age"] = "99"
    store.save({k: v for k, v in new.items() if k != "skipped"})
    assert (store.folder(old_id) / "run.json").read_bytes() == before
    assert store.read(old_id)["options"]["age"] == "45" and "report_mode" in store.read(old_id)["options"]


def test_a_file_that_is_no_longer_there_is_left_out_and_named(store, tmp_path):
    old_id, labs = finished_run(store, tmp_path)
    labs.unlink()
    (store.folder(old_id) / "inputs" / "genome.txt").unlink()
    new = store.again(old_id)
    assert new["inputs"] == {} and sorted(new["skipped"]) == ["genome.txt", "labs.json"]


@pytest.mark.parametrize("mode", ["summary", "professional", "comprehensive"])
def test_the_report_mode_can_be_changed_on_the_way(store, tmp_path, mode):
    old_id, _ = finished_run(store, tmp_path)
    assert store.again(old_id, mode)["options"]["report_mode"] == mode


def test_a_report_mode_that_is_not_one_is_refused_and_no_run_is_made(store, tmp_path):
    old_id, _ = finished_run(store, tmp_path)
    before = sorted(p.name for p in store.web.glob("web-*"))
    for bad in ("tiny", "Summary", "--report-mode", ""):
        with pytest.raises(InputError, match="Choose a report mode"):
            store.again(old_id, bad)
    assert sorted(p.name for p in store.web.glob("web-*")) == before


def test_without_a_change_the_report_mode_is_the_earlier_runs_own(store, tmp_path):
    old_id, _ = finished_run(store, tmp_path, options={"age": "45"})
    assert "report_mode" not in store.again(old_id)["options"]


def test_the_new_run_compares_with_the_old_one_only_when_asked_and_when_it_has_results(store, tmp_path):
    with_results, _ = finished_run(store, tmp_path)
    assert store.again(with_results, compare=False)["compare_run"] is None
    without_results, _ = finished_run(store, tmp_path, state="failed", results=False)
    assert store.again(without_results)["compare_run"] is None and store.again(without_results)["state"] == "draft"


@pytest.mark.parametrize("state", ["draft", "queued", "running"])
def test_a_run_that_has_not_finished_cannot_be_run_again(store, tmp_path, state):
    old_id, _ = finished_run(store, tmp_path, state=state)
    with pytest.raises(InputError, match="once that run has finished"):
        store.again(old_id)


@pytest.mark.parametrize("state", ["failed", "canceled", "interrupted"])
def test_a_run_that_stopped_can_be_run_again(store, tmp_path, state):
    old_id, _ = finished_run(store, tmp_path, state=state, results=False)
    assert store.again(old_id)["state"] == "draft"


@pytest.mark.parametrize("bad", ["web-20260101-000000-abcdef", "../../etc", "", "x"])
def test_a_run_that_is_not_here_is_a_key_error_the_route_answers_as_not_found(store, bad):
    with pytest.raises(KeyError):
        store.again(bad)


def test_the_new_draft_starts_like_any_other_through_the_pipelines_own_parser(store, tmp_path):
    old_id, _ = finished_run(store, tmp_path)
    new = store.again(old_id, "summary")
    roles = {name: item["role"] for name, item in new["inputs"].items()}
    prepared, argv, errors, _warnings = store.prepare(new["id"], roles, new["options"], new["compare_run"])
    assert errors == [] and "--report-mode=summary" in argv and "--age=45" in argv and any(t.startswith("--compare=") for t in argv)
    assert prepared["compare_run"] == old_id and store.has_results(old_id)


# ── the route ─────────────────────────────────────────────────────────────────

@pytest.fixture
def server(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_PRIVATE_RUN_DIR", str(tmp_path / "runs"))
    monkeypatch.setattr(web, "local_models", lambda: ([], "no daemon in tests"))
    srv = web.make_server(web.RunStore(web.runs_root()), port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield srv
    srv.runner.stop()
    srv.shutdown()
    srv.server_close()


def test_the_route_makes_a_draft_the_page_can_open(server, tmp_path):
    old_id, _ = finished_run(server.runner.store, tmp_path)
    code, _headers, raw = call(server, "POST", f"/api/runs/{old_id}/again", {"report_mode": "summary"})
    body = as_json(raw)
    assert code == 200 and body["state"] == "draft" and body["again_of"] == old_id and body["options"]["report_mode"] == "summary" and body["compare_run"] == old_id
    code, _headers, raw = call(server, "GET", f"/api/runs/{body['id']}")
    opened = as_json(raw)
    assert code == 200 and set(opened["inputs"]) == {"genome.txt", "labs.json"} and opened["options"]["age"] == "45" and opened["state"] == "draft"


def test_the_route_can_decline_the_comparison(server, tmp_path):
    old_id, _ = finished_run(server.runner.store, tmp_path)
    body = as_json(call(server, "POST", f"/api/runs/{old_id}/again", {"compare": False})[2])
    assert body["compare_run"] is None


def test_the_route_refuses_without_the_pages_key_and_answers_a_bad_request_with_a_message(server, tmp_path):
    store = server.runner.store
    old_id, _ = finished_run(store, tmp_path)
    assert call(server, "POST", f"/api/runs/{old_id}/again", {}, key=False)[0] in (401, 403)
    code, _headers, raw = call(server, "POST", f"/api/runs/{old_id}/again", {"report_mode": "tiny"})
    assert code == 400 and "Choose a report mode" in as_json(raw)["error"]
    running, _ = finished_run(store, tmp_path, state="running")
    code, _headers, raw = call(server, "POST", f"/api/runs/{running}/again", {})
    assert code == 400 and "finished" in as_json(raw)["error"]
    assert call(server, "POST", "/api/runs/web-20260101-000000-abcdef/again", {})[0] == 404


def test_a_run_again_is_listed_with_the_run_it_repeats(server, tmp_path):
    old_id, _ = finished_run(server.runner.store, tmp_path)
    body = as_json(call(server, "POST", f"/api/runs/{old_id}/again", {})[2])
    listing = {r["id"]: r for r in as_json(call(server, "GET", "/api/runs")[2])["runs"]}
    assert listing[body["id"]]["again_of"] == old_id and listing[old_id]["again_of"] is None
    assert listing[body["id"]]["state"] == "draft" and listing[body["id"]]["genome"] == "genome.txt"
    assert "path" not in json.dumps(listing[body["id"]]) and "/runs/" not in json.dumps(listing[body["id"]])     # the listing names no place
