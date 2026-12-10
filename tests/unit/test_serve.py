# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GenomeLens as a local service (milestone C7, 2026-11-22): `serve/`.

What is pinned here: the package is product code at layer 5, so the structure ratchets check it (no import of `tools/` or
`tests/`, no upward import, docstrings, sizes); the local web page shares its run store instead of keeping its own; one
server per runs folder; and the API: the key on every request (never a cookie), this server's address only, nothing sent
from a web page, security headers on every response, a description that matches the routes both ways, files named by
path and never copied, and the committed synthetic genome (not a person) run end to end through /v1. Partner records
(C8, 2026-11-23): only a succeeded run's record that passes the contract is served, an older version as written, and
never with a genome's file name. And the emission
audit (`core/artifact_emission.py`) sees every write the server makes, each listed with its reason (2026-11-23: moving
the store out of `tools/`, which the audit skips, had made them 18 bypasses).
"""
from __future__ import annotations

import http.client
import json
import threading
import time
from pathlib import Path

import pytest

from tools.dev import code_metrics


def test_serve_is_product_code_that_the_structure_ratchets_check():
    assert code_metrics.LAYERS["serve"] == code_metrics.LAYERS["cli"] == 5
    assert "serve" in code_metrics.PRODUCT_DIRS and code_metrics.is_product("serve/runs.py")
    assert "serve/runs.py" in code_metrics.tracked_python() or not code_metrics.tracked_python()
    found = code_metrics.compute()
    for key in ("product_imports_tools_or_tests", "layer_violations", "product_modules_without_docstring",
                "import_cycles"):
        assert not [x for x in found[key] if "serve" in str(x)], key


def test_the_page_uses_the_product_run_store():
    from serve import runs
    from tools.run import web
    assert web.RunStore is runs.RunStore and web.Runner is runs.Runner and web.build_argv is runs.build_argv


def test_the_emission_audit_sees_every_write_the_server_makes_and_states_why_each_is_outside_it():
    # A write added to serve/ later fails here until it goes through the boundary or is listed with its reason.
    from core import artifact_emission as ae
    root = Path(__file__).resolve().parents[2]
    sites = ae.discover_write_sites(root)
    assert [s for s in sites["bypasses"] if s["file"].startswith("serve/")] == []
    listed = sorted((s["file"], s["func"], s["call"]) for s in sites["excluded"] if s["file"].startswith("serve/"))
    assert listed == [("serve/api.py", "_send", "write"), ("serve/api.py", "log_message", "write"),
                      ("serve/runs.py", "_run", "open"), ("serve/runs.py", "_run", "write"),
                      ("serve/runs.py", "_token", "write"), ("serve/runs.py", "acquire", "write"),
                      ("serve/runs.py", "save", "write_text")]


# ── one server per runs folder ───────────────────────────────────────────────

def _dead_pid() -> int:
    import subprocess
    import sys
    proc = subprocess.Popen([sys.executable, "-c", "pass"])
    proc.wait()
    return proc.pid


def test_a_second_server_on_a_runs_folder_is_refused_while_the_first_is_alive(tmp_path, capsys):
    import os

    import pytest

    from serve import runs
    from tools.run import web
    store = runs.RunStore(tmp_path / "runs")
    (store.web / ".server.lock").write_text(f"{os.getppid()}\n")          # a live process that is not this one
    with pytest.raises(runs.ServerBusy, match=f"process {os.getppid()}"):
        store.claim()
    assert web.main(["--runs-dir", str(tmp_path / "runs"), "--no-browser", "--port", "0"]) == 2
    assert "another GenomeLens server" in capsys.readouterr().err


def test_a_lock_left_by_a_server_that_has_gone_is_taken_over_and_released(tmp_path):
    import os

    from serve import runs
    store = runs.RunStore(tmp_path / "runs")
    path = store.web / ".server.lock"
    path.write_text(f"{_dead_pid()}\n")
    lock = store.claim()
    assert lock.held and path.read_text().strip() == str(os.getpid())
    lock.release()
    assert not path.exists()


def test_release_never_removes_another_servers_lock(tmp_path):
    import os

    from serve import runs
    store = runs.RunStore(tmp_path / "runs")
    lock = store.claim()
    (store.web / ".server.lock").write_text(f"{os.getppid()}\n")          # someone else's now
    lock.release()
    assert (store.web / ".server.lock").read_text().strip() == str(os.getppid())


# ── the API, version 1 ───────────────────────────────────────────────────────


ROOT = Path(__file__).resolve().parents[2]
GENOME = ROOT / "data" / "test_genome.txt"


@pytest.fixture
def api_server(tmp_path):
    from serve import api, runs
    srv = api.make_server(runs.RunStore(tmp_path / "runs"), port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield srv
    srv.runner.stop()
    srv.shutdown()
    srv.server_close()


def call(srv, method, path, body=None, *, token=True, host=None, headers=None):
    """(status, headers, body bytes) of one request, with the key in its header unless told otherwise."""
    from serve import api
    port = srv.server_address[1]
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=30)
    h = {"Host": host or f"127.0.0.1:{port}"}
    if token:
        h[api.TOKEN_HEADER] = srv.RequestHandlerClass.store.token
    h.update(headers or {})
    data = json.dumps(body).encode() if body is not None else None
    if data is not None:
        h["Content-Type"] = "application/json"
    conn.request(method, path, body=data, headers=h)
    resp = conn.getresponse()
    out = resp.status, dict(resp.getheaders()), resp.read()
    conn.close()
    return out


def test_every_request_needs_the_key_in_its_header_never_a_cookie(api_server):
    token = api_server.RequestHandlerClass.store.token
    assert call(api_server, "GET", "/v1/runs", token=False)[0] == 401
    assert call(api_server, "GET", "/v1/runs", token=False, headers={"X-GenomeLens-Token": "x" * 43})[0] == 401
    assert call(api_server, "GET", "/v1/runs", token=False, headers={"Cookie": f"genomelens_web={token}"})[0] == 401
    status, headers, body = call(api_server, "GET", "/v1/runs")
    assert status == 200 and json.loads(body) == {"runs": []}
    for _status, headers, _ in (call(api_server, "GET", "/v1/runs", token=False), call(api_server, "GET", "/v1/runs")):
        assert "default-src 'none'" in headers["Content-Security-Policy"] and headers["X-Content-Type-Options"] == "nosniff"
        assert headers["Cache-Control"] == "no-store"


def test_another_address_or_a_request_from_a_web_page_is_refused(api_server):
    port = api_server.server_address[1]
    assert call(api_server, "GET", "/v1/runs", host=f"genomelens.example:{port}")[0] == 403
    assert call(api_server, "GET", "/v1/runs", host="127.0.0.1:1")[0] == 403
    assert call(api_server, "GET", "/v1/runs", headers={"Origin": "https://example.org"})[0] == 403
    for site in ("cross-site", "same-site", "same-origin"):
        assert call(api_server, "GET", "/v1/runs", headers={"Sec-Fetch-Site": site})[0] == 403, site
    assert call(api_server, "GET", "/v1/runs", host=f"localhost:{port}", headers={"Sec-Fetch-Site": "none"})[0] == 200
    assert api_server.server_address[0] == "127.0.0.1"


def test_the_description_and_the_routes_match_both_ways(api_server):
    from serve import api
    doc = api.openapi()
    assert doc["openapi"] == "3.1.0" and doc["components"]["securitySchemes"]["token"] == {
        "type": "apiKey", "in": "header", "name": api.TOKEN_HEADER}
    described = {(m.upper(), p, op["operationId"]) for p, ops in doc["paths"].items() for m, op in ops.items()}
    assert described == {(r.method, r.path, r.operation) for r in api.ROUTES}
    for r in api.ROUTES:
        assert callable(getattr(api.Handler, r.operation)), r.operation
        op = doc["paths"][r.path][r.method.lower()]
        assert {p["name"] for p in op.get("parameters", []) if p["in"] == "path"} == set(__import__("re").findall(r"\{(\w+)\}", r.path))
        assert {p["name"] for p in op.get("parameters", []) if p["in"] == "query"} == {q["name"] for q in r.query}    # C15
        assert op["security"] == [{"token": []}] and {"200", "401", "403", "404"} <= set(op["responses"])
        assert ("requestBody" in op) == (r.body is not None)
    status, _, body = call(api_server, "GET", "/v1/openapi.json")
    assert status == 200 and json.loads(body) == json.loads(json.dumps(doc))


def test_an_unknown_route_or_method_says_so(api_server):
    assert call(api_server, "GET", "/v1/nothing")[0] == 404
    assert call(api_server, "DELETE", "/v1/runs")[0] == 405
    assert call(api_server, "GET", "/v1/runs/../../etc")[0] == 404
    assert call(api_server, "GET", "/v1/runs/web-20260101-000000-abcdef")[0] == 404


def test_files_are_named_by_path_used_where_they_are_and_never_copied(api_server):
    run = json.loads(call(api_server, "POST", "/v1/runs", {})[2])
    status, _, body = call(api_server, "POST", f"/v1/runs/{run['id']}/inputs", {"path": str(GENOME), "role": "dna_file"})
    item = json.loads(body)
    assert status == 200 and item["role"] == "dna_file" and item["source"] == "path" and item["path"] == str(GENOME)
    store = api_server.RequestHandlerClass.store
    assert list((store.folder(run["id"]) / "inputs").iterdir()) == []
    assert call(api_server, "POST", f"/v1/runs/{run['id']}/inputs", {"path": "relative.txt"})[0] == 400
    assert call(api_server, "POST", f"/v1/runs/{run['id']}/inputs", {"path": str(GENOME), "role": "genome"})[0] == 400


def test_a_synthetic_run_end_to_end_through_v1(api_server):
    """The committed synthetic genome (not a person), --no-ai: created, given its file, previewed, started, followed stage
    by stage, and its outputs listed and fetched, all through /v1."""
    run_id = json.loads(call(api_server, "POST", "/v1/runs", {})[2])["id"]
    call(api_server, "POST", f"/v1/runs/{run_id}/inputs", {"path": str(GENOME)})
    preview = json.loads(call(api_server, "POST", f"/v1/runs/{run_id}/preview", {"options": {}})[2])
    assert preview["errors"] == [] and "--no-ai" in preview["argv"]
    started = json.loads(call(api_server, "POST", f"/v1/runs/{run_id}/start", {"options": {}})[2])
    assert started["started"] and started["argv"] == preview["argv"]
    assert call(api_server, "POST", f"/v1/runs/{run_id}/start", {"options": {}})[0] == 400        # only once
    deadline, run = time.time() + 600, {}
    while time.time() < deadline:
        run = json.loads(call(api_server, "GET", f"/v1/runs/{run_id}")[2])
        if run["state"] in ("succeeded", "failed", "canceled", "interrupted"):
            break
        time.sleep(0.5)
    assert run["state"] == "succeeded", run.get("log", "")[-2000:]
    assert run["progress"]["stage"] == run["progress"]["of"] == 29
    names = {o["name"]: o for o in run["outputs"]}
    assert "report.html" in names and names["report.html"]["url"] == f"/v1/runs/{run_id}/outputs/report.html"
    status, headers, page = call(api_server, "GET", names["report.html"]["url"])
    assert status == 200 and b"<html" in page.lower()[:500] and headers["Content-Disposition"].startswith("attachment")
    assert "default-src 'none'" in headers["Content-Security-Policy"]
    assert call(api_server, "GET", f"/v1/runs/{run_id}/outputs/run.json")[0] == 404             # output/ only
    listed = json.loads(call(api_server, "GET", "/v1/runs")[2])["runs"]
    assert [r["id"] for r in listed] == [run_id] and listed[0]["genome"] == GENOME.name
    status, _, body = call(api_server, "GET", f"/v1/analyses/{run_id}")            # its partner record (C8)
    from econ.partner import partner_export as px
    assert status == 200 and px.validate(json.loads(body)["record"])["schema_version"] == px.SCHEMA_VERSION
    assert GENOME.name.encode() not in body


# ── partner records: /v1/analyses (C8, 2026-11-23) ──────────────────────────

@pytest.fixture(scope="module")
def engine_record() -> dict:
    """A record the engine writes, from the committed synthetic cohort (no person)."""
    import contextlib
    import io

    from econ.audit import cohort_pilot as cp
    from econ.partner import partner_export as px
    from tools.synthetic_cohort import build_cohort
    spec, data = build_cohort()[0]
    with contextlib.redirect_stdout(io.StringIO()):
        return px.validate(px.genome_export(cp.analyze_genome(spec, data)))


def _finished_run(store, state: str, record: dict | None, **extra) -> str:
    run = store.create()
    run.update(state=state, finished="2026-11-23T10:00:00", inputs={"person-name.txt": {"path": "/x/person-name.txt"}},
               **({"exit_code": 0 if state == "succeeded" else 1} if state != "draft" else {}), **extra)
    store.save(run)
    if record is not None:
        (store.folder(run["id"]) / "output" / "partner_export.json").write_text(json.dumps(record))
    return run["id"]


def test_analyses_serve_only_records_that_pass_the_contract(api_server, engine_record):
    from econ.partner import partner_export as px
    store = api_server.RequestHandlerClass.store
    old = {k: v for k, v in engine_record.items() if k != "price_basis"} | {"schema_version": px.PREVIOUS_VERSION}
    broken = {k: v for k, v in engine_record.items() if k != "price_basis"}           # 1.1 requires price_basis
    good = _finished_run(store, "succeeded", engine_record, batch="batch-20261123-100000-abcdef", label="S-1")
    earlier = _finished_run(store, "succeeded", old)
    invalid = _finished_run(store, "succeeded", broken)
    stopped = _finished_run(store, "failed", engine_record)
    none = _finished_run(store, "succeeded", None)
    draft = _finished_run(store, "draft", engine_record)
    status, _, body = call(api_server, "GET", "/v1/analyses")
    listed = json.loads(body)
    assert status == 200 and (listed["contract"], listed["schema_version"]) == (px.CONTRACT_NAME, px.SCHEMA_VERSION)
    assert set(listed["schemas"]) == set(px.SUPPORTED_VERSIONS)
    served = {a["run_id"]: a for a in listed["analyses"]}
    assert set(served) == {good, earlier}
    assert served[good] == {"run_id": good, "finished": "2026-11-23T10:00:00", "batch": "batch-20261123-100000-abcdef",
                            "label": "S-1", "schema": f"/v1/analyses/schemas/{px.SCHEMA_VERSION}",
                            "record": json.loads(json.dumps(engine_record))}
    assert served[earlier]["schema"] == f"/v1/analyses/schemas/{px.PREVIOUS_VERSION}"     # served as written, not upgraded
    assert "price_basis" not in served[earlier]["record"]
    why = {n["run_id"]: n["reason"] for n in listed["not_available"]}
    assert set(why) == {invalid, stopped, none} and draft not in why
    assert why[invalid].startswith("the run's partner record does not pass the contract")
    assert why[stopped] == "the run did not finish (failed, exit code 1)"
    assert why[none] == "the run wrote no partner record"
    assert b"person-name" not in body
    one = call(api_server, "GET", f"/v1/analyses/{good}")
    assert one[0] == 200 and json.loads(one[2]) == served[good]
    refused = call(api_server, "GET", f"/v1/analyses/{invalid}")
    assert refused[0] == 404 and "does not pass the contract" in json.loads(refused[2])["error"]
    assert call(api_server, "GET", "/v1/analyses/web-20260101-000000-abcdef")[0] == 404


def test_each_version_the_server_reads_has_its_schema(api_server):
    from econ.partner import partner_export as px
    for version in px.SUPPORTED_VERSIONS:
        status, _, body = call(api_server, "GET", f"/v1/analyses/schemas/{version}")
        assert status == 200 and json.loads(body) == px.json_schema(version), version
    assert call(api_server, "GET", "/v1/analyses/schemas/genomelens_partner_v9.9")[0] == 404
    assert call(api_server, "GET", "/v1/analyses/schemas/..")[0] == 404


def test_a_second_api_server_on_a_runs_folder_is_refused(tmp_path, capsys):
    import os

    from serve import api, runs
    store = runs.RunStore(tmp_path / "runs")
    (store.web / ".server.lock").write_text(f"{os.getppid()}\n")
    assert api.main(["--runs-dir", str(tmp_path / "runs"), "--port", "0"]) == 2
    assert "another GenomeLens server" in capsys.readouterr().err
