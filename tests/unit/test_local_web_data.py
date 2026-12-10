# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local page's first-run reference data card (milestone C10, 2026-11-24): `/api/setup` in `tools/run/web.py`, and the card in `tools/run/web_page.py`.

A desktop app, and any fresh install, has none of the reference data the analysis reads (the human genome, ClinVar, AlphaMissense, gnomAD, the PGS
scores), and the program never downloads anything by itself. What is pinned here: the page tells the person what is missing and what each piece
costs (a read-only check that opens no connection); it downloads exactly the pieces they name and only after it has shown them what is fetched and
they have said yes (the request itself must say `confirm: true`; the button that starts the download is reached only through the question); one
download at a time, and it can be stopped; the routes need the page's key and refuse another site; a stopped server stops its download. The
downloads here are a harmless stand-in command (a few lines of text), never a real fetch, and nothing here uses the network.
"""
from __future__ import annotations

import re
import socket
import sys
import time

import pytest
from test_local_web import as_json, call

from serve import data_setup, runs
from tools.run import web, web_page

FAKE = {"home": "/h", "reference_dir": "/h/reference", "complete": False, "missing": ["--genome", "--clinvar"],
        "assets": [{"name": "Human genome GRCh38", "option": "--genome", "present": False, "size": "about 0.9 GB to download, 3.1 GB on disk"},
                   {"name": "ClinVar", "option": "--clinvar", "present": False, "size": "about 380 MB"},
                   {"name": "PGS Catalog scores", "option": "--pgs", "present": True, "size": "about 200 MB"}]}


@pytest.fixture
def server(tmp_path, monkeypatch):
    monkeypatch.setattr(data_setup, "status", lambda: dict(FAKE))
    srv = web.make_server(runs.RunStore(tmp_path / "runs"), port=0)
    import threading
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield srv
    srv.runner.stop()
    srv.setup_job.stop()
    srv.shutdown()
    srv.server_close()


def _standin(monkeypatch, seconds: float = 0.0):
    """A download that fetches nothing: it prints one line per option, waits `seconds`, and ends."""
    monkeypatch.setattr(data_setup, "setup_command", lambda options: [
        sys.executable, "-c", f"import time\nfor o in {options!r}:\n    print('fetching', o, flush=True)\ntime.sleep({seconds})\nprint('done', flush=True)"])


def _until(check, seconds=15.0):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        if (got := check()):
            return got
        time.sleep(0.05)
    raise AssertionError("did not happen in time")


def test_the_status_route_needs_the_key_and_says_what_is_missing_and_what_it_costs(server):
    assert call(server, "GET", "/api/setup", key=False)[0] == 401
    status, _, raw = call(server, "GET", "/api/setup")
    body = as_json(raw)
    assert status == 200 and body["complete"] is False and body["missing"] == ["--genome", "--clinvar"]
    assert [a["present"] for a in body["assets"]] == [False, False, True] and body["assets"][0]["size"].startswith("about 0.9 GB")
    assert body["job"]["state"] == "idle" and body["job"]["output"] == []


def test_the_real_status_is_read_only_and_opens_no_connection(server, monkeypatch):
    monkeypatch.undo()                                        # the fixture's fake status is not wanted here
    real_create, opened = socket.create_connection, []

    def watch(address, *a, **k):
        opened.append(address)
        return real_create(address, *a, **k)
    monkeypatch.setattr(socket, "create_connection", watch)
    status, _, raw = call(server, "GET", "/api/setup")
    assert {host for host, _ in opened} <= {"127.0.0.1"}, opened          # only the test's own request to the page
    body = as_json(raw)
    assert status == 200 and {"home", "reference_dir", "complete", "missing", "assets", "job"} <= set(body)
    assert all(m in data_setup.ALLOWED_OPTIONS for m in body["missing"])


def test_a_download_needs_confirm_true_and_a_list_of_allowed_options_and_never_starts_otherwise(server, monkeypatch):
    _standin(monkeypatch)
    for body, why in (({"options": ["--genome"]}, "confirm"), ({"options": ["--genome"], "confirm": "yes"}, "confirm"),
                      ({"options": ["--genome"], "confirm": 1}, "confirm"), ({"options": "--genome", "confirm": True}, "list of options"),
                      ({"options": [], "confirm": True}, "list of options"), ({"options": ["--genome", "--genome"], "confirm": True}, "each once"),
                      ({"options": ["--all"], "confirm": True}, "Not offered"), ({"options": ["--cadd"], "confirm": True}, "Not offered"),
                      ({"confirm": True}, "list of options")):
        status, _, raw = call(server, "POST", "/api/setup/start", body)
        assert status == 400 and why in as_json(raw)["error"], (body, raw)
    assert as_json(call(server, "GET", "/api/setup")[2])["job"]["state"] == "idle"          # nothing started


def test_a_confirmed_download_runs_the_named_pieces_and_reports_how_it_ended(server, monkeypatch):
    _standin(monkeypatch)
    status, _, raw = call(server, "POST", "/api/setup/start", {"options": ["--genome", "--clinvar"], "confirm": True})
    started = as_json(raw)
    assert status == 200 and started["state"] == "running" and started["options"] == ["--genome", "--clinvar"]
    assert started["download"] == ["--genome: about 0.9 GB to download, 3.1 GB on disk", "--clinvar: about 380 MB when ClinVar has a newer release"]
    done = _until(lambda: (j := as_json(call(server, "GET", "/api/setup")[2])["job"])["state"] == "succeeded" and j)
    assert done["exit_code"] == 0 and done["output"] == ["fetching --genome", "fetching --clinvar", "done"]


def test_a_failed_download_says_so_and_a_second_one_cannot_start_while_one_runs(server, monkeypatch):
    monkeypatch.setattr(data_setup, "setup_command", lambda options: [sys.executable, "-c", "import sys, time; print('connecting', flush=True); time.sleep(2); sys.exit(3)"])
    call(server, "POST", "/api/setup/start", {"options": ["--pgs"], "confirm": True})
    status, _, raw = call(server, "POST", "/api/setup/start", {"options": ["--pgs"], "confirm": True})
    assert status == 400 and "already running" in as_json(raw)["error"]
    failed = _until(lambda: (j := as_json(call(server, "GET", "/api/setup")[2])["job"])["state"] == "failed" and j)
    assert failed["exit_code"] == 3 and "connecting" in failed["output"]


def test_a_download_can_be_stopped_and_stopping_when_none_runs_is_refused(server, monkeypatch):
    assert call(server, "POST", "/api/setup/cancel", {})[0] == 400
    _standin(monkeypatch, seconds=60)
    call(server, "POST", "/api/setup/start", {"options": ["--gnomad"], "confirm": True})
    _until(lambda: "fetching --gnomad" in as_json(call(server, "GET", "/api/setup")[2])["job"]["output"])
    status, _, raw = call(server, "POST", "/api/setup/cancel", {})
    assert status == 200 and as_json(raw)["state"] == "canceled"
    assert call(server, "POST", "/api/setup/cancel", {})[0] == 400


def test_the_changing_routes_refuse_a_request_without_the_key_and_one_from_another_site(server, monkeypatch):
    _standin(monkeypatch)
    body = {"options": ["--pgs"], "confirm": True}
    assert call(server, "POST", "/api/setup/start", body, key=False)[0] == 401
    assert call(server, "POST", "/api/setup/start", body, headers={"Origin": "http://evil.example"})[0] == 403
    assert call(server, "POST", "/api/setup/start", body, host="example.com")[0] == 403
    assert as_json(call(server, "GET", "/api/setup")[2])["job"]["state"] == "idle"


def test_stopping_the_server_stops_a_running_download(tmp_path, monkeypatch):
    _standin(monkeypatch, seconds=60)
    srv = web.make_server(runs.RunStore(tmp_path / "runs"), port=0)
    srv.setup_job.start(["--pgs"], True)
    proc = srv.setup_job.proc
    assert proc is not None and proc.poll() is None
    srv.setup_job.stop()
    assert _until(lambda: proc.poll() is not None)
    srv.runner.stop()
    srv.server_close()


# ── the page ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def _function(script: str, name: str) -> str:
    """The source of one function of the page's script: from its `function name(` to the next top-level function or comment."""
    start = re.search(rf"(?:async )?function {name}\(", script)
    assert start, name
    rest = script[start.end():]
    end = re.search(r"\n(?:async function |function |/\* )", rest)
    return script[start.start():start.end() + (end.start() if end else len(rest))]


def _page() -> str:
    return web_page.render_page(nonce="n", token="k")


def test_the_page_has_the_card_hidden_until_the_server_says_something_is_missing():
    html = _page()
    assert re.search(r'<section class="card data-card hidden" id="data-card"', html)
    for element in ("data-lead", "data-list", "data-ask", "data-ask-list", "data-yes", "data-no", "data-download", "data-cancel", "data-msg", "data-log"):
        assert f'id="{element}"' in html, element
    assert "loadData();" in html and "/api/setup" in html


def test_a_download_starts_only_from_the_yes_button_after_the_page_has_shown_what_is_fetched():
    html = _page()
    script = html[html.index("<script"):]
    assert script.count("/api/setup/start") == 1 and script.count("confirm: true") == 2           # the download's yes, and the folder link's (test_data_link.py)
    body = _function(script, "confirmDownload")
    assert "/api/setup/start" in body and "confirm: true" in body                      # the one call is inside confirmDownload
    ask = _function(script, "askDownload")
    assert "api(" not in ask and "fetch(" not in ask and "data-ask-list" in ask         # asking shows sizes and calls nothing
    assert '$("data-yes").addEventListener("click", confirmDownload)' in script and '$("data-download").addEventListener("click", askDownload)' in script
    for other in ("loadData", "renderData", "cancelDownload", "closeAsk", "dataOffered", "dataMsg"):
        assert "/api/setup/start" not in _function(script, other), other


def test_the_page_loads_nothing_from_elsewhere_and_the_script_names_every_state_it_can_show():
    html = _page()
    assert not re.search(r'(?:src|href)="https?://', html) and "unpkg" not in html
    for words in ("Nothing is downloaded", "until you say so", "Yes, download", "Not now", "Stop the download", "all present", "stopped with an error"):
        assert words in html, words
