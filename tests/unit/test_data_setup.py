# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""First-run reference data (C10, 2026-11-23): `serve/data_setup.py` and `/v1/setup`.

What is pinned: the status is `setup.py`'s own read-only check, with the option and the size of each missing piece, and
it opens no connection and writes nothing; a download starts only for options the caller spelled out from the allowed set
and only with `confirm: true`, one at a time, through the program's own entry point (never a script path); its output is
kept in memory and a cancel stops it whole; the routes answer through the API and the server never starts a download on
its own. NO DOWNLOAD RUNS HERE: the command a job starts is replaced by a stand-in that prints and exits.
"""
from __future__ import annotations

import http.client
import json
import sys
import threading
from pathlib import Path

import pytest

import setup as reference_setup
from serve import data_setup, runs

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def empty_reference(tmp_path, monkeypatch):
    """`setup.py`'s reference folders moved to an empty throwaway folder: every asset reads as missing."""
    ref = tmp_path / "reference"
    monkeypatch.setattr(reference_setup, "REF_DIR", ref)
    monkeypatch.setattr(reference_setup, "PGS_DIR", ref / "pgs_scores")
    monkeypatch.setattr(reference_setup, "GENOME_FASTA", ref / "genome" / "GRCh38.fa")
    return ref


def test_the_status_is_setup_pys_own_check_with_each_options_size_and_writes_nothing(empty_reference, tmp_path):
    before = sorted(p.name for p in tmp_path.rglob("*"))
    found = data_setup.status()
    assert sorted(p.name for p in tmp_path.rglob("*")) == before                      # nothing created
    assert found["complete"] is False
    assert [(a["option"], a["present"]) for a in found["assets"]] == [
        ("--genome", False), ("--clinvar", False), ("--clinvar-refresh", False), ("--alphamissense", False),
        ("--gnomad", False), ("--pgs", False)]
    assert found["missing"] == sorted(data_setup.ALLOWED_OPTIONS)
    assert all(a["size"] for a in found["assets"]) and "3.1 GB on disk" in found["assets"][0]["size"]
    assert found["assets"][0]["name"] == "genome GRCh38.fa + .fai"
    # present pieces are reported present: a PGS file, the AlphaMissense index
    (empty_reference / "pgs_scores").mkdir(parents=True)
    (empty_reference / "pgs_scores" / "PGS000001.txt.gz").write_bytes(b"x")
    (empty_reference / "alphamissense").mkdir()
    (empty_reference / "alphamissense" / "AlphaMissense_hg38.tsv.gz.tbi").write_bytes(b"x")
    after = {a["option"]: a["present"] for a in data_setup.status()["assets"]}
    assert after["--pgs"] and after["--alphamissense"] and not after["--genome"]


def test_every_option_this_module_offers_is_one_setup_pys_parser_defines():
    source = (ROOT / "setup.py").read_text()
    for option in data_setup.ALLOWED_OPTIONS:
        assert f'ap.add_argument("{option}"' in source, option
    assert set(data_setup.SIZES) == set(data_setup.ALLOWED_OPTIONS)
    assert not {"--all", "--beagle", "--cadd", "--spliceai"} & set(data_setup.ALLOWED_OPTIONS)      # the large or manual ones


def test_the_download_command_goes_through_the_programs_own_entry_point(monkeypatch):
    assert data_setup.setup_command(["--pgs"]) == [sys.executable, "-m", "genomelens", "setup", "--pgs"]
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert data_setup.setup_command(["--pgs"]) == [sys.executable, "setup", "--pgs"]


@pytest.fixture
def job(monkeypatch):
    """A download job whose command is a stand-in: it prints two lines and exits with the code in STANDIN_EXIT."""
    code = {"exit": 0, "sleep": 0}

    def standin(options):
        return [sys.executable, "-c", "import sys, time; print('fetching ' + ' '.join(sys.argv[1:]), flush=True); "
                f"time.sleep({code['sleep']}); print('done', flush=True); sys.exit({code['exit']})", *options]
    monkeypatch.setattr(data_setup, "setup_command", standin)
    j = data_setup.SetupJob()
    j.code = code
    yield j
    j.stop()


def test_a_download_starts_only_for_named_allowed_options_and_a_confirm(job):
    for options, confirm, says in (
            (["--pgs"], None, "confirm: true"), (["--pgs"], "yes", "confirm: true"), ([], True, "list of options"),
            ("--pgs", True, "list of options"), (["--pgs", "--pgs"], True, "each once"),
            (["--all"], True, "Not offered here: --all"), (["--pgs", "--cadd"], True, "Not offered here: --cadd"),
            (["--genome; rm -rf /"], True, "Not offered here")):
        with pytest.raises(data_setup.SetupError, match=says):
            job.start(options, confirm)
    assert job.snapshot() == {"state": "idle", "output": []}                              # nothing was started


def test_a_download_runs_one_at_a_time_keeps_its_output_and_records_how_it_ended(job):
    job.code["sleep"] = 1
    first = job.start(["--pgs", "--clinvar"], True)
    assert first["state"] == "running" and first["options"] == ["--pgs", "--clinvar"]
    assert first["download"] == [f"--pgs: {data_setup.SIZES['--pgs']}", f"--clinvar: {data_setup.SIZES['--clinvar']}"]
    with pytest.raises(data_setup.SetupError, match="already running"):
        job.start(["--gnomad"], True)
    done = job.wait(30)
    assert (done["state"], done["exit_code"]) == ("succeeded", 0)
    assert done["output"] == ["fetching --pgs --clinvar", "done"] and done["finished"]
    job.code.update(exit=3, sleep=0)
    failed = job.start(["--genome"], True)
    failed = job.wait(30)
    assert (failed["state"], failed["exit_code"]) == ("failed", 3) and failed["output"][0] == "fetching --genome"


def test_a_cancel_stops_the_download_whole(job):
    job.code["sleep"] = 60
    job.start(["--genome"], True)
    stopped = job.cancel()
    assert stopped["state"] == "canceled" and stopped["exit_code"] != 0
    with pytest.raises(data_setup.SetupError, match="No download is running"):
        job.cancel()


# ── through the API ──────────────────────────────────────────────────────────

@pytest.fixture
def api(tmp_path, empty_reference, monkeypatch):
    from serve import api as api_module

    def standin(options):
        return [sys.executable, "-c", "import sys; print('fetching', *sys.argv[1:], flush=True)", *options]
    monkeypatch.setattr(data_setup, "setup_command", standin)
    srv = api_module.make_server(runs.RunStore(tmp_path / "runs"), port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield srv
    srv.runner.stop()
    srv.setup_job.stop()
    srv.shutdown()
    srv.server_close()


def _call(srv, method, path, body=None):
    from serve import api as api_module
    port = srv.server_address[1]
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=30)
    headers = {"Host": f"127.0.0.1:{port}", api_module.TOKEN_HEADER: srv.RequestHandlerClass.store.token}
    if body is not None:
        headers["Content-Type"] = "application/json"
    conn.request(method, path, body=json.dumps(body).encode() if body is not None else None, headers=headers)
    resp = conn.getresponse()
    out = resp.status, json.loads(resp.read() or b"{}")
    conn.close()
    return out


def test_the_api_reports_what_is_missing_and_starts_nothing_until_asked(api):
    status, body = _call(api, "GET", "/v1/setup")
    assert status == 200 and body["complete"] is False and body["job"] == {"state": "idle", "output": []}
    assert body["missing"] == sorted(data_setup.ALLOWED_OPTIONS)
    assert _call(api, "GET", "/v1/setup")[1]["job"]["state"] == "idle"                    # asking again starts nothing
    assert _call(api, "POST", "/v1/setup/start", {"options": ["--pgs"]})[0] == 400         # no confirm
    assert _call(api, "POST", "/v1/setup/start", {"options": ["--all"], "confirm": True})[0] == 400
    status, started = _call(api, "POST", "/v1/setup/start", {"options": ["--pgs"], "confirm": True})
    assert status == 200 and started["options"] == ["--pgs"]
    ended = api.setup_job.wait(30)
    assert ended["state"] == "succeeded" and ended["output"] == ["fetching --pgs"]
    assert _call(api, "GET", "/v1/setup")[1]["job"]["state"] == "succeeded"
    assert _call(api, "POST", "/v1/setup/cancel", {})[0] == 400                             # nothing is running


def test_the_routes_are_described_and_the_start_body_names_only_the_allowed_options():
    from serve import api as api_module
    doc = api_module.openapi()
    start = doc["paths"]["/v1/setup/start"]["post"]["requestBody"]["content"]["application/json"]["schema"]
    assert start["required"] == ["options", "confirm"] and start["properties"]["confirm"] == {
        "const": True, "description": start["properties"]["confirm"]["description"]}
    assert start["properties"]["options"]["items"]["enum"] == list(data_setup.ALLOWED_OPTIONS)
    assert {"get_setup", "start_setup", "cancel_setup"} <= {r.operation for r in api_module.ROUTES}
