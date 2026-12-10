# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local web page (`tools/run/web.py`): its form is the pipeline's parser, its server answers only this machine
and only with the session key, and a run writes only into its own private folder.

Synthetic data only: the committed `data/test_genome.txt` and lab values made up here, declared synthetic.
"""
from __future__ import annotations

import hashlib
import http.client
import json
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

import cli
from tools.run import web

ROOT = Path(__file__).resolve().parents[2]
GENOME = ROOT / "data" / "test_genome.txt"
SYNTHETIC_LABS = {"ldl": 128, "hdl": 52, "triglycerides": 115, "fasting_glucose": 91, "hba1c": 5.3, "crp": 1.2,
                  "vitamin_d": 24, "ferritin": 85}


def _labs_file(folder: Path) -> Path:
    path = folder / "synthetic_labs.json"
    path.write_text(json.dumps({"_synthetic_test_inputs": sorted(SYNTHETIC_LABS), **SYNTHETIC_LABS}))
    return path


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


def call(srv, method: str, path: str, body=None, *, key=True, cookie=False, host=None, headers=None):
    """One request with exactly the headers given (http.client lets the test set Host itself)."""
    port = srv.server_address[1]
    store = srv.runner.store
    sent = {"Host": host or f"127.0.0.1:{port}", **(headers or {})}
    if key:
        sent[web.TOKEN_HEADER] = store.token
    if cookie:
        sent["Cookie"] = f"{web.COOKIE}={store.token}"
    data = None if body is None else body if isinstance(body, bytes) else json.dumps(body).encode()
    if data is not None:
        sent["Content-Length"] = str(len(data))
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
    conn.putrequest(method, path, skip_host=True, skip_accept_encoding=True)
    for k, v in sent.items():
        conn.putheader(k, v)
    conn.endheaders(data)
    resp = conn.getresponse()
    raw = resp.read()
    conn.close()
    return resp.status, {k.lower(): v for k, v in resp.getheaders()}, raw


def as_json(raw: bytes) -> dict:
    return json.loads(raw.decode())


# ── the form is the parser ───────────────────────────────────────────────────

def test_every_parser_option_is_on_the_page_or_excluded_with_a_reason():
    dests = set(web.parser_actions())
    groups = [web.form_dests(), set(web.FILE_ROLES), set(web.EXCLUDED), set(web.COVERED_BY)]
    covered = set().union(*groups)
    assert dests - covered == set(), "a new pipeline option: put it on the page (web.SECTIONS / FILE_ROLES) or in EXCLUDED"
    assert covered - dests == set(), "the page offers an option the pipeline no longer has"
    assert sum(len(g) for g in groups) == len(covered), "an option is offered twice"
    assert all(reason.strip() for reason in web.EXCLUDED.values())


def test_each_field_takes_its_flag_choices_and_help_from_the_parser():
    actions = web.parser_actions()
    fields = {f["dest"]: f for s in web.form_schema() for f in s["fields"]}
    for dest, f in fields.items():
        if f["kind"] not in ("toggle", "model"):
            assert f["flag"] == actions[dest][0].option_strings[0]
            assert f["help"] == actions[dest][0].help
    assert fields["assay_scope"]["choices"] == list(actions["assay_scope"][0].choices)
    assert fields["emergency_card"]["kind"] == "toggle" and fields["emergency_card"]["default"] is True


def test_form_values_become_one_token_each_and_parse_as_the_pipeline_reads_them(tmp_path):
    inputs = {"g.txt": {"path": str(tmp_path / "g.txt"), "role": "dna_file"},
              "labs.json": {"path": str(tmp_path / "labs.json"), "role": "bloodwork"},
              "g.txt.tbi": {"path": str(tmp_path / "g.txt.tbi"), "role": web.COMPANION}}
    options = {"age": "40", "sex": "male", "weight_kg": "81.5", "height_cm": "180", "medications": "-odd,clopidogrel",
               "emergency_card": False, "pdf": True, "assay_scope": "WGS", "licensed_sources": "on"}
    argv, errors = web.build_argv(inputs, options, tmp_path / "out" / "report.html")
    assert errors == [] and web.check_argv(argv) == []
    assert all(not t.startswith("--") or "=" in t or t in ("--no-ai", "--pdf", "--no-emergency-card") for t in argv)
    args = cli.build_parser().parse_args(argv)
    assert (args.dna_file, args.bloodwork) == (str(tmp_path / "g.txt"), str(tmp_path / "labs.json"))
    assert (args.age, args.sex, args.weight_kg, args.height_cm) == (40, "male", 81.5, 180.0)
    assert args.medications == "-odd,clopidogrel"                      # a leading dash stays a value
    assert args.no_ai is True and args.emergency_card is False and args.pdf is True
    assert args.output == str(tmp_path / "out" / "report.html")
    assert web.build_argv(inputs, {"model": "some-local:7b"}, tmp_path / "r.html")[0].count("--model=some-local:7b") == 1


def test_the_page_refuses_what_the_pipeline_refuses(tmp_path):
    inputs = {"g.txt": {"path": "/x/g.txt", "role": "dna_file"}}

    def problems(options):
        argv, errors = web.build_argv(inputs, options, tmp_path / "r.html")
        return errors or web.check_argv(argv)
    assert problems({}) == []
    assert "between 0 and 120" in problems({"age": "150"})[0]
    assert "between 20 and 400" in problems({"weight_kg": "10"})[0]
    assert "invalid choice" in problems({"assay_scope": "GENOME"})[0]
    assert "contradict" in problems({"licensed_sources": "on", "commercial_safe": True})[0]
    assert problems({"no_such_option": "1"}) == ["Unknown options: no_such_option."]


def test_a_run_needs_one_genome_and_at_most_one_file_per_role(tmp_path):
    out = tmp_path / "r.html"
    assert web.build_argv({}, {}, out)[1] == [
        "Add a genome file (a chip export, a VCF, FASTQ reads or an aligned BAM/CRAM): the analysis needs one."]
    two = {"a.txt": {"path": "/a.txt", "role": "dna_file"}, "b.txt": {"path": "/b.txt", "role": "dna_file"}}
    assert "Two files are marked Genome" in web.build_argv(two, {}, out)[1][0]
    unassigned = {"a.txt": {"path": "/a.txt", "role": "dna_file"}, "notes.docx": {"path": "/n.docx", "role": ""}}
    assert web.build_argv(unassigned, {}, out)[1] == ["notes.docx: choose what this file is, or remove it."]


def test_roles_are_suggested_from_file_names():
    expected = {"genome.txt": "dna_file", "export.zip": "dna_file", "x.hard-filtered.gvcf.gz": "dna_file",
                "x.vcf.gz.tbi": web.COMPANION, "s.bam": "bam", "s.bam.bai": web.COMPANION, "p.cnv.vcf.gz": "cnv_vcf",
                "p.sv.vcf.gz": "sv_vcf", "p.smn.tsv": "smn_calls", "labs.json": "bloodwork", "labs.pdf": "bloodwork",
                "hla_typing.json": "hla_typing", "tier1_results.json": "compare", "S_R1_001.fastq.gz": "dna_file",
                "S_R2_001.fastq.gz": "fastq_r2", "notes.docx": ""}
    assert {n: web.suggest_role(n, set()) for n in expected} == expected
    assert web.suggest_role("partner.txt", {"dna_file"}) == "compare_genome"


def test_an_earlier_runs_snapshot_is_kept_beside_its_results_never_called_bloodwork():
    """`variant_watch.json` used to fall through to "bloodwork". It is the snapshot the comparison reads beside the earlier
    run's tier1_results.json (2026-11-22)."""
    assert web.suggest_role("variant_watch.json", set()) == web.COMPANION
    assert web.suggest_role("run-2026-10-01.variant_watch.json", {"compare"}) == web.COMPANION


# ── comparing with an earlier run (2026-11-22) ───────────────────────────────

def _earlier(store, *, snapshot=True) -> str:
    """A finished run of this store with results (synthetic content), and its id."""
    run = store.create()
    out = store.folder(run["id"]) / "output"
    (out / "tier1_results.json").write_text("[]")
    if snapshot:
        (out / "variant_watch.json").write_text("{}")
    store.save(dict(run, state="succeeded"))
    return run["id"]


def test_an_earlier_run_is_compared_where_it_is_so_its_snapshot_is_found(tmp_path):
    store = web.RunStore(tmp_path / "runs")
    earlier = _earlier(store)
    run = store.create()
    store.add_path(run["id"], str(GENOME))
    _, argv, errors, warnings = store.prepare(run["id"], {GENOME.name: "dna_file"}, {}, earlier)
    results = store.folder(earlier) / "output" / "tier1_results.json"
    assert errors == [] and warnings == [] and f"--compare={results}" in argv
    assert store.has_results(earlier) and not store.has_results(run["id"])


def test_results_without_their_snapshot_warn_and_do_not_stop_the_run(tmp_path):
    store = web.RunStore(tmp_path / "runs")
    bare = _earlier(store, snapshot=False)
    run = store.create()
    store.add_path(run["id"], str(GENOME))
    _, _, errors, warnings = store.prepare(run["id"], {GENOME.name: "dna_file"}, {}, bare)
    assert errors == [] and len(warnings) == 1 and warnings[0].startswith("The earlier run saved no variant_watch.json")


def test_an_earlier_run_that_cannot_be_compared_is_refused(tmp_path):
    store = web.RunStore(tmp_path / "runs")
    run = store.create()
    store.add_path(run["id"], str(GENOME))
    no_results = store.create()["id"]
    for bad, why in ((run["id"], "Choose one"), ("../../etc", "Choose one"), ("web-20000101-000000-abcdef", "no longer here"),
                     (no_results, "no results")):
        with pytest.raises(web.InputError, match=why):
            store.prepare(run["id"], {GENOME.name: "dna_file"}, {}, bad)


def test_an_uploaded_results_file_warns_unless_its_snapshot_came_with_it(tmp_path):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    (inputs / "tier1_results.json").write_text("[]")
    item = {"tier1_results.json": {"source": "upload", "path": str(inputs / "tier1_results.json"), "role": "compare"}}
    (warning,) = web.compare_warnings(item)
    assert "tier1_results.json: its variant_watch.json is not beside it" in warning and "Choose the earlier run" in warning
    (inputs / "variant_watch.json").write_text("{}")
    assert web.compare_warnings(item) == []


# ── stage progress (2026-11-22) ──────────────────────────────────────────────

def test_the_stage_is_read_from_the_log():
    log = b"[10:00:01] Stage 3 of 29: one\nnoise\n[10:00:02] Stage 4 of 29: core analyses, the second part\nmore noise\n"
    assert web.stage_of(log) == {"stage": 4, "of": 29, "title": "core analyses, the second part"}
    assert web.stage_of(b"no stage here\n") is None


def test_the_runner_records_each_stage_a_run_reaches_in_run_json(tmp_path):
    store = web.RunStore(tmp_path / "runs")
    run = store.create()
    log_path = store.folder(run["id"]) / "output" / "run.log"
    script = ("import sys, time\n"
              "for i in (1, 2, 3):\n"
              "    print(f'[00:00:0{i}] Stage {i} of 3: step {i}', flush=True)\n"
              "    time.sleep(0.3)\n"
              "sys.exit(4)\n")
    runner = web.Runner(store)
    try:
        with log_path.open("ab") as log:
            proc = subprocess.Popen([sys.executable, "-c", script], stdout=log, stderr=subprocess.STDOUT)
        code = runner._watch(run["id"], proc, log_path)
    finally:
        runner.stop()
    assert code == 4 and store.read(run["id"])["progress"] == {"stage": 3, "of": 3, "title": "step 3"}


def test_a_file_name_cannot_leave_the_inputs_folder():
    assert web.safe_name("../../etc/passwd") == "passwd"
    assert web.safe_name("C:\\Users\\x\\g.vcf.gz") == "g.vcf.gz"
    assert web.safe_name("my genome (1).txt") == "my_genome__1_.txt"
    assert web.safe_name(".hidden.txt") == "hidden.txt"
    assert web.safe_name("..") == "" and web.safe_name("") == ""


# ── where runs go ────────────────────────────────────────────────────────────

def test_the_default_runs_folder_is_ignored_by_git(monkeypatch):
    monkeypatch.delenv("GENOMELENS_PRIVATE_RUN_DIR", raising=False)
    root = web.runs_root()
    assert root == (ROOT / "private_runs").resolve()
    assert web._ignored_by_git(root / "web" / "web-20260101-000000-abcdef" / "inputs" / "genome.txt")


def test_a_cloud_synced_or_tracked_runs_folder_is_refused(tmp_path, monkeypatch):
    import core.artifact_emission
    monkeypatch.setattr(core.artifact_emission, "is_cloud_synced", lambda p: True)
    with pytest.raises(web.UnsafeRunRoot, match="cloud-synced"):
        web.runs_root(str(tmp_path / "runs"))
    monkeypatch.undo()
    repo = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    with pytest.raises(web.UnsafeRunRoot, match="does not ignore"):
        web.runs_root(str(repo / "runs"))
    (repo / ".gitignore").write_text("runs/\n")
    assert web.runs_root(str(repo / "runs")) == (repo / "runs").resolve()
    assert web.runs_root(str(tmp_path / "outside")) == (tmp_path / "outside").resolve()


def test_the_runs_folder_check_needs_no_git_outside_a_repository_and_refuses_inside_one_when_git_cannot_run(tmp_path, monkeypatch):
    """E-207: the first container run of the Linux proof (2026-11-26, Debian without git) stopped the server at start with `FileNotFoundError: 'git'`. A folder with no `.git` above it is outside every
    repository, so git is not asked and need not exist; inside one, a git that cannot be run means "not ignored", so the folder is refused (a run could be committed)."""
    if any((p / ".git").exists() for p in (tmp_path, *tmp_path.parents)):
        pytest.skip("this temporary folder is inside a repository")
    no_git = tmp_path / "bin"
    no_git.mkdir()
    monkeypatch.setenv("PATH", str(no_git))                                              # a machine with no git on it
    outside = tmp_path / "home" / "runs"
    assert web._ignored_by_git(outside / "web" / "probe.json") is True
    assert web.runs_root(str(outside)) == outside.resolve()
    repo = tmp_path / "repo"
    (repo / ".git").mkdir(parents=True)                                                  # what a repository looks like from outside; there is no git to ask
    assert web._ignored_by_git(repo / "runs" / "web" / "probe.json") is False
    with pytest.raises(web.UnsafeRunRoot, match="does not ignore it"):
        web.runs_root(str(repo / "runs"))


# ── the server ───────────────────────────────────────────────────────────────

def test_the_server_listens_on_loopback_only(server):
    assert server.server_address[0] == "127.0.0.1"


def test_the_page_needs_its_key_and_loads_nothing_from_elsewhere(server):
    status, headers, body = call(server, "GET", "/", key=False)
    assert status == 401 and headers["content-type"].startswith("text/html") and b"needs its key" in body
    assert server.runner.store.token.encode() not in body
    assert call(server, "GET", "/favicon.ico", key=False)[0] == 204
    status, headers, body = call(server, "GET", f"/?t={server.runner.store.token}", key=False)
    assert status == 200
    cookie = headers["set-cookie"]
    assert f"{web.COOKIE}={server.runner.store.token}" in cookie and "HttpOnly" in cookie and "SameSite=Strict" in cookie
    csp = headers["content-security-policy"]
    assert "default-src 'none'" in csp and "nonce-" in csp and "http" not in csp
    page = body.decode()
    assert not re.search(r"""(?:src|href|action)\s*=\s*["']?(?:https?:)?//""", page)
    assert "@import" not in page and "url(http" not in page
    assert call(server, "GET", "/", key=False, cookie=True)[0] == 200          # the cookie alone opens it later


def test_a_request_for_another_host_or_from_another_site_is_refused(server):
    port = server.server_address[1]
    assert call(server, "GET", "/api/runs", host=f"rebound.example:{port}")[0] == 403
    assert call(server, "GET", f"/?t={server.runner.store.token}", key=False, host=f"rebound.example:{port}")[0] == 403
    assert call(server, "GET", "/api/runs", key=False)[0] == 401
    assert call(server, "POST", "/api/runs", {}, key=False, cookie=True)[0] == 401       # a change needs the header
    assert call(server, "POST", "/api/runs", {}, headers={"Origin": "http://other.example"})[0] == 403
    assert call(server, "POST", "/api/runs", {}, headers={"Origin": f"http://127.0.0.1:{port}"})[0] == 200


def test_an_upload_is_streamed_into_the_run_folder_unchanged(server):
    run = as_json(call(server, "POST", "/api/runs", {})[2])
    data = GENOME.read_bytes()
    status, _, raw = call(server, "PUT", f"/api/runs/{run['id']}/inputs?name=..%2Fgenome.txt", data)
    item = as_json(raw)
    assert status == 200 and item["name"] == "genome.txt" and item["role"] == "dna_file" and item["source"] == "upload"
    saved = server.runner.store.web / run["id"] / "inputs" / "genome.txt"
    assert saved.read_bytes() == data and item["sha256"] == hashlib.sha256(data).hexdigest()
    assert not list(saved.parent.glob(".*.part"))
    assert call(server, "PUT", f"/api/runs/{run['id']}/inputs?name=genome.txt", data)[0] == 400       # no duplicates
    assert call(server, "DELETE", f"/api/runs/{run['id']}/inputs?name=genome.txt")[0] == 200
    assert not saved.exists()


def test_a_path_is_used_where_it_is_and_checked(server, tmp_path):
    run_id = as_json(call(server, "POST", "/api/runs", {})[2])["id"]
    status, _, raw = call(server, "POST", f"/api/runs/{run_id}/paths", {"path": str(GENOME)})
    assert status == 200 and as_json(raw)["source"] == "path" and as_json(raw)["path"] == str(GENOME)
    assert list((server.runner.store.web / run_id / "inputs").iterdir()) == []           # not copied
    for bad, why in (("data/test_genome.txt", "full path"), (str(tmp_path / "*.vcf"), "pattern"),
                     (str(tmp_path / "missing.vcf"), "not a file"), (str(tmp_path), "folder")):
        status, _, raw = call(server, "POST", f"/api/runs/{run_id}/paths", {"path": bad})
        assert status == 400 and why in as_json(raw)["error"]


def test_only_the_run_output_folder_is_served(server):
    run_id = as_json(call(server, "POST", "/api/runs", {})[2])["id"]
    out = server.runner.store.web / run_id / "output"
    (out / "report.html").write_text("<html><body>synthetic</body></html>")
    (out / ".hidden.html").write_text("x")
    status, headers, body = call(server, "GET", f"/runs/{run_id}/report.html", key=False, cookie=True)
    assert status == 200 and body == b"<html><body>synthetic</body></html>"
    assert headers["content-type"].startswith("text/html") and "http" not in headers["content-security-policy"]
    assert headers["cache-control"] == "no-store" and headers["referrer-policy"] == "no-referrer"
    assert call(server, "GET", f"/runs/{run_id}/report.html", key=False)[0] == 401
    for path in (f"/runs/{run_id}/../run.json", f"/runs/{run_id}/..%2Frun.json", f"/runs/{run_id}/.hidden.html",
                 f"/runs/{run_id}/%2E%2E/inputs", "/runs/web-20260101-000000-abcdef/report.html", "/runs/x/report.html"):
        assert call(server, "GET", path, key=False, cookie=True)[0] == 404, path


def test_cancel_stops_the_whole_run(server, monkeypatch):
    # the runner looks the command up where it lives (C7 moved it)
    from serve import runs
    monkeypatch.setattr(runs, "run_command", lambda argv: [sys.executable, "-c", "import time; time.sleep(120)"])
    run_id = as_json(call(server, "POST", "/api/runs", {})[2])["id"]
    call(server, "POST", f"/api/runs/{run_id}/paths", {"path": str(GENOME)})
    assert as_json(call(server, "POST", f"/api/runs/{run_id}/start", {"roles": {}, "options": {}})[2])["started"]
    deadline = time.time() + 30
    while as_json(call(server, "GET", f"/api/runs/{run_id}")[2])["state"] != "running" and time.time() < deadline:
        time.sleep(0.2)
    assert call(server, "POST", f"/api/runs/{run_id}/cancel", {})[0] == 200
    while as_json(call(server, "GET", f"/api/runs/{run_id}")[2])["state"] == "running" and time.time() < deadline:
        time.sleep(0.2)
    assert as_json(call(server, "GET", f"/api/runs/{run_id}")[2])["state"] == "canceled"


def _repo_state() -> set[str]:
    done = subprocess.run(["git", "status", "--porcelain", "--ignored"], cwd=ROOT, capture_output=True, text=True)
    return {line for line in done.stdout.splitlines() if "__pycache__" not in line}


def test_a_synthetic_run_end_to_end_writes_only_into_its_folder(server, tmp_path):
    """The committed synthetic genome and made-up labs, through the real pipeline (--no-ai, about ten seconds)."""
    run_id = as_json(call(server, "POST", "/api/runs", {})[2])["id"]
    assert call(server, "PUT", f"/api/runs/{run_id}/inputs?name=test_genome.txt", GENOME.read_bytes())[0] == 200
    labs = _labs_file(tmp_path)
    assert call(server, "PUT", f"/api/runs/{run_id}/inputs?name=labs.json", labs.read_bytes())[0] == 200
    body = {"roles": {"test_genome.txt": "dna_file", "labs.json": "bloodwork"},
            "options": {"age": "40", "sex": "male", "weight_kg": "80", "height_cm": "180"}}
    preview = as_json(call(server, "POST", f"/api/runs/{run_id}/preview", body)[2])
    assert preview["errors"] == [] and "--no-ai" in preview["argv"] and "--age=40" in preview["argv"]
    before = _repo_state()
    assert as_json(call(server, "POST", f"/api/runs/{run_id}/start", body)[2])["started"]
    deadline, run = time.time() + 600, {}
    while time.time() < deadline:
        run = as_json(call(server, "GET", f"/api/runs/{run_id}")[2])
        if run["state"] in ("succeeded", "failed", "canceled", "interrupted"):
            break
        time.sleep(0.5)
    assert run["state"] == "succeeded", run.get("log", "")[-3000:]
    names = {o["name"] for o in run["outputs"]}
    assert {"report.html", "bloodwork.html", "economic_analysis.html", "emergency_card.html", "run.log"} <= names
    assert run["outputs"][0]["name"] == "report.html"
    status, _, page = call(server, "GET", f"/runs/{run_id}/bloodwork.html", key=False, cookie=True)
    assert status == 200 and b"<html" in page.lower()
    log = (server.runner.store.web / run_id / "output" / "run.log").read_text()
    assert f"{len(SYNTHETIC_LABS)} markers (0 measured, {len(SYNTHETIC_LABS)} synthetic)" in log     # the labs arrived
    saved = json.loads((server.runner.store.web / run_id / "run.json").read_text())
    assert saved["argv"] == preview["argv"] and saved["options"] == body["options"] and saved["exit_code"] == 0
    # every stage is in the log, in order, and run.json says the run reached the last one (2026-11-22)
    stages = [int(m) for m in re.findall(r"Stage (\d+) of 29:", log)]
    assert stages == list(range(1, 30)) and saved["progress"]["stage"] == saved["progress"]["of"] == 29
    assert _repo_state() == before, "the run wrote something into the repository"
