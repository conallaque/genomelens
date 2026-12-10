# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The partner contract version 2.0 and its API (milestone C15, 2026-11-23): clinical and carrier decisions, jobs, and the client.

What is pinned here, with synthetic inputs only (no person, no real genome):

* the contract: `genomelens_partner_v2.0` is read beside 1.1 and 1.0 (which still read, and still refuse what they do not list), its
  JSON Schema is closed and agrees with the validator on every record and every edit of one, and each rule has a negative control;
* the decisions: the clinical ones are the modeled total's non-pharmacogenomic decisions (a pharmacogenomic one is in `pathways`
  only, so none is in two lists), a figure goes only with a state the engine books, what blocks a decision is a fixed phrase for each
  disposition the engine has, the carrier ones are one per gene with a pathogenic copy and carry no genotype, rsID or variant, and
  the carrier screen says how much of the panel was read;
* the disclosure scan (`tools/audit/partner_disclosure_scan.py`) finds nothing in a record, and a run writes the record beside the
  1.1 one, which is unchanged;
* the jobs: one request queues a run, the runner takes them one at a time in order, the same key returns the first job, a refused
  request leaves nothing behind, `wait` holds until the job is done, a job says nothing of the genome's file name, and only a
  succeeded job's record that passes the contract is served;
* the client: standard library only, loopback only (a name that is not this machine is refused, the environment's proxy is not used,
  every connection it opens is to 127.0.0.1), typed, and it follows no redirect.
"""
from __future__ import annotations

import ast
import copy
import http.client
import http.server
import json
import re
import socket
import threading
import time
from pathlib import Path

import pytest

from econ.adapters import partner as adapter
from econ.adapters.facts import facts_from_run
from econ.audit.finding_disposition import FindingDisposition
from econ.partner import decisions as dec
from econ.partner import partner_export as px

ROOT = Path(__file__).resolve().parents[2]
_RSID = re.compile(r"\brs\d{3,}\b")


def _call(code: str, label: str) -> dict:
    return {"phenotype_code": code, "phenotype": label, "callable_variants": 2, "total_variants": 2}


PM = _call("PM", "Poor Metabolizer (PM)")
NM = _call("NM", "Normal Metabolizer (NM)")
CARRIER = {"carriers": [{"gene": "CFTR", "rsid": "rs113993960", "genotype": "CT", "chrom": "7", "pos": 117559590},
                        {"gene": "HFE", "rsid": "rs1800562", "genotype": "AG"}, {"gene": "CFTR", "rsid": "rs75961395"}],
           "affected": [{"gene": "MEFV"}], "n_panel": 100, "n_tested": 91}


@pytest.fixture(scope="module")
def modeled_total():
    from _phase9_genomes import pediatric_mt
    return pediatric_mt("carrier_ped_ped006", 0.0)


@pytest.fixture(scope="module")
def artifacts(modeled_total):
    facts = facts_from_run(build="grch37", input_type="chip", pgx_per_gene={"CYP2C19": PM, "DPYD": NM}, modeled_total=modeled_total,
                           carrier=CARRIER)
    return adapter.build(facts)


@pytest.fixture(scope="module")
def record(artifacts) -> dict:
    return json.loads(artifacts.export_v2_json)


# ── the contract ─────────────────────────────────────────────────────────────────────────────────────────────────────

def test_version_2_is_read_beside_1_1_and_1_0_and_the_writer_of_1_1_is_unchanged():
    assert px.V2_VERSION == "genomelens_partner_v2.0" and px.CONTRACT_NAME_V2 == "genomelens_partner_v2"
    assert px.V2_VERSION in px.SUPPORTED_VERSIONS and {px.SCHEMA_VERSION, px.PREVIOUS_VERSION} < px.SUPPORTED_VERSIONS
    assert px.SCHEMA_VERSION == "genomelens_partner_v1.1"          # `partner_export.json` is still the 1.1 record
    assert px.schema_path(px.V2_VERSION).is_file() and px.json_schema(px.V2_VERSION)["title"] == px.V2_VERSION


def test_a_run_writes_both_records_and_the_1_1_record_holds_no_version_2_field(artifacts, record):
    one = json.loads(artifacts.export_json)
    assert one["schema_version"] == px.SCHEMA_VERSION and not {"clinical_decisions", "carrier_decisions", "carrier_screen"} & set(one)
    assert record["schema_version"] == px.V2_VERSION and px.validate(copy.deepcopy(record)) and px.validate(copy.deepcopy(one))
    shared = ("analysis", "pathways", "callability", "price_basis")
    assert {k: record[k] for k in shared} == {k: one[k] for k in shared}          # version 2.0 is 1.1 and more
    assert [p["decision"] for p in record["pathways"]] == ["CYP2C19 / clopidogrel"]
    with pytest.raises(px.PartnerExportError, match="do(es)? not list|does not list"):
        px.validate({**one, "clinical_decisions": []})                            # closed: 1.1 refuses what only 2.0 lists
    with pytest.raises(px.PartnerExportError, match="missing"):
        px.validate({k: v for k, v in record.items() if k != "carrier_screen"})


@pytest.fixture(scope="module")
def schema_validator():
    from jsonschema import Draft202012Validator
    schema = px.json_schema(px.V2_VERSION)
    Draft202012Validator.check_schema(schema)
    return Draft202012Validator(schema)


def test_the_schema_is_closed_and_lists_exactly_what_the_validator_lists(schema_validator):
    schema, defs = schema_validator.schema, schema_validator.schema["$defs"]
    assert set(schema["properties"]) == set(px._TOP_REQUIRED + px._TOP_OPTIONAL + px._V2_REQUIRED)
    assert set(schema["required"]) == set(px._TOP_REQUIRED + px._REQUIRED_BY_VERSION[px.V2_VERSION])
    assert set(defs["clinical_decision"]["properties"]) == set(px._CLINICAL_FIELDS) == set(defs["clinical_decision"]["required"])
    assert set(defs["carrier_decision"]["properties"]) == set(px._CARRIER_FIELDS) == set(defs["carrier_decision"]["required"])
    assert set(defs["carrier_screen"]["properties"]) == set(px._CARRIER_SCREEN_FIELDS)
    for obj in (schema, *defs.values()):
        assert obj["additionalProperties"] is False
    assert set(defs["clinical_decision"]["properties"]["mechanism"]["enum"]) == px.CLINICAL_MECHANISMS
    assert set(defs["clinical_decision"]["properties"]["economic_state"]["enum"]) == px._V2_CLINICAL_STATES
    assert set(defs["carrier_decision"]["properties"]["carrier_state"]["enum"]) == px.CARRIER_STATES
    assert px.MECHANISMS - {"pharmacogenomic", "reproductive"} == px.CLINICAL_MECHANISMS


EDITS = [
    ("the record as written", lambda r: None, True),
    ("a failed analysis with no decision of any kind", lambda r: r.update(
        analysis={**r["analysis"], "status": "failed", "status_reason": "x"}, pathways=[], callability={}, clinical_decisions=[],
        carrier_decisions=[], carrier_screen={}), True),
    ("a failed analysis that lists a clinical decision", lambda r: r.update(
        analysis={**r["analysis"], "status": "failed"}, pathways=[], callability={}, carrier_decisions=[], carrier_screen={}), False),
    ("a failed analysis with a carrier screen", lambda r: r.update(
        analysis={**r["analysis"], "status": "failed"}, pathways=[], callability={}, clinical_decisions=[], carrier_decisions=[]), False),
    ("a field the version does not list", lambda r: r["clinical_decisions"][0].update(gene="CFTR"), False),
    ("a clinical decision missing a field", lambda r: r["clinical_decisions"][0].pop("blocked_by"), False),
    ("a priced decision with a figure and no blocker", lambda r: r["clinical_decisions"][0].update(
        economic_state="evidence_qualified", expected_present_value=10.5, blocked_by=None), True),
    ("a priced decision without a figure", lambda r: r["clinical_decisions"][0].update(
        economic_state="evidence_qualified", expected_present_value=None, blocked_by=None), False),
    ("a priced decision that still names a blocker", lambda r: r["clinical_decisions"][0].update(
        economic_state="evidence_qualified", expected_present_value=10.5), False),
    ("a figure on an unpriced decision", lambda r: r["clinical_decisions"][0].update(expected_present_value=10.5), False),
    ("an unpriced decision that names no blocker", lambda r: r["clinical_decisions"][0].update(blocked_by=None), False),
    ("expected_future in the new list", lambda r: r["clinical_decisions"][0].update(economic_state="expected_future"), False),
    ("a pharmacogenomic decision in the clinical list", lambda r: r["clinical_decisions"][0].update(mechanism="pharmacogenomic"), False),
    ("a reproductive decision in the clinical list", lambda r: r["clinical_decisions"][0].update(mechanism="reproductive"), False),
    ("an unknown beneficiary", lambda r: r["clinical_decisions"][0].update(beneficiary="insurer"), False),
    ("an empty decision label", lambda r: r["clinical_decisions"][0].update(decision=""), False),
    ("a carrier decision that is not reproductive", lambda r: r["carrier_decisions"][0].update(mechanism="individual_health"), False),
    ("a carrier decision for the individual", lambda r: r["carrier_decisions"][0].update(beneficiary="individual"), False),
    ("a priced carrier decision", lambda r: r["carrier_decisions"][0].update(economic_state="evidence_qualified"), False),
    ("a carrier decision with no reason it is unpriced", lambda r: r["carrier_decisions"][0].update(blocked_by=""), False),
    ("an unknown carrier state", lambda r: r["carrier_decisions"][0].update(carrier_state="silent"), False),
    ("a carrier screen that does not say a negative is not an all-clear", lambda r: r["carrier_screen"].update(
        a_negative_is_not_an_all_clear=False), False),
    ("a carrier screen read fraction above 1", lambda r: r["carrier_screen"].update(panel_fraction_read=1.5), False),
    ("a carrier screen with no fraction (the screen did not run)", lambda r: r["carrier_screen"].update(panel_fraction_read=None), True),
    ("the old spelling of version 2", lambda r: r.update(schema_version="partner-2.0"), False),
]


@pytest.mark.parametrize("what, edit, ok", EDITS, ids=[e[0] for e in EDITS])
def test_the_schema_and_the_validator_give_the_same_answer_on_every_record_and_edit_of_one(what, edit, ok, record, schema_validator):
    r = copy.deepcopy(record)
    assert r["clinical_decisions"] and r["carrier_decisions"], "the record must carry both kinds for the edits to mean something"
    edit(r)
    try:
        px.validate(copy.deepcopy(r))
        by_code = True
    except px.PartnerExportError:
        by_code = False
    by_schema = not list(schema_validator.iter_errors(r))
    assert by_code == by_schema == ok, (what, by_code, by_schema)


def test_a_figure_that_is_not_finite_is_refused_by_the_validator_and_cannot_be_written_as_json(record):
    r = copy.deepcopy(record)
    r["clinical_decisions"][0].update(economic_state="evidence_qualified", expected_present_value=float("inf"), blocked_by=None)
    with pytest.raises(px.PartnerExportError, match="finite"):
        px.validate(r)
    with pytest.raises(ValueError):
        json.dumps(r, allow_nan=False)                           # JSON has no infinity, so the schema never sees one


# ── the decisions ────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_phrases_cover_every_disposition_the_engine_has_and_say_why_only_where_there_is_a_gap():
    assert set(dec.PHRASES) == {d.value for d in FindingDisposition}
    for name, (blocked, unlocked) in dec.PHRASES.items():
        assert (blocked is None) == (name == "valued"), name
        assert unlocked is None or blocked, name


def test_the_mapping_from_the_modeled_totals_arms_is_inside_the_contracts_vocabularies():
    from econ.qualification import qualified_surface as qs
    assert set(dec._MECHANISM_BY_ARM.values()) <= px.CLINICAL_MECHANISMS
    assert {arm for key, arm, _ in qs.MODELED_LISTS if key in dec._DECISION_LISTS} <= set(dec._MECHANISM_BY_ARM)
    assert {b for _, _, b in qs.MODELED_LISTS} <= set(dec._BENEFICIARY)
    assert set(dec._BENEFICIARY.values()) <= px.BENEFICIARIES and set(dec._STATE.values()) <= px._V2_CLINICAL_STATES


def test_a_non_pharmacogenomic_decision_is_listed_unpriced_with_the_engines_reason_and_no_figure(record):
    clinical = record["clinical_decisions"]
    assert clinical and all(d["mechanism"] in px.CLINICAL_MECHANISMS and d["economic_state"] in px._V2_CLINICAL_STATES for d in clinical)
    for d in clinical:
        assert d["economic_state"] != "evidence_qualified" or d["expected_present_value"] is not None
        assert (d["economic_state"] == "evidence_qualified") == (d["blocked_by"] is None) == (d["expected_present_value"] is not None)
        assert d["blocked_by"] is None or d["blocked_by"] in {b for b, _ in dec.PHRASES.values()}      # a fixed phrase, never a row's text
    assert len(clinical) == len({(d["decision"], d["mechanism"], d["beneficiary"]) for d in clinical})


def test_a_pharmacogenomic_decision_is_in_pathways_and_not_also_in_the_clinical_list(modeled_total):
    from _phase9_genomes import dpyd_mt
    assert dec.clinical_decisions(dpyd_mt()) == []                 # the DPYD rows of the modeled total are the pathways' decision


def test_a_decision_the_engine_books_is_listed_priced_with_its_figure(monkeypatch):
    from _phase9_genomes import dpyd_mt
    monkeypatch.setattr("econ.pathways.pgx.pgx_pathways.PATHWAYS_BY_GENE", {})          # treat DPYD as a non-pharmacogenomic gene here
    listed = dec.clinical_decisions(dpyd_mt())
    priced = [d for d in listed if d["economic_state"] == "evidence_qualified"]
    assert priced and priced[0]["expected_present_value"] == pytest.approx(25.58) and priced[0]["blocked_by"] is None
    for d in listed:
        r = {"decision": d["decision"], "mechanism": d["mechanism"], "economic_state": d["economic_state"],
             "beneficiary": d["beneficiary"], "expected_present_value": d["expected_present_value"], "blocked_by": d["blocked_by"],
             "unlocked_by": d["unlocked_by"]}
        px._decision(r, 0, "clinical")


def test_a_long_label_is_cut_at_a_word_and_a_row_without_a_name_or_the_alternatives_are_not_listed():
    long = ("word " * 80).strip()
    cut = dec._label(long)
    assert len(cut) <= 200 and cut.endswith("...") and not cut[:-3].endswith(" ") and dec._label("  a   b \n c ") == "a b c"
    assert dec._label(None) == "" and dec.clinical_decisions(None) == [] and dec.clinical_decisions({"available": False}) == []


def test_a_carrier_decision_is_one_per_gene_and_state_with_no_genotype_variant_or_rsid(record):
    carriers = record["carrier_decisions"]
    assert [(d["decision"], d["carrier_state"]) for d in carriers] == [
        ("CFTR / partner carrier testing", "carrier"), ("HFE / partner carrier testing", "carrier"),
        ("MEFV / confirmatory testing and clinical follow-up", "affected")]
    assert all(d["mechanism"] == "reproductive" and d["beneficiary"] == "prospective_child" and d["economic_state"] == "unpriced"
               for d in carriers)
    text = json.dumps(record)
    assert not _RSID.search(text) and "rs1138" not in text and "117559590" not in text and '"CT"' not in text and '"AG"' not in text
    assert dec.carrier_decisions(None) == [] and dec.carrier_decisions({"carriers": [{"gene": "not a gene; DROP"}, {"nogene": 1}, None]}) == []


def test_the_carrier_screen_says_how_much_of_the_panel_was_read():
    assert dec.carrier_screen(CARRIER)["panel_fraction_read"] == 0.91
    assert dec.carrier_screen({"n_panel": 0, "n_tested": 0})["panel_fraction_read"] is None
    assert dec.carrier_screen(None)["panel_fraction_read"] is None and dec.carrier_screen({"n_panel": 10, "n_tested": 12})["panel_fraction_read"] == 1.0
    assert dec.carrier_screen(None)["a_negative_is_not_an_all_clear"] is True


# ── the disclosure scan and the writer ───────────────────────────────────────────────────────────────────────────────

def test_the_disclosure_scan_finds_nothing_in_either_record_or_in_the_schema(artifacts):
    from tools.audit import partner_disclosure_scan as scan
    for name, text in (("1.1 record", artifacts.export_json), ("2.0 record", artifacts.export_v2_json),
                       ("2.0 schema", json.dumps(px.json_schema(px.V2_VERSION)))):
        assert scan.scan(text) == [], name


def test_the_scan_still_catches_what_a_decision_must_never_carry(record):
    from tools.audit import partner_disclosure_scan as scan
    leaky = copy.deepcopy(record)
    leaky["clinical_decisions"][0]["decision"] = "see core/snp_registry.py and rs113993960"
    assert scan.scan(json.dumps(leaky))


def test_a_run_whose_export_fails_still_gets_its_other_records_and_says_why(modeled_total, monkeypatch):
    monkeypatch.setattr(dec, "clinical_decisions", lambda mt: (_ for _ in ()).throw(RuntimeError("boom at /Users/x/genome.vcf")))
    facts = facts_from_run(build="grch37", input_type="chip", pgx_per_gene={"CYP2C19": PM}, modeled_total=modeled_total)
    pa = adapter.build(facts)
    assert pa.export_json is not None and pa.summary is not None and pa.export_v2_json is None
    assert pa.status == "not_computed" and "export v2 not built" in pa.reason and "/Users/x" not in pa.reason


def test_stage_26_writes_the_version_2_record_beside_the_1_1_one_and_git_ignores_it(artifacts, tmp_path):
    import subprocess

    from pipeline.stages import economic_outputs as out
    out._write_partner_files(artifacts, tmp_path)
    assert json.loads((tmp_path / "partner_export_v2.json").read_text())["schema_version"] == px.V2_VERSION
    assert json.loads((tmp_path / "partner_export.json").read_text())["schema_version"] == px.SCHEMA_VERSION
    done = subprocess.run(["git", "check-ignore", "-q", "partner_export_v2.json"], cwd=ROOT)
    assert done.returncode == 0


# ── jobs ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def jobs_server(tmp_path, monkeypatch, record):
    from serve import api, runs

    gates: dict[str, threading.Event] = {}
    outcome: dict[str, str] = {}              # a run's end by id; "*" is every run's end when it has none of its own
    auto = {"release": False}                 # True: no run waits for its gate

    class Fake(runs.Runner):
        """Stands in for `serve.runs.Runner`: the same queue, hooks and states, with a gate for each run instead of a process."""

        def _run(self, run_id: str) -> None:
            with self.store.lock:
                run = self.store.read(run_id)
                if run["state"] != "queued":
                    return
                run.update(state="running", started=runs._now())
                self.store.save(run)
                self.current = run_id
            if not auto["release"]:
                gates.setdefault(run_id, threading.Event()).wait(20)
            with self.store.lock:
                run = self.store.read(run_id)
                state = outcome.get(run_id, outcome.get("*", "succeeded"))
                if state == "succeeded":
                    (self.store.folder(run_id) / "output" / "partner_export_v2.json").write_text(json.dumps(record))
                run.update(state=state, exit_code=0 if state == "succeeded" else 1, finished=runs._now())
                self.store.save(run)
                self.current = None

    monkeypatch.setattr(api, "Runner", Fake)
    srv = api.make_server(runs.RunStore(tmp_path / "runs"), port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    srv.gates, srv.outcome, srv.auto = gates, outcome, auto
    srv.genome = tmp_path / "chip_export.txt"
    srv.genome.write_text("rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAA\n")
    yield srv
    for g in gates.values():
        g.set()
    srv.runner.stop()
    srv.shutdown()
    srv.server_close()


def _req(srv, method, path, body=None, **kw):
    from test_serve import call
    status, headers, raw = call(srv, method, path, body, **kw)
    return status, (json.loads(raw) if raw[:1] in (b"{", b"[") else raw)


def _until(check, seconds=10.0):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        if (got := check()):
            return got
        time.sleep(0.05)
    raise AssertionError("did not happen in time")


def _submit(srv, **body):
    return _req(srv, "POST", "/v2/jobs", {"genome": str(srv.genome), **body})


def test_one_request_queues_a_run_and_the_runner_takes_the_jobs_one_at_a_time_in_order(jobs_server):
    status, first = _submit(jobs_server, label="one")
    assert status == 202 and first["state"] in ("queued", "running") and first["label"] == "one"
    _until(lambda: _req(jobs_server, "GET", f"/v2/jobs/{first['id']}")[1]["state"] == "running")
    ids = [first["id"]] + [_submit(jobs_server, label=n)[1]["id"] for n in ("two", "three")]
    two, three = (_req(jobs_server, "GET", f"/v2/jobs/{i}")[1] for i in ids[1:])
    assert (two["state"], two["position"], three["state"], three["position"]) == ("queued", 1, "queued", 2)
    assert len({r["id"] for r in jobs_server.RequestHandlerClass.store.all()}) == 3                # a job is a run of the folder
    for i in ids:                                                                                 # release them in order
        jobs_server.gates.setdefault(i, threading.Event()).set()
        _until(lambda i=i: _req(jobs_server, "GET", f"/v2/jobs/{i}")[1]["state"] == "succeeded")
    listed = _req(jobs_server, "GET", "/v2/jobs")[1]["jobs"]
    assert [j["id"] for j in listed] == sorted(ids, reverse=True) and {j["state"] for j in listed} == {"succeeded"}
    assert [j["id"] for j in _req(jobs_server, "GET", "/v2/jobs?state=queued")[1]["jobs"]] == []
    assert _req(jobs_server, "GET", "/v2/jobs?state=nonsense")[0] == 400


def test_a_second_request_with_the_same_key_returns_the_first_job_and_queues_nothing(jobs_server):
    status, a = _submit(jobs_server, key="pilot-1")
    status2, b = _submit(jobs_server, key="pilot-1")
    assert (status, status2, a["id"], b["id"]) == (202, 200, a["id"], a["id"]) and a["key"] == "pilot-1"
    assert len(jobs_server.RequestHandlerClass.store.all()) == 1
    assert _submit(jobs_server, key="pilot-2")[1]["id"] != a["id"]


def test_wait_holds_the_request_until_the_job_is_done_and_then_the_record_is_served(jobs_server, record):
    _, job = _submit(jobs_server)
    jid = job["id"]
    assert _req(jobs_server, "GET", f"/v2/analyses/{jid}")[0] == 404                       # not finished: no record is served
    threading.Timer(0.6, jobs_server.gates.setdefault(jid, threading.Event()).set).start()
    started = time.monotonic()
    status, done = _req(jobs_server, "GET", f"/v2/jobs/{jid}?wait=10")
    assert status == 200 and done["state"] == "succeeded" and 0.4 < time.monotonic() - started < 8
    assert done["analysis"] == f"/v2/analyses/{jid}" and done["error"] is None and done["position"] is None
    status, entry = _req(jobs_server, "GET", f"/v2/analyses/{jid}")
    assert status == 200 and entry["record"] == record and entry["run_id"] == jid and entry["schema"] == "/v2/schema"
    assert _req(jobs_server, "GET", "/v2/schema")[1]["title"] == px.V2_VERSION
    listing = _req(jobs_server, "GET", "/v2/analyses")[1]
    assert listing["schema_version"] == px.V2_VERSION and [a["run_id"] for a in listing["analyses"]] == [jid]
    assert _req(jobs_server, "GET", f"/v1/analyses/{jid}")[0] == 404                       # the 1.1 route serves the 1.1 file only
    assert _req(jobs_server, "GET", f"/v2/jobs/{jid}?wait=abc")[0] == 400


def test_a_job_that_failed_says_so_in_one_fixed_sentence_and_serves_no_record(jobs_server):
    _, job = _submit(jobs_server)
    jobs_server.outcome[job["id"]] = "failed"
    jobs_server.gates.setdefault(job["id"], threading.Event()).set()
    done = _until(lambda: (j := _req(jobs_server, "GET", f"/v2/jobs/{job['id']}")[1])["state"] == "failed" and j)
    assert done["analysis"] is None and done["error"] == "the analysis stopped with an error; its log is in the runs folder"
    assert _req(jobs_server, "GET", f"/v2/analyses/{job['id']}")[0] == 404
    listing = _req(jobs_server, "GET", "/v2/analyses")[1]
    assert listing["analyses"] == [] and "did not finish" in listing["not_available"][0]["reason"]


def test_a_queued_job_can_be_canceled_and_a_finished_one_cannot(jobs_server):
    _, a = _submit(jobs_server)
    _until(lambda: _req(jobs_server, "GET", f"/v2/jobs/{a['id']}")[1]["state"] == "running")
    _, b = _submit(jobs_server)
    status, canceled = _req(jobs_server, "DELETE", f"/v2/jobs/{b['id']}")
    assert status == 200 and canceled["state"] == "canceled" and canceled["error"] == "the job was canceled"
    assert _req(jobs_server, "DELETE", f"/v2/jobs/{b['id']}")[0] == 400
    jobs_server.gates.setdefault(a["id"], threading.Event()).set()
    _until(lambda: _req(jobs_server, "GET", f"/v2/jobs/{a['id']}")[1]["state"] == "succeeded")
    assert _req(jobs_server, "DELETE", f"/v2/jobs/{a['id']}")[0] == 400
    assert _req(jobs_server, "DELETE", "/v2/jobs/web-20250101-000000-abcdef")[0] == 404


def test_a_refused_request_leaves_nothing_behind_and_says_why(jobs_server, tmp_path):
    store = jobs_server.RequestHandlerClass.store
    bad = [({}, "genome is required"), ({"genome": "relative/path.txt"}, "full path"), ({"genome": str(tmp_path / "missing.txt")}, "not a file"),
           ({"genome": str(jobs_server.genome), "options": []}, "options must be an object"),
           ({"genome": str(jobs_server.genome), "options": {"no-such-option": 1}}, ""),
           ({"genome": str(jobs_server.genome), "key": "has space"}, "key must be"), ({"genome": str(jobs_server.genome), "label": ""}, "label"),
           ({"genome": str(jobs_server.genome), "files": [{"path": str(jobs_server.genome), "role": "bogus"}]}, "Unknown role"),
           ({"genome": str(jobs_server.genome), "files": "x"}, "files must be")]
    for body, why in bad:
        status, answer = _req(jobs_server, "POST", "/v2/jobs", body)
        assert status == 400 and why in answer["error"], (body, answer)
    assert store.all() == []


def test_a_job_and_its_record_say_nothing_of_the_genomes_file_name_or_path(jobs_server):
    _, job = _submit(jobs_server, label="pilot")
    jobs_server.gates.setdefault(job["id"], threading.Event()).set()
    _until(lambda: _req(jobs_server, "GET", f"/v2/jobs/{job['id']}")[1]["state"] == "succeeded")
    texts = [json.dumps(_req(jobs_server, "GET", p)[1]) for p in (f"/v2/jobs/{job['id']}", "/v2/jobs", f"/v2/analyses/{job['id']}", "/v2/analyses")]
    assert all("chip_export" not in t and str(jobs_server.genome.parent) not in t for t in texts)


def test_a_record_that_fails_the_contract_or_is_the_wrong_version_is_never_served(jobs_server, record):
    _, job = _submit(jobs_server)
    jid = job["id"]
    jobs_server.gates.setdefault(jid, threading.Event()).set()
    _until(lambda: _req(jobs_server, "GET", f"/v2/jobs/{jid}")[1]["state"] == "succeeded")
    path = jobs_server.RequestHandlerClass.store.folder(jid) / "output" / "partner_export_v2.json"
    path.write_text(json.dumps({**record, "price_basis": None}))
    assert _req(jobs_server, "GET", f"/v2/analyses/{jid}")[0] == 404
    assert _req(jobs_server, "GET", f"/v2/jobs/{jid}")[1]["analysis"] is None
    path.write_text(json.dumps({**record, "schema_version": px.SCHEMA_VERSION}))              # a 1.1 label on the 2.0 file
    assert _req(jobs_server, "GET", f"/v2/analyses/{jid}")[0] == 404
    path.write_text("not json")
    assert "not JSON" in _req(jobs_server, "GET", "/v2/analyses")[1]["not_available"][0]["reason"]


def test_every_version_2_route_needs_the_key_and_this_servers_address(jobs_server):
    for method, path in (("POST", "/v2/jobs"), ("GET", "/v2/jobs"), ("GET", "/v2/schema"), ("GET", "/v2/analyses")):
        assert _req(jobs_server, method, path, {} if method == "POST" else None, token=False)[0] == 401
    port = jobs_server.server_address[1]
    assert _req(jobs_server, "GET", "/v2/jobs", host=f"example.com:{port}")[0] == 403


# ── the client ───────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_client_is_one_file_of_the_standard_library_alone():
    tree = ast.parse((ROOT / "serve" / "client.py").read_text())
    imported = {n.names[0].name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import)} | \
               {n.module.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
    import sys
    assert imported <= set(sys.stdlib_module_names) | {"__future__"}, imported


def test_the_client_refuses_any_address_that_is_not_this_machine():
    from serve.client import Client
    for host in ("example.com", "192.168.1.20", "10.0.0.1", "0.0.0.0", "8.8.8.8", "genomelens.example", ""):
        with pytest.raises(ValueError, match="not this machine"):
            Client(8766, "k" * 40, host=host)
    for host in ("127.0.0.1", "localhost", "::1"):
        assert Client(8766, "k" * 40, host=host).base.startswith("http://")
    with pytest.raises(ValueError, match="a key is needed"):
        Client(8766, None)


def test_the_client_runs_a_genome_through_the_queue_and_returns_the_typed_record(jobs_server, record):
    from serve.client import ApiError, Client, JobNotSucceeded
    client = Client(jobs_server.server_address[1], jobs_server.RequestHandlerClass.store.token)
    jobs_server.auto["release"] = True
    got = client.run(jobs_server.genome, key="pilot-7", label="client", timeout=30)
    assert got == record and got["schema_version"] == px.V2_VERSION and got["carrier_decisions"][0]["decision"].startswith("CFTR")
    assert client.submit(jobs_server.genome, key="pilot-7")["state"] == "succeeded"           # the same key: the first job, finished
    assert [j["state"] for j in client.jobs()] == ["succeeded"] and client.jobs("queued") == []
    assert client.analyses()[0]["record"] == record and client.schema()["title"] == px.V2_VERSION
    assert client.openapi()["info"]["version"] == "2.0.0" and "/v2/jobs" in client.openapi()["paths"]
    with pytest.raises(ApiError) as caught:
        client.analysis("web-20250101-000000-abcdef")
    assert caught.value.status == 404
    with pytest.raises(ApiError) as bad:
        client.submit("relative/path")
    assert bad.value.status == 400 and "full path" in bad.value.message
    with pytest.raises(ApiError, match="401"):
        Client(jobs_server.server_address[1], "wrong" * 10).jobs()
    jobs_server.outcome["*"] = "failed"
    with pytest.raises(JobNotSucceeded, match="ended failed") as failed:
        client.run(jobs_server.genome, key="pilot-8", timeout=30)
    assert failed.value.job["state"] == "failed" and failed.value.job["analysis"] is None


def test_the_client_times_out_without_stopping_the_job(jobs_server):
    from serve.client import Client
    client = Client(jobs_server.server_address[1], jobs_server.RequestHandlerClass.store.token, timeout=5)
    job = client.submit(jobs_server.genome)
    with pytest.raises(TimeoutError, match="still queued or running"):
        client.wait(job["id"], timeout=1.5)
    assert client.job(job["id"])["state"] in ("queued", "running")                          # the job goes on


def test_the_client_opens_connections_only_to_127_0_0_1_and_ignores_the_proxy_settings(jobs_server, monkeypatch):
    from serve.client import Client
    monkeypatch.setenv("HTTP_PROXY", "http://127.0.0.1:9")
    monkeypatch.setenv("http_proxy", "http://127.0.0.1:9")
    destinations = []
    real = socket.create_connection

    def spy(address, *a, **k):
        destinations.append(address)
        return real(address, *a, **k)
    monkeypatch.setattr(socket, "create_connection", spy)
    client = Client(jobs_server.server_address[1], jobs_server.RequestHandlerClass.store.token)
    assert client.jobs() == [] and client.schema()["title"] == px.V2_VERSION
    assert destinations and {d[0] for d in destinations} == {"127.0.0.1"} and {d[1] for d in destinations} == {jobs_server.server_address[1]}


def test_the_client_reads_the_key_from_the_runs_folder_and_follows_no_redirect(jobs_server, tmp_path):
    from serve.client import ApiError, Client
    store = jobs_server.RequestHandlerClass.store
    assert Client.from_runs_folder(store.root, jobs_server.server_address[1]).jobs() == []
    with pytest.raises(ValueError, match="no key at"):
        Client.from_runs_folder(tmp_path / "nowhere")

    class Redirect(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(302)
            self.send_header("Location", "http://example.com/steal")
            self.end_headers()

        def log_message(self, *a):
            pass
    redirecting = http.server.HTTPServer(("127.0.0.1", 0), Redirect)
    threading.Thread(target=redirecting.serve_forever, daemon=True).start()
    try:
        with pytest.raises(ApiError) as caught:
            Client(redirecting.server_address[1], "k" * 40).schema()
        assert caught.value.status == 302
    finally:
        redirecting.shutdown()
        redirecting.server_close()


def test_the_package_ships_the_server_and_so_the_client():
    import tomllib
    build = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["genomelens"]["build"]
    assert "serve" in " ".join(build["include"]) and (ROOT / "serve" / "client.py").is_file()


def test_the_committed_synthetic_genome_runs_through_the_client_to_a_version_2_record(tmp_path):
    """The real runner and the real pipeline, no fake: the committed synthetic chip genome (not a person) submitted with the typed
    client, followed to stage 29 of 29, and its version 2.0 record read back, valid, scan-clean and without the file's name."""
    from serve import api, runs
    from serve.client import Client
    from tools.audit import partner_disclosure_scan as scan
    genome = ROOT / "data" / "test_genome.txt"
    srv = api.make_server(runs.RunStore(tmp_path / "runs"), port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        client = Client(srv.server_address[1], srv.RequestHandlerClass.store.token)
        job = client.submit(genome, label="synthetic", key="e2e")
        assert job["state"] in ("queued", "running") and job["key"] == "e2e"
        done = client.wait(job["id"], timeout=900)
        assert done["state"] == "succeeded" and done["progress"]["stage"] == done["progress"]["of"] == 29, done
        assert done["analysis"] == f"/v2/analyses/{job['id']}" and done["position"] is None and done["error"] is None
        entry = client.analysis(job["id"])
        record = entry["record"]
        assert px.validate(copy.deepcopy(record))["schema_version"] == px.V2_VERSION and entry["run_id"] == job["id"]
        assert record["pathways"] and record["callability"]["by_module"] and record["carrier_screen"]["a_negative_is_not_an_all_clear"]
        assert scan.scan(json.dumps(record)) == [] and genome.name not in json.dumps(entry) and not _RSID.search(json.dumps(record))
        output = srv.RequestHandlerClass.store.folder(job["id"]) / "output"
        assert json.loads((output / "partner_export.json").read_text())["schema_version"] == px.SCHEMA_VERSION      # 1.1 is still written
        assert json.loads((output / "partner_export_v2.json").read_text()) == record
    finally:
        srv.runner.stop()
        srv.shutdown()
        srv.server_close()
