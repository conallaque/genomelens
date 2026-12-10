# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The cohort dashboard of a batch (`serve/cohort_dashboard.py`; `genomelens batch` writes it beside `partner_batch.json`), tested on SYNTHETIC records (made up here, or the committed synthetic cohort).

What is pinned: the dashboard holds counts, shares and quartiles of the batch's partner records and nothing that says which genome is which (no label, run, line, file name, path or hash, no free text a record
carries, no extreme value, no total across decisions); a count below the threshold is never shown as a number, a count that leaves fewer than the threshold outside it reads "all but fewer than", and no
hidden count can be found by subtraction (a property test over random distributions); a decision that comes up in fewer genomes than the threshold is not listed; quartiles need 10 values and a median
alone 5; a batch with fewer analyses than the threshold is not described; the page escapes what it quotes and loads nothing; the files are written through the emission boundary; and `genomelens batch`
writes them at its end, leaves them out with `--no-dashboard`, and keeps its outcome when making them fails.
"""
from __future__ import annotations

import json
import random
import re
from pathlib import Path

import pytest
from test_serve_batch import (  # noqa: F401  (fixtures and helpers of the batch tests)
    _boundary_state,
    _manifest,
    _result,
    fake_analysis,
    valid_record,
)

from core import artifact_emission as ae
from serve import batch
from serve import cohort_dashboard as cd

ROOT = Path(__file__).resolve().parents[2]
K = 5


# ── synthetic records ─────────────────────────────────────────────────────────

def record(status="success", source="wgs_all_sites", build="GRCh38", decisions=(), modules=None, carrier=None, version="genomelens_partner_v1.1", carrier_screen=None):
    """A partner record's shape with the fields the dashboard reads, and the free text it must not read made of a canary."""
    out = {"schema_version": version,
           "analysis": {"study_id": "CANARY-STUDY", "status": status, "source_type": source, "genome_build": build, "status_reason": "CANARY-REASON in a gene"},
           "callability": {"basis": "CANARY-BASIS", "by_module": modules or {}},
           "pathways": [{"decision": d, "mechanism": "pharmacogenomic", "economic_state": state, "expected_present_value": epv, "blocked_by": "CANARY-BLOCKED", "unlocked_by": "CANARY-UNLOCK"}
                        for d, state, epv in decisions]}
    if carrier is not None:
        out["carrier_decisions"] = [{"decision": d, "mechanism": "reproductive", "carrier_state": s, "economic_state": "unpriced"} for d, s in carrier]
    if carrier_screen is not None:
        out["carrier_screen"] = {"panel_fraction_read": carrier_screen}
    return out


def batch_of(records, state="finished", failed=0):
    entries = [{"line": i + 1, "label": f"CANARY-LABEL-{i}", "run_id": f"web-20261128-0000{i:02d}-aaaaaa", "state": "succeeded", "exit_code": 0, "record": r} for i, r in enumerate(records)]
    entries += [{"line": 100 + i, "label": f"CANARY-FAILED-{i}", "run_id": f"web-20261128-9999{i:02d}-bbbbbb", "state": "failed", "error": "the run did not finish (CANARY-PATH /Users/x/genome.vcf.gz)"} for i in range(failed)]
    return {"batch_version": "genomelens_partner_batch_v1.0", "batch_id": "batch-CANARY-ID", "state": state, "contract": "genomelens_partner_v1", "schema_version": "genomelens_partner_v1.1",
            "code_version": "abc1234", "manifest_sha256": "CANARYHASH" + "f" * 54, "entries": entries}


def module(fraction=1.0, resolved=True):
    return {"snp_callable_fraction": fraction, "structurally_resolved": resolved}


def twelve():
    """Twelve analyses: ten succeeded and two partial, eight WGS and four arrays; CYP2C19 / clopidogrel in seven, DPYD in six, HLA in two."""
    recs = []
    for i in range(12):
        decisions = []
        if i < 7:
            decisions.append(("CYP2C19 / clopidogrel", "conditional" if i < 5 else "evidence_qualified", None if i < 5 else 100.0 + i))
        if 3 <= i < 9:
            decisions.append(("DPYD / fluoropyrimidines", "evidence_qualified", 10.0 * i))
        if i in (0, 11):
            decisions.append(("HLA-B*57:01 / abacavir", "conditional", None))
        recs.append(record(status="success" if i < 10 else "partial", source="wgs_all_sites" if i < 8 else "array", decisions=decisions,
                           modules={"CYP2C19": module(0.9 + i / 200), "CYP2D6": module(0.7 + i / 100, resolved=i % 2 == 0), **({"TPMT": module()} if i < 3 else {})},
                           carrier_screen=0.8 + i / 100))
    return recs


# ── the rule for a count ──────────────────────────────────────────────────────

@pytest.mark.parametrize("count, total, shown", [
    (0, 30, {"genomes": 0}), (30, 30, {"genomes": 30}), (12, 30, {"genomes": 12}), (5, 30, {"genomes": 5}), (25, 30, {"genomes": 25}),
    (4, 30, {"genomes": None, "text": "fewer than 5"}), (1, 30, {"genomes": None, "text": "fewer than 5"}),
    (26, 30, {"genomes": None, "text": "all but fewer than 5"}), (29, 30, {"genomes": None, "text": "all but fewer than 5"}), (28, 28, {"genomes": 28})])
def test_a_count_is_a_number_only_when_neither_it_nor_what_is_left_outside_it_is_small(count, total, shown):
    assert cd.cell(count, total, K) == shown


def test_the_threshold_is_the_one_asked_for_and_never_below_the_floor():
    assert cd.cell(6, 30, 7) == {"genomes": None, "text": "fewer than 7"}
    assert cd.summarize(batch_of(twelve()), 7)["min_cell"] == 7
    for bad in (2, 1, 0, -5):
        with pytest.raises(ValueError, match="at least 3"):
            cd.summarize(batch_of(twelve()), bad)
    assert cd.summarize(batch_of(twelve()), 3)["min_cell"] == 3


@pytest.mark.parametrize("values, total, rows", [
    (["success"] * 27 + ["partial"] * 2 + ["failed"], 30, [{"value": "success", "genomes": None, "text": "all but fewer than 5"}, {"value": "other", "genomes": None, "text": "fewer than 5"}]),
    (["a"] * 20 + ["b"] * 7 + ["c"] * 3, 30, [{"value": "a", "genomes": 20}, {"value": "other", "genomes": 10}]),         # the next smallest joins "other" so 3 cannot be found as 30 - 27
    (["a"] * 20 + ["b"] * 7 + ["c"] * 2 + ["d"], 30, [{"value": "a", "genomes": 20}, {"value": "other", "genomes": 10}]),
    (["a"] * 10 + ["b"] * 10, 20, [{"value": "a", "genomes": 10}, {"value": "b", "genomes": 10}]),
    (["a"] * 10 + ["b"] * 9 + ["c"], 20, [{"value": "a", "genomes": 10}, {"value": "other", "genomes": 10}]),
    (["a"] * 2 + ["b"] * 2 + ["c"] * 2 + ["d"] * 2, 8, [{"value": "other", "genomes": 8}]),
    (["a"] * 30, 30, [{"value": "a", "genomes": 30}]),
    (["a"] * 3 + ["b"], 4, [{"value": "all categories", "genomes": None, "text": "fewer than 5 in each"}]),
    ([], 30, []), ([None, ""], 30, [])])
def test_a_distribution_merges_the_small_categories_so_that_no_hidden_count_can_be_found_by_subtraction(values, total, rows):
    assert cd.distribution(values, K, total) == rows


def test_in_no_distribution_can_a_small_count_be_read_or_derived():
    """Random distributions: every number shown passes the rule for a count, a number named "other" is at least the threshold, and a lone hidden cell never sits beside exact ones (it would be the total minus them)."""
    rng = random.Random(20261128)
    for _ in range(3000):
        k = rng.choice((3, 5, 7, 11))
        counts = [rng.choice((0, 1, 2, 3, 4, 5, 6, 8, 12, 25, 40)) for _ in range(rng.randint(1, 6))]
        values = [f"c{i}" for i, c in enumerate(counts) for _ in range(c)]
        total = len(values) + rng.choice((0, 0, 0, 1, 3, 9))
        rows = cd.distribution(values, k, total)
        exact = [r["genomes"] for r in rows if r["genomes"] is not None]
        hidden = [r for r in rows if r["genomes"] is None]
        for c in exact:
            assert c == 0 or c == total or (k <= c <= total - k), (counts, k, total, rows)
        for r in rows:
            if r["value"] == "other" and r["genomes"] is not None:
                assert r["genomes"] >= k, (counts, k, total, rows)
            assert r["value"] in ("other", "all categories") or r["genomes"] is None or r["genomes"] >= k, (counts, k, total, rows)       # no small category is named
        assert not (len(hidden) == 1 and exact), (counts, k, total, rows)
        assert sum(exact) <= total


# ── quartiles ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("n, expected", [(0, None), (4, None), (5, {"median": 3.0}), (9, {"median": 5.0}), (10, {"median": 5.5, "p25": 3.25, "p75": 7.75}), (11, {"median": 6.0, "p25": 3.5, "p75": 8.5})])
def test_a_median_needs_the_threshold_and_quartiles_need_ten_values_and_there_is_no_extreme_or_count(n, expected):
    out = cd.quantiles([float(i + 1) for i in range(n)], K)
    assert out == expected
    assert out is None or not ({"min", "max", "n"} & set(out))


def test_quantiles_ignore_what_is_not_a_number():
    assert cd.quantiles([1.0, True, None, "x", 2.0, 3.0, 4.0, 5.0], K) == {"median": 3.0}


# ── the summary ───────────────────────────────────────────────────────────────

def test_the_summary_of_a_cohort_counts_what_the_records_hold():
    s = cd.summarize(batch_of(twelve(), failed=2))
    assert s["batch"] == {"genomes": 14, "analyses": 12, "without_analysis": 2, "state": "finished", "contract": "genomelens_partner_v1", "schema_version": "genomelens_partner_v1.1", "code_version": "abc1234"}
    assert s["described"] is True and "too_small" not in s
    hidden_success = [{"value": "success", "genomes": None, "text": "all but fewer than 5"}, {"value": "other", "genomes": None, "text": "fewer than 5"}]
    assert s["analysis"]["status"] == hidden_success                                            # ten of twelve succeeded: the two others are not a number
    assert s["analysis"]["source"] == [{"value": "wgs_all_sites / GRCh38", "genomes": None, "text": "all but fewer than 5"}, {"value": "other", "genomes": None, "text": "fewer than 5"}]
    pathways = s["pathways"]
    names = [r["decision"] for r in pathways["listed"]]
    assert names == ["CYP2C19 / clopidogrel", "DPYD / fluoropyrimidines"] and pathways["unlisted_decisions"] == 1                   # HLA comes up in two genomes: not listed
    clop = pathways["listed"][0]
    assert clop["genomes"] == {"genomes": 7} and clop["mechanism"] == "pharmacogenomic"
    assert clop["states"] == [{"value": "conditional", "genomes": None, "text": "5 or more"}, {"value": "other", "genomes": None, "text": "fewer than 5"}]
    assert "expected_present_value" not in clop                                                 # two genomes have a qualified value: fewer than 5, so no value at all
    dpyd = pathways["listed"][1]
    assert dpyd["genomes"] == {"genomes": 6} and dpyd["states"] == [{"value": "evidence_qualified", "genomes": 6}] and dpyd["expected_present_value"] == {"median": 55.0}


def test_a_decisions_values_get_a_median_only_with_enough_qualified_genomes():
    recs = [record(decisions=[("D / x", "evidence_qualified", 100.0 + i)]) for i in range(12)]
    row = cd.summarize(batch_of(recs))["pathways"]["listed"][0]
    assert row["expected_present_value"] == {"median": 105.5, "p25": 102.75, "p75": 108.25} and row["genomes"] == {"genomes": 12}
    few = [record(decisions=[("D / x", "evidence_qualified" if i < 4 else "conditional", 100.0 if i < 4 else None)]) for i in range(12)]
    assert "expected_present_value" not in cd.summarize(batch_of(few))["pathways"]["listed"][0]


def test_the_callability_of_each_panel_is_a_median_and_the_counts_follow_the_rule():
    s = cd.summarize(batch_of(twelve()))
    rows = {r["module"]: r for r in s["callability"]}
    assert set(rows) == {"CYP2C19", "CYP2D6"}                                                  # TPMT is in three records: below the threshold, not listed
    assert rows["CYP2D6"]["genomes"] == {"genomes": 12} and rows["CYP2D6"]["structurally_resolved"] == {"genomes": 6}
    assert rows["CYP2C19"]["snp_callable_fraction"] == {"median": 0.9275, "p25": 0.91375, "p75": 0.94125}


def test_a_count_of_genomes_with_a_panel_is_hidden_when_it_leaves_a_small_remainder():
    recs = [record(modules={"CYP2C19": module()}) for _ in range(28)] + [record(modules={}) for _ in range(2)]
    row = cd.summarize(batch_of(recs))["callability"][0]
    assert row["genomes"] == {"genomes": None, "text": "all but fewer than 5"}


def test_carrier_decisions_count_carrier_states_and_the_screen_is_a_median():
    recs = [record(carrier=[("ATP7B / partner carrier testing", "carrier" if i < 7 else "not_carrier")], carrier_screen=0.8, version="genomelens_partner_v2.0") for i in range(12)]
    s = cd.summarize(batch_of(recs))
    row = s["carrier_decisions"]["listed"][0]
    assert row["decision"] == "ATP7B / partner carrier testing" and row["genomes"] == {"genomes": 12}
    assert {r["value"]: r["genomes"] for r in row["states"]} == {"carrier": 7, "not_carrier": 5}
    assert s["carrier_screen_panel_fraction_read"] == {"median": 0.8, "p25": 0.8, "p75": 0.8}


def test_a_batch_with_fewer_analyses_than_the_threshold_is_not_described():
    s = cd.summarize(batch_of(twelve()[:4], failed=3))
    assert s["described"] is False and "too few to describe" in s["too_small"]
    assert not ({"analysis", "callability", "pathways"} & set(s)) and s["batch"]["analyses"] == 4 and s["batch"]["genomes"] == 7
    page = cd.render_html(s)
    assert "too few to describe" in page and "<table" not in page


def test_the_summary_does_not_depend_on_the_order_of_the_batch():
    base = batch_of(twelve())
    shuffled = dict(base, entries=list(reversed(base["entries"])))
    assert cd.summarize(base) == cd.summarize(shuffled)


# ── what is never in it ───────────────────────────────────────────────────────

def test_no_label_run_line_path_hash_or_free_text_is_in_the_summary_or_the_page():
    s = cd.summarize(batch_of(twelve(), failed=2))
    text = json.dumps(s) + cd.render_html(s)
    for canary in ("CANARY", "batch-CANARY-ID", "web-2026", "/Users", ".vcf", "manifest"):
        assert canary not in text, canary
    assert not ({"entries", "label", "labels", "run_id", "runs", "line", "manifest_sha256", "batch_id", "error", "errors"} & set(json.dumps(s).replace('"', " ").replace(":", " ").split()))
    assert set(s) <= {"dashboard_version", "min_cell", "reading", "batch", "described", "too_small", "analysis", "callability", "pathways", "clinical_decisions", "carrier_decisions", "carrier_screen_panel_fraction_read"}


def test_the_committed_synthetic_cohort_gives_a_dashboard_that_follows_every_rule():
    import contextlib
    import io

    from econ.audit import cohort_pilot as cp
    from econ.partner import partner_export as px
    from tools.synthetic_cohort import build_cohort
    records = []
    for spec, data in build_cohort():
        with contextlib.redirect_stdout(io.StringIO()):
            records.append(px.validate(px.genome_export(cp.analyze_genome(spec, data))))
    s = cd.summarize(batch_of(records))
    assert s["described"] and s["batch"]["analyses"] == len(records) == 30
    text = json.dumps(s) + cd.render_html(s)
    assert "CANARY" not in text and "SYN-0" not in text                                       # no study id of a synthetic genome
    n = len(records)

    def exact_numbers(node):
        if isinstance(node, dict):
            if "genomes" in node and isinstance(node["genomes"], int):
                yield node["genomes"]
            for value in node.values():
                yield from exact_numbers(value)
        elif isinstance(node, list):
            for value in node:
                yield from exact_numbers(value)
    for c in exact_numbers(s):
        assert c in (0, n) or (K <= c <= n - K) or c == s["batch"]["genomes"], c


# ── the page ──────────────────────────────────────────────────────────────────

def test_the_page_quotes_with_escapes_and_loads_nothing():
    recs = [record(decisions=[("<script>alert(1)</script> & \"x\"", "conditional", None)]) for _ in range(6)]
    page = cd.render_html(cd.summarize(batch_of(recs)))
    assert "<script" not in page.lower() and "&lt;script&gt;alert(1)&lt;/script&gt; &amp; &quot;x&quot;" in page
    assert not re.search(r"(src|href)\s*=|https?://|@import|url\(", page)
    assert page.startswith("<!doctype html>") and "<title>Cohort dashboard</title>" in page


def test_the_page_says_how_to_read_it_and_that_dollar_figures_are_estimates_not_added():
    page = cd.render_html(cd.summarize(batch_of(twelve())))
    assert "fewer than 5" in page and "all but fewer than 5" in page and "Dollar figures are the model's estimates" in page and "not added across decisions" in page
    assert "Expected present value (model estimate)" in page


# ── writing ───────────────────────────────────────────────────────────────────

def test_the_files_are_written_through_the_boundary_as_genome_derived_under_a_private_root(tmp_path):
    ae.reset()
    root = tmp_path / "runs"
    ae.establish(established_by="test", private_roots=(root,), classification=ae.DataClassification.UNKNOWN)
    folder = root / "batches" / "b"
    folder.mkdir(parents=True)
    page, data = cd.write_dashboard(folder, cd.summarize(batch_of(twelve())))
    assert json.loads(data.read_text())["dashboard_version"] == cd.VERSION and page.read_text().startswith("<!doctype html>")
    assert {r.writer_id for r in ae.emission_records()} == {cd.WRITER_ID}
    assert {(r.trust, r.classification) for r in ae.emission_records()} == {("DECLARED_PRIVATE_ROOT", "UNKNOWN")}      # written as genome-derived, under a root declared private
    ae.reset()


def test_the_emission_audit_counts_the_writer_as_governed_and_finds_no_other_write_site():
    sites = ae.discover_write_sites(ROOT)
    assert {(s["func"], s["call"]) for s in sites["governed"] if s["file"] == "serve/cohort_dashboard.py"} == {("write_dashboard", "emit_text")}
    assert not [s for s in sites["bypasses"] + sites["excluded"] if s["file"] == "serve/cohort_dashboard.py"]


def test_the_command_writes_a_dashboard_beside_a_batch_result_or_where_it_is_told(tmp_path, capsys):
    ae.reset()
    folder = tmp_path / "runs" / "batches" / "b"
    folder.mkdir(parents=True)
    result = folder / "partner_batch.json"
    result.write_text(json.dumps(batch_of(twelve())))
    assert cd.main([str(result)]) == 0
    assert (folder / "dashboard.html").is_file() and (folder / "dashboard.json").is_file() and "cohort dashboard:" in capsys.readouterr().out
    ae.reset()
    out = tmp_path / "shared"
    assert cd.main([str(result), "--out", str(out), "--min-cell", "7"]) == 0
    assert json.loads((out / "dashboard.json").read_text())["min_cell"] == 7
    ae.reset()


@pytest.mark.parametrize("args, message", [(["--min-cell", "2"], "min_cell must be at least 3"), ([], "Expecting value")])
def test_the_command_refuses_a_threshold_below_the_floor_and_a_file_that_is_not_json(tmp_path, capsys, args, message):
    ae.reset()
    result = tmp_path / "partner_batch.json"
    result.write_text(json.dumps(batch_of(twelve())) if args else "not json")
    assert cd.main([str(result), *args]) == 2 and message in capsys.readouterr().err
    assert not list(tmp_path.glob("dashboard.*"))
    ae.reset()


# ── `genomelens batch` ────────────────────────────────────────────────────────

def five_genomes(directory, n=5):
    for i in range(n):
        (directory / f"ok{i}.txt").write_text("ok")
    return "".join(f"CANARY-LABEL-{i}\t{directory / f'ok{i}.txt'}\n" for i in range(n))


def test_a_batch_writes_the_dashboard_beside_its_result_and_it_holds_no_genome(tmp_path, fake_analysis, capsys):  # noqa: F811
    runs_dir = tmp_path / "runs"
    assert batch.main([str(_manifest(tmp_path, five_genomes(fake_analysis))), "--runs-dir", str(runs_dir)]) == 0
    folder = next((runs_dir / "batches").iterdir())
    summary = json.loads((folder / "dashboard.json").read_text())
    assert summary["batch"]["analyses"] == 5 and summary["described"] is True and cd.summarize(_result(runs_dir)) == summary
    page = (folder / "dashboard.html").read_text()
    text = json.dumps(summary) + page
    assert "CANARY" not in text and "ok0.txt" not in text and str(fake_analysis) not in text and _result(runs_dir)["batch_id"] not in text
    assert f"cohort dashboard: {folder / 'dashboard.html'}" in capsys.readouterr().out
    assert oct(folder.stat().st_mode & 0o777) == "0o700"


def test_a_batch_can_leave_the_dashboard_out(tmp_path, fake_analysis):  # noqa: F811
    runs_dir = tmp_path / "runs"
    assert batch.main([str(_manifest(tmp_path, five_genomes(fake_analysis))), "--runs-dir", str(runs_dir), "--no-dashboard"]) == 0
    assert not list((runs_dir / "batches").glob("*/dashboard.*")) and len(list((runs_dir / "batches").glob("*/partner_batch.json"))) == 1


def test_a_batch_with_one_genome_says_the_cohort_is_too_small_and_a_batch_with_no_record_writes_none(tmp_path, fake_analysis):  # noqa: F811
    runs_dir = tmp_path / "runs"
    assert batch.main([str(_manifest(tmp_path, f"{fake_analysis / 'ok.txt'}\n")), "--runs-dir", str(runs_dir)]) == 0
    assert json.loads(next((runs_dir / "batches").glob("*/dashboard.json")).read_text())["described"] is False
    other = tmp_path / "other"
    assert batch.main([str(_manifest(tmp_path, f"{fake_analysis / 'fail.txt'}\n")), "--runs-dir", str(other)]) == 1
    assert not list((other / "batches").glob("*/dashboard.*"))


def test_a_defect_in_making_the_dashboard_is_said_and_does_not_change_the_batchs_outcome(tmp_path, fake_analysis, monkeypatch, capsys):  # noqa: F811
    def broken(*_a, **_k):
        raise ValueError("a defect")
    monkeypatch.setattr(cd, "summarize", broken)
    runs_dir = tmp_path / "runs"
    assert batch.main([str(_manifest(tmp_path, f"{fake_analysis / 'ok.txt'}\n")), "--runs-dir", str(runs_dir)]) == 0
    assert "no cohort dashboard: ValueError: a defect" in capsys.readouterr().out and not list((runs_dir / "batches").glob("*/dashboard.*"))
    assert _result(runs_dir)["state"] == "finished"
