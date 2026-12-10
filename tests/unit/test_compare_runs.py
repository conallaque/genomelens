# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Comparing two runs of the local runs folder (`serve/compare.py`, `GET /api/compare/<a>/<b>` in `tools/run/web.py`), tested on SYNTHETIC runs (made up here; no genome, nothing real).

What is pinned: what about two runs can explain a difference is listed with what it can change (the genome file, the program's build, the ClinVar release, another reference table, an option), and
when nothing differs yet the results do, that is said; the headline figures and counts sit side by side as the records state them; a finding that is new, gone or changed is found by its own
identity, with the fields that matter named and the rest counted; every other difference is grouped and counted with a few examples; a record that is missing or unreadable is said, not guessed;
the comparison answers only for runs that finished with results, never for one run twice; it writes nothing and carries no file path and no file hash; the product module never imports `tools/`;
and the route needs the page's key like every other.
"""
from __future__ import annotations

import ast
import json
import os
import threading
from pathlib import Path

import pytest
from test_local_web import as_json, call

from serve import compare
from serve.runs import InputError, RunStore
from tools.run import web

ROOT = Path(__file__).resolve().parents[2]
HTTP_DATE = "Mon, 16 Nov 2026 21:45:31 GMT"


# ── synthetic runs ────────────────────────────────────────────────────────────

def finding(fid, name=None, **fields):
    return {"finding_id": fid, "display_name": name or fid, "gene": fid.split("-")[0], "category": "Cardiology", "evidence_confidence": "moderate",
            "health_economic_value": 100.0, "intervention_cost": 20.0, "action_summary": "screen", **fields}


def econ(findings, *, qualified=0.0, assumption=100.0, build="GENOMELENS-BUILD: aaaa1111", refs=None, unpriced=(), currency="USD"):
    return {"metadata": {"build_id": build, "currency": currency},
            "modeled_total": {"reference_versions": refs if refs is not None else {"clinvar": {"grch38": {"source_last_modified": HTTP_DATE}},
                                                                                     "us_life_table": {"data_year": ["2015"]}}},
            "qualified_economics": {"headline": {"evidence_qualified_total": qualified, "assumption_driven_total": assumption}},
            "findings": list(findings), "unpriced_findings": [{"name": n} for n in unpriced]}


def tier1(**fields):
    return {"report_version": "6.23.0", "file_hash": "h-same", "qc_grade": "Excellent", "total_matched": 570, "apoe_genotype": "E3/E3", "y_haplogroup": "Unknown",
            "mt_haplogroup": "Unknown", "variants": [{"rsid": "rs1", "g": "AA"}], **fields}


def make_run(store, *, records=None, options=None, inputs=None, state="succeeded", has_tier1=True):
    run = store.create()
    out = store.folder(run["id"]) / "output"
    for name, content in (records or {}).items():
        if content is not None:
            (out / name).write_text(content if isinstance(content, str) else json.dumps(content))
    if has_tier1 and "tier1_results.json" not in (records or {}):
        (out / "tier1_results.json").write_text(json.dumps(tier1()))
    run.update(state=state, finished="2026-11-27T10:00:00", options=options or {},
               inputs=inputs or {"genome.vcf.gz": {"role": "dna_file", "source": "path", "path": "/Users/someone/private/genome.vcf.gz"}})
    store.save(run)
    return run["id"]


def standard(findings=None, **kw):
    return {"economics-payload.json": econ(findings if findings is not None else [finding("F-1"), finding("F-2")], **kw), "tier1_results.json": tier1(),
            "variant_watch.json": {"clinvar": {"source_last_modified": HTTP_DATE}}}


@pytest.fixture
def store(tmp_path):
    return RunStore(tmp_path / "runs")


def pair(store, before=None, after=None, **kw):
    return make_run(store, records=before or standard(), **kw), make_run(store, records=after or standard(), **kw)


# ── nothing differs ───────────────────────────────────────────────────────────

def test_two_runs_that_agree_say_nothing_differs(store):
    a, b = pair(store)
    result = compare.compare_runs(store, a, b)
    assert result["differences"] == 0 and result["why"] == [] and result["same_genome"] is True
    assert result["summary"] == ["Both runs read the same genome file.", "Nothing in the compared records differs."]
    assert result["findings"]["counts"] == {"added": 0, "removed": 0, "changed": 0} and result["other"] == {"groups": [], "more_groups": 0, "total": 0}
    assert result["notes"] == [] and all(row["changed"] is False for row in result["headline"])


def test_results_that_differ_with_nothing_recorded_to_explain_them_are_called_out(store):
    a, b = pair(store, before=standard([finding("F-1")]), after=standard([finding("F-1", health_economic_value=250.0)]))
    result = compare.compare_runs(store, a, b)
    assert result["why"] == [] and result["same_genome"] is True
    assert compare._NO_CONTEXT in result["summary"] and "worth reporting" in compare._NO_CONTEXT


# ── what can explain a difference ─────────────────────────────────────────────

def test_a_different_program_build_is_listed_with_its_report_format_and_what_it_can_change(store):
    a, b = pair(store, before=standard(build="GENOMELENS-BUILD: aaaa1111"), after=standard(build="GENOMELENS-BUILD: bbbb2222"))
    (item,) = compare.compare_runs(store, a, b)["why"]
    assert item == {"key": "program", "label": "Program version", "a": "aaaa1111 (report format 6.23.0)", "b": "bbbb2222 (report format 6.23.0)", "effect": compare._PROGRAM}


def test_the_same_commit_with_uncommitted_changes_at_two_moments_says_the_code_may_differ_and_is_not_called_a_new_version(store):
    a, b = pair(store, before=standard(build="GENOMELENS-BUILD: df068728+dirty 2026-11-28T00:46:35-05:00"), after=standard(build="GENOMELENS-BUILD: df068728+dirty 2026-11-28T00:46:50-05:00"))
    (item,) = compare.compare_runs(store, a, b)["why"]
    assert item == {"key": "program", "label": "Program version", "a": "df068728 with uncommitted changes", "b": "df068728 with uncommitted changes", "effect": compare._UNCOMMITTED}
    assert "may not have run the same code" in item["effect"]
    lines = compare.compare_runs(store, a, b)["summary"]
    assert "Program version: df068728 with uncommitted changes in both runs, but they may not have run the same code." in lines
    assert "1 field differs in all." in lines                                                   # the build stamp, which holds the time of the uncommitted checkout


def test_the_same_dirty_build_stamp_is_one_build_and_a_clean_build_beside_a_dirty_one_of_the_same_commit_is_listed(store):
    same = "GENOMELENS-BUILD: df068728+dirty 2026-11-28T00:46:35-05:00"
    a, b = pair(store, before=standard(build=same), after=standard(build=same))
    assert compare.compare_runs(store, a, b)["why"] == []
    a, b = pair(store, before=standard(build="GENOMELENS-BUILD: df068728"), after=standard(build=same))
    (item,) = compare.compare_runs(store, a, b)["why"]
    assert (item["a"], item["b"], item["effect"]) == ("df068728", "df068728 with uncommitted changes", compare._UNCOMMITTED)


def test_different_commits_are_a_new_program_whether_or_not_a_checkout_was_clean(store):
    a, b = pair(store, before=standard(build="GENOMELENS-BUILD: df068728+dirty 2026-11-28T00:46:35-05:00"), after=standard(build="GENOMELENS-BUILD: bd5998b3"))
    (item,) = compare.compare_runs(store, a, b)["why"]
    assert (item["a"], item["b"], item["effect"]) == ("df068728 with uncommitted changes (report format 6.23.0)", "bd5998b3 (report format 6.23.0)", compare._PROGRAM)


def test_the_manifest_names_the_build_in_preference_to_the_economics_record(store):
    a = make_run(store, records={**standard(), "run_manifest.json": {"build": "GENOMELENS-BUILD: cccc3333", "report_version": "7.0.0"}})
    b = make_run(store, records=standard())
    digest = compare.compare_runs(store, a, b)
    assert digest["a"]["build"] == "cccc3333" and digest["b"]["build"] == "aaaa1111" and digest["a"]["report_version"] == "6.23.0"


def test_a_newer_clinvar_release_is_listed_as_a_date(store):
    newer = {**standard(), "variant_watch.json": {"clinvar": {"source_last_modified": "Mon, 30 Nov 2026 08:00:00 GMT"}}}
    a, b = pair(store, after=newer)
    (item,) = compare.compare_runs(store, a, b)["why"]
    assert (item["key"], item["a"], item["b"], item["effect"]) == ("clinvar", "Nov 16, 2026", "Nov 30, 2026", compare._CLINVAR)


def test_clinvar_falls_back_to_the_release_the_economics_record_names(store):
    no_watch = {k: v for k, v in standard().items() if k != "variant_watch.json"}
    a, b = pair(store, before=no_watch, after={**no_watch, "economics-payload.json": econ([finding("F-1"), finding("F-2")], refs={
        "clinvar": {"grch38": {"source_last_modified": "Mon, 07 Dec 2026 08:00:00 GMT"}}, "us_life_table": {"data_year": ["2015"]}})})
    result = compare.compare_runs(store, a, b)
    assert [(i["key"], i["a"], i["b"]) for i in result["why"]] == [("clinvar", "Nov 16, 2026", "Dec 7, 2026")]


def test_another_reference_table_that_changed_is_named_with_its_year_or_date(store):
    refs_b = {"clinvar": {"grch38": {"source_last_modified": HTTP_DATE}}, "us_life_table": {"data_year": ["2023"]}, "cpic_cc0": {"date_accessed": "2026-10-12"}}
    a, b = pair(store, after=standard(refs=refs_b))
    items = {i["key"]: i for i in compare.compare_runs(store, a, b)["why"]}
    assert set(items) == {"reference:us_life_table", "reference:cpic_cc0"}
    assert (items["reference:us_life_table"]["label"], items["reference:us_life_table"]["a"], items["reference:us_life_table"]["b"]) == ("US life table", "2015", "2023")
    assert (items["reference:cpic_cc0"]["a"], items["reference:cpic_cc0"]["b"]) == ("not recorded", "Oct 12, 2026")


def test_a_reference_table_that_changed_under_the_same_year_says_which_file(store):
    refs_a = {"us_life_table": {"data_year": ["2015"], "sha256": "aaaaaaaa11111111"}}
    refs_b = {"us_life_table": {"data_year": ["2015"], "sha256": "bbbbbbbb22222222"}}
    a, b = pair(store, standard(refs=refs_a), standard(refs=refs_b))
    (item,) = compare.compare_runs(store, a, b)["why"]
    assert (item["a"], item["b"]) == ("2015 (checksum aaaaaaaa)", "2015 (checksum bbbbbbbb)")


def test_a_changed_option_is_listed_by_its_form_label_in_the_forms_order_with_what_it_can_change(store):
    a, b = pair(store, options={"age": 45, "report_mode": "summary", "seed": 1, "weird_option": "a"})
    store.save({**store.read(b), "options": {"age": "50", "report_mode": "summary", "seed": 2, "weird_option": "b", "sex": "male"}})
    items = compare.compare_runs(store, a, b)["why"]
    assert [(i["key"], i["label"], i["a"], i["b"]) for i in items] == [
        ("option:age", "Age", 45, "50"), ("option:sex", "Sex", None, "male"), ("option:seed", "Random seed", 1, 2), ("option:weird_option", "weird_option", "a", "b")]
    assert items[0]["effect"] == compare._AGE_SEX and items[2]["effect"] == compare._OPTION_EFFECTS["seed"] and items[3]["effect"] == ""


@pytest.mark.parametrize("before, after, same", [
    (None, None, True), ("", None, True), (False, None, True), ([], None, True), (45, "45", True), (45.0, 45, True), (["a", "b"], ("a", "b"), True), (" x ", "x", True),
    (45, 46, False), (None, 0, False), ("a", "b", False), (["a"], ["a", "b"], False), (True, None, False)])
def test_options_are_equal_when_nothing_is_set_or_a_number_and_its_text_agree(before, after, same):
    assert (compare._norm(before) == compare._norm(after)) is same


def test_a_different_genome_file_is_said_and_the_hash_itself_is_never_returned(store):
    a = make_run(store, records={**standard(), "tier1_results.json": tier1(file_hash="SECRET-HASH-1")}, inputs={"mine.vcf.gz": {"role": "dna_file"}})
    b = make_run(store, records={**standard(), "tier1_results.json": tier1(file_hash="SECRET-HASH-2")}, inputs={"other.vcf.gz": {"role": "dna_file"}})
    result = compare.compare_runs(store, a, b)
    assert result["same_genome"] is False
    assert result["why"][0] == {"key": "genome", "label": "Genome file", "a": "mine.vcf.gz", "b": "other.vcf.gz", "effect": compare._GENOME}
    assert "SECRET-HASH" not in json.dumps(result)


def test_whether_the_genome_file_is_the_same_is_unknown_when_a_hash_is_missing(store):
    a = make_run(store, records={**standard(), "tier1_results.json": tier1(file_hash="")})
    b = make_run(store, records=standard())
    result = compare.compare_runs(store, a, b)
    assert result["same_genome"] is None and not [i for i in result["why"] if i["key"] == "genome"]
    assert "Both runs read the same genome file." not in result["summary"] and "The two runs read different genome files." not in result["summary"]


# ── the headline ──────────────────────────────────────────────────────────────

def test_the_headline_puts_the_published_figures_and_counts_side_by_side(store):
    before = standard([finding("F-1"), finding("F-2")], qualified=0.0, assumption=100.0, unpriced=("u1",))
    after = standard([finding("F-1"), finding("F-2"), finding("F-3")], qualified=120.5, assumption=90.0, unpriced=("u1", "u2"))
    after["tier1_results.json"] = tier1(total_matched=612, qc_grade="Good")
    a, b = pair(store, before, after)
    rows = {r["label"]: r for r in compare.compare_runs(store, a, b)["headline"]}
    assert rows["Evidence-qualified total (model estimate)"] == {"label": "Evidence-qualified total (model estimate)", "kind": "money", "a": 0.0, "b": 120.5, "changed": True, "delta": 120.5}
    assert (rows["Assumption-driven total (model estimate)"]["delta"], rows["Findings"]["a"], rows["Findings"]["b"], rows["Findings"]["kind"]) == (-10.0, 2, 3, "number")
    assert (rows["Findings without a price"]["a"], rows["Findings without a price"]["b"]) == (1, 2)
    assert (rows["Variants matched"]["delta"], rows["Data quality grade"]["a"], rows["Data quality grade"]["b"], rows["Data quality grade"]["delta"]) == (42, "Excellent", "Good", None)
    assert rows["APOE genotype"]["changed"] is False


def test_the_headline_skips_a_row_neither_run_has(store):
    only_tier1 = {"tier1_results.json": tier1()}
    a, b = pair(store, only_tier1, only_tier1)
    labels = [r["label"] for r in compare.compare_runs(store, a, b)["headline"]]
    assert labels == ["Variants matched", "Data quality grade", "APOE genotype", "Y haplogroup", "Mitochondrial haplogroup"]


# ── findings ──────────────────────────────────────────────────────────────────

def test_a_finding_that_is_new_or_gone_is_found_by_its_identity_with_its_name_and_figures(store):
    before = standard([finding("F-1", "Gone finding", health_economic_value=40.0), finding("F-2", "Kept finding")])
    after = standard([finding("F-2", "Kept finding"), finding("F-3", "New finding", health_economic_value=12.5, evidence_confidence="high")])
    a, b = pair(store, before, after)
    findings = compare.compare_runs(store, a, b)["findings"]
    assert findings["counts"] == {"added": 1, "removed": 1, "changed": 0}
    assert findings["added"] == [{"id": "F-3", "name": "New finding", "gene": "F", "category": "Cardiology", "value": 12.5, "confidence": "high"}]
    assert findings["removed"] == [{"id": "F-1", "name": "Gone finding", "gene": "F", "category": "Cardiology", "value": 40.0, "confidence": "moderate"}]


def test_a_changed_finding_names_the_fields_that_matter_in_a_fixed_order_and_counts_the_rest(store):
    before = standard([finding("F-1", "Same name", extra={"a": 1}, note="x")])
    after = standard([finding("F-1", "Same name", health_economic_value=160.0, intervention_cost=25.0, evidence_confidence="high", action_summary="monitor",
                              extra={"a": 2}, note="y")])
    a, b = pair(store, before, after)
    (entry,) = compare.compare_runs(store, a, b)["findings"]["changed"]
    assert (entry["id"], entry["name"], entry["other_fields"]) == ("F-1", "Same name", 2)
    assert [(c["field"], c["label"], c["a"], c["b"], c["delta"]) for c in entry["changes"]] == [
        ("health_economic_value", "Health-economic value", 100.0, 160.0, 60.0), ("intervention_cost", "Intervention cost", 20.0, 25.0, 5.0),
        ("evidence_confidence", "Evidence confidence", "moderate", "high", None), ("action_summary", "Recommended action", "screen", "monitor", None)]


def test_a_finding_without_a_display_name_is_named_by_its_gene_and_variant_then_its_id(store):
    bare = {"finding_id": "X-1", "gene": "HFE", "variant": "C282Y"}
    nameless = {"finding_id": "X-2"}
    a, b = pair(store, standard([]), standard([bare, nameless]))
    names = {f["id"]: f["name"] for f in compare.compare_runs(store, a, b)["findings"]["added"]}
    assert names == {"X-1": "HFE C282Y", "X-2": "X-2"}


def test_findings_are_capped_in_the_list_but_always_counted(store, monkeypatch):
    monkeypatch.setattr(compare, "MAX_FINDINGS", 2)
    a, b = pair(store, standard([]), standard([finding(f"F-{n}") for n in range(5)]))
    findings = compare.compare_runs(store, a, b)["findings"]
    assert len(findings["added"]) == 2 and findings["counts"]["added"] == 5
    assert compare.compare_runs(store, a, b)["differences"] == 5


# ── everything else ───────────────────────────────────────────────────────────

def test_every_other_difference_is_grouped_by_field_and_counted_with_a_few_examples(store):
    before = standard()
    before["tier1_results.json"] = tier1(variants=[{"rsid": f"rs{n}", "g": "AA"} for n in range(6)], prs_summary={"CAD": {"percentile": 50.0}})
    after = standard()
    after["tier1_results.json"] = tier1(variants=[{"rsid": f"rs{n}", "g": "AG"} for n in range(6)], prs_summary={"CAD": {"percentile": 61.0}}, total_matched=600)
    a, b = pair(store, before, after)
    result = compare.compare_runs(store, a, b)
    groups = {(g["file"], g["field"], g["kind"]): g for g in result["other"]["groups"]}
    grouped = groups[("tier1_results.json", "variants[*].g", "changed")]
    assert grouped["count"] == 6 and len(grouped["examples"]) == compare.MAX_EXAMPLES == 3
    assert grouped["examples"][0] == {"path": "variants[rs0].g", "a": "AA", "b": "AG"}
    assert groups[("tier1_results.json", "prs_summary.CAD.percentile", "changed")]["examples"] == [{"path": "prs_summary.CAD.percentile", "a": 50.0, "b": 61.0}]
    assert result["differences"] == 8 and result["other"]["groups"][0]["count"] == 6                          # the biggest group first
    assert result["other"]["total"] == 8 and result["other"]["more_groups"] == 0


def test_a_long_value_is_cut_and_the_groups_are_capped_but_counted(store, monkeypatch):
    monkeypatch.setattr(compare, "MAX_GROUPS", 2)
    long = "x" * 500
    before = {"tier1_results.json": tier1(a="1", b="1", c="1", note=long)}
    after = {"tier1_results.json": tier1(a="2", b="2", c="2", note=long + "!")}
    a, b = pair(store, before, after)
    result = compare.compare_runs(store, a, b)
    assert len(result["other"]["groups"]) == 2 and result["other"]["more_groups"] == 2 and result["differences"] == 4 and result["other"]["total"] == 4
    shown = compare._show(long)
    assert len(shown) == compare.SHOW and shown.endswith("…") and compare._show("short") == "short" and compare._show(3.5) == 3.5 and compare._show(None) is None


def test_a_value_that_is_a_record_is_quoted_as_cut_json(store):
    assert compare._show({"b": 1, "a": [1, 2]}) == '{"a": [1, 2], "b": 1}'
    assert len(compare._show({"k": "v" * 400})) == compare.SHOW


def test_the_summary_says_what_moved_in_plain_words(store):
    before = standard([finding("F-1")], qualified=0.0)
    after = standard([finding("F-1"), finding("F-2", "Second")], qualified=1234.0, build="GENOMELENS-BUILD: bbbb2222")
    a, b = pair(store, before, after, options={"age": 45})
    store.save({**store.read(b), "options": {"age": 50}})
    lines = compare.compare_runs(store, a, b)["summary"]
    assert lines[0] == "Both runs read the same genome file."
    assert "Program version: aaaa1111 (report format 6.23.0) became bbbb2222 (report format 6.23.0)." in lines and "Age: 45 became 50." in lines
    assert "1 finding added, 0 gone, 0 changed." in lines
    assert "Evidence-qualified total (model estimate): $0 became $1,234." in lines and "Findings: 1 became 2." in lines
    assert lines[-1].endswith("fields differ in all.") and compare._NO_CONTEXT not in lines


def test_an_option_that_was_not_set_reads_not_set(store):
    a, b = pair(store, options={})
    store.save({**store.read(b), "options": {"age": 50}})
    assert "Age: not set became 50." in compare.compare_runs(store, a, b)["summary"]


# ── what is missing ───────────────────────────────────────────────────────────

def test_a_record_one_run_lacks_is_said_and_not_compared(store):
    without_econ = {"tier1_results.json": tier1(), "variant_watch.json": {"clinvar": {}}}
    a, b = pair(store, standard(), without_econ)
    result = compare.compare_runs(store, a, b)
    assert result["notes"] == ["economics-payload.json is missing in the second run, so it is not compared."]
    assert result["b"]["records"]["economics-payload.json"] == "missing" and result["a"]["records"]["economics-payload.json"] == "present"
    assert result["findings"]["counts"] == {"added": 0, "removed": 0, "changed": 0}


def test_a_record_that_cannot_be_read_is_said_and_not_guessed(store):
    a, b = pair(store, standard(), {**standard(), "economics-payload.json": "{not json"})
    result = compare.compare_runs(store, a, b)
    assert result["notes"] == ["economics-payload.json is unreadable in the second run, so it is not compared."]
    assert result["b"]["records"]["economics-payload.json"] == "unreadable"


def test_a_record_too_large_to_read_is_said(store, monkeypatch):
    monkeypatch.setattr(compare, "MAX_BYTES", 10)
    a, b = pair(store)
    notes = compare.compare_runs(store, a, b)["notes"]
    assert "economics-payload.json is too large in the first run and too large in the second run, so it is not compared." in notes


def test_a_missing_variant_watch_says_clinvars_reclassifications_are_not_listed(store):
    no_watch = {k: v for k, v in standard().items() if k != "variant_watch.json"}
    a, b = pair(store, standard(), no_watch)
    (note,) = compare.compare_runs(store, a, b)["notes"]
    assert note.startswith("variant_watch.json is not in both runs") and "ClinVar's own reclassifications are not listed" in note


# ── who can be compared ───────────────────────────────────────────────────────

def test_one_run_cannot_be_compared_with_itself(store):
    a, _ = pair(store)
    with pytest.raises(InputError, match="two different runs"):
        compare.compare_runs(store, a, a)


@pytest.mark.parametrize("bad", ["web-20260101-000000-abcdef", "../../etc/passwd", "", "not-a-run"])
def test_a_run_that_is_not_here_is_refused(store, bad):
    a, _ = pair(store)
    for first, second in ((a, bad), (bad, a)):
        with pytest.raises(InputError, match="no longer here"):
            compare.compare_runs(store, first, second)


@pytest.mark.parametrize("state", ["draft", "queued", "running", "failed", "canceled", "interrupted"])
def test_a_run_that_has_not_finished_cannot_be_compared(store, state):
    a, _ = pair(store)
    b = make_run(store, records=standard(), state=state)
    with pytest.raises(InputError, match="finished and has results"):
        compare.compare_runs(store, a, b)


def test_a_finished_run_with_no_results_cannot_be_compared(store):
    a, _ = pair(store)
    b = make_run(store, records={}, has_tier1=False)
    with pytest.raises(InputError, match="finished and has results"):
        compare.compare_runs(store, a, b)


# ── privacy ───────────────────────────────────────────────────────────────────

def test_the_comparison_writes_nothing_and_carries_no_path(store, tmp_path):
    a, b = pair(store, standard([finding("F-1")]), standard([finding("F-1", health_economic_value=1.0)]))

    def snapshot():
        return sorted((p.relative_to(tmp_path).as_posix(), p.stat().st_size, p.stat().st_mtime_ns) for p in (tmp_path / "runs").rglob("*") if p.is_file())

    before = snapshot()
    result = compare.compare_runs(store, a, b)
    assert snapshot() == before
    text = json.dumps(result)
    assert "/Users/" not in text and "private" not in text and str(tmp_path) not in text
    assert result["a"]["genome"] == "genome.vcf.gz"                                         # the file's name, as the history shows it, never its place


def test_the_product_module_never_imports_the_tools_folder():
    tree = ast.parse((ROOT / "serve" / "compare.py").read_text())
    names = {n.module or "" for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)} | {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert not [n for n in names if n.split(".")[0] == "tools"]
    assert "core.record_diff" in names


def test_dates_are_read_from_http_dates_iso_dates_and_left_alone_otherwise():
    assert compare._date_text(HTTP_DATE) == "Nov 16, 2026" and compare._date_text("2026-10-12") == "Oct 12, 2026" and compare._date_text("2026-10-12T09:00:00") == "Oct 12, 2026"
    assert compare._date_text("last week") == "last week" and compare._date_text("") == "" and compare._date_text(None) == ""
    assert compare._brief({"grch38": {"source_last_modified": HTTP_DATE}}) == "Nov 16, 2026" and compare._brief({"data_year": ["2015"]}) == "2015" and compare._brief({}) == ""


def test_money_is_written_with_its_currency_and_a_sign():
    assert compare._plain(1234.4, "money", "USD") == "$1,234" and compare._plain(-5.0, "money", "") == "-$5" and compare._plain(10, "money", "EUR") == "EUR 10"
    assert compare._plain(None, "money", "USD") == "not set" and compare._plain(3, "number", "") == "3" and compare._plain(2.5, "number", "") == "2.50"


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


def test_the_route_answers_a_comparison_for_the_page_with_its_key(server):
    store = server.runner.store
    a, b = pair(store, standard([finding("F-1")]), standard([finding("F-1"), finding("F-2", "Second")]))
    code, _headers, raw = call(server, "GET", f"/api/compare/{a}/{b}")
    body = as_json(raw)
    assert code == 200 and body["findings"]["counts"]["added"] == 1 and body["a"]["id"] == a and body["b"]["id"] == b


def test_the_route_refuses_a_request_without_the_pages_key(server):
    store = server.runner.store
    a, b = pair(store)
    assert call(server, "GET", f"/api/compare/{a}/{b}", key=False)[0] in (401, 403)


def test_the_route_answers_a_bad_pair_with_a_message_and_not_a_failure(server):
    store = server.runner.store
    a, _ = pair(store)
    code, _headers, raw = call(server, "GET", f"/api/compare/{a}/{a}")
    assert code == 400 and "two different runs" in as_json(raw)["error"]
    code, _headers, raw = call(server, "GET", f"/api/compare/{a}/web-20260101-000000-abcdef")
    assert code == 400 and "no longer here" in as_json(raw)["error"]
    assert call(server, "GET", f"/api/compare/{a}")[0] == 404 and os.path.isdir(server.runner.store.web)
