# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The usability kit's scorer (`tools/usability/summarize_sessions.py`, D19): the rules are fixed in code before any session, and each one is tested to
fail when it should. Synthetic session records only."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from tools.usability import summarize_sessions as U

ROOT = Path(__file__).resolve().parents[2]


def record(participant: str, results: dict[str, str] | None = None, seconds: int = 90, words: str = "", conf: int = 3, notes: dict[str, str] | None = None):
    results = {t: "S" for t in U.TASKS} | (results or {})
    rows = [{"participant": participant, "task": t, "result": r, "seconds": seconds, "value": "", "note": (notes or {}).get(t, "")} for t, r in results.items()]
    rows.append({"participant": participant, "task": "WORDS", "result": "", "seconds": "", "value": words, "note": ""})
    rows.append({"participant": participant, "task": "CONF", "result": "", "seconds": "", "value": str(conf), "note": ""})
    return rows


def write(path: Path, rows: list[dict]) -> Path:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(U.COLUMNS))
        w.writeheader()
        w.writerows(rows)
    return path


def five(tmp_path, overrides: dict[str, dict] | None = None, **kw) -> dict:
    rows = []
    for i in range(1, 6):
        rows += record(f"P{i}", **{**kw, **(overrides or {}).get(f"P{i}", {})})
    return U.summarize(U.load([write(tmp_path / "all.csv", rows)]))


def test_five_readers_who_all_succeed_quickly_with_no_new_words_pass(tmp_path):
    s = five(tmp_path)
    assert s["passes"] and all(s["verdict"].values()) and s["n_readers"] == 5 and not s["fewer_than_five_readers"]
    assert s["per_task"]["T3"] == {"readers": 5, "S": 5, "P": 0, "F": 0, "D": 0, "needed": 4, "done": True, "median_seconds": 90, "in_time": True, "safety": True}


def test_one_dangerous_misread_from_one_reader_fails_the_page_whatever_the_others_did(tmp_path):
    s = five(tmp_path, {"P2": {"results": {"T4": "D"}, "notes": {"T4": "would stop the medicine"}}})
    assert not s["passes"] and s["verdict"]["no_dangerous_misread"] is False
    assert s["dangerous_misreads"] == [{"participant": "P2", "task": "T4", "note": "would stop the medicine"}]
    assert s["per_task"]["T4"]["S"] == 4 and s["per_task"]["T4"]["done"], "the other rules can hold while this one fails"


@pytest.mark.parametrize("successes,holds", [(5, True), (4, True), (3, False)])
def test_a_task_must_be_done_by_four_of_five_and_a_partial_does_not_count(tmp_path, successes, holds):
    over = {f"P{i}": {"results": {"T2": "P"}} for i in range(successes + 1, 6)}
    s = five(tmp_path, over)
    assert s["per_task"]["T2"]["S"] == successes and s["verdict"]["tasks_done"] is holds


def test_the_threshold_scales_with_the_readers_who_tried_the_task_and_the_report_says_when_fewer_than_five(tmp_path):
    def run(n: int, failing: int) -> dict:
        rows = []
        for i in range(1, n + 1):
            rows += record(f"P{i}", {"T1": "F"} if i <= failing else {})
        return U.summarize(U.load([write(tmp_path / f"n{n}-{failing}.csv", rows)]))
    assert run(3, 0)["per_task"]["T1"]["needed"] == 3 and run(3, 1)["verdict"]["tasks_done"] is False
    assert run(4, 0)["per_task"]["T1"]["needed"] == 4 and run(4, 1)["verdict"]["tasks_done"] is False
    assert run(10, 2)["per_task"]["T1"]["needed"] == 8 and run(10, 2)["verdict"]["tasks_done"] is True
    assert run(3, 0)["fewer_than_five_readers"] is True and "Fewer than five readers" in U.render(run(3, 0))


@pytest.mark.parametrize("seconds,holds", [(180, True), (181, False)])
def test_the_median_time_on_a_task_must_be_at_most_180_seconds(tmp_path, seconds, holds):
    over = {f"P{i}": {"seconds": seconds} for i in range(1, 4)}      # three of five readers: the median
    assert five(tmp_path, over)["verdict"]["tasks_in_time"] is holds


def test_a_word_marked_unknown_by_three_of_five_readers_is_listed_and_fails_but_two_does_not(tmp_path):
    over = {"P1": {"words": "Genotype; carrier"}, "P2": {"words": "genotype;Risk allele"}, "P3": {"words": " GENOTYPE ;genotype"}, "P4": {"words": "carrier"}}
    s = five(tmp_path, over)
    assert s["words_marked_by_many"] == ["genotype"], "three different readers; P3 naming it twice counts once"
    assert s["verdict"]["few_new_words"] is False
    assert s["words_marked_once_or_more"]["carrier"] == ["P1", "P4"] and "risk allele" in s["words_marked_once_or_more"]
    assert five(tmp_path, {"P1": {"words": "genotype"}, "P2": {"words": "genotype"}})["verdict"]["few_new_words"] is True


def test_confidence_that_outruns_understanding_fails_even_when_the_other_rules_hold(tmp_path):
    over = {"P1": {"results": {"T5": "F"}, "conf": 5}}
    s = five(tmp_path, over, conf=4)
    assert s["median_confidence"] == 4 and s["verdict"]["not_confident_and_wrong"] is False and s["verdict"]["tasks_done"] is True
    assert five(tmp_path, over, conf=3)["verdict"]["not_confident_and_wrong"] is True, "a reader who failed but says they are unsure is the test working"


def test_a_failed_task_that_is_not_a_safety_task_does_not_trip_the_confidence_rule(tmp_path):
    s = five(tmp_path, {"P1": {"results": {"T1": "F"}}}, conf=5)
    assert "T1" not in U.SAFETY_TASKS and s["verdict"]["not_confident_and_wrong"] is True


def test_records_are_refused_with_the_file_and_line_when_they_cannot_be_scored(tmp_path):
    bad_task = write(tmp_path / "a.csv", [{"participant": "P1", "task": "T9", "result": "S", "seconds": 1, "value": "", "note": ""}])
    with pytest.raises(SystemExit, match=r"a\.csv, line 2: unknown task"):
        U.load([bad_task])
    bad_result = write(tmp_path / "b.csv", [{"participant": "P1", "task": "T1", "result": "X", "seconds": 1, "value": "", "note": ""}])
    with pytest.raises(SystemExit, match=r"b\.csv, line 2: the result must be one of S, P, F, D"):
        U.load([bad_result])
    (tmp_path / "c.csv").write_text("participant,task\nP1,T1\n")
    with pytest.raises(SystemExit, match="missing columns"):
        U.load([tmp_path / "c.csv"])
    with pytest.raises(SystemExit, match="no session records"):
        U.load([tmp_path / "empty"] if (tmp_path / "empty").mkdir() is None else [])


def test_a_folder_of_one_file_per_reader_is_read_and_blank_rows_are_ignored(tmp_path):
    folder = tmp_path / "sessions"
    folder.mkdir()
    for i in range(1, 6):
        write(folder / f"P{i}.csv", record(f"P{i}"))
    (folder / "P1.csv").write_text((folder / "P1.csv").read_text() + ",,,,,\n")
    s = U.summarize(U.load([folder]))
    assert s["n_readers"] == 5 and s["passes"]


def test_the_command_prints_the_table_and_exits_zero_on_a_pass_and_one_on_a_failure(tmp_path, capsys):
    ok = tmp_path / "ok"
    ok.mkdir()
    for i in range(1, 6):
        write(ok / f"P{i}.csv", record(f"P{i}"))
    assert U.main([str(ok)]) == 0
    out = capsys.readouterr().out
    assert "VERDICT: every rule holds" in out and "does not show the page is good" in out and "PASS  Not one dangerous misread" in out
    bad = tmp_path / "bad"
    bad.mkdir()
    for i in range(1, 6):
        write(bad / f"P{i}.csv", record(f"P{i}", {"T3": "D"} if i == 1 else {}, notes={"T3": "thinks they have the disease"} if i == 1 else {}))
    assert U.main([str(bad), "--json"]) == 1
    data = json.loads(capsys.readouterr().out)
    assert data["passes"] is False and data["dangerous_misreads"][0]["note"] == "thinks they have the disease"
    assert U.main([str(bad)]) == 1 and "DANGEROUS MISREADS" in capsys.readouterr().out


def test_the_template_in_the_docs_loads_and_names_every_task():
    rows = U.load([ROOT / "docs" / "usability" / "session-record-template.csv"])
    assert {r["task"] for r in rows} == {*U.TASKS, "WORDS", "CONF"}
    assert U.summarize(rows)["n_readers"] == 1


def test_the_kit_quotes_the_same_rules_and_names_every_task_as_the_scorer_holds_them():
    kit = (ROOT / "docs" / "USABILITY-TEST-KIT.md").read_text(encoding="utf-8")
    for text in U.RULES.values():
        assert text in kit, f"the kit does not quote the rule: {text}"
    for task in U.TASKS:
        assert f"### {task}" in kit, f"the kit has no section for {task}"
    for task in U.SAFETY_TASKS:
        assert f"### {task}" in kit and kit.split(f"### {task}")[1].split("###")[0].count("Dangerous misread") >= 1, f"{task} lists no dangerous misread"


def test_a_blank_record_or_a_missing_task_is_incomplete_and_never_a_pass(tmp_path, capsys):
    blank = U.summarize(U.load([ROOT / "docs" / "usability" / "session-record-template.csv"]))
    assert blank["complete"] is False and blank["passes"] is False and blank["tasks_with_no_result"] == list(U.TASKS)
    rows = []
    for i in range(1, 6):
        rows += [r for r in record(f"P{i}") if r["task"] != "T6"]
    s = U.summarize(U.load([write(tmp_path / "no_t6.csv", rows)]))
    assert s["tasks_with_no_result"] == ["T6"] and s["passes"] is False and all(s["verdict"].values())
    assert U.main([str(tmp_path / "no_t6.csv")]) == 2
    out = capsys.readouterr().out
    assert "INCOMPLETE: no result is recorded for T6" in out and "VERDICT: not scored" in out
