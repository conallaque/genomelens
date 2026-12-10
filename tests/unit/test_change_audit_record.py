# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The record of a change audit (`compare --record`, `tools/dev/change_audit.py`), tested on SYNTHETIC pairs of output folders (no genome, nothing real).

What is pinned: the record holds how many genomes were compared, how many fields differ, how many of those carry a named cause and how many do not, and each cause that explained
something with its title and the number it explained, and nothing else (no genome identifier, no path, no value); a cause written for one genome is not listed but counted, once, in an
entry that names none; a build label that is not a tag or a short commit, and a date that is not one, are refused; no record is written for a comparison that had errors; the exit code still
gates; and the record committed in `validation/` is well formed and names no one.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from tools.dev import change_audit as ca

ROOT = Path(__file__).resolve().parents[2]

FINDINGS = [{"finding_id": "F-1", "gene": "BRCA1", "intervention_cost": 200.0, "action": "screen"}, {"finding_id": "F-2", "gene": "APOE", "intervention_cost": 50.0, "action": "advise"}]

CATALOG = """```cause
id: A-DOLLARS-2026
title: Dollar figures restated to 2026 US dollars
files: economics-payload.json
paths: findings[*].intervention_cost
ratio: 1.00..1.30
```
```cause
id: B-NMB
title: The net monetary benefit is recomputed
files: economics-payload.json
paths: reference_case.nmb
```
```cause
id: C-STALE
title: A change that did not happen
files: economics-payload.json
paths: nothing.here
```
"""


def _sample(root: Path, sample: str, payload: dict) -> None:
    folder = root / sample
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "tier1_results.json").write_text(json.dumps({"file_hash": "abc123", "qc_grade": "Fair"}))
    (folder / "economics-payload.json").write_text(json.dumps(payload))


@pytest.fixture
def runs(tmp_path):
    """Two samples run by two builds: both pay 12% more for one finding (a cause explains it), the second also has a different net benefit (a cause explains it) and a new field (none does)."""
    before, after = tmp_path / "before", tmp_path / "after"
    for name in ("s1", "s2"):
        _sample(before, f"g/{name}", {"findings": FINDINGS, "reference_case": {"nmb": 100.0}})
        reference = {"nmb": 100.0} if name == "s1" else {"nmb": 90.0, "extra": 1}
        _sample(after, f"g/{name}", {"findings": [dict(FINDINGS[0], intervention_cost=224.0), FINDINGS[1]], "reference_case": reference})
    (tmp_path / "causes-economics.md").write_text(CATALOG)
    return before, after, tmp_path


def _audited(runs):
    before, after, tmp_path = runs
    causes = ca.load_causes([str(tmp_path / "causes-*.md")])
    audit = ca.compare(before, after)
    explained, unexplained = ca.explain(audit, causes)
    return audit, causes, explained, unexplained


# ── what the record holds ─────────────────────────────────────────────────────

def test_the_record_holds_the_counts_and_the_causes_that_explained_something(runs):
    audit, causes, explained, unexplained = _audited(runs)
    assert record_of(audit, causes, explained, unexplained) == {
        "format": 1, "date": "2026-11-27", "build_before": "v1.11", "build_after": "abc12345",
        "genomes": 2, "differences": 4, "explained": 3, "unexplained": 1,
        "causes": [{"id": "A-DOLLARS-2026", "title": "Dollar figures restated to 2026 US dollars", "explained": 2},
                   {"id": "B-NMB", "title": "The net monetary benefit is recomputed", "explained": 1}]}      # C-STALE explained nothing and is not listed


def record_of(audit, causes, explained, unexplained, before="v1.11", after="abc12345", date="2026-11-27"):
    return ca.audit_record(audit, causes, explained, unexplained, before, after, date)


def test_the_record_holds_nothing_about_a_genome_a_path_or_a_value(runs):
    audit, causes, explained, unexplained = _audited(runs)
    rec = record_of(audit, causes, explained, unexplained)
    assert set(rec) == {"format", "date", "build_before", "build_after", "genomes", "differences", "explained", "unexplained", "causes"}
    assert all(set(c) == {"id", "title", "explained"} for c in rec["causes"])
    text = json.dumps(rec)
    assert not re.search(r"\bs[12]\b", text) and "g/" not in text                    # no sample id
    assert str(runs[2]) not in text and "/private" not in text                         # no path
    assert "224.0" not in text and "90.0" not in text                                  # no value


def test_a_difference_two_causes_explain_is_one_explained_difference(runs):
    before, after, tmp_path = runs
    (tmp_path / "causes-more.md").write_text("```cause\nid: D-ALSO\ntitle: Also the findings' costs\nfiles: economics-payload.json\npaths: findings[*].*\n```\n")
    audit, causes, explained, unexplained = _audited(runs)
    rec = record_of(audit, causes, explained, unexplained)
    assert (rec["differences"], rec["explained"], rec["unexplained"]) == (4, 3, 1)
    assert {c["id"]: c["explained"] for c in rec["causes"]} == {"A-DOLLARS-2026": 2, "D-ALSO": 2, "B-NMB": 1}
    assert [c["id"] for c in rec["causes"]] == ["A-DOLLARS-2026", "D-ALSO", "B-NMB"]          # the most explained first, ties by id


# ── what is refused ───────────────────────────────────────────────────────────

@pytest.mark.parametrize("cause_id, title", [
    ("X-NAMED", "The call for HG006 moves"), ("X-NAMED", "NA12878 and others"), ("X-NAMED", "GM24385 only"), ("X-NAMED", "Read from hu1A2B3C"),
    ("X-NAMED", "From /Users/someone/genomes"), ("X-NAMED", "Under ~/work"), ("X-NAMED", "Only in s2"), ("X-NAMED", "g/s1 changes"),
    ("A-PRS-HG003-ALZ", "A percentile moves"), ("A-PRS-s1-ALZ", "A percentile moves"),
])
def test_a_cause_written_for_one_genome_is_counted_in_one_entry_that_names_none(runs, cause_id, title):
    before, after, tmp_path = runs
    (tmp_path / "causes-more.md").write_text(f"```cause\nid: {cause_id}\ntitle: {title}\nfiles: economics-payload.json\npaths: reference_case.nmb\n```\n")
    audit, causes, explained, unexplained = _audited(runs)
    rec = record_of(audit, causes, explained, unexplained)
    entries = {c["id"]: c for c in rec["causes"]}
    assert set(entries) == {"A-DOLLARS-2026", "B-NMB", ca.FOLDED_ID}                          # the cause that names a genome is not listed
    assert entries[ca.FOLDED_ID] == {"id": ca.FOLDED_ID, "title": ca.FOLDED_TITLE, "explained": 1}
    assert (rec["differences"], rec["explained"], rec["unexplained"]) == (4, 3, 1)             # the totals do not change
    text = json.dumps(rec)
    assert cause_id not in text and title not in text and not ca._GENOME_ID.search(text) and not ca._A_PATH.search(text)


def test_the_entry_for_causes_written_for_one_genome_counts_each_difference_once(runs):
    before, after, tmp_path = runs
    for n in ("HG003", "HG004"):                                                                # two such causes explain the same difference
        (tmp_path / f"causes-{n}.md").write_text(f"```cause\nid: A-{n}\ntitle: {n} moves\nfiles: economics-payload.json\npaths: reference_case.nmb\n```\n")
    audit, causes, explained, unexplained = _audited(runs)
    entries = {c["id"]: c["explained"] for c in record_of(audit, causes, explained, unexplained)["causes"]}
    assert entries == {"A-DOLLARS-2026": 2, "B-NMB": 1, ca.FOLDED_ID: 1}


def test_no_entry_for_one_genome_when_no_cause_was_written_for_one(runs):
    audit, causes, explained, unexplained = _audited(runs)
    assert ca.FOLDED_ID not in {c["id"] for c in record_of(audit, causes, explained, unexplained)["causes"]}


def test_a_cause_that_explained_nothing_is_not_listed_and_so_is_not_counted(runs):
    before, after, tmp_path = runs
    (tmp_path / "causes-economics.md").write_text("```cause\nid: X-STALE\ntitle: About HG006\nfiles: economics-payload.json\npaths: nothing.here\n```\n")
    audit, causes, explained, unexplained = _audited(runs)
    assert record_of(audit, causes, explained, unexplained)["causes"] == []


@pytest.mark.parametrize("before, after, date", [
    ("/Users/x/tree", "abc12345", "2026-11-27"), ("v1.11", "../abc", "2026-11-27"), ("", "abc12345", "2026-11-27"), ("v1.11 ", "abc12345", "2026-11-27"),
    ("v1.11", "a" * 41, "2026-11-27"), ("v1.11", "abc12345", "yesterday"), ("v1.11", "abc12345", "2026-11-27T10:00"), ("v1.11", "abc12345", ""),
])
def test_a_build_label_or_a_date_that_is_not_one_is_refused(runs, before, after, date):
    audit, causes, explained, unexplained = _audited(runs)
    with pytest.raises(ValueError):
        record_of(audit, causes, explained, unexplained, before, after, date)


# ── the command ───────────────────────────────────────────────────────────────

def _compare(runs, *extra):
    before, after, tmp_path = runs
    return ca.main(["compare", str(before), str(after), "--causes", str(tmp_path / "causes-*.md"), "--out", str(tmp_path / "report"), *extra])


def test_compare_writes_the_record_and_the_exit_code_still_gates(runs, capsys):
    before, after, tmp_path = runs
    rec = tmp_path / "out" / "record.json"
    flags = ("--record", str(rec), "--build-before", "v1.11", "--build-after", "abc12345", "--date", "2026-11-27")
    assert _compare(runs, *flags) == 1                                                      # one difference has no cause
    written = json.loads(rec.read_text())
    assert (written["genomes"], written["differences"], written["explained"], written["unexplained"]) == (2, 4, 3, 1)
    assert rec.read_text().endswith("}\n") and "record:" in capsys.readouterr().out
    (tmp_path / "causes-more.md").write_text("```cause\nid: E-EXTRA\ntitle: A field is added\nfiles: economics-payload.json\npaths: reference_case.extra\nkinds: added\n```\n")
    assert _compare(runs, *flags) == 0
    written = json.loads(rec.read_text())
    assert (written["differences"], written["explained"], written["unexplained"]) == (4, 4, 0)


def test_the_date_defaults_to_today(runs):
    import datetime
    rec = runs[2] / "record.json"
    _compare(runs, "--record", str(rec), "--build-before", "v1.11", "--build-after", "abc12345")
    assert json.loads(rec.read_text())["date"] == datetime.date.today().isoformat()


def test_a_record_needs_both_build_labels(runs):
    rec = runs[2] / "record.json"
    for flags in (("--record", str(rec)), ("--record", str(rec), "--build-before", "v1.11"), ("--record", str(rec), "--build-after", "abc12345")):
        with pytest.raises(SystemExit) as stopped:
            _compare(runs, *flags)
        assert stopped.value.code == 2
    assert not rec.exists()


def test_no_record_is_written_for_a_comparison_with_errors(runs, capsys):
    before, after, tmp_path = runs
    _sample(before, "g/only-before", {"findings": [], "reference_case": {}})                # a genome the after run lacks: an error, and not an audit
    rec = tmp_path / "record.json"
    assert _compare(runs, "--record", str(rec), "--build-before", "v1.11", "--build-after", "abc12345") == 1
    assert not rec.exists() and "no record written" in capsys.readouterr().err


def test_a_cause_written_for_one_genome_does_not_stop_the_record(runs):
    before, after, tmp_path = runs
    (tmp_path / "causes-economics.md").write_text("```cause\nid: X-NAMED\ntitle: The call for HG006 moves\nfiles: economics-payload.json\npaths: reference_case.nmb\n```\n")
    rec = tmp_path / "record.json"
    assert _compare(runs, "--record", str(rec), "--build-before", "v1.11", "--build-after", "abc12345") == 1          # three differences have no cause
    written = json.loads(rec.read_text())
    assert [c["id"] for c in written["causes"]] == [ca.FOLDED_ID] and "HG006" not in rec.read_text()


def test_a_build_label_that_is_a_path_stops_the_record_and_names_the_reason(runs, capsys):
    rec = runs[2] / "record.json"
    assert _compare(runs, "--record", str(rec), "--build-before", "/Users/x/v1.11", "--build-after", "abc12345") == 2
    assert not rec.exists() and "build_before must be a tag or a short commit" in capsys.readouterr().err


# ── the committed record ──────────────────────────────────────────────────────

COMMITTED = ROOT / "validation" / "change_audit_record.json"


@pytest.mark.skipif(not COMMITTED.exists(), reason="no audit record is committed yet")
def test_the_committed_record_is_well_formed_and_names_no_one():
    text = COMMITTED.read_text(encoding="utf-8")
    rec = json.loads(text)
    assert set(rec) == {"format", "date", "build_before", "build_after", "genomes", "differences", "explained", "unexplained", "causes"}
    assert rec["format"] == ca.RECORD_FORMAT and re.fullmatch(r"\d{4}-\d{2}-\d{2}", rec["date"])
    assert all(isinstance(rec[k], str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}", rec[k]) for k in ("build_before", "build_after"))
    assert all(isinstance(rec[k], int) and rec[k] >= 0 for k in ("genomes", "differences", "explained", "unexplained"))
    assert rec["explained"] + rec["unexplained"] == rec["differences"]
    ids = [c["id"] for c in rec["causes"]]
    assert len(ids) == len(set(ids)) and ids == [c["id"] for c in sorted(rec["causes"], key=lambda c: (-c["explained"], c["id"]))]
    assert all(set(c) == {"id", "title", "explained"} and isinstance(c["explained"], int) and 0 < c["explained"] <= rec["differences"] for c in rec["causes"])
    assert not ca._GENOME_ID.search(text) and not ca._A_PATH.search(text)                  # counts and titles only: no one's name, no place on a disk
