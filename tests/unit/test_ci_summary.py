# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`tools/dev/ci_summary.py`: a synthetic run's console log and `run_manifest.json` as Markdown for the GitHub Actions run page.

What is pinned here, on a small invented log (nothing runs the pipeline):

- `parse` reads the last stage reached, the closing block (label and value, the ` | ` pair split in two; a line with no
  label under it, such as the synthetic-input caveat under the age, joins the item above) and every result line by stage;
  it removes the run folder's absolute path (as given or resolved) and the working directory's from a line, shows any
  other absolute file path as its file name, leaves a URL and a fraction alone, and keeps the rest of the line; it drops
  a line that only says where a file was saved and keeps a saved line that says more;
- `summarize` gives each result and each report the folder holds a table row, and escapes a pipe inside a value, so no
  row has more cells than its header;
- `compare` keeps the results that differ (a value, a count, a result one run alone printed; the input-type tag in a
  label is ignored) and leaves out identical ones and those that differ only in run timing ("(2.3 s; ...)");
  results line up by their label with standalone counts ignored, so a count in a label is compared and shown with its
  value, while digits inside a name (CYP2C19, CYP2C9) never merge two results; "Stages reached" is always kept;
- `main` prints what `summarize` and `compare` return, and returns 1 when a log cannot be read.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from tools.dev import ci_summary as S


def _folder(path: Path) -> Path:
    """A run folder whose manifest lists one report it holds and one it does not."""
    path.mkdir(parents=True)
    (path / "report.html").write_text("<html></html>", encoding="utf-8")
    outputs = [{"name": "report.html", "title": "Main report"}, {"name": "never-written.html", "title": "Not written"}]
    (path / "run_manifest.json").write_text(json.dumps({"outputs": outputs}), encoding="utf-8")
    return path


def _log(out: Path, *, kind="chip", qc="Fair (call rate 97.9%)", reads="1,234", audit_s="2.3", genes=4, matched=26,
         extra=()) -> str:
    """An invented console log in the pipeline's format, with the run folder's absolute path where a run prints one."""
    return "\n".join([
        "DNA Analysis Tool v2.0",
        "=" * 60,
        f"[12:00:00] Input: {out}/input.txt",
        "[12:00:00] Stage 1 of 29: Reading the genome file; checking the build.",
        "[12:00:01] Loading the reference tables...",
        f"[12:00:01]   QC: {qc}",
        f"[12:00:01]   Variants read ({kind}): {reads}",
        "[12:00:02] Stage 2 of 29: Pharmacogenomics and HLA.",
        "[12:00:02]   HLA: A*02:01|A*24:02",
        f"[12:00:02]   Gene screen: 3 candidates (see {out}/genes.html)",
        *extra,
        "[12:00:03] Stage 3 of 29: Health economics and the reports.",
        f"[12:00:03]   model audit: 12 entries ({audit_s} s; shown beside their reasons, never in a total)",
        f"[12:00:03]   gene audit: {genes} entries (1.0 s; shown beside their reasons)",
        "[12:00:03]   Bloodwork: LDL-C 190 mg/dL (>= 160 is high) & HbA1c 6.1%",
        f"[12:00:04]   Clinician packet saved: {out}/packet.pdf",
        f"[12:00:04]   Economic-impact analysis saved: {out}/econ.json (14 rows)",
        f"[12:00:04]   Report saved: {out}/report.html",
        f"[12:00:05] Done! Open {out}/report.html in your browser.",
        f"[12:00:05] Every file from this run: {out}/run_index.html",
        "[12:00:05] APOE Genotype:    E3/E4",
        f"[12:00:05] Variants matched: {matched} | Risk alleles found: 14",
        "[12:00:05] " + "=" * 60,
    ]) + "\n"


def _rows(markdown: str) -> list[list[str]]:
    """Each table row's cells (header rows included), split on the pipes that are not escaped."""
    return [[c.strip() for c in re.split(r"(?<!\\)\|", line)[1:-1]] for line in markdown.splitlines()
            if line.startswith("|") and not line.startswith("|---")]


def test_parse_reads_the_stages_the_closing_block_and_each_result_line(tmp_path):
    out = _folder(tmp_path / "run")
    closing, lines, last = S.parse(_log(out), out)
    assert last == "3 of 29"
    assert closing == [("APOE Genotype", "E3/E4"), ("Variants matched", "26"), ("Risk alleles found", "14")]
    assert [body for _, body in lines] == [
        "QC: Fair (call rate 97.9%)", "Variants read (chip): 1,234", "HLA: A*02:01|A*24:02",
        "Gene screen: 3 candidates (see genes.html)",       # the folder's path is gone; the rest of the line stays
        "model audit: 12 entries (2.3 s; shown beside their reasons, never in a total)",
        "gene audit: 4 entries (1.0 s; shown beside their reasons)",
        "Bloodwork: LDL-C 190 mg/dL (>= 160 is high) & HbA1c 6.1%",
        "Economic-impact analysis saved: econ.json (14 rows)",   # a saved line that says more is kept;
    ]                                                            # "packet.pdf" and "Report saved" lines are not
    stages = list(dict.fromkeys(stage for stage, _ in lines))
    assert len(stages) == 3 and stages[0].startswith("1") and "Reading the genome file" in stages[0]
    assert "checking" not in stages[0]                       # a stage is named by its first clause


def test_the_folder_is_removed_as_given_or_resolved_and_so_is_the_working_directory(tmp_path, monkeypatch):
    real = _folder(tmp_path / "real")
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    log = (f"Stage 1 of 2: Reading\n  A: {link}/a.html\n  B: {real.resolve()}/b.html\n  C: {Path.cwd()}/data/c.txt\n"
           "  D: /elsewhere/d.txt\n  E: saved to /home/runner/work/_temp/tier1_results.json (kept)\n"
           "  F: see https://github.com/example/repo/actions/runs/1\n  G: 2/588 windows, about $17.73/mo, and/or 12/10/2026\n")
    _, lines, _ = S.parse(log, link)
    assert [body for _, body in lines] == [
        "A: a.html", "B: b.html", "C: data/c.txt",
        "D: d.txt",                                        # another absolute path shows as its file name
        "E: saved to tier1_results.json (kept)",
        "F: see https://github.com/example/repo/actions/runs/1",     # a URL is not a path
        "G: 2/588 windows, about $17.73/mo, and/or 12/10/2026"]     # nor is a fraction, a rate or a date


def test_a_closing_line_with_no_label_joins_the_item_above_it(tmp_path):
    out = _folder(tmp_path / "run")
    log = ("Stage 1 of 1: Reading\n  QC: Fair\nEvery file from this run: run_index.html\n"
           "Levine Phenotypic Age:   44.8 yr · chronological 30\n"
           "                  CONDITIONAL TEST RESULT — lymphocyte_pct is a synthetic placeholder, not measured labs\n"
           "Variants matched: 26 | Risk alleles found: 14\n")
    closing, _, _ = S.parse(log, out)
    assert closing == [
        ("Levine Phenotypic Age",
         "44.8 yr · chronological 30; CONDITIONAL TEST RESULT — lymphocyte_pct is a synthetic placeholder, not measured labs"),
        ("Variants matched", "26"), ("Risk alleles found", "14")]


def test_summarize_gives_each_result_and_report_a_row_and_escapes_pipes(tmp_path):
    out = _folder(tmp_path / "run")
    md = S.summarize(out, _log(out), "Chip run", "Synthetic input.")
    assert md.startswith("## Chip run\n\nSynthetic input.\n")
    rows = _rows(md)
    for row in (["Stages reached", "3 of 29"], ["APOE Genotype", "E3/E4"], ["Variants matched", "26"],
                ["Risk alleles found", "14"], ["Reports written", "1"], ["Main report", "`report.html`"]):
        assert row in rows
    assert "never-written.html" not in md                    # listed by the manifest, but not in the folder
    assert any(row[-1] == "HLA: A*02:01\\|A*24:02" for row in rows)
    for table in md.split("\n\n"):                           # an escaped pipe adds no cell
        assert len({len(row) for row in _rows(table)}) <= 1, table
    assert S.cell(" a | b <c> & d ") == "a \\| b &lt;c&gt; &amp; d"
    assert "&gt;= 160 is high) &amp; HbA1c" in md
    assert str(out) not in md and "packet.pdf" not in md and "Report saved" not in md


def test_compare_keeps_what_differs_and_leaves_out_identical_results_and_run_timings(tmp_path):
    a, b = _folder(tmp_path / "chip"), _folder(tmp_path / "wgs")
    log_a = _log(a)
    log_b = _log(b, kind="wgs", qc="Good (call rate 99.8%)", reads="4,567,890", audit_s="5.1", genes=5, matched=31,
                 extra=("[12:00:02]   Sequencing depth: 38x",))
    fa, fb = S.facts(a, log_a), S.facts(b, log_b)
    shared = [k for k in fa if k in fb and fa[k][0] == "Variants read"]     # one key, whatever the tag and the count
    assert [(fa[k][1], fb[k][1]) for k in shared] == [("1,234", "4,567,890")]
    rows = {row[0]: row[1:] for row in _rows(S.compare([("Chip", a, log_a), ("WGS", b, log_b)], "Chip and WGS"))}
    assert rows == {
        "Result": ["Chip", "WGS"],
        "Stages reached": ["3 of 29", "3 of 29"],            # always kept
        "QC": ["Fair (call rate 97.9%)", "Good (call rate 99.8%)"],
        "Variants read": ["1,234", "4,567,890"],
        "gene audit": ["4 entries (1.0 s; shown beside their reasons)", "5 entries (1.0 s; shown beside their reasons)"],
        "Sequencing depth": ["—", "38x"],                    # printed by one run only
        "Variants matched": ["26", "31"],
    }                                                        # "model audit" differs only in its timing


def test_a_count_in_a_label_is_compared_and_shown_but_digits_in_a_name_never_merge_two_results(tmp_path):
    a, b = _folder(tmp_path / "a"), _folder(tmp_path / "b")
    log_a = _log(a, extra=("[12:00:02]   Matched 26 variants | APOE: E3/E4", "[12:00:02]   CYP2C19: *1/*2",
                           "[12:00:02]   CYP2C9: *1/*1"))
    log_b = _log(b, extra=("[12:00:02]   Matched 543 variants | APOE: E3/E4", "[12:00:02]   CYP2C9: *1/*3"))
    rows = {row[0]: row[1:] for row in _rows(S.compare([("A", a, log_a), ("B", b, log_b)], "Counts and names"))}
    assert rows["Matched N variants \\| APOE"] == ["26 · E3/E4", "543 · E3/E4"]    # the same value, but the counts differ
    assert rows["CYP2C19"] == ["*1/*2", "—"]               # run B never printed it, and CYP2C9 does not stand in for it
    assert rows["CYP2C9"] == ["*1/*1", "*1/*3"]


def test_two_runs_that_differ_only_in_clock_and_timings_keep_only_the_stages_reached(tmp_path):
    a, b = _folder(tmp_path / "a"), _folder(tmp_path / "b")
    log_b = _log(b, audit_s="9.9").replace("[12:00:", "[13:30:")
    rows = _rows(S.compare([("A", a, _log(a)), ("B", b, log_b)], "The same input twice"))
    assert {row[0] for row in rows} == {"Result", "Stages reached"}


def test_main_prints_the_markdown_and_returns_1_for_a_log_it_cannot_read(tmp_path, capsys):
    a, b = _folder(tmp_path / "a"), _folder(tmp_path / "b")
    (tmp_path / "a.log").write_text(_log(a), encoding="utf-8")
    (tmp_path / "b.log").write_text(_log(b, qc="Good"), encoding="utf-8")
    assert S.main(["run", str(a), "--log", str(tmp_path / "a.log"), "--title", "One run"]) == 0
    assert capsys.readouterr().out == S.summarize(a, _log(a), "One run")
    two = ["--run", "A", str(a), str(tmp_path / "a.log"), "--run", "B", str(b), str(tmp_path / "b.log")]
    assert S.main(["compare", *two, "--title", "Two runs"]) == 0
    assert capsys.readouterr().out == S.compare([("A", a, _log(a)), ("B", b, _log(b, qc="Good"))], "Two runs")
    assert S.main(["run", str(a), "--log", str(tmp_path / "missing.log"), "--title", "x"]) == 1
    assert "cannot read a run log" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        S.main(["compare", *two[:4], "--title", "One run is not a comparison"])
