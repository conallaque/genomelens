# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The weekly re-analysis service: what changed since the last check, per run, local only (route 04, lane B, B19, 2026-11-24).

`setup.setup_clinvar` is always replaced or skipped: in a checkout its folder is the shared ClinVar store. Every check here runs on synthetic ClinVar releases and synthetic run folders, week by week; no genome is read.
"""
from __future__ import annotations

import ast
import gzip
import json
import re
import socket
import subprocess
from pathlib import Path

import pytest

from risk import clinical_variants as CV
from risk import clinvar_refresh as CR
from risk import reanalysis as R
from risk import reanalysis_service as S
from risk import variant_watch as VW

ROOT = Path(__file__).resolve().parents[2]
CLNVCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
ONE, TWO = "criteria_provided,_single_submitter", "criteria_provided,_multiple_submitters,_no_conflicts"
B1P = ("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1")
# four weekly releases of one made-up ClinVar: the BRCA2 variant is uncertain, then likely pathogenic, then (the same classification) with more stars, then back to uncertain
REL = {
    "A": ([B1P, ("13", 2000, "G", "A", "Uncertain_significance", ONE, "BRCA2")], "Mon, 05 Oct 2026 22:00:00 GMT"),
    "B": ([B1P, ("13", 2000, "G", "A", "Likely_pathogenic", ONE, "BRCA2")], "Mon, 12 Oct 2026 22:00:00 GMT"),
    "C": ([("17", 1000, "C", "T", "Uncertain_significance", ONE, "BRCA1"), ("13", 2000, "G", "A", "Likely_pathogenic", TWO, "BRCA2")], "Mon, 19 Oct 2026 22:00:00 GMT"),
    "E": ([("17", 1000, "C", "T", "Uncertain_significance", ONE, "BRCA1"), ("13", 2000, "G", "A", "Pathogenic", TWO, "BRCA2")], "Mon, 02 Nov 2026 22:00:00 GMT"),
    "D": ([("17", 1000, "C", "T", "Uncertain_significance", ONE, "BRCA1"), ("13", 2000, "G", "A", "Uncertain_significance", ONE, "BRCA2")], "Mon, 26 Oct 2026 22:00:00 GMT"),
}


@pytest.fixture
def clinvar(tmp_path, monkeypatch):
    d = tmp_path / "clinvar"
    d.mkdir()
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    return d


def install(tmp_path, d, week):
    rows, lm = REL[week]
    src = tmp_path / f"cv_{week}.vcf.gz"
    with gzip.open(src, "wt") as f:
        f.write(CLNVCF_HEAD + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\tCLNSIG={s};CLNREVSTAT={rv};GENEINFO={g}:1;CLNDN=x;CLNVC=single_nucleotide_variant\n"
                                      for i, (c, p, r, a, s, rv, g) in enumerate(rows, 1)))
    CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"))
    (d / "clinvar_plp_grch38.meta.json").write_text(json.dumps({"source_last_modified": lm, "distilled": "2026-10-19T09:00:00"}))


def advance(tmp_path, d, week):
    """The next week's release replaces the table; the one it replaces is archived first, as the refresh does."""
    VW.archive_table("grch38", log=None)
    install(tmp_path, d, week)


def run_folder(tmp_path, name="alpha"):
    vcf = tmp_path / f"{name}.vcf"
    vcf.write_text(VCF_HEAD + "17\t1000\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:30\n13\t2000\t.\tG\tA\t50\tPASS\t.\tGT:DP\t0/1:30\n")
    snap = VW.snapshot(CV.analyze_clinical_variants(str(vcf), "grch38"), "grch38", "h-" + name)
    run = tmp_path / "runs.nosync" / name
    run.mkdir(parents=True)
    (run / "variant_watch.json").write_text(json.dumps(snap))
    return run


@pytest.fixture
def weekly(tmp_path, clinvar):
    """One run made against release A; the table is at A."""
    install(tmp_path, clinvar, "A")
    return run_folder(tmp_path)


def sweep(tmp_path, when, lines=None):
    return S.run([tmp_path / "runs.nosync"], refresh=False, today=when, log=(lines.append if lines is not None else (lambda _m: None)))


def history(run):
    return json.loads((run / S.HISTORY_NAME).read_text())


# ── what is new, what is still different, what is gone ──────────────────────────────────────────

def test_the_first_check_reports_every_change_as_new(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    out = sweep(tmp_path, "2026-10-12")
    (row,) = out["runs"]
    assert out["status"] == "done" and row["status"] == "compared" and row["changes"] == 1 and row["new"] == 1 and row["resolved"] == 0
    h = history(weekly)
    assert [c["date"] for c in h["checks"]] == ["2026-10-12"] and h["last_compared"]["new_keys"] == h["last_compared"]["keys"]
    assert set(h["first_seen"].values()) == {"2026-10-12"}


BRCA2_B = "13:2000:G:A|CLINVAR_RECLASSIFIED|pathogenic|Likely_pathogenic|1|heterozygous"          # the BRCA2 record at release B: likely pathogenic, one review star
BRCA2_C = "13:2000:G:A|CLINVAR_RECLASSIFIED|pathogenic|Likely_pathogenic|2|heterozygous"          # at release C: the same classification with two stars
BRCA1_C = "17:1000:C:T|CLINVAR_RECLASSIFIED|uncertain_acmg|Uncertain_significance|1|heterozygous"   # at release C: BRCA1 downgraded to uncertain


def test_a_later_release_separates_what_is_new_from_what_was_reported_before(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    assert history(weekly)["last_compared"]["keys"] == [BRCA2_B]
    advance(tmp_path, clinvar, "C")
    (row,) = sweep(tmp_path, "2026-10-19")["runs"]
    h = history(weekly)
    lc = h["last_compared"]
    assert lc["keys"] == sorted([BRCA2_C, BRCA1_C]) and lc["new_keys"] == sorted([BRCA2_C, BRCA1_C]) and lc["resolved_keys"] == [BRCA2_B]
    assert (row["changes"], row["new"], row["resolved"]) == (2, 2, 1)
    assert [c["date"] for c in h["checks"]] == ["2026-10-12", "2026-10-19"] and [c["new"] for c in h["checks"]] == [1, 2]
    page = (weekly / S.PAGE_NAME).read_text()
    assert "New or updated at this check (2)" in page and "Changed earlier, still different from the original run (0)" in page and "No longer different (1)" in page


def test_a_change_that_goes_away_is_listed_as_no_longer_different(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    advance(tmp_path, clinvar, "D")                               # BRCA2 is uncertain again, as in the earlier run: it is no longer different (BRCA1 now is)
    (row,) = sweep(tmp_path, "2026-10-26")["runs"]
    h = history(weekly)
    assert row["resolved"] == 1 and h["last_compared"]["resolved_keys"] == [BRCA2_B] and len(h["last_compared"]["resolved_rows"]) == 1
    assert next(iter(h["last_compared"]["resolved_rows"].values()))["gene"] == "BRCA2"
    assert "No longer different (1)" in (weekly / S.PAGE_NAME).read_text()


def test_a_change_that_stands_across_checks_is_still_different_and_keeps_its_first_seen_date(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    advance(tmp_path, clinvar, "C")
    sweep(tmp_path, "2026-10-19")
    advance(tmp_path, clinvar, "E")                               # BRCA1 is as it was at C; BRCA2 has moved again
    sweep(tmp_path, "2026-11-02")
    h = history(weekly)
    lc = h["last_compared"]
    assert BRCA1_C in lc["keys"] and BRCA1_C not in lc["new_keys"] and h["first_seen"][BRCA1_C] == "2026-10-19"
    assert len(lc["new_keys"]) == 1 and lc["new_keys"][0].startswith("13:2000:G:A|") and lc["resolved_keys"] == [BRCA2_C]
    page = (weekly / S.PAGE_NAME).read_text()
    assert "Changed earlier, still different from the original run (1)" in page and "2026-10-19" in page


def test_a_record_that_moves_again_is_a_new_key_and_is_reported_again(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    advance(tmp_path, clinvar, "C")
    sweep(tmp_path, "2026-10-19")
    h = history(weekly)
    assert BRCA2_B != BRCA2_C and BRCA2_C in h["last_compared"]["new_keys"] and h["first_seen"][BRCA2_B] == "2026-10-12" and h["first_seen"][BRCA2_C] == "2026-10-19"


# ── repeating a check ───────────────────────────────────────────────────────────────────────────

def test_the_same_release_again_adds_no_history_line_and_keeps_what_was_new(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    before = history(weekly)
    (row,) = sweep(tmp_path, "2026-10-13")["runs"]
    after = history(weekly)
    assert len(after["checks"]) == len(before["checks"]) == 1
    assert after["last_compared"]["new_keys"] == before["last_compared"]["new_keys"] and row["new"] == 1 and row.get("repeat") is True
    assert after["last_compared"]["date"] == "2026-10-12"


def test_a_check_with_no_newer_release_keeps_the_last_comparison_and_says_which_check_it_is_from(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    # a new run is made against release B: its snapshot now carries the current release, so the next check has nothing to compare
    saved = json.loads((weekly / "variant_watch.json").read_text())
    vcf = tmp_path / "again.vcf"
    vcf.write_text(VCF_HEAD + "17\t1000\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:30\n13\t2000\t.\tG\tA\t50\tPASS\t.\tGT:DP\t0/1:30\n")
    snap = VW.snapshot(CV.analyze_clinical_variants(str(vcf), "grch38"), "grch38", "h-again")
    (weekly / "variant_watch.json").write_text(json.dumps(snap))
    assert snap["clinvar"]["tag"] != saved["clinvar"]["tag"]
    (row,) = sweep(tmp_path, "2026-10-19")["runs"]
    h = history(weekly)
    assert row["status"] == "same_release" and row["changes"] is None
    assert [c["status"] for c in h["checks"]] == ["compared", "same_release"] and h["last_compared"]["date"] == "2026-10-12"
    page = (weekly / S.PAGE_NAME).read_text()
    assert "the check of 2026-10-12" in page and "No newer ClinVar release" in page


def test_a_run_with_nothing_to_compare_gets_a_page_that_says_so(tmp_path, clinvar):
    install(tmp_path, clinvar, "A")
    run = run_folder(tmp_path)                                    # made against the current release
    (row,) = sweep(tmp_path, "2026-10-05")["runs"]
    assert row["status"] == "same_release"
    page = (run / S.PAGE_NAME).read_text()
    assert "No newer ClinVar release" in page and "New or updated" not in page


def test_an_unreadable_history_starts_again_and_loses_nothing_the_page_needs(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    (weekly / S.HISTORY_NAME).write_text("{not json")
    (row,) = sweep(tmp_path, "2026-10-19")["runs"]
    assert row["status"] == "compared" and row["new"] == row["changes"] == 1                  # every change is new again; nothing is dropped
    assert history(weekly)["schema"] == S.SCHEMA


# ── the sweep ───────────────────────────────────────────────────────────────────────────────────

def test_one_unreadable_run_does_not_stop_the_others(tmp_path, clinvar, weekly):
    other = run_folder(tmp_path, "beta")                          # both runs are made against release A, then the table moves on
    advance(tmp_path, clinvar, "B")
    bad = tmp_path / "runs.nosync" / "broken"
    bad.mkdir()
    (bad / "variant_watch.json").write_text("{not json")
    out = sweep(tmp_path, "2026-10-12")["runs"]
    by = {Path(r["run_dir"]).name: r for r in out}
    assert by["broken"]["status"] == "unreadable" and by["alpha"]["status"] == by["beta"]["status"] == "compared"
    assert (weekly / S.PAGE_NAME).exists() and (other / S.PAGE_NAME).exists() and not (bad / S.PAGE_NAME).exists()


def test_a_failed_refresh_stops_before_any_page(tmp_path, clinvar, weekly, monkeypatch):
    advance(tmp_path, clinvar, "B")
    monkeypatch.setattr(CR, "refresh", lambda force=False, log=None: False)
    out = S.run([tmp_path / "runs.nosync"], refresh=True, today="2026-10-12", log=lambda _m: None)
    assert out["status"] == "refresh_incomplete" and out["runs"] == [] and not (weekly / S.PAGE_NAME).exists()
    assert S.main(["--runs", str(tmp_path / "runs.nosync")]) == 1


def test_the_refresh_is_run_once_before_the_sweep_when_asked(tmp_path, clinvar, weekly, monkeypatch):
    advance(tmp_path, clinvar, "B")
    calls = []
    monkeypatch.setattr(CR, "refresh", lambda force=False, log=None: calls.append(force) or True)
    S.run([tmp_path / "runs.nosync"], refresh=True, force=True, today="2026-10-12", log=lambda _m: None)
    assert calls == [True] and (weekly / S.PAGE_NAME).exists()


def test_the_command_line_writes_the_pages_and_exits_zero(tmp_path, clinvar, weekly, capsys):
    advance(tmp_path, clinvar, "B")
    assert S.main(["--no-refresh", "--date", "2026-10-12", "--runs", str(tmp_path / "runs.nosync")]) == 0
    assert (weekly / S.PAGE_NAME).exists() and history(weekly)["checks"][0]["date"] == "2026-10-12"


# ── local only, nothing outbound ────────────────────────────────────────────────────────────────

def test_a_sweep_without_the_refresh_works_with_every_network_call_refused(tmp_path, clinvar, weekly, monkeypatch):
    advance(tmp_path, clinvar, "B")

    def refused(*_a, **_k):
        raise AssertionError("network used")
    for name in ("socket", "create_connection", "getaddrinfo", "gethostbyname"):
        monkeypatch.setattr(socket, name, refused)
    (row,) = sweep(tmp_path, "2026-10-12")["runs"]
    assert row["status"] == "compared" and (weekly / S.PAGE_NAME).exists()


def test_the_service_module_imports_no_network_library():
    tree = ast.parse((ROOT / "risk" / "reanalysis_service.py").read_text())
    names = {n.name.split(".")[0] for node in ast.walk(tree) if isinstance(node, ast.Import) for n in node.names}
    names |= {node.module.split(".")[0] for node in ast.walk(tree) if isinstance(node, ast.ImportFrom) and node.module}
    forbidden = {"socket", "http", "urllib", "requests", "httpx", "ftplib", "smtplib", "ssl", "webbrowser", "subprocess", "asyncio", "aiohttp", "paramiko", "boto3", "setup"}
    assert not names & forbidden, sorted(names & forbidden)
    assert {n for n in names if n in ("risk", "core", "tools", "pipeline", "report", "econ")} <= {"risk", "core"}        # it reaches the re-check, the sweep and the file writer, nothing else


def test_the_page_loads_nothing_from_anywhere(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    page = (weekly / S.PAGE_NAME).read_text()
    assert not re.search(r"<script|<link|<img|<iframe|<embed|@import|url\(|src=|href=|https?://|//[a-z]", page, re.I), "the page must reference nothing"
    assert "Nothing in this page was sent anywhere" in page


def test_the_log_has_counts_and_statuses_only(tmp_path, clinvar, weekly):
    other = run_folder(tmp_path, "beta")
    advance(tmp_path, clinvar, "B")
    lines: list[str] = []
    sweep(tmp_path, "2026-10-12", lines)
    text = "\n".join(lines)
    assert "Done: compared 2; 2 change(s) new at this check" in text
    for forbidden in ("BRCA1", "BRCA2", "alpha", "beta", str(tmp_path), "17-1000", "13-2000", "1000", "2000"):
        assert forbidden not in text, forbidden
    assert other.exists()


def test_the_history_and_the_page_are_private_files(tmp_path, clinvar, weekly):
    from tools.dev import privacy_guard
    paths = [p for n in (S.HISTORY_NAME, S.PAGE_NAME) for p in (n, f"out/{n}", f"some/run/{n}")]
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(paths), capture_output=True, text=True)
    assert set(done.stdout.split()) == set(paths)
    assert {p for p, _ in privacy_guard.check(paths)} == set(paths)
    assert not privacy_guard.check(["risk/reanalysis_service.py", "tests/unit/test_reanalysis_service.py"])


def test_the_re_check_files_are_still_written_beside_the_new_ones(tmp_path, clinvar, weekly):
    advance(tmp_path, clinvar, "B")
    sweep(tmp_path, "2026-10-12")
    assert {R.JSON_NAME, R.HTML_NAME, S.HISTORY_NAME, S.PAGE_NAME, "variant_watch.json"} <= {p.name for p in weekly.iterdir()}


def test_the_template_job_runs_the_service(tmp_path):
    from tools.scheduling import render as RD
    assert RD.DEFAULT_MODULE == "risk.reanalysis_service"
    assert RD.render("systemd", runs=[str(tmp_path)], repo=tmp_path, python="/x/py")["genomelens-clinvar-refresh.service"].count("risk.reanalysis_service") == 1
