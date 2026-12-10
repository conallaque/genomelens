# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The scheduled ClinVar refresh and re-check (route 04, lane B, B6, 2026-11-23).

`setup.setup_clinvar` is always replaced here: in a checkout its folder is the shared ClinVar store, so a real call would
download and rewrite it. The sweep runs on synthetic ClinVar releases and synthetic run folders; no genome is read.
"""
from __future__ import annotations

import gzip
import json
import plistlib

import pytest

from risk import clinical_variants as CV
from risk import clinvar_refresh as CR
from risk import reanalysis as R
from risk import variant_watch as VW
from tools.scheduling import render as RD

CLNVCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
ONE, TWO = "criteria_provided,_single_submitter", "criteria_provided,_multiple_submitters,_no_conflicts"
REL_A = [("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1"), ("13", 2000, "G", "A", "Uncertain_significance", ONE, "BRCA2")]
REL_B = [("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1"), ("13", 2000, "G", "A", "Likely_pathogenic", TWO, "BRCA2")]


@pytest.fixture
def clinvar(tmp_path, monkeypatch):
    d = tmp_path / "clinvar"
    d.mkdir()
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    return d


def _install(tmp_path, d, rows, lm):
    src = tmp_path / f"cv{lm[5:7]}.vcf.gz"
    with gzip.open(src, "wt") as f:
        f.write(CLNVCF_HEAD + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\tCLNSIG={s};CLNREVSTAT={rv};GENEINFO={g}:1;CLNDN=x;"
                                      "CLNVC=single_nucleotide_variant\n" for i, (c, p, r, a, s, rv, g) in enumerate(rows, 1)))
    CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"))
    (d / "clinvar_plp_grch38.meta.json").write_text(json.dumps({"source_last_modified": lm, "distilled": "2026-10-19T09:00:00"}))


def _run_folder(tmp_path, name):
    vcf = tmp_path / f"{name}.vcf"
    vcf.write_text(VCF_HEAD + "17\t1000\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:30\n13\t2000\t.\tG\tA\t50\tPASS\t.\tGT:DP\t0/1:30\n")
    snap = VW.snapshot(CV.analyze_clinical_variants(str(vcf), "grch38"), "grch38", "h-" + name)
    run = tmp_path / "runs.nosync" / name
    run.mkdir(parents=True)
    (run / "variant_watch.json").write_text(json.dumps(snap))
    return run


@pytest.fixture
def two_runs(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    runs = [_run_folder(tmp_path, "alpha"), _run_folder(tmp_path, "beta")]
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, REL_B, "Mon, 12 Oct 2026 22:00:00 GMT")
    return runs


# ── the refresh, wrapped unchanged ──────────────────────────────────────────────────────────────────────────────────────
def test_the_refresh_is_the_existing_function_with_its_log_timestamped(monkeypatch):
    import setup
    seen = {}

    def fake(force=False):
        seen["force"] = force
        setup.log("  grch38: up to date")
        return True
    monkeypatch.setattr(setup, "setup_clinvar", fake)
    original = setup.log
    lines: list[str] = []
    assert CR.refresh(force=True, log=lines.append) is True
    assert seen == {"force": True} and lines == ["  grch38: up to date"] and setup.log is original


def test_a_stamped_line_carries_the_date_and_time(capsys):
    CR.stamped("hello")
    out = capsys.readouterr().out
    assert out.startswith("[20") and out.rstrip().endswith("] hello")


def test_a_failed_refresh_stops_before_the_sweep_and_exits_1(monkeypatch, tmp_path):
    import setup
    monkeypatch.setattr(setup, "setup_clinvar", lambda force=False: False)
    monkeypatch.setattr(CR, "sweep", lambda *a, **k: pytest.fail("no sweep after a failed refresh"))
    assert CR.main(["--runs", str(tmp_path)]) == 1


def test_the_entry_point_never_rewrites_the_setup_manifest(monkeypatch, tmp_path):
    import setup
    monkeypatch.setattr(setup, "setup_clinvar", lambda force=False: True)
    monkeypatch.setattr(setup, "write_manifest", lambda *a, **k: pytest.fail("the manifest must not be rewritten"))
    assert CR.main(["--runs", str(tmp_path)]) == 0


def test_no_refresh_skips_the_download(monkeypatch, tmp_path):
    import setup
    monkeypatch.setattr(setup, "setup_clinvar", lambda force=False: pytest.fail("no refresh with --no-refresh"))
    assert CR.main(["--no-refresh", "--runs", str(tmp_path)]) == 0


# ── finding the runs ────────────────────────────────────────────────────────────────────────────────────────────────────
def test_run_folders_are_found_below_their_roots_within_the_depth_limit(tmp_path):
    for rel in ("a", "b/c", "b/c/d/e/f", ".hidden/x", "no_snapshot"):
        (tmp_path / rel).mkdir(parents=True, exist_ok=True)
    for rel in ("a", "b/c", "b/c/d/e/f", ".hidden/x"):
        (tmp_path / rel / "variant_watch.json").write_text("{}")
    found = CR.find_run_folders([tmp_path, tmp_path / "missing"])
    assert found == [tmp_path / "a", tmp_path / "b" / "c"]


# ── the sweep ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_every_run_is_rechecked_and_the_tables_are_read_once(two_runs, monkeypatch):
    calls = []
    real = R.current_records
    monkeypatch.setattr(R, "current_records", lambda build, keys: calls.append(build) or real(build, keys))
    rows = CR.sweep(two_runs, log=lambda *a: None)
    assert calls == ["grch38"]
    assert [(r["status"], r["clinvar_changes"]) for r in rows] == [("compared", 1), ("compared", 1)]
    for run in two_runs:
        res = json.loads((run / "reanalysis.json").read_text())
        assert res["status"] == "compared" and res["news"][0]["variant"] == "13:2000:G:A"
        assert sorted(p.name for p in run.iterdir()) == ["reanalysis.html", "reanalysis.json", "variant_watch.json"]


def test_a_folder_that_cannot_be_read_does_not_stop_the_others(two_runs, tmp_path):
    bad = tmp_path / "runs.nosync" / "broken"
    bad.mkdir()
    (bad / "variant_watch.json").write_text("not json")
    rows = {r["run_dir"]: r for r in CR.sweep([bad, *two_runs], log=lambda *a: None)}
    assert rows[str(bad)]["status"] == "unreadable"
    assert all(rows[str(r)]["status"] == "compared" for r in two_runs)


def test_the_main_entry_sweeps_the_named_roots(two_runs, monkeypatch, capsys):
    import setup
    monkeypatch.setattr(setup, "setup_clinvar", lambda force=False: True)
    assert CR.main(["--runs", str(two_runs[0].parent)]) == 0
    out = capsys.readouterr().out
    assert "Re-checking 2 saved run(s)" in out and "Done: compared 2" in out


def test_the_watch_archive_is_kept_as_long_as_the_main_table():
    assert VW.WATCH_ARCHIVE_KEEP == VW.ARCHIVE_KEEP == 52


# ── the templates ───────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_templates_carry_no_ones_paths():
    for name in (*RD.TEMPLATES["launchd"], *RD.TEMPLATES["systemd"]):
        text = (RD.HERE / name).read_text()
        assert "/Users/" not in text and "/home/" not in text, name


def test_the_launchd_job_runs_the_entry_point_weekly_on_the_named_roots(tmp_path):
    (plist,) = RD.render("launchd", runs=[str(tmp_path / "r1"), str(tmp_path / "r 2")], repo=tmp_path,
                         python="/x/python3", log=str(tmp_path / "j.log")).values()
    d = plistlib.loads(plist.encode())
    assert d["ProgramArguments"] == ["/x/python3", "-m", "risk.reanalysis_service", "--runs", str(tmp_path / "r1"),
                                     str(tmp_path / "r 2")]       # the service, which writes the pages too (B19); `module=` picks the plain refresh
    assert d["WorkingDirectory"] == str(tmp_path.resolve()) and d["StartCalendarInterval"] == {"Weekday": 1, "Hour": 9}
    assert d["StandardOutPath"] == str(tmp_path / "j.log") and d["RunAtLoad"] is False


def test_the_systemd_units_run_the_entry_point_weekly(tmp_path):
    units = RD.render("systemd", runs=[str(tmp_path / "r 1")], repo=tmp_path, python="/x/python3")
    service, timer = units["genomelens-clinvar-refresh.service"], units["genomelens-clinvar-refresh.timer"]
    assert f'ExecStart=/x/python3 -m risk.reanalysis_service --runs "{tmp_path / "r 1"}"' in service
    assert "OnCalendar=Mon *-*-* 09:00:00" in timer and "Persistent=true" in timer


def test_the_plain_refresh_can_still_be_scheduled_and_no_other_module_can(tmp_path):
    (plist,) = RD.render("launchd", runs=[str(tmp_path / "r")], repo=tmp_path, python="/x/python3", module="risk.clinvar_refresh").values()
    assert plistlib.loads(plist.encode())["ProgramArguments"][:3] == ["/x/python3", "-m", "risk.clinvar_refresh"]
    service = RD.render("systemd", runs=[str(tmp_path / "r")], repo=tmp_path, python="/x/python3", module="risk.clinvar_refresh")["genomelens-clinvar-refresh.service"]
    assert "ExecStart=/x/python3 -m risk.clinvar_refresh --runs" in service
    with pytest.raises(ValueError, match="unknown module"):
        RD.render("launchd", runs=[str(tmp_path / "r")], module="os.system")


def test_rendering_without_runs_is_refused():
    with pytest.raises(ValueError, match="--runs"):
        RD.render("launchd", runs=[])
