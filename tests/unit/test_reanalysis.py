# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reanalysis (route 04, B1, 2026-11-22): a saved variant-watch snapshot re-checked against a newer ClinVar release.

Every test runs on synthetic ClinVar releases and synthetic VCFs; no genome is read. The central check is an oracle: re-checking
the saved snapshot must label every change exactly as a real re-run of the genome against the newer release does, except the one
class a snapshot cannot hold (a carried variant ClinVar had not classified before), which the result must name.
"""
from __future__ import annotations

import gzip
import json
import subprocess
from pathlib import Path

import pytest

from risk import clinical_variants as CV
from risk import reanalysis as R
from risk import variant_watch as VW

ROOT = Path(__file__).resolve().parents[2]
CLNVCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
ONE = "criteria_provided,_single_submitter"
TWO = "criteria_provided,_multiple_submitters,_no_conflicts"
NONE = "no_assertion_criteria_provided"


def _clinvar_vcf(path, rows):
    """rows: (chrom, pos, ref, alt, CLNSIG, CLNREVSTAT, gene, condition)"""
    lines = [CLNVCF_HEAD]
    for i, (c, p, r, a, sig, rev, gene, cond) in enumerate(rows, 1):
        lines.append(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\tCLNSIG={sig};CLNREVSTAT={rev};GENEINFO={gene}:1;CLNDN={cond};"
                     "CLNVC=single_nucleotide_variant\n")
    with gzip.open(path, "wt") as f:
        f.write("".join(lines))


# Release A (old) and release B (new). The person carries every variant below except 1:600 (only in B, not carried).
REL_A = [
    ("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1", "HBOC"),                       # actionable, unchanged
    ("13", 2000, "G", "A", "Uncertain_significance", ONE, "BRCA2", "HBOC"),           # ACMG uncertain -> pathogenic in B
    ("7", 3000, "A", "G", "Pathogenic", ONE, "CFTR", "Cystic_fibrosis"),              # carrier -> benign in B (dropped)
    ("2", 4000, "G", "A", "Uncertain_significance", ONE, "GENEB", "x"),               # watch U -> conflicting in B
    ("3", 5000, "T", "C", "Conflicting_classifications_of_pathogenicity",
     "criteria_provided,_conflicting_classifications", "GENEC", "x"),                 # watch C, unchanged
    ("19", 6000, "C", "G", "Pathogenic", NONE, "VSX1", "Keratoconus"),                # zero-star corneal: noted only
    ("9", 7000, "A", "C", "Pathogenic", ONE, "LDLR", "FH"),                           # actionable, gains a star in B
]
REL_B = [
    ("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1", "HBOC"),
    ("13", 2000, "G", "A", "Likely_pathogenic", TWO, "BRCA2", "HBOC"),
    ("7", 3000, "A", "G", "Benign", ONE, "CFTR", "Cystic_fibrosis"),
    ("2", 4000, "G", "A", "Conflicting_classifications_of_pathogenicity",
     "criteria_provided,_conflicting_classifications", "GENEB", "x"),
    ("3", 5000, "T", "C", "Conflicting_classifications_of_pathogenicity",
     "criteria_provided,_conflicting_classifications", "GENEC", "x"),
    ("19", 6000, "C", "G", "Pathogenic", NONE, "VSX1", "Keratoconus"),
    ("9", 7000, "A", "C", "Pathogenic", TWO, "LDLR", "FH"),
    ("12", 8000, "T", "A", "Pathogenic", ONE, "MYH7", "HCM"),                         # NEW record for a carried variant
    ("1", 600, "A", "T", "Pathogenic", ONE, "GENEZ", "x"),                            # not carried
]
PERSON = [(c, p, ".", r, a, 50, "PASS", ".", "GT:DP", "0/1:30")
          for c, p, r, a in (("17", 1000, "C", "T"), ("13", 2000, "G", "A"), ("7", 3000, "A", "G"), ("2", 4000, "G", "A"),
                             ("3", 5000, "T", "C"), ("19", 6000, "C", "G"), ("9", 7000, "A", "C"), ("12", 8000, "T", "A"))]
A_DATE, B_DATE = "Mon, 05 Oct 2026 22:00:00 GMT", "Mon, 12 Oct 2026 22:00:00 GMT"


@pytest.fixture
def clinvar(tmp_path, monkeypatch):
    d = tmp_path / "clinvar"
    d.mkdir()
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    return d


def _install(tmp_path, d, rows, lm, name, build="grch38"):
    src = tmp_path / f"{name}.clinvar.vcf.gz"
    _clinvar_vcf(src, rows)
    CV.distill_clinvar_vcf(str(src), str(d / f"clinvar_plp_{build}.tsv.gz"), log=None,
                           watch_path=str(d / f"clinvar_watch_{build}.tsv.gz"))
    (d / f"clinvar_plp_{build}.meta.json").write_text(json.dumps({"source_last_modified": lm, "distilled": "2026-10-19T09:00:00"}))


def _screen(tmp_path, name, lines=PERSON):
    p = tmp_path / f"{name}.vcf"
    p.write_text(VCF_HEAD + "".join("\t".join(map(str, line)) + "\n" for line in lines))
    return CV.analyze_clinical_variants(str(p), "grch38")


def _snapshot(tmp_path, name, input_hash="h1"):
    return VW.snapshot(_screen(tmp_path, name), "grch38", input_hash)


@pytest.fixture
def saved_a(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, A_DATE, "a")
    return _snapshot(tmp_path, "a")


# ── re-labeling reproduces the screen ─────────────────────────────────────────────────────────────────────────────────────
def test_relabeling_against_the_same_release_reproduces_the_saved_snapshot(saved_a):
    assert {m["kind"] for m in saved_a["matches"].values()} == {"pathogenic", "uncertain_acmg", "watch_uncertain",
                                                                "watch_conflicting", "zero_star"}
    records = R.current_records("grch38", R.saved_keys(saved_a))
    relabeled = R.relabel(saved_a, records)
    assert relabeled["matches"] == saved_a["matches"]
    assert [(r["gene"], r["state"]) for r in relabeled["gene_status"]] == [(r["gene"], r["state"]) for r in saved_a["gene_status"]]
    assert relabeled["smn"] == saved_a["smn"] and relabeled["input_hash"] == R.SAME_SNAPSHOT


def test_on_the_same_release_there_is_nothing_to_recheck(saved_a):
    res = R.reanalyze_snapshot(saved_a)
    assert res["status"] == "same_release" and res["changes"] == [] and "No newer ClinVar release" in res["status_text"]


# ── the oracle: a real re-run of the genome against the newer release ─────────────────────────────────────────────────────
def test_the_recheck_labels_every_change_as_a_real_rerun_does_except_what_it_cannot_see(tmp_path, clinvar, saved_a):
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, REL_B, B_DATE, "b")
    rerun = VW.diff(saved_a, _snapshot(tmp_path, "b"))
    res = R.reanalyze_snapshot(saved_a)
    assert res["status"] == "compared" and res["saved"]["clinvar"] == "20261005" and res["current"]["clinvar"] == "20261012"
    truth = {r["variant"]: (r["cause"], r["direction"], r["to"]) for r in rerun["changes"]}
    got = {r["variant"]: (r["cause"], r["direction"], r["to"]) for r in res["changes"]}
    unseen = {"12:8000:T:A"}                                   # newly in ClinVar for a variant the person carries
    assert truth["12:8000:T:A"][0] == "CLINVAR_NEW_RECORD"
    assert got == {k: v for k, v in truth.items() if k not in unseen}
    assert set(got) == {"13:2000:G:A", "7:3000:A:G", "2:4000:G:A", "9:7000:A:C"}
    assert got["13:2000:G:A"][:2] == ("CLINVAR_RECLASSIFIED", "UPGRADED")
    assert got["7:3000:A:G"][:2] == ("CLINVAR_DROPPED", "NO_LONGER_MATCHED")
    assert got["2:4000:G:A"][:2] == ("CLINVAR_RECLASSIFIED", "RECLASSIFIED_SAME_TIER")
    assert got["9:7000:A:C"][:2] == ("CLINVAR_RECLASSIFIED", "REVIEW_STARS_CHANGED")
    assert len(res["news"]) == 4 and res["counts"] == {"CLINVAR_DROPPED": 1, "CLINVAR_RECLASSIFIED": 3}
    by = {r["variant"]: r for r in res["changes"]}
    assert by["13:2000:G:A"]["saved_record"]["significance"] == "Uncertain_significance"
    assert by["13:2000:G:A"]["current_record"]["significance"] == "Likely_pathogenic"
    # the gene-level states follow the re-labeled matches
    assert {g["gene"]: (g["from"], g["to"]) for g in res["gene_status_changes"]} == {"BRCA2": ("UNCERTAIN_ONLY",
                                                                                              "PATHOGENIC_MATCHED")}


def test_the_class_it_cannot_see_is_named_in_the_json_and_on_the_page(tmp_path, clinvar, saved_a):
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, REL_B, B_DATE, "b")
    res = R.reanalyze_snapshot(saved_a)
    first = res["cannot_see"][0]
    assert first["id"] == "newly_classified" and "had not classified" in first["text"] and "never the genome" in first["text"]
    page = R.render_html(res)
    assert "What this re-check cannot see" in page and "had not classified" in page
    assert "re-running the analysis on the original file" in page.lower()


def test_without_the_earlier_release_archived_the_changes_are_shown_but_unattributed(tmp_path, clinvar, saved_a):
    _install(tmp_path, clinvar, REL_B, B_DATE, "b")              # no archive_table before the refresh
    res = R.reanalyze_snapshot(saved_a)
    assert {r["cause"] for r in res["changes"]} == {"UNATTRIBUTED"} and res["news"] == []
    assert len(res["changes"]) == 4 and all(r["saved_record"] or r["current_record"] for r in res["changes"])


def test_an_earlier_run_with_no_input_hash_is_still_the_same_input(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, A_DATE, "a")
    saved = _snapshot(tmp_path, "a", input_hash=None)
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, REL_B, B_DATE, "b")
    causes = {r["cause"] for r in R.reanalyze_snapshot(saved)["changes"]}
    assert "INPUT_CHANGE" not in causes and causes == {"CLINVAR_RECLASSIFIED", "CLINVAR_DROPPED"}


def test_a_watched_variant_whose_earlier_watch_table_was_pruned_is_unattributed(tmp_path, clinvar, saved_a, monkeypatch):
    VW.archive_table("grch38", log=None)
    (clinvar / "archive" / "clinvar_watch_grch38_20261005.tsv.gz").unlink()
    _install(tmp_path, clinvar, REL_B, B_DATE, "b")
    by = {r["variant"]: r["cause"] for r in R.reanalyze_snapshot(saved_a)["changes"]}
    assert by["2:4000:G:A"] == "UNATTRIBUTED" and by["13:2000:G:A"] == "CLINVAR_RECLASSIFIED"


# ── states and limits ─────────────────────────────────────────────────────────────────────────────────────────────────────
def test_a_grch37_run_is_checked_against_the_grch37_tables(tmp_path, clinvar, saved_a):
    saved = dict(saved_a, clinvar=dict(saved_a["clinvar"], build="grch37"))
    res = R.reanalyze_snapshot(saved)
    assert res["build"] == "grch37" and res["status"] == "no_current_table" and "grch37" in res["status_text"]


def test_a_current_table_older_than_the_saved_one_is_refused(tmp_path, clinvar, saved_a):
    saved = dict(saved_a, clinvar=dict(saved_a["clinvar"], tag="20261231"))
    assert R.reanalyze_snapshot(saved)["status"] == "current_release_older"


def test_a_gene_the_earlier_run_never_measured_is_not_called_empty(tmp_path, clinvar, saved_a):
    saved = dict(saved_a, gene_status=[r for r in saved_a["gene_status"] if r["gene"] != "TTR"])
    relabeled = R.relabel(saved, R.current_records("grch38", R.saved_keys(saved)))
    ttr = next(r for r in relabeled["gene_status"] if r["gene"] == "TTR")
    assert ttr["state"] == "NOT_IN_EARLIER_RUN" and ttr["coverage_as_of"] == "20261005"


def test_with_no_watch_entries_saved_the_result_says_they_may_never_have_been_looked_for(saved_a):
    saved = dict(saved_a, matches={k: v for k, v in saved_a["matches"].items() if not v["kind"].startswith("watch_")})
    ids = [c["id"] for c in R.cannot_see(saved)]
    assert ids[0] == "newly_classified" and "watch_table" in ids
    assert "watch_table" not in [c["id"] for c in R.cannot_see(saved_a)]


def test_a_folder_without_a_snapshot_is_refused(tmp_path):
    with pytest.raises(R.ReanalysisError, match="variant_watch.json"):
        R.load_snapshot(tmp_path)
    assert R.main([str(tmp_path), "--no-write"]) == 2


# ── the command line and its outputs ──────────────────────────────────────────────────────────────────────────────────────
def test_the_command_writes_both_files_into_the_run_folder_as_personal_artifacts(tmp_path, clinvar, saved_a, capsys):
    from core import artifact_emission as ae
    run = tmp_path / "run"
    run.mkdir()
    (run / "variant_watch.json").write_text(json.dumps(saved_a))
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, REL_B, B_DATE, "b")
    assert R.main([str(run)]) == 0
    res = json.loads((run / "reanalysis.json").read_text())
    assert res["schema"] == R.SCHEMA and res["status"] == "compared" and len(res["news"]) == 4
    assert "What this re-check cannot see" in (run / "reanalysis.html").read_text()
    est = ae.establishment()
    assert est.classification is ae.DataClassification.PRIVATE_PERSONAL and est.established_by == R.WRITER_ID
    assert "CLINVAR_RECLASSIFIED" in capsys.readouterr().out


def test_no_write_leaves_the_run_folder_untouched(tmp_path, clinvar, saved_a):
    run = tmp_path / "run"
    run.mkdir()
    (run / "variant_watch.json").write_text(json.dumps(saved_a))
    assert R.main([str(run), "--no-write", "--json"]) == 0
    assert sorted(p.name for p in run.iterdir()) == ["variant_watch.json"]


def test_the_outputs_are_ignored_by_git_and_refused_by_the_privacy_guard():
    from tools.dev import privacy_guard
    paths = [p for n in (R.JSON_NAME, R.HTML_NAME) for p in (n, f"out/{n}", f"some/run/{n}")]
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(paths), capture_output=True, text=True)
    assert set(done.stdout.split()) == set(paths)
    assert {p for p, _ in privacy_guard.check(paths)} == set(paths)
    assert not privacy_guard.check(["risk/reanalysis.py", "tests/unit/test_reanalysis.py"])
