# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A complete re-check without the genome (route 04, lane B, B8, 2026-11-23).

At run time the ClinVar screen keeps every allele the file says the person carries and the stretches it reads; the
variant-watch writer puts them in the run folder; `risk.reanalysis` reads them in place of the genome. SYNTHETIC DATA: two
ClinVar releases distilled from synthetic VCFs, and a synthetic gVCF; no genome is read.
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
ONE, TWO = "criteria_provided,_single_submitter", "criteria_provided,_multiple_submitters,_no_conflicts"
#: release A (old) and B (new). The person carries 17:1000, 13:2000, 12:8000, 5:600 (an indel) and 9:7000.
REL_A = [("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1"), ("13", 2000, "G", "A", "Uncertain_significance", ONE, "BRCA2")]
REL_B = [("17", 1000, "C", "T", "Pathogenic", TWO, "BRCA1"), ("13", 2000, "G", "A", "Likely_pathogenic", TWO, "BRCA2"),
         ("12", 8000, "T", "A", "Pathogenic", ONE, "MYH7"),               # NEW for a carried variant: B1 could not see it
         ("5", 600, "AT", "A", "Uncertain_significance", ONE, "GENEE"),   # NEW watch record for a carried indel
         ("17", 1500, "G", "A", "Pathogenic", ONE, "BRCA1"),              # a new site inside a reference block, not carried
         ("17", 9000, "C", "G", "Pathogenic", ONE, "BRCA1")]              # a new site the file never read
GVCF = [("17", 1, ".", "A", "<NON_REF>", ".", "PASS", "END=999", "GT:DP", "0/0:30"),
        ("17", 1000, ".", "C", "T", 50, "PASS", ".", "GT:DP", "0/1:30"),
        ("17", 1001, ".", "A", "<NON_REF>", ".", "PASS", "END=5000", "GT:DP", "0/0:30"),
        ("13", 2000, ".", "G", "A", 50, "PASS", ".", "GT:DP", "0/1:30"),
        ("12", 8000, ".", "T", "A", 50, "PASS", ".", "GT:DP", "1/1:30"),
        ("5", 600, ".", "AT", "A", 50, "PASS", ".", "GT:DP", "0/1:30"),
        ("9", 7000, ".", "A", "C", 50, "PASS", ".", "GT:DP", "0/1:30")]
A_DATE, B_DATE = "Mon, 05 Oct 2026 22:00:00 GMT", "Mon, 12 Oct 2026 22:00:00 GMT"


@pytest.fixture
def clinvar(tmp_path, monkeypatch):
    d = tmp_path / "clinvar"
    d.mkdir()
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    R._TABLE_CACHE.clear()
    return d


def _install(tmp_path, d, rows, lm):
    src = tmp_path / f"cv{lm[5:7]}.vcf.gz"
    with gzip.open(src, "wt") as f:
        f.write(CLNVCF_HEAD + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\tCLNSIG={s};CLNREVSTAT={rv};GENEINFO={g}:1;CLNDN=x;"
                                      "CLNVC=single_nucleotide_variant\n" for i, (c, p, r, a, s, rv, g) in enumerate(rows, 1)))
    CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"))
    (d / "clinvar_plp_grch38.meta.json").write_text(json.dumps({"source_last_modified": lm, "distilled": "2026-10-19T09:00:00"}))
    R._TABLE_CACHE.clear()


def _screen(tmp_path, name, lines=GVCF):
    p = tmp_path / f"{name}.vcf"
    p.write_text(VCF_HEAD + "".join("\t".join(map(str, line)) + "\n" for line in lines))
    return CV.analyze_clinical_variants(str(p), "grch38")


def _run(tmp_path, name, lines=GVCF):
    """A run folder as the pipeline leaves it: the screen, then the variant-watch writer."""
    from pipeline.common import _write_variant_watch
    run = tmp_path / "runs.nosync" / name
    run.mkdir(parents=True)
    cvr = _screen(tmp_path, name, lines)
    _write_variant_watch(cvr, "grch38", {"file_hash": "h1"}, str(run / "report.html"), lambda *a: None)
    return run, cvr


# ── the screen keeps them, and nothing prints them ───────────────────────────────────────────────────────────────────
def test_the_screen_keeps_every_carried_allele_and_never_prints_one(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, A_DATE)
    r = _screen(tmp_path, "a")
    rec = r["_carried_record"]
    assert rec.n_carried == 5 and rec.n_intervals >= 2
    assert repr(rec) == str(rec) and "content not shown" in repr(rec)
    text = json.dumps(r, default=str)
    assert "12\\t8000" not in text and "9\\t7000" not in text and "CarriedRecord(n_carried=5" in text
    lines = gzip.decompress(rec.carried_gz).decode().splitlines()
    assert sorted(lines) == sorted(["17\t1000\tC\tT\theterozygous", "13\t2000\tG\tA\theterozygous", "12\t8000\tT\tA\thomozygous",
                                    "5\t600\tAT\tA\theterozygous", "9\t7000\tA\tC\theterozygous"])


def test_a_file_with_no_sample_column_keeps_nothing(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, A_DATE)
    sites = [line[:8] for line in GVCF if not line[4].startswith("<")]
    p = tmp_path / "sites.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 + "".join("\t".join(map(str, s)) + "\n" for s in sites))
    assert "_carried_record" not in CV.analyze_clinical_variants(str(p), "grch38")


# ── the writer puts them in the run folder ───────────────────────────────────────────────────────────────────────────
def test_the_writer_puts_both_files_beside_the_snapshot_and_takes_them_off_the_result(tmp_path, clinvar):
    import hashlib
    _install(tmp_path, clinvar, REL_A, A_DATE)
    run, cvr = _run(tmp_path, "a")
    assert "_carried_record" not in cvr
    snap = json.loads((run / "variant_watch.json").read_text())
    ptr = snap["carried_variants"]
    carried = run / VW.CARRIED_NAME
    assert ptr["file"] == VW.CARRIED_NAME and ptr["n"] == 5 and ptr["sha256"] == hashlib.sha256(carried.read_bytes()).hexdigest()
    with gzip.open(carried, "rt") as fh:
        head = fh.readline()
    assert head.startswith("# GENOMELENS CARRIED VARIANTS. AS SENSITIVE AS THE GENOME")
    bed = run / VW.READABLE_NAME
    assert ptr["readable_intervals"]["file"] == VW.READABLE_NAME
    with gzip.open(bed, "rt") as fh:
        body = [line for line in fh.read().splitlines() if not line.startswith("#")]
    assert "17\t0\t5000" in body                                  # 1..999, the call at 1000 and 1001..5000, merged


def test_a_variants_only_file_gets_no_readable_stretches(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, A_DATE)
    run, _ = _run(tmp_path, "v", [line for line in GVCF if not line[4].startswith("<")])
    snap = json.loads((run / "variant_watch.json").read_text())
    assert snap["carried_variants"]["readable_intervals"] is None and not (run / VW.READABLE_NAME).exists()
    assert (run / VW.CARRIED_NAME).exists()


def test_a_failed_write_of_the_kept_files_never_costs_the_snapshot(tmp_path, clinvar, monkeypatch):
    from pipeline import common
    _install(tmp_path, clinvar, REL_A, A_DATE)

    def refuse(*a, **k):
        raise OSError("refused")
    monkeypatch.setattr(common, "emit_bytes", refuse)
    run, _ = _run(tmp_path, "f")
    snap = json.loads((run / "variant_watch.json").read_text())
    assert "carried_variants" not in snap and snap["matches"]
    assert not (run / VW.CARRIED_NAME).exists() and not (run / VW.READABLE_NAME).exists()
    assert R.reanalyze(run)["kept_files"]["carried_variants"] is False


def test_a_reused_folder_keeps_no_file_from_another_input(tmp_path, clinvar):
    from pipeline.common import _write_variant_watch
    _install(tmp_path, clinvar, REL_A, A_DATE)
    run, _ = _run(tmp_path, "g")

    def rerun(name, head, lines):
        p = tmp_path / f"{name}.vcf"
        p.write_text(head + "".join("\t".join(map(str, line)) + "\n" for line in lines))
        _write_variant_watch(CV.analyze_clinical_variants(str(p), "grch38"), "grch38", {"file_hash": name},
                             str(run / "report.html"), lambda *a: None)
        return json.loads((run / "variant_watch.json").read_text())
    calls = [line for line in GVCF if not line[4].startswith("<")]
    snap = rerun("calls", VCF_HEAD, calls)                                      # variants only: no stretches of its own
    assert snap["carried_variants"]["readable_intervals"] is None and not (run / VW.READABLE_NAME).exists()
    snap = rerun("sites", CLNVCF_HEAD, [line[:8] for line in calls])            # no sample column: nothing carried
    assert "carried_variants" not in snap and not (run / VW.CARRIED_NAME).exists()


def test_a_block_whose_stated_minimum_depth_is_zero_is_not_read(tmp_path, clinvar):
    """MIN_DP 0 means a base inside the block was not read, whatever the block's DP says. The site coverage and the kept
    stretches use the same rule, so they agree."""
    _install(tmp_path, clinvar, REL_B, B_DATE)
    gap = list(GVCF)
    gap[2] = ("17", 1001, ".", "A", "<NON_REF>", ".", "PASS", "END=5000", "GT:DP:MIN_DP", "0/0:30:0")
    r = _screen(tmp_path, "gap", gap)
    assert r["site_coverage"]["genes"]["BRCA1"]["sites_read"] == 1          # the call at 1000; 1500 is in the unread block
    body = gzip.decompress(r["_carried_record"].readable_gz).decode().splitlines()
    assert [line for line in body if line.startswith("17\t")] == ["17\t0\t1000"]


# ── the re-check reads them ──────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture
def run_a_then_b(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_A, A_DATE)
    run, _ = _run(tmp_path, "a")
    saved = R.load_snapshot(run)
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, REL_B, B_DATE)
    return run, saved


def test_with_the_kept_files_the_recheck_matches_a_real_rerun_exactly(tmp_path, run_a_then_b):
    run, saved = run_a_then_b
    rerun = VW.diff(saved, VW.snapshot(_screen(tmp_path, "b"), "grch38", "h1"))
    res = R.reanalyze(run)
    truth = {r["variant"]: (r["cause"], r["direction"], r["to"]) for r in rerun["changes"]}
    got = {r["variant"]: (r["cause"], r["direction"], r["to"]) for r in res["changes"]}
    assert got == truth
    assert got["12:8000:T:A"][:2] == ("CLINVAR_NEW_RECORD", "NEW_MATCH")      # the class B1 alone could not see
    assert got["5:600:AT:A"][:2] == ("CLINVAR_NEW_RECORD", "NEW_MATCH")
    assert res["kept_files"] == {"carried_variants": True, "readable_intervals": True, "reasons": []}


def test_new_sites_are_checked_against_the_stretches_the_run_read(run_a_then_b):
    run, _saved = run_a_then_b
    res = R.reanalyze(run)
    brca1 = next(r for r in res["relabeled"]["gene_status"] if r["gene"] == "BRCA1")
    assert brca1["current_release_single_base_sites"] == {"single_base_sites": 3, "read": 2}     # 1000 and 1500 read; 9000 not
    assert [c["id"] for c in res["cannot_see"]] == ["coverage"] and "insertion or deletion" in res["cannot_see"][0]["text"]
    assert len(res["sees"]) == 2
    assert "What this re-check could see" in R.render_html(res)


def test_the_recheck_reads_the_stretches_in_any_order(tmp_path, clinvar):
    _install(tmp_path, clinvar, REL_B, B_DATE)
    bed = tmp_path / "unsorted.bed.gz"
    bed.write_bytes(gzip.compress(b"# header\n17\t8000\t9500\n13\t0\t10\n17\t0\t1001\n17\t900\t1200\n"))
    assert R.readable_now("grch38", bed, ["BRCA1"]) == {"BRCA1": {"single_base_sites": 3, "read": 2}}     # 1000 and 9000


def test_a_file_that_is_not_the_one_the_run_wrote_is_not_used(run_a_then_b):
    run, _saved = run_a_then_b
    p = run / VW.CARRIED_NAME
    p.write_bytes(gzip.compress(b"12\t8000\tT\tA\theterozygous\n"))
    res = R.reanalyze(run)
    assert res["kept_files"]["carried_variants"] is False and "checksum differs" in " ".join(res["kept_files"]["reasons"])
    assert "12:8000:T:A" not in {r["variant"] for r in res["changes"]}                       # back to what B1 can see
    assert res["cannot_see"][0]["id"] == "newly_classified"


def test_a_run_without_kept_files_is_rechecked_as_before(tmp_path, run_a_then_b):
    run, saved = run_a_then_b
    plain = R.reanalyze_snapshot(saved)                                                     # no run folder given
    assert plain["kept_files"]["carried_variants"] is False and plain["sees"] == []
    assert plain["cannot_see"][0]["id"] == "newly_classified"


def test_the_scheduled_sweep_uses_the_kept_files(run_a_then_b):
    from risk import clinvar_refresh as CR
    run, _saved = run_a_then_b
    (row,) = CR.sweep([run], log=lambda *a: None)
    res = json.loads((run / "reanalysis.json").read_text())
    assert row["status"] == "compared" and "12:8000:T:A" in {r["variant"] for r in res["news"]}


# ── never committed ──────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_kept_files_are_ignored_by_git_and_refused_by_the_privacy_guard():
    from tools.dev import privacy_guard
    paths = [p for n in (VW.CARRIED_NAME, VW.READABLE_NAME) for p in (n, f"out/{n}", f"some/run/{n}")]
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(paths), capture_output=True, text=True)
    assert set(done.stdout.split()) == set(paths)
    assert {p for p, _ in privacy_guard.check(paths)} == set(paths)
