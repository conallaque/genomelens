# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ClinVar distill rule and the variant watch follow the ACMG SF v3.3 list (route 02, lane B, B7b, 2026-11-23).

The distilled main table keeps the uncertain variants of the ACMG genes (so the screen can say "only a variant of uncertain significance
matched"); every other uncertain variant goes to the watch table. The rule used the screen's earlier 48-gene map; it now follows the list:
38 genes enter it (TTN alone has thousands of uncertain records), CDH1 and EPCAM leave it. Two hazards come with that, and both are tested here:

1. A table distilled before the change still holds the uncertain variants of CDH1 and EPCAM in the main table. The screen must not drop
   them from sight: they are watchlist items now.
2. At the first refresh after the change, uncertain variants of the 38 genes move from the watch table to the main table and those of CDH1
   and EPCAM move the other way, with no change by ClinVar. That must not be reported as ClinVar news (a variant that really moves between
   the tables, because ClinVar reclassified it, still is: tests/unit/test_variant_watch.py).

SYNTHETIC data: ClinVar releases distilled from synthetic VCFs, and a synthetic sample.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

from risk import acmg_sf as S
from risk import clinical_variants as CV
from risk import variant_watch as VW

ONE = "criteria_provided,_single_submitter"
CLNVCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
UNC, COMPOUND = "Uncertain_significance", "Uncertain_significance/Uncertain_risk_allele"
#: BRCA1 stays on the list; MEN1 and TTN enter it (TTN's record spells its significance the compound way); CDH1 and EPCAM leave it
RELEASE = [("17", 1000, "C", "T", "Pathogenic", "BRCA1"), ("11", 64000, "T", "A", UNC, "MEN1"), ("2", 179000, "G", "A", COMPOUND, "TTN"),
           ("16", 68000, "G", "A", UNC, "CDH1"), ("2", 47000, "C", "G", UNC, "EPCAM")]
SAMPLE = [(c, p, r, a) for c, p, r, a, _s, _g in RELEASE]
A_DATE, B_DATE = "Mon, 05 Oct 2026 22:00:00 GMT", "Mon, 12 Oct 2026 22:00:00 GMT"
EARLIER = S.COVERED_BEFORE_V33                      # the genes whose uncertain variants the earlier rule kept in the main table


@pytest.fixture
def clinvar(tmp_path, monkeypatch):
    d = tmp_path / "clinvar"
    d.mkdir()
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    return d


def _install(tmp_path, d, lm, rule):
    """Distill RELEASE as ClinVar's release `lm`, keeping the uncertain variants of the genes `rule` names (None: the current list)."""
    src = tmp_path / f"cv{lm[5:7]}.vcf.gz"
    with gzip.open(src, "wt") as f:
        f.write(CLNVCF_HEAD + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\tCLNSIG={s};CLNREVSTAT={ONE};GENEINFO={g}:1;CLNDN=x;"
                                      "CLNVC=single_nucleotide_variant;MC=SO:0001583|missense_variant\n"
                                      for i, (c, p, r, a, s, g) in enumerate(RELEASE, 1)))
    CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"),
                           acmg_genes=rule)
    (d / "clinvar_plp_grch38.meta.json").write_text(json.dumps({"source_last_modified": lm, "distilled": "2026-10-19T09:00:00"}))


def _tables(d):
    def rows(name):
        with gzip.open(d / name, "rt") as f:
            header = next(f).rstrip("\n").split("\t")
            return [dict(zip(header, line.rstrip("\n").split("\t"), strict=False)) for line in f]
    main, watch = rows("clinvar_plp_grch38.tsv.gz"), rows("clinvar_watch_grch38.tsv.gz")
    return ({r["gene"] for r in main if r["is_vus"] == "1"}, {r["gene"] for r in main if r["is_vus"] == "0"},
            {r["gene"] for r in watch if r["kind"] == "U"})


def _screen(tmp_path, name="s"):
    p = tmp_path / f"{name}.vcf"
    p.write_text(VCF_HEAD + "".join(f"{c}\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT\t0/1\n" for c, pos, r, a in SAMPLE))
    return CV.analyze_clinical_variants(str(p), "grch38")


# ── the rule ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_distill_rule_follows_the_current_list(tmp_path, clinvar):
    _install(tmp_path, clinvar, B_DATE, None)
    main_vus, main_plp, watch_u = _tables(clinvar)
    assert main_vus == {"MEN1", "TTN"} and main_plp == {"BRCA1"} and watch_u == {"CDH1", "EPCAM"}


def test_the_earlier_rule_can_still_be_given(tmp_path, clinvar):
    _install(tmp_path, clinvar, A_DATE, EARLIER)
    main_vus, main_plp, watch_u = _tables(clinvar)
    assert main_vus == {"CDH1", "EPCAM"} and main_plp == {"BRCA1"} and watch_u == {"MEN1", "TTN"}


# ── hazard 1: a table made under the earlier rule ────────────────────────────────────────────────────────────────────────────────
def test_a_table_made_under_the_earlier_rule_does_not_hide_cdh1_or_epcam(tmp_path, clinvar):
    _install(tmp_path, clinvar, A_DATE, EARLIER)
    r = _screen(tmp_path)
    assert {f["gene"] for f in r["findings"]} == {"BRCA1"} and r["n_vus_in_acmg"] == 0          # none of them is a finding or a listed VUS
    items = {h["gene"]: h for h in r["watchlist"]["items"]}
    assert set(items) == {"MEN1", "TTN", "CDH1", "EPCAM"}, items                                  # ...and none is out of sight
    assert all(h["kind"] == "U" and h["zygosity"] == "heterozygous" for h in items.values())
    snap = VW.snapshot(r, "grch38", "h1")
    assert {m["gene"] for m in snap["matches"].values() if m["kind"] == "watch_uncertain"} == {"MEN1", "TTN", "CDH1", "EPCAM"}


def test_with_a_table_made_under_the_current_rule_the_listed_genes_are_listed_variants(tmp_path, clinvar):
    _install(tmp_path, clinvar, B_DATE, None)
    r = _screen(tmp_path)
    assert {f["gene"] for f in r["vus_in_acmg"]} == {"MEN1", "TTN"}
    assert {h["gene"] for h in r["watchlist"]["items"]} == {"CDH1", "EPCAM"}
    rows = {g["gene"]: g["state"] for g in VW.gene_status(r)}
    assert rows["MEN1"] == rows["TTN"] == "UNCERTAIN_ONLY" and len(rows) == 84               # the coverage list is the list


# ── hazard 2: the first refresh after the change ─────────────────────────────────────────────────────────────────────────────────
def test_the_first_refresh_after_the_change_is_not_clinvar_news(tmp_path, clinvar):
    _install(tmp_path, clinvar, A_DATE, EARLIER)
    first = VW.snapshot(_screen(tmp_path, "a"), "grch38", "h1")
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, B_DATE, None)                                                       # the same release content, the new rule
    second = VW.snapshot(_screen(tmp_path, "b"), "grch38", "h1")
    d = VW.diff(first, second)
    assert d["news"] == [], d["news"]
    moved = {r["gene"]: r for r in d["changes"]}
    assert set(moved) == {"MEN1", "TTN"}                                                          # they changed table, and the diff says so
    assert all(r["cause"] == "ENGINE_CHANGE" for r in d["changes"]), d["changes"]
    assert moved["TTN"]["from"]["significance"] == UNC and moved["TTN"]["to"]["significance"] == COMPOUND   # spelled differently, same record


def test_a_variant_clinvar_really_reclassifies_is_still_news_across_the_same_change(tmp_path, clinvar):
    _install(tmp_path, clinvar, A_DATE, EARLIER)
    first = VW.snapshot(_screen(tmp_path, "a"), "grch38", "h1")
    VW.archive_table("grch38", log=None)
    RELEASE[1] = ("11", 64000, "T", "A", "Likely_pathogenic", "MEN1")                              # ClinVar upgrades MEN1's variant
    try:
        _install(tmp_path, clinvar, B_DATE, None)
        second = VW.snapshot(_screen(tmp_path, "b"), "grch38", "h1")
    finally:
        RELEASE[1] = ("11", 64000, "T", "A", UNC, "MEN1")
    d = VW.diff(first, second)
    assert [(r["gene"], r["cause"]) for r in d["news"]] == [("MEN1", "CLINVAR_RECLASSIFIED")]


def test_two_uncertain_records_of_one_gene_are_the_same_record_however_they_are_spelled():
    plain = {"significance": UNC, "stars": 1, "gene": "TTN", "is_vus": True}
    assert VW._same_record(plain, dict(plain, significance=COMPOUND)) and VW._same_record(None, None)
    assert not VW._same_record(plain, dict(plain, stars=2)) and not VW._same_record(plain, dict(plain, gene="MEN1"))
    assert not VW._same_record(plain, None) and not VW._same_record(plain, {**plain, "significance": "Likely_pathogenic", "is_vus": False})


# ── after B1, B6 and B7b are merged: the re-check and the weekly sweep read the same attribution ─────────────────────────────
def test_the_recheck_and_the_sweep_report_no_news_at_the_first_refresh(tmp_path, clinvar):
    R = pytest.importorskip("risk.reanalysis")
    CR = pytest.importorskip("risk.clinvar_refresh")
    _install(tmp_path, clinvar, A_DATE, EARLIER)
    run = tmp_path / "runs.nosync" / "a"
    run.mkdir(parents=True)
    (run / "variant_watch.json").write_text(json.dumps(VW.snapshot(_screen(tmp_path, "a"), "grch38", "h1")))
    VW.archive_table("grch38", log=None)
    _install(tmp_path, clinvar, B_DATE, None)
    res = R.reanalyze(run)
    assert res["status"] == "compared" and res["news"] == []
    assert all(r["cause"] == "ENGINE_CHANGE" for r in res["changes"]), res["changes"]
    (row,) = CR.sweep([run], log=lambda *a: None)
    assert row["status"] == "compared" and json.loads((Path(run) / "reanalysis.json").read_text())["news"] == []
