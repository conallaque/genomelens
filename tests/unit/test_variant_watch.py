# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Variant watch (2026-10-19): what a genome was checked for, gene by gene, and an attributed diff when ClinVar changes.

Every test runs on synthetic ClinVar tables and synthetic VCFs; no genome is read.
"""
from __future__ import annotations

import gzip
import json

import pytest

from risk import clinical_variants as CV
from risk import variant_watch as VW

HEADER = "chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\tmc\n"


def _table(path, rows):
    with gzip.open(path, "wt") as f:
        f.write(HEADER)
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def _meta(path, lm, rows=1):
    path.write_text(json.dumps({"source_last_modified": lm, "distilled": "2026-10-19T09:00:00", "rows": rows}))


# release A (old) and B (new): 17:1000 VUS -> pathogenic, 17:2000 pathogenic -> gone, 17:3000 new pathogenic record, 17:4000 unchanged
REL_A = [("17", 1000, "C", "T", "Uncertain_significance", 1, "BRCA1", "HBOC", "single_nucleotide_variant", 1, ""),
         ("17", 2000, "G", "A", "Pathogenic", 2, "BRCA1", "HBOC", "single_nucleotide_variant", 0, ""),
         ("17", 4000, "A", "G", "Pathogenic", 3, "BRCA1", "HBOC", "single_nucleotide_variant", 0, ""),
         ("17", 5000, "AT", "A", "Pathogenic", 2, "BRCA1", "HBOC", "Deletion", 0, "")]
REL_B = [("17", 1000, "C", "T", "Pathogenic", 2, "BRCA1", "HBOC", "single_nucleotide_variant", 0, ""),
         ("17", 3000, "T", "C", "Likely_pathogenic", 1, "BRCA1", "HBOC", "single_nucleotide_variant", 0, ""),
         ("17", 4000, "A", "G", "Pathogenic", 3, "BRCA1", "HBOC", "single_nucleotide_variant", 0, ""),
         ("17", 5000, "AT", "A", "Pathogenic", 2, "BRCA1", "HBOC", "Deletion", 0, "")]

VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def _vcf(path, lines):
    path.write_text(VCF_HEAD + "".join("\t".join(map(str, l)) + "\n" for l in lines))


# the person carries 17:1000 C>T, 17:2000 G>A and 17:3000 T>C (heterozygous); 17:4000 sits in a deep reference block
GVCF = [("17", 900, ".", "A", "<NON_REF>", ".", "PASS", "END=1999", "GT:DP", "0/0:30"),
        ("17", 1000, ".", "C", "T", 50, "PASS", ".", "GT:DP", "0/1:30"),
        ("17", 2000, ".", "G", "A", 50, "PASS", ".", "GT:DP", "0/1:30"),
        ("17", 3000, ".", "T", "C", 50, "PASS", ".", "GT:DP", "0/1:30"),
        ("17", 3001, ".", "A", "<NON_REF>", ".", "PASS", "END=6000", "GT:DP", "0/0:25")]


@pytest.fixture
def clinvar(tmp_path, monkeypatch):
    d = tmp_path / "clinvar"
    d.mkdir()
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)

    def install(rows, lm):
        _table(d / "clinvar_plp_grch38.tsv.gz", rows)
        _meta(d / "clinvar_plp_grch38.meta.json", lm, len(rows))
    return d, install


def _run(tmp_path, name, lines):
    p = tmp_path / name
    _vcf(p, lines)
    return CV.analyze_clinical_variants(str(p), "grch38")


# ── site coverage ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_reference_blocks_read_single_base_sites_but_not_indel_sites(tmp_path, clinvar):
    _d, install = clinvar
    install(REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    r = _run(tmp_path, "g.vcf", GVCF)
    cov = r["site_coverage"]["genes"]["BRCA1"]
    assert cov["pathogenic_sites"] == 3            # 2000, 4000 and the 5000 deletion (the 1000 VUS is not a pathogenic site)
    assert cov["sites_read"] == 2                  # 2000 by an explicit call, 4000 by the deep block; 5000 is an indel
    assert r["site_coverage"]["reference_blocks_seen"]


def test_a_shallow_reference_block_reads_nothing(tmp_path, clinvar):
    _d, install = clinvar
    install(REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    shallow = [l if l[4] != "<NON_REF>" else l[:9] + ("0/0:3",) for l in GVCF]
    r = _run(tmp_path, "s.vcf", shallow)
    assert r["site_coverage"]["genes"]["BRCA1"]["sites_read"] == 1   # only the explicit 2000 call


def test_a_variants_only_file_says_nothing_about_absence(tmp_path, clinvar):
    _d, install = clinvar
    install(REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    r = _run(tmp_path, "v.vcf", [l for l in GVCF if l[4] != "<NON_REF>"])
    rows = {g["gene"]: g for g in VW.gene_status(r)}
    assert rows["BRCA1"]["state"] == "PATHOGENIC_MATCHED"
    # a gene with known sites but none read is NOT CHECKED, never "none found"
    assert all(g["state"] in ("NOT_CHECKED", "NO_KNOWN_SITES") for k, g in rows.items() if k != "BRCA1")


def test_gene_states_follow_the_share_read():
    def row(sites, read, findings=(), vus=()):
        cvr = {"site_coverage": {"genes": {"BRCA2": {"pathogenic_sites": sites, "sites_read": read}}},
               "findings": list(findings), "vus_in_acmg": list(vus)}
        return {g["gene"]: g for g in VW.gene_status(cvr)}["BRCA2"]
    assert row(100, 96)["state"] == "CHECKED_NONE_FOUND"
    assert row(100, 50)["state"] == "PARTLY_CHECKED"
    assert row(100, 3)["state"] == "NOT_CHECKED" and "3 of 100" in row(100, 3)["text"]    # a few explicit calls are not a check
    assert row(100, 0)["state"] == "NOT_CHECKED"
    assert row(100, 100, vus=[{"gene": "BRCA2"}])["state"] == "UNCERTAIN_ONLY"
    pms2 = {g["gene"]: g for g in VW.gene_status({"site_coverage": {"genes": {}}})}["PMS2"]
    assert "pseudogene" in pms2["caveat"]


def test_smn_is_stated_whether_or_not_it_was_assessed():
    assert VW.smn_statement({})["state"] == "NOT_ASSESSED" and "not assessed" in VW.smn_statement({})["text"]
    s = VW.smn_statement({"copy_number": {"smn1_cn": 2, "smn2_cn": 2}})
    assert s["state"] == "ASSESSED" and s["smn1_copy_number"] == 2


def _reading(copies, caller="DRAGEN SMN caller"):
    """The shape stage 12 puts on the result: what `core.smn_calls.SmnCall.engine_reading()` returns."""
    from core.smn_calls import SmnCall
    return SmnCall(smn1_cn=copies, smn2_cn=2, smn2_delta78_cn=0, total_cn=None if copies is None else copies + 2, full_length_cn=None if copies is None else copies + 2,
                   is_sma=copies == 0, is_carrier=copies == 1, smn1_duplication=None, file_format="dragen.smn.tsv", sample="x", caller=caller).engine_reading()


def test_the_smn_statement_reads_the_engines_own_reading_not_a_shape_only_a_test_builds():
    """The statement read `smn1_cn`, which the engine's reading does not have, so a called SMN1 was stated as "no call": a one-copy carrier read "no call" in the report."""
    for copies in (0, 1, 2, 3):
        s = VW.smn_statement({"copy_number": _reading(copies)})
        assert s["state"] == "ASSESSED" and s["smn1_copy_number"] == copies, copies
        assert s["text"] == f"SMN1 copy number from the provider's DRAGEN SMN caller: {copies}"
    nc = VW.smn_statement({"copy_number": _reading(None)})
    assert nc["smn1_copy_number"] is None and nc["text"].endswith(": no call")


def test_the_smn_statement_names_a_caller_run_on_the_reads():
    s = VW.smn_statement({"copy_number": _reading(1, caller="SMNCopyNumberCaller v1.1.2")})
    assert s["smn1_copy_number"] == 1
    assert s["text"] == "SMN1 copy number from SMNCopyNumberCaller v1.1.2, run on the reads of this alignment: 1"


# ── snapshot, archive and the attributed diff ────────────────────────────────────────────────────────────────────────────────────
def _snap(tmp_path, clinvar, rows, lm, name, lines=GVCF, input_hash="h1"):
    _d, install = clinvar
    install(rows, lm)
    r = _run(tmp_path, name, lines)
    return VW.snapshot(r, "grch38", input_hash)


def test_a_reclassification_is_attributed_to_clinvar_in_both_directions(tmp_path, clinvar):
    d, install = clinvar
    a = _snap(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT", "a.vcf")
    VW.archive_table("grch38", log=None)                         # what setup.py --clinvar now does before the refresh overwrites
    b = _snap(tmp_path, clinvar, REL_B, "Mon, 12 Oct 2026 22:00:00 GMT", "b.vcf")
    res = VW.diff(a, b)
    by = {r["variant"]: r for r in res["changes"]}
    assert res["prev"]["clinvar"] == "20261005" and res["curr"]["clinvar"] == "20261012" and not res["same_release"]
    assert by["17:1000:C:T"]["cause"] == "CLINVAR_RECLASSIFIED" and by["17:1000:C:T"]["direction"] == "UPGRADED"
    assert by["17:2000:G:A"]["cause"] == "CLINVAR_DROPPED" and by["17:2000:G:A"]["direction"] == "NO_LONGER_MATCHED"
    assert by["17:3000:T:C"]["cause"] == "CLINVAR_NEW_RECORD" and by["17:3000:T:C"]["direction"] == "NEW_MATCH"
    assert len(res["news"]) == 3


def test_the_same_release_means_an_engine_change_never_news(tmp_path, clinvar):
    a = _snap(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT", "a.vcf")
    b = dict(a, matches={k: v for k, v in a["matches"].items() if k != "17:2000:G:A"}, engine_commit="other")
    res = VW.diff(a, b)
    assert res["same_release"] and [r["cause"] for r in res["changes"]] == ["ENGINE_CHANGE"] and not res["news"]


def test_without_the_earlier_release_archived_a_change_is_unattributed(tmp_path, clinvar):
    a = _snap(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT", "a.vcf")
    b = _snap(tmp_path, clinvar, REL_B, "Mon, 12 Oct 2026 22:00:00 GMT", "b.vcf")   # no archive_table before the refresh
    assert {r["cause"] for r in VW.diff(a, b)["changes"]} == {"UNATTRIBUTED"}


def test_a_different_input_file_is_an_input_change(tmp_path, clinvar):
    a = _snap(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT", "a.vcf")
    b = _snap(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT", "b.vcf", lines=GVCF[:2], input_hash="h2")
    assert {r["cause"] for r in VW.diff(a, b)["changes"]} == {"INPUT_CHANGE"}


def test_the_archive_keeps_a_bounded_history(tmp_path, clinvar, monkeypatch):
    d, install = clinvar
    monkeypatch.setattr(VW, "ARCHIVE_KEEP", 2)
    for day in ("05", "12", "19"):
        install(REL_A, f"Mon, {day} Oct 2026 22:00:00 GMT")
        VW.archive_table("grch38", log=None)
    kept = sorted(p.name for p in (d / "archive").glob("*.tsv.gz"))
    assert kept == ["clinvar_plp_grch38_20261012.tsv.gz", "clinvar_plp_grch38_20261019.tsv.gz"]


def test_the_snapshot_holds_classified_matches_and_no_genome(tmp_path, clinvar):
    s = _snap(tmp_path, clinvar, REL_A, "Mon, 05 Oct 2026 22:00:00 GMT", "a.vcf")
    assert s["schema"] == VW.SCHEMA and set(s["matches"]) == {"17:1000:C:T", "17:2000:G:A"}
    assert all(set(m) <= {"kind", "gene", "significance", "stars", "condition", "zygosity", "category"} for m in s["matches"].values())
    assert "17:3000:T:C" not in json.dumps(s)          # an unclassified variant the person carries is never written


def test_the_report_states_coverage_and_smn(tmp_path, clinvar):
    from report.renderers import _gene_status_html
    _d, install = clinvar
    install(REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    r = _run(tmp_path, "g.vcf", GVCF)
    r["gene_status"], r["smn_statement"] = VW.gene_status(r), VW.smn_statement(r)
    html = _gene_status_html(r)
    assert "What was checked, gene by gene" in html and "SMN1 copy number not assessed" in html and "--compare" in html


# ═══ the WATCH table: uncertain and conflicting variants in every gene (2026-10-19) ═══════════════════════════════════════════════
import io

CLNVCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def _clinvar_vcf(path, rows):
    """rows: (chrom, pos, ref, alt, CLNSIG, CLNREVSTAT, gene)"""
    lines = [CLNVCF_HEAD]
    for i, (c, p, r, a, sig, rev, gene) in enumerate(rows, 1):
        lines.append(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\tCLNSIG={sig};CLNREVSTAT={rev};GENEINFO={gene}:1;CLNDN=x;CLNVC=single_nucleotide_variant\n")
    with gzip.open(path, "wt") as f:
        f.write("".join(lines))


CV_ROWS = [("1", 100, "A", "G", "Pathogenic", "criteria_provided,_single_submitter", "GENEA"),        # main
           ("17", 200, "C", "T", "Uncertain_significance", "criteria_provided,_single_submitter", "BRCA1"),   # ACMG VUS: stays in main
           ("2", 300, "G", "A", "Uncertain_significance", "criteria_provided,_multiple_submitters,_no_conflicts", "GENEB"),   # watch U
           ("3", 400, "T", "C", "Conflicting_classifications_of_pathogenicity", "criteria_provided,_conflicting_classifications", "GENEC"),  # watch C
           ("4", 500, "A", "T", "Benign", "criteria_provided,_single_submitter", "GENED"),                # neither
           ("5", 600, "AT", "A", "Uncertain_significance", "no_assertion_criteria_provided", "GENEE")]    # watch U, an indel


def test_one_pass_writes_both_tables_and_the_main_table_is_unchanged(tmp_path):
    src, main, watch = tmp_path / "cv.vcf.gz", tmp_path / "main.tsv.gz", tmp_path / "watch.tsv.gz"
    _clinvar_vcf(src, CV_ROWS)
    only_main = tmp_path / "only_main.tsv.gz"
    CV.distill_clinvar_vcf(str(src), str(only_main), log=None)
    stats = {}
    n = CV.distill_clinvar_vcf(str(src), str(main), log=None, watch_path=str(watch), stats=stats)
    assert gzip.open(main, "rt").read() == gzip.open(only_main, "rt").read()          # byte-identical main table
    assert n == 2 and stats["watch_rows"] == 3
    rows = [l.split("\t") for l in gzip.open(watch, "rt").read().splitlines()[1:]]
    assert sorted((r[0], r[4], r[6]) for r in rows) == [("2", "U", "GENEB"), ("3", "C", "GENEC"), ("5", "U", "GENEE")]
    assert not any(r[0] in ("1", "4", "17") for r in rows)                           # P/LP, benign and the ACMG VUS are not duplicated


def test_the_watch_index_finds_exact_keys_only(tmp_path):
    src, main, watch = tmp_path / "cv.vcf.gz", tmp_path / "main.tsv.gz", tmp_path / "watch.tsv.gz"
    _clinvar_vcf(src, CV_ROWS)
    CV.distill_clinvar_vcf(str(src), str(main), log=None, watch_path=str(watch))
    ix = VW.WatchIndex(watch)
    assert ix.rows == 3
    assert ix.lookup(("2", 300, "G", "A")) == ("U", 2, "GENEB")
    assert ix.lookup(("3", 400, "T", "C"))[0] == "C"
    assert ix.lookup(("5", 600, "AT", "A"))[0] == "U"
    assert ix.lookup(("2", 300, "G", "T")) is None          # same position, a different alternate allele
    assert ix.lookup(("2", 301, "G", "A")) is None and ix.lookup(("1", 100, "A", "G")) is None


def test_the_screen_reports_a_carried_uncertain_variant_without_making_it_a_finding(tmp_path, clinvar):
    d, install = clinvar
    src = tmp_path / "cv.vcf.gz"
    _clinvar_vcf(src, CV_ROWS)
    CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"))
    _meta(d / "clinvar_plp_grch38.meta.json", "Mon, 12 Oct 2026 22:00:00 GMT")
    r = _run(tmp_path, "w.vcf", [("2", 300, ".", "G", "A", 50, "PASS", ".", "GT:DP", "0/1:30"),
                                 ("3", 400, ".", "T", "C", 50, "PASS", ".", "GT:DP", "1/1:30"),
                                 ("2", 300, ".", "G", "T", 50, "PASS", ".", "GT:DP", "0/1:30")])
    w = r["watchlist"]
    assert w["available"] and w["n"] == 2 and w["by_kind"] == {"uncertain": 1, "conflicting": 1}
    assert r["n_plp"] == 0 and r["findings"] == []                      # a watch hit is never a finding
    assert [(h["gene"], h["zygosity"]) for h in w["items"]] == [("GENEB", "heterozygous"), ("GENEC", "homozygous")]   # most-reviewed first


def test_without_the_watch_table_the_screen_says_so(tmp_path, clinvar):
    _d, install = clinvar
    install(REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    r = _run(tmp_path, "g.vcf", GVCF)
    assert r["watchlist"]["available"] is False and "clinvar-refresh" in r["watchlist"]["reason"]


def test_a_variant_that_moves_from_the_watch_table_to_the_main_table_is_a_reclassification(tmp_path, clinvar):
    """THE CASE THE TWO-FILE DESIGN CAN GET WRONG: uncertain in release A (watch table), pathogenic in release B (main table)."""
    d, install = clinvar
    FILLER = ("9", 900, "A", "C", "Pathogenic", "criteria_provided,_single_submitter", "GENEZ")   # a real main table is never empty
    VCF_A = [FILLER, ("2", 300, "G", "A", "Uncertain_significance", "criteria_provided,_single_submitter", "GENEB")]
    VCF_B = [FILLER, ("2", 300, "G", "A", "Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts", "GENEB")]
    person = [("2", 300, ".", "G", "A", 50, "PASS", ".", "GT:DP", "0/1:30")]

    def release(rows, lm, name):
        src = tmp_path / f"{name}.vcf.gz"
        _clinvar_vcf(src, rows)
        CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None,
                               watch_path=str(d / "clinvar_watch_grch38.tsv.gz"))
        _meta(d / "clinvar_plp_grch38.meta.json", lm)
        return VW.snapshot(_run(tmp_path, name + ".vcf", person), "grch38", "h1")
    a = release(VCF_A, "Mon, 05 Oct 2026 22:00:00 GMT", "a")
    VW.archive_table("grch38", log=None)                                # also archives the watch table
    assert (d / "archive" / "clinvar_watch_grch38_20261005.tsv.gz").exists()
    b = release(VCF_B, "Mon, 12 Oct 2026 22:00:00 GMT", "b")
    assert a["matches"]["2:300:G:A"]["kind"] == "watch_uncertain" and b["matches"]["2:300:G:A"]["kind"] == "pathogenic"
    (row,) = VW.diff(a, b)["changes"]
    assert row["cause"] == "CLINVAR_RECLASSIFIED" and row["direction"] == "UPGRADED"
    # and the other way round, a pathogenic call downgraded to uncertain (the finding he may have acted on)
    (row,) = VW.diff(b, a)["changes"]
    assert row["direction"] == "DOWNGRADED"


def test_the_watch_archive_has_its_own_smaller_cap(tmp_path, clinvar, monkeypatch):
    d, install = clinvar
    monkeypatch.setattr(VW, "WATCH_ARCHIVE_KEEP", 2)
    for day in ("05", "12", "19", "26"):
        install(REL_A, f"Mon, {day} Oct 2026 22:00:00 GMT")
        (d / "clinvar_watch_grch38.tsv.gz").write_bytes(gzip.compress(b"x"))
        VW.archive_table("grch38", log=None)
    assert len(list((d / "archive").glob("clinvar_plp_grch38_*.tsv.gz"))) == 4
    assert len(list((d / "archive").glob("clinvar_watch_grch38_*.tsv.gz"))) == 2


def test_the_report_lists_the_watchlist_as_not_actionable():
    from report.renderers import _watchlist_html
    html = _watchlist_html({"watchlist": {"available": True, "n": 1, "by_kind": {"uncertain": 1, "conflicting": 0},
                                          "items": [{"gene": "GENEB", "chrom": "2", "pos": 300, "ref": "G", "alt": "A", "kind": "U",
                                                     "stars": 2, "zygosity": "heterozygous"}], "note": "n"}})
    assert "Not actionable and not findings" in html.replace("<strong>", "").replace("</strong>", "") or "Not actionable" in html
    assert "GENEB" in html and "no claim is made that these genes" in html
    assert "clinvar-refresh" in _watchlist_html({"watchlist": {"available": False, "reason": "run python setup.py --clinvar-refresh"}})


def test_a_refresh_in_one_folder_never_archives_into_another(tmp_path, clinvar):
    """setup_clinvar works in the folder it is given; the archive must follow it, not the live ClinVar folder."""
    live, install = clinvar
    install(REL_A, "Mon, 05 Oct 2026 22:00:00 GMT")
    other = tmp_path / "other"
    other.mkdir()
    _table(other / "clinvar_plp_grch38.tsv.gz", REL_B)
    _meta(other / "clinvar_plp_grch38.meta.json", "Mon, 12 Oct 2026 22:00:00 GMT")
    VW.archive_table("grch38", log=None, directory=other)
    assert (other / "archive" / "clinvar_plp_grch38_20261012.tsv.gz").exists()
    assert not (live / "archive").exists()


# ═══ a watch-table record whose release's watch table was pruned (2026-11-22, lane B / B1) ═══════════════════════════════════════
def _watch_release(tmp_path, d, rows, lm, name, person):
    """Distill a synthetic ClinVar release into the live folder (main and watch tables) and snapshot the person against it."""
    src = tmp_path / f"{name}.vcf.gz"
    _clinvar_vcf(src, rows)
    CV.distill_clinvar_vcf(str(src), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"))
    _meta(d / "clinvar_plp_grch38.meta.json", lm)
    return VW.snapshot(_run(tmp_path, name + ".vcf", person), "grch38", "h1")


_FILLER = ("9", 900, "A", "C", "Pathogenic", "criteria_provided,_single_submitter", "GENEZ")
_PERSON = [("2", 300, ".", "G", "A", 50, "PASS", ".", "GT:DP", "0/1:30")]
_UNCERTAIN = [_FILLER, ("2", 300, "G", "A", "Uncertain_significance", "criteria_provided,_single_submitter", "GENEB")]
_PATHOGENIC = [_FILLER, ("2", 300, "G", "A", "Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts", "GENEB")]
_BENIGN = [_FILLER, ("2", 300, "G", "A", "Benign", "criteria_provided,_single_submitter", "GENEB")]


@pytest.mark.parametrize("later, direction", [(_PATHOGENIC, "UPGRADED"), (_BENIGN, "NO_LONGER_MATCHED")])
def test_a_pruned_watch_table_leaves_a_watched_variant_unattributed(tmp_path, clinvar, monkeypatch, later, direction):
    """The archive keeps watch tables for fewer releases than main tables. With the earlier main table archived and its watch table
    pruned, an uncertain variant read from the main table alone looked absent: now pathogenic it was labeled a NEW record, and now
    benign it was labeled an ENGINE change and left out of the news. Neither can be attributed without the earlier watch table."""
    d, _install = clinvar
    monkeypatch.setattr(VW, "WATCH_ARCHIVE_KEEP", 1)
    a = _watch_release(tmp_path, d, _UNCERTAIN, "Mon, 05 Oct 2026 22:00:00 GMT", "a", _PERSON)
    VW.archive_table("grch38", log=None)
    b = _watch_release(tmp_path, d, later, "Mon, 12 Oct 2026 22:00:00 GMT", "b", _PERSON)
    VW.archive_table("grch38", log=None)                       # archiving the newer release prunes the older watch table
    assert (d / "archive" / "clinvar_plp_grch38_20261005.tsv.gz").exists()
    assert not (d / "archive" / "clinvar_watch_grch38_20261005.tsv.gz").exists()
    (row,) = VW.diff(a, b)["changes"]
    assert row["direction"] == direction and row["cause"] == "UNATTRIBUTED"


@pytest.mark.parametrize("later, cause", [(_PATHOGENIC, "CLINVAR_RECLASSIFIED"), (_BENIGN, "CLINVAR_DROPPED")])
def test_with_both_watch_tables_kept_the_same_changes_are_clinvar_news(tmp_path, clinvar, later, cause):
    d, _install = clinvar
    a = _watch_release(tmp_path, d, _UNCERTAIN, "Mon, 05 Oct 2026 22:00:00 GMT", "a", _PERSON)
    VW.archive_table("grch38", log=None)
    b = _watch_release(tmp_path, d, later, "Mon, 12 Oct 2026 22:00:00 GMT", "b", _PERSON)
    res = VW.diff(a, b)
    (row,) = res["changes"]
    assert row["cause"] == cause and res["news"] == [row]


def test_a_snapshot_from_before_the_watch_table_does_not_make_every_watched_variant_news(tmp_path, clinvar):
    """A run made before the watch table existed saved no watch entries. Compared with a later run that has one, its watched variants
    appear as new matches; with no earlier watch table there is no way to tell a new ClinVar record from a newly built table."""
    d, _install = clinvar
    a = _watch_release(tmp_path, d, _UNCERTAIN, "Mon, 05 Oct 2026 22:00:00 GMT", "a", _PERSON)
    a = dict(a, matches={k: v for k, v in a["matches"].items() if not v["kind"].startswith("watch_")})
    VW.archive_table("grch38", log=None)
    (d / "archive" / "clinvar_watch_grch38_20261005.tsv.gz").unlink()
    b = _watch_release(tmp_path, d, _UNCERTAIN, "Mon, 12 Oct 2026 22:00:00 GMT", "b", _PERSON)
    (row,) = VW.diff(a, b)["changes"]
    assert row["direction"] == "NEW_MATCH" and row["cause"] == "UNATTRIBUTED"


def test_the_detailed_lookup_says_which_table_answered_and_the_plain_one_is_unchanged(tmp_path, clinvar):
    d, _install = clinvar
    _watch_release(tmp_path, d, _UNCERTAIN, "Mon, 05 Oct 2026 22:00:00 GMT", "a", _PERSON)
    paths = [d / "clinvar_plp_grch38.tsv.gz", d / "clinvar_watch_grch38.tsv.gz"]
    keys = {"2:300:G:A", "9:900:A:C"}
    plain = VW._lookup(paths, keys)
    assert plain["2:300:G:A"] == {"significance": "Uncertain_significance", "stars": 1, "gene": "GENEB", "is_vus": True}
    detailed = VW._lookup(paths, keys, detail=True)
    assert detailed["2:300:G:A"]["table"] == "watch" and detailed["2:300:G:A"]["kind"] == "U"
    assert detailed["9:900:A:C"]["table"] == "main" and detailed["9:900:A:C"]["condition"] == "x"
    assert {k: {f: v[f] for f in plain[k]} for k, v in detailed.items()} == plain
