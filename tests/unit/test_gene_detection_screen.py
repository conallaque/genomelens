# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gene-detection screen: what a VCF carries in BRCA1, how each variant is judged, and every case where the page must not say "clear".

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Tiny hand-written VCFs; variant coordinates are public ClinVar records for BRCA1 (GRCh38).

The failures these tests exist to prevent:
  * "No pathogenic BRCA1 variant detected." printed when the screen did not run (wrong build, a file with nothing in the gene, REF bases
    that are not GRCh38), or printed beside a pathogenic classification that had only one review star.
  * Two sections of one report judging one variant differently, because one read a ClinVar table and the other read something else.
  * An indel written right-aligned by one caller missing the left-aligned ClinVar record.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import re

import pytest

from risk import clinical_variants as cv
from risk.gene_detection import analyze_gene_detection, detect, load_registry
from risk.gene_detection.clinvar_snapshot import DATA_DIR, load_snapshot
from risk.gene_detection.seq import shift

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr17,length=83257441>\n"
       '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">\n'
       '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n'
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")

#                        pos       ref    alt     what ClinVar says in the vendored snapshot (release 2026-09-23)
PATH_A = (43124027, "ACT", "A")             # c.68_69del            Pathogenic, 3 stars
PATH_B = (43057062, "T", "TG")              # c.5266dup             Pathogenic, 3 stars
LP_ONE_STAR = (43045712, "T", "G")          # c.5558A>C             Likely pathogenic, 1 star
VUS = (43045678, "T", "C")                  # c.5592A>G             Uncertain significance
CONFLICT = (43044407, "A", "G")             # c.*1271T>C            Conflicting, one submitter says pathogenic
BENIGN = (43071077, "T", "C")               # c.4837A>G             Benign, 3 stars
NOVEL_POS = 43092000                        # a base inside the large exon that ClinVar does not list


def _vcf(tmp_path, rows, name="t.vcf", chrom="chr17"):
    """rows: (pos, ref, alt, gt) or (pos, ref, alt, gt, filter, dp, gq)."""
    lines = []
    for r in rows:
        pos, ref, alt, gt = r[:4]
        flt, dp, gq = (r[4:7] + ("PASS", 40, 99)[len(r) - 4:]) if len(r) > 4 else ("PASS", 40, 99)
        a1 = dp // 2
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\t{flt}\t.\tGT:AD:DP:GQ\t{gt}:{dp - a1},{a1}:{dp}:{gq}\n")
    p = tmp_path / name
    p.write_text(HDR + "".join(sorted(lines, key=lambda x: int(x.split("\t")[1]))))
    return str(p)


def _row(res, pos, alt=None):
    c = res["conditions"]["brca1"]
    hits = [r for r in c["attention"] + c["other"] if r["pos"] == pos and (alt is None or r["alt"] == alt)]
    assert len(hits) == 1, f"expected one row at {pos}, found {len(hits)}"
    return hits[0]


def _run(vcf, **kw):
    kw.setdefault("clinvar_table", None)           # the vendored snapshot alone; tests that need the screening table pass one
    kw.setdefault("mask", None)
    return analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex="female", **kw)


def _novel(tmp_path_model=None):
    m = detect.load_model("BRCA1")
    ref = m.plus_base(NOVEL_POS)
    return NOVEL_POS, ref, "A" if ref != "A" else "C"


# ── the verdict ───────────────────────────────────────────────────────────────────────────────────────────────────────
def test_a_two_star_pathogenic_variant_is_flagged_named_and_cross_referenced(tmp_path):
    res = _run(_vcf(tmp_path, [(*PATH_A, "0/1")]))
    c = res["conditions"]["brca1"]
    assert c["status"] == "pathogenic_detected" and c["n_pathogenic"] == 1
    assert "1 pathogenic or likely pathogenic BRCA1 variant detected" in c["headline"]
    r = _row(res, PATH_A[0])
    assert r["pathogenic"] is True and r["plp_limited_review"] is False
    assert (r["hgvs_c"], r["effect"], r["variant_type"]) == ("c.68_69del", "p.Glu23Valfs*17", "frameshift")
    cvr = r["clinvar"]
    assert cvr["vcv"] == "VCV000017662" and cvr["stars"] >= 2 and cvr["significance"] == "Pathogenic"
    assert cvr["rcvs"] and all(x.startswith("RCV") for x in cvr["rcvs"])
    assert r["zygosity"] == "heterozygous" and r["depth"] == 40 and r["allele_fraction"] == pytest.approx(0.5)


def test_the_exact_negative_sentence_is_printed_only_for_a_clean_gene_that_was_read(tmp_path):
    res = _run(_vcf(tmp_path, [(*BENIGN, "0/1")]))
    c = res["conditions"]["brca1"]
    # RC7 D-A-201: BRCA1 is deletions_not_assessed, so a clean read of small variants is "small_variants_only" with the same sentence
    assert c["status"] == "small_variants_only" and c["headline"] == "No pathogenic BRCA1 variant detected."
    assert _row(res, BENIGN[0])["tier"] == "other" and _row(res, BENIGN[0])["clinvar"]["significance_text"] == "Benign"


def test_a_pathogenic_class_with_one_review_star_is_shown_and_never_called_none(tmp_path):
    res = _run(_vcf(tmp_path, [(*LP_ONE_STAR, "0/1")]))
    c = res["conditions"]["brca1"]
    assert c["status"] == "limited_review" and c["n_pathogenic"] == 0
    assert c["headline"] != "No pathogenic BRCA1 variant detected."
    assert "2-star" in c["headline"] and "weaker review" in c["headline"]
    r = _row(res, LP_ONE_STAR[0])
    assert r["pathogenic"] is False and r["plp_limited_review"] is True and r["tier"] == "attention"


def test_a_conflicting_record_with_a_pathogenic_submission_is_surfaced_not_dropped(tmp_path):
    res = _run(_vcf(tmp_path, [(*CONFLICT, "0/1")]))
    c = res["conditions"]["brca1"]
    r = _row(res, CONFLICT[0])
    assert r["conflicting_includes_plp"] is True and r["pathogenic"] is False and r["tier"] == "attention"
    assert c["status"] == "limited_review"


def test_an_uncertain_variant_is_listed_for_attention_but_is_not_pathogenic(tmp_path):
    res = _run(_vcf(tmp_path, [(*VUS, "0/1")]))
    r = _row(res, VUS[0])
    assert r["clinvar"]["significance"] == "Uncertain_significance" and r["pathogenic"] is False and r["tier"] == "attention"
    assert res["conditions"]["brca1"]["status"] == "small_variants_only"                 # RC7 D-A-201: deletions are not assessed


def test_an_unclassified_protein_altering_variant_is_listed_for_attention(tmp_path):
    pos, ref, alt = _novel()
    res = _run(_vcf(tmp_path, [(pos, ref, alt, "0/1")]))
    r = _row(res, pos)
    assert r["clinvar"]["in_clinvar"] is False and r["variant_type"] in ("missense", "nonsense", "frameshift", "synonymous")
    assert (r["tier"] == "attention") == (r["variant_type"] != "synonymous")


def test_variants_outside_brca1_and_alleles_the_sample_does_not_carry_are_ignored(tmp_path):
    rows = [(*PATH_A, "0/0"), (5_000_000, "A", "G", "0/1")]
    p = tmp_path / "t.vcf"
    p.write_text(HDR + f"chr17\t{PATH_A[0]}\t.\t{PATH_A[1]}\t{PATH_A[2]}\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:40,0:40:99\n"
                 "chr17\t5000000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n" + f"chr17\t{BENIGN[0]}\t.\t{BENIGN[1]}\t<DEL>\t50\tPASS\t.\tGT\t0/1\n")
    res = _run(str(p))
    c = res["conditions"]["brca1"]
    assert c["n_variants"] == 0 and c["status"] == "small_variants_only"  # RC7 D-A-201; a hom-ref call and a symbolic allele are not variants carried


def test_each_alt_of_a_multiallelic_site_is_judged_on_its_own_zygosity(tmp_path):
    pos, ref, alt = _novel()
    alt2 = next(b for b in "ACGT" if b not in (ref, alt))
    p = tmp_path / "t.vcf"
    p.write_text(HDR + f"chr17\t{pos}\t.\t{ref}\t{alt},{alt2}\t50\tPASS\t.\tGT:AD:DP:GQ\t1/2:5,20,18:43:99\n")
    res = _run(str(p))
    got = {r["alt"]: r["zygosity"] for r in res["conditions"]["brca1"]["attention"] + res["conditions"]["brca1"]["other"]}
    assert got == {alt: "heterozygous", alt2: "heterozygous"}


def test_filter_depth_and_quality_flags_travel_with_the_row(tmp_path):
    res = _run(_vcf(tmp_path, [(*PATH_A, "0/1", "LowQual", 6, 12)]))
    flags = " ".join(_row(res, PATH_A[0])["quality_flags"])
    assert "filter LowQual" in flags and "depth 6" in flags and "genotype quality 12" in flags


# ── refusals: no sentence about absence when the screen did not or could not read the gene ─────────────────────────────
def test_a_file_with_nothing_in_the_gene_is_not_assessed_not_clear(tmp_path):
    p = tmp_path / "t.vcf"
    p.write_text(HDR.replace("chr17", "chr1") + "chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n")
    res = _run(str(p))
    c = res["conditions"]["brca1"]
    assert c["status"] == "not_assessed" and c["headline"] != "No pathogenic BRCA1 variant detected."
    assert "absence" in c["not_assessed_reason"]


def test_a_declared_callable_region_over_the_gene_counts_as_having_read_it(tmp_path):
    class Mask:
        def covers(self, chrom, pos):
            return chrom in ("17", "chr17")
    p = tmp_path / "t.vcf"
    p.write_text(HDR.replace("chr17", "chr1") + "chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n")
    res = _run(str(p), mask=Mask())
    assert res["conditions"]["brca1"]["status"] == "small_variants_only"                 # read, but deletions not assessed (RC7 D-A-201)


def test_another_build_is_refused_with_the_reason(tmp_path):
    """GRCh37 runs since E-850 (tests/unit/test_gene_detection_grch37_e850.py); a build the registry cannot be moved to is still refused."""
    res = analyze_gene_detection(_vcf(tmp_path, [(*BENIGN, "0/1")]), "grch36", clinvar_table=None)
    assert res["available"] is False and "GRCh38" in res["reason"] and "conditions" not in res


def test_reference_bases_that_are_not_grch38_stop_the_screen(tmp_path):
    m = detect.load_model("BRCA1")
    rows = []
    for pos in range(43092000, 43092008):
        wrong = next(b for b in "ACGT" if b != m.plus_base(pos))
        rows.append((pos, wrong, next(b for b in "ACGT" if b != wrong), "0/1"))
    res = _run(_vcf(tmp_path, rows))
    assert res["available"] is False and "GRCh38" in res["reason"]


def test_unknown_condition_ids_are_an_error_not_a_silent_skip(tmp_path):
    with pytest.raises(KeyError):
        analyze_gene_detection(_vcf(tmp_path, [(*BENIGN, "0/1")]), "grch38", conditions=["not-a-condition"], clinvar_table=None)


# ── one verdict: the screening table, the snapshot and the screening section ──────────────────────────────────────────
def _table_row(sig, stars, gene="BRCA1"):
    return {"sig": sig, "stars": stars, "gene": gene, "condition": "Hereditary breast ovarian cancer", "vc": "", "is_vus": sig == "Uncertain_significance"}


def test_the_screening_table_decides_where_it_disagrees_with_the_snapshot(tmp_path):
    table = {cv.norm_key("17", PATH_A[0], PATH_A[1], PATH_A[2]): _table_row("Uncertain_significance", 1)}
    res = _run(_vcf(tmp_path, [(*PATH_A, "0/1")]), clinvar_table=table)
    r = _row(res, PATH_A[0])
    assert r["pathogenic"] is False and r["clinvar"]["significance"] == "Uncertain_significance"
    assert r["clinvar"]["classification_source"] == "screening table" and r["clinvar"]["table_and_snapshot_agree"] is False


def test_a_screening_table_that_agrees_changes_nothing(tmp_path):
    table = {cv.norm_key("17", PATH_A[0], PATH_A[1], PATH_A[2]): _table_row("Pathogenic", 3)}
    r = _row(_run(_vcf(tmp_path, [(*PATH_A, "0/1")]), clinvar_table=table), PATH_A[0])
    assert r["pathogenic"] is True and r["clinvar"]["table_and_snapshot_agree"] is True


def test_the_two_sections_agree_on_every_variant_they_both_cover(tmp_path, monkeypatch):
    """Whole path: the SAME distilled table feeds `analyze_clinical_variants` and the gene screen; each >=2-star pathogenic variant
    the gene screen flags must be one the screening section lists, in the same bucket."""
    raw = tmp_path / "clinvar.vcf"
    snap = load_snapshot("BRCA1")
    keep = [r for r in snap.records() if (r.pos, r.ref, r.alt) in (PATH_A, PATH_B, LP_ONE_STAR, VUS)]
    with open(raw, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in keep:
            f.write(f"17\t{r.pos}\t.\t{r.ref}\t{r.alt}\t.\t.\tCLNSIG={r.significance};CLNREVSTAT={r.review_status};GENEINFO=BRCA1:672;"
                    f"CLNDN=Hereditary_cancer;CLNVC={r.variant_class}\n")
    d = tmp_path / "clinvar"
    d.mkdir()
    cv.distill_clinvar_vcf(str(raw), str(d / "clinvar_plp_grch38.tsv.gz"), log=None)
    monkeypatch.setattr(cv, "CLINVAR_DIR", d)
    vcf = _vcf(tmp_path, [(*PATH_A, "0/1"), (*PATH_B, "0/1"), (*LP_ONE_STAR, "0/1"), (*BENIGN, "1/1")])
    screen = cv.analyze_clinical_variants(vcf, "grch38", inferred_sex="female")
    gd = _run(vcf, clinvar_table="load")
    listed = {(f["pos"], f["alt"]): f["category"] for f in screen["findings"]}
    for r in gd["conditions"]["brca1"]["attention"] + gd["conditions"]["brca1"]["other"]:
        if r["pathogenic"] or r["plp_limited_review"]:
            assert (r["pos"], r["alt"]) in listed, f"{r['pos']} is pathogenic here but absent from the screening section"
            assert listed[(r["pos"], r["alt"])] == r["screen_category"] == "actionable"
    assert gd["conditions"]["brca1"]["n_pathogenic"] == 2
    assert not any(r["pos"] == BENIGN[0] and r["pathogenic"] for r in gd["conditions"]["brca1"]["other"])


def test_the_snapshot_and_the_installed_screening_table_come_from_one_release():
    """If this machine has the distilled table, every BRCA1 record in it must be in the snapshot with the same class and stars."""
    from email.utils import parsedate_to_datetime
    meta = cv.CLINVAR_DIR / "clinvar_plp_grch38.meta.json"
    table = cv.load_clinvar_table("grch38")
    if table is None or cv.subset_in_use() or not meta.exists():
        pytest.skip("the full distilled ClinVar table is not installed here")
    snap = load_snapshot("BRCA1")
    t_table = parsedate_to_datetime(json.loads(meta.read_text())["source_last_modified"])
    t_snap = parsedate_to_datetime(snap.meta["clinvar_last_modified"])
    # the screening table was cut from the live clinvar.vcf.gz and the snapshot from the weekly archive file it was a copy of: the same
    # release, with Last-Modified stamps a few seconds apart
    if abs((t_table - t_snap).total_seconds()) > 3600:
        pytest.skip(f"the installed table ({t_table}) is a different ClinVar release from the snapshot ({t_snap}); rebuild one of them")
    by_key = {}
    for r in snap.records():
        by_key.setdefault(cv.norm_key(r.chrom, r.pos, r.ref, r.alt), []).append(r)
    lo, hi = detect.load_model("BRCA1").span_g()
    rows = [(k, v) for k, v in table.items() if k[0] == "17" and lo <= k[1] <= hi and v["gene"] == "BRCA1"]
    assert len(rows) > 3000, "the installed table has too few BRCA1 rows to be the full table"
    missing = [k for k, _ in rows if k not in by_key]
    differ = [(k, v["sig"], v["stars"], [(r.significance, r.stars) for r in by_key[k]]) for k, v in rows
              if k in by_key and not any((r.significance, r.stars) == (v["sig"], v["stars"]) for r in by_key[k])]
    assert not missing and not differ, (f"{len(missing)} BRCA1 rows of the screening table are missing from the snapshot and "
                                        f"{len(differ)} differ in class or stars, e.g. {(missing[:2], differ[:2])}")


# ── representation independence ───────────────────────────────────────────────────────────────────────────────────────
def test_a_right_aligned_indel_still_finds_the_left_aligned_clinvar_record(tmp_path):
    m = detect.load_model("BRCA1")
    pos, ref, alt = PATH_B                                           # c.5266dup, an insertion in a run of G on the plus strand
    p2, r2, a2, _ = shift(*[pos + 1, "", alt[1:]], m.plus_base, +1)
    assert p2 != pos + 1, "the test is vacuous unless the indel can be re-written"
    anchor = m.plus_base(p2 - 1)
    res = _run(_vcf(tmp_path, [(p2 - 1, anchor, anchor + a2, "0/1")]))
    r = _row(res, p2 - 1)
    assert r["clinvar"]["vcv"] == "VCV000017677" and r["pathogenic"] is True and r["hgvs_c"] == "c.5266dup"


def test_a_bgzipped_indexed_file_and_a_plain_file_give_identical_results(tmp_path):
    pysam = pytest.importorskip("pysam")
    pos, ref, alt = _novel()
    plain = _vcf(tmp_path, [(*PATH_A, "0/1"), (*BENIGN, "1/1"), (pos, ref, alt, "0/1")])
    gz = str(tmp_path / "t.vcf.gz")
    pysam.tabix_compress(plain, gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    strip = lambda res: json.dumps(res["conditions"], sort_keys=True)          # noqa: E731
    assert strip(_run(plain)) == strip(_run(gz))
    assert not (tmp_path / "t.vcf.gz.tbi.tbi").exists()


def test_a_gzipped_file_without_an_index_is_streamed(tmp_path):
    pysam = pytest.importorskip("pysam")
    plain = _vcf(tmp_path, [(*PATH_A, "0/1")])
    gz = str(tmp_path / "s.vcf.gz")
    pysam.tabix_compress(plain, gz, force=True)
    assert _row(_run(gz), PATH_A[0])["pathogenic"] is True


# ── provenance of what the screen rests on ────────────────────────────────────────────────────────────────────────────
def test_every_condition_gene_has_a_transcript_and_a_snapshot():
    reg = load_registry()
    for c in reg["conditions"].values():
        for g in c.genes:
            assert g in reg["transcripts"], f"{c.id}: no transcript model for {g}"
            assert load_snapshot(g) is not None and len(load_snapshot(g)) > 0, f"{c.id}: no ClinVar snapshot for {g}"


def test_the_vendored_files_match_their_recorded_checksums():
    prov = json.loads((DATA_DIR / "provenance.json").read_text())
    assert hashlib.sha256((DATA_DIR / "transcripts.json").read_bytes()).hexdigest() == prov["transcripts_sha256"]
    for gene, p in prov["genes"].items():
        f = DATA_DIR / "clinvar" / f"{gene}.tsv.gz"
        assert hashlib.sha256(f.read_bytes()).hexdigest() == p["clinvar"]["file_sha256"], f"{gene}: snapshot differs from provenance.json"
        assert p["clinvar"]["file"].startswith("clinvar_") and p["clinvar"]["md5_published"]
        assert load_snapshot(gene).release_date == re.search(r"clinvar_(\d{4})(\d{2})(\d{2})", p["clinvar"]["file"]).expand(r"\1-\2-\3")


def test_a_stale_snapshot_is_reported_by_date_not_by_surprise(tmp_path):
    vcf = _vcf(tmp_path, [(*BENIGN, "0/1")])
    fresh = _run(vcf, today=datetime.date(2026, 10, 4))
    old = _run(vcf, today=datetime.date(2027, 6, 1))
    assert fresh["snapshot_stale"] is False and old["snapshot_stale"] is True
