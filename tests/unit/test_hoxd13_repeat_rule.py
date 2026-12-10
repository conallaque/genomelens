# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-176 (2026-11-29): the HOXD13 alanine-repeat rule (synpolydactyly 1; Gottschalk et al., Genet Med 2023;25:100928, PMID 37427568), SYNTHETIC reads and the repository's own reference only.

HOXD13 is not one of the 31 loci of the pinned ExpansionHunter v5.0.0 catalog, so this program adds it (data/repeat/extra_catalog_loci.json, merged by core/repeat_eh.py::load_catalog) and reads it against a rule
in data/repeat/repeat_rules.json: 15 alanines is normal, 22 (+7) is the incompletely penetrant size, 23 or more is pathogenic, +1 to +6 and anything shorter than 15 get no category. The COUNTING OFFSET, which the
PABPN1 note warns about, is none: the catalog's 45 bp are 15 GCN codons, 15 alanines in frame (derived below from the local GRCh38, and checked end to end on simulated reads sized by the real tool)."""
from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from core import repeat_eh as eh
from core.repeat_calls import REPEAT_RULES, categorize
from core.repeat_calls import RepeatCallStatus as S
from core.repeat_calls import RepeatCategory as C

ROOT = Path(__file__).resolve().parents[2]
CHROM, T0, T1 = "2", 176093058, 176093103                      # the catalog's 0-based half-open region: 45 bp
CODONS = ["GCG", "GCG", "GCG", "GCG", "GCA", "GCG", "GCG", "GCT", "GCG", "GCG", "GCG", "GCG", "GCG", "GCA", "GCC"]
HOXD13 = {"LocusId": "HOXD13", "LocusStructure": "(GCN)*", "ReferenceRegion": f"{CHROM}:{T0}-{T1}", "VariantType": "Repeat"}


def _locus(genotype, ci, span, *, cov=30.0, read_len=150):
    var = {"Genotype": genotype, "GenotypeConfidenceInterval": ci, "CountsOfSpanningReads": span, "RepeatUnit": "GCN", "VariantType": "Repeat"}
    return {"Coverage": cov, "ReadLength": read_len, "AlleleCount": 2, "Variants": {"v1": var}}


# ── the locus and the counting offset ────────────────────────────────────────────────────────────────────────────────────────────
def test_the_extra_locus_is_the_one_the_catalog_lacks_and_is_merged_once():
    doc = json.loads((ROOT / "data" / "repeat" / "extra_catalog_loci.json").read_text(encoding="utf-8"))
    assert doc["loci"] == [HOXD13] and "NO offset" in doc["_meta"]["HOXD13"]
    assert [e["LocusId"] for e in eh.extra_loci()] == ["HOXD13"]
    from core.external_callers import ToolRefused, resolve_tool
    try:
        root = resolve_tool("expansion_hunter").root
    except ToolRefused:
        pytest.skip("ExpansionHunter v5.0.0 is not installed")
    own = json.loads(eh.catalog_path(root).read_text())
    assert len(own) == 31 and "HOXD13" not in {e["LocusId"] for e in own}                    # the pinned catalog is not changed
    merged = eh.load_catalog(root)
    assert [e["LocusId"] for e in merged].count("HOXD13") == 1 and len(merged) == 32 and merged[-1] == HOXD13
    assert (CHROM, T0 - eh.LOCUS_MARGIN, T1 + eh.LOCUS_MARGIN) in eh.catalog_regions(merged)   # the reads of the locus are extracted


def test_the_reference_tract_is_fifteen_gcn_codons_and_fifteen_alanines_so_there_is_no_offset():
    pysam = pytest.importorskip("pysam")
    fasta = eh.default_reference()
    if not fasta.is_file():
        pytest.skip("reference/genome/GRCh38.fa is not linked")
    tract = pysam.FastaFile(str(fasta)).fetch(CHROM, T0, T1).upper()
    assert len(tract) == 45 and [tract[i:i + 3] for i in range(0, 45, 3)] == CODONS
    assert all(c.startswith("GC") for c in CODONS)                                            # every codon is GCN, which is alanine
    # the tract is the whole alanine run: the codons on either side are not alanine
    flank = pysam.FastaFile(str(fasta)).fetch(CHROM, T0 - 6, T1 + 6).upper()
    assert flank[:6] == "GGGCGG" and flank[-6:] == "TCCGGC"                                   # G R ... S G: arginine and serine, not GCN
    # the same arithmetic as the catalog's unit count: region length over motif length
    assert (T1 - T0) / len("GCN") == 15.0 == len(CODONS)


# ── the rule ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("n,cat", [(0, C.INDETERMINATE), (8, C.INDETERMINATE), (14, C.INDETERMINATE), (15, C.NORMAL), (16, C.INDETERMINATE), (17, C.INDETERMINATE), (18, C.INDETERMINATE),
                                   (21, C.INDETERMINATE), (22, C.REDUCED_PENETRANCE), (23, C.PATHOGENIC), (24, C.PATHOGENIC), (29, C.PATHOGENIC), (40, C.PATHOGENIC)])
def test_the_alanine_count_bands(n, cat):
    """15 normal; 16 to 21 no category (+1 or +2 benign from an earlier report, +3 to +6 unclear and never seen); +7 is the incompletely penetrant size; +8 and more pathogenic; shorter than 15 no category."""
    assert categorize("HOXD13", n)[0] is cat


def test_the_shipped_rule_is_a_primary_source_read_directly_and_says_what_it_does_not_cover():
    r = REPEAT_RULES["HOXD13"]
    assert r.tier == "primary" and r.inheritance == "AD" and r.verification == "read_directly" and r.catalog_motif == "(GCN)*"
    assert "PMID 37427568" in r.source and "read directly" in r.source and "docs/evidence/repeats/HOXD13.json" in r.source
    assert "other HOXD13 variants" in r.caveat and "incompletely penetrant" in r.caveat and "unpriced" in r.caveat
    assert any("Synpolydactyly" in d for d in r.diseases)


def test_the_shipped_entry_is_what_the_builder_makes_from_the_evidence_file_and_the_evidence_agrees_with_the_paper():
    from tools.builders.build_repeat_rules import build
    shipped = json.loads((ROOT / "data" / "repeat" / "repeat_rules.json").read_text(encoding="utf-8"))["rules"]["HOXD13"]
    made = build(None)["rules"]["HOXD13"]
    for k in made:
        if k not in ("population_check", "strchive_cross_check"):                              # a rebuild without public-genome scans cannot make the population check (the next test does)
            assert shipped[k] == made[k], k
    assert shipped["strchive_cross_check"]["strchive_benign"] == [15, 15] and shipped["strchive_cross_check"]["strchive_pathogenic_min"] == 22
    ev = json.loads((ROOT / "docs" / "evidence" / "repeats" / "HOXD13.json").read_text(encoding="utf-8"))
    assert ev["verification_status"] == "read_directly" and ev["bands"] == shipped["bands"]
    for q in ev["threshold_quotes"]:
        assert len(q["quote"].split()) <= 15 and "PMID 37427568" in q["pmid_or_url"], q["quote"]  # short quotes only, each naming the paper
    # the bands are the paper's numbers: 15 alanines, at least 7 more is pathogenic (22), the three unaffected heterozygotes carried +7 (22)
    assert [b for b in shipped["bands"] if b[2] in ("normal", "reduced_penetrance", "pathogenic")] == [[15, 15, "normal"], [22, 22, "reduced_penetrance"], [23, None, "pathogenic"]]


# ── what a scan says about it ────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("genotype,span,cat", [("15/15", "(15, 12)", C.NORMAL), ("13/15", "(13, 6), (15, 9)", C.NORMAL), ("15/17", "(15, 8), (17, 7)", C.INDETERMINATE),
                                               ("15/22", "(15, 10), (22, 8)", C.REDUCED_PENETRANCE), ("15/25", "(15, 10), (25, 9)", C.PATHOGENIC)])
def test_a_scan_reads_the_longer_allele_against_the_rule_and_says_the_locus_was_added(genotype, span, cat):
    a, b = (int(x) for x in genotype.split("/"))
    c = eh.translate_locus(HOXD13, _locus(genotype, f"{a}-{a}/{b}-{b}", span), sex="female", tag="v5.0.0")
    assert c.gene == "HOXD13" and c.status is S.DIRECT_REPEAT_CALL and c.pathogenicity_category is cat and c.repeat_motif == "GCN"
    assert (c.allele_1_repeat_count, c.allele_2_repeat_count) == (a, b) and "added to the pinned tool's catalog by this program" in c.provenance


def test_the_report_row_for_an_expanded_hoxd13_is_an_attention_row_with_the_rules_caveat_and_no_untreatable_counseling_note():
    from risk.repeat_interpret import interpret
    c = eh.translate_locus(HOXD13, _locus("15/25", "15-15/25-25", "(15, 10), (25, 9)"), sex="female", tag="v5.0.0")
    scan = eh.RepeatScan("called", (c,), sex="female", coverage=30.0, read_length=150, provenance={"tool": "ExpansionHunter", "tag": "v5.0.0", "status": "ran"})
    [row] = interpret(scan)["rows"]
    assert row["flag"] == "attention" and "pathogenic range" in row["text"] and row["inheritance"] == "AD" and row["alleles"] == [15, 25]
    assert "other HOXD13 variants" in row["caveat"] and row["counseling_note"] == "" and "primary source read directly" in row["source_label"]
    low = eh.translate_locus(HOXD13, _locus("15/25", "15-15/25-25", "(15, 10), (25, 2)"), sex="female", tag="v5.0.0")     # thin spanning support: a prompt, never a result
    assert low.status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE


# ── the pinned tool on simulated reads (skipped where it is not installed) ──────────────────────────────────────────────────────────
def _simulate_hoxd13(out: Path, alanines, fasta: Path, cov=30, rl=150, seed=11):
    """Two haplotypes built from the real reference around the tract: the reference's 15 codons, and for an expansion extra copies of its LAST codons (the published +7 is a duplication of the last seven)."""
    import pysam
    rnd = random.Random(seed)
    fa = pysam.FastaFile(str(fasta))
    ref_tract = fa.fetch(CHROM, T0, T1).upper()
    left, right = fa.fetch(CHROM, T0 - 700, T0).upper(), fa.fetch(CHROM, T1, T1 + 700).upper()

    def comp(s):
        return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

    def tract(n):
        return ref_tract + (ref_tract[-3 * (n - 15):] if n > 15 else "")

    haps = [left + tract(n) + right for n in alanines]
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": s, "LN": n} for s, n in zip(fa.references, fa.lengths, strict=True)]}
    cid = list(fa.references).index(CHROM)
    recs = []
    for hi, h in enumerate(haps):
        tract_len = 3 * alanines[hi]
        for i in range(int(cov * len(h) / (2 * rl) / len(haps))):
            f = rnd.randint(300, 420)
            s = rnd.randint(0, len(h) - f)

            def refpos(k, tract_len=tract_len):
                if k < 700:
                    return T0 - 700 + k
                if k >= 700 + tract_len:
                    return T1 + (k - 700 - tract_len)
                return T0 + min(k - 700, T1 - T0 - 1)
            p1, p2 = refpos(s), refpos(s + f - rl)
            recs.append((p1, f"p{hi}_{i}", h[s:s + rl], 99, p2, f))
            recs.append((p2, f"p{hi}_{i}", comp(h[s + f - rl:s + f]), 147, p1, -f))
    recs.sort(key=lambda x: x[0])
    with pysam.AlignmentFile(str(out), "wb", header=hdr) as o:
        for pos, name, seq, flag, mpos, tlen in recs:
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = name, seq, flag, cid
            a.reference_start, a.mapping_quality, a.cigar = pos, 60, [(0, rl)]
            a.next_reference_id, a.next_reference_start, a.template_length = cid, mpos, tlen
            a.query_qualities = pysam.qualitystring_to_array("I" * rl)
            o.write(a)
    pysam.index(str(out))


@pytest.mark.parametrize("alanines,category", [((15, 15), C.NORMAL), ((15, 22), C.REDUCED_PENETRANCE), ((15, 25), C.PATHOGENIC)])
def test_the_pinned_tool_sizes_simulated_hoxd13_alleles_in_alanines_with_no_offset(tmp_path, alanines, category):
    pytest.importorskip("pysam")
    from core.external_callers import ToolRefused, resolve_tool
    try:
        resolve_tool("expansion_hunter")
    except ToolRefused:
        pytest.skip("ExpansionHunter v5.0.0 is not installed")
    fasta = eh.default_reference()
    if not fasta.is_file():
        pytest.skip("reference/genome/GRCh38.fa is not linked")
    bam = tmp_path / "hoxd13.bam"
    _simulate_hoxd13(bam, alanines, fasta)
    scan = eh.call_repeats(str(bam), tmp_path / "work", sex="female")
    assert scan.usable, scan.reason
    c = scan.by_gene()["HOXD13"]
    assert c.status is S.DIRECT_REPEAT_CALL, (c.status, c.provenance)
    assert sorted((c.allele_1_repeat_count, c.allele_2_repeat_count)) == sorted(alanines)       # the unit count is the alanine count: 15 stays 15, +7 is 22
    assert c.pathogenicity_category is category


def test_a_run_can_be_limited_to_one_locus_so_a_validation_reads_only_that_locus(tmp_path):
    pytest.importorskip("pysam")
    from core.external_callers import ToolRefused, resolve_tool
    try:
        resolve_tool("expansion_hunter")
    except ToolRefused:
        pytest.skip("ExpansionHunter v5.0.0 is not installed")
    fasta = eh.default_reference()
    if not fasta.is_file():
        pytest.skip("reference/genome/GRCh38.fa is not linked")
    bam = tmp_path / "hoxd13.bam"
    _simulate_hoxd13(bam, (15, 15), fasta)
    scan = eh.call_repeats(str(bam), tmp_path / "work", sex="female", only=("hoxd13",))
    assert scan.usable and [c.gene for c in scan.calls] == ["HOXD13"] and scan.calls[0].status is S.DIRECT_REPEAT_CALL


def test_the_rule_agrees_with_fifty_healthy_public_genomes_and_the_committed_scans_reproduce_the_shipped_check():
    from tools.builders.build_repeat_rules import build, population_check
    scans = [json.loads(line) for line in (ROOT / "docs" / "evidence" / "repeats" / "HOXD13-population-scans.jsonl").read_text(encoding="utf-8").splitlines()]
    shipped = json.loads((ROOT / "data" / "repeat" / "repeat_rules.json").read_text(encoding="utf-8"))["rules"]["HOXD13"]
    bands = [tuple(b) for b in shipped["bands"]]
    chk = population_check("HOXD13", bands, scans)
    assert chk == shipped["population_check"] and chk["agrees"] and chk["n_alleles"] == 100 == 2 * len(scans)
    assert chk["median"] == 15 and chk["median_band"] == "normal" and chk["max"] < 22 and chk["alleles_by_band"] == {"normal": 99, "indeterminate": 1}     # the reference is 15; one rare 19, in no category
    assert all(r["loci"]["HOXD13"]["status"] == "direct_repeat_call" for r in scans)                  # every genome gave a confident call: the GC-rich tract is not a coverage hole at 30x
    assert build(scans)["rules"]["HOXD13"]["population_check"] == chk                                 # the builder, given the scans, makes the same entry

