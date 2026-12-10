# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The analyzer's side of the rare-variant scan in the Neurodevelopment section (D28): the alleles it hands over, the files it refuses, how each gene gets its result, and one run from a VCF to the page.

SYNTHETIC FILES AND TABLES -- NOT A REAL PERSON. The scan itself is held in `test_gene_rare_variants.py` and its sentences in `test_gene_rare_variants_page.py`. Here: only passing variant alleles are handed over, a chip export or an array VCF
is told that the scan needs a whole-genome or exome file, the default (no scan) leaves the section exactly as it was, nothing is added up, and the whole chain reads as whole sentences.
"""
from __future__ import annotations

from test_gene_rare_variants import _write_tables
from test_intelligence_markers_wording import elliptical, text

from report.pages.intelligence_markers import build_intelligence_markers_html
from risk import gene_rare_variants as G
from risk import novel_variants as NV
from risk.intelligence_markers import (
    RARE_NEEDS,
    analyze_intelligence_markers,
    count_vcf_variants,
    load_markers,
    rare_variant_scan,
)

GENES = load_markers()["genes"]
_HEAD = ("##fileformat=VCFv4.2\n##contig=<ID=chr7,length=159345973>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")

#: FOXP2 spans chr7:114,086,327-114,693,765 on GRCh38 (NCBI Gene)
ROWS = [
    ("chr7", "114100000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"),                    # heterozygous
    ("chr7", "114200000", ".", "C", "T", "50", "PASS", ".", "GT", "1|1"),                    # homozygous
    ("chr7", "114250000", ".", "G", "A,T", "50", "PASS", ".", "GT", "1/2"),                  # two alternate alleles, both carried
    ("chr7", "114260000", ".", "G", "A,T", "50", "PASS", ".", "GT", "0/2"),                  # the second alternate only
    ("chr7", "114300000", ".", "G", "A", "50", "LowQual", ".", "GT", "0/1"),                 # filtered
    ("chr7", "114400000", ".", "T", "<NON_REF>", ".", ".", "END=114400100", "GT", "0/1"),    # a reference block's placeholder
    ("chr7", "114500000", ".", "A", "C", "50", "PASS", ".", "GT", "./."),                    # no call
    ("chr7", "100000000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"),                    # outside every gene
]
CARRIED = [("114100000", "A", "G", "heterozygous"), ("114200000", "C", "T", "homozygous"), ("114250000", "G", "A", "heterozygous"),
           ("114250000", "G", "T", "heterozygous"), ("114260000", "G", "T", "heterozygous")]


def _vcf(tmp_path, rows=ROWS, name="calls.vcf") -> str:
    p = tmp_path / name
    p.write_text(_HEAD + "".join("\t".join(r) + "\n" for r in rows))
    return str(p)


def _foxp2(result):
    return next(g for g in result["genes"] if g["gene"] == "FOXP2")


def test_the_alleles_are_handed_over_only_when_asked_and_only_the_passing_variant_alleles_the_first_sample_carries(tmp_path):
    path = _vcf(tmp_path)
    plain = count_vcf_variants(path, "grch38", GENES)
    asked = count_vcf_variants(path, "grch38", GENES, collect_alleles=True)
    assert "alleles" not in plain and plain["genes"] == asked["genes"], "asking for the alleles changes no count"
    assert asked["genes"]["FOXP2"] == {"n": 5, "het": 3, "hom": 1, "contig_seen": True}
    assert [(a["pos"], a["ref"], a["alt"], a["zygosity"]) for a in asked["alleles"]["FOXP2"]] == [(int(p), r, a, z) for p, r, a, z in CARRIED]
    assert {a["chrom"] for a in asked["alleles"]["FOXP2"]} == {"7"}, "the contig is named without 'chr', as the page and the tables expect"
    assert all(not v for g, v in asked["alleles"].items() if g != "FOXP2"), "no other gene holds an allele"


def test_a_chip_export_an_array_vcf_and_a_file_the_variants_of_which_cannot_be_placed_are_refused_with_the_reason():
    calls = {"available": True, "genes": {}, "alleles": {}}
    chip = rare_variant_scan(calls, "grch38", {"available": True}, vcf_path=None)
    assert chip == {"available": False, "reason": f"{RARE_NEEDS}, and this file is a chip export or another kind of genotype file"}
    array = rare_variant_scan(calls, "grch38", {"available": True, "assay_scope": "ARRAY"}, vcf_path="x.vcf")
    assert array == {"available": False, "reason": f"{RARE_NEEDS}, and this file is a genotyping array exported as a VCF"}
    unknown = rare_variant_scan({"available": False, "reason": "gene spans exist for GRCh38 and GRCh37; this file is of unknown build"}, "", {"available": True}, vcf_path="x.vcf")
    assert unknown["available"] is False and unknown["reason"].startswith("the file's variants could not be placed in the genes: gene spans exist")
    for r in (chip, array, unknown):
        assert not elliptical(text(f"Rare variants: not scanned, because {r['reason']}.")), r


def test_the_default_leaves_the_section_as_it_was_no_scan_no_alleles_and_no_sentence_about_rare_variants(tmp_path):
    r = analyze_intelligence_markers({"available": True, "findings": [], "assay_scope": "WGS"}, None, vcf_path=_vcf(tmp_path), build="grch38")
    assert r["rare_scan"] is None and all(g["rare"] is None for g in r["genes"])
    assert "alleles" not in r["calls"] and "genes" not in r["calls"]
    assert "Rare variants" not in build_intelligence_markers_html(r) and "gnomAD" not in build_intelligence_markers_html(r)


def test_the_analyzer_hands_the_alleles_to_the_scan_and_puts_each_genes_result_on_that_gene(tmp_path, monkeypatch):
    seen = {}

    def fake_scan(alleles, build, *, clinvar_result=None, commercial_safe=False, models=None):
        seen.update(alleles=alleles, build=build, commercial_safe=commercial_safe, clinvar=clinvar_result)
        return {"available": True, "build": build, "tables": [{"name": "gnomAD"}], "not_installed": [], "refused": [],
                "genes": {g: {"scanned": True, "rare": [], "model": True, "marker": g} for g in alleles}}

    monkeypatch.setattr(G, "scan", fake_scan)
    cv = {"available": True, "findings": [], "assay_scope": "WGS"}
    r = analyze_intelligence_markers(cv, None, vcf_path=_vcf(tmp_path), build="grch38", scan_rare=True, commercial_safe=True)
    assert seen["build"] == "grch38" and seen["commercial_safe"] is True and seen["clinvar"] is cv
    assert [(a["pos"], a["alt"]) for a in seen["alleles"]["FOXP2"]] == [(int(p), a) for p, _, a, _ in CARRIED]
    assert all(g["rare"]["marker"] == g["gene"] for g in r["genes"]), "each gene carries its own result and no other gene's"
    assert "genes" not in r["rare_scan"] and r["rare_scan"]["assay_scope"] == "WGS" and r["rare_scan"]["available"] is True
    assert "alleles" not in r["calls"] and "genes" not in r["calls"], "the alleles are handed to the scan and not kept in the section's own result"


def test_a_chip_file_with_the_scan_asked_for_says_why_it_was_not_run_once_and_shows_no_gene_block():
    r = analyze_intelligence_markers({"available": True, "findings": []}, None, vcf_path=None, build="grch37", scan_rare=True, rsid_genotypes={"rs1": "AA"})
    assert r["rare_scan"]["available"] is False and all(g["rare"] is None for g in r["genes"])
    t = text(build_intelligence_markers_html(r))
    why = "Rare variants: not scanned, because the rare-variant scan needs a whole-genome or exome variant file, and this file is a chip export or another kind of genotype file."
    assert t.count(why) == 1 and not elliptical(why)
    assert "Rare variants (research only" not in t and "Rare variants: this file carries no variant" not in t


def test_with_no_frequency_table_installed_nothing_is_scanned_and_the_page_says_so_in_a_whole_sentence(tmp_path, monkeypatch):
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setattr(NV, "REFERENCE_DIR", empty)
    r = analyze_intelligence_markers({"available": True, "findings": [], "assay_scope": "WGS"}, None, vcf_path=_vcf(tmp_path), build="grch38", scan_rare=True)
    assert r["rare_scan"]["available"] is False and all(g["rare"] is None for g in r["genes"])
    why = "Rare variants: not scanned, because no frequency table is available for this build (no gnomAD table is installed)."
    t = text(build_intelligence_markers_html(r))
    assert t.count(why) == 1 and not elliptical(why)


def test_a_vcf_through_the_scan_to_the_page_lists_the_rare_alleles_with_their_scores_and_leaves_out_the_common_one(tmp_path, monkeypatch):
    """The whole chain on synthetic tables: the file's alleles, the frequency rule, AlphaMissense where it has a row, ClinVar's own status, and the section's sentences."""
    tables = tmp_path / "tables"
    _write_tables(tables, [(114100000, "A", "G", "0.00005"), (114200000, "C", "T", "0.2")], am_rows=[(114100000, "A", "G", "R5G", "0.91", "likely_pathogenic")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tables)
    monkeypatch.setattr(G, "load_models", lambda: {})              # no transcript model: a substitution is named by the protein table that scored it
    cv = {"available": True, "findings": [], "assay_scope": "WGS",
          "watchlist": {"available": True, "items": [{"gene": "FOXP2", "kind": "U", "stars": 1, "chrom": "7", "pos": 114250000, "ref": "G", "alt": "A"}]}}
    r = analyze_intelligence_markers(cv, None, vcf_path=_vcf(tmp_path), build="grch38", scan_rare=True)
    rows = _foxp2(r)["rare"]["rare"]
    assert [(x["pos"], x["alt"], x["gnomad"]["state"]) for x in rows] == [(114100000, "G", "CONFIRMED_RARE"), (114250000, "A", "ABSENT_FROM_GNOMAD"), (114250000, "T", "ABSENT_FROM_GNOMAD"),
                                                                        (114260000, "T", "ABSENT_FROM_GNOMAD")], "the common allele (20%) is not listed"
    t = text(build_intelligence_markers_html(r))
    assert ("chr7:114,100,000 A>G, heterozygous. Missense variant, p.Arg5Gly. Seen in 0.005% of gnomAD alleles. AlphaMissense 0.91, predicted to damage the protein. "
            "ClinVar does not list it as disease-causing, uncertain or conflicting.") in t
    assert "chr7:114,250,000 G>A, heterozygous. Its effect on the protein was not worked out. Not seen in gnomAD. ClinVar lists it as of uncertain significance." in t
    assert "chr7:114,200,000" not in t, "a variant gnomAD calls common is not listed"
    assert "Rare variants: each gene below lists the variants this file carries there that gnomAD calls rare" in t and "gnomAD, AlphaMissense" in t
    assert not elliptical(t)
    assert "this file carries no variant in the gene that gnomAD calls rare" in t, "a gene with nothing listed says so"


def test_with_no_clinvar_screen_the_variants_say_nothing_about_clinvar_and_the_section_says_once_that_it_was_not_checked(tmp_path, monkeypatch):
    tables = tmp_path / "tables"
    _write_tables(tables, [(114100000, "A", "G", "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tables)
    monkeypatch.setattr(G, "load_models", lambda: {})
    r = analyze_intelligence_markers(None, None, vcf_path=_vcf(tmp_path), build="grch38", scan_rare=True)
    assert r["rare_scan"]["available"] is True and r["rare_scan"]["clinvar_coverage"] == "none"
    assert {x["clinvar"] for x in _foxp2(r)["rare"]["rare"]} == {"not checked"}
    t = text(build_intelligence_markers_html(r))
    assert t.count("ClinVar was not checked for these variants, because the ClinVar screen did not run on this file") == 1
    assert "chr7:114,100,000 A>G, heterozygous." in t and "ClinVar does not list it as" not in t.split("Rare variants (research only")[1]


def test_an_unseen_deletion_is_listed_apart_as_weak_evidence_of_rarity_from_a_vcf_to_the_page(tmp_path, monkeypatch):
    """An insertion or deletion with no gnomAD record is not called unseen: it is listed under its own heading with its hedge, because the table is thin for them."""
    tables = tmp_path / "tables"
    _write_tables(tables, [(114100000, "A", "G", "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tables)
    monkeypatch.setattr(G, "load_models", lambda: {})
    rows = [("chr7", "114100000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"), ("chr7", "114300000", ".", "AGT", "A", "50", "PASS", ".", "GT", "0/1")]
    cv = {"available": True, "findings": [], "assay_scope": "WGS", "watchlist": {"available": True, "items": []}}
    r = analyze_intelligence_markers(cv, None, vcf_path=_vcf(tmp_path, rows), build="grch38", scan_rare=True)
    by = {x["pos"]: x for x in _foxp2(r)["rare"]["rare"]}
    assert by[114100000]["gnomad"]["weak_absence"] is False and by[114300000]["gnomad"]["weak_absence"] is True
    t = text(build_intelligence_markers_html(r))
    head = "Insertions and deletions that gnomAD's table has no record of (weak evidence that they are rare):"
    assert t.count(head) == 1 and t.index("chr7:114,300,000 AGT>A, heterozygous.") > t.index(head) and t.index("chr7:114,100,000 A>G") < t.index(head)
    assert "Not found in gnomAD's table, which is thin for insertions and deletions, so this is weak evidence that it is rare." in t and not elliptical(t)


def test_a_file_on_the_older_build_without_the_newer_builds_genome_is_told_once_and_nothing_is_listed(tmp_path, monkeypatch):
    # the test's own name is part of tmp_path, and a table path that names a build is read as that build: no build token in this name
    tables = tmp_path / "tables"
    _write_tables(tables, [(114100000, "A", "G", "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tables)
    r = analyze_intelligence_markers({"available": True, "findings": [], "assay_scope": "WGS"}, None, vcf_path=_vcf(tmp_path), build="grch37", scan_rare=True)
    assert r["rare_scan"]["available"] is False, r["rare_scan"]
    assert all(g["rare"] is None for g in r["genes"])
    why = ("Rare variants: not scanned, because this file is GRCh37, its positions are moved to GRCh38 and checked against the GRCh38 reference genome before anything is looked up, "
           "and that genome is not installed (`python setup.py` installs it).")
    t = text(build_intelligence_markers_html(r))
    assert t.count(why) == 1 and not elliptical(why) and "Rare variants (research only" not in t


def test_a_failure_inside_the_scan_costs_the_section_nothing_else_and_is_said_once(tmp_path, monkeypatch):
    """The pipeline stage drops a whole section that raises, so the rare-variant list, an addition to the section, must not be able to raise."""
    def boom(*a, **k):
        raise RuntimeError("a table was damaged")

    monkeypatch.setattr(G, "scan", boom)
    cv = {"available": True, "findings": [], "assay_scope": "WGS", "watchlist": {"available": True, "items": []}}
    r = analyze_intelligence_markers(cv, None, vcf_path=_vcf(tmp_path), build="grch38", scan_rare=True)
    assert r["rare_scan"] == {"available": False, "reason": "the scan failed (RuntimeError), so nothing was listed"}
    assert len(r["genes"]) == 38 and _foxp2(r)["calls"]["n"] == 5 and all(g["rare"] is None for g in r["genes"])
    why = "Rare variants: not scanned, because the scan failed (RuntimeError), so nothing was listed."
    t = text(build_intelligence_markers_html(r))
    assert t.count(why) == 1 and not elliptical(why) and "Calls: 5 variants in the gene." in t


def test_the_pipeline_stage_asks_for_the_scan_and_passes_the_commercial_flag_and_the_vcf_path_on(tmp_path, monkeypatch):
    from pipeline.stages import clinical
    seen = {}

    def fake(cv, tier1, **kw):
        seen.update(kw)
        return {"reads": {"available": False, "reason": "none"}, "genes": [], "n_findings": 0, "screen": "ran", "n_read_observed": 0}

    monkeypatch.setattr("risk.intelligence_markers.analyze_intelligence_markers", fake)
    monkeypatch.setattr("risk.intelligence_markers.chip_genotypes", lambda df: {})
    monkeypatch.setattr(clinical, "_research_score", lambda *a, **k: None)
    vcf = tmp_path / "x.vcf"
    vcf.write_text(_HEAD)
    for flag in (False, True):
        seen.clear()
        assert clinical._intelligence_markers(str(vcf), {}, [], "grch38", None, None, "female", None, commercial_safe=flag) is not None
        assert seen["scan_rare"] is True and seen["commercial_safe"] is flag and seen["vcf_path"] == str(vcf)
    chip = tmp_path / "chip.txt"
    chip.write_text("# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAA\n")
    seen.clear()
    assert clinical._intelligence_markers(str(chip), {}, [], "grch37", None, None, None, None) is not None
    assert seen["vcf_path"] is None and seen["scan_rare"] is True, "a chip file has no variant file to scan"


def test_a_file_on_the_older_build_is_read_in_its_own_coordinates_scanned_through_the_move_and_says_so_once(tmp_path, monkeypatch):
    """The analyzer reads the file in its own build (FOXP2 lies at 113.7 to 114.3 Mb there), the scan moves each allele to the newer build, and the rows keep the file's coordinates. The move itself is held in test_grch37_lift.py;
    here it is stubbed to the identity so that the wiring can be read without a 114 Mb genome."""
    from risk import grch37_lift
    tables = tmp_path / "tables"
    _write_tables(tables, [(114100000, "A", "G", "0.00005")])
    (tables / "genome").mkdir()
    (tables / "genome" / "GRCh38.fa").write_text(">7\nACGT\n")
    pysam_faidx = __import__("pysam").faidx
    pysam_faidx(str(tables / "genome" / "GRCh38.fa"))
    monkeypatch.setattr(NV, "REFERENCE_DIR", tables)
    monkeypatch.setattr(G, "load_models", lambda: {})
    seen = {}

    def identity(alleles, fasta_path, table=None):
        seen["fasta"] = str(fasta_path)
        return ({g: [{**a, "grch38": {"chrom": a["chrom"], "pos": a["pos"], "ref": a["ref"], "alt": a["alt"]}} for a in items] for g, items in alleles.items()},
                {"moved": sum(len(v) for v in alleles.values()), "no_segment": 0, "reference_differs": 0, "no_contig": 0})

    monkeypatch.setattr(grch37_lift, "lift_alleles", identity)
    rows = [("chr7", "114100000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"), ("chr7", "100000000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1")]
    cv = {"available": True, "findings": [], "assay_scope": "WGS", "watchlist": {"available": True, "items": []}}
    r = analyze_intelligence_markers(cv, None, vcf_path=_vcf(tmp_path, rows), build="grch37", scan_rare=True)
    assert r["rare_scan"]["available"] is True and r["rare_scan"]["lifted_from"] == "grch37" and r["rare_scan"]["build"] == "grch37"
    assert seen["fasta"] == str(tables / "genome" / "GRCh38.fa"), "the installed newer-build genome checks the move"
    (row,) = _foxp2(r)["rare"]["rare"]
    assert (row["pos"], row["grch38"]["pos"]) == (114100000, 114100000) and row["gnomad"]["state"] == "CONFIRMED_RARE"
    t = text(build_intelligence_markers_html(r))
    assert t.count("This file is on GRCh37 and the frequency table, the score tables and the gene models are on GRCh38, so each position was moved to GRCh38") == 1
    assert "chr7:114,100,000 A>G, heterozygous." in t and not elliptical(t)
