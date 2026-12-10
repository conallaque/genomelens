# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The "Biological intelligence markers" section: the project's 38 genes and one research-only score, honestly labeled.

SYNTHETIC RESULTS -- NOT A REAL PERSON.

The heading and the gene lists are the project's (2026-11-10, 2026-11-12). These tests hold the section to what it may say: the
caveat directly under the heading, every gene's role from UniProt, ClinVar findings taken from the existing screen
and pointed back to it (never counted again), no common variant shown unless one can be read from a genome, and no
gene score of any kind. The one research-only cognitive-test score sits in its own block, its value beside the "not
clinically supported" caveat, with no tier, no IQ points and no price.
"""
from __future__ import annotations

import copy
import gzip
import json
import pathlib
import re

import pytest

from report.pages.intelligence_markers import build_intelligence_markers_html
from risk.intelligence_markers import analyze_intelligence_markers, load_markers

ROOT = pathlib.Path(__file__).resolve().parents[2]
OWNER_LIST = ["FOXP2", "TBR1", "PAX6", "TSHZ3", "TSHZ1", "OVOL2", "ZNF580", "SP140", "GRIN2A", "CHRNA4", "SLC17A7",
              "RAB3B", "RAB10", "RAB11B", "KHDRBS3", "TARDBP", "MTHFD1", "MTHFD2", "SPATA16"]
#: The project's second list (2026-11-12, "Genes + published IQ score"); FOXP2 and TBR1 were already in.
OWNER_LIST_2 = ["CNTNAP2", "CNTN4", "CNTN5", "SHANK3", "NRXN1", "DLG4", "PTEN", "SYNGAP1", "ARID1B", "BDNF", "GABRA2",
                "CHRM2", "KDM5C", "CRTC1", "NTRK2", "HLA-DRB1", "ATP2B1", "CPEB2", "CUX1"]
ALL_GENES = OWNER_LIST + OWNER_LIST_2
BRAIN = {"FOXP2", "TBR1", "PAX6", "TSHZ3", "GRIN2A", "CHRNA4", "SLC17A7", "KHDRBS3", "RAB10",
         "CNTNAP2", "CNTN4", "CNTN5", "SHANK3", "NRXN1", "DLG4", "PTEN", "SYNGAP1", "ARID1B", "BDNF", "GABRA2", "CHRM2",
         "CRTC1", "NTRK2", "CUX1"}
CAVEAT_START = "This section does not measure or predict intelligence."

_CV = {"available": True, "clinvar_date": "2026-11-02", "negative_disclaimer": "No result here means ...",
       "findings": [
           {"gene": "GRIN2A", "condition": "Landau-Kleffner syndrome", "significance": "Pathogenic",
            "zygosity": "heterozygous", "stars": 2, "chrom": "16", "pos": 9763000, "ref": "C", "alt": "T"},
           {"gene": "TARDBP", "condition": "Amyotrophic lateral sclerosis type 10", "significance": "Pathogenic",
            "zygosity": "heterozygous", "stars": 1, "chrom": "1", "pos": 11022000, "ref": "G", "alt": "A"},
           {"gene": "BRCA2", "condition": "Hereditary breast and ovarian cancer", "significance": "Pathogenic",
            "zygosity": "heterozygous", "stars": 3, "chrom": "13", "pos": 32300000, "ref": "A", "alt": "G"}]}
_T1 = [{"rsid": "rs2236225", "gene": "MTHFD1", "variant_name": "R653Q", "category": "Methylation & Folate",
        "my_genotype": "AG", "risk_allele": "A", "risk_copies": 1, "unresolved": False},
       {"rsid": "rs1801133", "gene": "MTHFR", "variant_name": "C677T", "my_genotype": "AG", "risk_copies": 1}]


def test_the_gene_list_is_the_owners_brain_genes_first():
    genes = [g["gene"] for g in load_markers()["genes"]]
    assert sorted(genes) == sorted(ALL_GENES) and len(genes) == len(set(genes)) == 38
    groups = [g["group"] for g in load_markers()["genes"]]
    assert groups == sorted(groups)                           # "brain" rows, then "other" rows


def test_the_grouping_follows_the_uniprot_roles():
    genes = load_markers()["genes"]
    assert {g["gene"] for g in genes if g["group"] == "brain"} == BRAIN
    assert {g["group"] for g in genes} == {"brain", "other"}


def test_every_gene_cites_its_uniprot_accession():
    with gzip.open(ROOT / "data" / "uniprot_gene_map.tsv.gz", "rt") as fh:
        acc = {}
        for line in fh:
            a, g = line.rstrip("\n").split("\t")[:2]
            acc.setdefault(g, set()).add(a)
    for g in load_markers()["genes"]:
        assert g["uniprot"] in acc[g["gene"]], g["gene"]
        assert g["role"].strip() and g["protein"].strip()


def test_no_gene_text_claims_a_measure_of_intelligence():
    for g in load_markers()["genes"]:
        assert not re.search(r"\b(iq|intelligen\w*|score|smart)\b", g["role"], re.IGNORECASE), g["gene"]


def test_only_common_variants_a_genome_can_read_are_read():
    """2026-11-12: the rule first admitted results near SHANK3 (Lee 2018 rs8138473-T, Hill 2018 rs5770820-A). A
    readable result carries its plus-strand effect allele and its dbSNP position on both builds; every other says why."""
    readable = []
    for g in load_markers()["genes"]:
        gw = g["gwas"]
        assert gw["n_readable"] == sum(r["readable"] for r in gw["results"])
        assert gw["n_genome_wide"] == len(gw["results"])
        for r in gw["results"]:
            if r["readable"]:
                assert r["effect_allele_plus"] in "ACGT" and r["position"]["grch38"] and r["position"]["grch37"]
                readable.append((g["gene"], r["rsid"], r["effect_allele_plus"]))
            else:
                assert r["why"]
    assert sorted(readable) == [("SHANK3", "rs5770820", "A"), ("SHANK3", "rs8138473", "T")]
    assert not any(g["gwas"]["n_readable"] for g in load_markers()["genes"] if g["gene"] == "BDNF")


def _table_of_the_recorded_release(monkeypatch):
    """The builder module, pointed at the ClinVar table of the release the committed markers table records, or a skip saying that release is not on this machine.

    Not at whatever table is installed: the weekly refresh replaces that every Monday, and a check against it fails each week the table moves with nothing wrong in the file."""
    import tools.builders.build_intelligence_markers as b
    recorded = b.recorded_release(json.loads((ROOT / "data" / "intelligence_markers.json").read_text(encoding="utf-8")))
    found = b.table_for_release(recorded)
    if found is None:
        pytest.skip(f"ClinVar release {recorded!r}, the one the markers table was built from, is neither installed nor archived on this machine")
    monkeypatch.setattr(b, "CLINVAR", found[0])
    monkeypatch.setattr(b, "CLINVAR_META", found[1])
    return b


def test_the_clinvar_fields_match_the_local_table(monkeypatch):
    """The committed ClinVar fields are what the distilled table of the release they record gives (the installed table while it is that release, the archived copy after)."""
    b = _table_of_the_recorded_release(monkeypatch)
    live, _ = b.clinvar_summary(set(ALL_GENES))
    assert {g["gene"]: g["clinvar"] for g in load_markers()["genes"]} == live


def test_a_chip_file_is_not_checked_rather_than_clear():
    r = analyze_intelligence_markers(None, None)
    assert r["screen"] == "not_run" and r["n_findings"] == 0
    html = build_intelligence_markers_html(r)
    assert "Not checked on this file" in html and "classified disease-causing" not in html
    assert "Reads: not checked, because no alignment was given with --bam." in html


def test_clinvar_findings_come_from_the_screen_and_point_back_to_it():
    cv = copy.deepcopy(_CV)
    r = analyze_intelligence_markers(cv, _T1)
    assert cv == _CV, "the section must not modify the ClinVar result it reads"
    by = {g["gene"]: g for g in r["genes"]}
    assert [f["condition"] for f in by["GRIN2A"]["findings"]] == ["Landau-Kleffner syndrome"]
    assert r["n_findings"] == 2                                 # BRCA2 is not on the list
    html = build_intelligence_markers_html(r)
    assert html.count('href="#clinical-variants"') == 2
    assert "Amyotrophic lateral sclerosis type 10" in html     # the real condition, under "Other genes"
    assert "Hereditary breast" not in html


def test_database_rows_show_the_genotype_already_reported():
    r = analyze_intelligence_markers(_CV, _T1)
    by = {g["gene"]: g for g in r["genes"]}
    assert [d["rsid"] for d in by["MTHFD1"]["database_rows"]] == ["rs2236225"]
    assert "R653Q (rs2236225): genotype AG, 1 copy of A." in build_intelligence_markers_html(r)


def test_the_caveat_sits_directly_under_the_heading():
    html = build_intelligence_markers_html(analyze_intelligence_markers(_CV, _T1))
    assert re.search(r"<h2>Neurodevelopment and Cognitive Genetics \(exploratory research\)</h2>\s*<div class=\"disc\"><strong>"
                     + re.escape(CAVEAT_START) + "</strong>", html)


def test_both_groups_render_every_gene_and_no_score():
    html = build_intelligence_markers_html(analyze_intelligence_markers(_CV, _T1))
    assert "<h3>Brain development and nerve-signaling genes</h3>" in html
    assert "<h3>Other genes from your list</h3>" in html
    assert html.count("<tr><td><strong>") == len(ALL_GENES)
    text = re.sub(r"<[^>]+>", " ", html)
    assert not re.search(r"\bIQ\b|points?\b|percentile", text)        # no research score passed: none anywhere
    assert "Not priced" in text


def test_the_committed_table_is_what_the_builder_writes(tmp_path, monkeypatch):
    """Rebuilt offline (ClinVar from the table of the release the file records, GWAS fields and gene spans kept): byte-identical to the committed file."""
    b = _table_of_the_recorded_release(monkeypatch)
    committed = (ROOT / "data" / "intelligence_markers.json").read_text(encoding="utf-8")
    out = tmp_path / "markers.json"
    out.write_text(committed, encoding="utf-8")
    monkeypatch.setattr(b, "OUT", out)
    monkeypatch.setattr(b.time, "strftime", lambda *_: json.loads(committed)["sources"]["gwas_catalog_queried"])
    assert b.main(["--offline"]) == 0
    assert out.read_text(encoding="utf-8") == committed


def test_the_committed_table_records_the_release_it_was_built_from():
    import tools.builders.build_intelligence_markers as b
    recorded = b.recorded_release(json.loads((ROOT / "data" / "intelligence_markers.json").read_text(encoding="utf-8")))
    assert re.fullmatch(r"[A-Z][a-z]{2}, \d\d [A-Z][a-z]{2} \d{4} \d\d:\d\d:\d\d GMT", recorded), recorded
    assert b.recorded_release({}) == "" and b.recorded_release({"sources": {"clinvar": "no date here"}}) == ""


def test_the_release_finder_takes_the_installed_table_while_it_is_that_release_then_the_archive_then_none(tmp_path, monkeypatch):
    import tools.builders.build_intelligence_markers as b

    def put(directory, stem, source):
        directory.mkdir(parents=True, exist_ok=True)
        (directory / f"{stem}.tsv.gz").write_bytes(b"x")
        (directory / f"{stem}.meta.json").write_text(json.dumps({"source_last_modified": source}))
    cv = tmp_path / "clinvar"
    put(cv, "clinvar_plp_grch38", "Mon, 16 Nov 2026 21:45:32 GMT")
    put(cv / "archive", "clinvar_plp_grch38_20261109", "Mon, 09 Nov 2026 15:02:14 GMT")
    put(cv / "archive", "clinvar_plp_grch38_20261102", "Mon, 02 Nov 2026 15:00:00 GMT")
    monkeypatch.setattr(b, "CLINVAR", cv / "clinvar_plp_grch38.tsv.gz")
    monkeypatch.setattr(b, "CLINVAR_META", cv / "clinvar_plp_grch38.meta.json")
    assert b.table_for_release("Mon, 16 Nov 2026 21:45:32 GMT") == (cv / "clinvar_plp_grch38.tsv.gz", cv / "clinvar_plp_grch38.meta.json")
    assert b.table_for_release("Mon, 09 Nov 2026 15:02:14 GMT") == (cv / "archive" / "clinvar_plp_grch38_20261109.tsv.gz", cv / "archive" / "clinvar_plp_grch38_20261109.meta.json")
    assert b.table_for_release("Mon, 26 Oct 2026 15:00:00 GMT") is None and b.table_for_release("") is None
    (cv / "archive" / "clinvar_plp_grch38_20261109.tsv.gz").unlink()              # a sidecar without its table is not a release on disk
    assert b.table_for_release("Mon, 09 Nov 2026 15:02:14 GMT") is None


# ── the calls: variants inside each gene's span ──────────────────────────────────────────────────────────────────────

_VCF_HEAD = ("##fileformat=VCFv4.2\n##contig=<ID=chr7,length=159345973>\n"
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _vcf(tmp_path, rows) -> str:
    p = tmp_path / "calls.vcf"
    p.write_text(_VCF_HEAD + "".join("\t".join(r) + "\n" for r in rows))
    return str(p)


def test_the_calls_count_variants_inside_each_gene_span(tmp_path):
    """FOXP2 spans chr7:114,086,327-114,693,765 (NCBI Gene, GRCh38)."""
    rows = [
        ("chr7", "114100000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"),     # het, counted
        ("chr7", "114200000", ".", "C", "T", "50", "PASS", ".", "GT", "1|1"),     # hom, counted
        ("chr7", "114300000", ".", "G", "A", "50", "LowQual", ".", "GT", "0/1"),  # filtered, not counted
        ("chr7", "114400000", ".", "T", "<NON_REF>", ".", ".", "END=114400100", "GT", "0/0"),  # reference block
        ("chr7", "114500000", ".", "A", "C", "50", "PASS", ".", "GT", "./."),     # no call
        ("chr7", "100000000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"),     # outside every gene
    ]
    r = analyze_intelligence_markers({"available": True, "findings": []}, None, vcf_path=_vcf(tmp_path, rows),
                                     build="grch38")
    foxp2 = next(g for g in r["genes"] if g["gene"] == "FOXP2")
    assert foxp2["calls"] == {"n": 2, "het": 1, "hom": 1, "contig_seen": True}
    assert sum(g["calls"]["n"] for g in r["genes"]) == 2
    assert "<em>Calls:</em> 2 variants in the gene. None of them is classified disease-causing in ClinVar." in \
        build_intelligence_markers_html(r)


def test_a_grch37_file_is_counted_against_grch37_spans(tmp_path):
    """FOXP2 is chr7:113,726,382-114,333,820 on GRCh37 (NCBI Gene), but chr7:114,086,327-114,693,765 on GRCh38. A
    GRCh37 position must be placed on the GRCh37 span: 114,400,000 is inside the GRCh38 span only."""
    rows = [
        ("chr7", "113800000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1"),     # inside the GRCh37 span only
        ("chr7", "114200000", ".", "C", "T", "50", "PASS", ".", "GT", "1/1"),     # inside both spans
        ("chr7", "114400000", ".", "G", "A", "50", "PASS", ".", "GT", "0/1"),     # inside the GRCh38 span only
    ]
    r = analyze_intelligence_markers({"available": True, "findings": []}, None,
                                     vcf_path=_vcf(tmp_path, rows), build="grch37")
    foxp2 = next(g for g in r["genes"] if g["gene"] == "FOXP2")
    assert r["calls"]["available"] and foxp2["calls"] == {"n": 2, "het": 1, "hom": 1, "contig_seen": True}
    r38 = analyze_intelligence_markers({"available": True, "findings": []}, None,
                                       vcf_path=_vcf(tmp_path, rows), build="grch38")
    assert next(g for g in r38["genes"] if g["gene"] == "FOXP2")["calls"] == {"n": 2, "het": 1, "hom": 1,
                                                                            "contig_seen": True}


def test_a_file_of_unknown_build_is_not_counted(tmp_path):
    r = analyze_intelligence_markers({"available": True, "findings": []}, None,
                                     vcf_path=_vcf(tmp_path, []), build="")
    assert not r["calls"]["available"] and "unknown build" in r["calls"]["reason"]
    assert all(g["calls"] is None for g in r["genes"])


def test_uncertain_and_conflicting_matches_are_shown_as_not_findings():
    cv = {"available": True, "findings": [], "watchlist": {"available": True, "items": [
        {"gene": "TSHZ1", "kind": "U", "stars": 1, "pos": 1}, {"gene": "TSHZ1", "kind": "U", "stars": 1, "pos": 2},
        {"gene": "GRIN2A", "kind": "C", "stars": 1, "pos": 3}, {"gene": "BRCA1", "kind": "U", "stars": 2, "pos": 4}]}}
    r = analyze_intelligence_markers(cv, None)
    by = {g["gene"]: g for g in r["genes"]}
    assert by["TSHZ1"]["watch"] == {"uncertain": 2} and by["GRIN2A"]["watch"] == {"conflicting": 1}
    html = build_intelligence_markers_html(r)
    assert "ClinVar lists 2 of the variants here as of uncertain significance</a> (not findings)." in html
    assert "ClinVar lists 1 of the variants here with conflicting classifications</a> (not findings)." in html


# ── the reads: ClinVar disease positions read from the alignment ─────────────────────────────────────────────────────

_GRCH38 = {"chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr7": 159345973, "chr16": 90338345,
           "chrX": 156040895, "chrY": 57227415, "chrM": 16569}


_GRCH37 = {"chr1": 249250621, "chr2": 243199373, "chr3": 198022430, "chr7": 159138663, "chr16": 90354753,
           "chrX": 155270560, "chrY": 59373566, "chrM": 16571}


def _bam(tmp_path, piles, half: int = 50, lengths=None, build: str = "grch38"):
    """A sorted, indexed BAM: `n` reads of 2*half+1 bp carrying `base` at each (contig, 1-based pos, base, n)."""
    import pysam

    from core.reads import ReadSource
    lengths = lengths or _GRCH38
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": v} for k, v in lengths.items()]})
    raw, path = tmp_path / "raw.bam", tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        for k, (contig, pos, base, n) in enumerate(piles):
            for i in range(n):
                seg = pysam.AlignedSegment(header)
                seg.query_name = f"r{k}_{i}"
                seg.reference_id = header.get_tid(contig)
                seg.reference_start = pos - 1 - half
                seg.query_sequence = "C" * half + base + "C" * half
                seg.flag = 0
                seg.mapping_quality = 60
                seg.cigar = ((0, 2 * half + 1),)
                seg.query_qualities = pysam.qualitystring_to_array("I" * (2 * half + 1))
                out.write(seg)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    return ReadSource(str(path), expect_build=build)


#: Synthetic ClinVar positions inside GRIN2A (chr16:9,753,404-10,182,908). NOT real ClinVar records.
_SITES = {"GRIN2A": [
    {"chrom": "16", "pos": 9800000, "ref": "C", "alt": "T", "condition": "Synthetic condition A",
     "significance": "Pathogenic"},
    {"chrom": "16", "pos": 9900000, "ref": "C", "alt": "T", "condition": "Synthetic condition B",
     "significance": "Pathogenic"},
    {"chrom": "16", "pos": 10000000, "ref": "C", "alt": "T", "condition": "Synthetic condition C",
     "significance": "Likely pathogenic"}]}


def test_the_reads_are_checked_at_every_clinvar_position(tmp_path):
    """Reads carrying T at the first site, the reference C at the second, none at the third."""
    rs = _bam(tmp_path, [("chr16", 9800000, "T", 12), ("chr16", 9800000, "C", 12), ("chr16", 9900000, "C", 25)])
    r = analyze_intelligence_markers({"available": True, "findings": []}, None, read_source=rs,
                                     read_identity="match", sites=_SITES)
    assert r["reads"]["available"] and r["n_read_observed"] == 1
    grin = next(g for g in r["genes"] if g["gene"] == "GRIN2A")["reads"]
    assert grin["sites"] == 3
    assert grin["states"] == {"alternate_observed": 1, "screened_negative": 1, "not_assessable": 0, "not_covered": 1}
    assert [o["pos"] for o in grin["observed"]] == [9800000]
    assert grin["depth"]["sampled"] is True
    html = build_intelligence_markers_html(r)
    assert "<strong>The reads carry a disease allele:</strong> Synthetic condition A (Pathogenic), chr16:9,800,000" in html
    assert "3 ClinVar disease positions checked: 1 with the disease allele (below), 1 without it, 1 not covered by the reads." in html
    foxp2 = next(g for g in r["genes"] if g["gene"] == "FOXP2")["reads"]
    assert foxp2["sites"] == 0 and "ClinVar lists no disease position here to read." in html


def test_an_unconfirmed_alignment_carries_its_caveat(tmp_path):
    rs = _bam(tmp_path, [("chr16", 9900000, "C", 25)])
    r = analyze_intelligence_markers(None, None, read_source=rs, read_identity="inconclusive", sites=_SITES)
    assert "could not be confirmed as the same person" in build_intelligence_markers_html(r)


def test_without_the_clinvar_table_the_reads_say_why(tmp_path, monkeypatch):
    import risk.intelligence_markers as im
    monkeypatch.setattr(im, "CLINVAR_PLP", {"grch38": tmp_path / "absent38.tsv.gz",
                                            "grch37": tmp_path / "absent37.tsv.gz"})
    rs = _bam(tmp_path, [("chr16", 9900000, "C", 25)])
    r = analyze_intelligence_markers(None, None, read_source=rs)
    assert not r["reads"]["available"] and "GRCh38 ClinVar table is not installed" in r["reads"]["reason"]


#: Synthetic ClinVar positions inside GRIN2A's GRCh37 span (chr16:9,847,261-10,276,765). NOT real ClinVar records.
_SITES37 = {"GRIN2A": [
    {"chrom": "16", "pos": 9900000, "ref": "C", "alt": "T", "condition": "Synthetic GRCh37 condition",
     "significance": "Pathogenic"},
    {"chrom": "16", "pos": 10250000, "ref": "C", "alt": "T", "condition": "Synthetic GRCh37 negative",
     "significance": "Pathogenic"}]}


def test_a_grch37_alignment_is_read_at_grch37_positions(tmp_path):
    rs = _bam(tmp_path, [("chr16", 9900000, "T", 12), ("chr16", 9900000, "C", 12), ("chr16", 10250000, "C", 25)],
              lengths=_GRCH37, build="grch37")
    assert rs.build == "grch37"
    r = analyze_intelligence_markers(None, None, read_source=rs, read_identity="match", sites=_SITES37)
    assert r["reads"]["available"] and r["reads"]["build"] == "grch37"
    grin = next(g for g in r["genes"] if g["gene"] == "GRIN2A")["reads"]
    assert grin["states"] == {"alternate_observed": 1, "screened_negative": 1, "not_assessable": 0, "not_covered": 0}
    assert grin["depth"]["sampled"] is True
    html = build_intelligence_markers_html(r)
    assert "(GRCh37 positions)" in html and "Synthetic GRCh37 condition (Pathogenic), chr16:9,900,000" in html


def test_the_grch37_clinvar_table_gives_grch37_positions():
    """When the GRCh37 table is installed, its GRIN2A positions fall inside GRIN2A's GRCh37 span, not its GRCh38 one."""
    if not (ROOT / "reference" / "clinvar" / "clinvar_plp_grch37.tsv.gz").exists():
        pytest.skip("GRCh37 ClinVar table not installed")
    from risk.intelligence_markers import clinvar_sites
    s37 = clinvar_sites({"GRIN2A"}, "grch37")["GRIN2A"]
    span = next(g for g in load_markers()["genes"] if g["gene"] == "GRIN2A")["span_grch37"]
    assert s37 and all(span["start"] <= x["pos"] <= span["end"] for x in s37)


def _bam_ins(tmp_path, piles, half: int = 50):
    """Like `_bam`, but each pile is (contig, 1-based anchor pos, inserted bases or "", n): an insertion after the anchor."""
    import pysam

    from core.reads import ReadSource
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": v} for k, v in _GRCH38.items()]})
    raw, path = tmp_path / "raw_ins.bam", tmp_path / "reads_ins.bam"
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        for k, (contig, pos, ins, n) in enumerate(piles):
            for i in range(n):
                seg = pysam.AlignedSegment(header)
                seg.query_name = f"i{k}_{i}"
                seg.reference_id = header.get_tid(contig)
                seg.reference_start = pos - 1 - half
                seg.query_sequence = "C" * (half + 1) + ins + "C" * half
                seg.flag = 0
                seg.mapping_quality = 60
                seg.cigar = ((0, half + 1), (1, len(ins)), (0, half)) if ins else ((0, 2 * half + 1),)
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(seg.query_sequence))
                out.write(seg)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    return ReadSource(str(path), expect_build="grch38")


_INS13 = "GGGCGCGGGCGCG"
_INDEL_SITES = {"GRIN2A": [
    {"chrom": "16", "pos": 9850000, "ref": "C", "alt": "C" + _INS13, "condition": "Matched insertion",
     "significance": "Pathogenic"},
    {"chrom": "16", "pos": 9860000, "ref": "C", "alt": "C" + _INS13, "condition": "Different nearby insertion",
     "significance": "Pathogenic"},
    {"chrom": "16", "pos": 9870000, "ref": "C", "alt": "C" + _INS13, "condition": "Shifted along a repeat",
     "significance": "Pathogenic"},
    {"chrom": "16", "pos": 9880000, "ref": "ACG", "alt": "CA", "condition": "Complex, clean reads",
     "significance": "Pathogenic"}]}


def test_an_insertion_is_matched_by_its_own_length_and_bases(tmp_path):
    """GIAB HG002 carries a 6-base insertion beside a ClinVar 13-base insertion in TBR1; counting any insertion near the
    site read that as the disease allele. Only the record's own event may count."""
    rs = _bam_ins(tmp_path, [
        ("chr16", 9850000, _INS13, 15), ("chr16", 9850000, "", 15),          # the 13-base insertion itself
        ("chr16", 9860000, "CGGGCG", 15), ("chr16", 9860000, "", 15),        # a different, 6-base insertion
        ("chr16", 9870000, _INS13[1:] + _INS13[0], 15), ("chr16", 9870000, "", 15),   # the same event, rotated
        ("chr16", 9880000, "", 30)])                                         # no insertion or deletion at all
    grin = next(g for g in analyze_intelligence_markers(None, None, read_source=rs, sites=_INDEL_SITES)["genes"]
                if g["gene"] == "GRIN2A")["reads"]
    assert [o["condition"] for o in grin["observed"]] == ["Matched insertion", "Shifted along a repeat"]
    assert grin["states"] == {"alternate_observed": 2, "screened_negative": 2, "not_assessable": 0, "not_covered": 0}


# ── 2026-11-12: the X-linked gene, the HLA gene, and the research-only score ─────────────────────────────────────────

def test_a_file_without_chrx_records_says_so_for_kdm5c(tmp_path):
    """The GIAB benchmark VCF covers chr1-22 only: "0 variants" and "None is classified" would be false for KDM5C."""
    rows = [("chr7", "114100000", ".", "A", "G", "50", "PASS", ".", "GT", "0/1")]
    r = analyze_intelligence_markers({"available": True, "findings": []}, None, vcf_path=_vcf(tmp_path, rows),
                                     build="grch38")
    by = {g["gene"]: g for g in r["genes"]}
    assert by["KDM5C"]["calls"]["contig_seen"] is False and by["FOXP2"]["calls"]["contig_seen"] is True
    html = build_intelligence_markers_html(r)
    assert "this file has no chrX records, so the calls say nothing about this gene." in html


@pytest.mark.parametrize("sex,needle", [
    ("male", "a male has one copy, so a disease allele here would be his only copy"),
    ("female", "a female has two copies"),
    (None, "this file's sex was not determined"),
])
def test_kdm5c_is_worded_for_the_runs_sex(sex, needle):
    r = analyze_intelligence_markers(None, None, sex=sex)
    assert next(g for g in r["genes"] if g["gene"] == "KDM5C")["x_linked"]
    assert sum(g["x_linked"] for g in r["genes"]) == 1
    assert "X-linked: " + needle in build_intelligence_markers_html(r)


def test_hla_drb1_says_its_type_cannot_be_read_and_points_to_the_tag():
    from risk.intelligence_markers import GENE_NOTES
    assert "class II is not typed from the reads" in GENE_NOTES["HLA-DRB1"]
    html = build_intelligence_markers_html(analyze_intelligence_markers(None, None))
    assert "HLA types such as DRB1*15 cannot be read from short reads by this program" in html
    assert 'rs3135388). HLA genes are highly variable' in html and '<a href="#hla-immune">See the HLA section.</a>' in html


def test_the_bdnf_database_row_shows_its_genotype_and_none_of_its_text():
    t1 = [{"rsid": "rs6265", "gene": "BDNF", "variant_name": "Val66Met", "category": "Alzheimer's/Neurological",
           "my_genotype": "CT", "risk_allele": "T", "risk_copies": 1, "summary": "reduces secretion by ~30%"}]
    html = build_intelligence_markers_html(analyze_intelligence_markers(None, t1))
    assert "Val66Met (rs6265): genotype CT, 1 copy of T." in html and "30%" not in html


def _research(status="computed", **kw):
    from risk.pgs_catalog import RESEARCH_PANELS
    res = ({"status": "computed", "percentile": 63.2, "z_score": 0.337, "confidence": "high",
            "coverage": {"total": 26145, "chip": 25000, "imputed": 0, "missing": 1145, "pct_callable": 95.6}}
           if status == "computed" else
           {"status": "insufficient_data", "confidence": "none", "reason": "Carried dose is 1.80x what ...",
            "coverage": {"total": 26145, "missing": 20000, "pct_callable": 23.5}})
    return {**RESEARCH_PANELS["cognitive_ability"], "key": "cognitive_ability", "result": res,
            "scoring_path": "coordinate", "variants_with_frequency": 26000, "variants_in_file": 26145, **kw}


def test_the_research_score_shows_its_value_beside_the_caveat():
    html = build_intelligence_markers_html(analyze_intelligence_markers(None, None, research_score=_research()))
    block = html[html.index("<h3>Research only:"):]
    assert "<h3>Research only: a published cognitive-test polygenic score</h3>" in block
    assert re.search(r'<div class="disc"><strong>Not clinically supported\.</strong>[^<]*</div>\s*'
                     r'<div class="prs-details"><div><span class="prs-lab">Calculated:</span> <strong>63rd percentile',
                     block)
    assert "Missing variants:</span> 1,145 of 26,145 (4.4%)" in block
    assert "It is not a measured reference cohort." in block
    assert "PGS001919" in block and "PMID 34995502" in block and "training data are all European" in block
    assert "0.16 (0.14 to 0.19)" in block and "Nigeria (West Africa)" in block
    assert "about 2.7% of the variation" in block and "(derived here)" in block
    text = re.sub(r"<[^>]+>", " ", html)
    assert not re.search(r"\bIQ\b|\$|\b(Elevated|High|Average|Low)\b", text)
    assert "percentile" not in re.sub(r"<[^>]+>", " ", html[:html.index("<h3>Research only:")])


def test_a_withheld_research_score_shows_why_not_a_number():
    html = build_intelligence_markers_html(analyze_intelligence_markers(
        None, None, research_score=_research("insufficient_data")))
    block = html[html.index("<h3>Research only:"):]
    assert "Calculated:</span> not computed (insufficient data): Carried dose is 1.80x" in block
    assert "percentile</strong>" not in block


def test_the_research_panel_stays_out_of_every_condition_path():
    import risk.pgs_catalog as P
    import setup as S
    assert "cognitive_ability" in P.RESEARCH_PANELS
    assert all(v["pgs_id"] != "PGS001919" for v in P.CONDITIONS.values())
    assert all(v["pgs_id"] != "PGS001919" for v in S.PGS_CONDITIONS.values())
    assert S.RESEARCH_PGS["cognitive_ability"]["pgs_id"] == "PGS001919"
    from core.pgs_policy import registry
    assert registry()["PGS001919"]["commercial_use"] == "unreviewed"


def _research_scoring_file(tmp_path, build="GRCh38"):
    f = tmp_path / f"PGS001919_hmPOS_{build}.txt.gz"
    rows = ["#pgs_id=PGS001919_SYNTHETIC",
            "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\tallelefrequency_effect",
            "rs1\t1\t100\tA\tG\t0.5\t1\t1000\t0.5", "rs2\t1\t200\tC\tT\t-0.3\t1\t2000\t0.4",
            "rs3\t2\t300\tG\tA\t0.2\t2\t3000\t0.3"]
    with gzip.open(f, "wt") as fh:
        fh.write("\n".join(rows) + "\n")
    return f


def test_the_research_score_uses_the_shared_scorer_without_a_tier(tmp_path, monkeypatch):
    """SYNTHETIC scoring file and callset. Scored by coordinate with the program's own scorer; the tier is dropped."""
    import risk.pgs_catalog as P
    monkeypatch.setattr(P, "REFERENCE_FASTA", tmp_path / "absent.fa")
    _research_scoring_file(tmp_path)
    vcf = tmp_path / "calls.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                   "1\t1000\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n1\t2000\t.\tT\tC\t50\tPASS\t.\tGT\t0/0\n"
                   "2\t3000\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n")
    r = P.score_research_panel("cognitive_ability", vcf_path=str(vcf), build="grch38", pgs_dir=tmp_path)
    res = r["result"]
    assert r["scoring_path"] == "coordinate" and res["status"] == "computed"
    assert "tier" not in res and "tier_class" not in res
    assert res["raw_score"] == round(0.5 * 1 + (-0.3) * 0 + 0.2 * 2, 4)
    assert r["variants_with_frequency"] == 3 and res["coverage"]["missing"] == 0


def test_a_missing_research_scoring_file_is_named(tmp_path):
    import risk.pgs_catalog as P
    r = P.score_research_panel("cognitive_ability", vcf_path="x.vcf", build="grch37", pgs_dir=tmp_path)
    assert r["result"]["status"] == "not_downloaded" and "PGS001919_hmPOS_GRCh37.txt.gz" in r["result"]["reason"]


def test_the_ensembl_frequency_is_the_effect_alleles():
    from tools.builders.build_pgs_af_sidecar import ensembl_effect_frequency
    rec = {"populations": [
        {"population": "gnomADg:nfe", "allele": "C", "frequency": 0.4958, "allele_count": 33692},
        {"population": "gnomADg:nfe", "allele": "T", "frequency": 0.5042, "allele_count": 34266},
        {"population": "1000GENOMES:phase_3:EUR", "allele": "T", "frequency": 0.491}]}
    assert ensembl_effect_frequency(rec, "T") == (0.5042, "gnomADg:nfe", 34266)
    only_kg = {"populations": [{"population": "1000GENOMES:phase_3:EUR", "allele": "A", "frequency": 0.2}]}
    assert ensembl_effect_frequency(only_kg, "A")[:2] == (0.2, "1000GENOMES:phase_3:EUR")
    assert ensembl_effect_frequency(None, "A") == (None, "", None)
    # rs3810989 (PGS001919 effect allele T): Ensembl's gnomADg row lists only C at frequency 1. That is not "T at 0".
    ref_only = {"populations": [{"population": "gnomADg:nfe", "allele": "C", "frequency": 1},
                                {"population": "1000GENOMES:phase_3:EUR", "allele": "T", "frequency": 0.31},
                                {"population": "1000GENOMES:phase_3:EUR", "allele": "C", "frequency": 0.69}]}
    assert ensembl_effect_frequency(ref_only, "T")[:2] == (0.31, "1000GENOMES:phase_3:EUR")
    assert ensembl_effect_frequency({"populations": ref_only["populations"][:1]}, "T") == (None, "", None)


def test_a_readable_common_variant_is_read_from_the_calls(tmp_path):
    """rs8138473 is chr22:50,696,460 C>T on GRCh38 (dbSNP); a CT call there is one copy of the effect allele T."""
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    p = tmp_path / "c.vcf"
    p.write_text(head + "chr22\t50696460\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n")
    r = analyze_intelligence_markers({"available": True, "findings": []}, None, vcf_path=str(p), build="grch38")
    sh = {c["rsid"]: c for c in next(g for g in r["genes"] if g["gene"] == "SHANK3")["common_genotypes"]}
    assert sh["rs8138473"]["genotype"] == "CT" and sh["rs8138473"]["effect_copies"] == 1
    assert sh["rs5770820"]["genotype"] is None and "no record at this position" in sh["rs5770820"]["why"]
    html = build_intelligence_markers_html(r)
    assert "This file: CT, 1 copy of T (from the calls)." in html and "PMID 30038396" in html
    assert "published effect 0.0194 lower per T allele (95% CI 0.014 to 0.025), in the study's own units" in html
    p.write_text(head + "chr7\t114100000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    r = analyze_intelligence_markers({"available": True, "findings": []}, None, vcf_path=str(p), build="grch38")
    sh = {c["rsid"]: c for c in next(g for g in r["genes"] if g["gene"] == "SHANK3")["common_genotypes"]}
    assert sh["rs8138473"]["why"] == "this file has no chr22 records"


def test_a_chip_genotype_is_read_by_rsid():
    r = analyze_intelligence_markers(None, None, rsid_genotypes={"rs5770820": "AA"})
    sh = {c["rsid"]: c for c in next(g for g in r["genes"] if g["gene"] == "SHANK3")["common_genotypes"]}
    assert sh["rs5770820"]["genotype"] == "AA" and sh["rs5770820"]["effect_copies"] == 2
    assert "This file: AA, 2 copies of A (from the chip)." in build_intelligence_markers_html(r)


def test_a_gene_the_alignment_does_not_reach_says_so(tmp_path):
    """A region-restricted alignment (the public HG002 slice) has no reads in most genes: say so, not "0 read"."""
    rs = _bam(tmp_path, [("chr16", 9900000, "C", 25)])
    html = build_intelligence_markers_html(analyze_intelligence_markers(None, None, read_source=rs, sites=_SITES))
    foxp2 = html[html.index("UniProt O15409"):html.index("UniProt Q16650")]
    assert "the alignment has no reads in this gene" in html and "0 without the disease allele" not in html
    assert "ClinVar lists no disease position here to read." in foxp2 or "no reads in this gene" in foxp2


def test_a_variant_only_callset_marks_the_research_percentile_likely_biased():
    """HG002's benchmark VCF records variant sites only: 16 of 17,159 matched positions were homozygous reference."""
    rs = _research()
    rs["result"].update({"n_variants_used": 17159, "n_hom_reference": 16})
    block = build_intelligence_markers_html(analyze_intelligence_markers(None, None, research_score=rs))
    assert "Homozygous-reference sites scored:</span> 16 of 17,159 variants used" in block
    assert "<strong>Likely biased:</strong>" in block and "63rd percentile" in block      # the value stays shown
    rs["result"].update({"n_hom_reference": 7000})
    block = build_intelligence_markers_html(analyze_intelligence_markers(None, None, research_score=rs))
    assert "Likely biased" not in block
