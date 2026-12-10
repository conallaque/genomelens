# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The rare-variant sentences of the Neurodevelopment section, rendered from crafted results and read as sentences (D28).

SYNTHETIC RESULTS -- NOT A REAL PERSON. The project's rules for the section hold here as tests: whole sentences (the Opus check's bank of elliptical patterns is run over every branch), research tier and labeled, nothing added up (no number is ever
printed about how many rare variants a gene has, no gene total, no score from them), and a chip file or an array VCF is told that the scan needs a whole-genome or exome file.
"""
from __future__ import annotations

import re

import pytest
from test_intelligence_markers_wording import elliptical, text

from report.pages import intelligence_markers as page


def _row(**kw):
    base = {"gene": "TOYP", "chrom": "7", "pos": 114310900, "ref": "A", "alt": "G", "zygosity": "heterozygous",
            "gnomad": {"state": "CONFIRMED_RARE", "af": 2.3e-05, "label": "rare in gnomAD"},
            "consequence": {"term": "missense_variant", "type": "missense", "hgvs_c": "c.68A>G", "hgvs_p": "p.Glu23Gly", "location": "exon 3 of 17", "splice_region": False},
            "alphamissense": {"score": 0.91, "words": "predicted to damage the protein", "protein_change": "E23G", "transcript": "ENST0.1"}, "revel": 0.78, "spliceai": 0.12, "clinvar": "not listed"}
    base.update(kw)
    return base


ROWS = {
    "missense, every score": _row(),
    "missense, one score": _row(revel=None, spliceai=None, pos=114310950),
    "not seen in gnomAD": _row(gnomad={"state": "ABSENT_FROM_GNOMAD", "af": None, "label": "not observed in gnomAD"}, pos=114311000),
    "nonsense": _row(consequence={"term": "stop_gained", "type": "nonsense", "hgvs_c": "c.100C>T", "hgvs_p": "p.Gln34Ter", "location": "exon 4 of 17", "splice_region": False}, alphamissense=None, revel=None, spliceai=None, pos=114311100),
    "frameshift": _row(ref="AGT", alt="A", consequence={"term": "frameshift_variant", "type": "frameshift", "hgvs_c": "c.200_201del", "hgvs_p": "p.Ser67ArgfsTer12", "location": "exon 5 of 17", "splice_region": False},
                       alphamissense=None, revel=None, spliceai=None, zygosity="homozygous", pos=114311200),
    "intronic deletion gnomAD's table has no record of": _row(ref="AGT", alt="A", gnomad={"state": "ABSENT_FROM_GNOMAD", "af": None, "label": "not observed in gnomAD", "weak_absence": True},
                                                              consequence={"term": "intron_variant", "type": "intronic", "hgvs_c": "c.500+60_500+61del", "hgvs_p": "", "location": "intron 8 of 16", "splice_region": False},
                                                              alphamissense=None, revel=None, spliceai=None, pos=114311250),
    "frameshift gnomAD's table has no record of": _row(ref="AGT", alt="A", gnomad={"state": "ABSENT_FROM_GNOMAD", "af": None, "label": "not observed in gnomAD", "weak_absence": True},
                                                       consequence={"term": "frameshift_variant", "type": "frameshift", "hgvs_c": "c.250_251del", "hgvs_p": "p.Val84GlyfsTer5", "location": "exon 6 of 17", "splice_region": False},
                                                       alphamissense=None, revel=None, spliceai=None, pos=114311270),
    "splice donor": _row(consequence={"term": "splice_donor_variant", "type": "splice", "hgvs_c": "c.300+1G>A", "hgvs_p": "", "location": "intron 6 of 16", "splice_region": True}, spliceai=0.81, alphamissense=None, revel=None, pos=114311300),
    "synonymous in the splice region": _row(consequence={"term": "synonymous_variant", "type": "synonymous", "hgvs_c": "c.400C>T", "hgvs_p": "p.Leu134=", "location": "exon 7 of 17", "splice_region": True}, alphamissense=None, revel=None, spliceai=None, pos=114311400),
    "intronic": _row(consequence={"term": "intron_variant", "type": "intronic", "hgvs_c": "c.500+45A>G", "hgvs_p": "", "location": "intron 8 of 16", "splice_region": False}, alphamissense=None, revel=None, spliceai=None, pos=114311500),
    "untranslated": _row(consequence={"term": "3_prime_UTR_variant", "type": "3' UTR", "hgvs_c": "c.*45A>G", "hgvs_p": "", "location": "exon 17 of 17", "splice_region": False}, alphamissense=None, revel=None, spliceai=None, pos=114311600),
    "outside the transcript": _row(consequence={"term": "upstream_gene_variant", "type": "outside transcript", "hgvs_c": "", "hgvs_p": "", "location": "outside the transcript", "splice_region": False}, alphamissense=None, revel=None, spliceai=None, pos=114311700),
    "no consequence": _row(consequence=None, alphamissense=None, revel=None, spliceai=None, pos=114311800),
    "ClinVar pathogenic": _row(clinvar="likely pathogenic", pos=114311900),
    "ClinVar uncertain": _row(clinvar="uncertain", pos=114312000),
    "ClinVar conflicting": _row(clinvar="conflicting", pos=114312100),
    "low scores": _row(alphamissense={"score": 0.04, "words": "predicted to be tolerated", "protein_change": "E23G", "transcript": "ENST0.1"}, revel=0.05, spliceai=0.01, pos=114312200),
    "long alleles": _row(ref="A" * 40, alt="A", consequence=None, alphamissense=None, revel=None, spliceai=None, pos=114312300),
}


def _gene(rows, scanned=True, reason=""):
    return {"gene": "TOYP", "group": "brain", "uniprot": "P00001", "protein": "Toy protein", "role": "A toy gene.", "clinvar": {"count": 0}, "gwas": {"n_genome_wide": 0, "results": []}, "span_grch38": {"chrom": "7"},
            "findings": [], "watch": {}, "database_rows": [], "calls": {"n": 5, "het": 5, "hom": 0, "contig_seen": True}, "rare": {"scanned": scanned, "reason": reason, "rare": rows, "model": True}}


SCAN = {"available": True, "build": "grch38", "assay_scope": "WGS", "tables": [{"name": "gnomAD"}, {"name": "AlphaMissense"}], "not_installed": ["REVEL", "SpliceAI"], "refused": [], "clinvar_coverage": "full"}


@pytest.mark.parametrize("label", sorted(ROWS))
def test_every_kind_of_rare_variant_reads_as_whole_sentences(label):
    r = ROWS[label]
    t = text(page._rare_sentence(r))
    assert t.startswith(f"chr{r['chrom']}:{r['pos']:,} ") and not elliptical(t), (label, t)
    assert t.count(". ") + t.endswith(".") >= 3, f"a position and at least a consequence, a frequency and a ClinVar sentence: {t}"


def test_a_missense_variant_says_the_protein_change_the_frequency_and_each_score_in_words():
    t = text(page._rare_sentence(ROWS["missense, every score"]))
    assert "Missense variant, p.Glu23Gly (c.68A>G), in exon 3 of 17." in t and "Seen in 0.0023% of gnomAD alleles." in t
    assert "AlphaMissense 0.91, predicted to damage the protein." in t and "REVEL 0.78, predicted to damage the protein." in t and "SpliceAI 0.12, not predicted to change splicing." in t
    assert "ClinVar does not list it as disease-causing, uncertain or conflicting." in t


def test_a_variant_gnomad_has_not_seen_says_so_and_no_frequency_is_made_up():
    t = text(page._rare_sentence(ROWS["not seen in gnomAD"]))
    assert "Not seen in gnomAD." in t and "of gnomAD alleles" not in t and "weak evidence" not in t


def test_an_insertion_or_deletion_the_table_has_no_record_of_is_not_called_unseen_because_that_is_weak_evidence_of_rarity():
    """Measured on 21 public genomes: 53% of the listed insertions and deletions had no record in the table, and 34% of the distinct ones were carried by 3 or more of 19 unrelated people."""
    for k in ("intronic deletion gnomAD's table has no record of", "frameshift gnomAD's table has no record of"):
        t = text(page._rare_sentence(ROWS[k]))
        assert "Not found in gnomAD's table, which is thin for insertions and deletions, so this is weak evidence that it is rare." in t and "Not seen in gnomAD" not in t, k
        assert not elliptical(t)


def test_the_score_sentences_follow_their_cutoffs_and_a_missing_score_is_not_mentioned():
    low = text(page._rare_sentence(ROWS["low scores"]))
    assert "predicted to be tolerated" in low and "REVEL 0.05, not predicted to damage the protein." in low and "SpliceAI 0.01, not predicted to change splicing." in low
    one = text(page._rare_sentence(ROWS["missense, one score"]))
    assert "REVEL" not in one and "SpliceAI" not in one and "AlphaMissense 0.91" in one
    none = text(page._rare_sentence(ROWS["intronic"]))
    assert "AlphaMissense" not in none and "REVEL" not in none and "SpliceAI" not in none


@pytest.mark.parametrize("status,expect", [("uncertain", "ClinVar lists it as of uncertain significance."), ("conflicting", "ClinVar lists it with conflicting classifications."),
                                           ("likely pathogenic", "ClinVar lists it as likely pathogenic."), ("not listed", "ClinVar does not list it as disease-causing, uncertain or conflicting."),
                                           ("not listed as disease-causing", "ClinVar does not list it as disease-causing."), ("not checked", "")])
def test_clinvars_status_is_a_whole_sentence_and_a_disease_status_links_to_the_clinical_section(status, expect):
    html = page._clinvar_sentence(status)
    assert text(html) == expect
    assert ('href="#clinical-variants"' in html) == (status == "likely pathogenic")


def test_the_consequence_sentence_names_what_the_variant_does_in_each_case():
    expect = {"nonsense": "Nonsense variant, p.Gln34Ter (c.100C>T), in exon 4 of 17.", "frameshift": "Frameshift variant, p.Ser67ArgfsTer12 (c.200_201del), in exon 5 of 17.",
              "splice donor": "Splice variant, c.300+1G>A, in intron 6 of 16.", "synonymous in the splice region": "Synonymous variant, p.Leu134= (c.400C>T), in exon 7 of 17, within the splice region.",
              "intronic": "Intronic variant, c.500+45A>G, in intron 8 of 16.", "untranslated": "3' UTR variant, c.*45A>G, in exon 17 of 17.",
              "outside the transcript": "Outside the gene's main transcript.", "no consequence": "Its effect on the protein was not worked out."}
    for label, want in expect.items():
        got = text(page._consequence_sentence(ROWS[label]["consequence"]))
        assert got == want, (label, got)
    five = {**ROWS["untranslated"]["consequence"], "term": "5_prime_UTR_variant", "type": "5' UTR", "hgvs_c": "c.-45A>G", "location": "exon 1 of 17"}
    assert text(page._consequence_sentence(five)) == "5' UTR variant, c.-45A>G, in exon 1 of 17.", "an acronym keeps its capitals"


def test_a_long_allele_is_shortened_and_the_position_stays():
    t = text(page._rare_sentence(ROWS["long alleles"]))
    assert "A" * 24 + "…" in t and "A" * 40 not in t and "chr7:114,312,300" in t


def test_the_gene_block_lists_what_changes_the_protein_first_and_the_rest_under_its_own_heading_and_prints_no_count():
    html = page._rare_block(_gene(list(ROWS.values())), SCAN)
    t = text(html)
    assert t.startswith("Rare variants (research only; none is a finding):")
    assert t.index("Other rare variants:") > t.index("Missense variant")
    assert t.index("Intronic variant") > t.index("Other rare variants:")
    weak_head = "Insertions and deletions that gnomAD's table has no record of (weak evidence that they are rare):"
    assert t.count(weak_head) == 1 and t.index(weak_head) > t.index("Intronic variant, c.500+45A>G")
    assert t.index("c.500+60_500+61del") > t.index(weak_head), "an intronic deletion the table has no record of is listed with the weak ones"
    assert t.index("c.250_251del") < t.index("Other rare variants:"), "a frameshift stays with what changes the protein, with its own hedge"
    assert not elliptical(t)
    assert not re.search(r"\b\d[\d,]*\s+(?:rare|unseen|variants?)\b", re.sub(r"chr\w+:[\d,]+", "", t)), "no number is printed about how many variants there are"
    for word in ("total", "burden", "in all", "altogether", "sum "):
        assert word not in t.lower(), word


def test_no_heading_says_a_variant_leaves_the_protein_alone_because_a_variant_outside_the_transcript_or_unworked_out_is_not_shown_to():
    """The second list holds the intronic and synonymous variants, but also one outside the gene's main transcript (it could lie in another transcript's exon) and one whose effect was not worked out."""
    others = [ROWS[k] for k in ("intronic", "outside the transcript", "no consequence")]
    t = text(page._rare_block(_gene(others), SCAN))
    # F2 (b), Lane D's fold boundary of 2026-11-27: the second list folds on a screen under its own name, "Other rare variants", even when the gene
    # has no first list (a fold needs a name); before F2 that heading was left out when nothing preceded it
    assert t.startswith("Rare variants (research only; none is a finding):") and t.count("Other rare variants:") == 1
    assert "do not change the protein" not in t and "does not change the protein" not in t
    assert "Outside the gene's main transcript." in t and "Its effect on the protein was not worked out." in t and "Intronic variant" in t
    both = text(page._rare_block(_gene([ROWS["nonsense"], *others]), SCAN))
    assert "do not change the protein" not in both and both.count("Other rare variants:") == 1


@pytest.mark.parametrize("rare,expect", [
    ({"scanned": True, "rare": []}, "Rare variants: this file carries no variant in the gene that gnomAD calls rare or has not seen."),
    ({"scanned": False, "reason": "its variants are read in the HLA section, because short reads map poorly in this region", "rare": []},
     "Rare variants: not scanned in this gene, because its variants are read in the HLA section, because short reads map poorly in this region.")])
def test_a_gene_with_no_rare_variant_or_one_the_scan_does_not_annotate_says_so(rare, expect):
    g = _gene([])
    g["rare"] = rare
    assert text(page._rare_block(g, SCAN)) == expect


def test_without_a_scan_the_gene_block_is_empty_and_the_section_says_why_once():
    g = _gene(list(ROWS.values()))
    unavailable = {"available": False, "reason": "the rare-variant scan needs a whole-genome or exome variant file, and this file is a chip export or another kind of genotype file"}
    assert page._rare_block(g, unavailable) == "" and page._rare_block(g, None) == ""
    t = text(page._rare_status(unavailable))
    assert t == ("Rare variants: not scanned, because the rare-variant scan needs a whole-genome or exome variant file, and this file is a chip export or another kind of genotype file.")
    assert not elliptical(t) and page._rare_status(None) == ""


def test_the_section_line_names_the_tables_used_the_ones_missing_and_the_research_caveat():
    t = text(page._rare_status(SCAN))
    assert "gnomAD, AlphaMissense" in t and "REVEL and SpliceAI are not installed here, so no score from them is shown." in t
    assert page.NOT_A_FINDING in t and not elliptical(t)
    assert "An insertion or deletion is looked up in gnomAD by its exact written form, and the table is thin for insertions and deletions in repeats and runs of one base" in t
    exome =text(page._rare_status({**SCAN, "assay_scope": "WES"}))
    assert "An exome file holds the protein-coding parts of a gene and little of its introns" in exome
    refused = text(page._rare_status({**SCAN, "not_installed": [], "refused_tables": [{"name": "REVEL", "why": "it is not licensed for commercial use"},
                                                                                       {"name": "SpliceAI", "why": "its table on disk is for GRCh37 and this file is GRCh38"}]}))
    assert "REVEL was not used in this run, because it is not licensed for commercial use." in refused
    assert "SpliceAI was not used in this run, because its table on disk is for GRCh37 and this file is GRCh38." in refused and not elliptical(refused)


def test_a_variant_is_never_said_to_be_absent_from_clinvar_when_the_screen_could_not_have_found_it():
    """Nothing is said to be absent from ClinVar unless the ClinVar screen could have found it: without the table of uncertain and conflicting records only 'disease-causing' is denied, and without the screen nothing is."""
    full, no_watch, none = (text(page._rare_status({**SCAN, "clinvar_coverage": c})) for c in ("full", "no_watch", "none"))
    assert "ClinVar was not checked" not in full and "table of uncertain and conflicting ClinVar records" not in full
    assert ("The table of uncertain and conflicting ClinVar records is not installed here, so a variant ClinVar lists as uncertain or conflicting is not marked as one; only the disease-causing ones were looked for." in no_watch)
    assert "ClinVar was not checked for these variants, because the ClinVar screen did not run on this file or ran only on the two-record sample subset." in none
    for t in (no_watch, none):
        assert not elliptical(t)
    row = ROWS["missense, every score"]
    sentences = {k: text(page._rare_sentence({**row, "clinvar": k})) for k in ("not listed", "not listed as disease-causing", "not checked")}
    assert sentences["not listed"].endswith("ClinVar does not list it as disease-causing, uncertain or conflicting.")
    assert sentences["not listed as disease-causing"].endswith("ClinVar does not list it as disease-causing.") and "uncertain" not in sentences["not listed as disease-causing"]
    assert "ClinVar" not in sentences["not checked"] and sentences["not checked"].endswith("SpliceAI 0.12, not predicted to change splicing.")


def test_a_variant_outside_the_transcript_is_not_given_a_c_name_because_a_position_far_from_the_gene_has_no_such_name():
    far = _row(consequence={"term": "upstream_gene_variant", "type": "outside transcript", "hgvs_c": "c.-279800G>A", "hgvs_p": "", "location": "outside the transcript", "splice_region": False},
               alphamissense=None, revel=None, spliceai=None, pos=114135571)
    t = text(page._rare_sentence(far))
    assert "Outside the gene's main transcript." in t and "c.-279800" not in t and not elliptical(t)


def test_each_part_of_a_genes_list_is_its_own_block_so_two_headings_never_run_together_on_one_line():
    html = page._rare_block(_gene([ROWS["intronic deletion gnomAD's table has no record of"]]), SCAN)
    assert html.startswith("<div><em>Rare variants (research only; none is a finding):</em></div>"
                           "<div><details class=\"im-rare-fold\"><summary><em>Insertions and deletions that gnomAD's table has no record of")   # F2 (b): its own fold
    both = page._rare_block(_gene([ROWS["nonsense"], ROWS["intronic"], ROWS["intronic deletion gnomAD's table has no record of"]]), SCAN)
    assert both.count("<div>") == both.count("</div>") == 4, "the heading, the protein-changing list, the other list and the weak list"


def test_the_list_gets_a_full_width_row_under_its_gene_and_never_sits_in_the_narrow_cell():
    """The 'In this file' cell is a fifth of the table's width and a gene can carry hundreds of rare variants, so the list is a row of its own under the gene; the cell holds one short sentence."""
    import re
    genes = [{**_gene(list(ROWS.values())), "gene": "AAA1"}, {**_gene([]), "gene": "BBB2"},
             {**_gene([], scanned=False, reason="its variants are read in the HLA section, because short reads map poorly in this region"), "gene": "CCC3"}]
    genes[1]["rare"] = {"scanned": True, "rare": [], "model": True}
    genes[2]["rare"] = {"scanned": False, "reason": "its variants are read in the HLA section, because short reads map poorly in this region", "rare": []}
    for g in genes:
        g.setdefault("uniprot", "P00001")
    html = page._table(genes, "ran", "unknown", SCAN)
    rows = re.findall(r"<tr(?: class=\"([^\"]*)\")?>(.*?)</tr>", html, flags=re.S)[1:]       # the first is the header row
    kinds = [k for k, _ in rows]
    assert kinds == ["", "im-rare-row", "", ""], "only the gene with a list gets a row under it, directly after its own"
    assert 'colspan="5"' in rows[1][1] and '<ul class="im-rare">' in rows[1][1]
    cells = re.findall(r'<td class="sum-cell">(.*?)</td>', html, flags=re.S)
    assert not any('<ul class="im-rare">' in c for c in cells), "no list in a narrow cell"
    assert text(rows[0][1]).count("Rare variants: listed in the row under this one.") == 1
    assert "Rare variants: this file carries no variant in the gene that gnomAD calls rare or has not seen." in text(rows[2][1])
    assert "Rare variants: not scanned in this gene, because its variants are read in the HLA section" in text(rows[3][1])


def test_a_male_x_gene_calls_a_homozygous_looking_variant_hemizygous_because_he_carries_one_x():
    hom = _row(zygosity="homozygous", pos=53200000)
    het = _row(zygosity="heterozygous", pos=53200100)
    assert text(page._rare_sentence(hom)).startswith("chr7:53,200,000 A>G, homozygous.")
    assert text(page._rare_sentence(hom, hemizygous=True)).startswith("chr7:53,200,000 A>G, hemizygous.")
    assert text(page._rare_sentence(het, hemizygous=True)).startswith("chr7:53,200,100 A>G, heterozygous."), "only a homozygous-looking call is renamed"
    x_gene = {**_gene([hom]), "gene": "XGENE", "uniprot": "P00001", "x_linked": True}
    for sex, word in (("male", "hemizygous"), ("female", "homozygous"), ("unknown", "homozygous")):
        t = text(page._table([x_gene], "ran", sex, SCAN))
        assert f"A>G, {word}." in t, sex
    autosome = {**_gene([hom]), "gene": "AUTO", "uniprot": "P00001"}
    assert "A>G, homozygous." in text(page._table([autosome], "ran", "male", SCAN)), "an autosomal gene is never renamed"


def test_a_file_on_the_older_build_is_told_once_that_its_positions_were_moved_and_which_are_not_listed():
    moved = text(page._rare_status({**SCAN, "build": "grch37", "lifted_from": "grch37", "left_out": {"no_segment": 0, "reference_differs": 0, "no_contig": 0}}))
    assert ("This file is on GRCh37 and the frequency table, the score tables and the gene models are on GRCh38, so each position was moved to GRCh38 to be looked up and its reference base was checked there; "
            "the positions shown are the file's own, and a variant that could not be placed on GRCh38 with its reference base unchanged is not listed.") in moved
    sentence = moved[moved.index("This file is on GRCh37"):moved.index("is not listed.") + len("is not listed.")]
    assert not elliptical(moved) and set(re.findall(r"\d+", sentence)) == {"37", "38"}, "no count of what was or was not moved is printed: the only numbers are the builds'"
    assert "moved to GRCh38" not in text(page._rare_status(SCAN)), "a file on the newer build says nothing about a move"


def test_the_lists_rules_are_in_the_section_and_only_when_a_list_is_shown_and_the_shared_stylesheet_is_untouched():
    """Every report mode embeds the shared stylesheet, so a rule added there moves every mode's output (and its golden record); the section carries its own."""
    from report.components.report_css import REPORT_CSS
    assert ".im-rare" not in REPORT_CSS
    base = {"available": True, "title": "T", "caveat": "A caveat. Second sentence.", "screen": "ran", "sources": {}, "genes": [], "reads": {"available": False, "reason": "none"}, "calls": {"available": False}}
    with_list = {**base, "rare_scan": SCAN, "genes": [{**_gene([ROWS["missense, every score"]]), "gene": "AAA1", "uniprot": "P00001", "group": "brain"}]}
    html = page.build_intelligence_markers_html(with_list)
    assert html.count('<style data-section-only="intelligence-rare">') == 1 and ".im-rare-cell{" in html and html.index("<style") < html.index("<h2>")
    none_listed = {**base, "rare_scan": SCAN, "genes": [{**_gene([]), "gene": "AAA1", "uniprot": "P00001", "group": "brain"}]}
    assert "<style" not in page.build_intelligence_markers_html(none_listed), "no list, no rules"
    assert "<style" not in page.build_intelligence_markers_html({**base, "rare_scan": None, "genes": with_list["genes"]}), "no scan, no rules"
    assert "<style" not in page.build_intelligence_markers_html({**base, "rare_scan": {"available": False, "reason": "x"}, "genes": with_list["genes"]})
