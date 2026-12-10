# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every sentence the neurodevelopment section can print, rendered from crafted inputs and read as a sentence.

SYNTHETIC RESULTS -- NOT A REAL PERSON.

The author pointed at the section on 2026-11-25 ("please correct this slight issue"): FOXP2's cell ended "None can be read from a
genome: 2 record no effect allele", a count with no noun and a verb agreeing with nothing. The cell's sentences are built from
templates, so the fix is held here for every count (1, 2, many), every reason, and both the all-unreadable and the partly readable
branch, and a bank of patterns of that elliptical kind is run over every branch's output.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from report.pages import intelligence_markers as page
from risk.intelligence_markers import analyze_intelligence_markers

KIND = "genome-wide significant intelligence or cognitive-function result"
REASONS = ("no effect allele recorded", "strand cannot be settled from the letters", "no single-base dbSNP record",
           "effect allele not registered in dbSNP", "a reason the page has no wording for")

#: Sentences of the defect's kind: a bare count standing for a noun, a count followed by a colon and a reason fragment, "None" with
#: nothing it refers to, a reason fragment after "not read:", and parentheses inside parentheses.
ELLIPTICAL = (
    (r"\b\d[\d,]* records? no\b", "a bare count as the subject ('2 record no effect allele')"),
    (r"\bfor \d[\d,]* the\b", "a bare count as the object ('for 2 the strand')"),
    (r"(?<![\w.])\d[\d,]*: [a-z]", "a count, a colon and a fragment ('2: no single-base dbSNP record')"),
    (r"(?:^|[.:] )None (?:is|to|can)\b", "'None' with no antecedent"),
    (r"\bnot read: ", "a fragment after 'not read:'"),
    (r"\([^()]*\(", "parentheses inside parentheses"),
    (r"\b(?:no|not|cannot)\b[^.;]*\bfor (?:both|all [\d,]+) results\b", "'both' or 'all' after a negative ('not for both' scope)"),
)


def text(h: str) -> str:
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()


def elliptical(t: str) -> list[str]:
    t = re.sub(r"“[^”]*”", "“…”", t)            # a quoted reason is the builder's text, not the sentence's
    return [why for pat, why in ELLIPTICAL if re.search(pat, t)]


def test_the_bank_catches_the_sentences_the_owner_was_shown():
    for bad in ("None can be read from a genome: 2 record no effect allele.", "None can be read from a genome: 1 records no effect allele.",
                "None can be read from a genome: for 2 the strand cannot be settled.", "3 more cannot be read: 1: no single-base dbSNP record.",
                "Reads: not checked (no alignment (--bam) was given).", "This file: not read: not looked up (no variant calls).",
                "Calls: None is classified disease-causing in ClinVar.",
                "Neither can be read from a genome: the GWAS Catalog records no effect allele for both results."):
        assert elliptical(bad), bad


def _result(rsid: str, readable: bool, author: str = "Author A", pmid: str = "111") -> dict:
    return {"rsid": rsid, "readable": readable, "first_author": author, "pubmed_id": pmid, "p_value": 3e-9, "effect_allele": "A",
            "beta": 0.02, "beta_unit": "unit", "beta_direction": "decrease", "ci": [0.01, 0.03]}


def _gene(n_unreadable: int, reason: str, n_readable: int = 0) -> dict:
    results = [_result(f"rs{100 + i}", True) for i in range(n_readable)] + [_result(f"rs{i + 1}", False) for i in range(n_unreadable)]
    return {"gwas": {"n_genome_wide": len(results), "n_readable": n_readable, "reasons": {reason: n_unreadable} if n_unreadable else {},
                     "results": results},
            "common_genotypes": [{"rsid": r["rsid"], "effect_allele": "A", "genotype": "AG", "source": "calls", "effect_copies": 1}
                                 for r in results if r["readable"]]}


def test_foxp2_reads_as_whole_sentences():
    """The project's screenshot: FOXP2 on the committed table, any file."""
    foxp2 = next(g for g in analyze_intelligence_markers(None, None)["genes"] if g["gene"] == "FOXP2")
    assert text(page._gwas_cell(foxp2)) == (
        f"2 {KIND}s nearby, both in one study: Londono-Correa D, PMID 42062297, for rs683740 and rs1194323. "
        "Neither can be read from a genome: the GWAS Catalog records no effect allele for either result.")


@pytest.mark.parametrize("reason", REASONS)
@pytest.mark.parametrize("k", [1, 2, 5])
@pytest.mark.parametrize("n_readable", [0, 1])
def test_every_count_and_reason_reads_as_a_sentence(k, reason, n_readable):
    t = text(page._gwas_cell(_gene(k, reason, n_readable)))
    n = k + n_readable
    assert t.startswith(f"{n} {KIND}{'s' if n != 1 else ''} nearby"), t
    assert f"{KIND} nearby" in t if n == 1 else f"{KIND}s nearby" in t
    lead = {1: "It cannot be read from a genome: ", 2: "Neither can be read from a genome: "}.get(k, "None of them can be read from a genome: ")
    assert lead in t, t
    worded = reason in page._UNREADABLE_CLAUSE
    whom = {1: "this result", 2: "either result" if worded else "both results"}.get(
        k, f"any of the {k} results" if worded else f"all {k} results")
    assert whom in t, t
    if n_readable:
        assert f"{n_readable} can be read from a genome:" in t and ("The other one:" if k == 1 else f"The other {k}, ") in t, t
    assert not elliptical(t), (elliptical(t), t)


def test_two_reasons_name_how_many_each_covers():
    g = _gene(5, "no effect allele recorded")
    g["gwas"]["reasons"] = {"no effect allele recorded": 3, "strand cannot be settled from the letters": 2}
    t = text(page._gwas_cell(g))
    assert ("None of them can be read from a genome: the GWAS Catalog records no effect allele for 3 of the 5; the strand of the effect "
            "allele cannot be settled for 2 of the 5 (the site carries both that letter and its complement, as an A/T or C/G site does).") in t
    assert not elliptical(t)


def test_each_study_is_cited_once_with_its_results():
    g = _gene(3, "no effect allele recorded")
    g["gwas"]["results"][2].update(first_author="author B", pubmed_id="222")
    t = text(page._gwas_cell(g))
    assert "results nearby, from 2 studies: Author A, PMID 111, for rs1 and rs2; author B, PMID 222, for rs3." in t


def test_readable_results_are_named_as_the_trait_they_are_for():
    shank3 = next(g for g in analyze_intelligence_markers(None, None)["genes"] if g["gene"] == "SHANK3")
    t = text(page._gwas_cell(shank3))
    assert t.startswith(f"2 {KIND}s nearby: rs8138473 (T allele): Lee JJ, PMID 30038396"), t
    assert text(page._gwas_cell({"gwas": {"n_genome_wide": 0}})) == f"No {KIND} nearby."


def test_no_gene_on_the_committed_table_prints_an_elliptical_sentence():
    for g in analyze_intelligence_markers(None, None)["genes"]:
        t = text(page._gwas_cell(g))
        assert not elliptical(t), (g["gene"], elliptical(t), t)


def test_a_result_this_file_did_not_read_says_why_in_a_clause():
    shank3 = next(g for g in analyze_intelligence_markers(None, None)["genes"] if g["gene"] == "SHANK3")
    t = text(page._gwas_cell(shank3))
    assert "This file: not read, because there are no variant calls or chip genotypes to look it up in." in t
    g = _gene(0, "", 1)
    g["common_genotypes"] = []
    assert "This file: not read, because it was not looked up." in text(page._gwas_cell(g))


def _status(reads: dict) -> str:
    r = {"available": True, "title": "T", "caveat": "First. Rest.", "screen": "not_run", "screen_note": "Not checked on this file: x.",
         "reads": reads, "genes": [], "sources": {}}
    return text(re.search(r'<p class="apoe-note">(.*?)</p>', page.build_intelligence_markers_html(r)).group(1))


def test_the_reads_status_says_why_in_a_clause_without_nested_parentheses():
    from risk.intelligence_markers import read_all_genes

    class Alignment:
        build = "hg18"
    no_bam = read_all_genes(None, [], set(), None, None)[0]
    other_build = read_all_genes(Alignment(), [], set(), None, None)[0]
    assert _status(no_bam).startswith("Reads: not checked, because no alignment was given with --bam.")
    assert _status(other_build).startswith(
        "Reads: not checked, because the alignment's build is hg18, and ClinVar positions exist for GRCh38 and GRCh37 only.")
    assert _status({"available": False}).startswith("Reads: not checked, because no alignment was given.")
    for reads in (no_bam, other_build, {"available": False}):
        assert not elliptical(_status(reads)), _status(reads)


_STATES = {"alternate_observed": 1, "screened_negative": 9, "not_assessable": 2, "not_covered": 1}


@pytest.mark.parametrize("calls", [None, {"n": 0}, {"n": 1}, {"n": 3}])
@pytest.mark.parametrize("watch", [{}, {"uncertain": 1}, {"uncertain": 2, "conflicting": 1}])
@pytest.mark.parametrize("states", [{}, {"screened_negative": 1}, {"screened_negative": 0, "not_covered": 2}, _STATES])
@pytest.mark.parametrize("screen", ["ran", "not_run"])
def test_every_file_cell_branch_reads_as_a_sentence(calls, watch, states, screen):
    g = {"gene": "GENE", "span_grch38": {"chrom": "7"}, "calls": calls, "watch": watch}
    if states:
        g["reads"] = {"depth": {"mean_usable_depth": 30.0, "well_mapped_frac": 0.98}, "sites": sum(states.values()), "states": states,
                      "observed": []}
    t = text(page._file_cell(g, screen))
    assert not elliptical(t), (elliptical(t), t)
    assert not re.search(r"\b0 (?:variants|without|not)\b", t), t          # a zero count is said in words or left out
    if states:
        total = sum(states.values())
        parts = [int(x) for x in re.findall(r"(\d+) (?:with|without|not)", t.split("checked:", 1)[1].split(".", 1)[0])]
        assert sum(parts) == total, t                                       # the parts add up to the total
    if calls == {"n": 1} and screen == "ran":
        assert "1 variant in the gene. It is not classified disease-causing in ClinVar." in t
    if calls == {"n": 0} and screen == "ran":
        assert "This file has no variant in the gene, so there is nothing to compare with ClinVar." in t
    if calls is None and screen == "ran":
        assert "No variant this file carries in the gene is classified disease-causing in ClinVar." in t
    if watch == {"uncertain": 2, "conflicting": 1}:
        assert "ClinVar lists 2 of the variants here as of uncertain significance and 1 with conflicting classifications (not findings)." in t


def test_an_accession_is_set_in_the_text_face_and_copies_unchanged():
    """O15409 opens with the letter O, which the monospace fallback draws like a zero (the project's screenshot)."""
    from report.components.report_css import REPORT_CSS
    h = page._table([{"gene": "FOXP2", "uniprot": "O15409", "role": "r", "gwas": {}}], "not_run")
    cell = re.search(r"<td><strong>FOXP2</strong><br>(.*?)</td>", h).group(1)
    assert 'class="im-acc"' in cell and "rsid-cell" not in cell
    assert 'href="https://www.uniprot.org/uniprotkb/O15409/entry"' in cell
    assert text(cell) == "UniProt O15409"                                   # the letter O, as UniProt spells it
    rule = re.search(r"\.im-acc\{([^}]*)\}", REPORT_CSS).group(1)
    assert "font-family:var(--font)" in rule and "--mono" not in rule


def test_the_score_caveat_says_only_what_its_accuracy_table_shows():
    """PGS Catalog PPM010231-PPM010238 (read 2026-11-25): partial r 0.163 in the held-out UK group, 0.173 in the Italian and 0.161 in the
    Indian group, lower in the others; adjusted for sex, age, birth date, deprivation and 16 principal components. "Accuracy falls outside
    that group" overstated the table, and the squared partial r is a share of the variation left after those adjustments."""
    from risk.pgs_catalog import RESEARCH_PANELS
    rs = {**RESEARCH_PANELS["cognitive_ability"], "result": {"status": "insufficient_data", "reason": "r"}}
    t = text(page.research_score_html(rs))
    assert "accuracy falls outside" not in t
    assert ("The table gives the published accuracy in each UK Biobank ancestry group: it is lower than in the held-out group in some "
            "groups and about the same in others, and the smaller groups' intervals are wide.") in t
    assert "about 2.7% of the variation in the test score that is left after the study's adjustments (sex, age and others)." in t
    perf = {p["group"]: p["partial_r"] for p in RESEARCH_PANELS["cognitive_ability"]["performance"]}
    held = perf.pop("UK (+ Ireland), held out")
    assert any(r < held - 0.05 for r in perf.values()) and any(abs(r - held) < 0.02 for r in perf.values())


def test_a_reason_the_reads_were_not_checked_holds_no_parentheses():
    """The run log prints the reason inside parentheses (`pipeline/stages/clinical.py`, "reads not checked (...)"), so a reason that
    carries its own nests them, as "no alignment (--bam) was given" did."""
    from risk.intelligence_markers import read_all_genes

    class Alignment:
        build = "hg18"
    for source in (None, Alignment()):
        reason = read_all_genes(source, [], set(), None, None)[0]["reason"]
        assert "(" not in reason and ")" not in reason, reason
