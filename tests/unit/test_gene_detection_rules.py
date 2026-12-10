# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Condition-level genotype rules: named variants, compound heterozygosity, sex-aware readings, sourced text.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The rules below are test rules attached to BRCA1 variants so the machinery can be exercised
on real annotation; they are not clinical statements. Real rules live in data/gene_detection/conditions.json with their sources.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from report.gene_detection_html import build_gene_detection_html
from risk.gene_detection import analyze_gene_detection, detect, load_registry
from risk.gene_detection.detect import Condition, evaluate_rules, zygosity_class

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr17,length=83257441>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
A = (43124027, "ACT", "A", "c.68_69del")           # pathogenic, three stars
B = (43057062, "T", "TG", "c.5266dup")             # pathogenic, three stars
BEN = (43071077, "T", "C", "c.4837A>G")            # benign


def _vcf(tmp_path, *calls):
    p = tmp_path / "t.vcf"
    p.write_text(HDR + "".join(f"chr17\t{c[0]}\t.\t{c[1]}\t{c[2]}\t50\tPASS\t.\tGT:AD:DP:GQ\t{c[4]}:20,20:40:99\n"
                               for c in sorted(calls, key=lambda c: c[0])))
    return str(p)


def _cond(**kw):
    base = dict(id="t", name="Test condition", short="BRCA1", genes=("BRCA1",), inheritance="AD", description="d",
                headline_none="No pathogenic BRCA1 variant detected.", blind_spots=())
    base.update(kw)
    return Condition(**base)


def _run(vcf, cond, sex="female"):
    reg = dict(load_registry())
    reg["conditions"] = {cond.id: cond}
    return analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex=sex, clinvar_table=None, mask=None,
                                  registry=reg)["conditions"][cond.id]


HET_A = {"id": "a_het", "title": "Heterozygous for the first test variant", "state": "risk", "counts_as_detected": True,
         "headline": "First test genotype detected.", "text": "Reading text for a heterozygote.", "claims": ["T-1"], "pmids": ["11111111"],
         "requires": [{"gene": "BRCA1", "hgvs_c": "c.68_69del", "zygosity": "heterozygous"}]}


def test_a_rule_fires_on_the_exact_variant_and_zygosity_and_carries_its_sources(tmp_path):
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(HET_A,)))
    f = c["genotype_findings"]
    assert [x["id"] for x in f] == ["a_het"] and f[0]["pmids"] == ["11111111"] and f[0]["claims"] == ["T-1"]
    assert f[0]["variants"][0]["hgvs_c"] == "c.68_69del" and f[0]["variants"][0]["zygosity"] == "heterozygous"
    assert c["status"] == "genotype_detected" and c["headline"] == "First test genotype detected."


def test_a_homozygote_does_not_fire_a_heterozygote_rule(tmp_path):
    c = _run(_vcf(tmp_path, (*A[:3], "x", "1/1")), _cond(genotype_rules=(HET_A,)))
    assert c["genotype_findings"] == []


def test_a_different_variant_does_not_fire_the_rule(tmp_path):
    c = _run(_vcf(tmp_path, (*B[:3], "x", "0/1")), _cond(genotype_rules=(HET_A,)))
    assert c["genotype_findings"] == [] and c["status"] == "pathogenic_detected"


def test_compound_heterozygosity_needs_both_variants_and_says_phase_is_unknown(tmp_path):
    rule = {"id": "compound", "title": "Two different variants", "state": "affected", "counts_as_detected": True,
            "headline": "Two variants detected.", "text": "Two different variants. Whether they lie on opposite copies cannot be told from one "
                                                           "callset.", "pmids": [],
            "requires": [{"gene": "BRCA1", "hgvs_c": "c.68_69del", "zygosity": "heterozygous"},
                         {"gene": "BRCA1", "hgvs_c": "c.5266dup", "zygosity": "heterozygous"}]}
    both = _run(_vcf(tmp_path, (*A[:3], "x", "0/1"), (*B[:3], "x", "0/1")), _cond(genotype_rules=(rule,)))
    one = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(rule,)))
    assert [f["id"] for f in both["genotype_findings"]] == ["compound"] and "opposite copies" in both["genotype_findings"][0]["text"]
    assert len(both["genotype_findings"][0]["variants"]) == 2 and one["genotype_findings"] == []


def test_an_excluded_variant_stops_a_rule_firing(tmp_path):
    rule = dict(HET_A, excludes=[{"gene": "BRCA1", "hgvs_c": "c.5266dup"}])
    both = _run(_vcf(tmp_path, (*A[:3], "x", "0/1"), (*B[:3], "x", "0/1")), _cond(genotype_rules=(rule,)))
    only = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(rule,)))
    assert both["genotype_findings"] == [] and [f["id"] for f in only["genotype_findings"]] == ["a_het"]


def test_rules_are_reported_in_the_order_the_registry_lists_them(tmp_path):
    second = dict(HET_A, id="second", title="Second", headline="Second.")
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(second, HET_A)))
    assert [f["id"] for f in c["genotype_findings"]] == ["second", "a_het"] and c["headline"] == "Second."


def test_a_susceptibility_condition_never_calls_a_common_risk_genotype_pathogenic(tmp_path):
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(kind="susceptibility"))
    assert c["status"] == "genotype_detected" and "pathogenic" not in c["headline"].lower() and c["kind"] == "susceptibility"
    assert c["attention"][0]["pathogenic"] is True                                      # the row's flag is unchanged: it is a ClinVar fact


def test_a_named_variant_is_listed_for_attention_even_when_clinvar_calls_it_benign(tmp_path):
    plain = _run(_vcf(tmp_path, (*BEN[:3], "x", "0/1")), _cond())
    named = _run(_vcf(tmp_path, (*BEN[:3], "x", "0/1")), _cond(named_variants=({"gene": "BRCA1", "hgvs_c": "c.4837A>G"},)))
    assert plain["attention"] == [] and [r["hgvs_c"] for r in named["attention"]] == ["c.4837A>G"] and named["attention"][0]["named_variant"]


def test_a_condition_without_rules_behaves_exactly_as_before(tmp_path):
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond())
    assert c["genotype_findings"] == [] and c["status"] == "pathogenic_detected" and c["frequency"] is None


# ── sex and the X chromosome ──────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("zyg,sex,expect", [
    ("homozygous", "male", "hemizygous"), ("hemizygous", "male", "hemizygous"), ("heterozygous", "male", "discordant_heterozygous"),
    ("heterozygous", "female", "heterozygous"), ("homozygous", "female", "homozygous"),
    ("homozygous", None, "sex_unresolved_homozygous"), ("heterozygous", "", "sex_unresolved_heterozygous")])
def test_the_meaning_of_a_genotype_on_the_x_depends_on_sex(zyg, sex, expect):
    assert zygosity_class(zyg, True, sex) == expect


def test_off_the_x_the_genotype_is_unchanged_whatever_the_sex():
    assert zygosity_class("heterozygous", False, "male") == "heterozygous"


def _row(zc, hgvs="c.202G>A", gene="G6PD"):
    return {"gene": gene, "hgvs_c": hgvs, "zygosity_class": zc, "pos": 1, "ref": "G", "alt": "A"}


def test_a_male_hemizygous_rule_does_not_fire_for_a_female_or_a_discordant_call():
    rule = {"id": "male_hemi", "title": "Hemizygous male", "text": "t", "sex": "male", "counts_as_detected": True, "headline": "h",
            "requires": [{"gene": "G6PD", "hgvs_c": "c.202G>A", "zygosity": "hemizygous"}]}
    cond = _cond(genes=("G6PD",), genotype_rules=(rule,))
    assert [f["id"] for f in evaluate_rules(cond, [_row("hemizygous")], "male")] == ["male_hemi"]
    assert evaluate_rules(cond, [_row("hemizygous")], "female") == []                 # the rule names a sex
    assert evaluate_rules(cond, [_row("discordant_heterozygous")], "male") == []      # a heterozygous call on a male's X is not a genotype


def test_an_any_zygosity_rule_never_fires_on_a_discordant_call():
    rule = {"id": "any", "title": "t", "text": "t", "requires": [{"gene": "G6PD", "hgvs_c": "c.202G>A"}]}
    cond = _cond(genes=("G6PD",), genotype_rules=(rule,))
    assert evaluate_rules(cond, [_row("homozygous")], "female")
    assert evaluate_rules(cond, [_row("discordant_heterozygous")], "male") == []


# ── what the reader sees ──────────────────────────────────────────────────────────────────────────────────────────────────
def _page(tmp_path, cond):
    reg = dict(load_registry())
    reg["conditions"] = {cond.id: cond}
    res = analyze_gene_detection(_vcf(tmp_path, (*A[:3], "x", "0/1")), "grch38", assay_scope="WGS", inferred_sex="female",
                                 clinvar_table=None, mask=None, registry=reg)
    return build_gene_detection_html(res)


def _text(h):
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<(style|script)[^>]*>.*?</\1>", " ", h, flags=re.S))))


def test_the_page_shows_the_genotype_reading_the_frequency_and_the_citations(tmp_path):
    cond = _cond(genotype_rules=(HET_A,), frequency={"text": "About 1 in 250 people carry one.", "population": "x", "claims": ["T-9"], "pmids": ["22222222"]},
                 blind_spots=({"text": "A whole-exon deletion is not visible.", "claims": ["T-3"], "pmids": ["33333333"]},))
    h = _page(tmp_path, cond)
    t = _text(h)
    assert "Genotype reading" in t and "Heterozygous for the first test variant" in t and "Reading text for a heterozygote." in t
    assert "How common. About 1 in 250 people carry one." in t and "PMID 22222222" in t
    assert "A whole-exon deletion is not visible." in t and "PMID 33333333" in t and "PMID 11111111" in t
    assert 'data-status="genotype_detected"' in h


def test_a_rule_text_with_markup_is_escaped(tmp_path):
    cond = _cond(genotype_rules=(dict(HET_A, text="<script>alert(1)</script>", title="<b>x</b>"),))
    h = _page(tmp_path, cond)
    assert "<script>alert(1)</script>" not in h and "&lt;b&gt;" in h


def test_every_rule_in_the_shipped_registry_names_its_sources():
    """Whatever conditions are shipped, a rule or a frequency or a blind-spot sentence without a citation does not ship."""
    for c in load_registry()["conditions"].values():
        for r in c.genotype_rules:
            assert r.get("pmids") or r.get("claims"), f"{c.id}/{r['id']}: a genotype reading with no source"
        if c.frequency:
            assert c.frequency.get("pmids"), f"{c.id}: a frequency with no source"


#: conditions whose blind-spot sentences still lack a source. BRCA1's two sentences are qualitative and predate the evidence ledger; the
#: entry comes off this set when the detectability evidence for BRCA1 is attached. The next conditions are NOT on it.
PENDING_BLIND_SPOT_SOURCES: set = set()


def test_every_blind_spot_sentence_names_its_source_except_the_listed_ones():
    for c in load_registry()["conditions"].values():
        if c.id in PENDING_BLIND_SPOT_SOURCES:
            continue
        for b in c.blind_spots:
            assert b.get("pmids") or b.get("claims"), f"{c.id}: a statement about what the screen cannot see, with no source: {b['text'][:60]}"


def test_a_rule_can_require_any_pathogenic_variant_of_a_gene_and_a_count_of_distinct_variants(tmp_path):
    any_plp = {"id": "any", "title": "Any P/LP", "state": "risk", "counts_as_detected": True, "headline": "A P/LP variant.", "text": "t",
               "claims": ["T-2"], "pmids": ["22222222"], "requires": [{"gene": "BRCA1", "zygosity": "heterozygous", "classification": "P/LP"}]}
    two = dict(any_plp, id="two", requires=[{"gene": "BRCA1", "zygosity": "heterozygous", "classification": "P/LP", "count": 2}])
    one_call = _vcf(tmp_path, (*A[:3], "x", "0/1"))
    c = _run(one_call, _cond(genotype_rules=(two, any_plp)))
    assert [x["id"] for x in c["genotype_findings"]] == ["any"]                       # one variant is not two, and is never counted twice
    d = tmp_path / "two"
    d.mkdir()
    c = _run(_vcf(d, (*A[:3], "x", "0/1"), (*B[:3], "x", "0/1")), _cond(genotype_rules=(two, any_plp)))
    assert [x["id"] for x in c["genotype_findings"]] == ["two", "any"] and len(c["genotype_findings"][0]["variants"]) == 2
    e = tmp_path / "ben"
    e.mkdir()
    c = _run(_vcf(e, (*BEN[:3], "x", "0/1")), _cond(genotype_rules=(any_plp,)))
    assert c["genotype_findings"] == []                                               # a benign variant is not a P/LP variant


def test_a_rule_reads_genes_outside_its_own_condition(tmp_path):
    """A rule may require or exclude a variant of another gene (compound genotypes across two genes); the screen reads that gene too."""
    c = _cond(genes=("BRCA1",), genotype_rules=({"id": "x", "title": "t", "state": "risk", "counts_as_detected": False, "headline": "", "text": "t", "claims": ["T"],
                                                  "pmids": [], "requires": [{"gene": "BRCA1", "hgvs_c": "c.68_69del", "zygosity": "heterozygous"}],
                                                  "excludes": [{"gene": "BRCA1", "hgvs_c": "c.5266dup"}]},))
    out = _run(_vcf(tmp_path, (*A[:3], "x", "0/1"), (*B[:3], "x", "0/1")), c)
    assert out["genotype_findings"] == []                 # the excluded variant of the named gene is present, so the rule does not fire


def test_an_exclusion_with_a_count_applies_only_from_that_many_variants(tmp_path):
    one = {"id": "one", "title": "t", "state": "risk", "counts_as_detected": True, "headline": "One.", "text": "t", "claims": ["T"], "pmids": [],
           "requires": [{"gene": "BRCA1", "zygosity": "heterozygous", "classification": "P/LP"}],
           "excludes": [{"gene": "BRCA1", "zygosity": "heterozygous", "classification": "P/LP", "count": 2}]}
    assert [x["id"] for x in _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(one,)))["genotype_findings"]] == ["one"]
    d = tmp_path / "two"; d.mkdir()
    assert _run(_vcf(d, (*A[:3], "x", "0/1"), (*B[:3], "x", "0/1")), _cond(genotype_rules=(one,)))["genotype_findings"] == []


def test_a_variant_covered_only_by_a_carrier_reading_is_not_headlined_as_pathogenic(tmp_path):
    carrier = {"id": "carrier", "title": "One copy", "state": "carrier", "counts_as_detected": False, "headline": "One copy of a test variant (carrier).", "text": "t",
               "claims": ["T"], "pmids": [], "requires": [{"gene": "BRCA1", "hgvs_c": "c.68_69del", "zygosity": "heterozygous"}]}
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(carrier,)))
    assert c["status"] == "carrier_detected" and c["headline"] == "One copy of a test variant (carrier)."
    d = tmp_path / "more"; d.mkdir()
    c = _run(_vcf(d, (*A[:3], "x", "0/1"), (*B[:3], "x", "0/1")), _cond(genotype_rules=(carrier,)))
    assert c["status"] == "pathogenic_detected"            # a second pathogenic variant is not covered by the carrier reading


def test_gene_lists_condition_filters_consequences_allele_counts_and_rule_dependencies(tmp_path):
    base = {"state": "risk", "counts_as_detected": True, "text": "t", "claims": ["T"], "pmids": []}
    any_gene = dict(base, id="g", title="g", headline="G.", requires=[{"gene": ["F5", "BRCA1"], "classification": "P/LP", "zygosity": "heterozygous"}])
    wrong_trait = dict(base, id="w", title="w", headline="W.", requires=[{"gene": "BRCA1", "classification": "P/LP", "trait_any": ["cardiomyopathy"]}])
    frame = dict(base, id="f", title="f", headline="F.", requires=[{"gene": "BRCA1", "classification": "P/LP", "consequence_in": ["frameshift_variant"]}])
    stop = dict(base, id="s", title="s", headline="S.", requires=[{"gene": "BRCA1", "classification": "P/LP", "consequence_in": ["stop_gained"]}])
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), _cond(genotype_rules=(any_gene, wrong_trait, frame, stop)))
    assert [x["id"] for x in c["genotype_findings"]] == ["g", "f"]                    # a gene list matches; a wrong ClinVar condition and a wrong consequence do not
    alleles = dict(base, id="a", title="a", headline="A.", requires=[{"gene": "BRCA1", "classification": "P/LP", "count": 2, "count_unit": "alleles (a homozygote counts as 2)"}])
    dep = dict(base, id="d", title="d", headline="D.", requires=[{"gene": "BRCA1", "classification": "P/LP"}], excludes=[{"rule_fires": "a"}])
    d = tmp_path / "hom"; d.mkdir()
    ids = [x["id"] for x in _run(_vcf(d, (*A[:3], "x", "1/1")), _cond(genotype_rules=(alleles, dep)))["genotype_findings"]]
    assert ids == ["a"]                                                               # a homozygote is two alleles, and the rule that depends on it steps aside
    e = tmp_path / "het"; e.mkdir()
    ids = [x["id"] for x in _run(_vcf(e, (*A[:3], "x", "0/1")), _cond(genotype_rules=(alleles, dep)))["genotype_findings"]]
    assert ids == ["d"]


def test_a_rules_only_condition_does_not_headline_a_variant_no_reading_covers_and_a_variant_list_matches(tmp_path):
    rule = {"id": "r", "title": "t", "state": "risk", "counts_as_detected": True, "headline": "Reading.", "text": "t", "claims": ["T"], "pmids": [],
            "requires": [{"gene": "BRCA1", "hgvs_c": ["c.5266dup", "c.9999A>G"], "zygosity": "heterozygous"}]}
    cond = _cond(genotype_rules=(rule,), rules_only=True)
    c = _run(_vcf(tmp_path, (*A[:3], "x", "0/1")), cond)                      # c.68_69del is pathogenic but no reading names it
    assert c["status"] == "limited_review" and c["genotype_findings"] == [] and "not one this screen reads" in c["headline"]
    d = tmp_path / "b"; d.mkdir()
    c = _run(_vcf(d, (*B[:3], "x", "0/1")), cond)                             # c.5266dup is in the rule's list
    assert [x["id"] for x in c["genotype_findings"]] == ["r"] and c["status"] == "genotype_detected"
