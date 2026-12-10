# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The urologic section of the gene-detection screen: report sections, the deletion-aware partial status, coverage-aware negatives and declared start codons.

SYNTHETIC FIXTURES -- NOT A REAL PERSON. Genotypes are cut from the vendored ClinVar snapshots; gVCF reference blocks are written here with their depth.
What is pinned:
  * the registry's conditions are split into report sections; the default section (the original Condition Detection) is unchanged and its HTML is
    byte-identical whether or not the urologic conditions were read;
  * a condition whose causal alleles are largely deletions never prints "none detected": it says deletions were not assessed (PREREGISTRATION s7);
  * a clean result is printed only where the file shows the coding exons covered at adequate depth; a variant-only file keeps the original rule;
  * a transcript that starts translation on a declared non-ATG codon (WT1) is checked and named like any other.
"""
from __future__ import annotations

import ast
import hashlib
import inspect
import re

import pytest

from report.gene_detection_html import build_gene_detection_html
from report.urologic_detection_html import build_urologic_detection_html
from risk.gene_detection import analyze_gene_detection, detect, load_registry
from risk.gene_detection.transcript import GeneModel
from tests.unit.test_gene_detection_annotator import _toy_plus
from tools import uro_readings as U
from tools.dev.pipeline_source import run_source

REG = load_registry()
URO = {cid: c for cid, c in REG["conditions"].items() if c.section == "urologic"}
HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def _block(gene: str, lo: int | None = None, hi: int | None = None, mindp: int = 30) -> str:
    m = detect.load_model(gene)
    s, e = m.span_g()
    lo, hi = (s if lo is None else lo), (e if hi is None else hi)
    return f"chr{m.chrom}\t{lo}\t.\tN\t<*>\t.\t.\tEND={hi};MinDP={mindp}\tGT:DP:GQ\t0/0:{mindp}:60\n"


def _vcf(tmp_path, lines: list[str]):
    p = tmp_path / "s.vcf"
    p.write_text(HDR + "".join(sorted(lines, key=lambda ln: (ln.split("\t")[0], int(ln.split("\t")[1])))))
    return str(p)


def _run(vcf, **kw):
    return analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, **kw)


def test_there_are_urologic_conditions_and_each_names_a_category_and_a_grade():
    assert URO, "no urologic condition in the registry"
    for cid, c in URO.items():
        assert cid.startswith("uro_") and c.category in "ABCDFG" and c.validity in ("DEFINITIVE", "STRONG", "MODERATE"), cid
        assert c.rules_only and c.min_exon_fraction == 0.9 and c.genotype_rules, cid


def test_section_selects_which_conditions_are_read(tmp_path):
    v = _vcf(tmp_path, [_block("HPSE2")])
    default, uro, both = _run(v), _run(v, section="urologic"), _run(v, section="all")
    assert default["conditions"] and not any(c["section"] == "urologic" for c in default["conditions"].values())
    assert uro["conditions"] and {c["section"] for c in uro["conditions"].values()} == {"urologic"}
    assert set(both["conditions"]) == set(default["conditions"]) | set(uro["conditions"])


def test_the_original_section_is_byte_identical_whether_or_not_the_urologic_conditions_were_read(tmp_path):
    v = _vcf(tmp_path, [_block("BRCA1")])
    assert build_gene_detection_html(_run(v)) == build_gene_detection_html(_run(v, section="all"))
    assert build_gene_detection_html(_run(v, section="urologic")) == ""          # nothing of the original section to print
    assert build_urologic_detection_html(_run(v)) == ""                          # and no urologic section without a urologic condition


def test_a_deletion_dominant_condition_never_prints_the_clean_sentence(tmp_path):
    genes = {c.genes[0] for c in URO.values()}
    v = _vcf(tmp_path, [_block(g) for g in sorted(genes)])
    res = _run(v, section="urologic")
    seen = {"small_variants_only": 0, "none_detected": 0}
    for cid, c in URO.items():
        out = res["conditions"][cid]
        if c.deletions_not_assessed:
            assert out["status"] == "small_variants_only", (cid, out["status"], out["not_assessed_reason"])
            assert "not assessed" in out["headline"] and "No pathogenic" in out["headline"], cid
            assert out["headline"] != "No pathogenic %s variant detected." % c.genes[0]
        else:
            assert out["status"] == "none_detected", (cid, out["status"], out["not_assessed_reason"])
            assert out["headline"] == f"No pathogenic {c.genes[0]} variant detected.", cid
        seen[out["status"]] += 1
    assert seen["small_variants_only"] or not any(c.deletions_not_assessed for c in URO.values())


def test_a_headline_for_a_deletion_dominant_condition_says_so_in_the_registry_itself():
    for cid, c in URO.items():
        if c.deletions_not_assessed:
            assert "not assessed" in c.headline_none, cid
        else:
            assert "not assessed" not in c.headline_none, cid


@pytest.mark.parametrize("what", ["thin", "partial"])
def test_a_clean_result_needs_the_coding_exons_covered_at_adequate_depth(tmp_path, what):
    cid, c = next(iter(URO.items()))
    gene = c.genes[0]
    m = detect.load_model(gene)
    if what == "thin":
        line = _block(gene, mindp=5)                                             # the whole gene, but at 5 reads
    else:
        first = sorted(m.exons_g)[0]
        line = _block(gene, first[0] - 100, first[1] + 100)                     # a block over one exon only
        assert len(m.exons_g) > 1
    res = _run(_vcf(tmp_path, [line]), conditions=[cid])
    out = res["conditions"][cid]
    assert out["status"] == "not_assessed" and "the rest was not read" in out["headline"]                 # RC7 H-14 (was "not fully assessed")
    assert "adequate depth" in out["not_assessed_reason"] and "at least 90%" in out["not_assessed_reason"]
    cov = res["genes"][gene]["coverage"]
    assert cov["block_evidence"] and cov["exon_fraction_adequate"] < 0.9


def test_a_variant_only_file_keeps_the_original_rule_for_a_negative(tmp_path):
    """A caller that wrote variants and nothing else shows neither blocks nor a mask: a record in the gene means it ran there, as before."""
    cid, c = next((k, v) for k, v in URO.items() if not v.deletions_not_assessed)
    gene = c.genes[0]
    m = detect.load_model(gene)
    lo, hi = sorted(m.exons_g)[0]
    rec = f"chr{m.chrom}\t{lo + 5}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:60\n"      # a hom-ref call: a record, not a carried variant
    out = _run(_vcf(tmp_path, [rec]), conditions=[cid])["conditions"][cid]
    assert out["status"] == "none_detected" and out["headline"] == c.headline_none


def test_a_gene_the_file_never_mentions_is_not_assessed_not_clear(tmp_path):
    cid = next(iter(URO))
    out = _run(_vcf(tmp_path, []), conditions=[cid])["conditions"][cid]
    assert out["status"] == "not_assessed" and "holds no records" in out["not_assessed_reason"]


def test_the_original_conditions_now_gate_on_exon_depth_and_say_when_deletions_were_not_read(tmp_path):
    """RC7 D-A-201: brca1 and the other original conditions printed "No pathogenic variant detected" over a thin block and never said that
    a small-variant screen cannot see deletions. Now a thin block is not assessed, and an adequate one is "small_variants_only" (same sentence)."""
    assert REG["conditions"]["brca1"].min_exon_fraction == 0.9 and REG["conditions"]["brca1"].deletions_not_assessed
    thin = _run(_vcf(tmp_path, [_block("BRCA1", mindp=5)]), conditions=["brca1"])["conditions"]["brca1"]
    assert thin["status"] == "not_assessed" and "coding exons" in thin["not_assessed_reason"]
    ok = _run(_vcf(tmp_path, [_block("BRCA1", mindp=40)]), conditions=["brca1"])["conditions"]["brca1"]
    assert ok["status"] == "small_variants_only" and ok["headline"] == REG["conditions"]["brca1"].headline_none


def test_a_depth_hole_over_half_of_brca2_is_not_fully_assessed_and_full_blocks_are_small_variants_only(tmp_path):
    """RC7 D-A-201, the spec's case: reference blocks at depth over the first half of BRCA2 and a thin block over the rest."""
    s, e = detect.load_model("BRCA2").span_g()
    mid = (s + e) // 2
    holed = _run(_vcf(tmp_path, [_block("BRCA2", s, mid, mindp=40), _block("BRCA2", mid + 1, e, mindp=5)]),
                 conditions=["hboc_brca2"])["conditions"]["hboc_brca2"]
    share = holed["coverage"]["BRCA2"]["exon_fraction_adequate"]
    assert 0.1 < share < 0.9 and holed["status"] == "not_assessed" and "the rest was not read" in holed["headline"]
    full = _run(_vcf(tmp_path, [_block("BRCA2", mindp=40)]), conditions=["hboc_brca2"])["conditions"]["hboc_brca2"]
    assert full["status"] == "small_variants_only" and full["coverage"]["BRCA2"]["exon_fraction_adequate"] == 1.0


def test_the_original_section_prints_the_deletion_limit_and_a_coverage_line(tmp_path):
    """RC7 D-A-201: the rendered BRCA1 row says deletions were not assessed and how much of the exons was read, in the row and the summary."""
    res = _run(_vcf(tmp_path, [_block("BRCA1", mindp=40)]), conditions=["brca1", "hboc_brca2"])
    html = build_gene_detection_html(res)
    assert html.count("Small variants only: deletions and rearrangements were not assessed.") >= 2      # summary table and the row
    assert "Coding exons covered at adequate depth in this file: BRCA1 100%" in html


def test_a_susceptibility_genotype_condition_keeps_no_exon_gate():
    """RC7 D-A-201: factor V Leiden, prothrombin G20210A and APOL1 are read at their variant sites, not across exons."""
    for cid in ("fvl", "prothrombin_g20210a", "apol1_nephropathy"):
        c = REG["conditions"][cid]
        assert c.min_exon_fraction is None and not c.deletions_not_assessed


# ── the rendered section ───────────────────────────────────────────────────────────────────────────────────────────────────
def _text(html: str) -> str:
    html = re.sub(r"<style.*?</style>", " ", html, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_section_shows_what_was_read_and_what_it_cannot_read(tmp_path):
    genes = sorted({c.genes[0] for c in URO.values()})
    res = _run(_vcf(tmp_path, [_block(g) for g in genes]), section="all")
    html = build_urologic_detection_html(res)
    t = _text(html)
    assert 'id="urologic-detection"' in html and "Urinary Tract Genetics" in t
    assert f"{len(URO)} conditions read across {len(genes)} genes" in t
    for cid, c in URO.items():
        assert f'id="cond-{cid}"' in html, cid
        if c.deletions_not_assessed:
            assert f"No pathogenic {c.genes[0]} variant detected." not in t, cid
    assert "gene-condition pairs studied but not read as findings" in t          # the research-only list is printed
    assert "Conditions this screen cannot read" in t or not _section()["not_assessed"]


def _section():
    import json
    from report import urologic_detection_html as H
    return json.loads(H.DATA.read_text(encoding="utf-8"))


def test_no_identifier_from_the_code_reaches_the_page(tmp_path):
    genes = sorted({c.genes[0] for c in URO.values()})
    t = _text(build_urologic_detection_html(_run(_vcf(tmp_path, [_block(g) for g in genes]), section="all")))
    for bad in ("small_variants_only", "none_detected", "not_assessed", "genotype_detected", "carrier_detected", "reading_only", "limited_review",
                "production_eligible", "research_only", "uro_"):
        assert bad not in t, bad
    assert not re.search(r"\b[A-Za-z]+_[A-Za-z_]+\b", t), re.findall(r"\b[A-Za-z]+_[A-Za-z_]+\b", t)[:5]


def test_the_pipeline_and_the_report_builder_carry_the_urologic_section():
    import pipeline
    from report import renderers
    src = run_source()
    tree = ast.parse(src)
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "analyze_gene_detection"]
    assert calls and any(k.arg == "section" and getattr(k.value, "value", None) == "all" for c in calls for k in c.keywords)
    rsrc = renderers.source_text()
    assert "build_urologic_detection_html(_gd_with_econ, clinical_variants_result)" in rsrc and "#urologic-detection" in rsrc   # the econ-enriched result (G1), with the ClinVar rows


# ── a declared non-ATG start codon (WT1 starts translation on a CTG codon) ───────────────────────────────────────────────────
def _ctg_model():
    s, model = _toy_plus()
    start = model["cds"]["start"]
    seq_ = model["windows"][0][2]
    assert seq_[start - 1:start + 2] == "ATG"
    ctg = seq_[:start - 1] + "CTG" + seq_[start + 2:]
    return dict(model, windows=[[1, len(ctg), ctg]], start_codon="CTG"), model


def test_a_declared_start_codon_is_checked_and_read_as_the_initiator_methionine():
    ctg, atg = _ctg_model()
    m = GeneModel(ctg)
    assert m.check() == [] and m.protein.startswith("M")
    assert m.protein == GeneModel(atg).protein                                   # the same protein: only the first codon differs
    undeclared = {k: v for k, v in ctg.items() if k != "start_codon"}
    assert any("does not start with ATG" in p for p in GeneModel(undeclared).check())


def test_a_variant_in_a_declared_start_codon_is_start_lost_and_one_beyond_it_is_named_as_usual():
    ctg, atg = _ctg_model()
    mc, ma = GeneModel(ctg), GeneModel(atg)
    start = ctg["cds"]["start"]
    first = mc.annotate(start + 1, "T", "A")                                     # inside the start codon CTG
    assert first.consequence == "start_lost" and first.hgvs_p == "p.Met1?"
    for off in (3, 7, 12):                                                       # codons 2 to 5: identical names under both start codons
        ref = ctg["windows"][0][2][start - 1 + off]
        alt = next(b for b in "ACGT" if b != ref)
        a, b = mc.annotate(start + off, ref, alt), ma.annotate(start + off, ref, alt)
        assert (a.hgvs_c, a.hgvs_p, a.consequence) == (b.hgvs_c, b.hgvs_p, b.consequence)


def test_the_vendored_wt1_model_declares_its_start_codon_and_validates():
    m = detect.load_model("WT1")
    assert m.start_codon == "CTG" and m.check() == [] and m.protein.startswith("M") and m.protein_length == 522
    # every other vendored gene starts on ATG: a declared exception is a decision, not an accident
    others = [g for g, d in REG["transcripts"].items() if d.get("start_codon", "ATG") != "ATG"]
    assert others == ["WT1"]
    assert hashlib.sha256(m.protein.encode()).hexdigest() == REG["transcripts"]["WT1"]["protein_sha256"]


# ── the real report builder and the writer filter ──────────────────────────────────────────────────────────────────────────────
def _page(res):
    from report import renderers
    return renderers.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                       no_ai=True, model="none", economics_result={}, gene_detection_result=res)


def _urologic_section(html: str) -> str:
    i = html.index('id="urologic-detection"')
    return html[i:html.index("</section>", i)]


def test_the_real_report_carries_both_sections_in_order_with_their_navigation_links(tmp_path):
    genes = sorted({c.genes[0] for c in URO.values()} | {"BRCA1"})
    res = _run(_vcf(tmp_path, [_block(g) for g in genes]), section="all")
    html = _page(res)
    assert html.index('id="condition-detection"') < html.index('id="urologic-detection"')
    assert "href='#condition-detection'" in html and "href='#urologic-detection'" in html
    assert html.count('id="urologic-detection"') == 1 and html.count('id="condition-detection"') == 1
    # the urologic conditions never leak into the original section, nor the original ones into the new section
    orig = html[html.index('id="condition-detection"'):html.index('id="urologic-detection"')]
    assert 'id="cond-uro_' not in orig and 'id="cond-brca1"' not in _urologic_section(html)


def test_a_screen_without_a_urologic_condition_adds_no_urologic_section_and_no_link(tmp_path):
    html = _page(_run(_vcf(tmp_path, [_block("BRCA1")])))
    assert 'id="urologic-detection"' not in html and "#urologic-detection" not in html
    assert _page(None).count("urologic-detection") == 0


def test_an_unavailable_screen_renders_a_not_run_block_for_the_urologic_section_too():
    res = {"available": False, "reason": "This section needs GRCh38 coordinates and the file's build was read as 'grch37'.", "negative_note": "n",
           "assay_scope": "UNKNOWN", "assay_scope_note": ""}
    html = _page(res)
    t = _text(_urologic_section(html))
    assert "Not run." in t and "GRCh38" in t and "No pathogenic" not in t


def test_the_writer_filter_leaves_the_meaning_of_the_urologic_section_alone(tmp_path):
    from report.reader_text import reader_text
    genes = sorted({c.genes[0] for c in URO.values()})
    sec = _urologic_section(_page(_run(_vcf(tmp_path, [_block(g) for g in genes]), section="all")))
    after = reader_text(sec)
    assert _text(after) == _text(sec)                                              # the section needs no rewording: it already speaks in reader words
    assert after.count("data-status=") == sec.count("data-status=")


def test_html_special_characters_in_the_urologic_data_are_escaped(tmp_path):
    genes = sorted({c.genes[0] for c in URO.values()})
    res = _run(_vcf(tmp_path, [_block(g) for g in genes]), section="all")
    cid = next(iter(URO))
    res["conditions"][cid]["name"] = "X <b>bold</b>"
    res["conditions"][cid]["headline"] = "<script>alert(1)</script>"
    html = build_urologic_detection_html(res)
    assert "<script>alert(1)</script>" not in html and "&lt;b&gt;" in html and "&lt;script&gt;" in html


# ── a result that is not a negative still says when coverage was thin ───────────────────────────────────────────────────────────
def _carrier_file(tmp_path, mindp: int):
    import json
    obj = json.loads((U.READINGS_DIR / "uro_cyp7b1.json").read_text(encoding="utf-8"))
    counted, _left = U.split_filter(obj)
    a = counted[0]
    m = detect.load_model("CYP7B1")
    lo, hi = m.span_g()
    lines = [f"chr{a['chrom']}\t{a['pos']}\t.\t{a['ref']}\t{a['alt']}\t50\tPASS\t.\tGT:DP:GQ\t0/1:40:99\n",
             f"chr{m.chrom}\t{lo}\t.\tN\t<*>\t.\t.\tEND={hi};MinDP={mindp}\tGT:DP:GQ\t0/0:{mindp}:60\n"]
    return _vcf(tmp_path, lines)


def test_a_carrier_result_in_a_thinly_covered_gene_says_another_variant_could_have_been_missed(tmp_path):
    thin = _run(_carrier_file(tmp_path, 3), conditions=["uro_cyp7b1"], section="urologic")["conditions"]["uro_cyp7b1"]
    assert thin["status"] == "carrier_detected" and "another variant in the uncovered part" in thin["coverage_note"] and "CYP7B1 0%" in thin["coverage_note"]
    d = tmp_path / "good"
    d.mkdir()
    good = _run(_carrier_file(d, 40), conditions=["uro_cyp7b1"], section="urologic")["conditions"]["uro_cyp7b1"]
    assert good["status"] == "carrier_detected" and "coverage_note" not in good


def test_a_negative_carries_its_own_not_fully_assessed_wording_not_the_coverage_note(tmp_path):
    out = _run(_vcf(tmp_path, [_block("HPSE2", mindp=3)]), conditions=["uro_hpse2"])["conditions"]["uro_hpse2"]
    assert out["status"] == "not_assessed" and "coverage_note" not in out


def test_the_coverage_note_reaches_the_page_and_the_original_conditions_never_have_one(tmp_path):
    res = _run(_carrier_file(tmp_path, 3), section="all")
    html = build_urologic_detection_html(res)
    assert 'class="gd-coverage"' in html and "could have been missed" in _text(html)
    assert not [cid for cid, c in res["conditions"].items() if not cid.startswith("uro_") and "coverage_note" in c]
    assert 'class="gd-coverage"' not in build_gene_detection_html(res)
