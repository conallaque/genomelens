# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Keratoconus and brittle cornea syndrome: the person's assessment (2026-10-13; owner: "fullly upgrade this", "for indiividual wgs as well",
"give risk assesment for if a person is impacted").

* ZNF469 / PRDM5 are recessive (brittle cornea syndrome 1 / 2, GenCC Definitive): two copies read as affected-consistent, two different
  variants as a possible compound heterozygote, one as a carrier -- never "uncertain inheritance", never a keratoconus risk.
* A 0-star ClinVar "Keratoconus" label stays out of the findings and out of every count, and is listed in the assessment with the reason.
* The assessment reports the polygenic percentile as an absolute lifetime risk, says "not assessable" when the score is withheld, and
  prices nothing.
"""
from __future__ import annotations

import contextlib
import gzip
import io
import pathlib

import pandas as pd
import pytest

from econ import keratoconus_wgs as K
from risk import clinical_variants as CV
from risk.clinical_variants import _classify
from tools.dev.pipeline_source import run_source

ROOT = pathlib.Path(__file__).resolve().parents[2]
BCS1_2STAR = ("16", 88428636, "ATGGGC", "A")       # ZNF469 frameshift, ClinVar P/LP 2 stars, brittle cornea syndrome 1
BCS1_1STAR = ("16", 88428074, "A", "ACCCCC")        # ZNF469, ClinVar Pathogenic 1 star
BCS2_2STAR = ("4", 120754552, "C", "T")             # PRDM5, ClinVar LP 2 stars, brittle cornea syndrome 2
KC1_0STAR = ("16", 88427547, "G", "C")              # ZNF469, ClinVar "Keratoconus 1", 0 stars


def _f(key, gene, cond, zyg, stars=2, sig="Pathogenic", mc="frameshift_variant"):
    c, p, r, a = key
    return {"chrom": c, "pos": p, "ref": r, "alt": a, "gene": gene, "condition": cond, "significance": sig, "stars": stars,
            "vc": "SNV", "is_vus": False, "mc": mc, "zygosity": zyg}


def _cvr(*fs):
    with contextlib.redirect_stdout(io.StringIO()):
        return _classify(list(fs), 1000, "female")


def _pgs(pct=None, status="computed", reason=None):
    res = {"status": status}
    if pct is not None:
        res["percentile"] = pct
    if reason:
        res["reason"] = reason
    return {"available": True, "panels": {"keratoconus": {"result": res}}}


# ── the recessive rule ──────────────────────────────────────────────────────────────────────────────────────────────────
def test_brittle_cornea_genes_are_recessive_not_uncertain():
    assert {"ZNF469", "PRDM5"} <= CV._RECESSIVE_CARRIER_GENES
    assert "ZNF469" not in CV._ACMG_SF_INHERITANCE and "PRDM5" not in CV._ACMG_SF_INHERITANCE     # not ACMG secondary findings
    hom = _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "homozygous"))
    assert hom["buckets"]["affected"] and not hom["buckets"]["uncertain_inheritance"]
    assert hom["findings"][0]["inheritance"] == "AR" and hom["findings"][0]["acmg_secondary"] is False
    het = _cvr(_f(BCS2_2STAR, "PRDM5", "Brittle cornea syndrome 2", "heterozygous"))
    assert het["buckets"]["carrier"] and het["n_carrier"] == 1 and het["n_affected"] == 0
    two = _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "heterozygous"),
               _f(BCS1_1STAR, "ZNF469", "Brittle cornea syndrome 1", "heterozygous", stars=1))
    assert len(two["buckets"]["possible_compound_het"]) == 2


def test_a_zero_star_keratoconus_label_is_listed_not_reported():
    r = _cvr(_f(KC1_0STAR, "ZNF469", "Keratoconus 1", "heterozygous", stars=0, mc="missense_variant"))
    assert r["n_plp"] == 0 and r["findings"] == [] and r["n_excluded_0star"] == 1
    assert [(z["gene"], z["pos"]) for z in r["zero_star_noted"]] == [("ZNF469", 88427547)]
    # a 0-star call in a gene outside the cornea list is counted but not listed
    other = _cvr(_f(("1", 100, "C", "T"), "FOO", "Something", "heterozygous", stars=0))
    assert other["n_excluded_0star"] == 1 and other["zero_star_noted"] == []
    # nor is a 0-star call in a listed gene whose ClinVar condition is not corneal (SOD1: ALS)
    als = _cvr(_f(("21", 31659666, "C", "T"), "SOD1", "Amyotrophic lateral sclerosis type 1", "heterozygous", stars=0))
    assert als["n_excluded_0star"] == 1 and als["zero_star_noted"] == []
    assert K.person_assessment(_pgs(50.0), als, age=30)["zero_star_noted"] == []


def test_the_couple_screen_gene_union_now_includes_znf469():
    """tools/couple_screen.py screens the carrier panel's AR genes plus _RECESSIVE_CARRIER_GENES: ZNF469 is new there (PRDM5 was already
    an AR gene of the carrier panel)."""
    from tools import couple_screen as C
    genes = ({g for g, v in C._carrier_panel().items() if v.get("inheritance_panel") in ("AR", "XL")} | set(CV._RECESSIVE_CARRIER_GENES))
    assert {"ZNF469", "PRDM5"} <= genes


# ── the person's assessment ─────────────────────────────────────────────────────────────────────────────────────────────
def test_two_copies_are_brittle_cornea_syndrome_not_keratoconus_risk():
    a = K.person_assessment(_pgs(50.0), _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "homozygous")), age=12)
    assert a["level"] == "affected_consistent" and a["brittle_cornea"]["state"] == "affected_consistent"
    assert "brittle cornea syndrome 1" in a["headline"] and "OMIM:229200" in a["headline"] and "not a keratoconus risk" in a["headline"]
    assert any("polycarbonate" in x and "23642083" in x for x in a["brittle_cornea"]["actions"])
    assert a["priced"] is False


def test_two_different_variants_are_possibly_affected_with_phase_unknown():
    a = K.person_assessment(_pgs(50.0), _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "heterozygous"),
                                             _f(BCS1_1STAR, "ZNF469", "Brittle cornea syndrome 1", "heterozygous", stars=1)), age=30)
    assert a["level"] == "possibly_affected" and "phase is unknown" in a["headline"] and a["brittle_cornea"]["actions"]


def test_a_carrier_is_told_so_beside_the_polygenic_result():
    a = K.person_assessment(_pgs(50.0), _cvr(_f(BCS2_2STAR, "PRDM5", "Brittle cornea syndrome 2", "heterozygous")), age=30)
    assert a["level"] == "not_elevated" and a["brittle_cornea"]["state"] == "carrier" and "actions" not in a["brittle_cornea"]
    assert "carrier of brittle cornea syndrome 2" in a["headline"] and "GenCC Limited" in a["headline"]


def test_a_high_score_gives_its_absolute_lifetime_risk_and_the_window():
    a = K.person_assessment(_pgs(97.0), _cvr(), age=25)
    pg = a["polygenic"]
    r = K.risk_at_percentile(97.0)
    assert a["level"] == "elevated_risk" and pg["tier"] == "top 5%" and pg["one_in"] == round(r["one_in"])
    assert pg["lifetime_risk"] == round(r["lifetime_risk"], 5) and pg["lifetime_risk"] < 0.01
    assert pg["unaffected_share"] > 0.99 and "never develop keratoconus" in a["headline"]
    assert pg["window_open"] and "92025" in pg["window_note"]
    assert a["brittle_cornea"]["state"] == "none_found"


def test_past_the_window_a_result_no_longer_changes_screening():
    pg = K.person_assessment(_pgs(99.5), _cvr(), age=55)["polygenic"]
    assert pg["window_open"] is False and "no longer" in pg["window_note"]


@pytest.mark.parametrize("pgs", [None, _pgs(status="insufficient_data", reason="Only 50% of the 36 scoring-file loci could be read"),
                                 _pgs(status="not_downloaded", reason="Scoring file not found")])
def test_a_withheld_or_absent_score_is_not_assessable_never_average(pgs):
    a = K.person_assessment(pgs, _cvr(), age=30)
    assert a["level"] == "not_assessable" and a["polygenic"]["state"] == "not_assessable"
    assert "could not be assessed" in a["headline"] and "average" not in a["headline"]


def test_no_variant_screen_means_brittle_cornea_was_not_assessed():
    a = K.person_assessment(_pgs(50.0), None, age=30)
    assert a["brittle_cornea"]["state"] == "not_screened"


def test_a_zero_star_label_is_explained_in_the_assessment():
    a = K.person_assessment(_pgs(50.0), _cvr(_f(KC1_0STAR, "ZNF469", "Keratoconus 1", "heterozygous", stars=0)), age=30)
    z = a["zero_star_noted"]
    assert len(z) == 1 and "0 review stars" in z[0]["why_not_reported"] and "29228253" in z[0]["why_not_reported"]
    assert a["brittle_cornea"]["state"] == "none_found"


def test_the_html_block_carries_the_assessment():
    from report.renderers import build_keratoconus_html
    assert build_keratoconus_html(None) == ""
    a = K.person_assessment(_pgs(97.0), _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "homozygous"),
                                             _f(KC1_0STAR, "ZNF469", "Keratoconus 1", "heterozygous", stars=0)), age=20)
    h = build_keratoconus_html(a)
    assert 'id="keratoconus"' in h and "brittle cornea syndrome 1" in h and "97th percentile" in h
    assert "Seen, not reported as a risk" in h and "What a genome cannot say" in h and "polycarbonate" in h


def test_the_pipeline_builds_renders_and_saves_the_assessment():
    src = run_source()
    assert "person_assessment" in src and "keratoconus_assessment=keratoconus_assessment" in src
    assert 'writer_id="pipeline.keratoconus"' in src and '"keratoconus.json"' in src


# ── the whole path: nothing new is priced or excluded ───────────────────────────────────────────────────────────────────
def _ledger(variants, age, monkeypatch=None, without=False):
    from econ import health_economics as he, value_of_information as voi
    if without:
        monkeypatch.setattr(CV, "_RECESSIVE_CARRIER_GENES", CV._RECESSIVE_CARRIER_GENES - {"ZNF469", "PRDM5"})
    person = {"sex": "female", "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([dict(v) for v in variants], 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
    if without:
        monkeypatch.undo()
    mt = r.get("modeled_total") or {}
    pick = lambda xs: sorted(str((d.get("decision"), d.get("label"))) for d in xs or ())
    return {"decisions": pick(mt.get("decisions")), "conditional": pick(mt.get("conditional")),
            "excluded": sorted(str(e.get("label")) for e in mt.get("excluded") or ()), "total": mt.get("total"),
            "repro_unresolved": sorted(str(x.get("gene")) for x in mt.get("reproductive_unresolved") or ())}


#: a priced companion finding, so the modeled total exists in both runs and a change would show (CF F508del / G542X, priced for a child)
_PRICED = [_f(("7", 117559590, "ATCT", "A"), "CFTR", "Cystic_fibrosis", "heterozygous", stars=3, mc="inframe_deletion"),
           _f(("7", 117587778, "G", "T"), "CFTR", "Cystic_fibrosis", "heterozygous", stars=3, mc="nonsense")]


@pytest.mark.parametrize("zyg", ["homozygous", "heterozygous"])
@pytest.mark.parametrize("age", [0.0, 35.0])
def test_the_recessive_rule_prices_nothing_new(zyg, age, monkeypatch):
    if age == 0.0:      # the companion finding is priced for a newborn, so the comparison has a modeled total to change
        assert _ledger(_PRICED, age)["decisions"], "the companion finding should be priced"
    for key, gene, cond in ((BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1"), (BCS2_2STAR, "PRDM5", "Brittle cornea syndrome 2")):
        v = _PRICED + [_f(key, gene, cond, zyg)]
        before = _ledger(v, age, monkeypatch, without=True)
        after = _ledger(v, age)
        assert after["decisions"] == before["decisions"] and after["conditional"] == before["conditional"], (gene, zyg, age)
        assert after["total"] == before["total"], (gene, zyg, age)
        assert set(after["excluded"]) <= set(before["excluded"]), (gene, zyg, age, set(after["excluded"]) - set(before["excluded"]))
        assert not any(gene in d for d in after["decisions"] + after["conditional"])
        # the one intended side effect: a ZNF469 CARRIER now raises partner carrier testing, which is NOT_ASSESSABLE because the published
        # carrier-frequency panel (data/econ/carrier_frequency_gnomad4.json, Gruzin 2025) has no ZNF469 row; PRDM5 has one, so it does not
        expect = ["ZNF469"] if (gene == "ZNF469" and zyg == "heterozygous") else []
        assert [g for g in after["repro_unresolved"] if g not in before["repro_unresolved"]] == expect, (gene, zyg, age)


# ── individual WGS: a genome VCF through the real scorer and the real ClinVar screen ───────────────────────────────────────
_SCORE = ROOT / "reference" / "pgs_scores" / "PGS002292_hmPOS_GRCh38.txt.gz"
_TABLE = ROOT / "reference" / "clinvar" / "clinvar_plp_grch38.tsv.gz"


@pytest.mark.skipif(not (_SCORE.exists() and _TABLE.exists()),
                    reason="needs the approved PGS002292 scoring file and the distilled ClinVar table (reference/, never in git)")
def test_an_individual_genome_vcf_gets_the_full_assessment(tmp_path, monkeypatch):
    from risk import pgs_catalog as P
    vs = [v for v in P.parse_pgs_scoring_file(_SCORE) if v.get("pos")]
    assert len(vs) == 36
    recs = [(str(v["chrom"]), int(v["pos"]), v["other_allele"], v["effect_allele"], "0/1") for v in vs]
    recs += [(BCS1_2STAR[0], BCS1_2STAR[1], BCS1_2STAR[2], BCS1_2STAR[3], "1/1"),
             (KC1_0STAR[0], KC1_0STAR[1], KC1_0STAR[2], KC1_0STAR[3], "0/1")]
    order = {str(c): i for i, c in enumerate(list(range(1, 23)) + ["X", "Y"])}
    recs.sort(key=lambda r: (order.get(r[0], 99), r[1]))
    vcf = tmp_path / "genome.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        for c in sorted({r[0] for r in recs}, key=lambda c: order.get(c, 99)):
            fh.write(f"##contig=<ID=chr{c}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for c, p, ref, alt, gt in recs:
            fh.write(f"chr{c}\t{p}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{gt}\n")
    monkeypatch.setattr(P, "CONDITIONS", {"keratoconus": P.CONDITIONS["keratoconus"]})
    with contextlib.redirect_stdout(io.StringIO()):
        epgs = P.analyze_expanded_pgs(pd.DataFrame(), vcf_path=str(vcf), build="GRCh38")
        cvr = CV.analyze_clinical_variants(str(vcf), "grch38")      # the build key the pipeline passes
    kc = epgs["panels"]["keratoconus"]["result"]
    assert kc["status"] == "computed" and epgs["panels"]["keratoconus"]["scoring_path"] == "coordinate"
    assert cvr["available"], cvr.get("reason")
    a = K.person_assessment(epgs, cvr, age=19)
    assert a["level"] == "affected_consistent" and a["polygenic"]["state"] == "assessed"
    assert [(z["gene"], z["pos"]) for z in a["zero_star_noted"]] == [("ZNF469", 88427547)]
    from report.renderers import build_keratoconus_html
    h = build_keratoconus_html(a)
    assert "brittle cornea syndrome 1" in h and "Polygenic keratoconus risk:" in h and "th percentile" in h


# ── inheritance modes for the other disorders with corneal ectasia (2026-10-13; owner: "add inheritance modes for those genes") ───
_TNXB_DEL = ("ACCTCTTGCCCCGGGTCCCAGTCCATCTCACCCGTGGTGAGGAAGCCTGTGAGAGGCTCACTCTCCTCAAAGCCTCGGACCGAGACCACGGTCACCTCATAGCGAGCGCCTGGGATCAGCC")
#: one real ClinVar P/LP variant per gene from the engine table (clinvar-20260928), with its stars
_ECTASIA = {
    "MIR184": (("15", 79209844, "C", "T"), "EDICT syndrome", 1, "Likely_pathogenic", "non-coding_transcript_variant"),
    "COL5A1": (("9", 134690998, "C", "T"), "Ehlers-Danlos syndrome, classic type, 1", 2, "Pathogenic/Likely_pathogenic", "nonsense"),
    "COL5A2": (("2", 189062865, "C", "T"), "Ehlers-Danlos syndrome, classic type", 2, "Pathogenic", "synonymous_variant"),
    "COL1A1": (("17", 50185506, "A", "G"), "Osteogenesis imperfecta type I", 2, "Pathogenic", "missense_variant"),
    "TNXB": (("6", 32043718, _TNXB_DEL, "A"), "not provided", 2, "Pathogenic/Likely_pathogenic", "splice_donor_variant"),
    "AIPL1": (("17", 6425603, "GCT", "G"), "AIPL1-related retinopathy", 3, "Pathogenic", "frameshift_variant"),
    "WNT1": (("12", 48978716, "G", "GC"), "not provided", 2, "Pathogenic/Likely_pathogenic", "frameshift_variant"),
}
#: expected category (heterozygous, homozygous)
_EXPECT = {"MIR184": ("dominant_risk", "dominant_risk"), "COL5A1": ("dominant_risk", "dominant_risk"),
           "COL5A2": ("dominant_risk", "dominant_risk"), "COL1A1": ("dominant_risk", "dominant_risk"),
           "TNXB": ("carrier", "affected"), "AIPL1": ("dominant_risk", "affected"), "WNT1": ("dominant_risk", "affected")}


def _ev(gene, zyg):
    key, cond, stars, sig, mc = _ECTASIA[gene]
    return _f(key, gene, cond, zyg, stars=stars, sig=sig, mc=mc)


@pytest.mark.parametrize("gene", sorted(_ECTASIA))
def test_each_ectasia_gene_has_its_inheritance_mode(gene):
    for zyg, want in zip(("heterozygous", "homozygous"), _EXPECT[gene]):
        f = _cvr(_ev(gene, zyg))["findings"][0]
        assert f["category"] == want, (gene, zyg, f["category"])
        assert f["acmg_secondary"] is False and f["category"] != "uncertain_inheritance"
    assert gene not in CV._ACMG_SF_INHERITANCE


def test_a_dual_mode_heterozygote_is_not_called_typically_unaffected():
    for gene, disorder in (("AIPL1", "semidominant AIPL1-related retinopathy"), ("WNT1", "idiopathic juvenile osteoporosis")):
        f = _cvr(_ev(gene, "heterozygous"))["findings"][0]
        assert f["inheritance"] == "AR/AD" and disorder in f["interpretation"] and "typically unaffected" not in f["interpretation"]


def test_the_assessment_lists_them_as_their_own_condition():
    a = K.person_assessment(_pgs(50.0), _cvr(_ev("AIPL1", "homozygous"), _ev("COL5A1", "heterozygous")), age=10)
    got = {o["gene"]: o for o in a["other_cornea_findings"]}
    assert {"AIPL1", "COL5A1"} <= set(got) and "8195961" in got["AIPL1"]["source"] and got["AIPL1"]["bucket"] == "affected"
    assert a["brittle_cornea"]["state"] == "none_found" and a["level"] == "not_elevated"     # never a keratoconus risk


@pytest.mark.parametrize("gene", sorted(_ECTASIA))
@pytest.mark.parametrize("zyg", ["heterozygous", "homozygous"])
@pytest.mark.parametrize("age", [0.0, 35.0])
def test_the_new_modes_price_and_exclude_nothing_new(gene, zyg, age, monkeypatch):
    """Whole path, before (the 2026-10-13 sets removed) and after: only the category moves."""
    def run(before):
        if before:
            monkeypatch.setattr(CV, "_RECESSIVE_CARRIER_GENES", CV._RECESSIVE_CARRIER_GENES - {"TNXB", "AIPL1", "WNT1"})
            monkeypatch.setattr(CV, "_CURATED_DOMINANT", frozenset())
            monkeypatch.setattr(CV, "_DUAL_MODE", {})
        out = _ledger(_PRICED + [_ev(gene, zyg)], age)
        monkeypatch.undo()
        return out
    before, after = run(True), run(False)
    assert after == before, (gene, zyg, age)
