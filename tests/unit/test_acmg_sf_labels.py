# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The screen reads the ACMG SF v3.3 list: its gene map, its buckets and the rules it can check follow the list (route 02, lane B, B7 and B7b).

B7 (2026-11-23) made the "ACMG secondary finding" label follow v3.3; B7b (same day) made the buckets follow it too, on the coordinator's
condition that no value moves (tests/unit/test_acmg_bucket_values.py holds that). Source of the per-gene facts: Table 1 of the v3.3 policy
statement (PMID 40568962), recorded in risk/acmg_sf.py. SYNTHETIC findings only.
"""
from __future__ import annotations

import copy
from collections import Counter

import pytest

from econ.research import acmg_secondary_findings as A
from risk import acmg_sf as S
from risk.clinical_variants import _ACMG_SF_INHERITANCE, _classify

C282Y_37, C282Y_38 = ("6", 26093141, "G", "A"), ("6", 26092913, "G", "A")


def _f(gene, i=1, zygosity="heterozygous", mc="frameshift_variant", key=None):
    chrom, pos, ref, alt = key or ("13", 1000 + i, "A", "G")
    return dict(chrom=chrom, pos=pos, ref=ref, alt=alt, gene=gene, condition="x", significance="Pathogenic", stars=2,
                vc="single_nucleotide_variant", is_vus=False, mc=mc, zygosity=zygosity)


def _one(gene, zygosity="heterozygous", sex=None, **kw):
    return _classify([_f(gene, zygosity=zygosity, **kw)], 0, sex)["findings"][0]


def _bucket(r):
    return {f["gene"]: f["category"] for f in r["findings"]}


# ── the list and the screen's gene map are one ───────────────────────────────────────────────────────────────────────────────────
def test_the_screens_gene_map_is_the_list():
    assert set(_ACMG_SF_INHERITANCE) == set(S.genes())
    rec = A.reconcile_with(_ACMG_SF_INHERITANCE)
    assert rec["aligned"] and rec["downstream"] == 84, rec
    assert _ACMG_SF_INHERITANCE["LDLR"] == "AD" and S.INHERITANCE["LDLR"] == "SD"          # semidominant, placed with the dominant genes


def test_table_1_inheritance_is_recorded_for_every_gene():
    assert set(S.INHERITANCE) == set(S.genes())
    assert Counter(S.INHERITANCE.values()) == {"AD": 71, "AR": 9, "XL": 3, "SD": 1}
    assert {g for g, c in S.INHERITANCE.items() if c == "AR"} == {"ATP7B", "BTD", "CASQ2", "CYP27A1", "GAA", "HFE", "MUTYH", "RPE65", "TRDN"}
    assert {g for g, c in S.INHERITANCE.items() if c == "XL"} == {"ABCD1", "GLA", "OTC"}
    assert set(S.BIALLELIC) == {"ATP7B", "BTD", "CASQ2", "CYP27A1", "GAA", "MUTYH", "RPE65", "TRDN"}      # two variants; HFE is narrower still
    assert S.inheritance("pln") == "AD" and S.inheritance("CDH1") is None


def test_the_sources_are_recorded():
    pol, cg = S.SOURCES["policy_statement"], S.SOURCES["clingen_notes"]
    assert pol["pmid"] == S.PMID == "40568962" and pol["pmc"] == "PMC12318660" and pol["table"] == "Table 1"
    assert cg["symbols"] == len(S.genes()) == 84 and len(cg["sha256"]) == 64 and cg["license"].startswith("CC0")
    assert set(S.UNCHECKED_RULES) <= set(S.genes())
    assert set(S.HFE_C282Y) == {C282Y_37, C282Y_38}


# ── the label ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_label_reconciles_with_the_current_list_exactly():
    r = _classify([_f(g, i) for i, g in enumerate([*sorted(S.genes()), "CDH1", "EPCAM"])], 0, None)
    labeled = {f["gene"] for f in r["findings"] if f["acmg_secondary"]}
    assert A.reconcile_with(labeled)["aligned"]
    assert all(f["acmg_sf_version"] == "3.3" for f in r["findings"])
    assert r["acmg_sf"]["genes_on_list"] == 84 and r["acmg_sf"]["findings_on_list"] == 84 and r["acmg_sf"]["pmid"] == S.PMID


# ── the buckets follow the list ──────────────────────────────────────────────────────────────────────────────────────────────────
def test_findings_sit_in_the_bucket_the_list_gives_them():
    genes = ["BRCA1", "RB1", "MEN1", "SDHC", "ACVRL1", "ENG", "HNF1A", "TTR", "CACNA1S", "FLNC", "PLN", "CALM1", "GLA", "OTC", "MUTYH",
             "BTD", "GAA", "HFE"]
    r = _classify([_f(g, i) for i, g in enumerate(genes)], 0, None)
    cat = _bucket(r)
    assert {g for g, c in cat.items() if c == "actionable"} == {"BRCA1", "RB1", "MEN1", "SDHC", "ACVRL1", "ENG", "HNF1A", "TTR", "CACNA1S",
                                                                 "FLNC", "PLN", "CALM1", "GLA", "OTC"}
    assert {g for g, c in cat.items() if c == "carrier"} == {"MUTYH", "BTD", "GAA", "HFE"}              # one allele of a recessive gene
    assert r["n_actionable"] == 14 and r["n_carrier"] == 4


def test_cdh1_and_epcam_leave_the_actionable_bucket_and_are_not_hidden():
    r = _classify([_f(g, i) for i, g in enumerate(("BRCA1", "CDH1", "EPCAM"))], 0, None)
    cat = _bucket(r)
    assert cat["BRCA1"] == "actionable" and cat["CDH1"] == cat["EPCAM"] == "dominant_risk"
    assert r["n_actionable"] == 1 and r["n_plp"] == 3                          # still P/LP findings, still counted as findings
    assert {f["gene"] for f in r["buckets"]["dominant_risk"]} == {"CDH1", "EPCAM"}
    for f in r["findings"]:
        if f["gene"] in ("CDH1", "EPCAM"):
            assert f["acmg_secondary"] is False and f["acmg_sf_reportable"] is False
            assert "not on the ACMG SF v3.3 list" in f["acmg_sf_note"] and "dominant-gene risk variant" in f["acmg_sf_note"]
    assert [d["gene"] for d in r["acmg_sf"]["off_the_list"]] == ["CDH1", "EPCAM"]


# ── the rules the screen can check ───────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("gene", sorted(S.BIALLELIC))
def test_a_gene_the_list_reports_only_with_two_variants(gene):
    one = _one(gene)
    assert one["category"] == "carrier" and one["acmg_sf_reportable"] is False
    assert "two pathogenic or likely pathogenic" in one["acmg_sf_note"]
    hom = _one(gene, "homozygous")
    assert hom["category"] == "affected" and hom["acmg_sf_reportable"] in (True, None)
    two = _classify([_f(gene, 1), _f(gene, 2)], 0, None)["findings"]
    assert {f["category"] for f in two} == {"possible_compound_het"} and all(f["acmg_sf_reportable"] in (True, None) for f in two)


@pytest.mark.parametrize("key", [C282Y_37, C282Y_38])
def test_hfe_is_reported_only_for_a_c282y_homozygote(key):
    hom = _one("HFE", "homozygous", key=key)
    assert hom["category"] == "affected" and hom["acmg_sf_reportable"] is True and "acmg_sf_note" not in hom
    het = _one("HFE", "heterozygous", key=key)
    assert het["category"] == "carrier" and het["acmg_sf_reportable"] is False and "p.C282Y homozygotes" in het["acmg_sf_note"]
    other = _one("HFE", "homozygous", key=("6", 26091268, "AG", "A"))
    assert other["category"] == "affected" and other["acmg_sf_reportable"] is False


def test_ttn_is_reported_only_when_truncating():
    for mc in ("frameshift_variant", "nonsense", "splice_donor_variant,intron_variant", "stop_gained"):
        f = _one("TTN", mc=mc)
        assert f["category"] == "actionable" and f["acmg_sf_reportable"] is None and "percent-spliced-in" in f["acmg_sf_note"], mc
    for mc in ("missense_variant", "synonymous_variant", ""):
        f = _one("TTN", mc=mc)
        assert f["category"] == "dominant_risk" and f["acmg_sf_reportable"] is False and "does not record this one as truncating" in f["acmg_sf_note"], mc
    assert S.is_truncating("frameshift_variant,non-coding_transcript_variant") and not S.is_truncating(None)


@pytest.mark.parametrize(("sex", "zygosity", "bucket", "reported"), [
    ("male", "hemizygous", "actionable", True), ("male", "homozygous", "actionable", True),
    ("male", "heterozygous", "xlinked", False), ("female", "homozygous", "actionable", True),
    ("female", "heterozygous", "xlinked", False), (None, "heterozygous", "xlinked", False), (None, "hemizygous", "actionable", True)])
def test_abcd1_is_not_reported_as_a_single_heterozygous_variant(sex, zygosity, bucket, reported):
    f = _one("ABCD1", zygosity, sex)
    assert f["category"] == bucket and f["acmg_sf_reportable"] is reported
    assert ("acmg_sf_note" in f) is (not reported)
    if not reported:
        assert "single heterozygous" in f["acmg_sf_note"] and f["interpretation"]


def test_two_heterozygous_abcd1_variants_in_a_woman_are_reported():
    two = _classify([_f("ABCD1", 1), _f("ABCD1", 2)], 0, "female")["findings"]
    assert {f["category"] for f in two} == {"actionable"} and all(f["acmg_sf_reportable"] is True for f in two)
    man = _classify([_f("ABCD1", 1), _f("ABCD1", 2)], 0, "male")["findings"]
    assert {f["category"] for f in man} == {"xlinked"}                          # two heterozygous calls in a man are a calling artifact


@pytest.mark.parametrize("gene", ["GLA", "OTC"])
def test_heterozygous_women_are_reported_for_fabry_and_otc(gene):
    f = _one(gene, "heterozygous", "female")
    assert f["category"] == "actionable" and f["acmg_sf_reportable"] is True and "acmg_sf_note" not in f


# ── the rules the screen cannot check are said, not hidden ───────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("gene", sorted(set(S.UNCHECKED_RULES) - {"TTN", "TRDN"}))
def test_a_narrowing_the_screen_cannot_check_is_stated_on_the_finding(gene):
    f = _one(gene)
    assert f["category"] == "actionable" and f["acmg_sf_reportable"] is None
    assert S.UNCHECKED_RULES[gene] in f["acmg_sf_note"] and "the screen does not check that" in f["acmg_sf_note"]


def test_the_summary_counts_what_the_list_reports():
    r = _classify([_f(g, i) for i, g in enumerate(("BRCA1", "RYR1", "BTD", "TTN", "CDH1"))], 0, None)
    s = r["acmg_sf"]
    assert s["findings_on_list"] == 4 and s["reportable"] == 1 and s["reportable_unchecked_rule"] == 2   # BRCA1; RYR1 and the truncating TTN
    assert [d["gene"] for d in s["not_reportable"]] == ["BTD"] and [d["gene"] for d in s["off_the_list"]] == ["CDH1"]


# ── no value follows a label, and there is one copy of the list ──────────────────────────────────────────────────────────────────
def test_the_label_moves_no_value():
    from econ.totals.health_economics import _clinical_variant_findings
    r = _classify([_f(g, i) for i, g in enumerate(("BRCA1", "CDH1", "RB1", "LDLR", "TTN"))], 0, None)
    flipped = copy.deepcopy(r)
    for f in flipped["findings"]:
        f["acmg_secondary"] = not f["acmg_secondary"]
        f.pop("acmg_sf_note", None)
        f["acmg_sf_reportable"] = not f.get("acmg_sf_reportable")
    assert _clinical_variant_findings(r, observed_age=45, sex="female") == \
        _clinical_variant_findings(flipped, observed_age=45, sex="female")


def test_there_is_one_copy_of_the_list():
    assert A.GENES_BY_SECTION is S.GENES_BY_SECTION and A.genes() == S.genes() and A.VERSION == S.VERSION
    assert S.is_on_current_list("pln") and not S.is_on_current_list("CDH1")
    assert S.COVERED_BEFORE_V33 - set(S.genes()) == {"CDH1", "EPCAM"} and len(set(S.genes()) - S.COVERED_BEFORE_V33) == 38
