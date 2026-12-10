# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The allergy section through the real parse path, on the committed synthetic gVCFs (SYNTHETIC - NOT A REAL PERSON).

Built by `python3 -m tools.make_synthetic_allergy_wgs`; tests/fixtures/synthetic/allergy_wgs/expected.json records what each file holds.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from report.allergy_section import build_allergy_html
from risk import allergy_genetics as A

FIX = Path(__file__).resolve().parents[1] / "fixtures" / "synthetic" / "allergy_wgs"
EXPECTED = json.loads((FIX / "expected.json").read_text()) if (FIX / "expected.json").exists() else {}

pytestmark = pytest.mark.skipif(not EXPECTED, reason="allergy fixtures not built (python3 -m tools.make_synthetic_allergy_wgs)")

#: the rare-variant entries the carrier fixture must report: every tier 1/2 position-read entry that is not a common GWAS allele and has an effect
#: allele other than the reference base (pinned, so a curation change that adds or drops one is seen)
CARRIER_FINDINGS = {
    "cyp2c9_phenytoin_scar_susceptibility", "f12_hereditary_angioedema_normal_c1inh", "flg_lof_atopic_dermatitis",
    "flg_lof_atopic_dermatitis_east_asian_alleles", "flg_lof_eczema_associated_asthma", "flg_lof_food_allergy",
    "jak1_gain_of_function_atopy_eosinophilia", "plg_hereditary_angioedema_normal_c1inh",
}


INDELS = {v["rsid"] for e in A.load_registry()["entries"] for v in e["variants"] if v.get("type", "snv") != "snv"}


def _run(variant: str):
    import analyze
    from core import assay, genome_input as gi
    path = FIX / f"SYN-ALG-{variant.upper()}.snp-indel.genome.vcf.gz"
    orig, analyze.log = analyze.log, (lambda *a, **k: None)
    try:
        df = analyze.parse_dna_file(str(path))
    finally:
        analyze.log = orig
    build = gi.detect_build_from_vcf_header(str(path))
    df, _ = gi.enrich_and_profile_vcf(df, str(path), build, log=lambda *a, **k: None)
    assay.stamp(df, assay.WGS)
    gene = A.screen_allergy_genes(str(path), build, inferred_sex="male", assay_scope="WGS", clinvar_table=None, mask=None)
    res = A.analyze_allergy_genetics(df, gene_result=gene, sex="male", build=build, ancestry_groups=["European"], vcf_path=str(path))
    return {x["entry_id"]: x for x in res["entries"]}, res


@pytest.fixture(scope="module")
def runs():
    return {v: _run(v) for v in ("allref", "carrier", "gene-affected", "gene-carrier", "unread")}


def _reportable(entries):
    return {k for k, x in entries.items() if x["reportable_finding"]}


def test_an_all_reference_genome_reports_no_finding(runs):
    entries, res = runs["allref"]
    assert _reportable(entries) == set()
    for k, x in entries.items():
        if x["kind"] == A.KIND_SNV and not x["common_variant"]:
            for l in x["loci"]:
                # an indel under a reference block is never read as absent; a single-base locus under a block is read as reference
                want = (A.STATE_UNRESOLVED if l["rsid"] in INDELS else
                        A.STATE_DETECTED if l["effect_allele"] == l["reference_base"] else A.STATE_NOT_DETECTED)
                assert l["state"] == want, (k, l["rsid"], l["state"], l["why"])
            if any(l["effect_allele"] == l["reference_base"] for l in x["loci"]):
                assert x["tier"] in (3, 4), (k, "a reference-base effect allele would fire for most genomes")
            elif all(l["rsid"] not in INDELS for l in x["loci"]):
                assert x["state"] == A.STATE_NOT_DETECTED and "does not rule out" in x["finding"], k
            else:
                assert x["state"] == A.STATE_UNRESOLVED, k
        if x["kind"] == A.KIND_GENE:
            assert x["state"] == A.STATE_NOT_DETECTED, (k, x["state"], x["why"])
        if x["kind"] in (A.KIND_HLA, A.KIND_CNV, A.KIND_NONE):
            assert x["state"] == A.STATE_NOT_ASSESSABLE, k
    # a common risk allele that IS the reference base is carried twice under a block, and is still not a finding
    il13 = entries["il13_kif3a_5q31_atopic_dermatitis"]
    assert il13["state"] == A.STATE_DETECTED and il13["common_variant"] and not il13["reportable_finding"]
    rs20541 = next(l for l in il13["loci"] if l["rsid"] == "rs20541")
    assert rs20541["copies"] == 2 and rs20541["evidence"] == "reference block"


def test_the_carrier_genome_reports_exactly_the_rare_variant_entries(runs):
    entries, _ = runs["carrier"]
    assert _reportable(entries) == CARRIER_FINDINGS
    for k in CARRIER_FINDINGS:
        assert entries[k]["follow_up"]["warranted"], k


def test_an_indel_is_read_only_from_its_record(runs):
    """FLG 2282del4 is a deletion: called in the carrier file, refused (unresolved) under a reference block in the all-reference file."""
    car = next(l for l in runs["carrier"][0]["flg_lof_atopic_dermatitis"]["loci"] if l["rsid"] == "rs558269137")
    ref = next(l for l in runs["allref"][0]["flg_lof_atopic_dermatitis"]["loci"] if l["rsid"] == "rs558269137")
    assert car["state"] == A.STATE_DETECTED and car["copies"] == 1
    assert ref["state"] == A.STATE_UNRESOLVED


def test_indel_records_match_grch38():
    """The VCF-normalized indel representation (anchor base + deleted bases) must be the reference sequence at that position."""
    fa_path = Path(__file__).resolve().parents[2] / "reference" / "genome" / "GRCh38.fa"
    pysam = pytest.importorskip("pysam")
    if not fa_path.exists():
        pytest.skip("GRCh38.fa not present")
    fa = pysam.FastaFile(str(fa_path))
    for e in A.load_registry()["entries"]:
        for v in e["variants"]:
            if v.get("type", "snv") != "snv":
                ref = fa.fetch(str(v["chrom"]).removeprefix("chr"), v["vcf_pos"] - 1, v["vcf_pos"] - 1 + len(v["vcf_ref"])).upper()
                assert ref == v["vcf_ref"].upper(), (e["entry_id"], v["rsid"], ref, v["vcf_ref"])
                assert v["vcf_alt"][0] == v["vcf_ref"][0], (e["entry_id"], v["rsid"], "an anchored indel shares its first base")


def test_monogenic_conditions_fire_in_the_zygosity_they_need(runs):
    entries, _ = runs["gene-affected"]
    conds = json.loads(A.GENE_CONDITIONS_PATH.read_text())["conditions"]
    none_in_clinvar = {conds[c]["allergy_entry"] for c in EXPECTED["gene-affected"].get("no_qualifying_record", [])}
    assert none_in_clinvar <= {"il6st_hyper_ige_syndrome", "stat6_gain_of_function_severe_allergy"}, none_in_clinvar
    gene = {k: x for k, x in entries.items() if x["kind"] == A.KIND_GENE and k not in none_in_clinvar}
    assert len(gene) == 17 and not none_in_clinvar, (len(gene), none_in_clinvar)
    for k, x in gene.items():
        assert x["state"] == A.STATE_DETECTED and not x["carrier"] and x["reportable_finding"], (k, x["state"], x["why"], x["detail"])


def test_a_recessive_carrier_is_not_a_finding(runs):
    entries, _ = runs["gene-carrier"]
    conds = json.loads(A.GENE_CONDITIONS_PATH.read_text())["conditions"]
    for k, x in entries.items():
        if x["kind"] != A.KIND_GENE:
            continue
        cid = next(c for c, v in conds.items() if v["allergy_entry"] == k)
        if conds[cid]["inheritance"] == "autosomal recessive":
            assert x["state"] == A.STATE_DETECTED and x["carrier"] and not x["reportable_finding"], (k, x["state"])
            assert x["finding"].startswith("Carrier")
        else:
            assert not x["reportable_finding"], k


def test_silence_is_unresolved_never_absent(runs):
    entries, _ = runs["unread"]
    silent = {r for r, v in EXPECTED["unread"]["loci"].items() if v["written"].startswith("silent")}
    assert silent
    for x in entries.values():
        for l in x["loci"]:
            if l["rsid"] in silent:
                assert l["state"] == A.STATE_UNRESOLVED, (x["entry_id"], l["rsid"], l["state"])
        if x["kind"] == A.KIND_GENE:
            assert x["state"] == A.STATE_UNRESOLVED, (x["entry_id"], x["state"])


def test_the_reading_is_deterministic(runs):
    again, _ = _run("carrier")
    assert json.dumps(again, sort_keys=True, default=str) == json.dumps(runs["carrier"][0], sort_keys=True, default=str)


def test_the_rendered_section_carries_the_warnings_and_no_advice_to_self_test(runs):
    for v in ("allref", "carrier", "gene-affected"):
        html = build_allergy_html(runs[v][1])
        for w in A.MANDATORY_WARNINGS:
            assert w.replace("'", "&#x27;") in html
        assert not A.unsupervised_advice(html)
        assert not A._REASSURING.search(html), v
