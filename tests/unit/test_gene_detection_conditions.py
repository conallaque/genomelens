# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The shipped conditions (data/gene_detection/conditions.json) on SYNTHETIC genotypes -- NOT A REAL PERSON.

Each case builds a one-sample VCF from variants taken out of the vendored ClinVar snapshots (so the coordinates are the snapshot's own, not typed here) and
checks which genotype reading fires. The readings and their sources live in conditions.json; this file checks that the engine reaches them.
"""
from __future__ import annotations

import pytest

from risk.gene_detection import analyze_gene_detection, load_registry
from risk.gene_detection.clinvar_snapshot import load_snapshot

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
REG = load_registry()


def _find(gene: str, name: str):
    hits = [r for r in load_snapshot(gene).records() if r.title.split(":", 1)[-1].startswith(name + " ") or r.title.endswith(":" + name)]
    assert hits, f"{gene} {name} not in the vendored snapshot"
    return hits[0]


def _vcf(tmp_path, *calls):
    """calls: (record, genotype)"""
    lines = []
    for rec, gt in sorted(calls, key=lambda c: (c[0].chrom, c[0].pos)):
        chrom = rec.chrom if rec.chrom.startswith("chr") else "chr" + rec.chrom
        lines.append(f"{chrom}\t{rec.pos}\t.\t{rec.ref}\t{rec.alt}\t50\tPASS\t.\tGT:AD:DP:GQ\t{gt}:20,20:40:99\n")
    p = tmp_path / "s.vcf"
    p.write_text(HDR + "".join(lines))
    return str(p)


def _run(vcf, cond, sex):
    return analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex=sex, clinvar_table=None, mask=None, conditions=[cond])["conditions"][cond]


def _ids(c):
    return [f["id"] for f in c["genotype_findings"]]


def test_every_condition_names_only_genes_the_registry_has_a_model_for():
    for cid, c in REG["conditions"].items():
        for g in c.genes:
            assert g in REG["transcripts"], f"{cid}: gene {g} has no vendored model"


def test_factor_v_leiden_one_copy_two_copies_and_with_prothrombin(tmp_path):
    fvl, f2 = _find("F5", "c.1601G>A"), _find("F2", "c.*97G>A")
    one = _run(_vcf(tmp_path, (fvl, "0/1")), "fvl", "female")
    assert _ids(one) == ["fvl_heterozygous"] and one["status"] == "genotype_detected"
    d = tmp_path / "hom"; d.mkdir()
    assert _ids(_run(_vcf(d, (fvl, "1/1")), "fvl", "female")) == ["fvl_homozygous"]
    e = tmp_path / "cmp"; e.mkdir()
    both = _vcf(e, (fvl, "0/1"), (f2, "0/1"))
    assert _ids(_run(both, "fvl", "female")) == ["fvl_f2_compound"]            # one reading for the pair, not two singles
    assert "fvl_heterozygous" not in _ids(_run(both, "fvl", "female"))
    assert _ids(_run(both, "prothrombin_g20210a", "female")) == []              # the pair is read once, under factor V Leiden


def test_prothrombin_alone_and_an_empty_file(tmp_path):
    f2 = _find("F2", "c.*97G>A")
    c = _run(_vcf(tmp_path, (f2, "0/1")), "prothrombin_g20210a", "male")
    assert len(_ids(c)) == 1 and c["status"] == "genotype_detected" and "homozygous" not in _ids(c)[0]
    blank = tmp_path / "blank"; blank.mkdir()
    other = _find("F5", "c.1601G>A")
    c = _run(_vcf(blank, (other, "0/0")), "prothrombin_g20210a", "male")
    assert c["genotype_findings"] == [] and c["status"] in ("none_detected", "not_assessed")


def test_ttr_v142i_one_and_two_copies(tmp_path):
    rec = _find("TTR", "c.424G>A")
    assert _ids(_run(_vcf(tmp_path, (rec, "0/1")), "ttr_v142i", "male")) == ["ttr_v142i_heterozygous"]
    d = tmp_path / "h"; d.mkdir()
    assert _ids(_run(_vcf(d, (rec, "1/1")), "ttr_v142i", "male")) == ["ttr_v142i_homozygous"]


def test_apol1_g1_g2_combinations(tmp_path):
    g1, g2 = _find("APOL1", "c.1024A>G"), _find("APOL1", "c.1164_1169del")
    one = _run(_vcf(tmp_path, (g1, "0/1")), "apol1_nephropathy", "female")
    assert _ids(one) == ["apol1_one_risk_allele_g1"]
    d = tmp_path / "two"; d.mkdir()
    assert _ids(_run(_vcf(d, (g1, "0/1"), (g2, "0/1")), "apol1_nephropathy", "female")) == ["apol1_two_risk_alleles_g1_g2"]
    e = tmp_path / "g2g2"; e.mkdir()
    assert _ids(_run(_vcf(e, (g2, "1/1")), "apol1_nephropathy", "female")) == ["apol1_two_risk_alleles_g2_g2"]


def test_g6pd_reads_a_male_hemizygote_and_flags_nothing_for_a_non_deficient_allele(tmp_path):
    rec = _find("G6PD", "c.292G>A")
    c = _run(_vcf(tmp_path, (rec, "1")), "g6pd_def", "male")
    assert c["genotype_findings"] and c["genotype_findings"][0]["variants"][0]["zygosity"] == "hemizygous"
    f = tmp_path / "f"; f.mkdir()
    cf = _run(_vcf(f, (rec, "0/1")), "g6pd_def", "female")
    assert _ids(cf) == ["g6pd_heterozygous_female"]


def test_alport_reads_a_male_col4a5_hemizygote_and_a_heterozygous_col4a3(tmp_path):
    a5 = next(r for r in load_snapshot("COL4A5").records() if r.stars >= 2 and r.significance in ("Pathogenic",) and len(r.ref) == 1 and len(r.alt) == 1)
    a3 = next(r for r in load_snapshot("COL4A3").records() if r.stars >= 2 and r.significance == "Pathogenic" and len(r.ref) == 1 and len(r.alt) == 1)
    c = _run(_vcf(tmp_path, (a5, "1")), "alport_col4", "male")
    assert any("xlas_male" in i for i in _ids(c)), _ids(c)
    d = tmp_path / "a3"; d.mkdir()
    c = _run(_vcf(d, (a3, "0/1")), "alport_col4", "female")
    assert any("col4a3_het" in i for i in _ids(c)), _ids(c)


def test_hfe_genotypes_read_once_each_and_a_carrier_is_not_an_alarm(tmp_path):
    c282y, h63d = _find("HFE", "c.845G>A"), _find("HFE", "c.187C>G")
    hom = _run(_vcf(tmp_path, (c282y, "1/1")), "hfe_hh", "male")
    assert _ids(hom) == ["hfe_c282y_homozygous"] and hom["status"] == "genotype_detected"
    d = tmp_path / "c"; d.mkdir()
    car = _run(_vcf(d, (c282y, "0/1")), "hfe_hh", "male")
    assert _ids(car) == ["hfe_c282y_heterozygous"] and car["status"] == "carrier_detected"
    e = tmp_path / "cmp"; e.mkdir()
    comp = _run(_vcf(e, (c282y, "0/1"), (h63d, "0/1")), "hfe_hh", "male")
    assert _ids(comp) == ["hfe_c282y_h63d_compound"] and comp["status"] in ("reading_only", "carrier_detected")      # a low-risk compound is not headlined as pathogenic
    f = tmp_path / "h"; f.mkdir()
    assert _ids(_run(_vcf(f, (h63d, "1/1")), "hfe_hh", "male")) == ["hfe_h63d_homozygous"]


def test_vwd_one_p_lp_variant_two_variants_and_a_homozygote(tmp_path):
    pl = [r for r in load_snapshot("VWF").records() if r.stars >= 2 and r.significance == "Pathogenic" and len(r.ref) == 1 and len(r.alt) == 1][:2]
    assert len(pl) == 2
    one = _run(_vcf(tmp_path, (pl[0], "0/1")), "vwd", "female")
    assert _ids(one) == ["vwd_plp_heterozygous"]
    d = tmp_path / "two"; d.mkdir()
    assert _ids(_run(_vcf(d, (pl[0], "0/1"), (pl[1], "0/1")), "vwd", "female")) == ["vwd_two_plp_distinct"]
    e = tmp_path / "hom"; e.mkdir()
    assert _ids(_run(_vcf(e, (pl[0], "1/1")), "vwd", "female")) == ["vwd_plp_homozygous"]


def _plp(gene, trait=None):
    return next(r for r in load_snapshot(gene).records() if r.stars >= 2 and r.significance == "Pathogenic" and len(r.ref) == 1 and len(r.alt) == 1
                and (trait is None or trait in r.conditions.lower()))


def test_hcm_reads_a_cardiomyopathy_variant_and_ignores_one_filed_for_another_condition(tmp_path):
    rec = _plp("MYBPC3", "hypertrophic")
    assert _ids(_run(_vcf(tmp_path, (rec, "0/1")), "hcm", "female")) == ["hcm_plp_sarcomere"]
    d = tmp_path / "hom"; d.mkdir()
    assert _ids(_run(_vcf(d, (rec, "1/1")), "hcm", "female")) == ["hcm_plp_multiple"]          # a homozygote is two alleles
    other = next((r for r in load_snapshot("MYH7").records() if r.stars >= 2 and r.significance == "Pathogenic" and len(r.ref) == 1 and len(r.alt) == 1
                  and r.conditions and "cardiomyopathy" not in r.conditions.lower() and "not provided" not in r.conditions.lower()
                  and "not specified" not in r.conditions.lower()), None)
    if other is not None:
        e = tmp_path / "o"; e.mkdir()
        assert _ids(_run(_vcf(e, (other, "0/1")), "hcm", "female")) == []                     # filed for a skeletal-muscle condition only


def test_dcm_reads_a_truncating_ttn_variant_and_not_a_ttn_missense(tmp_path):
    trunc = next(r for r in load_snapshot("TTN").records() if r.stars >= 2 and r.significance == "Pathogenic" and "frameshift" in r.molecular_consequence
                 and len(r.ref) > 1 and "dilated" in r.conditions.lower())
    assert "dcm_plp_ttn_truncating" in _ids(_run(_vcf(tmp_path, (trunc, "0/1")), "dcm_ttn", "male"))
    miss = next(r for r in load_snapshot("TTN").records() if r.stars >= 2 and r.significance in ("Pathogenic", "Likely_pathogenic") and "missense" in r.molecular_consequence
                and "dilated" in r.conditions.lower())
    d = tmp_path / "m"; d.mkdir()
    assert "dcm_plp_ttn_truncating" not in _ids(_run(_vcf(d, (miss, "0/1")), "dcm_ttn", "male"))


def _p(gene, trait=None, snv=True):
    return next(r for r in load_snapshot(gene).records() if r.stars >= 2 and r.significance == "Pathogenic" and ((len(r.ref) == 1 and len(r.alt) == 1) or not snv)
                and (trait is None or trait in r.conditions.lower()))


def test_sickle_cell_genotypes(tmp_path):
    hbs, hbc = _find("HBB", "c.20A>T"), _find("HBB", "c.19G>A")
    assert _ids(_run(_vcf(tmp_path, (hbs, "1/1")), "hbb_sickle", "female")) == ["hbb_hbs_homozygous"]
    a = tmp_path / "a"; a.mkdir()
    trait = _run(_vcf(a, (hbs, "0/1")), "hbb_sickle", "female")
    assert _ids(trait) == ["hbb_hbs_heterozygous"] and trait["status"] == "carrier_detected"
    b = tmp_path / "b"; b.mkdir()
    assert _ids(_run(_vcf(b, (hbs, "0/1"), (hbc, "0/1")), "hbb_sickle", "female")) == ["hbb_hbs_hbc_compound"]
    c = tmp_path / "c"; c.mkdir()
    other = next(r for r in load_snapshot("HBB").records() if r.stars >= 2 and r.significance == "Pathogenic" and r.pos not in (hbs.pos, hbc.pos) and len(r.ref) == 1 and len(r.alt) == 1
                 and "beta" in r.conditions.lower())
    assert _ids(_run(_vcf(c, (hbs, "0/1"), (other, "0/1")), "hbb_sickle", "female")) == ["hbb_hbs_other_plp_compound"]


def test_cancer_genes_read_by_sex_and_count(tmp_path):
    b2 = _p("BRCA2")
    assert _ids(_run(_vcf(tmp_path, (b2, "0/1")), "hboc_brca2", "female")) == ["hboc_brca2_plp_female"]
    m = tmp_path / "m"; m.mkdir()
    assert _ids(_run(_vcf(m, (b2, "0/1")), "hboc_brca2", "male")) == ["hboc_brca2_plp_male"]
    u = tmp_path / "u"; u.mkdir()
    assert _ids(_run(_vcf(u, (b2, "0/1")), "hboc_brca2", None)) == ["hboc_brca2_plp_sex_unknown"]
    h = tmp_path / "h"; h.mkdir()
    assert _ids(_run(_vcf(h, (b2, "1/1")), "hboc_brca2", "female")) == ["hboc_brca2_biallelic"]
    l = tmp_path / "l"; l.mkdir()
    assert _ids(_run(_vcf(l, (_p("MLH1"), "0/1")), "lynch", "female")) == ["lynch_plp_mlh1"]


def test_familial_hypercholesterolemia_reads_the_allowlisted_apob_and_pcsk9_variants_and_not_a_protective_truncation(tmp_path):
    r3527q = _find("APOB", "c.10580G>A")
    assert _ids(_run(_vcf(tmp_path, (r3527q, "0/1")), "fh", "male")) == ["fh_apob_r3527q"]
    d = tmp_path / "d"; d.mkdir()
    trunc = next(r for r in load_snapshot("APOB").records() if r.stars >= 2 and r.significance == "Pathogenic" and "nonsense" in r.molecular_consequence
                 and len(r.ref) == 1 and len(r.alt) == 1)
    c = _run(_vcf(d, (trunc, "0/1")), "fh", "male")
    assert c["genotype_findings"] == [] and c["status"] == "limited_review"            # a pathogenic APOB truncation is listed, not read as FH
    e = tmp_path / "e"; e.mkdir()
    assert _ids(_run(_vcf(e, (_p("LDLR"), "0/1")), "fh", "male")) == ["fh_plp_ldlr"]


def test_kidney_heart_and_metabolic_genes_read_one_variant(tmp_path):
    for cond, gene in (("adpkd", "PKD2"), ("arvc_pkp2", "PKP2"), ("aip_hmbs", "HMBS"), ("mody", "HNF1A")):
        d = tmp_path / cond; d.mkdir()
        c = _run(_vcf(d, (_p(gene), "0/1")), cond, "female")
        assert len(_ids(c)) == 1 or c["status"] in ("limited_review", "pathogenic_detected"), (cond, _ids(c), c["status"])


# ── maple syrup urine disease and E3 deficiency (2026-11-28): one recessive condition per gene, DLD kept apart ──

def _msud_plp(gene: str, needle: str, *, not_pos=()):
    """A single-base ClinVar-pathogenic record of the gene (two or more review stars, as the readings need) filed under the named condition, other than the positions given."""
    return next(r for r in load_snapshot(gene).records()
                if r.stars >= 2 and r.significance in ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic") and r.pos not in not_pos and len(r.ref) == 1 and len(r.alt) == 1
                and needle in r.conditions.lower())


def test_msud_founder_variants_are_the_ones_their_papers_name():
    """The Old Order Mennonite variant is BCKDHA c.1312T>A, p.Tyr438Asn (Y393N in older papers); the common Ashkenazi Jewish one is BCKDHB c.548G>C, p.Arg183Pro."""
    assert "p.Tyr438Asn" in _find("BCKDHA", "c.1312T>A").title and "p.Arg183Pro" in _find("BCKDHB", "c.548G>C").title


def test_msud_reads_one_condition_per_gene_and_dld_is_not_one_of_them():
    for cid, gene in (("msud_bckdha", "BCKDHA"), ("msud_bckdhb", "BCKDHB"), ("msud_dbt", "DBT")):
        c = REG["conditions"][cid]
        assert c.genes == (gene,) and c.validity == "DEFINITIVE" and c.rules_only and c.deletions_not_assessed
    assert "DLD" not in {g for cid in ("msud_bckdha", "msud_bckdhb", "msud_dbt") for g in REG["conditions"][cid].genes}
    assert REG["conditions"]["dld_e3"].genes == ("DLD",) and REG["conditions"]["dld_e3"].validity == "DEFINITIVE"


def test_msud_bckdha_genotypes(tmp_path):
    founder = _find("BCKDHA", "c.1312T>A")
    assert _ids(_run(_vcf(tmp_path, (founder, "1/1")), "msud_bckdha", "female")) == ["msud_bckdha_homozygous"]
    a = tmp_path / "a"
    a.mkdir()
    carrier = _run(_vcf(a, (founder, "0/1")), "msud_bckdha", "female")
    assert _ids(carrier) == ["msud_bckdha_carrier"] and carrier["status"] == "carrier_detected"
    b = tmp_path / "b"
    b.mkdir()
    other = _msud_plp("BCKDHA", "maple syrup", not_pos=(founder.pos,))
    assert _ids(_run(_vcf(b, (founder, "0/1"), (other, "0/1")), "msud_bckdha", "female")) == ["msud_bckdha_biallelic"]


def test_msud_a_variant_in_each_of_two_genes_is_two_carriers_and_not_affected(tmp_path):
    founder, r183p = _find("BCKDHA", "c.1312T>A"), _find("BCKDHB", "c.548G>C")
    vcf = _vcf(tmp_path, (founder, "0/1"), (r183p, "0/1"))
    assert _ids(_run(vcf, "msud_bckdha", "female")) == ["msud_bckdha_carrier"] and _ids(_run(vcf, "msud_bckdhb", "female")) == ["msud_bckdhb_carrier"]
    assert _ids(_run(vcf, "msud_dbt", "female")) == []


def test_msud_bckdhb_and_dbt_genotypes(tmp_path):
    r183p = _find("BCKDHB", "c.548G>C")
    assert _ids(_run(_vcf(tmp_path, (r183p, "1/1")), "msud_bckdhb", "male")) == ["msud_bckdhb_homozygous"]
    dbt = _msud_plp("DBT", "maple syrup")
    a = tmp_path / "a"
    a.mkdir()
    assert _ids(_run(_vcf(a, (dbt, "1/1")), "msud_dbt", "male")) == ["msud_dbt_homozygous"]
    b = tmp_path / "b"
    b.mkdir()
    assert _ids(_run(_vcf(b, (dbt, "0/1")), "msud_dbt", "male")) == ["msud_dbt_carrier"]


def test_dld_e3_deficiency_genotypes_read_on_their_own_condition(tmp_path):
    dld = _msud_plp("DLD", "e3 deficiency")
    assert _ids(_run(_vcf(tmp_path, (dld, "1/1")), "dld_e3", "female")) == ["dld_e3_homozygous"]
    a = tmp_path / "a"
    a.mkdir()
    carrier = _run(_vcf(a, (dld, "0/1")), "dld_e3", "female")
    assert _ids(carrier) == ["dld_e3_carrier"] and carrier["status"] == "carrier_detected"
    b = tmp_path / "b"
    b.mkdir()
    assert _ids(_run(_vcf(b, (dld, "1/1")), "msud_bckdha", "female")) == []                     # a DLD genotype is never an MSUD reading


# ── R3 (ClinGen PAH, Welch et al., Genet Med 2023;25:100925, PMID 37422716): what the HHT entry may say about pulmonary arterial hypertension ───────────────

def test_the_hht_rules_say_pah_is_a_rare_complication_of_acvrl1_and_eng_and_never_of_smad4():
    import json
    from pathlib import Path
    hht = json.loads((Path(__file__).resolve().parents[2] / "data" / "gene_detection" / "conditions.json").read_text(encoding="utf-8"))["conditions"]["hht"]
    rules = {r["id"]: r for r in hht["genotype_rules"]}
    for rid in ("hht_plp_eng", "hht_plp_acvrl1"):
        assert "rare complication of HHT" in rules[rid]["text"] and "Definitive for PAH" in rules[rid]["text"] and "37422716" in rules[rid]["pmids"], rid
    # the paper rates SMAD4 (like BMPR1A and NOTCH3) as disputed for PAH: no PAH claim is attached to it
    assert "pulmonary arterial" not in rules["hht_plp_smad4"]["text"].lower() and "PAH" not in rules["hht_plp_smad4"]["text"]
    gdf2 = next(b for b in hht["blind_spots"] if "GDF2" in b["text"])
    assert "Definitive for pulmonary arterial hypertension" in gdf2["text"] and "not established as an HHT gene" in gdf2["text"]
    assert "A fourth HHT gene" not in gdf2["text"] and "37422716" in gdf2["pmids"] and "dO_vascular-127" not in gdf2["claims"]
