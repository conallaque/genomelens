# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The whole-gene supplement safety layer (wellness/supplement_safety.py) on SYNTHETIC genotypes -- NOT A REAL PERSON.

Every VCF here is built from records in the vendored ClinVar snapshots (coordinates are the snapshot's own) or from reference blocks
over the vendored transcript spans. Each gene is checked for all four states, positive AND negative: triggered, caution (a real
finding the rule cannot settle), not triggered (read, rule not met) and refused (unread input, chip input, unresolved sex or zygosity).
The interlock tests check that a block REMOVES a product, not merely that a card is added.
"""
from __future__ import annotations

import pandas as pd
import pytest

from risk.gene_detection import analyze_gene_detection
from risk.gene_detection.clinvar_snapshot import load_snapshot
from risk.gene_detection.detect import load_model, phase_of
from wellness import supplement_safety as ss
from wellness import supplements as sup

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
PLP = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")


def _plp(gene: str, n: int = 2, exclude: tuple = ()) -> list:
    hits = [r for r in load_snapshot(gene).records() if r.stars >= 2 and r.significance in PLP and len(r.ref) == 1 and len(r.alt) == 1
            and not any(x in r.title for x in exclude)]
    assert len(hits) >= n, f"{gene}: not enough 2-star P/LP single-base records in the snapshot"
    return hits[:n]


def _named(gene: str, name: str):
    hits = [r for r in load_snapshot(gene).records() if r.title.split(":", 1)[-1].startswith(name + " ")]
    assert hits, f"{gene} {name} not in the vendored snapshot"
    return hits[0]


def _line(rec, gt: str, ps: str | None = None) -> tuple:
    chrom = rec.chrom if rec.chrom.startswith("chr") else "chr" + rec.chrom
    fmt, val = "GT:AD:DP:GQ", f"{gt}:20,20:40:99"
    if ps:
        fmt, val = fmt + ":PS", val + f":{ps}"
    return (chrom, rec.pos, f"{chrom}\t{rec.pos}\t.\t{rec.ref}\t{rec.alt}\t50\tPASS\t.\t{fmt}\t{val}\n")


def _block(gene: str) -> tuple:
    """A gVCF reference block spanning the whole transcript: the gene was read and is hom-reference."""
    m = load_model(gene)
    lo, hi = m.span_g()
    chrom = "chr" + m.chrom if not m.chrom.startswith("chr") else m.chrom
    return (chrom, lo - 5, f"{chrom}\t{lo - 5}\t.\tN\t<NON_REF>\t.\tPASS\tEND={hi + 5}\tGT:DP:GQ\t0/0:30:99\n")


def _vcf(tmp_path, *lines) -> str:
    p = tmp_path / "s.vcf"
    p.write_text(HDR + "".join(x[2] for x in sorted(lines, key=lambda x: (x[0], x[1]))))
    return str(p)


def _assess(vcf: str, sex: str | None):
    gd = analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex=sex, clinvar_table=None, mask=None)
    ex = ss.screen_safety_genes(vcf, "grch38", inferred_sex=sex, assay_scope="WGS", clinvar_table=None, mask=None)
    return gd, ex, ss.assess_supplement_safety(gd, ex, assay="WGS", inferred_sex=sex)


def _state(r, g):
    return r["genes"][g]["state"]


# ── refusals: an unread gene, a chip, no input ─────────────────────────────────────────────────────────────────────
def test_variant_only_vcf_with_nothing_in_the_genes_refuses_all_four(tmp_path):
    """A variant-only VCF holds no record in a hom-reference gene: silence there is not a negative, so every gene is refused."""
    other = _plp("BRCA1", 1)[0]
    _, _, r = _assess(_vcf(tmp_path, _line(other, "0/1")), "female")
    assert {g: s["state"] for g, s in r["genes"].items()} == {g: ss.REFUSED for g in ss.GENES}
    assert r["blocks"] == [] and r["cards"] == []


def test_wgs_reference_blocks_read_all_four_genes_as_not_triggered(tmp_path):
    """Reference blocks over each gene make the gene READ: the same empty genotype now reads not-triggered, not refused."""
    _, _, r = _assess(_vcf(tmp_path, *[_block(g) for g in ss.GENES]), "female")
    assert {g: s["state"] for g, s in r["genes"].items()} == {g: ss.NOT_TRIGGERED for g in ss.GENES}
    assert r["blocks"] == []


def test_no_vcf_at_all_refuses_every_gene_and_names_the_reason():
    r = ss.assess_supplement_safety(None, None, None, assay="ARRAY")
    assert all(s["state"] == ss.REFUSED for s in r["genes"].values())
    assert "genotyping array" in r["genes"]["CYP24A1"]["why"]


# ── CYP24A1 ────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_cyp24a1_homozygous_loss_of_function_avoids_vitamin_d(tmp_path):
    a = _plp("CYP24A1", 1)[0]
    _, ex, r = _assess(_vcf(tmp_path, _line(a, "1/1")), "male")
    assert _state(r, "CYP24A1") == ss.TRIGGERED
    assert ss.BLOCK_VITAMIN_D in r["blocks"] and ss.BLOCK_CALCIUM in r["blocks"]
    avoid = [c for c in r["cards"] if c["tier"] == "avoid"]
    assert [c["name"] for c in avoid] == ["AVOID vitamin D supplements"]
    assert avoid[0]["evidence_tier"] == ss.EV_CASE_SERIES and avoid[0]["decision"] == ss.DECISION_AVOID
    assert {s["pmid"] for s in avoid[0]["sources"]} >= {"21675912", "30591926"}
    calcium = [c for c in r["cards"] if "calcium" in c["name"].lower()]
    assert calcium and calcium[0]["tier"] == "caution"            # calcium is a caution, not an avoid: no source supports more


def test_cyp24a1_two_unphased_heterozygotes_are_a_caution_not_a_finding(tmp_path):
    a, b = _plp("CYP24A1", 2)
    _, _, r = _assess(_vcf(tmp_path, _line(a, "0/1"), _line(b, "0/1")), "male")
    assert _state(r, "CYP24A1") == ss.CAUTION
    assert "phase" in r["genes"]["CYP24A1"]["why"]
    assert ss.BLOCK_VITAMIN_D in r["blocks"]                      # avoidable harm: blocked until phase is settled


def test_cyp24a1_phase_set_decides_trans_and_cis(tmp_path):
    a, b = _plp("CYP24A1", 2)
    _, _, trans = _assess(_vcf(tmp_path, _line(a, "0|1", "7"), _line(b, "1|0", "7")), "male")
    assert _state(trans, "CYP24A1") == ss.TRIGGERED
    d = tmp_path / "cis"
    d.mkdir()
    _, _, cis = _assess(_vcf(d, _line(a, "0|1", "7"), _line(b, "0|1", "7")), "male")
    assert _state(cis, "CYP24A1") == ss.NOT_TRIGGERED and cis["blocks"] == []
    e = tmp_path / "nops"
    e.mkdir()
    _, _, nops = _assess(_vcf(e, _line(a, "0|1"), _line(b, "1|0")), "male")      # phased, but no named phase set
    assert _state(nops, "CYP24A1") == ss.CAUTION
    f = tmp_path / "diffps"
    f.mkdir()
    _, _, diff = _assess(_vcf(f, _line(a, "0|1", "7"), _line(b, "1|0", "9")), "male")
    assert _state(diff, "CYP24A1") == ss.CAUTION


def test_cyp24a1_one_copy_is_a_carrier_and_blocks_nothing(tmp_path):
    a = _plp("CYP24A1", 1)[0]
    _, _, r = _assess(_vcf(tmp_path, _line(a, "0/1")), "male")
    assert _state(r, "CYP24A1") == ss.NOT_TRIGGERED and r["blocks"] == []
    assert "carrier" in r["genes"]["CYP24A1"]["why"]


def test_cyp24a1_limited_review_homozygote_is_a_caution(tmp_path):
    lim = [x for x in load_snapshot("CYP24A1").records() if x.stars < 2 and x.significance in PLP and len(x.ref) == 1 and len(x.alt) == 1]
    assert lim, "no limited-review P/LP CYP24A1 record in the snapshot"
    _, _, r = _assess(_vcf(tmp_path, _line(lim[0], "1/1")), "male")
    assert _state(r, "CYP24A1") == ss.CAUTION and ss.BLOCK_VITAMIN_D in r["blocks"]


# ── HFE ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_hfe_c282y_homozygote_avoids_iron_and_vitamin_c(tmp_path):
    c282y = _named("HFE", "c.845G>A")
    _, _, r = _assess(_vcf(tmp_path, _line(c282y, "1/1")), "male")
    assert _state(r, "HFE") == ss.TRIGGERED
    assert set(r["blocks"]) >= {ss.BLOCK_IRON, ss.BLOCK_VITAMIN_C}
    names = sorted(c["name"] for c in r["cards"] if c["gene"] == "HFE")
    assert names == ["AVOID iron supplements", "AVOID vitamin C supplements"]
    assert all(c["evidence_tier"] == ss.EV_GUIDELINE and c["sources"][0]["pmid"] == "21452290" for c in r["cards"])


@pytest.mark.parametrize("calls,state", [
    ((("c.845G>A", "0/1"),), ss.NOT_TRIGGERED),                        # C282Y carrier
    ((("c.187C>G", "0/1"),), ss.NOT_TRIGGERED),                        # one H63D copy: not regarded as disease-causing
    ((("c.845G>A", "0/1"), ("c.187C>G", "0/1")), ss.CAUTION),          # compound: iron studies first, no hard avoid
    ((("c.187C>G", "1/1"),), ss.CAUTION),
])
def test_hfe_genotypes_other_than_c282y_homozygosity_never_trigger(tmp_path, calls, state):
    v = _vcf(tmp_path, *[_line(_named("HFE", c), gt) for c, gt in calls])
    _, _, r = _assess(v, "male")
    assert _state(r, "HFE") == state
    assert ss.BLOCK_VITAMIN_C not in r["blocks"]
    assert not [c for c in r["cards"] if c["tier"] == "avoid"]


def test_hfe_on_a_chip_reads_only_the_carrier_panels_c282y_call():
    hom = ss.assess_supplement_safety(None, None, {"affected": [{"gene": "HFE", "rsid": "rs1800562", "variant": "C282Y"}],
                                                   "carriers": []}, assay="ARRAY")
    assert hom["genes"]["HFE"]["state"] == ss.TRIGGERED and hom["genes"]["HFE"]["read_by"] == "carrier_panel"
    h63d = ss.assess_supplement_safety(None, None, {"affected": [{"gene": "HFE", "rsid": "rs1799945", "variant": "H63D"}],
                                                    "carriers": []}, assay="ARRAY")
    assert h63d["genes"]["HFE"]["state"] == ss.REFUSED         # an H63D call says nothing about C282Y
    het = ss.assess_supplement_safety(None, None, {"affected": [], "carriers": [{"gene": "HFE", "rsid": "rs1800562",
                                                                                "variant": "C282Y"}]}, assay="ARRAY")
    assert het["genes"]["HFE"]["state"] == ss.NOT_TRIGGERED
    for r in (hom, h63d, het):                                 # no VCF: the other three genes are refused, never clear
        assert {r["genes"][g]["state"] for g in ("CYP24A1", "G6PD", "BTD")} == {ss.REFUSED}


# ── G6PD ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_g6pd_male_hemizygote_avoids_gram_dose_vitamin_c_and_henna(tmp_path):
    rec = _named("G6PD", "c.1387C>T")
    _, _, r = _assess(_vcf(tmp_path, _line(rec, "1")), "male")
    assert _state(r, "G6PD") == ss.TRIGGERED and ss.BLOCK_VITAMIN_C_GRAM in r["blocks"]
    names = sorted(c["name"] for c in r["cards"])
    assert names == ["AVOID henna", "AVOID high-dose (1 g/day or more) and intravenous vitamin C"]
    vc = next(c for c in r["cards"] if "vitamin C" in c["name"])
    assert vc["evidence_tier"] == ss.EV_CASE_REPORTS                   # its true level: case reports, and CPIC says low-to-no risk
    assert "low-to-no risk" in vc["reasoning"] and {"35712748", "36049896", "27081765"} <= {s["pmid"] for s in vc["sources"]}


def test_g6pd_female_heterozygote_is_a_caution_and_homozygote_triggers(tmp_path):
    rec = _named("G6PD", "c.1387C>T")
    _, _, het = _assess(_vcf(tmp_path, _line(rec, "0/1")), "female")
    assert _state(het, "G6PD") == ss.CAUTION and "enzyme" in het["genes"]["G6PD"]["why"]
    d = tmp_path / "hom"
    d.mkdir()
    _, _, hom = _assess(_vcf(d, _line(rec, "1/1")), "female")
    assert _state(hom, "G6PD") == ss.TRIGGERED


@pytest.mark.parametrize("sex,gt", [(None, "0/1"), (None, "1/1"), ("male", "0/1")])
def test_g6pd_refuses_when_copy_number_cannot_be_established(tmp_path, sex, gt):
    """Unresolved sex, or a heterozygous call on a male X: no deficiency reading fires, and that silence must not read as clear."""
    rec = _named("G6PD", "c.1387C>T")
    _, _, r = _assess(_vcf(tmp_path, _line(rec, gt)), sex)
    assert _state(r, "G6PD") == ss.REFUSED
    assert "copy number" in r["genes"]["G6PD"]["why"]


@pytest.mark.parametrize("title,rule", [
    ("c.292G>A", "g6pd_a_minus_hemizygous_male"),     # A- (c.202G>A on the MANE transcript); NM_000402.4 title numbering
    ("c.653C>T", "g6pd_med_hemizygous_male"),         # Mediterranean (c.563C>T on MANE)
])
def test_g6pd_named_alleles_trigger_for_a_male_and_a_homozygous_female(tmp_path, title, rule):
    """The commonest deficiency genotypes are read by their OWN named rules, which the layer must recognize by id."""
    rec = _named("G6PD", title)
    gd, _, r = _assess(_vcf(tmp_path, _line(rec, "1")), "male")
    assert rule in [f["id"] for f in gd["conditions"]["g6pd_def"]["genotype_findings"]]
    assert _state(r, "G6PD") == ss.TRIGGERED
    d = tmp_path / "f"
    d.mkdir()
    _, _, f = _assess(_vcf(d, _line(rec, "1/1")), "female")
    assert _state(f, "G6PD") == ss.TRIGGERED


# ── BTD ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _btd_profound(n=2):
    return _plp("BTD", n, exclude=("c.1270G>C",))


def test_btd_profound_homozygote_is_indicated_with_a_lab_interference_caution(tmp_path):
    a = _btd_profound(1)[0]
    _, _, r = _assess(_vcf(tmp_path, _line(a, "1/1")), "female")
    assert _state(r, "BTD") == ss.TRIGGERED
    ind = [c for c in r["cards"] if c["tier"] == "indicated"]
    lab = [c for c in r["cards"] if "lab tests" in c["name"]]
    assert len(ind) == 1 and ind[0]["decision"] == ss.DECISION_INDICATED
    assert "enzyme" in ind[0]["reasoning"] and "dose is set by the treating clinician" in ind[0]["reasoning"]
    assert ind[0]["dose"] == "—"                                   # no self-dose: a dose needs a measured effect we do not hold
    assert len(lab) == 1 and lab[0]["tier"] == "caution"
    assert any(s.get("url", "").startswith("https://www.fda.gov/") for s in lab[0]["sources"])


def test_btd_d444h_homozygote_does_not_need_biotin(tmp_path):
    d444h = _named("BTD", "c.1270G>C")
    _, _, r = _assess(_vcf(tmp_path, _line(d444h, "1/1")), "female")
    assert _state(r, "BTD") == ss.NOT_TRIGGERED and not r["cards"]
    assert "does not require biotin" in r["genes"]["BTD"]["why"]


def test_btd_profound_with_d444h_trans_is_partial_and_unphased_is_a_caution(tmp_path):
    a, d = _btd_profound(1)[0], _named("BTD", "c.1270G>C")
    _, _, trans = _assess(_vcf(tmp_path, _line(a, "0|1", "3"), _line(d, "1|0", "3")), "female")
    assert _state(trans, "BTD") == ss.TRIGGERED and "partial" in trans["genes"]["BTD"]["why"]
    e = tmp_path / "u"
    e.mkdir()
    _, _, unph = _assess(_vcf(e, _line(a, "0/1"), _line(d, "0/1")), "female")
    assert _state(unph, "BTD") == ss.CAUTION
    f = tmp_path / "c"
    f.mkdir()
    _, _, cis = _assess(_vcf(f, _line(a, "0|1", "3"), _line(d, "0|1", "3")), "female")
    assert _state(cis, "BTD") == ss.NOT_TRIGGERED


def test_btd_one_profound_copy_is_a_carrier(tmp_path):
    a = _btd_profound(1)[0]
    _, _, r = _assess(_vcf(tmp_path, _line(a, "0/1")), "female")
    assert _state(r, "BTD") == ss.NOT_TRIGGERED and "carrier" in r["genes"]["BTD"]["why"]


# ── phase reading ──────────────────────────────────────────────────────────────────────────────────────────────────
def test_phase_of_reads_haplotype_and_phase_set_and_refuses_unphased():
    assert phase_of("GT:PS", "0|1:55", 1) == {"phased": True, "phase_set": "55", "alt_haplotypes": [1]}
    assert phase_of("GT", "1|0", 1) == {"phased": True, "phase_set": None, "alt_haplotypes": [0]}
    assert phase_of("GT:PS", "0/1:55", 1)["phased"] is False


# ── the stack: interlocks remove products, and every rule carries an evidence tier ─────────────────────────────────
def _df(**gts) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(gts.values())}, index=list(gts))


def test_a_safety_block_removes_a_positive_product_it_covers():
    """Non-vacuous interlock: a positive vitamin D, iron and vitamin C product is each removed by its block."""
    recs = [{"name": "Vitamin D3 + K2", "tier": sup.TIER_ESSENTIAL}, {"name": "Gentle Iron (bisglycinate)", "tier": sup.TIER_OPTIONAL},
            {"name": "Vitamin C 1000 mg", "tier": sup.TIER_RECOMMENDED}, {"name": "Creatine", "tier": sup.TIER_OPTIONAL}]
    kept, removed = sup.apply_safety_blocks(recs, [ss.BLOCK_VITAMIN_D, ss.BLOCK_IRON, ss.BLOCK_VITAMIN_C_GRAM])
    assert [r["name"] for r in kept] == ["Creatine"]
    assert sorted(r["name"] for r in removed) == ["Gentle Iron (bisglycinate)", "Vitamin C 1000 mg", "Vitamin D3 + K2"]


def test_cyp24a1_block_reaches_the_vitamin_d_note_and_no_positive_vitamin_d(tmp_path):
    a = _plp("CYP24A1", 1)[0]
    gd, ex, _ = _assess(_vcf(tmp_path, _line(a, "1/1")), "male")
    res = sup.build_supplement_stack(snps_df=_df(rs10741657="GG", rs2282679="GG", rs2228570="AA"),
                                     gene_detection_result=gd, safety_detection_result=ex, inferred_sex="male")
    positive = [r for t in sup.POSITIVE_TIERS for r in res["tiers"][t]]
    assert not [r for r in positive if "vitamin d" in r["name"].lower()]
    note = next(r for r in res["informational"] if r["rule_id"] == "vitamin_d")
    assert "do not take vitamin D supplements" in note["reasoning"]
    assert [r["name"] for r in res["avoid"]] == ["AVOID vitamin D supplements"]
    html = sup.render_supplements_html(res)
    assert "AVOID vitamin D supplements" in html and "Whole-gene safety screen" in html


def test_hfe_block_reaches_the_tmprss6_note_and_nothing_steers_to_vitamin_c(tmp_path):
    c282y = _named("HFE", "c.845G>A")
    gd, ex, _ = _assess(_vcf(tmp_path, _line(c282y, "1/1")), "male")
    res = sup.build_supplement_stack(snps_df=_df(rs855791="AA"), gene_detection_result=gd, safety_detection_result=ex,
                                     inferred_sex="male")
    note = next(r for r in res["informational"] if r["rule_id"] == "tmprss6")
    assert "do not take iron supplements" in note["reasoning"]
    non_safety = [r for r in sum((v for k, v in res["tiers"].items() if k != "chip_gap"), []) if not r.get("safety_layer")]
    for r in non_safety:
        assert "vitamin c" not in (r["timing"] + r["interactions"]).lower()
    assert res["n_supplements"] == 0 and res["total_estimated_cost_usd_monthly"] == 0


def test_every_single_snp_rule_carries_an_evidence_tier_and_no_note_has_a_dose(synthetic_snps_df):
    """Since 2026-10-10 a rule that fires shows its product (project decision); the evidence tier moved onto the product as
    structural labels. Notes (VDR, withheld products) still carry no dose and no cost."""
    allowed = {sup.EV_ASSOCIATION, sup.EV_NO_ASSOCIATION, sup.EV_TRIAL}
    for rid, ev in sup.RULE_EVIDENCE.items():
        assert ev["evidence_tier"] in allowed, rid
        assert ev["sources"] and all(s["pmid"].isdigit() for s in ev["sources"]), rid
        assert ev["genotype_guided_trial"] is None or ev["evidence_tier"] == sup.EV_TRIAL, rid
    res = sup.build_supplement_stack(snps_df=synthetic_snps_df)
    products = [r for t in sup.POSITIVE_TIERS for r in res["tiers"][t]]
    assert len(products) >= 8                                              # non-vacuous on the full chip fixture
    for r in products:
        assert r["rule_id"] in sup.RULE_EVIDENCE and r["basis"] == sup.BASIS_GENOTYPE
        assert r["evidence_tier"] in allowed and r["evidence_tier"] == sup.RULE_EVIDENCE[r["rule_id"]]["evidence_tier"]
        assert r["basis_label"] == sup.GENOTYPE_BASIS_LABEL and r["dose_basis"] and r["cost_basis"] and r["sources"]
        assert r["genotype_guided_trial"] is None and "no genotype-guided supplement trial" in r["reasoning"]
    for r in res["informational"]:
        assert r["rule_id"] in sup.RULE_EVIDENCE
        assert r["dose"] == "—" and r["monthly_cost_usd"] == 0 and r["evidence_tier"]
    assert res["n_supplements"] == len(products) and res["rule_evidence"] is sup.RULE_EVIDENCE


def test_every_safety_source_is_cited_and_every_card_states_its_tier():
    srcs = ss.load_safety()["sources"]
    for k, s in srcs.items():
        assert s.get("pmid", "").isdigit() or s.get("url", "").startswith("https://"), k
        assert s["read"] and s["supports"], k
    r = ss.assess_supplement_safety(None, None, {"affected": [{"gene": "HFE", "rsid": "rs1800562", "variant": "C282Y"}]}, assay="ARRAY")
    assert r["cards"] and all(c["evidence_tier"] and c["decision"] and c["sources"] for c in r["cards"])


# ── reviewer round: cut-point disclosed, quality gate on cis, evidence table, plan headline, no new negative headline ──
def test_g6pd_card_says_the_dose_cut_point_is_this_reports_not_a_sources(tmp_path):
    _, _, r = _assess(_vcf(tmp_path, _line(_named("G6PD", "c.1387C>T"), "1")), "male")
    vc = next(c for c in r["cards"] if "vitamin C" in c["name"])
    assert "No source sets a dose threshold" in vc["reasoning"]


def test_a_cis_pair_with_a_quality_flag_does_not_lift_the_block(tmp_path):
    a, b = _plp("CYP24A1", 2)
    lo = list(_line(b, "0|1", "7"))
    lo[2] = lo[2].replace(":20,20:40:99:7", ":3,3:6:99:7")         # depth 6: below the read threshold
    _, _, r = _assess(_vcf(tmp_path, _line(a, "0|1", "7"), tuple(lo)), "male")
    assert _state(r, "CYP24A1") == ss.CAUTION and ss.BLOCK_VITAMIN_D in r["blocks"]


def test_a_read_empty_gene_prints_only_the_engines_scoped_note(tmp_path):
    _, _, r = _assess(_vcf(tmp_path, *[_block(g) for g in ss.GENES]), "female")
    for g in ss.GENES:
        why = r["genes"][g]["why"]
        assert why.startswith("No result here means"), (g, why)


def test_the_evidence_table_shows_every_rule_including_mthfr():
    res = sup.build_supplement_stack(snps_df=_df(rs1801133="AA"))
    html = sup.render_supplements_html(res)
    assert "Evidence tier of every single-SNP rule" in html
    assert "ACMG advises against MTHFR polymorphism testing" in html and "PMID 23288205" in html
    for ev in sup.RULE_EVIDENCE.values():
        assert sup._esc(ev["genes"]) in html


def test_the_plan_headline_leads_with_an_avoid_card():
    from report import personalized_plan as pp
    res = sup.build_supplement_stack(snps_df=_df(rs855791="AA"), carrier_result={
        "affected": [{"gene": "HFE", "rsid": "rs1800562", "variant": "C282Y"}], "carriers": []})
    head = pp._supp_headline(res)
    assert head.startswith("2 to avoid:") and "iron supplements" in head
