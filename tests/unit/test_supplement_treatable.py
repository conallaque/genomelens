# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The treatable-condition layer of the supplement safety screen (wellness/supplement_safety.py): sixteen autosomal recessive conditions
in which a vitamin, mineral or cofactor is the treatment. SYNTHETIC genotypes -- NOT A REAL PERSON.

Every VCF here is built from records in the vendored ClinVar snapshots (the snapshot's own coordinates) or from reference blocks over the
vendored transcript spans, or is one of the committed fixtures under tests/fixtures/synthetic/supplement_wgs/. Each gene is read in every
state: affected (two pathogenic copies), carrier (one), unresolved, and unread (never shown as clear). The interlock tests check that an
affected reading REMOVES the genotype product it replaces and that nothing else is removed.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd
import pytest

from interpret.reconcile import _ABSENCE, _REASSURANCE
from risk.gene_detection import analyze_gene_detection
from risk.gene_detection.clinvar_snapshot import load_snapshot
from risk.gene_detection.detect import _trait_ok, load_model, phase_relation as engine_phase
from wellness import supplement_safety as ss
from wellness import supplements as sup

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
PLP = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")
SPECS = ss.treatable_specs()
GENES = list(SPECS)
FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "synthetic" / "supplement_wgs"
EVIDENCE_TIERS = {"guideline", "expert_review", "case_series"}
FAMILIES = {ss.BLOCK_IRON, ss.BLOCK_VITAMIN_D, ss.BLOCK_B12, ss.BLOCK_ZINC, ss.BLOCK_FOLATE}


# ── helpers ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _names(rec) -> tuple[str, str]:
    c = rec.title.split("):", 1)[-1].split(" (", 1)[0]
    p = ("p." + rec.title.split(" (p.", 1)[-1].rstrip(")")) if " (p." in rec.title else ""
    return c, p


def _eligible(gene: str, n: int = 2, stars: int = 2) -> list:
    """Snapshot records a reading counts: P/LP at >= `stars`, the condition's own ClinVar trait, inside the region the disease needs."""
    spec = SPECS[gene]
    req = {"trait_any": spec.get("trait_any"), "trait_unspecified": bool(spec.get("trait_unspecified", True))}
    pmax = spec.get("max_protein_position")
    out = []
    for r in load_snapshot(gene).records():
        if r.stars < stars or r.significance not in PLP or not _trait_ok(req, {"clinvar": {"conditions": r.conditions}}):
            continue
        c, p = _names(r)
        if pmax and (ss.protein_position({"hgvs_c": c, "hgvs_p": p}) or 0) > pmax:
            continue
        out.append(r)
    out.sort(key=lambda r: (len(r.ref) != 1 or len(r.alt) != 1, r.pos))
    return out[:n]


def _line(rec, gt: str, ps: str | None = None, filt: str = "PASS", dp: int = 40) -> tuple:
    chrom = rec.chrom if rec.chrom.startswith("chr") else "chr" + rec.chrom
    fmt, val = "GT:AD:DP:GQ", f"{gt}:{dp // 2},{dp // 2}:{dp}:99"
    if ps:
        fmt, val = fmt + ":PS", val + f":{ps}"
    return (chrom, rec.pos, f"{chrom}\t{rec.pos}\t.\t{rec.ref}\t{rec.alt}\t50\t{filt}\t.\t{fmt}\t{val}\n")


def _block(gene: str, lo_pad: int = 5, hi_pad: int = 5) -> tuple:
    """A gVCF reference block over the whole transcript span: the gene was read."""
    m = load_model(gene)
    lo, hi = m.span_g()
    chrom = "chr" + m.chrom if not m.chrom.startswith("chr") else m.chrom
    return (chrom, lo - lo_pad, f"{chrom}\t{lo - lo_pad}\t.\tN\t<NON_REF>\t.\tPASS\tEND={hi + hi_pad}\tGT:DP:GQ\t0/0:30:99\n")


def _vcf(tmp_path, *lines) -> str:
    p = tmp_path / "s.vcf"
    p.write_text(HDR + "".join(x[2] for x in sorted(lines, key=lambda x: (x[0], x[1]))))
    return str(p)


def _screen(vcf: str, sex: str = "female") -> dict:
    return ss.screen_safety_genes(vcf, "grch38", inferred_sex=sex, assay_scope="WGS", clinvar_table=None, mask=None)


def _read(vcf: str, gene: str, sex: str = "female") -> dict:
    return ss.assess_supplement_safety(None, _screen(vcf, sex), assay="WGS", inferred_sex=sex)["genes"][gene]


def _row(gene, c, p, zyg="homozygous", *, plp=True, limited=False, conflicting=False, flags=(), phase=None, cond="not provided") -> dict:
    return {"gene": gene, "hgvs_c": c, "hgvs_p": p, "zygosity_class": zyg, "pathogenic": plp, "plp_limited_review": limited,
            "conflicting_includes_plp": conflicting, "quality_flags": list(flags), "phase": phase or {},
            "clinvar": {"conditions": cond, "significance_text": "Pathogenic", "stars": 2 if plp else 1}}


def _extra(gene: str, rows: list, *, read: bool = True, status: str = "pathogenic_detected", note: str = "", reason: str = "") -> dict:
    cid = SPECS[gene]["condition_id"]
    return {"available": True, "negative_note": "scoped negative note", "genes": {gene: {"attention": rows, "other": [], "coverage": {"read": read}}},
            "conditions": {cid: {"status": status, "not_assessed_reason": reason, "coverage_note": note, "headline": ""}}}


def _fake(gene: str, rows: list, **kw) -> dict:
    return ss._assess_treatable(gene, SPECS[gene], _extra(gene, rows, **kw), "WGS")


# ── the data ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_layer_reads_the_four_core_genes_and_sixteen_treatable_ones():
    assert ss.CORE_GENES == ("CYP24A1", "HFE", "G6PD", "BTD") and len(GENES) == 16 and ss.GENES == ss.CORE_GENES + tuple(GENES)
    assert set(GENES) == {"TMPRSS6", "SLC52A2", "SLC52A3", "SLC19A3", "CUBN", "AMN", "TCN2", "MMACHC", "SLC39A4", "SLC46A1", "FOLR1",
                          "ALDH7A1", "PNPO", "CYP2R1", "CYP27B1", "VDR"}


@pytest.mark.parametrize("gene", GENES)
def test_every_treatable_condition_is_complete_and_sourced(gene):
    sp, data = SPECS[gene], ss.load_safety()
    cond = data["conditions"][sp["condition_id"]]
    assert cond["inheritance"] == "AR" and cond["kind"] == "mendelian" and cond["genes"] == [gene] and cond["min_exon_fraction"] == 0.9
    for k in ("affected_name", "affected_text", "carrier_text", "treatment", "evidence_tier", "sources", "trait_any"):
        assert sp.get(k), (gene, k)
    assert sp["evidence_tier"] in EVIDENCE_TIERS and set(sp["blocks"]) <= FAMILIES
    assert bool(sp["blocks"]) == bool(sp["withheld_reason"])          # a block always says why, and a reason only exists for a block
    for sid in sp["sources"]:
        s = data["sources"][sid]
        assert s["citation"] and s["read"] and s["supports"], sid
        assert s.get("pmid", "").isdigit() or s.get("url", "").startswith("https://"), sid
        assert ("owner-attested" in s["read"]) == (s.get("owner_attested") is True), f"{sid}: owner-attested means a card relies on text that was never opened"
    # the evidence tier is not stronger than the strongest source behind it
    types = {data["sources"][sid].get("type") for sid in sp["sources"]}
    assert (sp["evidence_tier"] == "guideline") <= bool(types & {"guideline", "genereviews"}), gene
    assert gene in sp["affected_name"] and "clinician-directed" in sp["affected_name"]
    for k in ("affected_text", "carrier_text"):                    # no self-dose: a dose belongs to the treating clinician, and zinc and riboflavin are sold over the counter
        assert not re.search(r"\d[\d,.]*\s*(mg|mcg|µg|g|IU)\b", sp[k]), (gene, k)
        assert "owner-attested" not in sp[k] and "CAPTCHA" not in sp[k]
    # every ClinVar trait pattern compiles and matches at least one record of this gene in the vendored snapshot
    pats = [re.compile(p, re.I) for p in sp["trait_any"]]
    assert any(p.search(t.strip()) for r in load_snapshot(gene).records() for t in re.split(r"[|;]", r.conditions or "") for p in pats)


@pytest.mark.parametrize("gene", GENES)
def test_every_treatable_gene_is_vendored_and_cleared_the_validation_bars(gene):
    d = Path(__file__).resolve().parents[2] / "data" / "gene_detection"
    assert gene in json.loads((d / "genes.json").read_text())["genes"] and gene in json.loads((d / "transcripts.json").read_text())["genes"]
    v = json.loads((d / "validation.json").read_text())["genes"][gene]
    assert v["ref_mismatch"] == 0 and v["records"] > 0
    assert len(_eligible(gene, 1)) == 1, f"{gene}: the snapshot has no 2-star pathogenic record the reading counts"


def test_no_card_text_trips_the_absence_or_reassurance_patterns():
    """tests/unit/test_g6pd_negative_branch_coverage.py freezes the absence claims in wellness/*.py; the same patterns police this layer's data."""
    data = ss.load_safety()
    bad = []

    def walk(o, path):
        if isinstance(o, str):
            for nm, pat in (("absence", _ABSENCE), ("reassurance", _REASSURANCE)):
                m = pat.search(o)
                if m:
                    bad.append((path, nm, m.group()))
        elif isinstance(o, dict):
            for k, v in o.items():
                if k != "headline_none":                       # printed only with the engine's own scoped note, as for CYP24A1 and BTD
                    walk(v, f"{path}/{k}")
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, f"{path}[{i}]")

    for cid, c in data["conditions"].items():
        if "supplement" in c:
            walk(c, cid)
    walk(data["treatable"], "treatable")
    assert not bad, bad


# ── the reading states, on real snapshot records ───────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("gene", GENES)
def test_two_pathogenic_copies_are_affected_with_an_indicated_card_and_the_right_blocks(gene, tmp_path):
    rec = _eligible(gene, 1)[0]
    s = _read(_vcf(tmp_path, _line(rec, "1/1")), gene)
    sp = SPECS[gene]
    assert s["state"] == ss.TRIGGERED and s["reading"] == "biallelic" and s["group"] == "treatable" and s["inheritance"] == "AR"
    assert s["blocks"] == sorted(sp["blocks"]) and s["variants"] and s["sources"]
    (card,) = s["cards"]
    assert card["tier"] == "indicated" and card["decision"] == ss.DECISION_INDICATED and card["clinician_directed"] is True
    assert card["dose"] == "—" and card["monthly_cost_usd"] == 0 and card["name"] == sp["affected_name"]
    assert card["evidence_tier"] == sp["evidence_tier"] and card["treatment"] == sp["treatment"] and card["gene"] == gene
    assert "sets no dose and no cost" in card["reasoning"] and sp["affected_text"].split(".")[0] in card["reasoning"]
    assert {x["id"] for x in card["sources"]} == set(sp["sources"])
    assert set(s["block_reasons"]) == set(sp["blocks"]) and all(s["block_reasons"][b] for b in sp["blocks"])


@pytest.mark.parametrize("gene", GENES)
def test_one_pathogenic_copy_is_a_carrier_with_a_reproductive_note_and_blocks_nothing(gene, tmp_path):
    rec = _eligible(gene, 1)[0]
    s = _read(_vcf(tmp_path, _line(rec, "0/1")), gene)
    assert s["state"] == ss.NOT_TRIGGERED and s["reading"] == "carrier" and s["blocks"] == []
    (card,) = s["cards"]
    assert card["tier"] == "informational" and card["decision"] == ss.DECISION_CARRIER and card["monthly_cost_usd"] == 0 and card["dose"] == "—"
    assert "one in four" in card["reasoning"] and "partner" in card["reasoning"] and "withholds none" in card["reasoning"]
    assert card["clinician_directed"] is False and card["name"] == f"{gene} carrier (one copy): reproductive note"


@pytest.mark.parametrize("gene", GENES)
def test_a_gene_the_file_does_not_cover_is_refused_never_clear(gene, tmp_path):
    other = _eligible("TMPRSS6" if gene != "TMPRSS6" else "TCN2", 1)[0]
    s = _read(_vcf(tmp_path, _line(other, "0/1")), gene)          # a variant-only file with records elsewhere
    assert s["state"] == ss.REFUSED and s["reading"] == "refused" and s["cards"] == [] and s["blocks"] == []
    assert "no records" in s["why"] and "not assessed" in s["why"]


@pytest.mark.parametrize("gene", GENES)
def test_a_gene_covered_end_to_end_by_reference_blocks_reads_as_not_triggered(gene, tmp_path):
    s = _read(_vcf(tmp_path, _block(gene)), gene)
    assert s["state"] == ss.NOT_TRIGGERED and s["reading"] == "none" and s["cards"] == [] and s["blocks"] == []
    assert "not 'no risk'" in s["why"]                            # the engine's scoped negative note travels with it


@pytest.mark.parametrize("gene", GENES)
def test_thin_coverage_is_refused_not_read_as_not_triggered(gene, tmp_path):
    """A reference block over a 600 bp window inside the gene makes the gene 'read' for the per-gene coverage flag; the engine's
    exon-coverage rule (min_exon_fraction) still says most of the coding exons were never vouched for."""
    m = load_model(gene)
    lo, hi = m.span_g()
    mid = (lo + hi) // 2
    chrom = "chr" + m.chrom
    thin = (chrom, mid, f"{chrom}\t{mid}\t.\tN\t<NON_REF>\t.\tPASS\tEND={mid + 600}\tGT:DP:GQ\t0/0:30:99\n")
    total = sum(e - s0 + 1 for s0, e in m.exons_g)
    covered = sum(max(0, min(e, mid + 600) - max(s0, mid) + 1) for s0, e in m.exons_g)
    assert covered / total < 0.9, f"{gene}: a 600 bp window covers the coding exons; pick another window"
    s = _read(_vcf(tmp_path, thin), gene)
    assert s["state"] == ss.REFUSED and s["blocks"] == [] and s["cards"] == [] and s["reading"] == "refused"
    assert "covered at adequate depth" in s["why"]


def test_no_vcf_or_a_chip_refuses_every_treatable_gene_and_names_the_reason():
    r = ss.assess_supplement_safety(None, None, None, assay="ARRAY")
    for g in GENES:
        assert r["genes"][g]["state"] == ss.REFUSED and r["genes"][g]["reading"] == "refused" and "genotyping array" in r["genes"][g]["why"]
    assert r["blocks"] == [] and r["cards"] == [] and r["n_refused"] == len(ss.GENES)


# ── unresolved readings withhold nothing ───────────────────────────────────────────────────────────────────────────────
def _pairs() -> list[str]:
    return [g for g in GENES if len(_eligible(g, 2)) == 2]


@pytest.mark.parametrize("gene", _pairs())
def test_two_unphased_heterozygous_variants_are_a_caution_and_withhold_nothing(gene, tmp_path):
    a, b = _eligible(gene, 2)
    s = _read(_vcf(tmp_path, _line(a, "0/1"), _line(b, "0/1")), gene)
    assert s["state"] == ss.CAUTION and s["reading"] == "phase_unresolved" and s["blocks"] == []
    (card,) = s["cards"]
    assert card["tier"] == "caution" and card["decision"] == ss.DECISION_CAUTION and card["dose"] == "—" and card["monthly_cost_usd"] == 0
    assert "Nothing is withheld" in s["why"]


@pytest.mark.parametrize("gene", _pairs())
def test_a_phase_set_decides_trans_and_cis(gene, tmp_path):
    a, b = _eligible(gene, 2)
    assert _read(_vcf(tmp_path, _line(a, "0|1", "7"), _line(b, "1|0", "7")), gene)["state"] == ss.TRIGGERED
    d = tmp_path / "cis"
    d.mkdir()
    cis = _read(_vcf(d, _line(a, "0|1", "7"), _line(b, "0|1", "7")), gene)
    assert cis["state"] == ss.NOT_TRIGGERED and cis["reading"] == "carrier" and cis["blocks"] == []


def test_two_alleles_at_one_position_are_on_different_copies():
    """A 1/2 genotype puts two different variants on the two copies; the engine's relation says so and the layer uses it."""
    ph = {"phased": False, "phase_set": None, "alt_haplotypes": [], "site": "chr1:100:A", "site_alts": [1, 2]}
    a = _row("TCN2", "c.1A>G", "p.Met1Val", "heterozygous", phase={**ph, "alt_index": 1})
    b = _row("TCN2", "c.1A>C", "p.Met1Leu", "heterozygous", phase={**ph, "alt_index": 2})
    assert engine_phase(a, b)[0] == "trans" and ss.phase_relation(a, b) == "trans"
    s = _fake("TCN2", [a, b])
    assert s["state"] == ss.TRIGGERED and s["reading"] == "biallelic" and s["blocks"] == ["b12"]


def test_a_pathogenic_pair_whose_second_variant_has_limited_review_is_a_caution():
    s = _fake("MMACHC", [_row("MMACHC", "c.271dup", "p.Arg91fs", "heterozygous"),
                         _row("MMACHC", "c.394C>T", "p.Arg132Ter", "heterozygous", plp=False, limited=True)], status="pathogenic_detected")
    assert s["state"] == ss.CAUTION and s["reading"] == "limited_review" and s["blocks"] == []


def test_a_conflicting_record_that_merely_includes_a_pathogenic_submission_is_not_counted():
    """VDR FokI (rs2228570) is a common benign polymorphism whose ClinVar record includes one likely pathogenic submission."""
    s = _fake("VDR", [_row("VDR", "c.2T>C", "p.Met1Thr", "heterozygous", plp=False, conflicting=True),
                      _row("VDR", "c.1172G>A", "p.Arg391His", "heterozygous")])
    assert s["state"] == ss.NOT_TRIGGERED and s["reading"] == "carrier"


@pytest.mark.parametrize("flag", ["filter LowQual", "depth 4", "genotype quality 9", "no depth evidence in this file"])
def test_a_homozygous_call_with_a_quality_flag_is_a_caution_not_a_finding(flag):
    s = _fake("PNPO", [_row("PNPO", "c.98A>T", "p.Asp33Val", "homozygous", flags=[flag])])
    assert s["state"] == ss.CAUTION and s["reading"] == "quality" and s["blocks"] == [] and flag in s["why"]


def test_a_quality_flagged_homozygous_call_in_a_real_vcf_is_a_caution(tmp_path):
    rec = _eligible("ALDH7A1", 1)[0]
    s = _read(_vcf(tmp_path, _line(rec, "1/1", filt="LowQual")), "ALDH7A1")
    assert s["state"] == ss.CAUTION and s["reading"] == "quality" and "filter LowQual" in s["why"]


def test_a_pathogenic_call_with_no_readable_genotype_is_refused():
    s = _fake("FOLR1", [_row("FOLR1", "c.352C>T", "p.Gln118Ter", "unknown")])
    assert s["state"] == ss.REFUSED and s["blocks"] == [] and "no readable genotype" in s["why"]


# ── ClinVar trait filter and the CUBN region rule ──────────────────────────────────────────────────────────────────────
def test_a_variant_filed_only_for_another_condition_is_not_this_condition():
    other = _row("SLC52A2", "c.131-1G>C", "", "homozygous", cond="Optic neuropathy")
    s = _fake("SLC52A2", [other])
    assert s["state"] == ss.NOT_TRIGGERED and s["reading"] == "none" and s["cards"] == []
    ok = _row("SLC52A2", "c.131-1G>C", "", "homozygous", cond="Brown-Vialetto-van Laere syndrome 2|not provided")
    assert _fake("SLC52A2", [ok])["state"] == ss.TRIGGERED
    gene_named = _row("TMPRSS6", "c.1768C>T", "p.Arg590Ter", "homozygous", cond="TMPRSS6-related disorder")
    assert _fake("TMPRSS6", [gene_named])["state"] == ss.TRIGGERED


def test_cubn_proteinuria_only_record_is_not_imerslund_grasbeck():
    r = _row("CUBN", "c.4000C>T", "p.Gln1334Ter", "homozygous", cond="Proteinuria, chronic benign")
    s = _fake("CUBN", [r])
    assert s["state"] != ss.TRIGGERED and s["blocks"] == [] and s["cards"] == []


def test_cubn_variants_after_the_b12_binding_region_are_a_proteinuria_genotype_not_igs():
    igs = "Imerslund-Grasbeck syndrome type 1|Proteinuria, chronic benign"
    late = [_row("CUBN", "c.10612G>T", "p.Glu3538Ter", "homozygous", cond=igs)]
    s = _fake("CUBN", late)
    assert s["state"] == ss.NOT_TRIGGERED and s["reading"] == "other_phenotype" and s["blocks"] == [] and s["cards"] == []
    assert "proteinuria" in s["why"] and "not counted" in s["why"]
    early = _row("CUBN", "c.3890C>T", "p.Pro1297Leu", "homozygous", cond=igs)
    assert _fake("CUBN", [early])["state"] == ss.TRIGGERED
    edge_in, edge_out = _row("CUBN", "c.4165C>T", "p.Arg1389Ter", "homozygous", cond=igs), _row("CUBN", "c.4168C>T", "p.Arg1390Ter", "homozygous", cond=igs)
    assert _fake("CUBN", [edge_in])["state"] == ss.TRIGGERED and _fake("CUBN", [edge_out])["state"] == ss.NOT_TRIGGERED
    one_each = [_row("CUBN", "c.3890C>T", "p.Pro1297Leu", "heterozygous", cond=igs), _row("CUBN", "c.10612G>T", "p.Glu3538Ter", "heterozygous", cond=igs)]
    s = _fake("CUBN", one_each)
    assert s["reading"] == "carrier" and "after residue 1389" in s["why"] and s["blocks"] == []


def test_protein_position_reads_residues_codons_and_utrs_and_never_guesses():
    f = ss.protein_position
    assert f({"hgvs_c": "c.3890C>T", "hgvs_p": "p.Pro1297Leu"}) == 1297 and f({"hgvs_c": "c.10033-1G>A", "hgvs_p": ""}) == 3345
    assert f({"hgvs_c": "c.-12G>A", "hgvs_p": ""}) == 0 and f({"hgvs_c": "c.*5G>A", "hgvs_p": ""}) > 10 ** 6 and f({"hgvs_c": "", "hgvs_p": ""}) is None
    assert f({"hgvs_c": "c.1A>G", "hgvs_p": "p.(Met1Val)"}) == 1


# ── interlocks: the committed synthetic fixtures through the stack builder ─────────────────────────────────────────────
def _ingest(name: str):
    import analyze
    from core import assay, genome_input as gi
    path = FIXTURES / f"SYN-SUPP-{name}.snp-indel.genome.vcf.gz"
    orig, analyze.log = analyze.log, (lambda *a, **k: None)
    try:
        df = analyze.parse_dna_file(str(path))
    finally:
        analyze.log = orig
    build = gi.detect_build_from_vcf_header(str(path))
    df, _ = gi.enrich_and_profile_vcf(df, str(path), build, log=lambda *a, **k: None)
    assay.stamp(df, assay.WGS)
    df.attrs["build"] = build
    return path, df, build


def _stack(name: str, bloodwork=None):
    path, df, build = _ingest(name)
    gd = analyze_gene_detection(str(path), build, conditions=["hfe_hh", "g6pd_def"], inferred_sex="male", assay_scope="WGS", clinvar_table=None, mask=None)
    sd = ss.screen_safety_genes(str(path), build, inferred_sex="male", assay_scope="WGS", clinvar_table=None, mask=None)
    return sup.build_supplement_stack(snps_df=df, gene_detection_result=gd, safety_detection_result=sd, inferred_sex="male", bloodwork_result=bloodwork)


@pytest.fixture(scope="module")
def affected():
    return _stack("TREATABLE-AFFECTED")


@pytest.fixture(scope="module")
def carrier():
    return _stack("TREATABLE-CARRIER")


@pytest.fixture(scope="module")
def unread():
    return _stack("TREATABLE-UNREAD")


@pytest.fixture(scope="module")
def baseline():
    return _stack("RULES")


def _products(res):
    return {r["name"] for t in sup.POSITIVE_TIERS for r in res["tiers"][t]}


def test_every_treatable_gene_reads_affected_in_the_affected_fixture(affected):
    assert {g: affected["safety"][g]["reading"] for g in GENES} == {g: "biallelic" for g in GENES}
    assert [affected["safety"][g]["state"] for g in ss.CORE_GENES] == [ss.NOT_TRIGGERED] * 4 and affected["n_safety_refused"] == 0
    ind = affected["tiers"]["indicated"]
    assert {c["gene"] for c in ind} == set(GENES) and len(ind) == 16
    assert all(c["dose"] == "—" and c["monthly_cost_usd"] == 0 and c["clinician_directed"] and c["evidence_tier"] in EVIDENCE_TIERS for c in ind)
    assert affected["safety_blocks"] == sorted({b for g in GENES for b in SPECS[g]["blocks"]})


def test_an_affected_reading_withholds_exactly_the_genotype_products_it_replaces(affected, baseline):
    before, after = _products(baseline), _products(affected)
    gone = before - after
    assert gone == {"Gentle Iron (bisglycinate)", "Methylcobalamin B12", "Zinc Picolinate", "Vitamin D3 + K2 (MK-7)"}
    assert after == before - gone                                  # nothing else moved: the stack is not emptied
    assert affected["total_estimated_cost_usd_monthly"] < baseline["total_estimated_cost_usd_monthly"] and affected["n_supplements"] == len(after)
    notes = {r["withheld_product"]: r for r in affected["tiers"]["informational"] if r.get("decision") == "withheld_by_safety"}
    assert set(notes) == gone
    for r in notes.values():
        assert r["dose"] == "—" and r["monthly_cost_usd"] == 0 and r["name"].endswith(": withheld")
    iron, b12, zinc, vd = (notes["Gentle Iron (bisglycinate)"], notes["Methylcobalamin B12"], notes["Zinc Picolinate"], notes["Vitamin D3 + K2 (MK-7)"])
    assert "TMPRSS6 result above" in iron["reasoning"] and "HFE" not in iron["reasoning"].split("TMPRSS6 result above")[-1][:80]
    assert "oral iron is usually ineffective" in iron["reasoning"]
    assert all(f"{g} result above" in b12["reasoning"] for g in ("CUBN", "AMN", "TCN2", "MMACHC"))
    assert "SLC39A4 result above" in zinc["reasoning"]
    assert all(f"{g} result above" in vd["reasoning"] for g in ("CYP2R1", "CYP27B1", "VDR")) and "CYP24A1" not in vd["reasoning"]


def test_the_cards_render_on_the_supplement_dashboard(affected):
    html = sup.render_supplements_html(affected, "synthetic")
    assert "Indicated under clinical care (16)" in html and "Conditions a vitamin or mineral treats (16 genes)" in html
    for g in GENES:
        assert SPECS[g]["affected_name"].replace("&", "&amp;") in html or SPECS[g]["affected_name"] in html, g
    assert "Two pathogenic copies: clinician-directed treatment indicated" in html
    assert "Evidence: Guideline" in html and "Evidence: Expert review" in html and "Evidence: Case series" in html
    assert "[owner-attested: text not opened]" in html and "Whole-gene safety screen (20 genes)" in html
    assert html.count("sets no dose and no cost") >= 16


def test_carriers_get_a_reproductive_note_each_and_nothing_is_withheld(carrier, baseline):
    from wellness import supplement_dashboard as dash
    assert {carrier["safety"][g]["reading"] for g in GENES} == {"carrier"} and carrier["safety_blocks"] == [] and not carrier["tiers"]["indicated"]
    assert _products(carrier) == _products(baseline) and carrier["total_estimated_cost_usd_monthly"] == baseline["total_estimated_cost_usd_monthly"]
    notes = [r for r in carrier["tiers"]["informational"] if r.get("decision") == ss.DECISION_CARRIER]
    assert len(notes) == 16 and all(r["monthly_cost_usd"] == 0 for r in notes)
    html = sup.render_supplements_html(carrier, "synthetic")
    assert "Carrier notes (16)" in html and "Genotype notes: no supplement recommended (16)" not in html
    assert "Genotype notes: no supplement recommended (1)" in html and dash._is_carrier_note(notes[0])


def test_unread_genes_are_refused_withhold_nothing_and_are_never_shown_as_clear(unread, baseline):
    refused = [g for g in GENES if unread["safety"][g]["state"] == ss.REFUSED]
    assert len(refused) == 16 and unread["n_safety_refused"] == len(refused) and unread["safety_blocks"] == []
    assert _products(unread) == _products(baseline) and not unread["tiers"]["indicated"]
    html = sup.render_supplements_html(unread, "synthetic")
    assert "Not assessed (refused)" in html and "never means clear" in html


def test_the_baseline_fixture_reads_every_gene_and_keeps_a_priced_stack(baseline):
    """The common rule SNPs inside TMPRSS6, TCN2, CYP2R1 and VDR must not turn their genes into findings: an emptied stack is the regression."""
    assert [baseline["safety"][g]["state"] for g in ss.GENES] == [ss.NOT_TRIGGERED] * 20 and baseline["n_safety_refused"] == 0
    assert baseline["n_supplements"] >= 10 and baseline["total_estimated_cost_usd_monthly"] > 80
    assert {"Gentle Iron (bisglycinate)", "Methylcobalamin B12", "Vitamin D3 + K2 (MK-7)", "Zinc Picolinate"} <= _products(baseline)


# ── a measurement beside a treatable genotype ──────────────────────────────────────────────────────────────────────────
def _labs(tmp_path, **vals):
    from wellness import bloodwork as bw
    p = tmp_path / "labs.json"
    p.write_text(json.dumps(vals))
    return bw.compare_bloodwork(str(p), None, None, {"sex": "male", "age": 40})


def test_a_measured_low_b12_beside_a_b12_condition_is_a_caution_not_a_product(tmp_path):
    res = _stack("TREATABLE-AFFECTED", _labs(tmp_path, vitamin_b12=150))
    card = next(r for r in res["tiers"]["caution"] if r.get("rule_id") == "lab_vitamin_b12")
    assert card["dose"] == "—" and card["monthly_cost_usd"] == 0 and card["decision"] == "blocked_by_gene_result"
    assert "Vitamin B12 (oral) for a measured low B12" not in _products(res)


def test_a_measured_low_folate_beside_a_folinic_acid_condition_is_not_met_with_folic_acid(tmp_path):
    res = _stack("TREATABLE-AFFECTED", _labs(tmp_path, folate=2.5))
    cards = [r for t in ("indicated", "caution") for r in res["tiers"][t] if r.get("rule_id") == "lab_folate"]
    assert len(cards) == 1 and cards[0]["tier"] == "caution" and cards[0]["decision"] == "blocked_by_gene_result"
    plain = _stack("RULES", _labs(tmp_path, folate=2.5))
    assert next(r for r in plain["tiers"]["indicated"] if r.get("rule_id") == "lab_folate")["tier"] == "indicated"


def test_a_measured_low_vitamin_d_beside_active_vitamin_d_conditions_is_a_caution_with_its_own_note(tmp_path):
    br = _labs(tmp_path, vitamin_d=14)
    br["status"], br["rows"] = "ok", [{"trait": "25-OH Vitamin D", "actual_tier": "Very low"}]     # the bloodwork page's own grading row
    res = _stack("TREATABLE-AFFECTED", br)
    assert "Vitamin D3 (cholecalciferol) for a measured low 25(OH)D" not in _products(res)
    assert next(r for r in res["tiers"]["caution"] if r.get("rule_id") == "lab_vitamin_d")["monthly_cost_usd"] == 0
    msg = " ".join(res["bloodwork_notes"])
    assert "CYP2R1/CYP27B1/VDR result above" in msg and "CYP24A1" not in msg and "clinician-directed treatment" in msg


def test_the_ordinary_lab_cards_are_unchanged_without_a_treatable_finding(tmp_path):
    res = _stack("RULES", _labs(tmp_path, vitamin_d=14, vitamin_b12=150))
    ids = {r["rule_id"] for r in res["tiers"]["recommended"]}
    assert {"lab_vitamin_d", "lab_vitamin_b12"} <= ids


def test_the_plan_headline_leads_with_a_treatable_condition(affected, baseline):
    from report import personalized_plan as pp
    head = pp._supp_headline(affected)
    assert head.startswith("16 treatable conditions found, clinician-directed: ") and "ALDH7A1" in head and head.endswith(", ...")
    assert "treatable" not in pp._supp_headline(baseline)


def test_the_report_section_lists_the_indicated_cards_and_summarises_the_treatable_genes(affected):
    html = sup.render_report_section(affected)
    assert "Indicated" in html and "CYP27B1" in html and "16 vitamin-treatable condition genes" in html


def test_with_the_screening_table_loaded_every_fixture_variant_still_reads_as_affected():
    """The engine lets reference/clinvar (another weekly release) outrank the vendored snapshot; the fixture variants are chosen so both call them 2 stars."""
    from risk.clinical_variants import load_clinvar_table
    table = load_clinvar_table("grch38")
    if not table:
        pytest.skip("the ClinVar screening table is not installed")
    path = FIXTURES / "SYN-SUPP-TREATABLE-AFFECTED.snp-indel.genome.vcf.gz"
    ex = ss.screen_safety_genes(str(path), "grch38", inferred_sex="male", assay_scope="WGS", mask=None)
    got = ss.assess_supplement_safety(None, ex, assay="WGS", inferred_sex="male")["genes"]
    assert {g: got[g]["reading"] for g in GENES} == {g: "biallelic" for g in GENES}


def test_two_alleles_of_a_real_one_two_genotype_are_each_heterozygous():
    from risk.clinical_variants import zygosity_for_alt
    assert [zygosity_for_alt("1/2:20,10,10:40:99", ai, "1", 100) for ai in (1, 2)] == ["heterozygous", "heterozygous"]

