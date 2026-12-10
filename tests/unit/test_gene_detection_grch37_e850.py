# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gene-detection screen runs on a GRCh37 callset (ledger E-850, 2026-12-05; Lane C's E-795). SYNTHETIC callsets; no real person.

The registry (transcripts, exon windows, per-gene ClinVar snapshots) is in GRCh38 coordinates. `data/gene_detection/grch37_lift.json` (tools/builders/build_gene_detection_grch37.py) records, per gene, the
stretches where GRCh37 and GRCh38 carry identical reference bases at a fixed offset, so every registry coordinate moves by that offset. A gene with a coding base the assemblies spell differently is NOT lifted:
its conditions say so and are not assessed. These tests pin that, and that the same person on either build gets the same finding.
"""
from __future__ import annotations

import json

import pytest

from risk.gene_detection import detect as D
from risk.gene_detection.clinvar_snapshot import DATA_DIR, lift_offset, load_lift, load_snapshot


def _lift() -> dict:
    return load_lift(DATA_DIR)


def test_every_lifted_gene_keeps_its_protein_on_grch37():
    genes = sorted(_lift()["genes"])
    assert len(genes) >= 120
    bad = {g: D.load_model(g, build="grch37").check() for g in genes}
    assert not {g: p for g, p in bad.items() if p}, "a lifted gene's GRCh37 model no longer translates to the registry's protein"


def test_a_gene_that_is_not_lifted_is_listed_with_its_reason_and_refused():
    un = _lift()["unlifted"]
    assert set(un) == {"GDF2", "HNF1B", "SLC46A1"} and all(un.values())
    for g in un:
        assert not D.gene_lifted(g, "grch37")
        with pytest.raises(KeyError):
            D.load_model(g, build="grch37")
    assert all(D.gene_lifted(g, "grch38") for g in un)


def test_the_lifted_model_is_the_grch38_model_moved_by_a_constant_offset():
    m38, m37 = D.load_model("BRCA1"), D.load_model("BRCA1", build="grch37")
    offs = {b[0] - a[0] for a, b in zip(m38.exons_g, m37.exons_g, strict=True)} | {b[1] - a[1] for a, b in zip(m38.exons_g, m37.exons_g, strict=True)}
    assert len(offs) == 1 and next(iter(offs)) != 0
    assert (m37.cds_start_g - m38.cds_start_g) == next(iter(offs))


def test_snapshot_positions_move_by_the_same_offset():
    s38, s37 = load_snapshot("BRCA1"), load_snapshot("BRCA1", build="grch37")
    assert s37 is not None and len(s37) >= 0.95 * len(s38)
    by38 = {r.vcv: r for r in s38.records()}
    moved = [(by38[r.vcv], r) for r in s37.records() if r.vcv in by38]
    assert len(moved) == len(s37) and all(isinstance(b.pos - a.pos, int) for a, b in moved)
    a0, b0 = moved[0]
    assert b0.pos - a0.pos == lift_offset("BRCA1", min(a0.pos, a0.pos), a0.pos + len(a0.ref) - 1)


def _vcf(tmp_path, build, gene, rec):
    """A one-record callset at the record's position on `build`: DeepVariant-style columns, genotype 0/1."""
    m = D.load_model(gene, build=build)
    off = m.exons_g[0][0] - D.load_model(gene).exons_g[0][0] if build == "grch37" else 0
    chrom = m.chrom
    pos = rec.pos + (off if build == "grch37" else 0)
    p = tmp_path / f"{build}.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                 f"{chrom}\t{pos}\t.\t{rec.ref}\t{rec.alt}\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:40:60:20,20\n")
    return str(p)


def test_the_same_pathogenic_variant_is_found_on_both_builds(tmp_path):
    reg = D.load_registry()
    cid = next(c for c, v in reg["conditions"].items() if "BRCA1" in v.genes)
    rec = next(r for r in load_snapshot("BRCA1").records() if r.stars >= 2 and r.significance == "Pathogenic" and len(r.ref) == 1 and len(r.alt) == 1)
    out = {}
    for build in ("grch38", "grch37"):
        res = D.analyze_gene_detection(_vcf(tmp_path, build, "BRCA1", rec), build, conditions=[cid], inferred_sex="female", clinvar_table=None)
        assert res["available"] and res["build"] == build, res.get("reason")
        c = res["conditions"][cid]
        out[build] = (c["status"], c["n_pathogenic"], sorted(r["hgvs_c"] for r in c["attention"]))
    assert out["grch37"] == out["grch38"] and out["grch38"][1] == 1, out


def test_a_condition_with_an_unlifted_gene_is_not_assessed_with_the_reason(tmp_path):
    reg = D.load_registry()
    cid = next(c for c, v in reg["conditions"].items() if v.genes and all(g == "HNF1B" for g in v.genes))
    vcf = tmp_path / "x.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n")
    res = D.analyze_gene_detection(str(vcf), "grch37", conditions=[cid], clinvar_table=None)
    c = res["conditions"][cid]
    assert c["status"] == "not_assessed" and "could not be read on GRCh37" in c["not_assessed_reason"]


def test_other_builds_are_still_refused(tmp_path):
    res = D.analyze_gene_detection(str(tmp_path / "none.vcf"), "grch36", conditions=None)
    assert res["available"] is False and "GRCh37 or GRCh38" in res["reason"]


def test_lift_file_names_its_method_and_stays_small():
    doc = json.loads((DATA_DIR / "grch37_lift.json").read_text())
    assert doc["from"] == "GRCh38" and doc["to"] == "GRCh37" and "Ensembl" in doc["method"]
    assert (DATA_DIR / "grch37_lift.json").stat().st_size < 400_000


# ── a base GRCh37 spells differently from the registry (ledger E-852): read in the file's terms, translated to the registry's allele ─────────────────────────────────────────────────────────────────────
def _exon_diffs():
    out = {}
    in_a_condition = {g for c in D.load_registry()["conditions"].values() for g in c.genes}
    for g, v in _lift()["genes"].items():
        if g not in in_a_condition:
            continue
        m38 = D.load_model(g)
        for k, b37 in v["diffs"].items():
            pos38 = int(k)
            if any(lo <= pos38 <= hi for lo, hi in m38.exons_g):
                out[g] = (pos38, b37)
                break
    return out


EXON_DIFFS = _exon_diffs()


def _cond_for(gene):
    return next(c for c, v in D.load_registry()["conditions"].items() if gene in v.genes)


def _write(tmp_path, name, chrom, lines):
    p = tmp_path / f"{name}.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + "\n".join(f"{chrom}\t{ln}" for ln in lines) + "\n")
    return str(p)


def _rows(res, gene, pos):
    g = res["genes"][gene]
    return [r for r in g["attention"] + g["other"] if r["pos"] == pos]


def test_the_screened_genes_with_an_exon_base_the_assemblies_spell_differently_are_covered():
    assert set(EXON_DIFFS) >= {"APOB", "DSP", "F5", "FBN1", "FREM2", "G6PD", "RBM20", "TTN"}


@pytest.mark.parametrize("gene", sorted(EXON_DIFFS))
def test_hom_ref_on_grch37_is_the_registrys_alt_allele_and_matches_grch38(tmp_path, gene):
    pos38, b37 = EXON_DIFFS[gene]
    m38, m37 = D.load_model(gene), D.load_model(gene, build="grch37")
    b38 = m38.plus_base(pos38)
    pos37 = next(q for q, (x, _y) in m37.assembly_differences.items() if x == b37 and abs(q - pos38) < 5_000_000 and m37.assembly_differences[q][1] == b38)
    want = m38.annotate(pos38, b38, b37).hgvs_c
    chrom, cid = m38.chrom, _cond_for(gene)
    # GRCh38 callset: the person is homozygous for the registry's alt base
    r38 = D.analyze_gene_detection(_write(tmp_path, "a38", chrom, [f"{pos38}\t.\t{b38}\t{b37}\t50\tPASS\t.\tGT:DP:GQ:AD\t1/1:40:60:0,40"]), "grch38", conditions=[cid], clinvar_table=None)
    # GRCh37 gVCF-style callset: a reference block at adequate depth, genotype 0/0 against GRCh37's own base
    blk = f"{pos37}\t.\t{b37}\t<NON_REF>\t.\tPASS\tEND={pos37};MinDP=40\tGT:DP:GQ\t0/0:40:99"
    r37 = D.analyze_gene_detection(_write(tmp_path, "a37", chrom, [blk]), "grch37", conditions=[cid], clinvar_table=None)
    a, b = _rows(r38, gene, pos38), _rows(r37, gene, pos37)
    assert len(a) == 1 and len(b) == 1, (gene, a, b)
    assert a[0]["hgvs_c"] == b[0]["hgvs_c"] == want and a[0]["zygosity"] == b[0]["zygosity"] == "homozygous"
    assert any("GRCh37 spells this base" in f for f in b[0]["quality_flags"])


@pytest.mark.parametrize("gene", sorted(EXON_DIFFS))
def test_a_grch37_record_carrying_the_registrys_own_base_is_no_variant(tmp_path, gene):
    pos38, b37 = EXON_DIFFS[gene]
    m38, m37 = D.load_model(gene), D.load_model(gene, build="grch37")
    b38 = m38.plus_base(pos38)
    pos37 = next(q for q, (x, y) in m37.assembly_differences.items() if x == b37 and y == b38 and abs(q - pos38) < 5_000_000)
    rec = f"{pos37}\t.\t{b37}\t{b38}\t50\tPASS\t.\tGT:DP:GQ:AD\t1/1:40:60:0,40"
    res = D.analyze_gene_detection(_write(tmp_path, "b37", m38.chrom, [rec]), "grch37", conditions=[_cond_for(gene)], clinvar_table=None)
    assert _rows(res, gene, pos37) == []
    het = rec.replace("1/1:40:60:0,40", "0/1:40:60:20,20")                     # one copy of each: one copy carries the registry's alt base
    r2 = D.analyze_gene_detection(_write(tmp_path, "c37", m38.chrom, [het]), "grch37", conditions=[_cond_for(gene)], clinvar_table=None)
    got = _rows(r2, gene, pos37)
    assert len(got) == 1 and got[0]["zygosity"] == "heterozygous" and got[0]["hgvs_c"] == m38.annotate(pos38, b38, b37).hgvs_c


def test_a_variant_only_file_does_not_make_up_the_genotype(tmp_path):
    gene = "F5"
    pos38, b37 = EXON_DIFFS[gene]
    m38, m37 = D.load_model(gene), D.load_model(gene, build="grch37")
    other = m37.exons_g[0][0] + 5
    res = D.analyze_gene_detection(_write(tmp_path, "v37", m38.chrom, [f"{other}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:40:60:20,20"]), "grch37", conditions=[_cond_for(gene)], clinvar_table=None)
    pos37 = next(iter(m37.assembly_differences))
    assert _rows(res, gene, pos37) == []
    assert res["genes"][gene]["skipped"].get("assembly_difference_unread", 0) >= 1


# ── calls where short reads cannot be placed uniquely (ledger E-853) ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _one_call(tmp_path, build, gene, pos38, alt_letter=None):
    m38 = D.load_model(gene)
    m = D.load_model(gene, build=build)
    off = 0
    if build == "grch37":
        off = next(b[0] - a[0] for a, b in zip(m38.exons_g, m.exons_g, strict=True) if a[0] <= pos38 <= a[1])
    pos = pos38 + off
    ref = m38.plus_base(pos38)
    alt = alt_letter or next(x for x in "ACGT" if x != ref)
    chrom = "chr" + m.chrom if build == "grch38" else m.chrom
    return _write(tmp_path, f"p{build}{pos}", chrom, [f"{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:40:60:20,20"]), pos


def test_the_table_marks_the_known_paralog_stretches():
    reg = D._paralog_doc()["regions"]
    assert {"NOTCH2", "PKD1", "PMS2", "VWF"} <= set(reg)
    assert any(lo <= 120029949 <= hi for lo, hi in D.paralog_regions("NOTCH2")) and any(lo <= 120029924 <= hi for lo, hi in D.paralog_regions("NOTCH2"))
    assert "BRCA1" in reg and len(reg["BRCA1"]) <= 2                  # a mostly unique gene has almost none


@pytest.mark.parametrize("build", ["grch38", "grch37"])
def test_a_call_in_a_paralog_stretch_is_kept_and_marked_low(tmp_path, build):
    vcf, pos = _one_call(tmp_path, build, "NOTCH2", 120029949)
    res = D.analyze_gene_detection(vcf, build, conditions=[_cond_for("NOTCH2")], clinvar_table=None)
    rows = _rows(res, "NOTCH2", pos)
    assert len(rows) == 1, "the call must stay in the result"
    r = rows[0]
    assert r["paralog_region"] is True and r["call_confidence"] == "Low" and D.PARALOG_FLAG in r["quality_flags"]


@pytest.mark.parametrize("build", ["grch38", "grch37"])
def test_a_call_in_unique_sequence_is_not_marked(tmp_path, build):
    m38 = D.load_model("BRCA1")
    reg = D.paralog_regions("BRCA1")
    pos38 = next(p for lo, hi in m38.exons_g for p in range(lo + 2, hi - 2) if not any(a <= p <= b for a, b in reg))
    vcf, pos = _one_call(tmp_path, build, "BRCA1", pos38)
    res = D.analyze_gene_detection(vcf, build, conditions=[_cond_for("BRCA1")], clinvar_table=None)
    rows = _rows(res, "BRCA1", pos)
    assert len(rows) == 1 and rows[0]["paralog_region"] is False and rows[0]["call_confidence"] is None and D.PARALOG_FLAG not in rows[0]["quality_flags"]
