# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phase-aware reading of two pathogenic variants in a recessive gene (whole-genome files that carry phase).

SYNTHETIC GENOTYPES -- NOT A REAL PERSON. Variants are ClinVar records cut from the vendored snapshots.

A recessive condition needs a pathogenic variant on BOTH copies of the gene. Two different heterozygous pathogenic variants therefore fit it only if they lie on
different copies. An unphased file cannot say, and the reading stays "may lie on different copies". A phased file can, but only a NAMED phase set is trusted: two
calls phased into the same phase set (a FORMAT `PS` tag, or GATK's `PID`) say whether the variants share a copy. Phased genotypes with no named set are never compared
(callers differ on what a missing tag means, and a wrong "different copies" call would put an affected-consistent headline on a possible carrier). Two different alleles
at one position (a `1/2` genotype) are on different copies whatever the phasing. What is pinned:

  * `phase_of` (shared with the supplement safety layer: its shape and values are a contract), the row phase, the relation function and the allele grouping;
  * each end-to-end case on a real recessive gene: unphased, trans, cis, different phase sets, no named set, homozygous;
  * the sentence the page prints says only what the file contains and never contradicts the authored text;
  * conditions that do not opt in (every original condition) are untouched.
"""
from __future__ import annotations

import copy
import json
import re

import pytest

from report.gene_detection_html import _PHASE_TEXT, build_gene_detection_html
from report.urologic_detection_html import build_urologic_detection_html
from risk.gene_detection import analyze_gene_detection, detect, load_registry
from risk.gene_detection.detect import READ_BACKED, _allele_groups, _row_phase, phase_of, phase_relation
from tools import build_urologic_conditions as B
from tools import uro_readings as U

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
REG = load_registry()
AR = [cid for cid, c in REG["conditions"].items() if c.section == "urologic" and c.inheritance == "autosomal recessive"]
CID = "uro_hpse2"
#: the state the authored reading gives two copies of one variant; the phased two-variant reading takes it (`state_phased`)
TWO_COPIES_STATE = json.loads((U.READINGS_DIR / f"{CID}.json").read_text(encoding="utf-8"))["readings"]["affected"]["state"]


def _row(site="10:100:A", alt=1, gt="0|1", ps=None, site_alts=(1,)):
    """A row's `phase`, built the way the screen builds it."""
    fmt, sample = ("GT:PS", f"{gt}:{ps}") if ps else ("GT", gt)
    chrom, pos, ref = site.split(":")
    return {"phase": _row_phase(fmt, sample, alt, {"chrom": chrom, "pos": int(pos), "ref": ref})}


# ── phase_of: the shared contract ──────────────────────────────────────────────────────────────────────────────────────────────
def test_phase_of_reads_haplotype_and_phase_set_and_refuses_unphased():
    assert phase_of("GT:PS", "0|1:55", 1) == {"phased": True, "phase_set": "55", "alt_haplotypes": [1]}
    assert phase_of("GT", "1|0", 1) == {"phased": True, "phase_set": None, "alt_haplotypes": [0]}
    assert phase_of("GT:PS", "0/1:55", 1)["phased"] is False and phase_of("GT:PS", "0/1:55", 1)["alt_haplotypes"] == []
    assert phase_of("GT:PS", "1|1:55", 1)["alt_haplotypes"] == [0, 1]                            # a homozygous call has both haplotypes
    assert phase_of("GT:PS", "1|2:55", 2) == {"phased": True, "phase_set": "55", "alt_haplotypes": [1]}
    assert phase_of("GT:PS", "0|1:.", 1)["phase_set"] is None and phase_of("GT", "", 1)["phased"] is False


def test_phase_of_takes_gatks_phasing_group_when_there_is_no_ps():
    """GATK HaplotypeCaller writes its physical-phasing group as PID: genotypes are phased `|` only within one PID."""
    assert phase_of("GT:PGT:PID", "0|1:0|1:33444_G_T", 1)["phase_set"] == "33444_G_T"
    assert phase_of("GT:PS:PID", "0|1:55:33444_G_T", 1)["phase_set"] == "55"                  # an explicit PS wins
    assert phase_of("GT:PID", "0|1:.", 1)["phase_set"] is None


def test_a_row_phase_adds_the_position_and_every_alternate_the_genotype_carries():
    rec = {"chrom": "10", "pos": 100, "ref": "A"}
    d = _row_phase("GT:PS", "0|1:777", 1, rec)
    assert d == {"phased": True, "phase_set": "777", "alt_haplotypes": [1], "alt_index": 1, "site": "10:100:A", "site_alts": [1]}
    assert _row_phase("GT", "1/2", 2, rec)["site_alts"] == [1, 2] and _row_phase("GT", "0/1", 1, rec)["phased"] is False
    assert _row_phase("", "", 1, rec)["phased"] is False and _row_phase("", "", 1, rec)["site_alts"] == []


# ── the relation function and the allele grouping ───────────────────────────────────────────────────────────────────────────
def test_two_alleles_at_one_position_are_on_different_copies_phased_or_not():
    a = _row(site="10:100:A", alt=1, gt="1/2", site_alts=(1, 2))
    b = _row(site="10:100:A", alt=2, gt="1/2", site_alts=(1, 2))
    assert phase_relation(a, b) == ("trans", "two alleles at one position")
    same = _row(site="10:100:A", alt=1, gt="0/1")
    assert phase_relation(same, _row(site="10:100:A", alt=1, gt="0/1"))[0] == "unknown"        # the same allele is not a pair


@pytest.mark.parametrize("ga,gb,psa,psb,expect", [
    ("1|0", "0|1", "5", "5", ("trans", READ_BACKED)),
    ("1|0", "1|0", "5", "5", ("cis", READ_BACKED)),
    ("0|1", "0|1", "5", "5", ("cis", READ_BACKED)),
    ("1|0", "0|1", None, None, ("unknown", "none")),                                  # phased but no named set: never compared
    ("1|0", "1|0", None, None, ("unknown", "none")),
    ("1|0", "0|1", "5", "6", ("unknown", "none")),                                    # different phase sets say nothing about each other
    ("1|0", "0|1", "5", None, ("unknown", "none")),                                   # a named set and an untagged genotype are not one set
    ("0/1", "0|1", None, "5", ("unknown", "none")),                                   # one unphased genotype
    ("0/1", "0/1", None, None, ("unknown", "none")),
    ("1|1", "0|1", "5", "5", ("unknown", "none")),                                    # a homozygous call has no single haplotype to compare
])
def test_phase_relation_of_two_variants(ga, gb, psa, psb, expect):
    a, b = _row(site="10:100:A", gt=ga, ps=psa), _row(site="10:200:C", gt=gb, ps=psb)
    assert phase_relation(a, b) == expect and phase_relation(b, a) == expect


def test_only_a_named_phase_set_merges_variants_into_one_copy():
    a, b = _row(site="10:100:A", gt="1|0", ps="5"), _row(site="10:200:C", gt="1|0", ps="5")
    assert len(_allele_groups([a, b])) == 1
    s, t = _row(site="10:100:A", gt="1|0"), _row(site="10:200:C", gt="1|0")             # cis, but no named set
    assert len(_allele_groups([s, t])) == 2
    u, v = _row(site="10:100:A", gt="0/1"), _row(site="10:200:C", gt="0/1")
    assert len(_allele_groups([u, v])) == 2
    c = _row(site="10:300:G", gt="0|1", ps="5")
    assert len(_allele_groups([a, b, c])) == 2                                        # two cis variants and one on the other copy


# ── end to end, on a real recessive gene ───────────────────────────────────────────────────────────────────────────────────
def _pair():
    pl = U._plp_annotations(REG["conditions"][CID].genes[0])
    assert len(pl) >= 2
    return pl[0], pl[1]


def _run(tmp_path, a, b, gta, gtb, fmt="GT:AD:DP:GQ", suffix_a=":20,20:40:99", suffix_b=":20,20:40:99", cid=CID):
    gene = REG["conditions"][cid].genes[0]
    m = detect.load_model(gene)
    lo, hi = m.span_g()
    lines = []
    for x, gt, suf in ((a, gta, suffix_a), (b, gtb, suffix_b)):
        lines.append(f"chr{x['chrom']}\t{x['pos']}\t.\t{x['ref']}\t{x['alt']}\t50\tPASS\t.\t{fmt}\t{gt}{suf}\n")
    lines.append(f"chr{m.chrom}\t{lo}\t.\tN\t<*>\t.\t.\tEND={hi};MinDP=30\tGT:DP:GQ\t0/0:30:60\n")
    p = tmp_path / "s.vcf"
    p.write_text(HDR + "".join(sorted(lines, key=lambda ln: (ln.split("\t")[0], int(ln.split("\t")[1])))))
    res = analyze_gene_detection(str(p), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=[cid])
    return res, res["conditions"][cid]


def test_unphased_two_variants_stay_possibly_biallelic_with_no_phase_claim(tmp_path):
    a, b = _pair()
    _res, c = _run(tmp_path, a, b, "0/1", "0/1")
    (f,) = c["genotype_findings"]
    assert f["id"] == f"{CID}_biallelic" and f["phase"] == {"relation": "unknown", "basis": "none"}
    assert "may lie on different copies" in f["headline"]
    assert f["state"] == "risk" and c["status"] == "genotype_detected"


def test_the_phased_two_variant_rule_takes_the_state_of_two_copies_not_of_one_unphased_pair():
    """`state_phased` is the state of two copies of one variant: where the file shows both copies carry a variant, the reading is as strong as the homozygous one. The
    authored readings all use `risk` today (PREREGISTRATION D7), so the copy is pinned on a reading whose two-copies state is made `affected` in memory."""
    rec = next(r for r in U.production_records() if U.record_id(r) == CID)
    obj = json.loads((U.READINGS_DIR / f"{CID}.json").read_text(encoding="utf-8"))
    for state in ("affected", "risk"):
        o = copy.deepcopy(obj)
        o["readings"]["affected"]["state"] = state
        o["readings"]["biallelic_possible"]["state"] = "risk"
        entry = B.condition_entry(o, rec)
        bi = next(r for r in entry["genotype_rules"] if r["id"] == f"{CID}_biallelic")
        assert bi["state"] == "risk" and bi["state_phased"] == state, (state, bi["state"], bi["state_phased"])


def test_variants_phased_onto_different_copies_by_a_named_set_confirm_both_copies(tmp_path):
    a, b = _pair()
    res, c = _run(tmp_path, a, b, "1|0", "0|1", fmt="GT:PS:AD:DP:GQ", suffix_a=":900:20,20:40:99", suffix_b=":900:20,20:40:99")
    (f,) = c["genotype_findings"]
    assert f["phase"] == {"relation": "trans", "basis": READ_BACKED}
    assert f["id"] == f"{CID}_biallelic" and "one on each copy of the gene" in f["headline"] and f["state"] == TWO_COPIES_STATE
    assert "cannot show" not in f["text"] and "may lie" not in f["headline"]                         # the authored limit no longer applies
    assert c["status"] == "genotype_detected" and c["headline_state"] == TWO_COPIES_STATE
    html = build_urologic_detection_html(dict(res, conditions=res["conditions"]))
    assert _PHASE_TEXT[("trans", READ_BACKED)] in re.sub(r"&#x27;", "'", html)


def test_gatks_phasing_group_counts_as_a_named_phase_set(tmp_path):
    a, b = _pair()
    _res, c = _run(tmp_path, a, b, "1|0", "0|1", fmt="GT:PGT:PID:DP:GQ", suffix_a=":1|0:55_A_G:40:99", suffix_b=":0|1:55_A_G:40:99")
    assert c["genotype_findings"][0]["phase"] == {"relation": "trans", "basis": READ_BACKED}
    d = tmp_path / "other"
    d.mkdir()
    _res, c = _run(d, a, b, "1|0", "0|1", fmt="GT:PGT:PID:DP:GQ", suffix_a=":1|0:55_A_G:40:99", suffix_b=":0|1:77_C_T:40:99")
    assert c["genotype_findings"][0]["phase"]["relation"] == "unknown"                              # different groups are not compared


def test_variants_a_named_set_puts_on_one_copy_are_a_carrier_not_affected(tmp_path):
    a, b = _pair()
    res, c = _run(tmp_path, a, b, "1|0", "1|0", fmt="GT:PS:AD:DP:GQ", suffix_a=":900:20,20:40:99", suffix_b=":900:20,20:40:99")
    (f,) = c["genotype_findings"]
    assert f["id"] == f"{CID}_carrier" and f["counts_as_detected"] is False and f["phase"] == {"relation": "cis", "basis": READ_BACKED}
    assert {v["hgvs_c"] for v in f["variants"]} == {a["hgvs_c"], b["hgvs_c"]}                       # both variants are listed, on the one copy
    assert c["status"] in ("carrier_detected", "reading_only")
    html = build_urologic_detection_html(res)
    assert _PHASE_TEXT[("cis", READ_BACKED)] in re.sub(r"&#x27;", "'", html)


@pytest.mark.parametrize("gta,gtb", [("1|0", "0|1"), ("1|0", "1|0"), ("0|1", "1|0")])
def test_phased_genotypes_with_no_named_set_are_never_compared(tmp_path, gta, gtb):
    """A `|` genotype with no PS (or PID) says nothing a decision may rest on: the file may phase statistically, or write `|` for every heterozygote. Cis would
    HIDE a possibly affected genotype and trans would CREATE one, so neither is read: the result is exactly the unphased result."""
    a, b = _pair()
    _res, c = _run(tmp_path, a, b, gta, gtb)
    (f,) = c["genotype_findings"]
    assert f["id"] == f"{CID}_biallelic" and f["phase"] == {"relation": "unknown", "basis": "none"}
    assert "may lie on different copies" in f["headline"] and f["state"] == "risk"
    assert "gd-phase" not in build_urologic_detection_html(_res)


def test_different_phase_sets_are_not_compared(tmp_path):
    a, b = _pair()
    _res, c = _run(tmp_path, a, b, "1|0", "1|0", fmt="GT:PS:AD:DP:GQ", suffix_a=":900:20,20:40:99", suffix_b=":901:20,20:40:99")
    (f,) = c["genotype_findings"]
    assert f["id"] == f"{CID}_biallelic" and f["phase"]["relation"] == "unknown"


def test_a_homozygous_call_is_unchanged_by_phase(tmp_path):
    a, _b = _pair()
    gene = REG["conditions"][CID].genes[0]
    m = detect.load_model(gene)
    lo, hi = m.span_g()
    p = tmp_path / "s.vcf"
    p.write_text(HDR + f"chr{a['chrom']}\t{a['pos']}\t.\t{a['ref']}\t{a['alt']}\t50\tPASS\t.\tGT:PS:DP:GQ\t1|1:900:40:99\n"
                 + f"chr{m.chrom}\t{lo}\t.\tN\t<*>\t.\t.\tEND={hi};MinDP=30\tGT:DP:GQ\t0/0:30:60\n")
    c = analyze_gene_detection(str(p), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=[CID])["conditions"][CID]
    assert [f["id"] for f in c["genotype_findings"]] == [f"{CID}_homozygous"] and "phase" not in c["genotype_findings"][0]


@pytest.mark.parametrize("cid", AR)
def test_every_recessive_urologic_condition_opts_in_and_has_a_phase_known_text(cid):
    rules = {r["id"]: r for r in REG["conditions"][cid].genotype_rules}
    bi, car = rules[f"{cid}_biallelic"], rules[f"{cid}_carrier"]
    assert all(q.get("phase_aware") for q in bi["requires"]) and all(q.get("phase_aware") for q in car["requires"])
    assert any(q.get("phase_aware") for q in car["excludes"]) and not any(q.get("phase_aware") for q in rules[f"{cid}_homozygous"]["requires"])
    assert bi["headline_phased"].endswith(".") and "one on each copy" in bi["headline_phased"]
    assert bi.get("text_phased"), (cid, "the authored two-variant text has no separable 'a file cannot show which copy' sentence: split it into two sentences")
    assert not (U.PHASE_TOPIC.search(bi["text_phased"]) and U.PHASE_LIMIT.search(bi["text_phased"]) and "cannot" in bi["text_phased"]), cid


def test_the_original_conditions_never_opt_in_and_their_findings_carry_no_phase(tmp_path):
    for cid, c in REG["conditions"].items():
        if c.section == "urologic" or cid in {"msud_bckdha", "msud_bckdhb", "msud_dbt", "dld_e3", "pah_eif2ak4"}:     # the 2026-11-28 recessive conditions read phase on purpose
            continue
        for r in c.genotype_rules:
            assert not any(q.get("phase_aware") for q in list(r.get("requires", [])) + list(r.get("excludes", []))), (cid, r["id"])
    # the HFE compound reading, with its two variants phased onto ONE copy by a named set, still fires exactly as it does unphased
    from risk.gene_detection.clinvar_snapshot import load_snapshot
    c282y = next(r for r in load_snapshot("HFE").records() if r.title.split(":", 1)[-1].startswith("c.845G>A "))
    h63d = next(r for r in load_snapshot("HFE").records() if r.title.split(":", 1)[-1].startswith("c.187C>G "))
    outs = []
    for k, (ga, gb) in enumerate((("0/1", "0/1"), ("1|0", "1|0"))):
        d = tmp_path / f"h{k}"
        d.mkdir()
        p = d / "s.vcf"
        p.write_text(HDR + "".join(f"chr{r.chrom}\t{r.pos}\t.\t{r.ref}\t{r.alt}\t50\tPASS\t.\tGT:PS:AD:DP:GQ\t{g}:900:20,20:40:99\n"
                                   for r, g in sorted(((c282y, ga), (h63d, gb)), key=lambda x: x[0].pos)))
        c = analyze_gene_detection(str(p), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=["hfe_hh"])["conditions"]["hfe_hh"]
        outs.append([(f["id"], f["headline"], f["state"]) for f in c["genotype_findings"]])
        assert all("phase" not in f for f in c["genotype_findings"])
    assert outs[0] == outs[1] and outs[0]


def test_the_page_prints_no_phase_sentence_without_phase_and_the_original_section_has_none(tmp_path):
    a, b = _pair()
    res, c = _run(tmp_path, a, b, "0/1", "0/1")
    assert "In this file:" not in build_urologic_detection_html(res)
    assert "gd-phase" not in build_gene_detection_html(res)
