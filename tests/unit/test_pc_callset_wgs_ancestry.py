# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancestry panel read from a whole-genome VCF/gVCF, and the call made from it (`ancestry/pc_callset.py`, `ancestry/pc_call.py`, 2026-12-02). A SYNTHETIC PANEL AND SYNTHETIC FILES, NOT REAL PEOPLE.

Before this, a whole-genome file reduced to the curated rsIDs held almost none of the panel's SNPs and the ancestry answer was "no call, install the 1000G PCA reference"
even with the panel installed. These tests write a small gVCF at the panel's positions and require the same coordinates and the same call as projecting the true genotypes directly.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ancestry import pc_call, pc_callset
from ancestry import pc_model as M
from ancestry import pc_panel as P
from ancestry import pc_projection as PP
from core import evidence

pysam = pytest.importorskip("pysam")

M_SNPS = 1500


def _world(n=160, m=M_SNPS, seed=21):
    rng = np.random.default_rng(seed)
    anc = rng.uniform(0.15, 0.85, m)
    pops = {"EUR": rng.beta(anc * 19, (1 - anc) * 19), "AFR": rng.beta(anc * 19, (1 - anc) * 19)}
    g = np.vstack([rng.binomial(2, pops["EUR"], (n // 2, m)), rng.binomial(2, pops["AFR"], (n // 2, m))]).astype(np.int8)
    freq = np.clip(g.mean(axis=0) / 2, 0.06, 0.94)
    ref = rng.choice(list("AC"), m)
    alt = np.where(ref == "A", "G", "T")
    pos38 = np.arange(10_000, 10_000 + 400 * m, 400, dtype=np.int32)
    panel = P.PcPanel(meta={"shrinkage": [1.0, 0.9, 0.8, 0.7]}, chrom=np.full(m, 1, dtype=np.int8), pos37=(pos38 - 503).astype(np.int32), pos38=pos38, ref=ref, alt=alt, rsid=np.array([""] * m),
                      alt_freq=freq.astype(np.float32), genotypes=g, samples=np.array([f"S{i}" for i in range(n)]), superpop=np.repeat(["EUR", "AFR"], n // 2), pop=np.repeat(["GBR", "YRI"], n // 2))
    return panel, rng.binomial(2, pops["AFR"]).astype(int), rng.binomial(2, pops["EUR"]).astype(int)


def _header(chr1_length: int) -> str:
    return ("##fileformat=VCFv4.2\n" f"##contig=<ID=chr1,length={chr1_length}>\n"
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
            '##source=DRAGEN\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n')


def _write(tmp_path, panel, dos, *, build="grch38", blocks=True, block_dp=30, gq=60, drop=(), lowq=(), third=(), name="t"):
    """A gVCF holding, at every panel SNP: the called genotype (dosage 1 or 2), or a reference block (dosage 0)."""
    pos = panel.pos38 if build == "grch38" else panel.pos37
    length = 248_956_422 if build == "grch38" else 249_250_621
    lines = []
    for i in range(panel.n_snps):
        if i in drop:
            continue
        p, r, a = int(pos[i]), panel.ref[i], panel.alt[i]
        d = int(dos[i])
        if i in third:
            lines.append(f"chr1\t{p}\t.\t{r}\t{'C' if a != 'C' else 'T'},{a}\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:60:15,15,0")
        elif d == 0:
            if blocks:
                lines.append(f"chr1\t{p}\t.\t{r}\t<NON_REF>\t.\tPASS\tEND={p};MinDP={block_dp}\tGT:DP:GQ\t0/0:{block_dp}:99")
        else:
            gt = "0/1" if d == 1 else "1/1"
            q = 5 if i in lowq else gq
            lines.append(f"chr1\t{p}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:DP:GQ:AD\t{gt}:30:{q}:15,15")
    raw = tmp_path / f"{name}.vcf"
    raw.write_text(_header(length) + "\n".join(lines) + "\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return gz


def test_a_gvcf_gives_the_true_dosage_at_every_panel_snp_with_blocks_as_hom_ref(tmp_path):
    panel, dos, _ = _world()
    got = pc_callset.callset_dosage(panel, _write(tmp_path, panel, dos))
    assert got.build == "grch38" and got.usable and got.n_read == panel.n_snps
    assert np.array_equal(got.dosage, dos.astype(float))
    assert got.refblock_reads == int((dos == 0).sum()) and got.variant_reads == int((dos > 0).sum())


def test_the_build_is_read_from_the_header_and_the_other_builds_positions_are_used(tmp_path):
    panel, dos, _ = _world()
    got = pc_callset.callset_dosage(panel, _write(tmp_path, panel, dos, build="grch37"))
    assert got.build == "grch37" and got.usable and np.array_equal(got.dosage, dos.astype(float))


def test_a_file_whose_build_cannot_be_told_is_not_read(tmp_path):
    panel, dos, _ = _world()
    gz = _write(tmp_path, panel, dos)
    raw = tmp_path / "odd.vcf"
    raw.write_text(_header(123_456_789) + "chr1\t10000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:60\n")
    pysam.tabix_compress(str(raw), str(raw) + ".gz", force=True)
    pysam.tabix_index(str(raw) + ".gz", preset="vcf", force=True)
    got = pc_callset.callset_dosage(panel, str(raw) + ".gz")
    assert got.build == "" and not got.usable and "build" in got.reason and got.n_read == 0
    assert gz


def test_a_variants_only_file_cannot_tell_hom_ref_from_not_covered_so_it_is_not_usable(tmp_path):
    panel, dos, _ = _world()
    got = pc_callset.callset_dosage(panel, _write(tmp_path, panel, dos, blocks=False))
    assert got.refblock_reads == 0 and not got.usable and "reference blocks" in got.reason
    assert np.isnan(got.dosage[dos == 0]).all(), "an absent SNP must stay unread, never become hom-ref"


def test_a_thin_block_a_low_quality_call_a_third_allele_and_a_missing_record_stay_unread(tmp_path):
    panel, dos, _ = _world()
    het = [i for i in range(M_SNPS) if dos[i] == 1][:3]
    ref0 = [i for i in range(M_SNPS) if dos[i] == 0][:3]
    thin = _write(tmp_path, panel, dos, block_dp=4, name="thin")
    assert np.isnan(pc_callset.callset_dosage(panel, thin).dosage[ref0]).all()
    got = pc_callset.callset_dosage(panel, _write(tmp_path, panel, dos, lowq=het[:1], third=het[1:2], drop=het[2:3], name="odd"))
    assert np.isnan(got.dosage[het]).all()
    assert got.unread.get("low-quality call") == 1 and got.unread.get("no record") == 1
    assert got.n_read == panel.n_snps - 3


def test_the_projection_from_the_file_equals_projecting_the_true_dosage_and_the_call_follows(tmp_path, monkeypatch):
    panel, afr, eur = _world()
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    for dos, want in ((afr, "AFR"), (eur, "EUR")):
        reader = evidence.EvidenceReader(_write(tmp_path, panel, dos, name=want), "GRCh38")
        empty = pd.DataFrame({"chrom": ["1"], "pos": [5], "genotype": ["AA"]})          # a frame reduced to the curated rsIDs: none of the panel's SNPs
        empty.attrs["build"] = "grch38"
        with evidence.use_reader(reader):
            got = PP.person_pcs(empty, 3)
            res = pc_call.call_from_panel(empty)
        reader.close()
        direct = M.project(panel.model(), dos.astype(float), 3, unshrink=True)
        assert got.available and got.build == "grch38" and np.allclose(got.pcs, direct.pcs)
        assert res is not None and res["primary_population"] == want and res["available"] and res["n_aims_used"] == panel.n_snps


def test_without_a_callset_a_reduced_frame_still_answers_not_available_and_no_call(monkeypatch):
    panel, _afr, _eur = _world()
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    empty = pd.DataFrame({"chrom": ["1"], "pos": [5], "genotype": ["AA"]})
    with evidence.use_reader(None):
        assert not PP.person_pcs(empty, 3).available
        assert pc_call.call_from_panel(empty) is None


def test_the_confidence_label_follows_the_measured_margin_bands():
    assert pc_call.confidence_for(16.7, 29_658)[0] == "high"
    assert pc_call.confidence_for(3.0, 29_658)[0] == "moderate"
    lab, note, amb = pc_call.confidence_for(0.4, 29_658)
    assert lab == "low" and amb and "31.2%" in note and "lean, not a result" in note


def test_the_panel_call_carries_the_keys_the_report_and_the_value_stage_read():
    from pipeline.common import _resolve_ancestry
    from report.pages.ancestry import build_ancestry_html
    panel, afr, _eur = _world()
    res = {"available": True, "primary_population": "AFR", "runner_up_population": "EUR", "sorted_proportions": [("AFR", 0.99), ("EUR", 0.01)], "proportions": {"AFR": 0.99, "EUR": 0.01},
           "evidence_margin_nats": 9.2, "confidence": "high", "confidence_note": "n", "ambiguous": False, "is_ancestry_call": True, "ancestry_call_suppressed": False, "method": "m",
           "n_aims_independent": 29_000, "n_aims_expected": 30_000, "haplogroup_crosscheck": {"verdict": "concordant", "primary_population": "AFR", "paternal": {"haplogroup": "E1b1a", "region": "Africa", "dist": {"AFR": 0.6}},
                                                                                           "maternal": None, "explanations": [], "suggested_confidence": "high", "summary": "Your autosomal estimate agrees with your deep paternal/maternal lineages."}}
    assert "Evidence margin:</em> 9.2 nats" in build_ancestry_html(res)
    a = _resolve_ancestry(res)
    assert a.value == "African" and a.is_observation, "a bare superpopulation code is that group, not the European default"
    assert "Lineages agree" in build_ancestry_html(res), "the lineage is printed beside a real call"
    suppressed = {**res, "ancestry_call_suppressed": True, "primary_population": None, "is_ancestry_call": False, "suppression_reason": "x"}
    assert "Lineages agree" not in build_ancestry_html(suppressed) and "No ancestry call" in build_ancestry_html(suppressed)


# ── local ancestry from the panel ────────────────────────────────────────────────────────────────────────────────────────
def _spread_world(n=200, m=2400, seed=5):
    """Two groups, SNPs spread over chr1 (0.1 Mb apart) so 5 Mb windows hold ~50 each; frequencies differ enough to call a window."""
    rng = np.random.default_rng(seed)
    base = rng.uniform(0.25, 0.75, m)
    shift = rng.normal(0, 0.18, m)
    pops = {"EUR": np.clip(base + shift, 0.03, 0.97), "AFR": np.clip(base - shift, 0.03, 0.97)}
    g = np.vstack([rng.binomial(2, pops["EUR"], (n // 2, m)), rng.binomial(2, pops["AFR"], (n // 2, m))]).astype(np.int8)
    ref = rng.choice(list("AC"), m)
    alt = np.where(ref == "A", "G", "T")
    pos38 = (1_000_000 + np.arange(m) * 100_000).astype(np.int32)
    panel = P.PcPanel(meta={"shrinkage": [1.0, 0.9, 0.8, 0.7]}, chrom=np.full(m, 1, dtype=np.int8), pos37=pos38 - 700, pos38=pos38, ref=ref, alt=alt, rsid=np.array([""] * m),
                      alt_freq=np.clip(g.mean(axis=0) / 2, 0.06, 0.94).astype(np.float32), genotypes=g, samples=np.array([f"S{i}" for i in range(n)]),
                      superpop=np.repeat(["EUR", "AFR"], n // 2), pop=np.repeat(["GBR", "YRI"], n // 2))
    return panel, pops, rng


def _local(panel, dos, monkeypatch):
    from ancestry import local
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    df = PP_frame(panel, dos)
    return local.analyze_local_ancestry(df)


def PP_frame(panel, dos):
    rows = [{"chrom": "1", "pos": int(panel.pos38[i]), "genotype": "".join(sorted([panel.ref[i]] * (2 - int(dos[i])) + [panel.alt[i]] * int(dos[i])))} for i in range(panel.n_snps)]
    df = pd.DataFrame(rows)
    df.attrs["build"] = "grch38"
    return df


def test_an_unmixed_person_is_painted_one_group_and_an_admixed_one_shows_both(monkeypatch):
    panel, pops, rng = _spread_world()
    afr = rng.binomial(2, pops["AFR"])
    res = _local(panel, afr, monkeypatch)
    assert res["available"] and res["method"].startswith("Per-window likelihood") and res["mode_population"] == "AFR"
    called = [w for w in res["windows"] if w["call"] != "UNK"]
    assert len(called) > 30 and sum(w["call"] == "AFR" for w in called) / len(called) > 0.9
    assert all(w["held_out_accuracy_pct"] for w in res["windows"] if w["call"] != "UNK"), "every painted window carries its measured held-out accuracy"
    mixed = np.where(panel.pos38 < 125_000_000, rng.binomial(2, pops["AFR"]), rng.binomial(2, pops["EUR"]))
    res2 = _local(panel, mixed, monkeypatch)
    half = {w["call"] for w in res2["windows"] if w["call"] != "UNK" and w["start_mb"] > 130}
    assert "EUR" in half and res2["by_call"].get("AFR", 0) > 10 and res2["by_call"].get("EUR", 0) > 10


def test_a_window_whose_gap_is_under_one_nat_is_left_unassigned_not_painted():
    from ancestry import pc_local
    assert pc_local.confidence_label(6.0)[0] == "high" and pc_local.confidence_label(3.0)[0] == "moderate" and pc_local.confidence_label(1.5)[0] == "low"
    f = np.vstack([np.full(40, 0.5)] * 5)
    out = pc_local.window_calls(np.ones(40), np.linspace(0, 4.9, 40), np.ones(40), f)
    assert len(out) == 1 and out[0]["gap"] == 0.0, "identical frequencies: no group wins, and the gap says so"
