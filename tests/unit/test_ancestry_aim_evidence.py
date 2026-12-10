# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ancestry from a sequence callset must not be estimated from the markers that happen to carry an alternate allele.

THE DEFECT (open_blockers: LOCAL_ANCESTRY_VARIANT_ONLY_REFERENCE_BIAS). `ancestry/local.py`, the chip heuristic and the full
PCA path each tested `rsid in snps_df.index` and then read the row's genotype STRING. A variant-only VCF has no row where the
person is homozygous reference; a gVCF back-fills that position as a row with `genotype=None, alt_dosage=0`. Both were skipped,
so the surviving AIMs were the ones carrying an alternate allele and the result read `available: True`.

Everything here is synthetic: the frames are built in-process from the public AIM panel's own registry coordinates.
"""
from __future__ import annotations

import pandas as pd
import pytest

from ancestry import local as la
from ancestry import pca
from core import assay
from core.callable_regions import CallableRegionMask, use_mask
from core.rsid_coordinates import lookup

AIMS = list(pca.AIMS_PRIORS)
_AUTOSOMES = [str(c) for c in range(1, 23)]
FULL = CallableRegionMask.from_intervals([(c, 0, 400_000_000) for c in _AUTOSOMES], name="test full", assembly="GRCh38")


def _alt_of(rsid):
    c = lookup(rsid)
    return c.ref + c.alt.split(",")[0]


def _frame(rows, *, variant_only: bool, wgs: bool = True):
    """rows: (rsid, genotype-or-None, source, alt_dosage)."""
    recs = []
    for rsid, gt, src, dose in rows:
        c = lookup(rsid)
        recs.append((rsid, c.chrom, c.pos, gt, src, dose))
    df = pd.DataFrame(recs, columns=["rsid", "chrom", "pos", "genotype", "source", "alt_dosage"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    if wgs:
        assay.stamp(df, assay.WGS)
        df.attrs["variant_only_callset"] = variant_only
    return df


def _alt_rows(rsids):
    return [(r, _alt_of(r), "wgs", 1) for r in rsids]


# ── gVCF: the row is there and has no string ─────────────────────────────────

def test_a_gvcf_reference_block_aim_is_read_not_dropped():
    """The old reader returned `available: False, "No AIM SNPs found"` for an all-reference gVCF genome that had in fact
    assessed every one of the 12 markers."""
    df = _frame([(r, None, "wgs_refblock", 0) for r in AIMS], variant_only=False)
    res = la.analyze_local_ancestry(df)
    assert res["available"] is True
    cov = res["aim_coverage"]
    assert cov["n_panel"] == len(AIMS) and cov["n_assessed"] == len(AIMS)
    assert cov["assessed_by_source"] == {"refblock": len(AIMS)}
    assert cov["n_not_assessed"] == 0 and cov["n_excluded_for_symmetry"] == 0


def test_a_reference_block_dose_is_oriented_against_the_reference_base():
    """Not "0 because the row says dose 0": the effect allele is counted against the canonical reference base. rs1426654's
    effect allele is the GRCh38 reference base, so a reference-block genome carries two copies of it."""
    assert lookup("rs1426654").ref == pca.AIMS_PRIORS["rs1426654"]["effect_allele"]
    by_chrom, ev = la._collect_aims(_frame([(r, None, "wgs_refblock", 0) for r in AIMS], variant_only=False))
    by_rs = {e.rsid: e for e in ev}
    assert by_rs["rs1426654"].dose == 2
    other = next(r for r in AIMS if lookup(r).ref != pca.AIMS_PRIORS[r]["effect_allele"])
    assert by_rs[other].dose == 0


# ── variant-only: absence is not evidence unless a producer vouched ──────────

def test_a_variant_only_callset_without_a_mask_is_refused_not_estimated_from_the_alternate_carriers():
    """THE BIAS. Four AIMs carry an alternate allele; the other eight are silent (homozygous reference). The old code
    returned `available: True` from the four."""
    df = _frame(_alt_rows(AIMS[:4]), variant_only=True)
    with use_mask(None):
        res = la.analyze_local_ancestry(df)
    assert res["available"] is False
    assert res["ascertainment_biased"] is True
    assert res["windows"] == []
    cov = res["aim_coverage"]
    assert cov["n_assessed"] == 0 and cov["n_excluded_for_symmetry"] == 4
    assert "variant-only" in res["reason"] and "--callable-regions" in res["reason"]


def test_the_same_callset_with_a_vouching_mask_reads_the_silent_aims_as_reference():
    df = _frame(_alt_rows(AIMS[:4]), variant_only=True)
    with use_mask(FULL):
        res = la.analyze_local_ancestry(df)
    assert res["available"] is True
    cov = res["aim_coverage"]
    assert cov["n_assessed"] == len(AIMS) and cov["n_excluded_for_symmetry"] == 0
    assert cov["assessed_by_source"] == {"explicit": 4, "region_mask": len(AIMS) - 4}


def test_a_marker_outside_the_mask_is_excluded_even_when_a_row_is_present():
    """SYMMETRY. If a present AIM outside the mask were kept while the same AIM, had the person been reference there,
    were dropped, the surviving set would again be conditioned on carrying an alternate allele."""
    inside, outside = AIMS[0], AIMS[1]
    ci, co = lookup(inside), lookup(outside)
    assert ci.chrom != co.chrom, "premise: the two AIMs are on different chromosomes"
    only_inside_chrom = CallableRegionMask.from_intervals([(ci.chrom, 0, 400_000_000)], name="one chrom",
                                                          assembly="GRCh38")
    df = _frame(_alt_rows([inside, outside]), variant_only=True)
    with use_mask(only_inside_chrom):
        by_chrom, ev = la._collect_aims(df)
    by_rs = {e.rsid: e for e in ev}
    assert by_rs[inside].usable
    assert by_rs[outside].dose is not None, "premise: the row was read"
    assert not by_rs[outside].eligible and not by_rs[outside].usable
    assert outside not in {a["rsid"] for lst in by_chrom.values() for a in lst}
    with use_mask(only_inside_chrom):
        cov = la.analyze_local_ancestry(df)["aim_coverage"]
    assert outside in cov["excluded_for_symmetry"]


def test_an_array_keeps_its_behaviour_and_every_absent_marker_is_accounted_for():
    """No row on an array means no probe, which is not informative about genotype, so absence is skipped as before. What
    is new is that the skip is counted."""
    rows = [(r, _alt_of(r), "chip_23andme", None) for r in AIMS[:6]]
    df = _frame(rows, variant_only=False, wgs=False)
    res = la.analyze_local_ancestry(df)
    assert res["available"] is True
    cov = res["aim_coverage"]
    assert cov["n_assessed"] == 6 and cov["n_not_assessed"] == len(AIMS) - 6
    assert cov["variant_only_callset"] is False
    assert set(cov["not_assessed"]) == set(AIMS[6:])


def test_a_no_call_row_is_not_assessed_and_says_so():
    df = _frame([(AIMS[0], "NN", "chip_23andme", None)] + _alt_rows(AIMS[1:3]), variant_only=False, wgs=False)
    cov = la.analyze_local_ancestry(df)["aim_coverage"]
    assert AIMS[0] in cov["not_assessed"] and cov["n_assessed"] == 2


# ── the chip heuristic ───────────────────────────────────────────────────────

def test_the_heuristic_refuses_a_variant_only_callset_without_a_mask():
    df = _frame(_alt_rows(AIMS[:4]), variant_only=True)
    with use_mask(None):
        res = pca.estimate_ancestry_heuristic(df)
    assert res["available"] is False and res["ascertainment_biased"] is True
    assert res["aim_coverage"]["n_excluded_for_symmetry"] == 4
    assert "variant-only" in res["reason"]


def test_the_heuristic_reads_reference_block_aims():
    df = _frame([(r, None, "wgs_refblock", 0) for r in AIMS], variant_only=False)
    res = pca.estimate_ancestry_heuristic(df)
    assert res["available"] is True
    assert res["aim_coverage"]["assessed_by_source"] == {"refblock": len(AIMS)}
    assert res["n_aims_used"] == len(AIMS)


def test_the_heuristic_still_reads_a_chip_genotype_with_its_own_strand_logic():
    """The evidence layer is asked only where the row's string left no dose."""
    df = pd.DataFrame({"genotype": {"rs4988235": "TT"}})          # LCT, opposite strand: still 2 copies of A
    res = pca.estimate_ancestry_heuristic(df)
    (lct,) = [a for a in res["used_aims"] if a["rsid"] == "rs4988235"]
    assert lct["dosage"] == 2 and lct["genotype"] == "TT"


# ── the full PCA path ────────────────────────────────────────────────────────

@pytest.fixture
def synthetic_reference(tmp_path, monkeypatch):
    """A tiny 1000G-shaped reference over REAL registry rsIDs, so the mask can resolve their coordinates."""
    import csv

    import numpy as np
    pytest.importorskip("sklearn")
    rsids, effect = [], []
    with open(pca.SCRIPT_DIR / "data" / "rsid_grch38_coordinates.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            alts = r["alt"].split(",")
            if (r["chrom"] in _AUTOSOMES and len(r["ref"]) == 1 and r["ref"] in "ACGT"
                    and all(len(a) == 1 and a in "ACGT" for a in alts)):
                rsids.append(r["rsid"])
                effect.append(alts[0])
            if len(rsids) == 130:
                break
    rng = np.random.default_rng(7)
    pops = np.array([p for p in pca.SUPERPOPS for _ in range(8)])
    X = rng.integers(0, 3, size=(len(pops), len(rsids))).astype(float)
    ref_dir = tmp_path / "ancestry"
    ref_dir.mkdir()
    np.savez(ref_dir / "kgp_aims.npz", X=X, rsids=np.array(rsids), effect_alleles=np.array(effect), superpop=pops)
    monkeypatch.setattr(pca, "REF_DIR", ref_dir)
    return rsids, effect


def _pca_frame(rsids, effect, carried):
    recs = [(r, lookup(r).ref + e, "wgs", 1) for r, e in zip(rsids, effect) if r in carried]
    df = pd.DataFrame(recs, columns=["rsid", "genotype", "source", "alt_dosage"]).set_index("rsid")
    df["chrom"] = [lookup(r).chrom for r in df.index]
    df["pos"] = [lookup(r).pos for r in df.index]
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    df.attrs["variant_only_callset"] = True
    return df


def test_the_full_pca_is_not_projected_from_the_alternate_carriers_of_a_variant_only_callset(synthetic_reference):
    """110 of 130 reference AIMs carry an alternate allele in the callset, which is above the 100 the projection needs. The
    old code projected from those 110 and returned `primary_population` at "high" confidence."""
    rsids, effect = synthetic_reference
    df = _pca_frame(rsids, effect, set(rsids[:110]))
    with use_mask(None):
        assert pca._try_full_pca(df) is None


def test_the_full_pca_projects_once_a_vouching_mask_makes_the_silent_aims_reference(synthetic_reference):
    rsids, effect = synthetic_reference
    df = _pca_frame(rsids, effect, set(rsids[:110]))
    with use_mask(FULL):
        res = pca._try_full_pca(df)
    assert res is not None and res["available"] is True
    cov = res["aim_coverage"]
    assert cov["n_assessed"] == 130 and cov["assessed_by_source"] == {"explicit": 110, "region_mask": 20}
