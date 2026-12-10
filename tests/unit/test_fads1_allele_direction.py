# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""FADS1 rs174547: the minor C allele is the reduced-conversion allele, outside the supplement stack too.

SYNTHETIC GENOTYPES -- NOT A REAL PERSON.

rs174547 is plus-strand T/C and the GRCh38 reference is T, so T is the major, efficient allele. The MINOR C allele carries the
lower delta-5/delta-6 desaturase activity and lower arachidonic acid (Wang Y et al., Br J Nutr 2021, PMID 33331250: "minor C
allele carriers of the SNP rs174547 were associated with decreased activity of D5D and D6D"). The supplement rule was fixed on
2026-10-10; the nutrition plan, the wellness rule, the SNP registry, the SNP database and the triglyceride score still read T as
the slow allele, which put the diet advice backwards (TT, the efficient genotype, was told to avoid plant ALA).

rs174546 is in perfect LD (r2 = 1, 1000G CEU/YRI/CHB) and the slow allele there is its minor T, so the two loci use different
letters for the same haplotype: slow = rs174546 T + rs174547 C.

The triglyceride-raising allele is the same haplotype: rs174547-C (Kathiresan 2009, PMID 19060906, frequency 0.33) and
rs174546-T (Teslovich 2010, PMID 20686565, +3.82 mg/dL, frequency 0.34).

The FADS2 / ELOVL2 loci in `_analyze_omega3` are pinned further down (rs174537 T, rs174575 G, rs953413 A are the
reduced alleles). Before that fix the FADS2 test read "T" in or "G" in on every genotype and the ELOVL2 test read the
efficient G allele, so a hom-ref genotype scored Poor.
"""
from __future__ import annotations

import json
import pathlib

import pandas as pd
import pytest

from core import snp_registry
from wellness import core as wcore
from wellness import nutrition as nut
from wellness import nutrition_advanced as adv

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _df(**gts) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(gts.values())}, index=list(gts))


# ── wellness/nutrition.py ──────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("gt,conversion,target", [("CC", "Poor", 1500), ("CT", "Poor", 1500), ("TT", "Normal", 1000)])
def test_nutrition_omega3_reads_c_as_the_slow_allele(gt, conversion, target):
    got = nut._analyze_omega3(_df(rs174547=gt))
    assert got["ala_conversion"] == conversion
    assert got["epa_dha_target_mg"] == target


@pytest.mark.parametrize("gt,flagged", [("CC", True), ("CT", True), ("TT", False)])
def test_nutrition_macro_factor_only_fires_for_c_carriers(gt, flagged):
    factors = nut._analyze_macros(_df(rs174547=gt))["factors"]
    assert any("FADS1" in f and "favor direct EPA/DHA" in f for f in factors) is flagged


# FADS2 / ELOVL2 loci. (rsid, reduced allele, reference base, efficient hom-ref genotype, genotypes carrying reduced)
OMEGA3_LOCI = [
    ("rs174537", "T", "G", "GG", ["GT", "TG", "TT"]),
    ("rs174575", "G", "C", "CC", ["CG", "GC", "GG"]),
    ("rs953413", "A", "G", "GG", ["GA", "AG", "AA"]),
]


@pytest.mark.parametrize("rsid,reduced,ref,hom_ref,carriers", OMEGA3_LOCI)
def test_omega3_hom_ref_at_fads2_elovl2_loci_stays_normal(rsid, reduced, ref, hom_ref, carriers):
    """The efficient genotype must not be flagged. Before the fix every genotype read Poor."""
    got = nut._analyze_omega3(_df(**{rsid: hom_ref}))
    assert got["ala_conversion"] == "Normal"
    assert got["epa_dha_target_mg"] == 1000


@pytest.mark.parametrize("rsid,reduced,ref,hom_ref,carriers", OMEGA3_LOCI)
def test_omega3_reduced_allele_at_fads2_elovl2_loci_is_poor(rsid, reduced, ref, hom_ref, carriers):
    for gt in carriers:
        got = nut._analyze_omega3(_df(**{rsid: gt}))
        assert got["ala_conversion"] == "Poor", (rsid, gt)
        assert got["epa_dha_target_mg"] == 1500


def test_omega3_all_efficient_genotypes_together_are_normal():
    got = nut._analyze_omega3(_df(rs174547="TT", rs174537="GG", rs174575="CC", rs953413="GG"))
    assert got["ala_conversion"] == "Normal"
    assert len(got["factors"]) == 4


def test_omega3_second_fads2_locus_is_read_even_when_the_first_is_typed():
    """rs174575 used to be ignored whenever rs174537 had any genotype (`a or b`)."""
    got = nut._analyze_omega3(_df(rs174537="GG", rs174575="GG"))
    assert got["ala_conversion"] == "Poor"
    got = nut._analyze_omega3(_df(rs174537="GG", rs174575="CC"))
    assert got["ala_conversion"] == "Normal"


def test_omega3_the_reduced_alleles_are_the_non_reference_alts_in_the_coordinate_table():
    """Each counted allele is a registered non-reference alt, so a hom-ref genome cannot score as reduced."""
    rows = {}
    for ln in (ROOT / "data" / "rsid_grch38_coordinates.tsv").read_text().splitlines():
        f = ln.split("\t")
        rows[f[0]] = (f[4], f[5].split(","))
    for rsid, reduced, ref, _hom, _carriers in OMEGA3_LOCI:
        assert rows[rsid][0] == ref, rsid
        assert reduced in rows[rsid][1], rsid


def test_snp_database_rs174537_risk_allele_is_the_non_reference_t():
    entry = json.loads((ROOT / "data" / "snp_database.json").read_text())["rs174537"]
    assert (entry["risk_allele"], entry["normal_allele"]) == ("T", "G")


# ── wellness/core.py ───────────────────────────────────────────────────────────────────────────────────────────

SLOWER = "Slower ALA → EPA/DHA conversion"
TYPICAL = "Typical or efficient ALA conversion"


def test_wellness_omega3_slow_haplotype_is_slower():
    """rs174546 TT + rs174547 CC are the same minor haplotype: slower."""
    got = wcore._w_omega3(_df(rs174546="TT", rs174547="CC"))
    assert got["result"] == SLOWER
    assert got["evidence"] == "FADS1 risk-allele dose: 4"


def test_wellness_omega3_major_haplotype_is_efficient():
    """rs174546 CC + rs174547 TT are the same major haplotype (T is the GRCh38 reference): efficient."""
    got = wcore._w_omega3(_df(rs174546="CC", rs174547="TT"))
    assert got["result"] == TYPICAL
    assert got["evidence"] == "FADS1 dose: 0"


def test_wellness_omega3_in_phase_loci_do_not_cancel():
    """Counting T at both loci made every in-phase genotype score 2, so the rule could never read slower."""
    scores = {gt: wcore._w_omega3(_df(rs174546=a, rs174547=b))["evidence"]
              for gt, (a, b) in {"slow": ("TT", "CC"), "het": ("CT", "CT"), "fast": ("CC", "TT")}.items()}
    assert len(set(scores.values())) == 3, scores


# ── core/snp_registry.py and data/snp_database.json ────────────────────────────────────────────────────────────

def test_registry_counts_the_minor_c_allele():
    rec = snp_registry.get("rs174547")
    assert (rec.derived, rec.ancestral) == ("C", "T")
    assert "minor C" in rec.description and "T allele reduces" not in rec.description
    assert snp_registry.risk_dose_from_df(_df(rs174547="CC"), "rs174547") == 2
    assert snp_registry.risk_dose_from_df(_df(rs174547="CT"), "rs174547") == 1
    assert snp_registry.risk_dose_from_df(_df(rs174547="TT"), "rs174547") == 0


def test_snp_database_risk_allele_is_the_non_reference_c():
    entry = json.loads((ROOT / "data" / "snp_database.json").read_text())["rs174547"]
    assert (entry["risk_allele"], entry["normal_allele"]) == ("C", "T")
    assert "T allele reduces" not in entry["summary"]


def test_the_stored_risk_allele_is_not_the_grch38_reference_base():
    """The audit's REF_AS_PATHOGENIC class: a homozygous-reference genome must not score as affected."""
    rows = [ln.split("\t") for ln in (ROOT / "data" / "dbsnp_alleles.tsv").read_text().splitlines()]
    row = next(r for r in rows if r[0] == "rs174547")
    ref, alt = row[3], row[4]
    assert (ref, alt) == ("T", "C")
    assert snp_registry.get("rs174547").derived == alt
    assert json.loads((ROOT / "data" / "snp_database.json").read_text())["rs174547"]["risk_allele"] == alt


# ── wellness/nutrition_advanced.py ─────────────────────────────────────────────────────────────────────────────

def test_triglyceride_score_counts_the_c_allele():
    assert ("rs174547", "C", 0.07, "FADS1") in adv._PGS_DEFS["Triglycerides"]
    defn = [t for t in adv._PGS_DEFS["Triglycerides"] if t[0] == "rs174547"]
    cc = adv._score_pgs(_df(rs174547="CC"), defn)
    tt = adv._score_pgs(_df(rs174547="TT"), defn)
    assert cc["score"] > tt["score"]
