# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Hard-coded allele letters must match GRCh38 PLUS-strand genotype strings.

Every genotype this pipeline counts is plus-strand: VCF-derived strings,
array exports, and reference-block synthesis from the GRCh38 base. Rules
that count a letter directly (``"A" in gt``, ``gt.count("T")``,
``genotype.count(risk_allele)``) are not strand-aware. When the stored
letter was the coding-strand letter of a minus-strand gene, a sibling ALT,
or the REF, real carriers read 0 copies (a false negative), or everyone who
is reference-homozygous read 2 (a false positive).

Each test builds genotypes from the dbSNP GRCh38 SPDI REF and the intended
ALT, then asserts both directions:

* the carrier call fires on the effect allele;
* the non-effect homozygote does not fire.

Where the GRCh38 REF is itself the effect allele (VDR FokI f, ADH1B*2), the
non-effect homozygote is the ALT homozygote, and the test says so.

Coordinates are written into the comments so that the file does not depend
on any external cache.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]


def _df(genotypes: dict[str, str]) -> pd.DataFrame:
    return pd.DataFrame({"genotype": genotypes})


# ── MTHFR 677 / 1298 (wellness/core) ────────────────────────────────────────
# rs1801133 NC_000001.11:11796321 G>A; MTHFR minus strand; A = 677T (A222V).
# rs1801131 NC_000001.11:11794419 T>G; G = 1298C (E429A).

def test_mthfr_677_het_plus_strand_reduces_activity() -> None:
    from wellness import core
    r = core._w_folate(_df({"rs1801133": "GA", "rs1801131": "TT"}))
    assert r["result"] == "Moderately reduced MTHFR activity"


def test_mthfr_677_hom_plus_strand_is_marked_loss() -> None:
    from wellness import core
    r = core._w_folate(_df({"rs1801133": "AA"}))
    assert r["result"] == "Markedly reduced MTHFR activity (~70% loss)"


def test_mthfr_1298_het_plus_strand_reduces_activity() -> None:
    from wellness import core
    r = core._w_folate(_df({"rs1801133": "GG", "rs1801131": "TG"}))
    assert r["result"] == "Moderately reduced MTHFR activity"


def test_mthfr_plus_strand_reference_is_typical() -> None:
    from wellness import core
    r = core._w_folate(_df({"rs1801133": "GG", "rs1801131": "TT"}))
    assert r["result"] == "Typical MTHFR function"


def test_mthfr_bloodwork_note_fires_on_plus_strand_677t() -> None:
    from wellness import bloodwork as bw
    assert "MTHFR" in bw._genotype_note("homocysteine", "high", _df({"rs1801133": "GA"}))
    assert "MTHFR" in bw._genotype_note("folate", "low", _df({"rs1801133": "AA"}))
    assert "MTHFR" not in (bw._genotype_note("homocysteine", "high",
                                             _df({"rs1801133": "GG"})) or "")


# ── LCT -13910C>T persistence ───────────────────────────────────────────────
# rs4988235 NC_000002.12:135851076 G>A; MCM6/LCT minus strand; A = -13910T.

def test_lct_persistence_plus_strand_traits_and_nutrition() -> None:
    from risk import traits
    from wellness import nutrition as nu
    het = _df({"rs4988235": "GA"})
    assert "tolerant" in traits._trait_lactose(het)["result"]
    assert "intolerant" not in traits._trait_lactose(het)["result"]
    assert nu._analyze_lactose(het)["tolerance"] == "Persistent"


def test_lct_plus_strand_reference_is_non_persistent() -> None:
    from risk import traits
    from wellness import nutrition as nu
    ref = _df({"rs4988235": "GG"})
    assert "intolerant" in traits._trait_lactose(ref)["result"]
    assert "non-persistent" in nu._analyze_lactose(ref)["tolerance"].lower()


def test_lct_fallback_rs182549_counts_its_own_plus_letter() -> None:
    # rs182549 NC_000002.12:135859184 C>T; T = -22018A persistence allele.
    from risk import traits
    assert "tolerant" in traits._trait_lactose(_df({"rs182549": "CT"}))["result"]
    assert "intolerant" in traits._trait_lactose(_df({"rs182549": "CC"}))["result"]


# ── BDNF Val66Met ───────────────────────────────────────────────────────────
# rs6265 NC_000011.10:27658369 C>T; BDNF minus strand; T = Met66 (A = V66L).

def test_bdnf_met_plus_strand_is_flagged_everywhere() -> None:
    from risk import traits
    from wellness import core, exercise as ex, exercise_advanced as exa
    het = _df({"rs6265": "CT"})
    assert "Val66Met" in traits._trait_memory_bdnf(het)["result"]
    assert core._w_serotonin_stress(het) is not None
    assert ex._analyze_cognitive_exercise(het)["genotype"] == "Val/Met"
    assert ex._analyze_cognitive_exercise(_df({"rs6265": "TT"}))["genotype"] == "Met/Met"
    assert any("BDNF Met" in s for s in exa.mental_skills_profile(het)["strategies"])


def test_bdnf_plus_strand_val_val_is_not_flagged() -> None:
    from risk import traits
    from wellness import core, exercise_advanced as exa
    ref = _df({"rs6265": "CC"})
    assert traits._trait_memory_bdnf(ref)["result"].startswith("Val/Val")
    assert core._w_serotonin_stress(ref) is None
    assert not any("BDNF Met" in s for s in exa.mental_skills_profile(ref)["strategies"])


# ── VKORC1 -1639G>A (trait) ─────────────────────────────────────────────────
# rs9923231 NC_000016.10:31096368 C>T; VKORC1 minus strand; T = -1639A.

@pytest.mark.parametrize("gt,expected", [
    ("TT", "High warfarin sensitivity"),
    ("CT", "Intermediate warfarin sensitivity"),
    ("CC", "Typical warfarin sensitivity"),
])
def test_vkorc1_trait_reads_plus_strand(gt, expected) -> None:
    from risk import traits
    assert traits._trait_warfarin_sensitivity(_df({"rs9923231": gt}))["result"].startswith(expected)


# ── COL1A1 Sp1 ──────────────────────────────────────────────────────────────
# rs1800012 NC_000017.11:50200388 C>A,G; COL1A1 minus strand; A = Sp1 "s".

def test_col1a1_sp1_plus_strand_raises_ligament_risk() -> None:
    from risk import traits
    from wellness import exercise as ex
    risks = ex._analyze_injury_risk(_df({"rs1800012": "CA"}))["risks"]
    assert any(r["tissue"] == "Ligaments / ACL" for r in risks)
    assert ex._analyze_stress_fracture(_df({"rs1800012": "AA"}))["elevated_risk"] is True
    assert traits._dose(_df({"rs1800012": "CA"}), "rs1800012", "A") == 1


def test_col1a1_plus_strand_reference_has_no_sp1_risk() -> None:
    from wellness import exercise as ex
    risks = ex._analyze_injury_risk(_df({"rs1800012": "CC"}))["risks"]
    assert not any(r["tissue"] == "Ligaments / ACL" for r in risks)
    assert ex._analyze_stress_fracture(_df({"rs1800012": "CC"}))["elevated_risk"] is False


# ── CLOCK 3111T/C ───────────────────────────────────────────────────────────
# rs1801260 NC_000004.12:55435202 A>G; CLOCK minus strand; G = 3111C, A = 3111T.

def test_clock_3111c_plus_strand_is_evening_in_core_env_and_traits() -> None:
    from risk import traits, polygenic_traits as pt
    from wellness import core, environmental_optimization as eo
    het = _df({"rs1801260": "AG"})          # one 3111C copy: intermediate (D-A-508), which reads the existing non-evening text
    assert core._w_chronotype(het)["result"] == "Likely morning or neutral chronotype" == traits._trait_chronotype(het)["result"]
    hom = _df({"rs1801260": "GG"})
    assert "Evening" in core._w_chronotype(hom)["result"] and "evening" in traits._trait_chronotype(hom)["result"]
    assert eo.analyze_circadian_light(_df({"rs1801260": "GG"}))["lean"] == "Evening-leaning"
    assert "Evening" in pt._clock_chronotype(_df({"rs1801260": "GG"}))["call"]


def test_clock_3111t_plus_strand_hom_is_not_evening_in_core_env() -> None:
    from wellness import core, environmental_optimization as eo
    ref = _df({"rs1801260": "AA"})
    assert "morning" in core._w_chronotype(ref)["result"]
    assert eo.analyze_circadian_light(ref)["lean"] == "Morning-leaning"


# ── GC (DBP) low-25(OH)D allele ─────────────────────────────────────────────
# rs2282679 NC_000004.12:71742666 T>G; GC minus strand; G = low-25(OH)D.

def test_gc_low_vitd_plus_strand_counts() -> None:
    from risk import traits
    from wellness import nutrition as nu
    assert nu._analyze_vitamin_d_food(_df({"rs2282679": "TG"}))["needs_more_intake"] is True
    assert traits._dose(_df({"rs2282679": "GG"}), "rs2282679", "G") == 2


def test_gc_plus_strand_reference_does_not_count() -> None:
    from wellness import nutrition as nu
    assert nu._analyze_vitamin_d_food(_df({"rs2282679": "TT"}))["needs_more_intake"] is False


# ── VDR FokI ────────────────────────────────────────────────────────────────
# rs2228570 NC_000012.12:47879112 A>G; VDR minus strand; A = f allele (the
# GRCh38 REF is the effect allele here), G = F allele.

def test_vdr_fokI_f_plus_strand_flags_stress_fracture() -> None:
    from wellness import exercise as ex
    assert ex._analyze_stress_fracture(_df({"rs2228570": "AG"}))["elevated_risk"] is True


def test_vdr_fokI_FF_plus_strand_does_not_flag() -> None:
    from wellness import exercise as ex
    assert ex._analyze_stress_fracture(_df({"rs2228570": "GG"}))["elevated_risk"] is False


# ── ADH1B*2 ─────────────────────────────────────────────────────────────────
# rs1229984 NC_000004.12:99318162 T>A,C,G; ADH1B minus strand; T = His48
# (*2, and the GRCh38 REF), C = Arg48 (*1, ~97% in Europeans), A = H48L.

def test_adh1b_star2_plus_strand_is_protective() -> None:
    from wellness import addiction_genetics as ag, nutrition as nu
    het = ag._adh1b(_df({"rs1229984": "CT"}))
    assert het["impact"] == "protective" and "heterozygous" in het["name"]
    assert "strong" in ag._adh1b(_df({"rs1229984": "TT"}))["name"]
    assert any("ADH1B*2" in f for f in nu._analyze_alcohol(_df({"rs1229984": "CT"}))["factors"])


def test_adh1b_arg48_plus_strand_hom_is_standard() -> None:
    from wellness import addiction_genetics as ag, nutrition as nu
    assert ag._adh1b(_df({"rs1229984": "CC"}))["impact"] == "neutral"
    assert not any("ADH1B*2" in f for f in nu._analyze_alcohol(_df({"rs1229984": "CC"}))["factors"])


# ── CYP2A6*2 (was a near-universal false positive) ──────────────────────────
# rs1801272 NC_000019.10:40848628 A>T; CYP2A6 minus strand; T = L160H (*2),
# A = REF Leu160 (~97%).

def test_cyp2a6_ref_hom_is_not_called_slow() -> None:
    from wellness import addiction_genetics as ag
    assert ag._cyp2a6(_df({"rs1801272": "AA"})) is None


def test_cyp2a6_star2_plus_strand_is_called_slow() -> None:
    from wellness import addiction_genetics as ag
    assert ag._cyp2a6(_df({"rs1801272": "AT"}))["gene"] == "CYP2A6"


# ── BCO1 R267S (was a ~80% false positive) ──────────────────────────────────
# rs12934922 NC_000016.10:81268089 A>G,T; BCO1 plus strand; T = Ser267,
# A = REF Arg267 (55%).

def test_bco1_r267s_ref_hom_is_not_a_poor_converter() -> None:
    from wellness import core, nutrition as nu
    ref = _df({"rs12934922": "AA"})
    assert nu._analyze_vitamin_a(ref)["beta_carotene_converter"] == "Normal"
    assert core._w_carotenoids(ref)["result"] == "Typical conversion"


def test_bco1_r267s_plus_strand_ser_is_counted() -> None:
    from wellness import core, nutrition as nu
    assert nu._analyze_vitamin_a(_df({"rs12934922": "AT"}))["beta_carotene_converter"] == "Poor"
    assert core._w_carotenoids(_df({"rs12934922": "TT"}))["result"] == "Reduced conversion efficiency"


# ── TP53 Pro72 / Arg72 labels ───────────────────────────────────────────────
# rs1042522 NC_000017.11:7676154 G>C; TP53 minus strand; G = Pro72, C = Arg72.

def test_tp53_pro72_label_follows_plus_strand_g() -> None:
    from wellness import bloodwork as bw
    def tp53(gt):
        out = bw._genetic_longevity(_df({"rs1042522": gt}))
        return next(v for v in out["variants"] if v["gene"] == "TP53")
    assert tp53("GG")["favorable"] is True          # Pro/Pro carries the Pro72 allele
    assert tp53("CC")["favorable"] is False         # Arg/Arg does not


def test_tp53_steppe_marker_counts_arg72_plus_c() -> None:
    from ancestry import deep
    yam = next(fp for fp in deep._ANCIENT_FINGERPRINTS if fp["short"] == "Yamnaya")
    assert ("rs1042522", "C") in yam["alleles"]
    counts = deep._count_derived(_df({"rs1042522": "CC"}), [("rs1042522", "C")])
    assert counts["n_carried"] == 2
    counts = deep._count_derived(_df({"rs1042522": "GG"}), [("rs1042522", "C")])
    assert counts["n_carried"] == 0


# ── data/snp_database.json via analyze.tier1_lookup ─────────────────────────

_DB = json.loads((ROOT / "data" / "snp_database.json").read_text())

#: rsid -> (plus-strand REF homozygote, plus-strand carrier heterozygote)
TIER1_CASES = {
    # NC_000001.11:169549811 C>T  F5 R534Q (Factor V Leiden)
    "rs6025": ("CC", "CT"),
    # NC_000006.12:31464003 T>G   HCP5 tag for HLA-B*57:01
    "rs2395029": ("TT", "TG"),
    # NC_000006.12:18130687 T>C   TPMT Y240C (*3C)
    "rs1142345": ("TT", "TC"),
    # NC_000006.12:18138997 C>T   TPMT A154T (*3B)
    "rs1800460": ("CC", "CT"),
    # NC_000022.11:42128945 C>T   CYP2D6*4 splice defect
    "rs3892097": ("CC", "CT"),
    # NC_000006.12:32638107 C>T   HLA-DQA1 DQ2.5 tag
    "rs2187668": ("CC", "CT"),
    # E-182 (2026-11-29): seven rows written the way a minus-strand transcript reads, now on the plus strand; the carrier (heterozygote) reads one copy of the allele the row's sentence or name counts
    # NC_000017.11:7676154 G>C    TP53 Pro72Arg (C = Arg72)
    "rs1042522": ("GG", "CG"),
    # NC_000002.12:38071060 G>C   CYP1B1 L432V (C = Val432)
    "rs1056836": ("GG", "CG"),
    # NC_000005.10:33951588 C>G   SLC45A2 L374F (G = Phe374)
    "rs16891982": ("CC", "CG"),
    # NC_000011.10:113412762 G>C  DRD2 S311C (C = Cys311)
    "rs1801028": ("GG", "CG"),
    # NC_000005.10:143399010 G>C  NR3C1 BclI (C = the transcript's G allele)
    "rs41423247": ("GG", "CG"),
    # NC_000001.11:186681189 C>G  PTGS2 -765G>C (G = the transcript's C allele)
    "rs20417": ("CC", "CG"),
    # NC_000007.14:141973545 C>G  TAS2R38 A49P (G = Pro49, the PAV taster allele)
    "rs713598": ("CC", "CG"),
}


def _tier1_copies(rsid: str, gt: str) -> int:
    from analyze import tier1_lookup
    rows, _ = tier1_lookup(_df({rsid: gt}), {rsid: _DB[rsid]})
    row = next(r for r in rows if r["rsid"] == rsid)
    assert not row["unresolved"], row["unresolved_reason"]
    return row["risk_copies"]


@pytest.mark.parametrize("rsid", sorted(TIER1_CASES))
def test_tier1_plus_strand_carrier_reads_one_copy(rsid) -> None:
    _ref, het = TIER1_CASES[rsid]
    assert _tier1_copies(rsid, het) == 1


@pytest.mark.parametrize("rsid", sorted(TIER1_CASES))
def test_tier1_plus_strand_reference_reads_zero(rsid) -> None:
    ref, _het = TIER1_CASES[rsid]
    assert _tier1_copies(rsid, ref) == 0


# ── GDF5 rs143383 in the injury map (E-180) ─────────────────────────────────
# rs143383 NC_000020.11:35438203 G>A; GDF5 minus strand; A = the +104T allele of the literature (the osteoarthritis susceptibility allele).

@pytest.mark.parametrize("gt,knee,disc", [("GG", 20, 20), ("AG", 25, 30), ("GA", 25, 30), ("AA", 25, 30), ("TT", 20, 20)])
def test_gdf5_susceptibility_allele_raises_the_knee_and_lumbar_disc_scores(gt, knee, disc) -> None:
    """The map tested for a T, a letter a plus-strand genotype essentially never holds (T is the transcript strand's spelling of the plus-strand A), so its two GDF5 terms never fired: +5 knee/ACL, +10 lumbar disc for a carrier."""
    from wellness import exercise_advanced as exa
    by = {r["region"]: r["risk_pct"] for r in exa.injury_risk_map(_df({"rs143383": gt}))["regions"]}
    assert (by["Knee / ACL"], by["Lumbar disc"]) == (knee, disc)


def test_gdf5_does_not_move_the_other_regions() -> None:
    from wellness import exercise_advanced as exa
    ref = {r["region"]: r["risk_pct"] for r in exa.injury_risk_map(_df({"rs143383": "GG"}))["regions"]}
    car = {r["region"]: r["risk_pct"] for r in exa.injury_risk_map(_df({"rs143383": "AA"}))["regions"]}
    assert {k: v for k, v in car.items() if v != ref[k]} == {"Knee / ACL": 25, "Lumbar disc": 30}
