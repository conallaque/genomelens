# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Star-allele scoring: plus-strand effect alleles, and no haplotype double-count.

TWO DEFECTS THIS PINS.

1. STRAND. `_dosage` counts occurrences of the effect allele in a two-character
   genotype, so an allele written on the wrong strand yields 0 -- which the
   scorer cannot distinguish from "typed, zero copies." Three entries were
   written in gene-strand/cDNA notation while genotypes arrive plus-strand:

       rs3892097  CYP2D6 *4      "A" -> "T"   (1846G>A on a minus-strand gene)
       rs9923231  VKORC1 -1639   "A" -> "T"
       rs763035   HLA-B*57:01    "T" -> "A"

   Effect on a real genome: CYP2D6 *4 -- the most common loss-of-function
   allele in Europeans -- reported as "not detected" on a heterozygote, with
   callability 5/5 and confidence "high". VKORC1 reported "Normal" on a genuine
   -1639 G/A heterozygote, which is the strongest single determinant of
   warfarin dose.

2. HAPLOTYPE DOUBLE-COUNT. PharmVar defines CYP2D6 *4 as 100C>T + 1846G>A +
   4180G>C, so every *4 chromosome carries rs1065852. Scoring rs1065852 as an
   independent *10 subtracted 0.5 twice for one haplotype.

WHY THEY MUST BE FIXED TOGETHER. Before either fix the activity score was
2.0 - 0.5 (*10) - 0.5 (*41) = 1.0 -> IM. The missed *4 (-1.0) exactly canceled
the double-counted *10 (-0.5) and *41 (-0.5): the right phenotype from two
errors. Fixing the strand alone gives 2.0 - 1.0 - 0.5 - 0.5 = 0.0 -> Poor
Metabolizer, which is WRONG. Fixing both gives 0.5 -> IM, correctly.
"""
from __future__ import annotations
from pathlib import Path

import pandas as pd
import pytest

import pgx.core as pc

ROOT = Path(__file__).resolve().parent.parent.parent
REF_MAP = ROOT / "data" / "pgx_plus_strand_ref.tsv"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _all_variants():
    for gene, spec in pc.GENES.items():
        for v in spec.get("variants") or []:
            yield gene, v


def _plus_strand_ref() -> dict[str, str]:
    rows = REF_MAP.read_text().splitlines()[1:]
    return dict(r.split("\t") for r in rows if r.strip())


# ── strand ───────────────────────────────────────────────────────────────────

def test_no_effect_allele_equals_the_plus_strand_reference_base():
    """An effect allele is by definition the non-reference allele. One equal to
    the plus-strand reference is either a strand error or a polarity error, and
    would score every genome as a carrier."""
    ref = _plus_strand_ref()
    bad = [f"{gene} {v['rsid']} ({v.get('star_allele','')}): effect "
           f"{v['effect_allele']} == plus-strand reference"
           for gene, v in _all_variants()
           if ref.get(v["rsid"]) and v.get("effect_allele") == ref[v["rsid"]]]
    assert not bad, "\n  ".join([""] + bad)


def test_the_cached_reference_map_covers_every_pgx_variant():
    missing = sorted({v["rsid"] for _, v in _all_variants()} - set(_plus_strand_ref()))
    assert not missing, f"absent from {REF_MAP.name}: {missing}"


@pytest.mark.parametrize("rsid,expected", [
    ("rs3892097", "T"),   # CYP2D6 *4, 1846G>A on a minus-strand gene
    ("rs9923231", "T"),   # VKORC1 -1639G>A
    # rs763035 WAS PINNED HERE. The strand correction was right and the entry
    # was not: rs763035 is not an HLA-B*57:01 tag (class II region, ~1 Mb from
    # HLA-B, no dbSNP risk annotation), and making it callable produced a false
    # positive abacavir contraindication. Replaced in pgx/core.py by the
    # validated HCP5 tag rs2395029, which is pinned below instead.
    ("rs2395029", "G"),   # HLA-B*57:01 validated tag (HCP5)
])
def test_corrected_effect_alleles_stay_plus_strand(rsid, expected):
    """Regression guard. Each of these was the complement of the truth, and
    each produced a confident false negative rather than a missing call."""
    found = [v for _, v in _all_variants() if v["rsid"] == rsid]
    assert found, f"{rsid} vanished from the registry"
    for v in found:
        assert v["effect_allele"] == expected, (
            f"{rsid} effect allele is {v['effect_allele']!r}; plus-strand is "
            f"{expected!r}. Reverting this reintroduces a silent false negative.")


# ── haplotype subsumption ────────────────────────────────────────────────────

def _cyp2d6(genotypes: dict[str, str]) -> dict:
    df = pd.DataFrame.from_dict(
        {k: {"genotype": v} for k, v in genotypes.items()}, orient="index")
    return pc._analyze_gene("CYP2D6", pc.GENES["CYP2D6"], df)


def test_star4_carrier_does_not_also_score_as_star10():
    """*4 heterozygote: 100C>T is explained entirely by the *4 chromosome, so
    *10 must contribute nothing. This is the observed PGP genotype."""
    r = _cyp2d6({"rs3892097": "CT", "rs1065852": "GA",
                 "rs28371725": "CT", "rs16947": "GA", "rs1135840": "GG"})
    calls = {c["rsid"]: c for c in r["variant_calls"]}
    assert calls["rs3892097"]["applied_impact"] == -1.0, "the *4 allele must score"
    assert calls["rs1065852"]["dosage"] == 1, "raw dosage stays visible"
    assert calls["rs1065852"]["effective_dosage"] == 0, "*10 is subsumed by *4"
    assert calls["rs1065852"]["applied_impact"] == 0.0
    # *4/*41: 2.0 - 1.0 - 0.75. *41 is 0.25 in the current CPIC allele table
    # (was 0.5 in the 2019 consensus; ClinPGx update 2023-03-20).
    assert r["activity_score"] == 0.25
    assert r["phenotype_code"] == "IM"


def test_star4_star10_diplotype_keeps_the_unexplained_copy():
    """*4/*10: 100C>T is homozygous while 1846G>A is heterozygous, so exactly
    one copy remains attributable to *10. Subsumption must subtract, not zero."""
    r = _cyp2d6({"rs3892097": "CT", "rs1065852": "AA",
                 "rs28371725": "CC", "rs16947": "GG", "rs1135840": "GG"})
    calls = {c["rsid"]: c for c in r["variant_calls"]}
    assert calls["rs1065852"]["dosage"] == 2
    assert calls["rs1065852"]["effective_dosage"] == 1, (
        "one 100C>T copy is not explained by *4 and must still score")
    # *10 is 0.25 (impact -0.75) in the CPIC allele table; it was scored -0.5.
    assert calls["rs1065852"]["applied_impact"] == -0.75


def test_star10_without_star4_scores_in_full():
    """No *4 present, so nothing subsumes *10 and both copies count."""
    r = _cyp2d6({"rs3892097": "CC", "rs1065852": "AA",
                 "rs28371725": "CC", "rs16947": "GG", "rs1135840": "GG"})
    calls = {c["rsid"]: c for c in r["variant_calls"]}
    assert calls["rs3892097"]["dosage"] == 0
    assert calls["rs1065852"]["effective_dosage"] == 2
    assert calls["rs1065852"]["applied_impact"] == -1.5      # 2 x -0.75
    assert r["activity_score"] == 0.5 and r["phenotype_code"] == "IM"


def test_star1_star10_is_activity_1_25_and_normal_per_cpic():
    """*1/*10 = 1.0 + 0.25. Caudle 2020 Table 3: NM is 1.25 <= AS <= 2.25."""
    r = _cyp2d6({"rs3892097": "CC", "rs1065852": "GA",
                 "rs28371725": "CC", "rs16947": "GG", "rs1135840": "GG"})
    assert r["activity_score"] == 1.25
    assert r["phenotype_code"] == "NM"


def test_star1_star41_is_activity_1_25_and_normal_per_cpic():
    r = _cyp2d6({"rs3892097": "CC", "rs1065852": "GG",
                 "rs28371725": "CT", "rs16947": "GG", "rs1135840": "GG"})
    assert r["activity_score"] == 1.25
    assert r["phenotype_code"] == "NM"


def test_subsumption_declares_a_parent_that_exists():
    """A `subsumed_by` pointing at an rsID absent from the same gene would
    silently never fire."""
    for gene, spec in pc.GENES.items():
        rsids = {v["rsid"] for v in spec.get("variants") or []}
        for v in spec.get("variants") or []:
            parent = v.get("subsumed_by")
            if parent:
                assert parent in rsids, (
                    f"{gene} {v['rsid']} is subsumed_by {parent}, which is not "
                    f"a variant of {gene}")


# ── CPIC phenotype boundaries ────────────────────────────────────────────────
#
# Only CYP2D6 and CYP2C9 have CPIC-published activity-score bands. Every other
# gene in this module is defined by CPIC as a diplotype mapping, so its bins
# are a proxy and there is nothing authoritative to assert them against.

@pytest.mark.parametrize("score,expected", [
    (0.0,  "PM"),   # CPIC: PM is activity score 0, and only 0
    (0.25, "IM"),   # *4/*10 -- was reported PM under the old <=0.25 edge
    (0.5,  "IM"),
    (1.0,  "IM"),
    (1.0,  "IM"),
    (1.25, "NM"),   # Caudle 2020 Table 3: NM is 1.25 <= AS <= 2.25 (IM is 0 < AS < 1.25).
                    # CORRECTED 2026-10-01: this row previously asserted IM, and the
                    # code binned 1.25 as IM; the paper's own table and the CPIC API
                    # diplotype lookup (*1/*41 = 1.25 -> Normal) say Normal.
    (1.5,  "NM"),
    (2.25, "NM"),
    (2.5,  "UM"),
])
def test_cyp2d6_bands_match_caudle_2020(score, expected):
    _, code, _ = pc._classify(round(score, 4),
                              pc.GENES["CYP2D6"]["phenotype_bins"])
    assert code == expected, f"CYP2D6 activity {score} -> {code}, CPIC says {expected}"


@pytest.mark.parametrize("score,expected", [
    (0.0, "PM"),
    (0.5, "PM"),    # *2/*3 compound het -- was reported IM
    (1.0, "IM"),
    (1.5, "IM"),    # *1/*2 -- was reported NM
    (2.0, "NM"),
])
def test_cyp2c9_bands_match_karnes_2021(score, expected):
    _, code, _ = pc._classify(round(score, 4),
                              pc.GENES["CYP2C9"]["phenotype_bins"])
    assert code == expected, f"CYP2C9 activity {score} -> {code}, CPIC says {expected}"


def test_cyp2d6_poor_metabolizer_requires_zero_activity():
    """The specific regression, and it is CYP2D6-only. CPIC puts CYP2D6 PM at
    activity score 0 and nothing else, so *4/*10 (AS 0.25) is an Intermediate
    Metabolizer -- it was reported Poor under the old <=0.25 edge.

    CYP2C9 is deliberately not included: CPIC assigns AS 0 *or 0.5* to Poor
    there, so a low non-zero score legitimately classifies PM. The bands
    genuinely differ between the two genes, which is why one shared template
    was wrong for both."""
    _, code, _ = pc._classify(0.25, pc.GENES["CYP2D6"]["phenotype_bins"])
    assert code == "IM", (
        f"CYP2D6 activity 0.25 classified {code}; CPIC says IM, because a "
        f"residual-function diplotype is not a Poor Metabolizer")
    _, zero, _ = pc._classify(0.0, pc.GENES["CYP2D6"]["phenotype_bins"])
    assert zero == "PM", "CYP2D6 activity 0 must still be PM"


def test_every_bin_ladder_is_ordered_and_terminates():
    """An unordered ladder makes _classify return the wrong band silently,
    since it takes the first bin whose ceiling exceeds the score."""
    for gene, spec in pc.GENES.items():
        bins = spec.get("phenotype_bins")
        if not bins:
            continue
        ceilings = [b[0] for b in bins]
        assert ceilings == sorted(ceilings), f"{gene} bins are out of order: {ceilings}"
        assert len(set(ceilings)) == len(ceilings), f"{gene} has a duplicate ceiling"
        codes = [b[2] for b in bins]
        assert len(set(codes)) == len(codes), f"{gene} repeats a phenotype code"


# ── phenotype reachability (the unreachable UM band) ─────────────────────────

def test_cyp2d6_ultrarapid_is_reported_unreachable():
    """CYP2D6 has no positive function impacts and a 2.0 baseline, so its score
    cannot exceed 2.0 against a UM floor of 2.25. UM is unreachable, and the
    result must say so rather than let a Normal call imply otherwise."""
    assert pc.unreachable_phenotypes(pc.GENES["CYP2D6"]) == ["UM"]


def test_cyp2c19_ultrarapid_is_reachable_and_not_flagged():
    """The control. CYP2C19 carries *17 at +0.5, so a homozygote reaches 3.0
    and genuinely enters the UM band. If this ever reports UM as unreachable,
    the derivation is wrong rather than the gene."""
    assert pc.unreachable_phenotypes(pc.GENES["CYP2C19"]) == []


def test_reachability_is_derived_not_hardcoded():
    """Adding a positive impact must clear the flag on its own, so the
    disclosure cannot go stale when copy-number input arrives."""
    import copy
    g = copy.deepcopy(pc.GENES["CYP2D6"])
    assert pc.unreachable_phenotypes(g) == ["UM"]
    g["variants"].append({"rsid": "rsFAKE_DUPLICATION", "effect_allele": "A",
                          "star_allele": "*1xN", "function_impact": +1.0,
                          "name": "synthetic duplication", "notes": "test only"})
    assert pc.unreachable_phenotypes(g) == [], (
        "a positive impact should make UM reachable and clear the flag")


def _cyp2d6_gt(gt):
    df = pd.DataFrame.from_dict({k: {"genotype": v} for k, v in gt.items()},
                                orient="index")
    return pc._analyze_gene("CYP2D6", pc.GENES["CYP2D6"], df)


def test_a_normal_metabolizer_call_discloses_it_cannot_exclude_ultrarapid():
    """The harm being fixed: an ultrarapid metabolizer carrying *1xN scores as
    a Normal Metabolizer here. The NM result must not read as a negative for
    UM, because codeine at a standard dose can cause respiratory depression in
    a genuine UM."""
    r = _cyp2d6_gt({"rs3892097": "CC", "rs1065852": "GG", "rs28371725": "CC",
                    "rs16947": "GG", "rs1135840": "CC"})
    assert r["phenotype_code"] == "NM"
    assert r["ceiling_disclosure"], "an NM ceiling call must disclose the UM gap"
    assert "does not exclude" in r["ceiling_disclosure"]


def test_a_mid_ladder_call_carries_no_ceiling_disclosure():
    """An IM result is not at the ceiling, so the disclosure would be noise."""
    r = _cyp2d6_gt({"rs3892097": "CT", "rs1065852": "GA", "rs28371725": "CT",
                    "rs16947": "GA", "rs1135840": "GG"})
    assert r["phenotype_code"] == "IM"
    assert not r["ceiling_disclosure"]


def test_the_caveat_no_longer_describes_an_impossible_score():
    """The old wording advised caution about a 'high activity score', which
    this model cannot produce. It must state that UM is unassessed instead."""
    caveat = pc.GENES["CYP2D6"]["um_caveat"]
    assert "NOT ASSESSED" in caveat
    assert "does not rule out" in caveat
    assert "high activity" not in caveat.lower()
