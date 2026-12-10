# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-173: every module that speaks of SOD2 rs4880 (p.Ala16Val) reads the Val16 allele the same way, on either strand.

Four modules read this one SNP four ways. Detox counted the coding-strand T (and its plus-strand complement A) through the registry's strand-aware dose; the wellness trait counted only a plus-strand `AA`; the exercise note and the
nutrition antioxidant score counted a `G`. On the plus strand a `G` is Ala16, the efficient allele (SOD2 is a minus-strand gene: dbSNP build 157 gives the GRCh38 reference base `A` with `NM_000636.4:c.47T>C` = p.Val16Ala, so Val16 is
plus `A`, coding `T`, and Ala16 is plus `G`, coding `C`), so the two modules flagged the efficient allele and missed the reduced one: a plus-strand `GG` person read "reduced mitochondrial antioxidant capacity" on the exercise page
while the detox page said "Ala16, efficient". They all go through `core.snp_registry.sod2_val16_dose` now. SYNTHETIC frames and committed public tables only; no genome is read.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from core import snp_registry
from wellness import core as wellness_core
from wellness import detox, exercise, nutrition

ROOT = Path(__file__).resolve().parents[2]
#: genotype -> copies of Val16 (plus-strand A, coding-strand T)
DOSE = {"GG": 0, "AG": 1, "GA": 1, "AA": 2, "CC": 0, "CT": 1, "TC": 1, "TT": 2}
NO_CALLS = ["--", "", "NN"]


def _frame(gt: str, **others: str) -> pd.DataFrame:
    return pd.DataFrame({"genotype": {"rs4880": gt, **others}})


def test_the_orientation_is_the_committed_public_facts_and_the_curated_rows_risk_letter():
    """Not from memory: the committed dbSNP b157 row gives plus-strand reference A, and the MANE change c.47T>C = p.Val16Ala on a minus-strand gene, so the reference base A is the coding T = Val16."""
    line = next(ln for ln in (ROOT / "data" / "validation" / "curated_rows_dbsnp_b157.tsv").read_text(encoding="utf-8").splitlines() if ln.startswith("rs4880\t"))
    cols = line.split("\t")
    assert cols[6] == "A" and cols[8] == "SOD2"                      # GRCh38 reference base on the plus strand
    assert "NM_000636.4:c.47T>C" in cols[9] and "p.Val16Ala" in cols[10]
    db = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
    assert db["rs4880"]["risk_allele"] == "A" and db["rs4880"]["normal_allele"] == "G"     # the curated row: Val16 is the risk allele
    assert "Val" in snp_registry.get("rs4880").description and "lower" in snp_registry.get("rs4880").description


@pytest.mark.parametrize("gt,dose", sorted(DOSE.items()))
def test_the_one_dose_counts_val16_on_either_strand(gt, dose):
    assert snp_registry.sod2_val16_dose(_frame(gt)) == dose


@pytest.mark.parametrize("gt", NO_CALLS)
def test_a_no_call_has_no_dose(gt):
    assert snp_registry.sod2_val16_dose(_frame(gt)) is None
    assert snp_registry.sod2_val16_dose(None) is None


@pytest.mark.parametrize("gt,dose", sorted(DOSE.items()))
def test_detox_exercise_nutrition_and_the_wellness_trait_agree_on_every_genotype(gt, dose):
    df = _frame(gt)
    # detox: the finding's impact and its stated dose
    finding = detox._sod2(df)
    assert finding["impact"] == ("reduced" if dose >= 1 else "typical") and finding["evidence"] == f"rs4880 Val16 dose {dose}"
    # exercise: the recovery note appears for any Val16 copy, and only then
    notes = exercise._analyze_recovery(df)["factors"]
    assert any(n.startswith("rs4880 (SOD2 Ala16Val)") and "reduced mitochondrial antioxidant capacity" in n for n in notes) == (dose >= 1), notes
    # nutrition: half a point per Val16 copy. GPX1 typed AA adds one point, so the 1.5 threshold is crossed exactly when there is a Val16 copy
    assert nutrition._analyze_antioxidants(_frame(gt, rs1050450="AA"))["reduced_capacity"] == (dose >= 1)
    assert nutrition._analyze_antioxidants(_frame(gt, rs1050450="GG"))["reduced_capacity"] is False
    # the wellness trait: only the Val/Val homozygote
    trait = wellness_core._w_oxidative_stress(df)
    assert (trait is not None) == (dose == 2)


def test_the_synthetic_chips_plus_strand_gg_is_ala16_in_every_module():
    """The reading E-430's fixture exposed: the committed chip types SOD2 GG. It is Ala16/Ala16, so detox says efficient and no module says reduced."""
    line = next(ln for ln in (ROOT / "data" / "test_genome.txt").read_text(encoding="utf-8").splitlines() if ln.startswith("rs4880\t"))
    assert line.split("\t")[-1] == "GG"
    df = _frame("GG")
    assert detox._sod2(df)["impact"] == "typical"
    assert not any("SOD2" in n for n in exercise._analyze_recovery(df)["factors"])
    assert wellness_core._w_oxidative_stress(df) is None
