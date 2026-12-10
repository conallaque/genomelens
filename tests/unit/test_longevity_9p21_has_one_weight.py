# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The longevity panel gives the 9p21 locus ONE weight (ledger E-101; the coordinator's ruling of 25 November 2026 on the project's delegation; the same defect class as E-061).

THE DEFECT. `LONGEVITY_VARIANTS` held two rows for 9p21, rs10757278 (-0.05 per risk allele) and rs1333049 (-0.04). They are one locus in strong linkage disequilibrium, so a person homozygous for the risk
allele at both was scored for it twice, and the score's variance counted the locus twice. A wellness estimate; no economic value rests on it. NOW: one row, the lead SNP's (rs1333049, -0.04).
SYNTHETIC genotypes only.
"""
from __future__ import annotations

import pandas as pd

from wellness.genetic_age import LONGEVITY_VARIANTS, _score_panel, analyze_genetic_age

TRIO = {"rs10757278", "rs1333049", "rs2383206", "rs10757274"}


def frame(genotypes: dict) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=list(genotypes))


def test_the_9p21_locus_has_one_row_in_the_panel_and_it_is_the_lead_snp():
    rows = [v for v in LONGEVITY_VARIANTS if v[0] in TRIO or str(v[4]).startswith("9p21")]
    assert [(v[0], v[1], v[2]) for v in rows] == [("rs1333049", "C", -0.04)]
    assert len(LONGEVITY_VARIANTS) == 8


def test_a_person_homozygous_for_the_risk_allele_at_both_snps_is_scored_for_the_locus_once():
    got = _score_panel(frame({"rs1333049": "CC", "rs10757278": "GG"}), LONGEVITY_VARIANTS)
    assert [u["rsid"] for u in got["used"]] == ["rs1333049"] and got["n_used"] == 1 and got["n_total"] == 8


def test_a_genome_with_only_the_second_snp_of_the_old_pair_gets_no_9p21_contribution_not_a_second_weight():
    """The proxy is not read: the lead is the locus's row, and the interactions finding is where a proxy stands in."""
    got = _score_panel(frame({"rs10757278": "GG", "rs2736100": "CC"}), LONGEVITY_VARIANTS)
    assert [u["rsid"] for u in got["used"]] == ["rs2736100"]


def test_the_component_note_counts_the_panel_as_it_is():
    r = analyze_genetic_age(frame({"rs2736100": "CC", "rs9420907": "CC", "rs1333049": "CC"}))
    assert r["available"] and "of the 8 longevity variants" in r["component_note"]
    assert r["longevity"]["n_total"] == 8
