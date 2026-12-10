# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A32 (E-104, 2026-11-26): every polygenic panel's allele frequency is the frequency of ITS effect allele in European samples.

A28 measured all seven panels against the 2,504 public 1000 Genomes genomes and listed three variants whose panel `af` was more than 0.10 from the observed European frequency of their
effect allele, as observations: TP53 P72R rs1042522 (panel 0.45, observed 0.285; breast), CLU rs9331896 (0.38, 0.604; Alzheimer) and APOA2 rs5082 (0.25, 0.387; BMI). Lane B read them
against gnomAD (global 0.364, 0.575, 0.338) and found that CLU's 0.38 is the OTHER allele's frequency (C is 0.396 in Europeans); the IGAP-based meta-analysis of Nordestgaard et al.
(BMC Med 2018, PMID 29534716) gives the Alzheimer odds ratio "per T allele" (1.16), so T is the risk allele, the panel's effect allele and sign are right and only the frequency was
wrong. The rule, fixed before the correction: a variant whose `af` differs from the observed European frequency of its effect allele by more than 0.10 takes that frequency, to two
decimals, with the old value named in a comment. The percentile and the z-score both read `af` (the expected mean and variance, and the exact distribution), so a wrong one shifts every
genome's place on the panel.

The observed frequencies are the stored aggregate `data/validation/prs_panel_fit.json` (counts and frequencies, never a genotype), re-measured after the correction. Public data only.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from risk.prs import PRS_PANELS

DOC = json.loads((Path(__file__).resolve().parents[2] / "data" / "validation" / "prs_panel_fit.json").read_text(encoding="utf-8"))


def _variant(rsid):
    return next(v for p in PRS_PANELS.values() for v in p["variants"] if v["rsid"] == rsid)


def _observed(rsid):
    return next(r for e in DOC["panels"].values() for r in e["variants"] if r["rsid"] == rsid)


def test_no_panel_variant_is_listed_for_a_frequency_far_from_the_observed_european_one():
    """The rule's target: nothing is left more than 0.10 from the frequency of its own effect allele in the 503 European samples."""
    assert {n: e["variants_listed"] for n, e in DOC["panels"].items() if e["variants_listed"]} == {}


def test_every_variant_is_within_the_rule_of_its_observed_frequency():
    for panel in PRS_PANELS.values():
        for v in panel["variants"]:
            assert abs(v["af"] - _observed(v["rsid"])["af_eur_observed"]) <= 0.10, v["rsid"]


@pytest.mark.parametrize("rsid,was,now", [("rs1042522", 0.45, 0.29), ("rs9331896", 0.38, 0.60), ("rs5082", 0.25, 0.39)])
def test_the_three_corrected_frequencies_are_the_observed_european_ones(rsid, was, now):
    v = _variant(rsid)
    assert v["af"] == now and v["af"] != was
    assert abs(v["af"] - _observed(rsid)["af_eur_observed"]) < 0.01                      # to the two decimals the panel prints


def test_clu_t_is_the_risk_allele_and_the_common_one_so_its_frequency_is_above_a_half():
    """The orientation this correction rests on: 0.38 was the frequency of C, the other allele. T carries the risk (odds ratio per T allele, IGAP-based meta-analysis) and is common."""
    v = _variant("rs9331896")
    assert v["effect_allele"] == "T" and v["log_or"] > 0 and v["af"] > 0.5
    assert abs(_observed("rs9331896")["af_eur_observed"] - 0.604) < 0.002


def test_nothing_else_moved_the_corrections_are_the_only_variants_that_were_off_by_more_than_the_rule():
    """Every other variant keeps its literature value: the next largest difference in the measurement is below the rule (A28's list held exactly these three)."""
    rest = sorted(abs(v["af"] - _observed(v["rsid"])["af_eur_observed"]) for p in PRS_PANELS.values() for v in p["variants"] if v["rsid"] not in ("rs1042522", "rs9331896", "rs5082"))
    assert rest[-1] < 0.10


def test_every_panel_effect_allele_is_observed_in_europeans_and_within_0_15_of_the_panels_frequency():
    """R8's guard for the polygenic panels (E-424, 2026-11-28): the effect allele of every variant is observed in Europeans in 1000 Genomes phase 3 and the panel's `af` is within 0.15 of the observed frequency (the
    rule of this file, 0.10, is the stricter one; this pins both ends, so a letter no genome carries cannot hide behind a frequency typed beside it). R8 proposed a floor of 0.01; the LPA I4399M variant
    (rs3798220, CAD panel) is 0.0099 in Europeans and a true rare variant, so the floor is 0.005, as for the other three tables (`test_table_frequencies_match_1000g.py`)."""
    n = 0
    for name, panel in DOC["panels"].items():
        for v in panel["variants"]:
            n += 1
            assert v["af_eur_observed"] >= 0.005, (name, v["rsid"], v["effect_allele"], v["af_eur_observed"])
            assert abs(v["af_panel"] - v["af_eur_observed"]) <= 0.15, (name, v["rsid"], v["af_panel"], v["af_eur_observed"])
    assert n >= 60
