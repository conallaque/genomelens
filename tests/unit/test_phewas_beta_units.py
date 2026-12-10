# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-505: the biomarker-profile betas are in SD units of the trait, and the score uses them that way.

The module says each beta is a per-allele effect in SD units of the trait. The score treated them as native units: the predicted LDL
moved by a fraction of a mg/dL, the variance explained was divided by the native SD squared (so most traits "explain 0.00%"), and a
trait with a small native SD (HbA1c, creatinine) claimed several percent from two SNPs. Now the deviation is the SD-unit sum times the
trait's SD, and the variance explained is the SD-unit variance itself.
"""
from __future__ import annotations

import pandas as pd
import pytest

from risk import phewas


def frame(genotypes: dict) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=list(genotypes))


def _expected_var_sd(d: dict) -> float:
    return sum(v[2] ** 2 * 2 * v[3] * (1 - v[3]) for v in d["variants"])


def test_every_trait_states_its_beta_unit_and_it_is_one_the_score_knows():
    for name, d in phewas.PHEWAS_TRAITS.items():
        assert phewas.beta_unit(d) in phewas.BETA_UNITS, name


def test_every_continuous_trait_with_two_or_more_snps_explains_a_small_nonzero_share():
    for name, d in phewas.PHEWAS_TRAITS.items():
        if len(d["variants"]) < 2:
            continue
        r = phewas._score_trait(frame({v[0]: v[1] + v[1] for v in d["variants"]}), d, None)
        if r["status"] != "ok":
            continue
        assert 0 < r["variance_explained"] < 0.10, (name, r["variance_explained"])
        assert r["variance_explained"] == pytest.approx(round(_expected_var_sd(d), 4), abs=1e-4), name


def test_a_native_unit_trait_moves_by_the_sd_unit_deviation_times_its_sd():
    ldl = phewas.PHEWAS_TRAITS["LDL cholesterol"]
    g = {v[0]: v[1] + v[1] for v in ldl["variants"]}
    r = phewas._score_trait(frame(g), ldl, None)
    dev_sd = sum(v[2] * (2 - 2 * v[3]) for v in ldl["variants"])
    assert r["predicted_value"] == pytest.approx(round(ldl["mean"] + dev_sd * ldl["sd"], 2), abs=0.01)
    assert abs(r["predicted_value"] - ldl["mean"]) > 1.0, "a mg/dL trait moves by mg/dL, not by a fraction of one"


def test_a_small_sd_trait_no_longer_claims_several_percent_from_two_snps():
    for name in ("HbA1c (predicted)", "Serum creatinine / eGFR"):
        d = phewas.PHEWAS_TRAITS[name]
        r = phewas._score_trait(frame({v[0]: v[1] + v[1] for v in d["variants"]}), d, None)
        assert r["variance_explained_pct"] < 1.0, (name, r["variance_explained_pct"])
