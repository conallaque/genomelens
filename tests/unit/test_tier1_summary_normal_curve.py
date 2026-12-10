# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The saved tier-1 summary carries each polygenic panel's normal-curve percentile beside the exact one (ledger E-103, the batch integrator's ask of 2026-11-26).

Since E-103 a panel's `percentile` is the exact rank in the panel's own model distribution, and `percentile_normal_curve` is the number the program gave before. No saved output
carried the second, so a run could not say whether the exact rank moved a panel's tier. `_prs_summary` writes both, and the tier and the exact percentile exactly as before.
SYNTHETIC genotypes only.
"""
from __future__ import annotations

import pandas as pd
import pytest

from pipeline.stages.wellness import _prs_summary
from risk import prs


def _frame(panel_name: str, dose: int) -> pd.DataFrame:
    """A genome carrying `dose` copies of the effect allele at every variant of one panel (synthetic)."""
    rows = {}
    for v in prs.PRS_PANELS[panel_name]["variants"]:
        rsid, ea = (v["rsid"], v.get("effect_allele")) if isinstance(v, dict) else (v[0], v[1])
        other = "A" if ea != "A" else "G"
        rows[rsid] = ea * dose + other * (2 - dose)
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def test_the_summary_carries_the_tier_the_exact_percentile_and_the_normal_curve_value():
    res = prs.analyze_polygenic_scores(_frame("Coronary Artery Disease", 1))
    out = _prs_summary(res)
    panel = res["panels"]["Coronary Artery Disease"]["result"]
    assert set(out["Coronary Artery Disease"]) == {"tier", "percentile", "percentile_normal_curve", "percentile_basis", "z_score", "calibrated"}      # E-165: the basis and the z-score are carried too; X1: whether the ancestry calibration was applied
    assert out["Coronary Artery Disease"] == {"tier": panel["tier"], "percentile": panel["percentile"], "percentile_normal_curve": panel["percentile_normal_curve"],
                                              "percentile_basis": panel["percentile_basis"], "z_score": panel["z_score"], "calibrated": False}      # no reference panel is installed here, so the percentile is the model's own
    assert isinstance(out["Coronary Artery Disease"]["percentile_normal_curve"], float)


def test_every_panel_of_a_result_is_summarized_and_the_exact_and_normal_curve_values_can_differ():
    res = prs.analyze_polygenic_scores(_frame("Coronary Artery Disease", 2))
    out = _prs_summary(res)
    assert set(out) == set(res["panels"])
    assert all(set(v) == {"tier", "percentile", "percentile_normal_curve", "percentile_basis", "z_score", "calibrated"} for v in out.values())
    differs = [n for n, v in out.items() if v["percentile"] is not None and v["percentile_normal_curve"] is not None and v["percentile"] != v["percentile_normal_curve"]]
    assert differs, "the premise: on at least one computed panel the exact rank is not the normal curve's number (that is what the extra key lets a run show)"


@pytest.mark.parametrize("empty", [None, {}, {"panels": {}}])
def test_no_result_gives_an_empty_summary(empty):
    assert _prs_summary(empty) == {}
