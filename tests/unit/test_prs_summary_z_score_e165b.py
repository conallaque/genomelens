# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-165, second half (2026-11-27; Lane A, decided 2026-11-26): the saved tier-1 summary carries each polygenic panel's `z_score`, which is what lets the economics rows place a genome within its own ancestry group.

`econ.totals.health_economics._prs_findings` replaces a row's percentile and tier with the genome's place among the 1000 Genomes samples of ITS ancestry group (`risk/prs_ancestry.py`: the CAD panel since A19, and the other
six panels since A34), because the engine's percentile is European-centered and fills the top of the groups very unevenly. It needs the panel's `z_score` and an ancestry call that is an OBSERVATION naming one of the five
groups. `_prs_summary` never saved the z-score, so in a real run the within-ancestry path was dead code (Lane B's ledger row E-165). These tests pin what carrying it does and what it leaves alone: a genome with no usable
ancestry call (the portability default, a suppressed or ambiguous call, a group outside the five) gets exactly the rows it got before. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ.totals import health_economics as he
from pipeline.stages.wellness import _prs_summary
from risk import prs
from risk import prs_ancestry as pa

CAD = "Coronary Artery Disease"
T2D = "Type 2 Diabetes"


def _extreme(panel_name: str) -> pd.DataFrame:
    """A synthetic genome carrying two copies of every effect allele that raises risk and none of the ones that lower it: the highest score the panel can give, whatever its sign convention."""
    rows = {}
    for v in prs.PRS_PANELS[panel_name]["variants"]:
        ea = v["effect_allele"]
        other = "A" if ea != "A" else "G"
        rows[v["rsid"]] = ea * 2 if v["log_or"] > 0 else other * 2
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def _saved(panel_name: str = CAD) -> dict:
    return _prs_summary(prs.analyze_polygenic_scores(_extreme(panel_name)))


def _row(rows: list[dict], panel: str) -> dict:
    (row,) = [r for r in rows if r["condition"] == panel]
    return row


def test_each_panel_of_the_saved_summary_carries_its_z_score_and_an_unscored_panel_carries_none():
    res = prs.analyze_polygenic_scores(_extreme(CAD))
    out = _prs_summary(res)
    assert out[CAD]["z_score"] == res["panels"][CAD]["result"]["z_score"] and isinstance(out[CAD]["z_score"], float)
    assert all((v["z_score"] is None) == (v["percentile"] is None) for v in out.values())          # a panel with no percentile has no z-score either
    assert any(v["z_score"] is None for v in out.values()), "the premise: a one-panel genome leaves the other panels unscored"


def test_an_observed_ancestry_call_places_the_cad_row_within_its_group():
    saved = _saved()
    group = he._prs_superpopulation({"value": "AFR", "is_observation": True})
    assert group == "AFR"
    row = _row(he._prs_findings(saved, ancestry=group), CAD)
    assert row["prs_percentile_basis"] == f"within-ancestry: AFR among {pa.reference_size('AFR')} 1000 Genomes phase 3 samples"
    assert row["prs_percentile"] == round(pa.within_ancestry_percentile(saved[CAD]["z_score"], "AFR"), 1)
    assert row["evidence"].startswith(f"{CAD} polygenic tier: High") and "within-ancestry: AFR" in row["evidence"]      # the top of its own group is High


def test_the_place_within_the_group_follows_the_groups_own_distribution():
    """The same z-score sits at different places in different groups, so the carried z-score, not the European-centered percentile, is what the row now reports."""
    saved = _saved()
    got = {g: _row(he._prs_findings(saved, ancestry=g), CAD)["prs_percentile"] for g in pa.SUPERPOPULATIONS}
    assert got == {g: round(pa.within_ancestry_percentile(saved[CAD]["z_score"], g), 1) for g in pa.SUPERPOPULATIONS}
    assert all(0.0 <= p <= 100.0 for p in got.values())


@pytest.mark.parametrize("call", [
    None,
    {"value": "european", "is_observation": False},         # the portability default every audit genome carries
    {"value": "AFR", "is_observation": False},              # a model default is not a call, whatever it names
    {"value": "Ashkenazi", "is_observation": True},         # an observation outside the five groups is never used
    {"value": "unknown", "is_observation": True},
])
def test_a_genome_without_a_usable_ancestry_call_gets_the_rows_it_got_before(call):
    saved = _saved()
    assert he._prs_superpopulation(call) is None
    without = {n: {k: v for k, v in d.items() if k != "z_score"} for n, d in saved.items()}
    assert he._prs_findings(saved, ancestry=he._prs_superpopulation(call)) == he._prs_findings(without)
    row = _row(he._prs_findings(saved, ancestry=he._prs_superpopulation(call)), CAD)
    assert not row["prs_percentile_basis"].startswith("within-ancestry")


def test_the_defect_this_change_closes_a_summary_without_the_z_score_cannot_be_placed_even_with_a_call():
    """The state before the change, as a test of the mechanism: no z-score in the dict, no within-ancestry row, whatever the ancestry."""
    saved = _saved()
    without = {n: {k: v for k, v in d.items() if k != "z_score"} for n, d in saved.items()}
    assert he._prs_findings(without, ancestry="AFR") == he._prs_findings(without)
    assert he._prs_findings(saved, ancestry="AFR") != he._prs_findings(saved)


@pytest.mark.skipif(not hasattr(pa, "has_table"), reason="A34's within-ancestry tables for the other six panels are not in this tree")
def test_once_a34_is_present_the_other_panels_are_placed_within_their_group_too():
    saved = _saved(T2D)
    row = _row(he._prs_findings(saved, ancestry="EAS"), T2D)
    assert row["prs_percentile_basis"] == f"within-ancestry: EAS among {pa.reference_size('EAS', T2D)} 1000 Genomes phase 3 samples"
    assert row["prs_percentile"] == round(pa.within_ancestry_percentile(saved[T2D]["z_score"], "EAS", T2D), 1)
