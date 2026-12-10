# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A34 (2026-11-26): the six polygenic panels without one get a within-ancestry percentile table, `data/validation/prs_ancestry_tables.json`, and the economics rows use it when they are given the panel's `z_score`.

A19 placed the coronary artery disease score against the person's own ancestry group because the engine's percentile is European-centered and fills the other groups very unevenly. `prs_panel_fit.json` showed the same
for the other panels (33% of East Asian genomes in the atrial fibrillation panel's top 5%, 32% of African-ancestry genomes in the prostate cancer panel's). The table is the quantiles of the engine's own z-score per
superpopulation on the same 2,504 genomes with the same formula. Nothing in a real run reads it until the saved tier-1 summary carries `z_score` (ledger E-165, decided for batch 5). Synthetic inputs and aggregates only.
"""
from __future__ import annotations

import json

import pytest

from econ.totals import health_economics as he
from risk import prs_ancestry as PA
from risk.prs import PRS_PANELS
from tools.research import build_prs_ancestry_tables as TAB

DOC = json.loads(PA.PANEL_TABLES.read_text(encoding="utf-8"))
FIT = json.loads((PA.ROOT / "data" / "validation" / "prs_panel_fit.json").read_text(encoding="utf-8"))["panels"]
SIX = sorted(DOC["panels"])


def test_the_file_is_consistent_and_holds_exactly_the_engines_other_panels():
    assert TAB.check_consistent(DOC) == []
    assert sorted(n for n in PRS_PANELS if n != PA.CAD) == SIX and len(SIX) == 6


@pytest.mark.parametrize("name", SIX)
def test_each_table_was_built_from_the_panel_as_it_stands(name):
    """A changed frequency, effect or variant list makes the table a table of another score: rebuild it (`--sites SITES.tsv`)."""
    assert DOC["panels"][name]["fingerprint"] == TAB.fingerprint(PRS_PANELS[name])
    assert DOC["panels"][name]["n_variants"] == len(PRS_PANELS[name]["variants"]) and DOC["panels"][name]["unscorable"] == []


@pytest.mark.parametrize("name", SIX)
def test_the_moments_are_the_panel_fit_files_for_every_group(name):
    """The same genomes and the same formula as the measurement that found the ancestry problem: the mean and SD of z agree to the rounding, in all five groups."""
    for pop, e in DOC["panels"][name]["populations"].items():
        assert e["mean_z"] == FIT[name]["groups"][pop]["mean_z"] and e["sd_z"] == FIT[name]["groups"][pop]["sd_z"] and e["n"] == FIT[name]["groups"][pop]["n"], (name, pop)


@pytest.mark.parametrize("name", SIX)
def test_a_score_at_a_grid_percentile_of_a_group_is_placed_there(name):
    grid = DOC["grid_percentiles"]
    for pop in PA.SUPERPOPULATIONS:
        q = DOC["panels"][name]["populations"][pop]["quantiles"]
        for want in (5.0, 20.0, 50.0, 80.0, 95.0):
            i = grid.index(want)
            got = PA.within_ancestry_percentile(q[i], pop, name)
            plateau = [grid[k] for k, x in enumerate(q) if x == q[i]]                         # a coarse score sits on a step: every grid point of the step holds the same score
            assert got is not None and plateau[0] <= got <= plateau[-1], (name, pop, want, got, plateau[0], plateau[-1])
        assert PA.within_ancestry_percentile(q[0] - 1.0, pop, name) == 0.0 and PA.within_ancestry_percentile(q[-1] + 1.0, pop, name) == 100.0


def test_the_cad_panel_is_unchanged_and_the_default_panel_is_cad():
    assert PA.has_table(PA.CAD) and all(PA.has_table(n) for n in SIX)
    for pop in PA.SUPERPOPULATIONS:
        assert PA.within_ancestry_percentile(0.4, pop) == PA.within_ancestry_percentile(0.4, pop, PA.CAD)
        assert PA.reference_size(pop) == PA.reference_size(pop, PA.CAD) and PA.reference_size(pop) > 0
    assert PA.within_ancestry_percentile(0.4, "Ashkenazi", SIX[0]) is None and PA.within_ancestry_percentile(0.4, "AFR", "No Such Panel") is None
    assert not PA.has_table("No Such Panel") and not PA.has_table("grid_percentiles")


def test_the_atrial_fibrillation_table_says_how_coarse_it_is():
    """Three variants give a score that takes a handful of values: the table keeps the count, and no group has more than the 27 possible."""
    af = DOC["panels"]["Atrial Fibrillation"]["populations"]
    assert all(e["distinct_scores"] <= 27 for e in af.values())
    assert min(e["distinct_scores"] for e in af.values()) < min(e["distinct_scores"] for e in DOC["panels"]["Type 2 Diabetes"]["populations"].values())


# ── the economics rows, given the panel's z-score ────────────────────────────────────────────────────────────────────────────────────

COVERED = [n for n in SIX if n in he.PRS_ECONOMICS]


def _summary(name: str, z: float | None, tier: str = "High") -> dict:
    info = {"tier": tier, "percentile": 99.0}
    if z is not None:
        info["z_score"] = z
    return {name: info}


def test_some_of_the_six_panels_are_priced_so_the_rows_below_mean_something():
    assert len(COVERED) >= 4, COVERED


@pytest.mark.parametrize("name", COVERED)
def test_a_genome_in_the_top_of_its_own_group_gets_the_within_ancestry_row(name):
    pop = "AFR"
    q = DOC["panels"][name]["populations"][pop]["quantiles"]
    grid = DOC["grid_percentiles"]
    z = q[grid.index(97.0)]
    (row,) = he._prs_findings(_summary(name, z, tier="Average or below"), ancestry=pop)               # the European-centered tier would have given no row
    assert row["prs_percentile_basis"] == f"within-ancestry: {pop} among {PA.reference_size(pop, name)} 1000 Genomes phase 3 samples"
    assert 96.0 <= row["prs_percentile"] <= 98.0
    assert row["evidence"].startswith(f"{name} polygenic tier: High")                                  # at or above the 95th of its own group: High (the cut A19 chose)


@pytest.mark.parametrize("name", COVERED)
def test_the_elevated_band_of_the_group_is_the_80th_to_the_95th(name):
    q = DOC["panels"][name]["populations"]["SAS"]["quantiles"]
    grid = DOC["grid_percentiles"]
    below = he._prs_findings(_summary(name, q[grid.index(70.0)], tier="High"), ancestry="SAS")      # a High European-centered tier, a 70th-percentile score in its own group: no row
    assert below == [] or below[0]["prs_percentile"] >= 80.0
    z = q[grid.index(88.0)]
    wp = PA.within_ancestry_percentile(z, "SAS", name)
    rows = he._prs_findings(_summary(name, z, tier="Average or below"), ancestry="SAS")
    assert (len(rows) == 1) == (wp is not None and wp >= 80.0)
    if rows:
        assert rows[0]["evidence"].startswith(f"{name} polygenic tier: {'High' if wp >= 95.0 else 'Elevated'}")


@pytest.mark.parametrize("name", COVERED)
def test_a_genome_in_the_middle_of_its_own_group_gets_no_row_even_with_a_high_european_tier(name):
    q = DOC["panels"][name]["populations"]["EAS"]["quantiles"]
    z = q[DOC["grid_percentiles"].index(50.0)]
    assert he._prs_findings(_summary(name, z, tier="High"), ancestry="EAS") == []


@pytest.mark.parametrize("name", COVERED)
def test_without_an_ancestry_call_or_a_z_score_the_row_is_what_it_was(name):
    base = he._prs_findings(_summary(name, None))
    assert len(base) == 1 and base[0]["prs_percentile"] == 99.0 and not base[0]["prs_percentile_basis"].startswith("within")
    z = DOC["panels"][name]["populations"]["AFR"]["quantiles"][DOC["grid_percentiles"].index(97.0)]
    assert he._prs_findings(_summary(name, z), ancestry=None)[0]["prs_percentile"] == 99.0                    # no call: the European-centered percentile stands
    assert he._prs_findings(_summary(name, None), ancestry="AFR")[0]["prs_percentile"] == 99.0                # no z-score carried (a real run today): unchanged
