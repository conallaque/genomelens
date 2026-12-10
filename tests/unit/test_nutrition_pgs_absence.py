# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An untyped locus must not make a polygenic score look healthier.

TWO DEFECTS, both measured on the real `_score_pgs`.

**The sentinel.** `_gt` stripped dashes, so `--` collapsed to an empty
string and was correctly treated as missing -- but `NN`, `00`, `II`, `DD`
and `??` passed through as allele strings, scored `.count(risk) == 0`, and
were counted as TYPED. A T2D panel spelled entirely `NN` reported the
**0.1st percentile at 100% coverage**: a genome where nothing was called,
described as a genome at the lowest genetic risk there is.

**The denominator.** `max_possible` accumulated `2 * weight` for every
locus in the definition including unreadable ones, while `raw` accumulated
only over readable ones, and `pop_mean` is half that denominator. A partial
sum was scored against a full-panel mean. One person homozygous for the
risk allele at every locus they were typed at reported the **99.9th
percentile with 7 of 7 T2D loci and the 62.5th with 3 of 7** -- "Very high"
to "Above average" purely by losing data.

`_gt`'s own docstring already named the second one. The diagnosis was
written and the arithmetic was not corrected, which is the failure mode
these tests exist to stop repeating.
"""
from __future__ import annotations

import pandas as pd
import pytest

from wellness.nutrition_advanced import (_PGS_DEFS, _dose, _gt, _score_pgs,
                                         analyze_polygenic_scores,
                                         cardiometabolic_dashboard)

T2D = _PGS_DEFS["T2D"]
#: Every no-call spelling this pipeline has met. Not exhaustive by
#: construction -- which is why `_gt` uses an ACGT allowlist rather than
#: this list.
NO_CALL_SPELLINGS = ("--", "NN", "00", "II", "DD", "??", "", "  ")


def _panel(defn, genotype) -> pd.DataFrame:
    return pd.DataFrame({"genotype": [genotype] * len(defn)},
                        index=[r[0] for r in defn])


def _all_risk(defn) -> pd.DataFrame:
    return pd.DataFrame({"genotype": [r[1] * 2 for r in defn]},
                        index=[r[0] for r in defn])


# ── the sentinel ───────────────────────────────────────────────────────────
@pytest.mark.parametrize("spelling", NO_CALL_SPELLINGS)
def test_no_call_is_not_a_genotype(spelling):
    assert _gt(_panel(T2D, spelling), T2D[0][0]) is None, (
        f"{spelling!r} was read as an allele string")


@pytest.mark.parametrize("spelling", NO_CALL_SPELLINGS)
def test_no_call_has_no_dose(spelling):
    assert _dose(spelling, "T") is None, (
        f"{spelling!r} counted as zero risk alleles, which is a measurement")


@pytest.mark.parametrize("spelling", NO_CALL_SPELLINGS)
def test_an_all_no_call_panel_reports_nothing_rather_than_the_lowest_risk(
        spelling):
    r = _score_pgs(_panel(T2D, spelling), T2D)
    assert r["percentile"] is None, (
        f"{spelling!r} produced percentile {r['percentile']} on a panel "
        f"where nothing was called")
    assert r["score"] is None, "zero is a measurement; None is the absence"
    assert r["coverage"] == 0
    assert r["loci_typed"] == 0, "a no-call must not be counted as typed"
    assert r["withheld_because"], "a withheld figure must say why"


def test_a_real_genotype_is_still_scored():
    """Without this the suite is satisfiable by refusing everything."""
    r = _score_pgs(_all_risk(T2D), T2D)
    assert r["percentile"] is not None and r["percentile"] > 99
    assert r["coverage"] == 100.0
    assert r["loci_typed"] == len(T2D)


def test_dose_counts_real_alleles():
    assert _dose("TT", "T") == 2
    assert _dose("TC", "T") == 1
    assert _dose("CC", "T") == 0, (
        "a genuine homozygous-reference call IS zero, and must stay zero")


# ── the denominator ────────────────────────────────────────────────────────
def test_losing_loci_does_not_lower_the_percentile():
    """The load-bearing one. Same person, fewer measurements."""
    full = _score_pgs(_all_risk(T2D), T2D)
    part = _score_pgs(_all_risk(T2D).iloc[:3], T2D)
    assert part["percentile"] == full["percentile"], (
        f"dropping 4 of 7 loci moved this person from "
        f"{full['percentile']} to {part['percentile']}")
    assert part["coverage"] < full["coverage"], (
        "coverage must still record that less was measured")


def test_losing_loci_does_not_raise_it_either():
    """Symmetry: the bias must be removed, not inverted."""
    lowest = pd.DataFrame(
        {"genotype": ["ACGT".replace(r[1], "")[0] * 2 for r in T2D]},
        index=[r[0] for r in T2D])
    full = _score_pgs(lowest, T2D)
    part = _score_pgs(lowest.iloc[:3], T2D)
    assert part["percentile"] == full["percentile"]


def test_the_truncated_panel_is_visible():
    part = _score_pgs(_all_risk(T2D).iloc[:3], T2D)
    assert part["max_possible"] < part["max_possible_full_panel"], (
        "the narrowing must be reported, not silently applied")
    assert part["loci_in_panel"] == len(T2D)
    assert part["estimand"], "the weaker estimand must name itself"


def test_the_denominator_is_built_from_typed_loci_only():
    part = _score_pgs(_all_risk(T2D).iloc[:3], T2D)
    expected = sum(2 * w for _, _, w, _ in T2D[:3])
    assert part["max_possible"] == pytest.approx(expected, abs=1e-9)


# ── downstream ─────────────────────────────────────────────────────────────
@pytest.mark.parametrize("spelling", ("NN", "00"))
def test_the_dashboard_survives_a_withheld_score(spelling):
    """`score` became None where it used to be 0.0. Formatting a None is
    how the PhenoAge panel crashed; this checks the consumers here."""
    pgs = analyze_polygenic_scores(_panel(T2D, spelling))
    dash = cardiometabolic_dashboard(pgs)
    assert dash["axes"], "the dashboard must still render"
    t2d = next(a for a in dash["axes"] if a["axis"].startswith("Glyc"))
    assert t2d["percentile"] is None
    assert t2d["tier"] == "Insufficient data"
    assert "Insufficient" in t2d["leverage"]


def test_every_panel_survives_a_genome_of_no_calls():
    pgs = analyze_polygenic_scores(_panel(T2D, "NN"))
    assert pgs, "vacuous: no panels were scored"
    for trait, r in pgs.items():
        assert r["tier"] == "Insufficient data", (
            f"{trait} claimed a tier on a genome with no calls")


# ── the clinical consequence, which is why this matters ────────────────────
def test_a_thinly_covered_panel_cannot_report_very_low_risk():
    """What the golden snapshot recorded before this was fixed.

    `tests/snapshots/nutrition_default.json` held FIVE panels reporting
    "Very low" risk off 16.7-28.6% coverage, and `cardiometabolic_dashboard`
    turned each into advice: "LDL stays low even on higher-sat-fat diets",
    "BP stays low on standard sodium intake", "Robust glucose tolerance --
    standard carb intake fine." Dietary reassurance, generated from loci
    that were never read.

    A person typed at ONE locus of six, heterozygous there, sits at the
    middle of the sub-score that one locus defines. They do not sit at the
    bottom of the full panel's distribution, and a report may not tell
    them they do.
    """
    one_of_seven = pd.DataFrame(
        {"genotype": [T2D[0][1] + "ACGT".replace(T2D[0][1], "")[0]]},
        index=[T2D[0][0]])
    r = _score_pgs(one_of_seven, T2D)
    assert r["coverage"] < 30, "fixture must be thinly covered to be the case"
    assert r["percentile"] == pytest.approx(50.0, abs=1.0), (
        f"one heterozygous locus put this person at the "
        f"{r['percentile']}th percentile")

    pgs = {"T2D": {**r, "tier": "unused"}}
    from wellness.nutrition_advanced import _tier_from_percentile
    assert _tier_from_percentile(r["percentile"]) == "Average"

    dash = cardiometabolic_dashboard(
        {"T2D": {**r, "tier": _tier_from_percentile(r["percentile"])}})
    t2d = next(a for a in dash["axes"] if a["axis"].startswith("Glyc"))
    assert "Robust glucose tolerance" not in t2d["leverage"], (
        "a reassurance was issued on the strength of untyped loci")


def test_a_genuine_low_score_is_still_reported_as_low():
    """The correction must not make every result average.

    Alcohol_dependence_protection and Celiac_risk sit at the 0.1st
    percentile in the golden snapshot at 100% coverage, and they should:
    those are measured homozygous-reference calls across the whole panel.
    """
    lowest = pd.DataFrame(
        {"genotype": ["ACGT".replace(r[1], "")[0] * 2 for r in T2D]},
        index=[r[0] for r in T2D])
    r = _score_pgs(lowest, T2D)
    assert r["coverage"] == 100.0
    assert r["percentile"] < 1.0, (
        "a fully typed panel with no risk alleles IS low risk")
