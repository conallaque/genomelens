# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A30 (2026-11-26; E-103 item 1, Lane B's exact percentile): the ledger measures the percentile the engine REPORTS.

E-103 moved the percentile of a polygenic panel from the normal curve of its z-score to the exact rank in the distribution of the score under the panel's own model
(`risk.score_distribution`, Lane B). The ledger recomputer for the CAD percentile shares had copied the engine's formula, so it would have gone on measuring the old curve without any test
failing. Now:

  * a ledger entry that follows the engine is measured THROUGH the engine (`risk.prs._score_panel`, one genome at a time), so changing how the engine reads a percentile changes what the
    entry measures and the stored value fails until it is re-recorded;
  * the two entries recorded on the 14-variant panel name `curve: normal` and keep measuring what was found, whatever the engine does.

Public 1000 Genomes aggregates and the ledger only. Needs `lane-b/E103-exact-percentile` under it (`risk.score_distribution`).
"""
from __future__ import annotations

import gzip
import math

import pytest

import risk.prs as prs
from econ.audit import outcome_targets as ot
from risk.score_distribution import exact_percentile

PANEL = "Coronary Artery Disease"
ENTRIES = {e["id"]: e for e in ot.load()}
ONCE_80 = ENTRIES["cad_prs_percentile_at_or_above_80_locus_once"]
ONCE_95 = ENTRIES["cad_prs_percentile_at_or_above_95_locus_once"]
FOUND_80 = ENTRIES["cad_prs_percentile_at_or_above_80"]
FOUND_95 = ENTRIES["cad_prs_percentile_at_or_above_95"]
#: what `..._locus_once` at the 80th percentile holds when the engine reads the normal curve again, on the panel as it stands (re-measured 2026-11-26 after E-109 corrected the sign of MORF4L1's effect; recorded
#: on 2026-11-25, with that sign inverted, as AFR 0.0076, AMR 0.317, EAS 0.2321, EUR 0.173, SAS 0.0654)
NORMAL_CURVE_80 = {"AFR": 0.003, "AMR": 0.2738, "EAS": 0.1964, "EUR": 0.161, "SAS": 0.0613}


def normal_percentile(effects, doses):
    """The engine's former percentile: the normal curve of the z-score."""
    mean = sum(b * 2.0 * a for b, a in effects)
    sd = math.sqrt(sum(b * b * 2.0 * a * (1.0 - a) for b, a in effects))
    z = (sum(b * d for (b, _), d in zip(effects, doses, strict=True)) - mean) / sd
    return 100.0 * 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def shares(entry):
    return {g: o["share"] for g, o in ot.recompute(entry)["observed"].items()}


def stored(entry):
    return {g: o["share"] for g, o in entry["observed"].items()}


# ── the ledger recomputer ─────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("entry", [ONCE_80, ONCE_95], ids=["80th", "95th"])
def test_an_entry_that_follows_the_engine_is_recorded_against_the_percentile_the_engine_reports(entry):
    assert "curve" not in entry["quantity"]["args"] and "variants" not in entry["quantity"]["args"]
    assert shares(entry) == stored(entry)                                                         # re-recorded: the stored value is what the engine now reports


def test_it_is_measured_through_the_engine_not_through_a_copy_of_its_formula(monkeypatch):
    """Make the engine read the old curve again and the same entry measures the old curve: the recomputer follows whatever the engine does (the numbers are those recorded before A30)."""
    monkeypatch.setattr(prs, "exact_percentile", normal_percentile)
    old = shares(ONCE_80)
    for g, v in NORMAL_CURVE_80.items():
        assert old[g] == pytest.approx(v, abs=0.005), (g, old[g], v)                               # within a sample of the old record (the engine rounds a percentile to 0.1)
    new = stored(ONCE_80)
    assert abs(old["EUR"] - new["EUR"]) > 0.005 and abs(old["AMR"] - new["AMR"]) > 0.005          # and the exact rank is not the same measurement


def test_the_engine_path_agrees_with_the_shared_function_it_calls():
    """The shares the engine path gives are the shares of `exact_percentile` itself on the same genomes: one definition, two ways of reaching it."""
    a = ONCE_80["quantity"]["args"]
    with gzip.open(ot.ROOT / a["samples"], "rt") as fh:
        ids = [s.strip() for s in fh if s.strip()]
    sp = {}
    with gzip.open(ot.ROOT / a["panel"], "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] != "sample":
                sp[f[0]] = f[2]
    rows = {}
    with gzip.open(ot.ROOT / a["fixture"], "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = (f[1], f[2], f[3:])
    vs = prs.PRS_PANELS[PANEL]["variants"]
    effects = [(v["log_or"], v["af"]) for v in vs]
    eur = [i for i, s in enumerate(ids) if sp[s] == "EUR"]

    def dose(v, i):
        ref, alt, gts = rows[v["rsid"]]
        n_alt = sum(1 for x in gts[i].replace("|", "/").split("/") if x == "1")
        return n_alt if v["effect_allele"] == alt else 2 - n_alt
    direct = sum(round(exact_percentile(effects, [dose(v, i) for v in vs]), 1) >= 80 for i in eur) / len(eur)          # the engine reports a percentile to 0.1, so a genome at 79.96 is at 80.0
    assert round(direct, 4) == stored(ONCE_80)["EUR"]


@pytest.mark.parametrize("entry", [FOUND_80, FOUND_95], ids=["80th", "95th"])
def test_the_two_entries_recorded_on_the_14_variant_panel_keep_measuring_the_normal_curve(entry, monkeypatch):
    """A record of what was found: it names its curve and carries its variants, and the engine reading something else does not move it."""
    args = entry["quantity"]["args"]
    assert args["curve"] == "normal" and len(args["variants"]) == 14
    before = shares(entry)
    assert before == stored(entry)
    monkeypatch.setattr(prs, "exact_percentile", lambda effects, doses: 50.0)                       # the engine now reads anything at all
    assert shares(entry) == before


def test_the_curve_and_the_frozen_variants_go_together_and_nothing_else_is_accepted():
    a = dict(ONCE_80["quantity"]["args"])
    with pytest.raises(ValueError, match="curve is 'engine' or 'normal'"):
        ot.cad_percentile_shares(ONCE_80, **a, curve="exact")
    with pytest.raises(ValueError, match="carries the variants it recorded"):
        ot.cad_percentile_shares(FOUND_80, **{k: v for k, v in FOUND_80["quantity"]["args"].items() if k not in ("curve", "variants")}, curve="normal")      # normal, no variants
    with pytest.raises(ValueError, match="carries the variants it recorded"):
        ot.cad_percentile_shares(FOUND_80, **{k: v for k, v in FOUND_80["quantity"]["args"].items() if k != "curve"})                                            # variants, no curve named
    with pytest.raises(ValueError, match="carries the variants it recorded"):
        ot.cad_percentile_shares(ONCE_80, **a, variants=FOUND_80["quantity"]["args"]["variants"], curve="engine")                                                # engine with variants


def test_the_engine_must_score_every_variant_or_the_measurement_is_refused(monkeypatch):
    real = prs._score_panel

    def drop_one(df, panel, sex=None):
        r = dict(real(df, panel, sex))
        r["n_used"] = r.get("n_used", 0) - 1
        return r
    monkeypatch.setattr(prs, "_score_panel", drop_one)
    with pytest.raises(ValueError, match="the engine scored"):
        ot.recompute(ONCE_95)
