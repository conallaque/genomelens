# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A24 (2026-11-24; review B5): the CAD 14-SNP instrument, checked on what is public and on this machine.

THE QUESTION. The in-band statin row (`prs_cad_statin`) carries Mujwara 2022 and Aragam 2020, measured on the top fifth of a GENOME-WIDE polygenic score (odds 1.9
against the rest). The engine flags the top fifth of its own 14-SNP score. Does that flagged group carry 1.9?

WHAT CAN AND CANNOT BE CHECKED. 1000 Genomes carries no phenotype, so the observed odds of the flagged group cannot be measured on public data on this machine; the
check that can be run takes the panel's own published per-allele effects as true (the favorable case) and asks what separation they imply, on the 2,504 public
genotypes. It can fail; it cannot pass alone. The ledger holds two entries, recorded as found:

  * `cad14_implied_top_fifth_odds_as_counted`, PRE-REGISTERED (lane-a.md, A24): every SNP counted as the engine counts it. It PASSES, and this file says why that pass
    is an artifact: the panel's three 9p21 SNPs are one signal (r2 0.85 to 0.97 in these samples) and the score counts them three times, which makes its standard
    deviation larger than a genome-wide score's needs to be for 1.9. A subset of the loci cannot separate more than the whole.
  * `cad14_implied_top_fifth_odds_locus_once`, POST-HOC (decided after the first passed): the locus counted once. The flagged group carries about 1.6 in Europeans, and
    misses 1.9 in four of the five groups.

Neither is a validation (D-031): the row stays research. Public genotypes and published numbers only.
"""
from __future__ import annotations

import math

import pytest

from econ.audit import outcome_targets as ot

BY = {e["id"]: e for e in ot.load()}
AS_COUNTED = BY["cad14_implied_top_fifth_odds_as_counted"]
ONCE = BY["cad14_implied_top_fifth_odds_locus_once"]
GROUPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
Q80 = 0.8416212335729143            # the z that leaves a fifth of a normal distribution above it


def _independent_odds(flag, truth, p0):
    """The same quantity by a longer route: bisection for alpha, then group means by an explicit loop."""
    lo, hi = -30.0, 10.0
    for _ in range(200):
        mid = (lo + hi) / 2
        mean = sum(1 / (1 + math.exp(-(mid + x))) for x in truth) / len(truth)
        lo, hi = (lo, mid) if mean > p0 else (mid, hi)
    alpha = (lo + hi) / 2
    order = sorted(range(len(flag)), key=lambda i: -flag[i])
    top = set(order[: round(0.2 * len(flag))])
    pt = [1 / (1 + math.exp(-(alpha + truth[i]))) for i in top]
    pr = [1 / (1 + math.exp(-(alpha + truth[i]))) for i in range(len(flag)) if i not in top]
    mt, mr = sum(pt) / len(pt), sum(pr) / len(pr)
    return (mt / (1 - mt)) / (mr / (1 - mr))


def _normal_score_sd_for(target_or, p0=0.125):
    """The standard deviation a NORMAL log-odds score needs for its top fifth to carry `target_or` (logistic outcome, mean risk p0)."""
    zs = [-8 + 16 * k / 8000 for k in range(8001)]
    dz = zs[1] - zs[0]
    phi = [math.exp(-z * z / 2) / math.sqrt(2 * math.pi) for z in zs]

    def odds(sig):
        lo, hi = -30.0, 10.0
        for _ in range(100):
            mid = (lo + hi) / 2
            mean = sum(1 / (1 + math.exp(-(mid + sig * z))) * w for z, w in zip(zs, phi, strict=True)) * dz
            lo, hi = (lo, mid) if mean > p0 else (mid, hi)
        a = (lo + hi) / 2
        pt = sum(1 / (1 + math.exp(-(a + sig * z))) * w for z, w in zip(zs, phi, strict=True) if z >= Q80) / sum(w for z, w in zip(zs, phi, strict=True) if z >= Q80)
        pr = sum(1 / (1 + math.exp(-(a + sig * z))) * w for z, w in zip(zs, phi, strict=True) if z < Q80) / sum(w for z, w in zip(zs, phi, strict=True) if z < Q80)
        return (pt / (1 - pt)) / (pr / (1 - pr))

    lo, hi = 0.01, 3.0
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if odds(mid) > target_or else (mid, hi)
    return (lo + hi) / 2


# ── the recomputer's arithmetic, against an independent route ────────────────────────────────────────────────────────

def test_the_top_fifth_odds_function_agrees_with_an_independent_computation():
    truth = [2.0, 1.0, 0.5, 0.0, 0.0, -0.5, -0.5, -1.0, -1.0, -2.0]
    flag = [9, 8, 7, 6, 5, 4, 3, 2, 1, 0]                        # flagged = the first two, the highest truth
    for p0 in (0.05, 0.125, 0.5):
        assert ot._odds_of_top_fifth(flag, truth, p0) == pytest.approx(_independent_odds(flag, truth, p0), rel=1e-9)


def test_two_homogeneous_groups_differ_by_exactly_the_log_odds_gap_whatever_the_prevalence():
    """The flagged fifth has a log odds 0.693 above the rest and nothing else varies, so the odds ratio is 2 at any prevalence."""
    truth = [math.log(2)] * 2 + [0.0] * 8
    flag = [2, 2, 0, 0, 0, 0, 0, 0, 0, 0]
    for p0 in (0.02, 0.2, 0.7):
        assert ot._odds_of_top_fifth(flag, truth, p0) == pytest.approx(2.0, rel=1e-9)


def test_the_flagged_group_is_chosen_by_the_flag_not_by_the_truth():
    """A flag that picks the WRONG fifth gives an odds ratio below one: the function uses `flag` to select and `truth` to price."""
    truth = [3.0, 3.0] + [0.0] * 8
    assert ot._odds_of_top_fifth([0, 0] + [1] * 8, truth, 0.1) < 1.0
    assert ot._odds_of_top_fifth([1, 1] + [0] * 8, truth, 0.1) > 1.0


# ── the ledger entries ───────────────────────────────────────────────────────────────────────────────────────────────

def test_the_entries_are_cross_validity_checks_that_validate_nothing_and_are_counted_nowhere():
    for e in (AS_COUNTED, ONCE):
        assert e["kind"] == ot.CROSS_VALIDITY and e["independent"] is True
        assert "count_as" not in e, "this is an implied-odds check, not a comparison with observed outcomes: it counts as no validation"
        assert e["target"]["value"] == 1.9 and e["target"]["interval"] == [1.8, 2.0]
    assert ot.record_counts()["externally_validated_against_observed_outcomes"] == 0


def test_the_pre_registered_check_passes_in_every_group():
    assert AS_COUNTED["result"] == ot.PASS
    assert all(AS_COUNTED["observed"][g]["odds_flagged_by_engine_score"] >= 1.9 for g in GROUPS)


def test_that_pass_is_an_artifact_because_a_subset_of_loci_cannot_separate_more_than_the_whole():
    """The standard deviation of the engine's score (as counted) exceeds the one a genome-wide score needs for its top fifth to carry 1.9.
    The genome-wide score contains these loci and thousands more, so the instrument cannot have more spread in its true risk."""
    needed = _normal_score_sd_for(1.9)
    assert needed == pytest.approx(0.379, abs=0.003)
    for g in GROUPS:
        assert AS_COUNTED["observed"][g]["sd_engine_score"] > needed * 1.05, g
    assert AS_COUNTED["observed"]["EUR"]["sd_engine_score"] == pytest.approx(0.59, abs=0.01)


def test_counting_the_locus_once_brings_the_true_spread_below_the_genome_wide_scores():
    needed = _normal_score_sd_for(1.9)
    for g in GROUPS:
        assert ONCE["observed"][g]["sd_truth"] < needed * 1.15, g
    assert ONCE["observed"]["EUR"]["sd_truth"] < needed
    assert ONCE["observed"]["EUR"]["sd_truth"] < 0.6 * ONCE["observed"]["EUR"]["sd_engine_score"]


def test_with_the_locus_counted_once_the_flagged_group_misses_in_four_of_five_groups():
    assert ONCE["result"] == ot.MISS
    below = sorted(g for g in GROUPS if ONCE["observed"][g]["odds_flagged_by_engine_score"] < 1.9)
    assert below == ["AFR", "EAS", "EUR", "SAS"]                 # the admixed American group sits at 1.94 (1.92 before E-109 corrected MORF4L1's sign)
    assert ONCE["observed"]["AMR"]["odds_flagged_by_engine_score"] == pytest.approx(1.94, abs=0.02)
    # the review's earlier read-only simulation (L5-01) said about 1.6 for Europeans; this is the same quantity on real genotypes (1.63 as first found, 1.59 since E-109 corrected a sign)
    assert ONCE["observed"]["EUR"]["odds_flagged_by_engine_score"] == pytest.approx(1.59, abs=0.02)
    assert ONCE["observed"]["AFR"]["odds_flagged_by_engine_score"] == pytest.approx(1.47, abs=0.02)


def test_the_verdict_reads_the_group_the_engine_flags_not_the_group_a_better_score_would_flag():
    """At a target of 1.5 the engine's own flag still misses in the African-ancestry samples (1.47) while the top fifth of a locus-once score would clear it in every
    group (1.55 or more): the verdict must follow the engine's flag, since that is the gate the row uses."""
    args = {**ONCE["quantity"]["args"], "target_odds": 1.5}
    fresh = ot.cad14_implied_top_fifth_odds(ONCE, **args)
    assert fresh["observed"]["AFR"]["odds_flagged_by_engine_score"] < 1.5 <= fresh["observed"]["AFR"]["odds_flagged_by_locus_once_score"]
    assert fresh["result"] == ot.MISS
    assert ot.cad14_implied_top_fifth_odds(ONCE, **{**args, "target_odds": 1.4})["result"] == ot.PASS


def test_the_top_fifth_of_a_score_that_counted_the_locus_once_is_better_than_the_engines_flag_and_still_misses_in_europeans():
    eur = ONCE["observed"]["EUR"]
    assert eur["odds_flagged_by_locus_once_score"] > eur["odds_flagged_by_engine_score"]
    assert eur["odds_flagged_by_locus_once_score"] == pytest.approx(1.75, abs=0.03) and eur["odds_flagged_by_locus_once_score"] < 1.9


def test_the_only_linkage_disequilibrium_among_the_fourteen_sites_is_the_9p21_trio():
    """The note's claim, measured from the public fixtures: r2 0.85 to 0.97 inside the trio and below 0.1 for every other pair, in Europeans."""
    args = ONCE["quantity"]["args"]
    variants = args["variants"]
    ids, sp, dosage = ot._cad14_dosages(args["fixture"], args["samples"], args["panel"], variants)
    eur = [i for i, s in enumerate(ids) if sp[s] == "EUR"]
    cols = [[dosage[j][i] for i in eur] for j in range(len(variants))]

    def r2(x, y):
        mx, my = sum(x) / len(x), sum(y) / len(y)
        sxy = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True))
        return sxy * sxy / (sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))

    trio = set(args["locus_snps"])
    for a in range(len(variants)):
        for b in range(a + 1, len(variants)):
            v = r2(cols[a], cols[b])
            if {variants[a]["rsid"], variants[b]["rsid"]} <= trio:
                assert 0.84 <= v <= 0.98, (variants[a]["rsid"], variants[b]["rsid"], v)
            else:
                assert v < 0.1, (variants[a]["rsid"], variants[b]["rsid"], v)


def test_the_locus_is_named_in_the_entry_and_is_the_panels_9p21_trio():
    """The trio is the three variants the engine's panel labels 9p21 when the check was made; the entry carries the panel it checked."""
    from risk.prs import PRS_PANELS
    labels = {v["rsid"]: str(v["gene"]) for v in PRS_PANELS["Coronary Artery Disease"]["variants"]}
    named = set(ONCE["quantity"]["args"]["locus_snps"])
    assert named == {"rs10757278", "rs1333049", "rs2383206"}
    assert {r for r in named if labels.get(r, "9p21").startswith("9p21")} == named           # a trio member still in the engine's panel is labeled 9p21
    assert ONCE["quantity"]["args"]["locus_kept"] in named


def test_what_the_entries_checked_is_the_panels_published_numbers_and_the_engine_still_agrees_with_them():
    """The entries carry the 14 published effects. Every variant the engine's panel still counts has the same effect allele and the same log odds ratio as the entry's
    copy (a typo in either shows here); a variant the engine no longer counts is a change to the panel, which the entry's frozen copy is there to survive.
    E-109 (2026-11-26): MORF4L1 rs7173743's effect carried the PROTECTIVE allele with a positive sign in both copies, a typo that was in the engine too. The as-counted entry
    stays as found (the engine's panel as it stood), the locus-once entry (the panel as it stands, quoted by the instrument check) is re-recorded with the sign corrected, and
    the two copies differ in that one sign and nothing else."""
    from risk.prs import PRS_PANELS
    frozen = {v["rsid"]: v for v in ONCE["quantity"]["args"]["variants"]}
    found = {v["rsid"]: v for v in AS_COUNTED["quantity"]["args"]["variants"]}
    assert len(frozen) == 14 and set(found) == set(frozen)
    assert [r for r in frozen if found[r] != frozen[r]] == ["rs7173743"] and found["rs7173743"]["log_or"] == -frozen["rs7173743"]["log_or"] > -1
    assert found["rs7173743"]["log_or"] > 0 > frozen["rs7173743"]["log_or"]
    for v in PRS_PANELS["Coronary Artery Disease"]["variants"]:
        assert v["rsid"] in frozen, v["rsid"]
        assert (v["effect_allele"], v["log_or"]) == (frozen[v["rsid"]]["effect_allele"], frozen[v["rsid"]]["log_or"]), v["rsid"]


def test_a_locus_that_is_not_in_the_panel_is_refused_not_ignored():
    args = dict(ONCE["quantity"]["args"])
    args["locus_snps"] = ["rs10757278", "rs1333049", "rs0000000"]
    with pytest.raises(ValueError):
        ot.cad14_implied_top_fifth_odds(ONCE, **args)


def test_the_row_stays_research_and_says_the_instrument_is_unmeasured():
    """Nothing here promotes the in-band row: the instrument-transfer assumption is still carried. Its words changed in A25 (the coordinator's ruling, E-061): it no longer
    says only that "nothing shows" the top fifth carries the source's odds, it says that the observed odds cannot be measured on public data and quotes the odds this entry implies
    (`tests/unit/test_cad_row_instrument_caveat_a25.py` pins the figures)."""
    from econ.totals import modeled_total as mt
    text = " ".join(str(a) for a in mt._cad_transfer_assumptions({}))
    assert "instrument transfer" in text and "cannot be measured on public data" in text and "no outcome is observed" in text
