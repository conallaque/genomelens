# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A28 (2026-11-25; my ranking, item 2): every polygenic panel's score measured against the public 1000 Genomes samples, and the decisions fixed before the measurement.

`data/validation/prs_panel_fit.json` holds, per panel as it stands, the spread of the engine's own z-score and how its European-centered percentile fills each ancestry group, and
per variant the observed European frequency beside the panel's. The decisions (fits Europeans, miss, variant listed) were written down before any z-score of the six other panels
was computed (`lane-a.md`, A28). This file pins the rules, the formula, the stored file's consistency, the part that can be recomputed from committed data (the CAD sites), and that
the file holds no genotype. The genotypes of the other sites were read from the public EBI VCFs and deleted after use, so only the CAD slice is recomputed here.
Synthetic inputs and the public aggregate file only.
"""
from __future__ import annotations

import json

import pytest

from risk.prs import PRS_PANELS
from tools.research import build_prs_panel_fit as F

DOC = json.loads(F.OUT.read_text(encoding="utf-8"))


def _entry(sd=1.0, s80=0.20, s95=0.05, n=500, variants=()):
    from tools.research.build_prs_panel_fit import _wilson
    row = {"n": n, "mean_z": 0.0, "sd_z": sd}
    for th, share in (("80", s80), ("95", s95)):
        lo, hi = _wilson(round(share * n), n)
        row[f"share_ge_{th}"], row[f"wilson_{th}"] = share, [round(lo, 4), round(hi, 4)]
        row[f"exact_share_ge_{th}"], row[f"exact_wilson_{th}"] = share, [round(lo, 4), round(hi, 4)]
    return {"n_variants": len(variants), "variants": list(variants), "groups": {"EUR": row}}


# ── the rules ────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_panel_with_a_unit_spread_and_filled_tails_fits_europeans():
    j = F.judge(_entry())
    assert j["fits_europeans"] is True and j["misses"] == []


@pytest.mark.parametrize("sd,fits,miss", [(0.90, True, False), (1.10, True, False), (0.899, False, False), (1.101, False, False), (0.80, False, False), (0.799, False, True), (1.25, False, False), (1.251, False, True)])
def test_the_spread_thresholds_are_the_ones_fixed_before_the_measurement(sd, fits, miss):
    j = F.judge(_entry(sd=sd))
    assert j["fits_europeans"] is fits and bool(j["misses"]) is miss


def test_a_european_share_whose_interval_excludes_its_target_is_a_miss_with_its_reason():
    j = F.judge(_entry(s80=0.40, n=500))
    assert j["fits_europeans"] is False and any("80th percentile" in m for m in j["misses"])
    j = F.judge(_entry(s95=0.14, n=500))
    assert any("95th percentile" in m for m in j["misses"])


def test_a_variant_is_listed_only_when_its_frequency_differs_by_more_than_a_tenth():
    vs = [{"rsid": "rs1", "af_difference": 0.10}, {"rsid": "rs2", "af_difference": -0.1001}, {"rsid": "rs3", "af_difference": 0.02}]
    assert F.judge(_entry(variants=vs))["variants_listed"] == ["rs2"]


# ── the formula ──────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_score_is_the_engines_z_over_the_variants():
    vs = [{"rsid": "a", "log_or": 0.5, "af": 0.5}, {"rsid": "b", "log_or": -0.2, "af": 0.1}]
    dose = {"a": [0, 1, 2], "b": [0, 0, 2]}
    mean = 0.5 * 2 * 0.5 + (-0.2) * 2 * 0.1
    sd = (0.25 * 2 * 0.5 * 0.5 + 0.04 * 2 * 0.1 * 0.9) ** 0.5
    got = F.panel_scores(vs, dose, 3)
    assert got == pytest.approx([(0.0 - mean) / sd, (0.5 - mean) / sd, (0.5 * 2 - 0.4 - mean) / sd])


def test_the_effect_allele_dosage_follows_ref_alt_and_refuses_what_it_cannot_read():
    rec = {"r1": [("A", "G", [0, 1, 2])], "r2": [("A", "G", [0, 1, 2])], "r3": [("A", "G", [0, 1, 2])], "r4": [("AT", "G", [0, 1, 2])]}
    assert F.dosages({"rsid": "r1", "effect_allele": "G"}, rec) == [0, 1, 2]              # the effect allele is ALT: the ALT count
    assert F.dosages({"rsid": "r2", "effect_allele": "A"}, rec) == [2, 1, 0]              # the effect allele is REF: 2 minus the ALT count
    assert F.dosages({"rsid": "r3", "effect_allele": "T"}, rec) is None                   # neither: not scorable, never guessed
    assert F.dosages({"rsid": "r4", "effect_allele": "G"}, rec) is None                   # an indel record is not a SNP record
    assert F.dosages({"rsid": "nope", "effect_allele": "G"}, rec) is None


def test_a_variant_in_a_region_inverted_between_builds_is_read_in_the_builds_own_letter():
    msmb = next(v for p in PRS_PANELS.values() for v in p["variants"] if v["rsid"] == "rs10993994")
    assert F.effect_allele(msmb) == "T" and msmb["effect_allele"] == "A"                  # GRCh37 T, GRCh38 A
    assert F.effect_allele({"rsid": "x", "effect_allele": "C"}) == "C"


# ── the stored file ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_stored_decisions_are_the_rules_applied_to_the_stored_numbers():
    assert F.check_consistent(DOC) == []


def test_a_stored_decision_that_disagrees_with_its_numbers_is_caught():
    bad = json.loads(json.dumps(DOC))
    name = next(iter(bad["panels"]))
    bad["panels"][name]["fits_europeans"] = not bad["panels"][name]["fits_europeans"]
    assert F.check_consistent(bad)


def test_the_file_has_every_panel_as_it_stands_and_each_panels_own_variants():
    assert set(DOC["panels"]) == set(PRS_PANELS)
    for name, panel in PRS_PANELS.items():
        assert [v["rsid"] for v in DOC["panels"][name]["variants"]] == [v["rsid"] for v in panel["variants"]], name
        assert {v["rsid"]: v["af_panel"] for v in DOC["panels"][name]["variants"]} == {v["rsid"]: v["af"] for v in panel["variants"]}, name


def test_the_cad_slice_is_recomputed_from_the_committed_fixture():
    """The CAD panel's sites are in the repository (A5), so its numbers are reproduced here; the other panels' sites were fetched and deleted."""
    again = F.measure_panel(F.CAD, PRS_PANELS[F.CAD], None)
    stored = DOC["panels"][F.CAD]
    assert again["groups"] == stored["groups"] and again["variants"] == stored["variants"] and again["n_variants"] == stored["n_variants"]
    assert stored["groups"]["EUR"]["sd_z"] == pytest.approx(1.0155, abs=1e-3)               # the A25 repair, measured again with this tool (1.0035 until E-109 corrected the sign of MORF4L1's effect)


def test_the_file_is_aggregate_only():
    text = F.OUT.read_text(encoding="utf-8")
    assert "0|1" not in text and "1|1" not in text and "HG0" not in text and "NA1" not in text
    for entry in DOC["panels"].values():
        assert set(entry) == {"n_variants", "variants", "unscorable", "groups", "fits_europeans", "misses", "exact_model_fills_europeans", "exact_model_misses", "variants_listed"}
        for g in entry["groups"].values():
            assert set(g) == {"n", "mean_z", "sd_z", "share_ge_80", "wilson_80", "share_ge_95", "wilson_95", "exact_share_ge_80", "exact_wilson_80", "exact_share_ge_95", "exact_wilson_95"}
        for v in entry["variants"]:
            assert set(v) == {"rsid", "gene", "effect_allele", "log_or", "af_panel", "af_eur_observed", "af_difference"}


def test_every_group_has_all_of_its_samples():
    for entry in DOC["panels"].values():
        assert {p: g["n"] for p, g in entry["groups"].items()} == {"AFR": 661, "AMR": 347, "EAS": 504, "EUR": 503, "SAS": 489}


# ── the pipeline on a toy panel (a synthetic sites file in the fetched format) ────────────────────────────────────────────────

def _toy_sites(tmp_path, genotype_of):
    ids, _group = F._read_samples()
    line = "\t".join(["rsToy", "1", "100", "A", "G", *[genotype_of(i) for i in range(len(ids))]])
    p = tmp_path / "sites.tsv"
    p.write_text(line + "\n", encoding="utf-8")
    return p


TOY = {"variants": [{"rsid": "rsToy", "effect_allele": "G", "log_or": 0.3, "af": 0.5, "gene": "toy"}]}


def test_a_toy_panel_with_hardy_weinberg_genotypes_has_a_unit_spread_and_the_stated_variant_frequency(tmp_path):
    pattern = ["0|0", "0|1", "1|0", "1|1"]                         # dosages 0, 1, 1, 2: allele frequency 0.5, variance 0.5
    entry = F.measure_panel("toy", TOY, _toy_sites(tmp_path, lambda i: pattern[i % 4]))
    assert entry["n_variants"] == 1 and set(entry["groups"]) == {"AFR", "AMR", "EAS", "EUR", "SAS"}
    assert entry["groups"]["EUR"]["n"] == 503 and 0.9 <= entry["groups"]["EUR"]["sd_z"] <= 1.1
    v = entry["variants"][0]
    assert v["af_panel"] == 0.5 and abs(v["af_eur_observed"] - 0.5) < 0.05 and abs(v["af_difference"]) < 0.05


def test_a_toy_panel_everyone_carries_the_same_genotype_is_a_miss_and_its_variant_is_listed(tmp_path):
    entry = F.measure_panel("toy", TOY, _toy_sites(tmp_path, lambda i: "0|0"))                    # nobody carries the effect allele: z is constant, SD 0
    j = F.judge(entry)
    assert entry["groups"]["EUR"]["sd_z"] == 0.0 and j["fits_europeans"] is False and any("European SD" in m for m in j["misses"])
    assert j["variants_listed"] == ["rsToy"]                                                          # panel af 0.5 against an observed 0.0


def test_a_site_the_data_cannot_score_is_named_and_left_out_not_guessed(tmp_path):
    two = {"variants": [{"rsid": "rsToy", "effect_allele": "G", "log_or": 0.3, "af": 0.5, "gene": "toy"},
                        {"rsid": "rsNot", "effect_allele": "T", "log_or": 0.2, "af": 0.4, "gene": "x"}]}              # no record at all for the second
    entry = F.measure_panel("toy", two, _toy_sites(tmp_path, lambda i: ["0|0", "0|1", "1|0", "1|1"][i % 4]))
    assert entry["unscorable"] == ["rsNot"] and entry["n_variants"] == 1 and [v["rsid"] for v in entry["variants"]] == ["rsToy"]


def test_a_panel_none_of_whose_variants_can_be_scored_stops_the_build(tmp_path):
    with pytest.raises(SystemExit):
        F.measure_panel("toy", {"variants": [{"rsid": "rsToy", "effect_allele": "T", "log_or": 0.3, "af": 0.5, "gene": "toy"}]}, _toy_sites(tmp_path, lambda i: "0|1"))


# ── the exact model distribution (post-hoc) ──────────────────────────────────────────────────────────────────────────────────

def _brute(variants, dose, n):
    """The same percentile by enumerating every genotype combination: P(S < s) + half of P(S = s) under independent Binomial(2, af) doses."""
    import itertools
    combos = []
    for ds in itertools.product((0, 1, 2), repeat=len(variants)):
        p = 1.0
        for v, d in zip(variants, ds, strict=True):
            af = v["af"]
            p *= ((1 - af) ** 2, 2 * af * (1 - af), af ** 2)[d]
        combos.append((round(sum(v["log_or"] * d for v, d in zip(variants, ds, strict=True)), 6), p))
    out = []
    for i in range(n):
        s = round(sum(v["log_or"] * dose[v["rsid"]][i] for v in variants), 6)
        out.append(100.0 * (sum(p for x, p in combos if x < s - 1e-9) + 0.5 * sum(p for x, p in combos if abs(x - s) <= 1e-9)))
    return out


def test_the_exact_percentile_of_a_one_variant_panel_is_the_binomial_rank():
    vs = [{"rsid": "a", "log_or": 0.3, "af": 0.5}]
    assert F.model_percentiles(vs, {"a": [0, 1, 2]}, 3) == pytest.approx([12.5, 50.0, 87.5])
    prot = [{"rsid": "a", "log_or": -0.3, "af": 0.5}]                                    # a protective variant: the same ranks, reversed
    assert F.model_percentiles(prot, {"a": [0, 1, 2]}, 3) == pytest.approx([87.5, 50.0, 12.5])


def test_the_exact_percentile_agrees_with_enumerating_every_genotype():
    vs = [{"rsid": "a", "log_or": 0.2, "af": 0.5}, {"rsid": "b", "log_or": 0.5, "af": 0.1}, {"rsid": "c", "log_or": -0.3, "af": 0.3}]
    dose = {"a": [0, 1, 2, 2, 0, 1], "b": [0, 0, 1, 2, 1, 1], "c": [2, 1, 0, 1, 1, 0]}
    assert F.model_percentiles(vs, dose, 6) == pytest.approx(_brute(vs, dose, 6), abs=1e-6)


def test_a_score_led_by_a_rare_large_effect_has_a_heavier_normal_tail_than_the_exact_model():
    """The shape problem the post-hoc reading separates: the normal curve puts more genomes in the top 5% than the exact model does when one rare allele carries the score."""
    for name in ("Breast Cancer", "Alzheimer's Disease (Late-onset)", "Atrial Fibrillation"):
        eur = DOC["panels"][name]["groups"]["EUR"]
        assert eur["exact_share_ge_95"] < eur["share_ge_95"] - 0.015, name
    lo, hi = DOC["panels"]["Alzheimer's Disease (Late-onset)"]["groups"]["EUR"]["exact_wilson_95"]
    assert lo <= 0.05 <= hi                                                             # and with it the 5% target is inside the interval (breast: no longer, after E-104; see below)


def test_the_stored_misses_of_the_normal_curve_and_the_exact_models_reading_are_what_the_notes_say():
    fits = {n: e["fits_europeans"] for n, e in DOC["panels"].items()}
    # CAD reads False here since E-109: with the sign of MORF4L1's effect corrected, the NORMAL-curve share at or above the 80th percentile is 16.1% (interval 13.2% to 19.6%), not 20%. The engine reads the
    # EXACT rank since E-103 and that still fills Europeans (below), so this is the old curve's reading, not the engine's
    assert fits == {"Coronary Artery Disease": False, "Type 2 Diabetes": True, "Breast Cancer": False, "Prostate Cancer": False, "Alzheimer's Disease (Late-onset)": False,
                    "Atrial Fibrillation": False, "BMI / Obesity Tendency": True}
    exact = {n: e["exact_model_fills_europeans"] for n, e in DOC["panels"].items()}
    # five of seven fill Europeans with no normal approximation. The three-variant AFib score is too discrete. BREAST fills them no longer (A32, E-104): correcting TP53 P72R's
    # frequency removed an error that had been offsetting four small ones (below), and its top fifth now holds 25.1% of Europeans
    assert exact == {n: n not in ("Atrial Fibrillation", "Breast Cancer") for n in DOC["panels"]}


def test_after_e104_the_breast_panels_european_offset_is_the_sum_of_small_frequency_differences_a32():
    """E-105 (recorded, open for the author): no breast variant is more than 0.10 from its observed European frequency, yet the panel's z is +0.17 on average in Europeans, because
    FGFR2 rs2981582 (panel 0.38, observed 0.42), TOX3 rs3803662 (0.26, 0.29), XRCC3 (0.35, 0.39) and RAD51 (0.05, 0.08) are each a little low and all push the same way. The mean of z in a
    group is exactly the sum over variants of 2 x log OR x (observed - panel frequency) over the panel SD, so this is an identity of the file, not an estimate."""
    import math
    e = DOC["panels"]["Breast Cancer"]
    vs = e["variants"]
    sd = math.sqrt(sum(v["log_or"] ** 2 * 2 * v["af_panel"] * (1 - v["af_panel"]) for v in vs))
    parts = {v["rsid"]: 2 * v["log_or"] * (v["af_eur_observed"] - v["af_panel"]) / sd for v in vs}
    assert e["groups"]["EUR"]["mean_z"] == pytest.approx(sum(parts.values()), abs=0.005) and e["groups"]["EUR"]["mean_z"] > 0.15
    assert max(abs(v["af_difference"]) for v in vs) < 0.10                            # the 0.10 rule sees none of them
    assert parts["rs2981582"] + parts["rs3803662"] > 0.12                             # FGFR2 and TOX3 carry most of it
    assert e["exact_model_fills_europeans"] is False and e["groups"]["EUR"]["exact_share_ge_80"] > 0.23


def test_the_european_centered_percentile_mislabels_other_groups_on_five_of_the_seven_panels():
    """The size of the ancestry problem, from the stored shares at the 95th percentile (5% by construction): on five panels some other group has at least 9% of its genomes there
    (up to a third of African-ancestry genomes on the prostate panel and 45% of East Asian ones on the atrial fibrillation panel); the type 2 diabetes and BMI panels stay under 9%."""
    worst = {n: max(g["share_ge_95"] for p, g in e["groups"].items() if p != "EUR") for n, e in DOC["panels"].items()}
    assert {n for n, w in worst.items() if w >= 0.09} == {"Coronary Artery Disease", "Breast Cancer", "Prostate Cancer", "Alzheimer's Disease (Late-onset)", "Atrial Fibrillation"}
    assert DOC["panels"]["Prostate Cancer"]["groups"]["AFR"]["share_ge_95"] > 0.30 and DOC["panels"]["Atrial Fibrillation"]["groups"]["EAS"]["share_ge_95"] > 0.40


def test_the_exact_percentile_the_engine_reads_since_e103_mislabels_other_groups_on_the_same_five_panels_a32():
    """The same measurement on the percentile the engine reports now (the exact columns): the same five panels have a group at 9% or more of its genomes at the 95th percentile, a little
    less than on the normal curve it replaced (atrial fibrillation's East Asian figure falls from 45% to 33%, the prostate African-ancestry one from 33% to 32%)."""
    worst = {n: max(g["exact_share_ge_95"] for p, g in e["groups"].items() if p != "EUR") for n, e in DOC["panels"].items()}
    assert {n for n, w in worst.items() if w >= 0.09} == {"Coronary Artery Disease", "Breast Cancer", "Prostate Cancer", "Alzheimer's Disease (Late-onset)", "Atrial Fibrillation"}
    assert DOC["panels"]["Prostate Cancer"]["groups"]["AFR"]["exact_share_ge_95"] > 0.30 and DOC["panels"]["Atrial Fibrillation"]["groups"]["EAS"]["exact_share_ge_95"] > 0.30
    assert DOC["panels"]["Atrial Fibrillation"]["groups"]["EAS"]["exact_share_ge_95"] < DOC["panels"]["Atrial Fibrillation"]["groups"]["EAS"]["share_ge_95"] - 0.10


# ── A30 (2026-11-26, after E-103): the builder's exact percentile is the engine's function ─────────────────────────────────────

def test_the_panel_fit_builder_reads_the_exact_percentile_from_the_engines_function_and_one_grid_a30():
    from risk import score_distribution as sd
    from risk.score_distribution import exact_percentile
    from tools.research import build_prs_panel_fit as pf
    assert pf.GRID == sd.GRID
    vs = [{"rsid": f"r{i}", "log_or": b, "af": a} for i, (b, a) in enumerate([(0.30, 0.10), (-0.12, 0.45), (0.05, 0.80)])]
    dose = {"r0": [0, 1, 2, 0], "r1": [2, 1, 0, 1], "r2": [1, 1, 2, 0]}
    got = pf.model_percentiles(vs, dose, 4)
    want = [exact_percentile([(v["log_or"], v["af"]) for v in vs], [dose[v["rsid"]][i] for v in vs]) for i in range(4)]
    assert got == want


def test_the_stored_record_says_which_curve_each_column_is_a32():
    """A32 (2026-11-26): after E-103 the engine reads the exact distribution, so the file says the normal-curve columns are the engine's FORMER percentile and the exact columns are its percentile
    now, in its own words (`_about` and the rule for the post-hoc reading), and says when the sites were read."""
    assert "before E-103" in DOC["_about"] and "since E-103" in DOC["_about"]
    assert "since E-103" in DOC["rule"]["exact_model_fills_europeans (post-hoc)"]
    assert "2026-11-26" in DOC["source"]["other_sites"] and "2026-11-25" in DOC["source"]["other_sites"]
