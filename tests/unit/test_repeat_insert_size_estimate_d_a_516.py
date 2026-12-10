# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 D-A-516: MAOA-uVNTR and 5-HTTLPR estimated from the insert sizes of read pairs that span the repeat (2026-12-03; coordinator's ruling: a labeled estimate beside the unchanged curated rows).

A 150-base read cannot span a 360-base repeat, so a deletion shows no read fraction there (measured on public HG00096, HG00097, HG00100 and NA19430: no read spans it). A READ PAIR can: its fragment length, measured
from the alignment, is shorter by the deletion's length when the person carries it. The estimate compares the fragment lengths of pairs that span the repeat with those of pairs spanning an equally wide window elsewhere
(same selection of long fragments, so the same bias), and gives each genotype a probability under a flat prior. SYNTHETIC fragment lengths here; the public-genome check is tools/benchmark/validate_repeat_insert_size.py.
"""
from __future__ import annotations

import random

from core.repeat_insert_size import LOCI, estimate


class _Src:
    """Fragment lengths drawn Normal(mu + shift, 45): `genome` lists the allele shifts the person carries; controls have shift zero."""
    def __init__(self, genome, n=40, seed=3, sex_ploidy=None):
        rng = random.Random(seed)
        self.span = [rng.gauss(430 + rng.choice(genome), 45) for _ in range(n)]
        self.ctl = [rng.gauss(430, 45) for _ in range(4000)]
        self._ploidy = sex_ploidy or {}

    def fragment_sizes(self, chrom, left, right, min_mq=30):
        return list(self.span)

    def control_fragment_sizes(self, chrom, width, min_mq=30, **kw):
        return list(self.ctl)

    def sex_ploidy(self):
        return dict(self._ploidy)


def test_5httlpr_names_the_most_likely_genotype_with_a_probability_and_stays_an_estimate():
    for genome, best in (([0, 0], "L/L"), ([-43, -43], "S/S"), ([0, -43], "L/S")):
        r = estimate(_Src(genome, n=300), "5-HTTLPR")
        assert r["state"] == "estimated" and r["label"] == "Estimated" and r["call"] == "no call"
        assert r["most_likely"] == best and r["posterior"][best] > 0.5, (genome, r["posterior"])
        assert abs(sum(r["posterior"].values()) - 1) < 1e-9 and r["n_pairs"] == 300
        assert "no public length truth validated" in r["caveat"]


def test_with_the_few_pairs_a_30x_genome_has_the_estimate_is_honestly_diffuse():
    r = estimate(_Src([0, -43], n=20), "5-HTTLPR")
    assert r["state"] == "estimated" and max(r["posterior"].values()) < 0.9 and "tens of pairs" in estimate(_Src([0], n=20), "MAOA-uVNTR")["reason"]


def test_the_sex_given_sets_the_x_ploidy_and_a_flat_result_says_it_is_uninformative():
    r = estimate(_Src([0], n=12), "MAOA-uVNTR", sex="M")
    assert r["ploidy"] == 1 and r["ploidy_known"] is True and "ploidy_note" not in r
    flat = estimate(_Src([0], n=6), "MAOA-uVNTR")
    assert flat["ploidy"] == 2 and "ploidy_note" in flat and flat["informative"] is False and "treat the probabilities as weak" in flat["informativeness_note"]


def test_maoa_in_a_male_is_one_allele_and_carries_the_activity_class_with_its_source():
    r = estimate(_Src([-30], n=80, sex_ploidy={"X": 1}), "MAOA-uVNTR")
    assert r["ploidy"] == 1 and r["most_likely"] == "3R" and r["posterior"]["3R"] > 0.5
    assert "PMID 9799080" in r["source"] and r["activity"]["low"] > r["activity"]["high"]
    r4 = estimate(_Src([0], n=80, sex_ploidy={"X": 1}), "MAOA-uVNTR")
    assert r4["activity"]["high"] > r4["activity"]["low"] and abs(r4["activity"]["high"] + r4["activity"]["low"] + r4["activity"]["not_classified"] - 1) < 1e-9


def test_too_few_spanning_pairs_or_controls_is_not_assessable_with_the_reason():
    r = estimate(_Src([0, 0], n=2), "5-HTTLPR")
    assert r["state"] == "not_assessable" and "2" in r["reason"] and "3" in r["reason"]


def test_every_locus_declares_its_region_shifts_and_source():
    for name, loc in LOCI.items():
        assert loc["chrom"] and loc["left"] < loc["right"] and 0 in loc["shifts"].values() and loc["source"], name


# ── how it reaches the report ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

from core.repeat_insert_size import attach_to_read_findings  # noqa: E402
from report.pages.read_scans import _repeat_pair_estimates  # noqa: E402


def test_attach_adds_both_estimates_to_an_available_read_findings_result_only():
    res = {"available": True, "repeats": {}, "mito": {}, "chip": {}}
    assert attach_to_read_findings(res, _Src([0, -43], n=40)) is True
    assert set(res["repeat_pair_estimates"]) == {"5-HTTLPR", "MAOA-uVNTR"}
    assert attach_to_read_findings({"available": False}, _Src([0], n=40)) is False and attach_to_read_findings(None, _Src([0])) is False


def test_the_page_prints_probabilities_the_label_the_caveat_and_leaves_the_curated_rows_alone():
    res = {"available": True}
    attach_to_read_findings(res, _Src([-30], n=80, sex_ploidy={"X": 1}))
    html = _repeat_pair_estimates(res["repeat_pair_estimates"])
    assert "Estimated" in html and "no public length truth validated" in html and "MAOA-uVNTR" in html and "5-HTTLPR" in html
    assert "3R" in html and "PMID 9799080" in html and "no call" in html
    assert _repeat_pair_estimates(None) == "" and _repeat_pair_estimates({}) == ""
