# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-105 (2026-11-26): the out-of-sample record of the polygenic panels' allele frequencies, `data/validation/prs_reference_frequencies.json`.

After E-104 the breast panel's European mean z is +0.17, the sum of four small frequency differences. Setting every `af` to the observed European frequency would center it, but only because the reference is the
same 503 samples the fit is checked on. The record measures the repair out of sample (gnomAD v2.1.1 non-Finnish Europeans) and in sample, side by side. These tests pin what the record can be checked against without a
download: that it names the engine's own frequencies (so a changed panel makes it stale loudly), that its decisions and summary are the rules applied to its own numbers, that its European mean z is the identity of its
stored frequencies, that the one panel whose genotypes are a committed fixture (coronary artery disease) recomputes from the repository, and that the allele orientation of a gnomAD record is right.
"""
from __future__ import annotations

import copy
import json

import pytest

from risk.prs import PRS_PANELS
from tools.research import build_prs_panel_fit as FIT
from tools.research import build_prs_reference_frequencies as REF

DOC = json.loads(REF.OUT.read_text(encoding="utf-8"))


# ── the record is about the engine's own panels ─────────────────────────────────────────────────────────────────────────────────

def test_the_record_names_every_variant_of_every_panel_with_the_engines_own_frequency():
    """A panel frequency that changes makes the record stale: rebuild it (`--gnomad DIR --sites SITES.tsv`) and re-read what it says."""
    expected = {(name, v["rsid"]): v["af"] for name, p in PRS_PANELS.items() for v in p["variants"]}
    stored = {(r["panel"], r["rsid"]): r["af_panel"] for r in DOC["variants"]}
    assert stored == expected


def test_every_variant_has_a_reference_record_large_enough_to_mean_something():
    assert DOC["summary"]["variants_without_a_gnomad_record"] == []
    for r in DOC["variants"]:
        g = r["af_gnomad_nfe"]
        assert g and g["an_exomes_genomes"] >= 10_000, (r["rsid"], g)                # tens of thousands of alleles against 1,006
        assert 0.0 <= g["exomes_genomes"] <= 1.0 and 0.0 <= g["genomes"] <= 1.0
    src = DOC["source"]["gnomad"]
    assert (src["release"], src["build"], src["group"]) == ("v2.1.1", "GRCh37", "nfe")
    assert src["responses"]["files"] >= len({r["rsid"] for r in DOC["variants"]}) * 2 and len(src["responses"]["sha256"]) == 64


# ── the decisions and the summary are the rules applied to the stored numbers ───────────────────────────────────────────────────

def test_the_stored_decisions_and_summary_are_the_rules_applied_to_the_stored_numbers():
    assert REF.check_consistent(DOC) == []
    tampered = copy.deepcopy(DOC)
    r = tampered["panels"]["Breast Cancer"]["readings"]["as_they_stand"]
    r["flags"]["fits_europeans"] = not r["flags"]["fits_europeans"]
    assert any("Breast Cancer, as_they_stand" in p for p in REF.check_consistent(tampered))
    tampered = copy.deepcopy(DOC)
    tampered["summary"]["by_reading"]["gnomad_exomes_genomes"]["panels_that_fit_europeans_on_the_normal_curve"] += 1
    assert any("summary" in p for p in REF.check_consistent(tampered))


@pytest.mark.parametrize("reading", sorted(REF.READINGS))
def test_the_european_mean_z_is_the_identity_of_the_stored_frequencies(reading):
    """mean z = sum of 2 x log OR x (observed - used frequency) over the root of the expected variance: a recomputation from the per-variant rows, no genotype needed."""
    for name, p in DOC["panels"].items():
        assert abs(REF.mean_z_identity(DOC, name, reading) - p["readings"][reading]["eur"]["mean_z"]) < 0.002, (name, reading)


@pytest.mark.parametrize("reading", sorted(REF.READINGS))
def test_the_cad_panel_recomputes_from_the_committed_fixture(reading):
    """The CAD sites are a committed fixture, so this panel's whole row is recomputed here, readings included (no download)."""
    name = FIT.CAD
    rows = {r["rsid"]: r for r in DOC["variants"] if r["panel"] == name}
    panel = copy.deepcopy(PRS_PANELS[name])
    for v in panel["variants"]:
        v["af"] = REF._reading_af(reading, v, rows[v["rsid"]])
    again = REF._eur_numbers(FIT.measure_panel(name, panel, None)["groups"]["EUR"])
    assert again == DOC["panels"][name]["readings"][reading]["eur"]


# ── what the record says (pinned: a rebuilt file that says something else must change the prose that quotes it) ────────────────────

def test_what_the_out_of_sample_reference_does_to_the_fit_decisions():
    by = DOC["summary"]["by_reading"]
    base, both, genomes, own = (by[k] for k in ("as_they_stand", "gnomad_exomes_genomes", "gnomad_genomes_only", "1000g_in_sample"))
    assert both["exact_percentile_decisions_that_differ"] == []                         # the out-of-sample reading changes no decision on the percentile the engine reads (the exact rank)
    assert both["normal_curve_decisions_that_differ"] == ["Coronary Artery Disease"]    # and one on the normal curve it replaced (since E-109 corrected a sign, CAD's centering sits near the edge of its interval)
    assert (base["panels_that_fit_europeans_on_the_normal_curve"], base["panels_that_fill_europeans_on_the_exact_percentile"]) == (2, 5)
    assert both["european_mean_z"]["Breast Cancer"] > 0.10                              # the breast panel stays above +0.10 under an independent reference
    assert genomes["flags_that_differ_from_as_they_stand"] == ["Breast Cancer", "Coronary Artery Disease"]       # the breast panel fits under gnomAD's genomes alone: the answer depends on which Europeans
    assert own["largest_abs_european_mean_z"] < 0.002                                   # the in-sample reading centers every panel by construction


def test_the_post_hoc_listing_threshold_is_labeled_and_lists_the_three_variants_it_found():
    assert REF.LIST_AT == 0.05 and "post-hoc" in " ".join(DOC["rule"])
    assert DOC["summary"]["variants_more_than_the_threshold_from_gnomad"] == ["Breast Cancer|rs1799966", "Alzheimer's Disease (Late-onset)|rs1476679", "BMI / Obesity Tendency|rs1137101"]


# ── the allele orientation of a gnomAD record, on synthetic counts ──────────────────────────────────────────────────────────────

def _v(effect: str) -> dict:
    return {"rsid": "rs1", "gene": "G", "effect_allele": effect, "log_or": 0.1, "af": 0.5}


GN = {"rs1": {"1-100-A-G": (30, 100, 10, 50)}}                  # exomes 30 of 100 alleles ALT, genomes 10 of 50: 40 of 150 together


def test_the_effect_allele_frequency_is_oriented_to_the_effect_allele():
    records = {"rs1": [("A", "G", [])]}
    alt = REF.reference_row(_v("G"), records, GN)                 # the effect allele is ALT
    assert alt["exomes_genomes"] == round(40 / 150, 4) and alt["exomes"] == 0.3 and alt["genomes"] == 0.2 and alt["an_exomes_genomes"] == 150
    ref = REF.reference_row(_v("A"), records, GN)                 # the effect allele is REF: one minus
    assert ref["exomes_genomes"] == round(1 - 40 / 150, 4) and ref["exomes"] == 0.7 and ref["genomes"] == 0.8
    assert REF.reference_row(_v("T"), records, GN) is None        # an allele that is neither: no guess


def test_a_multiallelic_site_takes_the_record_whose_alleles_are_the_1000_genomes_records():
    gn = {"rs1": {"1-100-A-C": (90, 100, 45, 50), "1-100-A-G": (30, 100, 10, 50)}}
    row = REF.reference_row(_v("G"), {"rs1": [("A", "G", [])]}, gn)
    assert row["variant_id"] == "1-100-A-G" and row["exomes_genomes"] == round(40 / 150, 4)
    assert REF.reference_row(_v("G"), {"rs1": [("A", "T", [])]}, gn) is None            # no record with those alleles
    assert REF.reference_row(_v("G"), {"rs1": [("AT", "G", [])]}, gn) is None           # an indel record is never read as a SNV


def test_a_group_without_alleles_is_no_frequency():
    gn = {"rs1": {"1-100-A-G": (0, 0, 0, 0)}}
    assert REF.reference_row(_v("G"), {"rs1": [("A", "G", [])]}, gn) is None


def test_the_digest_is_the_name_and_content_of_every_response_in_name_order(tmp_path):
    (tmp_path / "r2_1_search_rs1.json").write_bytes(b"{}")
    (tmp_path / "r2_1_variant_rs1_1-100-A-G.json").write_bytes(b"[1]")
    (tmp_path / "rsids.txt").write_text("rs1\n")                                        # not a response: left out
    d = REF.digest(tmp_path)
    assert (d["files"], d["bytes"]) == (2, 5) and len(d["sha256"]) == 64
    (tmp_path / "r2_1_variant_rs1_1-100-A-G.json").write_bytes(b"[2]")
    assert REF.digest(tmp_path)["sha256"] != d["sha256"]
