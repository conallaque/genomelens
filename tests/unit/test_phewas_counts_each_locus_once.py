# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PheWAS trait models count each locus once (ledger E-101 and E-061; the coordinator's rulings of 25 November 2026 on the project's delegation; found by Lane A, measured by Lane B).

THE DEFECT. `PHEWAS_TRAITS` predicts a trait by adding each listed variant's effect. Two variants that are one signal (one association seen through linkage disequilibrium) counted that signal twice, both in
the predicted value and in the variance the panel claims to explain. Lane A named BMI (three FTO variants) and fasting glucose and HbA1c (two MTNR1B); measuring every same-trait pair within 500 kb in the
1000 Genomes European group found nine variant entries in eight traits that repeat another's signal (r2 of 0.72 to 0.99): FTO, MTNR1B, SORT1 in LDL, TRIB1 in triglycerides, a height locus, GC in vitamin D,
and CHRNA5 in smoking initiation.

THE RULE (Lane A's, for the PRS panels): r2 of 0.5 or more in the European group is one signal, and the variant with the larger effect stays (ties to the first listed). The measurement is committed as
`data/validation/phewas_ld_clusters.json` (r2 and counts only). SYNTHETIC genotypes only.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from core.rsid_coordinates import lookup
from risk import phewas

DATA = json.loads((Path(__file__).resolve().parents[2] / "data" / "validation" / "phewas_ld_clusters.json").read_text(encoding="utf-8"))
EDGE = DATA["rule"]["edge_r2_at_least"]


def listed(trait):
    return [v[0] for v in phewas.PHEWAS_TRAITS[trait]["variants"]]


def measured(trait, a, b):
    for p in DATA["pairs"]:
        if p["trait"] == trait and {p["a"], p["b"]} == {a, b}:
            return p
    return None


# ── the measurement and its rule ────────────────────────────────────────────────────────────────

def test_the_file_states_its_rule_source_and_that_it_holds_no_genotype():
    assert EDGE == 0.5 and DATA["rule"]["edge_r2_in"] == "EUR"
    assert "largest absolute effect" in DATA["rule"]["kept"] and "1000 Genomes phase 3" in DATA["source"]["samples"]
    assert all(set(p) >= {"trait", "a", "b", "distance", "r2_eur", "n_eur"} for p in DATA["pairs"])
    assert not any("genotype" in k for p in DATA["pairs"] for k in p), "aggregate r2 and counts only"
    assert all(p["n_eur"] == 503 for p in DATA["pairs"]), "every pair was measured in the whole European group"


def test_every_same_trait_pair_within_500_kb_in_the_current_table_was_measured_and_is_below_the_edge():
    """The table cannot regain a duplicate, and cannot gain an unmeasured neighbor, without this failing."""
    pos = {}

    def where(rs):
        if rs not in pos:
            c = lookup(rs)
            pos[rs] = (str(c.chrom), int(c.pos)) if c else None
        return pos[rs]

    checked = 0
    for trait, d in phewas.PHEWAS_TRAITS.items():
        vs = [v[0] for v in d["variants"]]
        for i, a in enumerate(vs):
            for b in vs[i + 1:]:
                pa, pb = where(a), where(b)
                if pa and pb and pa[0] == pb[0] and abs(pa[1] - pb[1]) <= 500_000:
                    got = measured(trait, a, b)
                    assert got is not None and got["r2_eur"] is not None, (trait, a, b, "not measured")
                    assert got["r2_eur"] < EDGE, (trait, a, b, got["r2_eur"], "one signal listed twice")
                    checked += 1
    assert checked >= 12, "the premise: the table still has same-trait neighbors (APOE, HFE, LPA, ...) that were measured and kept"


def test_every_cluster_the_file_names_has_exactly_one_member_left_in_its_trait():
    assert DATA["clusters"], "the premise: there were duplicates"
    for trait, clusters in DATA["clusters"].items():
        now = listed(trait)
        for c in clusters:
            assert [m for m in c["members"] if m in now] == [c["kept"]], (trait, c)
            assert all(d not in now for d in c["dropped"]), (trait, c["dropped"])


def test_the_member_that_stays_is_the_one_with_the_larger_effect_and_ties_go_to_the_first_listed():
    effects = {}
    for t, d in phewas.PHEWAS_TRAITS.items():
        for v in d["variants"]:
            effects.setdefault(t, {})[v[0]] = abs(v[2])
    # the dropped variants are gone from the table, so their effects are read from the git-independent record in the file's pairs
    for trait, clusters in DATA["clusters"].items():
        for c in clusters:
            for p in DATA["pairs"]:
                if p["trait"] == trait and {p["a"], p["b"]} <= set(c["members"]):
                    beta = {p["a"]: abs(p["beta_a"]), p["b"]: abs(p["beta_b"])}
                    if c["kept"] in beta:
                        other = ({p["a"], p["b"]} - {c["kept"]}).pop()
                        assert beta[c["kept"]] >= beta[other], (trait, c["kept"], other)


# ── the loci Lane A named, and the ones the measurement added ────────────────────────────────────

@pytest.mark.parametrize("trait, kept, gone", [
    ("Body Mass Index (BMI)", "rs9939609", ("rs1421085", "rs8050136")),
    ("Fasting glucose", "rs10830963", ("rs1387153",)),
    ("HbA1c (predicted)", "rs10830963", ("rs1387153",)),
    ("LDL cholesterol", "rs599839", ("rs646776",)),
    ("Triglycerides", "rs2954029", ("rs17321515",)),
    ("Height", "rs143384", ("rs6060369",)),
    ("25-OH Vitamin D", "rs2282679", ("rs4588",)),
    ("Smoking initiation", "rs1051730", ("rs16969968",)),
])
def test_each_locus_is_listed_once_in_its_trait(trait, kept, gone):
    now = listed(trait)
    assert kept in now and all(g not in now for g in gone)


def test_a_variant_dropped_from_one_trait_stays_in_another_where_it_is_not_a_duplicate():
    """rs17321515 repeats rs2954029 within triglycerides (r2 0.96), but in HDL it is the only TRIB1 variant."""
    assert "rs17321515" not in listed("Triglycerides") and "rs17321515" in listed("HDL cholesterol")


def test_independent_neighbors_are_kept_apart_and_the_partial_ones_with_them():
    for trait, a, b in (("LDL cholesterol", "rs429358", "rs7412"), ("Iron / ferritin", "rs1800562", "rs1799945"), ("Lipoprotein(a)", "rs10455872", "rs3798220"),
                        ("HDL cholesterol", "rs5882", "rs1864163"), ("C-Reactive Protein", "rs1800795", "rs2069837")):
        assert a in listed(trait) and b in listed(trait) and measured(trait, a, b)["r2_eur"] < 0.2, (trait, a, b)
    # partially correlated (0.2 to 0.5): kept, not merged
    for trait, a, b in (("25-OH Vitamin D", "rs2282679", "rs7041"), ("Testosterone (men)", "rs727428", "rs1799941")):
        assert a in listed(trait) and b in listed(trait) and 0.2 <= measured(trait, a, b)["r2_eur"] < EDGE


# ── what it does to a prediction ─────────────────────────────────────────────────────────────────

def frame(genotypes):
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=list(genotypes))


def test_a_person_homozygous_for_the_risk_allele_at_every_fto_variant_is_predicted_for_the_locus_once():
    """Before: three FTO effects (0.10, 0.10, 0.09 per allele) were added; now one."""
    bmi = phewas.PHEWAS_TRAITS["Body Mass Index (BMI)"]
    g = {"rs9939609": "AA", "rs1421085": "CC", "rs8050136": "AA"}
    r = phewas._score_trait(frame(g), bmi, None)
    fto = [u for u in r["used_variants"] if u["rsid"] in g]
    assert [u["rsid"] for u in fto] == ["rs9939609"]
    beta, af = next((v[2], v[3]) for v in bmi["variants"] if v[0] == "rs9939609")
    assert r["predicted_value"] == pytest.approx(round(bmi["mean"] + beta * (2 - 2 * af) * bmi["sd"], 2), abs=0.01)   # betas in SD units (D-A-505)


def test_the_variance_a_trait_claims_is_the_sum_over_its_listed_variants_only():
    for trait in ("Body Mass Index (BMI)", "Fasting glucose", "LDL cholesterol"):
        d = phewas.PHEWAS_TRAITS[trait]
        g = {v[0]: v[1] + v[1] for v in d["variants"]}
        r = phewas._score_trait(frame(g), d, None)
        want = sum(v[2] ** 2 * 2 * v[3] * (1 - v[3]) for v in d["variants"])   # SD units (D-A-505)
        assert r["variance_explained"] == pytest.approx(round(min(1.0, want), 4), abs=1e-4)
        assert r["n_total"] == len(d["variants"]) and r["n_used"] == len(d["variants"])
