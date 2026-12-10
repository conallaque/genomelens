# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-108 (2026-11-26, found by the E-368 whole-path test): an MR economic row says the direction of the exposure the person actually has.

Every row read "MR: elevated {exposure} → {outcome}" with the action "Reduce {exposure} exposure". But an exposure with a NEGATIVE MR effect (SHBG to type 2 diabetes, coffee consumption to coronary artery disease) has
RR above 1 only when the person's genetic score for it is LOW (SHBG at z -1.01, the 16th percentile, RR 1.50), so the sentence said the opposite of the data. The report's own MR table prints the signed z and the percentile and
was right. The producer's signed `exposure_z` now decides the word; a row without one falls back on the sign of the MR effect, and a row with neither stays "elevated". No priced figure moves (`_MR_NOT_VALUED`). Synthetic inputs only.
"""
from __future__ import annotations

import pandas as pd

from econ.totals import health_economics as he
from risk.mendelian_randomization import MR_LIBRARY, analyze_mr

T2D = "Type 2 Diabetes"
_OTHER = {"T": "C", "A": "G", "G": "A", "C": "T"}          # a non-effect letter: only the dose of the effect allele matters
_ALL_SNPS = sorted({rsid for e in MR_LIBRARY for rsid, *_ in e["exposure_snps"]})


def _mr(doses: dict[str, int]) -> dict:
    """The producer's own output for a synthetic genotype frame: each instrument SNP carries the stated dose of its effect allele (0 when not stated)."""
    rows = []
    for entry in MR_LIBRARY:
        for rsid, effect, _beta, _af in entry["exposure_snps"]:
            d = doses.get(rsid, 0)
            rows.append((rsid, "1", 1000 + len(rows), effect * d + _OTHER[effect] * (2 - d)))
    df = pd.DataFrame(rows, columns=["rsid", "chromosome", "position", "genotype"]).drop_duplicates("rsid").set_index("rsid", drop=False)
    return analyze_mr(df, sex="male")


def _by_exposure(rows: list[dict]) -> dict[str, dict]:
    return {r["phenotype"].split("predicted ")[1]: r for r in rows}


def test_a_negative_effect_exposure_with_a_low_score_is_worded_low():
    """All-reference genotypes: SHBG at z -1.01 (RR 1.20 for type 2 diabetes since E-114, $2,550) is a LOW score, and the row says so. The coffee row that used to be the second case is withheld since E-114
    (the source found no effect), so it carries no score and no row at all."""
    mr = _mr({})
    rows = _by_exposure(he._mr_findings(mr))
    shbg = rows["SHBG"]
    assert shbg["finding"] == "MR: low Genetically predicted SHBG → Type 2 Diabetes (RR 1.20)"
    assert shbg["clinical_benefit"] == "Raise Genetically predicted SHBG exposure toward the average to lower Type 2 Diabetes risk"
    coffee = next(f for f in mr["findings"] if f["exposure"].endswith("coffee consumption"))
    assert coffee["status"] == "projection_withheld" and isinstance(coffee["exposure_z"], float) and "coffee consumption" not in rows
    z = {f["exposure"].split("predicted ")[1]: f["exposure_z"] for f in mr["findings"] if f["status"] == "ok"}
    assert z["SHBG"] < 0                                                               # the producer's own signed score is what the words follow


def test_a_positive_effect_exposure_with_a_high_score_is_worded_elevated():
    """BMI instruments at two effect alleles each: the BMI score is high, RR for coronary artery disease and type 2 diabetes is above 1, and the rows keep the wording they always had."""
    mr = _mr({"rs9939609": 2, "rs1421085": 2, "rs17782313": 2})
    rows = he._mr_findings(mr)
    bmi = [r for r in rows if r["phenotype"].endswith("BMI")]
    assert {r["condition"] for r in bmi} == {"Coronary Artery Disease", T2D}
    for r in bmi:
        assert r["finding"].startswith("MR: elevated Genetically predicted BMI → ")
        assert r["clinical_benefit"] == f"Reduce Genetically predicted BMI exposure to lower {r['condition']} risk"


def test_no_row_of_the_real_library_says_the_opposite_of_its_own_score():
    """Whatever mix of high and low scores a genome has, the word on every emitted row is the sign of that row's own exposure_z (and the check is not vacuous: both words occur)."""
    patterns = [{s: d for s in _ALL_SNPS} for d in (0, 1, 2)]
    for entry in MR_LIBRARY:                                                           # one exposure high, every other low
        patterns.append({**{s: 0 for s in _ALL_SNPS}, **{rsid: 2 for rsid, *_ in entry["exposure_snps"]}})
    words = set()
    for doses in patterns:
        mr = _mr(doses)
        rows = he._mr_findings(mr)
        for r in rows:
            (f,) = [x for x in mr["findings"] if x["status"] == "ok" and x["exposure"] == r["phenotype"] and x["outcome"] == r["condition"]]
            word = r["finding"].split(" ")[1]
            words.add(word)
            assert (word == "low") == (f["exposure_z"] < 0), (r["finding"], f["exposure_z"])
            assert word in ("low", "elevated")
            assert r["clinical_benefit"].startswith("Raise " if word == "low" else "Reduce ")
    assert words == {"low", "elevated"}


def test_a_row_without_a_score_falls_back_on_the_sign_of_the_effect_and_then_on_the_old_wording():
    base = {"status": he._MR_STATUS_COMPUTED, "outcome": T2D, "exposure": "SHBG", "outcome_relative_risk": 1.5, "n_used": 2}
    (low,) = he._mr_findings({"findings": [dict(base, mr_beta=-0.4)]})
    (high,) = he._mr_findings({"findings": [dict(base, mr_beta=0.85)]})
    (unknown,) = he._mr_findings({"findings": [dict(base)]})
    assert low["finding"] == "MR: low SHBG → Type 2 Diabetes (RR 1.50)"
    assert high["finding"] == unknown["finding"] == "MR: elevated SHBG → Type 2 Diabetes (RR 1.50)"
    (override,) = he._mr_findings({"findings": [dict(base, mr_beta=0.85, exposure_z=-1.0)]})        # the person's own score wins over the sign of the effect
    assert override["finding"].startswith("MR: low ")


def test_the_identity_and_the_value_do_not_move_with_the_words():
    """The row is keyed by outcome and exposure (`kind`, `condition`, `phenotype`), never by its sentence, and nothing is valued from here."""
    mr = _mr({})
    for r in he._mr_findings(mr):
        assert r["kind"] == "mr" and r["not_valued_reason"] == he._MR_NOT_VALUED
        assert r["economic_pathway_id"].startswith("mr:")
