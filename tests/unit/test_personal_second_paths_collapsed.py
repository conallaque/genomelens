# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The personal sheet no longer re-prices findings valued upstream.

Seven blocks in `analyze_personal_economics` priced findings that their
upstream producers already emit into findings_with_economics, multiplying a
curated figure by a bare constant and bypassing the registry loop's refusals.
COMT and OPRM1 are source-genre mismatches upstream, Addiction Genetics is a
hypothetical source, and the vitamin D wellness row is refused; all were
booked here anyway. On the public GIAB trio the whole individual total
($5,937) was two of these items. They are collapsed like the HLA and carrier
second paths: the upstream row is the single valuation, and a finding no
upstream row owns is reported without a value, never dropped.

Also pinned: the biological-age branch books only a measured, older clock.

Synthetic inputs only.
"""
from __future__ import annotations

import pandas as pd
import pytest

import econ.health_economics as he
from econ.pathway import economic_refusal

COLLAPSED = ("Compound Interaction", "Expanded Polygenic Score",
             "Addiction Genetics", "Neurochemistry", "Mendelian Randomization",
             "PheWAS Biomarker", "Wellness Genetics")


def _df(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chromosome", "position",
                                     "genotype"])
    return df.set_index("rsid", drop=False)


#: Real analyzers on synthetic genotypes: MTHFR 677TT, COMT Val/Val,
#: reduced vitamin D synthesis.
#: (plus strand: 677TT is AA at rs1801133, 1298 reference is TT.)
REAL = [("rs1801133", "1", 11796321, "AA"), ("rs1801131", "1", 11794419, "TT"),
        ("rs4680", "22", 19963748, "GG"),
        ("rs10741657", "11", 14893332, "GG"), ("rs2282679", "4", 71742666, "CC")]

#: Analyzer-shaped results where the real analyzer needs a full genotype
#: panel. Both paths read these same keys.
SHAPED = dict(
    expanded_pgs_result={"panels": {"Hypertension / Systolic BP":
                                    {"result": {"tier": "High"}}}},
    mr_result={"findings": [{"status": "ok", "outcome": "CAD",
                             "exposure": "LDL cholesterol",
                             "outcome_relative_risk": 1.4, "n_used": 50}]},
    phewas_result={"headline": [{"category": "Lipids", "trait": "LDL",
                                 "tier": "extreme", "percentile": 99}]},
    addiction_result={"available": True,
                      "composite": {"alcohol_tier": "high"}},
)


@pytest.fixture(scope="module")
def real():
    from pgx.interactions import detect_interactions
    from wellness.core import analyze_wellness
    from wellness.neurochemistry import analyze_neurochemistry
    df = _df(REAL)
    mods = dict(interactions_result=detect_interactions(df),
                neurochemistry_result=analyze_neurochemistry(df),
                wellness_result=analyze_wellness(df))
    res = he.analyze_health_economics({}, df, **mods)
    return res, he.analyze_personal_economics(res, **mods), mods


@pytest.fixture(scope="module")
def shaped():
    res = he.analyze_health_economics({}, None, **SHAPED)
    return res, he.analyze_personal_economics(res, **SHAPED)


def test_no_collapsed_branch_books_an_item(real, shaped):
    for _, pe, *rest in (real, shaped):
        assert not [i for i in pe["items"] if i["category"] in COLLAPSED]


def test_real_analyzers_have_an_upstream_owner_for_every_trigger(real):
    """Parity: where the old branch would have fired, the upstream producer
    emits a row for the same finding, so nothing becomes invisible."""
    res, pe, _ = real
    cats = {f["category"] for f in res["findings_with_economics"]}
    assert "Compound Interaction" in cats
    assert "Neurochemistry" in cats
    assert "Wellness Prediction" in cats
    # Owned upstream, so the personal ledger adds no orphan entry for them.
    assert not [n for n in pe["not_monetized"]
                if "bare constant" in n["reason"]]


def test_the_refusals_upstream_now_hold_on_the_personal_sheet(real):
    res, pe, _ = real
    refused = [f for f in res["findings_with_economics"]
               if f["category"] in ("Neurochemistry", "Wellness Prediction")]
    assert refused and all(economic_refusal(f) for f in refused)
    assert pe["total_net"] == 0


def test_a_trigger_no_upstream_row_owns_is_reported_not_dropped(shaped):
    """The hand-shaped addiction result has no `findings`, so no upstream
    row exists for it; it must appear in the ledger with the reason."""
    _, pe = shaped
    orphans = {n["category"] for n in pe["not_monetized"]
               if "no economic model covers this finding" in n["reason"]}
    assert "Addiction Genetics" in orphans
    for n in pe["not_monetized"]:
        if n["category"] in orphans:
            assert n["indicative_cost"] is None


def test_every_shaped_trigger_is_owned_or_listed(shaped):
    res, pe = shaped
    owned = {f["category"] for f in res["findings_with_economics"]}
    listed = {n["category"] for n in pe["not_monetized"]}
    for cat in ("Expanded Polygenic Score", "Mendelian Randomization",
                "PheWAS Biomarker", "Addiction Genetics"):
        assert cat in owned or cat in listed, cat


# ── biological age ───────────────────────────────────────────────────────

def _bio(accel, state):
    bio = {"accel": accel, "chronological": 50, "inputs": {},
           "mortality_10yr_pct": 5.0 if accel > 0 else 2.0}
    if state is not None:
        bio["provenance_status"] = state
    return he.analyze_personal_economics(bloodwork_result={"clinical": {
        "advanced": {"indices": [], "biological_age": bio}, "flags": []}})


def _bio_items(pe):
    return [i for i in pe["items"] if i["category"] == "Biological aging"]


def test_a_measured_older_clock_is_booked():
    assert _bio_items(_bio(4.0, "PHENOAGE_MEASURED"))


def test_a_younger_clock_is_information_not_value():
    pe = _bio(-4.0, "PHENOAGE_MEASURED")
    assert not _bio_items(pe) and pe["total_net"] == 0
    (n,) = [n for n in pe["not_monetized"] if n["category"] == "Biological aging"]
    assert "information only" in n["reason"].lower()


@pytest.mark.parametrize("state", ["PHENOAGE_CONDITIONAL_TEST", None])
def test_an_unmeasured_clock_is_not_booked(state):
    pe = _bio(4.0, state)
    assert not _bio_items(pe) and pe["total_net"] == 0
    (n,) = [n for n in pe["not_monetized"] if n["category"] == "Biological aging"]
    assert "only a measured result is valued" in n["reason"]
