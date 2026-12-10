# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A variant-only callset must never reach a reader as a measured F_ROH of zero, on ANY consumer.

THE DEFECT (open_blockers: VARIANT_ONLY_CALLSET_YIELDS_A_CONFIDENT_FALSE_NEGATIVE_F_ROH). A variant-only callset omits the
homozygous-reference positions a run of homozygosity is made of, so the sliding-window scan found nothing and reported
`none_detected`, which fed reproductive counseling as "no evidence of recent parental relatedness". Each guard has its own
test; this pins the CHAIN from the register's own measurement (a planted 10 Mb run on chr22, 2,000 backbone positions,
hom-ref rows removed) to every surface that reads the result, so a sixth consumer cannot quietly disagree.

Synthetic. Nothing personal.
"""
from __future__ import annotations

import random

import pandas as pd
import pytest

from core import assay
from risk import roh


def _genotyped_chr22(planted_mb=10):
    """2,000 backbone positions. Hardy-Weinberg at AF 0.3 outside one planted homozygous run."""
    rng = random.Random(11)
    rows = []
    for i in range(2000):
        pos = 10_000_000 + i * 15_000
        if 20_000_000 <= pos <= 20_000_000 + planted_mb * 1_000_000:
            gt = "AA"
        else:
            r = rng.random()
            gt = "AG" if r < 0.42 else ("GG" if r < 0.51 else "AA")
        rows.append({"chrom": "22", "pos": pos, "genotype": gt})
    return pd.DataFrame(rows)


def _variant_only(df):
    """What a variant-only VCF holds: every row that differs from the reference (reference base A)."""
    return df[df["genotype"] != "AA"].reset_index(drop=True)


CARRIER = {"carriers": [{"gene": "CFTR", "variant": "F508del", "disease": "Cystic fibrosis",
                         "inheritance": "Autosomal recessive", "carrier_frequency": "European ~1:25", "dosage": 1}],
           "affected": []}


def test_the_control_a_genotyped_frame_with_the_planted_run_is_assessed_and_finds_it():
    """Without this the refusals below could be passing because nothing is ever detectable."""
    r = roh.detect_roh(_genotyped_chr22())
    assert roh.was_assessed(r) and r["n_runs"] >= 1 and r["f_roh"] > 0


@pytest.mark.parametrize("stamped", [True, False], ids=["wgs-stamped (production)", "unstamped"])
def test_the_variant_only_version_of_the_same_genome_is_refused_not_zeroed(stamped):
    df = _variant_only(_genotyped_chr22())
    if stamped:
        assay.stamp(df, assay.WGS)
    r = roh.detect_roh(df)
    assert not roh.was_assessed(r)
    assert r["context_tier"] == "unavailable" and r["context_tier"] != "none_detected"
    assert r["parameters"]["reason"] == ("sequence_input_unsupported" if stamped else "variant_only_callset")


@pytest.mark.parametrize("stamped", [True, False])
def test_no_consumer_prints_a_measured_zero_from_the_refusal(stamped):
    df = _variant_only(_genotyped_chr22())
    if stamped:
        assay.stamp(df, assay.WGS)
    r = roh.detect_roh(df)

    # the reproductive module
    from risk.reproductive import analyze_reproductive
    rep = analyze_reproductive(CARRIER, r)
    assert rep["roh_assessed"] is False
    assert "not assessed" in rep["roh_context"]

    # the carrier-panel prior
    from econ.value_of_information import assess_carrier_panel_prior
    prior = assess_carrier_panel_prior(r)
    assert prior["available"] is False and "tier" not in prior and "f_roh" not in prior

    # the report: tiles and rows
    renderers = pytest.importorskip("report.renderers")
    html = renderers.build_roh_html(r)
    assert "Not assessed" in html and "not assessed" in html
    assert "0.0000" not in html, "an unmeasured F_ROH was printed as a number"
    assert "No ROH detected at default thresholds" not in html
