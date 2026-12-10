# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A variant-only callset records only ALT-carrying sites, so a curated
panel scored on it measures ascertainment (2026-09-26: the GRCh37 back-fill
made public PGP genomes read "elevated" T2D/BMI panels). Synthetic only."""
import pandas as pd

import risk.prs as P

PANEL = {"variants": [
    {"rsid": f"rs900000{i}", "effect_allele": "A", "log_or": 0.2, "af": 0.3} for i in range(6)]}


def _frame(variant_only):
    df = pd.DataFrame({"chrom": ["1"] * 6, "pos": list(range(100, 106)),
                       "genotype": ["AG"] * 6},
                      index=pd.Index([v["rsid"] for v in PANEL["variants"]], name="rsid"))
    df.attrs["variant_only_callset"] = variant_only
    return df


def test_alt_only_sites_on_a_variant_only_callset_are_refused():
    r = P._score_panel(_frame(True), PANEL)
    assert r["status"] == "insufficient_data" and r.get("ascertainment_biased")
    assert "ascertainment" in r["reason"]


def test_the_same_sites_on_a_callset_with_reference_evidence_are_scored():
    r = P._score_panel(_frame(False), PANEL)
    assert r["status"] == "computed"
