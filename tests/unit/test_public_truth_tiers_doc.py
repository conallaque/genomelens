# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The concordance page is written from its results file, and the results file agrees with itself, offline."""
from __future__ import annotations

import json

from tools.benchmark import public_truth_tiers_doc as D

R = json.loads(D.RESULTS.read_text())


def test_the_page_is_exactly_what_the_generator_writes_from_the_results_file():
    assert D.DEFAULT_OUT.read_text(encoding="utf-8") == D.build(R), "run: python3 -m tools.benchmark.public_truth_tiers_doc"


def test_each_set_counts_add_up():
    for name, s in R["sets"].items():
        assert s["pairs_scored"] - s["not_comparable"] - s["structural_excluded"] == s["compared"], name
        for arm in (s["gvcf"]["pharmcat"], s["gvcf"]["genomelens"], s["gvcf_plus_reads"]["genomelens"], *s["variants_only"].values()):
            assert 0 <= arm["exact"] <= s["compared"], name


def test_the_input_forms_agree_with_each_other_as_the_page_says():
    for name, s in R["sets"].items():
        g = s["gvcf"]
        assert s["gvcf_plus_reads"]["genomelens"]["exact"] == g["genomelens"]["exact"] + s["reads_changed_exact_pairs"], name
        assert s["variants_only"]["genomelens"]["exact"] == g["genomelens"]["exact"] - s["genomelens_exact_pairs_lost_on_variants_only"], name
        assert s["variants_only"]["pharmcat_assuming_absent_is_reference"] == g["pharmcat"], name


def test_the_samples_add_up():
    assert R["development_samples"] + R["heldout_samples"] == R["samples_processed"]


def test_the_page_states_the_limits_and_makes_no_superiority_claim():
    text = D.DEFAULT_OUT.read_text(encoding="utf-8")
    for must in ("not clinical validation", "do not show that either tool is better", "less exposed, not unseen", "This release's code has changed since that build"):
        assert must in text, must
