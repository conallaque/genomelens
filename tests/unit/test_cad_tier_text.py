# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The CAD panel's high-tier text states what the panel's own effects imply, not the literature's figure for genome-wide scores (ledger `cad_tier_text_top_5pct_implied_odds`, found by Lane A in A28).

THE DEFECT. `risk/prs.py` printed under the CAD score's high tier "Top 5% PRS confers ~3-fold relative CAD risk. Aggressive primary prevention is well-supported by clinical trials." Taking the panel's published effects
at face value (the favorable case: discovery effects are inflated), the top 5% of its score carries about 2.0 times the odds of the rest in European-ancestry samples (A28, 2,504 public genomes: 2.08); 3 is the
literature's figure for a genome-wide score, and the second sentence is a clinical claim a 12-variant panel cannot carry. SYNTHETIC: no genotype is read.
"""
from __future__ import annotations

from risk import prs

TEXT = prs.PRS_PANELS["Coronary Artery Disease"]["high_tier_implication"]


def test_the_text_states_the_panels_implied_odds_once_and_says_it_takes_the_published_effects_at_face_value():
    assert "about 2.0 times the odds of the rest" in TEXT and "European-ancestry samples" in TEXT
    assert "face value" in TEXT and "favorable estimate" in TEXT
    assert TEXT.count("times the odds") == 1 and "-fold" not in TEXT, "one number, in one form"


def test_the_clinical_claim_the_panel_cannot_carry_is_gone():
    assert "clinical trials" not in TEXT and "Aggressive" not in TEXT and "well-supported" not in TEXT


def test_the_genome_wide_figure_is_named_as_the_other_figure_not_as_this_panels():
    assert "genome-wide scores" in TEXT and "~3" not in TEXT
