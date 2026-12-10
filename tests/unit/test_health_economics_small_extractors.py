# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Small extractors in `health_economics` that no test reached before the economics coverage map found them.

Each is reached only with an input the suite's fixtures never supplied: a gut-health result, a VO2max tier, a long
dosing note, or a carrier condition missing from the declared anchor table. These tests supply it and check the
extractor's documented rule.
"""
from econ.totals import health_economics as he

CELIAC = next(iter(he.GUT_ECONOMICS))


def _gut(result: str, trait: str = CELIAC) -> dict:
    return {"predictions": [{"trait": trait, "result": result, "confidence": "high"}]}


def test_only_a_carried_celiac_haplotype_is_priced():
    rows = he._gut_findings(_gut("Carries a celiac-permissive HLA haplotype tag"))
    assert len(rows) == 1
    row = rows[0]
    assert (row["kind"], row["gene"], row["condition"]) == ("haplotype", "HLA-DQA1/HLA-DQB1", "Celiac")
    assert row["variant"] == CELIAC, "the haplotype, not the display text, is the finding's identity"
    # A negative call nearly rules celiac disease out, but ruling out what would never be treated has no value.
    assert he._gut_findings(_gut("Does not carry a celiac-permissive HLA haplotype tag")) == []
    assert he._gut_findings(_gut("Carries a celiac-permissive HLA haplotype tag", trait="Not a priced trait")) == []
    assert he._gut_findings(None) == []


def test_a_low_vo2max_tier_is_priced_and_a_high_one_is_not():
    rows = he._exercise_longevity_findings({"vo2max_tier": "Low"})
    assert [r["finding"] for r in rows] == [he.VO2MAX_ECONOMICS["finding"]]
    assert "VO2max tier: low" in rows[0]["evidence"]
    assert he._exercise_longevity_findings({"vo2max_tier": "high"}) == []


def test_a_long_note_is_clipped_at_a_sentence_and_otherwise_at_a_word():
    assert he._clip_sentence("  short   note ", 40) == "short note"
    assert he._clip_sentence("Alpha beta gamma delta. Epsilon zeta eta theta.", 30) == "Alpha beta gamma delta."
    assert he._clip_sentence("one two three four five six", 14) == "one two three…"
    assert he._clip_sentence("one two, three four", 9) == "one two…", "a trailing comma is dropped before the ellipsis"


def test_a_carrier_anchor_comes_from_the_declared_table_only():
    from risk.carrier import CARRIER_COI_KEY
    disease, key = next((d, k) for d, k in CARRIER_COI_KEY.items() if k)
    assert he._carrier_coi_key(disease) == key
    # Not declared: no anchor, even when the label names a priced condition. Inferring one from the display text is
    # how a record its own extractor had refused to price came back valued.
    assert he._carrier_coi_key("Cystic fibrosis carrier status (label text only)") is None
