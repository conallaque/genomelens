# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit text sweep of 200 cohort PDFs (2026-10-22): "91th percentile" (143), "none confidence" (50), "$-0.00" (23), "0 of 1 loci were
read" (1,180). Each is fixed at its source; these pin the wording."""
from core.text_format import ordinal, ordinal_suffix


def test_ordinals_follow_the_number_as_printed():
    assert [ordinal(n) for n in (1, 2, 3, 4, 11, 12, 13, 21, 22, 23, 33, 91, 101, 111, 112)] == [
        "1st", "2nd", "3rd", "4th", "11th", "12th", "13th", "21st", "22nd", "23rd", "33rd", "91st", "101st", "111th", "112th"]
    assert ordinal(2.6) == "3rd" and ordinal(80.5, "g") == "80.5th" and ordinal(95, "g") == "95th" and ordinal_suffix("n/a") == "th"


def test_the_longevity_sentence_carries_the_right_ordinal():
    from wellness import genetic_age as G
    import inspect
    assert "ordinal(longevity['percentile'])" in inspect.getsource(G)


def test_an_undetermined_confidence_is_said_in_words():
    from report.renderers import _confidence_words
    assert _confidence_words("none") == "not determined from this input" and _confidence_words("high") == "high confidence"
    assert _confidence_words(None) == "not determined from this input"


def test_a_band_that_rounds_to_zero_prints_zero_not_negative_zero():
    from report.renderers import _draw_band
    out = _draw_band(None, None, -0.0, -0.0, lambda v: f"${v:,.0f}", [], ())
    assert "$-0" not in out and "$0.00" in out


def test_one_locus_is_singular():
    from risk import allergy_genetics as A
    import inspect
    src = inspect.getsource(A)
    assert "'locus was' if len(loci) == 1 else 'loci were'" in src


def test_one_immunogenetics_finding_is_singular():
    """hu9AF7CC printed "1 findings: 0 protective" (final audit text sweep)."""
    from report import renderers as R
    import inspect
    assert "'finding' if ig['n_findings'] == 1 else 'findings'" in R.source_text()
