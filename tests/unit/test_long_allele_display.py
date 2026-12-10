# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit visual gate: a 98-base insertion printed whole in a variant-table cell is one unbreakable word wider than the page, and
Chrome shrank every page of the HG003/HG004 reports to 5 pt to fit it. Long alleles are shortened for display with their length stated."""
from report.renderers import _allele


def test_a_long_insertion_is_shortened_and_states_its_length():
    alt = "T" + "GCTCCCAGTC" * 10
    out = _allele(alt)
    assert out.startswith(alt[:12]) and f"({len(alt)} bp)" in out and len(out) < 30


def test_a_short_allele_is_printed_whole():
    assert _allele("C") == "C" and _allele("TGCTCCCAGTCCCTT") == "TGCTCCCAGTCCCTT"


def test_a_percentile_carries_its_own_ordinal_suffix():
    """Final audit visual review: the longevity tile printed "3th"."""
    from report.renderers import _th
    assert [f"{n}{_th(n)}" for n in (1, 2, 3, 4, 11, 12, 13, 21, 22, 23, 97, 101, 111)] == [
        "1st", "2nd", "3rd", "4th", "11th", "12th", "13th", "21st", "22nd", "23rd", "97th", "101st", "111th"]
    assert _th(2.6) == "rd" and _th(None) == "th"
