# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every averted-outcome cost must be traceable to something checkable.

A 2026-08-20 audit found 65% of this repository's economic parameters were
invented. `AVERTED_OUTCOMES` is where the largest per-case cost streams live
-- six figures a year, over decades -- so an unsourced number here moves more
money than anywhere else in the engine.

Two entries carried the tier `published_list_price_unverified` until
2026-09-22. Resolving them moved the value in BOTH directions, which is the
point: sourcing is not a way to justify a number, it is a way to find out
what the number is.

  GBA       $250,000 -> $257,400  derived from PMID:19265747's $5.50/unit at
                                  a standard 30 U/kg q2w dose. Approximately
                                  right all along, but with no derivation.
  SERPINA1  $100,000 ->  $22,975  PMID:30775420, 9,117 patients. The old
                                  figure priced every case as an
                                  augmentation-therapy user; only 12.5%
                                  actually are. A four-fold overstatement,
                                  removed.
"""
import re
from pathlib import Path

import pytest

from econ.reproductive_value import AVERTED_OUTCOMES

ROOT = Path(__file__).resolve().parent.parent.parent

#: Tiers that assert the number can be checked by a reader.
_CHECKABLE = {"published_list_price", "published_cost_of_illness",
              "published_cua", "derived_from_published"}
#: Tiers that assert there is no cost to avert. These must carry a zero.
_NO_COST = {"no_therapy_exists"}


def test_no_averted_outcome_is_tiered_unverified():
    """THE RATCHET. `unverified` was an honest label, and honest labels are
    how defects survive: two of them sat here for months precisely because
    the flag made them look handled."""
    bad = [g for g, o in AVERTED_OUTCOMES.items()
           if "unverified" in o.cost_tier]
    assert not bad, f"unverified cost tiers reappeared: {bad}"


@pytest.mark.parametrize("gene", sorted(AVERTED_OUTCOMES))
def test_every_tier_is_recognised_and_matches_its_number(gene):
    o = AVERTED_OUTCOMES[gene]
    assert o.cost_tier in (_CHECKABLE | _NO_COST), (
        f"{gene}: unrecognized tier {o.cost_tier!r}")
    has_cost = bool(o.annual_therapy_usd or o.one_time_therapy_usd)
    if o.cost_tier in _NO_COST:
        assert not has_cost, (
            f"{gene} claims no therapy exists but carries a cost")
    else:
        assert has_cost, (
            f"{gene} claims tier {o.cost_tier} but carries no cost, so the "
            f"tier describes nothing")


@pytest.mark.parametrize("gene", sorted(AVERTED_OUTCOMES))
def test_a_costed_outcome_cites_something_checkable(gene):
    """A PMID, or a named price with the dose or schedule that produced it.
    Prose alone is not a source."""
    o = AVERTED_OUTCOMES[gene]
    if o.cost_tier in _NO_COST:
        return
    src = o.cost_src or ""
    has_pmid = bool(re.search(r"PMID:\s*\d+", src))
    names_price = bool(re.search(r"list price|WAC|fee schedule", src, re.I))
    assert has_pmid or names_price, (
        f"{gene}: costed at tier {o.cost_tier} with no PMID and no named "
        f"price basis")


def test_a_derived_figure_shows_its_arithmetic():
    """`derived_from_published` claims a number was COMPUTED from a source.
    That claim is only checkable if the computation is written down."""
    for gene, o in AVERTED_OUTCOMES.items():
        if o.cost_tier != "derived_from_published":
            continue
        src = o.cost_src or ""
        assert re.search(r"[x*=]\s*\$?[\d,]+", src), (
            f"{gene} is tiered derived_from_published but its source text "
            f"shows no arithmetic to check")


def test_the_serpina1_correction_is_not_silently_reverted():
    """This one is worth pinning by value. The augmentation-user cost is the
    intuitive number and the wrong one: it prices every averted case as a
    patient on therapy, when 12.5% are. Reverting would restore a four-fold
    overstatement that looks entirely reasonable."""
    o = AVERTED_OUTCOMES["SERPINA1"]
    assert o.annual_therapy_usd == pytest.approx(22_975.0), (
        "SERPINA1 moved off the PMID:30775420 cohort average")
    assert "12.5%" in o.cost_src, (
        "the reason for the cohort average -- the augmentation rate -- must "
        "stay in the record, or the next reader will 'fix' it back")
    assert "82,002" in o.cost_src and "127,537" in o.cost_src, (
        "the augmentation-user figures should remain recorded as the "
        "alternative construct")
