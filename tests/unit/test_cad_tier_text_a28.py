# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A28 (2026-11-25; my ranking, item 3): the CAD tier text's "about 3-fold" against what the panel's own published effects imply for its top 5%.

`risk/prs.py` prints, under the CAD score's high tier, "Top 5% PRS confers ~3-fold relative CAD risk. Aggressive primary prevention is well-supported by clinical trials." The 3 is the
literature's figure for a genome-wide score. The 12-variant panel's own effects, taken as true (the favorable case), imply that the top 5% of its score carries about 2.0 times the odds of the
rest in European-ancestry samples (1.8 African, 2.2 East Asian, 1.8 South Asian, 2.7 admixed American): ledger entry `cad_tier_text_top_5pct_implied_odds`, a post-hoc miss against the text's 3, no outcome observed.
The text is the report project to change; this file pins the number, the link to the text, and the helper's behavior. Public data and the ledger only.

The link holds in BOTH states of the text, so the order in which a wording change and this branch are integrated does not matter (2026-11-25, after Lane B proposed to correct the wording):
while the text still says "~3-fold" the entry is a live miss against it; once the text states the odds the panel implies ("about 2.0 times the odds of the rest in European-ancestry
samples") the printed figure must equal the ledger's recomputed European odds, so the text fails here the day the panel changes and the figure does not. The entry itself is a record of the
text as it stood (its target quotes "~3-fold" and its `label_odds` is 3.0), and that does not change with the wording.
"""
from __future__ import annotations

import re

import pytest

from econ.audit import outcome_targets as ot
from risk.prs import PRS_PANELS

ENTRY = next(e for e in ot.load() if e["id"] == "cad_tier_text_top_5pct_implied_odds")
TEXT = PRS_PANELS["Coronary Artery Disease"]["high_tier_implication"]


AS_FOUND_TEXT = "Top 5% PRS confers ~3-fold relative CAD risk. Aggressive primary prevention is well-supported by clinical trials."
CORRECTED_TEXT = "Top 5% PRS confers about 2.0 times the odds of the rest in European-ancestry samples; the 3-fold figure is for genome-wide scores."
WRONG_TEXT = "Top 5% PRS confers about 3.0 times the odds of the rest in European-ancestry samples; the 3-fold figure is for genome-wide scores."
OLD_WORDING = re.compile(r"Top (\d+)% PRS confers ~(\d+(?:\.\d+)?)-fold")
ODDS_WORDING = re.compile(r"(\d+(?:\.\d+)?)(?:-fold| times the odds)")


def text_state(text: str) -> tuple[str, float, float]:
    """What a tier text claims for the panel's top share: ("as found", 3.0, 0.05) while it says "~3-fold relative CAD risk", ("corrected", 2.0, 0.05) once it states the odds."""
    share = re.search(r"top (\d+)%", text, re.IGNORECASE)
    assert share, text
    old = OLD_WORDING.search(text)
    if old:
        return "as found", float(old.group(2)), int(share.group(1)) / 100
    odds = ODDS_WORDING.search(text)
    assert odds, f"no odds figure ('N times the odds' or 'N-fold') in the tier text: {text}"
    return "corrected", float(odds.group(1)), int(share.group(1)) / 100


def text_agrees_with_the_panel(text: str) -> bool:
    """True while the text is the as-found wording (the entry's target is its figure: a live miss) or states the odds the panel implies for European-ancestry samples (one decimal)."""
    state, figure, fraction = text_state(text)
    if fraction != ENTRY["quantity"]["args"]["fraction"]:
        return False
    if state == "as found":
        return figure == ENTRY["target"]["value"]
    return figure == pytest.approx(ENTRY["observed"]["EUR"]["odds_top_fraction"], abs=0.05) and "european" in text.lower()


def test_the_entry_targets_the_number_the_tier_text_prints():
    """The tier text is in one of two states and the figure it prints is tied to the ledger in either: the as-found 3 (the entry's target) or the odds the panel implies (the recomputed
    European figure). If the panel changes and the printed figure does not, or the wording changes to something this cannot read, this fails and the text has to be re-read."""
    assert text_agrees_with_the_panel(TEXT), (text_state(TEXT), ENTRY["target"]["value"], ENTRY["observed"]["EUR"]["odds_top_fraction"])


def test_the_entry_is_a_record_of_the_text_as_it_stood_whatever_the_wording_now_is():
    """Its target quotes the as-found sentence and its `label_odds` is that sentence's 3, so correcting the wording does not rewrite what was found."""
    args = ENTRY["quantity"]["args"]
    assert "Top 5% PRS confers ~3-fold relative CAD risk" in ENTRY["target"]["population"] and ENTRY["target"]["value"] == args["label_odds"] == 3.0


def test_the_link_reads_both_states_and_rejects_a_figure_the_panel_does_not_imply():
    """Not vacuous: the as-found wording and the corrected wording are accepted, a corrected wording that still says 3 is refused, and so is one that drops the group or the share."""
    assert text_state(AS_FOUND_TEXT) == ("as found", 3.0, 0.05) and text_state(CORRECTED_TEXT) == ("corrected", 2.0, 0.05)
    assert text_agrees_with_the_panel(AS_FOUND_TEXT) and text_agrees_with_the_panel(CORRECTED_TEXT)
    assert not text_agrees_with_the_panel(WRONG_TEXT)
    assert not text_agrees_with_the_panel(CORRECTED_TEXT.replace(" in European-ancestry samples", ""))
    assert not text_agrees_with_the_panel(CORRECTED_TEXT.replace("Top 5%", "Top 1%"))
    with pytest.raises(AssertionError):
        text_state("Top 5% PRS confers a clearly raised risk.")


def test_the_panels_own_effects_imply_less_than_the_text_says_and_it_is_recorded_as_found():
    assert ENTRY["result"] == ot.MISS and ENTRY["independent"] is True and "count_as" not in ENTRY       # not a printed count
    obs = {g: o["odds_top_fraction"] for g, o in ENTRY["observed"].items()}
    assert obs["EUR"] == pytest.approx(1.997, abs=0.002) and obs["EUR"] < 0.9 * ENTRY["target"]["value"]
    assert min(obs.values()) > 1.5 and max(obs.values()) < ENTRY["target"]["value"]
    assert "Post-hoc" in ENTRY["note"] and "No outcome is observed" in ENTRY["note"]


def test_the_entry_carries_the_panel_it_checked_so_a_later_change_does_not_change_it():
    args = ENTRY["quantity"]["args"]
    assert len(args["variants"]) == 12 and {v["rsid"] for v in args["variants"]} == {v["rsid"] for v in PRS_PANELS["Coronary Artery Disease"]["variants"]}
    assert all(set(v) == {"rsid", "effect_allele", "log_or"} for v in args["variants"])


def test_a_smaller_top_share_carries_more_odds_and_the_fifth_is_what_it_was():
    """The helper's new `fraction`: monotone in the share, and its default is the top fifth A24 recorded (1.746 in Europeans since E-109 corrected a sign; 1.775 as first found)."""
    args = ENTRY["quantity"]["args"]
    ids, sp, dosage = ot._cad14_dosages(args["fixture"], args["samples"], args["panel"], args["variants"])
    idx = [i for i, s in enumerate(ids) if sp[s] == "EUR"]
    z = [sum(v["log_or"] * dosage[j][i] for j, v in enumerate(args["variants"])) for i in idx]
    odds = {f: ot._odds_of_top_fifth(z, z, 0.125, f) for f in (0.2, 0.1, 0.05, 0.01)}
    assert odds[0.2] < odds[0.1] < odds[0.05] < odds[0.01]
    assert ot._odds_of_top_fifth(z, z, 0.125) == odds[0.2] and odds[0.2] == pytest.approx(1.746, abs=0.002)
    assert odds[0.05] == pytest.approx(ENTRY["observed"]["EUR"]["odds_top_fraction"], abs=0.001)


def test_the_check_is_not_vacuous_a_label_it_reached_would_pass():
    """With the text's figure set to what the panel implies the same recomputation passes."""
    args = dict(ENTRY["quantity"]["args"], label_odds=2.0)
    assert ot.cad14_implied_top_fraction_odds(ENTRY, **args)["result"] == ot.PASS
    assert ot.cad14_implied_top_fraction_odds(ENTRY, **dict(args, label_odds=3.0))["result"] == ot.MISS


def test_the_tolerance_and_the_european_group_decide_the_result():
    args = dict(ENTRY["quantity"]["args"])
    assert ot.cad14_implied_top_fraction_odds(ENTRY, **dict(args, label_odds=2.2, tolerance=0.1))["result"] == ot.PASS      # 1.997 reaches 2.2 less a tenth (1.98)
    assert ot.cad14_implied_top_fraction_odds(ENTRY, **dict(args, label_odds=2.2, tolerance=0.0))["result"] == ot.MISS      # and not 2.2 itself
    assert ot.cad14_implied_top_fraction_odds(ENTRY, **dict(args, label_odds=2.5, tolerance=0.1))["result"] == ot.MISS      # the admixed American group (2.67) would reach 2.25: the European one decides
