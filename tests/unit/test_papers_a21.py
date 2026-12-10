# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A21 (2026-11-24): the paper drafts in `docs/research/papers/` are checked against the ledger, and for what a draft must say.

The drafts are prose, and prose drifts. What can be machine-checked is checked here: that each draft says it is an unsubmitted
draft and that submitting is the project's decision, that it uses American spelling, that the validation note's table states each
ledger entry's kind and result as the ledger holds them, and that the figures the drafts quote from the ledger are the ledger's. The
sentences around the figures are not checked; they must be read against the repository before any use. Figures the drafts quote from
the A18 per-gene penetrance table are not pinned here (that table is on another branch of the build-out): after the branches merge,
add them to `PINNED`.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from econ.audit import outcome_targets as ot

ROOT = Path(__file__).resolve().parents[2]
PAPERS = ROOT / "docs" / "research" / "papers"
DRAFTS = ("methods-paper-draft.md", "validation-note-draft.md", "ispor-abstract-draft.md")
# British forms, written in two pieces so that the repository's own spelling scan does not flag this file for naming them
_STEMS = (("col", "our"), ("behav", "iour"), ("pro", "gramme"), ("cen", "tre"), ("anal", "yse"), ("mod", "elled"), ("mod", "elling"),
          ("lab", "elled"), ("whil", "st"), ("fav", "our"), ("judge", "ment"), ("lic", "ence"), ("hae", "mo"), ("anae", "mi"),
          ("paed", "iatric"), ("random", "is"), ("util", "is"), ("standard", "is"), ("character", "is"), ("summar", "is"), ("optim", "is"))
BRITISH = re.compile(r"\b(" + "|".join(a + b for a, b in _STEMS) + r")\w*", re.I)


def _text(name: str) -> str:
    return (PAPERS / name).read_text(encoding="utf-8")


def _ledger() -> dict:
    return {e["id"]: e for e in ot.load()}


@pytest.mark.parametrize("name", DRAFTS)
def test_each_draft_says_it_is_an_unsubmitted_draft_and_that_submitting_is_the_owners_decision(name):
    head = _text(name)[:900]
    assert "DRAFT. Not submitted." in head, name
    assert "owner decides" in head.lower(), name


@pytest.mark.parametrize("name", DRAFTS)
def test_the_drafts_use_american_spelling(name):
    assert not BRITISH.findall(_text(name)), (name, BRITISH.findall(_text(name))[:5])


def test_the_validation_notes_table_states_each_entrys_kind_and_result_as_the_ledger_holds_them():
    ledger = _ledger()
    rows = [ln for ln in _text("validation-note-draft.md").splitlines() if ln.startswith("| `")]
    assert rows, "the table did not parse"
    seen = []
    for ln in rows:
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        ids = re.findall(r"`([a-z0-9_]+)`", cells[0])
        kind, result = cells[1], cells[2]
        assert ids and kind in ot.KINDS and result in ot.RESULTS, ln[:90]
        for i in ids:
            assert i in ledger, f"the note names a ledger entry that does not exist: {i}"
            assert (ledger[i]["kind"], ledger[i]["result"]) == (kind, result), (i, ledger[i]["kind"], ledger[i]["result"])
            seen.append(i)
    assert len(seen) == len(set(seen)), "an entry is named twice"


def test_the_note_counts_no_validation_and_the_ledger_agrees():
    assert "Validated against observed outcomes: none." in _text("validation-note-draft.md")
    assert ot.record_counts()["externally_validated_against_observed_outcomes"] == 0
    # a calibration is never in the checked-against-observed-outcomes count
    assert all(e.get("count_as") != "checked_against_observed_outcomes" for e in ot.load() if e["kind"] == ot.CALIBRATION_TARGET)


def _pct(x: float, signed: bool = False) -> str:
    return f"{x:+.1%}" if signed else f"{x:.1%}"


def _pinned() -> list[tuple[str, str, tuple[str, ...]]]:
    """(what, the text the ledger gives, the drafts that must contain it)"""
    L = _ledger()
    tp, mel, ukb = L["tp53_on_preempt_inputs"]["observed"], L["hfe_untreated_morbidity_melbourne"], L["hfe_untreated_mortality_ukbiobank"]
    cal = L["hfe_calibrated_untreated_mortality_ukbiobank"]
    cad = L["cad_prs_percentile_at_or_above_80"]["observed"]
    once = L["cad_prs_percentile_at_or_above_80_locus_once"]["observed"]
    flagged = L["cad14_implied_top_fifth_odds_locus_once"]["observed"]["EUR"]["odds_flagged_by_locus_once_score"]
    intro_ok, intro_table = (L["darth_sick_sicker_intro_prose_and_code_inputs"]["observed"],
                             L["darth_sick_sicker_intro_table2_as_printed"]["observed"])
    lo, hi = ukb["target"]["interval"]
    mlo, mhi = mel["target"]["interval"]
    M, V, A = DRAFTS
    return [
        ("tp53 deaths averted against the printed 14", f"{tp['deaths_averted']:.1f} against 14", (V, A)),
        ("tp53 life-years against the printed 361", f"{tp['life_years']:.0f} against 361", (V, A)),
        ("hfe mortality ratio before calibration", f"{ukb['observed']['value']:.3f}", (M, A)),
        ("hfe mortality ratio after calibration", f"{cal['observed']['value']:.3f}", (M, A)),
        ("the observed mortality interval", f"{lo:.2f} to {hi:.2f}", (M, A)),
        ("the observed morbidity share", _pct(mel["target"]["value"]), (M, A)),
        ("the observed morbidity interval", f"{mlo * 100:.1f} to {mhi * 100:.1f}", (M,)),
        ("the tutorial's matched count with the code's inputs", f"all {intro_ok['checked']}", (M, A)) if intro_ok["matched"] == intro_ok["checked"]
        else ("the tutorial's matched count with the code's inputs", f"{intro_ok['matched']} of {intro_ok['checked']}", (M, A)),
        ("the tutorial's matched count with the table's value", f"{intro_table['matched']} of {intro_table['checked']}", (M, V, A)),
        ("european samples in the top fifth", _pct(cad["EUR"]["share"]), (M, A)),
        ("african-ancestry samples in the top fifth", _pct(cad["AFR"]["share"]), (M, A)),
        ("european samples in the top fifth, each locus counted once (A25)", _pct(once["EUR"]["share"]), (M, V)),
        ("african-ancestry samples in the top fifth, each locus counted once (A25)", _pct(once["AFR"]["share"]), (M, V)),
        ("odds of the flagged fifth in european-ancestry samples, each locus counted once (A25)", f"{flagged:.2f}", (M, V)),
    ]


def test_every_figure_the_drafts_quote_from_the_ledger_is_the_ledgers():
    for what, text, names in _pinned():
        for name in names:
            assert text in _text(name), f"{name} should state {what} as {text!r}"


def test_the_pins_are_not_vacuous_a_changed_ledger_value_would_fail_them(monkeypatch):
    """If the ledger's stored figure changed, the text the pins expect would change and the draft would no longer contain it."""
    real = ot.load()
    changed = [dict(e) for e in real]
    for e in changed:
        if e["id"] == "tp53_on_preempt_inputs":
            e["observed"] = {**e["observed"], "deaths_averted": 14.0}
    monkeypatch.setattr(ot, "load", lambda path=ot.LEDGER: changed)
    with pytest.raises(AssertionError):
        test_every_figure_the_drafts_quote_from_the_ledger_is_the_ledgers()
