# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 presentation, chunk 3 (2026-12-03), from D-A-521: a double-numbered list, a "Why:" cut in the middle of a word, raw module keys in the life-stage tags and a raw ROH reason key. None is AI text or a recommendation string.

  "1. 1."   the prioritized actions sit in an ordered list that already numbers them, and each item printed its own number too.
  "Why:"    the explanation was sliced at 220 characters wherever that fell; it now ends at the last whole word with an ellipsis.
  tags      "Tuned to your genome" items carried the module's key (holistic_synthesis, family_planning, ...) as their source; they print as names.
  ROH       "reason variant_only_callset" printed the detector's key; it prints the reason in words.
"""
from __future__ import annotations

import re

from report.pages.roh import _roh_params_html
from report.pages.wellness import build_holistic_synthesis_html, build_life_stage_playbook_html
from wellness.holistic_synthesis import _clip


def test_a_long_explanation_is_clipped_at_a_whole_word():
    text = "alpha " * 60
    out = _clip(text.strip(), 220)
    assert out.endswith("…") and len(out) <= 221 and not out[:-1].endswith("alph") and out[:-1].split()[-1] == "alpha"
    assert _clip("short", 220) == "short"
    assert _clip("x" * 300, 220).endswith("…")


def _hs():
    return {"available": True, "insights": [], "priority_actions": [{"priority": 1, "title": "Do the first thing", "why": "because", "action": "act", "id": "a"},
                                                                       {"priority": 2, "title": "Do the second", "why": "since", "action": "act2", "id": "b"}], "leverage_score": 50,
            "leverage_tier": "Moderate", "n_insights": 0}


def test_the_priority_list_is_numbered_once():
    html = build_holistic_synthesis_html(_hs())
    assert "<ol" in html and "Do the first thing" in html
    assert not re.search(r"<strong[^>]*>\s*1\.\s*Do the first thing", html)


def test_life_stage_sources_print_as_names_not_module_keys():
    lsp = {"available": True, "decades": [{"label": "30s", "theme": "t", "is_current": True, "base": ["b"], "genome_items": [
        {"text": "x", "source": "holistic_synthesis"}, {"text": "y", "source": "family_planning"}, {"text": "z", "source": "holistic_synthesis / bloodwork"}, {"text": "w", "source": "addiction_genetics"}]}],
           "leverage_tier": "Moderate", "leverage_score": 50}
    html = build_life_stage_playbook_html(lsp)
    for raw in ("holistic_synthesis", "family_planning", "addiction_genetics"):
        assert raw not in html
    assert "Holistic synthesis" in html and "Family planning" in html and "Addiction genetics" in html and "Holistic synthesis and bloodwork" in html


def test_a_roh_reason_prints_in_words():
    html = _roh_params_html({"reason": "variant_only_callset", "min_length_mb": 1.5})
    assert "variant_only_callset" not in html and "only where you differ from the reference" in html
    assert "unknown_new_reason" not in _roh_params_html({"reason": "unknown_new_reason"}) and "unknown new reason" in _roh_params_html({"reason": "unknown_new_reason"})
