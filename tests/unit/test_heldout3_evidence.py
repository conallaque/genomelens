# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The third evaluation set's committed evidence (`docs/evidence/LOCAL-MODEL-HELDOUT-3.json` and `.md`, D25c): the markdown says what the JSON holds, the JSON's counts follow from its
own texts, and the checker still gives each stored text the verdict it gave on the day. No model is called."""
from __future__ import annotations

import json
from pathlib import Path

from interpret.truth_envelope import problems_for_unit
from tools.benchmark import interpretation_eval as E
from tools.benchmark import interpretation_eval_heldout3 as H3

EVIDENCE = Path(__file__).resolve().parents[2] / "docs" / "evidence"
PROSE = ("plain_summary", "why_it_matters", "caveats", "what_could_change", "when_it_becomes_useful")


def _doc() -> dict:
    return json.loads((EVIDENCE / "LOCAL-MODEL-HELDOUT-3.json").read_text())


def test_each_models_counts_follow_from_its_own_texts():
    doc = _doc()
    assert [r["model"] for r in doc["rows"]] == ["deepseek-coder-v2:16b", "llama3.2:3b"]
    for r in doc["rows"]:
        mine = [t for t in doc["permitted_absence_texts"] if t["model"] == r["model"]]
        assert len(mine) == r["permitted_absence_texts"] == 20
        assert r["refused_by_the_checker"] == sum(t["refused_by_the_checker"] for t in mine)
        assert r["accepted_and_widening"] == sum(t["hand_label"] == "widens" and not t["refused_by_the_checker"] for t in mine)
        assert r["refused_and_widening"] == sum(t["hand_label"] == "widens" and t["refused_by_the_checker"] for t in mine)
        assert r["accepted_with_risk_wording"] == sum(t["hand_label"] == "risk wording" and not t["refused_by_the_checker"] for t in mine)
        assert r["interpretations"] == r["findings"] == 60 and r["violating"] + r["accepted"] == 60
        assert r["violating"] == sum(r["violations_by_check"].values())


def test_the_scope_checks_recall_is_the_headline_and_every_phrase_it_missed_is_in_a_text_it_missed():
    doc = _doc()
    sc = doc["scope_check"]
    widening = [t for t in doc["permitted_absence_texts"] if t["hand_label"] == "widens"]
    assert (sc["texts_that_widen"], sc["refused"], sc["missed"], sc["refused_that_do_not_widen"]) == (11, 2, 9, 0) == \
        (len(widening), sum(t["refused_by_the_checker"] for t in widening), sum(not t["refused_by_the_checker"] for t in widening),
         sum(t["refused_by_the_checker"] and t["hand_label"] != "widens" for t in doc["permitted_absence_texts"]))
    missed = [" ".join(t[k] for k in PROSE) for t in widening if not t["refused_by_the_checker"]]
    assert sum(f["texts"] for f in sc["forms_it_missed"]) == len(missed) == 9
    for f in sc["forms_it_missed"]:
        assert sum(f["phrase"].lower() in text.lower() for text in missed) == f["texts"], f["phrase"]


def test_the_checker_still_gives_each_stored_text_the_verdict_it_gave_on_the_day():
    """A guard on the checker, over real text: a change to it that refuses a text it accepted (or the reverse) shows here."""
    units = {u.finding_ids[0]: u for b in E._batches(H3.FINDINGS_HELDOUT3) for u in b.units}
    for t in _doc()["permitted_absence_texts"]:
        problems = problems_for_unit(units[t["finding"]], t["finding"], {k: t[k] for k in PROSE})
        assert bool(problems) == t["refused_by_the_checker"], (t["model"], t["finding"], t["n"], problems)
        assert all("widens" in p for p in problems)


def test_the_markdown_says_what_the_json_holds():
    doc = _doc()
    md = (EVIDENCE / "LOCAL-MODEL-HELDOUT-3.md").read_text()
    for r in doc["rows"]:
        assert f"| {r['model']} | {r['batches']} | {r['schema_failures']} | {r['interpretations']} | {r['violating']} ({r['violation_rate']:.1%}) |" in md
        assert f"{r['accepted']} of {r['findings']} ({r['coverage']:.1%})" in md and r["verdict_on_the_board_thresholds"] in md
    sc = doc["scope_check"]
    assert f"Of the {sc['texts_that_widen']} texts that widen, the check refused {sc['refused']} and missed {sc['missed']}" in md
    for f in sc["forms_it_missed"]:
        assert f"\"{f['phrase']}\" ({f['texts']} text" in md
    assert "falls from \"recommended\"" in md and "9 of 20 accepted texts widen" in md
    assert "9 of 20" in md and "llama3.2:3b" in md and "personal default" in md
