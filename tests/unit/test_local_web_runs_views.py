# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local page's views of its runs (`tools/run/web_page.py`): pick two finished runs and compare them, open what changed since the earlier run, run one again with its files and options (2026-11-28).

The page is one string of markup, style and script, so what is pinned here is what a person needs to find and what the script needs to find: the controls are on the page, every element the script looks up
by id is in the markup, the run-again dialog offers exactly the report modes the pipeline has, the script asks the endpoints the server answers, and the page never writes server text into the page as
markup (the comparison quotes finding names and values from a run's records, so it sets text only). The endpoints themselves are pinned by `test_compare_runs.py` and `test_run_again.py`.
"""
from __future__ import annotations

import re

import pytest

from core.report_modes import MODES
from tools.run import web_page

HTML = web_page.render_page(nonce="n", token="k")
MARKUP = HTML[: HTML.index("<script nonce")]
SCRIPT = HTML[HTML.index("<script nonce"):]


def ids(markup: str) -> set[str]:
    return set(re.findall(r'\bid="([^"]+)"', markup))


def test_every_element_the_script_looks_up_by_id_is_in_the_markup():
    used = set(re.findall(r'\$\("([A-Za-z0-9_-]+)"\)', SCRIPT))
    assert used and not sorted(used - ids(MARKUP)), "the script looks up an id the page does not have"


@pytest.mark.parametrize("control", ["cmp-go", "cmp-hint", "cmp-card", "cmp-body", "cmp-close", "cmp-since", "again-dialog", "again-mode", "again-compare", "again-go", "again-cancel", "again-msg"])
def test_the_views_controls_are_on_the_page(control):
    assert control in ids(MARKUP)


def test_the_runs_table_has_a_column_to_pick_runs_and_the_cell_count_matches_its_rows():
    head = re.search(r'<table><thead><tr>(.*?)</tr></thead><tbody id="runs">', MARKUP, re.S).group(1)
    assert head.count("<th") == 5 and 'class="sel"' in head
    assert 'colspan: "5"' in SCRIPT and 'colspan: "4"' not in SCRIPT                        # the empty row spans every column


def test_the_run_again_dialog_offers_exactly_the_report_modes_the_pipeline_has():
    dialog = re.search(r'<dialog class="start" id="again-dialog".*?</dialog>', MARKUP, re.S).group(0)
    values = re.findall(r'<option value="([^"]*)"', dialog)
    assert values == ["", *MODES]                                                               # "" is "as before"; a new mode must be added here


def test_the_script_asks_the_endpoints_the_server_answers():
    assert '"/api/compare/"' in SCRIPT and '"/api/runs/" + S.againOf + "/again"' in SCRIPT
    assert "report_mode" in SCRIPT[SCRIPT.index("async function runAgain"):] and "again-compare" in SCRIPT[SCRIPT.index("async function runAgain"):]


def test_two_runs_are_compared_earlier_first_by_their_ids():
    assert "[...S.picked].sort()" in SCRIPT
    assert "if (S.picked.length > 2) S.picked = S.picked.slice(-2);" in SCRIPT                  # the two chosen last


def test_the_page_never_writes_text_from_a_record_into_itself_as_markup():
    for risky in ("innerHTML", "insertAdjacentHTML", "outerHTML", "document.write", "eval(", "new Function"):
        assert risky not in SCRIPT, risky


def test_only_a_finished_run_with_results_can_be_picked_and_only_a_finished_one_run_again():
    assert 'r.state === "succeeded" && r.has_results' in SCRIPT
    assert "DONE.includes(r.state)" in SCRIPT and 'text: "Run again"' in SCRIPT


def test_a_draft_made_by_run_again_puts_the_earlier_runs_options_in_the_form_and_an_ordinary_draft_is_left_alone():
    assert 'if (run.state === "draft" && run.again_of) {' in SCRIPT and "applyOptions(run.options || {})" in SCRIPT
    body = re.search(r"function applyOptions\(options\) \{.*?\n\}", SCRIPT, re.S).group(0)
    assert "f.kind === \"flag\"" in body and "f.kind === \"toggle\"" in body and "onFormChange()" in body
    assert body.count("form.elements[f.dest]") == 1


def test_the_dollar_figures_of_a_comparison_carry_their_caveat():
    assert "Dollar figures are the model's estimates, as the main report states them; they are not clinical claims." in SCRIPT
