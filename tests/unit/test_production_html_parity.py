# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-entity parity against the renderer the user actually receives.

WHAT THIS REPLACES. `validation/real_data_parity.py` scopes per entity and
its mutation is killed -- but it checks `report/hormone_html.py`, which
`validation/production_reachability.json` classes VALIDATION_ONLY. No
production entrypoint calls that renderer. The freeze manifest recorded
`html_json_parity_scoped = YES` on the strength of it, which described
output nobody receives.

The chain these tests check is the one a traced `analyze.py` run takes:

    analyze.main -> pipeline.run_pipeline:2097
                 -> report.renderers.build_html_report
                 -> emit_text(output_path, ...)   # the --output file

THE BUG CLASS, and the reason document-wide search is not parity: entity A
renders the wrong number while entity B elsewhere on the page renders A's
expected number, so "is the expected value present?" passes. The
`wrong-local / right-global` test below is the one that matters.
"""
from __future__ import annotations

import re

import pytest

from econ import health_economics as he
from report.production_parity import (check_biological_age_parity,
                                      check_economics_parity, entity_blocks)
from report.renderers import (BIOAGE_MODEL_ID, build_biological_age_html,
                              build_economics_html, economic_entity_key)


def _two_entity_result(a_value: int = 100, b_value: int = 200) -> dict:
    """Two priced rows with declared, distinct benefit ids.

    Declared bookable, so A's value is also printed in the top-interventions
    list: that second occurrence is what makes a document-wide search pass
    while a per-entity check must fail. The list holds only bookable rows.
    """
    return {"findings_with_economics": [
        {"finding": "Entity A", "canonical_benefit_id": "bid:A",
         "result_bookable": True,
         "clinical_benefit": "action A", "confidence": "high",
         "intervention_cost": 511, "outcome_value": a_value,
         "qaly_gain": 0.1, "roi": 3.0, "npv_3year": a_value * 10 + 1, "npv_personal_horizon": a_value * 10 + 1,
         "payback_months": 6, "cost_basis": "curated"},
        {"finding": "Entity B", "canonical_benefit_id": "bid:B",
         "result_bookable": True,
         "clinical_benefit": "action B", "confidence": "moderate",
         "intervention_cost": 522, "outcome_value": b_value,
         "qaly_gain": 0.2, "roi": 4.0, "npv_3year": b_value * 10 + 2, "npv_personal_horizon": b_value * 10 + 2,
         "payback_months": 8, "cost_basis": "curated"},
    ]}


def _render(result: dict) -> str:
    html = build_economics_html(result)
    assert html, "vacuous: the renderer produced nothing"
    return html


# ── the anchors exist in production output ───────────────────────────────
def test_the_production_renderer_anchors_every_priced_row():
    res = _two_entity_result()
    html = _render(res)
    blocks, dupes = entity_blocks(html, "data-benefit-id")
    assert not dupes
    assert set(blocks) == {"benefit:bid:A", "benefit:bid:B"}


def test_a_row_declaring_no_stable_id_is_reported_not_synthesised():
    """A synthesized anchor would be display-title-alone, which is exactly
    what cannot be trusted to stay stable. Unanchored is reported."""
    res = {"findings_with_economics": [
        {"finding": "No ids at all", "clinical_benefit": "x",
         "confidence": "high", "intervention_cost": 1, "outcome_value": 2,
         "qaly_gain": 0.0, "roi": None, "npv_3year": None, "npv_personal_horizon": None,
         "payback_months": None, "cost_basis": "c"}]}
    assert economic_entity_key(res["findings_with_economics"][0]) == ""
    rep = check_economics_parity(res, _render(res))
    assert rep.unanchored_entities == ["No ids at all"]
    assert rep.checked == 0


def test_parity_passes_on_an_honest_render():
    res = _two_entity_result()
    rep = check_economics_parity(res, _render(res))
    assert rep.ok, rep.describe()
    assert rep.checked == 2


# ── the six adversarial cases ────────────────────────────────────────────
def test_swap_fails():
    """A = 100, B = 200 structurally; rendered the other way round."""
    res = _two_entity_result()
    html = _render(res)
    swapped = re.sub(r"(data-benefit-id=\"benefit:bid:A\".*?)\$100(.*?)"
                     r"(data-benefit-id=\"benefit:bid:B\".*?)\$200",
                     r"\1$200\2\3$100", html, flags=re.S)
    assert swapped != html, "the swap did not apply; the test would be vacuous"
    rep = check_economics_parity(res, swapped)
    assert not rep.ok, "swapped values passed parity"
    assert any(f.entity == "benefit:bid:A" for f in rep.failures)


def test_the_checker_does_not_claim_intra_entity_column_parity():
    """A LIMIT STATED RATHER THAN IMPLIED.

    The check asks whether an entity's expected value appears inside that
    entity's own block. It does NOT verify which column it landed in, so a
    value rendered in the wrong cell of the RIGHT row would pass. That is a
    different and lesser failure class than the cross-entity confusion this
    module exists for -- a reader of one row sees both numbers -- and
    column-position parity would mean parsing the table structure, which
    the brief does not ask for.

    Asserted so the boundary is visible: if someone later needs column
    parity they will find this test rather than assume it is covered.
    """
    res = _two_entity_result()
    html = _render(res)
    blocks, _ = entity_blocks(html, "data-benefit-id")
    a = blocks["benefit:bid:A"]
    cells = re.findall(r"<td[^>]*>(.*?)</td>", a, flags=re.S)
    assert len(cells) >= 5, "A's block must hold its own columns"
    # Both of A's own numbers are in A's block; the checker cannot tell
    # them apart by position.
    assert "$100" in a and "$1,001" in a
    rep = check_economics_parity(res, html)
    assert rep.ok


def test_reorder_passes():
    """Correct values, entities emitted in the other order."""
    res = _two_entity_result()
    reordered = {"findings_with_economics":
                 list(reversed(res["findings_with_economics"]))}
    rep = check_economics_parity(res, _render(reordered))
    assert rep.ok, rep.describe()
    assert rep.checked == 2


def test_duplicate_values_pass():
    """A and B legitimately share a number. Identity is the anchor, not
    the uniqueness of the value."""
    res = _two_entity_result(a_value=777, b_value=777)
    rep = check_economics_parity(res, _render(res))
    assert rep.ok, rep.describe()
    assert rep.checked == 2


def test_missing_entity_fails():
    res = _two_entity_result()
    html = _render(res)
    # Remove B's row entirely, from its anchor to the end of that <tr>.
    without_b = re.sub(
        r'<tr[^>]*data-benefit-id="benefit:bid:B".*?</tr>', "", html,
        flags=re.S)
    assert 'benefit:bid:B' not in without_b
    rep = check_economics_parity(res, without_b)
    assert not rep.ok
    assert rep.missing_entities == ["benefit:bid:B"]


def test_duplicate_anchor_fails():
    """Detected from the DOCUMENT. The key generator is careful, but
    uniqueness measured on one fixture does not generalize, and a checker
    that kept the last occurrence would compare one row against another
    row's block."""
    res = _two_entity_result()
    html = _render(res)
    doubled = html.replace('data-benefit-id="benefit:bid:B"',
                           'data-benefit-id="benefit:bid:A"')
    rep = check_economics_parity(res, doubled)
    assert not rep.ok
    assert rep.duplicate_anchors == ["benefit:bid:A"]


def test_wrong_local_right_global_fails():
    """THE MOST IMPORTANT REGRESSION TEST.

    A renders B's number and B renders A's, so every expected value is
    present SOMEWHERE in the document. A document-wide search passes; a
    per-entity check must not.
    """
    res = _two_entity_result(a_value=100, b_value=200)
    html = _render(res)
    blocks, _ = entity_blocks(html, "data-benefit-id")
    a_block = blocks["benefit:bid:A"]
    broken = html.replace(a_block, a_block.replace("$100", "$200"))
    assert broken != html

    # Both expected values are still in the document.
    assert "$100" in broken and "$200" in broken
    rep = check_economics_parity(res, broken)
    assert not rep.ok, (
        "A rendered B's value and the check passed because the value "
        "existed elsewhere on the page")
    assert any(f.entity == "benefit:bid:A" and f.field_name == "outcome_value"
               for f in rep.failures)


# ── refusals must not borrow another entity's number ─────────────────────
def test_a_refused_row_does_not_pass_on_a_neighbours_number():
    """One valued entity, one refused. The refused entity's own block must
    show refusal semantics; it must not pass because a dollar figure
    appears elsewhere in the document."""
    res = {"findings_with_economics": [
        {"finding": "Valued", "canonical_benefit_id": "bid:V",
         "clinical_benefit": "a", "confidence": "high",
         "intervention_cost": 500, "outcome_value": 9000, "qaly_gain": 0.3,
         "roi": 5.0, "npv_3year": 9000, "npv_personal_horizon": 9000, "payback_months": 4,
         "cost_basis": "curated"},
        {"finding": "Refused", "canonical_benefit_id": "bid:R",
         "clinical_benefit": "b", "confidence": "n/a",
         "registry_basis": "source-genre-mismatch",
         "curated_outcome_value": 9000,
         "intervention_cost": 500, "outcome_value": 0, "qaly_gain": 0.0,
         "roi": None, "npv_3year": None, "npv_personal_horizon": None, "payback_months": None,
         "cost_basis": "curated"},
    ]}
    html = _render(res)
    blocks, dupes = entity_blocks(html, "data-benefit-id")
    assert not dupes
    refused_block = blocks["bid:R" if "bid:R" in blocks else "benefit:bid:R"]
    assert "9,000" not in refused_block, (
        "the refused row's own block carries the valued row's figure")
    rep = check_economics_parity(res, html)
    assert rep.ok, rep.describe()


# ── PhenoAge, step 9 ─────────────────────────────────────────────────────
def _bloodwork(phenoage=None, chrono=None, accel=None, missing=None) -> dict:
    adv: dict = {}
    if phenoage is not None:
        adv["biological_age"] = {"phenoage": phenoage,
                                 "chronological": chrono, "accel": accel,
                                 "mortality_10yr_pct": None}
    if missing:
        adv["biological_age_unavailable"] = {"missing": missing}
    return {"clinical": {"advanced": adv}}


def test_phenoage_success_parity():
    bw = _bloodwork(phenoage=45.8, chrono=54, accel=-8.2)
    html = build_biological_age_html(bw)
    rep = check_biological_age_parity(bw, html)
    assert rep.ok, rep.describe()
    blocks, _ = entity_blocks(html, "data-model-id")
    block = blocks[BIOAGE_MODEL_ID]
    assert "45.8" in block and "54" in block and "-8.2" in block


def test_phenoage_unavailable_parity_names_the_missing_input():
    bw = _bloodwork(missing=["hs-CRP"])
    html = build_biological_age_html(bw)
    rep = check_biological_age_parity(bw, html)
    assert rep.ok, rep.describe()
    blocks, _ = entity_blocks(html, "data-model-id")
    assert 'data-model-state="unavailable"' in blocks[BIOAGE_MODEL_ID]
    assert "hs-CRP" in blocks[BIOAGE_MODEL_ID]


def test_phenoage_stale_value_leakage_fails():
    """An unavailable block that still renders a number is the failure
    this check exists for: the reader cannot tell it is left over."""
    bw = _bloodwork(missing=["hs-CRP"])
    html = build_biological_age_html(bw)
    leaked = html.replace(
        "<h2>Phenotypic age</h2>",
        '<h2>Phenotypic age</h2><div class="bioage-value">45.8</div>')
    rep = check_biological_age_parity(bw, leaked)
    assert not rep.ok
    assert any(f.field_name == "stale_value" for f in rep.failures)


def test_phenoage_state_must_match_the_structured_result():
    bw = _bloodwork(missing=["hs-CRP"])
    html = build_biological_age_html(bw).replace(
        'data-model-state="unavailable"', 'data-model-state="calculated"')
    rep = check_biological_age_parity(bw, html)
    assert not rep.ok
    assert any(f.field_name == "state" for f in rep.failures)


def test_phenoage_block_missing_entirely_fails():
    rep = check_biological_age_parity(
        _bloodwork(phenoage=45.8, chrono=54, accel=-8.2), "<html></html>")
    assert not rep.ok
    assert rep.missing_entities == [BIOAGE_MODEL_ID]


# ── blocks are sliced to the next anchor, not a closing tag ──────────────
def test_a_block_is_not_truncated_by_a_nested_tag():
    """The earlier validation checker matched `</div>` and truncated at the
    first nested child, silently shrinking what it compared. Table rows
    nest `<td>`."""
    res = _two_entity_result()
    html = _render(res)
    blocks, _ = entity_blocks(html, "data-benefit-id")
    a = blocks["benefit:bid:A"]
    assert a.count("<td") >= 5, (
        f"A's block holds only {a.count('<td')} cells; it was truncated "
        f"before the columns it must compare")
    assert "bid:B" not in a, "A's block bled into B's"
