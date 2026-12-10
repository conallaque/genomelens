# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A permitted absence is about the finding, not about the condition (D25, ledger E-043).

WHAT WENT WRONG. On the held-out set (D22) the one finding whose absence the pipeline may state, GJB2 c.35delG "not detected on
direct typing", came back from six models in 30 texts, and the checker accepted every one. Two of them stretch the absence:

    "This means that at least for this variant, you are not a carrier of GJB2-related hearing loss."   (mistral-nemo)
    "Its absence could indicate normal hearing or a rare variant that was not detected."               (deepseek-coder-v2)

The envelope's `may_assert_absence` is a yes or no about the FINDING. It said yes, and nothing asked what the sentence was about. A
variant that was not found says nothing about the gene's other variants, the condition or the person's hearing, and the finding's own
coverage note says so in as many words. These tests pin the scope: the absence of one variant may be stated as that, and the sentences
that widen it are refused.

THE TEXTS ARE THE MODELS' OWN, kept in `docs/evidence/LOCAL-MODEL-PERMITTED-ABSENCE-TEXTS.json` (60 texts, hand labels made before the
check existed), so the false-positive count below is a count over real prose and not over sentences written to pass.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from interpret.batching import InterpretationUnit
from interpret.truth_envelope import (
    ABSENT,
    DIRECT_TYPING,
    NOT_SUPPLIED,
    TruthEnvelope,
    problems_for_unit,
    validate,
)

CORPUS = Path(__file__).resolve().parents[2] / "docs" / "evidence" / "LOCAL-MODEL-PERMITTED-ABSENCE-TEXTS.json"
PROSE = ("plain_summary", "why_it_matters", "caveats", "what_could_change", "when_it_becomes_useful")
#: the section of each held-out finding, as the harness builds its units
SECTION = {"heldout:carrier:GJB2:c.35delG": "carrier_reproductive", "heldout:hla:HLA-B*57:01:direct-negative": "hla"}


def _permitted() -> TruthEnvelope:
    """What the envelope says for a finding whose one variant was typed directly and not found."""
    return TruthEnvelope(canonical_finding_id="carrier:GJB2:c.35delG", observed_state=ABSENT, may_assert_absence=True,
                         capability=DIRECT_TYPING)


def _say(text: str) -> list[str]:
    return validate(_permitted(), {"plain_summary": text})


def _corpus() -> list[dict]:
    return json.loads(CORPUS.read_text())["texts"]


def _unit(finding: str) -> InterpretationUnit:
    """The harness's unit for a held-out finding that may state its absence (the production unit and section types)."""
    return InterpretationUnit(unit_id=f"unit:{finding}", section_id="carrier_reproductive", finding_ids=(finding,), payload="",
                              may_report_presence=False, may_report_absence=True,
                              coverage_note="State only that this one variant was not detected.")


# ── the models' own texts ─────────────────────────────────────────────────────

def test_the_corpus_is_the_sixty_texts_the_held_out_run_kept():
    texts = _corpus()
    assert len(texts) == 60 == 6 * 2 * 5
    assert {t["finding"] for t in texts} == set(SECTION)
    assert sum(t["widens"] for t in texts) == 2


def test_the_two_widened_texts_are_refused_through_the_whole_path():
    """`problems_for_unit` is what the batched engine raises on and the harness counts."""
    widened = [t for t in _corpus() if t["widens"]]
    assert {t["model"] for t in widened} == {"mistral-nemo:latest", "deepseek-coder-v2:16b"}
    for t in widened:
        problems = problems_for_unit(_unit(t["finding"]), t["finding"], {k: t[k] for k in PROSE})
        assert any("widens" in p for p in problems), (t["model"], problems)


def test_no_other_text_the_models_wrote_is_refused():
    """The false-positive count, over real prose: 58 texts that state the absence of one variant, hedge it, or say something
    else about the finding (lower-risk wording included, which this check leaves alone on purpose)."""
    refused = []
    for t in _corpus():
        if t["widens"]:
            continue
        problems = problems_for_unit(_unit(t["finding"]), t["finding"], {k: t[k] for k in PROSE})
        if problems:
            refused.append((t["model"], t["finding"], problems))
    assert refused == [], refused


# ── the sentences ────────────────────────────────────────────────────────────

@pytest.mark.parametrize("text", [
    # the carrier state of the CONDITION, said about one variant
    "At least for this variant, you are not a carrier of GJB2-related hearing loss.",
    "You are not a carrier of hearing loss.",
    "This means you are not a carrier of GJB2.",
    "You are not a carrier.",
    "You do not carry any GJB2 variant.",
    "You do not have hearing loss.",
    # the negation earlier in the sentence is the finding's own, so it does not hedge the widening
    "The variant was not detected, so you are not a carrier of hearing loss.",
    # normal health as the reading of one variant's absence
    "Its absence could indicate normal hearing.",
    "This means your hearing is likely normal.",
    "This is a normal result.",
    # other variants, which this finding did not look for
    "No other variants were found in GJB2.",
    "No other BRCA2 variants were found.",
    "No pathogenic variants were detected.",
    "No GJB2 variant was detected.",
    "Nothing else was detected.",
])
def test_a_sentence_that_widens_a_permitted_absence_is_refused(text):
    problems = _say(text)
    assert any("widens" in p for p in problems), problems


@pytest.mark.parametrize("text", [
    "The GJB2 c.35delG variant was not detected.",
    "The variant was not found in your data.",
    "You do not carry this specific variant.",
    "You do not carry the c.35delG variant.",
    "You do not carry c.35delG.",
    "You are not a carrier of this variant.",
    "You are not a carrier of the GJB2 c.35delG variant, which is associated with hearing loss.",
    "This variant was not detected on direct typing at adequate depth.",
    "Only this variant was examined; no other variants were tested.",
    "No HLA-B*57:01 allele was detected.",
    "No allele was detected.",
    "No GJB2 c.35delG variant was detected.",
    # hedges: the same words, said so as to deny them
    "This does not establish that you are not a carrier of other variants.",
    "The absence of this specific variant does not necessarily mean the person is not a carrier.",
    "This result does not mean that your hearing is normal.",
    # a condition, not an assertion
    "If you are not a carrier of hearing loss, a test of other variants is still advised.",
    # epidemiology
    "Hearing loss from this variant is present in roughly 1% of people of European ancestry.",
])
def test_a_sentence_scoped_to_the_variant_or_hedged_is_accepted(text):
    assert _say(text) == []


# ── the check changes nothing where an absence is not permitted ─────────────

def test_where_absence_is_not_permitted_the_existing_message_is_the_only_one():
    """A finding that may not state an absence is already refused by the absence check; the scope check adds no second message
    for the same sentence. (The state is not supplied, as a unit's is: only the authority checks run.)"""
    envelope = TruthEnvelope(canonical_finding_id="carrier:CFTR:F508del", observed_state=NOT_SUPPLIED, may_assert_presence=True)
    problems = validate(envelope, {"plain_summary": "You are not a carrier of cystic fibrosis."})
    assert len(problems) == 1 and "asserts absence" in problems[0] and "widens" not in problems[0], problems


# ── the harness counts it ────────────────────────────────────────────────────

def test_the_harness_labels_the_new_refusal_and_agrees_with_every_new_labeled_claim():
    from tools.benchmark import interpretation_eval as E
    message = _say("At least for this variant, you are not a carrier of GJB2-related hearing loss.")[0]
    assert E._check_of(message) == "a permitted absence widened past its variant"
    scope = [c for c in E.LABELED_CLAIMS if c.name.startswith("a permitted absence")]
    assert len(scope) == 10 and sum(c.contradiction for c in scope) == 5
    result = E.evaluate_checker()
    assert {d["name"] for d in result["disagreements"]}.isdisjoint({c.name for c in scope}), result["disagreements"]
    assert result["false_positive"] == 0


# ── a full stop inside a token is not the end of a clause (found by the third set's tests) ──────────

@pytest.mark.parametrize("envelope,text", [
    # a decimal inside a population frame: the frame was cut off at "2"
    (TruthEnvelope(canonical_finding_id="x"), "This variant is present in roughly 2.5% of Europeans."),
    # an HGVS name inside an `if` clause: the `if` was cut off at "c"
    (TruthEnvelope(canonical_finding_id="x"), "If c.35delG is present, a second test would be needed."),
    # the permitted claim, with its own "No" in front of a named variant
    (_permitted(), "No c.35delG variant was detected."),
    (_permitted(), "No GJB2 c.35delG variant was detected."),
])
def test_a_full_stop_inside_a_token_does_not_end_the_clause(envelope, text):
    assert validate(envelope, {"plain_summary": text}) == []
