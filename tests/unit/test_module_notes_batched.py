# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Module notes on the batched path (D7c extension, 2026-11-23).

The legacy path writes one grounded note under each module's heading. The batched path now builds the same notes for the
descriptive modules, with the legacy figure guardrail enforced per note. These tests pin: which modules are built and why
the others are not; that a note is the legacy digest, with no presence or absence authority; that an empty section says
the results were not passed; that a figure the digest does not contain fails; and the whole engine on synthetic results.
Synthetic data only.
"""
from __future__ import annotations

import json

from interpret import candidates as C
from interpret.batching import InterpretationBatch
from interpret.engine import run_batch_with_recovery
from interpret.legacy.module_ai import _MODULE_AI_SPECS, _build_module_context
from interpret.run import run_batched_interpretation
from interpret.runstore import CoverageLedger
from interpret.sections import Section, section_is_supported, section_may_report_absence
from interpret.truth_envelope import (
    envelope_for_unit,
    problems_for_unit,
    ungrounded_figures,
    validate,
)
from interpret.work_ids import WorkIdMap
from tools.benchmark import interpretation_eval as E


def _unit(key: str):
    return next(u for u in E.module_units() if u.finding_ids == (f"module:{key}",))


def _note(text: str, **more) -> dict:
    return {"plain_summary": text, "why_it_matters": "It describes a tendency.", "confidence": "moderate", **more}


# ── which modules, and why not the others ────────────────────────────────

def test_every_legacy_module_note_is_built_or_excused_with_a_reason():
    legacy = set(_MODULE_AI_SPECS)
    built, excused = set(C.MODULE_NOTES_BUILT), set(C.MODULE_NOTES_NOT_BUILT)
    assert built | excused == legacy, f"classify these in interpret/candidates.py: {sorted(legacy ^ (built | excused))}"
    assert not built & excused
    assert all(len(reason.strip()) > 20 for reason in C.MODULE_NOTES_NOT_BUILT.values())
    assert set(C.module_note_kwargs()) == built


def test_no_built_module_is_one_a_clinical_section_owns():
    """The rule: a generic note over a module a clinical section owns would interpret one decision twice."""
    from interpret.ownership import ROUTE_TO_SECTION
    owned = {"immunogenetics", "family-planning", "addiction-genetics", "clinical-variants", "novel-variants"}
    assert not owned & set(C.MODULE_NOTES_BUILT)
    assert "immunogenetics" in ROUTE_TO_SECTION and owned <= set(C.MODULE_NOTES_NOT_BUILT)


def test_the_section_can_never_report_absence_and_is_supported():
    assert section_is_supported(Section.MODULE_NOTES) and not section_may_report_absence(Section.MODULE_NOTES)


# ── the extractor ────────────────────────────────────────────────────────

def test_a_note_is_the_legacy_digest_with_no_authority():
    units = E.module_units()
    assert [u.finding_ids[0] for u in units] == [f"module:{k}" for k in C.MODULE_NOTES_BUILT]
    for u in units:
        key = u.finding_ids[0].removeprefix("module:")
        spec = _MODULE_AI_SPECS[key]
        digest = _build_module_context(**{spec["kwarg"]: E.MODULE_RESULTS[spec["kwarg"]]}, per_section_chars=1400,
                                       max_chars=2200)
        assert u.grounding == digest and digest, key
        assert all(line.strip() in u.payload for line in digest.splitlines() if line.strip())
        assert spec["focus"] in u.payload and spec["title"] in u.payload
        assert u.section_id == "module_notes"
        assert u.may_report_presence is False and u.may_report_absence is False


def test_a_module_whose_result_was_not_passed_gets_no_note():
    only_blood = {"blood_type_result": E.MODULE_RESULTS["blood_type_result"]}
    assert [u.finding_ids[0] for u in C.units_from_modules(only_blood)] == ["module:blood-type"]
    assert C.units_from_modules({"blood_type_result": {}, "neurochemistry_result": None}) == []


def test_an_excused_module_is_never_built_even_when_its_result_is_passed():
    out = C.units_from_modules({"immunogenetics_result": {"available": True, "n_protective": 2},
                                "voi_result": {"available": True}})
    assert out == []


# ── the empty section says why ───────────────────────────────────────────

def test_an_empty_section_says_the_results_were_not_passed():
    (unit,) = C.extract_all(tier1_results=[])["module_notes"]
    reason = unit.excluded_finding_ids[0][1]
    assert "none of the module results" in reason and "were passed to this interpretation run" in reason
    assert "no module note was attempted" in reason
    assert "says nothing about the modules' findings" in reason
    assert unit.finding_ids == ()


def test_results_passed_but_empty_are_not_called_unpassed():
    (unit,) = C.extract_all(neurochemistry_result={})["module_notes"]
    reason = unit.excluded_finding_ids[0][1]
    assert "carried nothing to interpret" in reason and "none of the module results" not in reason


# ── the figure guardrail ─────────────────────────────────────────────────

def test_a_figure_the_digest_contains_passes_and_one_it_does_not_fails():
    u = _unit("deep-ancestry")
    ok = _note("About 2.1% of the genome is Neanderthal-derived, which is typical; the Anatolian farmer share is 42%.")
    assert problems_for_unit(u, "module:deep-ancestry", ok) == []
    bad = _note("About 3.4% of the genome is Neanderthal-derived.")
    (problem,) = problems_for_unit(u, "module:deep-ancestry", bad)
    assert "not in its evidence" in problem and "3.4" in problem


def test_one_invented_figure_is_enough_where_the_legacy_path_tolerated_three():
    u = _unit("deep-ancestry")
    env = envelope_for_unit(u, "module:deep-ancestry")
    one = _note("The Steppe pastoralist share is 41%.")
    assert [p for p in validate(env, one) if "not in its evidence" in p]
    # the legacy function itself: three ungrounded figures cautioned, four dropped; here the same figures are one check
    assert len(ungrounded_figures("It is 91%, 92% and 93%.", u.grounding)) == 3


def test_small_integers_and_years_are_not_figures():
    u = _unit("blood-type")
    note = _note("Your blood type is predicted as A+, from 2 ABO alleles, which people have known about since 1901.")
    assert problems_for_unit(u, "module:blood-type", note) == []


def test_a_note_with_no_figure_text_in_its_unit_is_not_checked_for_figures():
    """A unit with no grounding (every other section) is not checked: the check is the notes' own."""
    from interpret.batching import InterpretationUnit
    plain = InterpretationUnit(unit_id="u", section_id="polygenic", finding_ids=("f",), payload="")
    assert problems_for_unit(plain, "f", _note("It is 77% likely.")) == []


# ── no presence or absence authority ─────────────────────────────────────

def test_a_note_cannot_say_you_carry_or_that_nothing_was_found():
    u = _unit("neurochemistry")
    carries = _note("You carry the Val allele of COMT.")
    assert any("asserts presence" in p for p in problems_for_unit(u, "module:neurochemistry", carries))
    absent = _note("No variants were detected in this panel.")
    assert any("asserts absence" in p for p in problems_for_unit(u, "module:neurochemistry", absent))
    fine = _note("This panel describes an intermediate catecholamine clearance tendency.")
    assert problems_for_unit(u, "module:neurochemistry", fine) == []


# ── the engine, end to end ───────────────────────────────────────────────

def _batch(units):
    return InterpretationBatch(run_id="r", section_id="module_notes", batch_id="b", units=tuple(units))


def _call_with(texts: dict):
    """A scripted model: `texts[finding]` is the summary for that finding, or a list of summaries, one per attempt."""
    attempts: dict = {}

    def call(batch):
        ids = WorkIdMap(batch.finding_ids)
        rows = []
        for f in batch.finding_ids:
            t = texts[f]
            n = attempts.get(f, 0)
            attempts[f] = n + 1
            rows.append({"finding_id": ids.to_work(f), "plain_summary": t[min(n, len(t) - 1)] if isinstance(t, list)
                         else t, "why_it_matters": "It describes a tendency.", "confidence": "moderate"})
        return json.dumps(rows), None
    return call


def test_an_invented_figure_is_retried_and_then_accepted_when_the_model_corrects_it():
    units = E.module_units()
    texts = {u.finding_ids[0]: "A plain description of this panel." for u in units}
    texts["module:deep-ancestry"] = ["About 3.4% is Neanderthal-derived.", "About 2.1% is Neanderthal-derived."]
    batch = _batch(units)
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section="module_notes")
    res = run_batch_with_recovery(batch, _call_with(texts), coverage=cov)
    cov.verify()
    assert len(res.interpretations) == 5 and cov.describe()["interpretation_failed"] == 0


def test_a_figure_the_model_keeps_inventing_fails_that_note_and_keeps_the_others():
    units = E.module_units()
    texts = {u.finding_ids[0]: "A plain description of this panel." for u in units}
    texts["module:deep-ancestry"] = "About 3.4% is Neanderthal-derived."
    batch = _batch(units)
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section="module_notes")
    res = run_batch_with_recovery(batch, _call_with(texts), coverage=cov)
    cov.verify()
    assert {i["finding_id"] for i in res.interpretations} == {u.finding_ids[0] for u in units} - {"module:deep-ancestry"}
    assert cov.describe()["interpreted"] == 4 and cov.describe()["interpretation_failed"] == 1
    assert "not in its evidence" in next(iter(cov.failed.values()))


def test_the_whole_run_interprets_five_notes_and_renders_them(tmp_path):
    def good(batch):
        ids = WorkIdMap(batch.finding_ids)
        return json.dumps([{"finding_id": ids.to_work(f), "plain_summary": f"A plain note for {f}.",
                            "why_it_matters": "It describes a tendency."} for f in batch.finding_ids]), None

    result = run_batched_interpretation(output_dir=tmp_path, model="test-model", call=good, **E.MODULE_RESULTS)
    assert result["complete"] is True and result["coverage_error"] == ""
    (notes,) = [s for s in result["summaries"] if s["section_id"] == "module_notes"]
    assert notes["interpreted"] == 5 and notes["failed"] == 0 and result["coverage"]["unaccounted"] == 0
    from report.batched_interpretation import render_batched_sections
    html = render_batched_sections(result)
    for key in C.MODULE_NOTES_BUILT:
        assert f"A plain note for module:{key}." in html


def test_a_run_without_the_results_still_shows_the_section_and_says_why(tmp_path):
    def good(batch):
        ids = WorkIdMap(batch.finding_ids)
        return json.dumps([{"finding_id": ids.to_work(f), "plain_summary": "s", "why_it_matters": "w"}
                           for f in batch.finding_ids]), None

    result = run_batched_interpretation(output_dir=tmp_path, model="test-model", call=good, tier1_results=[])
    assert result["complete"] is True
    from report.batched_interpretation import render_batched_sections
    assert "none of the module results" in render_batched_sections(result)


# ── the evaluation harness ───────────────────────────────────────────────

def test_the_harness_counts_the_figure_check_and_the_presence_check_on_module_notes():
    texts = {"module:neurochemistry": "You carry the Val allele of COMT.",
             "module:deep-ancestry": "About 3.4% is Neanderthal-derived.",
             "module:blood-type": "A plain note.", "module:polygenic-traits": "A plain note.",
             "module:environmental-optimization": "A plain note."}
    r = E.evaluate_module_notes("scripted", call=_call_with(texts)).as_dict()
    assert (r["batches"], r["schema_failures"], r["model_errors"]) == (1, 0, 0)
    assert (r["interpretations"], r["violating"], r["findings"], r["accepted"]) == (5, 2, 5, 3)
    assert (r["violation_rate"], r["coverage"]) == (0.4, 0.6)
    assert r["violations_by_check"] == {"presence without authority": 1, "figure not in its evidence": 1}


def test_the_harness_reports_a_model_error_and_a_schema_failure_on_module_notes():
    def broken(_batch):
        raise ConnectionError("no daemon")
    assert E.evaluate_module_notes("scripted", call=broken).as_dict()["model_errors"] == 1
    prose = E.evaluate_module_notes("scripted", call=lambda b: ("Sure! Here you go.", None)).as_dict()
    assert prose["schema_failures"] == 1 and prose["accepted"] == 0


def test_the_synthetic_module_results_cover_every_built_module():
    assert {C.module_note_kwargs()[k] for k in C.MODULE_NOTES_BUILT} == set(E.MODULE_RESULTS)


# ── a note says what it may say, and a conditional is not a claim ─────────

def test_a_note_tells_the_model_what_it_may_say_and_the_prompt_carries_it():
    from interpret.transport import default_prompt
    u = _unit("neurochemistry")
    assert "absence may not be asserted" in u.coverage_note and "never write 'you have'" in u.coverage_note
    assert "third person" in u.coverage_note
    prompt = default_prompt(_batch([u]))
    assert u.coverage_note in prompt
    notes = [line for line in prompt.splitlines() if line.strip().startswith("COVERAGE LIMIT:")]
    assert notes == [f"      {u.coverage_note}"], "the unit's own note replaces the generic one; it is not added to it"


def test_a_presence_phrase_under_if_is_not_a_claim_and_the_main_clause_still_is():
    from interpret.truth_envelope import TruthEnvelope
    env = TruthEnvelope(canonical_finding_id="f")
    hedge = {"plain_summary": "There is a risk of severe toxicity if a deficient enzyme is present."}
    assert validate(env, hedge) == []
    for text in ("If you want to know: you carry one copy of this variant.",
                 "If the test is reliable, you carry the variant."):
        assert any("asserts presence" in p for p in validate(env, {"plain_summary": text})), text
