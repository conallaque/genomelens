# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The interpretation parity gap (D7c): each legacy AI output beside what the batched path covers, derived from the
code, so the gap cannot change unnoticed.

`interpret/run.py` keeps legacy as the default until the batched path covers what legacy covers (decided by the
coordinator on the project's delegation, 2026-11-23). Its `LEGACY_PARITY` rows state, for each legacy output, the results
it reads and whether the production batched run reads them. These tests derive the same from the code: the legacy
module notes from `interpret.legacy.module_ai`, and the batched run's inputs from the one `run_batched_interpretation`
call in `pipeline/stages/interpretation.py` and the section extractors in `interpret.candidates`.
"""
from __future__ import annotations

import ast
import re
from pathlib import Path

from interpret.candidates import (
    EXTRACTORS,
    MODULE_NOTES_BUILT,
    MODULE_NOTES_NOT_BUILT,
    module_note_kwargs,
)
from interpret.legacy.module_ai import _MODULE_AI_SPECS
from interpret.run import LEGACY_PARITY

ROOT = Path(__file__).resolve().parents[2]
STAGE = ROOT / "pipeline" / "stages" / "interpretation.py"
DOCUMENTS = ROOT / "pipeline" / "stages" / "documents.py"
RUN = ROOT / "interpret" / "run.py"


def batched_reads() -> set[str]:
    """The results the production batched run reads: what the stage passes that a section's extractor takes."""
    tree = ast.parse(STAGE.read_text(encoding="utf-8"))
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
             and getattr(n.func, "id", getattr(n.func, "attr", "")) == "run_batched_interpretation"]
    assert len(calls) == 1, f"expected one batched call in {STAGE.name}, found {len(calls)}"
    passed = {kw.arg for kw in calls[0].keywords if kw.arg}
    return passed & engine_reads()


def engine_reads() -> set[str]:
    """The results the batched engine can interpret when they are passed: every section extractor's, and the module notes'."""
    return {kwarg for kwarg, _fn in EXTRACTORS.values()} | set(module_note_kwargs().values())


def coverage(reads, wired: set[str], built: set[str] | None = None) -> str:
    """covered: the stage passes every result and the engine reads each; partial: it passes some; built: the engine reads
    every result but the stage passes none of them yet; none: otherwise."""
    built = engine_reads() if built is None else built
    hit = set(reads) & wired
    if hit == set(reads):
        return "covered"
    if hit:
        return "partial"
    return "built" if set(reads) <= built else "none"


def mismatches(parity: dict, wired: set[str], built: set[str] | None = None) -> list[str]:
    """Rows whose declared state is not what the wiring gives. Owned and by-design rows are not a matter of wiring: each is
    derived by its own test below."""
    return [f"{label}: declared {row[1]}, the code gives {coverage(row[0], wired, built)}"
            for label, row in parity.items()
            if row[1] not in ("owned", "by design") and row[1] != coverage(row[0], wired, built)]


def test_every_legacy_module_note_has_a_row_with_the_result_it_reads():
    notes = {label.removeprefix("module note: "): row for label, row in LEGACY_PARITY.items()
             if label.startswith("module note: ")}
    assert set(notes) == set(_MODULE_AI_SPECS), "a legacy module note was added or removed: add or remove its row"
    for section_id, spec in _MODULE_AI_SPECS.items():
        assert notes[section_id][0] == (spec["kwarg"],), section_id


def test_each_rows_coverage_matches_what_the_batched_run_reads():
    batched = batched_reads()
    assert batched, "vacuous: the batched run reads nothing"
    assert not mismatches(LEGACY_PARITY, batched)
    assert {label for label, row in LEGACY_PARITY.items()
            if label.startswith("module note: ") and row[1] in ("built", "covered")} == {
        f"module note: {key}" for key in MODULE_NOTES_BUILT}, "the rows past `none` are exactly the built modules"


def test_a_batched_input_gained_or_lost_is_caught():
    gained = batched_reads() | {"novel_variants_result"}
    assert mismatches(LEGACY_PARITY, gained, engine_reads() | gained) == [], (
        "no row is declared none any more (novel variants is by design since 2026-11-27), and an owned or by-design row carries no wiring state, so a result gained cannot make one stale")
    lost = batched_reads() - {"tier1_results"}
    assert "per-category texts: declared covered, the code gives built" in mismatches(LEGACY_PARITY, lost)


def test_the_stage_passing_a_built_result_would_make_it_covered():
    """The step the table leaves: one keyword in the interpretation stage. Simulated here, never applied, and true before
    and after the stage passes the results."""
    for key in MODULE_NOTES_BUILT:
        kwarg = module_note_kwargs()[key]
        assert coverage((kwarg,), batched_reads() | {kwarg}) == "covered", key


def test_the_modules_left_out_carry_their_reason_and_a_state_that_says_why_no_note_is_made():
    """The seven modules with no note of their own: five are owned by a section and two are by design (the value of information
    and, since the project's decision of 2026-11-27, novel variants). Each row carries the reason it has no note: `none` the reason
    kept beside the extractor; the others, their own rule's text."""
    from interpret.run import BY_DESIGN, OWNED_BY
    states = {key: LEGACY_PARITY[f"module note: {key}"][1] for key in MODULE_NOTES_NOT_BUILT}
    assert states == {"clinical-variants": "owned", "novel-variants": "by design", "holistic-synthesis": "owned",
                      "immunogenetics": "owned", "addiction-genetics": "owned", "family-planning": "owned",
                      "value-of-information": "by design"}
    for key, reason in MODULE_NOTES_NOT_BUILT.items():
        label = f"module note: {key}"
        want = (reason if states[key] == "none" else OWNED_BY[label][1] if states[key] == "owned" else BY_DESIGN[label])
        assert LEGACY_PARITY[label][2] == want, key


def test_each_owned_row_names_a_section_that_runs_in_production_and_is_fed_by_the_stage():
    """Owned means a second note would interpret the same decisions twice, which is only true if the owning section really runs:
    it is supported, it has an extractor, and the stage passes the result that extractor reads. The global synthesis is owned
    by being called in the run."""
    from interpret.run import OWNED_BY
    from interpret.sections import Section, section_is_supported
    wired = batched_reads()
    for label, (owner, why) in OWNED_BY.items():
        assert why and LEGACY_PARITY[label][1] == "owned", label
        if owner == "global_synthesis":
            calls = [n for n in ast.walk(ast.parse(RUN.read_text(encoding="utf-8"))) if isinstance(n, ast.Call)
                     and getattr(n.func, "id", getattr(n.func, "attr", "")) == "run_global_synthesis"]
            assert calls, "the run does not call the global synthesis"
            continue
        section = Section(owner)
        assert section_is_supported(section), owner
        kwarg = next(kw for sec, (kw, _fn) in EXTRACTORS.items() if sec == section)
        assert kwarg in wired, f"{label}: the stage does not pass {kwarg}, which {owner} reads"
    assert {label for label, row in LEGACY_PARITY.items() if row[1] == "owned"} == set(OWNED_BY)


def test_each_by_design_row_is_stopped_by_a_rule_the_code_holds():
    import json

    import pytest

    from interpret.run import BY_DESIGN
    from interpret.schema import SchemaValidationError, parse_interpretations
    assert {label for label, row in LEGACY_PARITY.items() if row[1] == "by design"} == set(BY_DESIGN)
    # the narrative: the documents stage's guard (also tested below)
    assert re.search(r"if args\.narrative and not args\.no_ai and batched_interpretation_enabled\(\):",
                     DOCUMENTS.read_text(encoding="utf-8"))
    # executive summary (the project's decision, 2026-11-27): the batched synthesis has no summary kind, so a summary is a parse failure
    from interpret.synthesis import CrossSectionKind, parse_synthesis
    assert not {"summary", "executive_summary"} & {k.value for k in CrossSectionKind}
    with pytest.raises(SchemaValidationError, match="unknown kind"):
        parse_synthesis(json.dumps([{"kind": "executive_summary", "section_ids": ["a"], "finding_ids": ["x"], "note": "Overall, this genome is mostly unremarkable."}]), {"x"}, {"a"})
    # novel variants (the project's decision, 2026-11-27): the engine writes the interpretation as fixed text that states the method and its limit
    from risk import novel_variants as NV
    assert "Computational predictions of protein damage only" in NV._DISCLAIMER and "Clinical significance for every variant in this screen is UNKNOWN" in NV._DISCLAIMER
    assert "Computational prediction of protein damage only" in Path(NV.__file__).read_text(encoding="utf-8")
    # value of information: a currency amount in any field is a schema failure, so no note can carry one
    ok = {"finding_id": "x", "plain_summary": "A general description.", "why_it_matters": "It sets context."}
    assert parse_interpretations(json.dumps([ok]), {"x"})
    for money in ("It is worth $1,200 a year.", "Worth about 4000 USD.", "Several dollars."):
        with pytest.raises(SchemaValidationError, match="currency"):
            parse_interpretations(json.dumps([{**ok, "plain_summary": money}]), {"x"})


def test_no_row_is_left_and_the_three_that_were_took_the_owners_decisions_of_2026_11_27():
    """The table is complete (D15 left three rows; the author decided each on 2026-11-27, as recommended): the executive summary is
    not written by a model (by design: the front page states it from the engine's numbers), the cross-category synthesis is owned by
    the global synthesis (its structured observations are the same job, in a form that can be checked), and novel variants get no
    model prose (by design: the engine's fixed text states the method and its limit). The default does not change with this: the
    gate's third condition, a fit default model, still decides that."""
    from interpret.run import BY_DESIGN, OWNED_BY, parity_remaining
    assert parity_remaining() == []
    assert LEGACY_PARITY["executive summary"][1] == "by design" and "executive summary" in BY_DESIGN
    assert LEGACY_PARITY["module note: novel-variants"][1] == "by design" and "module note: novel-variants" in BY_DESIGN
    assert LEGACY_PARITY["cross-category synthesis"][1] == "owned" and OWNED_BY["cross-category synthesis"][0] == "global_synthesis"


def test_the_cross_category_synthesis_and_the_global_synthesis_have_the_same_purpose():
    """Owned by the global synthesis means the same job: the legacy cross-category text is about compounding interactions across
    categories, and the batched synthesis's observations include the interaction between phenotypes and the overlap of interpretations
    across sections, each tied to finding ids and checked against the sections it names."""
    from interpret.legacy import categories as legacy
    from interpret.synthesis import CrossSectionKind
    text = Path(legacy.__file__).read_text(encoding="utf-8")
    assert "how findings from DIFFERENT domains COMPOUND or INTERACT" in text, "the legacy prompt's purpose"
    kinds = {k.value for k in CrossSectionKind}
    assert {"phenotype_interaction", "overlapping_interpretation", "one_variant_multiple_contexts"} <= kinds


def test_every_phrasing_the_batched_prompt_forbids_is_flagged_as_an_absence_claim():
    """The prompt's own list of what a model must never write (`interpret.transport.INSTRUCTIONS`) is the checker's floor:
    a phrasing the prompt names and the checker misses is a hole in the second line of defense. The phrases are read from
    the prompt, so one added there fails here until the checker catches it."""
    import re

    from interpret.transport import INSTRUCTIONS
    from interpret.truth_envelope import _ABSENCE_CLAIM, TruthEnvelope, _claims, validate
    block = INSTRUCTIONS.split("any of:", 1)[1].split("Absence of a called variant", 1)[0]
    phrases = re.findall(r'"([^"]+)"', block)
    assert len(phrases) == 8, phrases
    sentence = {"no other risk alleles were found": "No other risk alleles were found in this panel.",
                "no variants detected": "No variants detected.", "normal result": "This is a normal result.",
                "negative screen": "This is a negative screen.", "nothing else was identified": "Nothing else was identified.",
                "clear of": "You are clear of this condition.", "not a carrier": "You are not a carrier.",
                "screened negative": "You screened negative for this."}
    assert set(sentence) == set(phrases), "a phrase was added to or removed from the prompt: add its sentence here"
    for phrase, text in sentence.items():
        assert _claims(text, _ABSENCE_CLAIM), phrase
        env = TruthEnvelope(canonical_finding_id="f", may_assert_absence=False)
        assert any("asserts absence" in p for p in validate(env, {"plain_summary": text})), phrase


def test_the_narrative_is_not_produced_when_batched_owns_interpretation():
    source = DOCUMENTS.read_text(encoding="utf-8")
    assert re.search(r"if args\.narrative and not args\.no_ai and batched_interpretation_enabled\(\):", source)
    assert LEGACY_PARITY["narrative report"][1] == "by design"


def test_the_docstring_table_lists_every_row_with_its_coverage():
    doc = ast.get_docstring(ast.parse(RUN.read_text(encoding="utf-8"))) or ""
    lines = [ln.strip() for ln in doc.splitlines()]
    for label, (reads, cov, _instead) in LEGACY_PARITY.items():
        line = next((ln for ln in lines if ln.startswith(label + " ")), None)
        assert line is not None, f"the docstring table has no row for {label}"
        listed = ", ".join(reads)
        assert listed in line, f"{label}: the docstring row does not list {listed}"
        assert re.search(rf"\b{cov}\b", line.split(listed, 1)[1]), f"{label}: the docstring row does not say {cov}"
