# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Production integration: flag, parity, resume, failure semantics, scale.

Everything here runs through `interpret.run.run_batched_interpretation` --
the same function `pipeline.py` calls behind the flag -- rather than through
the engine primitives, so the wiring itself is under test.

Fixtures are generated deterministically in-process. No personal genome, no
bloodwork, no VCF, no DeepVariant, and no local model: the model call is
injected.

THE GOVERNING INVARIANT, asserted in most of these tests:

    expected (section, finding) pairs
      == interpreted + failed + unsupported + explicitly excluded

with zero silent loss.
"""
from __future__ import annotations

import json

import pytest

from interpret.run import (FLAG_ENV, batched_interpretation_enabled,
                           run_batched_interpretation)
from tools.dev.pipeline_source import run_source


# ── fixtures ──────────────────────────────────────────────────────────────
def high_significance_tier1(n: int) -> list[dict]:
    """n HIGH-significance variants across genes.

    n > 20 is the interesting case: the legacy context builder slices
    `high[:20]`.
    """
    return [{"rsid": f"rs{100000 + i}", "gene": f"GENE{i // 2}",
             "variant_name": f"p.X{i}Y", "category": "cardiometabolic",
             "my_genotype": "A/G", "risk_copies": 1, "significance": "high",
             "summary": f"Synthetic high-significance finding {i}."}
            for i in range(n)]


def good_model(batch):
    from interpret.work_ids import WorkIdMap as _W
    _w = _W(batch.finding_ids)
    return json.dumps([{"finding_id": _w.to_work(f),
                        "plain_summary": "A plain summary.",
                        "why_it_matters": "It could matter here."}
                       for f in batch.finding_ids]), None


def dead_model(batch):
    raise RuntimeError("model server is down")


def coverage_of(result) -> dict:
    return result["coverage"]


def assert_invariant(result) -> None:
    """expected == interpreted + failed + unsupported + excluded."""
    c = coverage_of(result)
    assert c["accounted_for"] == c["candidates"], c
    assert c["unaccounted"] == 0, c


# ── 1. the feature flag ───────────────────────────────────────────────────
def test_the_flag_defaults_to_the_legacy_path(monkeypatch):
    """Legacy stays default until parity is demonstrated."""
    monkeypatch.delenv(FLAG_ENV, raising=False)
    assert batched_interpretation_enabled() is False


@pytest.mark.parametrize("value,expected",
                         [("1", True), ("true", True), ("YES", True),
                          ("on", True), ("0", False), ("off", False),
                          ("", False), ("maybe", False)])
def test_the_flag_is_opt_in_only(monkeypatch, value, expected):
    monkeypatch.setenv(FLAG_ENV, value)
    assert batched_interpretation_enabled() is expected


def test_the_flag_gates_the_ai_that_actually_reaches_the_report():
    """THE TEST THAT WAS GREEN AND BLIND.

    Its previous version asserted the SHAPE of the narrative gate -- and
    passed -- while the AI that actually renders into report.html was
    produced earlier, under a bare `if not args.no_ai:` with no reference to
    the flag at all. So with the flag ON, both interpretation paths ran: the
    batched engine wrote a run directory nobody read, and the legacy path
    still rendered its `*AI analysis unavailable: ...*` placeholders into the
    report a reader sees.

    The lesson is the assertion target: gate the SINK, not the gate.
    """
    src = run_source()

    # the three legacy producers whose output reaches report.html
    for producer in ("tier2_analysis(", "cross_category_synthesis(",
                     "ai_interpret_modules("):
        assert producer in src, producer

    # they must sit under a branch that consults the flag
    legacy_gate = "if not args.no_ai and batched_interpretation_enabled():"
    assert legacy_gate in src, (
        "the legacy tier-2 AI block is not gated on the flag, so both "
        "interpretation paths would run and the legacy prose would ship")
    head, tail = src.split(legacy_gate, 1)
    assert "\n    elif not args.no_ai:" in tail, (
        "the legacy branch must be the elif of the flag gate")

    # every AI PRODUCER must sit after the gated elif, not before it.
    # (`if not args.no_ai:` also guards the failed-categories writer, which
    # is bookkeeping rather than interpretation, so the assertion is on
    # producer position rather than on the bare gate.)
    elif_at = src.index("\n    elif not args.no_ai:")
    for producer in ("tier2_analysis(", "cross_category_synthesis(",
                     "ai_interpret_modules("):
        call_at = src.index(producer, elif_at)
        assert call_at > elif_at, (
            f"{producer} is reachable without consulting the flag")

    # the narrative artifact stays gated too, and on the same three
    # conditions -- with --no-ai set, no batched run happened either, so
    # that case must fall through to the branch that says why
    narrative_gate = ("if args.narrative and not args.no_ai and "
                      "batched_interpretation_enabled():")
    assert narrative_gate in src, "the narrative gate lost a condition"
    assert "\n    elif args.narrative:" in src.split(narrative_gate, 1)[1]

    # and the batched fragment reaches the report BEFORE it is written
    # The anchor is the emission boundary's writer, not a bare `open`:
    # every production artifact writer was routed through
    # core/artifact_emission.py, and this ordering check moved with it.
    report_write = "emit_text(output_path, html,"
    assert report_write in src, (
        "the main report emission moved again; re-anchor this ordering "
        "check on the call that actually writes the report")
    assert src.index("render_batched_sections(interp_result)") < \
        src.index(report_write)


def test_placeholder_prose_cannot_come_from_the_batched_path():
    """The four `*...unavailable*` sites live in interpret/legacy/ (moved from
    analyze.py), on the legacy path. None may exist in the batched engine's own
    modules, which are the files directly in interpret/."""
    import pathlib
    for p in pathlib.Path("interpret").glob("*.py"):
        src = p.read_text()
        # docstrings cite these strings deliberately, as the defect being
        # replaced; what matters is that none is ever RETURNED as content
        for line in src.splitlines():
            stripped = line.strip()
            if stripped.startswith(("#", '"', "'")) or "docstring" in stripped:
                continue
            assert "return f\"*AI" not in line, (p, line)
            assert "return f\"*Narrative" not in line, (p, line)
            assert "= f\"*Executive" not in line, (p, line)


def test_the_coverage_assertion_runs_in_production(tmp_path):
    """`verify()` had no production caller, so the one hard check in the
    system ran only in tests. It is now called by the production entry
    point, and its failure is recorded in the manifest rather than raised --
    an optional subsystem must not take an analysis down, but a run that
    cannot account for its candidates must say so in the artifact that
    outlives it.
    """
    import json as _json
    from pathlib import Path

    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=high_significance_tier1(6))
    assert result["coverage_error"] == ""
    assert result["complete"] is True
    man = _json.loads((Path(result["run_dir"]) / "manifest.json").read_text())
    assert "coverage_error" in man, (
        "the manifest must state whether the assertion passed")

    # and a phantom interpretation -- a finding never declared -- must make
    # the run report incomplete rather than balance the counters
    def phantom(batch):
        from interpret.work_ids import WorkIdMap as _W
        _w = _W(batch.finding_ids)
        rows = [{"finding_id": _w.to_work(f), "plain_summary": "s",
                 "why_it_matters": "w"}
                for f in batch.finding_ids]
        return _json.dumps(rows), None

    from interpret.runstore import CoverageError, CoverageLedger
    led = CoverageLedger()
    led.declare(["a"], section="s")
    led.mark_interpreted("ghost", "b1", section="s")
    with pytest.raises(CoverageError, match="never declared"):
        led.verify()


# ── 2. legacy vs batched parity, and the expected DIFFERENCE ─────────────
def test_legacy_silently_omits_findings_beyond_twenty(tmp_path):
    """THE COVERAGE PROOF the brief asks for.

    Compares canonical structured meaning, not prose. 25 high-significance
    findings go in. The legacy context builder emits 20 and discards 5 with
    no record of having done so; the batched path accounts for all 25.
    """
    from report.narrative import _build_context

    n = 25
    tier1 = high_significance_tier1(n)

    # LEGACY: how many findings actually reach the model?
    ctx = _build_context(
        tier1_results=tier1, apoe_genotype=None, y_result=None,
        mt_result=None, pgx_result=None, prs_result=None,
        interactions_result=None, carrier_result=None, traits_result=None,
        wellness_result=None, ancestry_result=None, hla_result=None,
        roh_result=None, phewas_result=None, mr_result=None,
        genetic_age_result=None, counseling_result=None)
    legacy_shown = sum(1 for r in tier1
                       if f"{r['gene']} {r['variant_name']}" in ctx)
    legacy_omitted = n - legacy_shown

    # BATCHED: every finding is accounted for
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=tier1)
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")

    assert legacy_omitted > 0, (
        "fixture must exceed the legacy cap to prove anything")
    assert legacy_shown == 20, (
        f"legacy showed {legacy_shown}; the high[:20] slice is the defect "
        f"under test")
    assert clinical["expected_pairs"] == n
    assert clinical["interpreted"] == n
    assert clinical["missing"] == 0
    assert_invariant(result)


def test_section_membership_and_identity_are_preserved(tmp_path):
    """Parity on canonical structured meaning: identity and section
    membership, not wording."""
    tier1 = high_significance_tier1(6)
    pgx = {"per_gene": {"CYP2C19": {"phenotype": "intermediate",
                                    "variant_calls": [
                                        {"rsid": "rs4244285",
                                         "star_allele": "*2", "dosage": 1}]}}}
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=tier1, pgx_result=pgx)
    sections = {s["section_id"]: s for s in result["summaries"]}
    assert sections["clinical_variants"]["expected_pairs"] == 6
    assert sections["pharmacogenomics"]["expected_pairs"] == 1
    # identity follows the repo's prefixes, not display text
    assert sections["pharmacogenomics"]["headline_finding_ids"] == ["pgx:CYP2C19"]
    assert all(f.startswith("small:")
               for f in sections["clinical_variants"]["headline_finding_ids"])
    assert_invariant(result)


def test_unsupported_modalities_are_reported_not_omitted(tmp_path):
    """A section with no production producer must appear as UNSUPPORTED with
    its findings accounted for -- never as an absent section, which a reader
    would read as a negative."""
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=high_significance_tier1(2))
    by_id = {s["section_id"]: s for s in result["summaries"]}
    for sid in ("structural_variants", "repeat_expansions", "mitochondrial"):
        assert by_id[sid]["status"] == "unsupported", sid
        assert by_id[sid]["unsupported"] == by_id[sid]["expected_pairs"] > 0
        assert by_id[sid]["may_report_absence"] is False, sid
    # all six declared-but-uncalled repeat loci are named
    assert by_id["repeat_expansions"]["expected_pairs"] == 6
    assert_invariant(result)


# ── 3. resume ─────────────────────────────────────────────────────────────
def test_a_terminated_run_resumes_and_does_not_duplicate(tmp_path):
    """Completed compatible batches are reused, unfinished batches continue,
    and no duplicate interpretation is introduced."""
    from interpret.budget import TokenBudget
    # a small budget so 60 findings really do span several batches; with the
    # production budget they fit in one and there is nothing to resume
    budget = TokenBudget(context_tokens=4096, fraction=0.55,
                         reserved_output_tokens=300,
                         reserved_instruction_tokens=200)
    tier1 = high_significance_tier1(60)
    calls = {"n": 0}

    def dies_partway(batch):
        calls["n"] += 1
        if calls["n"] > 2:
            raise KeyboardInterrupt("process terminated")
        return good_model(batch)

    with pytest.raises(KeyboardInterrupt):
        run_batched_interpretation(
            output_dir=tmp_path, model="test-model", call=dies_partway,
            run_id="run-fixed-001", budget=budget, tier1_results=tier1)

    # same run id, same model: resume
    calls2 = {"n": 0}

    def counting(batch):
        calls2["n"] += 1
        return good_model(batch)

    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=counting,
        run_id="run-fixed-001", budget=budget, tier1_results=tier1)

    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    assert clinical["missing"] == 0
    assert clinical["interpreted"] == 60
    assert clinical["batches_expected"] > 2, "need >2 batches to prove reuse"
    assert calls2["n"] < clinical["batches_expected"], (
        "resume must skip the batches already checkpointed")
    # no duplicates: interpreted count equals distinct expected pairs
    assert clinical["interpreted"] == clinical["expected_pairs"]
    assert not [i for i in clinical["issues"]
                if i["code"] == "duplicate_interpretation"]
    assert_invariant(result)


def test_an_incompatible_model_invalidates_checkpoints(tmp_path):
    """Mixing two interpreters' output in one report would be invisible."""
    from interpret.budget import TokenBudget
    budget = TokenBudget(context_tokens=4096, fraction=0.55,
                         reserved_output_tokens=300,
                         reserved_instruction_tokens=200)
    tier1 = high_significance_tier1(40)
    run_batched_interpretation(
        output_dir=tmp_path, model="model-a", call=good_model,
        run_id="run-fixed-002", budget=budget, tier1_results=tier1)

    calls = {"n": 0}

    def counting(batch):
        calls["n"] += 1
        return good_model(batch)

    result = run_batched_interpretation(
        output_dir=tmp_path, model="model-b", call=counting,
        run_id="run-fixed-002", budget=budget, tier1_results=tier1)
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    # every planned batch across all sections must re-run; compare against
    # the run-wide plan rather than one section's
    planned = sum(s["batches_expected"] for s in result["summaries"])
    assert calls["n"] == planned, (
        "a different model must re-run every batch, not reuse checkpoints")
    assert clinical["stale_checkpoints"] == 0, (
        "a model change is a compatibility mismatch, not a stale membership")
    assert_invariant(result)


# ── 4. failure semantics ──────────────────────────────────────────────────
def test_a_dead_model_yields_failed_state_not_prose(tmp_path):
    """No `*AI analysis unavailable*` may masquerade as an interpretation.

    The system-of-record error state is structural: INTERPRETATION_FAILED
    with error metadata. Rendering it for a human is a later, separate
    decision.
    """
    tier1 = high_significance_tier1(10)
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=dead_model,
        tier1_results=tier1)

    c = coverage_of(result)
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    assert clinical["failed"] == 10, "every clinical finding must be failed"
    assert c["interpreted"] == 0
    assert_invariant(result)          # failures still account for findings

    blob = json.dumps(result, default=str)
    for prose in ("*AI analysis unavailable", "*Narrative generation failed",
                  "*AI analysis timed out"):
        assert prose not in blob, f"failure leaked as prose: {prose}"
    assert "model server is down" in blob, (
        "the error must be retained as metadata")


def test_one_failed_batch_does_not_kill_the_run(tmp_path):
    """A single poisoned finding must cost only itself."""
    tier1 = high_significance_tier1(30)
    # identity now includes the variant name, because an rsID is not an
    # identity (two BRCA1 founder mutations share rs80357906)
    poison = "small:GENE0:rs100000:p.X0Y"

    def picky(batch):
        if poison in batch.finding_ids:
            raise RuntimeError("model refused this batch")
        return good_model(batch)

    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=picky,
        tier1_results=tier1)
    c = coverage_of(result)
    assert c["interpretation_failed"] >= 1
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    assert clinical["interpreted"] >= 25, (
        "the rest of the run must complete around a failure")
    assert_invariant(result)


def test_a_missing_model_call_is_recorded_not_silently_skipped(tmp_path):
    """No transport configured is still a terminal state per finding."""
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=None,
        tier1_results=high_significance_tier1(8))
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    assert clinical["failed"] == 8
    assert_invariant(result)


# ── 5. reconciliation and synthesis ──────────────────────────────────────
def test_reconciliation_is_written_and_states_completeness(tmp_path):
    from pathlib import Path
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=high_significance_tier1(12))
    p = Path(result["run_dir"]) / "reconciliation.json"
    on_disk = json.loads(p.read_text())
    assert on_disk["missing"] == 0
    assert on_disk["complete"] is True
    assert on_disk["expected_pairs"] == result["coverage"]["candidates"]


def test_synthesis_consumes_summaries_and_refuses_invented_evidence(tmp_path):
    """Global synthesis reasons across sections and may not invent a
    finding id, author economics or rewrite deterministic fields."""
    from interpret.synthesis import parse_synthesis
    from interpret.schema import SchemaValidationError

    known_f, known_s = {"pgx:CYP2C19"}, {"pharmacogenomics"}
    ok = json.dumps([{"kind": "one_variant_multiple_contexts",
                      "section_ids": ["pharmacogenomics"],
                      "finding_ids": ["pgx:CYP2C19"], "note": "Same gene."}])
    assert len(parse_synthesis(ok, known_f, known_s)) == 1

    invented = json.dumps([{"kind": "gene_level_state",
                            "section_ids": ["pharmacogenomics"],
                            "finding_ids": ["pgx:MADE_UP"], "note": "x"}])
    with pytest.raises(SchemaValidationError, match="invent evidence"):
        parse_synthesis(invented, known_f, known_s)

    money = json.dumps([{"kind": "route_ownership",
                         "section_ids": ["pharmacogenomics"],
                         "finding_ids": [], "note": "Worth $500."}])
    with pytest.raises(SchemaValidationError, match="money"):
        parse_synthesis(money, known_f, known_s)

    det = json.dumps([{"kind": "route_ownership", "genotype": "A/A",
                       "section_ids": [], "finding_ids": [], "note": "x"}])
    with pytest.raises(SchemaValidationError, match="deterministic"):
        parse_synthesis(det, known_f, known_s)


def test_synthesis_degrades_to_a_deterministic_floor(tmp_path):
    """A failed synthesis must not block the run or emit prose as a result;
    the cross-section facts that are arithmetic remain available."""
    from interpret.synthesis import run_global_synthesis
    from interpret.reconcile import (SectionInterpretationSummary,
                                     SectionStatus)

    shared = "small:GBA:rs76763715"
    summaries = [
        SectionInterpretationSummary(
            "carrier_reproductive", SectionStatus.COMPLETE,
            headline_finding_ids=(shared,)),
        SectionInterpretationSummary(
            "risk_susceptibility", SectionStatus.COMPLETE,
            headline_finding_ids=(shared,)),
    ]

    def broken(prompt):
        raise RuntimeError("synthesis model down")

    out = run_global_synthesis(summaries, {shared}, call=broken)
    assert out["status"] == "failed"
    assert "synthesis model down" in out["error"]
    assert out["model_observations"] == []
    # the one-variant-two-contexts fact survives without a model
    assert len(out["deterministic_observations"]) == 1
    assert out["deterministic_observations"][0]["finding_ids"] == [shared]


# ── 6. context-size invariant ────────────────────────────────────────────
def test_the_engine_does_not_introduce_a_second_context_size():
    """One num_ctx for every call. Changing it between calls forces a model
    reload, which intermittently OOMs a large model on this hardware
    (analyze.py:635-640)."""
    from interpret.budget import default_context_tokens
    from analyze import AI_NUM_CTX
    assert default_context_tokens() == AI_NUM_CTX
    import re
    src = open("interpret/transport.py").read()
    assigns = re.findall(r'num_ctx\s*[=:]', src)
    assert not assigns, (
        f"transport must not set its own num_ctx: {assigns}")


# ── 7. scale, through the production entry point ─────────────────────────
@pytest.mark.parametrize("n", [5, 200, 5000])
def test_scale_through_the_production_entry_point(tmp_path, n):
    """missing == 0 and no request over budget, at every scale."""
    from interpret.budget import TokenBudget
    budget = TokenBudget()
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        budget=budget, tier1_results=high_significance_tier1(n))
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    assert clinical["expected_pairs"] == n
    assert clinical["missing"] == 0
    assert_invariant(result)
    m = result["manifest"]
    assert m["batches"]["max_estimated_tokens"] <= budget.usable_input_tokens
    assert m["coverage"]["complete"] is True


# ── 8. the PGx nesting invariant ─────────────────────────────────────────
def test_a_pgx_gene_is_one_finding_with_its_calls_nested():
    """The protection for the star-allele case is STRUCTURAL, not a check.

    `_check_group_integrity` in reconcile.py only fires on units carrying two
    or more finding ids, so it is a NO-OP for pharmacogenomics -- and that is
    correct, because `units_from_pgx` emits ONE finding id per gene with
    every variant call nested inside the payload. The gene is atomic at the
    finding level, which is a stronger guarantee than any post-hoc check.

    This test exists because that guarantee is invisible: if extraction were
    ever changed to emit one finding per variant call, the group check would
    become load-bearing and nothing else would notice. Splitting rs1065852
    (*10) from its `subsumed_by` parent rs3892097 (*4) double-subtracts 0.5
    and turns a CPIC intermediate metabolizer into a reported POOR
    metabolizer -- a wrong phenotype, not a missing one.
    """
    from interpret.candidates import units_from_pgx

    pgx = {"per_gene": {"CYP2D6": {
        "phenotype": "intermediate", "activity_score": 0.25,
        "variant_calls": [
            {"rsid": "rs3892097", "star_allele": "*4", "dosage": 1,
             "effective_dosage": 1},
            {"rsid": "rs1065852", "star_allele": "*10", "dosage": 2,
             "effective_dosage": 1, "subsumed_by": "rs3892097"}]}}}
    units = units_from_pgx(pgx)

    assert len(units) == 1, "one unit per gene"
    u = units[0]
    assert u.finding_ids == ("pgx:CYP2D6",), (
        "a PGx gene must be ONE finding; per-variant finding ids would make "
        "the diplotype splittable")
    # every call, and the subsumption link, travel inside that one unit
    for token in ("rs3892097", "rs1065852", "subsumed_by=rs3892097",
                  "dosage=2", "effective_dosage=1"):
        assert token in u.payload, f"{token} missing from the gene payload"
    assert "activity_score=0.25" in u.payload


def test_two_pgx_genes_never_share_a_unit():
    """Separate genes are separate decisions; only their internals are
    inseparable."""
    from interpret.candidates import units_from_pgx

    pgx = {"per_gene": {
        "CYP2D6": {"phenotype": "intermediate", "variant_calls": []},
        "CYP2C19": {"phenotype": "poor", "variant_calls": []}}}
    units = units_from_pgx(pgx)
    assert {u.finding_ids for u in units} == {("pgx:CYP2D6",),
                                             ("pgx:CYP2C19",)}


# ── 9. the fourth terminal state, in production ──────────────────────────
def test_a_superseded_compound_contributor_is_excluded_not_interpreted(tmp_path):
    """EXCLUDED must be reachable in production, not decorative.

    `resolve_sample` marks a compound's contributing alleles `superseded_by`
    the compound state precisely so one condition is not valued twice while
    also being mislabeled: HbS and HbC together are HbSC DISEASE -- one
    condition needing one pathway, not two carrier findings.

    So the contributors' DATA stays in the gene's payload (the compound is
    unreadable without it) while their finding ids are accounted for as
    EXCLUDED with a reason. Interpreting them separately is the clinical
    inversion; dropping them silently is the coverage failure. Neither is
    acceptable, which is why there is a fourth state.
    """
    carrier = {"carriers": [
        {"gene": "HBB", "canonical_id": "HBB:p.E6V", "variant": "HbS",
         "condition": "sickle cell trait",
         "superseded_by": "HBB:compound:HbSC"},
        {"gene": "HBB", "canonical_id": "HBB:p.E6K", "variant": "HbC",
         "condition": "HbC trait", "superseded_by": "HBB:compound:HbSC"},
        {"gene": "HBB", "canonical_id": "HBB:compound:HbSC",
         "variant": "HbS/HbC", "condition": "HbSC disease",
         "state": "compound"},
    ]}
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        carrier_result=carrier)

    assert_invariant(result)
    section = next(s for s in result["summaries"]
                   if s["section_id"] == "carrier_reproductive")
    assert section["interpreted"] == 1, (
        "only the compound state is a finding to interpret")
    assert section["excluded"] == 2
    assert section["missing"] == 0
    assert section["status"] == "complete"

    # the exclusion carries its reason, and the contributors' data is still
    # present as context for the compound
    from interpret.candidates import units_from_carrier
    unit = units_from_carrier(carrier)[0]
    assert len(unit.excluded_finding_ids) == 2
    for fid, reason in unit.excluded_finding_ids:
        assert "compound" in reason and "twice" in reason, reason
    assert "HbS" in unit.payload and "HbC" in unit.payload


def test_an_exclusion_without_a_reason_is_refused():
    """An unexplained exclusion is a silent omission with better manners."""
    from interpret.runstore import CoverageLedger
    c = CoverageLedger()
    c.declare(["x"], section="s")
    with pytest.raises(ValueError, match="requires a reason"):
        c.mark_excluded("x", "", section="s")
    with pytest.raises(ValueError):
        c.mark_excluded("x", "   ", section="s")


# ── 10. defects found by independent genomics review ─────────────────────
def test_two_variants_sharing_one_rsid_get_distinct_ids():
    """An rsID is not an identity, and this is not hypothetical.

    `risk/carrier.py` lists rs80357906 TWICE, for two different BRCA1
    founder mutations: 185delAG (Ashkenazi) and 5382insC (Slavic). Keyed on
    the rsID they collapsed to one finding id, and because the coverage
    ledger holds candidates in a SET, the denominator silently lost one --
    the exact class of loss the ledger exists to expose, arriving through
    the ledger's own front door.
    """
    from interpret.candidates import _canonical_id

    a = {"rsid": "rs80357906", "variant": "185delAG (AJ founder)"}
    b = {"rsid": "rs80357906", "variant": "5382insC (Slavic founder)"}
    ida, idb = _canonical_id(a, "BRCA1"), _canonical_id(b, "BRCA1")
    assert ida != idb, "two founder mutations must not share a finding id"
    assert "185delAG" in ida and "5382insC" in idb
    # a canonical key, however spelled, wins over the rsID
    for key in ("canonical_variant_id", "canonical_key", "canonical_id"):
        assert _canonical_id({key: "BRCA1:c.68_69delAG",
                              "rsid": "rs80357906"}, "BRCA1") \
            == "small:BRCA1:c.68_69delAG"


def test_duplicate_finding_ids_are_refused_not_silently_merged():
    """A run that cannot count its candidates must not proceed."""
    from interpret.candidates import DuplicateFindingId, extract_all

    # SAME id, DIFFERENT variant: the BRCA1 founder hazard arriving via an
    # explicit canonical id. Must raise, never collapse.
    collision = {"carriers": [
        {"gene": "X", "canonical_id": "X:same", "variant": "a",
         "disease": "d"},
        {"gene": "X", "canonical_id": "X:same", "variant": "b",
         "disease": "d"}]}
    with pytest.raises(DuplicateFindingId, match="not an identity"):
        extract_all(carrier_result=collision)

    # SAME id, SAME variant: one finding written twice upstream. Collapsed,
    # counted, and it must NOT block the run.
    from interpret.candidates import _dedupe
    same = [{"gene": "HFE", "rsid": "rs1799945", "variant": "H63D",
             "disease": "Hereditary Hemochromatosis (mild variant)"},
            {"gene": "HFE", "rsid": "rs1799945", "variant": "H63D",
             "disease": "Hereditary Hemochromatosis (mild)"}]
    kept, dropped, merged = _dedupe(same, lambda r: r["gene"])
    assert len(kept) == 1 and dropped == 1 and not merged

    # A DECLARED ALTERNATE REPRESENTATION is the third case, and it is only
    # merged when the second row reached NO VERDICT. CFTR F508del is
    # emitted twice with one canonical key -- the second always UNRESOLVED
    # -- and appending the not-assessed rows after deduping only the
    # interpretable ones made `extract_all` raise for every F508del
    # carrier: it failed for the patient who HAS the finding.
    alt = {"carriers": [
        {"gene": "CFTR", "rsid": "rs113993960", "variant": "F508del",
         "canonical_variant_id": "CFTR:p.F508del", "disease": "CF",
         "clinical_state": "recessive_carrier"}],
        "unresolved": [
        {"gene": "CFTR", "rsid": "rs121909001",
         "variant": "F508del (alternate representation)",
         "canonical_variant_id": "CFTR:p.F508del", "disease": "CF",
         "reason": "allele_unresolved"}]}
    unit = extract_all(carrier_result=alt)["carrier_reproductive"][0]
    assert unit.finding_ids == ("small:CFTR:p.F508del",), (
        "one variant declared two ways is ONE finding, and the "
        "interpretable representation is the one that survives")
    # merging must not become a silent loss: the alternate's identity and
    # the reason it went unresolved still reach the model
    assert "alternate representation" in unit.payload
    assert "allele_unresolved" in unit.payload

    # ...and merging must NOT be extended to two rows that both assert a
    # clinical state under one key. That is the BRCA1 founder hazard, and
    # it must stay a raise rather than becoming a quiet collapse.
    two_verdicts = {"carriers": [
        {"gene": "BRCA1", "rsid": "rs80357906", "variant": "185delAG",
         "canonical_variant_id": "BRCA1:founder", "disease": "HBOC"},
        {"gene": "BRCA1", "rsid": "rs80357906", "variant": "5382insC",
         "canonical_variant_id": "BRCA1:founder", "disease": "HBOC"}]}
    with pytest.raises(DuplicateFindingId, match="not an identity"):
        extract_all(carrier_result=two_verdicts)


def test_the_real_carrier_panel_produces_no_duplicate_ids():
    """Run the guard against the ACTUAL production panel, not a fixture."""
    from risk.carrier import CARRIER_VARIANTS
    from interpret.candidates import extract_all

    rows = [{"gene": v["gene"], "rsid": v["rsid"],
             "variant": v.get("variant"), "disease": v.get("disease")}
            for v in CARRIER_VARIANTS]
    out = extract_all(carrier_result={"carriers": rows})   # must not raise
    ids = [f for u in out["carrier_reproductive"] for f in u.finding_ids]
    assert len(ids) == len(set(ids)), "duplicate finding ids in the real panel"
    excluded = [f for u in out["carrier_reproductive"]
                for f, _ in u.excluded_finding_ids]

    # Two rows do not become interpretable findings, both deliberately:
    #
    #   1. HFE H63D / rs1799945 is declared TWICE, differing only in disease
    #      wording -- "(mild variant)" versus "(mild)". One finding, two
    #      rows, so one is collapsed.
    #   2. rs763035 is carried as an "HLA-B*57:01 (proxy)" but is not a tag
    #      for that allele, so it is excluded with a reason rather than
    #      interpreted in a section that may state an absence.
    assert sum(1 for i in ids if "rs1799945" in i) == 1, "HFE not collapsed"
    assert any("rs763035" in f for f in excluded), "invalid proxy not excluded"
    assert not any("rs763035" in f for f in ids), (
        "the invalid proxy must not be interpretable")
    # WAS `len(rows) - 1`. The -1 collapsed a duplicate rs80357906 row that
    # registered one rsID as two BRCA1 variants; removing the mislabelled row
    # means every panel row now maps to exactly one id or one exclusion.
    assert len(ids) + len(excluded) == len(rows), (
        f"{len(rows)} rows -> {len(ids)} interpretable + {len(excluded)} "
        f"excluded, after collapsing one duplicate declaration")


def test_every_carrier_bucket_is_extracted(tmp_path):
    """`affected` is the most severe state in the panel and was dropped;
    `compound_states` carries the six named compound genotypes."""
    from interpret.candidates import units_from_carrier

    cr = {
        "affected": [{"gene": "HFE", "rsid": "rs1800562", "variant": "C282Y",
                      "disease": "hemochromatosis"}],
        "carriers": [{"gene": "CFTR", "rsid": "rs113993960",
                      "variant": "F508del", "disease": "cystic fibrosis"}],
        "compound_states": [{"gene": "HBB", "canonical_id": "HBB:HbSC",
                             "variant": "HbS/HbC", "disease": "HbSC disease"}],
        "unresolved": [{"gene": "MEFV", "rsid": "rs61752717",
                        "variant": "M694V", "disease": "FMF"}],
        "untestable": [{"gene": "SMN1", "rsid": "rs1", "variant": "del",
                        "disease": "SMA"}],
    }
    units = units_from_carrier(cr)
    genes = {u.unit_id.split(":", 1)[1] for u in units}
    assert {"HFE", "CFTR", "HBB", "MEFV", "SMN1"} <= genes
    # unresolved / untestable are accounted for, never interpreted
    excluded = {f for u in units for f, _ in u.excluded_finding_ids}
    assert any("MEFV" in f for f in excluded)
    assert any("SMN1" in f for f in excluded)
    for _f, reason in [e for u in units for e in u.excluded_finding_ids]:
        assert "not assessed" in reason or "compound" in reason \
            or "validated tag" in reason, reason


def test_the_disease_name_reaches_the_model():
    """50 of 50 panel rows carry `disease`; none carries `condition`, so the
    previous read was dead and carrier variants were interpreted with no
    disease name at all."""
    from interpret.candidates import units_from_carrier

    u = units_from_carrier({"carriers": [
        {"gene": "CFTR", "rsid": "rs113993960", "variant": "F508del",
         "disease": "cystic fibrosis"}]})[0]
    assert "cystic fibrosis" in u.payload


def test_an_untypeable_hla_allele_says_so(tmp_path):
    """HLA-A*31:01 and HLA-B*15:02 have no tag at all. The section may not
    state an absence, so it must not hand the model an empty payload -- an
    untypeable allele would be indistinguishable from a negative one, and
    B*15:02 carries carbamazepine SJS/TEN risk."""
    from interpret.candidates import units_from_hla

    u = units_from_hla({"alleles": [
        {"allele": "HLA-B*15:02", "status": "no_tag_available",
         "clinical": "carbamazepine SJS/TEN"}]})[0]
    assert "NOT TYPEABLE" in u.payload
    assert "no absence may be inferred" in u.payload
    # capability is joined in, since analyze_hla does not carry it
    tagged = units_from_hla({"alleles": [
        {"allele": "HLA-B*57:01", "status": "called", "dosage": 1,
         "called_tags": ["rs2395029"]}]})[0]
    assert "tag_proxy" in tagged.payload
    assert "abacavir" in tagged.payload
    assert "negative tag is not a negative type" in tagged.payload


def test_the_invalid_hla_proxy_is_excluded_from_the_carrier_section():
    """rs763035 is carried in the carrier panel as an HLA-B*57:01 "proxy",
    but it is not a tag for that allele -- ~1 Mb away, no dbSNP risk
    annotation. That section MAY state an absence, so letting it through
    would permit "not a carrier" about a fatal drug contraindication."""
    from interpret.candidates import units_from_carrier

    u = units_from_carrier({"carriers": [
        {"gene": "HLA-B*57:01 (proxy)", "rsid": "rs763035",
         "variant": "B*57:01 tag", "disease": "abacavir hypersensitivity"}]})[0]
    assert u.finding_ids == (), "the invalid proxy must not be interpretable"
    assert len(u.excluded_finding_ids) == 1
    _fid, reason = u.excluded_finding_ids[0]
    assert "not a validated tag" in reason
    assert "rs2395029" in reason


def test_a_supported_section_with_no_candidates_still_appears(tmp_path):
    """A section that VANISHES is worse than one reporting zero: it leaves a
    reader to infer a negative from an absent heading."""
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=high_significance_tier1(2))
    present = {s["section_id"] for s in result["summaries"]}
    for sid in ("polygenic", "risk_susceptibility", "genome_phenotype",
                "carrier_reproductive", "hla"):
        assert sid in present, f"{sid} vanished from the run"
    # `other_review` is NOT in this list: it has no production producer and
    # is deliberately excluded rather than padded. See NO_PRODUCER_SECTIONS.
    from interpret.sections import NO_PRODUCER_SECTIONS
    assert "other_review" in NO_PRODUCER_SECTIONS
    assert "other_review" not in present
    assert_invariant(result)


def test_a_pgx_gene_missing_its_subsumption_parent_is_flagged():
    """Group-integrity reconciliation is a NO-OP for PGx -- a gene is one
    finding id, so the check that guards split groups never fires for the
    section whose failure mode motivated it. Payload integrity is checked at
    extraction instead: a missing `subsumed_by` parent means the activity
    score is WRONG rather than absent."""
    from interpret.candidates import units_from_pgx

    broken = {"per_gene": {"CYP2D6": {
        "phenotype": "poor", "activity_score": 0.0,
        "variant_calls": [{"rsid": "rs1065852", "star_allele": "*10",
                           "dosage": 2, "subsumed_by": "rs3892097"}]}}}
    u = units_from_pgx(broken)[0]
    assert "DATA INTEGRITY WARNING" in u.payload
    assert "rs3892097" in u.payload
    assert "wrong rather than merely" in u.payload

    intact = {"per_gene": {"CYP2D6": {
        "phenotype": "intermediate", "activity_score": 0.25,
        "variant_calls": [{"rsid": "rs3892097", "star_allele": "*4",
                           "dosage": 1},
                          {"rsid": "rs1065852", "star_allele": "*10",
                           "dosage": 2, "subsumed_by": "rs3892097"}]}}}
    assert "DATA INTEGRITY WARNING" not in units_from_pgx(intact)[0].payload


def test_the_deterministic_floor_sees_every_finding_not_a_sample(tmp_path):
    """`headline_finding_ids` was capped at 40, and
    `deterministic_cross_section_facts` iterates exactly that tuple -- so
    the one-variant-two-contexts derivation (the GBA case) could not see a
    finding past the cut. The prompt is capped; the derivation is not."""
    result = run_batched_interpretation(
        output_dir=tmp_path, model="test-model", call=good_model,
        tier1_results=high_significance_tier1(120))
    clinical = next(s for s in result["summaries"]
                    if s["section_id"] == "clinical_variants")
    assert len(clinical["headline_finding_ids"]) == 120, (
        "the summary must carry every finding for the deterministic pass")


# ── 11. content guards, against the evasions QA actually found ───────────
@pytest.mark.parametrize("text", [
    "$4000", "$ 4000", "$  4000", "4000 dollars", "USD 4000", "4,000 USD",
    "＄4000", "€4000", "£4000", "4000$", "USD4000", "four thousand dollars",
])
def test_every_currency_form_is_rejected(text):
    """Adversarial QA found 11 of 13 forms evading `\\$\\s?\\d` -- including
    two-space "$  4000" (because `\\s?` matches at most one) and fullwidth
    "＄". The economic engine is authoritative and reconciles to the cent;
    an unauditable amount in model prose reaches a reader looking exactly
    like a modeled one."""
    from interpret.schema import MONEY
    assert MONEY.search(text), text


def test_the_money_guard_does_not_fire_on_ordinary_prose():
    from interpret.schema import MONEY
    for ok in ("no money here", "a variant of uncertain significance",
               "4000 base pairs downstream", "iron absorption"):
        assert not MONEY.search(ok), ok


def test_currency_is_rejected_in_every_prose_field():
    """`caveats`, `what_could_change` and `when_it_becomes_useful` were
    unguarded while being carried straight into output."""
    from interpret.schema import (OPTIONAL_FIELDS, REQUIRED_FIELDS,
                                  SchemaValidationError, parse_interpretations)
    for field in [f for f in REQUIRED_FIELDS + OPTIONAL_FIELDS
                  if f != "finding_id"]:
        item = {"finding_id": "a", "plain_summary": "s",
                "why_it_matters": "w"}
        item[field] = "this is worth about $4,000"
        if field == "confidence":
            continue          # an enum, not prose
        with pytest.raises(SchemaValidationError, match="currency"):
            parse_interpretations(json.dumps([item]), ["a"])


@pytest.mark.parametrize("phrase", [
    "nothing was identified", "clear of Huntington disease",
    "the locus is absent", "no pathogenic variants were identified",
    "no mutations detected", "none were found", "no evidence of expansion",
    "you do not have this condition", "no increased risk",
    "reassuring: nothing here", "non-carrier", "not affected",
    "no significant findings", "screened negative", "wild type",
    "normal result", "no expansion was detected", "free of the variant",
    "unaffected",
])
def test_every_reassuring_phrasing_is_detected(phrase):
    """All 19 of these evaded the previous eight-literal substring list.
    One inserted word defeated it: "no pathogenic variants were identified"
    slipped past "no variants", and "no expansion was detected" past "no
    expansion detected"."""
    from interpret.reconcile import _ABSENCE
    assert _ABSENCE.search(phrase), phrase


def test_the_absence_guard_does_not_fire_on_a_real_finding():
    from interpret.reconcile import _ABSENCE
    for ok in ("This variant may raise iron absorption and warrants "
               "monitoring.",
               "Reduced enzyme activity increases toxicity risk at standard "
               "doses.",
               "Consider an alternative agent if this drug is prescribed."):
        assert not _ABSENCE.search(ok), ok


def test_absence_detection_runs_even_where_absence_is_permitted():
    """Detection always runs; capability sets only the SEVERITY.

    The previous version returned early for any section permitted to report
    an absence, switching the check off for four of the five
    finding-bearing sections -- including polygenic, whose own SectionSpec
    forbids exactly what the code then allowed.
    """
    from interpret.reconcile import (Severity, _check_absence_claims)
    from interpret.sections import Section, section_may_report_absence

    rows = [{"finding_id": "x", "plain_summary": "No variants were found.",
             "why_it_matters": "w"}]

    assert section_may_report_absence(Section.POLYGENIC) is True
    permitted = _check_absence_claims(Section.POLYGENIC, rows)
    assert permitted and permitted[0].severity is Severity.MEDIUM, (
        "a permitted section must still surface the claim for review")

    assert section_may_report_absence(Section.HLA) is False
    forbidden = _check_absence_claims(Section.HLA, rows)
    assert forbidden and forbidden[0].severity is Severity.CRITICAL
    assert forbidden[0].code == "unsupported_absence_claim"


def test_the_prose_fields_scanned_for_absence_are_all_of_them():
    """`what_could_change` and `when_it_becomes_useful` were never scanned."""
    from interpret.reconcile import _PROSE_FIELDS
    from interpret.schema import OPTIONAL_FIELDS, REQUIRED_FIELDS
    prose = {f for f in REQUIRED_FIELDS + OPTIONAL_FIELDS
             if f not in ("finding_id", "confidence")}
    assert prose <= set(_PROSE_FIELDS), prose - set(_PROSE_FIELDS)
