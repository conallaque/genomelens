# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The batched interpretation engine: coverage, recovery, resume.

Fixtures are generated deterministically in-process. No personal genome, no
bloodwork, no VCF, and no local model is contacted: the model call is
injected, which is the point of the ModelCall seam.

The acceptance signal here is deliberately NOT "the engine produced text".
The path this replaces produced a plausible HTML file on every run while
interpreting nothing at all. The signals are:

    every candidate reaches exactly one terminal state
    a crash mid-run resumes where it stopped
    an irreducible failure is retained, not dropped and not turned into prose
"""
from __future__ import annotations

import json

import pytest

from interpret.batching import (BatchStatus, InterpretationBatch,
                                InterpretationUnit, new_run_id, plan_batches,
                                split_batch)
from interpret.budget import EstimatorCalibration, TokenBudget, estimate_tokens
from interpret.engine import run_batch_with_recovery, run_section
from interpret.runstore import (CoverageError, CoverageLedger, RunStore,
                                build_manifest)
from interpret.schema import SchemaValidationError, parse_interpretations


# ── fixtures ──────────────────────────────────────────────────────────────
def make_units(n, section="pharmacogenomics", per_unit=1, chars=900):
    """n units, each covering `per_unit` findings."""
    out = []
    for i in range(n):
        fids = tuple(f"{section}:f{i}_{j}" for j in range(per_unit))
        out.append(InterpretationUnit(
            unit_id=f"{section}:u{i}", section_id=section, finding_ids=fids,
            payload=("  - gene=CYP2C19 rs4244285 genotype=A/G star=*2/*1 "
                     * (chars // 60 + 1))[:chars],
            grouping_reason=("one star-allele diplotype" if per_unit > 1
                             else "")))
    return out


def answer(batch: InterpretationBatch) -> tuple[str, int | None]:
    """A well-behaved model."""
    from interpret.work_ids import WorkIdMap as _W
    _w = _W(batch.finding_ids)
    rows = [{"finding_id": _w.to_work(f), "plain_summary": "A plain summary.",
             "why_it_matters": "It could matter.", "confidence": "moderate"}
            for f in batch.finding_ids]
    return json.dumps(rows), 1234


@pytest.fixture
def budget():
    # small context so tests exercise real packing without huge payloads
    return TokenBudget(context_tokens=4096, fraction=0.55,
                       reserved_output_tokens=300,
                       reserved_instruction_tokens=200)


# ── the coverage invariant ────────────────────────────────────────────────
def test_coverage_catches_the_silent_truncation_pattern():
    """THE TEST THAT WOULD HAVE CAUGHT THE ORIGINAL BUG.

    `report/narrative.py` capped its context with `high[:20]`, so a panel of
    5,000 significant findings sent exactly 20 and discarded 4,980 with no
    record. Measured: the assembled prompt stayed at a constant ~727 tokens
    regardless of input size. Coverage accounting turns that from invisible
    into a hard failure.
    """
    c = CoverageLedger()
    c.declare(f"f{i}" for i in range(5000))
    for i in range(20):
        c.mark_interpreted(f"f{i}", "batch-0001")
    with pytest.raises(CoverageError) as e:
        c.verify()
    assert "4980 of 5000" in str(e.value)
    assert c.describe()["complete"] is False


def test_every_terminal_state_counts_toward_coverage():
    """Interpreted, failed and unsupported all account for a finding.
    Unsupported is explicitly NOT a negative finding -- that distinction is
    load-bearing for a modality GenomeLens does not support."""
    c = CoverageLedger()
    c.declare(["a", "b", "c"])
    c.mark_interpreted("a", "b1")
    c.mark_failed("b", "model timed out")
    c.mark_unsupported("c", "repeat expansions are not called by this pipeline")
    c.verify()
    d = c.describe()
    assert (d["interpreted"], d["interpretation_failed"], d["unsupported"]) \
        == (1, 1, 1)
    assert d["accounted_for"] == d["candidates"] == 3


def test_a_terminal_state_for_an_undeclared_finding_is_an_error():
    """The denominator is fixed by the deterministic layer. A model
    answering about something never declared is a bug, not a bonus."""
    c = CoverageLedger()
    c.declare(["a"])
    c.mark_interpreted("ghost", "b1")
    with pytest.raises(CoverageError, match="never declared"):
        c.verify()


# ── batching ──────────────────────────────────────────────────────────────
def test_batches_are_bounded_by_tokens_not_by_count(budget):
    """`analyze.py` batches by count (AI_BATCH_MAX=8). Eight short PGx rows
    and eight long clinical summaries differ in token load by an order of
    magnitude, so count is the wrong bound."""
    small = plan_batches(make_units(16, chars=200), budget, "r", "s")
    large = plan_batches(make_units(16, chars=3000), budget, "r", "s")
    assert len(large) > len(small), (
        "identical unit counts must produce different batch counts when the "
        "payloads differ in size")
    for b in small + large:
        assert b.estimated_input_tokens <= budget.usable_input_tokens or \
            len(b.units) == 1


def test_every_finding_appears_in_exactly_one_batch(budget):
    units = make_units(37, per_unit=2)
    batches = plan_batches(units, budget, "r", "s")
    seen = [f for b in batches for f in b.finding_ids]
    assert len(seen) == len(set(seen)) == 74


def test_a_clinically_dependent_unit_is_never_split(budget):
    """Two variants of one diplotype, a compound pair, or the two markers a
    phenotype requires must stay in one request. Token pressure does not get
    to change a clinical answer."""
    units = make_units(4, per_unit=3)
    for b in plan_batches(units, budget, "r", "s"):
        for u in b.units:
            assert len(u.finding_ids) == 3, "a unit lost findings"
    single = InterpretationBatch(run_id="r", section_id="s", batch_id="b",
                                 units=(units[0],))
    assert single.is_irreducible
    with pytest.raises(ValueError, match="cannot be split"):
        split_batch(single)


def test_an_oversized_unit_is_sent_alone_rather_than_broken(budget):
    """A single unit larger than the whole budget is a reportable condition,
    not a license to break the group apart."""
    huge = InterpretationUnit(unit_id="u", section_id="s",
                              finding_ids=("f1", "f2"), payload="x" * 60_000,
                              grouping_reason="compound heterozygous pair")
    batches = plan_batches([huge], budget, "r", "s")
    assert len(batches) == 1 and len(batches[0].units) == 1
    assert batches[0].estimated_input_tokens > budget.usable_input_tokens


# ── recovery ──────────────────────────────────────────────────────────────
def test_a_transient_failure_is_retried_before_splitting(budget):
    """Retry once, THEN split. A momentary stall should not resize a batch
    that was budgeted correctly."""
    calls = {"n": 0}

    def flaky(batch):
        calls["n"] += 1
        if calls["n"] == 1:
            raise TimeoutError("stalled")
        return answer(batch)

    units = make_units(6)
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    res = run_batch_with_recovery(batch, flaky, coverage=cov)
    cov.verify()
    assert calls["n"] == 2, "should have retried once, not split"
    assert not any(a.status is BatchStatus.SPLIT for a in res.attempts)
    assert len(res.interpretations) == len(batch.finding_ids)


def test_a_persistent_failure_splits_recursively_and_keeps_going(budget):
    """One poisoned finding must not cost the rest of the batch."""
    poison = "s:f3_0"

    def picky(batch):
        if poison in batch.finding_ids:
            raise RuntimeError("model refused this batch")
        return answer(batch)

    units = make_units(8, section="s")
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    res = run_batch_with_recovery(batch, picky, coverage=cov)

    cov.verify()  # nothing unaccounted for
    assert cov.describe()["interpretation_failed"] == 1
    assert CoverageLedger.key(poison, "s") in cov.failed
    assert cov.describe()["interpreted"] == len(batch.finding_ids) - 1, (
        "every other finding in the batch must still be interpreted")
    assert any(a.status is BatchStatus.SPLIT for a in res.attempts)


def test_an_irreducible_failure_is_retained_never_prose(budget):
    """THE DEFINING BEHAVIOR.

    `analyze.py` returns "*AI analysis unavailable: {e}*" AS the
    interpretation and renders it; narrative.py did the same on every run.
    A failed interpretation must stay a failure attached to a retained
    finding -- never dropped, never a zero, never text a reader could
    mistake for an answer.
    """
    def always_fails(batch):
        raise RuntimeError("model is down")

    unit = make_units(1)[0]
    batch = InterpretationBatch(run_id="r", section_id="s", batch_id="b",
                                units=(unit,))
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    res = run_batch_with_recovery(batch, always_fails, coverage=cov)

    cov.verify()
    assert res.interpretations == [], "a failure must not produce content"
    assert res.failed_finding_ids == list(batch.finding_ids)
    assert "model is down" in cov.failed[
        CoverageLedger.key(batch.finding_ids[0], batch.section_id)]
    blob = json.dumps([a.__dict__ for a in res.attempts], default=str)
    assert "AI analysis unavailable" not in blob
    assert "*" not in "".join(r.get("plain_summary", "")
                              for r in res.interpretations)


def test_malformed_model_output_is_retried_then_split_not_accepted(budget):
    """Invalid schema must never be accepted. The old path handed free-form
    prose straight to an HTML renderer with nothing to validate."""
    def garbage(batch):
        return "Sure! Here are your results: the patient is fine.", None

    units = make_units(4, section="s")
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    res = run_batch_with_recovery(batch, garbage, coverage=cov)
    cov.verify()
    assert res.interpretations == []
    assert len(cov.failed) == len(batch.finding_ids)
    assert all("schema" in e for e in cov.failed.values())


# ── schema ────────────────────────────────────────────────────────────────
def test_the_model_may_not_author_deterministic_fields():
    """Identity, genotype and economics are computed by auditable software.
    A model silently 'correcting' a genotype is worse than one failing."""
    raw = json.dumps([{"finding_id": "a", "plain_summary": "s",
                       "why_it_matters": "w", "genotype": "A/A"}])
    with pytest.raises(SchemaValidationError, match="deterministic field"):
        parse_interpretations(raw, ["a"])


def test_the_model_may_not_invent_currency():
    """The economic engine is authoritative; an unauditable dollar figure in
    model prose would reach a reader as if it were modeled."""
    raw = json.dumps([{"finding_id": "a", "plain_summary": "Worth $4,000.",
                       "why_it_matters": "w"}])
    with pytest.raises(SchemaValidationError, match="currency"):
        parse_interpretations(raw, ["a"])


def test_a_response_that_drops_a_finding_is_invalid():
    """Partial answers are the silent-truncation failure in another costume."""
    raw = json.dumps([{"finding_id": "a", "plain_summary": "s",
                       "why_it_matters": "w"}])
    with pytest.raises(SchemaValidationError, match="omitted"):
        parse_interpretations(raw, ["a", "b"])


def test_json_is_recovered_from_fences_and_thinking_blocks():
    """Formatting tolerance, not validation tolerance."""
    raw = ('<think>let me think</think>Here you go:\n```json\n'
           + json.dumps([{"finding_id": "a", "plain_summary": "s",
                          "why_it_matters": "w"}]) + '\n```\nHope that helps!')
    got = parse_interpretations(raw, ["a"])
    assert len(got) == 1 and got[0].finding_id == "a"


# ── checkpoint / resume ───────────────────────────────────────────────────
def test_a_crash_resumes_where_it_stopped(tmp_path, budget):
    """A crash at batch 37 must resume at 37, not restart at zero.

    `analyze.py` persists only failures, and only after the whole tier-2
    block finishes (pipeline.py:1781), so a crash at 95% lost every
    completed category.
    """
    run_id = new_run_id()
    units = make_units(40, section="clinical_variants")
    batches = plan_batches(units, budget, run_id, "clinical_variants")
    assert len(batches) >= 4

    store = RunStore(root=tmp_path, run_id=run_id, model_id="m1")
    cov = CoverageLedger()
    for b in batches:
        cov.declare(b.finding_ids, section=b.section_id)

    crash_after = 2
    seen = {"n": 0}

    def crashing(batch):
        seen["n"] += 1
        if seen["n"] > crash_after:
            raise KeyboardInterrupt("simulated crash")
        return answer(batch)

    with pytest.raises(KeyboardInterrupt):
        for b in batches:
            run_batch_with_recovery(b, crashing, coverage=cov, store=store)

    done = store.completed_batches()
    assert len(done) == crash_after

    # resume: a fresh plan, a fresh ledger, the same store
    cov2 = CoverageLedger()
    for b in batches:
        cov2.declare(b.finding_ids, section=b.section_id)
    todo, completed = store.resume_plan(batches)
    assert len(todo) == len(batches) - crash_after
    res = run_section("clinical_variants", batches, answer, coverage=cov2,
                      store=store, completed=completed)
    cov2.verify()
    assert cov2.describe()["complete"] is True
    assert len(res.interpretations) == sum(len(b.finding_ids) for b in batches)


def test_checkpoints_from_a_different_model_are_not_reused(tmp_path, budget):
    """Mixing two interpreters' output in one report would be invisible."""
    run_id = new_run_id()
    batches = plan_batches(make_units(6), budget, run_id, "s")
    a = RunStore(root=tmp_path, run_id=run_id, model_id="model-a")
    cov = CoverageLedger()
    for b in batches:
        cov.declare(b.finding_ids, section=b.section_id)
    for b in batches:
        run_batch_with_recovery(b, answer, coverage=cov, store=a)
    assert len(a.completed_batches()) == len(batches)

    b_store = RunStore(root=tmp_path, run_id=run_id, model_id="model-b")
    assert b_store.completed_batches() == {}
    todo, reusable = b_store.resume_plan(batches)
    assert len(todo) == len(batches) and reusable == {}


def test_a_torn_checkpoint_is_redone_rather_than_trusted(tmp_path, budget):
    run_id = new_run_id()
    batches = plan_batches(make_units(4), budget, run_id, "s")
    store = RunStore(root=tmp_path, run_id=run_id, model_id="m")
    cov = CoverageLedger()
    for b in batches:
        cov.declare(b.finding_ids, section=b.section_id)
    run_batch_with_recovery(batches[0], answer, coverage=cov, store=store)
    p = next((store.dir / "sections").rglob("*.json"))
    p.write_text('{"batch": {"batch_id": "s-0001"}, "interp', encoding="utf-8")
    assert store.completed_batches() == {}, "a truncated write must not count"


# ── manifest ──────────────────────────────────────────────────────────────
def test_the_manifest_states_whether_coverage_was_complete(tmp_path, budget):
    """A manifest that says False is the signal, not something to tidy."""
    run_id = new_run_id()
    batches = plan_batches(make_units(5), budget, run_id, "s")
    store = RunStore(root=tmp_path, run_id=run_id, model_id="m")
    cov = CoverageLedger()
    for b in batches:
        cov.declare(b.finding_ids, section=b.section_id)
    cov.declare(["never_attempted"], section="s")
    res = run_section("s", batches, answer, coverage=cov, store=store)
    man = build_manifest(run_id=run_id, model_id="m",
                         budget=budget.describe(), coverage=cov,
                         attempts=res.attempts, sections={"s": res.describe()},
                         timings={"seconds": 1.0},
                         estimator=EstimatorCalibration().describe())
    store.save_manifest(man)
    on_disk = json.loads((store.dir / "manifest.json").read_text())
    assert on_disk["coverage"]["complete"] is False
    assert on_disk["coverage"]["unaccounted"] == 1
    assert on_disk["budget"]["usable_input_tokens"] > 0
    assert on_disk["batches"]["total"] == len(batches)


# ── scale ─────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("n_units", [1, 10, 500, 5000])
def test_source_size_does_not_determine_whether_a_call_fits(n_units, budget):
    """THE SUCCESS TEST from the brief.

    A million-record source with 100 relevant candidates is a 100-candidate
    interpretation problem. No individual request may exceed the configured
    budget, whatever the input scale -- and every candidate must still be
    covered, which is what distinguishes this from capping the prompt.
    """
    units = make_units(n_units, chars=400)
    batches = plan_batches(units, budget, "r", "s")
    for b in batches:
        assert b.estimated_input_tokens <= budget.usable_input_tokens or \
            len(b.units) == 1
    covered = {f for b in batches for f in b.finding_ids}
    assert len(covered) == n_units


def test_the_token_estimator_runs_high_on_structured_content():
    """Measured against the local tokenizer: structured genomic rows are
    ~2.99 chars/token, so the 2.6 divisor overestimates slightly. That
    direction is deliberate -- underestimating overruns the context."""
    row = ("  - finding_id=pgx:CYP2C19:rs4244285 gene=CYP2C19 "
           "variant=c.681G>A genotype=A/G star=*2/*1 af=0.1523") * 20
    est = estimate_tokens(row, structured=True)
    real_ratio = len(row) / 2.99  # measured chars/token at scale
    assert est > real_ratio, (
        "the structured estimator must not understate a real prompt")


# ── clinical safety of the taxonomy ───────────────────────────────────────
# Each test here corresponds to a place in this repository where splitting or
# emptying a section changes a clinical answer.
from interpret.sections import (DECLARED_UNCALLED_REPEAT_LOCI, Section,
                                absence_wording, grouping_key_for,
                                section_is_supported,
                                section_may_report_absence, taxonomy,
                                unsupported_records)


def test_one_finding_may_occupy_several_sections():
    """Sections are a VIEW over clinical_contexts, not a partition.

    GBA N370S is a Gaucher carrier allele AND a Parkinson's susceptibility
    allele; `core/genomic_finding.py:281-285` records that a single clinical
    label "would suppress one of them". So the same finding must be able to
    carry one interpretation per meaning, and coverage must not treat the
    second as a duplicate of the first.
    """
    c = CoverageLedger()
    fid = "small:GBA:p.N370S"
    c.declare([fid], section="carrier_reproductive")
    c.declare([fid], section="risk_susceptibility")
    assert len(c.candidates) == 2, "the pair keys must not collapse"
    assert len(c.distinct_findings) == 1

    c.mark_interpreted(fid, "b1", section="carrier_reproductive")
    with pytest.raises(CoverageError):
        c.verify()  # the susceptibility meaning is still unaccounted for
    c.mark_interpreted(fid, "b2", section="risk_susceptibility")
    c.verify()


def test_pgx_and_clinical_variants_group_by_gene_not_by_variant():
    """A star allele is a haplotype and compound state is gene-level. Both
    force gene grouping -- see the rationale on each spec."""
    assert grouping_key_for(Section.PHARMACOGENOMICS) == "gene"
    assert grouping_key_for(Section.CLINICAL_VARIANTS) == "gene"
    assert grouping_key_for(Section.CARRIER_REPRODUCTIVE) == "gene"
    assert grouping_key_for(Section.HLA) == "(allele, drug)"
    assert grouping_key_for(Section.GENOME_PHENOTYPE) == "pathway_id"


def test_unsupported_sections_carry_no_findings_and_cannot_state_absence():
    """SV/CNV, repeat expansions and clinical mtDNA have no production
    producer in this repository."""
    for s in (Section.STRUCTURAL_VARIANTS, Section.REPEAT_EXPANSIONS,
              Section.MITOCHONDRIAL):
        assert section_is_supported(s) is False, s
        assert section_may_report_absence(s) is False, s


def test_an_unsupported_section_is_built_from_capability_not_emptiness():
    """Handing a model an empty finding list invites a reassuring negative.
    The rows come from the capability record instead."""
    rows = unsupported_records(Section.STRUCTURAL_VARIANTS)
    assert rows and all(r["state"] == "UNSUPPORTED" for r in rows)
    assert all(r["reason"] for r in rows), "a state without a reason is a zero"


def test_every_uncalled_repeat_locus_is_named():
    """A reader who does not see Huntington's in a genomic report will assume
    it was excluded, not that it was never looked for."""
    rows = unsupported_records(Section.REPEAT_EXPANSIONS)
    named = {r["locus"] for r in rows}
    assert named == set(DECLARED_UNCALLED_REPEAT_LOCI)
    assert "HTT" in named
    assert all(r["state"] == "NOT_ASSESSED" for r in rows)


def test_absence_wording_never_claims_a_negative_result():
    """The wording is taken from capability_matrix so it cannot drift into a
    stronger claim than the pipeline supports."""
    for s in (Section.REPEAT_EXPANSIONS, Section.STRUCTURAL_VARIANTS,
              Section.MITOCHONDRIAL):
        w = absence_wording(s).lower()
        assert "not assessed" in w or "no " in w
        for forbidden in ("none detected", "no expansion detected",
                          "negative for", "ruled out"):
            assert forbidden not in w, (s, forbidden)


def test_tag_proxy_sections_carry_findings_but_state_no_absence():
    """The two questions are different, and conflating them is how a
    tag-proxy result becomes a reassuring negative. Every HLA call here is a
    tag proxy or untypeable; PGx detection is partial."""
    for s in (Section.HLA, Section.PHARMACOGENOMICS):
        assert section_is_supported(s) is True, s
        assert section_may_report_absence(s) is False, s


def test_the_taxonomy_is_reportable_for_the_manifest():
    t = {row["section"]: row for row in taxonomy()}
    assert len(t) == len(Section)
    for row in t.values():
        assert row["grouping_key"]
        if not row["supported"]:
            assert row["unsupported_reason"], (
                "an unsupported section must say why, or it reads as empty")
