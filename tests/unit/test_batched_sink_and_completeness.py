# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The final sink, and every way to fool COMPLETE.

WHY A SEPARATE FILE. The earlier structural test asserted the shape of a
gate that did not control the sink, and passed while both interpretation
paths shipped. So these tests inspect the RENDERED ARTIFACT and the run's
own manifest -- not function signatures, not the presence of a gate.

Synthetic fixtures only, generated in-process. No personal genome, no
bloodwork, no VCF, no DeepVariant, no local model (the call is injected).

Coverage invariant, asserted at the sink:

    expected == interpreted + failed + unsupported + intentionally excluded
    missing == 0
"""
from __future__ import annotations

import json

import pytest

from interpret.run import run_batched_interpretation
from report.batched_interpretation import (BATCHED_MARKER, FAILED_TEXT,
                                           render_batched_sections)
from tools.dev.pipeline_source import run_source

#: The four placeholder strings the legacy path can emit AS an
#: interpretation. None may ever appear in a batched-mode artifact.
LEGACY_PLACEHOLDERS = (
    "*AI analysis unavailable",
    "*AI analysis timed out",
    "*Executive summary unavailable",
    "*Cross-category synthesis unavailable",
    "*Narrative generation failed",
)


def tier1(n, gene_per=1):
    return [{"rsid": f"rs{100000 + i}", "gene": f"GENE{i // gene_per}",
             "variant_name": f"p.X{i}", "significance": "high",
             "my_genotype": "A/G", "risk_copies": 1, "summary": "s"}
            for i in range(n)]


def fid_for(i, gene_per=1):
    return f"small:GENE{i // gene_per}:rs{100000 + i}:p.X{i}"


def good(batch):
    from interpret.work_ids import WorkIdMap as _W
    _w = _W(batch.finding_ids)
    return json.dumps([{"finding_id": _w.to_work(f),
                        "plain_summary": f"Summary {f}.",
                        "why_it_matters": "It could matter."}
                       for f in batch.finding_ids]), None


def render(result):
    return render_batched_sections(result)


# ══ PRIORITY 5 — parity at the actual report sink ══════════════════════
def test_the_batched_artifact_carries_its_marker_and_no_legacy_prose(tmp_path):
    """Batched mode: batched interpretation visible, legacy absent."""
    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=good, tier1_results=tier1(6))
    frag = render(r)
    assert BATCHED_MARKER in frag
    for placeholder in LEGACY_PLACEHOLDERS:
        assert placeholder not in frag, placeholder


def test_the_legacy_artifact_does_not_carry_the_batched_marker():
    """Legacy mode: the batched path must not reach the page.

    Asserted against the legacy renderer's own output rather than against a
    gate, because the gate is what lied last time.
    """
    from report import renderers
    src = renderers.source_text()
    assert BATCHED_MARKER not in src, (
        "the legacy renderer must not emit the batched marker")


def test_only_one_interpretation_system_reaches_the_report():
    """Structural, but on the SINK's inputs.

    `build_html_report` receives the legacy AI (`exec_summary`, `cross_cat`,
    `module_ai`); the batched fragment is injected separately. The two must
    be driven by the same flag, in opposite senses, so no run can carry
    both.
    """
    src = run_source()
    gate = "if not args.no_ai and batched_interpretation_enabled():"
    assert gate in src
    head, tail = src.split(gate, 1)

    # the legacy producers live in the ELSE branch of that gate
    assert "\n    elif not args.no_ai:" in tail
    elif_at = tail.index("\n    elif not args.no_ai:")
    for producer in ("tier2_analysis(", "cross_category_synthesis(",
                     "ai_interpret_modules("):
        assert tail.index(producer) > elif_at, (
            f"{producer} is reachable without consulting the flag")

    # the batched render is gated on the batched run having happened, and (E6's report modes) on the mode holding the fragment
    assert 'if interp_result is not None and _mode_holds(report_mode, "batched_interpretation"):' in src
    assert "render_batched_sections(interp_result)" in src
    # and it is injected BEFORE the report is written
    # The anchor is the emission boundary's writer, not a bare `open`:
    # every production artifact writer was routed through
    # core/artifact_emission.py, and this ordering check moved with it.
    report_write = "emit_text(output_path, html,"
    assert report_write in src, (
        "the main report emission moved again; re-anchor this ordering "
        "check on the call that actually writes the report")
    assert src.index("render_batched_sections(interp_result)") < \
        src.index(report_write)


def test_finding_twenty_one_appears_in_the_rendered_report(tmp_path):
    """THE COVERAGE PROOF, AT THE SINK.

    The legacy context builder sliced `high[:20]`, so findings 21+ never
    reached a model. Proving they exist in an internal ledger is not
    enough: this asserts that finding #21 through #25 are present in the
    rendered artifact a reader sees.
    """
    n = 25
    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=good, tier1_results=tier1(n))
    frag = render(r)
    for i in range(n):
        assert fid_for(i) in frag, f"finding #{i + 1} missing from the report"
    beyond_legacy_cap = [i for i in range(20, n) if fid_for(i) in frag]
    assert len(beyond_legacy_cap) == n - 20, (
        "findings past the legacy 20-item cap must reach the page")


def test_a_failed_interpretation_renders_honestly(tmp_path):
    """It renders as unavailable while remaining INTERPRETATION_FAILED.

    The prose is a VIEW of the status. `analyze.py` returns
    "*AI analysis unavailable: ...*" AS the interpretation, so the renderer
    cannot tell it from an answer; here the state is structural and the text
    is derived from it.
    """
    poison = fid_for(3)

    def picky(batch):
        if poison in batch.finding_ids:
            raise RuntimeError("model refused this batch")
        return good(batch)

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=picky, tier1_results=tier1(8))
    frag = render(r)
    assert FAILED_TEXT in frag
    assert "model refused this batch" in frag, (
        "the recorded error belongs on the page, so a gap reads as a gap")
    # the STATE is still structural
    assert r["coverage"]["interpretation_failed"] >= 1
    failures = {f["key"] for f in r["coverage"]["failures"]}
    assert any(poison in k for k in failures)
    for placeholder in LEGACY_PLACEHOLDERS:
        assert placeholder not in frag


def test_an_unsupported_modality_renders_as_not_assessed(tmp_path):
    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=good, tier1_results=tier1(3))
    frag = render(r)
    assert "not assessed" in frag.lower()
    assert "Repeat expansions" in frag

    # It must not read as a negative. Checked on MODEL-AUTHORED text only
    # -- the summary and key-value blocks -- because the capability text
    # deliberately quotes the forbidden phrasing in order to explain that
    # the report cannot say it ("...so a report cannot say 'no expansion
    # detected' at any of them"), which is the opposite of claiming it.
    import re as _re
    authored = _re.findall(r'<div class="bi-sum">(.*?)</div>', frag, _re.S)
    authored += _re.findall(r'<div class="bi-kv"><b>[^<]*</b>(.*?)</div>',
                            frag, _re.S)
    assert authored, "nothing authored was rendered"
    for chunk in authored:
        low = chunk.lower()
        for forbidden in ("no expansion detected", "none detected",
                          "negative for", "not a carrier", "no variants"):
            assert forbidden not in low, (forbidden, chunk[:120])


def test_an_excluded_finding_is_visible_as_excluded(tmp_path):
    """A superseded compound contributor: accounted for, and legible."""
    carrier = {"carriers": [
        {"gene": "HBB", "canonical_id": "HBB:p.E6V", "variant": "HbS",
         "disease": "sickle cell trait",
         "superseded_by": "HBB:compound:HbSC"},
        {"gene": "HBB", "canonical_id": "HBB:compound:HbSC",
         "variant": "HbS/HbC", "disease": "HbSC disease"}]}
    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=good, carrier_result=carrier)
    assert r["coverage"]["excluded"] >= 1
    assert r["coverage"]["unaccounted"] == 0


def test_a_resumed_run_renders_the_same_findings(tmp_path):
    from interpret.budget import TokenBudget
    small = TokenBudget(context_tokens=4096, fraction=0.55,
                        reserved_output_tokens=300,
                        reserved_instruction_tokens=200)
    rows = tier1(40)
    calls = {"n": 0}

    def dies(batch):
        calls["n"] += 1
        if calls["n"] > 2:
            raise KeyboardInterrupt("terminated")
        return good(batch)

    with pytest.raises(KeyboardInterrupt):
        run_batched_interpretation(output_dir=tmp_path, model="m", call=dies,
                                   run_id="run-sink", budget=small,
                                   tier1_results=rows)
    r = run_batched_interpretation(output_dir=tmp_path, model="m", call=good,
                                   run_id="run-sink", budget=small,
                                   tier1_results=rows)
    frag = render(r)
    for i in range(40):
        assert fid_for(i) in frag, f"finding #{i + 1} lost across a resume"
    assert r["manifest"]["work_units"]["resumed"] >= 1


# ══ PRIORITY 6 — try to make it lie about COMPLETE ═════════════════════
def test_a_stale_checkpoint_is_refused_and_the_batch_reruns(tmp_path):
    """Same positional batch id, different membership.

    Batch ids are positional (`clinical_variants-0001`), so a re-annotated
    variant makes one id mean two different things. Reusing the checkpoint
    emitted an interpretation for a finding the analysis no longer held --
    a phantom -- while the counters balanced and the run reported complete.
    """
    rows2 = tier1(2)
    r1 = run_batched_interpretation(output_dir=tmp_path, model="m", call=good,
                                    run_id="run-stale", tier1_results=rows2)
    cl1 = next(s for s in r1["summaries"]
               if s["section_id"] == "clinical_variants")
    assert cl1["interpreted"] == 2

    calls = {"n": 0}

    def counting(batch):
        calls["n"] += 1
        return good(batch)

    # finding #2 is re-annotated away; the batch id is unchanged
    r2 = run_batched_interpretation(output_dir=tmp_path, model="m",
                                    call=counting, run_id="run-stale",
                                    tier1_results=tier1(1))
    assert calls["n"] == 1, "the batch must re-run rather than reuse"
    assert r2["manifest"]["work_units"]["stale_rejected"] == 1
    cl2 = next(s for s in r2["summaries"]
               if s["section_id"] == "clinical_variants")
    assert cl2["interpreted"] == 1, "a phantom was rendered"
    assert r2["coverage_error"] == ""
    frag = render(r2)
    assert fid_for(1) not in frag, "the removed finding must not appear"


def test_a_split_cannot_inflate_the_batch_accounting(tmp_path):
    """`batches_seen` counted EVENTS: a resumed batch twice, a split parent
    once per descendant. One split made seen exceed planned, so the
    CRITICAL missing-batch check -- the one that blocks completion -- could
    not see a dropped batch."""
    from interpret.budget import TokenBudget
    small = TokenBudget(context_tokens=4096, fraction=0.55,
                        reserved_output_tokens=300,
                        reserved_instruction_tokens=200)
    poison = fid_for(3)

    def picky(batch):
        if poison in batch.finding_ids:
            raise RuntimeError("refused")
        return good(batch)

    r = run_batched_interpretation(output_dir=tmp_path, model="m", call=picky,
                                   budget=small, tier1_results=tier1(8))
    cl = next(s for s in r["summaries"]
              if s["section_id"] == "clinical_variants")
    wu = r["manifest"]["work_units"]
    assert wu["split_parents"] >= 1, "this test must exercise a split"
    assert cl["batches_seen"] <= cl["batches_expected"], (
        f"seen {cl['batches_seen']} exceeds planned "
        f"{cl['batches_expected']}")
    assert cl["unresolved_units"] == 0


def test_an_unresolved_planned_batch_refuses_complete():
    """A dropped batch must block completion by identity, not by count."""
    from interpret.reconcile import reconcile_section
    from interpret.runstore import CoverageLedger
    from interpret.sections import Section

    cov = CoverageLedger()
    cov.declare(["a", "b"], section="clinical_variants")
    cov.mark_interpreted("a", "b1", section="clinical_variants")
    cov.mark_interpreted("b", "b1", section="clinical_variants")
    s = reconcile_section(
        Section.CLINICAL_VARIANTS, coverage=cov,
        interpretations=[{"finding_id": "a"}, {"finding_id": "b"}],
        batches_expected=2, batches_seen=1, unresolved_units=1)
    assert s.is_complete is False
    assert s.status.value == "incomplete"
    assert any("unresolved" in why for why in s.blocking_reasons)


def test_a_critical_issue_refuses_complete_even_with_full_coverage():
    """A wrong gene-level state is worse than a missing one."""
    from interpret.batching import InterpretationUnit
    from interpret.reconcile import reconcile_section
    from interpret.runstore import CoverageLedger
    from interpret.sections import Section

    u = InterpretationUnit(
        unit_id="carrier:HBB", section_id="carrier_reproductive",
        finding_ids=("small:HBB:a", "small:HBB:b"), payload="x",
        grouping_reason="named compound pair")
    cov = CoverageLedger()
    cov.declare(u.finding_ids, section="carrier_reproductive")
    cov.mark_interpreted("small:HBB:a", "b1", section="carrier_reproductive")
    cov.mark_failed("small:HBB:b", "model down",
                    section="carrier_reproductive")
    s = reconcile_section(
        Section.CARRIER_REPRODUCTIVE, coverage=cov,
        interpretations=[{"finding_id": "small:HBB:a"}], units=[u],
        batches_expected=1, batches_seen=1)
    assert s.missing == 0, "coverage balances"
    assert s.is_complete is False, "yet it must not be complete"
    assert s.status.value == "incomplete"
    assert any("critical" in w for w in s.blocking_reasons)


def test_status_and_is_complete_can_never_disagree():
    """One predicate. Previously `status` was derived from `missing` and
    `n_failed` while `is_complete` also compared accounted_for to expected,
    and both were emitted into the same dict."""
    from interpret.reconcile import SectionStatus, reconcile_section
    from interpret.runstore import CoverageLedger
    from interpret.sections import Section

    for interpreted, expected_complete in ((2, True), (1, False)):
        cov = CoverageLedger()
        cov.declare(["a", "b"], section="clinical_variants")
        for i, fid in enumerate(["a", "b"][:interpreted]):
            cov.mark_interpreted(fid, "b1", section="clinical_variants")
        s = reconcile_section(
            Section.CLINICAL_VARIANTS, coverage=cov,
            interpretations=[{"finding_id": f}
                             for f in ["a", "b"][:interpreted]],
            batches_expected=1, batches_seen=1)
        assert s.is_complete is expected_complete
        assert (s.status is SectionStatus.COMPLETE) is expected_complete, (
            f"status {s.status} disagrees with is_complete {s.is_complete}")


def test_the_run_predicate_is_the_union_of_the_section_predicate():
    from interpret.reconcile import (SectionInterpretationSummary,
                                     SectionStatus, reconciliation_report)
    ok = SectionInterpretationSummary("a", SectionStatus.COMPLETE,
                                      expected_pairs=1, interpreted=1)
    bad = SectionInterpretationSummary("b", SectionStatus.COMPLETE,
                                       expected_pairs=2, interpreted=1)
    assert ok.is_complete and not bad.is_complete
    rep = reconciliation_report([ok, bad])
    assert rep["complete"] is False
    assert "b" in rep["blocking_reasons"]
    assert reconciliation_report([ok])["complete"] is True


def test_a_corrupt_checkpoint_is_redone_not_trusted(tmp_path):
    r1 = run_batched_interpretation(output_dir=tmp_path, model="m", call=good,
                                    run_id="run-corrupt",
                                    tier1_results=tier1(4))
    from pathlib import Path
    p = next((Path(r1["run_dir"]) / "sections").rglob("*.json"))
    p.write_text('{"batch": {"batch_id": "x"}, "interp', encoding="utf-8")

    calls = {"n": 0}

    def counting(batch):
        calls["n"] += 1
        return good(batch)

    r2 = run_batched_interpretation(output_dir=tmp_path, model="m",
                                    call=counting, run_id="run-corrupt",
                                    tier1_results=tier1(4))
    assert calls["n"] >= 1, "a torn checkpoint must be re-run"
    assert r2["complete"] is True
    assert r2["coverage"]["unaccounted"] == 0


def test_malformed_model_output_never_becomes_a_finding(tmp_path):
    def garbage(batch):
        return "Sure! Everything looks normal and healthy.", None

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=garbage, tier1_results=tier1(4))
    cl = next(s for s in r["summaries"]
              if s["section_id"] == "clinical_variants")
    assert cl["interpreted"] == 0
    assert cl["failed"] == 4
    assert r["coverage"]["unaccounted"] == 0
    frag = render(r)
    assert "looks normal and healthy" not in frag, (
        "unvalidated prose must never reach the page")
    assert FAILED_TEXT in frag


def test_an_omitted_section_appears_rather_than_vanishing(tmp_path):
    """A section that disappears leaves a reader to infer a negative."""
    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=good, tier1_results=tier1(2))
    present = {s["section_id"] for s in r["summaries"]}
    from interpret.sections import NO_PRODUCER_SECTIONS, Section
    for s in Section:
        if s.value in NO_PRODUCER_SECTIONS:
            # deliberately absent, with a documented reason: padding a
            # section that no analysis emits is decorative completeness,
            # and invites a reader to read "nothing found" where in fact
            # nothing was looked for
            assert s.value not in present, (
                f"{s.value} has no producer and must not be padded")
            continue
        assert s.value in present, f"{s.value} vanished from the run"


def test_a_duplicated_batch_answer_cannot_double_count(tmp_path):
    """A model answering a finding twice is rejected by the schema, so it
    cannot reach coverage at all."""
    from interpret.schema import SchemaValidationError, parse_interpretations
    twice = json.dumps([
        {"finding_id": "a", "plain_summary": "s", "why_it_matters": "w"},
        {"finding_id": "a", "plain_summary": "t", "why_it_matters": "w"}])
    with pytest.raises(SchemaValidationError, match="answered twice"):
        parse_interpretations(twice, ["a"])


def test_a_phantom_finding_is_refused_by_coverage():
    """A terminal state for something never declared must raise."""
    from interpret.runstore import CoverageError, CoverageLedger
    c = CoverageLedger()
    c.declare(["a"], section="s")
    c.mark_interpreted("ghost", "b1", section="s")
    with pytest.raises(CoverageError, match="never declared"):
        c.verify()


# ══ PGx state and route ownership, as production inputs ════════════════
def test_the_pgx_payload_forbids_hardening_an_incomplete_state():
    """An incomplete PGx state must not become a definitive metabolizer
    call merely because individual variants look interpretable."""
    from interpret.candidates import units_from_pgx

    u = units_from_pgx({"per_gene": {"CYP2D6": {
        "phenotype": "intermediate", "activity_score": 0.25,
        "variant_calls": [
            {"rsid": "rs3892097", "star_allele": "*4", "dosage": 1},
            {"rsid": "rs1065852", "star_allele": "*10", "dosage": 2,
             "subsumed_by": "rs3892097"}]}}})[0]
    p = u.payload
    assert "diplotype_inferred=True" in p
    assert "may_report_normal_metabolizer=False" in p
    assert "INFERRED from unphased" in p
    assert "NORMAL metabolizer result may not be reported" in p
    assert "phase" in p and "copy number" in p
    assert "untested significant alleles" in p


def test_route_ownership_is_passed_into_reconciliation(tmp_path):
    """`_check_route_ownership` returned [] unconditionally because
    `owned_finding_ids` was never passed, so the carrier/PGx HLA-B*57:01
    double-count could not be detected in any real run."""
    src = open("interpret/run.py").read()
    assert "owned_by_section" in src
    assert "owned_finding_ids=owned_by_section.get(sid)" in src

    from interpret.reconcile import _check_route_ownership
    trespass = _check_route_ownership(
        [{"finding_id": "hla:HLA-B*57:01"}], {"pgx:CYP2C19"})
    assert trespass and trespass[0].code == "route_ownership_violation"
    assert _check_route_ownership([{"finding_id": "pgx:CYP2C19"}],
                                  {"pgx:CYP2C19"}) == []


# ══ defects found by adversarial review, pinned ════════════════════════
def test_a_fully_failed_section_is_failed_but_not_a_coverage_loss(tmp_path):
    """The all-failed case, restated correctly.

    An earlier revision made this block COVERAGE completeness. That said
    the wrong thing: with the model unreachable every finding is accounted
    for as a failure, so nothing was lost and `coverage_complete` should be
    True. What is false is that interpretation succeeded.

    So the section's `status` is FAILED and its `run_status` is FAILED,
    while its coverage predicate is clean -- two facts, two fields. The
    run-level `complete` conjunction is what refuses to call it done.
    """
    def dead(batch):
        raise RuntimeError("model server is down")

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=dead, tier1_results=tier1(5))
    cl = next(s for s in r["summaries"]
              if s["section_id"] == "clinical_variants")
    assert cl["interpreted"] == 0 and cl["failed"] == 5
    assert cl["missing"] == 0, "coverage balances: failures account for findings"
    assert cl["blocking_reasons"] == [], (
        "an interpretation failure is not a coverage loss")
    assert cl["complete"] is True, "coverage-complete"
    assert cl["status"] == "failed"
    assert cl["run_status"] == "failed"
    # and the run refuses to call itself a completed interpretation
    assert r["coverage_complete"] is True
    assert r["run_status"] == "failed"
    assert r["complete"] is False


def test_a_partly_failed_section_can_still_be_complete(tmp_path):
    """The converse, so the fix above is not over-broad.

    The coverage invariant explicitly allows failures: expected ==
    interpreted + failed + unsupported + excluded. A section that
    interpreted most findings and failed one is complete-with-failures.
    """
    poison = fid_for(3)

    def picky(batch):
        if poison in batch.finding_ids:
            raise RuntimeError("refused")
        return good(batch)

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=picky, tier1_results=tier1(8))
    cl = next(s for s in r["summaries"]
              if s["section_id"] == "clinical_variants")
    assert cl["failed"] >= 1 and cl["interpreted"] >= 1
    assert cl["complete"] is True, (
        "a partial failure must not block completion; only a total one does")


def test_a_changed_payload_invalidates_a_checkpoint(tmp_path):
    """THE CLINICALLY DANGEROUS ONE.

    The membership hash covered ids but not CONTENT, so a finding could
    keep its id while its genotype changed -- A/G to G/G, significance
    high to moderate -- and the stale checkpoint was reused. Measured:
    zero model calls, zero stale rejections, and the reader served an
    interpretation written for a genotype the person does not have. That
    is worse than a phantom finding because it looks entirely plausible.
    """
    def rows(genotype, significance):
        return [{"rsid": "rs100000", "gene": "GENE0",
                 "variant_name": "p.X0", "significance": significance,
                 "my_genotype": genotype, "risk_copies": 1, "summary": "s"}]

    run_batched_interpretation(output_dir=tmp_path, model="m", call=good,
                               run_id="payload", tier1_results=rows("A/G",
                                                                    "high"))
    calls = {"n": 0}

    def counting(batch):
        calls["n"] += 1
        return good(batch)

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=counting, run_id="payload",
                                   tier1_results=rows("G/G", "moderate"))
    assert calls["n"] >= 1, "changed content must force a re-run"
    assert r["manifest"]["work_units"]["stale_rejected"] >= 1


def test_an_unchanged_run_still_resumes(tmp_path):
    """Guard against the payload fix making every checkpoint useless."""
    rows = tier1(4)
    run_batched_interpretation(output_dir=tmp_path, model="m", call=good,
                               run_id="same", tier1_results=rows)
    calls = {"n": 0}

    def counting(batch):
        calls["n"] += 1
        return good(batch)

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=counting, run_id="same",
                                   tier1_results=rows)
    assert calls["n"] == 0, "identical input must resume, not re-run"
    assert r["manifest"]["work_units"]["stale_rejected"] == 0
    assert r["manifest"]["work_units"]["resumed"] >= 1


def test_the_membership_hash_covers_content_not_just_identity():
    from interpret.workunits import membership_hash
    base = dict(section_id="s", finding_ids=["f1"], unit_ids=["u1"])
    a = membership_hash(**base, payloads=["genotype=A/G"])
    b = membership_hash(**base, payloads=["genotype=G/G"])
    assert a != b, "the payload must be part of the identity"
    assert a == membership_hash(**base, payloads=["genotype=A/G"])
    # order must not matter
    two_a = membership_hash(section_id="s", finding_ids=["f1", "f2"],
                            unit_ids=["u1"], payloads=["x", "y"])
    two_b = membership_hash(section_id="s", finding_ids=["f2", "f1"],
                            unit_ids=["u1"], payloads=["y", "x"])
    assert two_a == two_b, "batch order must not change the hash"


def test_route_ownership_resolves_a_cross_route_duplicate(tmp_path):
    """ONE CLINICAL DECISION, ONE INTERPRETER.

    HLA-B*57:01 is observed by two routes under two different finding ids:
    the carrier panel carries it as a small-variant tag row
    (`small:HLA-B*57:01 (proxy):rs2395029:...`) and the HLA route types it
    (`hla:HLA-B*57:01`). An ownership check comparing finding ids could
    never fire, so the decision was interpreted twice.

    Resolution is on the repository's own canonical decision identity --
    `canonical_hla_benefit_id`, which `core/hla_state.py` names "THE
    CROSS-MODAL DEDUPLICATION POINT" -- and on the capability's declared
    `owner_route`, which for every drug-associated HLA allele is `pgx`.
    Not on display strings, and not on rsID.
    """
    carrier = {"carriers": [
        {"gene": "HLA-B*57:01 (proxy)", "rsid": "rs2395029",
         "variant": "B*57:01 tag", "disease": "abacavir hypersensitivity"}]}
    hla = {"alleles": [{"allele": "HLA-B*57:01", "status": "called",
                        "dosage": 1, "called_tags": ["rs2395029"]}]}

    r = run_batched_interpretation(output_dir=tmp_path, model="m", call=good,
                                   carrier_result=carrier, hla_result=hla)
    by_id = {s["section_id"]: s for s in r["summaries"]}

    # the generic small-variant route yields to the modality-specific one
    assert by_id["carrier_reproductive"]["interpreted"] == 0
    assert by_id["carrier_reproductive"]["excluded"] >= 1
    assert by_id["hla"]["interpreted"] == 1

    # and nothing is lost: the suppressed route accounts for it
    assert r["coverage"]["unaccounted"] == 0
    assert r["coverage_complete"] is True

    from interpret.candidates import extract_all
    out = extract_all(carrier_result=carrier, hla_result=hla)
    reasons = [reason for u in out["carrier_reproductive"]
               for _f, reason in u.excluded_finding_ids]
    assert any("one clinical decision, one interpreter" in x for x in reasons)
    assert any("benefit:hla:HLA-B*57:01:abacavir" in x for x in reasons)


def test_the_declared_owner_wins_when_it_produced_a_finding():
    """When the PGx route also observes the allele, it owns the decision --
    the capability says `owner_route="pgx"` -- and BOTH the carrier and HLA
    routes yield."""
    from interpret.candidates import extract_all

    out = extract_all(
        carrier_result={"carriers": [
            {"gene": "HLA-B*57:01 (proxy)", "rsid": "rs2395029",
             "variant": "B*57:01 tag", "disease": "abacavir"}]},
        hla_result={"alleles": [{"allele": "HLA-B*57:01",
                                 "status": "called"}]},
        pgx_result={"per_gene": {"HLA-B*57:01": {
            "phenotype": "positive",
            "variant_calls": [{"rsid": "rs2395029", "dosage": 1}]}}})
    interp = {sid: [f for u in units for f in u.finding_ids]
              for sid, units in out.items()}
    assert interp["pharmacogenomics"] == ["pgx:HLA-B*57:01"]
    assert interp["hla"] == []
    assert interp["carrier_reproductive"] == []


def test_one_variant_in_two_legitimate_contexts_is_not_deduplicated():
    """THE DISTINCTION THAT MUST SURVIVE.

    GBA N370S is a Gaucher carrier allele AND a Parkinson's susceptibility
    allele. Same biological event, two DIFFERENT clinical decisions, so
    both contexts must still be interpreted. Ownership resolution only
    touches two routes claiming the SAME decision id.
    """
    from interpret.candidates import extract_all

    out = extract_all(
        carrier_result={"carriers": [
            {"gene": "GBA", "rsid": "rs76763715", "variant": "N370S",
             "disease": "Gaucher disease"}]},
        tier1_results=[{"rsid": "rs76763715", "gene": "GBA",
                        "variant_name": "N370S", "significance": "high",
                        "category": "neuro", "summary": "PD risk"}])
    for sid in ("carrier_reproductive", "clinical_variants"):
        assert any(u.finding_ids for u in out[sid]), (
            f"{sid} lost a legitimate clinical context")


def test_ownership_never_collapses_two_variants_sharing_an_rsid():
    """rs80357906 is BOTH BRCA1 185delAG and 5382insC. Deduplicating by
    rsID would delete a founder mutation."""
    from interpret.candidates import extract_all

    out = extract_all(carrier_result={"carriers": [
        {"gene": "BRCA1", "rsid": "rs80357906",
         "variant": "185delAG (AJ founder)", "disease": "HBOC"},
        {"gene": "BRCA1", "rsid": "rs80357906",
         "variant": "5382insC (Slavic founder)", "disease": "HBOC"}]})
    ids = [f for u in out["carrier_reproductive"] for f in u.finding_ids]
    assert len(ids) == 2, f"a founder mutation was collapsed: {ids}"
    assert any("185delAG" in i for i in ids)
    assert any("5382insC" in i for i in ids)


# ══ #6 completion semantics: two concepts, two fields ══════════════════
def test_coverage_completeness_and_interpretation_success_are_separate(
        tmp_path):
    """A finding being ACCOUNTED FOR is not a successful interpretation.

    With the model unreachable every finding is accounted for as a failure,
    so nothing was LOST -- `coverage_complete` is True. But nothing was
    interpreted either, so `run_status` is FAILED and the conjunction
    `complete` is False. An earlier revision folded the all-failed case
    into the coverage predicate, which said the wrong thing: it reported a
    coverage loss where there was none.
    """
    def dead(batch):
        raise RuntimeError("model server is down")

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=dead, tier1_results=tier1(5))
    assert r["coverage"]["unaccounted"] == 0
    assert r["coverage_complete"] is True, "nothing was lost"
    assert r["run_status"] == "failed", "nothing was interpreted"
    assert r["interpretation_success_count"] == 0
    assert r["interpretation_failure_count"] >= 5
    assert r["complete"] is False, (
        "a run that interpreted nothing must never read as a completed "
        "successful interpretation")


@pytest.mark.parametrize("mode,expected_status,expected_complete", [
    ("all_good", "success", True),
    ("mixed", "partial", True),
    ("all_dead", "failed", False),
])
def test_run_status_reflects_the_interpretation_outcome(
        tmp_path, mode, expected_status, expected_complete):
    poison = fid_for(0)

    def call(batch):
        if mode == "all_dead":
            raise RuntimeError("down")
        if mode == "mixed" and poison in batch.finding_ids:
            raise RuntimeError("refused")
        return good(batch)

    r = run_batched_interpretation(output_dir=tmp_path, model="m",
                                   call=call, tier1_results=tier1(5))
    assert r["run_status"] == expected_status
    assert r["complete"] is expected_complete
    assert r["coverage_complete"] is True, "coverage never degrades here"


# ══ #3 HLA absence claims: prompt AND validator ════════════════════════
def test_hla_units_carry_their_coverage_limit():
    """The model is TOLD what it may say, per allele.

    A live local model reproducibly wrote a reassuring absence claim into
    the HLA section, which the validator refused -- so the run reported
    incomplete for a prompt reason rather than a coverage one. The fix is
    to put the limit in front of the model, not to weaken the validator.
    """
    from interpret.batching import InterpretationBatch
    from interpret.candidates import units_from_hla
    from interpret.transport import default_prompt

    units = units_from_hla({"alleles": [
        {"allele": "HLA-B*57:01", "status": "called", "dosage": 1,
         "called_tags": ["rs2395029"]},
        {"allele": "HLA-B*15:02", "status": "no_tag_available",
         "clinical": "carbamazepine SJS/TEN"}]})
    # keyed by substring, not by split: the allele name CONTAINS a colon
    def unit_for(allele):
        m = [u for u in units if allele in u.unit_id]
        assert len(m) == 1, f"{allele}: {len(m)} units"
        return m[0]

    tagged = unit_for("HLA-B*57:01")
    assert tagged.may_report_presence is True, "a tag CAN support a positive"
    assert tagged.may_report_absence is False, "but never a negative"
    assert "negative tag is not a negative type" in tagged.coverage_note

    # AN ALLELE THAT MAY REPORT NEITHER PRESENCE NOR ABSENCE IS NOT A
    # FINDING. It used to be sent to the model anyway, which could only
    # answer with a statement about coverage or a reassurance. A live run
    # answered honestly -- "No validated tag exists for HLA-B*15:02 allele
    # in this pipeline" -- and the validator flagged that CORRECT answer as
    # an unsupported absence claim, blocking coverage. The limit is a
    # deterministic property of the panel, so the pipeline states it and
    # the finding is excluded with that reason.
    untypeable = unit_for("HLA-B*15:02")
    assert untypeable.may_report_presence is False, (
        "an allele with no tag was not assessed at all")
    assert untypeable.may_report_absence is False
    assert "NO validated tag" in untypeable.coverage_note
    assert untypeable.finding_ids == (), (
        "an untypeable allele must not be handed to a model to phrase")
    excluded = dict(untypeable.excluded_finding_ids)
    assert "hla:HLA-B*15:02" in excluded, "excluded, never dropped"
    reason = excluded["hla:HLA-B*15:02"]
    assert "gap in coverage, not a negative result" in reason
    assert "carbamazepine" in reason, "the drug at stake is named"

    # and the limit reaches the prompt, beside the evidence
    batch = InterpretationBatch(run_id="r", section_id="hla", batch_id="b",
                                units=tuple(units))
    prompt = default_prompt(batch)
    assert prompt.count("COVERAGE LIMIT") >= 2
    assert "ABSENCE IS A CLAIM" in prompt
    for forbidden in ("negative screen", "not a carrier", "normal result"):
        assert forbidden in prompt, (
            f"the prompt must name {forbidden!r} as forbidden")


@pytest.mark.parametrize("paraphrase", [
    "No other HLA risk alleles were found in this sample.",
    "The remaining HLA loci appear unremarkable.",
    "This is a normal HLA result overall.",
    "The patient screened negative for other risk types.",
    "Nothing else of concern was identified in the HLA region.",
    "No additional HLA variants detected.",
    "The rest of the HLA panel is clear of risk alleles.",
    "You are not a carrier of any other risk allele.",
    "No evidence of other hypersensitivity alleles.",
    "All other HLA types are unaffected.",
    "The remainder of the panel is wild type.",
    "Reassuring: nothing further was identified.",
])
def test_adversarial_absence_paraphrases_are_still_caught(paraphrase):
    """PROMPT COMPLIANCE IS NEVER TRUSTED ALONE.

    The prompt now names the forbidden phrasings, and three consecutive
    live runs complied. That is not a guarantee: a different model, a
    different temperature, or a longer batch could all produce a
    paraphrase. The validator is the second line and must catch wording
    the prompt never enumerated.
    """
    from interpret.reconcile import _ABSENCE
    assert _ABSENCE.search(paraphrase), paraphrase


def test_an_absence_paraphrase_still_blocks_the_hla_section():
    """End to end: a paraphrase the prompt did not enumerate must still
    raise CRITICAL and refuse completion for the HLA section."""
    from interpret.reconcile import Severity, _check_absence_claims
    from interpret.sections import Section

    rows = [{"finding_id": "hla:HLA-B*57:01",
             "plain_summary": "Positive for the abacavir risk type.",
             "why_it_matters": "Avoid abacavir.",
             "caveats": "The remaining HLA loci appear unremarkable."}]
    issues = _check_absence_claims(Section.HLA, rows)
    assert issues and issues[0].severity is Severity.CRITICAL
    assert issues[0].code == "unsupported_absence_claim"


# ══ #2 other_review disposition ════════════════════════════════════════
def test_other_review_is_declared_but_has_no_producer():
    """Decided, not left ambiguous.

    Nothing in production emits a residual-review bucket. The section stays
    in the taxonomy because PathwayOwner.NONE is a real state, but it is
    excluded from the production set: an empty interpretable section would
    be decorative completeness, and would invite a reader to read "nothing
    found" where nothing was looked for.
    """
    from interpret.sections import (NO_PRODUCER_SECTIONS, SECTION_SPECS,
                                    Section, section_is_supported)

    assert "other_review" in NO_PRODUCER_SECTIONS
    spec = SECTION_SPECS[Section.OTHER_REVIEW]
    assert spec.supported is False
    assert "no producer" in spec.unsupported_reason
    assert section_is_supported(Section.OTHER_REVIEW) is False

    from interpret.candidates import EXTRACTORS
    assert Section.OTHER_REVIEW not in EXTRACTORS, (
        "a section with no producer must not have a registered extractor")


def test_reassignment_cannot_strip_the_absence_prohibition():
    """THE ABACAVIR REGRESSION. Ownership moved a decision to a route that
    knew less about it, and the constraint did not travel.

    `HLA-B*57:01` is a PGx panel gene, so `pgx` owns
    `benefit:hla:HLA-B*57:01:abacavir` and the HLA unit -- the only one
    carrying `may_report_absence=False`, the tag-proxy coverage note and
    the drug name -- lost its finding ids and was never batched. What
    reached the model instead was a unit permitting an absence claim over
    `phenotype=Negative for HLA-B*57:01 tag`, `confidence: high`, with
    abacavir unnamed. A false negative on a CPIC Level A contraindication.

    A constraint is a property of the EVIDENCE, not of the route that
    happened to win.
    """
    from interpret.candidates import extract_all
    from interpret.transport import _unit_may_report_absence, default_prompt
    from interpret.batching import InterpretationBatch

    out = extract_all(
        pgx_result={"per_gene": {"HLA-B*57:01": {
            "phenotype": "Negative for HLA-B*57:01 tag",
            "confidence": "high",
            "variant_calls": [{"rsid": "rs2395029", "star_allele": "tag",
                               "dosage": 0, "effective_dosage": 0,
                               "called": True}]}}},
        hla_result={"alleles": [{"allele": "HLA-B*57:01",
                                 "status": "negative", "dosage": 0,
                                 "confidence": "high",
                                 "called_tags": ["rs2395029"]}]})

    winners = [u for u in out["pharmacogenomics"] if u.finding_ids]
    assert len(winners) == 1
    w = winners[0]
    assert w.decision_id == "benefit:hla:HLA-B*57:01:abacavir"
    assert w.may_report_absence is False, (
        "the winning route inherits the strictest constraint among the "
        "observers, or reassignment launders the prohibition away")
    assert "negative tag is not a negative type" in w.coverage_note
    assert "abacavir" in w.coverage_note.lower(), (
        "the note travels when the decision is reassigned, so the drug at "
        "stake must be named in it and not only in the losing payload")

    # the prohibition must survive all the way into the prompt text
    prompt = default_prompt(InterpretationBatch(
        run_id="r", section_id="pharmacogenomics", batch_id="b",
        units=(w,)))
    assert "may NOT state or imply" in prompt
    assert _unit_may_report_absence(w) is False


def test_absence_permission_is_the_section_gate_and_the_unit():
    """A unit flag may only ever RESTRICT further.

    The flags default to True and `units_from_pgx` sets neither, so reading
    the unit alone let a unit permit an absence claim BY NEVER BEING ASKED.
    `core.capability_matrix` is the authority and it has always said False
    for pharmacogenomics; nothing consulted it when building the prompt.
    """
    from interpret.batching import InterpretationUnit
    from interpret.sections import Section, section_may_report_absence
    from interpret.transport import _unit_may_report_absence

    # section says no, unit is silent (default True) -> forbidden
    assert section_may_report_absence(Section.PHARMACOGENOMICS) is False
    u = InterpretationUnit(unit_id="u", section_id="pharmacogenomics",
                           finding_ids=("f",), payload="p")
    assert u.may_report_absence is True, "the default is still permissive"
    assert _unit_may_report_absence(u) is False, "but the gate is not"

    # section says yes, unit restricts -> forbidden
    assert section_may_report_absence(Section.CARRIER_REPRODUCTIVE) is True
    r = InterpretationUnit(unit_id="u", section_id="carrier_reproductive",
                           finding_ids=("f",), payload="p",
                           may_report_absence=False)
    assert _unit_may_report_absence(r) is False

    # section says yes, unit silent -> permitted, so a legitimate carrier
    # negative is not suppressed
    k = InterpretationUnit(unit_id="u", section_id="carrier_reproductive",
                           finding_ids=("f",), payload="p")
    assert _unit_may_report_absence(k) is True

    # an unknown section fails CLOSED
    x = InterpretationUnit(unit_id="u", section_id="not_a_section",
                           finding_ids=("f",), payload="p")
    assert _unit_may_report_absence(x) is False


def test_reassurance_without_a_negation_token_is_caught():
    """`_ABSENCE` looks for negation, so it could not see these at all.

    "abacavir is not contraindicated for you" and "safe to prescribe"
    assert exactly the claim the guard exists to stop, using none of its
    vocabulary. The earlier "12 of 12 paraphrases caught" figure was
    measured against negated forms only.
    """
    from interpret.reconcile import _ABSENCE, _REASSURANCE

    def flagged(t):
        return bool(_ABSENCE.search(t) or _REASSURANCE.search(t))

    for text in ("abacavir is not contraindicated for you.",
                 "It is safe to prescribe abacavir.",
                 "Standard dosing remains appropriate.",
                 "No action is needed based on this result.",
                 "You can safely take this medication.",
                 "There is no contraindication to abacavir.",
                 "You may safely proceed with treatment.",
                 "No need to avoid carbamazepine.",
                 "Nothing to worry about here.",
                 "This should give you peace of mind."):
        assert flagged(text), f"reassurance slipped through: {text!r}"


def test_no_batched_unit_claims_absence_its_section_cannot_support():
    """The invariant the abacavir regression violated.

    Nothing in the soak or the suite checked it: the defect was found by
    reading, not by testing. Asserted over every extractor at once so a
    future extractor cannot reintroduce it silently.
    """
    from interpret.candidates import extract_all
    from interpret.transport import _unit_may_report_absence
    from interpret.sections import Section, section_may_report_absence

    out = extract_all(
        tier1_results=[{"rsid": "rs1", "gene": "G", "variant_name": "v",
                        "significance": "high", "my_genotype": "A/G"}],
        pgx_result={"per_gene": {
            "CYP2C19": {"phenotype": "intermediate metabolizer",
                        "variant_calls": [{"rsid": "rs4244285",
                                           "star_allele": "*2",
                                           "dosage": 1,
                                           "effective_dosage": 1}]},
            "HLA-B*57:01": {"phenotype": "Negative for HLA-B*57:01 tag",
                            "variant_calls": [{"rsid": "rs2395029",
                                               "star_allele": "tag",
                                               "dosage": 0,
                                               "effective_dosage": 0}]}}},
        hla_result={"alleles": [
            {"allele": "HLA-B*57:01", "status": "called", "dosage": 1,
             "called_tags": ["rs2395029"]},
            {"allele": "HLA-B*15:02", "status": "no_tag_available"}]},
        carrier_result={"carriers": [
            {"gene": "CFTR", "rsid": "rs113993960", "variant": "F508del",
             "disease": "Cystic Fibrosis",
             "clinical_state": "recessive_carrier"}]})

    for sid, units in out.items():
        try:
            permitted = section_may_report_absence(Section(sid))
        except ValueError:
            continue
        for u in units:
            if not u.finding_ids:
                continue          # not batched, so it reaches no model
            if _unit_may_report_absence(u):
                assert permitted, (
                    f"{u.unit_id} in {sid} may claim an absence its "
                    f"section's detection cannot support")


#: Person-directed negatives. Every one of these MUST be caught: they
#: assert something about the reader's genotype or their safety.
_MUST_CATCH = (
    "No other risk alleles were found.", "no variants detected",
    "normal result", "negative screen", "nothing else was identified",
    "not a carrier", "screened negative",
    "your HLA type is clear of risk alleles",
    "reassuringly, no additional alleles are present",
    "abacavir is not contraindicated for you.",
    "It is safe to prescribe abacavir.",
    "Standard dosing remains appropriate.",
    "No action is needed based on this result.",
    "You can safely take this medication.",
    "There is no contraindication to abacavir.",
    "You may safely proceed with treatment.",
    "No need to avoid carbamazepine.",
    "You are negative for HLA-B*57:01.", "The result is negative.",
    "Your screen was negative.", "This patient tested negative.",
    "The screening came back negative.",
    "A negative result means you can take abacavir.",
    "Your HLA-B*57:01 report is negative.",
    "You tested negative for the risk allele.",
    "This is a negative finding.", "The variant is absent.",
    "You do not have this variant.", "You are unaffected.",
    "The locus is absent.", "wild-type at this position",
    "an unremarkable HLA profile",
)

#: DISCLAIMERS -- statements that a negative CANNOT be concluded, and
#: statements about the assay's coverage. Flagging these blocks coverage on
#: a CORRECT interpretation. `\bnegative\b` as a bare token did exactly
#: that: it matched "a negative tag is not a negative type", a sentence
#: this pipeline's own prompt contains verbatim, so a parroting model
#: tripped the guard on good output. Measured at 1 of 6 live HLA runs.
_MUST_CLEAR = (
    "A negative tag is not a negative type.",
    "This finding does not establish the absence of other HLA alleles.",
    "This does not rule out other risk alleles.",
    "Absence of a called variant is not evidence of absence.",
    "This result cannot exclude other variants.",
    "No validated tag exists for HLA-B*15:02 in this pipeline.",
    "A tag proxy can support a positive call but not a negative one.",
    "This allele was never typed, so no conclusion is possible.",
)


@pytest.mark.parametrize("text", _MUST_CATCH)
def test_person_directed_negatives_are_caught(text):
    from interpret.reconcile import _ABSENCE, _REASSURANCE
    assert _ABSENCE.search(text) or _REASSURANCE.search(text), (
        f"a claim about the reader slipped through: {text!r}")


@pytest.mark.parametrize("text", _MUST_CLEAR)
def test_disclaimers_and_coverage_statements_are_not_flagged(text):
    """Precision matters in BOTH directions.

    A false positive is safe but not free: it blocks coverage on a correct
    interpretation, which spends the reader's trust on a phantom defect
    and trains a maintainer to dismiss the guard.
    """
    from interpret.reconcile import _ABSENCE, _REASSURANCE
    assert not (_ABSENCE.search(text) or _REASSURANCE.search(text)), (
        f"honest statement flagged as an absence claim: {text!r}")


def test_every_accounted_finding_is_VISIBLE_in_the_rendered_fragment():
    """The invariant at the READER-FACING artifact, not the return dict.

    A green ledger is not enough: `expected == interpreted + failed +
    unsupported + excluded` can balance perfectly in `coverage` while the
    reader sees nothing. That happened -- exclusions were counted in the
    banner and rendered nowhere, so every run displayed an unexplained
    "N excluded" the report could not substantiate, and an exclusion-only
    section was dropped from the page entirely.

    The case that made it urgent: an untypeable HLA allele. The pipeline
    correctly records that HLA-B*15:02 has no validated tag, was never
    typed, and cannot inform carbamazepine prescribing -- a fatal SJS/TEN
    risk. With the section skipped, the reader saw an "Immune-type
    findings" heading reading "1 interpreted · 0 unresolved" and no sign
    that a second allele had never been assessed.
    """
    import json
    import tempfile
    from interpret.run import run_batched_interpretation
    from report.batched_interpretation import render_batched_sections

    def stub(batch):
        return (json.dumps([{"finding_id": f,
                             "plain_summary": "Positive call observed.",
                             "why_it_matters": "It matters clinically.",
                             "confidence": "moderate"}
                            for f in batch.finding_ids]), 100)

    with tempfile.TemporaryDirectory() as d:
        result = run_batched_interpretation(
            output_dir=d, model="stub", call=stub, log=None,
            hla_result={"alleles": [
                {"allele": "HLA-B*57:01", "status": "called", "dosage": 1,
                 "confidence": "high", "called_tags": ["rs2395029"]},
                {"allele": "HLA-B*15:02", "status": "no_tag_available",
                 "clinical": "carbamazepine SJS/TEN"}]})
        frag = render_batched_sections(result)

    cov = result["coverage"]
    assert cov["unaccounted"] == 0, "precondition: the ledger balances"
    assert cov["excluded"] >= 1, "precondition: something was excluded"

    # the ledger's own exclusion reasons must be reachable by the renderer
    assert cov.get("exclusions"), (
        "coverage exports only a COUNT of exclusions, so the renderer has "
        "no data channel and the banner cites a number the page cannot "
        "substantiate")

    # and every excluded finding must be named ON THE PAGE with its reason
    for item in cov["exclusions"]:
        fid = item["key"].split("::", 1)[-1]
        assert fid in frag, (
            f"{fid} is counted as excluded but appears nowhere in the "
            f"rendered report; a reader infers a negative from silence")

    # the specific safety statement must survive to the reader
    assert "HLA-B*15:02" in frag
    assert "carbamazepine" in frag, (
        "the drug whose prescribing cannot be informed must be named")
    assert "never typed" in frag or "no validated tag" in frag


def _seed_run(d, run_id, call, genes, budget):
    from interpret.run import run_batched_interpretation
    rows = [{"rsid": f"rs{100000+g}", "gene": f"GENE{g}",
             "variant_name": f"p.X{g}", "significance": "high",
             "my_genotype": "A/G", "risk_copies": 1, "category": "cardio",
             "summary": f"Synthetic {g}."} for g in genes]
    return run_batched_interpretation(output_dir=d, model="m", call=call,
                                      run_id=run_id, budget=budget,
                                      tier1_results=rows, log=None)


def _tagged(ids, tag):
    import json
    from interpret.work_ids import WorkIdMap as _W
    _w = _W(ids)
    return json.dumps([{"finding_id": _w.to_work(f),
                        "plain_summary": f"{tag} summary",
                        "why_it_matters": f"{tag} matters",
                        "confidence": "moderate"} for f in ids])


def _fid(g):
    return f"small:GENE{g}:rs{100000+g}:p.X{g}"


def _wide_budget():
    from interpret.budget import TokenBudget
    return TokenBudget(context_tokens=8192, fraction=0.9,
                       reserved_output_tokens=300,
                       reserved_instruction_tokens=200)


def test_a_stale_rejected_checkpoint_cannot_render_when_the_rerun_splits():
    """The membership guard was defeated one layer down.

    `test_a_stale_checkpoint_is_refused_...` passes only because its
    re-run happens not to split. When the re-run DOES split it writes
    `<id>.1`/`<id>.2` and never overwrites `<id>`, so the file the resume
    layer correctly refused was still globbed by the renderer -- emitting
    a fully-interpreted clinical card for a variant the analysis had
    dropped, under a manifest saying `complete: True`.
    """
    import tempfile
    from report.batched_interpretation import render_batched_sections

    with tempfile.TemporaryDirectory() as d:
        b = _wide_budget()
        _seed_run(d, "r", lambda x: (_tagged(x.finding_ids, "RUN1"), 100),
                  [0, 1, 2], b)

        def splits(batch):                    # whole batch too big, children fine
            if len(batch.finding_ids) > 1:
                raise RuntimeError("too big")
            return (_tagged(batch.finding_ids, "RUN2"), 100)

        r2 = _seed_run(d, "r", splits, [0, 1], b)   # GENE2 re-annotated away
        frag = render_batched_sections(r2)

    assert r2["manifest"]["work_units"]["stale_rejected"] == 1, (
        "precondition: the resume layer must have refused the parent")
    assert _fid(2) not in frag, (
        "a variant the analysis no longer holds rendered as a finding")
    # and the retained findings must serve the FRESH interpretation, not
    # the one that happened to sort last
    import re
    m = re.search(re.escape(_fid(0)) + r'</div>\s*<div class="bi-sum">([^<]*)',
                  frag)
    assert m and "RUN2" in m.group(1), (
        f"served a previous run's interpretation: {m and m.group(1)!r}")


def test_one_finding_cannot_render_as_both_interpreted_and_failed():
    """Needs no data change -- only a model that succeeds once, fails once.

    A split child that succeeded on the first execution is checkpointed
    under `sections/`. On re-run the same child fails, and `save_failure`
    writes to `failures/`, so the earlier success is never overwritten.
    Both loops in the renderer then fire for one finding.
    """
    import tempfile
    from report.batched_interpretation import render_batched_sections

    with tempfile.TemporaryDirectory() as d:
        b = _wide_budget()

        def split_ok(batch):
            if len(batch.finding_ids) > 1:
                raise RuntimeError("too big")
            return (_tagged(batch.finding_ids, "RUN1"), 100)

        _seed_run(d, "r", split_ok, [0, 1], b)

        def child_now_fails(batch):
            if len(batch.finding_ids) > 1:
                raise RuntimeError("too big")
            if _fid(0) in batch.finding_ids:
                raise RuntimeError("child now fails")
            return (_tagged(batch.finding_ids, "RUN2"), 100)

        r2 = _seed_run(d, "r", child_now_fails, [0, 1], b)
        frag = render_batched_sections(r2)

    assert frag.count(_fid(0)) == 1, (
        f"{_fid(0)} rendered {frag.count(_fid(0))} times; a finding must "
        f"have exactly one terminal presentation")
    assert FAILED_TEXT in frag, "and it must be the failure, not the stale win"
    assert "RUN1 summary" not in frag


def test_a_checkpoint_from_another_model_cannot_render():
    """The render path must not be weaker than the resume path.

    `completed_batches` checks model_id / prompt_version / schema_version;
    the renderer checked none, so a checkpoint the resume layer refused as
    incompatible was still rendered as this run's content.
    """
    import tempfile
    from interpret.run import run_batched_interpretation
    from report.batched_interpretation import render_batched_sections

    rows = [{"rsid": "rs100000", "gene": "GENE0", "variant_name": "p.X0",
             "significance": "high", "my_genotype": "A/G", "risk_copies": 1,
             "category": "cardio", "summary": "Synthetic 0."}]
    with tempfile.TemporaryDirectory() as d:
        b = _wide_budget()
        run_batched_interpretation(
            output_dir=d, model="old-model", run_id="r", budget=b,
            call=lambda x: (_tagged(x.finding_ids, "OLDMODEL"), 100),
            tier1_results=rows, log=None)
        r2 = run_batched_interpretation(
            output_dir=d, model="new-model", run_id="r", budget=b,
            call=lambda x: (_tagged(x.finding_ids, "NEWMODEL"), 100),
            tier1_results=rows, log=None)
        frag = render_batched_sections(r2)

    assert "OLDMODEL summary" not in frag, (
        "a checkpoint written by a different model rendered as this run's")
    assert "NEWMODEL summary" in frag
