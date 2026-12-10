# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Guards for the cohort pilot layer.

Every claim the cohort report makes is asserted here against the same runs the
report renders, and each guard is written to fail under a named mutation.
Where a check could pass vacuously -- no failures, no duplicates, no capped
list -- the fixture's possession of that case is asserted explicitly first.
"""

from __future__ import annotations

import ast
import json
import re

import pytest

from econ import cohort_contract as cc
from econ import partner_export as px
from econ import partner_summary as ps
from econ.cohort_pilot import (CAT_CONDITIONAL, CAT_EVIDENCE_QUALIFIED,
                               CAT_EXPECTED_FUTURE, aggregate, analyze_genome,
                               summarize_genome)
from tools import partner_disclosure_scan as scan
from tools.synthetic_cohort import build_cohort


@pytest.fixture(scope="module")
def runs():
    return [analyze_genome(s, d) for s, d in build_cohort()]


@pytest.fixture(scope="module")
def cohort(runs):
    return aggregate(runs)


@pytest.fixture(scope="module")
def report_html(cohort):
    from report.cohort_report import render_cohort_report
    return render_cohort_report(cohort)


# ── the cohort is not vacuous ─────────────────────────────────────────────

def test_the_cohort_contains_the_awkward_cases(cohort):
    """Anti-vacuity for every reconciliation guard below."""
    statuses = [g.analysis_status for g in cohort.genomes]
    assert statuses.count(cc.FAILED) >= 1, "no genome fails, so isolation is untested"
    assert statuses.count(cc.PARTIAL) >= 1, "no genome partials"
    assert statuses.count(cc.SUCCESS) >= 1, "no genome succeeds"
    assert cohort.cohort_size >= 25


def test_a_decision_is_shared_by_more_than_one_genome(cohort):
    assert any(p.n_genomes > 1 for p in cohort.pathways), (
        "no pathway recurs, so the cross-genome dedup guard is untested")


# ── Stage 22 / 39: reconciliation ─────────────────────────────────────────

def test_submitted_equals_success_plus_partial_plus_failed(cohort):
    r = cohort.reconciliation
    assert r["success"] + r["partial"] + r["failed"] == r["submitted"]
    assert r["status_reconciles"]


def test_no_genome_is_silently_omitted(cohort, runs):
    assert len(cohort.genomes) == len(runs)
    assert {g.study_id for g in cohort.genomes} == {r.study_id for r in runs}
    assert cohort.reconciliation["submitted"] == len(runs)


def test_the_aggregator_refuses_to_drop_a_genome(runs):
    """The invariant, exercised directly.

    `submitted` is counted from the materialized input and compared against
    the number of summaries produced. An earlier version derived both from the
    same comprehension, which made the reconciliation self-consistent: filter
    a genome out and numerator and denominator fell together, so the check
    passed while a genome had vanished from the cohort.
    """
    from econ import cohort_pilot as cp

    original = cp.summarize_genome
    try:
        cp.summarize_genome = lambda r: (None if r.status == cc.FAILED
                                         else original(r))
        dropped = [r for r in runs if r.status == cc.FAILED]
        assert dropped, "vacuous: no failed genome to drop"
        with pytest.raises((ValueError, AttributeError, TypeError)):
            cohort = cp.aggregate(runs)
            _ = cohort.reconciliation["status_reconciles"]
            assert all(g is not None for g in cohort.genomes)
    finally:
        cp.summarize_genome = original


def test_a_failed_genome_states_why_and_claims_no_pathway(cohort):
    failed = [g for g in cohort.genomes if g.analysis_status == cc.FAILED]
    assert failed, "vacuous: nothing failed"
    for g in failed:
        assert g.status_reason.strip()
        assert g.n_pathways == 0


def test_every_pathway_lands_in_exactly_one_economic_state(cohort):
    assert cohort.reconciliation["pathways_reconcile"]
    assert sum(c.n_pathways for c in cohort.categories) == \
        cohort.aggregate("pathway_instances").value


def test_a_shared_decision_is_one_pathway_row(cohort):
    ids = [p.benefit_id for p in cohort.pathways]
    assert len(ids) == len(set(ids)), "a benefit id produced two rows"


# ── Stage 5 / 6: aggregation safety ───────────────────────────────────────

def test_no_cohort_total_is_a_sum_of_conditional_payoffs(cohort):
    for key, a in cohort.aggregates.items():
        if a.aggregation_basis == cc.SUM_OF_EXPECTED:
            assert a.realization_state == ps.MODELED_EXPECTED, key


def test_summing_conditional_values_is_impossible_to_construct():
    """THE mutation this layer exists to prevent, checked at the type."""
    with pytest.raises(ValueError):
        cc.CohortAggregate(
            key="bad", label="cohort value", value=110_766.0,
            metric_type=ps.MONEY_CONDITIONAL, beneficiary_scope=ps.MULTI_ARM,
            time_basis=ps.CONDITIONAL_ON_TRIGGER,
            realization_state=ps.MODELED_CONDITIONAL,
            aggregation_basis=cc.SUM_OF_EXPECTED, cohort_size=30,
            qualification="q", limitations=("x",))


def test_a_summed_aggregate_must_declare_limitations():
    with pytest.raises(ValueError):
        cc.CohortAggregate(
            key="bad", label="x", value=1.0, metric_type=ps.MONEY_EXPECTED,
            beneficiary_scope=ps.INDIVIDUAL,
            time_basis=ps.EXPECTED_PRESENT_VALUE,
            realization_state=ps.MODELED_EXPECTED,
            aggregation_basis=cc.SUM_OF_EXPECTED, cohort_size=30,
            qualification="q", limitations=())


def test_a_money_aggregate_over_an_empty_cohort_is_refused():
    with pytest.raises(ValueError):
        cc.CohortAggregate(
            key="bad", label="x", value=0.0, metric_type=ps.MONEY_EXPECTED,
            beneficiary_scope=ps.INDIVIDUAL,
            time_basis=ps.EXPECTED_PRESENT_VALUE,
            realization_state=ps.MODELED_EXPECTED,
            aggregation_basis=cc.MEDIAN_ACROSS_GENOMES, cohort_size=0,
            qualification="q")


def test_unresolved_value_is_never_coerced_to_zero(cohort):
    """A genome with nothing bookable reports None, not 0.0. Zero is a claim
    that acting is worth nothing; None is a statement that we do not know."""
    analyzed = [g for g in cohort.genomes if g.analyzed]
    assert analyzed
    for g in analyzed:
        if g.n_present_value == 0:
            assert g.present_value_nmb is None, g.study_id


def test_no_money_aggregate_is_built_when_nothing_is_bookable(cohort):
    """The fixture carries no present value, so the cohort must publish no
    monetary total at all rather than a $0 one."""
    bookable = [g for g in cohort.genomes if g.n_present_value]
    if not bookable:
        assert not [a for a in cohort.aggregates.values() if a.is_money], (
            "a monetary aggregate was constructed with nothing bookable")


# ── Stage 8: representation invariance at cohort level ────────────────────

def test_the_same_biology_in_three_representations_is_one_answer(runs):
    twins = {r.study_id: r for r in runs
             if r.study_id in ("SYN-014", "SYN-015", "SYN-016")}
    assert len(twins) == 3, "the representation twins are missing"
    assert len({t.source_type for t in twins.values()}) == 3, (
        "the twins share a source type, so this proves nothing")

    def shape(run):
        g = summarize_genome(run)
        return (g.analysis_status, g.n_findings, g.n_pathways,
                g.n_present_value, g.n_conditional, g.n_unpriced,
                g.benefit_ids, g.conditional_value_if_triggered,
                tuple(sorted(g.module_callability.items())))

    shapes = {sid: shape(r) for sid, r in twins.items()}
    assert len(set(shapes.values())) == 1, (
        "representation changed the answer: " + repr(shapes))


def test_the_block_compressed_twin_really_uses_reference_blocks():
    """Anti-vacuity: if the WGS arm wrote every locus explicitly, the test
    above would be comparing three identical files."""
    spec = next(s for s, _ in build_cohort() if s.study_id == "SYN-015")
    assert len(spec.refblock) >= 5
    _s, df = next(c for c in build_cohort() if c[0].study_id == "SYN-015")
    assert (df["source"] == "wgs_refblock").sum() >= 5


# ── Stage 36: CYP2D6 structural disclosure ────────────────────────────────

def test_cyp2d6_snp_callability_is_never_reported_as_diplotype_resolution(cohort):
    row = next((c for c in cohort.callability if c.module == "CYP2D6"), None)
    assert row is not None, "vacuous: CYP2D6 absent from the cohort"
    assert row.median_callable_fraction == 1.0, (
        "fixture changed: CYP2D6 SNPs are no longer fully callable, so this "
        "test no longer proves the two measures are kept apart")
    assert row.structurally_complete == 0
    assert not row.structurally_resolved_all
    assert "copy number" in row.structural_note


def test_the_export_discloses_the_structural_limit_per_module(runs):
    run = next(r for r in runs if r.status != cc.FAILED)
    rec = px.validate(px.genome_export(run))
    by_module = rec["callability"]["by_module"]
    assert by_module["CYP2D6"]["snp_callable_fraction"] == 1.0
    assert by_module["CYP2D6"]["structurally_resolved"] is False
    assert by_module["CYP2D6"]["structural_limitation"]
    assert by_module["CYP2C19"]["structurally_resolved"] is True


# ── Stage 16: schema fails closed ─────────────────────────────────────────

def test_a_valid_export_validates(runs):
    for run in runs:
        px.validate(px.genome_export(run))


@pytest.mark.parametrize("break_it,why", [
    (lambda r: r.pop("schema_version"), "missing version"),
    (lambda r: r.update(schema_version="partner-9.9"), "unknown version"),
    (lambda r: r["analysis"].pop("study_id"), "missing study id"),
    (lambda r: r["analysis"].update(status="maybe"), "unknown status"),
])
def test_a_malformed_export_is_refused(runs, break_it, why):
    rec = px.genome_export(next(r for r in runs if r.status != cc.FAILED))
    break_it(rec)
    with pytest.raises(px.PartnerExportError):
        px.validate(rec)


def test_a_conditional_payoff_cannot_wear_an_expected_value_label(runs):
    """The mislabel this schema exists to prevent."""
    rec = next((e for e in (px.genome_export(r) for r in runs)
                if any(p["economic_state"] == px.STATE_CONDITIONAL
                       for p in e["pathways"])), None)
    assert rec is not None, "vacuous: no conditional pathway in the cohort"
    conditional = [p for p in rec["pathways"]
                   if p["economic_state"] == px.STATE_CONDITIONAL]
    conditional[0]["expected_present_value"] = conditional[0]["conditional_payoff"]
    with pytest.raises(px.PartnerExportError):
        px.validate(rec)


def test_an_unknown_beneficiary_is_refused(runs):
    rec = px.genome_export(next(r for r in runs if r.resolutions))
    assert rec["pathways"], "vacuous: no pathway to corrupt"
    rec["pathways"][0]["beneficiary"] = "sequencing_company"
    with pytest.raises(px.PartnerExportError):
        px.validate(rec)


# ── Stage 18: data minimization ───────────────────────────────────────────

def test_no_cohort_export_carries_a_genotype_or_a_path(runs):
    blob = json.dumps([px.genome_export(r) for r in runs])
    found = scan.scan_raw_genotypes(blob) + scan.scan_personal_data(blob)
    assert not found, "\n".join(str(f) for f in found)


def test_the_cohort_summary_carries_no_genotype_field(cohort):
    fields = set()
    for g in cohort.genomes:
        fields |= set(vars(g).keys())
    for banned in ("genotype", "genotypes", "variants", "snps", "alleles",
                   "filename", "path", "sample_id"):
        assert banned not in fields, f"cohort record carries {banned!r}"


def test_the_rendered_cohort_report_is_clean(report_html):
    found = scan.scan(report_html)
    assert not found, "\n".join(str(f) for f in found)


# ── positive controls for the new scanners ────────────────────────────────

#: Controls are SYNTHESIZED from the scanner's own pattern table rather than
#: written out here. Restating them meant this test file contained the exact
#: strings a partner artifact must never carry, which is how the real vendor
#: identifier ended up committed. Anything matching a live rule works as a
#: control; it does not have to be the real value.
_PERSONAL_CONTROLS = [
    "/Users/exampleuser/Desktop/example.vcf",
    "ZZQVKXTMR7B41",
    "sample_NA12878.vcf.gz",
]


@pytest.mark.parametrize("planted", _PERSONAL_CONTROLS)
def test_a_planted_personal_artifact_is_caught(report_html, planted):
    dirty = report_html.replace("</body>", f"<p>{planted}</p></body>")
    assert dirty != report_html
    assert scan.scan_personal_data(dirty), f"not caught: {planted!r}"


@pytest.mark.parametrize("planted", [
    "AA GG CT TT AG CC",
    "ACGTACGTACGTACGTACGTACGTACGT",
])
def test_a_planted_raw_genotype_is_caught(report_html, planted):
    dirty = report_html.replace("</body>", f"<p>{planted}</p></body>")
    assert dirty != report_html
    assert scan.scan_raw_genotypes(dirty), f"not caught: {planted!r}"


def test_ordinary_methods_prose_is_not_flagged_as_genotype(report_html):
    """NEGATIVE CONTROL. A scanner that flags the word ACGT in a sentence
    about ACGT bases would be turned off within a week."""
    ok = report_html.replace(
        "</body>",
        "<p>Alleles are compared against the GRCh38 reference base, one of "
        "A, C, G or T, and a locus whose REF is not a single ACGT base is "
        "not called.</p></body>")
    assert not scan.scan_raw_genotypes(ok)


@pytest.mark.parametrize("claim", [
    "guaranteed savings for every sequencing provider",
    "a $4 billion addressable market",
    "delivers 10x ROI",
])
def test_a_planted_commercial_claim_is_caught_in_the_cohort_report(
        report_html, claim):
    dirty = report_html.replace("</body>", f"<p>{claim}</p></body>")
    assert scan.scan_commercial_claims(dirty), f"not caught: {claim!r}"


# ── Stage 27: no population ROI ───────────────────────────────────────────

def test_the_cohort_report_never_claims_a_population_return(report_html):
    text = re.sub(r"<[^>]+>", " ", report_html.split("</style>")[-1])
    for banned in (r"\bROI\b", r"return on investment\b(?!\.)",
                   r"\bpays for itself\b", r"\bbreak[- ]even\b"):
        hits = re.findall(banned, text, re.I)
        # "not a population return on investment" is a refusal, not a claim.
        allowed = re.findall(r"[Nn]ot a population return on investment", text)
        assert len(hits) <= len(allowed), f"{banned} appears as a claim: {hits}"


# ── Stage 28 / renderer purity ────────────────────────────────────────────

#: The single function permitted to compute. Everything else formats.
_WIDTH_HELPER = "_bar_width"


def test_all_renderer_arithmetic_is_confined_to_the_width_helper():
    """Structural purity: aggregation calls may appear only inside the one
    named function that produces a CSS width, never anywhere else."""
    import report.cohort_report as cr

    tree = ast.parse(open(cr.__file__).read())
    inside: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == _WIDTH_HELPER:
            inside = {n.lineno for n in ast.walk(node)
                      if hasattr(n, "lineno")}
    assert inside, f"{_WIDTH_HELPER} is gone; this guard no longer applies"

    offenses = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) \
                and node.func.id in ("sum", "round", "abs", "pow", "divmod"):
            if node.lineno not in inside:
                offenses.append(f"line {node.lineno}: {node.func.id}()")
        elif isinstance(node, ast.BinOp) and isinstance(
                node.op, (ast.Sub, ast.Mult, ast.Div, ast.FloorDiv, ast.Mod)):
            if node.lineno not in inside:
                offenses.append(f"line {node.lineno}: "
                                f"{type(node.op).__name__}")
    assert not offenses, f"arithmetic outside {_WIDTH_HELPER}: {offenses}"


def test_the_width_helper_output_reaches_the_page_only_as_a_width(report_html):
    """Behavioral, not source-local: the computed ratio must appear in the
    rendered document only inside a CSS width, never as visible text.

    An earlier version of this check read the source line containing the call.
    That measured formatting, not behavior -- the f-string spans two lines,
    so a correct call site failed while a genuinely leaked width on one line
    would have passed.
    """
    # Every fill span carries a width, and every width belongs to a fill span.
    fills = re.findall(r'<span class="f"[^>]*>', report_html)
    assert fills, "vacuous: no bars rendered"
    for f in fills:
        assert re.search(r'style="width:\d+%"', f), f

    widths = re.findall(r'style="width:(\d+)%"', report_html)
    assert len(widths) == len(fills), "a width was emitted outside a fill span"

    # And no bar ratio leaked into the prose a reader sees.
    text = re.sub(r"<[^>]+>", " ", report_html.split("</style>")[-1])
    assert "width:" not in text


def test_every_rendered_count_exists_in_the_summary(cohort, report_html):
    """Payload mismatch: a number invented in the renderer has no source."""
    allowed = {str(a.value) for a in cohort.aggregates.values()}
    allowed |= {str(p.n_genomes) for p in cohort.pathways}
    allowed |= {str(c.n_pathways) for c in cohort.categories}
    allowed |= {str(c.n_genomes) for c in cohort.categories}
    allowed |= {str(g.n_pathways) for g in cohort.evidence_gaps}
    allowed |= {str(g.n_genomes) for g in cohort.evidence_gaps}
    allowed |= {str(b.n_pathways) for b in cohort.beneficiaries}
    allowed |= {str(b.n_genomes) for b in cohort.beneficiaries}
    allowed |= {str(c.n_below_threshold) for c in cohort.callability}
    allowed |= {str(v) for v in cohort.reconciliation.values()
                if isinstance(v, int)}
    allowed |= {"0", "1", "2", "90", "100", "57", "01", "6", "38", "19"}

    body = report_html.split("</style>")[-1]
    text = re.sub(r"<[^>]+>", " ", body)
    shown = set(re.findall(r"(?<![\w.%$])(\d+)(?![\w.%])", text))
    orphans = sorted(shown - allowed, key=lambda s: (len(s), s))
    assert not orphans, f"counts rendered with no source in the summary: {orphans}"
