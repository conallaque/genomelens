# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The genome-specific economic result must reach the sheet a human reads.

WHAT WAS WRONG
--------------
`ReferenceCase` is documented in report/payload.py as "the canonical
genome-specific deterministic result", and it demonstrably responds to the
genome. Measured on the GIAB Ashkenazim trio at HEAD:

    HG002   NMB   $957   ICER $27,734/QALY
    HG003   NMB $2,295   ICER undefined - DOMINANT (incremental cost -$115)
    HG004   NMB   $937   ICER  $8,286/QALY

Over the same three runs the curated individual subset returned a bit-identical
$5,937. Until this change the varying figure was computed, written to
economics-payload.json, and rendered in NO html sheet, so every human-readable
artifact led with the one number that does not move with the genome. The fix is
not arithmetic: `econ_payload` was already in scope at the render call in
pipeline.py and the sheet simply never asked for it.

WHAT THIS LOCKS
---------------
That the reference case reaches both sheets, appears ABOVE the curated subset,
is never added to it, and - the part most likely to rot - that its absence
renders as an explicit refusal rather than as $0. A $0 headline would read as
"acting on this genome is worth nothing" when the truth is that the model did
not run, which is the fail-closed rule this codebase is built on.

Fixtures are dataclasses, not GIAB VCFs, so this runs in CI with no data files.
See artifacts/GIAB-TRIO-BENCHMARK.md.
"""
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from report.pages.economics.personal_sheet import (_canonical_econ_block,  # noqa: E402
                                                   render_economic_analysis_html)
from report.payload import (EconomicsReportPayload, PersonalView,  # noqa: E402
                            ReferenceCase, ReportMetadata, Uncertainty)
from test_individual_arm_scope import _arm                         # noqa: E402


def _text(html: str) -> str:
    html = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", html, flags=re.S | re.I)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def _payload(*, nmb, icer, dominance, canonical, n_std, psa=1500,
             p_ce=0.8613, p_cs=0.5567, inc_cost=-115.0, inc_qalys=0.0218):
    p = EconomicsReportPayload()
    p.reference_case = ReferenceCase(
        available=True,
        strategy="Act on genomic findings vs. usual care",
        incremental_cost=inc_cost, incremental_qalys=inc_qalys,
        medical_cost_averted=1040.0, nmb=nmb, icer=icer,
        icer_note=("not defined — strategy dominates or is dominated"
                   if icer is None else ""),
        dominance_status=dominance, wtp=100000.0, horizon_years=10.0,
        discount_rate=0.03)
    p.personal_view = PersonalView(canonical_total_expected_nmb=canonical,
                                   n_findings_standardized=n_std)
    p.uncertainty = Uncertainty(psa_available=bool(psa), psa_iterations=psa,
                                psa_mean_nmb=2228.0,
                                probability_cost_effective=p_ce,
                                probability_cost_saving=p_cs,
                                probability_claims_qualified=True)
    p.metadata = ReportMetadata(perspective="healthcare sector")
    return p


# The measured trio, so a failure names a genome rather than a fixture.
TRIO = {
    "HG002": dict(nmb=957.0, icer=27734.0,
                  dominance="cost-effective at $100,000/QALY",
                  canonical=1239.0, n_std=5, inc_cost=367.0, inc_qalys=0.0132),
    "HG003": dict(nmb=2295.0, icer=None,
                  dominance="dominant (more health, less cost)",
                  canonical=3588.0, n_std=6),
    "HG004": dict(nmb=937.0, icer=8286.0,
                  dominance="cost-effective at $100,000/QALY",
                  canonical=765.0, n_std=4, inc_cost=85.0, inc_qalys=0.0102),
}


@pytest.mark.parametrize("name", sorted(TRIO))
def test_the_reference_case_reaches_the_sheet(name):
    """Requirement 2: canonical values appear in economic_analysis.html."""
    spec = TRIO[name]
    t = _text(render_economic_analysis_html(_arm(25), file_label=name,
                                            payload=_payload(**spec)))
    assert "Genome-specific reference-case economics" in t
    assert f"{spec['nmb']:,.0f}" in t
    # §33: the standardized pathways are counted, not totaled -- each is
    # UNRESOLVED, and a sum across them is not a quantity.
    assert f"{spec['canonical']:,.0f}" not in t
    assert f"Standardized pathways: {spec['n_std']}" in t
    assert "not totaled" in t


def test_the_qualified_headline_leads_then_the_reference_case_then_items():
    """Hierarchy, §33. The qualified headline leads; the pooled reference
    case follows as a model output with its state; the personal-sheet items
    come last and are not totaled. The "Curated individual subset" total
    this used to place third is retired."""
    t = _text(render_economic_analysis_html(
        _arm(25), payload=_payload(**TRIO["HG003"])))
    i_head = t.find("A. Qualified personal medical value")
    i_canon = t.find("Genome-specific reference-case economics")
    i_items = t.find("Additional individual-health model outputs")
    assert -1 < i_head < i_canon < i_items
    assert "Curated individual subset" not in t


def test_canonical_and_legacy_are_never_summed():
    """Requirement 5. $2,295 + $5,937 = $8,232 must appear nowhere."""
    t = _text(render_economic_analysis_html(
        _arm(25), payload=_payload(**TRIO["HG003"])))
    assert "8,232" not in t
    assert "9,525" not in t          # canonical 3,588 + legacy 5,937
    assert "never summed" in t or "not added to it" in t


def test_the_reference_case_varies_across_materially_different_genomes():
    """Requirement 1. Distinct fixtures must not collapse to one rendering."""
    seen = set()
    for name, spec in TRIO.items():
        t = _text(render_economic_analysis_html(_arm(25), file_label=name,
                                                payload=_payload(**spec)))
        # The label carries "reference-case ... (pooled)" so it cannot be
        # confused with the canonical pathway sum; match on that.
        m = re.search(r"\$([\d,]+) reference-case net\s+monetary benefit", t)
        assert m, f"{name}: no reference-case headline found in: {t[:200]!r}"
        seen.add(m.group(1))
    assert len(seen) == 3, f"reference case did not vary: {seen}"


def test_a_missing_reference_case_fails_closed_rather_than_rendering_zero():
    """Requirement 7. Unsupported is not $0. This is the load-bearing test."""
    t = _text(render_economic_analysis_html(_arm(25),
                                            payload=EconomicsReportPayload()))
    assert "Not available for this input" in t
    assert "not $0" in t
    assert "refusal, not a valuation" in t
    assert "$0 net monetary" not in t


def test_dominance_renders_as_dominant_and_not_as_a_zero_icer():
    """Requirement 8. icer=None formatted naively becomes "$0/QALY", which
    inverts the result: dominant is the strongest outcome available."""
    t = _text(render_economic_analysis_html(
        _arm(25), payload=_payload(**TRIO["HG003"])))
    assert "DOMINANT" in t
    assert "$0/QALY" not in t


def test_a_defined_icer_is_not_mislabelled_dominant():
    """The converse of the above, so the branch cannot be made unconditional."""
    t = _text(render_economic_analysis_html(
        _arm(25), payload=_payload(**TRIO["HG002"])))
    assert "$27,734" in t
    assert "DOMINANT" not in t


def test_the_standardized_contributor_count_is_reported_without_a_total():
    """Requirement 9 said a sum needs its denominator. §33 retires the sum:
    the pathways are each UNRESOLVED, so the count is reported alone."""
    t = _text(render_economic_analysis_html(
        _arm(25), payload=_payload(**TRIO["HG003"])))
    assert "Standardized pathways: 6" in t and "not totaled" in t
    assert "3,588" not in t


def test_absent_psa_is_reported_as_uncharacterised_not_as_certainty():
    """Zero simulations must not read as zero uncertainty."""
    spec = dict(TRIO["HG002"], psa=0)
    t = _text(render_economic_analysis_html(_arm(25), payload=_payload(**spec)))
    assert "uncharacterized uncertainty" in t
    assert "probabilistic simulations" not in t


def test_psa_probabilities_and_perspective_are_disclosed():
    """A cost-effectiveness claim without its threshold is not a claim."""
    t = _text(render_economic_analysis_html(
        _arm(25), payload=_payload(**TRIO["HG003"])))
    assert "1,500" in t and "probabilistic simulations" in t
    assert "86.1%" in t
    assert "healthcare sector" in t
    assert "$100,000" in t
    assert "not observed savings" in t


def test_the_sheet_still_renders_without_a_payload():
    """Absent payload degrades; it must not raise or fabricate a figure."""
    t = _text(render_economic_analysis_html(_arm(25), file_label="x"))
    assert "Genome-specific reference-case economics" not in t
    # The $5,937 this fixture used to produce was two collapsed second-path
    # items (test_individual_arm_scope.py). Nothing is booked, and the sheet
    # says so instead of printing a figure.
    assert "5,937" not in t
    assert "None of the 27 modeled economic records could be monetized" in t


def test_the_block_is_empty_rather_than_speculative_when_payload_is_none():
    assert _canonical_econ_block(None) == ""


@pytest.mark.parametrize("name", sorted(TRIO))
def test_the_reference_case_survives_into_the_consolidated_sheet(name):
    """Requirement 3: canonical values appear in economics.html too.

    The consolidated page LIFTS the sheet's body rather than re-rendering it,
    so propagation is structural -- but "structural" was also true of the
    scope disclosure, and asserting it is what stops a future change to the
    lifting regex from silently dropping the primary economic result from the
    one page a reader is pointed at.
    """
    from pipeline import _build_consolidated_econ_page

    sheet = render_economic_analysis_html(_arm(25), file_label=name,
                                          payload=_payload(**TRIO[name]))
    page = _build_consolidated_econ_page(
        "<html><body><h1>report</h1></body></html>", sheet, name)
    t = _text(page)
    assert "A. Qualified personal medical value" in t
    assert "Genome-specific reference-case economics" in t
    assert f"{TRIO[name]['nmb']:,.0f}" in t
    assert "Additional individual-health model outputs" in t


# ─────────────────────────────────────────────────────────────────────────────
# The main report and PDF as a STANDALONE artifact
#
# report.pdf is rendered from report.html, not from economic_analysis.html, so
# the sheet's canonical block never reached the PDF. "The PDF does not
# contradict the sheets" is a weaker claim than "the PDF states the primary
# result": a reader opening only the PDF saw the reference-case NMB without the
# canonical total, the ICER or the standardized-pathway count. These lock the
# headline into the main report, at an explicit slot, exactly once.
# ─────────────────────────────────────────────────────────────────────────────

from report.renderers import (CANONICAL_ECON_SLOT,                  # noqa: E402
                              render_canonical_economic_summary)


@pytest.mark.parametrize("name", sorted(TRIO))
def test_the_main_report_carries_the_canonical_headline(name):
    spec = TRIO[name]
    t = _text(render_canonical_economic_summary(_payload(**spec)))
    assert "Genome-specific reference-case economics" in t or \
           "Genome-specific economics" in t
    assert f"{spec['nmb']:,.0f}" in t, "canonical NMB missing from main report"
    assert str(spec["n_std"]) in t, "standardized pathway count missing"
    assert "healthcare sector" in t, "perspective missing"
    assert "100,000" in t, "WTP threshold missing"
    assert "10 yr" in t or "10 year" in t, "time horizon missing"


def test_the_main_report_headline_reports_dominance_as_dominant():
    t = _text(render_canonical_economic_summary(_payload(**TRIO["HG003"])))
    assert "DOMINANT" in t
    assert "$0/QALY" not in t


def test_the_main_report_headline_does_not_infer_dominance_from_a_null_icer():
    """`icer=None` alone must not print DOMINANT; the status field decides.

    A dominated strategy also has no defined ICER. Inferring the strongest
    result from a missing number would invert the weakest one.
    """
    spec = dict(TRIO["HG003"], icer=None, dominance="")
    t = _text(render_canonical_economic_summary(_payload(**spec)))
    assert "DOMINANT" not in t
    assert "not defined" in t


def test_the_main_report_headline_fails_closed():
    t = _text(render_canonical_economic_summary(EconomicsReportPayload()))
    assert "Not available for this input" in t
    assert "not $0" in t
    assert "$0" not in t.replace("not $0", "")


def test_the_main_report_headline_renders_nothing_without_a_payload():
    assert render_canonical_economic_summary(None) == ""


def test_the_main_report_prints_no_curated_total_and_lists_items():
    """§33: no total across categories. The curated subset used to print one
    figure here; it is retired, and each personal-sheet item appears on its
    own line with its state instead."""
    p = _payload(**TRIO["HG003"])
    p.personal_view.total_health_economic_value = 5937.0
    p.personal_view.scope_disclosure = (
        "Reflects 2 of 28 modeled economic records — not a "
        "person-specific total.")
    p.qualified_economics = {"results": [
        {"benefit_id": "legacy:personal:metabolic:dpp", "value": 7968.0,
         "qualification": "unresolved", "reasons": ["no source"]}]}
    t = _text(render_canonical_economic_summary(p))
    assert not re.search(r"5,?937", t), "the curated total, in any format"
    assert "dpp: $7,968" in t and "UNRESOLVED" in t
    assert "not totaled" in t


def test_the_curated_total_never_appears_without_its_disclosure():
    """No disclosure -> the legacy figure is withheld, not shown bare."""
    p = _payload(**TRIO["HG003"])
    p.personal_view.total_health_economic_value = 5937.0
    p.personal_view.scope_disclosure = ""
    t = _text(render_canonical_economic_summary(p))
    assert "5,937" not in t, (
        "the curated total rendered with no statement of its scope")


def test_the_template_exposes_a_stable_injection_slot():
    """Injection is at a named slot, not a regex over generated HTML."""
    from report import renderers
    src = renderers.source_text()
    assert CANONICAL_ECON_SLOT, "no slot constant defined"
    # once as the constant, once in the body template
    assert src.count(CANONICAL_ECON_SLOT) >= 2


def test_injection_is_idempotent_and_yields_exactly_one_block():
    """Re-running the pipeline must not stack a second headline."""
    sec = render_canonical_economic_summary(_payload(**TRIO["HG003"]))
    page = f"<html><body>{CANONICAL_ECON_SLOT}<p>x</p></body></html>"
    once = page.replace(CANONICAL_ECON_SLOT, sec, 1)
    assert once.count('id="canonical-economics"') == 1
    # the pipeline guard: already-injected HTML is left alone
    assert 'id="canonical-economics"' in once
    twice = (once.replace(CANONICAL_ECON_SLOT, sec, 1)
             if CANONICAL_ECON_SLOT in once else once)
    assert twice.count('id="canonical-economics"') == 1


@pytest.mark.parametrize("name", sorted(TRIO))
def test_all_four_surfaces_agree_on_the_headline_from_one_fixture(name):
    """payload -> sheet -> consolidated page -> main report/PDF surface.

    One fixture, four renderings, same primary numbers. This is the ratchet
    that would have caught the PDF omission.
    """
    from pipeline import _build_consolidated_econ_page

    spec = TRIO[name]
    p = _payload(**spec)
    nmb = f"{spec['nmb']:,.0f}"
    std = str(spec["n_std"])

    sheet = render_economic_analysis_html(_arm(25), file_label=name, payload=p)
    consolidated = _build_consolidated_econ_page(
        "<html><body><h1>report</h1></body></html>", sheet, name)
    main = render_canonical_economic_summary(p)

    for label, html in (("sheet", sheet), ("consolidated", consolidated),
                        ("main report", main)):
        t = _text(html)
        assert nmb in t, f"{label}: canonical NMB {nmb} missing"
        assert std in t, f"{label}: standardized count {std} missing"


# ─────────────────────────────────────────────────────────────────────────────
# Reference-case NMB and the canonical pathway sum are TWO quantities.
#
# `ReferenceCase.nmb` pools overlapping findings and charges each condition one
# cost of illness. `PersonalView.canonical_total_expected_nmb` adds the
# standardized pathways individually, before pooling. Both are genome-specific,
# both are correct, and they answer different questions.
#
# The main-report block originally labeled the pooled figure simply "Net
# monetary benefit" and placed a standardized-pathway COUNT beside it with no
# pathway SUM. A reader had no way to tell that $957 was not the sum of those 5
# pathways -- and the actual sum was $1,239. These lock the distinction into
# every surface that shows either number.
# ─────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("name", sorted(TRIO))
def test_both_economic_totals_appear_with_distinct_labels(name):
    spec = TRIO[name]
    for label, html in (
            ("main report",
             render_canonical_economic_summary(_payload(**spec))),
            ("sheet",
             render_economic_analysis_html(_arm(25), payload=_payload(**spec)))):
        t = _text(html)
        assert f"{spec['nmb']:,.0f}" in t, f"{label}: reference-case NMB missing"
        assert "reference-case" in t.lower(), f"{label}: no reference-case label"
        # The pathway sum is retired (§33): counted, never totaled.
        assert f"{spec['canonical']:,.0f}" not in t, f"{label}: a total"
        assert "not totaled" in t, f"{label}: the count lost its statement"


@pytest.mark.parametrize("name", sorted(TRIO))
def test_the_two_totals_are_explicitly_declared_not_summable(name):
    for html in (render_canonical_economic_summary(_payload(**TRIO[name])),
                 render_economic_analysis_html(_arm(25),
                                               payload=_payload(**TRIO[name]))):
        t = _text(html).lower()
        assert "different quantit" in t
        assert "never summed" in t or "not added to it" in t


def test_the_two_totals_are_never_added_together_anywhere():
    spec = TRIO["HG002"]          # 957 + 1239 = 2196
    for html in (render_canonical_economic_summary(_payload(**spec)),
                 render_economic_analysis_html(_arm(25),
                                               payload=_payload(**spec))):
        assert "2,196" not in _text(html)


def test_an_absent_canonical_sum_says_so_rather_than_showing_zero():
    """No sum is printed, present or absent -- and never as $0."""
    spec = dict(TRIO["HG002"], canonical=0.0)
    t = _text(render_canonical_economic_summary(_payload(**spec)))
    assert "not totaled" in t
    assert "Canonical pathway sum" not in t and "$0 " not in t


# ─────────────────────────────────────────────────────────────────────────────
# A canonical figure must disclose the evidence basis of the pathways behind it.
#
# The engine already labels each standardized record honestly —
# `effect_size_basis = "model_default_no_measured_effect"`,
# `intervention_cost_basis = "registry_default_no_gene_specific_cost"`. On the
# real HG002 run all five contributing pathways carry the former. That candor
# lived only inside economics-payload.json: no rendered surface repeated it, so
# a reader saw a canonical total with no way to distinguish a measured effect
# from a generic one.
#
# The rule these lock: a pathway is NOT presented as evidence-backed while its
# effect size is a model default, however well-anchored its cost-of-illness
# magnitude. Magnitude and attribution are different claims.
# ─────────────────────────────────────────────────────────────────────────────

from report.payload import FindingEconomics                       # noqa: E402

_DEFAULTED = "model_default_no_measured_effect"
_MEASURED = "measured_trial_effect"


def _with_bases(spec, bases):
    p = _payload(**spec)
    p.findings = [FindingEconomics(canonical_expected_nmb=float(i + 1),
                                   effect_size_basis=b)
                  for i, b in enumerate(bases)]
    return p


def test_an_all_default_canonical_result_is_labelled_scenario_economics():
    """The real HG002 case: every contributing pathway is defaulted."""
    t = _text(render_canonical_economic_summary(
        _with_bases(TRIO["HG002"], [_DEFAULTED] * 5)))
    assert "default-dependent scenario economics" in t
    assert "not an evidence-backed estimate" in t
    assert "All 5 contributing pathway" in t


def test_a_mixed_basis_result_reports_the_split_rather_than_rounding_it():
    t = _text(render_canonical_economic_summary(
        _with_bases(TRIO["HG002"], [_MEASURED, _MEASURED] + [_DEFAULTED] * 3)))
    assert ("Of 5 contributing pathway(s), 2 use a measured "
            "(trial-registered) effect size") in t
    assert "3 use a model default" in t


def test_a_gene_anchor_effect_is_not_called_measured():
    """Round 8, E: gene-anchor risk reductions are curated, unverified."""
    t = _text(render_canonical_economic_summary(
        _with_bases(TRIO["HG002"], ["gene_specific"])))
    assert "use a measured effect size" not in t
    assert "curated gene-anchor effect size that no cited source verifies" in t


def test_a_fully_measured_result_is_not_labelled_default_dependent():
    t = _text(render_canonical_economic_summary(
        _with_bases(TRIO["HG002"], [_MEASURED] * 4)))
    assert "All 4 contributing pathway(s) use a measured effect size." in t
    assert "default-dependent scenario economics" not in t


def test_the_disclosure_counts_only_standardized_pathways():
    """Records with no canonical figure are not contributors and must not
    dilute the count a reader uses to judge the canonical total."""
    p = _payload(**TRIO["HG002"])
    p.findings = [
        FindingEconomics(canonical_expected_nmb=1.0, effect_size_basis=_DEFAULTED),
        FindingEconomics(canonical_expected_nmb=2.0, effect_size_basis=_DEFAULTED),
        FindingEconomics(canonical_expected_nmb=None, effect_size_basis=_MEASURED),
        FindingEconomics(canonical_expected_nmb=None, effect_size_basis=""),
    ]
    t = _text(render_canonical_economic_summary(p))
    assert "All 2 contributing pathway" in t


def test_a_payload_with_no_findings_makes_no_basis_claim():
    """Silence, not an unearned 'all measured'."""
    t = _text(render_canonical_economic_summary(_payload(**TRIO["HG002"])))
    assert "use a measured effect size" not in t
    assert "default-dependent scenario economics" not in t


def test_magnitude_anchoring_does_not_upgrade_a_defaulted_effect():
    """The load-bearing rule. A registry-derived cost-of-illness anchor must
    not let a pathway with a defaulted effect size read as evidence-backed."""
    p = _with_bases(TRIO["HG002"], [_DEFAULTED] * 3)
    for f in p.findings:
        f.qaly_basis = "condition_anchor"
        f.penetrance_basis = "condition_registered_parameter"
    t = _text(render_canonical_economic_summary(p))
    assert "default-dependent scenario economics" in t
    assert "evidence-backed" not in t.replace("not an evidence-backed estimate", "")


def test_a_mixed_basis_result_reports_counts_and_no_value_share():
    """HG003's real shape: one measured pathway and six defaulted ones.

    The block used to add "60% of the positive canonical value" -- the
    measured pathway's share of a sum across per-pathway values that are each
    UNRESOLVED. That is a ratio of two totals that are not quantities (§33),
    so it is no longer stated; the counts are statements about the evidence
    and stay.
    """
    p = _payload(**TRIO["HG003"])
    p.findings = [
        FindingEconomics(canonical_expected_nmb=v, effect_size_basis=b)
        for v, b in ((2650.0, "condition_trial"),
                     (683.0, _DEFAULTED), (539.0, _DEFAULTED),
                     (302.0, _DEFAULTED), (238.0, _DEFAULTED),
                     (-65.0, _DEFAULTED), (-220.0, _DEFAULTED))]
    t = _text(render_canonical_economic_summary(p))
    assert ("Of 7 contributing pathway(s), 1 use a measured "
            "(trial-registered) effect size") in t
    assert "of the positive canonical value" not in t
    assert "no share of a total is stated" in t


def test_the_value_share_is_not_claimed_when_every_pathway_is_defaulted():
    """A 0% share adds nothing to "all defaulted" and invites misreading."""
    t = _text(render_canonical_economic_summary(
        _with_bases(TRIO["HG002"], [_DEFAULTED] * 5)))
    assert "of the positive canonical value" not in t
    assert "default-dependent scenario economics" in t


def test_a_negative_only_canonical_set_does_not_divide_by_zero():
    """Guard: positive-value denominator can legitimately be zero."""
    p = _payload(**TRIO["HG002"])
    p.findings = [FindingEconomics(canonical_expected_nmb=-10.0,
                                   effect_size_basis=_DEFAULTED),
                  FindingEconomics(canonical_expected_nmb=-20.0,
                                   effect_size_basis="condition_trial")]
    t = _text(render_canonical_economic_summary(p))   # must not raise
    assert "contributing pathway" in t


def test_econ_print_01_an_empty_pooled_section_says_where_its_figures_are_and_forces_no_page():
    # ECON-PRINT-01: with no value-of-information section in the main report (personal mode), section 2 is not a heading alone on a page
    from pipeline import _build_consolidated_econ_page
    from core import privacy_mode as pm
    assert pm.active_mode() is pm.ExecutionMode.PERSONAL_LOCAL
    page = _build_consolidated_econ_page("<html><body></body></html>", "<html><body><p>sheet</p></body></html>", "synthetic")
    two = page[page.index('id="econ-payer"'):page.index('id="econ-detail"')]
    assert "No separate pooled view was produced for this run. This is a personal run" in two
    assert "econ-break" not in two
    pm.set_active_mode("public_benchmark")
    try:
        other = _build_consolidated_econ_page("<html><body></body></html>", "<html><body><p>sheet</p></body></html>", "synthetic")
    finally:
        pm.set_active_mode("personal_local")
    assert "The value-of-information model returned no result for this run" in other
    assert "break-after:avoid" in page
    with_voi = _build_consolidated_econ_page('<html><body><section id="value-of-information"><p>v</p></section></body></html>',
                                             "<html><body><p>sheet</p></body></html>", "synthetic")
    two = with_voi[with_voi.index('id="econ-payer"'):with_voi.index('id="econ-detail"')]
    assert "econ-break" in two and "No separate pooled view" not in two
