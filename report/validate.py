# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Consistency checks that run before a report is rendered.

WHAT THIS IS FOR. A report can be arithmetically correct in every module and
still publish a contradiction, because contradictions live between modules. The
engine already validates itself — pooling caps, probability ranges, cost-of-
illness ceilings — and those results are carried through as
``payload.engine_validation``. This layer checks the things only the *report*
can get wrong: identities that must hold across sections, quantities that must
not be conflated, and prose that must agree with the numbers beside it.

THREE SEVERITIES, AND THE DISTINCTION MATTERS.

``ERROR``
    The report would publish something false: a broken arithmetic identity, an
    impossible dominance classification, a probability outside [0, 1], a
    budget-impact peak that is not the maximum, or observed and prospective
    sequencing value contaminating one another. Callers should refuse to render.

``WARNING``
    The report would publish something true but weakly supported, or two results
    that diverge enough that a reader deserves to be told. Render, but say so.

``INFO``
    Two numbers differ and both are correct. The deterministic reference case
    and the probabilistic mean are not equal and never will be; per-finding
    values do not sum to the pooled total by design. These are recorded so a
    renderer can *explain* them, not suppress them.

A valid but conceptually different number is not an error. Most of the work here
is refusing to treat one as though it were.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

from econ.parameters.params import value as _param_value
from report.payload import (
    AnalysisBasis,
    EconomicsReportPayload,
    PricingPath,
)

__all__ = ["Finding", "Severity", "errors_in", "format_report", "pdf_is_blocked",
           "validate_payload"]


class Severity:
    ERROR = "ERROR"
    WARNING = "WARNING"
    INFO = "INFO"


@dataclass
class Finding:
    severity: str
    check: str
    detail: str
    field: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {"severity": self.severity, "check": self.check,
                "detail": self.detail, "field": self.field}


def _money_tolerance(magnitude: float) -> float:
    """How far an identity may drift before it counts as broken.

    The engine rounds incremental QALYs to four decimals and costs to whole
    dollars before reporting them. At a $100,000 threshold a four-decimal QALY
    carries up to $5 of rounding on its own, so a strict equality test would fire
    on correct arithmetic. The floor absorbs that; the proportional term keeps
    the check meaningful as the numbers grow.
    """
    return max(10.0, abs(magnitude) * 0.005)


def validate_payload(p: EconomicsReportPayload) -> list[dict[str, Any]]:
    """Run every report-level check. Returns findings, most severe first."""
    out: list[Finding] = []
    out += _check_nmb_identity(p)
    out += _check_net_cash_identity(p)
    out += _check_dominance(p)
    out += _check_probabilities(p)
    out += _check_pooling(p)
    out += _check_wgs_separation(p)
    out += _check_wgs_parts(p)
    out += _check_budget_impact(p)
    out += _check_structural_crosscheck(p)
    out += _check_pricing_path_divergence(p)
    out += _check_wgs_only_flag(p)
    out += _check_provenance(p)
    out += _check_monetized_flag_matches_the_value(p)
    out += _check_parametric_component_identity(p)
    out += _check_withheld_findings_carry_no_value(p)
    out += _check_path_reconciliation(p)
    out += _check_action_is_not_a_finding(p)
    out += _check_one_gene_one_finding(p)
    out += _check_render_identity(p)
    out += _check_headline_reconciles(p)
    out += _check_headline_recomputed(p)
    out += _check_unvalued_is_not_zero(p)
    out += _check_information_value_is_not_booked(p)
    out += _note_legitimate_differences(p)
    # the research models and the model audit (Phase 9): imported here, not at module level (it imports `Finding` from here)
    from report.validate_research import research_findings
    out += research_findings(p)

    order = {Severity.ERROR: 0, Severity.WARNING: 1, Severity.INFO: 2}
    out.sort(key=lambda f: order.get(f.severity, 3))
    return [f.as_dict() for f in out]


def errors_in(findings: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [f for f in findings if f.get("severity") == Severity.ERROR]


def pdf_is_blocked(findings: list[dict[str, Any]]) -> bool:
    """Whether these validation findings must stop the PDF from being written.

    The policy — any ERROR blocks, warnings never do — used to live as an
    inline comprehension inside the pipeline, which meant the README could
    claim "the renderer blocks on broken arithmetic identities" with nothing
    asserting it. The behavior was real; it was simply unreachable from a
    test without running the whole pipeline. Naming it here gives the claim
    something to point at, and `test_pdf_blocked_on_arithmetic_violation`
    exercises the same predicate the pipeline branches on.
    """
    return bool(errors_in(findings))


# ── identities ────────────────────────────────────────────────────────────────

def _check_headline_reconciles(p: EconomicsReportPayload) -> list[Finding]:
    """The authoritative headline equals the sum of its reconciled parts.

    Only true contradictions block: a residual, a contribution with no
    benefit id, no reconciled pathway or no established comparator, or one
    that accrues to someone other than the individual. An absent headline is
    honest uncertainty and passes -- it has nothing to reconcile.
    """
    qe = getattr(p, "qualified_economics", None) or {}
    rec = qe.get("reconciliation")
    if not rec:
        return []
    out: list[Finding] = []
    head = rec.get("headline_value")
    stated = (qe.get("headline") or {}).get("evidence_qualified_total")
    if head != stated:
        out.append(Finding(
            Severity.ERROR, "Headline reconciliation",
            f"the reconciled headline ({head}) differs from the stated "
            f"evidence-qualified total ({stated})",
            "qualified_economics.reconciliation.headline_value"))
    if head is not None and abs(float(rec.get("residual") or 0.0)) > 0.01:
        out.append(Finding(
            Severity.ERROR, "Headline reconciliation",
            f"the headline differs from the sum of its contributions by "
            f"{rec.get('residual')}", "qualified_economics.reconciliation"))
    for key, what in (("n_without_benefit_id", "no canonical benefit id"),
                      ("n_without_reconciled_pathway",
                       "no reconciled pathway"),
                      ("n_without_comparator", "no established comparator"),
                      ("n_cross_beneficiary",
                       "a beneficiary other than the individual")):
        n = int(rec.get(key) or 0)
        if n:
            out.append(Finding(
                Severity.ERROR, "Headline reconciliation",
                f"{n} headline contribution(s) carry {what}",
                f"qualified_economics.reconciliation.{key}"))
    return out


# ── the headline, recomputed from its rows ────────────────────────────────────
#
# RESTATED HERE, NOT IMPORTED. Each constant mirrors a producer rule:
# `econ.quantity_contract.HEADLINE_ADMISSIBLE`,
# `econ.economic_result.PERSONAL_MEDICAL_ARMS` and `INDIVIDUAL_BENEFICIARIES`,
# `IdentitySource.admissible_for_aggregation`, the PRIMARY role, and the
# refusal-sentinel format. Importing them would make this check agree with
# the producer by construction, so a defect in a shared definition would pass
# both. `tests/unit/test_headline_recomputed_independently.py` pins every
# literal to its producer counterpart: changing one forces a deliberate change
# to the other.
_HEADLINE_QUANTITIES = frozenset({"NMB", "NPV_BENEFIT_MINUS_SPEND"})
_PERSONAL_ARMS = frozenset({"", "individual_health"})
_INDIVIDUAL = frozenset({"", "individual"})
_QUALIFIED = "evidence_qualified"
_CREDITABLE_ROLE = "PRIMARY"
#: The perspectives a total adds: the reference case's and none stated (a payload from before A17 states none). A row that states
#: another is held out of every total by the producer, so crediting it is the error this check names.
_TOTAL_PERSPECTIVES = frozenset({None, "", "HEALTHCARE_SECTOR", "UNSTATED"})
_ADMISSIBLE_IDENTITY_SOURCES = frozenset({
    "AUTHORITATIVE_REGISTRY", "AUTHORITATIVE_MODEL_SPEC",
    "DIRECT_MODEL_CONSTANT", "DERIVED_FROM_TYPED_CLINICAL_OBJECT"})
_REFUSAL_SENTINEL_PREFIX = "REFUSED_"


def _is_refusal_id(value) -> bool:
    return str(value or "").split("::", 1)[0].startswith(
        _REFUSAL_SENTINEL_PREFIX)


def _headline_row_failures(r: dict) -> list[str]:
    """Every predicate one canonical row fails for the personal headline.

    Empty means the row belongs in the headline. A row failing any
    predicate is a legitimate exclusion -- no value, another unit, another
    arm, no creditable identity -- and only becomes an error if the
    producer credited it anyway.
    """
    out: list[str] = []
    v = r.get("value")
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        out.append("value: none stated")
    elif not math.isfinite(v):
        out.append("value: not finite")
    if r.get("unit") != "USD":
        out.append(f"unit: {r.get('unit')!r} is not USD")
    if r.get("qualification") != _QUALIFIED:
        out.append(f"qualification: {r.get('qualification')!r} is not "
                   f"evidence-qualified")
    if (r.get("qualification") == "refused"
            or r.get("economic_state") == "REFUSED"):
        out.append("refused: the row is a refusal")
    if r.get("arm", "") not in _PERSONAL_ARMS:
        out.append(f"arm: {r.get('arm')!r} is not the individual-health arm")
    if r.get("beneficiary", "") not in _INDIVIDUAL:
        out.append(f"beneficiary: {r.get('beneficiary')!r} is not the "
                   f"individual")
    if r.get("quantity") not in _HEADLINE_QUANTITIES:
        out.append(f"construct: {r.get('quantity')!r} is not a "
                   f"headline-admissible net benefit")
    ident = r.get("identity") or {}
    role = ident.get("aggregation_role")
    if r.get("component_id") or r.get("parent_result_id") or \
            role == "COMPONENT":
        out.append("component: a part of a parent result, never credited "
                   "on its own")
    if not ident:
        out.append("identity: none, so the row cannot be checked for "
                   "duplicate credit")
    else:
        if _is_refusal_id(ident.get("intervention_id")) or \
                _is_refusal_id(ident.get("clinical_outcome_id")):
            out.append("refused: the identity is a refusal sentinel")
        if role != _CREDITABLE_ROLE:
            out.append(f"non-aggregatable identity: role {role!r}")
        if ident.get("perspective") not in _TOTAL_PERSPECTIVES:
            out.append(f"perspective: {ident.get('perspective')!r} is not the reference case's, so no total adds it")
        if r.get("identity_source") not in _ADMISSIBLE_IDENTITY_SOURCES:
            out.append(f"identity: source {r.get('identity_source')!r} is "
                       f"not admissible")
    return out


def _slot(pathway, intervention, outcome, construct, quantity, component):
    return (pathway or "", intervention or "", outcome or "", construct or "",
            quantity or "", component or "")


def _check_headline_recomputed(p: EconomicsReportPayload) -> list[Finding]:
    """The headline, derived again from the canonical rows, is the one
    published.

    WHY `_check_headline_reconciles` WAS NOT ENOUGH. It compares the
    published headline with the published sum of the published
    contributions -- outputs of one aggregation call -- so it catches
    tampering and nothing structural. A producer that credited a row from
    another arm would list that row as a contribution, add it into the
    headline and report a residual of zero, and every counter it computes
    would be computed by the same code that made the mistake.

    This check reads only `qualified_economics.results` and its own explicit
    predicates. It ERRORs when the recomputed headline or its construct
    differs from the reconciliation, when a contribution matches no single
    row or matches a row failing a predicate, when a qualifying row is
    missing from the contributions, when two qualifying rows claim one
    credit, and when the `additive` flags differ from the credited rows.
    """
    CHECK = "Headline recomputation"
    qe = getattr(p, "qualified_economics", None) or {}
    rec = qe.get("reconciliation")
    rows = qe.get("results")
    if not rec or rows is None:
        return []
    out: list[Finding] = []
    field_ = "qualified_economics.reconciliation"

    def _err(detail: str, where: str = field_) -> None:
        out.append(Finding(Severity.ERROR, CHECK, detail, where))

    def _label(x: dict) -> str:
        ident = x.get("identity") or {}
        return (f"{x.get('benefit_id') or ident.get('pathway_id') or x.get('pathway_id') or '?'}"
                f" {x.get('quantity') or '?'}")

    qualifying = [i for i, r in enumerate(rows)
                  if not _headline_row_failures(r)]
    claimed: dict[tuple, int] = {}
    for i in qualifying:
        ident = rows[i]["identity"]
        # The perspective is not in this key on purpose: every qualifying row states the reference case's or none (the predicate
        # above), and an unstated row collides with a declared one (the ledger's rule), so one consequence is one claim here
        key = (ident.get("intervention_id"), ident.get("clinical_outcome_id"),
               ident.get("construct"))
        if key in claimed:
            _err(f"{_label(rows[i])} and {_label(rows[claimed[key]])} both "
                 f"claim {key!r}: one consequence is credited once",
                 "qualified_economics.results")
        claimed.setdefault(key, i)

    constructs = sorted({rows[i]["identity"].get("construct")
                         for i in qualifying})
    if len(constructs) == 1:
        expected = round(math.fsum(float(rows[i]["value"])
                                   for i in qualifying), 2)
        expected_construct = constructs[0]
    else:
        # None qualifying, or several constructs: constructs are never
        # added, so there is no single headline to expect.
        expected, expected_construct = None, None

    head = rec.get("headline_value")
    if (head is None) != (expected is None) or (
            head is not None and abs(float(head) - expected) > 0.01):
        _err(f"the headline recomputed from the qualifying rows is "
             f"{expected} ({len(qualifying)} row(s), constructs "
             f"{constructs}); the reconciliation publishes {head}",
             f"{field_}.headline_value")
    if rec.get("headline_construct") != expected_construct:
        _err(f"the headline construct recomputed from the qualifying rows is "
             f"{expected_construct}; the reconciliation publishes "
             f"{rec.get('headline_construct')}",
             f"{field_}.headline_construct")

    index: dict[tuple, list[int]] = {}
    for i, r in enumerate(rows):
        ident = r.get("identity") or {}
        index.setdefault(_slot(
            ident.get("pathway_id"), ident.get("intervention_id"),
            ident.get("clinical_outcome_id"), ident.get("construct"),
            r.get("quantity"), r.get("component_id")), []).append(i)

    matched: set[int] = set()
    for c in rec.get("contributions") or ():
        hits = index.get(_slot(
            c.get("pathway_id"), c.get("intervention_id"),
            c.get("clinical_outcome_id"), c.get("construct"),
            c.get("quantity"), c.get("component_id")), [])
        if len(hits) != 1:
            _err(f"contribution {_label(c)} matches {len(hits)} result rows; "
                 f"a credited figure must be exactly one canonical result",
                 f"{field_}.contributions")
            continue
        i = hits[0]
        matched.add(i)
        fails = _headline_row_failures(rows[i])
        own = []
        if c.get("qualification") != _QUALIFIED:
            own.append(f"published qualification {c.get('qualification')!r}")
        if c.get("arm", "") not in _PERSONAL_ARMS:
            own.append(f"published arm {c.get('arm')!r}")
        if c.get("beneficiary", "") not in _INDIVIDUAL:
            own.append(f"published beneficiary {c.get('beneficiary')!r}")
        if c.get("construct") != rec.get("headline_construct"):
            own.append(f"construct {c.get('construct')!r} is not the "
                       f"headline's")
        if c.get("value") != rows[i].get("value"):
            own.append(f"value {c.get('value')} differs from its row's "
                       f"{rows[i].get('value')}")
        if fails or own:
            _err(f"contribution {_label(c)} is credited and fails: "
                 f"{'; '.join(fails + own)}", f"{field_}.contributions")

    if expected is not None:
        missing = [i for i in qualifying if i not in matched]
        if missing:
            _err(f"{len(missing)} qualifying row(s) are not among the "
                 f"headline contributions: "
                 f"{', '.join(_label(rows[i]) for i in missing)}",
                 f"{field_}.contributions")

    flagged = {i for i, r in enumerate(rows) if r.get("additive")}
    if flagged != matched:
        _err(f"`additive` marks {len(flagged)} row(s) but {len(matched)} are "
             f"credited: "
             f"{', '.join(_label(rows[i]) for i in sorted(flagged ^ matched))}",
             "qualified_economics.results.additive")
    return out


#: States in which a canonical result has no value to state, so a 0 there
#: would be a modeled zero nobody computed.
_UNVALUED_STATES = ("REFUSED", "ACTIONABLE_BUT_UNVALUED", "INFORMATION_ONLY",
                    "NO_ECONOMIC_PATHWAY")


def _check_unvalued_is_not_zero(p: EconomicsReportPayload) -> list[Finding]:
    """UNVALUED_RENDERED_AS_ZERO = 0. An unvalued result carries None."""
    out: list[Finding] = []
    for r in (getattr(p, "qualified_economics", None) or {}).get(
            "results") or ():
        if (r.get("economic_state") in _UNVALUED_STATES
                and isinstance(r.get("value"), (int, float))
                and r["value"] == 0):
            out.append(Finding(
                Severity.ERROR, "Unvalued result carries a zero",
                f"{r.get('benefit_id') or '?'} {r.get('quantity')} is "
                f"{r['economic_state']} and states 0, which asserts a "
                f"modeled zero", "qualified_economics.results.value"))
    return out


def _check_information_value_is_not_booked(
        p: EconomicsReportPayload) -> list[Finding]:
    """INFORMATION_VALUE_BOOKED_AS_ACTION_VALUE = 0."""
    rec = ((getattr(p, "qualified_economics", None) or {})
           .get("reconciliation") or {})
    bad = [c for c in rec.get("contributions") or ()
           if c.get("quantity") == "VOI"]
    return [Finding(
        Severity.ERROR, "Information value booked as action value",
        f"{len(bad)} value-of-information contribution(s) in the headline",
        "qualified_economics.reconciliation.contributions")] if bad else []


def _check_nmb_identity(p: EconomicsReportPayload) -> list[Finding]:
    r = p.reference_case
    if not r.available:
        return []           # no pooled result, so no identity to hold
    if not r.wtp:
        return [Finding(Severity.WARNING, "NMB identity",
                        "no willingness-to-pay threshold on the reference case; "
                        "identity not checkable", "reference_case.wtp")]
    expected = r.wtp * r.incremental_qalys - r.incremental_cost
    drift = abs(expected - r.nmb)
    tol = _money_tolerance(expected)
    if drift > tol:
        return [Finding(
            Severity.ERROR, "NMB identity",
            f"reference_case.nmb is ${r.nmb:,.0f} but "
            f"lambda*dQALY - dCost = ${expected:,.0f} "
            f"({r.wtp:,.0f} x {r.incremental_qalys:.4f} - "
            f"{r.incremental_cost:,.0f}); drift ${drift:,.2f} exceeds "
            f"tolerance ${tol:,.2f}", "reference_case.nmb")]
    return []


def _check_net_cash_identity(p: EconomicsReportPayload) -> list[Finding]:
    out: list[Finding] = []
    pv = p.personal_view
    # The personal view's totals are withheld (None): a sum across
    # unqualified items is not a quantity, so there is no identity to hold.
    # The identity is still checked whenever all three are stated.
    _parts = (pv.medical_cost_avoided, pv.intervention_cost, pv.net_cash)
    if all(isinstance(x, (int, float)) for x in _parts):
        expected = pv.medical_cost_avoided - pv.intervention_cost
        if abs(expected - pv.net_cash) > _money_tolerance(expected):
            out.append(Finding(
                Severity.ERROR, "Net-cash identity",
                f"personal_view.net_cash is ${pv.net_cash:,.0f} but "
                f"cost avoided - intervention = ${expected:,.0f}",
                "personal_view.net_cash"))

    for f in p.findings:
        if not f.is_monetized or f.pricing_path is not PricingPath.CURATED_TABLE:
            continue
        exp = f.medical_cost_averted - f.intervention_cost
        if abs(exp - f.net_cash) > _money_tolerance(exp):
            out.append(Finding(
                Severity.ERROR, "Net-cash identity (per finding)",
                f"{f.display_name}: net_cash ${f.net_cash:,.0f} but "
                f"averted - intervention = ${exp:,.0f}",
                f"findings[{f.finding_id}].net_cash"))
    return out


def _check_dominance(p: EconomicsReportPayload) -> list[Finding]:
    r = p.reference_case
    if not r.available:
        return []
    status = (r.dominance_status or "").lower()
    if "dominant" in status and "dominated" not in status:
        bad = []
        if r.incremental_cost >= 0:
            bad.append(f"incremental cost is ${r.incremental_cost:,.0f}, "
                       f"which is not negative")
        if r.incremental_qalys <= 0:
            bad.append(f"incremental QALYs are {r.incremental_qalys:.4f}, "
                       f"which is not positive")
        if bad:
            return [Finding(
                Severity.ERROR, "Dominance classification",
                f"reference case is labeled '{r.dominance_status}' but "
                + "; ".join(bad), "reference_case.dominance_status")]
    if ("dominated" in status and "not dominated" not in status
            and r.incremental_cost <= 0 and r.incremental_qalys >= 0):
        return [Finding(
            Severity.ERROR, "Dominance classification",
            f"reference case is labeled '{r.dominance_status}' but costs "
            f"less (${r.incremental_cost:,.0f}) and gains health "
            f"({r.incremental_qalys:.4f} QALYs)",
            "reference_case.dominance_status")]
    if r.icer is None and not (r.icer_note or "").strip():
        return [Finding(
            Severity.WARNING, "ICER note",
            "ICER is undefined and carries no explanatory note; a blank ICER "
            "reads as a missing calculation rather than a dominant strategy",
            "reference_case.icer_note")]
    return []


def _check_probabilities(p: EconomicsReportPayload) -> list[Finding]:
    out: list[Finding] = []
    u = p.uncertainty
    for name, v in (("probability_cost_effective", u.probability_cost_effective),
                    ("probability_cost_saving", u.probability_cost_saving)):
        if v is None:
            if u.psa_available:
                out.append(Finding(Severity.ERROR, "Probability range",
                                   f"uncertainty.{name} is missing on an "
                                   f"available PSA", f"uncertainty.{name}"))
            continue
        if not (0.0 <= v <= 1.0):
            out.append(Finding(Severity.ERROR, "Probability range",
                               f"uncertainty.{name} is {v}, outside [0, 1]",
                               f"uncertainty.{name}"))
    for c in p.condition_results:
        if not (0.0 <= c.baseline_risk <= 1.0):
            out.append(Finding(Severity.ERROR, "Probability range",
                               f"{c.condition}: baseline risk {c.baseline_risk} "
                               f"outside [0, 1]",
                               f"condition_results[{c.condition}].baseline_risk"))
        if not (0.0 <= c.adherence <= 1.0):
            out.append(Finding(Severity.ERROR, "Probability range",
                               f"{c.condition}: adherence {c.adherence} outside "
                               f"[0, 1]",
                               f"condition_results[{c.condition}].adherence"))
    if u.psa_available and u.nmb_ci_low > u.nmb_ci_high:
        out.append(Finding(Severity.ERROR, "Interval ordering",
                           f"PSA interval is inverted: low ${u.nmb_ci_low:,.0f} "
                           f"> high ${u.nmb_ci_high:,.0f}", "uncertainty"))
    return out


def _check_pooling(p: EconomicsReportPayload) -> list[Finding]:
    out: list[Finding] = []
    c = p.corrections
    if c.naive_cost_averted and c.pooled_cost_averted > c.naive_cost_averted:
        out.append(Finding(
            Severity.ERROR, "Pooling direction",
            f"pooled cost averted ${c.pooled_cost_averted:,.0f} exceeds the "
            f"naive additive figure ${c.naive_cost_averted:,.0f}; pooling must "
            f"reduce, not inflate", "corrections.pooled_cost_averted"))

    for cond in p.condition_results:
        if cond.n_contributing_findings > 1:
            if cond.adherence_adjusted_rrr > cond.pooled_efficacy_rrr + 1e-9:
                out.append(Finding(
                    Severity.ERROR, "Adherence direction",
                    f"{cond.condition}: adherence-adjusted risk reduction "
                    f"{cond.adherence_adjusted_rrr:.3f} exceeds trial efficacy "
                    f"{cond.pooled_efficacy_rrr:.3f}",
                    f"condition_results[{cond.condition}]"))
            if (cond.naive_additive_rrr
                    and cond.pooled_efficacy_rrr > cond.naive_additive_rrr + 1e-9):
                out.append(Finding(
                    Severity.ERROR, "Pooling direction",
                    f"{cond.condition}: pooled efficacy "
                    f"{cond.pooled_efficacy_rrr:.3f} exceeds naive additive "
                    f"{cond.naive_additive_rrr:.3f}",
                    f"condition_results[{cond.condition}]"))
    return out


def _check_wgs_parts(p: EconomicsReportPayload) -> list[Finding]:
    """The two parts of the prospective expected value, printed under it (HV-29), add up to it. A payload without the split carries zeros
    and is not checked."""
    t = p.testing_decision
    parts = t.prospective_secondary_findings_value + t.prospective_pgx_incremental_value
    if not parts or abs(parts - t.prospective_gross_expected_value) <= _money_tolerance(parts):
        return []
    return [Finding(
        Severity.ERROR, "Prospective WGS parts",
        f"the two parts of the expected value, ${t.prospective_secondary_findings_value:,.0f} from secondary findings and "
        f"${t.prospective_pgx_incremental_value:,.0f} from pharmacogenomics, do not add up to the gross "
        f"${t.prospective_gross_expected_value:,.0f} printed above them",
        "testing_decision.prospective_gross_expected_value")]


def _check_wgs_separation(p: EconomicsReportPayload) -> list[Finding]:
    """The check the testing-decision page exists for.

    Two quantities, two bases, and they must not leak into each other. The
    observed figure is a sum over findings this genome contains; the prospective
    figure is a population expectation. This reconstructs the observed sum from
    the findings themselves, so a future change that quietly sources it from the
    population prior fails here.
    """
    out: list[Finding] = []
    t = p.testing_decision

    if t.prospective_basis is not AnalysisBasis.PROSPECTIVE_EXPECTED_YIELD:
        out.append(Finding(Severity.ERROR, "WGS basis tagging",
                           "prospective fields are not tagged as prospective",
                           "testing_decision.prospective_basis"))
    if t.observed_basis is not AnalysisBasis.OBSERVED_FINDINGS:
        out.append(Finding(Severity.ERROR, "WGS basis tagging",
                           "observed fields are not tagged as observed",
                           "testing_decision.observed_basis"))

    wgs_only = [f for f in p.findings
                if f.is_wgs_only and f.pricing_path is PricingPath.VOI_PARAMETRIC]
    # ROWS AND VARIANTS ARE NOT THE SAME COUNT. A genome-wide scan produces
    # more variants than a page can list, so one rollup row can stand for
    # hundreds. Comparing the reported figure against the number of ROWS then
    # fails on a report that is telling the truth. Compare against the number
    # of VARIANTS those rows represent, which each row now carries.
    n_observed = sum(max(f.wgs_only_variants, 1) for f in wgs_only)
    # A row with no value (None) adds nothing; it is not summed as 0.
    sum_observed = sum(f.health_economic_value for f in wgs_only
                       if f.health_economic_value is not None)

    if n_observed != t.observed_wgs_only_findings:
        out.append(Finding(
            Severity.ERROR, "WGS observed count",
            f"testing_decision reports {t.observed_wgs_only_findings} "
            f"sequencing-only variant(s) but the payload's sequencing-only "
            f"rows account for {n_observed}",
            "testing_decision.observed_wgs_only_findings"))

    # None is "present and unpriced": no priced row sums to anything, which is
    # what the arithmetic below checks as a zero.
    _obs = 0.0 if t.observed_wgs_only_value is None else t.observed_wgs_only_value
    if abs(sum_observed - _obs) > _money_tolerance(sum_observed):
        out.append(Finding(
            Severity.ERROR, "WGS observed value contamination",
            f"observed_wgs_only_value is ${_obs:,.0f} but "
            f"the sequencing-only findings in this payload sum to "
            f"${sum_observed:,.0f}; the observed figure must be a sum over "
            f"findings actually present, never the population prior",
            "testing_decision.observed_wgs_only_value"))

    if t.observed_wgs_only_findings == 0 and _obs != 0:
        out.append(Finding(
            Severity.ERROR, "WGS observed value contamination",
            f"no sequencing-only findings were observed, yet "
            f"observed_wgs_only_value is ${_obs:,.0f}",
            "testing_decision.observed_wgs_only_value"))

    expected_net = (t.prospective_gross_expected_value
                    - t.incremental_chip_to_wgs_cost)
    if abs(expected_net - t.prospective_net_expected_value) > _money_tolerance(expected_net):
        out.append(Finding(
            Severity.ERROR, "Prospective WGS identity",
            f"prospective net ${t.prospective_net_expected_value:,.0f} != gross "
            f"${t.prospective_gross_expected_value:,.0f} - incremental cost "
            f"${t.incremental_chip_to_wgs_cost:,.0f}",
            "testing_decision.prospective_net_expected_value"))

    if (t.prospective_number_needed_to_sequence
            and t.prospective_expected_yield > 0):
        implied = round(1.0 / t.prospective_expected_yield)
        if abs(implied - t.prospective_number_needed_to_sequence) > 1:
            out.append(Finding(
                Severity.ERROR, "Number needed to sequence",
                f"reported 1 in {t.prospective_number_needed_to_sequence} but "
                f"the yield {t.prospective_expected_yield:.5f} implies "
                f"1 in {implied}",
                "testing_decision.prospective_number_needed_to_sequence"))

    if t.observed_wgs_only_findings > 0:
        out.append(Finding(
            Severity.INFO, "WGS basis coexistence",
            f"this genome carries {t.observed_wgs_only_findings} observed "
            f"sequencing-only finding(s) "
            f"{'not valued' if t.observed_wgs_only_value is None else 'worth $' + format(t.observed_wgs_only_value, ',.0f')}"
            f", and the prospective model "
            f"separately reports 1 in "
            f"{t.prospective_number_needed_to_sequence} with "
            f"${t.prospective_gross_expected_value:,.0f} expected value. Both "
            f"are correct; the renderer must not add them or present the "
            f"population probability as a forecast about this genome",
            "testing_decision"))
    return out


def _check_budget_impact(p: EconomicsReportPayload) -> list[Finding]:
    bi = p.advanced.budget_impact
    if not bi or not bi.get("available"):
        return []
    rows = bi.get("rows") or []
    if not rows:
        return []

    def pmpm_of(r: dict) -> float | None:
        for k in ("pmpm", "net_pmpm", "pmpm_net"):
            if r.get(k) is not None:
                try:
                    return float(r[k])
                except (TypeError, ValueError):
                    return None
        return None

    vals: list[tuple[float, dict]] = [
        (pv, r) for pv, r in ((pmpm_of(r), r) for r in rows) if pv is not None]
    if not vals:
        return [Finding(Severity.WARNING, "Budget-impact peak",
                        "no per-year PMPM values found; peak cannot be verified",
                        "advanced.budget_impact")]

    reported_peak = bi.get("maximum_budget_burden_pmpm",
                           bi.get("peak_pmpm"))
    if reported_peak is None:
        return []
    # PEAK MEANS HIGHEST NET SPEND, not largest magnitude. A budget-impact
    # analysis answers "can the plan afford this?", so the peak is the worst
    # year for the payer — the maximum of the signed net figure. Once the
    # program turns cost-saving the later years are large *negative* numbers,
    # and selecting on absolute value would report a year of maximum savings as
    # the peak budget impact. This check originally did exactly that and fired
    # against correct engine output; the engine selects with
    # max(rows, key=net_budget_impact), which is the ISPOR convention.
    top_v, top_r = max(vals, key=lambda t: t[0])
    out: list[Finding] = []
    if abs(float(reported_peak) - top_v) > 1e-6:
        out.append(Finding(
            Severity.ERROR, "Budget-impact peak",
            f"reported peak PMPM {reported_peak} is not the maximum of the "
            f"per-year values (max {top_v})", "advanced.budget_impact.peak_pmpm"))
    reported_year = bi.get("maximum_budget_burden_year",
                           bi.get("peak_year"))
    actual_year = top_r.get("year")
    if (reported_year is not None and actual_year is not None
            and str(reported_year) != str(actual_year)):
        out.append(Finding(
            Severity.ERROR, "Budget-impact peak year",
            f"reported peak year {reported_year} does not match the year of "
            f"the maximum PMPM ({actual_year})",
            "advanced.budget_impact.peak_year"))
    return out


def _check_monetized_flag_matches_the_value(
        p: EconomicsReportPayload) -> list[Finding]:
    """`is_monetized` must be false when there is no figure to show.

    The flag was set to a literal True at construction, so a finding whose value
    had been withheld upstream still arrived claiming to be monetized. HFE
    C282Y reported is_monetized=True with canonical_expected_nmb=None after
    NOT_VALUED correctly withheld its figure — the amount was gone and the flag
    still promised one.

    The general shape, which this file now has three instances of: a policy
    enforced at a call site rather than at the point of monetization is bypassed
    by the next path that reaches monetization. Duplicate valuation, NOT_VALUED,
    and the curated/parametric split were all the same defect wearing different
    labels. An invariant checked on the assembled payload is enforced once,
    wherever the value came from.
    """
    out: list[Finding] = []
    for f in p.findings:
        if not f.is_monetized:
            continue
        has = any(v for v in (f.canonical_expected_nmb, f.medical_cost_averted,
                              f.monetized_qaly_value, f.legacy_curated_value,
                              f.health_economic_value, f.net_cash))
        if not has:
            out.append(Finding(
                Severity.ERROR, "Monetized flag without a value",
                f"{f.display_name or f.finding_id or '?'} is flagged monetized "
                f"but carries no figure in any value field; the report would "
                f"present it as priced and have nothing to print",
                "findings.is_monetized"))
    return out


def _component_tolerance(wtp: float) -> float:
    """How far the parametric component identity may drift on rounding alone.

    NOT ``_money_tolerance``. That function's $10 floor is wider than the entire
    monetized QALY value of a small finding — a pathway gaining 0.00005 QALYs
    carries $5 of health at a $100,000 threshold — so a component zeroed out
    entirely would pass underneath it, which is the one thing this check exists
    to catch.

    The budget is derived from the roundings the numbers actually go through
    rather than picked. ``value_of_information._finding_nmb`` computes in full
    precision and its caller rounds each row before the payload ever sees it:
    ``nmb``, ``dcost_averted`` and ``intervention_charged`` to whole dollars
    (±$0.50 each) and ``dqaly`` to five decimals, worth ``wtp × 5e-6`` once
    monetized (±$0.50 at a $100,000 threshold). Worst case $2.00, hence the
    proportional term.

    The $3.00 floor is deliberate headroom. How the monetized QALY figure is
    itself rounded is not this file's decision, and an ERROR here blocks the
    whole PDF (see ``pdf_is_blocked``), so a false positive costs the document.
    $3.00 is still two orders of magnitude below any real component: the
    monetized health this check was written to find is $193 on the smallest of
    the ten findings that were publishing it as $0.
    """
    return max(3.0, 1.50 + abs(wtp) * 5e-6)


def _check_parametric_component_identity(
        p: EconomicsReportPayload) -> list[Finding]:
    """A parametric finding's parts must sum to the figure it publishes.

    ``net_cash + monetized_qaly_value == canonical_expected_nmb``.

    THE GAP IN THE CHECK ABOVE. ``_check_monetized_flag_matches_the_value``
    asks only whether SOME value field is populated, so one component zeroed
    among populated siblings passes it in silence. That is not hypothetical:
    ``monetized_qaly_value`` is declared and never assigned on the parametric
    path, so ten costed findings published $0 of monetized health while
    carrying that same health inside ``canonical_expected_nmb``. Factor V
    Leiden printed net cash $2,079 and monetized QALYs $0 beside an expected
    NMB of $2,273 — a reader adding the two columns the page gives them lands
    $194 short of the number in the third.

    The identity is the parametric model's own arithmetic, not an invention
    here: ``_finding_nmb`` returns ``nmb = dqaly*wtp + dcost_averted -
    intervention``, and ``dcost_averted - intervention`` is what the payload
    stores as ``net_cash``. Enforced on the assembled payload for the reason
    the check above already states — an invariant checked where the value
    lands is enforced once, wherever the value came from.

    DELIBERATELY SILENT ABOUT WHICH COMPONENT IS WRONG. The same identity
    breaks through ``intervention_cost`` whenever ``_iv_charged`` falls back to
    a curated twin's cost while the model charged its own. So the message
    states the three stored numbers and the shortfall, and offers the QALY gain
    as evidence rather than as a premise; the reader sees which component is
    missing without the check having guessed.
    """
    wtp = (p.reference_case.wtp or p.metadata.willingness_to_pay
           or _param_value("wtp_per_qaly"))
    tol = _component_tolerance(wtp)

    out: list[Finding] = []
    for f in p.findings:
        # PARAMETRIC PRICING ONLY, AND ONLY WHERE IT PRODUCED A FIGURE. A
        # curated pathway carries economic_value_basis "not_yet_standardized"
        # and canonical_expected_nmb None; it has no such identity and must not
        # be measured against one, or every unstandardized finding raises an
        # ERROR for the crime of not being parametric. Findings the model
        # declined to price, and findings policy withheld a value from, are
        # excluded for the same reason: there is no published sum to check.
        #
        # Note this is NOT guarded on the two components being non-zero. A
        # zeroed component IS the defect, so a guard demanding both be truthy
        # would agree with the bug and skip exactly the findings it was written
        # for.
        if f.pricing_path is not PricingPath.VOI_PARAMETRIC:
            continue
        if f.economic_value_basis != "parametric_expected_nmb":
            continue
        if f.canonical_expected_nmb is None:
            continue
        if not f.is_monetized or f.value_withheld_by_policy:
            continue
        # THE DECOMPOSITION MUST EXIST BEFORE IT CAN BE WRONG. A record that
        # carries a canonical figure and none of the inputs that produce one —
        # no averted cost, no cost to act, no QALY gain — is not a broken
        # identity, it is a record with nothing to add up, and calling it an
        # ERROR blocks the PDF over something this check cannot see.
        #
        # Guarded on the INPUTS rather than on the components deliberately.
        # `net_cash` and `monetized_qaly_value` are the fields whose loss is
        # being detected, so a guard reading them lets a payload switch this
        # check off by dropping them both; `medical_cost_averted`,
        # `intervention_cost` and `expected_qaly_gain` are read straight off
        # the same parametric row and survive that.
        if not (f.medical_cost_averted or f.intervention_cost
                or f.expected_qaly_gain):
            continue

        parts = f.net_cash + f.monetized_qaly_value
        drift = f.canonical_expected_nmb - parts
        if abs(drift) <= tol:
            continue
        out.append(Finding(
            Severity.ERROR, "Parametric components do not sum to the value",
            f"{f.display_name or f.finding_id or '?'}: net_cash "
            f"${f.net_cash:,.0f} + monetized_qaly_value "
            f"${f.monetized_qaly_value:,.0f} = ${parts:,.0f}, against a "
            f"canonical_expected_nmb of ${f.canonical_expected_nmb:,.0f} — "
            f"${abs(drift):,.0f} "
            f"{'missing from' if drift > 0 else 'in excess of'} the parts, "
            f"beyond the ${tol:,.2f} rounding tolerance. The finding gains "
            f"{f.expected_qaly_gain:.5f} QALYs, worth "
            f"${f.expected_qaly_gain * wtp:,.0f} at ${wtp:,.0f}/QALY. A reader "
            f"adding the two columns this report prints does not reach the "
            f"total it prints beside them",
            f"findings[{f.economic_pathway_id}].monetized_qaly_value"))
    return out


# Divergence between the curated and parametric pricing paths. The two model
# different things — curated is a prevalence-weighted lifetime cost of illness,
# parametric a discounted expected NMB over a stated horizon — so a small gap is
# structural and expected. Two orders of magnitude is not.
#
# 3x matches the tolerance _check_structural_crosscheck already applies to the
# Markov cross-check in this file, so the two divergence checks agree on what
# counts as "worth telling the reader". 10x is an order of magnitude above that
# and an order below what was actually observed: the reconciliation file has
# been reporting 97.7x, 93.6x, 80.5x and 59.0x for the same variants, computed
# correctly, written to disk, and recorded as informational. A check that
# measures a discrepancy and does not act on it is worse than no check, because
# it produces the appearance of verification without the substance.
_RECONCILE_ERROR_RATIO = 10.0
_RECONCILE_WARN_RATIO = 3.0


def _check_path_reconciliation(p: EconomicsReportPayload) -> list[Finding]:
    """Curated and parametric prices for one pathway must not diverge wildly."""
    try:
        from report.reconcile import reconcile_paths
    except ImportError:
        return []
    out: list[Finding] = []
    for r in reconcile_paths(p):
        if not r.ratio:
            continue
        name = (r.curated_name or r.pathway_id or "?")[:52]
        if r.ratio >= _RECONCILE_ERROR_RATIO:
            out.append(Finding(
                Severity.ERROR, "Pricing paths diverge beyond reconciliation",
                f"{name}: curated ${r.curated_value:,.0f} against parametric "
                f"${r.parametric_value:,.0f} ({r.ratio:.1f}x apart). The two "
                f"paths model different things, but not by this much — one of "
                f"them is wrong about this finding",
                "findings.legacy_curated_value"))
        elif r.ratio >= _RECONCILE_WARN_RATIO:
            out.append(Finding(
                Severity.WARNING, "Pricing paths diverge",
                f"{name}: curated ${r.curated_value:,.0f} against parametric "
                f"${r.parametric_value:,.0f} ({r.ratio:.1f}x apart); reported "
                f"rather than reconciled, because the paths weight prevalence "
                f"and horizon differently",
                "findings.legacy_curated_value"))
    return out


def _check_withheld_findings_carry_no_value(
        p: EconomicsReportPayload) -> list[Finding]:
    """A finding the model declined to price must not be priced anywhere.

    NOT_VALUED was enforced at each pricing path in turn, and each time the next
    path reached monetization without it. HFE C282Y was withheld by the carrier
    extractor — partner testing is a reproductive action, and pricing one
    prices a prospective child — and simultaneously valued at $5,576 by a second
    carrier block that passed no identity, so the two records could not even be
    linked to notice the contradiction.

    Checked here because the assembled payload is the one place every pricing
    path has already converged. Enforcement at a call site protects that call
    site; enforcement at the point of monetization protects the report.

    Matching is on the pooling target and the display name as well as the gene,
    because a withheld record and its priced twin frequently carry neither the
    same name nor any gene at all — which is precisely how this survived.
    """
    def _keys(f) -> set[str]:
        out = set()
        for v in ((f.gene or ""), (f.pool_target or ""),
                  (f.condition_id or "")):
            v = str(v).strip().upper()
            if v:
                out.add(v)
        return out

    # Policy refusals only. A record that merely lacked an input is not a
    # withheld finding, and treating it as one made this check fire on four
    # PGx genes where a second, DIFFERENT drug's record was incomplete.
    withheld = [f for f in p.findings if f.value_withheld_by_policy]
    if not withheld:
        return []
    withheld_keys: set[str] = set()
    for f in withheld:
        withheld_keys |= _keys(f)

    out: list[Finding] = []
    for f in p.findings:
        if f.value_withheld_by_policy:
            # The withheld record itself must carry no figure either.
            vals = [("canonical_expected_nmb", f.canonical_expected_nmb),
                    ("legacy_curated_value", f.legacy_curated_value),
                    ("health_economic_value", f.health_economic_value)]
            live = [n for n, v in vals if v]
            if live:
                out.append(Finding(
                    Severity.ERROR, "Withheld finding carries a value",
                    f"{f.display_name or '?'} states a reason for not being "
                    f"monetized but still reports {', '.join(live)}",
                    "findings.reason_not_monetized"))
            continue
        shared = _keys(f) & withheld_keys
        if shared and (f.canonical_expected_nmb or f.legacy_curated_value
                       or f.health_economic_value):
            out.append(Finding(
                Severity.ERROR, "Withheld finding priced by another path",
                f"{f.display_name or '?'} is priced while a finding sharing "
                f"{'/'.join(sorted(shared))} was withheld from monetization; "
                f"one path declined to value this and another valued it anyway",
                "findings.health_economic_value"))
    return out


def _check_action_is_not_a_finding(
        p: EconomicsReportPayload) -> list[Finding]:
    """No unvaluable finding may be named after a monetized finding's action.

    THE CHECK THAT WOULD HAVE CAUGHT IT. `clinical_benefit` led the label
    precedence on the not-monetized path, so a record that reached the curated
    valuation step without `prevalence`/`cost` was published under the name of
    its own action. The sample carried 23 of these against 8 genuinely
    unvaluable findings: BRCA1 was valued at $18,808 for "Enhanced screening +
    risk-reducing surgery option" on page 7, and that same string appeared on
    page 3 as a finding the report said it could not value.

    ERROR rather than WARNING. It is a self-contradiction visible on the page —
    the report both prices something and disclaims being able to price it — and
    it inflates the "reported without a value" headline, which is one of the
    honesty claims the document makes about itself.
    """
    def _norm(v: str) -> str:
        # Punctuation and dash variants are stripped, not just whitespace. On
        # exact-match-after-whitespace alone, a single trailing period defeated
        # this check completely (0 of 23 known phantoms caught) and swapping an
        # en-dash for a hyphen halved it.
        t = str(v or "").lower()
        t = t.replace("\u2014", " ").replace("\u2013", " ").replace("-", " ")
        t = t.replace("\u00a0", " ")
        t = "".join(c for c in t if c.isalnum() or c.isspace())
        return " ".join(t.split())

    priced = [f for f in p.findings if f.canonical_expected_nmb is not None]
    actions: dict[str, object] = {}
    for f in priced:
        key = _norm(f.action_summary)
        if len(key) > 12:
            actions.setdefault(key, f)

    out: list[Finding] = []
    for f in p.findings:
        if f.canonical_expected_nmb is not None:
            continue
        name = _norm(f.display_name)
        owner = actions.get(name)
        if owner is None:
            continue
        # SAME SOURCE RECORD, or it is not this defect. The failure mode is one
        # record reaching two paths, so the gene must agree. Without this, an
        # unrelated finding whose name happens to read like a generic action
        # ("Enhanced screening + specialist referral") raises an ERROR, and an
        # ERROR here blocks the PDF entirely — a false positive costs the whole
        # document.
        if (f.gene or "").strip().upper() != (owner.gene or "").strip().upper():
            continue
        out.append(Finding(
            severity=Severity.ERROR,
            check="Action published as a finding",
            detail=(f"{f.display_name!r} is reported as a finding carrying no "
                    f"value, but it is the ACTION of {owner.display_name!r}, "
                    f"which the same report prices at "
                    f"{owner.canonical_expected_nmb:,.0f}. An action is an "
                    f"attribute of a finding, not a finding"),
            field="findings.display_name",
        ))
    return out


def _gene_tokens(gene: str) -> set[str]:
    """A gene field as the SET of symbols it names.

    Two tables spelled one HLA haplotype "HLA-DQA1" and "HLA-DQA1/HLA-DQB1".
    Compared as strings those are different genes, so the duplicate they
    described went undetected while both rows printed identical economics.
    """
    raw = str(gene or "").upper()
    for sep in ("/", ",", "+", ";", " AND "):
        raw = raw.replace(sep, "|")
    return {t.strip() for t in raw.split("|") if t.strip()}


def _check_one_gene_one_finding(p: EconomicsReportPayload) -> list[Finding]:
    """A gene must not resolve to more than one monetized finding.

    Two valuation paths used to price ACMG genes independently and disagree by
    200x on the same gene in the same run — one passed the curated QALY figure
    through raw, the other multiplied it by a 0.005 population frequency. Both
    rendered, on different pages, each internally consistent, so nothing
    compared them. The report said two different things about one variant and
    the gate had no opinion.

    Keyed on gene rather than on pathway id deliberately: the ids were derived
    from display text, so rewording a finding produced a new id and two records
    for one gene looked like two findings.
    """
    # A GATE KEYED ON IDENTITY IS BLIND TO RECORDS THAT LACK IT, which is the
    # population it most needs to see. When this check first shipped, gene was
    # populated on 3 of 49 findings, so the duplicate it was written to catch —
    # one threaded copy of LDLR and one untraced copy — sat directly underneath
    # it and did not fire. The six ERRORs it raised against reconstructed
    # pre-fix state gave a misleading impression of its reach.
    #
    # So identity falls back to the gene symbol recoverable from the display
    # name. That is the same text-sniffing this codebase is removing elsewhere,
    # and it is the right call *here* specifically because a validator's job is
    # to catch records that are malformed. Refusing to look at a record until it
    # is well-formed makes the check agree with the bug.
    def _identity(f) -> str:
        # A SET, so a compound symbol is compared by the genes it names. Two
        # tables spelled one HLA haplotype "HLA-DQA1" and "HLA-DQA1/HLA-DQB1";
        # as strings those never collided, so the duplicate they described
        # printed twice with identical economics and this check stayed silent.
        toks = _gene_tokens(f.gene)
        if toks:
            return "|".join(sorted(toks))
        name = (f.display_name or f.finding_id or "")
        for tok in name.replace("/", " ").replace("-", " ").split():
            t = tok.strip("().,").upper()
            if len(t) >= 3 and t.isalnum() and any(c.isdigit() for c in t) \
                    and t[0].isalpha():
                return t          # gene-shaped: letters then digits, e.g. MLH1
        return ""

    by_gene: dict[str, list[str]] = {}
    for f in p.findings:
        g = _identity(f)
        if not g or not f.is_monetized:
            continue
        by_gene.setdefault(g, []).append(f.display_name or f.finding_id or "?")

    # OVERLAPPING SYMBOL SETS COUNT AS THE SAME GENE. "HLA-DQA1" is a subset of
    # "HLA-DQA1|HLA-DQB1", and a finding keyed on each is one finding described
    # two ways, not two findings.
    keys = sorted(by_gene, key=lambda k: (-len(k.split("|")), k))
    merged: dict[str, list[str]] = {}
    for k in keys:
        toks = set(k.split("|"))
        host = next((m for m in merged if set(m.split("|")) & toks), None)
        if host is None:
            merged[k] = list(by_gene[k])
        else:
            merged[host].extend(by_gene[k])
    by_gene = merged

    out: list[Finding] = []
    for gene, names in sorted(by_gene.items()):
        if len(names) > 1:
            out.append(Finding(
                Severity.ERROR, "Gene valued more than once",
                f"{gene} resolves to {len(names)} monetized findings "
                f"({'; '.join(n[:44] for n in names)}). One variant cannot "
                f"carry two dollar figures — one of the paths is "
                f"double-counting it",
                "findings.gene"))
    return out


def _check_render_identity(p: EconomicsReportPayload) -> list[Finding]:
    """A finding rendered in more than one place must render identical values.

    Page 3 and page 4 of one report showed $2,579 vs $6,891 averted, 0.004 vs
    0.124 QALYs, and $100 vs $0 to act for what a reader would read as the same
    finding — while the model had charged $500. Three values for one field, none
    of them the one used. The $0 was the damaging one: it reads as "free to act"
    and inflates net benefit for anyone checking the arithmetic themselves.

    Enforced on identity rather than on position, so it holds however the pages
    are laid out: two records claiming the same gene AND the same condition must
    agree on every reported figure, including intervention cost.
    """
    seen: dict[tuple[str, str], object] = {}
    out: list[Finding] = []
    for f in p.findings:
        key = ((f.gene or "").strip().upper(),
               (f.condition_id or "").strip().lower())
        if not key[0]:
            continue
        prev = seen.get(key)
        if prev is None:
            seen[key] = f
            continue
        for field, label in (("medical_cost_averted", "averted cost"),
                             ("expected_qaly_gain", "QALY gain"),
                             ("intervention_cost", "cost to act"),
                             ("canonical_expected_nmb", "expected NMB")):
            a, b = getattr(prev, field, None), getattr(f, field, None)
            if a is None or b is None or a == b:
                continue
            out.append(Finding(
                Severity.ERROR, "Same finding rendered with different values",
                f"{key[0]} reports {label} as {a} and {b} in the same report; "
                f"a reader comparing two pages would see two answers for one "
                f"finding",
                f"findings.{field}"))
    return out


# ── divergences that are real but not errors ──────────────────────────────────

def _check_structural_crosscheck(p: EconomicsReportPayload) -> list[Finding]:
    sx = p.structural_crosscheck
    if not sx.available:
        return []
    out: list[Finding] = []
    # FORWARD GUARD, retained. `is_reference_case` is hardcoded False at
    # report/payload.py:1179, so this cannot fire from the production
    # construction site today -- but tests exercise it directly and it is the
    # check that would catch a future change wiring it True. A guard that is
    # currently unreachable is not the same as a guard that is wrong.
    if sx.is_reference_case:
        out.append(Finding(
            Severity.ERROR, "Structural cross-check misclassified",
            "the Markov model is flagged as the reference case; it uses generic "
            "cohort parameters and is not genome-specific",
            "structural_crosscheck.is_reference_case"))

    # AND the check that was actually missing. `is_reference_case` being
    # False was treated as sufficient, but the real risk is the cross-check
    # being READ as a genome-attributable result regardless of that flag.
    # Audited 2026-09-11: the Markov arm contains
    # no genomic mechanism (no test cost, yield or carrier fraction) and
    # applies its risk reduction to 100% of a generic cohort, so its
    # life-years are a management effect, not genomic value.
    # A life-year figure whose quarantine marker is MISSING is an ERROR, not
    # an INFO. The distinction matters because the existing disclaimer lives
    # in a renderer label ("Incremental (management, NOT genome-attributable)"
    # at report/renderers.py) -- prose that any future refactor can drop while
    # the float keeps rendering. The marker is structural; its absence means
    # the number's provenance can no longer be established.
    if sx.markov_incremental_life_years and sx.markov_ly_evidence_qualified \
            is not False:
        out.append(Finding(
            Severity.ERROR,
            "Life-years rendered without a provenance marker",
            f"the structural cross-check reports "
            f"{sx.markov_incremental_life_years:.4f} incremental life-years "
            f"but carries `life_years_evidence_qualified="
            f"{sx.markov_ly_evidence_qualified!r}` instead of the required "
            f"False. Either the legacy engine lost its quarantine marker or "
            f"an engine was swapped behind this consumer; a survival figure "
            f"with unestablished provenance must not be rendered",
            "structural_crosscheck.markov_ly_evidence_qualified"))

    if sx.markov_incremental_life_years and not sx.is_reference_case:
        out.append(Finding(
            Severity.INFO, "Structural cross-check is not genome-attributable",
            f"the Markov cross-check reports "
            f"{sx.markov_incremental_life_years:.4f} incremental life-years "
            f"from a generic cohort with no genomic mechanism in the model. "
            f"It may be shown as a management-effect cross-check and must "
            f"not be presented as life-years gained from this genome",
            "structural_crosscheck.markov_incremental_life_years"))

    ref_q = p.reference_case.incremental_qalys
    if ref_q and sx.markov_qaly_gain:
        factor = sx.markov_qaly_gain / ref_q
        if factor > 3.0 or factor < (1 / 3.0):
            out.append(Finding(
                Severity.WARNING, "Structural cross-check divergence",
                f"the Markov cross-check reports {sx.markov_qaly_gain:.3f} "
                f"incremental QALYs against the reference case's {ref_q:.4f} "
                f"({factor:.1f}x). Both may be correct — they model different "
                f"cohorts over different horizons — but the two must not be "
                f"rendered at equal visual weight, and the cross-check must "
                f"not be presented as this genome's result",
                "structural_crosscheck.markov_qaly_gain"))
    return out


def _check_pricing_path_divergence(p: EconomicsReportPayload) -> list[Finding]:
    """What remains of C3 after canonicalization.

    Findings are now merged one record per economic pathway, with the
    registry-backed parametric expected NMB canonical and the curated figure
    demoted to an audit field. A pathway therefore cannot carry two competing
    values any more, and the old "which of these two numbers is it" warning
    describes a world that no longer exists.

    Three things are still worth saying: which findings have no standardized
    value at all, which canonical records still hang off an identifier
    slugified from display text, and how far the retained curated figures sit
    from the canonical ones.
    """
    out: list[Finding] = []

    unstandardized = [f for f in p.findings
                      if f.is_monetized and f.canonical_expected_nmb is None]
    if unstandardized:
        out.append(Finding(
            Severity.WARNING, "Findings without a standardized value",
            f"{len(unstandardized)} monetized finding(s) have no registry-backed "
            f"parametric pathway and therefore no canonical expected NMB: "
            + ", ".join(sorted(f.display_name for f in unstandardized)[:4])
            + '. They render with finding, action and evidence intact and '
              '"not yet standardized" in place of a value; no figure is '
              'invented for them', "findings.canonical_expected_nmb"))

    legacy_ids = [f for f in p.findings
                  if f.canonical_expected_nmb is not None
                  and f.pathway_id_is_legacy]
    if legacy_ids:
        out.append(Finding(
            Severity.WARNING, "Canonical records on legacy identifiers",
            f"{len(legacy_ids)} canonical finding(s) still key on an id derived "
            f"from display text, so rewording the finding would move the id: "
            + ", ".join(sorted(f.display_name[:40] for f in legacy_ids)[:4])
            + ". Those extractors need semantic components, as the "
              "pharmacogenomics extractor now has",
            "findings.economic_pathway_id"))

    for f in p.findings:
        if f.canonical_expected_nmb is None or f.legacy_curated_value is None:
            continue
        a, b = f.legacy_curated_value, f.canonical_expected_nmb
        if a == 0 and b == 0:
            continue
        sign_flip = (a >= 0) != (b >= 0)
        if sign_flip or abs(a - b) > max(1000.0, abs(b) * 0.5):
            out.append(Finding(
                Severity.INFO, "Legacy curated value diverges",
                f"'{f.display_name}': canonical expected NMB ${b:,.0f}, legacy "
                f"curated figure ${a:,.0f}"
                + (" — opposite signs" if sign_flip else "")
                + ". The curated figure is retained for audit only and is not "
                  "an alternative NMB: it conditions on genotype prevalence "
                  "rather than event probability. See report/reconcile.py",
                f"findings[{f.economic_pathway_id}]"))
    return out


def _check_wgs_only_flag(p: EconomicsReportPayload) -> list[Finding]:
    """A flag that never varies is usually a flag that is never written.

    `is_wgs_only` is the sole input to the testing-decision page's observed
    column. It was declared and defaulted and never assigned on the unpriced
    path, so every finding of every report read False and that column returned
    0 findings and $0 - for this genome, for every genome, always. A constant
    presented as a measurement, with an interpretive paragraph written on top
    of it.

    Uniformity is legitimate: a chip export genuinely has no sequencing-only
    findings. So this warns rather than errors, and says which value it is
    stuck on so the reader can judge whether that is plausible for the input.
    """
    f = p.findings
    if len(f) < 3:
        return []
    vals = {bool(x.is_wgs_only) for x in f}
    if len(vals) > 1:
        return []
    stuck = next(iter(vals))
    return [Finding(
        Severity.WARNING, "WGS-only flag does not vary",
        f"all {len(f)} findings report is_wgs_only={stuck}. That is expected "
        "for a genotyping array and suspect for a whole-genome callset, where "
        "a genome-wide variant scan should surface findings no array "
        "interrogates. The testing decision's observed column reads this field "
        "and nothing else",
        "findings.is_wgs_only")]


def _check_provenance(p: EconomicsReportPayload) -> list[Finding]:
    out: list[Finding] = []
    pr = p.provenance
    # 75.0 -> 74.0, the third copy of this threshold and the one that was
    # hardest to find: it lives in the payload validator rather than beside the
    # other two. A constant duplicated across three files is a constant that
    # will disagree with itself eventually, which is the same class of defect as
    # the two gene-anchor tables. Moved together here; worth registering once
    # rather than thrice.
    # 75.0 -> 68.0 (decision D-045): five `derived` values retiered to `assumption`; see test_econ_params.
    if pr.registry_pct_sourced and pr.registry_pct_sourced < 68.0:
        out.append(Finding(
            Severity.ERROR, "Registry provenance floor",
            f"registry is {pr.registry_pct_sourced:.1f}% sourced, below the "
            f"68% floor asserted in tests/unit/test_econ_params.py",
            "provenance.registry_pct_sourced"))
    if pr.model_pct_unsourced and pr.model_pct_unsourced > 10.0:
        out.append(Finding(
            Severity.WARNING, "Unsourced model parameters",
            f"{pr.model_pct_unsourced:.1f}% of known model parameters rest on "
            f"judgment alone: no source prints them", "provenance.model_pct_unsourced"))
    if pr.registry_pct_sourced and pr.model_pct_resolvable:
        out.append(Finding(
            Severity.INFO, "Two provenance denominators",
            f"registry coverage is {pr.registry_pct_sourced:.1f}% of "
            f"{pr.registry_n_parameters} registered parameters; whole-model "
            f"coverage is {pr.model_pct_resolvable:.1f}% of "
            f"{pr.model_n_total_known} known parameters. These are different "
            f"denominators and must each be labeled as such — collapsing them "
            f"into one figure would create an inconsistency, not remove one",
            "provenance"))
    if pr.weighted_provenance is None:
        out.append(Finding(
            Severity.INFO, "Weighted provenance not implemented",
            "sensitivity-weighted evidence scoring is deferred; raw provenance "
            "categories are reported instead. See the TODO on "
            "Provenance.weighted_provenance", "provenance.weighted_provenance"))

    odd = sorted({f.raw_evidence_confidence for f in p.findings
                  if f.raw_evidence_confidence
                  and f.raw_evidence_confidence.strip().lower()
                  not in ("high", "moderate", "low")})
    if odd:
        out.append(Finding(
            Severity.WARNING, "Unrecognized confidence vocabulary",
            f"producing modules emitted confidence value(s) {odd} that the "
            f"economics layer does not know. _CONFIDENCE_CONC in "
            f"value_of_information.py has keys high/moderate/low only, so "
            f"these silently take the moderate concentration in the "
            f"probabilistic analysis. Display is normalized here; the PSA "
            f"spread is not", "findings.raw_evidence_confidence"))

    low = [f for f in p.findings
           if (f.evidence_confidence or "").lower() == "low" and f.is_monetized]
    if low:
        out.append(Finding(
            Severity.WARNING, "Low-confidence findings carry value",
            f"{len(low)} monetized finding(s) rest on low-confidence evidence: "
            + ", ".join(sorted({f.display_name for f in low})[:5]),
            "findings"))
    return out


def _note_legitimate_differences(p: EconomicsReportPayload) -> list[Finding]:
    """Differences that are correct and must be explained, never equalized."""
    out: list[Finding] = []
    r, u = p.reference_case, p.uncertainty
    if u.psa_available and r.nmb and u.psa_mean_nmb:
        out.append(Finding(
            Severity.INFO, "Deterministic vs probabilistic NMB",
            f"reference-case NMB is ${r.nmb:,.0f}; the mean across "
            f"{u.psa_iterations:,} probabilistic simulations is "
            f"${u.psa_mean_nmb:,.0f}. Both are correct. Neither may be "
            f"labeled 'Net monetary benefit' without a qualifier",
            "reference_case.nmb vs uncertainty.psa_mean_nmb"))

    pooled_total = sum(c.nmb for c in p.condition_results)
    per_finding_total = sum(f.canonical_expected_nmb or 0.0
                            for f in p.findings)
    if pooled_total and per_finding_total:
        out.append(Finding(
            Severity.INFO, "Per-finding vs pooled totals",
            f"per-finding values sum to ${per_finding_total:,.0f}; the pooled "
            f"condition results sum to ${pooled_total:,.0f}. Correlated "
            f"findings are combined on the risk scale and each condition is "
            f"charged one cost of illness, so per-finding values are not "
            f"additive and must not be presented as though they were",
            "findings vs condition_results"))
    return out


# ── presentation ──────────────────────────────────────────────────────────────

def format_report(findings: list[dict[str, Any]]) -> str:
    """A plain-text summary, for CLI output and test failure messages."""
    if not findings:
        return "No report-consistency findings."
    lines = []
    for sev in (Severity.ERROR, Severity.WARNING, Severity.INFO):
        group = [f for f in findings if f.get("severity") == sev]
        if not group:
            continue
        lines.append(f"{sev} ({len(group)})")
        for f in group:
            lines.append(f"  - [{f.get('check')}] {f.get('detail')}")
    return "\n".join(lines)
