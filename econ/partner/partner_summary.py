# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Partner-facing economic summary — the Layer A data contract.

WHY THIS MODULE EXISTS. `report/partner_report.py` is a formatter and nothing
else. Every quantity a partner sees is derived here, stamped with machine-
readable semantics, validated, and only then handed to a renderer. The renderer
may not add, subtract, average, or re-scale anything.

The summary is derived from exactly one source: the payload built by
`econ/audit/report_payload.py::build_payload` (tests and tools only; the production report's payload is the
separate `report/payload.py::build_report_payload`). If
Layer A and Layer B ever disagree on a number, that is a bug in this module, not
a modeling choice.

THE SEMANTIC STAMP. Every `Metric` carries five machine-readable fields:

    metric_type        what kind of quantity this is
    beneficiary_scope  who the money accrues to
    time_basis         what point in time the figure refers to
    realization_state  whether it has happened, is expected, or is conditional
    qualification      the sentence that must travel with the number

These exist so that phrasing and styling are selected from the *semantic
category* and never from the magnitude. A $5,881 conditional payoff and a $4.55
conditional payoff get identical treatment; a $4.55 expected value and a $4.55
conditional payoff do not.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.partner_summary` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.partner_summary"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "partner_summary", _sys.modules[__name__])

import re
from dataclasses import dataclass, field
from typing import Any

# --- metric_type ------------------------------------------------------------
MONEY_CONDITIONAL = "money_conditional"
MONEY_EXPECTED = "money_expected"
MONEY_REALIZED = "money_realized"
COUNT = "count"

_METRIC_TYPES = frozenset({MONEY_CONDITIONAL, MONEY_EXPECTED, MONEY_REALIZED, COUNT})
_MONEY_TYPES = frozenset({MONEY_CONDITIONAL, MONEY_EXPECTED, MONEY_REALIZED})

# --- beneficiary_scope ------------------------------------------------------
INDIVIDUAL = "individual"
PAYER = "payer"
RELATIVE = "relative"
PROSPECTIVE_CHILD = "prospective_child"
MULTI_ARM = "multi_arm"
NO_BENEFICIARY = "no_beneficiary"

_SCOPES = frozenset({INDIVIDUAL, PAYER, RELATIVE, PROSPECTIVE_CHILD,
                     MULTI_ARM, NO_BENEFICIARY})

#: The only scope for which second-person address ("your value") is truthful.
#: A multi-arm figure mixes money accruing to a payer, a relative and a
#: prospective child; calling that total "yours" is false, not merely informal.
_SECOND_PERSON_SCOPES = frozenset({INDIVIDUAL})

#: Human-readable beneficiary label. Every partner-facing money metric must
#: print one of these next to the number.
SCOPE_LABEL = {
    INDIVIDUAL: "accrues to the sequenced individual",
    PAYER: "accrues to the payer",
    RELATIVE: "accrues to a relative",
    PROSPECTIVE_CHILD: "accrues to a prospective child",
    MULTI_ARM: "spans multiple beneficiaries — not one person's gain",
    NO_BENEFICIARY: "not a monetary quantity",
}

# --- time_basis -------------------------------------------------------------
REALIZED_TO_DATE = "realized_to_date"
CONDITIONAL_ON_TRIGGER = "conditional_on_trigger"
EXPECTED_PRESENT_VALUE = "expected_present_value"
NOT_TIME_BASED = "not_time_based"

_TIME_BASES = frozenset({REALIZED_TO_DATE, CONDITIONAL_ON_TRIGGER,
                         EXPECTED_PRESENT_VALUE, NOT_TIME_BASED})

# --- realization_state ------------------------------------------------------
REALIZED = "realized"
MODELED_EXPECTED = "modeled_expected"
MODELED_CONDITIONAL = "modeled_conditional"
NOT_APPLICABLE = "not_applicable"

_STATES = frozenset({REALIZED, MODELED_EXPECTED, MODELED_CONDITIONAL,
                     NOT_APPLICABLE})

#: Stage 27. The presentation class is a pure function of realization_state.
#: Two metrics in the same state get the same class however far apart their
#: values are; two metrics in different states never share a class.
STATE_CLASS = {
    REALIZED: "m-realized",
    MODELED_EXPECTED: "m-expected",
    MODELED_CONDITIONAL: "m-conditional",
    NOT_APPLICABLE: "m-count",
}

#: metric_type -> the (time_basis, realization_state) it is *required* to carry.
#: This is what makes a conditional payoff unable to masquerade as an expected
#: value: the pairing is checked at construction, not at render time.
_REQUIRED_SEMANTICS = {
    MONEY_CONDITIONAL: (CONDITIONAL_ON_TRIGGER, MODELED_CONDITIONAL),
    MONEY_EXPECTED: (EXPECTED_PRESENT_VALUE, MODELED_EXPECTED),
    MONEY_REALIZED: (REALIZED_TO_DATE, REALIZED),
    COUNT: (NOT_TIME_BASED, NOT_APPLICABLE),
}


@dataclass(frozen=True)
class Metric:
    """One partner-facing quantity, with its semantics attached.

    The guards in ``__post_init__`` run on ``dataclasses.replace`` too, so a
    metric cannot be re-stamped into a more flattering category after the fact.
    """

    key: str
    label: str
    value: float | int
    metric_type: str
    beneficiary_scope: str
    time_basis: str
    realization_state: str
    qualification: str
    technical: str = ""

    def __post_init__(self) -> None:
        if self.metric_type not in _METRIC_TYPES:
            raise ValueError(f"unknown metric_type {self.metric_type!r}")
        if self.beneficiary_scope not in _SCOPES:
            raise ValueError(f"unknown beneficiary_scope {self.beneficiary_scope!r}")
        if self.time_basis not in _TIME_BASES:
            raise ValueError(f"unknown time_basis {self.time_basis!r}")
        if self.realization_state not in _STATES:
            raise ValueError(f"unknown realization_state {self.realization_state!r}")

        want_time, want_state = _REQUIRED_SEMANTICS[self.metric_type]
        if self.time_basis != want_time:
            raise ValueError(
                f"{self.key}: metric_type {self.metric_type} requires time_basis "
                f"{want_time}, got {self.time_basis}")
        if self.realization_state != want_state:
            raise ValueError(
                f"{self.key}: metric_type {self.metric_type} requires "
                f"realization_state {want_state}, got {self.realization_state}")

        if self.metric_type == COUNT and self.beneficiary_scope != NO_BENEFICIARY:
            raise ValueError(f"{self.key}: a count has no beneficiary")
        if self.metric_type in _MONEY_TYPES and self.beneficiary_scope == NO_BENEFICIARY:
            raise ValueError(f"{self.key}: a money metric must name a beneficiary")

        # A modeled number without a qualification is a bare claim.
        if self.realization_state in (MODELED_EXPECTED, MODELED_CONDITIONAL):
            if not self.qualification.strip():
                raise ValueError(f"{self.key}: modeled metric needs a qualification")

    @property
    def is_money(self) -> bool:
        return self.metric_type in _MONEY_TYPES

    @property
    def permits_second_person(self) -> bool:
        """Whether "your" may be used of this number."""
        return self.beneficiary_scope in _SECOND_PERSON_SCOPES

    @property
    def beneficiary_label(self) -> str:
        return SCOPE_LABEL[self.beneficiary_scope]

    @property
    def css_class(self) -> str:
        """Stage 27: derived from semantic state, never from magnitude."""
        return STATE_CLASS[self.realization_state]


@dataclass(frozen=True)
class PartnerSummary:
    """Everything Layer A is allowed to render."""

    metrics: dict[str, Metric]
    mechanisms: list[dict[str, Any]]
    refusals: list[dict[str, Any]]
    refusals_shown: list[dict[str, Any]]
    refusals_not_shown: int
    flagship: dict[str, Any] | None
    unresolved: list[dict[str, Any]]
    reconciles: bool
    provenance: dict[str, Any] = field(default_factory=dict)

    def metric(self, key: str) -> Metric:
        return self.metrics[key]


# ---------------------------------------------------------------------------
# Derivation. All Layer A arithmetic lives below this line.
# ---------------------------------------------------------------------------

#: mechanism -> the beneficiary scope the canonical payload assigns it.
_MECHANISM_SCOPE = {
    "individual": INDIVIDUAL,
    "payer": PAYER,
    "relative": RELATIVE,
    "prospective_child": PROSPECTIVE_CHILD,
}

#: The mechanism-map states that carry a defensible number: a conditional payoff, or an expected value once every row of the
#: mechanism is booked. Counting "Conditional" alone read a mechanism resolved to an expected value as unpriced, which a ledger
#: gated to one genome produces (CYP2C19 alone books its health increment and its avoided assay; Phase 9, 2026-11-16).
_PRICED_STATUSES = frozenset({"Conditional", "Expected value"})


def _scope_of(beneficiary: str) -> str:
    return _MECHANISM_SCOPE.get(str(beneficiary or "").strip().lower(), MULTI_ARM)


def _mechanism_view(payload) -> list[dict[str, Any]]:
    """Mechanisms as a partner reads them: what was evaluated, and its state."""
    out: list[dict[str, Any]] = []
    for m in payload.mechanism_map or []:
        value = m.get("value")
        out.append({
            "mechanism": m.get("mechanism", ""),
            "beneficiary_scope": _scope_of(m.get("beneficiary", "")),
            "beneficiary_label": SCOPE_LABEL[_scope_of(m.get("beneficiary", ""))],
            "value": value,
            "status": m.get("status", ""),
            "n_pathways": int(m.get("n") or 0),
            "priced": value is not None and m.get("status") in _PRICED_STATUSES,
        })
    return out


#: Packages whose internals must not surface in a partner artifact. Layer B
#: prose is written for an internal reviewer and cites modules by name; a
#: refusal reason inherited verbatim therefore leaks implementation detail.
_PRIVATE_PACKAGES = ("core", "econ", "risk", "pgx", "wellness", "ancestry",
                     "report", "tools")

_RSID = re.compile(r"\brs\d{3,}\b")

_MODULE_REF = re.compile(
    r"`?\b(?:" + "|".join(_PRIVATE_PACKAGES) + r")[./][A-Za-z_][A-Za-z0-9_]*"
    r"(?:\.py)?`?")


def partner_safe(text: str) -> str:
    """Strip internal module references from prose bound for a partner.

    The reference is replaced rather than deleted, so the sentence keeps its
    meaning: a reader still learns that two internal routes disagreed, which
    is the substance of the refusal, without learning where that check lives.
    """
    out = _MODULE_REF.sub("an internal consistency check", str(text or ""))
    # AND NOT THE MARKER PANEL. Refusal prose written for an internal reviewer
    # names the exact rsIDs a panel tests -- "three of the four CPIC-tested
    # DPYD alleles are verified here (rs..., rs..., rs...)". That enumerates
    # which markers GenomeLens carries and which it lacks, which is the panel
    # itself. The count survives, because the count is the argument.
    return _RSID.sub("a tested allele", out)


def _conditional_total_membership(payload) -> dict[str, bool]:
    """benefit_id -> is this pathway's payoff inside the headline total?

    WHY THIS EXISTS. A frontier entry is NOT a pathway whose money was
    forgone. For most of them the conditional payoff is reported -- it is
    part of the headline -- and what the named blocker prevents is the
    conversion of that payoff into a bookable expected present value.
    Describing every frontier entry as value "not claimed" contradicts the
    headline on the facing page, because the six frontier payoffs in the
    reference fixture ARE the headline, to the cent.

    Membership is read from the reconciliation's own flag rather than
    recomputed by summation, so this cannot drift from Layer B.
    """
    out: dict[str, bool] = {}
    for arm in (payload.reconciliation or {}).get("arms", {}).values():
        for mech in arm.get("mechanisms", {}).values():
            for b in mech.get("benefits", []):
                out[b.get("economic_benefit_id", "")] = bool(
                    b.get("included_in_conditional_total"))
    return out


#: How many refusals the two-page executive layer shows.
#:
#: The page must be two pages for ANY genome, and the refusal list is the one
#: band whose height scales with the data -- a genome with twenty blocked
#: pathways would otherwise silently become a four-page document. Capping the
#: list bounds the layout structurally instead of relying on the copy staying
#: short. The remainder is never dropped in silence: it is counted, rendered,
#: and pointed at the detailed report.
REFUSALS_SHOWN = 6


def _refusal_view(payload) -> list[dict[str, Any]]:
    """Pathways GenomeLens declined to price, and the reason it declined.

    Ordered by the size of the payoff withheld, so the most material refusal
    -- the largest number GenomeLens could have claimed and did not -- leads.
    Refusals carrying no payoff sort last; they are still refusals, but a
    partner asking "what did you leave on the table?" is asking about the
    ones with a number.
    """
    booked = _conditional_total_membership(payload)
    out: list[dict[str, Any]] = []
    for f in payload.frontier or []:
        bid = f.get("benefit_id", "")
        out.append({
            "benefit_id": bid,
            "mechanism": f.get("mechanism", ""),
            "status": f.get("status", ""),
            "reason": partner_safe(f.get("blocked") or ""),
            "withheld_payoff": f.get("payoff"),
            "payoff_in_conditional_total": bool(booked.get(bid, False)),
            # Outside the conditional total for OPPOSITE reasons: because
            # it was booked, or because it was withheld. Collapsing the two
            # is how a booked pathway gets described as money forgone.
            "booked_expected_value": f.get("expected_present_value"),
        })
    out.sort(key=lambda r: (r["withheld_payoff"] is None,
                            -(r["withheld_payoff"] or 0.0)))
    return out


def _flagship(payload) -> dict[str, Any] | None:
    """Pick the example a partner can interrogate.

    Selection is by *identity confidence first*, value second. A large
    number can reach its allele by tag proxy; a partner who asks "how did you
    call that?" deserves an answer that does not begin with a caveat, so
    tag-proxy findings are never chosen as the flagship, however large. Among
    verified findings, one that reaches an expected present value is preferred.
    """
    verified = [f for f in (payload.top_findings or [])
                if str(f.get("identity", "")).strip().lower() == "verified"]
    if not verified:
        return None
    # Prefer an example that carries the whole chain through to an expected
    # present value. A parameter-blocked finding can show a large conditional
    # payoff but cannot demonstrate what that payoff collapses to once the
    # trigger probability is applied, which is the point of the example.
    complete = [f for f in verified if f.get("expected_value") is not None]
    best = max(complete or verified,
               key=lambda f: float(f.get("headline_value") or 0.0))
    return {
        "gene": best.get("gene", ""),
        "drug": best.get("drug", ""),
        "identity": best.get("identity", ""),
        "conditional_payoff": best.get("headline_value"),
        "expected_value": best.get("expected_value"),
        "trigger_probability": best.get("trigger_probability"),
        "consequence": best.get("consequence", ""),
        "action": best.get("action", ""),
        "evidence": best.get("evidence", ""),
    }


def _expected_individual(payload) -> float:
    """Genome-attributable expected present value in the individual arm."""
    for q in payload.quantities or []:
        if q.get("kind") == "money" and "Expected future genomic health value" in str(q.get("label", "")):
            return float(q.get("value") or 0.0)
    return 0.0


def _replacement_expected(payload) -> float:
    """Expected value of testing the payer may not need to repeat."""
    for q in payload.quantities or []:
        if q.get("kind") == "money" and "Future testing potentially avoided" in str(q.get("label", "")):
            return float(q.get("value") or 0.0)
    return 0.0


def _realized(payload) -> float:
    for q in payload.quantities or []:
        if q.get("kind") == "money" and "Current realized value" in str(q.get("label", "")):
            return float(q.get("value") or 0.0)
    return 0.0


def _management_total(payload) -> float:
    """Value of the correct treatment however it is reached.

    The genome-attributable figure is a SHARE of this, not a substitute for
    it. Showing the attributable number without its denominator invites a
    reader to assume GenomeLens claims the whole management benefit.
    """
    for q in payload.quantities or []:
        if q.get("kind") == "money" and "Total management value modeled" in str(q.get("label", "")):
            return float(q.get("value") or 0.0)
    return 0.0


def build_partner_summary(payload) -> PartnerSummary:
    """Derive the Layer A contract from the canonical Layer B payload."""
    head = payload.headline or {}
    mechanisms = _mechanism_view(payload)
    refusals = _refusal_view(payload)

    n_mechanisms = len(mechanisms)
    n_priced = sum(1 for m in mechanisms if m["priced"])
    n_scopes = len({m["beneficiary_scope"] for m in mechanisms})
    n_pathways = sum(m["n_pathways"] for m in mechanisms)

    metrics: dict[str, Metric] = {}

    def add(m: Metric) -> None:
        metrics[m.key] = m

    add(Metric(
        key="mechanisms_evaluated",
        label="Distinct economic mechanisms evaluated",
        value=n_mechanisms,
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="len(mechanism_map)"))

    add(Metric(
        key="mechanisms_priced",
        label="Mechanisms that resolved to a defensible number",
        value=n_priced,
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="mechanisms with a value and a Conditional or Expected value status"))

    add(Metric(
        key="pathways_evaluated",
        label="Clinical pathways carried through the economic model",
        value=n_pathways,
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="sum of mechanism pathway counts"))

    add(Metric(
        key="beneficiary_classes",
        label="Distinct beneficiaries the value is separated across",
        value=n_scopes,
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="distinct beneficiary scopes in mechanism_map"))

    add(Metric(
        key="pathways_blocked",
        label="Pathways blocked on a named evidence gap",
        value=len(refusals),
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="len(frontier)"))

    # Of the blocked pathways, only those carrying no payoff at all are
    # genuinely unpriced. The rest are priced conditionally and blocked one
    # step later, at the expected present value.
    add(Metric(
        key="pathways_without_any_value",
        label="Blocked pathways carrying no claimable value at all",
        value=sum(1 for r in refusals if r["withheld_payoff"] is None),
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="frontier entries with no payoff"))

    add(Metric(
        key="conditional_payoff",
        label="Modeled payoff if the triggering circumstances occur",
        value=float(head.get("conditional_payoff") or 0.0),
        metric_type=MONEY_CONDITIONAL, beneficiary_scope=MULTI_ARM,
        time_basis=CONDITIONAL_ON_TRIGGER, realization_state=MODELED_CONDITIONAL,
        qualification=str(head.get("qualifier") or
                          "Conditional on a triggering event; spans several beneficiaries."),
        technical="conditional payoff summed across arms"))

    add(Metric(
        key="expected_individual",
        label="Expected present value, sequenced individual",
        value=_expected_individual(payload),
        metric_type=MONEY_EXPECTED, beneficiary_scope=INDIVIDUAL,
        time_basis=EXPECTED_PRESENT_VALUE, realization_state=MODELED_EXPECTED,
        qualification=("Probability-weighted and discounted. Lower-bound "
                       "scenario: pathways blocked on an unsourced parameter "
                       "contribute nothing."),
        technical="genome-attributable expected present value, individual arm"))

    add(Metric(
        key="expected_payer",
        label="Expected present value, payer",
        value=_replacement_expected(payload),
        metric_type=MONEY_EXPECTED, beneficiary_scope=PAYER,
        time_basis=EXPECTED_PRESENT_VALUE, realization_state=MODELED_EXPECTED,
        qualification=("Testing the payer may not need to repeat. Claimed only "
                       "where the existing result is an adequate substitute for "
                       "the test it would replace."),
        technical="replacement-testing expected value, payer arm"))

    add(Metric(
        key="pathways_priced_but_unbookable",
        label="Blocked pathways that still carry a conditional payoff",
        value=sum(1 for r in refusals if r["withheld_payoff"] is not None),
        metric_type=COUNT, beneficiary_scope=NO_BENEFICIARY,
        time_basis=NOT_TIME_BASED, realization_state=NOT_APPLICABLE,
        qualification="", technical="frontier entries with a payoff"))

    add(Metric(
        key="management_total",
        label="Total management value modeled",
        value=_management_total(payload),
        metric_type=MONEY_EXPECTED, beneficiary_scope=INDIVIDUAL,
        time_basis=EXPECTED_PRESENT_VALUE, realization_state=MODELED_EXPECTED,
        qualification=("The worth of the correct treatment however it is "
                       "reached. GenomeLens books only the share attributable "
                       "to the genome, so this figure is the denominator, not "
                       "a claim."),
        technical="value of correct treatment however reached"))

    add(Metric(
        key="realized_to_date",
        label="Value realized so far",
        value=_realized(payload),
        metric_type=MONEY_REALIZED, beneficiary_scope=INDIVIDUAL,
        time_basis=REALIZED_TO_DATE, realization_state=REALIZED,
        qualification="", technical="value already banked"))

    return PartnerSummary(
        metrics=metrics,
        mechanisms=mechanisms,
        refusals=refusals,
        refusals_shown=refusals[:REFUSALS_SHOWN],
        refusals_not_shown=len(refusals[REFUSALS_SHOWN:]),
        flagship=_flagship(payload),
        unresolved=refusals,
        reconciles=bool(head.get("reconciles")),
    )


__all__ = [
    "Metric", "PartnerSummary", "build_partner_summary", "partner_safe",
    "MONEY_CONDITIONAL", "MONEY_EXPECTED", "MONEY_REALIZED", "COUNT",
    "INDIVIDUAL", "PAYER", "RELATIVE", "PROSPECTIVE_CHILD", "MULTI_ARM",
    "NO_BENEFICIARY", "SCOPE_LABEL", "STATE_CLASS",
    "REALIZED_TO_DATE", "CONDITIONAL_ON_TRIGGER", "EXPECTED_PRESENT_VALUE",
    "NOT_TIME_BASED", "REALIZED", "MODELED_EXPECTED", "MODELED_CONDITIONAL",
    "NOT_APPLICABLE", "REFUSALS_SHOWN",
]
