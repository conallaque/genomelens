# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HOW genomic information creates value, orthogonal to modality and disease.

GenomeLens has been thinking in one mechanism: finding -> disease prevented ->
net monetary benefit. That is one way a genome pays for itself and not the
only one. A diagnosis that ends a five-year workup has value even when no
treatment changes. A WGS result that replaces four single-gene tests has
value that is purely avoided spend. A carrier result changes a reproductive
decision, whose value belongs to a different beneficiary entirely.

WHY THEY MUST NOT BE SUMMED BY DEFAULT. Each mechanism can describe the SAME
underlying benefit from a different angle, and adding them is the most
plausible-looking way to double-count:

  * diagnostic-odyssey value and treatment value can both claim the same
    avoided hospitalization;
  * replacement-testing value and diagnostic-odyssey value can both claim the
    same avoided gene panel;
  * family-cascade value accrues to a RELATIVE, not to the sequenced person,
    so pooling it into an individual total answers a question nobody asked.

So each mechanism carries a beneficiary and an explicit overlap declaration,
and totals are computed per (mechanism, beneficiary) with overlaps subtracted
rather than hoped away.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.value_mechanism` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.value_mechanism"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "value_mechanism", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum


class ValueMechanism(Enum):
    """The channel through which information becomes value."""

    INDIVIDUAL_HEALTH = "individual_health"
    PHARMACOGENOMIC = "pharmacogenomic"
    """Kept distinct from INDIVIDUAL_HEALTH even though it may ultimately
    aggregate into the same total. The audit question "what did PGx
    contribute?" is unanswerable once it has been folded in."""

    DIAGNOSTIC_ODYSSEY = "diagnostic_odyssey"
    REPLACEMENT_TESTING = "replacement_testing"
    REPRODUCTIVE = "reproductive"
    FAMILY_CASCADE = "family_cascade"
    FUTURE_OPTION = "future_option"

    @property
    def beneficiary(self) -> str:
        """Who receives the benefit. Different beneficiaries do not add."""
        if self is ValueMechanism.FAMILY_CASCADE:
            return "relative"
        if self is ValueMechanism.REPRODUCTIVE:
            # ONE SPELLING, and this is the one the rest of the codebase
            # already books under. `econ/reproductive_value.py:263,379` emit
            # `prospective_child` into the payload, and
            # `tools/coverage_frontier_v5.py` builds its LedgerRow with
            # mechanism=REPRODUCTIVE and beneficiary=`prospective_child` --
            # so a single row disagreed with its own mechanism. Dedup keys on
            # `(benefit_id, arm, beneficiary)` in three places
            # (`gateway.py:610,773`, `value_ledger.py:127`), so two spellings
            # under one benefit id share no bucket and BOTH SURVIVE. That is
            # the defect `econ/cross_modal.py` documents costing $1,560, and
            # it was live here for the CFTR partner-screening benefit.
            #
            # `prospective_offspring_and_couple` was the more precise label —
            # the couple does benefit — but precision that double-books is
            # worse than a coarser label that dedups. The richer wording
            # survives in `report/econ_report.py`'s display map.
            return "prospective_child"
        if self is ValueMechanism.REPLACEMENT_TESTING:
            return "payer"
        return "individual"

    @property
    def aggregates_into_individual_health(self) -> bool:
        """Whether this may be added to an individual-health total.

        Reproductive and family-cascade value cannot: their beneficiary is
        someone else. Replacement testing cannot: it is avoided spend, not
        health gain, and mixing it into a QALY-bearing total makes the ICER
        meaningless.
        """
        return self in (ValueMechanism.INDIVIDUAL_HEALTH,
                        ValueMechanism.PHARMACOGENOMIC)


class MechanismStatus(Enum):
    """Whether this mechanism's value is modeled, and if not, why not."""

    MODELED = "modeled"
    OPTION_VALUE_UNMODELED = "option_value_unmodeled"
    """The default for FUTURE_OPTION. Genome reuse has real value and its
    parameters -- probability of reuse, probability new actionable evidence
    emerges, time horizon -- are not evidence-backed here, so no dollars are
    booked."""

    COUNTERFACTUAL_NOT_ESTABLISHED = "counterfactual_not_established"
    """For DIAGNOSTIC_ODYSSEY: no defensible statement of what conventional
    workup would otherwise have occurred. "A diagnosis is valuable" is not a
    counterfactual."""

    NOT_APPLICABLE_ASYMPTOMATIC = "not_applicable_asymptomatic"
    """An incidental finding in an asymptomatic person earns no
    diagnostic-odyssey value: the workup being "avoided" was never going to
    happen."""

    MISSING_PARAMETER = "missing_parameter"
    SUPPRESSED_AS_OVERLAP = "suppressed_as_overlap"
    """Real, and already counted by another mechanism for the same underlying
    benefit."""

    NOT_ASSESSED = "not_assessed"

    @property
    def carries_value(self) -> bool:
        return self is MechanismStatus.MODELED

    @property
    def is_zero_estimate(self) -> bool:
        """No status asserts the value is zero. Same contract as EconStatus."""
        return False


@dataclass(frozen=True)
class DiagnosticOdysseyCounterfactual:
    """What would plausibly have happened WITHOUT the genomic result.

    Every field is a component of an explicit alternative pathway, because the
    failure mode is charging a textbook diagnostic odyssey to a person who
    would never have had one. `symptomatic` gates the whole thing.
    """

    symptomatic: bool = False
    ascertainment_reason: str = ""
    specialist_visits: int | None = None
    imaging_studies: int | None = None
    biochemical_tests: int | None = None
    sequential_gene_panels: int | None = None
    invasive_procedures: int | None = None
    months_to_diagnosis: float | None = None
    inappropriate_treatment_months: float | None = None
    probability_pathway_occurs: float | None = None
    """Not every symptomatic person follows the full pathway. Absent this,
    the model charges the worst case to everyone."""

    source: str = ""

    def resolve(self) -> tuple[bool, MechanismStatus, str]:
        if not self.symptomatic:
            return (False, MechanismStatus.NOT_APPLICABLE_ASYMPTOMATIC,
                    "an asymptomatic finding made by screening avoids no diagnostic "
                    "workup, because none was going to be ordered")
        if not self.ascertainment_reason:
            return (False, MechanismStatus.COUNTERFACTUAL_NOT_ESTABLISHED,
                    "no stated reason the conventional workup would have "
                    "occurred for this person")
        components = (self.specialist_visits, self.imaging_studies,
                      self.biochemical_tests, self.sequential_gene_panels,
                      self.invasive_procedures)
        if not any(c for c in components):
            return (False, MechanismStatus.COUNTERFACTUAL_NOT_ESTABLISHED,
                    "no components of an alternative diagnostic pathway are "
                    "specified, so there is nothing to price")
        if self.probability_pathway_occurs is None:
            return (False, MechanismStatus.COUNTERFACTUAL_NOT_ESTABLISHED,
                    "no probability that this pathway occurs; without it the "
                    "full workup is charged to every case")
        if not self.source:
            return (False, MechanismStatus.MISSING_PARAMETER,
                    "no source for the counterfactual pathway")
        return (True, MechanismStatus.MODELED, "")


@dataclass(frozen=True)
class FutureOptionValue:
    """Value from reinterpreting a genome later. Architecture, not dollars.

    Sequence once, reinterpret as evidence accrues, avoid repeat sequencing.
    Genuine, and every parameter is a guess unless someone has measured it, so
    the default resolution is unmodeled.
    """

    time_horizon_years: int | None = None
    probability_of_reuse: float | None = None
    probability_new_actionable_evidence: float | None = None
    avoided_future_test_cost: float | None = None
    modeled_future_clinical_benefit: float | None = None
    discount_rate: float | None = None
    uncertainty_note: str = ""
    source: str = ""

    def resolve(self) -> tuple[bool, MechanismStatus, str]:
        missing = [n for n, v in (
            ("time_horizon_years", self.time_horizon_years),
            ("probability_of_reuse", self.probability_of_reuse),
            ("probability_new_actionable_evidence",
             self.probability_new_actionable_evidence),
            ("discount_rate", self.discount_rate),
        ) if v is None]
        if missing or not self.source:
            return (False, MechanismStatus.OPTION_VALUE_UNMODELED,
                    "future-option value is real and not parameterized here"
                    + (f"; absent: {', '.join(missing)}" if missing else "")
                    + ("; no source" if not self.source else ""))
        return (True, MechanismStatus.MODELED, "")


@dataclass(frozen=True)
class MechanismClaim:
    """One mechanism's claim on one underlying benefit."""

    mechanism: ValueMechanism
    economic_benefit_id: str
    """The UNDERLYING benefit. Two mechanisms sharing this id are describing
    one thing from two angles, which is the overlap that must be resolved."""

    clinical_pathway_id: str = ""
    status: MechanismStatus = MechanismStatus.NOT_ASSESSED
    amount: float | None = None
    qalys: float | None = None
    exclusion_reason: str = ""
    overlaps_with: tuple[ValueMechanism, ...] = ()
    """Declared overlaps. `resolve_overlaps` uses this rather than guessing."""

    source: str = ""

    @property
    def beneficiary(self) -> str:
        return self.mechanism.beneficiary


# Mechanism pairs that can describe one benefit twice. Declared, because the
# overlaps are specific and knowable -- not a generic warning.
_KNOWN_OVERLAPS: dict[frozenset, str] = {
    frozenset({ValueMechanism.DIAGNOSTIC_ODYSSEY,
               ValueMechanism.INDIVIDUAL_HEALTH}):
        "an avoided hospitalization can appear both as averted disease "
        "burden and as an avoided step in the diagnostic pathway",
    frozenset({ValueMechanism.DIAGNOSTIC_ODYSSEY,
               ValueMechanism.REPLACEMENT_TESTING}):
        "a gene panel that WGS replaces is also a step the diagnostic "
        "odyssey would have included",
    frozenset({ValueMechanism.PHARMACOGENOMIC,
               ValueMechanism.INDIVIDUAL_HEALTH}):
        "an avoided adverse drug event is both a pharmacogenomic result and "
        "an individual-health outcome",
    frozenset({ValueMechanism.FUTURE_OPTION,
               ValueMechanism.REPLACEMENT_TESTING}):
        "avoided future sequencing is both option value and replacement "
        "value",
}


def overlap_reason(a: ValueMechanism, b: ValueMechanism) -> str:
    return _KNOWN_OVERLAPS.get(frozenset({a, b}), "")


# Precedence when two mechanisms claim one benefit. The mechanism with the
# more direct causal chain keeps it; the other is suppressed and stays
# visible. Lower wins.
_PRECEDENCE = {
    ValueMechanism.INDIVIDUAL_HEALTH: 0,
    ValueMechanism.PHARMACOGENOMIC: 1,
    ValueMechanism.DIAGNOSTIC_ODYSSEY: 2,
    ValueMechanism.REPLACEMENT_TESTING: 3,
    ValueMechanism.REPRODUCTIVE: 4,
    ValueMechanism.FAMILY_CASCADE: 5,
    ValueMechanism.FUTURE_OPTION: 6,
}


def resolve_overlaps(claims: list[MechanismClaim]) -> list[MechanismClaim]:
    """Suppress the weaker claim where two mechanisms share one benefit.

    Grouped by `economic_benefit_id` AND beneficiary: two mechanisms paying
    different people are not an overlap, they are two separate benefits, and
    merging them would erase the distinction the arms exist to keep.
    """
    import dataclasses

    groups: dict[tuple[str, str], list[MechanismClaim]] = {}
    for c in claims:
        groups.setdefault((c.economic_benefit_id, c.beneficiary), []).append(c)

    out: list[MechanismClaim] = []
    for (_bid, _ben), group in groups.items():
        valued = [c for c in group if c.status.carries_value]
        if len(valued) <= 1:
            out.extend(group)
            continue
        valued.sort(key=lambda c: _PRECEDENCE[c.mechanism])
        keeper = valued[0]
        for c in group:
            if c is keeper or not c.status.carries_value:
                out.append(c)
                continue
            reason = overlap_reason(keeper.mechanism, c.mechanism)
            out.append(dataclasses.replace(
                c, status=MechanismStatus.SUPPRESSED_AS_OVERLAP,
                amount=None, qalys=None,
                exclusion_reason=(
                    f"the same benefit is already counted under "
                    f"{keeper.mechanism.value}"
                    + (f": {reason}" if reason else ""))))
    return out


def total_by_mechanism(claims: list[MechanismClaim]) -> dict:
    """Per-mechanism totals plus an individual-health roll-up.

    There is deliberately NO grand total across mechanisms. Reproductive,
    family-cascade and replacement-testing value have different beneficiaries
    and different units; a single headline number would imply they are
    commensurable.
    """
    resolved = resolve_overlaps(claims)
    per: dict[str, dict] = {}
    for c in resolved:
        e = per.setdefault(c.mechanism.value, {
            "mechanism": c.mechanism.value, "beneficiary": c.beneficiary,
            "amount": 0.0, "qalys": 0.0, "n_modeled": 0, "n_unmodeled": 0,
            "aggregates_into_individual_health":
                c.mechanism.aggregates_into_individual_health,
            "statuses": {}})
        e["statuses"][c.status.value] = e["statuses"].get(c.status.value, 0) + 1
        if c.status.carries_value:
            e["amount"] += float(c.amount or 0.0)
            e["qalys"] += float(c.qalys or 0.0)
            e["n_modeled"] += 1
        else:
            e["n_unmodeled"] += 1

    ih = sum(v["amount"] for v in per.values()
             if v["aggregates_into_individual_health"])
    ih_q = sum(v["qalys"] for v in per.values()
               if v["aggregates_into_individual_health"])
    return {"by_mechanism": per,
            "individual_health_amount": ih,
            "individual_health_qalys": ih_q,
            "n_suppressed_as_overlap": sum(
                1 for c in resolved
                if c.status is MechanismStatus.SUPPRESSED_AS_OVERLAP),
            "separate_arms": {
                m.value: per.get(m.value, {}).get("amount", 0.0)
                for m in ValueMechanism
                if not m.aggregates_into_individual_health},
            "grand_total": None,
            "grand_total_note": (
                "deliberately absent: these mechanisms have different "
                "beneficiaries and different units, so a single figure would "
                "imply they are commensurable")}


# ══════════════════════════════════════════════════════════════════════════
# REALIZATION — orthogonal to mechanism
# ══════════════════════════════════════════════════════════════════════════
#
# `ValueMechanism` says HOW value arises. This says WHEN. They are genuinely
# independent, and collapsing them forces a choice between two errors:
#
#   * treat all pharmacogenomic value as realized today, which books a
#     clopidogrel benefit for someone who has never been prescribed it;
#   * treat it as worthless because no medication is recorded, which throws
#     away the reason pre-emptive PGx panels exist at all.
#
# So a finding can be PHARMACOGENOMIC x CONDITIONAL_ON_MEDICATION, or
# INDIVIDUAL_HEALTH x CURRENTLY_ACTIONABLE, and those are different sentences
# that both need saying.

class ValueRealizationState(Enum):
    """When this value is available, if ever."""

    REALIZED = "realized"
    """The management change has already happened."""

    CURRENTLY_ACTIONABLE = "currently_actionable"
    """The trigger holds now: the drug is in play, the person is screening-
    eligible, the surgery is booked. Bookable as present value."""

    CONDITIONAL_ON_MEDICATION = "conditional_on_medication"
    CONDITIONAL_ON_PHENOTYPE = "conditional_on_phenotype"
    """The genotype is established; whether the pathway is EXPRESSING is not.

    Distinct from the other conditional states because the missing fact is a
    measurement rather than a circumstance, and because it resolves in both
    directions: a confirmatory result can make the pathway currently
    actionable, and a normal result routes it to surveillance without
    negating the genotype."""

    CONDITIONAL_ON_DIAGNOSIS = "conditional_on_diagnosis"
    CONDITIONAL_ON_FAMILY_PLANNING = "conditional_on_family_planning"
    CONDITIONAL_ON_FUTURE_EVENT = "conditional_on_future_event"
    SCENARIO_ONLY = "scenario_only"
    """Illustrative. Reportable as a what-if and never summed into a total."""

    UNMODELED = "unmodeled"

    @property
    def is_conditional(self) -> bool:
        return self in (ValueRealizationState.CONDITIONAL_ON_MEDICATION,
                        ValueRealizationState.CONDITIONAL_ON_PHENOTYPE,
                        ValueRealizationState.CONDITIONAL_ON_DIAGNOSIS,
                        ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING,
                        ValueRealizationState.CONDITIONAL_ON_FUTURE_EVENT)

    @property
    def bookable_as_present_value(self) -> bool:
        """Only a realized or currently-live trigger. A conditional value is
        reported with its trigger, not added to a present-value total."""
        return self in (ValueRealizationState.REALIZED,
                        ValueRealizationState.CURRENTLY_ACTIONABLE)


@dataclass(frozen=True)
class ConditionalValue:
    """A payoff and, separately, whether its trigger probability is known.

    THE RULE THIS TYPE ENFORCES. Expected value requires
    `P(trigger) x value_if_triggered`. Where `P(trigger)` is not supported by
    evidence, the honest output is `value_if_triggered` reported ALONE -- not
    the payoff multiplied by a number someone made up, and not zero.

    The analogy is an option payoff without an exercise probability: the
    payoff is real and knowable, the expected value is not, and printing the
    payoff as though it were the expected value is the error.

    `trigger_probability` therefore defaults to None and is never defaulted to
    1.0 anywhere. A missing probability makes `expected_value` None.
    """

    trigger: str
    value_if_triggered: float | None = None
    qalys_if_triggered: float | None = None
    trigger_probability: float | None = None
    trigger_probability_source: str = ""
    horizon_years: int | None = None
    note: str = ""

    @property
    def probability_supported(self) -> bool:
        return (self.trigger_probability is not None
                and bool(self.trigger_probability_source))

    @property
    def expected_value(self) -> float | None:
        """None unless the probability is BOTH present and sourced.

        Requiring the source is deliberate. A bare number in a field is
        indistinguishable from a guess, and this is precisely the field a
        guess would be written into.
        """
        if not self.probability_supported or self.value_if_triggered is None:
            return None
        return self.trigger_probability * self.value_if_triggered

    @property
    def expected_qalys(self) -> float | None:
        if not self.probability_supported or self.qalys_if_triggered is None:
            return None
        return self.trigger_probability * self.qalys_if_triggered

    def as_dict(self) -> dict:
        return {"trigger": self.trigger,
                "value_if_triggered": self.value_if_triggered,
                "qalys_if_triggered": self.qalys_if_triggered,
                "trigger_probability": self.trigger_probability,
                "trigger_probability_source":
                    self.trigger_probability_source,
                "probability_supported": self.probability_supported,
                "expected_value": self.expected_value,
                "expected_qalys": self.expected_qalys,
                "horizon_years": self.horizon_years,
                "note": (self.note or
                         ("value_if_triggered is reported without an expected "
                          "value because no sourced trigger probability is "
                          "available; multiplying by an assumed probability "
                          "would manufacture precision"
                          if not self.probability_supported else ""))}
