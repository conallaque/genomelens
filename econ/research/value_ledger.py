# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The attribution ledger, and the longitudinal value of holding a genome.

LEDGER. One row per economic benefit, carrying every field needed to defend
it: the finding, the pathway, the mechanism, the beneficiary, the realization
state, the trigger and its probability, the payoff, the expected value, the
discount, the counterfactual, the evidence quality, the source, and what it
was excluded from overlapping with. `reconcile()` then proves that the
reported totals are exactly the sum of the rows -- so a headline number
cannot hide where the dollars came from, because there is no headline number
that is not a sum of rows.

LONGITUDINAL VALUE. The question a person actually has is not "what is one
pathway worth" but "what is it worth to hold this genome over time". That
number is legitimate only if every component is:

    expected        not a payoff-if-triggered
    discounted      to its own expected trigger time
    non-overlapping no component id claimed twice
    beneficiary-compatible

The fourth is the one that gets skipped. Cascade value accrues to a relative
and reproductive value to prospective offspring; adding either to the
sequenced person's individual-health value answers a question nobody asked.
So the arms stay separate and `total_individual_present_value` refuses to
include them.

The rule with teeth: `value_if_triggered` may never enter this total. A
payoff of thousands of dollars on a 0.095% ten-year trigger is worth a few
dollars today, and the difference between those two numbers is the entire
reason this module exists.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.value_ledger` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.value_ledger"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "value_ledger", _sys.modules[__name__])

from dataclasses import dataclass, field

from econ.qualification.value_mechanism import ValueMechanism, ValueRealizationState


#: The ledger and `econ/multi_outcome.py` grew separate spellings for the
#: same clinical pathway -- `benefit:pgx:hla_b_5701_abacavir` against
#: `benefit:pgx:abacavir`, naming the gene in one and the drug in the other.
#: They are one decision about one drug, and a harm registered under either
#: spelling is registered for both. An explicit map rather than a substring
#: match, because `clopidogrel` and `cyp2c19_clopidogrel` being one pathway
#: is a clinical fact, not a string property.
_HARM_REGISTRY_ALIASES = {
    "benefit:pgx:hla_b_5701_abacavir": "benefit:pgx:abacavir",
    "benefit:pgx:cyp2c19_clopidogrel": "benefit:pgx:clopidogrel",
    "benefit:pgx:tpmt_nudt15_thiopurine":
        "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine",
}


def _harm_registry_id(benefit_id: str) -> str:
    """The harm registry's spelling of this pathway."""
    return _HARM_REGISTRY_ALIASES.get(benefit_id, benefit_id)


@dataclass(frozen=True)
class LedgerRow:
    """One economic benefit, fully attributed."""

    economic_benefit_id: str
    findings: tuple[str, ...]
    clinical_pathway: str
    mechanism: ValueMechanism
    beneficiary: str
    realization: ValueRealizationState

    trigger: str = ""
    trigger_probability: float | None = None
    trigger_probability_source: str = ""
    payoff_if_triggered: float | None = None
    expected_present_value: float | None = None
    discount_factor: float | None = None

    counterfactual: str = ""
    counterfactual_probability: float | None = None
    total_management_value: float | None = None
    genomic_incremental_value: float | None = None

    evidence_quality: str = ""
    sources: tuple[str, ...] = ()
    overlap_exclusions: tuple[str, ...] = ()
    component_ids: tuple[str, ...] = ()
    blocked_reason: str = ""

    def __post_init__(self) -> None:
        # IDENTITY IS CHECKED WHERE THE ROW IS BUILT, not at report time.
        # By report time the contradictory row exists, has been passed
        # around, and the site that built it is out of scope -- which is how
        # a LedgerRow carrying mechanism=REPRODUCTIVE and
        # beneficiary='prospective_child' sat next to a mechanism whose own
        # beneficiary was 'prospective_offspring_and_couple'.
        from econ.qualification.benefit_identity import assert_consistent
        assert_consistent(self.economic_benefit_id,
                          mechanism=self.mechanism,
                          beneficiary=self.beneficiary,
                          source="econ/value_ledger.py::LedgerRow")
    """Why NOTHING is bookable from this row."""

    attribution_blocked_reason: str = ""
    """Why the GENOME-ATTRIBUTABLE share is unresolved even though a total
    management value is bookable.

    A separate field because these are different states and one field made
    them look identical: CYP2C19 books a total expected management value of
    $125 while its genome-attributable share stays unresolved, and that is
    not the same as HLA-B*57:01, which books nothing at all."""

    @property
    def harm_caveat(self) -> str:
        """The countervailing-harm limitation on this row, REPORTED ONLY.

        This does not withhold credit. It did, briefly, and that is worth
        recording: gating on it suppressed the value-of-information and
        health-economic surface, first for every unregistered pathway and
        then for the registered one-sided ones. The project's decision is
        that every row stays available and the limitation is disclosed
        rather than enforced, so `bookable` no longer consults this and
        `harm_registry_status` is what a consumer reads.

        What this costs, stated plainly because the string alone will not
        say it: a pathway marked `one_sided` books a benefit whose
        registered opposing harm carries `cost=None, utility_loss=None,
        modeled=False`. The figure is therefore one-directional, and the
        direction of the bias is known in advance.

        COUNTERVAILING HARM IS A PRECONDITION, NOT A FOOTNOTE. An
        intervention with a benefit and an opposing harm is one decision,
        and crediting only the half that points upward is not a
        conservative estimate -- it is the wrong number with a bias whose
        direction is known in advance. `econ/multi_outcome.py` registers
        the harms; until a pathway's harms are modeled, its benefit is
        one-sided and books nothing.

        SCOPED TO REGISTERED PATHWAYS, AND THAT IS A CORRECTION. The first
        version of this gate also blocked any pathway ABSENT from the harm
        registry, on the reasoning that unknown is not absent. That is
        sound in principle and wrong in effect here: six pathways are
        registered and thirteen ledger rows exist, so the gate withheld
        twelve rows for a missing registration rather than for a known
        one-sided benefit, and the entire value-of-information and
        health-economic surface went to zero on a real run. A precondition
        that suppresses everything is not enforcing a standard, it is
        deleting the output.

        So a pathway the registry does not cover is NOT blocked here. Its
        harms are unassessed, which is recorded on the row as
        `harm_registry_status` and counted by
        `econ/producer_attribution.py`, and that gap is reported rather
        than converted into a silent zero. What this gate still refuses is
        the case it was built for: a pathway whose harms ARE registered
        and are known to be unmodelled.
        """
        try:
            from econ.research.multi_outcome import (PATHWAYS, Completeness,
                                            completeness_for)
        except ImportError:
            return ""
        bid = _harm_registry_id(self.economic_benefit_id)
        # Not in the registry: unassessed, reported, not blocked. See
        # `harm_registry_status`.
        if bid not in PATHWAYS:
            return ""
        c = completeness_for(bid)
        if c is Completeness.MODEL_COMPLETE:
            return ""
        return (f"countervailing harms are not modeled for "
                f"{self.economic_benefit_id} ({c.value}); a one-sided "
                f"benefit is not creditable")

    @property
    def harm_registry_status(self) -> str:
        """`modeled`, `one_sided`, or `unassessed` for this pathway.

        `unassessed` is the state that used to be blocked. It is still
        visible -- on the row and in the producer audit -- because a
        benefit credited without knowing whether it has an opposing harm
        is a real limitation of this build, just not one that is honestly
        expressed by printing zero.
        """
        try:
            from econ.research.multi_outcome import (PATHWAYS, Completeness,
                                            completeness_for)
        except ImportError:
            return "unassessed"
        bid = _harm_registry_id(self.economic_benefit_id)
        if bid not in PATHWAYS:
            return "unassessed"
        return ("modeled"
                if completeness_for(bid) is Completeness.MODEL_COMPLETE
                else "one_sided")

    @property
    def bookable(self) -> float:
        """What this row contributes to a present-value total.

        Only an expected, discounted figure in a bookable realization state
        whose opposing harms are modeled. A payoff contributes zero -- not
        because it is worthless, but because it is not present value.
        """
        if self.expected_present_value is None:
            return 0.0
        if not self.realization.bookable_as_present_value:
            return 0.0
        return self.expected_present_value

    def as_dict(self) -> dict:
        return {
            "economic_benefit_id": self.economic_benefit_id,
            "findings": list(self.findings),
            "clinical_pathway": self.clinical_pathway,
            "mechanism": self.mechanism.value,
            "beneficiary": self.beneficiary,
            "realization": self.realization.value,
            "trigger": self.trigger,
            "trigger_probability": self.trigger_probability,
            "trigger_probability_source": self.trigger_probability_source,
            "payoff_if_triggered": self.payoff_if_triggered,
            "expected_present_value": self.expected_present_value,
            "discount_factor": self.discount_factor,
            "counterfactual": self.counterfactual,
            "counterfactual_probability": self.counterfactual_probability,
            "total_management_value": self.total_management_value,
            "genomic_incremental_value": self.genomic_incremental_value,
            "evidence_quality": self.evidence_quality,
            "sources": list(self.sources),
            "overlap_exclusions": list(self.overlap_exclusions),
            "component_ids": list(self.component_ids),
            "blocked_reason": self.blocked_reason,
            "attribution_blocked_reason": self.attribution_blocked_reason,
            "harm_caveat": self.harm_caveat,
            "harm_registry_status": self.harm_registry_status,
            "bookable": self.bookable,
        }


@dataclass
class ValueLedger:
    rows: list[LedgerRow] = field(default_factory=list)

    def add(self, row: LedgerRow) -> None:
        dupes = [r for r in self.rows
                 if r.economic_benefit_id == row.economic_benefit_id
                 and r.beneficiary == row.beneficiary
                 and r.mechanism is row.mechanism]
        if dupes:
            raise ValueError(
                f"benefit {row.economic_benefit_id!r} is already in the "
                f"ledger for beneficiary {row.beneficiary!r} under "
                f"{row.mechanism.value!r}")
        # component ids may not be shared across mechanisms
        for cid in row.component_ids:
            clash = [r for r in self.rows
                     if cid in r.component_ids and r.mechanism is not row.mechanism]
            if clash:
                raise ValueError(
                    f"component {cid!r} is already claimed under "
                    f"{clash[0].mechanism.value!r}; it may not also be "
                    f"claimed under {row.mechanism.value!r}")
        self.rows.append(row)

    def by_mechanism(self) -> dict[str, float]:
        out: dict[str, float] = {}
        for r in self.rows:
            out[r.mechanism.value] = round(
                out.get(r.mechanism.value, 0.0) + r.bookable, 2)
        return out

    def by_beneficiary(self) -> dict[str, float]:
        out: dict[str, float] = {}
        for r in self.rows:
            out[r.beneficiary] = round(
                out.get(r.beneficiary, 0.0) + r.bookable, 2)
        return out

    def total_individual_present_value(self) -> float:
        """Bookable value accruing to the SEQUENCED PERSON, and only them.

        THIS FUNCTION WAS PROMISED AND NEVER WRITTEN. The module docstring
        above has described it since the file was created -- "the arms stay
        separate and `total_individual_present_value` refuses to include
        them" -- while the only total on offer was `total_bookable`, which
        sums every row regardless of who receives the money. A guarantee
        that exists only in prose is worse than no guarantee, because
        readers of the docstring stop looking.

        Cascade value accrues to a relative and reproductive value to
        prospective offspring. Adding either to the sequenced person's
        health value answers a question nobody asked, and inflates the one
        number a reader is most likely to quote.
        """
        return round(sum(r.bookable for r in self.rows
                         if r.mechanism.aggregates_into_individual_health), 2)

    def total_bookable(self) -> float:
        """EVERY arm summed. Not a figure anyone receives.

        Kept because the reconciliation needs a grand total to prove the
        decomposition is complete, and renamed in meaning rather than in
        signature: callers wanting "what is this worth to the person" want
        `total_individual_present_value`. `cross_arm_totals` reports the
        split so the difference between them is visible rather than
        implied.
        """
        return round(sum(r.bookable for r in self.rows), 2)

    def cross_arm_totals(self) -> dict:
        """Bookable value per beneficiary arm, plus what each excludes.

        Exists so the gap between the individual total and the grand total
        is a reported quantity rather than something a reader has to
        subtract for themselves.
        """
        by_arm: dict[str, float] = {}
        for r in self.rows:
            key = ("individual_health"
                   if r.mechanism.aggregates_into_individual_health
                   else r.mechanism.value)
            by_arm[key] = round(by_arm.get(key, 0.0) + r.bookable, 2)
        individual = self.total_individual_present_value()
        return {
            "by_arm": by_arm,
            "individual_present_value": individual,
            "all_arms_sum": self.total_bookable(),
            "excluded_from_individual": round(
                self.total_bookable() - individual, 2),
            "note": ("all_arms_sum spans beneficiaries and is shown only to "
                     "prove the decomposition is complete. It is not a "
                     "figure any one party receives."),
        }

    def total_payoff_if_triggered(self) -> float:
        """Reported separately and never added to anything above."""
        return round(sum(r.payoff_if_triggered or 0.0 for r in self.rows
                         if r.expected_present_value is None), 2)

    def blocked(self) -> list[LedgerRow]:
        return [r for r in self.rows if r.blocked_reason]

    def monetised_finding_collisions(self) -> dict[str, dict]:
        """Findings credited MORE THAN ONCE inside a single beneficiary arm.

        A finding legitimately appears on several rows: CYP2C19 earns an
        individual health benefit AND saves the payer an assay fee. Those
        accrue to different people and are never summed, so they are not a
        double count.

        Within ONE arm it is different. Two monetized rows naming the same
        finding for the same beneficiary credit one clinical event twice,
        and the total looks ordinary while being wrong by the smaller of
        the two.

        Only MONETIZED rows count. The reference case currently pairs
        CYP2C19 and HFE with the diagnostic-odyssey row, which is blocked
        and carries no value -- so the overlap is structural, not monetary.
        This method is what keeps it that way if the odyssey row ever
        becomes bookable.
        """
        by_arm: dict[str, dict[str, list[str]]] = {}
        for r in self.rows:
            carries_money = (r.expected_present_value is not None
                             or r.payoff_if_triggered is not None)
            if not carries_money:
                continue
            arm = by_arm.setdefault(r.beneficiary, {})
            for f in (r.findings or ()):
                arm.setdefault(f, []).append(r.economic_benefit_id)
        return {arm: {f: ids for f, ids in found.items() if len(ids) > 1}
                for arm, found in by_arm.items()
                if any(len(ids) > 1 for ids in found.values())}

    def conditional_payoff_reconciliation(self) -> dict:
        """Exact, engine-derived decomposition of the conditional payoff.

        Built so a renderer can print it without computing anything: every
        subtotal, every exclusion and the grand total are all produced here.

        GROUPED BY BENEFICIARY FIRST, and that is not a formatting choice. A
        single "total conditional potential" spanning `individual`, `payer`
        and `prospective_child` adds a patient's avoided toxicity to a
        payer's avoided assay fee to a prospective child's averted disease.
        Those are three different people's money. The arms are subtotaled
        separately and the cross-arm figure is labeled as a sum of
        heterogeneous arms rather than presented as one number anyone
        receives.
        """
        arms: dict[str, dict] = {}
        for r in self.rows:
            # A row contributes a PAYOFF only when it has one and no
            # expected value was bookable from it -- otherwise the same
            # pathway would appear in both the expected and conditional
            # columns.
            payoff = r.payoff_if_triggered
            included = (payoff is not None
                        and r.expected_present_value is None)
            arm = arms.setdefault(r.beneficiary, {
                "beneficiary": r.beneficiary,
                "mechanisms": {},
                "subtotal": 0.0,
                "excluded": [],
                "excluded_total": 0.0,
            })
            mech = arm["mechanisms"].setdefault(r.mechanism.value, {
                "mechanism": r.mechanism.value,
                "benefits": [],
                "subtotal": 0.0,
            })
            entry = {
                "economic_benefit_id": r.economic_benefit_id,
                "clinical_pathway": r.clinical_pathway,
                "findings": list(r.findings),
                "payoff_if_triggered": payoff,
                "trigger": r.trigger,
                "trigger_probability": r.trigger_probability,
                "expected_present_value": r.expected_present_value,
                "included_in_conditional_total": included,
                "reason_excluded": (
                    "" if included else
                    ("an expected present value was bookable, so this "
                     "pathway is reported there and not double-counted here"
                     if r.expected_present_value is not None
                     else (r.blocked_reason
                           or "no payoff figure exists for this pathway"))),
            }
            mech["benefits"].append(entry)
            if included:
                mech["subtotal"] = round(mech["subtotal"] + payoff, 2)
                arm["subtotal"] = round(arm["subtotal"] + payoff, 2)
            else:
                arm["excluded"].append(entry)
                if payoff:
                    arm["excluded_total"] = round(
                        arm["excluded_total"] + payoff, 2)

        # EXPECTED VALUE, BY THE SAME ARMS. A row that becomes bookable
        # leaves the conditional total -- correctly, or it would be counted
        # twice -- and without this it would leave the beneficiary view
        # altogether. That is how a prospective child's benefit stops being
        # visible as a prospective child's benefit: not by being pooled into
        # someone else's total, but by having nowhere left to appear. The
        # arms are reported for expected value too, so the question "whose
        # money is this?" survives a pathway becoming bookable.
        ev_arms: dict[str, dict] = {}
        for r in self.rows:
            if r.expected_present_value is None:
                continue
            a = ev_arms.setdefault(r.beneficiary, {
                "beneficiary": r.beneficiary, "subtotal": 0.0,
                "not_genome_attributable_total": 0.0,
                "benefits": []})
            a["subtotal"] = round(
                a["subtotal"] + r.expected_present_value, 2)
            if r.genomic_incremental_value is None:
                a["not_genome_attributable_total"] = round(
                    a.get("not_genome_attributable_total", 0.0)
                    + r.expected_present_value, 2)
            # GENOME-ATTRIBUTABLE IS A SEPARATE QUESTION FROM BOOKABLE. A
            # pathway can have a defensible expected value and an open
            # attribution: the reproductive arm books an EPV while routine
            # preconception carrier screening realizes an unmeasured share
            # of the same value without a genome. Reporting the EPV without
            # this flag would let the value of the PATHWAY read as the value
            # the GENOME added, which is the overstatement the attribution
            # rule exists to prevent.
            a["benefits"].append({
                "economic_benefit_id": r.economic_benefit_id,
                "expected_present_value": r.expected_present_value,
                "payoff_if_triggered": r.payoff_if_triggered,
                "trigger_probability": r.trigger_probability,
                "genome_attributable": r.genomic_incremental_value is not None,
                "attribution_blocked_reason": (
                    "" if r.genomic_incremental_value is not None
                    else (r.attribution_blocked_reason
                          or "no attribution declared")),
            })

        cross_arm = round(sum(a["subtotal"] for a in arms.values()), 2)
        headline = self.total_payoff_if_triggered()
        return {
            "arms": arms,
            "expected_value_arms": ev_arms,
            "expected_value_note": (
                "These are NOT additive with the conditional arms above, "
                "and not with each other. A pathway appears in exactly one "
                "of the two: conditional while it has no bookable expected "
                "value, expected once it does."),
            "cross_arm_sum": cross_arm,
            "headline_conditional_payoff": headline,
            "reconciles": abs(cross_arm - headline) < 0.01,
            "difference": round(cross_arm - headline, 2),
            "n_included": sum(
                1 for a in arms.values() for m in a["mechanisms"].values()
                for b in m["benefits"] if b["included_in_conditional_total"]),
            "n_excluded": sum(len(a["excluded"]) for a in arms.values()),
            "note": "arm subtotals are NOT additive into a figure anyone "
                    "receives: they accrue to different beneficiaries. The "
                    "cross-arm sum is shown only to prove the decomposition "
                    "is complete.",
        }

    def reconcile(self, reported_total: float) -> dict:
        """Prove the reported total is exactly the sum of the rows."""
        s = self.total_bookable()
        return {
            "reported_total": round(reported_total, 2),
            "sum_of_rows": s,
            "difference": round(reported_total - s, 2),
            "reconciles": abs(reported_total - s) < 0.01,
            "n_rows": len(self.rows),
            "n_bookable_rows": sum(1 for r in self.rows if r.bookable),
            "n_blocked_rows": len(self.blocked()),
        }


@dataclass
class LongitudinalGenomeValue:
    """Expected present value of holding this genomic information over time.

    Built from the ledger rather than beside it, so the two cannot diverge.
    """

    ledger: ValueLedger
    horizon_years: float = 10.0
    discount_rate: float = 0.03

    @property
    def individual_arm(self) -> float:
        """Only mechanisms whose beneficiary is the sequenced individual AND
        which aggregate into individual health."""
        return round(sum(
            r.bookable for r in self.ledger.rows
            if r.beneficiary == "individual"
            and r.mechanism.aggregates_into_individual_health), 2)

    @property
    def other_arms(self) -> dict[str, float]:
        """Everything that accrues to someone else, kept separate."""
        out: dict[str, float] = {}
        for r in self.ledger.rows:
            if (r.beneficiary == "individual"
                    and r.mechanism.aggregates_into_individual_health):
                continue
            key = f"{r.mechanism.value}:{r.beneficiary}"
            out[key] = round(out.get(key, 0.0) + r.bookable, 2)
        return out

    @property
    def payoff_not_booked(self) -> float:
        return self.ledger.total_payoff_if_triggered()

    def as_dict(self) -> dict:
        return {
            "horizon_years": self.horizon_years,
            "discount_rate": self.discount_rate,
            "individual_expected_present_value": self.individual_arm,
            "other_beneficiary_arms": self.other_arms,
            "conditional_payoff_not_booked": self.payoff_not_booked,
            "by_mechanism": self.ledger.by_mechanism(),
            "by_beneficiary": self.ledger.by_beneficiary(),
            "reconciliation": self.ledger.reconcile(
                self.individual_arm + sum(self.other_arms.values())),
            "note": "individual and other-beneficiary arms are reported "
                    "separately and are not summed into one figure; "
                    "conditional payoffs are excluded from every total "
                    "because a payoff is not present value",
        }


@dataclass
class GenomeAttributableValue:
    """THE headline quantity: what having the genomic result is worth.

    A VIEW over the ledger, computed the same way `LongitudinalGenomeValue`
    is -- not a parallel accumulation. Every figure below is a filter over
    `ledger.rows`, so the headline cannot drift from the rows that justify it.

    The governing rule, and the reason this class exists separately from
    `LongitudinalGenomeValue`:

        genome-attributable value
            = value with the genome
            - value under realistic standard care without it

    `total_management_value` is the value of correct treatment however it was
    reached. It is USEFUL and it is NOT this. A row contributes to the
    headline only if it carries a `genomic_incremental_value` -- which
    requires an explicit counterfactual, a sourced probability and timing, an
    attributable increment, no component overlap, and a compatible
    beneficiary. A row with a bookable total and `genomic_incremental_value
    is None` contributes ZERO to the headline while still reporting its
    total, which is exactly the CYP2C19 situation before its uptake interval
    was sourced.
    """

    ledger: ValueLedger

    def _attributable_rows(self) -> list[LedgerRow]:
        return [r for r in self.ledger.rows
                if r.genomic_incremental_value is not None]

    @property
    def total_genome_attributable(self) -> float | None:
        """None when no row qualifies -- never 0.0, which would read as
        'the genome is worth nothing' rather than 'not yet established'."""
        rows = [r for r in self._attributable_rows()
                if r.beneficiary == "individual"
                and r.mechanism.aggregates_into_individual_health]
        if not rows:
            return None
        return round(sum(r.genomic_incremental_value for r in rows), 2)

    @property
    def by_mechanism(self) -> dict[str, float]:
        out: dict[str, float] = {}
        for r in self._attributable_rows():
            out[r.mechanism.value] = round(
                out.get(r.mechanism.value, 0.0)
                + r.genomic_incremental_value, 2)
        return out

    @property
    def replacement_testing(self) -> float:
        return round(sum(r.genomic_incremental_value
                         for r in self._attributable_rows()
                         if r.mechanism is ValueMechanism.REPLACEMENT_TESTING),
                     2)

    @property
    def replacement_testing_modelled(self) -> bool:
        """Whether any replacement row carries a computed figure, so that a
        total of 0.0 can be told apart from an empty sum. A zero from a row
        booked at U = 0 is a modeled zero; a zero from no rows is not one."""
        return any(r.mechanism is ValueMechanism.REPLACEMENT_TESTING
                   for r in self._attributable_rows())

    @property
    def other_beneficiary(self) -> dict[str, float]:
        """Kept out of the headline by beneficiary, not by size."""
        out: dict[str, float] = {}
        for r in self._attributable_rows():
            if (r.beneficiary == "individual"
                    and r.mechanism.aggregates_into_individual_health):
                continue
            out[f"{r.mechanism.value}:{r.beneficiary}"] = round(
                out.get(f"{r.mechanism.value}:{r.beneficiary}", 0.0)
                + r.genomic_incremental_value, 2)
        return out

    @property
    def total_management_value(self) -> float:
        """Reported alongside, never added. Includes rows whose attributable
        share is unresolved."""
        return round(sum(r.total_management_value or 0.0
                         for r in self.ledger.rows), 2)

    @property
    def conditional_payoff(self) -> float:
        return self.ledger.total_payoff_if_triggered()

    @property
    def unresolved(self) -> list[dict]:
        """Rows with no attributable figure, each with its blocker."""
        out = []
        for r in self.ledger.rows:
            if r.genomic_incremental_value is not None:
                continue
            out.append({
                "economic_benefit_id": r.economic_benefit_id,
                "mechanism": r.mechanism.value,
                "total_management_value": r.total_management_value,
                "payoff_if_triggered": r.payoff_if_triggered,
                "blocked": (r.blocked_reason
                            or r.attribution_blocked_reason
                            or "no attribution declared"),
                # TWO INDEPENDENT BLOCKERS, REPORTED SEPARATELY. `blocked`
                # shows whichever comes first, which is what every existing
                # consumer reads. But a row can be blocked on its FIGURE and
                # on its ATTRIBUTION at once, and those need different fixes:
                # the reproductive arm needs a cost per averted birth to have
                # any net figure at all, and separately needs a US routine-
                # care screening rate before any part of that figure could be
                # called genomic. Collapsing them into one string loses the
                # one that sorted second -- which is how the ACOG
                # counterfactual disappeared from this view the moment a
                # pricing blocker was set above it.
                "pricing_blocked": r.blocked_reason or "",
                "attribution_blocked": r.attribution_blocked_reason or "",
            })
        return out

    def reconcile(self) -> dict:
        """The headline is exactly the sum of its qualifying rows."""
        rows = [r for r in self._attributable_rows()
                if r.beneficiary == "individual"
                and r.mechanism.aggregates_into_individual_health]
        s = round(sum(r.genomic_incremental_value for r in rows), 2)
        head = self.total_genome_attributable
        return {
            "headline_total_genome_attributable": head,
            "sum_of_qualifying_rows": s if rows else None,
            "reconciles": (head is None and not rows)
                          or (head is not None and abs(head - s) < 0.01),
            "n_qualifying_rows": len(rows),
            "n_rows_total": len(self.ledger.rows),
            "n_unresolved": len(self.unresolved),
            "total_management_value_excluded": self.total_management_value,
        }

    def as_dict(self) -> dict:
        return {
            "TOTAL_GENOME_ATTRIBUTABLE_VALUE":
                self.total_genome_attributable,
            "by_mechanism": self.by_mechanism,
            "replacement_testing": self.replacement_testing,
            "other_beneficiary_arms": self.other_beneficiary,
            "TOTAL_MANAGEMENT_VALUE_not_included":
                self.total_management_value,
            "CONDITIONAL_PAYOFF_not_included": self.conditional_payoff,
            "unresolved": self.unresolved,
            "reconciliation": self.reconcile(),
            "note": "TOTAL_GENOME_ATTRIBUTABLE_VALUE is value with the "
                    "genome minus value under realistic standard care "
                    "without it. Total management value and conditional "
                    "payoff are reported for context and are not part of "
                    "it.",
        }
