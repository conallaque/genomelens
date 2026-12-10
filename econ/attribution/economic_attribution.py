# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What an economic number must carry before anyone may read it.

THE RULE, STATED ONCE:

    No economic number may be rendered, aggregated, or credited unless
    it has a typed EconomicConstruct carrying identity, perspective,
    valuation status, COI/provenance, applicable population/stratum,
    uncertainty specification, and aggregation compatibility.

WHY SEVEN AXES AND NOT ONE. Each corresponds to a defect found in this
engine, in production code, with a line number. They are not a
checklist assembled from methodology textbooks; they are the seven
ways a number here has actually gone wrong.

  identity      `EconomicIdentity` already exists and is already
                enforced -- but it is reachable through exactly one
                production doorway (`econ/qualified_surface.py:218` and
                `:272`). EVPI, EVPPI, budget impact, distributional
                CEA, the dual perspective, real options and employer
                value all emit bare dicts that never acquire a
                construct, so `additive_with` cannot refuse a quantity
                it never sees.

  perspective   `EconomicIdentity` has no perspective field, and four
                incompatible Perspective enums exist elsewhere
                (`shared_cost_registry.py:79`, `lifetime/outputs.py:70`,
                `lifetime/brca1/decision_problem.py:65`, and a bare
                `str` on `Money` at `pathway.py:373`). Meanwhile
                `engine.py:1085` computes the societal figure as
                `healthcare_cost_averted + societal_extra` -- the
                societal number CONTAINS the healthcare number. Nested,
                not disjoint, and indistinguishable to `cluster_key`.

  valuation     A refusal and a valuation must not look alike. The
                engine has `NoValueReason` and `EconStatus`, and the
                PRS path emits records carrying none of them, so the
                registry loop falls through to substring matching and
                anchors a refused pathway to a cost-of-illness figure.

  provenance    `MonetaryKind` (`cost_utility_registry.py:47-57`)
                distinguishes submitted charge from allowed amount from
                program payment -- "these differ by about 12x" -- and
                the headline sums a societal threshold, a health-system
                offset and a self-pay retail price while declaring a
                healthcare-sector reference case.

  population    A figure whose SOURCE stratified may not be charged to
                everyone. `HLA_ECONOMICS` prices HLA-B*58:01 at a flat
                $45,000 for every genome, while the US analysis reports
                an ICER that is cost-effective in two ancestry groups
                and not in the other two. The engine already refuses
                exactly this for polygenic risk
                (`value_of_information.py:912-919`: "applies a finding
                to whoever owns the genome with no stratum gate, so the
                figure would be charged to everyone") and does it
                anyway here.

  uncertainty   `GENE_ANCHORS` has no interval field at all, so
                penetrance and RRR -- the two multipliers that dominate
                a carrier's expected value -- never reach the tornado.
                And a missing interval must be DECLARED missing, not
                silently rendered as a zero-width band: `_risk_adjusted` in
                `econ/voi/value_of_information.py` sets `lo = hi = mean` and `build_voi_html` prints
                `$0 - $0` beside a non-zero mean.

  aggregation   Derived, never stored. A stored compatibility flag is
                one more thing that can disagree with the construct it
                describes.

FAIL CLOSED ON EVERY AXIS. Each axis has an `UNSTATED` member and each
`UNSTATED` refuses. That is deliberate: non-declaration is a wiring
defect, and a wiring defect that renders a number is worse than one
that stops the run, because only the second is visible.

WHY THE REFUSAL DERIVES FROM `BaseException`. Same reason as
`core/artifact_emission.EmissionDenied`: `except Exception` is common
in this pipeline, and a refusal a broad handler can convert into a log
line is not a refusal. A bare `except:` still would, which is why the
absence of bare handlers is asserted separately rather than assumed.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.economic_attribution` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.economic_attribution"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "economic_attribution", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum

from econ.qualification.double_counting import EconomicConstruct, EconomicIdentity


# ── 2. perspective: one canonical enum ───────────────────────────────────
# The enum itself lives in `econ/qualification/perspective.py` since A17 (2026-11-23): `EconomicIdentity` carries a perspective now
# and this module imports that class. It is the same class, re-exported, so `economic_attribution.Perspective` is unchanged.
from econ.qualification.perspective import Perspective


# ── 3. valuation status ──────────────────────────────────────────────────
class ValuationStatus(str, Enum):
    #: A number the engine stands behind.
    VALUED = "VALUED"
    #: Deliberately not valued, with a ground. Carries no number.
    REFUSED = "REFUSED"
    #: A number valid only inside a named scenario, never in a headline.
    CONDITIONAL_ON_SCENARIO = "CONDITIONAL_ON_SCENARIO"
    UNSTATED = "UNSTATED"

    @property
    def may_carry_a_number(self) -> bool:
        return self in (ValuationStatus.VALUED,
                        ValuationStatus.CONDITIONAL_ON_SCENARIO)

    @property
    def may_enter_a_headline(self) -> bool:
        return self is ValuationStatus.VALUED


# ── 4. provenance ────────────────────────────────────────────────────────
class MonetaryKind(str, Enum):
    """What kind of dollar this is.

    Mirrors `econ/cost_utility_registry.py:47-57`, whose own note is
    that a submitted charge and a program payment "differ by about 12x"
    -- $336,427 vs $26,489 on one kidney-transplant admission.
    """

    SUBMITTED_CHARGE = "SUBMITTED_CHARGE"
    ALLOWED_AMOUNT = "ALLOWED_AMOUNT"
    PROGRAM_PAYMENT = "PROGRAM_PAYMENT"
    ESTIMATED_COST = "ESTIMATED_COST"
    #: A retail or promotional price nobody is reimbursed at.
    CONSUMER_LIST_PRICE = "CONSUMER_LIST_PRICE"
    SELF_PAY_CASH_PRICE = "SELF_PAY_CASH_PRICE"
    #: Not a monetary quantity at all (a QALY, a life-year, a count).
    NOT_MONETARY = "NOT_MONETARY"
    UNSTATED = "UNSTATED"

    @property
    def is_declared(self) -> bool:
        return self is not MonetaryKind.UNSTATED


@dataclass(frozen=True)
class ProvenanceRef:
    """Where the figure came from, and in what units of money."""

    monetary_kind: MonetaryKind
    citation: str = ""
    #: PMID / DOI / ISBN / URL. An author-year string is an
    #: attribution, not a resolvable identifier, and 44.9% of this
    #: engine's known figures carry only the former.
    resolvable_id: str = ""
    price_year: int | None = None
    tier: str = ""

    def __post_init__(self) -> None:
        if not self.monetary_kind.is_declared:
            raise UnattributedEconomicNumber(
                AttributionGap.PROVENANCE_NOT_DECLARED,
                "a figure must declare what kind of dollar it is; "
                "a submitted charge and a program payment differ by "
                "about 12x and are not interchangeable")
        if (self.monetary_kind is not MonetaryKind.NOT_MONETARY
                and self.price_year is None):
            raise UnattributedEconomicNumber(
                AttributionGap.PRICE_YEAR_NOT_DECLARED,
                f"a monetary figure ({self.monetary_kind.value}) must "
                f"declare its price year; this engine adds 2026 retail "
                f"prices to cost-of-illness anchors dated 2005-2024")

    @property
    def is_mechanically_followable(self) -> bool:
        return bool(self.resolvable_id.strip())


# ── 5. population / stratum ──────────────────────────────────────────────
@dataclass(frozen=True)
class PopulationScope:
    """Who this figure may be charged to.

    The construction rule below is the HLA-B*58:01 defect made
    unrepresentable: a source that reported stratum-specific results
    cannot be applied to an unstratified person.
    """

    #: The stratum this figure describes. "ALL" is permitted only when
    #: the source did not stratify.
    stratum_id: str
    #: Did the SOURCE report stratum-specific results?
    source_stratified: bool
    #: May this figure be charged to a person whose stratum is unknown?
    applies_without_stratum: bool
    note: str = ""

    def __post_init__(self) -> None:
        if not str(self.stratum_id or "").strip():
            raise UnattributedEconomicNumber(
                AttributionGap.POPULATION_NOT_DECLARED,
                "a figure must name the population it describes")
        if self.source_stratified and self.applies_without_stratum:
            raise UnattributedEconomicNumber(
                AttributionGap.STRATUM_GATE_MISSING,
                f"the source for {self.stratum_id!r} reported "
                f"stratum-specific results, so this figure may not be "
                f"charged to a person whose stratum is unknown. The "
                f"engine already refuses exactly this for polygenic "
                f"risk; refusing it here is the same rule, not a new one")


# ── 6. uncertainty ───────────────────────────────────────────────────────
class UncertaintyKind(str, Enum):
    INTERVAL_FROM_SOURCE = "INTERVAL_FROM_SOURCE"
    INTERVAL_FROM_REGISTERED_DISTRIBUTION = (
        "INTERVAL_FROM_REGISTERED_DISTRIBUTION")
    PROBABILISTIC_SAMPLE = "PROBABILISTIC_SAMPLE"
    #: No interval exists, AND the run says so. Distinct from a missing
    #: interval rendered as a zero-width band.
    POINT_WITH_DECLARED_ABSENCE = "POINT_WITH_DECLARED_ABSENCE"
    UNSTATED = "UNSTATED"

    @property
    def carries_an_interval(self) -> bool:
        return self in (UncertaintyKind.INTERVAL_FROM_SOURCE,
                        UncertaintyKind.INTERVAL_FROM_REGISTERED_DISTRIBUTION,
                        UncertaintyKind.PROBABILISTIC_SAMPLE)


@dataclass(frozen=True)
class UncertaintySpec:
    """An interval, or a declared statement that none exists.

    `lo = hi = mean` is neither. It asserts perfect certainty, and this
    engine then divides by the resulting zero width to publish a
    reward-to-variability ratio on a fabricated standard deviation of
    1e-9.
    """

    kind: UncertaintyKind
    low: float | None = None
    high: float | None = None
    absence_reason: str = ""

    def __post_init__(self) -> None:
        if self.kind is UncertaintyKind.UNSTATED:
            raise UnattributedEconomicNumber(
                AttributionGap.UNCERTAINTY_NOT_DECLARED,
                "a figure must either carry an interval or state that "
                "none exists; silence renders as a zero-width band")
        if self.kind.carries_an_interval:
            if self.low is None or self.high is None:
                raise UnattributedEconomicNumber(
                    AttributionGap.UNCERTAINTY_NOT_DECLARED,
                    f"{self.kind.value} declares an interval and "
                    f"supplied low={self.low!r} high={self.high!r}")
            if self.low > self.high:
                raise UnattributedEconomicNumber(
                    AttributionGap.UNCERTAINTY_NOT_DECLARED,
                    f"interval is inverted: [{self.low}, {self.high}]")
        elif not str(self.absence_reason or "").strip():
            raise UnattributedEconomicNumber(
                AttributionGap.UNCERTAINTY_NOT_DECLARED,
                "declaring that no interval exists requires saying why; "
                "otherwise an omission is indistinguishable from a "
                "considered refusal")

    @property
    def is_degenerate(self) -> bool:
        """A zero-width interval, which asserts certainty."""
        return (self.kind.carries_an_interval
                and self.low is not None and self.low == self.high)


# ── the refusal ──────────────────────────────────────────────────────────
class AttributionGap(str, Enum):
    IDENTITY_NOT_DECLARED = "IDENTITY_NOT_DECLARED"
    PERSPECTIVE_NOT_DECLARED = "PERSPECTIVE_NOT_DECLARED"
    VALUATION_STATUS_NOT_DECLARED = "VALUATION_STATUS_NOT_DECLARED"
    PROVENANCE_NOT_DECLARED = "PROVENANCE_NOT_DECLARED"
    PRICE_YEAR_NOT_DECLARED = "PRICE_YEAR_NOT_DECLARED"
    POPULATION_NOT_DECLARED = "POPULATION_NOT_DECLARED"
    STRATUM_GATE_MISSING = "STRATUM_GATE_MISSING"
    UNCERTAINTY_NOT_DECLARED = "UNCERTAINTY_NOT_DECLARED"
    REFUSAL_CARRIES_A_NUMBER = "REFUSAL_CARRIES_A_NUMBER"
    VALUATION_CARRIES_NO_NUMBER = "VALUATION_CARRIES_NO_NUMBER"
    NOT_ADDITIVE = "NOT_ADDITIVE"
    NESTED_PERSPECTIVES = "NESTED_PERSPECTIVES"
    MIXED_MONETARY_KIND = "MIXED_MONETARY_KIND"


class UnattributedEconomicNumber(BaseException):
    """A number that may not be rendered, aggregated, or credited.

    Derives from `BaseException` so `except Exception` cannot convert a
    refusal into a log line and a successful-looking run.
    """

    def __init__(self, gap: AttributionGap, message: str, *,
                 where: str = "") -> None:
        self.gap = gap
        self.where = where
        super().__init__(f"{gap.value}: {message}"
                         + (f" [{where}]" if where else ""))


# ── the attributed quantity ──────────────────────────────────────────────
@dataclass(frozen=True)
class AttributedQuantity:
    """A number that has earned the right to be read.

    Construction enforces the six declared axes. The seventh --
    aggregation compatibility -- is DERIVED by `additive_with` rather
    than stored, because a stored flag is one more thing that can
    disagree with the construct it describes.
    """

    value: float | None
    unit: str
    construct: EconomicConstruct
    identity: EconomicIdentity
    perspective: Perspective
    valuation_status: ValuationStatus
    provenance: ProvenanceRef
    population: PopulationScope
    uncertainty: UncertaintySpec
    label: str = ""

    def __post_init__(self) -> None:
        where = self.label or self.identity.economic_pathway_id
        if not self.perspective.is_declared:
            raise UnattributedEconomicNumber(
                AttributionGap.PERSPECTIVE_NOT_DECLARED,
                "a figure must declare whose money it is", where=where)
        # THE IDENTITY CARRIES A PERSPECTIVE TOO (A17): two statements of whose money this is must not disagree, or the credit
        # ledger would book the figure under one perspective while the reader is told another
        if self.identity.perspective is not self.perspective:
            raise UnattributedEconomicNumber(
                AttributionGap.PERSPECTIVE_NOT_DECLARED,
                f"the figure says it is {self.perspective.value} money and its identity says "
                f"{self.identity.perspective.value}: it declares no single perspective", where=where)
        if self.valuation_status is ValuationStatus.UNSTATED:
            raise UnattributedEconomicNumber(
                AttributionGap.VALUATION_STATUS_NOT_DECLARED,
                "a refusal and a valuation must not look alike",
                where=where)
        if (self.valuation_status is ValuationStatus.REFUSED
                and self.value is not None):
            raise UnattributedEconomicNumber(
                AttributionGap.REFUSAL_CARRIES_A_NUMBER,
                f"a refused pathway carries no number, got {self.value!r}",
                where=where)
        if self.valuation_status.may_carry_a_number and self.value is None:
            raise UnattributedEconomicNumber(
                AttributionGap.VALUATION_CARRIES_NO_NUMBER,
                "a valued pathway must carry a number; absent is not "
                "zero and it is not a valuation either", where=where)

    # ── 7. aggregation compatibility, derived ────────────────────────
    def additive_with(self, other: "AttributedQuantity") -> bool:
        """Three conditions, all necessary.

        Construct, because quantities of different constructs are not
        the same kind of thing. Perspective, because the societal figure
        contains the healthcare-sector one. Unit, because a dollar and a
        QALY do not sum.
        """
        return (self.construct.additive_with(other.construct)
                and self.perspective is other.perspective
                and self.unit == other.unit)

    @property
    def may_enter_a_headline(self) -> bool:
        return (self.valuation_status.may_enter_a_headline
                and self.value is not None)


# ── the gates ────────────────────────────────────────────────────────────
def assert_renderable(q: AttributedQuantity) -> None:
    """May a reader see this number?

    Construction already enforced the declarations, so this adds the
    two checks that depend on how the figure will be USED rather than
    on how it was built.
    """
    if not isinstance(q, AttributedQuantity):
        raise UnattributedEconomicNumber(
            AttributionGap.IDENTITY_NOT_DECLARED,
            f"an economic number reached a renderer as a bare "
            f"{type(q).__name__}; every rendered figure must be an "
            f"AttributedQuantity")
    if q.uncertainty.is_degenerate:
        raise UnattributedEconomicNumber(
            AttributionGap.UNCERTAINTY_NOT_DECLARED,
            "a zero-width interval asserts perfect certainty; if no "
            "interval exists, declare POINT_WITH_DECLARED_ABSENCE and "
            "say why", where=q.label)


def assert_aggregatable(quantities) -> None:
    """May these be summed into one subtotal?"""
    qs = list(quantities)
    for q in qs:
        assert_renderable(q)
    for i, a in enumerate(qs):
        for b in qs[i + 1:]:
            if a.perspective.nests_with(b.perspective):
                raise UnattributedEconomicNumber(
                    AttributionGap.NESTED_PERSPECTIVES,
                    f"{a.perspective.value} and {b.perspective.value} "
                    f"are nested -- the societal figure contains the "
                    f"healthcare-sector one -- so summing them counts "
                    f"the inner one twice")
            if not a.additive_with(b):
                raise UnattributedEconomicNumber(
                    AttributionGap.NOT_ADDITIVE,
                    f"{a.label or a.construct.value} and "
                    f"{b.label or b.construct.value} are not additive: "
                    f"construct {a.construct.value}/{b.construct.value}, "
                    f"perspective {a.perspective.value}/"
                    f"{b.perspective.value}, unit {a.unit!r}/{b.unit!r}")
    kinds = {q.provenance.monetary_kind for q in qs
             if q.provenance.monetary_kind is not MonetaryKind.NOT_MONETARY}
    if len(kinds) > 1:
        raise UnattributedEconomicNumber(
            AttributionGap.MIXED_MONETARY_KIND,
            f"a subtotal mixes {sorted(k.value for k in kinds)}; a "
            f"submitted charge and a program payment differ by about 12x")


def attribution_audit(quantities) -> dict:
    """What the portfolio can say about its own attribution."""
    qs = list(quantities)
    return {
        "quantities": len(qs),
        "declared_perspectives": sorted(
            {q.perspective.value for q in qs}),
        "carrying_an_interval": sum(
            1 for q in qs if q.uncertainty.kind.carries_an_interval),
        "point_with_declared_absence": sum(
            1 for q in qs
            if q.uncertainty.kind
            is UncertaintyKind.POINT_WITH_DECLARED_ABSENCE),
        "mechanically_followable": sum(
            1 for q in qs if q.provenance.is_mechanically_followable),
        "attributed_only": sum(
            1 for q in qs
            if q.provenance.citation
            and not q.provenance.is_mechanically_followable),
        "stratum_gated": sum(
            1 for q in qs if q.population.source_stratified),
        "headline_eligible": sum(1 for q in qs if q.may_enter_a_headline),
        "refused": sum(1 for q in qs
                       if q.valuation_status is ValuationStatus.REFUSED),
    }
