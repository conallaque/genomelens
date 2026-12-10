# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Routing the bare-dict producers through the attribution contract.

WHAT THIS MIGRATION IS FOR. `econ/economic_attribution.py` says what a
number must carry before anyone may read it. It refuses malformed
numbers that reach it, and until the producers are routed through it,
nothing compels a number to reach it at all. `EconomicIdentity` has
exactly one production doorway (`econ/qualified_surface.py:218`,
`:272`); EVPI, EVPPI, population EVPI, budget impact, distributional
CEA, the dual perspective, real options and employer value each return
a plain `dict` and are therefore invisible to the credit authority.

THE MIGRATION DOES NOT DELETE ANYTHING IT CANNOT ATTRIBUTE. A producer
whose attribution cannot be completed yields an `AttributionFailure`
naming the axis and the reason, and the number is marked not
headline-eligible. It is excluded and counted, never silently dropped —
the same treatment `credit_records_from_results` gives a result whose
producer authored no identity. A migration that quietly removed the
figures it could not certify would look like progress and would be a
loss of information.

THE RESULT IS INFORMATIVE RATHER THAN CLEAN, AND THAT IS THE POINT.
SEVEN of the ten producers below cannot declare a perspective, for three
reasons, each recomputed from the producer's own inputs (`ProducerInput`,
`supported_perspective`, `perspective_audit`; A11, payer scan R1, "declare
only a perspective the inputs support"). FIVE are computed from one
per-person net monetary benefit that counts the health system's averted
cost of illness and the patient's own outlay for the test in one numerator
(`econ/voi/value_of_information.py:1873`). ONE, `monetized_health`, is
QALYs times a threshold and the same number in the healthcare-sector and
the societal results (`econ/methods/engine.py:1221,1227`), so it supports
no perspective of its own; the perspectives differ only in `cost_averted`
(`:1219,1225`), which is what the dual-perspective producers now read. ONE,
the budget impact, declared a payer's administered rate while its test
price is a direct-to-consumer list price and its other two inputs are
unsourced estimates. Before this module that was a sentence in an audit
document; here it is a count the engine computes about itself.

A declared perspective is CHECKED against its inputs, not trusted: every
monetary producer lists whose money each input is, `supported_perspective`
derives the one perspective those inputs support (or none, when they mix
payers), and `perspective_audit` fails when a producer declares anything
else, or is blocked when its inputs support one. Inputs that name a registry
parameter are checked to exist. The curated-table entries below
(`CURATED_FACTS`) are not covered by this check.

WHY THE FACTS LIVE IN A REGISTRY. Perspective, monetary kind, price
year and population scope are properties of a PRODUCER, not of a run —
the same reason `core/artifact_emission.EXTERNAL_WRITER_SITES` is
declared rather than inferred. A declared registry can go stale, so
`audit_producer_registry` checks every entry against the source on
every call.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.producer_attribution` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.producer_attribution"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "producer_attribution", _sys.modules[__name__])

import ast
from dataclasses import dataclass
from pathlib import Path

from econ.qualification.double_counting import (AggregationRole, EconomicConstruct,
                                  EconomicIdentity)
from econ.attribution.economic_attribution import (AttributedQuantity, AttributionGap,
                                       MonetaryKind, Perspective,
                                       PopulationScope, ProvenanceRef,
                                       UnattributedEconomicNumber,
                                       UncertaintyKind, UncertaintySpec,
                                       ValuationStatus)

from core.module_source import real_source_file

REPO_ROOT = Path(__file__).resolve().parents[2]

#: The one reason four producers cannot declare a perspective. Written
#: once so the four entries cannot drift apart.
MIXED_NMB_PERSPECTIVE = (
    "computed from the per-person NMB at econ/voi/value_of_information.py:1873 "
    "(nmb = dqaly * wtp + dcost - interv), which counts the health system's "
    "averted cost of illness (dcost) and the patient's own outlay for the test "
    "(cost_wgs, a direct-to-consumer list price, econ/parameters/params.py:373) "
    "in one numerator, beside a threshold that values the QALYs. Two payers' "
    "money in one number, so no single perspective is declarable for anything "
    "derived from it")

#: Why `monetized_health` supports no perspective. No semicolon: the root-cause key is the first clause.
NEUTRAL_HEALTH_VALUE = (
    "econ/methods/engine.py:1221 and :1227 set monetized_health to round(qaly_gained * wtp) in both the "
    "healthcare-sector and the societal results, one product of QALYs and a threshold under two perspective "
    "labels. No input of it is anyone's money, so it supports no perspective of its own, and the two perspectives "
    "differ only in cost_averted (engine.py:1219 and :1225)")

#: Why the budget impact cannot declare a payer's perspective. No semicolon: the root-cause key is the first clause.
BIA_MIXED_INPUTS = (
    "econ/attribution/economic_attribution.py:114 defines PAYER_PROGRAM_PAYMENT as an administered rate actually paid "
    "by a program, and no input of econ/methods/markov.py budget_impact is one: its test price is cost_wgs "
    "(econ/parameters/params.py:373), the direct-to-consumer list price, which is the person's own money, and its "
    "intervention cost (markov.py:338) and offset (params.py:886) are unsourced estimates. Re-sourcing the test and "
    "the intervention to program payments would restore the declaration (payer scan R1)")


@dataclass(frozen=True)
class ProducerInput:
    """One input of a producer and whose money it is (payer scan R1).

    `whose_money` is the perspective the input's dollars belong to: the health system's direct medical cost, the
    patient's own outlay, a program's administered rate, the societal additions. None is for what is no one's money,
    a quantity of health or the threshold that values it. `param` names the registry parameter it reads, when it
    reads one; `perspective_audit` checks the key exists."""

    name: str
    whose_money: Perspective | None
    param: str = ""


@dataclass(frozen=True)
class ProducerSpec:
    """The attribution facts that are properties of a producer."""

    producer_id: str
    module: str
    func: str
    #: Key in the producer's returned dict holding the number.
    value_key: str
    unit: str
    construct: EconomicConstruct
    perspective: Perspective
    monetary_kind: MonetaryKind
    intervention_id: str
    clinical_outcome_id: str
    population: PopulationScope
    uncertainty: UncertaintySpec
    valuation_status: ValuationStatus = ValuationStatus.VALUED
    price_year: int | None = None
    citation: str = ""
    resolvable_id: str = ""
    #: Non-empty when this producer is known not to be attributable.
    blocked_by: str = ""
    #: Whose money each input is. A monetary producer's declared perspective must be the one these support.
    inputs: tuple[ProducerInput, ...] = ()

    @property
    def is_blocked(self) -> bool:
        return bool(self.blocked_by.strip())


@dataclass(frozen=True)
class AttributionFailure:
    """A number that exists and may not be credited, with the reason."""

    producer_id: str
    gap: AttributionGap
    reason: str
    value: float | None = None

    @property
    def may_enter_a_headline(self) -> bool:
        return False

    def as_dict(self) -> dict:
        return {"producer_id": self.producer_id, "gap": self.gap.value,
                "reason": self.reason, "value": self.value,
                "headline_eligible": False}


def _scope(stratum: str, *, stratified: bool, everyone: bool,
           note: str = "") -> PopulationScope:
    return PopulationScope(stratum, source_stratified=stratified,
                           applies_without_stratum=everyone, note=note)


def _no_interval(reason: str) -> UncertaintySpec:
    return UncertaintySpec(UncertaintyKind.POINT_WITH_DECLARED_ABSENCE,
                           absence_reason=reason)


_HS, _SOC, _OOP = Perspective.HEALTHCARE_SECTOR, Perspective.SOCIETAL, Perspective.PATIENT_OUT_OF_POCKET
_AVERTED_COST = ProducerInput(
    "averted cost of illness: cases averted x the registry's cost of illness x the marginal-cost fraction, "
    "with no intervention price in it (engine.py evaluate_pools)", _HS, "marginal_cost_fraction")
_QALYS = ProducerInput("QALYs gained", None)
_THRESHOLD = ProducerInput("the threshold that values a QALY", None, "wtp_per_qaly")
_TEST_PRICE = ProducerInput("price of the test: a direct-to-consumer list price, the person's own money", _OOP, "cost_wgs")
_PRODUCTIVITY = ProducerInput("productivity: QALYs gained x annual productivity x a 0.35 working-life share", _SOC,
                              "productivity_annual")
_CAREGIVING_HOURS = ProducerInput("unpaid caregiving hours a year (dementia)", _SOC, "caregiving_hours_annual_dementia")
_CAREGIVER_WAGE = ProducerInput("caregiver replacement wage", _SOC, "caregiver_replacement_wage")
#: the per-person NMB the five value-of-information producers share
_NMB_INPUTS = (_QALYS, _THRESHOLD, _AVERTED_COST, _TEST_PRICE)

PRODUCERS: tuple[ProducerSpec, ...] = (
    # ── attributable today ───────────────────────────────────────────
    ProducerSpec(
        producer_id="engine.dual_perspective.healthcare_sector",
        module="econ/engine.py", func="dual_perspective",
        # A11 (payer scan R1): this read `monetized_health`, which is QALYs times a threshold and the same number in the
        # societal result, so it could not carry a perspective. `cost_averted` is what the two perspectives differ in.
        value_key="healthcare_sector.cost_averted", unit="USD",
        construct=EconomicConstruct.COST_OFFSET_ONLY,
        perspective=Perspective.HEALTHCARE_SECTOR,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="genomic_testing_programme",
        clinical_outcome_id="averted_cost_of_illness",
        population=_scope("analysed_individual", stratified=False,
                          everyone=True),
        uncertainty=_no_interval(
            "dual_perspective returns point figures; the interval lives "
            "in run_psa over the registry and is not attached here"),
        citation="Second Panel on Cost-Effectiveness in Health and Medicine",
        valuation_status=ValuationStatus.VALUED,
        inputs=(_AVERTED_COST,)),
    ProducerSpec(
        producer_id="engine.dual_perspective.societal",
        module="econ/engine.py", func="dual_perspective",
        value_key="societal.cost_averted", unit="USD",
        construct=EconomicConstruct.COST_OFFSET_ONLY,
        perspective=Perspective.SOCIETAL,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="genomic_testing_programme",
        clinical_outcome_id="averted_cost_of_illness",
        population=_scope("analysed_individual", stratified=False,
                          everyone=True),
        uncertainty=_no_interval(
            "as above; and note engine.py:1225 computes this figure as "
            "healthcare_cost_averted + societal_extra, so it CONTAINS "
            "its healthcare-sector sibling and the two may never be "
            "summed"),
        citation="Second Panel on Cost-Effectiveness in Health and Medicine",
        valuation_status=ValuationStatus.VALUED,
        inputs=(_AVERTED_COST, _PRODUCTIVITY, _CAREGIVING_HOURS, _CAREGIVER_WAGE)),
    ProducerSpec(
        producer_id="engine.dual_perspective.monetized_health",
        module="econ/engine.py", func="dual_perspective",
        value_key="healthcare_sector.monetized_health", unit="USD",
        construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="genomic_testing_program",
        clinical_outcome_id="aggregate_modeled_health",
        population=_scope("analyzed_individual", stratified=False,
                          everyone=True),
        uncertainty=_no_interval(
            "dual_perspective returns point figures; the interval lives "
            "in run_psa over the registry and is not attached here"),
        citation="Second Panel on Cost-Effectiveness in Health and Medicine",
        valuation_status=ValuationStatus.VALUED,
        blocked_by=NEUTRAL_HEALTH_VALUE,
        inputs=(_QALYS, _THRESHOLD)),
    ProducerSpec(
        producer_id="markov.budget_impact",
        module="econ/markov.py", func="budget_impact",
        value_key="year5_net", unit="USD",
        construct=EconomicConstruct.BUDGET_IMPACT_NET_CASH,
        # A11 (payer scan R1): declared PAYER_PROGRAM_PAYMENT, which its inputs do not support (`BIA_MIXED_INPUTS`)
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="test_adoption_in_plan",
        clinical_outcome_id="plan_expenditure",
        population=_scope(
            "synthetic_plan_cohort_1000000", stratified=False,
            everyone=False,
            note="a plan-sized default cohort, not the person analyzed. "
                 "The figure is arithmetically independent of the genome "
                 "it is attached to: run it on anyone and the PMPM is "
                 "identical"),
        uncertainty=_no_interval(
            "every input is a bare default literal in the signature at "
            "econ/markov.py:322-329, outside the _p() registry, so "
            "params.assumption_burden() cannot see any of them and none "
            "varies in any PSA"),
        valuation_status=ValuationStatus.CONDITIONAL_ON_SCENARIO,
        blocked_by=BIA_MIXED_INPUTS,
        inputs=(_TEST_PRICE,
                ProducerInput("annual intervention cost per actionable member: an unsourced literal of 250 dollars",
                              _HS),
                ProducerInput("annual offset per actionable member: an unsourced assumption of 900 dollars", _HS,
                              "bia_annual_offset_per_actionable"))),
    ProducerSpec(
        producer_id="decision.distributional_cea",
        module="econ/decision.py", func="distributional_cea",
        value_key="equally_distributed_equivalent", unit="QALY",
        construct=EconomicConstruct.HEALTH_QUANTITY_NOT_MONETISED,
        perspective=Perspective.SOCIETAL,
        monetary_kind=MonetaryKind.NOT_MONETARY,
        intervention_id="genomic_testing_programme",
        clinical_outcome_id="distributional_health",
        population=_scope(
            "synthetic_five_group_cohort", stratified=True, everyone=False,
            note="runs on a default five-group cohort, not this genome's "
                 "results. Stratified, and therefore not chargeable to an "
                 "unstratified person"),
        uncertainty=_no_interval(
            "the cohort constants at econ/frontier.py:320-334 are "
            "labeled Illustrative and carry no citation, so no interval "
            "can be formed from them"),
        valuation_status=ValuationStatus.CONDITIONAL_ON_SCENARIO,
        inputs=(ProducerInput("baseline QALYs and QALY gains by group: health quantities, no one's money", None),)),

    # ── blocked: five by one root cause (the per-person NMB), two by their own, above ──────────
    ProducerSpec(
        producer_id="decision.evpi",
        module="econ/decision.py", func="evpi",
        value_key="evpi_per_person", unit="USD",
        construct=EconomicConstruct.VALUE_OF_INFORMATION_EX_ANTE,
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="sequencing_vs_no_testing",
        clinical_outcome_id="management_decision_correctness",
        population=_scope("analysed_individual", stratified=False,
                          everyone=True),
        uncertainty=UncertaintySpec(
            UncertaintyKind.PROBABILISTIC_SAMPLE, 0.0, 0.0,
            absence_reason=""),
        blocked_by=MIXED_NMB_PERSPECTIVE,
        inputs=_NMB_INPUTS),
    ProducerSpec(
        producer_id="decision.evppi",
        module="econ/decision.py", func="evppi",
        value_key="evppi", unit="USD",
        construct=EconomicConstruct.VALUE_OF_INFORMATION_EX_ANTE,
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="resolving_one_parameter",
        clinical_outcome_id="management_decision_correctness",
        population=_scope("analysed_individual", stratified=False,
                          everyone=True),
        uncertainty=UncertaintySpec(
            UncertaintyKind.PROBABILISTIC_SAMPLE, 0.0, 0.0),
        blocked_by=MIXED_NMB_PERSPECTIVE,
        inputs=_NMB_INPUTS),
    ProducerSpec(
        producer_id="decision.population_evpi",
        module="econ/decision.py", func="population_evpi",
        value_key="population_evpi", unit="USD",
        construct=EconomicConstruct.VALUE_OF_INFORMATION_EX_ANTE,
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="sequencing_vs_no_testing",
        clinical_outcome_id="management_decision_correctness",
        population=_scope("named_population_argument", stratified=False,
                          everyone=False),
        uncertainty=UncertaintySpec(
            UncertaintyKind.PROBABILISTIC_SAMPLE, 0.0, 0.0),
        blocked_by=MIXED_NMB_PERSPECTIVE + "; inherited from decision.evpi",
        inputs=_NMB_INPUTS),
    ProducerSpec(
        producer_id="value_of_information.real_option",
        module="econ/value_of_information.py", func="analyze_real_option",
        value_key="option_value_of_waiting", unit="USD",
        construct=EconomicConstruct.VALUE_OF_INFORMATION_EX_ANTE,
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="defer_sequencing_purchase",
        clinical_outcome_id="management_decision_correctness",
        population=_scope("analysed_individual", stratified=False,
                          everyone=True),
        uncertainty=_no_interval(
            "assumed_cost_decline and assumed_knowledge_growth are "
            "declared assumptions with no registered distribution"),
        blocked_by=MIXED_NMB_PERSPECTIVE + "; voi_now is that NMB",
        inputs=_NMB_INPUTS),
    ProducerSpec(
        producer_id="value_of_information.employer_value",
        module="econ/value_of_information.py",
        func="analyze_value_of_information",
        # KEY CORRECTED: the producer emits `gross_benefit`, never
        # `gross_value` (`econ/value_of_information.py:2099`). A value_key
        # naming a field no code path writes cannot resolve, so this probe
        # could only ever report the producer unresolved -- and the fixture
        # in `tests/unit/test_producer_attribution.py` hand-built the
        # phantom key, so the test passed against an object the engine does
        # not produce. The guard was measuring its own fixture.
        value_key="employer_value.gross_benefit", unit="USD",
        construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        perspective=Perspective.UNSTATED,
        monetary_kind=MonetaryKind.ESTIMATED_COST, price_year=2026,
        intervention_id="employer_sponsored_testing",
        clinical_outcome_id="aggregate_modelled_health",
        population=_scope("employees_tested", stratified=False,
                          everyone=False,
                          note="presented per employee tested, from a "
                               "sample of one"),
        uncertainty=_no_interval(
            "aggregates per-person NMB point estimates"),
        blocked_by=MIXED_NMB_PERSPECTIVE
        + "; the employer framing is declared, the inputs are not",
        inputs=_NMB_INPUTS),
)


def _dig(result: dict, dotted: str):
    cur = result
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return None
        cur = cur[part]
    return cur


def attribute(spec: ProducerSpec, result: dict
              ) -> AttributedQuantity | AttributionFailure:
    """Wrap one producer's output, or record why it cannot be wrapped."""
    value = _dig(result or {}, spec.value_key)
    value = float(value) if isinstance(value, (int, float)) else None

    if spec.is_blocked:
        return AttributionFailure(
            spec.producer_id, AttributionGap.PERSPECTIVE_NOT_DECLARED,
            spec.blocked_by, value)
    if value is None:
        return AttributionFailure(
            spec.producer_id, AttributionGap.VALUATION_CARRIES_NO_NUMBER,
            f"{spec.value_key!r} absent from the producer's output", None)
    try:
        return AttributedQuantity(
            value=value, unit=spec.unit, construct=spec.construct,
            identity=EconomicIdentity(
                economic_pathway_id=f"producer:{spec.producer_id}",
                intervention_id=spec.intervention_id,
                clinical_outcome_id=spec.clinical_outcome_id,
                economic_construct=spec.construct,
                aggregation_role=(
                    AggregationRole.PRIMARY
                    if spec.valuation_status is ValuationStatus.VALUED
                    else AggregationRole.NON_AGGREGATABLE),
                perspective=spec.perspective),
            perspective=spec.perspective,
            valuation_status=spec.valuation_status,
            provenance=ProvenanceRef(
                spec.monetary_kind, spec.citation, spec.resolvable_id,
                spec.price_year),
            population=spec.population, uncertainty=spec.uncertainty,
            label=spec.producer_id)
    except UnattributedEconomicNumber as gap:
        return AttributionFailure(spec.producer_id, gap.gap, str(gap), value)


def attribute_all(results_by_producer: dict) -> dict:
    """`{producer_id: AttributedQuantity | AttributionFailure}`."""
    out = {}
    for spec in PRODUCERS:
        out[spec.producer_id] = attribute(
            spec, results_by_producer.get(spec.producer_id) or {})
    return out


# ── the audit, recomputed from the tree ──────────────────────────────────
def audit_producer_registry(root: Path | str | None = None) -> dict:
    """Every declared producer must still name real code."""
    base = Path(root or REPO_ROOT)
    stale, ok = [], []
    for spec in PRODUCERS:
        p = real_source_file(base / spec.module, base)   # follows a moved module's alias
        if not p.exists():
            stale.append({"producer_id": spec.producer_id,
                          "why": "module missing"})
            continue
        try:
            tree = ast.parse(p.read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError) as exc:
            stale.append({"producer_id": spec.producer_id,
                          "why": f"unparseable: {exc}"})
            continue
        names = {n.name for n in ast.walk(tree)
                 if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
        if spec.func not in names:
            stale.append({"producer_id": spec.producer_id,
                          "why": f"function {spec.func!r} missing"})
        else:
            ok.append(spec.producer_id)
    return {"declared": len(PRODUCERS), "verified": ok, "stale": stale}


def supported_perspective(inputs) -> tuple[Perspective, str]:
    """The one perspective a producer's inputs support, and why none when they do not (payer scan R1).

    Whose money each input is decides it. Inputs of one perspective support that perspective. A healthcare-sector
    input beside societal additions supports the societal one, which contains it (`Perspective.nests_with`). Inputs
    that belong to different payers support none, and the reason names them: summing the health system's averted cost
    with the patient's own outlay is not a statement about anyone's budget. Inputs that are no one's money (a quantity
    of health, the threshold that values it) say nothing, and a producer with only those supports no perspective."""
    held = {i.whose_money for i in inputs if i.whose_money is not None}
    if not held:
        return Perspective.UNSTATED, "no input states whose money it is"
    if len(held) == 1:
        return next(iter(held)), ""
    if held == {Perspective.HEALTHCARE_SECTOR, Perspective.SOCIETAL}:
        return Perspective.SOCIETAL, ""
    return Perspective.UNSTATED, "mixed: " + ", ".join(sorted(h.value for h in held))


def perspective_audit() -> dict:
    """Every monetary producer's declared perspective against the one its inputs support, and the registry keys its
    inputs name. A producer that declares a perspective its inputs do not support, a producer that is blocked
    when its inputs support one, a producer that is not blocked when they support none, and an input that names a
    parameter the registry does not hold are each listed. A producer that is not monetary is not checked: a quantity of
    health has no one's money to count."""
    from econ.parameters import params as _ep
    rows, bad, unknown = [], [], []
    for s in PRODUCERS:
        for i in s.inputs:
            if i.param and i.param not in _ep.PARAMS:
                unknown.append({"producer_id": s.producer_id, "param": i.param})
        if s.monetary_kind is MonetaryKind.NOT_MONETARY:
            continue
        supported, why = supported_perspective(s.inputs)
        row = {"producer_id": s.producer_id, "declared": s.perspective.value, "supported": supported.value,
               "blocked": s.is_blocked, "why_none": why}
        rows.append(row)
        if s.perspective is not supported or s.is_blocked != (supported is Perspective.UNSTATED):
            bad.append(row)
    return {"checked": len(rows), "mismatches": bad, "unknown_params": unknown, "rows": rows}


def migration_audit(root: Path | str | None = None) -> dict:
    """The counts this migration is answerable for."""
    blocked = [s for s in PRODUCERS if s.is_blocked]
    attributable = [s for s in PRODUCERS if not s.is_blocked]
    reasons: dict[str, list[str]] = {}
    for s in blocked:
        reasons.setdefault(s.blocked_by.split(";")[0].strip(), []).append(
            s.producer_id)
    return {
        "producers_declared": len(PRODUCERS),
        "attributable": len(attributable),
        "blocked": len(blocked),
        "blocked_producers": [s.producer_id for s in blocked],
        "distinct_root_causes": len(reasons),
        # The FULL cause, not a 70-character prefix. This block exists so a
        # reader of the artifact can see *why* a producer cannot declare a
        # perspective, and the why is in the tail: MIXED_NMB_PERSPECTIVE is
        # 310 characters and the clause that names three payers in one
        # numerator does not start until character 70, so the truncated form
        # published the file:line and threw away the diagnosis.
        #
        # Truncating was also lossy as a key. Two distinct causes sharing a
        # 70-character prefix collapsed into one entry and the second one's
        # producers were silently dropped by the comprehension, while
        # `distinct_root_causes` counts `reasons` untruncated and would have
        # reported a number the map beside it contradicted.
        "root_causes": dict(reasons),
        "headline_eligible": len(
            [s for s in attributable
             if s.valuation_status is ValuationStatus.VALUED]),
        "scenario_only": len(
            [s for s in attributable
             if s.valuation_status is ValuationStatus.CONDITIONAL_ON_SCENARIO]),
        "carrying_an_interval": len(
            [s for s in PRODUCERS if s.uncertainty.kind.carries_an_interval]),
        "declared_absent_interval": len(
            [s for s in PRODUCERS
             if s.uncertainty.kind
             is UncertaintyKind.POINT_WITH_DECLARED_ABSENCE]),
        "registry": audit_producer_registry(root),
        # what each monetary producer's inputs support, against what it declares (A11, payer scan R1)
        "perspective_audit": {k: v for k, v in perspective_audit().items() if k != "rows"},
    }


# ── curated-table entries ────────────────────────────────────────────────
#
# `GENE_ANCHORS` and `HLA_ECONOMICS` are where the stratum and interval
# gaps bite: a flat figure charged to every genome, and no interval field
# on the two multipliers that dominate a carrier's expected value.
#
# The tables carry the numbers. They do not carry perspective, price
# year, or the population the source describes, so those are declared
# here -- and `curated_migration_audit` cross-references this list
# against the LIVE tables on every call, so a row added to either table
# without a facts entry is reported rather than silently unattributed.


@dataclass(frozen=True)
class CuratedEntryFacts:
    """What a curated table entry does not carry about itself."""

    table: str
    key: str
    perspective: Perspective
    monetary_kind: MonetaryKind
    intervention_id: str
    clinical_outcome_id: str
    stratum_id: str
    source_stratified: bool
    applies_without_stratum: bool
    uncertainty_absence_reason: str
    price_year: int | None = None
    resolvable_id: str = ""
    population_note: str = ""


#: Every HLA drug-hypersensitivity allele is ancestry-dependent: carrier
#: frequency varies by roughly an order of magnitude between ancestry
#: groups, and for allopurinol the published US ICER crosses the
#: willingness-to-pay threshold between groups. So each is stratified at
#: source and none may be charged to a person whose ancestry is unknown.
#: The engine already applies exactly this rule to polygenic risk.
_HLA_INTERVAL_ABSENT = (
    "HLA_ECONOMICS carries no low/high field on outcome_value, prevalence "
    "or qaly_gain; the registry Param type has low/high and this table is "
    "not a registry entry")

#: `GENE_ANCHORS` has no interval field of any kind -- verified by
#: `grep 'low=\\|high=' econ/gene_anchors.py` returning nothing -- so
#: penetrance and rrr, the two multipliers that dominate a carrier's
#: expected value, never reach the tornado.
_ANCHOR_INTERVAL_ABSENT = (
    "GENE_ANCHORS has no interval field at all, so penetrance and rrr "
    "enter as bare points and never reach the tornado, which sweeps only "
    "registry parameters")

CURATED_FACTS: tuple[CuratedEntryFacts, ...] = (
    CuratedEntryFacts(
        "HLA_ECONOMICS", "HLA-B*58:01", Perspective.HEALTHCARE_SECTOR,
        MonetaryKind.ESTIMATED_COST,
        # the pair of the PGx registry's allopurinol decision (`pgx_pathways.DECISION_IDENTITY["benefit:pgx:allopurinol"]`); a test holds the three
        # places that author it equal. It said `sjs_ten` before 2026-11-25, which no other place did.
        "genotype_guided_allopurinol_avoidance", "allopurinol_severe_cutaneous_reaction",
        stratum_id="ancestry_unspecified", source_stratified=True,
        applies_without_stratum=False,
        uncertainty_absence_reason=_HLA_INTERVAL_ABSENT,
        population_note=(
            "carrier frequency spans 0.7% to 7.4% across ancestry groups "
            "and the US ICER (PMID 27916277) is below threshold for two "
            "and above it for the other two. The table once cited a Stamp "
            "2016 analysis that does not exist; the row now carries no "
            "value"),
        resolvable_id=""),
    CuratedEntryFacts(
        "HLA_ECONOMICS", "HLA-A*31:01", Perspective.HEALTHCARE_SECTOR,
        MonetaryKind.ESTIMATED_COST,
        "genotype_guided_carbamazepine_avoidance", "dress_sjs",
        stratum_id="ancestry_unspecified", source_stratified=True,
        applies_without_stratum=False,
        uncertainty_absence_reason=_HLA_INTERVAL_ABSENT,
        population_note="allele frequency is ancestry-dependent; the "
                        "only analysis (PMID 26046144) is a UK ICER per "
                        "patient tested; the row now carries no value"),
    CuratedEntryFacts(
        "HLA_ECONOMICS", "HLA-B*15:02", Perspective.HEALTHCARE_SECTOR,
        MonetaryKind.ESTIMATED_COST,
        "genotype_guided_aromatic_anticonvulsant_avoidance", "sjs_ten",
        stratum_id="ancestry_unspecified", source_stratified=True,
        applies_without_stratum=False,
        uncertainty_absence_reason=_HLA_INTERVAL_ABSENT,
        population_note="overwhelmingly a Han Chinese and Southeast Asian "
                        "allele; the US analysis (PMID 31158306) covers "
                        "Asian ancestry only, and the Taiwanese study the "
                        "table cited (PMID 21428768) has no costs; the row "
                        "now carries no value"),
)

_ANCHOR_INTERVENTION = {
    "BreastOvarian": "enhanced_screening_and_risk_reducing_surgery",
    "Colorectal": "colonoscopic_surveillance",
    "CAD": "lipid_lowering_therapy",
}
_ANCHOR_OUTCOME = {
    "BreastOvarian": "breast_or_ovarian_cancer",
    "Colorectal": "colorectal_cancer",
    "CAD": "atherosclerotic_event",
}
#: Penetrance ascertainment, per gene, because it decides whether a
#: figure transports. Family-ascertained penetrance is inflated relative
#: to population-ascertained, and the direction is known.
_ANCHOR_ASCERTAINMENT = {
    "BRCA1": ("mixed_ascertainment", "pooled CEA source, ascertainment not "
                                     "stated per cohort"),
    "BRCA2": ("mixed_ascertainment", "as BRCA1"),
    "PALB2": ("family_clinic_ascertained",
              "Antoniou 2014 is family-ascertained, which inflates "
              "penetrance relative to a population-ascertained cohort"),
    "MLH1": ("surveilled_prospective_cohort",
             "PLSD 2020 is prospective but the cohort is under "
             "surveillance, so observed incidence is already net of it"),
    "MSH2": ("surveilled_prospective_cohort", "as MLH1"),
    "MSH6": ("surveilled_prospective_cohort", "as MLH1"),
    "PMS2": ("mixed_ascertainment", "ten Broeke 2018"),
    "LDLR": ("unsourced", "penetrance is UNSOURCED in gene_anchors.py"),
    "APOB": ("unsourced", "penetrance is UNSOURCED in gene_anchors.py"),
    "PCSK9": ("unsourced", "penetrance is UNSOURCED in gene_anchors.py"),
}


def _anchor_facts() -> tuple[CuratedEntryFacts, ...]:
    """Derive one facts row per live `GENE_ANCHORS` entry.

    Derived rather than hand-listed so a gene added to the table cannot
    acquire an attribution nobody wrote. Anything the table does not
    determine -- ascertainment -- is looked up, and a gene with no
    ascertainment entry falls to `unstated`, which refuses.
    """
    from econ.parameters.gene_anchors import GENE_ANCHORS

    out = []
    for gene, e in GENE_ANCHORS.items():
        coi = str(e.get("coi_key", ""))
        stratum, note = _ANCHOR_ASCERTAINMENT.get(
            gene, ("unstated", "no ascertainment declared for this gene"))
        out.append(CuratedEntryFacts(
            table="GENE_ANCHORS", key=gene,
            perspective=Perspective.HEALTHCARE_SECTOR,
            monetary_kind=MonetaryKind.ESTIMATED_COST,
            intervention_id=_ANCHOR_INTERVENTION.get(coi, ""),
            clinical_outcome_id=_ANCHOR_OUTCOME.get(coi, ""),
            stratum_id=stratum,
            # A penetrance figure is not stratum-specific in the ancestry
            # sense; what varies is its ascertainment, which is a
            # transportability question rather than a gating one.
            source_stratified=False, applies_without_stratum=True,
            uncertainty_absence_reason=_ANCHOR_INTERVAL_ABSENT,
            price_year=None,
            population_note=note))
    return tuple(out)


def probe_curated_gaps(facts: CuratedEntryFacts,
                       entry: dict) -> list[tuple[AttributionGap, str]]:
    """Every axis this entry cannot declare, not merely the first.

    Construction stops at the first raise, and the first gap then
    shadows the rest -- all thirteen curated entries fail on price year,
    which would hide whether the stratum gate would also have fired.
    Each axis is therefore probed independently.
    """
    gaps: list[tuple[AttributionGap, str]] = []

    if facts.price_year is None and facts.monetary_kind is not \
            MonetaryKind.NOT_MONETARY:
        gaps.append((
            AttributionGap.PRICE_YEAR_NOT_DECLARED,
            "the curated tables carry no price year, and a publication "
            "year is not one: a 2015 paper may report 2012 dollars"))
    if not facts.perspective.is_declared:
        gaps.append((AttributionGap.PERSPECTIVE_NOT_DECLARED, ""))
    if not (facts.intervention_id and facts.clinical_outcome_id):
        gaps.append((
            AttributionGap.IDENTITY_NOT_DECLARED,
            f"no intervention/outcome pair for {facts.key}"))
    if facts.source_stratified and facts.applies_without_stratum:
        gaps.append((
            AttributionGap.STRATUM_GATE_MISSING,
            f"{facts.key} varies by stratum at source and is charged to "
            f"everyone"))
    if not facts.uncertainty_absence_reason.strip():
        gaps.append((AttributionGap.UNCERTAINTY_NOT_DECLARED, ""))
    if not isinstance(entry.get("outcome_value"), (int, float)):
        gaps.append((AttributionGap.VALUATION_CARRIES_NO_NUMBER,
                     "entry carries no outcome_value"))
    return gaps


def attribute_curated_entry(facts: CuratedEntryFacts, entry: dict
                            ) -> AttributedQuantity | AttributionFailure:
    label = f"{facts.table}[{facts.key}]"
    value = entry.get("outcome_value")
    value = float(value) if isinstance(value, (int, float)) else None
    if value is None:
        return AttributionFailure(
            label, AttributionGap.VALUATION_CARRIES_NO_NUMBER,
            "entry carries no outcome_value", None)
    try:
        return AttributedQuantity(
            value=value, unit="USD",
            construct=EconomicConstruct.COST_OFFSET_ONLY,
            identity=EconomicIdentity(
                economic_pathway_id=f"curated:{facts.table}:{facts.key}",
                intervention_id=facts.intervention_id or "UNDECLARED",
                clinical_outcome_id=facts.clinical_outcome_id or "UNDECLARED",
                economic_construct=EconomicConstruct.COST_OFFSET_ONLY,
                aggregation_role=AggregationRole.PRIMARY,
                perspective=facts.perspective),
            perspective=facts.perspective,
            valuation_status=ValuationStatus.VALUED,
            provenance=ProvenanceRef(
                facts.monetary_kind, str(entry.get("src", "")),
                facts.resolvable_id, facts.price_year),
            population=PopulationScope(
                facts.stratum_id,
                source_stratified=facts.source_stratified,
                applies_without_stratum=facts.applies_without_stratum,
                note=facts.population_note),
            uncertainty=_no_interval(facts.uncertainty_absence_reason),
            label=label)
    except UnattributedEconomicNumber as gap:
        return AttributionFailure(label, gap.gap, str(gap), value)


def curated_migration_audit() -> dict:
    """Attribute every live curated entry, and report any without facts."""
    from econ.parameters.gene_anchors import GENE_ANCHORS
    from econ.totals.health_economics import HLA_ECONOMICS

    tables = {"GENE_ANCHORS": GENE_ANCHORS, "HLA_ECONOMICS": HLA_ECONOMICS}
    facts = list(CURATED_FACTS) + list(_anchor_facts())
    by_key = {(f.table, f.key): f for f in facts}

    attributed, failures, unattributed = [], [], []
    #: Every gap on every entry, not only the one that raised first.
    all_gaps: dict[str, list[str]] = {}
    for tname, table in tables.items():
        for key, entry in table.items():
            f = by_key.get((tname, key))
            if f is None:
                unattributed.append(f"{tname}[{key}]")
                continue
            for gap, _why in probe_curated_gaps(f, entry):
                all_gaps.setdefault(gap.value, []).append(f"{tname}[{key}]")
            r = attribute_curated_entry(f, entry)
            (attributed if isinstance(r, AttributedQuantity)
             else failures).append(r)

    orphans = [f"{t}[{k}]" for (t, k) in by_key
               if k not in tables.get(t, {})]
    gaps: dict[str, list[str]] = {}
    for fl in failures:
        gaps.setdefault(fl.gap.value, []).append(fl.producer_id)
    return {
        "entries_in_live_tables": sum(len(t) for t in tables.values()),
        "entries_with_declared_facts": len(facts),
        "attributed": len(attributed),
        "failed": len(failures),
        "first_raised_gap": {k: len(v) for k, v in gaps.items()},
        "all_gaps": {k: len(v) for k, v in sorted(all_gaps.items())},
        "all_gaps_detail": all_gaps,
        "entries_without_facts": unattributed,
        "facts_without_a_live_entry": orphans,
        "stratum_gated": sum(1 for a in attributed
                             if a.population.source_stratified),
        "all_declaring_absent_interval": all(
            a.uncertainty.kind is UncertaintyKind.POINT_WITH_DECLARED_ABSENCE
            for a in attributed),
    }


#: Which production function consumes each curated table, and what
#: input a declared stratum would require it to receive. Checked against
#: the source, because a scope declared here and unenforceable there is
#: worse than no declaration: it reads as a guarantee.
_TABLE_CONSUMERS = {
    "HLA_ECONOMICS": ("econ/health_economics.py", "_hla_findings",
                      ("ancestry", "population", "stratum")),
    "GENE_ANCHORS": ("econ/gene_anchors.py", "anchor_for", ()),
}


def scope_enforceability(root: Path | str | None = None) -> dict:
    """Can production honor the stratum each table's entries declare?

    A figure declared not-chargeable-without-a-stratum is only actually
    gated if the function that charges it can see the stratum. For
    `HLA_ECONOMICS` it cannot: `_hla_findings` takes `hla_result` and
    nothing else, and `analyze_health_economics` -- which receives
    fourteen producer results -- is not among the callers passing an
    ancestry result. The whole of `econ/health_economics.py` mentions
    ancestry once.
    """
    base = Path(root or REPO_ROOT)
    out = {}
    for table, (module, func, needed) in _TABLE_CONSUMERS.items():
        needs_stratum = any(
            f.source_stratified and f.table == table
            for f in list(CURATED_FACTS) + list(_anchor_facts()))
        p = real_source_file(base / module, base)        # follows a moved module's alias
        params: list[str] = []
        found = False
        if p.exists():
            try:
                tree = ast.parse(p.read_text(encoding="utf-8"))
                for n in ast.walk(tree):
                    if (isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))
                            and n.name == func):
                        found = True
                        a = n.args
                        params = [x.arg for x in
                                  (a.posonlyargs + a.args + a.kwonlyargs)]
                        break
            except (OSError, SyntaxError, UnicodeDecodeError):
                pass
        can_see = any(any(k in prm.lower() for k in needed) for prm in params)
        out[table] = {
            "consumer": f"{module}::{func}",
            "consumer_found": found,
            "consumer_parameters": params,
            "entries_declare_a_stratum": needs_stratum,
            "consumer_can_see_a_stratum": bool(needed) and can_see,
            "declared_scope_is_enforceable": (not needs_stratum) or can_see,
        }
    return out
