# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What each quantity IS: definition, sign, denominator, additivity.

THE GAP THIS CLOSES. The qualification layer polices how defensible a
number is -- provenance, comparator, attribution -- and nothing policed
WHAT CONSTRUCT THE NUMBER IS. A gateway that accepts any quantity string
has no way to know that two names denote the same thing, that one
already contains another, or that two carry opposite signs. Every
labeling and double-counting defect found in this engine is an instance
of that single gap.

THE ADDITIVITY CLASS IS THE LOAD-BEARING FIELD. Two quantities may be
summed only if they are in the same class and describe different
pathways. A net benefit already contains an incremental cost, so adding
them re-books the cost -- and because the cost convention is
positive-is-costlier, adding them moves the headline the WRONG WAY when
the intervention gets more expensive.

WHY DEDUPLICATING ON PATHWAY WAS NOT ENOUGH. It was tried and it failed,
because the pooled analysis gives each quantity its own pathway id --
correctly, since they are different quantities and identity must
distinguish them. Two correct changes interacted: canonical identity per
quantity defeated deduplication keyed on identity. The fix is not a
better key. It is to decide admissibility by CONSTRUCT, so only one
quantity class can enter a given total at all.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.quantity_contract` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.quantity_contract"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "quantity_contract", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class SignConvention(str, Enum):
    BENEFIT_POSITIVE = "benefit_positive"
    """Larger is better: net benefits, savings, QALYs gained."""

    COST_POSITIVE = "cost_positive"
    """Larger is worse: an incremental cost. Positive means costlier."""

    NOT_SIGNED = "not_signed"


class AdditivityClass(str, Enum):
    NET_BENEFIT = "net_benefit"
    """Contains both a health term and a cost term. Summable across
    INDEPENDENT pathways; never summable with its own components."""

    COST_COMPONENT = "cost_component"
    """A cost term that a net benefit already contains."""

    BENEFIT_COMPONENT = "benefit_component"
    """A benefit term that a net benefit already contains."""

    HEALTH = "health"
    NOT_ADDITIVE = "not_additive"

    @property
    def enters_a_currency_headline(self) -> bool:
        """Only a net benefit does. A component is already inside one."""
        return self is AdditivityClass.NET_BENEFIT


@dataclass(frozen=True)
class QuantityContract:
    name: str
    definition: str
    unit: str
    sign: SignConvention
    denominator: str
    conditioning: str
    additivity: AdditivityClass
    includes_test_cost: bool
    includes_qaly_term: bool


CONTRACTS: dict[str, QuantityContract] = {
    "NMB": QuantityContract(
        "NMB", "willingness to pay times incremental QALYs, minus "
        "incremental cost", "USD", SignConvention.BENEFIT_POSITIVE,
        "per patient", "pooled analysis", AdditivityClass.NET_BENEFIT,
        includes_test_cost=True, includes_qaly_term=True),
    "ΔCost": QuantityContract(
        "ΔCost", "cost under genome-informed care minus cost under "
        "usual care", "USD", SignConvention.COST_POSITIVE,
        "per patient", "pooled analysis",
        AdditivityClass.COST_COMPONENT,
        includes_test_cost=True, includes_qaly_term=False),
    "ΔQALY": QuantityContract(
        "ΔQALY", "incremental quality-adjusted life years", "QALY",
        SignConvention.BENEFIT_POSITIVE, "per patient",
        "pooled analysis", AdditivityClass.HEALTH,
        includes_test_cost=False, includes_qaly_term=True),
    "ΔLY": QuantityContract(
        "ΔLY", "incremental life years", "life-years",
        SignConvention.BENEFIT_POSITIVE, "per patient", "Markov arm",
        AdditivityClass.HEALTH, includes_test_cost=False,
        includes_qaly_term=False),
    # COMPONENTS DISPLAYED BESIDE A NET BENEFIT. Registered so every figure a
    # sheet prints is a canonical quantity with a state; none can enter a
    # currency headline, because a component is already inside its NMB.
    "COST_AVERTED": QuantityContract(
        "COST_AVERTED", "medical cost averted, the benefit side of a net "
        "benefit", "USD", SignConvention.BENEFIT_POSITIVE, "per person",
        "as modeled for the item it belongs to",
        AdditivityClass.BENEFIT_COMPONENT,
        includes_test_cost=False, includes_qaly_term=False),
    "QALY_VALUE": QuantityContract(
        "QALY_VALUE", "QALYs gained times the willingness-to-pay threshold",
        "USD", SignConvention.BENEFIT_POSITIVE, "per person",
        "as modeled for the item it belongs to",
        AdditivityClass.BENEFIT_COMPONENT,
        includes_test_cost=False, includes_qaly_term=True),
    "INTERVENTION_COST": QuantityContract(
        "INTERVENTION_COST", "cost of the action the item prices", "USD",
        SignConvention.COST_POSITIVE, "per person",
        "as modeled for the item it belongs to",
        AdditivityClass.COST_COMPONENT,
        includes_test_cost=False, includes_qaly_term=False),
    "PSA_MEAN_NMB": QuantityContract(
        "PSA_MEAN_NMB", "mean net monetary benefit across probabilistic "
        "iterations; a second estimator of the pooled NMB, never added to it",
        "USD", SignConvention.BENEFIT_POSITIVE, "per patient",
        "pooled analysis, probabilistic", AdditivityClass.NOT_ADDITIVE,
        includes_test_cost=True, includes_qaly_term=True),
    "EXPECTED_COST_OFFSET": QuantityContract(
        "EXPECTED_COST_OFFSET",
        "exposure-weighted expected reduction in event cost; the "
        "benefit side only, with the test cost held in a separate field",
        "USD", SignConvention.BENEFIT_POSITIVE, "per carrier",
        "exposure-weighted, test cost NOT netted",
        AdditivityClass.BENEFIT_COMPONENT,
        includes_test_cost=False, includes_qaly_term=False),
    "NPV_BENEFIT_MINUS_SPEND": QuantityContract(
        "NPV_BENEFIT_MINUS_SPEND",
        "discounted benefit minus discounted spend; POSITIVE IS A "
        "SAVING, the opposite of the incremental-cost convention",
        "USD", SignConvention.BENEFIT_POSITIVE, "per carrier",
        "mixed: benefit exposure-weighted, cost not",
        AdditivityClass.NET_BENEFIT,
        includes_test_cost=True, includes_qaly_term=False),
    "VOI": QuantityContract(
        "VOI", "value of information", "USD",
        SignConvention.NOT_SIGNED, "unstated", "meta-level",
        AdditivityClass.NOT_ADDITIVE,
        includes_test_cost=False, includes_qaly_term=False),
}

#: Only these may enter a currency headline. A component is already
#: inside a net benefit, so adding it books the same money twice.
HEADLINE_ADMISSIBLE = frozenset(
    n for n, c in CONTRACTS.items()
    if c.additivity.enters_a_currency_headline and c.unit == "USD")


def contract_for(quantity: str) -> QuantityContract | None:
    return CONTRACTS.get(str(quantity))


def is_headline_admissible(quantity: str) -> bool:
    """Unknown quantities are NOT admissible. Failing closed matters
    here: an unregistered name is one nobody has decided the meaning
    of, and admitting it by default is how a construct nobody checked
    reaches a published total."""
    return str(quantity) in HEADLINE_ADMISSIBLE


def may_be_summed(a: str, b: str) -> bool:
    """Two quantities are summable only in the same additivity class."""
    ca, cb = contract_for(a), contract_for(b)
    if ca is None or cb is None:
        return False
    if AdditivityClass.NOT_ADDITIVE in (ca.additivity, cb.additivity):
        return False
    return ca.additivity is cb.additivity and ca.unit == cb.unit


def sign_conflicts(a: str, b: str) -> bool:
    """True when two same-unit quantities carry opposite conventions."""
    ca, cb = contract_for(a), contract_for(b)
    if ca is None or cb is None or ca.unit != cb.unit:
        return False
    signed = {SignConvention.BENEFIT_POSITIVE, SignConvention.COST_POSITIVE}
    return (ca.sign in signed and cb.sign in signed
            and ca.sign is not cb.sign)


def audit() -> dict:
    return {
        "registered": len(CONTRACTS),
        "headline_admissible": sorted(HEADLINE_ADMISSIBLE),
        "components_excluded_from_headline": sorted(
            n for n, c in CONTRACTS.items()
            if c.unit == "USD" and not c.additivity.enters_a_currency_headline),
        "sign_conflicting_usd_pairs": sorted(
            f"{a}|{b}" for a in CONTRACTS for b in CONTRACTS
            if a < b and sign_conflicts(a, b)),
    }
