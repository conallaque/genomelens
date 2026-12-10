# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Replacement-testing value, and the component ledger that stops it being
counted twice.

Sequencing once can remove the need for a later test. That is real money and
it is the cleanest additional layer available, because the avoided cost is a
price rather than a modeled health outcome.

It is also the easiest place to double count, and the mechanism is specific.
Take preemptive CYP2C19. It can plausibly create:

    health value        a better antiplatelet choice, fewer ischemic events
    replacement value   no separate CYP2C19 assay is needed later

Both are legitimate. But if the health pathway's incremental cost already
nets off the reactive assay it displaced, then booking the assay again under
REPLACEMENT_TESTING charges the payer once and credits the genome twice.

So value is decomposed into COMPONENTS with their own ids, and a component id
may appear under exactly one mechanism. `BenefitComponentLedger` enforces it.

WHAT MAY NOT BE CLAIMED. Replacement requires that the existing WGS result
genuinely substitutes for the future test:

  * modalities GenomeLens cannot reliably detect -- structural variants,
    repeat expansions, CYP2D6 copy number. A test cannot be replaced by an
    analysis that would not have found the variant.
  * tests needing a fresh specimen or living cells -- DPD enzyme activity in
    peripheral mononuclear cells is the example the DPWG guideline itself
    names, and no amount of sequence replaces it.
  * functional assays generally.
  * confirmatory clinical-grade testing, which a research pipeline result
    does not remove but in fact requires.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.replacement_testing` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.replacement_testing"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "replacement_testing", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum

from core.trigger_model import (ProbabilityBasis, ProbabilityEstimate,
                                TriggerModel, UNSOURCED)
from econ.qualification.value_mechanism import ValueMechanism


class SubstitutionAdequacy(Enum):
    """Whether the existing WGS result can stand in for the future test."""

    FULL_SUBSTITUTE = "full_substitute"
    """Same analyte, same analytical validity, result reusable indefinitely.
    A germline SNV genotype is the case that qualifies."""

    PARTIAL_SUBSTITUTE = "partial_substitute"
    """Covers some of what the test covers. Books nothing until the covered
    fraction is quantified -- a partial substitute at an unquantified
    fraction is not a substitute."""

    NOT_A_SUBSTITUTE = "not_a_substitute"
    REQUIRES_FRESH_SPECIMEN = "requires_fresh_specimen"
    FUNCTIONAL_ASSAY = "functional_assay"
    CONFIRMATION_STILL_REQUIRED = "confirmation_still_required"
    MODALITY_NOT_DETECTED = "modality_not_detected"

    @property
    def may_claim_replacement(self) -> bool:
        return self is SubstitutionAdequacy.FULL_SUBSTITUTE


@dataclass(frozen=True)
class BenefitComponent:
    """One additive piece of one benefit, owned by exactly one mechanism."""

    component_id: str
    mechanism: ValueMechanism
    amount: float | None
    description: str
    source: str = ""
    is_sourced: bool = False


@dataclass
class BenefitComponentLedger:
    """Every component, with a uniqueness rule over component ids.

    The rule is not "no duplicate rows" -- it is that one component id may
    not be owned by two mechanisms. `avoided_cyp2c19_assay` under both
    PHARMACOGENOMIC and REPLACEMENT_TESTING is the exact error.
    """

    components: list[BenefitComponent] = field(default_factory=list)

    def add(self, c: BenefitComponent) -> None:
        clash = [x for x in self.components
                 if x.component_id == c.component_id
                 and x.mechanism is not c.mechanism]
        if clash:
            raise ValueError(
                f"component {c.component_id!r} is already owned by "
                f"{clash[0].mechanism.value!r}; one component may not be "
                f"claimed under {c.mechanism.value!r} as well -- that is the "
                f"same dollar counted twice")
        self.components.append(c)

    def total_for(self, mechanism: ValueMechanism) -> float:
        return round(sum(c.amount or 0.0 for c in self.components
                         if c.mechanism is mechanism), 2)

    def conflicts(self) -> list[str]:
        seen: dict[str, ValueMechanism] = {}
        out = []
        for c in self.components:
            if c.component_id in seen and seen[c.component_id] is not c.mechanism:
                out.append(c.component_id)
            seen.setdefault(c.component_id, c.mechanism)
        return out


@dataclass(frozen=True)
class ReplacementTestingPathway:
    """One future test that an existing WGS result may remove the need for."""

    pathway_id: str
    avoided_test: str
    gene: str
    adequacy: SubstitutionAdequacy
    adequacy_reason: str

    test_cost: float | None = None
    test_cost_source: str = ""
    test_cost_is_sourced: bool = False

    trigger: TriggerModel | None = None
    """P(the test would have been ordered). Usually the same drug-exposure
    question as the health pathway, so usually unresolved on the same link."""

    order_probability_given_trigger: ProbabilityEstimate = UNSOURCED
    """P(the test is actually ordered | the drug is considered). A guideline
    recommending it is not the same as it happening; this is the real-world
    uptake, and where it is unsourced the result is an UPPER bound."""

    component_id: str = ""
    notes: str = ""

    @property
    def blocked_reason(self) -> str:
        if not self.adequacy.may_claim_replacement:
            return (f"{self.adequacy.value}: {self.adequacy_reason}")
        if not self.test_cost_is_sourced or self.test_cost is None:
            return ("the avoided test's price is not sourced: "
                    + (self.test_cost_source or "no source"))
        if self.trigger is None or self.trigger.trigger_probability is None:
            return ("the probability the test would ever be ordered is "
                    "unresolved: "
                    + ", ".join(self.trigger.unresolved_links
                                if self.trigger else ["no trigger model"]))
        if not self.order_probability_given_trigger.is_usable:
            return ("real-world testing uptake is unsourced, so only an "
                    "upper bound is available")
        return ""

    @property
    def expected_avoided_cost(self) -> float | None:
        """None unless substitutability, price, trigger and uptake all hold."""
        if self.blocked_reason:
            return None
        return self.trigger.expected_present_value(
            self.test_cost * self.order_probability_given_trigger.value)

    @property
    def upper_bound_avoided_cost(self) -> float | None:
        """The figure if uptake were 100%. Reportable, never bookable.

        Separated because assuming every recommended test is actually
        ordered is the optimistic end, and the health mechanism has already
        taken the pessimistic end of the same fact by conceding that standard
        care would have tested.
        """
        if not self.adequacy.may_claim_replacement:
            return None
        if self.test_cost is None or self.trigger is None:
            return None
        return self.trigger.expected_present_value(self.test_cost)


# ── declared pathways ──────────────────────────────────────────────────────
from econ.research.pgx_triggers import (ABACAVIR_TRIGGER, CLOPIDOGREL_TRIGGER,
                               DPYD_TRIGGER, THIOPURINE_TRIGGER)

_NO_PGX_PRICE = (
    "UNSOURCED. No single-gene pharmacogenetic assay price exists in this "
    "repository, and the CMS Clinical Laboratory Fee Schedule publishes its "
    "amounts only in downloadable files rather than on a fetchable page, so "
    "no per-CPT price (81225 CYP2C19, 81335 TPMT, 81346 DPYD, 81381 HLA "
    "class I) could be cited. `econ.params.cost_partner_carrier_panel` "
    "($300, retail carrier panel) is a PANEL price and is not a defensible "
    "stand-in for a single-gene assay.")

CYP2C19_ASSAY = ReplacementTestingPathway(
    "replace:cyp2c19_assay", "CYP2C19 genotyping assay (CPT 81225)",
    "CYP2C19",
    adequacy=SubstitutionAdequacy.FULL_SUBSTITUTE,
    adequacy_reason="Germline SNV genotype at the same star-allele "
                    "positions the assay interrogates; the result does not "
                    "change over time and is reusable indefinitely.",
    test_cost=None, test_cost_source=_NO_PGX_PRICE,
    trigger=CLOPIDOGREL_TRIGGER,
    component_id="component:avoided_cyp2c19_assay",
    notes="The trigger IS resolved here ($0.0232 over 10 years), so this "
          "pathway is blocked only on the assay price -- the single "
          "cheapest parameter to source in this whole tranche.")

DPYD_ASSAY = ReplacementTestingPathway(
    "replace:dpyd_assay", "DPYD genotyping panel (CPT 81346)", "DPYD",
    adequacy=SubstitutionAdequacy.PARTIAL_SUBSTITUTE,
    adequacy_reason="Three of the four CPIC-tested DPYD alleles are "
                    "identity-verified in this repository (rs3918290, "
                    "rs55886062, rs67376798) and HapB3 (rs56038477) is "
                    "identity_unknown. A panel that tests four alleles is "
                    "not replaced by an analysis confident in three, and "
                    "the covered fraction of clinically relevant variation "
                    "is not quantified.",
    test_cost=None, test_cost_source=_NO_PGX_PRICE,
    trigger=DPYD_TRIGGER,
    component_id="component:avoided_dpyd_assay")

DPD_ENZYME_ASSAY = ReplacementTestingPathway(
    "replace:dpd_enzyme_activity", "DPD enzyme activity (phenotyping)",
    "DPYD",
    adequacy=SubstitutionAdequacy.REQUIRES_FRESH_SPECIMEN,
    adequacy_reason="The DPWG guideline directs clinicians to 'determine "
                    "the residual DPD activity in mononuclear cells from "
                    "peripheral blood' for genotypes it cannot resolve, and "
                    "states that two situations 'can only be distinguished "
                    "by determining the enzyme activity (phenotyping)'. A "
                    "sequence cannot replace a functional assay on living "
                    "cells -- and the guideline invokes it precisely where "
                    "the genotype is insufficient.",
    test_cost=None, test_cost_source=_NO_PGX_PRICE,
    trigger=DPYD_TRIGGER,
    component_id="component:avoided_dpd_enzyme_assay")

HLA_B_TYPING = ReplacementTestingPathway(
    "replace:hla_b_5701_typing", "HLA-B*57:01 typing (CPT 81381)",
    "HLA-B",
    adequacy=SubstitutionAdequacy.MODALITY_NOT_DETECTED,
    adequacy_reason="This pipeline reaches HLA-B*57:01 by TAG PROXY, not by "
                    "direct typing, and `core.hla_state` records the tag "
                    "disagreement between routes (rs763035 vs rs2395029). A "
                    "tag-proxy call is identity-blocked for value, so it "
                    "cannot substitute for the typing the FDA label "
                    "requires before abacavir.",
    test_cost=None, test_cost_source=_NO_PGX_PRICE,
    trigger=ABACAVIR_TRIGGER,
    component_id="component:avoided_hla_b_typing",
    notes="The sharpest case in the tranche: a triggered payoff that can "
          "claim neither the health value (standard care screens before "
          "abacavir) nor the replacement value (a tag proxy is not a typing "
          "result).")

THIOPURINE_ASSAY = ReplacementTestingPathway(
    "replace:tpmt_nudt15_assay", "TPMT/NUDT15 genotyping (CPT 81335)",
    "TPMT/NUDT15",
    adequacy=SubstitutionAdequacy.FULL_SUBSTITUTE,
    adequacy_reason="Germline SNV genotypes at the tested positions; "
                    "reusable indefinitely.",
    test_cost=None, test_cost_source=_NO_PGX_PRICE,
    trigger=THIOPURINE_TRIGGER,
    component_id="component:avoided_thiopurine_assay")

REPLACEMENT_PATHWAYS = {p.pathway_id: p for p in (
    CYP2C19_ASSAY, DPYD_ASSAY, DPD_ENZYME_ASSAY, HLA_B_TYPING,
    THIOPURINE_ASSAY)}
