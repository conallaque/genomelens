# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Non-pharmacogenomic pathways, built one at a time and only when complete.

The bar, from the governing brief: identity, clinical state, intervention,
effect estimate and cost/QALY parameters must ALL be defensible. Applied
honestly, that bar currently admits exactly one candidate, and it is not the
one with the largest disease cost.

WHY HFE C282Y HOMOZYGOSITY WAS CHOSEN. Ranked against the alternatives on
what is actually available in this repository rather than on disease burden:

    pathway     identity   clinical state   intervention   effect    cost/QALY
    HFE C282Y   VERIFIED   affected         phlebotomy     partial   BOTH present
    FMF         VERIFIED   affected         colchicine     none      NONE
    Wilson      conflict   affected         chelation      none      NONE
    Sickle      VERIFIED   affected         hydroxyurea    none      NONE
    CF          VERIFIED   affected         modulators     none      burden only
    SV/CNV      partial    n/a              existing       n/a       n/a

FMF has the best identity-to-actionability ratio in the panel and no
cost-of-illness parameter at all, so it cannot be built without inventing
one. Cystic fibrosis has the largest curated figure ($300,000) and that figure
is disease BURDEN, not the value of information. HFE is the only pathway where
both a cost and a QALY decrement exist with named sources.

WHAT CHANGED TO MAKE IT ELIGIBLE. Not a new anchor -- a genotype-specific
PENETRANCE. The previous chain was:

    0.20 x 0.30 x 0.65 x $40,000 = $1,560

where 0.20 was `baseline_event_probability`, a generic event probability
standing in for C282Y penetrance. `pgx/interactions.py` states in its own
prose that 25-60% of C282Y homozygotes develop iron-overload symptoms, so the
generic 0.20 was both wrong and unnecessary. Using the CONSERVATIVE end of
that range makes the probability term genotype-specific and the pathway
`STATE_SPECIFIC` rather than a disease-population proxy.

TWO FACTORS REMAIN WEAKER THAN THE OTHER TWO, and are flagged rather than
buried:

  * `actionable_rrr` = 0.30 is tier=assumption and generic. No
    hemochromatosis-specific treatment-effect estimate exists in this
    repository, so the effect term is the one factor that is still not
    condition-specific.
  * `adherence_screening` = 0.65 is sourced to Sabatino et al. on BREAST,
    CERVICAL AND COLORECTAL cancer screening uptake. Borrowing a cancer
    screening adherence rate for ferritin surveillance is a cross-domain
    assumption.

So three of four factors are now genotype- or condition-specific, against one
of four before. That is an improvement and it is not completeness.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.mendelian_pathways` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.mendelian_pathways"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "mendelian_pathways", _sys.modules[__name__])

from dataclasses import dataclass

from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from econ.qualification.gateway import ContextRequirement, PathwaySpec
from econ.pathways.pathway import EconArm
from econ.qualification.value_mechanism import ValueMechanism

# C282Y homozygote penetrance for clinical iron overload. The CONSERVATIVE end
# of the range this repository already states. Using the midpoint or upper
# bound would raise the resulting figure, so the low end is deliberate.
C282Y_PENETRANCE = 0.25
C282Y_PENETRANCE_RANGE = (0.25, 0.60)
C282Y_PENETRANCE_SOURCE = (
    "pgx/interactions.py states '~25-60% of homozygotes develop iron "
    "overload symptoms; men more often than women'; the conservative bound "
    "is used")


@dataclass(frozen=True)
class MendelianPathway:
    """One affected-state pathway with its chain stated end to end."""

    key: str
    gene: str
    condition: str
    clinical_state: ClinicalState
    intervention: str
    comparator: str
    avoided_event: str

    penetrance: float
    penetrance_source: str
    relative_risk_reduction: float
    rrr_source: str
    adherence: float
    adherence_source: str
    act_cost: float
    act_cost_source: str
    event_cost: float
    event_cost_source: str
    qaly_loss_per_event: float
    qaly_source: str

    owner: PathwayOwner
    guideline: str
    parameter_fit: ParameterFit = ParameterFit.STATE_SPECIFIC
    weaker_factors: tuple[str, ...] = ()
    note: str = ""

    @property
    def effective_reduction(self) -> float:
        """Risk reduction actually realized, after adherence."""
        return self.relative_risk_reduction * self.adherence

    @property
    def cost_comparator(self) -> float:
        return self.penetrance * self.event_cost

    @property
    def cost_intervention(self) -> float:
        residual = ((1.0 - self.effective_reduction) * self.penetrance
                    * self.event_cost)
        return self.act_cost + residual

    @property
    def qaly_comparator(self) -> float:
        return -(self.penetrance * self.qaly_loss_per_event)

    @property
    def qaly_intervention(self) -> float:
        return -((1.0 - self.effective_reduction) * self.penetrance
                 * self.qaly_loss_per_event)

    @property
    def economic_benefit_id(self) -> str:
        return f"benefit:{self.key}"

    @property
    def clinical_pathway_id(self) -> str:
        return f"pathway:{self.gene.lower()}:{self.key}"


HFE_C282Y_HOMOZYGOUS = MendelianPathway(
    key="hfe_hh1_management",
    gene="HFE", condition="Hereditary Hemochromatosis (HH, type 1)",
    clinical_state=ClinicalState.RECESSIVE_AFFECTED,
    intervention="ferritin and transferrin-saturation surveillance, with "
                 "therapeutic phlebotomy when iron indices are raised",
    comparator="no genotype-directed iron surveillance",
    avoided_event="iron-overload organ damage (hepatic, cardiac, endocrine, "
                  "articular)",
    penetrance=C282Y_PENETRANCE,
    penetrance_source=C282Y_PENETRANCE_SOURCE,
    relative_risk_reduction=0.30,
    rrr_source="econ.params.actionable_rrr, tier=assumption -- GENERIC, and "
               "the weakest link in this chain",
    adherence=0.65,
    adherence_source="econ.params.adherence_screening, sourced to Sabatino "
                     "et al. on breast/cervical/colorectal cancer screening "
                     "uptake -- a CROSS-DOMAIN borrow",
    act_cost=200.0,
    act_cost_source="econ.health_economics.CARRIER_ECONOMICS cost_affected",
    event_cost=40_000.0,
    event_cost_source="econ.params.coi_iron_overload, tier=derived, Adams PC "
                      "et al. -- hemochromatosis and iron-overload screening",
    qaly_loss_per_event=1.0,
    qaly_source="econ.params.qaly_loss_iron_overload, tier=derived, Sullivan "
                "PW & Ghushchyan V -- EQ-5D index scores for chronic "
                "conditions",
    owner=PathwayOwner.CARRIER,
    guideline="GeneReviews HFE-associated hereditary hemochromatosis; AASLD "
              "guidance",
    weaker_factors=(
        "relative_risk_reduction 0.30 is generic (tier=assumption); no "
        "hemochromatosis-specific treatment-effect estimate exists here",
        "adherence 0.65 is borrowed from cancer-screening uptake",
    ),
    note="SUPERSEDED by econ.hfe_iron_pathways, which separates biochemical "
         "from clinical penetrance and returns no point estimate because "
         "neither is sourced. This pathway is retained for the reconciliation "
         "record -- it is the $6,625 figure -- and shares its "
         "economic_benefit_id with the replacement arms so the two can never "
         "both book. Unconditional rather than conditional: a C282Y "
         "homozygote is "
         "actionable now -- iron indices can be measured today -- so there "
         "is no future trigger to wait for. Contrast the PGx pathways, whose "
         "value is contingent on a prescribing decision.")

MENDELIAN_PATHWAYS: tuple[MendelianPathway, ...] = (HFE_C282Y_HOMOZYGOUS,)


def spec_for(pathway: MendelianPathway) -> PathwaySpec:
    return PathwaySpec(
        clinical_pathway_id=pathway.clinical_pathway_id,
        economic_benefit_id=pathway.economic_benefit_id,
        mechanism=ValueMechanism.INDIVIDUAL_HEALTH,
        arm=EconArm.INDIVIDUAL_HEALTH,
        owner=pathway.owner,
        clinical_state=pathway.clinical_state,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=pathway.parameter_fit,
        parameter_set=f"mendelian:{pathway.key}",
        context_requirement=ContextRequirement(
            description="none: the surveillance is available immediately"),
        disease=pathway.condition,
        intervention=pathway.intervention,
        comparator=pathway.comparator,
        target_population=f"{pathway.gene} {pathway.clinical_state.value}",
        cost_intervention=pathway.cost_intervention,
        cost_comparator=pathway.cost_comparator,
        qaly_intervention=pathway.qaly_intervention,
        qaly_comparator=pathway.qaly_comparator,
        baseline_event_probability=pathway.penetrance,
        relative_effect=pathway.relative_risk_reduction,
        adherence=pathway.adherence,
        source_ids=(pathway.event_cost_source, pathway.qaly_source,
                    pathway.penetrance_source, pathway.guideline),
        assumptions=(
            f"penetrance {pathway.penetrance} is the conservative bound of "
            f"the {C282Y_PENETRANCE_RANGE[0]}-{C282Y_PENETRANCE_RANGE[1]} "
            f"range stated in this repository",
        ) + pathway.weaker_factors,
        notes=pathway.note)


def decomposition(pathway: MendelianPathway) -> dict:
    """Every term, so the resulting figure can be checked by hand."""
    from econ.pathways.pathway import (DEFAULT_WTP_PER_QALY, incremental_cost,
                              incremental_qaly, net_monetary_benefit)
    ic = incremental_cost(pathway.cost_intervention, pathway.cost_comparator)
    iq = incremental_qaly(pathway.qaly_intervention, pathway.qaly_comparator)
    return {
        "penetrance": pathway.penetrance,
        "rrr": pathway.relative_risk_reduction,
        "adherence": pathway.adherence,
        "effective_reduction": round(pathway.effective_reduction, 4),
        "cost_comparator": round(pathway.cost_comparator, 2),
        "cost_intervention": round(pathway.cost_intervention, 2),
        "incremental_cost": round(ic, 2),
        "incremental_qaly": round(iq, 5),
        "qaly_monetized": round(iq * DEFAULT_WTP_PER_QALY, 2),
        "net_cost_saving": round(-ic, 2),
        "nmb": round(net_monetary_benefit(iq, ic, DEFAULT_WTP_PER_QALY), 2),
        "wtp": DEFAULT_WTP_PER_QALY,
    }
