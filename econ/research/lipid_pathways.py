# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""APOB / familial-hypercholesterolemia lipid management.

This pathway exists to make one point precisely, because it is the point most
likely to inflate a genomics business case: a markedly raised LDL indicates
lipid-lowering therapy WITHOUT any genomic result. Guidelines threshold on
LDL-C. A person with an LDL of 230 mg/dL is treated whether or not anyone
sequenced their APOB.

So the total value of appropriate lipid management here is real, sourceable
and large -- and almost none of it is attributable to sequencing. The
declared `IncrementalInformationRole` is LAB_DECISIVE, which makes
`genomic_incremental_nmb` return None rather than a share of the statin
benefit.

WHAT THE GENOME DOES ADD is not nothing, and it is not this benefit. An FH
diagnosis changes treatment targets, and it makes first-degree relatives
testable -- cascade screening. That is a different economic benefit, in a
different arm, with a different beneficiary, and it belongs under its own
`economic_benefit_id`. Booking it here would be the double count.

TWO PARAMETERS ARE SOURCED and one is not:
  * `statin_rrr_primary` = 0.27 per ~1 mmol/L LDL reduction, published, CTT
    Collaborators (PMID:22607822).
  * `coi_mace` = $85,000 per major adverse cardiac event, derived.
  * the ABSOLUTE 10-year event probability for this person is not sourced
    here. `wellness.bloodwork` carries a PREVENT-style 10-year ASCVD
    calculator, but it needs blood pressure, HDL and eGFR that a genomic
    pathway cannot assume, and using a population average would silently
    replace this person's risk with someone else's.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.lipid_pathways` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.lipid_pathways"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "lipid_pathways", _sys.modules[__name__])

from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from core.genome_phenotype import APOB_LIPID
from econ.qualification.gateway import ContextRequirement, PathwaySpec
from econ.methods.incremental_information import IncrementalInformationRole
from econ.pathways.pathway import EconArm
from econ.qualification.value_mechanism import ValueMechanism

STATIN_RRR_SOURCE = ("econ.params.statin_rrr_primary, tier=published, "
                     "Cholesterol Treatment Trialists' Collaborators, Lancet "
                     "2012 (PMID:22607822)")
MACE_COST_SOURCE = "econ.params.coi_mace, tier=derived"


# ACCESSORS, NOT CONSTANTS. These were `STATIN_RRR = 0.27` and
# `MACE_COST = 85_000.0` — frozen copies of registered parameters, sitting
# next to `_SOURCE` strings that named the very registry keys they had been
# copied out of. Nothing consumed them yet, which is the only reason this was
# not a live defect: the identical pattern in `health_economics.py` DID book
# money, and zeroing `statin_rrr_primary` there left the figure unchanged at
# $3,895.76 because the literal, not the registry, was the value.
#
# Read lazily rather than at import: `econ.params` imports back into this
# package, and a module-level read would freeze the value at import time even
# if the key were correct — reintroducing the bug with extra steps.
def statin_rrr() -> float:
    """Statin relative risk reduction, live from the registry."""
    from econ.parameters import params as _ep
    return float(_ep.value("statin_rrr_primary"))


def mace_cost() -> float:
    """Cost of one major adverse cardiac event, live from the registry."""
    from econ.parameters import params as _ep
    return float(_ep.restated("coi_mace"))

LIPID_BENEFIT_ID = "benefit:lipid:ldl_lowering_management"
"""ONE id for the lipid-lowering decision, whatever prompted it.

Deliberately named for the DECISION, not for the evidence that reached it, so
that an APOB variant, an ApoB measurement and an LDL-C measurement all
collapse onto the same benefit instead of accumulating three.
"""


def apob_lipid_spec() -> PathwaySpec:
    """Lipid-lowering management in an APOB pathogenic-variant carrier.

    `requires_expression=True`: the current lipid phenotype determines
    treatment intensity, so with no lipid panel this is conditional on
    phenotype rather than bookable.
    """
    return PathwaySpec(
        clinical_pathway_id="pathway:apob:lipid_lowering",
        economic_benefit_id=LIPID_BENEFIT_ID,
        mechanism=ValueMechanism.INDIVIDUAL_HEALTH,
        arm=EconArm.INDIVIDUAL_HEALTH,
        owner=PathwayOwner.CLINICAL_VARIANTS,
        clinical_state=ClinicalState.DOMINANT_PATHOGENIC_HET,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.DISEASE_POPULATION_PROXY,
        parameter_set="lipid:statin:absolute_risk_unsourced",
        context_requirement=ContextRequirement(
            description="a current lipid panel establishing the phenotype"),
        phenotype_spec=APOB_LIPID,
        requires_expression=True,
        disease="Familial hypercholesterolemia",
        intervention="LDL-lowering therapy to an FH target",
        comparator="usual-care lipid management",
        # THE DECLARATION THAT MATTERS. Not inferred from whether labs are
        # present -- declared, because a raised LDL is what guidelines act on.
        incremental_role=IncrementalInformationRole.LAB_DECISIVE,
        counterfactual_detection_probability=0.95,
        counterfactual_source=(
            "DECLARED, NOT SOURCED as a measured probability: a lipid panel "
            "is part of routine adult care and an LDL above the treatment "
            "threshold indicates therapy on its own. The figure encodes "
            "'the non-genomic route almost certainly reaches the same "
            "statin decision'. It is not used to compute an incremental "
            "value -- the LAB_DECISIVE role already returns None -- and is "
            "recorded so the reasoning is visible rather than implied."),
        counterfactual_is_sourced=False,
        cost_intervention=None, cost_comparator=None,
        qaly_intervention=None, qaly_comparator=None,
        methodology_authorized=False,
        assumptions=(
            "this person's absolute 10-year event probability is not "
            "sourced, so the total management value is unmodeled here too",
            "cascade screening of relatives is a SEPARATE benefit id in the "
            "reproductive/family arm and is not booked by this pathway",
        ),
        source_ids=("PMID:22607822",),
        notes="The paradigm lab-decisive pathway. Total management value is "
              "real; the genomic incremental share is not this benefit.")
