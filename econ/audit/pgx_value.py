# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic value of a pharmacogenomic result, through the economic gateway.

Layer: L2 economics, not on the production path (tests only), so it sits in `econ/audit/` beside
`eligibility_surfaces`, which lists it as WRAPPER_ONLY. Moved from `pgx/state.py` (restructure Phase 6): it asks
`econ.gateway`, so it belongs in the economics layer, and `pgx` no longer imports `econ`.
"""
from __future__ import annotations

from pgx.state import PGX_CAPABILITY, MedicationContext, resolve_pgx_state


def resolve_pgx_value(gene: str, phenotype: str,
                      context: MedicationContext | None = None) -> dict:
    """WRAPPER ONLY. Delegates to `econ.gateway.resolve_economic_pathway`.

    This used to be an independent eligibility surface, and that was the
    defect: a modality with its own eligibility logic gets its own loopholes.
    The small-variant route enforces identity BEFORE actionability, and
    nothing here stopped the reverse order from pricing a finding whose
    identity was in conflict -- which is exactly the state DPYD was in.

    Kept as a wrapper because callers exist and its return shape is useful.
    It now computes nothing: the gateway decides, and this translates.
    """
    from core.clinical_state import PathwayOwner
    from core.use_context import (ClinicalUseContext, MedicationExposure,
                                  Tristate)
    from econ.qualification.gateway import resolve_economic_pathway
    from econ.pathways.pgx.pgx_pathways import PATHWAYS_BY_GENE, is_actionable_phenotype, spec_for
    from econ.qualification.value_mechanism import MechanismStatus, ValueMechanism

    pathways = PATHWAYS_BY_GENE.get(gene, ())
    cap = PGX_CAPABILITY.get(gene)
    if not pathways:
        return {"mechanism": ValueMechanism.PHARMACOGENOMIC.value,
                "economic_benefit_id": f"benefit:pgx:{gene}",
                "status": MechanismStatus.NOT_ASSESSED.value,
                "eligible": False,
                "reason": (f"no declared drug-gene pathway for {gene}; a "
                           f"pharmacogenomic result with no named medication "
                           f"and no alternative action is not a pathway"),
                "capability": cap.detection.value if cap else "unsupported",
                "delegated_to": "econ.gateway"}

    pathway = next((p for p in pathways
                    if is_actionable_phenotype(p, phenotype)), None)
    if pathway is None:
        return {"mechanism": ValueMechanism.PHARMACOGENOMIC.value,
                "economic_benefit_id": pathways[0].economic_benefit_id,
                "status": MechanismStatus.NOT_ASSESSED.value,
                "eligible": False,
                "reason": (f"phenotype {phenotype!r} is not an actionable "
                           f"phenotype for {gene}"),
                "capability": cap.detection.value if cap else "unsupported",
                "delegated_to": "econ.gateway"}

    finding = resolve_pgx_state(gene, phenotype=phenotype).finding
    use_ctx = ClinicalUseContext()
    if context is not None and context.drug:
        use_ctx = ClinicalUseContext(medications=(MedicationExposure(
            drug=context.drug,
            current=(Tristate.YES if context.currently_prescribed
                     else Tristate.UNKNOWN),
            contemplated=(Tristate.YES if context.prescription_anticipated
                          else Tristate.UNKNOWN),
            indication=context.indication, source=context.source),))

    r = resolve_economic_pathway(finding, spec_for(pathway),
                                 context=use_ctx,
                                 evaluating_route=PathwayOwner.PGX)
    return {"mechanism": r.value_mechanism.value,
            "economic_benefit_id": r.economic_benefit_id,
            "status": r.mechanism_status.value,
            "econ_status": r.eligibility_status.value,
            "eligible": r.carries_present_value,
            "conditional": r.realization.is_conditional,
            "realization": r.realization.value,
            "reason": r.exclusion_reason,
            "drug": pathway.drug,
            "capability": r.capability_detection,
            "diplotype_inferred": bool(cap and cap.diplotype_is_inferred),
            "value_if_triggered": (r.conditional.value_if_triggered
                                   if r.conditional else None),
            "present_value_nmb": r.present_value_nmb,
            "delegated_to": "econ.gateway"}
