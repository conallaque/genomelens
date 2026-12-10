# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Who actually caused the management change: the genome, or the blood test?

This is the layer that stops GenomeLens from claiming a treatment benefit that
ordinary bloodwork would have produced on its own.

The failure mode is specific and easy to walk into. A person has a ferritin of
1,400 ng/mL and a transferrin saturation of 78%. They are a C282Y homozygote.
Iron-overload management follows, complications are avoided, and the health
economics are genuinely good. It is tempting to book that whole benefit
against the genome. But a ferritin of 1,400 with a saturation of 78% triggers
an iron-overload workup on its own -- including HFE genotyping -- in any
competent clinical pathway. The genome arrived at a destination the labs were
already driving to. Its incremental contribution is the part that would not
have happened otherwise, which here is small.

The mirror case is where the value is real. A 30-year-old C282Y homozygote
with a completely normal ferritin has nothing for a blood test to find,
because there is nothing there yet. The genome buys surveillance that starts
decades before any lab would flag, and the incremental value of that is the
whole of it.

So: total pathway value and incremental genomic value are different
quantities, they are computed separately, and they are never summed.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.incremental_information` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.incremental_information"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "incremental_information", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class IncrementalInformationRole(Enum):
    """What the genomic information contributed, over the realistic
    non-genomic alternative.

    DECLARED PER PATHWAY, never inferred at resolution time. Inferring it
    from "were labs present" gets the markedly-abnormal-ferritin case exactly
    backwards: labs being present would score JOINTLY_REQUIRED when the truth
    is LAB_DECISIVE.
    """

    GENOME_DECISIVE = "genome_decisive"
    """The genomic result changes management and no routine lab would have.
    A PGx star allele before a first dose is the clean case: nothing in a
    metabolic panel identifies a CYP2C19 poor metabolizer."""

    LAB_DECISIVE = "lab_decisive"
    """The laboratory result determines management on its own; the genome
    refines mechanism or prognosis without changing what is done. Carries NO
    incremental genomic value."""

    JOINTLY_REQUIRED = "jointly_required"
    """Neither alone changes management. Genotype plus biochemical
    confirmation is the indication -- this is where confirmed HFE iron
    overload sits."""

    GENOME_MODIFIES_RISK = "genome_modifies_risk"
    """The genome moves risk enough to change intensity or timing of a
    decision the labs already prompted -- earlier statin initiation, a
    tighter LDL target. Partial incremental value at best, and it must be
    modeled as the delta, not the whole treatment benefit."""

    LAB_CONFIRMS_EXPRESSION = "lab_confirms_expression"
    """The genome identified the pathway; the lab established it is
    expressing now. The genome is why anyone looked."""

    REDUNDANT_INFORMATION = "redundant_information"
    """The genomic result adds nothing management-relevant beyond the labs.
    Carries no incremental value."""

    @property
    def carries_incremental_genomic_value(self) -> bool:
        """Whether ANY value may be attributed to the genome.

        LAB_DECISIVE and REDUNDANT_INFORMATION return False, and the
        attribution function then returns None rather than zero -- because
        'the genome added nothing here' and 'we have not worked out what the
        genome added' are different statements and must not print the same.
        """
        return self not in (IncrementalInformationRole.LAB_DECISIVE,
                            IncrementalInformationRole.REDUNDANT_INFORMATION)

    @property
    def requires_phenotype(self) -> bool:
        return self in (IncrementalInformationRole.JOINTLY_REQUIRED,
                        IncrementalInformationRole.LAB_CONFIRMS_EXPRESSION,
                        IncrementalInformationRole.LAB_DECISIVE)


@dataclass(frozen=True)
class AttributionFactor:
    """One reason the genome's share is less than the whole."""

    name: str
    value: float
    source: str
    is_sourced: bool = False

    def __post_init__(self):
        if not 0.0 <= self.value <= 1.0:
            raise ValueError(f"{self.name}: attribution share must be a "
                             f"fraction, got {self.value}")


@dataclass(frozen=True)
class IncrementalAttribution:
    """Total management value, and the part attributable to the genome."""

    role: IncrementalInformationRole
    total_pathway_nmb: float | None
    """Value of doing the right thing, however it was discovered."""

    counterfactual_detection_probability: float | None = None
    """Probability the non-genomic pathway would have got there anyway. The
    genome's share is what is left over. None means unquantified -- which
    makes the incremental figure unresolved rather than equal to the total."""

    counterfactual_source: str = ""
    counterfactual_is_sourced: bool = False
    lead_time_years: float | None = None
    factors: tuple[AttributionFactor, ...] = ()
    notes: str = ""

    @property
    def genomic_incremental_nmb(self) -> float | None:
        """The only figure attributable to sequencing.

        None -- never zero, never the total -- whenever the counterfactual is
        unquantified. An unquantified counterfactual is the single most
        effective way to overstate the value of a genome: assume the labs
        would never have found it and the genome gets credit for everything.
        """
        if not self.role.carries_incremental_genomic_value:
            return None
        if self.total_pathway_nmb is None:
            return None
        p = self.counterfactual_detection_probability
        if p is None or not self.counterfactual_is_sourced:
            return None
        share = 1.0 - p
        for f in self.factors:
            share *= f.value
        return round(self.total_pathway_nmb * share, 2)

    @property
    def is_resolved(self) -> bool:
        return self.genomic_incremental_nmb is not None

    @property
    def unresolved_reason(self) -> str:
        if not self.role.carries_incremental_genomic_value:
            return (f"role is {self.role.value}: the laboratory result "
                    f"determines management, so no value is attributed to "
                    f"the genome")
        if self.total_pathway_nmb is None:
            return "the total pathway value is itself unmodeled"
        if self.counterfactual_detection_probability is None:
            return ("the probability that the non-genomic pathway would have "
                    "detected this anyway is unquantified")
        if not self.counterfactual_is_sourced:
            return (f"the counterfactual detection probability "
                    f"({self.counterfactual_detection_probability}) is not "
                    f"sourced: {self.counterfactual_source or 'no source'}")
        return ""

    def as_dict(self) -> dict:
        return {
            "role": self.role.value,
            "total_pathway_nmb": self.total_pathway_nmb,
            "genomic_incremental_nmb": self.genomic_incremental_nmb,
            "incremental_resolved": self.is_resolved,
            "unresolved_reason": self.unresolved_reason,
            "counterfactual_detection_probability":
                self.counterfactual_detection_probability,
            "counterfactual_source": self.counterfactual_source,
            "lead_time_years": self.lead_time_years,
            "factors": [{"name": f.name, "value": f.value,
                         "source": f.source, "is_sourced": f.is_sourced}
                        for f in self.factors],
            "notes": self.notes,
        }


def attribution_totals(items: list[IncrementalAttribution]) -> dict:
    """Separate totals. There is deliberately no combined key.

    A single number containing both total management value and incremental
    genomic value would be meaningless, and any report that prints one
    invites exactly the conflation this module exists to prevent.
    """
    total = sum(a.total_pathway_nmb or 0.0 for a in items)
    inc = [a.genomic_incremental_nmb for a in items
           if a.genomic_incremental_nmb is not None]
    return {
        "total_management_nmb": round(total, 2),
        "n_total_modeled": sum(1 for a in items
                               if a.total_pathway_nmb is not None),
        "genomic_incremental_nmb": round(sum(inc), 2) if inc else None,
        "n_incremental_resolved": len(inc),
        "n_incremental_unresolved": sum(1 for a in items if not a.is_resolved),
        "unresolved_reasons": sorted({a.unresolved_reason for a in items
                                      if a.unresolved_reason}),
    }
