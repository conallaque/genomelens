# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Attribution, with REFUTED meaning something precise and narrow.

THREE STATES, AND THE THIRD IS THE ONE THAT NEEDS DISCIPLINE.

    ESTABLISHED    the incremental change is attributable to the genome
                   against a named counterfactual
    UNESTABLISHED  nobody has shown it either way
    REFUTED        the required incremental causal chain FOR THIS
                   SPECIFIC ECONOMIC ATTRIBUTION has been shown to be
                   structurally absent or zero under the supported model

WHAT REFUTED DOES NOT MEAN: that the gene has no economic relevance.
That conflation is easy to make and expensive. A first attempt at this
encoded three lipid-disorder genes as refused AT THE GENE LEVEL because
a risk-equation attribution chain is structurally void. The chain that
is void is the one running from a genomic finding through a risk
equation to a treatment threshold. It says nothing about whether those
same genes support a diagnosis, cascade screening of relatives, or a
treatment-intensity decision -- all of which are different economic
questions with different comparators.

So attribution is keyed on the PATHWAY, never on the gene. One gene can
carry a refuted attribution on one pathway and an open or established
one on another, and encoding it at the gene level silently suppresses
the others.

REFUTED IS A TERMINAL, EVIDENCED STATE, not a gap. It routes to a
refusal with a named reason. It does NOT erase the comparator evidence,
the clinical relevance, or the management pathway attached to the row:
those remain true and remain reported. What is zero is the INCREMENT
attributable to knowing the genotype.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.attribution_status` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.attribution_status"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "attribution_status", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class AttributionStatus(str, Enum):
    ESTABLISHED = "ESTABLISHED"
    UNESTABLISHED = "UNESTABLISHED"
    REFUTED = "REFUTED"
    NOT_APPLICABLE = "NOT_APPLICABLE"

    @property
    def is_terminal(self) -> bool:
        """REFUTED is as finished as ESTABLISHED. Only UNESTABLISHED is
        an open question."""
        return self is not AttributionStatus.UNESTABLISHED

    @property
    def permits_a_value(self) -> bool:
        return self is AttributionStatus.ESTABLISHED


@dataclass(frozen=True)
class AttributionVerdict:
    economic_pathway_id: str
    status: AttributionStatus
    reason_code: str
    reason: str
    preserves: tuple[str, ...] = ()
    """Evidence that remains true despite a refuted increment."""


#: KEYED ON THE ECONOMIC PATHWAY. A gene appearing in several pathways
#: gets a verdict per pathway, so a refusal on one cannot suppress
#: another.
REFUTED_PATHWAYS: dict[str, AttributionVerdict] = {
    "benefit:prevent:ascvd_primary_prevention": AttributionVerdict(
        "benefit:prevent:ascvd_primary_prevention",
        AttributionStatus.REFUTED,
        "STRUCTURALLY_ZERO_INCREMENTAL_ATTRIBUTION",
        "The risk equation's predictor list is closed and contains no "
        "genetic term, so a genomic finding cannot reclassify risk "
        "within it. The threshold link fails independently: a risk "
        "enhancer favors initiation within a band rather than moving a "
        "numeric threshold.",
        preserves=(
            "the risk equation itself is verified",
            "the clinical pathway and its management are real",
            "a genomic finding may still support OTHER pathways for the "
            "same genes, including diagnosis, cascade screening of "
            "relatives, and treatment-intensity decisions",
        )),
}


def verdict_for(economic_pathway_id: str) -> AttributionVerdict | None:
    """Pathway-specific. A gene is never consulted."""
    return REFUTED_PATHWAYS.get(str(economic_pathway_id or ""))


def is_refuted(economic_pathway_id: str) -> bool:
    v = verdict_for(economic_pathway_id)
    return bool(v and v.status is AttributionStatus.REFUTED)


def pathways_a_refusal_must_not_suppress(gene: str) -> tuple[str, ...]:
    """Other pathways the same gene may legitimately support.

    Exists so the over-broad refusal is hard to reintroduce: anything
    listed here must survive a refusal elsewhere.
    """
    gene = str(gene).upper()
    if gene in {"LDLR", "APOB", "PCSK9"}:
        return (f"benefit:monogenic:{gene.lower()}",)
    return ()
