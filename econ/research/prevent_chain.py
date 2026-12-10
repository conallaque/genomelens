# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""From a risk percentage to a dollar, one link at a time, each attributed.

WHY A CHAIN OBJECT AND NOT A FORMULA. The PREVENT economics were three
multiplications on one line:

    avoided = p * _MACE_COST * _STATIN_RRR
    qaly    = p * _MACE_QALY * _STATIN_RRR

Read quickly that looks like arithmetic. It is actually six claims stacked
on top of each other, and four of them are not about PREVENT at all:

  * that a 10-year risk estimate identifies who is eligible to treat;
  * that a trial's average relative risk reduction applies at THIS person's
    risk level;
  * that the averted event's cost is INCREMENTAL rather than total;
  * that the QALY loss is stated over a horizon matching the risk window.

Verifying the risk equation would establish none of those. That is the
distinction this module exists to make structural: a chain where every link
carries its own provenance, evidence status and uncertainty, and where the
WEAKEST link decides what the endpoint is worth — so a perfect risk
equation bolted to an assumption-tier treatment effect yields an
assumption-tier dollar, visibly.

Nothing here re-enables PREVENT monetization. `econ/health_economics.py`
withholds it at source while the coefficients are unverifiable; this module
describes what the chain WOULD be, and reports honestly that its first link
is UNRESOLVED.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.prevent_chain` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.prevent_chain"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "prevent_chain", _sys.modules[__name__])

from dataclasses import dataclass, field

from econ.qualification.result_qualification import (QualifiedInput, QualifiedResult,
                                       ResultQualification, qualify, refused)

# ── the links, in order ──────────────────────────────────────────────────
RISK_EQUATION = "risk_equation"
RISK_RECLASSIFICATION = "risk_reclassification"
INTERVENTION_ELIGIBILITY = "intervention_eligibility"
TREATMENT_EFFECT = "treatment_effect"
ABSOLUTE_RISK_REDUCTION = "absolute_risk_reduction"
QALY_EFFECT = "qaly_effect"
COST_EFFECT = "cost_effect"
NMB = "net_monetary_benefit"

CHAIN = (RISK_EQUATION, RISK_RECLASSIFICATION, INTERVENTION_ELIGIBILITY,
         TREATMENT_EFFECT, ABSOLUTE_RISK_REDUCTION, QALY_EFFECT,
         COST_EFFECT, NMB)


@dataclass(frozen=True)
class ChainLink:
    """One transition, and what licenses it."""

    name: str
    description: str
    inputs: tuple[QualifiedInput, ...] = ()
    assumption: str = ""
    """The claim this link makes that is NOT inherited from the link
    before it. Naming it is the point: these are what a verified risk
    equation leaves untouched."""

    uncertainty: str = ""
    blocked_reason: str = ""

    @property
    def result(self) -> QualifiedResult:
        if self.blocked_reason:
            return refused(self.name, self.blocked_reason)
        return qualify(self.name, 1.0, self.inputs)

    @property
    def qualification(self) -> ResultQualification:
        return self.result.qualification

    def as_dict(self) -> dict:
        return {"link": self.name, "description": self.description,
                "qualification": self.qualification.value,
                "assumption": self.assumption,
                "uncertainty": self.uncertainty,
                "blocked_reason": self.blocked_reason,
                "inputs": [i.as_dict() for i in self.inputs]}


@dataclass(frozen=True)
class ProvenanceChain:
    """A whole risk-to-dollar chain, qualified by its weakest link."""

    pathway_id: str
    links: tuple[ChainLink, ...] = ()

    @property
    def weakest(self) -> ChainLink | None:
        if not self.links:
            return None
        return min(self.links, key=lambda l: l.qualification.rank)

    @property
    def endpoint_qualification(self) -> ResultQualification:
        """A chain is worth its weakest link, never its best.

        The failure this prevents: a published risk equation and a
        published cost quoted together as though the product inherited
        both, when an assumption-tier eligibility rule sits between them.
        """
        w = self.weakest
        return (ResultQualification.UNRESOLVED if w is None
                else w.qualification)

    @property
    def bookable(self) -> bool:
        return self.endpoint_qualification.is_bookable

    @property
    def unverified_links(self) -> tuple[str, ...]:
        return tuple(l.name for l in self.links if not
                     l.qualification.is_bookable)

    def as_dict(self) -> dict:
        w = self.weakest
        return {"pathway_id": self.pathway_id,
                "endpoint_qualification": self.endpoint_qualification.value,
                "bookable": self.bookable,
                "weakest_link": w.name if w else None,
                "unverified_links": list(self.unverified_links),
                "links": [l.as_dict() for l in self.links],
                "rule": ("A chain is worth its weakest link. Verifying the "
                         "risk equation does not license the transitions "
                         "hanging off it — each carries its own claim.")}


# ── the PREVENT chain as it actually stands ─────────────────────────────

def _registered(name: str, key: str) -> QualifiedInput:
    """An input read from the parameter registry, tier and all."""
    from econ.parameters import params as ep
    entry = next((e for e in ep._REGISTRY
                  if getattr(e, "key", None) == key), None)
    tier = getattr(entry, "tier", "missing") if entry else "missing"
    src = getattr(entry, "src", "") or getattr(entry, "source", "")
    return QualifiedInput(name, tier, src, transportable=None)


def prevent_chain() -> ProvenanceChain:
    """The PREVENT risk-to-dollar chain, with every link's status measured.

    Link 1 used to be the blocker and no longer is: the 40 coefficients
    were verified against Khan et al.'s own supplemental Table S12.A, and
    the transformation chain reproduces the worked example in Supplemental
    Appendix 4 exactly (docs/evidence/PREVENT-PRIMARY-SOURCE.md).

    That changed the weakest link and nothing else. Three links downstream
    were already unverified for reasons that had nothing to do with the
    equation, which is exactly what stating them separately was for — had
    they been collapsed into "blocked upstream", verifying the risk model
    would have appeared to unblock the dollars. It does not.
    """
    return ProvenanceChain("pathway:prevent:ascvd_primary_prevention", (
        ChainLink(
            RISK_EQUATION,
            "40 AHA PREVENT 2023 coefficients -> a 10-year ASCVD "
            "probability",
            inputs=(QualifiedInput(
                "prevent_ascvd_coefficients", "published",
                "Khan SS et al. Circulation 2024;149:430-449, Supplemental "
                "Table S12.A; 40/40 verified by exact float equality, and "
                "the Supplemental Appendix 4 worked example reproduced to "
                "every printed digit",
                transportable=True),),
            assumption=(
                "that the derivation cohort applies to this patient. The "
                "equation is verified, not universal: it was fitted on "
                "adults aged 30-79 with TC 130-320, HDL-C 20-100 and SBP "
                "90-200, and this repository enforces only the age bound, "
                "only at the call site"),
            uncertainty=(
                "the published coefficients are fixed constants and "
                "correctly excluded from PSA; no published standard errors "
                "were retrieved, so coefficient uncertainty is not "
                "propagated at all")),
        ChainLink(
            RISK_RECLASSIFICATION,
            "does this estimate move anyone across a decision threshold "
            "they were not already on the right side of?",
            inputs=(QualifiedInput("reclassification_yield", "missing"),),
            assumption="that a changed percentage changes a decision",
            uncertainty="unquantified: no reclassification analysis exists "
                        "in this repository"),
        ChainLink(
            INTERVENTION_ELIGIBILITY,
            "risk >= threshold -> statin offered",
            inputs=(QualifiedInput("ascvd_threshold_7_5pct", "missing"),),
            assumption=(
                "that the 7.5% cut is being used as a TREATMENT threshold. "
                "It was also used as a CONFIDENCE label, which does not "
                "follow: a higher-risk patient's estimate is not more "
                "trustworthy than a lower-risk patient's"),
            uncertainty="threshold is a guideline choice, not an estimate"),
        ChainLink(
            TREATMENT_EFFECT,
            "statin relative risk reduction",
            inputs=(_registered("statin_rrr_primary", "statin_rrr_primary"),),
            assumption=(
                "that a cohort-average RRR applies AT THIS RISK LEVEL. A "
                "trial average is not a conditional effect"),
            uncertainty="registered; interval not carried into this chain"),
        ChainLink(
            ABSOLUTE_RISK_REDUCTION,
            "risk x RRR -> events averted",
            assumption=(
                "that relative and absolute scales compose, i.e. no effect "
                "modification by baseline risk"),
            inputs=(QualifiedInput("arr_composition", "assumption",
                                   "multiplicative composition"),),
            uncertainty="inherits both factors' uncertainty, unpropagated"),
        ChainLink(
            QALY_EFFECT,
            "events averted x QALY loss per event",
            inputs=(_registered("qaly_loss_mace", "qaly_loss_mace"),),
            assumption=(
                "that the QALY loss horizon matches the 10-year risk "
                "window it is multiplied by"),
            uncertainty="registered, derived tier"),
        ChainLink(
            COST_EFFECT,
            "events averted x cost of illness",
            inputs=(_registered("coi_mace", "coi_mace"),),
            assumption=(
                "that the figure is INCREMENTAL cost, not total cost of "
                "care, and that its currency year matches"),
            uncertainty="registered, derived tier"),
        ChainLink(
            NMB,
            "lambda x QALY - cost",
            inputs=(_registered("wtp_per_qaly", "wtp_per_qaly"),),
            assumption="that the willingness-to-pay threshold is the "
                       "decision-maker's",
            uncertainty="policy parameter, not an estimate"),
    ))
