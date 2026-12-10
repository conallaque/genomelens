# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Six independent verdicts per row, never collapsed into one boolean.

WHY A VECTOR. A single status answers "may this publish?" and destroys
the information needed to act. Six separate verdicts say WHICH gate
failed, and that is the difference between "this needs more evidence"
and "no evidence could fix this". The weakest gate still decides
headline eligibility -- the vector is what survives alongside it.

INDEPENDENCE IS THE POINT AND WAS THE DEFECT. Attribution used to be
derived from the comparator, so the two could never disagree. They
disagree constantly once separated: a valid comparator with zero
attribution is the normal case for any drug whose management is already
self-correcting.

TRANSPORTABILITY IS NOT PUBLICATION. A study being published says
nothing about whether it applies here. The dimensions that can be
rebased -- price year, currency, fee schedule -- are separated from the
ones that cannot, because calling a different comparator a rebasing is
how a different model gets presented as the same one in other units.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.validation_profile` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.validation_profile"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "validation_profile", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class Transportability(str, Enum):
    DIRECT = "DIRECT"
    REBASABLE = "REBASABLE"
    PARTIAL = "PARTIAL"
    NON_TRANSFERABLE = "NON_TRANSFERABLE"
    UNKNOWN = "UNKNOWN"

    @property
    def permits_strongest_tier(self) -> bool:
        return self is Transportability.DIRECT


@dataclass(frozen=True)
class TransportabilityDecision:
    status: Transportability
    requires_rebasing: bool
    rebasing_dimensions: tuple[str, ...]
    residual_limitations: tuple[str, ...]
    #: Record id in `econ.blocked_pathway_research`, where cited.
    research_id: str = ""


@dataclass(frozen=True)
class ValidationProfile:
    """One row's six verdicts, plus what they jointly permit."""

    economic_pathway_id: str
    effect_status: str
    comparator_status: str
    attribution_status: str
    transportability_status: str
    precision_status: str
    model_completeness_status: str

    #: Each gate's independent verdict on the strongest tier.
    effect_ok: bool
    comparator_ok: bool
    attribution_ok: bool
    transportability_ok: bool
    precision_ok: bool
    completeness_ok: bool

    @property
    def gates_passed(self) -> int:
        return sum((self.effect_ok, self.comparator_ok,
                    self.attribution_ok, self.transportability_ok,
                    self.precision_ok, self.completeness_ok))

    @property
    def headline_eligible(self) -> bool:
        """EVERY gate, independently. Six of six or nothing."""
        return self.gates_passed == 6

    @property
    def binding_gates(self) -> tuple[str, ...]:
        """Which gates block. Naming them is what makes the vector
        actionable rather than decorative."""
        pairs = (("effect", self.effect_ok),
                 ("comparator", self.comparator_ok),
                 ("attribution", self.attribution_ok),
                 ("transportability", self.transportability_ok),
                 ("precision", self.precision_ok),
                 ("model_completeness", self.completeness_ok))
        return tuple(n for n, ok in pairs if not ok)

    @property
    def terminal_status(self) -> str:
        if self.headline_eligible:
            return "VALIDATED_NUMERIC"
        if self.attribution_status == "REFUTED":
            return "VALIDATED_REFUSAL"
        if self.effect_status in ("EFFECT_NOT_ESTABLISHED",
                                  "EFFECT_WRONG_OUTCOME"):
            return "VALIDATED_REFUSAL"
        if self.gates_passed >= 4:
            return "VALIDATED_SCENARIO"
        return "EVIDENCE_GAP"


#: Transportability per registered comparator arm.
_TRANSPORT: dict[str, TransportabilityDecision] = {
    "clopidogrel": TransportabilityDecision(
        Transportability.PARTIAL, False, (),
        ("a Veterans population with its own observed drug mix, and that "
         "mix determines how much de-escalation is available",)),
    "abacavir": TransportabilityDecision(
        Transportability.NON_TRANSFERABLE, False, (),
        ("price year is now known to be 2006 USD, so the rebasable "
         "obstacle is gone and the remaining one is not rebasable",
         "the analysis is conditional on abacavir costing at least two "
         "dollars a month LESS than tenofovir; at current published "
         "acquisition prices the abacavir backbone costs several times "
         "MORE, so the condition has reversed sign rather than drifted",
         "no US evaluation exists at current prices: every article "
         "citing the original was screened and the newest US economics "
         "are from 2010, comparing screening-informed abacavir against "
         "tenofovir initiation rather than against no screening"),
        research_id="abacavir.context.nadac_2026"),
    "thiopurines_azathioprine_6_mercaptopurine":
        TransportabilityDecision(
            Transportability.NON_TRANSFERABLE, False, (),
            ("societal perspective including productivity against this "
             "engine's healthcare sector",
             "twenty-week horizon, undiscounted",
             "the result is null, which no rebasing repairs")),
    "warfarin_dosing": TransportabilityDecision(
        Transportability.UNKNOWN, False, (),
        ("no economic evaluation exists in this trial's population",)),
    "codeine_antidepressant_metabolism": TransportabilityDecision(
        Transportability.NON_TRANSFERABLE, False, (),
        ("the sign reverses between healthcare and societal "
         "perspectives at the same timepoint",)),
    "familial_hypercholesterolemia": TransportabilityDecision(
        Transportability.NON_TRANSFERABLE, False, (),
        ("prices superseded; the comparator is a treatment-intensity "
         "question rather than a genomic one",)),
}


def transportability_for(pathway: str) -> TransportabilityDecision:
    return _TRANSPORT.get(
        str(pathway),
        TransportabilityDecision(Transportability.UNKNOWN, False, (),
                                 ("not assessed",)))


_PRECISION_KEY = {
    "clopidogrel": "clopidogrel_effect",
    "warfarin_dosing": "warfarin_bleeding",
    "thiopurines_azathioprine_6_mercaptopurine":
        "thiopurine_carrier_effect",
    "abacavir": "abacavir_effect",
}


def profile_for(pathway: str, economic_pathway_id: str = ""
                ) -> ValidationProfile:
    """Six independent verdicts. No gate consults another's answer."""
    from econ.audit.attribution_decision import decide
    from econ.audit.comparator_admissibility import CHECKS
    from econ.methods.intervention_effect import gate_for
    from econ.research.multi_outcome import completeness_for
    from econ.audit.precision_gate import assess

    pid = economic_pathway_id or f"benefit:pgx:{pathway}"

    eff = gate_for(pathway)
    attr = decide(pid)
    trans = transportability_for(pathway)
    prec = assess(_PRECISION_KEY.get(pathway, ""))
    comp = completeness_for(pid)

    arm = next((a for a, c in CHECKS.items() if c.pathway == pathway), "")
    adm = CHECKS[arm].classify() if arm else None

    return ValidationProfile(
        economic_pathway_id=pid,
        effect_status=eff.value,
        comparator_status=(adm.value if adm else "NOT_COMPARABLE"),
        attribution_status=attr.state.value,
        transportability_status=trans.status.value,
        precision_status=prec.value,
        model_completeness_status=comp.value,
        effect_ok=eff.permits_a_published_number,
        comparator_ok=bool(adm
                           and adm.may_promote_strongest_qualification),
        attribution_ok=attr.state.permits_a_headline,
        transportability_ok=trans.status.permits_strongest_tier,
        precision_ok=prec.supports_a_robust_claim,
        completeness_ok=comp.permits_strongest_tier)


PATHWAYS = ("clopidogrel", "warfarin_dosing",
            "thiopurines_azathioprine_6_mercaptopurine", "abacavir",
            "tacrolimus_dosing", "irinotecan_dosing",
            "codeine_antidepressant_metabolism",
            "simvastatin_myopathy_avoidance")


def all_profiles() -> list[ValidationProfile]:
    return [profile_for(p) for p in PATHWAYS]


def audit() -> dict:
    from collections import Counter
    ps = all_profiles()
    binding = Counter()
    for p in ps:
        for g in p.binding_gates:
            binding[g] += 1
    return {
        "pathways": len(ps),
        "headline_eligible": sum(p.headline_eligible for p in ps),
        "gates_passed": {p.economic_pathway_id: p.gates_passed
                         for p in ps},
        "binding_gate_frequency": dict(binding.most_common()),
        "terminal": dict(Counter(p.terminal_status for p in ps)),
    }
