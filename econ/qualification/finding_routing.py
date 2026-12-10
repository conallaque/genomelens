# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where each reported finding goes economically, and why it goes there.

THE PROBLEM §18 NAMES. The report surfaces findings it never prices --
elevated CAD polygenic risk, a below-median longevity composite, an HFE
modifier, GABRA2 and CHRNA5 susceptibility, 142 predicted-damaging variants.
"Reported but not costed" is not a category, it is an absence, and an absence
looks identical whether the finding was weighed and deliberately left
unpriced or simply forgotten. Readers cannot tell which, and neither could we.

So every such finding is routed, and the route carries its reason.

THE ROUTE IS DERIVED, NOT DECLARED. A hand-assigned route is a field someone
must keep honest, and it drifts the moment a parameter changes. Each entry
instead declares what is actually ESTABLISHED about it -- is there a real
decision, a comparator, an effect estimate, economic parameters, and above
all a defensible genomic attribution -- and the route falls out of that. To
promote a finding you have to establish the missing input; you cannot
relabel it.

THE PARAMETER THAT DECIDES CAD (§19). A polygenic score is not monetizable
because it is elevated. The chain has to run from the score to an absolute
risk change, to a reclassification, to a management change that WOULD NOT
have happened otherwise, and only then to events, QALYs and cost. The load
bearing quantity is `p_management_changes_because_of_genomic_information`.
Without it the model prices statins in general rather than the incremental
value of knowing the genome, and §19 is explicit that CAD PRS then stays
unpriced or scenario-only. It is unresolved here, so it does.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.finding_routing` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.finding_routing"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "finding_routing", _sys.modules[__name__])

import enum
from dataclasses import dataclass, field


class Route(enum.Enum):
    """The four destinations §18 allows."""

    QUANTIFIABLE_NOW = "quantifiable_now"
    """Every input is established; the finding carries a defensible figure."""

    QUANTIFIABLE_CONDITIONALLY = "quantifiable_conditionally"
    """A real decision pathway exists and one NAMED input is missing. The
    missing input is recorded, so promotion means supplying it."""

    SEPARATE_ARM = "separate_arm"
    """Real value that accrues to someone other than the person tested. Kept
    out of the individual-health headline because of WHO benefits, not
    because it is worth nothing."""

    INTENTIONALLY_UNPRICED = "intentionally_unpriced"
    """Weighed and deliberately not given a dollar figure. This is a
    decision, and it is recorded as one so it cannot be mistaken for an
    oversight."""


@dataclass(frozen=True)
class FindingRoute:
    """One finding's economic destination, derived from its inputs."""

    finding_id: str
    label: str
    has_decision: bool = False
    has_comparator: bool = False
    has_effect_estimate: bool = False
    has_economic_parameters: bool = False
    has_genomic_attribution: bool = False
    arm: str = "individual_health"
    beneficiary: str = "patient"
    policy_refusal: str = ""
    missing_parameter: str = ""
    rationale: str = ""
    section: str = ""
    exposure_basis: str = ""
    """§20. `realized` = the drug is being taken now, so the decision value is
    current. `plausible_future` = expected value, which must carry the
    exposure probability. `hypothetical` = a conditional payoff and nothing
    more. Presenting the third as the second inflates by the reciprocal of a
    probability that is often 0.02."""

    @property
    def route(self) -> Route:
        # WHO benefits is decided before WHETHER it can be priced. A
        # reproductive finding with perfect parameters still does not belong
        # in the individual-health headline.
        if self.arm and self.arm != "individual_health":
            return Route.SEPARATE_ARM
        if self.policy_refusal:
            return Route.INTENTIONALLY_UNPRICED
        established = (self.has_decision and self.has_comparator
                       and self.has_effect_estimate
                       and self.has_economic_parameters
                       and self.has_genomic_attribution)
        if established:
            return Route.QUANTIFIABLE_NOW
        # A real decision with a comparator is a pathway waiting on an input.
        # Without one there is nothing to condition on, and calling it
        # "conditional" would imply a pathway that does not exist.
        if self.has_decision and self.has_comparator and self.missing_parameter:
            return Route.QUANTIFIABLE_CONDITIONALLY
        return Route.INTENTIONALLY_UNPRICED

    @property
    def reason(self) -> str:
        if self.rationale:
            return self.rationale
        if self.policy_refusal:
            return self.policy_refusal
        if self.missing_parameter:
            return f"awaiting {self.missing_parameter}"
        return "no decision pathway established"

    def as_dict(self) -> dict:
        return {"finding_id": self.finding_id, "label": self.label,
                "route": self.route.value, "reason": self.reason,
                "arm": self.arm, "beneficiary": self.beneficiary,
                "missing_parameter": self.missing_parameter,
                "exposure_basis": self.exposure_basis,
                "section": self.section}


#: The §19 quantity that gates every polygenic-score pathway. Named once so
#: the several findings that depend on it cannot drift apart.
P_MANAGEMENT_CHANGES = (
    "p_management_changes_because_of_genomic_information — the probability "
    "that clinical management changes BECAUSE of the genomic result and "
    "would not have changed without it. Without it the model values statins "
    "in general rather than the incremental value of knowing the genome."
)

#: What stops either CYP2D6 decision from being priced, named once for the two routes below.
_CYP2D6_MISSING_PARAMETER = ("a star-allele call that accounts for structural "
                             "variation; SNP-only genotyping cannot resolve "
                             "CYP2D6 duplications or deletions")
_CYP2D6_GENOTYPE_RATIONALE = ("The genotype itself is not established to the standard "
                              "the economics would require. Increased SNP callability "
                              "from reference blocks does not resolve copy number, and "
                              "a diplotype that ignores duplication can be wrong in the "
                              "direction that matters most.")

ROUTES: tuple[FindingRoute, ...] = (
    # ── §20/§21 PGx: full pathways, priced as EXPECTED FUTURE value ──────
    # None of these is a realized decision. The person is not on any of these
    # drugs today, so the honest quantity is expected future value --
    # P(exposure) x P(genotype changes treatment | exposure) x payoff -- and
    # NOT the conditional payoff, which is what the number looks like if you
    # drop the exposure probability. §20 forbids presenting a conditional
    # payoff as an expected present value, and the difference is a factor of
    # 30 or more at p_rx = 0.02-0.10.
    FindingRoute(
        finding_id="benefit:pgx:clopidogrel",
        label="CYP2C19 — clopidogrel antiplatelet selection",
        has_decision=True, has_comparator=True, has_effect_estimate=True,
        has_economic_parameters=True, has_genomic_attribution=True,
        exposure_basis="plausible_future", section="§21",
        rationale=("CPIC guideline, a named alternative, a published event "
                   "rate and cost. Priced as expected future value at the "
                   "population prescribing rate, not as a realized decision.")),
    FindingRoute(
        finding_id="benefit:pgx:abacavir",
        label="HLA-B*57:01 — abacavir hypersensitivity avoidance",
        has_decision=True, has_comparator=True, has_effect_estimate=True,
        has_economic_parameters=True, has_genomic_attribution=True,
        exposure_basis="plausible_future", section="§21",
        rationale=("Pre-prescription screening is standard of care and the "
                   "avoided event is well characterized.")),
    FindingRoute(
        finding_id="benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine",
        label="DPYD — fluoropyrimidine dosing",
        has_decision=True, has_comparator=True, has_effect_estimate=True,
        has_economic_parameters=True, has_genomic_attribution=True,
        exposure_basis="plausible_future", section="§21",
        rationale=("A dose-reduction decision with a published toxicity "
                   "effect; exposure depends on a future cancer diagnosis, "
                   "so the expectation is small and must stay small.")),
    FindingRoute(
        finding_id="benefit:pgx:thiopurines_azathioprine_6_mercaptopurine",
        label="TPMT / NUDT15 — thiopurine dosing",
        has_decision=True, has_comparator=True, has_effect_estimate=True,
        has_economic_parameters=True, has_genomic_attribution=True,
        exposure_basis="plausible_future", section="§21 / §22",
        rationale=("ONE benefit id for both genes. They inform the same "
                   "dosing decision, so someone actionable on both gets one "
                   "benefit, not two.")),
    FindingRoute(
        finding_id="benefit:pgx:warfarin_dosing",
        label="CYP2C9 + VKORC1 — warfarin dosing",
        has_decision=True, has_comparator=True, has_effect_estimate=False,
        has_economic_parameters=False, has_genomic_attribution=True,
        missing_parameter=("an effect estimate and economic parameters for "
                           "genotype-guided warfarin dosing held to the same "
                           "standard as the pathways above"),
        exposure_basis="plausible_future", section="§22",
        rationale=("ONE benefit id for both genes, deliberately: they inform "
                   "a single dosing decision and keying on the gene would "
                   "double-count anyone carrying both actionable genotypes. "
                   "Held conditional because the dosing effect size is not "
                   "sourced here, not because the decision is unreal.")),
    FindingRoute(
        finding_id="benefit:pgx:tacrolimus_dosing",
        label="CYP3A5 — tacrolimus dosing",
        has_decision=True, has_comparator=True, has_effect_estimate=False,
        has_economic_parameters=False, has_genomic_attribution=True,
        missing_parameter="a transplant-population exposure probability and "
                          "effect estimate",
        exposure_basis="hypothetical", section="§21",
        rationale=("Real and well-evidenced in transplant recipients. For "
                   "someone who is not a transplant candidate the exposure "
                   "probability is near zero, so this is a conditional "
                   "payoff and must never be presented as expected value.")),
    # CYP2D6 informs two decisions, each with its own id since lane B, B17
    # (`pgx_pathways.DECISION_IDENTITY`); the genotype caveat is the same for both.
    FindingRoute(
        finding_id="benefit:pgx:codeine_tramadol_analgesia",
        label="CYP2D6 — codeine / tramadol analgesia",
        has_decision=True, has_comparator=True, has_effect_estimate=False,
        has_economic_parameters=False, has_genomic_attribution=False,
        missing_parameter=_CYP2D6_MISSING_PARAMETER,
        exposure_basis="plausible_future", section="§21 / §5",
        rationale=_CYP2D6_GENOTYPE_RATIONALE),
    FindingRoute(
        finding_id="benefit:pgx:tricyclic_dosing",
        label="CYP2D6 — tricyclic antidepressant dosing",
        has_decision=True, has_comparator=True, has_effect_estimate=False,
        has_economic_parameters=False, has_genomic_attribution=False,
        missing_parameter=_CYP2D6_MISSING_PARAMETER,
        exposure_basis="plausible_future", section="§21 / §5",
        rationale=_CYP2D6_GENOTYPE_RATIONALE),
    # ── §19 polygenic risk ───────────────────────────────────────────────
    FindingRoute(
        finding_id="prs:cad", label="Elevated coronary-artery-disease polygenic risk",
        has_decision=True, has_comparator=True, has_effect_estimate=True,
        has_economic_parameters=True, has_genomic_attribution=False,
        missing_parameter=P_MANAGEMENT_CHANGES, section="§19",
        rationale=(
            "A statin decision and its comparator are real and the event "
            "economics are published, but the incremental quantity is not: "
            "how often does this score change management that would not "
            "otherwise have changed? Until that is sourced the pathway "
            "stays scenario-only and is never promoted to evidence-qualified.")),

    # ── §25 longevity ────────────────────────────────────────────────────
    FindingRoute(
        finding_id="composite:longevity", label="Below-median longevity composite",
        policy_refusal="descriptive only", section="§25",
        rationale=(
            "A composite of variants that are valued individually elsewhere. "
            "Giving it its own dollar figure would count the same biology "
            "twice, so it stays descriptive.")),

    # ── §23 HFE and carrier findings ─────────────────────────────────────
    FindingRoute(
        finding_id="hfe:modifier", label="HFE modifier / carrier finding",
        has_decision=True, has_comparator=True, has_effect_estimate=True,
        has_economic_parameters=True, has_genomic_attribution=False,
        missing_parameter=("iron studies or a clinical state that activates "
                           "the management pathway"), section="§23",
        rationale=(
            "A modifier or mild carrier finding carries no individual-health "
            "dollar value on its own. It becomes quantifiable when phenotype "
            "or context changes the decision, which is what the HFE context "
            "gateway exists to establish.")),
    FindingRoute(
        finding_id="mefv:carrier", label="FMF / MEFV carrier finding",
        arm="reproductive", beneficiary="couple", section="§23",
        rationale=(
            "A recessive carrier finding belongs to the reproductive arm. "
            "Pricing the affected-disease pathway for a carrier would value "
            "a disease they do not have.")),
    FindingRoute(
        finding_id="mefv:heterozygote_health", label="MEFV heterozygote health",
        policy_refusal="no separately qualified heterozygote-health evidence",
        section="§23",
        rationale=(
            "Heterozygote-health effects are claimed in the literature but "
            "are not separately qualified here, and a carrier's individual "
            "health pathway may not borrow the affected-disease economics.")),

    # ── §24 reproductive ─────────────────────────────────────────────────
    FindingRoute(
        finding_id="reproductive:carrier_panel",
        label="Reproductive genetics / carrier conditions",
        arm="reproductive", beneficiary="couple", section="§24",
        rationale=(
            "Partner testing, counseling, testing avoided and decision "
            "value are real, and they accrue to the couple. Additive to the "
            "reference case only if the architecture proves it, and never "
            "framed as preventing disease in a future child.")),

    # ── §26 susceptibility without an intervention ───────────────────────
    FindingRoute(
        finding_id="gabra2:alcohol", label="GABRA2 alcohol susceptibility",
        policy_refusal="risk awareness alone is not a decision", section="§26",
        rationale=(
            "Becomes quantifiable only with current behavior or context, an "
            "actionable intervention, outcome evidence and a genomic "
            "increment over knowing the behavior. None is established.")),
    FindingRoute(
        finding_id="chrna5:nicotine", label="CHRNA5 nicotine dependence",
        policy_refusal="risk awareness alone is not a decision", section="§26",
        rationale=(
            "Same as GABRA2. Cessation interventions work regardless of "
            "genotype, so the genomic increment is the quantity that would "
            "have to be shown, and it is not.")),
    FindingRoute(
        finding_id="oprm1:opioid", label="OPRM1 opioid / naltrexone response",
        has_decision=True, has_comparator=True, has_effect_estimate=False,
        has_economic_parameters=False, has_genomic_attribution=False,
        missing_parameter=("a CPIC-grade effect estimate for genotype-guided "
                           "naltrexone dosing and its economic parameters"),
        section="§21",
        rationale=(
            "A prescribing decision exists and a comparator is definable, "
            "but the effect estimate is not at the standard the other PGx "
            "pathways are held to. A guideline existing is not a license to "
            "monetize.")),

    # ── §27 predicted-pathogenic ─────────────────────────────────────────
    FindingRoute(
        finding_id="predicted:damaging_bulk",
        label="Further predicted-damaging variants (bulk)",
        policy_refusal="algorithmic prediction is not variant identity",
        section="§27",
        rationale=(
            "A prediction score is not a validated variant identity, a "
            "disease association, a penetrance estimate or an actionable "
            "decision. These must never be summed into an economic value at "
            "any size.")),
)

_BY_ID = {r.finding_id: r for r in ROUTES}


def route_for(finding_id: str) -> FindingRoute | None:
    return _BY_ID.get(finding_id)


def summary() -> dict:
    """Routing table, grouped, for the report and the audit."""
    grouped: dict[str, list[dict]] = {r.value: [] for r in Route}
    for entry in ROUTES:
        grouped[entry.route.value].append(entry.as_dict())
    return {
        "routes": grouped,
        "counts": {k: len(v) for k, v in grouped.items()},
        "n_findings": len(ROUTES),
        "interpretation_rule": (
            "Every finding the report surfaces has an economic destination "
            "and a stated reason. A finding routed as intentionally unpriced is a "
            "decision that was made, not a gap that was missed; one routed as "
            "quantifiable conditionally names the single input that would "
            "promote it."),
    }


def unpriced_reasons() -> tuple[tuple[str, str], ...]:
    """(label, reason) for everything deliberately left without a figure."""
    return tuple((r.label, r.reason) for r in ROUTES
                 if r.route is Route.INTENTIONALLY_UNPRICED)
