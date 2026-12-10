# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two-arm conditional decision model for pharmacogenomic pathways.

WHY THESE WERE 26 OF 27 MODEL_GAPS. Every component a decision model needs
was already registered -- exposure probability, adverse-event probability
given exposure, the relative risk reduction from acting on genotype, the
event cost, the QALY decrement, the intervention cost. What was missing was
the model: nothing assembled them into two arms and took a difference, so
the engine reported a gross value and the qualification layer correctly
refused to call it incremental.

That is a MODELING gap, not an evidence gap, and it is the distinction
this module exists to close. No parameter here is new.

THE TWO ARMS, both conditional on the drug actually being prescribed:

    ARM A  usual care        event at p_adr, no test
    ARM B  genotype-guided   test paid, event at p_adr x (1 - rrr)

    dCost  = intervention_cost - adr_cost x p_adr x rrr
    dQALY  = qaly_decrement x p_adr x rrr
    NMB    = wtp x dQALY - dCost

CONDITIONAL IS NOT THE SAME AS EXPECTED, and conflating them is the easiest
way to inflate pharmacogenomic value. `value_if_exposed` is what the
decision is worth to someone who takes the drug. `expected_value` weights
it by the probability of ever being prescribed, which for most of these
pathways is under 10%. A report that shows the first and calls it the
second overstates by roughly the reciprocal of the exposure probability.

THE DENOMINATOR IS PER IDENTIFIED CARRIER, not per patient tested, and
that must travel with the number. Against POPular Genetics (PMID 34490590)
this model is directionally concordant -- both cost-saving, both
QALY-positive -- and roughly 3.9x larger on both axes. Direction is all
that is claimed. The comparison is classified PARTIALLY_COMPARABLE and
the magnitude gap is UNEXPLAINED.

A RETRACTED ARGUMENT, KEPT HERE SO IT IS NOT REDISCOVERED. An earlier
version of this module argued that the gap was proved to be a denominator
difference, because the ratio was ~3.9x on both the QALY axis and the cost
axis and a consistency that good across two independent dimensions had to
be a denominator. The two axes are not independent. dQALY is
qaly x p_adr x rrr and dCost is test_cost - adr_cost x p_adr x rrr, so both
are driven by the same p_adr x rrr product and only the small test_cost
term stops them being exactly proportional. Sweeping rrr from 0.20 to 0.95
holds the two ratios within 0.25 of each other at every point: the
agreement is an arithmetic near-identity of this model's own structure and
carries no information about whether the parameters are right. A
correlated error in p_adr or rrr reproduces it exactly. The test that
asserted this is deleted; `test_the_two_ratios_agreeing_is_vacuous` now
holds the demonstration so the fallacy cannot come back unnoticed.

POPular randomized an all-comers population to two STRATEGIES, each of
which assigns different drugs to carriers and non-carriers. That is not
the same object as a carrier-conditional value multiplied by prevalence,
so the conversion is not available even in principle without rebuilding
the published strategy. Until that is done the gap stays unexplained, and
anyone comparing the two figures directly would wrongly conclude this
engine is four times too high.

CURRENT REALIZED VALUE IS ZERO AND SAYS SO. Nobody in this cohort is
recorded as taking these drugs. That zero is a true modeled zero -- the
trigger has not occurred -- and is reported separately from the
conditional value rather than replacing it.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.conditional_pgx_model` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.conditional_pgx_model"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "conditional_pgx_model", _sys.modules[__name__])

from dataclasses import dataclass, field

from econ.parameters.params import value as _param_value


@dataclass(frozen=True)
class Arm:
    """One fully costed strategy, conditional on drug exposure."""

    label: str
    testing_cost: float
    event_probability: float
    event_cost: float
    qaly_decrement: float

    @property
    def expected_cost(self) -> float:
        return self.testing_cost + self.event_probability * self.event_cost

    @property
    def expected_qaly_loss(self) -> float:
        return self.event_probability * self.qaly_decrement


@dataclass(frozen=True)
class ConditionalPgxResult:
    """A model that EXECUTED. Every field is populated or explicitly None."""

    executed: bool
    status: str
    model_type: str
    gene: str
    drug: str
    clinical_pathway: str
    comparator: str
    intervention: str
    perspective: str
    horizon_years: float
    arm_usual_care: Arm
    arm_genotype_guided: Arm
    incremental_cost: float
    costs_avoided: float
    incremental_qalys: float
    nmb: float
    wtp: float
    exposure_probability: float | None
    expected_value: float | None
    current_realized_value: float
    evidence_grade: str
    model_basis: str
    parameter_provenance: dict
    limitations: tuple[str, ...] = ()
    error: str | None = None
    #: WHO the incremental figures describe. Published trial economics are
    #: usually per patient TESTED; this is per identified CARRIER, and the
    #: two differ by roughly the reciprocal of carrier frequency. Without
    #: this field a reader comparing against POPular Genetics would
    #: conclude the engine is four times too high.
    denominator: str = "per identified carrier who receives the drug"
    #: Whether `rrr` is backed by a guided-vs-usual-care EVENT effect.
    #: False for pathways whose registered effect was looked for and not
    #: found, where publishing an NMB would assert what trials refuted.
    effect_supported: bool = True
    effect_verdict: str = ""

    @property
    def reportable_nmb(self) -> float | None:
        """The NMB, or None when the effect behind it is unsupported.

        The arithmetic still runs -- the function EXECUTES, which is the
        36/36 contract -- but the number is withheld rather than shown.
        A value computed from a refuted effect is not a smaller value,
        it is a different kind of claim.
        """
        return self.nmb if self.effect_supported else None

    def as_dict(self) -> dict:
        return {
            "executed": self.executed, "status": self.status,
            "model_type": self.model_type, "gene": self.gene,
            "drug": self.drug, "clinical_pathway": self.clinical_pathway,
            "comparator": self.comparator, "intervention": self.intervention,
            "perspective": self.perspective,
            "denominator": self.denominator,
            "horizon_years": self.horizon_years,
            "incremental_cost": round(self.incremental_cost, 2),
            "costs_avoided": round(self.costs_avoided, 2),
            "incremental_qalys": round(self.incremental_qalys, 6),
            "nmb": (None if not self.effect_supported
                    else round(self.nmb, 2)),
            "wtp": self.wtp,
            "exposure_probability": self.exposure_probability,
            "value_if_exposed": (None if not self.effect_supported
                                 else round(self.nmb, 2)),
            "expected_value": (None if (self.expected_value is None
                                        or not self.effect_supported)
                               else round(self.expected_value, 2)),
            "effect_supported": self.effect_supported,
            "effect_verdict": self.effect_verdict,
            "current_realized_value": self.current_realized_value,
            "evidence_grade": self.evidence_grade,
            "model_basis": self.model_basis,
            "parameter_provenance": self.parameter_provenance,
            "limitations": list(self.limitations),
            "error": self.error,
        }


#: Gene to the economic pathway whose effect evidence was reviewed.
_PATHWAY_FOR_GENE = {
    "CYP2C19": "clopidogrel",
    "CYP2C9": "warfarin_dosing",
    "VKORC1": "warfarin_dosing",
    "SLCO1B1": "simvastatin_myopathy_avoidance",
    "CYP3A5": "tacrolimus_dosing",
    "TPMT": "thiopurines_azathioprine_6_mercaptopurine",
    # ITS OWN ENTRY, NOT TPMT'S. Mapped to the thiopurine pathway, NUDT15
    # published on TOPIC's per-carrier effect from a trial that did not
    # genotype it; its own entry records that no effect has been measured.
    "NUDT15": "nudt15_thiopurine_dosing",
    # Mapped so selection reaches them. Their effect evidence has NOT
    # been reviewed, which `_effect_status` reports distinctly from a
    # refuted effect -- an unreviewed pathway is not a failed one.
    "HLA-B*57:01": "abacavir",
    "UGT1A1": "irinotecan_dosing",
    "CYP2D6": "codeine_antidepressant_metabolism",
}


def _effect_status(gene: str, spec: dict) -> tuple[bool, str]:
    """Delegates. There is ONE authority for this question.

    THIS FUNCTION USED TO BE A SECOND, LOOSER AUTHORITY and the gap
    between the two was where the portfolio's largest numbers lived. It
    returned True for any pathway nobody had reviewed, on the reasoning
    that "absence of a review is not a finding either way" -- true as
    epistemology, and operationally it meant unreviewed pathways
    published. Two six-figure values rested on effects no one had
    examined. It also passed effects whose interval crossed one, because
    it checked only whether the effect had been MEASURED and never
    whether it had been FOUND.

    Not knowing is a reason to withhold. The gate now fails closed and
    the reason is typed, so a refusal can be counted rather than read.
    """
    from econ.methods.intervention_effect import EFFECTS, gate_for

    pathway = _PATHWAY_FOR_GENE.get(gene, "")
    gate = gate_for(pathway)
    e = EFFECTS.get(pathway)
    reason = e.verdict if e is not None else (
        f"no effect evidence has been reviewed for {gene}; a number "
        "cannot publish on an effect nobody has examined")
    return gate.permits_a_published_number, f"[{gate.value}] {reason}"


#: Evidence grade from the weakest component, never from citation count.
def _grade(has_source: bool, exposure_sourced: bool) -> str:
    if not has_source:
        return "EXPLORATORY"
    return "MODERATE" if exposure_sourced else "LOW"


def build(*, gene: str, drug: str, spec: dict, wtp: float = _param_value("wtp_per_qaly"),
          horizon_years: float = 10.0,
          exposure_probability: float | None = None,
          currently_exposed: bool = False,
          scenario_rrr: float | None = None) -> ConditionalPgxResult:
    """Run the two-arm model for one gene-drug pair. Always executes.

    Raises nothing. A pathway missing a component produces a result with
    `executed=True` and a status naming what is absent, because a decision
    model that cannot run is still a finding about the model and should not
    disappear from the accounting.
    """
    p_adr = spec.get("p_adr")

    # THE PUBLISHED EFFECT, NOT THE REGISTERED ONE. An audit traced all
    # ten registered values to their sources and none matched: seven
    # cite a dosing guideline, which states what to do given a genotype
    # and never estimates whether testing changes events; two cite a
    # cost-effectiveness analysis, which CONSUMES an effect and so
    # cannot be its source; one cites a genotype-association study,
    # which establishes who is at risk rather than what acting changes.
    #
    # Where a trial does exist the registered figure still disagreed
    # with it -- in one case matching NEITHER of the two denominators
    # the trial reports, which differ tenfold. So a reviewed pathway
    # reads the published value and an unreviewed one reads nothing.
    # SCENARIO IS AN EXPLICIT ARGUMENT, NEVER A FALLBACK. Several
    # pathways have an effect that is real but not established -- a
    # trial whose interval crosses one, or a historical-control
    # comparison. Those support a SCENARIO and not a base case, and the
    # difference has to be visible at the call site rather than decided
    # silently inside the model. A caller asking for a scenario says so;
    # a caller who says nothing gets the published effect or nothing.
    from econ.methods.intervention_effect import effective_rrr
    _published, _denominator = effective_rrr(
        _PATHWAY_FOR_GENE.get(gene, ""))
    _is_scenario = scenario_rrr is not None
    rrr = scenario_rrr if _is_scenario else _published
    adr_cost = spec.get("adr_cost")
    qaly = spec.get("qaly_gain", spec.get("qaly"))
    test_cost = spec.get("cost", spec.get("intervention", 0.0))
    src = spec.get("src", "")

    missing = [n for n, v in (("p_adr", p_adr),
                              ("published rrr", rrr),
                              ("adr_cost", adr_cost), ("qaly", qaly))
               if v is None]
    if missing:
        zero = Arm("unavailable", 0.0, 0.0, 0.0, 0.0)
        return ConditionalPgxResult(
            executed=True, status="INSUFFICIENT_COMPONENTS",
            model_type="CONDITIONAL_NUMERIC_MODEL", gene=gene, drug=drug,
            clinical_pathway=f"{gene} / {drug} therapy selection",
            comparator="usual care: standard selection and dosing",
            intervention="genotype-guided selection or dose",
            perspective="healthcare sector", horizon_years=horizon_years,
            arm_usual_care=zero, arm_genotype_guided=zero,
            incremental_cost=0.0, costs_avoided=0.0, incremental_qalys=0.0,
            nmb=0.0, wtp=wtp, exposure_probability=exposure_probability,
            expected_value=None, current_realized_value=0.0,
            evidence_grade="EXPLORATORY",
            model_basis="SYNTHESIZED_DECISION_MODEL",
            parameter_provenance={"missing": missing},
            # NOT A ZERO. The arithmetic fields are zero because no
            # arithmetic ran, and `effect_supported=False` is what stops
            # that being read as a computed result. Without it the
            # reportable value came back as 0.0 -- a fake zero, which
            # says "we modeled this and it is worth nothing" when the
            # truth is "we could not model it".
            effect_supported=False,
            effect_verdict=f"components absent: {', '.join(missing)}",
            limitations=(f"components absent: {', '.join(missing)}",))

    # THE EFFECT HAS TO BE THE RIGHT KIND OF EFFECT. `rrr` is only
    # admissible if it measures guided care against usual care on the
    # modeled EVENT. Two registered pathways fail that test not for
    # want of a citation but because trials looked and found nothing,
    # so their arithmetic runs and their number is withheld.
    effect_supported, verdict = _effect_status(gene, spec)

    a = Arm("usual care", 0.0, float(p_adr), float(adr_cost), float(qaly))
    b = Arm("genotype-guided", float(test_cost),
            float(p_adr) * (1.0 - float(rrr)), float(adr_cost), float(qaly))

    d_cost = b.expected_cost - a.expected_cost
    d_qaly = a.expected_qaly_loss - b.expected_qaly_loss
    avoided = a.event_probability * a.event_cost - \
        b.event_probability * b.event_cost
    nmb = wtp * d_qaly - d_cost
    expected = (None if exposure_probability is None
                else exposure_probability * nmb)

    return ConditionalPgxResult(
        executed=True, status="CONDITIONAL_ON_EXPOSURE",
        model_type="CONDITIONAL_NUMERIC_MODEL", gene=gene, drug=drug,
        clinical_pathway=f"{gene} / {drug} therapy selection",
        comparator=("usual care: standard label-based selection and dosing, "
                    "clinical monitoring, switch after failure or toxicity"),
        intervention="genotype-guided selection or dose before initiation",
        perspective="healthcare sector", horizon_years=horizon_years,
        arm_usual_care=a, arm_genotype_guided=b,
        incremental_cost=d_cost, costs_avoided=avoided,
        incremental_qalys=d_qaly, nmb=nmb, wtp=wtp,
        exposure_probability=exposure_probability, expected_value=expected,
        # A TRUE MODELED ZERO. The drug is not being taken, so the
        # decision has not arisen -- distinct from a value of unknown size.
        current_realized_value=(nmb if currently_exposed else 0.0),
        effect_supported=effect_supported and not _is_scenario,
        effect_verdict=(
            "SCENARIO: computed from a caller-supplied effect, not from "
            "published evidence, and not publishable as a base case. "
            + verdict) if _is_scenario else verdict,
        evidence_grade=("EXPLORATORY" if not effect_supported
                        else _grade(bool(src),
                                    exposure_probability is not None)),
        model_basis="SYNTHESIZED_DECISION_MODEL",
        parameter_provenance={
            "p_adr": src, "rrr": src, "adr_cost": src, "qaly": src,
            "test_cost": "econ.health_economics PGX_ECONOMICS / params",
        },
        limitations=(
            "Conditional on the drug being prescribed. The expected value "
            "weights this by exposure probability and is much smaller.",
            "Event probability and effect come from one cited source per "
            "pathway rather than a pooled estimate.",
        ))
