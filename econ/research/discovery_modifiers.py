# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Clinical context modifies the USUAL-CARE arm, and usually downward.

WHY THIS EXISTS. `AttributionV2` prices the difference between two
trajectories, and every dollar of that difference comes from two numbers on
`DiscoveryModel`: `usual_care_discovery_time` and
`usual_care_detection_probability`. Both were pathway constants. A pathway
carried one usual-care counterfactual and handed it to everybody.

That is wrong in a way that inverts the product's own thesis. GenomeLens
answers "what is the value of knowing EARLIER", so anything that helps usual
care get there first SUBTRACTS. Two people, same variant, same pathway:

    no diagnosis, no pedigree     usual care finds it at T2, sometimes
    already diagnosed, active     usual care found it before we started

The second person has MORE disease and LESS to discover, and with a constant
`DiscoveryModel` the engine priced them identically -- booking a discovery
that had already happened. `core/clinical_state_context.py` says exactly this
in `DiagnosisStatus`'s own docstring ("high management need, near-zero
incremental DISCOVERY value") and in `known_to_care_system` ("if the answer
is yes, GenomeLens is not discovering anything"). Nothing downstream acted on
it. This module is the thing that acts on it.

WHAT IT REFUSES TO DO, AND WHY THAT IS THE POINT. Family history moves the
same two numbers -- a referral-threshold pedigree puts someone in a
surveillance program, so usual care is more likely to find the condition
and likely to find it sooner. The DIRECTION is not controversial. The
MAGNITUDE is not in this repository. Measured: `econ/params.py` registers 72
parameters; the only two whose keys even resemble detection are
`adherence_screening` (uptake of a recommended program) and
`chip_detection_share_monogenic` (assay coverage). Neither is a usual-care
detection probability, neither is a time-to-diagnosis ratio, and neither is
conditioned on a pedigree or a diagnosis.

So there are three available behaviors and only one of them is honest:

    invent "strong family history raises detection by 40%"
        the thing this codebase exists to refuse.
    apply nothing and return the baseline
        WORSE. It hands the consumer the NO-family-history answer wearing
        the STRONG-family-history label. Silent, confident and wrong, and
        no audit of the output can detect it, because the output looks
        exactly like a normal result.
    carry the direction, refuse the number, name the missing parameter
        what this module does.

THE SPLIT THAT MAKES THAT WORK. A `DiscoveryModifier` carries a DIRECTION
(the sign, which is structurally warranted) separately from a QUANTIFICATION
(the magnitude, which usually is not). A consumer can therefore learn "usual
care would probably find this sooner, and we cannot yet say how much sooner"
-- one statement, two resolution states, neither one faked.

REFUSAL IS PER CHANNEL, NOT GLOBAL. An unquantified modifier refuses the
targets it feeds and nothing else. That is what keeps management value and
discovery value separable rather than collapsed:

    ACTIVE diagnosis      discovery -> a number (and that number is ~0)
                          management -> REFUSED, because the diagnosed
                          cohort does not start in the well state and no
                          starting-state distribution is registered
    SUSPECTED diagnosis   discovery -> REFUSED, because an open workup
                          changes detection by an unregistered amount
                          management -> a number

One object, two answers, opposite resolution states, on the same person.

THE ONE MAGNITUDE THAT IS NOT AN EFFECT SIZE. "A condition recorded as an
active diagnosis has already been discovered by usual care" is a tautology
about the record, not a quantity anyone measured, so it is tiered
`definitional` rather than `published`. It is the only route by which this
module emits a factor without a citation, and it is named so an audit does
not go hunting for the paper.

COMPOSITION IS MULTIPLICATIVE ON THE WRONG SIDE OF THE PROBABILITY.
Detection factors multiply the MISS probability, not the detection
probability:

    p' = 1 - (1 - p) * f

which buys three things at once: the result cannot leave [0, 1] for f <= 1,
the operation is monotone in f, and f = 0.0 means "certainly detected" -- so
the already-diagnosed case needs no special-casing anywhere. It is factor
0.0, and 0.0 absorbs, which is also why it survives composition with
anything else.

ORDER-INDEPENDENCE IS ENGINEERED, NOT ASSUMED. IEEE-754 multiplication is
commutative but NOT associative: (a*b)*c and a*(b*c) can differ in the last
bit. Two modifiers hide that; three expose it. The fold therefore sorts
factors into a canonical order before applying them, so the answer does not
depend on which modality's builder ran first.

NOTHING HERE IS DISEASE-SPECIFIC. Every mapping is driven by
`DiagnosisStatus` and `FamilyHistoryStrength` alone. There is no condition
name anywhere in this module and there must never be one: the moment a
counterfactual is hardcoded per disease, the next disease gets the default
and nobody notices.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.discovery_modifiers` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.discovery_modifiers"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "discovery_modifiers", _sys.modules[__name__])

import math
from dataclasses import dataclass, replace
from enum import Enum

from core.clinical_state_context import (ClinicalStateContext,
                                         DiagnosisStatus,
                                         FamilyHistoryStrength)
from econ.audit.attribution_v2 import (AttributionV2, DiscoveryModel,
                                 InterventionEffect)
from econ.methods.survival_evidence import (TIER_DERIVED, TIER_PUBLISHED,
                                    TIER_SYNTHETIC)
from econ.research.value_of_knowing_earlier import Quantity, modeled, unsupported
from econ.parameters.params import value as _param_value

MODIFIER_MODEL_VERSION = "discovery-modifiers-v1"

#: A magnitude that follows from the RECORD rather than from a study. The
#: only tier this module will mint without a citation, and it applies to
#: exactly one claim: a condition already on the books has already been
#: discovered. Kept distinct from `published` so an evidence audit can tell
#: a tautology from an uncited effect size.
TIER_DEFINITIONAL = "definitional"

#: Tiers whose magnitudes may back a reportable (non-synthetic) number.
EVIDENCE_QUALIFIED_TIERS = (TIER_PUBLISHED, TIER_DERIVED, TIER_DEFINITIONAL)


# ══════════════════════════════════════════════════════════════════════════
# Vocabulary
# ══════════════════════════════════════════════════════════════════════════

class ModifierTarget(Enum):
    """Which model input a modifier moves.

    Split because refusal is per channel. Lumping them would mean an
    unresolved baseline-risk parameter silently voided a perfectly
    computable discovery answer -- and, worse, the reverse.
    """

    USUAL_CARE_DISCOVERY_TIME = "usual_care_discovery_time"
    """T2 on `DiscoveryModel`. Factors multiply it."""

    USUAL_CARE_DETECTION_PROBABILITY = "usual_care_detection_probability"
    """p on `DiscoveryModel`. Factors multiply the MISS probability (1 - p)."""

    BASELINE_RISK = "baseline_risk"
    """The event hazard the person carries before any intervention."""

    EXISTING_DISEASE_STATE = "existing_disease_state"
    """Whether the modeled cohort starts well. `AttributionV2._simulate`
    hardcodes `p_well = 1.0`, so a prevalent-disease cohort cannot currently
    be expressed at all -- which is why this target is declarable but never
    quantifiable here."""

    INTERVENTION_ELIGIBILITY = "intervention_eligibility"
    """Whether the modeled intervention is available to this person at
    all -- already on it, contraindicated, or newly indicated."""


#: The two channels this module actually composes into a `DiscoveryModel`.
#: Everything else is declared, reported, and explicitly NOT applied, because
#: recording a magnitude that changes no answer is its own audit defect.
DISCOVERY_TARGETS = (ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
                     ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY)

#: Channels that feed management value rather than discovery value.
MANAGEMENT_TARGETS = (ModifierTarget.BASELINE_RISK,
                      ModifierTarget.EXISTING_DISEASE_STATE,
                      ModifierTarget.INTERVENTION_ELIGIBILITY)


class ModifierDirection(Enum):
    """The sign, which is knowable when the magnitude is not."""

    INCREASE = "increase"
    DECREASE = "decrease"

    NO_EFFECT = "no_effect"
    """An IDENTITY, and permitted in exactly two situations: no modifier was
    recorded, or the record is explicitly negative. Never used to mean "we
    could not find a number", which is what `UNQUANTIFIED` is for. A zero is
    a modeled claim that the effect is nil; a null is an admission that
    nothing is established, and `value_of_knowing_earlier` was written
    because Run 03 conflated them."""

    INDETERMINATE = "indeterminate"
    """The sign itself is not established. Emitting a guessed sign is worse
    than emitting none: consumers cannot tell a guess from a finding. Treated
    as APPLICABLE, so it refuses the number rather than passing the baseline
    through."""

    @property
    def applicable(self) -> bool:
        """Whether this modifier claims to change anything.

        INDETERMINATE counts. It is a claim that something changes and the
        direction is unknown -- not a claim that nothing changes.
        """
        return self is not ModifierDirection.NO_EFFECT

    def describes(self, target: ModifierTarget) -> str:
        """Plain wording, because a consumer has to read the direction out
        loud when there is no number to show."""
        noun = ("usual-care discovery time"
                if target is ModifierTarget.USUAL_CARE_DISCOVERY_TIME else
                "usual-care detection probability"
                if target is ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY
                else target.value.replace("_", " "))
        if self is ModifierDirection.NO_EFFECT:
            return f"no modeled effect on {noun}"
        if self is ModifierDirection.INDETERMINATE:
            return f"changes {noun} by an amount and in a direction that " \
                   f"are both unestablished"
        if target is ModifierTarget.USUAL_CARE_DISCOVERY_TIME:
            return ("shortens usual-care discovery time"
                    if self is ModifierDirection.DECREASE
                    else "lengthens usual-care discovery time")
        verb = "raises" if self is ModifierDirection.INCREASE else "lowers"
        return f"{verb} {noun}"


class Quantification(Enum):
    """Whether a magnitude exists, kept strictly apart from the direction."""

    QUANTIFIED = "quantified"
    UNQUANTIFIED = "unquantified"


class ValueDirection(Enum):
    """Which way a modifier pushes GENOMIC INCREMENTAL DISCOVERY VALUE.

    The inversion lives here and nowhere else: usual care detecting MORE, or
    SOONER, means the genome contributes LESS.
    """

    LOWERS = "lowers"
    RAISES = "raises"
    UNCHANGED = "unchanged"
    INDETERMINATE = "indeterminate"


class ManagementNeed(Enum):
    """What the person needs done, which is not what the genome discovered.

    Reported alongside discovery value precisely so the flagship result --
    an already-diagnosed person is worth less to SEQUENCE and no less to
    TREAT -- cannot be read as "this person matters less".
    """

    HIGHER = "higher"
    UNCHANGED = "unchanged"
    LOWER = "lower"
    NOT_ASSESSED = "not_assessed"


# ══════════════════════════════════════════════════════════════════════════
# Magnitude
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class Magnitude:
    """A multiplicative factor that knows where it came from.

    A bare float cannot carry provenance, so no amount of care at the call
    site makes the OUTPUT self-describing -- the same argument
    `survival_evidence.MortalityInput` makes about `excess_mortality_rr=1.5`
    reaching production results as an uncited function default.
    """

    factor: float
    tier: str
    provenance: str
    parameter_id: str = ""

    def __post_init__(self) -> None:
        if not math.isfinite(self.factor):
            raise ValueError(f"magnitude factor is not finite: "
                             f"{self.factor!r}")
        if self.factor < 0.0:
            raise ValueError(f"a multiplicative factor cannot be negative: "
                             f"{self.factor!r}")
        if not self.provenance.strip():
            raise ValueError("a magnitude must state where it came from")

    @property
    def evidence_qualified(self) -> bool:
        return self.tier in EVIDENCE_QUALIFIED_TIERS

    @property
    def is_synthetic(self) -> bool:
        return self.tier == TIER_SYNTHETIC

    @property
    def is_definitional(self) -> bool:
        return self.tier == TIER_DEFINITIONAL

    def as_dict(self) -> dict:
        return {"factor": self.factor, "tier": self.tier,
                "parameter_id": self.parameter_id,
                "provenance": self.provenance,
                "evidence_qualified": self.evidence_qualified,
                "synthetic": self.is_synthetic}


def synthetic_magnitude(factor: float, note: str = "",
                        parameter_id: str = "") -> Magnitude:
    """An explicit synthetic factor for demos and model tests.

    Legitimate and permitted -- it simply cannot be evidence-qualified, and
    every result built on it says SYNTHETIC in its provenance string.
    """
    return Magnitude(
        factor=float(factor), tier=TIER_SYNTHETIC, parameter_id=parameter_id,
        provenance="SYNTHETIC" + (f" — {note}" if note
                                  else " — explicit test/demo factor, "
                                       "not evidence"))


def definitional_magnitude(factor: float, basis: str,
                           parameter_id: str = "") -> Magnitude:
    """A factor that follows from the record rather than from a study.

    Reserved for tautologies. "The care system has already discovered a
    condition it has written down as a diagnosis" is one; "a strong pedigree
    doubles detection" is emphatically not, and passing the latter through
    here would launder an invented effect size into an uncitable tier.
    """
    if not basis.strip():
        raise ValueError("a definitional magnitude must state the record "
                         "fact it follows from")
    return Magnitude(factor=float(factor), tier=TIER_DEFINITIONAL,
                     parameter_id=parameter_id,
                     provenance=f"DEFINITIONAL — {basis}")


# ══════════════════════════════════════════════════════════════════════════
# The modifier
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class DiscoveryModifier:
    """One clinical fact, one model input, one direction, maybe a magnitude.

    The invariant: a QUANTIFIED modifier's factor must agree with its
    declared direction. A modifier that says "shortens discovery time" and
    carries a factor of 1.4 is a bug, and construction is the only place it
    can be caught before it silently lengthens the lead time and inflates
    the answer.
    """

    modifier_id: str
    target: ModifierTarget
    direction: ModifierDirection
    rationale: str
    """WHY this direction, structurally. Not an effect size -- the sentence
    an auditor reads to decide whether the sign is warranted."""

    source_modality: str
    """Which modality of `ClinicalStateContext` produced this."""

    condition: str = ""
    magnitude: Magnitude | None = None
    missing_parameter: str = ""
    """The parameter id a study would have to supply. Required whenever the
    modifier is applicable and unquantified: "cannot compute" is useless to
    an evidence-blockers list, and a refusal that names nothing cannot be
    closed."""

    evidence_needed: str = ""
    """What kind of study would settle it."""

    management_need: ManagementNeed = ManagementNeed.NOT_ASSESSED
    assumes_unverified_absence: bool = False
    """True when this modifier is an identity chosen because NOTHING was
    recorded. Unknown is not negative, so the identity is defensible but the
    output must say it was assumed."""

    notes: str = ""

    def __post_init__(self) -> None:
        if not self.modifier_id.strip():
            raise ValueError("a modifier needs an id; composition sorts on "
                             "it to stay order-independent")
        if not self.rationale.strip():
            raise ValueError(f"{self.modifier_id}: a direction without a "
                             f"stated rationale is an assertion, not a model")
        if self.magnitude is not None:
            if self.target not in DISCOVERY_TARGETS:
                raise ValueError(
                    f"{self.modifier_id}: this module composes only "
                    f"{[t.value for t in DISCOVERY_TARGETS]}; a magnitude on "
                    f"{self.target.value!r} would be recorded and never "
                    f"applied")
            if self.direction is ModifierDirection.INDETERMINATE:
                raise ValueError(
                    f"{self.modifier_id}: a magnitude cannot be attached "
                    f"when the direction is {self.direction.value!r} -- an "
                    f"unsigned number is not an estimate")
            if self.direction is ModifierDirection.NO_EFFECT:
                raise ValueError(
                    f"{self.modifier_id}: a no_effect modifier is the "
                    f"identity and must carry no magnitude")
            self._check_factor_agrees_with_direction()
        elif self.direction.applicable and not self.missing_parameter.strip():
            raise ValueError(
                f"{self.modifier_id}: an applicable unquantified modifier "
                f"must name a missing_parameter, or its refusal cannot be "
                f"closed by anyone")

    def _check_factor_agrees_with_direction(self) -> None:
        f = self.magnitude.factor
        if self.target is ModifierTarget.USUAL_CARE_DISCOVERY_TIME:
            # the factor multiplies T2 directly
            wants_below_one = self.direction is ModifierDirection.DECREASE
        else:
            # the factor multiplies the MISS probability, so it runs
            # backwards: a smaller miss rate is a HIGHER detection probability
            wants_below_one = self.direction is ModifierDirection.INCREASE
        if wants_below_one and not f < 1.0:
            raise ValueError(
                f"{self.modifier_id}: declared direction "
                f"{self.direction.value!r} on {self.target.value} needs a "
                f"factor below 1.0, got {f!r}")
        if not wants_below_one and not f > 1.0:
            raise ValueError(
                f"{self.modifier_id}: declared direction "
                f"{self.direction.value!r} on {self.target.value} needs a "
                f"factor above 1.0, got {f!r}")

    # ── derived ─────────────────────────────────────────────────────────
    @property
    def quantification(self) -> Quantification:
        """An identity needs no parameter, so NO_EFFECT is QUANTIFIED."""
        if self.direction is ModifierDirection.NO_EFFECT:
            return Quantification.QUANTIFIED
        return (Quantification.QUANTIFIED if self.magnitude is not None
                else Quantification.UNQUANTIFIED)

    @property
    def effect_on_genomic_discovery_value(self) -> ValueDirection:
        """THE INVERSION. Better usual care means less genomic value.

        Non-discovery targets return UNCHANGED: a baseline-risk modifier
        moves management value, not the discovery differential, and saying
        otherwise would double-count one clinical fact across two channels.
        """
        if self.target not in DISCOVERY_TARGETS:
            return ValueDirection.UNCHANGED
        if self.direction is ModifierDirection.NO_EFFECT:
            return ValueDirection.UNCHANGED
        if self.direction is ModifierDirection.INDETERMINATE:
            return ValueDirection.INDETERMINATE
        usual_care_gets_better = (
            (self.target is ModifierTarget.USUAL_CARE_DISCOVERY_TIME
             and self.direction is ModifierDirection.DECREASE)
            or (self.target is ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY
                and self.direction is ModifierDirection.INCREASE))
        return (ValueDirection.LOWERS if usual_care_gets_better
                else ValueDirection.RAISES)

    def describe(self) -> str:
        head = f"{self.source_modality}: {self.direction.describes(self.target)}"
        if self.quantification is Quantification.QUANTIFIED:
            if self.magnitude is None:
                return f"{head} (identity)"
            return f"{head} (factor {self.magnitude.factor:g}, " \
                   f"{self.magnitude.tier})"
        return f"{head}; magnitude not established " \
               f"(needs {self.missing_parameter})"

    def as_dict(self) -> dict:
        return {
            "modifier_id": self.modifier_id, "target": self.target.value,
            "direction": self.direction.value,
            "direction_text": self.direction.describes(self.target),
            "quantification": self.quantification.value,
            "effect_on_genomic_discovery_value":
                self.effect_on_genomic_discovery_value.value,
            "magnitude": (self.magnitude.as_dict() if self.magnitude
                          else None),
            "missing_parameter": self.missing_parameter,
            "evidence_needed": self.evidence_needed,
            "management_need": self.management_need.value,
            "assumes_unverified_absence": self.assumes_unverified_absence,
            "source_modality": self.source_modality,
            "condition": self.condition, "rationale": self.rationale,
            "notes": self.notes,
        }


def quantify_synthetically(modifier: DiscoveryModifier, *, factor: float,
                           note: str = "") -> DiscoveryModifier:
    """Attach an explicitly synthetic factor to an unquantified modifier.

    Exists so the composition arithmetic can be exercised without anybody
    inventing a clinical number: the result is tiered SYNTHETIC and every
    downstream provenance string carries the word. Refuses on directions
    that cannot take a magnitude, so a test cannot accidentally quantify a
    sign that was never established.
    """
    if modifier.direction is ModifierDirection.INDETERMINATE:
        raise ValueError(
            f"{modifier.modifier_id}: cannot quantify a modifier whose "
            f"direction is {modifier.direction.value!r}; establish the sign "
            f"first")
    if modifier.direction is ModifierDirection.NO_EFFECT:
        raise ValueError(f"{modifier.modifier_id}: a no_effect modifier is "
                         f"already the identity; there is nothing to "
                         f"quantify")
    if modifier.target not in DISCOVERY_TARGETS:
        raise ValueError(
            f"{modifier.modifier_id}: this module composes only "
            f"{[t.value for t in DISCOVERY_TARGETS]}")
    return replace(modifier, magnitude=synthetic_magnitude(
        factor, note or f"stand-in for {modifier.missing_parameter}",
        parameter_id=modifier.missing_parameter))


# ══════════════════════════════════════════════════════════════════════════
# Composition
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class ModifiedDiscovery:
    """A baseline `DiscoveryModel` plus modifiers, resolved or refused.

    `model` is None whenever either discovery channel refuses, and that is
    load-bearing: handing back the unmodified baseline instead would be the
    exact defect this module exists to prevent. The direction survives the
    refusal, so a consumer can still render "usual care would probably find
    this sooner, and we cannot yet say how much sooner".
    """

    baseline: DiscoveryModel
    modifiers: tuple[DiscoveryModifier, ...] = ()
    condition: str = ""

    # ── partitioning ────────────────────────────────────────────────────
    @property
    def applicable(self) -> tuple[DiscoveryModifier, ...]:
        return tuple(m for m in self.modifiers if m.direction.applicable)

    def for_target(self, target: ModifierTarget
                   ) -> tuple[DiscoveryModifier, ...]:
        """Canonically ordered: by factor, then id.

        Sorting is not cosmetic. IEEE-754 multiplication is commutative but
        not associative, so folding three factors in registration order
        makes the last bit of the answer depend on which modality's builder
        ran first. Sorting removes that.
        """
        mods = [m for m in self.applicable if m.target is target]
        return tuple(sorted(
            mods, key=lambda m: ((m.magnitude.factor if m.magnitude
                                  else math.inf), m.modifier_id)))

    def _factors(self, target: ModifierTarget) -> tuple[float, ...] | None:
        """Ascending factors, or None when any modifier on this channel is
        unquantified."""
        mods = self.for_target(target)
        if any(m.quantification is Quantification.UNQUANTIFIED
               for m in mods):
            return None
        return tuple(m.magnitude.factor for m in mods if m.magnitude)

    def _saturating(self, target: ModifierTarget) -> DiscoveryModifier | None:
        """A QUANTIFIED zero factor on this channel, if one exists.

        WHY THIS IS ARITHMETIC AND NOT A PRECEDENCE RULE, which matters
        because a precedence ladder would weaken refusal everywhere and this
        does not. Both composed channels are products:

            discovery time     t    = base · f₁ · f₂ · …
            detection miss     miss = (1 − base) · f₁ · f₂ · …

        `Magnitude.__post_init__` requires every factor to be finite and
        `>= 0`. So if any factor is exactly 0, the product is 0 for EVERY
        admissible value of the remaining factors — including unknown ones.
        The channel is determined, and refusing it would be refusing to
        state a value that cannot be anything else.

        The case this exists for: an ACTIVE diagnosis means usual care has
        already found the condition, so its discovery time is 0 and its
        detection probability is 1 — by definition, not by estimate. An
        unquantified family-history modifier on the same channel cannot make
        a condition less than already-diagnosed.

        Note the asymmetry that keeps this conservative: saturation only
        determines the channel it saturates. Everything else still refuses.
        """
        for m in self.for_target(target):
            if (m.quantification is Quantification.QUANTIFIED
                    and m.magnitude is not None
                    and m.magnitude.factor == 0.0):
                return m
        return None

    @property
    def saturated_channels(self) -> tuple[str, ...]:
        """Channels pinned to a bound by a definitive zero factor."""
        return tuple(sorted(
            t.value for t in DISCOVERY_TARGETS if self._saturating(t)))

    # ── blockers ────────────────────────────────────────────────────────
    @property
    def unresolved_channels(self) -> tuple[str, ...]:
        """Every target carrying an unquantified modifier -- including the
        management channels this module does not compose. Declared, never
        dropped."""
        return tuple(sorted({
            m.target.value for m in self.applicable
            if m.quantification is Quantification.UNQUANTIFIED}))

    @property
    def missing_parameters(self) -> tuple[str, ...]:
        return tuple(sorted({
            m.missing_parameter for m in self.applicable
            if m.quantification is Quantification.UNQUANTIFIED
            and m.missing_parameter}))

    def _blockers_for(self, target: ModifierTarget) -> tuple[str, ...]:
        return tuple(sorted({
            m.missing_parameter for m in self.for_target(target)
            if m.quantification is Quantification.UNQUANTIFIED}))

    @property
    def caveats(self) -> tuple[str, ...]:
        return tuple(
            f"{m.source_modality}: unverified absence — nothing was recorded "
            f"for this condition, so the baseline (no-modifier) counterfactual "
            f"was used without confirmation"
            for m in self.modifiers if m.assumes_unverified_absence)

    @property
    def assumes_unverified_absence(self) -> bool:
        return any(m.assumes_unverified_absence for m in self.modifiers)

    @property
    def has_synthetic_magnitude(self) -> bool:
        return any(m.magnitude is not None and m.magnitude.is_synthetic
                   for m in self.modifiers)

    # ── the two composed channels ───────────────────────────────────────
    @property
    def usual_care_discovery_time(self) -> Quantity:
        target = ModifierTarget.USUAL_CARE_DISCOVERY_TIME
        base = self.baseline.usual_care_discovery_time
        if base is None:
            return unsupported(
                "no baseline usual-care discovery time to modify; a "
                "modifier is a factor and there is nothing to multiply")
        factors = self._factors(target)
        if factors is None:
            sat = self._saturating(target)
            if sat is not None:
                return modeled(0.0, provenance=(
                    f"DETERMINED BY SATURATION — {sat.modifier_id} "
                    f"({sat.magnitude.tier}) sets this channel's factor to "
                    f"0, and every factor is constrained finite and "
                    f"non-negative, so the product is 0 whatever the "
                    f"unresolved factors are ("
                    + ", ".join(self._blockers_for(target)) + ")"))
            return unsupported(
                "usual-care discovery time is modified by a factor that is "
                "not established: "
                + ", ".join(self._blockers_for(target)))
        t = float(base)
        for f in factors:
            t *= f
        return modeled(max(0.0, t), provenance=self._provenance(target))

    @property
    def usual_care_detection_probability(self) -> Quantity:
        target = ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY
        base = self.baseline.usual_care_detection_probability
        if base is None:
            return unsupported(
                "no baseline usual-care detection probability to modify; a "
                "modifier is a factor and there is nothing to multiply")
        factors = self._factors(target)
        if factors is None:
            sat = self._saturating(target)
            if sat is not None:
                return modeled(1.0, provenance=(
                    f"DETERMINED BY SATURATION — {sat.modifier_id} "
                    f"({sat.magnitude.tier}) sets the miss-probability "
                    f"factor to 0, so detection is certain whatever the "
                    f"unresolved factors are ("
                    + ", ".join(self._blockers_for(target)) + ")"))
            return unsupported(
                "usual-care detection probability is modified by a factor "
                "that is not established: "
                + ", ".join(self._blockers_for(target)))
        # Identity must be BIT-FOR-BIT, not merely close. Round-tripping
        # through the miss rate does not give it back: 1 - (1 - 0.42) is
        # 0.41999999999999993, so an empty modifier list would silently
        # perturb the baseline and `model == baseline` would be false for
        # every consumer that checks.
        if not factors:
            return modeled(float(base), provenance=self._provenance(target))
        miss = 1.0 - float(base)
        for f in factors:
            miss *= f
        return modeled(min(1.0, max(0.0, 1.0 - miss)),
                        provenance=self._provenance(target))

    @property
    def clamped(self) -> bool:
        """True when a detection factor drove p outside [0, 1] and was
        clipped. Reported because a clipped probability is a silently
        saturated model, and saturation hides the size of the input."""
        base = self.baseline.usual_care_detection_probability
        factors = self._factors(
            ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY)
        if base is None or not factors:
            return False
        miss = 1.0 - float(base)
        for f in factors:
            miss *= f
        return not (0.0 <= 1.0 - miss <= 1.0)

    def _provenance(self, target: ModifierTarget) -> str:
        mods = self.for_target(target)
        if not mods:
            return f"{MODIFIER_MODEL_VERSION}; unmodified baseline"
        return (f"{MODIFIER_MODEL_VERSION}; "
                + "; ".join(m.describe() for m in mods))

    @property
    def model(self) -> DiscoveryModel | None:
        """The modified `DiscoveryModel`, or None when either channel
        refuses. Never a fallback to the baseline."""
        t = self.usual_care_discovery_time
        p = self.usual_care_detection_probability
        if not (t.established and p.established):
            return None
        if (t.value == self.baseline.usual_care_discovery_time
                and p.value == self.baseline.usual_care_detection_probability):
            return self.baseline
        return replace(
            self.baseline, usual_care_discovery_time=t.value,
            usual_care_detection_probability=p.value,
            provenance=(f"{self.baseline.provenance} | modified: "
                        + "; ".join(m.describe() for m in self.applicable)))

    @property
    def magnitude_established(self) -> bool:
        return self.model is not None

    # ── directions, which always resolve ────────────────────────────────
    def direction_for(self, target: ModifierTarget) -> ModifierDirection:
        dirs = {m.direction for m in self.applicable if m.target is target}
        if not dirs:
            return ModifierDirection.NO_EFFECT
        if len(dirs) == 1:
            return dirs.pop()
        return ModifierDirection.INDETERMINATE

    @property
    def direction_on_genomic_discovery_value(self) -> ValueDirection:
        effects = {m.effect_on_genomic_discovery_value
                   for m in self.applicable if m.target in DISCOVERY_TARGETS}
        effects.discard(ValueDirection.UNCHANGED)
        if not effects:
            return ValueDirection.UNCHANGED
        if len(effects) == 1:
            return effects.pop()
        return ValueDirection.INDETERMINATE

    @property
    def management_need(self) -> ManagementNeed:
        """The strongest claim any modifier makes. HIGHER wins over
        UNCHANGED so an active diagnosis cannot be averaged away by a
        no-family-history identity sitting in the same bundle."""
        needs = {m.management_need for m in self.modifiers}
        for want in (ManagementNeed.HIGHER, ManagementNeed.LOWER,
                     ManagementNeed.UNCHANGED):
            if want in needs:
                return want
        return ManagementNeed.NOT_ASSESSED

    @property
    def management_channel_blockers(self) -> tuple[str, ...]:
        return tuple(sorted({
            m.missing_parameter for m in self.applicable
            if m.target in MANAGEMENT_TARGETS
            and m.quantification is Quantification.UNQUANTIFIED
            and m.missing_parameter}))

    def as_dict(self) -> dict:
        t, p = (self.usual_care_discovery_time,
                self.usual_care_detection_probability)
        return {
            "model_version": MODIFIER_MODEL_VERSION,
            "condition": self.condition,
            "modifier_ids": tuple(m.modifier_id for m in self.modifiers),
            "modifiers": [m.as_dict() for m in self.modifiers],
            "baseline_usual_care_discovery_time":
                self.baseline.usual_care_discovery_time,
            "baseline_usual_care_detection_probability":
                self.baseline.usual_care_detection_probability,
            "usual_care_discovery_time": t.as_dict(),
            "usual_care_detection_probability": p.as_dict(),
            "magnitude_established": self.magnitude_established,
            "clamped": self.clamped,
            "direction_usual_care_discovery_time": self.direction_for(
                ModifierTarget.USUAL_CARE_DISCOVERY_TIME).value,
            "direction_usual_care_detection_probability": self.direction_for(
                ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY).value,
            "direction_on_genomic_discovery_value":
                self.direction_on_genomic_discovery_value.value,
            "management_need": self.management_need.value,
            "unresolved_channels": self.unresolved_channels,
            "missing_parameters": self.missing_parameters,
            "management_channel_blockers": self.management_channel_blockers,
            "caveats": self.caveats,
            "assumes_unverified_absence": self.assumes_unverified_absence,
        }


def compose_discovery(baseline: DiscoveryModel,
                      modifiers: tuple[DiscoveryModifier, ...] = (),
                      condition: str = "") -> ModifiedDiscovery:
    """Apply modifiers to a baseline usual-care counterfactual.

    Deterministic and order-independent by construction, not by luck: see
    `ModifiedDiscovery.for_target`.
    """
    return ModifiedDiscovery(baseline=baseline,
                             modifiers=tuple(modifiers), condition=condition)


# ══════════════════════════════════════════════════════════════════════════
# Attribution through the modifiers
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class ModifiedAttribution:
    """`AttributionV2` run on a modified counterfactual -- or a refusal.

    Reports discovery value and management value as two independent
    quantities that can resolve independently, because the flagship result
    of this module is that an already-diagnosed person is worth less to
    SEQUENCE and not one dollar less to TREAT.
    """

    pathway_id: str
    discovery: ModifiedDiscovery
    effect: InterventionEffect
    baseline_event_hazard: float | None = None
    horizon_years: float = 30.0
    discount_rate: float = 0.03
    wtp_per_qaly: float = _param_value("wtp_per_qaly")
    synthetic: bool = True
    notes: str = ""

    MODEL_VERSION = MODIFIER_MODEL_VERSION

    @property
    def is_synthetic(self) -> bool:
        return self.synthetic or self.discovery.has_synthetic_magnitude

    # ── discovery value ─────────────────────────────────────────────────
    @property
    def attribution(self) -> AttributionV2 | None:
        m = self.discovery.model
        if m is None:
            return None
        return AttributionV2(
            pathway_id=self.pathway_id, discovery=m, effect=self.effect,
            baseline_event_hazard=self.baseline_event_hazard,
            horizon_years=self.horizon_years,
            discount_rate=self.discount_rate,
            wtp_per_qaly=self.wtp_per_qaly, synthetic=self.is_synthetic,
            notes=self.notes)

    def _discovery_q(self, attr_name: str) -> Quantity:
        a = self.attribution
        if a is None:
            missing = self.discovery.missing_parameters
            return unsupported(
                "the usual-care counterfactual could not be composed; "
                "magnitudes are not established for: "
                + (", ".join(missing) if missing
                   else "an incomplete baseline discovery model")
                + ". The unmodified baseline was NOT substituted: it is the "
                  "answer for someone with none of these clinical facts.")
        q: Quantity = getattr(a, attr_name)
        if not q.established:
            return q
        return modeled(q.value, provenance=(
            f"{q.provenance}; modifiers=["
            + "; ".join(m.describe() for m in self.discovery.applicable)
            + "]"))

    @property
    def genomic_incremental_nmb(self) -> Quantity:
        return self._discovery_q("genomic_incremental_nmb")

    @property
    def incremental_qalys(self) -> Quantity:
        return self._discovery_q("incremental_qalys")

    @property
    def incremental_life_years(self) -> Quantity:
        return self._discovery_q("incremental_life_years")

    # ── management value, computed on its OWN channels ──────────────────
    @property
    def management_nmb(self) -> Quantity:
        """Value of the management pathway itself: treat from discovery vs
        never treat. Independent of the usual-care channels by construction
        -- the usual-care arm is weighted to zero -- so it resolves or
        refuses on its own evidence.

        Refuses whenever a management channel carries an unquantified
        modifier. Reporting the undiagnosed baseline's management value for
        a prevalent-disease cohort is the same defect as passing the
        unmodified discovery baseline through, one channel over.
        """
        blockers = self.discovery.management_channel_blockers
        if blockers:
            return unsupported(
                "management value is modified by factors that are not "
                "established: " + ", ".join(blockers))
        if self.baseline_event_hazard is None:
            return unsupported("no baseline event hazard for this pathway")
        b = self.discovery.baseline
        # `DiscoveryModel.complete` requires a discovery time even though it
        # is inert at p=0 (the detected arm gets weight zero), so pass one.
        t2 = (b.usual_care_discovery_time
              if b.usual_care_discovery_time is not None
              else b.genomic_discovery_time)
        a = AttributionV2(
            pathway_id=f"{self.pathway_id}::management",
            discovery=DiscoveryModel(
                genomic_discovery_time=b.genomic_discovery_time,
                usual_care_discovery_time=t2,
                usual_care_detection_probability=0.0,
                genomic_detection_probability=1.0,
                timing_basis=b.timing_basis,
                provenance="management value: treat-from-discovery vs "
                           "never-treated; usual-care arm weighted to zero"),
            effect=self.effect,
            baseline_event_hazard=self.baseline_event_hazard,
            horizon_years=self.horizon_years,
            discount_rate=self.discount_rate,
            wtp_per_qaly=self.wtp_per_qaly, synthetic=self.is_synthetic)
        q = a.genomic_incremental_nmb
        if not q.established:
            return q
        return modeled(q.value, provenance=(
            f"MANAGEMENT VALUE (not a discovery differential); "
            f"{q.provenance}"))

    # ── always available, number or not ─────────────────────────────────
    @property
    def direction_on_genomic_discovery_value(self) -> ValueDirection:
        return self.discovery.direction_on_genomic_discovery_value

    @property
    def management_need(self) -> ManagementNeed:
        return self.discovery.management_need

    def as_dict(self) -> dict:
        return {
            "pathway_id": self.pathway_id,
            "model_version": MODIFIER_MODEL_VERSION,
            "attribution_model_version": AttributionV2.MODEL_VERSION,
            "discovery": self.discovery.as_dict(),
            "genomic_incremental_nmb": self.genomic_incremental_nmb.as_dict(),
            "incremental_qalys": self.incremental_qalys.as_dict(),
            "incremental_life_years":
                self.incremental_life_years.as_dict(),
            "management_nmb": self.management_nmb.as_dict(),
            "direction_on_genomic_discovery_value":
                self.direction_on_genomic_discovery_value.value,
            "management_need": self.management_need.value,
            "horizon_years": self.horizon_years,
            "discount_rate": self.discount_rate,
            "synthetic": self.is_synthetic,
            "notes": self.notes,
        }


# ══════════════════════════════════════════════════════════════════════════
# Section 7 — building modifiers from a DIAGNOSIS
# ══════════════════════════════════════════════════════════════════════════

_ALREADY_DISCOVERED_BASIS = (
    "the condition is recorded as a diagnosis, so usual care has already "
    "discovered it; T2 = 0 and p = 1 are facts about the record, not "
    "estimated effect sizes")

#: `known_to_care_system` is deliberately NOT used to drive these mappings.
#: It returns True for ACTIVE, HISTORY, RESOLVED **and** SUSPECTED, and those
#: four do not share a counterfactual: the same file's `DiagnosisStatus`
#: docstring says a RESOLVED diagnosis puts someone "back in the undiagnosed
#: population for discovery purposes", and hedges SUSPECTED as
#: "correspondingly smaller", not zero. The boolean is a useful coarse
#: screen; using it here would flatten three answers into one.


def _on_the_books(condition: str, status: DiagnosisStatus,
                  need: ManagementNeed, state_parameter: str,
                  state_rationale: str,
                  evidence: str) -> tuple[DiscoveryModifier, ...]:
    """ACTIVE and HISTORY: the diagnosis exists, so discovery has happened.

    Both channels get a definitional factor of 0.0 -- T2 -> 0 and, because
    detection factors multiply the MISS probability, p -> 1. Zero absorbs,
    so this survives composition with any other modifier without needing a
    single special case downstream.
    """
    tag = status.value
    return (
        DiscoveryModifier(
            modifier_id=f"dx.{tag}.discovery_time",
            target=ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
            direction=ModifierDirection.DECREASE,
            rationale=_ALREADY_DISCOVERED_BASIS,
            source_modality="diagnoses", condition=condition,
            magnitude=definitional_magnitude(
                0.0, _ALREADY_DISCOVERED_BASIS,
                parameter_id=f"definitional.diagnosis_{tag}.discovery_time"),
            management_need=need),
        DiscoveryModifier(
            modifier_id=f"dx.{tag}.detection_probability",
            target=ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
            direction=ModifierDirection.INCREASE,
            rationale=_ALREADY_DISCOVERED_BASIS,
            source_modality="diagnoses", condition=condition,
            magnitude=definitional_magnitude(
                0.0, _ALREADY_DISCOVERED_BASIS,
                parameter_id=f"definitional.diagnosis_{tag}."
                             f"detection_probability"),
            management_need=need),
        DiscoveryModifier(
            modifier_id=f"dx.{tag}.disease_state",
            target=ModifierTarget.EXISTING_DISEASE_STATE,
            direction=ModifierDirection.INCREASE,
            rationale=state_rationale,
            source_modality="diagnoses", condition=condition,
            missing_parameter=state_parameter, evidence_needed=evidence,
            management_need=need,
            notes="AttributionV2._simulate starts every cohort at "
                  "p_well = 1.0, so a prevalent-disease starting state "
                  "cannot be expressed at all today"),
    )


def _direction_only(condition: str, tag: str, time_parameter: str,
                    probability_parameter: str, rationale: str,
                    evidence: str, need: ManagementNeed,
                    direction_time: ModifierDirection,
                    direction_probability: ModifierDirection,
                    ) -> tuple[DiscoveryModifier, ...]:
    """Both discovery channels move; neither magnitude is registered."""
    return (
        DiscoveryModifier(
            modifier_id=f"dx.{tag}.discovery_time",
            target=ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
            direction=direction_time, rationale=rationale,
            source_modality="diagnoses", condition=condition,
            missing_parameter=time_parameter, evidence_needed=evidence,
            management_need=need),
        DiscoveryModifier(
            modifier_id=f"dx.{tag}.detection_probability",
            target=ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
            direction=direction_probability, rationale=rationale,
            source_modality="diagnoses", condition=condition,
            missing_parameter=probability_parameter,
            evidence_needed=evidence, management_need=need),
    )


def diagnosis_modifiers(context: ClinicalStateContext, condition: str
                        ) -> tuple[DiscoveryModifier, ...]:
    """How a recorded diagnosis changes the usual-care counterfactual.

    Driven entirely by `DiagnosisStatus`. Every status maps to at least one
    modifier -- a status that fell through to an empty bundle would silently
    become the undiagnosed answer, which is the most expensive possible
    default.
    """
    d = context.diagnosis(condition)

    if d is None:
        # No entry. Note this is NOT "asked and absent": `ClinicalStateContext`
        # has no `Diagnosis`-side analogue of `FamilyHistory.history_taken`,
        # so "somebody assessed this condition and found nothing" is
        # unrepresentable. `has_modality("diagnoses")` would not help --
        # a recorded hypertension says nothing about hemochromatosis.
        # The baseline IS the no-recorded-modifier population, so identity
        # is right; the caveat is what keeps it honest.
        return (DiscoveryModifier(
            modifier_id="dx.absent.record",
            target=ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
            direction=ModifierDirection.NO_EFFECT,
            rationale="no diagnosis is recorded for this condition, so the "
                      "baseline usual-care counterfactual applies unchanged",
            source_modality="diagnoses", condition=condition,
            management_need=ManagementNeed.UNCHANGED,
            assumes_unverified_absence=True,
            notes="the diagnoses modality cannot express 'asked and "
                  "absent'; this identity is assumed, not confirmed"),)

    status = d.status

    if status is DiagnosisStatus.ACTIVE:
        return _on_the_books(
            condition, status, ManagementNeed.HIGHER,
            state_parameter="starting_state_distribution_in_prevalent_"
                            "active_disease",
            state_rationale="an active diagnosis means the person already "
                            "occupies the disease state; the model's well-"
                            "state start is wrong for them and the size of "
                            "that error is unregistered",
            evidence="a prospective cohort of the diagnosed population "
                     "reporting the distribution of disease stage / "
                     "complication status at the time of diagnosis")

    if status is DiagnosisStatus.HISTORY:
        # NOT_ASSESSED, not UNCHANGED. UNCHANGED is a positive claim that
        # management need is no higher, and the rationale below says the
        # opposite -- the current state is not recoverable from the status.
        # Asserting UNCHANGED here would be this module's own unknown-is-not-
        # negative defect, one field wide.
        return _on_the_books(
            condition, status, ManagementNeed.NOT_ASSESSED,
            state_parameter="starting_state_distribution_after_documented_"
                            "diagnosis_history",
            state_rationale="a documented past diagnosis means the care "
                            "system has the condition on its books, but the "
                            "current state -- resolved, quiescent, treated -- "
                            "is not recoverable from the status alone",
            evidence="a longitudinal cohort linking a historical diagnosis "
                     "code to current disease state")

    if status is DiagnosisStatus.RESOLVED:
        return _direction_only(
            condition, "resolved",
            time_parameter="usual_care_time_to_rediscovery_after_resolved_"
                           "diagnosis",
            probability_parameter="usual_care_redetection_probability_after_"
                                  "resolved_diagnosis",
            rationale="a resolved diagnosis puts the person back in the "
                      "undiagnosed population for DISCOVERY purposes, but "
                      "the care system carries a prior and will investigate "
                      "recurrence faster than it would a first presentation",
            evidence="a cohort of resolved diagnoses followed for "
                     "re-detection, reporting time-to-rediagnosis against "
                     "matched never-diagnosed controls",
            need=ManagementNeed.UNCHANGED,
            direction_time=ModifierDirection.DECREASE,
            direction_probability=ModifierDirection.INCREASE)

    if status is DiagnosisStatus.SUSPECTED:
        return _direction_only(
            condition, "suspected",
            time_parameter="usual_care_time_to_diagnosis_during_an_open_"
                           "workup",
            probability_parameter="usual_care_workup_closure_probability",
            rationale="a workup is open, so usual care is already looking; "
                      "the genomic discovery advantage is correspondingly "
                      "smaller but not zero -- open workups do not all close "
                      "with the diagnosis",
            evidence="an audit of open diagnostic workups reporting what "
                     "fraction close with the suspected diagnosis and the "
                     "distribution of time to closure",
            need=ManagementNeed.UNCHANGED,
            direction_time=ModifierDirection.DECREASE,
            direction_probability=ModifierDirection.INCREASE)

    if status is DiagnosisStatus.RULED_OUT:
        # Two readings, both plausible, neither registered: a closed negative
        # workup may delay re-investigation, or the exclusion may simply have
        # been correct. A guessed sign is worse than no sign, because a
        # consumer cannot tell a guess from a finding.
        return _direction_only(
            condition, "ruled_out",
            time_parameter="usual_care_time_to_reinvestigation_after_a_"
                           "negative_workup",
            probability_parameter="usual_care_reinvestigation_probability_"
                                  "after_a_negative_workup",
            rationale="the care system considered this condition and "
                      "excluded it; whether a closed workup delays "
                      "re-investigation in someone genuinely predisposed, or "
                      "the exclusion was simply right, is not established -- "
                      "so the SIGN is refused, not just the magnitude",
            evidence="a diagnostic-error cohort measuring re-investigation "
                     "rates after a negative workup in people subsequently "
                     "confirmed to have the condition",
            need=ManagementNeed.NOT_ASSESSED,
            direction_time=ModifierDirection.INDETERMINATE,
            direction_probability=ModifierDirection.INDETERMINATE)

    # DiagnosisStatus.UNKNOWN — an entry exists and nobody recorded the
    # tense. Every tense above implies a different counterfactual, and one of
    # them (ACTIVE) drives the answer to zero, so guessing is not available.
    # What is missing here is a RECORD FIELD, not a study.
    return _direction_only(
        condition, "unknown_tense",
        time_parameter="diagnosis_status.tense_unrecorded.discovery_time",
        probability_parameter="diagnosis_status.tense_unrecorded."
                              "detection_probability",
        rationale="this condition is written into the record with no tense; "
                  "ACTIVE, RESOLVED, SUSPECTED and RULED_OUT imply four "
                  "different counterfactuals and the record does not say "
                  "which applies. UNKNOWN is not 'no diagnosis confirmed'",
        evidence="a record query rather than a study: resolve the diagnosis "
                 "status in the source system",
        need=ManagementNeed.NOT_ASSESSED,
        direction_time=ModifierDirection.INDETERMINATE,
        direction_probability=ModifierDirection.INDETERMINATE)


# ══════════════════════════════════════════════════════════════════════════
# Section 8 — building modifiers from FAMILY HISTORY
# ══════════════════════════════════════════════════════════════════════════

def _family_history_pair(condition: str, tag: str, rationale: str,
                         evidence: str) -> tuple[DiscoveryModifier, ...]:
    """Both discovery channels, plus the residual-risk channel.

    Directions only. `FamilyHistoryStrength`'s own docstring already states
    the position this implements: the direction is well established, the
    magnitude is registered nowhere, and inventing "strong family history
    reduces genomic incremental value by 40%" is the kind of number this
    codebase exists to refuse.
    """
    return (
        DiscoveryModifier(
            modifier_id=f"fh.{tag}.discovery_time",
            target=ModifierTarget.USUAL_CARE_DISCOVERY_TIME,
            direction=ModifierDirection.DECREASE, rationale=rationale,
            source_modality="family_history", condition=condition,
            missing_parameter=f"usual_care_time_to_detection_ratio_given_"
                              f"{tag}_family_history",
            evidence_needed=evidence),
        DiscoveryModifier(
            modifier_id=f"fh.{tag}.detection_probability",
            target=ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
            direction=ModifierDirection.INCREASE, rationale=rationale,
            source_modality="family_history", condition=condition,
            missing_parameter=f"usual_care_detection_probability_given_"
                              f"{tag}_family_history",
            evidence_needed=evidence),
        DiscoveryModifier(
            modifier_id=f"fh.{tag}.baseline_risk",
            target=ModifierTarget.BASELINE_RISK,
            direction=ModifierDirection.INCREASE,
            rationale="affected relatives carry shared polygenic background "
                      "and shared environment beyond the monogenic variant "
                      "already modeled, so the person's baseline event "
                      "hazard is not the genotype-only hazard",
            source_modality="family_history", condition=condition,
            missing_parameter=f"residual_familial_risk_beyond_genotype_given_"
                              f"{tag}_family_history",
            evidence_needed="a family-based cohort reporting residual "
                            "relative risk after conditioning on the "
                            "measured genotype",
            management_need=ManagementNeed.HIGHER),
    )


def family_history_modifiers(context: ClinicalStateContext, condition: str
                             ) -> tuple[DiscoveryModifier, ...]:
    """How a pedigree changes the usual-care counterfactual.

    Driven entirely by `FamilyHistoryStrength`, which is a STRUCTURAL
    pedigree classification (how many relatives, how close, how young) and
    carries no effect sizes. The classification is exactly the right input:
    it is what determines who gets referred into surveillance, and being in
    surveillance is the whole mechanism by which usual care gets there first.
    """
    strength = context.family_history_strength(condition)

    if strength is FamilyHistoryStrength.NOT_RECORDED:
        return (DiscoveryModifier(
            modifier_id="fh.not_recorded",
            target=ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
            direction=ModifierDirection.NO_EFFECT,
            rationale="no family history was taken, so the baseline "
                      "(no-modifier) usual-care counterfactual applies "
                      "unchanged",
            source_modality="family_history", condition=condition,
            assumes_unverified_absence=True,
            notes="NOT_RECORDED is not CONFIRMED_ABSENT: nobody asked, and "
                  "an unrecorded family history is not an absent one"),)

    if strength is FamilyHistoryStrength.CONFIRMED_ABSENT:
        return (DiscoveryModifier(
            modifier_id="fh.confirmed_absent",
            target=ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY,
            direction=ModifierDirection.NO_EFFECT,
            rationale="a family history was taken and was negative, so there "
                      "is no pedigree to raise usual-care suspicion; this is "
                      "the one family-history state that may support a "
                      "negative conclusion",
            source_modality="family_history", condition=condition,
            assumes_unverified_absence=False),)

    if strength is FamilyHistoryStrength.WEAK:
        # `elevates_usual_care_suspicion` is False here, and that means
        # "below the REFERRAL threshold" -- not "measured to have no effect".
        # Emitting a quantified zero would be the Run 03 conflation again:
        # a zero is a modeled claim that the effect is nil, a null is an
        # admission that nothing is established.
        return _family_history_pair(
            condition, "sub_referral_threshold",
            rationale="second- or third-degree relatives only, which does "
                      "not cross a referral threshold. A recorded pedigree "
                      "can only raise usual-care suspicion, never lower it, "
                      "so the sign holds; the effect may be negligible, "
                      "which is a reason to measure it, not to assume zero",
            evidence="a primary-care records cohort comparing "
                     "time-to-diagnosis and detection rates for "
                     "sub-threshold pedigrees against confirmed-absent "
                     "controls")

    if strength is FamilyHistoryStrength.MODERATE:
        return _family_history_pair(
            condition, "one_first_degree_relative",
            rationale="one affected first-degree relative at any age. Many "
                      "guidelines start surveillance here, so usual care is "
                      "more likely to look and likely to look sooner",
            evidence="a prospective or registry-linked cohort of people with "
                     "one affected first-degree relative and no genomic "
                     "testing, reporting detection rate and time to "
                     "diagnosis against matched controls")

    return _family_history_pair(
        condition, "referral_threshold",
        rationale="two or more affected relatives, or one first-degree "
                  "relative diagnosed young -- the pattern that triggers a "
                  "referral. The person is in a surveillance program, so "
                  "usual care is substantially more likely to get there "
                  "first and the genomic discovery advantage shrinks",
        evidence="a prospective cohort of referral-threshold pedigrees "
                 "without genomic testing, reporting cumulative detection "
                 "and a time-to-diagnosis ratio (accelerated-failure-time "
                 "or median ratio) against matched no-family-history "
                 "controls")


def context_modifiers(context: ClinicalStateContext, condition: str
                      ) -> tuple[DiscoveryModifier, ...]:
    """Every modifier both modalities produce for one condition.

    Order here is irrelevant to the answer -- `compose_discovery` sorts
    before folding -- but it is stable so the audit trail reads the same
    way twice.
    """
    return (diagnosis_modifiers(context, condition)
            + family_history_modifiers(context, condition))
