# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Biology -> genotype state -> actionability, upstream of all economics.

WHY THIS LAYER EXISTS. Economic routing used to be decided by where a record
happened to live. A variant sitting in `risk/carrier.py` was a "carrier"
finding, so a cost-of-illness key was chosen for it and arithmetic followed.
Three measured failures came out of that one cause:

  * PTPN22 R620W -- a susceptibility allele with no intervention pathway --
    inherited a broad-autoimmunity disease anchor and was valued at $3,705.
  * CHEK2 I157T -- moderate penetrance, below the effect size at which
    surveillance guidance changes -- inherited the GENERIC pathogenic anchor
    at $3,900.
  * heterozygous and homozygous states produced byte-identical figures
    ($3,705 == $3,705, $3,900 == $3,900), because the cost anchor was chosen
    per CONDITION and never consulted the genotype.

The mechanism was a hand-maintained tuple, `_NOT_A_CARRIER_STATE`, holding
exactly one disease-string prefix. Celiac was on it. PTPN22, equally not a
carrier state, was not.

THE FOUR QUESTIONS, KEPT SEPARATE. Collapsing any pair of these is what
produced the failures above:

    the variant is real
      != the genotype state is what we think it is
      != the disease risk is clinically meaningful
      != an intervention is indicated
      != this route owns the pathway
      != GenomeLens has parameters that fit

Each gets its own type here. A finding may be genuinely guideline-indicated
and still yield no dollars -- because another route owns it, or because no
applicable parameter exists. Those are different sentences and the output has
to be able to say either.

WHAT THIS MODULE IS NOT. It holds no per-variant data and no economics. The
vocabulary and the resolvers live here; the 50 declarations live in
`risk/carrier_clinical.py`; `EconEligibility` lives in `econ/pathway.py` beside
the `EconStatus` values it emits.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


# ══════════════════════════════════════════════════════════════════════════
# 1. INTRINSIC BIOLOGY
# ══════════════════════════════════════════════════════════════════════════

class InheritanceMode(Enum):
    """Structured replacement for a free-text field.

    The carrier table's own `inheritance` column holds 15 distinct strings
    across 42 disease rows, and several are not inheritance modes at all:
    "autosomal dominant susceptibility" welds a mode to a risk statement,
    "single positive copy contraindicates" is a prescribing rule, and
    "autosomal recessive; heterozygotes have PD risk" packs two different
    genotype interpretations into one string. None of it was machine-readable,
    which is why economics could not consult it.
    """

    AUTOSOMAL_RECESSIVE = "autosomal_recessive"
    AUTOSOMAL_DOMINANT = "autosomal_dominant"
    AUTOSOMAL_CODOMINANT = "autosomal_codominant"
    """Both alleles contribute measurably. SERPINA1 MZ has an intermediate
    AAT level -- neither a silent carrier nor the ZZ phenotype -- so forcing
    it into either loses the finding."""

    SEMI_DOMINANT = "semi_dominant"
    X_LINKED_RECESSIVE = "x_linked_recessive"
    X_LINKED_DOMINANT = "x_linked_dominant"
    SUSCEPTIBILITY = "susceptibility"
    """Not a Mendelian mode. Separate so it cannot reach a carrier or affected
    state through the same code path."""

    PGX_HAPLOTYPE = "pgx_haplotype"
    COMPLEX = "complex"
    UNKNOWN = "unknown"

    @property
    def is_x_linked(self) -> bool:
        return self in (InheritanceMode.X_LINKED_RECESSIVE,
                        InheritanceMode.X_LINKED_DOMINANT)


class PenetranceClass(Enum):
    """How often the genotype produces the phenotype.

    Independent of inheritance mode, and it is penetrance -- not mode -- that
    decides whether a dominant heterozygote is a patient or a person with a
    risk factor. CHEK2 I157T and BRCA1 185delAG are both autosomal dominant;
    only one changes management.
    """

    HIGH = "high"
    MODERATE = "moderate"
    INCOMPLETE = "incomplete"
    LOW_OR_UNKNOWN = "low_or_unknown"
    NOT_APPLICABLE = "not_applicable"


class SignificanceState(Enum):
    """What the variant does molecularly, kept apart from inheritance.

    Inheritance semantics alone are not enough to interpret a genotype: an
    autosomal-recessive variant of uncertain significance is not a carrier
    finding just because the arithmetic of dosage works out.
    """

    PATHOGENIC = "pathogenic"
    LIKELY_PATHOGENIC = "likely_pathogenic"
    RISK_ALLELE = "risk_allele"
    MILD_OR_MODIFYING = "mild_or_modifying"
    UNCERTAIN_SIGNIFICANCE = "uncertain_significance"
    MODIFIER_DEPENDENT = "modifier_dependent"
    """Interpretation requires a modifier this pipeline does not observe.
    CFTR R117H needs poly-T (5T/7T/9T) phase, which no chip and no
    small-variant callset here provides, so it must not be read as an
    ordinary resolved recessive allele."""

    PGX_RELEVANT = "pgx_relevant"
    """Drug-response relevance, independent of pathogenicity -- ClinVar
    records the two separately, and a benign coding record does not diminish
    a star allele."""

    IDENTITY_BLOCKED = "identity_blocked"
    """The stored identity is unresolved or provably wrong. Reported as such
    rather than interpreted; inheritance semantics cannot rescue a variant we
    have not correctly identified."""


# ══════════════════════════════════════════════════════════════════════════
# 2. OBSERVED GENOTYPE
# ══════════════════════════════════════════════════════════════════════════

class Sex(Enum):
    """Needed for X-linked loci, and honest about not knowing.

    On chrX a single ALT allele means different things in a male and a female,
    and no amount of downstream logic can recover which without this.
    """

    MALE = "male"
    FEMALE = "female"
    UNKNOWN = "unknown"


class PhaseState(Enum):
    """The phase of two pathogenic alleles in one gene: whether they sit on opposite chromosomes (an affected genotype in a recessive condition) or on the same one (a carrier).

    THREE STATES, because a bare "phase known" cannot say which. It was read as "trans" (affected) by the recessive branch and as "no compound question" by the codominant one, and a
    read-backed call (`core/read_phasing`, lane B, B16) that finds the two alleles in CIS had no way to arrive: handing it over as `phase_known=True` would have called a carrier
    affected. The values are the strings the read-backed phasing writes, so its call converts with `PhaseState(call.status)`. UNKNOWN is the absence of a call, never a default for
    cis or trans: it is what keeps a candidate a candidate.
    """

    UNKNOWN = "unknown"
    TRANS = "trans"
    CIS = "cis"

    @classmethod
    def parse(cls, value: object) -> PhaseState | None:
        """The state a recorded call names, or None when it names none (an unrecognized string is no call, and no call asserts nothing)."""
        try:
            return cls(str(value).strip().lower())
        except ValueError:
            return None


@dataclass(frozen=True)
class GenotypeObservation:
    """What was actually seen, as explicit inputs rather than assumptions.

    `ploidy` is a field because the previous genotype parser assumed two
    characters. A hemizygous male G6PD call does not fit a two-character
    diploid string, which is how a deficient male could end up with no verdict
    at all -- the parser had nowhere to put a haploid observation.
    """

    allele_count: int | None = None
    """Copies of the DECLARED allele. None means not observed, which is not
    the same as zero."""

    ploidy: int | None = None
    """Copies of the locus present. None means unknown -- do not default to 2
    on a sex chromosome."""

    sex: Sex = Sex.UNKNOWN
    modifiers_resolved: bool = False
    """Whether a MODIFIER_DEPENDENT variant's required modifier was actually
    observed. Defaults False: absence of a modifier call is not resolution."""

    other_pathogenic_alleles_in_gene: int = 0
    """Distinct OTHER pathogenic alleles called in the same gene. Drives the
    compound-heterozygote question, which a per-variant resolver cannot
    answer."""

    phase_known: bool = False
    """LEGACY and direction-less: read as "trans" in the recessive branch and as "no compound question" in the codominant one, exactly as it always was. Use `phase`."""

    phase: PhaseState | None = None
    """The phase of this variant and the other pathogenic allele(s) in its gene. When given it governs and `phase_known` is ignored; None leaves the legacy flag in charge."""

    evidence_state: str = ""

    @property
    def observed(self) -> bool:
        return self.allele_count is not None

    @property
    def effective_ploidy(self) -> int | None:
        return self.ploidy


# ══════════════════════════════════════════════════════════════════════════
# 3. CLINICAL STATE
# ══════════════════════════════════════════════════════════════════════════

class ClinicalState(Enum):
    """What the genotype means for the sequenced person.

    Resolved from declaration + observation, never from which module the
    record came from.
    """

    RECESSIVE_CARRIER = "recessive_carrier"
    RECESSIVE_AFFECTED = "recessive_affected"
    COMPOUND_HET_CANDIDATE = "compound_het_candidate"
    """Two pathogenic alleles in one gene with phase unknown. Neither an
    affected state nor two independent carrier states -- and specifically not
    two carrier values to be summed."""

    CODOMINANT_INTERMEDIATE = "codominant_intermediate"
    """A measurable intermediate phenotype. SERPINA1 MZ belongs here; calling
    it a silent carrier understates it and calling it affected overstates
    it."""

    DOMINANT_PATHOGENIC_HET = "dominant_pathogenic_het"
    DOMINANT_RISK_HET = "dominant_risk_het"
    """Dominant mode, moderate or incomplete penetrance. CHEK2 I157T lives
    here, and this boundary is what lets I157T be excluded without disabling a
    truncating CHEK2 variant."""

    SUSCEPTIBILITY_ALLELE = "susceptibility_allele"
    X_LINKED_HEMIZYGOUS_AFFECTED = "x_linked_hemizygous_affected"
    X_LINKED_HOMOZYGOUS_AFFECTED = "x_linked_homozygous_affected"
    X_LINKED_HETEROZYGOUS_FEMALE = "x_linked_heterozygous_female"
    """Deliberately not called "carrier". X-linked heterozygous females show
    variable expression through skewed X-inactivation -- G6PD-deficient
    heterozygotes exist -- so a flat carrier label would assert an unaffected
    phenotype the data does not support."""

    PGX = "pgx"
    MODIFIER_ALLELE = "modifier_allele"
    UNCERTAIN = "uncertain"
    IDENTITY_BLOCKED = "identity_blocked"
    NOT_OBSERVED = "not_observed"
    """No genotype was seen. Distinct from a zero allele count, which is a
    real observation of absence."""

    @property
    def is_affected_state(self) -> bool:
        return self in (ClinicalState.RECESSIVE_AFFECTED,
                        ClinicalState.X_LINKED_HEMIZYGOUS_AFFECTED,
                        ClinicalState.X_LINKED_HOMOZYGOUS_AFFECTED)

    @property
    def is_x_linked_state(self) -> bool:
        return self in (ClinicalState.X_LINKED_HEMIZYGOUS_AFFECTED,
                        ClinicalState.X_LINKED_HOMOZYGOUS_AFFECTED,
                        ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE)

    @property
    def may_carry_individual_health_value(self) -> bool:
        """Whether the state can EVER support individual-health value.

        A gate, not a grant: passing here still requires an indicated
        intervention, an owning route, and applicable parameters. Carrier and
        susceptibility states are excluded outright -- the first because the
        sequenced person is not the patient, the second because an
        association is not an intervention.
        """
        return self in (ClinicalState.RECESSIVE_AFFECTED,
                        ClinicalState.CODOMINANT_INTERMEDIATE,
                        ClinicalState.DOMINANT_PATHOGENIC_HET,
                        ClinicalState.DOMINANT_RISK_HET,
                        ClinicalState.X_LINKED_HEMIZYGOUS_AFFECTED,
                        ClinicalState.X_LINKED_HOMOZYGOUS_AFFECTED,
                        ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE,
                        ClinicalState.PGX)

    @property
    def may_carry_reproductive_value(self) -> bool:
        return self in (ClinicalState.RECESSIVE_CARRIER,
                        ClinicalState.RECESSIVE_AFFECTED,
                        ClinicalState.CODOMINANT_INTERMEDIATE,
                        ClinicalState.COMPOUND_HET_CANDIDATE,
                        ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE)


# ══════════════════════════════════════════════════════════════════════════
# 4. ACTIONABILITY
# ══════════════════════════════════════════════════════════════════════════

class Actionability(Enum):
    """Whether identifying this state changes management, and on what basis.

    Resolved FROM a clinical state rather than encoded into one, so that a
    single variant can be highly actionable in its affected state and not
    actionable at all in its carrier state without needing two variants.
    """

    GUIDELINE_INDICATED = "guideline_indicated"
    CONDITIONAL_ON_CONTEXT = "conditional_on_context"
    """Management changes only under a trigger -- surgery, pregnancy, estrogen
    exposure, a specific drug, an oxidative challenge. Real, and not
    unconditional present value."""

    BELOW_ACTIONABILITY_THRESHOLD = "below_actionability_threshold"
    """The association is real and the effect size does not reach the point
    at which guidance changes."""

    GUIDELINE_RECOMMENDS_AGAINST = "guideline_recommends_against"
    """Stronger than absence of a recommendation. EGAPP recommends against
    testing asymptomatic Factor V Leiden relatives for primary prophylaxis
    because the bleeding-harm arm dominates, so booking a benefit inverts the
    evidence."""

    NO_KNOWN_INTERVENTION = "no_known_intervention"
    ALREADY_ASCERTAINED = "already_ascertained"
    """The information is real, actionable and not new -- newborn screening
    already identifies PKU, MSUD, galactosemia and MCADD at birth, so an adult
    genomic report is not the ascertaining test and cannot claim the averted
    burden."""

    NOT_ASSESSED = "not_assessed"

    @property
    def supports_value(self) -> bool:
        return self is Actionability.GUIDELINE_INDICATED

    @property
    def is_clinically_actionable(self) -> bool:
        """Real clinical actionability, independent of whether THIS route may
        book it. Needed for the false-negative inventory: a finding owned
        elsewhere is still actionable, and reporting it as unactionable would
        be its own false negative."""
        return self in (Actionability.GUIDELINE_INDICATED,
                        Actionability.CONDITIONAL_ON_CONTEXT,
                        Actionability.ALREADY_ASCERTAINED)


@dataclass(frozen=True)
class ActionabilityAssessment:
    """An actionability verdict with its reasoning and source attached."""

    actionability: Actionability = Actionability.NOT_ASSESSED
    basis: str = ""
    source: str = ""
    trigger: str = ""
    """For CONDITIONAL_ON_CONTEXT: the trigger that makes it apply."""

    @property
    def supports_value(self) -> bool:
        return self.actionability.supports_value


# ══════════════════════════════════════════════════════════════════════════
# 5. ROUTE OWNERSHIP
# ══════════════════════════════════════════════════════════════════════════

class PathwayOwner(Enum):
    """Which production route owns a pathway's economics.

    Detection and ownership are different jobs. The carrier panel may
    correctly DETECT HLA-B*57:01 while the PGx route owns abacavir avoidance;
    creating a second economic pathway from the detection would double-count a
    single clinical decision.

    This is not hypothetical. BRCA1 and MLH1 already have a dormant double
    count: `deduplicate_by_target` takes `pool_hint` before text extraction,
    so a carrier record hinting "reproductive:<disease>" and a clinical-variant
    record hinting "BRCA1" land in different pools and would both be counted.
    It has never shipped a wrong number only because chip data cannot call
    those indels -- an accident of assay coverage, not a guarantee.
    """

    CARRIER = "carrier"
    CLINICAL_VARIANTS = "clinical_variants"
    PGX = "pgx"
    HLA = "hla"
    GUT = "gut"
    METAL_OXIDATIVE = "metal_oxidative"
    REPRODUCTIVE = "reproductive"
    IMMUNOGENETICS = "immunogenetics"
    PRS = "prs"
    NONE = "none"
    """No route owns economics for this pathway. Reported, not valued."""


# ══════════════════════════════════════════════════════════════════════════
# 6. PARAMETER FIT
# ══════════════════════════════════════════════════════════════════════════

class ParameterFit(Enum):
    """Whether GenomeLens has economic parameters that apply to THIS state.

    Separate from actionability because a pathway can be entirely actionable
    while the parameters to value it do not exist. Sickle cell disease is the
    clean example: hydroxyurea, penicillin prophylaxis and TCD screening are
    unambiguously indicated, and the closed 13-key cost-of-illness vocabulary
    has no sickle key. The honest output is "actionable but unmodeled", not
    the nearest available anchor.
    """

    GENOTYPE_SPECIFIC = "genotype_specific"
    STATE_SPECIFIC = "state_specific"
    """Applies to this clinical state -- an affected-state parameter used for
    an affected state."""

    DISEASE_POPULATION_PROXY = "disease_population_proxy"
    """Measured in people who already have the disease. Valuing a pre-disease
    genotype from it skips penetrance, uptake and intervention effect in one
    step."""

    GENERIC_PROXY = "generic_proxy"
    """A generic constant standing in for condition-specific evidence. APOB
    R3500Q and Factor V Leiden heterozygosity both reduced to
    0.20 x 0.30 x 0.50 x $85,000 = $2,550 -- identical value, different
    diseases, which is proof the parameters carry no biology."""

    NOT_APPLICABLE = "not_applicable"
    """No parameter should apply here, usually because another route owns
    it."""

    MISSING = "missing"
    """A parameter SHOULD exist and does not. Distinct from NOT_APPLICABLE:
    this one names future HEOR work."""

    @property
    def supports_value_alone(self) -> bool:
        return self in (ParameterFit.GENOTYPE_SPECIFIC,
                        ParameterFit.STATE_SPECIFIC)


class PathwaySpecificity(Enum):
    """Precedence: genotype-specific > condition anchor > unsupported.

    Never the reverse. A generic condition anchor overwriting genotype-specific
    biology is exactly what collapsed het and hom onto one figure.
    """

    GENOTYPE_SPECIFIC = 0
    CONDITION_ANCHOR = 1
    UNSUPPORTED = 2

    def outranks(self, other: "PathwaySpecificity") -> bool:
        return self.value < other.value


# ══════════════════════════════════════════════════════════════════════════
# 7. THE RESOLVER
# ══════════════════════════════════════════════════════════════════════════

_ZYGOSITY_ALIASES = {
    "het": 1, "heterozygous": 1, "carrier": 1, "0/1": 1, "1/0": 1,
    "hom": 2, "homozygous": 2, "affected": 2, "1/1": 2,
    "hemi": 1, "hemizygous": 1, "ref": 0, "homozygous_reference": 0,
    "0/0": 0,
}


def observation_from_zygosity(zygosity: str, *, sex: Sex = Sex.UNKNOWN,
                              x_linked: bool = False,
                              **kw) -> GenotypeObservation:
    """Build an observation from the legacy zygosity spellings in use.

    A migration shim, kept explicit so callers can see what is being assumed.
    `hemi` sets ploidy 1; `hom`/`het` set ploidy 2 -- except on an X-linked
    locus with unknown sex, where ploidy stays None rather than being guessed.
    """
    z = (zygosity or "").strip().lower()
    n = _ZYGOSITY_ALIASES.get(z)
    if n is None:
        return GenotypeObservation(sex=sex, **kw)
    if z in ("hemi", "hemizygous"):
        ploidy = 1
    elif x_linked and sex is Sex.UNKNOWN:
        ploidy = None
    elif x_linked and sex is Sex.MALE:
        ploidy = 1
    else:
        ploidy = 2
    return GenotypeObservation(allele_count=n, ploidy=ploidy, sex=sex, **kw)


def resolve_clinical_state(mode: InheritanceMode,
                           significance: SignificanceState,
                           penetrance: PenetranceClass,
                           obs: GenotypeObservation) -> ClinicalState:
    """(declaration, observation) -> clinical state.

    THE POINT is that the observation is an argument. The previous design
    chose an economic anchor per CONDITION and applied it to whichever records
    arrived, so a heterozygote and a homozygote for one variant were priced
    from the same anchor and came out identical to the dollar. Here they
    cannot: they take different branches.

    Ordered so that identity precedes biology and biology precedes dosage --
    a variant we have not identified has no clinical state, whatever its
    allele count.
    """
    # ── identity first ──────────────────────────────────────────────────
    if significance is SignificanceState.IDENTITY_BLOCKED:
        return ClinicalState.IDENTITY_BLOCKED

    if not obs.observed:
        return ClinicalState.NOT_OBSERVED
    n = obs.allele_count or 0
    if n <= 0:
        return ClinicalState.NOT_OBSERVED

    # ── biology that overrides dosage ───────────────────────────────────
    if significance is SignificanceState.MODIFIER_DEPENDENT and not obs.modifiers_resolved:
        # CFTR R117H without poly-T phase. Dosage arithmetic would happily
        # call a homozygote "affected"; the modifier decides whether the
        # allele is CF-causing at all.
        return ClinicalState.UNCERTAIN
    if significance is SignificanceState.UNCERTAIN_SIGNIFICANCE:
        return ClinicalState.UNCERTAIN
    if significance is SignificanceState.PGX_RELEVANT or mode is InheritanceMode.PGX_HAPLOTYPE:
        return ClinicalState.PGX
    if significance is SignificanceState.MILD_OR_MODIFYING:
        return ClinicalState.MODIFIER_ALLELE
    if mode is InheritanceMode.SUSCEPTIBILITY:
        # Dose does not convert a susceptibility allele into a disease
        # genotype. Two copies of PTPN22 R620W is a larger risk factor, not a
        # diagnosis.
        #
        # KEYED ON MODE, NOT ON `RISK_ALLELE` SIGNIFICANCE. Making a
        # RISK_ALLELE short-circuit to this state collapsed CHEK2 I157T and
        # Factor V Leiden -- both autosomal dominant with reduced penetrance
        # -- into SUSCEPTIBILITY_ALLELE, which destroys the distinction the
        # design exists to draw: I157T has to be excludable WITHOUT making a
        # truncating CHEK2 variant unrepresentable, and both share the mode.
        # A risk allele under a declared Mendelian mode falls through to that
        # mode and is separated by penetrance instead.
        return ClinicalState.SUSCEPTIBILITY_ALLELE
    if mode is InheritanceMode.COMPLEX or mode is InheritanceMode.UNKNOWN:
        return ClinicalState.UNCERTAIN

    # ── X-linked, where sex and ploidy decide ───────────────────────────
    if mode.is_x_linked:
        ploidy, sex = obs.effective_ploidy, obs.sex
        if ploidy == 1 or sex is Sex.MALE:
            return ClinicalState.X_LINKED_HEMIZYGOUS_AFFECTED
        if sex is Sex.FEMALE:
            if n >= 2:
                return ClinicalState.X_LINKED_HOMOZYGOUS_AFFECTED
            return ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE
        # Sex unknown and ploidy unknown: one ALT allele on chrX is either a
        # hemizygous affected male or a heterozygous female with variable
        # expression. Those are different findings and nothing here can tell
        # them apart, so neither is asserted.
        if n >= 2 and ploidy == 2:
            return ClinicalState.X_LINKED_HOMOZYGOUS_AFFECTED
        return ClinicalState.UNCERTAIN

    # ── autosomal recessive, including the compound question ────────────
    if mode is InheritanceMode.AUTOSOMAL_RECESSIVE:
        if n >= 2:
            return ClinicalState.RECESSIVE_AFFECTED
        if obs.other_pathogenic_alleles_in_gene >= 1:
            # One allele here plus a different pathogenic allele in the same
            # gene. In trans that is an affected compound heterozygote; in cis
            # it is a carrier. Without phase, neither claim is available -- and
            # crucially this must not be valued as two carrier findings.
            if obs.phase is PhaseState.TRANS or (obs.phase is None and obs.phase_known):
                return ClinicalState.RECESSIVE_AFFECTED
            if obs.phase is PhaseState.CIS:
                return ClinicalState.RECESSIVE_CARRIER
            return ClinicalState.COMPOUND_HET_CANDIDATE
        return ClinicalState.RECESSIVE_CARRIER

    if mode is InheritanceMode.AUTOSOMAL_CODOMINANT:
        if n >= 2:
            return ClinicalState.RECESSIVE_AFFECTED
        if obs.other_pathogenic_alleles_in_gene >= 1:
            if obs.phase is PhaseState.TRANS:
                return ClinicalState.RECESSIVE_AFFECTED
            if obs.phase is PhaseState.CIS or (obs.phase is None and obs.phase_known):
                return ClinicalState.CODOMINANT_INTERMEDIATE
            return ClinicalState.COMPOUND_HET_CANDIDATE
        return ClinicalState.CODOMINANT_INTERMEDIATE

    if mode in (InheritanceMode.AUTOSOMAL_DOMINANT,
                InheritanceMode.SEMI_DOMINANT):
        # PENETRANCE, NOT MODE, decides whether this is a patient or a person
        # with a risk factor.
        if (penetrance is PenetranceClass.HIGH
                and significance is not SignificanceState.RISK_ALLELE):
            return ClinicalState.DOMINANT_PATHOGENIC_HET
        if penetrance in (PenetranceClass.MODERATE,
                          PenetranceClass.INCOMPLETE):
            return ClinicalState.DOMINANT_RISK_HET
        return ClinicalState.UNCERTAIN

    return ClinicalState.UNCERTAIN
