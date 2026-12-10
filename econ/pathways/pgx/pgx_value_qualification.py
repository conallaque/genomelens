# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What qualifies each pharmacogenomic value, separately from whether to keep it.

WHY THIS MODULE EXISTS, AND WHAT IT REPLACES. An earlier attempt made
`econ.pgx_cea_resolution.priceable` the production gate for `_pgx_findings`.
That took pharmacogenomic economics to exactly $0 -- all ten pathways -- and
broke 63 tests and 20 collection errors. Reverting it restored 6357 passing
with no test edited, which is the measurement that matters: the blast radius
was the ENFORCEMENT POINT, not a semantic invariant anyone had encoded.

THE ERROR WAS A CONFLATION. `priceable` returns False for every key it holds,
but for two different reasons: some pathways have a refuted effect, and others
merely have no provenance recorded IN THAT REGISTRY. The second is
bookkeeping. Treating it as evidence of invalidity deletes value the
repository can in fact source -- and it can: `econ/rrr_audit.py` carries a
primary source with a PMID for nine of the ten, `econ/cost_utility_registry.py`
carries sourced CMS costs and Sullivan/Fryback utilities, and
`econ/external_cea.py` carries published economic evaluations with PMIDs for
four of the pathways. None of that is visible to `pgx_cea_resolution.KEYS`.

SO THE BURDEN RUNS THE OTHER WAY. A value is removed when the audit
DEMONSTRATES that its effect, cost, utility or estimand is invalid. A value is
not removed because a newer registry has not been populated yet.

AUTHORITY. `econ/rrr_audit.py` is the effect authority here, not
`econ/intervention_effect.py`. AUDIT has a record per GENE for all ten;
EFFECTS has six PATHWAY-level entries, which collapses VKORC1 into warfarin
and NUDT15 into thiopurines -- so reading EFFECTS would hand each of those a
verdict from a trial that did not test it.

THE DISTINCTION `EffectGate` CANNOT MAKE, recorded as a methodological gap.
`EffectGate.is_a_research_gap` is False for both `EFFECT_NOT_ESTABLISHED`
cases, yet they are opposites: tacrolimus was measured and found null
("AN EFFECT THAT WAS LOOKED FOR AND NOT FOUND", p=0.79 across two RCTs and a
577-patient cohort), while simvastatin has `design: none` and is "an event
reduction nobody has measured". Measured-null refutes; unmeasured does not.
The tier below carries that distinction because the gate does not.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pgx_value_qualification` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pgx_value_qualification"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pgx_value_qualification", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum


class EvidenceTier(str, Enum):
    """The admissibility standard, DECLARED rather than inferred.

    Item 7 of the governing brief: the fact that the pathways which currently
    clear `intervention_effect`'s gate happen to be randomized does not
    establish that randomization is required. No methodology document in this
    repository states an admissibility standard, so one is stated here and
    applied uniformly -- including to DPYD, whose evidence is structurally
    identical to UGT1A1's and must not be graded differently.
    """

    RANDOMISED_CONCURRENT = "RANDOMISED_CONCURRENT"
    """RCT, concurrent comparator, event endpoint, significant."""

    PROSPECTIVE_MATCHED_DENOMINATOR = "PROSPECTIVE_MATCHED_DENOMINATOR"
    """Prospective implementation study, non-randomized comparator, event
    endpoint, significant, and its denominator matches the denominator the
    model conditions on. Admissible, with the design recorded as a caveat --
    a historical comparator is a reason to qualify a number, not to delete
    one."""

    SURROGATE_OR_PROCESS_ENDPOINT = "SURROGATE_OR_PROCESS_ENDPOINT"
    """Measured, but on a lab value or a prescribing behavior. Not
    admissible for pricing an averted EVENT."""

    NO_ESTIMATE = "NO_ESTIMATE"
    """Nobody has measured it. Cannot confirm and cannot refute."""

    MEASURED_NULL = "MEASURED_NULL"
    """Measured with adequate design and found absent. This refutes."""

    ESTIMAND_INVALID = "ESTIMAND_INVALID"
    """The registered quantity does not denote one estimable thing.

    Distinct from every tier above, which grade how well an effect was
    MEASURED. This grades whether there is a single effect to measure. A
    value covering two clinical decisions with different outcomes and
    different comparators is not an imprecise estimate of one effect; it is
    not an estimate. That refutes the number as constructed, while saying
    nothing against either decision taken separately."""

    @property
    def admits_event_pricing(self) -> bool:
        return self in (EvidenceTier.RANDOMISED_CONCURRENT,
                        EvidenceTier.PROSPECTIVE_MATCHED_DENOMINATOR)

    @property
    def refutes(self) -> bool:
        """Only a measured null or an invalid estimand refutes. Absence of
        evidence does not, and neither does absence from a registry."""
        return self in (EvidenceTier.MEASURED_NULL,
                        EvidenceTier.ESTIMAND_INVALID)


class ValueQualification(str, Enum):
    """The four terminal states every existing PGx value must reach."""

    DEFENSIBLE_PRODUCTION_VALUE = "DEFENSIBLE_PRODUCTION_VALUE"
    DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED = (
        "DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED")
    RESEARCH_GAP = "RESEARCH_GAP"
    ACTUALLY_UNSUPPORTED = "ACTUALLY_UNSUPPORTED"

    @property
    def retains_value(self) -> bool:
        return self is not ValueQualification.ACTUALLY_UNSUPPORTED


def economic_value_must_be_refused(status: ValueQualification) -> bool:
    """THE NARROW ENFORCEMENT PREDICATE. True only for demonstrated invalidity.

    Deliberately not `not priceable()`. `priceable` conflates "refuted" with
    "not yet wired", and making it the production gate is what zeroed every
    pathway. This asks only whether the audit DEMONSTRATED a defect.
    """
    return status is ValueQualification.ACTUALLY_UNSUPPORTED


@dataclass(frozen=True)
class PathwayQualification:
    """One gene's qualification, with every source named."""

    gene: str
    pathway: str
    drug: str
    tier: EvidenceTier
    effect_source: str
    effect_estimate: str
    cost_source: str
    utility_source: str
    canonical_cea_key: str
    canonically_wired: bool
    status: ValueQualification
    reason: str
    external_cea: str = ""
    booked_in_production: bool = True
    notes: str = ""
    open_questions: tuple[str, ...] = field(default_factory=tuple)

    # A source string beginning with NONE is the declared absence of one. The
    # sentinel is explicit rather than an empty string, because "" would make
    # "nobody recorded this" indistinguishable from "recorded as absent" --
    # the absence-as-measurement conflation this repository keeps meeting.
    @property
    def cost_is_sourced(self) -> bool:
        return not self.cost_source.startswith("NONE")

    @property
    def utility_is_sourced(self) -> bool:
        return not self.utility_source.startswith("NONE")

    @property
    def parameter_status(self) -> str:
        """Which monetary components trace to a source."""
        if self.cost_is_sourced and self.utility_is_sourced:
            return "COST_AND_UTILITY_SOURCED"
        if self.cost_is_sourced:
            return "COST_SOURCED_UTILITY_ABSENT"
        if self.utility_is_sourced:
            return "UTILITY_SOURCED_COST_ABSENT"
        return "NEITHER_SOURCED"


_CMS = ("CMS Medicare Inpatient Hospitals by Geography and Service, "
        "national, 2024 program payment (econ/cost_utility_registry.py)")
_SULLIVAN = ("Sullivan PW, Ghushchyan V, Med Decis Making 2006. "
             "PMID 16855129 (econ/cost_utility_registry.py UTILITIES)")

QUALIFICATION: dict[str, PathwayQualification] = {
    "CYP2C9": PathwayQualification(
        "CYP2C9", "warfarin_dosing", "warfarin",
        EvidenceTier.RANDOMISED_CONCURRENT,
        "GIFT, Gage BF et al., JAMA 2017;318(12):1115-1124. PMID 28973620",
        "composite RR 0.73 (95% CI 0.56-0.95) significant; the MONETIZED "
        "component, major bleeding, is RR 0.24 (95% CI 0.05-1.15) on 2 "
        "versus 8 events and is NOT significant",
        f"a major bleed, $9,530.78 (2026-10-15): the ARISTOTLE warfarin-arm site mix at CY2024 Medicare, 125 intracranial at "
        f"MS-DRG 065 $9,913.60 and 337 gastrointestinal and other sites at MS-DRG 378 $9,388.78 (it was an unsourced $15,000); "
        f"{_CMS}",
        "NONE: `major_bleed` is an explicit UTILITY_GAP -- 'not found; "
        "anemia is not a substitute'",
        "", False,
        ValueQualification.RESEARCH_GAP,
        "A real randomized effect exists and the event cost is sourceable to "
        "within 5% of the registered figure. Two things are unresolved: the "
        "monetized outcome (major bleeding) is a non-significant COMPONENT of "
        "a significant composite that is carried substantially by INR>=4, a "
        "surrogate which costs nothing; and no utility for an averted major "
        "bleed exists in the registry. NOT refuted -- RR 0.24 on 2 versus 8 "
        "events is an underpowered estimate pointing the right way, and the "
        "repository's own clopidogrel verdict states the principle: an "
        "interval crossing 1 'is not evidence of no effect either'.",
        notes="Value retained pending review, per the rule that only a "
              "demonstrated defect removes value.",
        open_questions=(
            "reprice on the composite, or source a major-bleed utility?",
            "the composite includes a costless surrogate, so a composite "
            "dollar figure would overstate the monetisable part")),
    "VKORC1": PathwayQualification(
        "VKORC1", "warfarin_dosing", "warfarin",
        EvidenceTier.NO_ESTIMATE,
        "same trial as CYP2C9; VKORC1 is not separately randomized",
        "no separate estimate exists",
        f"shares the warfarin event cost; {_CMS}",
        "NONE: same `major_bleed` UTILITY_GAP",
        "", False,
        ValueQualification.RESEARCH_GAP,
        "No separate effect was ever estimated for this gene, so its value "
        "can be neither confirmed nor refuted. It books nothing in production "
        "TODAY -- but by DEDUPLICATION, which keeps the higher-value warfarin "
        "sibling (CYP2C9), not by any gate. That is worth stating precisely: "
        "suppressing it is currently an accident of dedup order rather than a "
        "decision about evidence.",
        booked_in_production=False),
    "CYP2C19": PathwayQualification(
        "CYP2C19", "clopidogrel", "clopidogrel",
        EvidenceTier.RANDOMISED_CONCURRENT,
        "TAILOR-PCI, Pereira NL et al., JAMA 2020;324(8):761-771. "
        "PMID 32840598; POPular Genetics PMID 31479209 against a different "
        "comparator",
        "HR 0.66 (95% CI 0.43-1.02) in loss-of-function carriers, not "
        "significant against universal clopidogrel; de-escalation against "
        "universal potent P2Y12 IS significant (HR 0.78, 95% CI 0.61-0.98)",
        f"the composite's index admissions, CY2024 Medicare total payments weighted by the control arm's components, $23,847 per averted "
        f"event counted once (2026-10-15, lifetime horizon; it was Limdi 2020's one-year $27,840, PMID 32042096, and before that an "
        f"unsourced $30,000); mi_index_with_mcc is $14,781.56 total payment ($12,392.75 was the Medicare-only share); {_CMS}",
        f"post_mi_weight 0.704; {_SULLIVAN}",
        "CYP2C19/clopidogrel", False,
        ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED,
        "Every component has a real in-repo source, and a published economic "
        "evaluation reaches the same SIGN: the VHA analysis reports +0.0027 "
        "QALY and -$527 per patient TESTED, dominant in 97.1% of "
        "simulations. The magnitudes are NOT comparable and an earlier note "
        "here treated them as though they were -- production's figures are "
        "per CARRIER (0.00024 QALY and $56 since the 2026-10-14 correction "
        "of p_adr, event cost and utility; 0.0035 and $300 before), so the "
        "two differ by roughly the carrier frequency. Direction transfers; "
        "magnitude does not. The canonical "
        "registry records "
        "this pathway as EFFECT_REFUSED on the ischemic endpoint alone, "
        "which is a statement about one comparator, not about whether the "
        "pathway has economic value.",
        external_cea="CYP2C19-guided P2Y12 therapy in Veterans, Eur Heart J "
                     "Qual Care Clin Outcomes 2023. PMID 35652783",
        open_questions=(
            "the VHA result requires de-escalation AND escalation together; "
            "production does not model which arm it assumes",)),
    "CYP2D6": PathwayQualification(
        "CYP2D6", "codeine_antidepressant_metabolism",
        "codeine / antidepressants",
        EvidenceTier.ESTIMAND_INVALID,
        "econ/rrr_audit.py CYP2D6 record; no trial estimates a single-gene "
        "effect. Economic evaluation: Value in Health 2025. PMID 40769295",
        "ONE REGISTERED VALUE COVERS TWO CLINICAL DECISIONS -- opioid "
        "analgesia and antidepressant selection -- with different outcomes "
        "and different comparators, so 0.60 does not denote one estimable "
        "quantity",
        "NONE for the monetized event",
        "NONE",
        "", False,
        ValueQualification.ACTUALLY_UNSUPPORTED,
        "REMOVED ON A DEMONSTRATED ESTIMAND DEFECT, NOT ON A MEASURED NULL -- "
        "and the distinction matters because the weaker claim was checked and "
        "does not hold. The repository's own audit records that this single "
        "registered value spans opioid analgesia AND antidepressant "
        "selection, two decisions with different outcomes and comparators. A "
        "number standing for both denotes neither, so it is invalid as "
        "constructed. It is now split so each decision has its own identity: the gene's "
        "findings are now two decisions, opioids and tricyclic antidepressants, "
        "each with its own id (the program's list of secondary drug-gene decisions). The value "
        "stays withheld until each is qualified on its own evidence.\n"
        "WHAT WAS NOT RELIED ON. The registered 0.60 asserts a SINGLE-GENE "
        "effect no trial has estimated -- but 'never measured' is a research "
        "gap, not a refutation, so it cannot carry a removal on its own. The "
        "one economic evaluation (PMID 40769295) is ALSO not a refutation: "
        "its own registry entry grades it 'uninformative: the QALY interval "
        "straddles zero', it studies TRICYCLICS while this row monetizes "
        "codeine opioid toxicity, and it is itself a two-gene "
        "CYP2D6/CYP2C19 panel, so it does not escape the single-gene "
        "objection it would be cited to answer.",
        external_cea="Genotype-specific tricyclic antidepressant dosing in "
                     "MDD: trial-based economic evaluation, Value in Health "
                     "2025. PMID 40769295 -- uninformative, not refuting, "
                     "and on a different drug class from this row",
        open_questions=(
            "split into codeine and antidepressant rows before any "
            "repricing; each needs its own outcome and comparator",)),
    "CYP3A5": PathwayQualification(
        "CYP3A5", "tacrolimus_dosing", "tacrolimus",
        EvidenceTier.MEASURED_NULL,
        "Shuker et al., Am J Transplant 2016. PMID 26714287 (randomized, "
        "n=240); mechanism-to-outcome link: pooled n=1304, PMID 23480233",
        "the strategy failed on its OWN mechanism: the primary endpoint is "
        "the proportion within target trough, null at 37.4% against 35.6%, "
        "p=0.79. Separately the mechanism is unlinked to the outcome -- "
        "trough concentration does not predict biopsy-proven rejection at "
        "any timepoint (PMID 23480233)",
        "`kidney_rejection_admission` $10,420.45, MS-DRG 699 (2024 Medicare; "
        "found 2026-10-15 -- the gap note said no rejection grouping exists)",
        "NONE for the monetized quantity: kidney_graft_functioning 0.83 "
        "(Neri L et al., PMID 23173709) exists, but it is a graft-STATE "
        "weight, not the utility of an averted rejection EVENT",
        "", False,
        ValueQualification.ACTUALLY_UNSUPPORTED,
        "REMOVED ON A MEASURED NULL OF ITS OWN MECHANISM (THE PRIMARY ENDPOINT); NO EFFECT ON REJECTION WAS MEASURED. "
        "Genotype-guided dosing was tested on the thing it is supposed to do "
        "-- put the trough in target -- and did not do it: 37.4% against "
        "35.6%, p=0.79. That is the strategy failing on its own mechanism, "
        "with adequate power for that endpoint. Independently, the mechanism "
        "does not reach the monetized outcome: across 1304 pooled patients, "
        "trough concentration does not predict biopsy-proven rejection.\n"
        "DELIBERATELY NOT ARGUED FROM THE REJECTION SECONDARY (p=0.82). "
        "That endpoint is underpowered in a low-immunological-risk "
        "population, and leaning on a non-significant secondary here would "
        "be indistinguishable from CYP2C9's non-significant major-bleeding "
        "component, which this audit RETAINS. One standard, applied in both "
        "directions. Distinct from SLCO1B1, where the myopathy endpoint was "
        "measured but with five events in total and no usable estimate.",
        notes="The event cost is ALSO an explicit registry gap, so even a "
              "surviving effect could not be priced from a sourced figure."),
    "TPMT": PathwayQualification(
        "TPMT", "thiopurines_azathioprine_6_mercaptopurine", "thiopurines",
        EvidenceTier.RANDOMISED_CONCURRENT,
        "TOPIC, Coenen MJH et al., Gastroenterology 2015. PMID 26072396",
        "per CARRIER RR 0.11 (95% CI 0.01-0.85), significant; per patient "
        "TESTED RR 0.93 (95% CI 0.57-1.52), null. Both are published and "
        "they differ tenfold",
        "NONE for TOPIC's milder endpoint: no source gives a cost or the "
        "resource use per reaction (Sluiter 2019 reports by arm only); the "
        "pathway carries a LABELED DEFAULT of $117.53 (2024 Medicare unit "
        "prices, an assumed visit and two blood counts), and a severe "
        "episode is $3,121 (MS-DRG 809 via Roberts 2025's 23.5% admitted)",
        "NONE for an averted hematologic reaction",
        "TPMT-NUDT15/thiopurine", False,
        ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED,
        "The effect is real, randomized, significant, and -- crucially -- "
        "established and monetized on the SAME outcome, so there is no "
        "estimand mismatch. The denominator trap resolves in production's "
        "favor: `p_adr` is conditioned on an actionable genotype, so the "
        "model is a PER-CARRIER model and the per-carrier arm is the "
        "significant one. What is missing is a sourced event cost and "
        "utility, which is a provenance gap, not a refutation.\n"
        "REPRICED 2026-10-14. The money comes from a PRODUCT, and p_adr "
        "0.35 x rrr 0.70 implied 24.5 percentage points averted per carrier "
        "prescribed, where TOPIC observed 22.9% against 2.6%, i.e. 20.3 "
        "points -- about 21% high, though reading the rrr alone made it look "
        "conservative. Production now carries TOPIC's own p_adr 0.229 and "
        "rrr 0.89 (20.4 points), a utility derived from Roberts 2025, and no "
        "averted event cost, because none is established.",
        external_cea="Sluiter et al., J Crohns Colitis 2019 (CEA within "
                     "TOPIC). PMID 30698675 -- null PER PATIENT TESTED, "
                     "which is the denominator production does NOT use",
        open_questions=(
            "the event cost has no CMS grouping; a sourced figure is needed "
            "before this can be called fully wired",)),
    "NUDT15": PathwayQualification(
        "NUDT15", "thiopurines_azathioprine_6_mercaptopurine", "thiopurines",
        EvidenceTier.NO_ESTIMATE,
        "the TOPIC trial screened TPMT only; NUDT15 was not tested",
        "no estimate for this gene",
        "a severe episode, $3,121: Roberts 2025's 23.5% admitted x MS-DRG "
        "809 $13,282.31 (2024 Medicare), found 2026-10-15",
        "NONE",
        "TPMT-NUDT15/thiopurine", False,
        ValueQualification.RESEARCH_GAP,
        "The trial that supports the thiopurine pathway did not test this "
        "gene, so its value can be neither confirmed nor refuted. Like "
        "VKORC1 it books nothing in production today, and like VKORC1 that is "
        "DEDUPLICATION keeping the higher-value sibling rather than a "
        "judgment about evidence.",
        booked_in_production=False),
    "SLCO1B1": PathwayQualification(
        "SLCO1B1", "simvastatin_myopathy_avoidance", "simvastatin",
        EvidenceTier.NO_ESTIMATE,
        "I-PICC, JAMA Netw Open 2020. PMID 33270123 -- the only randomized "
        "trial of SLCO1B1-guided prescribing",
        "MEASURED BUT UNINFORMATIVE, which is neither of the two things the "
        "repository says elsewhere. Muscle symptoms WERE a prespecified "
        "secondary endpoint and events were counted: 2 against 3 across 408 "
        "patients, with no effect estimate derivable. Simvastatin was "
        "prescribed to ONE patient in the whole trial. The figure usually "
        "substituted, SEARCH OR 4.5 per C allele (PMID 18650507), is a "
        "GENOTYPE RISK at 80 mg simvastatin, a different quantity at a dose "
        "restricted by the FDA in 2011",
        "a muscle-symptom event, $401.47 (2026-10-15): an outpatient episode "
        "`statin_muscle_symptoms_outpatient` $398 (2016, owner-attested) "
        "blended with an admitted rhabdomyolysis "
        "`statin_rhabdomyolysis_admission` $8,690.49 (MS-DRG 558) at 0.042% "
        "admitted (0.44 per 10,000 person-years over PRIMO's 10.5%: different "
        "cohorts), where it was an unsourced $6,000",
        "NONE",
        "SLCO1B1/simvastatin", False,
        ValueQualification.RESEARCH_GAP,
        "UNMEASURED, NOT REFUTED -- and the difference decides whether the "
        "value survives. `intervention_effect` gives this the same "
        "EFFECT_NOT_ESTABLISHED gate as tacrolimus, but its own verdict says "
        "'NO EVIDENCE OF THE REQUIRED KIND' and its design field is 'none', "
        "whereas tacrolimus was measured and found null. Nobody has run the "
        "study, so the audit cannot demonstrate the value is invalid. Flagged "
        "for review with the value retained.",
        notes="The weakest retained pathway: no effect, no cost and no "
              "utility source. It survives only because absence of evidence "
              "is not evidence of absence, and it should be first in the "
              "review queue.",
        open_questions=(
            "is a myopathy event-endpoint study feasible, or should this "
            "pathway be repriced as awareness-only?",)),
    "DPYD": PathwayQualification(
        "DPYD", "fluoropyrimidine_toxicity", "fluoropyrimidines",
        EvidenceTier.PROSPECTIVE_MATCHED_DENOMINATOR,
        "Brooks GA et al., Clin Colorectal Cancer 2022. PMID 35668003 (a cost-effectiveness analysis, open access), Table 1, drawing on "
        "Deenen 2016 (PMID 26573078) and Henricks 2018 (PMID 30348537)",
        "grade 3-4 toxicity 0.73 in a variant carrier at the standard dose (Deenen, DPYD*2A, historical controls) against 0.39 at the "
        "reduced dose actually used (Henricks, four variants, mostly HapB3, prospective), per identified carrier: a CROSS-STUDY historical "
        "comparison read through a secondary source",
        "a severe fluoropyrimidine toxicity event, $4,977, derived from the same table (econ/pgx_pathways.py)",
        "0.179 QALY per event, derived from the same paper's utilities",
        "fluoropyrimidines/DPYD", False,
        ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED,
        "ADDED 2026-10-15 at the owner's approval of a production DPYD row. The evidence is the same design as UGT1A1's in kind (prospective "
        "genotype-guided dosing against a historical control, a real event endpoint, a per-identified-carrier denominator), so it takes the "
        "same tier -- though the two arms come from DIFFERENT studies (review F8), which is weaker than UGT1A1's single study: two "
        "standards for one design would be the defect, but this is a cross-study comparison. The non-randomized comparator is a caveat on the number, not "
        "grounds to delete it. Only poor and intermediate metabolizers book, except that a genotype resting on HapB3 ALONE books nothing "
        "(`dpyd_value_basis`: Henricks 2018 found no measurable reduction in its toxicity with the dose cut, so no effect is established for it, "
        "the rule the NUDT15 row follows). HapB3 is typed from its exonic tag since 2026-11-23, and the cause of HapB3 and six rarer variants "
        "are untyped, so a Normal call is not a negative.",
        open_questions=(
            "the per-variant effect (DPYD_VARIANT_EFFECTS: *2A $10,843, c.2846A>T $6,553, HapB3 $64, which books nothing) is not carried to the "
            "row, so a carrier is priced on the average, not on their own variant",
            "Brooks's assay thresholds ($286 for an ICER of $50,000 per QALY, $96 for cost saving) bound the price of an assay per person "
            "screened, not this chain's $100 per carrier for acting on a result: `dpyd_cost_thresholds` states both and the position of one "
            "against the other",)),
    "UGT1A1": PathwayQualification(
        "UGT1A1", "irinotecan_dosing", "irinotecan",
        EvidenceTier.PROSPECTIVE_MATCHED_DENOMINATOR,
        "Hulshof et al., Eur J Cancer 2022. PMID 34998046",
        "febrile neutropenia 6.5% against 24% in historical controls, "
        "P=0.04, per identified poor metabolizer",
        "`febrile_neutropenia_admission` $13,282.31, MS-DRG 809 (2024 "
        "Medicare; the cancer as the CC), found 2026-10-15",
        "NONE",
        "", False,
        ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED,
        "ADMITTED UNDER THE DECLARED TIER, AND THE TIER IS APPLIED "
        "CONSISTENTLY. This is a prospective genotype-guided dosing study "
        "with a historical comparator, a real event endpoint and a "
        "significant result, and its denominator -- per identified poor "
        "metabolizer -- matches the denominator production conditions on. "
        "That is structurally identical to the DPYD evidence base, so "
        "grading this pathway as review-pending while treating DPYD's as "
        "adequate would be two standards for one design. The non-randomized "
        "comparator is recorded as a caveat on the number, not as grounds to "
        "delete it.",
        open_questions=(
            "event cost unsourced; the historical comparator plausibly "
            "overstates the effect and no discount is currently applied",)),
    "HLA-B*57:01": PathwayQualification(
        "HLA-B*57:01", "abacavir", "abacavir",
        EvidenceTier.RANDOMISED_CONCURRENT,
        "PREDICT-1, Mallal S et al., N Engl J Med 2008;358(6):568-579. "
        "PMID 18256392",
        "immunologically confirmed hypersensitivity 0% with screening "
        "against 2.7% without, P<0.001; negative predictive value 100%",
        "NONE: `sjs_ten_admission_adults` is an explicit COST_GAP, and "
        "abacavir hypersensitivity is not SJS/TEN in any case",
        "NONE: `sjs_ten_survivor` is an explicit UTILITY_GAP -- 'the "
        "survivor literature reports proportions affected, never a "
        "preference-based value'",
        "HLA-B*57:01/abacavir", False,
        ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED,
        "The strongest effect evidence in the portfolio -- a randomized "
        "screening trial with a 100% negative predictive value -- and a "
        "published cost-effectiveness analysis for the same intervention at "
        "$36,700 per QALY. The production table already records the estimand "
        "distinction in its own `src` note (the published effect is per "
        "person tested; the registered QALY is per averted reaction), which "
        "is provenance the canonical registry never reads. Production now "
        "registers the published 1.0 (it carried a conservative 0.95), with "
        "p_adr, event cost and utility read from the cost-effectiveness "
        "analysis's Table 1 (2026-10-14).",
        external_cea="Schackman BR et al., AIDS 2008;22(15):2025-2033. "
                     "PMID 18784465 -- $36,700/QALY, +0.0033 QALY, +$110 per "
                     "patient tested",
        open_questions=(
            "the published ICER is conditional on a $4/month abacavir price "
            "gap that may no longer hold",
            "no sourced utility for an averted hypersensitivity reaction",)),
}


@dataclass(frozen=True)
class PrintedResult:
    """What the source of a refused pathway PRINTS, shown beside the withheld value in place of the program's own figure.

    The project's ruling of 2026-11-29 ("fix ALL hidden values that are calculated") reversed "NO AMOUNT FOR A WITHHELD VALUE" for exactly this:
    a value withheld because the evidence refutes it is replaced by the source's own printed result, labeled `Published` with its citation
    (ruling (b): a known-wrong number shows the source's value instead). The program's own curated amount stays unshown, and `value_note`
    says why. Plain words; the figures are copied from the source and from its entry in `econ.parameters.external_cea`, derived from nothing.
    """

    statement: str      # the printed result, with its interval where the source prints one
    citation: str       # author, journal, year, PMID
    scope: str          # what the result covers, and what it does not
    value_note: str     # why the program's own figure is not shown as a value


#: One entry per pathway `economic_value_must_be_refused` refuses (a test holds that).
PRINTED_RESULTS: dict[str, PrintedResult] = {
    "CYP3A5": PrintedResult(
        statement="In a randomized trial of 240 living-donor kidney transplant recipients, the share within the target tacrolimus range at day 3 "
                  "was 37.4% with standard dosing and 35.6% with CYP3A5 genotype-guided dosing (p = 0.79): no difference.",
        citation="Shuker et al., Am J Transplant 2016;16:2085-96, PMID 26714287",
        scope="A measured null on the strategy's own endpoint. The abstract prints no interval for the difference.",
        value_note="The program's own figure for this pathway is not shown as a value: the trial measured no effect, so a dollar amount would be one "
                   "the evidence contradicts."),
    "CYP2D6": PrintedResult(
        statement="Tricyclic dosing guided by CYP2D6 and CYP2C19 genotype in 111 patients with major depressive disorder: quality-adjusted life years "
                  "-0.0125 (95% CI -0.0404 to 0.0149) at 13 weeks and 0.0012 (95% CI -0.0491 to 0.0574) at 26 weeks; cost difference -521 euros "
                  "(2022 prices, healthcare perspective, 26 weeks), and the sign reverses under the societal perspective.",
        citation="Value in Health 2025, trial-based economic evaluation of genotype-specific tricyclic dosing, PMID 40769295",
        scope="Tricyclic antidepressant dosing only, in a two-gene panel; not this row's codeine decision. Both quality-adjusted differences "
              "straddle zero.",
        value_note="The registered value behind this row's own figure covers two different decisions (opioid analgesia and antidepressant "
                   "selection), so it denotes neither; the program's own figure is not shown as a value."),
}


def printed_result(gene: str) -> PrintedResult | None:
    """The source's printed result for a refused pathway, or None where the registry holds none for that gene."""
    return PRINTED_RESULTS.get(str(gene))


def resolve_cea_status(gene: str) -> PathwayQualification | None:
    """The qualification for one gene, or None if it is not a PGx pathway.

    QUALIFICATION, NOT ENFORCEMENT. This answers 'what is known about this
    value'. Whether the value is withheld is a separate question, asked of
    `economic_value_must_be_refused`, so that tightening the audit cannot
    silently delete money.
    """
    return QUALIFICATION.get(str(gene))


def audit() -> dict:
    """Portfolio summary, for the artifact and the report."""
    from collections import Counter
    by_status = Counter(q.status.value for q in QUALIFICATION.values())
    return {
        "n_pathways": len(QUALIFICATION),
        "by_status": dict(by_status),
        "by_tier": dict(Counter(q.tier.value
                                for q in QUALIFICATION.values())),
        "refused": sorted(g for g, q in QUALIFICATION.items()
                          if economic_value_must_be_refused(q.status)),
        "retained": sorted(g for g, q in QUALIFICATION.items()
                           if not economic_value_must_be_refused(q.status)),
        "canonically_wired": sorted(g for g, q in QUALIFICATION.items()
                                    if q.canonically_wired),
        "provenance_found_but_not_wired": sorted(
            g for g, q in QUALIFICATION.items()
            if q.status is
            ValueQualification.DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED),
        "review_backlog": sorted(
            g for g, q in QUALIFICATION.items()
            if q.status is ValueQualification.RESEARCH_GAP),
    }
