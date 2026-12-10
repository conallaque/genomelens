# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genome-attributable value for PGx, driven by ONE testing-uptake parameter.

THE STRUCTURAL POINT. Real-world pre-treatment testing uptake, U, moves the
two value mechanisms in OPPOSITE directions:

    health increment    proportional to (1 - U)
                        the genome only adds health value where reactive
                        testing would NOT have happened
    replacement value   proportional to U
                        you only avoid the cost of a test that WOULD have
                        been ordered

So U must be one number used twice. Picking a high U for replacement and a
low U for health would maximize both mechanisms from contradictory premises
-- the "having it both ways" that `econ/pgx_triggers.py` already warns about.
Because the split swings entirely with U while the sum moves much less, this
module reports BOTH ENDS of U for every pathway and books the end least
favorable to the genome.

WHY A RANGE AND NOT A POINT. No national rate of pre-treatment CYP2C19
testing was obtainable. What exists is:

  U = 0.78   at a DEDICATED IMPLEMENTATION PROGRAM -- 392 of 505 PCI
             patients genotyped in the first year of a rapid-genotyping
             service at UF Health Jacksonville. A ceiling, not a norm.
  U = 0      the logical floor, and not an idle one: the 2016 ACC/AHA
             guideline "does not recommend the routine use of genetic
             testing" and the 2017 ESC guideline likewise does not recommend
             routine testing except in specific situations.

Both bounds are defensible, so the interval is reported and the conservative
end is booked. `bookable_genome_attributable` uses the U that gives the
SMALLER total.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.attribution_model` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.attribution_model"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "attribution_model", _sys.modules[__name__])

from dataclasses import dataclass

from core.trigger_model import TriggerModel

# ── Medicare Clinical Laboratory Fee Schedule, 2025 ───────────────────────
# DERIVED, NOT READ. The West Virginia BMS file "Clinical Lab Fee Schedule
# Effective 04/01/25 - 03/31/26" (bms.wv.gov/media/40517, re-read 2026-10-11)
# has ONE rate column, "WV Rate 4/1/2025 - 3/31/2026" -- the WV Medicaid rate,
# which is 90% of Medicare (its 36415 row: "Exception to 90% of Medicare, pay
# 100%"; the same publisher's CY2025 new-codes file lists 82233 at $128.92
# Medicare vs $116.03 WV). It has no "Medicare Rate" column. Per code:
#   81225, 81226, 81335, 81381 -- WV rate / 0.90, rounded to the cent
#     (e.g. 81225: 262.22 / 0.9 = 291.36); +/-$0.01 from WV's own rounding.
#   81232 -- NOT in the WV file. $174.81 matches the CMS CLFS CY2026 PUF row
#     recorded in docs/evidence/CMS-RATES.md (2026-09-16); not re-read here.
#   81346 -- NOT in the WV file and not in CMS-RATES.md: no current basis.
# The Arkansas "2025 Clinical Diagnostic Laboratory Fee Schedule" check is
# carried from commit 0f4bbac and was not re-read (site served a bot check).
# These are national CLFS amounts (gene tests are nationally priced under
# PAMA), not locality-adjusted, and not retail lab prices.
CLFS_2025 = {
    "81225": (291.36, "CYP2C19 gene common variants"),
    "81226": (450.91, "CYP2D6 gene common variants"),
    "81232": (174.81, "DPYD gene common variants"),
    "81335": (174.81, "TPMT gene common variants"),
    "81346": (174.81, "TYMS gene common variants -- NOT DPYD"),
    "81381": (169.90, "HLA class I typing, one allele, high resolution"),
}
CLFS_SOURCE = (
    "Medicare Clinical Laboratory Fee Schedule (CLFS) national amounts, "
    "DERIVED rather than read: 81225, 81226, 81335 and 81381 are the West "
    "Virginia BMS Medicaid rate (Clinical Lab Fee Schedule effective "
    "04/01/2025-03/31/2026, its only rate column, 'WV Rate') divided by "
    "0.90, because WV pays 90% of Medicare; rounded to the cent, so +/-$0.01. "
    "81232 is absent from the WV file; its $174.81 matches the CMS CLFS "
    "CY2026 public use file as recorded in docs/evidence/CMS-RATES.md. 81346 "
    "is absent from both: no current basis. An Arkansas 2025 schedule check "
    "is carried from an earlier commit and was not re-read. Not "
    "locality-specific, not retail.")

IMPLEMENTATION_UPTAKE = 0.78
IMPLEMENTATION_UPTAKE_SOURCE = (
    "392 of 505 (78%) patients undergoing PCI were genotyped in the first "
    "year of a rapid CYP2C19 genotyping service. A DEDICATED IMPLEMENTATION "
    "PROGRAM, so this is a ceiling on real-world uptake rather than an "
    "estimate of it. Cavallari et al., clinical implementation of rapid "
    "CYP2C19 genotyping to guide antiplatelet therapy after PCI "
    "(PMC5896099).")

NO_ROUTINE_TESTING_SOURCE = (
    "The 2016 ACC/AHA guideline does not recommend the routine use of "
    "genetic testing, and the 2017 ESC guideline does not recommend routine "
    "testing except in specific situations; the 2024 AHA scientific "
    "statement on CYP2C19 testing for oral P2Y12 inhibitor therapy states "
    "the evidence 'appears to support' testing in ACS/PCI but that it "
    "'needs more real-world high-quality validation data'. A scientific "
    "statement is not a guideline recommendation.")


@dataclass(frozen=True)
class UptakeInterval:
    """P(pre-treatment genotype already known | the drug decision).

    One parameter, two mechanisms. Held as an interval because no point
    estimate is sourceable.
    """

    low: float
    high: float
    low_basis: str
    high_basis: str
    point: float | None = None
    """Only set where a real point estimate exists. None everywhere here."""

    def __post_init__(self):
        if not 0.0 <= self.low <= self.high <= 1.0:
            raise ValueError(
                f"uptake must satisfy 0 <= low <= high <= 1, got "
                f"({self.low}, {self.high})")

    @property
    def is_point_estimate(self) -> bool:
        return self.point is not None


def uptake_from(counterfactual) -> UptakeInterval:
    """Read the interval from the counterfactual's own uptake evidence.

    Replaces the hand-declared `GUIDELINE_MANDATED_UPTAKE`, which set the
    upper bound to 1.0 on the strength of a guideline recommendation. That
    was the error: it zeroed the genome's health contribution against a
    comparator of perfect compliance, which no observed practice matches --
    and for DPYD it did so using a DUTCH guideline in a US model.
    """
    u = counterfactual.real_world_uptake
    lo = 0.0 if u.low is None else u.low
    hi = 1.0 if u.high is None else u.high
    return UptakeInterval(
        low=lo, high=hi,
        low_basis=(u.source or "unsourced"),
        high_basis=(u.note or u.source or "unsourced"),
        point=u.value if u.is_usable else None)


@dataclass(frozen=True)
class PgxAttribution:
    """Total management value split into genome-attributable components.

    Components carry their own ids so the health increment and the avoided
    assay can never be summed twice into one dollar.
    """

    pathway: str
    gene: str
    drug: str
    trigger: TriggerModel
    payoff_if_triggered: float | None
    uptake: UptakeInterval

    counterfactual: object | None = None
    """The `ReactiveTestingCounterfactual`, which owns the uptake evidence
    and the acted-on link. Held here so one object supplies both mechanisms
    and they cannot be given different assumptions."""

    avoided_test_cpt: str = ""
    avoided_test_cost: float | None = None
    substitution_valid: bool = True
    substitution_note: str = ""

    delay_value: float | None = None
    delay_note: str = (
        "NOT MONETIZED. Turnaround time plausibly matters -- a genotype "
        "already on file removes a wait before the first dose -- but no "
        "defensible economic consequence of that wait is sourced here, and "
        "the brief forbids monetizing information convenience alone.")

    @property
    def total_management_value(self) -> float | None:
        """Value of the correct treatment decision, however it was reached.

        NOT genome-attributable, and must never flow into a genome total.
        """
        return self.trigger.expected_present_value(self.payoff_if_triggered)

    @property
    def action_given_tested(self) -> float:
        """P(prescribing changes | genotype known). 1.0 when unsourced.

        1.0 is the value LEAST favorable to the genome, so an unsourced link
        cannot inflate the attributable figure.
        """
        cf = self.counterfactual
        if cf is None:
            return 1.0
        a = cf.action_given_tested
        return a.value if a.is_usable else 1.0

    @property
    def genotyping_available(self) -> bool:
        """Whether the pipeline actually calls this gene.

        DPYD is the live case: `pgx.core.GENES` does not contain it, so
        `analyze_pgx` never evaluates it and no per-patient result exists --
        yet a person's report priced an avoided fluoropyrimidine toxicity at
        $11,600. A benefit asserted for a measurement never taken.

        WHERE THIS PREDICATE BELONGS. Not here. `ATTRIBUTIONS` is a
        person-independent parameter table describing what a pathway is worth
        in principle, and the frontier and ledger reconcile against it.
        Gating the table on the pipeline's current gene list would change the
        MODEL's parameters according to today's wiring, and would zero a
        pathway that `test_dpyd_attribution_is_not_zeroed_by_a_foreign_guideline`
        deliberately protects for an unrelated and valid reason -- a Dutch
        comparator does not describe US standard care.

        The gate belongs where PER-PERSON findings are emitted: a report may
        not carry a value for a gene this run never called. This property is
        the predicate that check should use.
        """
        try:
            from pgx.core import GENES
        except ImportError:
            return False
        names = set(GENES.keys()) if hasattr(GENES, "keys") else set(GENES)
        # A COMPOUND LABEL IS EVERY GENE IT NAMES. The thiopurine pathway is
        # labeled "TPMT/NUDT15" because the phenotype depends on both, and a
        # plain membership test matches neither -- which would have suppressed
        # a pathway whose genes are in fact both genotyped. Require every named
        # gene to be available, since a phenotype resting on two genes is not
        # established by calling one.
        required = [g.strip() for g in str(self.gene).split("/") if g.strip()]
        return bool(required) and all(g in names for g in required)

    def health_increment(self, u: float) -> float | None:
        """The part of the health benefit the genome caused, at uptake u.

        (1 - u*A), not (1 - u). Reaching the same management under standard
        care requires the reactive test to HAPPEN and its result to CHANGE
        the prescription. On CYP2C19 the second factor is measured and is
        about 0.53 -- 47% of identified loss-of-function carriers stayed on
        clopidogrel anyway -- so a tested patient is not a redirected one,
        and using (1 - u) would understate the genome.
        """
        t = self.total_management_value
        if t is None:
            return None
        return round(t * (1.0 - u * self.action_given_tested), 2)

    def replacement_value(self, u: float) -> float | None:
        """Expected avoided assay cost at uptake u.

        u because a test that would not have been ordered cannot be avoided.
        Requires the WGS result to be an analytically valid substitute.
        """
        if not self.substitution_valid or self.avoided_test_cost is None:
            return None
        p = self.trigger.trigger_probability
        if p is None:
            return None
        return round(p * u * self.avoided_test_cost
                     * self.trigger.discount_factor, 2)

    def attributable_at(self, u: float) -> float | None:
        """Health increment plus replacement, at one consistent u.

        THE COERCION IS DELIBERATE AND IT IS LOAD-BEARING, so it is spelled
        out rather than hidden in an `or`. `replacement_value` returns None
        in two different situations:

            the WGS result is NOT a valid substitute (DPYD, HLA-B*57:01)
            the trigger is unresolved (TPMT/NUDT15)

        In the first, an invalid substitution genuinely CONTRIBUTES NOTHING
        to attributable value -- which is not the same as the test being
        free, and not the same as the figure being unknown. The health term
        still resolves, so the composite is a real number.

        In the second, `health_increment` is also None (both derive from the
        same trigger), so the composite is None and nothing is booked. The
        two cases cannot be confused because the trigger gates both terms.
        """
        h = self.health_increment(u)
        if h is None:
            return None
        r = self.replacement_value(u)
        contribution = 0.0 if r is None else r
        return round(h + contribution, 2)

    @property
    def replacement_disposition(self) -> str:
        """Why the replacement term is what it is. For the report."""
        if not self.substitution_valid:
            return ("N/A -- not a valid analytical substitute, so it "
                    "contributes nothing (which is not a zero-priced test)")
        if self.avoided_test_cost is None:
            return "unresolved -- no sourced price"
        if self.trigger.trigger_probability is None:
            return "unresolved -- trigger unresolved"
        return "resolved"

    @property
    def booked_uptake_caveat(self) -> str:
        """What booking at the high end of U actually means.

        Worth stating because the two ends of the interval are NOT
        symmetric evidence. U = 0 is anchored to guidelines that do not
        recommend routine testing, which describes most of US practice.
        U = 0.78 is a single dedicated implementation program. Booking at
        0.78 is conservative for the dollar and it means the booked figure
        is the genome's value IN THE SETTING WHERE IT IS LEAST NEEDED -- a
        floor, not a central estimate.
        """
        r = self.attributable_range
        if r is None:
            return ""
        # Read each end's OWN declared basis. Hardcoding the CYP2C19 framing
        # here made the DPYD line claim that guidelines do not recommend
        # routine DPYD testing, when the DPWG calls it essential -- the
        # opposite of the truth for that pathway.
        lo_u, hi_u = self.uptake.low, self.uptake.high
        booked_u = hi_u if self.attributable_at(hi_u) == r[0] else lo_u
        other_u = lo_u if booked_u == hi_u else hi_u
        booked_basis = (self.uptake.high_basis if booked_u == hi_u
                        else self.uptake.low_basis)
        other_basis = (self.uptake.low_basis if booked_u == hi_u
                       else self.uptake.high_basis)
        return (f"booked ${r[0]:,.2f} at U={booked_u} -- {booked_basis}"
                f" || at U={other_u} it is ${r[1]:,.2f} -- "
                f"{other_basis}"
                f" || the RANGE is the answer; the booked end is the floor, "
                f"and it is the genome's value in the setting where it is "
                f"least needed.")

    @property
    def attributable_range(self) -> tuple[float, float] | None:
        """Genome-attributable total across the uptake interval."""
        lo = self.attributable_at(self.uptake.low)
        hi = self.attributable_at(self.uptake.high)
        if lo is None or hi is None:
            return None
        return (min(lo, hi), max(lo, hi))

    @property
    def health_range(self) -> tuple[float, float] | None:
        """The INDIVIDUAL arm's health increment across the uptake interval.

        Distinct from `attributable_range`, which ADDS the payer's avoided
        assay. Both are correct; they answer different questions, and mixing
        them is a beneficiary error. A finding card sits under a headline
        labeled "individual arm", so it must not carry payer money.

        Presenting the composite there had two consequences. The four cards
        became mutually inconsistent -- an invalid substitution contributes
        nothing, so DPYD was health-only while CYP2C19 was composite -- and
        the range's ends measured different things, because the replacement
        term scales with uptake and vanishes at U=0. The avoided assay is
        still reported, in the payer arm where it belongs.
        """
        lo = self.health_increment(self.uptake.low)
        hi = self.health_increment(self.uptake.high)
        if lo is None or hi is None:
            return None
        return (min(lo, hi), max(lo, hi))

    @property
    def bookable_health_increment(self) -> float | None:
        """The individual-arm health increment at the SAME uptake end the headline books.

        THE HEADLINE BOOKS THE LOW END OF THE COMPOSITE (`bookable_genome_attributable`), and a finding card must show the health
        increment at that same end or the cards cannot sum to the headline. It used to be the minimum of the health range, which is the
        same end only while the payer's avoided assay does not move the composite's minimum: a SMALL POSITIVE payoff (clopidogrel at its
        lifetime inputs, +$218 on 2026-10-15; +$911 since 2026-10-16 moved the booked end to the high uptake) has its lowest health increment at the high uptake and its lowest composite at U = 0, so
        the cards summed to $28.33 under a $30.13 headline. Where both ends coincide (a negative payoff, booked at U = 0) nothing changes.
        """
        r = self.attributable_range
        if r is None:
            return None
        lo_u, hi_u = self.uptake.low, self.uptake.high
        booked_u = hi_u if self.attributable_at(hi_u) == r[0] else lo_u
        return self.health_increment(booked_u)

    @property
    def bookable_genome_attributable(self) -> float | None:
        """The CONSERVATIVE end of the interval.

        Booking the low end means the figure survives the uptake assumption
        least favorable to the genome. If the best-implemented genotyping
        service in the literature had been running, the genome would still
        have been worth this much.
        """
        r = self.attributable_range
        return None if r is None else r[0]

    @property
    def components(self) -> dict:
        u = (self.uptake.high
             if self.attributable_at(self.uptake.high) is not None
             and self.attributable_range
             and self.attributable_at(self.uptake.high)
             == self.attributable_range[0]
             else self.uptake.low)
        return {
            f"component:{self.pathway}:health_increment":
                self.health_increment(u),
            f"component:{self.pathway}:avoided_assay":
                self.replacement_value(u),
            f"component:{self.pathway}:avoided_delay": self.delay_value,
            "uptake_used_for_both_mechanisms": u,
        }


# ── the four declarations ──────────────────────────────────────────────────
from econ.research.pgx_triggers import (ABACAVIR_COUNTERFACTUAL,  # noqa: E402
                               ABACAVIR_TRIGGER,
                               CLOPIDOGREL_COUNTERFACTUAL,
                               CLOPIDOGREL_TRIGGER,
                               DPYD_COUNTERFACTUAL, DPYD_TRIGGER,
                               THIOPURINE_COUNTERFACTUAL,
                               THIOPURINE_TRIGGER)
from econ.parameters.params import value as _param_value  # noqa: E402
from econ.parameters.currency import usd as _usd  # noqa: E402

def _pathway_payoff(gene: str, wtp: float = _param_value("wtp_per_qaly")) -> float:
    """The payoff if triggered, from the pathway's own chain (econ/pgx_pathways.py) at the attribution model's $100,000/QALY.

    Computed, not retyped. Each attribution payoff here was the pathway formula typed in as a constant, so when the pathways' inputs
    were corrected against their sources (2026-10-14) the constants would have kept the old figures. Selected by GENE, because the
    attributions name the drug more briefly than the pathways do and TPMT and NUDT15 share one drug string."""
    from econ.pathways.pgx import pgx_pathways as _pp
    for p in _pp.DRUG_GENE_PATHWAYS:
        if p.gene == gene:
            dq = p.qaly_intervention - p.qaly_comparator
            dc = p.cost_intervention - p.cost_comparator
            return round(dq * wtp - dc, 1)
    raise KeyError(gene)


CYP2C19_ATTRIBUTION = PgxAttribution(
    pathway="cyp2c19_clopidogrel", gene="CYP2C19", drug="clopidogrel",
    trigger=CLOPIDOGREL_TRIGGER, payoff_if_triggered=_pathway_payoff("CYP2C19"),
    counterfactual=CLOPIDOGREL_COUNTERFACTUAL,
    uptake=uptake_from(CLOPIDOGREL_COUNTERFACTUAL),
    avoided_test_cpt="81225", avoided_test_cost=_usd(CLFS_2025["81225"][0], 2025),
    substitution_valid=True,
    substitution_note="Germline SNV genotype at the same star-allele "
                      "positions CPT 81225 interrogates; reusable "
                      "indefinitely. A full analytical substitute.")

DPYD_ATTRIBUTION = PgxAttribution(
    pathway="dpyd_fluoropyrimidine", gene="DPYD",
    drug="fluoropyrimidines",
    trigger=DPYD_TRIGGER, payoff_if_triggered=_pathway_payoff("DPYD"),
    counterfactual=DPYD_COUNTERFACTUAL,
    uptake=uptake_from(DPYD_COUNTERFACTUAL),
        avoided_test_cpt="81232", avoided_test_cost=_usd(CLFS_2025["81232"][0], 2025),
    substitution_valid=False,
    substitution_note="NOT a valid substitute. Three of the four "
                      "CPIC-tested DPYD alleles are identity-verified here "
                      "(rs3918290, rs55886062, rs67376798); HapB3 "
                      "(rs56038477) is identity_unknown. A four-allele panel "
                      "is not replaced by an analysis confident in three, "
                      "and the DPWG guideline separately directs enzyme "
                      "phenotyping where the genotype is insufficient.")

THIOPURINE_ATTRIBUTION = PgxAttribution(
    pathway="tpmt_nudt15_thiopurine", gene="TPMT/NUDT15",
    drug="thiopurines",
    trigger=THIOPURINE_TRIGGER,
    # TPMT's chain. NUDT15's effect is not established (econ/pgx_pathways.py), so this figure does not describe a carrier of a
    # NUDT15 variant alone.
    payoff_if_triggered=_pathway_payoff("TPMT"),
    counterfactual=THIOPURINE_COUNTERFACTUAL,
    uptake=uptake_from(THIOPURINE_COUNTERFACTUAL),
        avoided_test_cpt="81335", avoided_test_cost=_usd(CLFS_2025["81335"][0], 2025),
    substitution_valid=True,
    substitution_note="Germline SNV genotypes at the tested positions -- a "
                      "full analytical substitute. The PRICE is now sourced "
                      "($174.81, CPT 81335), so this pathway is blocked "
                      "solely on its trigger: no US thiopurine-indication "
                      "prevalence was obtainable, and biologics have "
                      "displaced thiopurines in IBD, so an older "
                      "utilization figure would not describe current "
                      "practice.")

ABACAVIR_ATTRIBUTION = PgxAttribution(
    pathway="hla_b_5701_abacavir", gene="HLA-B*57:01", drug="abacavir",
    trigger=ABACAVIR_TRIGGER, payoff_if_triggered=_pathway_payoff("HLA-B*57:01"),
    counterfactual=ABACAVIR_COUNTERFACTUAL,
    uptake=uptake_from(ABACAVIR_COUNTERFACTUAL),
        avoided_test_cpt="81381", avoided_test_cost=_usd(CLFS_2025["81381"][0], 2025),
    substitution_valid=False,
    substitution_note="NOT a valid substitute. This pipeline reaches "
                      "HLA-B*57:01 by TAG PROXY rather than direct typing, "
                      "and `core.hla_state` records the tag disagreement "
                      "between routes (rs763035 vs rs2395029). A tag proxy "
                      "cannot replace the typing the FDA label requires "
                      "before abacavir. Doubly blocked: CPIC directs "
                      "screening of ALL abacavir-naive individuals before "
                      "initiation, so the health increment is zero at the "
                      "guideline-compliant end regardless.")

ATTRIBUTIONS = {a.pathway: a for a in (
    CYP2C19_ATTRIBUTION, DPYD_ATTRIBUTION, THIOPURINE_ATTRIBUTION,
    ABACAVIR_ATTRIBUTION)}
