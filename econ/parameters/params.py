# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Parameter provenance registry for the economic model
====================================================

Every number that reaches a dollar figure in this report has to be answerable
to the question "where did that come from?". Before this module the answer was
often "a constant someone typed", and an internal audit put roughly two thirds
of the economic parameters in that category. A model whose inputs cannot be
traced is not wrong so much as *uncheckable*, which is worse: nobody can find
the error, including the author.

So parameters live here as :class:`Param` records rather than bare floats, and
each one carries a **tier** that states honestly how much authority stands
behind it:

``published``
    The value appears in the cited source. Someone can open the paper and read
    the number off it.

``derived``
    Computed from the cited source by a stated arithmetic step — inflated to a
    common year, converted from a rate to a probability, taken as a midpoint of
    a published range. ``note`` records the step, so the derivation can be
    disagreed with separately from the source.

``assumption``
    A judgment call with no published anchor. These are *not* forbidden — some
    quantities have no literature — but they are enumerated in the report as
    declared assumptions instead of blending in with sourced values, and
    :func:`assumption_burden` reports how much of the model's output rests on
    them.

The registry is validated at import: a ``published`` or ``derived`` parameter
without a citation is an error, and so is an ``assumption`` without a note
explaining the judgment. ``test_econ_params.py`` enforces the same rules
against the parameters actually reaching the model, so a new unsourced constant
cannot quietly appear.

Citations are given as PMID/DOI/ISBN so they resolve outside this repository.
Where a figure is an order-of-magnitude anchor rather than a number lifted from
a table, the tier is ``derived`` and the note says so — claiming a paper states
a figure it does not state would defeat the purpose of the exercise.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.params` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.params"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "params", _sys.modules[__name__])

import math
from collections.abc import Sequence
from dataclasses import dataclass

__all__ = [
    "CURATED_SOURCE_IDS",
    "DEFAULT_SEED",
    "PARAMS",
    "TIERS",
    "Param",
    "assumption_burden",
    "assumptions",
    "audit_curated_tables",
    "by_tier",
    "citation_list",
    "curated_entries",
    "draw",
    "get",
    "overridden",
    "resolve_curated_source",
    "restate",
    "restated",
    "restated_base",
    "restatement_factor",
    "sample_all",
    "sampleable",
    "validate_registry",
    "value",
]


# ── determinism ───────────────────────────────────────────────────────────────
#
# ONE SEED, NAMED ONCE. Six different magic numbers used to sit in six default
# arguments — 20260822, 20260823, 90210, 4242, 777, 12345 — so "is this run
# deterministic, and by what" could only be answered by grepping. The sample
# artifacts committed to this repository are byte-identical between runs BY
# DESIGN: a committed demo that changed every time it was regenerated could not
# be diffed, and a reader could not tell a real change from sampling noise.
#
# Determinism is not a claim about certainty. The probabilistic analysis varies
# 61 parameters per draw; fixing the seed fixes WHICH draws are taken, not
# whether they vary. Two different seeds must give different answers, and
# `test_different_seeds_give_different_results` asserts exactly that — the half
# of the property that would actually catch a regression to pinned parameters.
DEFAULT_SEED = 20260822

TIERS = ("published", "derived", "assumption")


@dataclass(frozen=True)
class Param:
    """One economic parameter with its provenance and uncertainty."""

    key: str
    value: float
    units: str
    tier: str
    note: str = ""
    source: str = ""
    citation: str = ""          # PMID / DOI / ISBN / stable URL
    #: A reference that is relevant to this parameter WITHOUT sourcing its
    #: value -- a gene list that fixes which findings a cost applies to, or
    #: the fee schedule where a rate should be looked up but has not been.
    #:
    #: SEPARATE FROM `citation` ON PURPOSE. An audit that asks only "does
    #: this entry carry a PMID?" counts a gene list as sourcing a dollar
    #: value, which is how a source-genre mismatch survives an audit that
    #: appears to pass. Keeping the two fields apart means an assumption can
    #: retain a useful reference without that reference making it look
    #: sourced, and it means `sourced` can stay a simple tier test.
    scope_citation: str = ""
    scope_note: str = ""
    #: The source's PUBLICATION year. Not a price year: a 2021 paper may state 2020 dollars (`price_year` below).
    year: int | None = None
    dist: str = ""              # "beta" | "gamma" | "lognormal" | "fixed"
    se: float | None = None
    low: float | None = None
    high: float | None = None
    #: THE PRICE YEAR, SEPARATE FROM `year` ON PURPOSE (decision D-039). The year whose dollars the source states this figure
    #: in, or the figures it is derived from, read from the source; `price_year_basis` quotes where it says so. The stored
    #: `value`, `low` and `high` stay as typed, in that year's dollars, and the engine restates them once where it uses them
    #: (`restated`, `restate`), by the same index as every other dollar (`currency.usd`). None: no price year was found, so
    #: the figure is used as typed (nominal), and `price_year_basis` says why. A publication year read as a price year would
    #: be wrong by the gap between the two (docs/evidence/PRICE-YEAR-RESOLUTION.md), which is why `year` is never used here.
    price_year: int | None = None
    price_year_basis: str = ""

    # ── validation ──────────────────────────────────────────────────────
    def validate(self) -> list[str]:
        """Return a list of provenance problems with this parameter."""
        bad: list[str] = []
        if self.tier not in TIERS:
            bad.append(f"{self.key}: tier {self.tier!r} not in {TIERS}")
        if self.tier in ("published", "derived"):
            if not self.citation.strip():
                bad.append(f"{self.key}: tier={self.tier} requires a citation")
            if not self.source.strip():
                bad.append(f"{self.key}: tier={self.tier} requires a source")
        if self.tier == "derived" and not self.note.strip():
            bad.append(f"{self.key}: tier=derived requires a note stating the "
                       f"derivation step")
        if self.tier == "assumption":
            if not self.note.strip():
                bad.append(f"{self.key}: tier=assumption requires a note "
                           f"explaining the judgment")
            if self.citation.strip():
                bad.append(f"{self.key}: tier=assumption must not cite a "
                           f"source — retier it as published/derived, or "
                           f"move the reference to scope_citation if it "
                           f"does not source the value")
        if self.scope_citation.strip() and not self.scope_note.strip():
            bad.append(f"{self.key}: scope_citation requires a scope_note "
                       f"saying what the reference DOES establish, since by "
                       f"construction it does not establish the value")
        if self.low is not None and self.high is not None and self.low > self.high:
            bad.append(f"{self.key}: low {self.low} > high {self.high}")
        if self.price_year is not None:
            if not str(self.units).startswith("$"):
                bad.append(f"{self.key}: price_year on a parameter that is not in dollars ({self.units!r})")
            if not self.price_year_basis.strip():
                bad.append(f"{self.key}: price_year requires price_year_basis, quoting where the source states it")
            if self.price_year > PRICE_YEAR:
                bad.append(f"{self.key}: price_year {self.price_year} is after the engine's price year {PRICE_YEAR}")
        return bad

    # ── convenience ─────────────────────────────────────────────────────
    @property
    def sourced(self) -> bool:
        return self.tier in ("published", "derived")

    @property
    def range(self) -> tuple | None:
        if self.low is None or self.high is None:
            return None
        return (self.low, self.high)

    def cite(self) -> str:
        """Human-readable one-line citation, or a declared-assumption label."""
        if self.tier == "assumption":
            return "Declared assumption — no published anchor"
        y = f" ({self.year})" if self.year else ""
        return f"{self.source}{y}. {self.citation}"


#: THE CONVENTION EVERY `qaly_loss_*` PARAMETER FOLLOWS.
#:
#: Three siblings used to describe three different quantities under one
#: units string ("QALYs per case"): one said "discounted ... over the
#: remaining horizon", one said "within the horizon rather than a lifetime
#: total", and one read as a disease-lifetime total. They sat in one column
#: looking comparable and were not, and the engine's single midpoint
#: discount silently double-counted the first.
#:
#: A `qaly_loss_*` value is therefore, without exception:
#:   UNDISCOUNTED -- the engine discounts once, at the horizon midpoint.
#:   PER CASE     -- per person who experiences the event, not per person
#:                   screened; prevalence and effect size are applied
#:                   separately upstream.
#:   HORIZON-BOUNDED -- accrued over expected years with disease INSIDE
#:                   `horizon_years_personal`, not over a disease lifetime.
#:
#: A source that publishes a lifetime total must be converted to this basis
#: in the note's arithmetic step, not cited as though it already were.
QALY_LOSS_ESTIMAND = (
    "undiscounted QALYs per case, accrued over expected years with disease "
    "inside the personal horizon; the engine applies the single discount"
)

def _p(*a, **kw) -> Param:
    return Param(*a, **kw)


# ══════════════════════════════════════════════════════════════════════════
# Registry
# ══════════════════════════════════════════════════════════════════════════
# Grouped by role. Keys are stable strings — other modules look parameters up
# by key rather than importing floats, so provenance travels with the value.

#: SECOND INSTANCE OF THE SAME DEFECT, ON coi_breast_ovarian AND
#: coi_colorectal. Both carried `PMID:32229578`, which resolves to "LDB1
#: Enforces Stability on Direct and Indirect Oncoprotein Partners in
#: Leukemia" (Mol Cell Biol) -- an unrelated molecular-biology paper, not a
#: cost-of-illness study. The accompanying DOI is correct and resolves to
#: the SEER-Medicare cost paper these anchors actually use, so again the
#: PMID is the wrong element and was removed rather than replaced. The
#: correct value, PMID 32522832, was adopted on 2026-11-19 once verified (Europe PMC: title, journal and DOI match;
#: HEOR-RWE review 2026-11-18, L2-07).
#:
#: Worth noting how it survived: a wrong PMID beside a right DOI passes
#: `Param.validate()`, reads as a doubly-cited parameter, and looks MORE
#: rigorous than a DOI alone. Two independent audits found two separate
#: instances, so this is a pattern in how these entries were written, not
#: a typo.
#:
#: These two anchors are also the only payer-perspective per-case sources
#: in the registry, and they are Medicare FFS age >=65 -- which is a scope
#: constraint on every row that derives from them.

#: CITATION DEFECT CORRECTED, AND ONLY HALF-CORRECTED ON PURPOSE.
#:
#: Thirteen utility and QALY parameters carried
#: `PMID:16855125 doi:10.1177/0272989X06290495`. That pair is internally
#: contradictory -- a PMID and a DOI in one string must identify one paper --
#: so at least one element was wrong regardless of any external lookup.
#:
#: The DOI is the right paper: these values are US EQ-5D catalog estimates
#: and the DOI resolves to that catalog. The PMID is the wrong element.
#: PMID:16855125 is a decision-aid randomized trial in 131 women with a
#: family history of breast/ovarian cancer or HNPCC -- topically perfect for
#: a BRCA/Lynch engine and methodologically irrelevant to a utility weight,
#: which is exactly why it survived review. `Param.validate()` passed it,
#: because a well-formed identifier is not a correct one.
#:
#: The PMID is REMOVED rather than replaced. A reported correct value exists
#: (16855129) but was not independently verified here, and substituting one
#: unverified identifier for another would repeat the original error in a
#: quieter form. The DOI identifies the paper unambiguously, so nothing is
#: lost; promoting the replacement is a deliberate edit for whoever checks
#: it against PubMed.
#:
#: Note also that six conditions these parameters are applied to have no row
#: in the cited catalog at all -- see docs/evidence/UTILITY-DECREMENTS.md.
#: A correct citation does not make the value applicable.

_REGISTRY: list[Param] = [

    # ── Method conventions ────────────────────────────────────────────────
    # RETIERED published -> derived, and the reason is the source's own.
    #
    # The old citation was Neumann, Cohen & Weinstein, NEJM 2014;371(9):796-7
    # -- a TWO-PAGE PERSPECTIVE. Tier "published" tells a reader a study
    # measured this value. None did. And the Second Panel cites that same
    # Perspective in support of using a RANGE rather than a point:
    # "Comparison with 1 specific threshold should be avoided ... analysts
    # should instead highlight how clinical or policy recommendations might
    # change with consideration of a range of thresholds." So the registry
    # was citing, as authority for a point value, a paper invoked elsewhere
    # as authority against point values.
    #
    # DERIVATION. Vanness, Lomas & Ahn (Ann Intern Med 2021;174(1):25-32) is
    # the only empirical US health-opportunity-cost estimate: $104,000/QALY
    # in 2019 USD, 95% UI $51,000-$209,000. 100,000 is that point estimate
    # rounded to one significant figure and left in 2019 dollars -- 0.96x the
    # published point, and 0.80x it once inflated to 2025. Retained at
    # 100,000 rather than moved to 104,000 because it is a decision-maker's
    # threshold, not a measurement of the world, and a round number signals
    # that correctly. The low/high now carry Vanness's interval instead of
    # the old 50k/150k convention, so the declared range means something.
    #
    # STILL dist="fixed", deliberately. Lambda is the decision-maker's
    # parameter and appears on the CEAC's x-axis; sampling it would make the
    # curve incoherent. Uncertainty in it is handled by REPORTING AT SEVERAL
    # THRESHOLDS -- see `econ.engine.nmb_at_thresholds` -- not by drawing it.
    _p("wtp_per_qaly", 118_891.36, "$/QALY (2026 USD basis)", "derived",
       note="US health opportunity cost: the health displaced elsewhere when "
            "a payer with a fixed budget funds something new. Rounded to one "
            "significant figure from the only empirical US estimate "
            "($104,000, 2019 USD) and then restated to the engine's price year "
            "(2026) with the same index as every cost: $100,000 x CPI-U medical "
            "care 592.570 (2026, January to September, preliminary) / 498.413 "
            "(2019) = $118,891.36 (decision D-038; it is not re-derived from "
            "$104,000 and not re-rounded). NOT a measurement of what a QALY is worth "
            "to a person -- willingness-to-pay studies give roughly five "
            "times more, and using that figure inside a fixed budget would "
            "approve interventions costing more health than they create. "
            "The interval below is the source's 95% uncertainty interval, "
            "which spans fourfold; results are reported at several "
            "thresholds rather than at this one alone.",
       source="Vanness DJ, Lomas J, Ahn H. A Health Opportunity Cost "
              "Threshold for Cost-Effectiveness Analysis in the United "
              "States. Ann Intern Med",
       citation="PMID:33136426 doi:10.7326/M20-1392", year=2021,
       dist="fixed", low=60_634.59, high=248_482.94),     # the source's 95% interval, $51,000 and $209,000 (2019 USD), restated by the same factor

    _p("discount_rate", 0.03, "per year", "published",
       note="Second Panel reference-case real discount rate, applied to both "
            "costs and effects; 0%/3%/5% carried as a sensitivity.",
       source="Sanders GD, et al. Recommendations for Conduct, Methodological "
              "Practices, and Reporting of Cost-effectiveness Analyses: Second "
              "Panel on Cost-Effectiveness in Health and Medicine. JAMA",
       citation="PMID:27623463 doi:10.1001/jama.2016.12195", year=2016,
       dist="fixed", low=0.0, high=0.05),

    _p("marginal_cost_fraction", 0.60, "fraction of average cost", "assumption",
       note="Averting one case frees the marginal, not the average, cost of "
            "that case — much of average cost is fixed capacity that persists. "
            "No single published ratio covers all conditions here, so 0.6 is "
            "used as a uniform conservative haircut on the cash arm, in the "
            "direction that lowers claimed savings. Varied 0.4–0.8 in PSA.\n\n"
            "RETIERED FROM `derived` TO `assumption` (decision D-045; HEOR-RWE review 2026-11-18, L2-01): the cited text sets the marginal-versus-average convention and "
            "prints no ratio, so 0.6 is a judgment. The sign of some PMS2 Lynch rows rests on it.",
       scope_citation="ISBN:9780199665877",
       scope_note="Drummond MF, Sculpher MJ, Claxton K, Stoddart GL, Torrance GW. Methods for the Economic Evaluation "
                  "of Health Care Programs, 4th ed. Oxford University Press, 2015 (ch. 7): the convention of costing "
                  "the marginal rather than the average case. It prints no ratio.",
       year=2015, dist="beta", low=0.40, high=0.80),

    _p("cycle_correction", 1.0, "method flag", "published",
       note="Simpson's 1/3 within-cycle correction; flag records the "
            "convention, the weights are generated in econ_engine.",
       source="Alarid-Escudero F, Krijkamp EM, Enns EA, et al. A Tutorial on "
              "Time-Dependent Cohort State-Transition Models in R Using a "
              "Cost-Effectiveness Analysis Example. Med Decis Making",
       citation="PMID:36112849 doi:10.1177/0272989X221121747", year=2023,
       dist="fixed"),

    # ── Test / intervention costs ─────────────────────────────────────────
    _p("cost_chip", 100.0, "$", "derived",
       note="Consumer genotyping-array retail price observed in the US direct-"
            "to-consumer market at time of writing; a market price, not a "
            "published cost estimate."
            " HELD AT ITS LIST PRICE IN THE PSA (2026-10-14): a list price has "
            "no sampling distribution, so it is varied by scenario between its "
            "registered low and high instead (HEMA 2026, 3.6.4; "
            "data/econ/uncertainty_register.json, U17).",
       source="US direct-to-consumer genotyping list prices (23andMe, "
              "AncestryDNA), retail observation",
       citation="https://www.23andme.com/dna-reports-list/", year=2026,
       dist="fixed", low=59.0, high=199.0),

    _p("cost_wgs", 599.0, "$", "derived",
       note="DERIVATION: the DTC list price for consumer 30x whole-genome "
            "sequencing, taken directly from the cited vendor pricing. Was "
            "300.0, which was the PROMOTIONAL price from the same pages -- the "
            "source line has always said LIST prices, so the old value did not "
            "match the source it cited. A promotional price is also the wrong "
            "quantity for a decision: it is a temporary offer, not what the "
            "test costs to obtain. This is a market price, not a costed "
            "estimate of production. "
            "COROLLARY, and the reason this is more than a number change: at "
            "300 the value sat 300 below the midpoint of its own [200, 999] "
            "range, so 38.2% of PSA draws landed exactly on a bound and the "
            "gamma was truncated into two point masses. At 599 the value "
            "sits at the midpoint of that range (599.5) and on-bound draws "
            "fall to 4.4%. The range was "
            "evidently authored around this center and the promo value had "
            "been pulling against it."
            " HELD AT ITS LIST PRICE IN THE PSA (2026-10-14): a list price has "
            "no sampling distribution, so it is varied by scenario between its "
            "registered low and high instead (HEMA 2026, 3.6.4; "
            "data/econ/uncertainty_register.json, U17).",
       source="US direct-to-consumer 30x WGS list prices (Nebula Genomics, "
              "Dante Labs), retail observation",
       citation="https://nebula.org/whole-genome-sequencing-dna-test/", year=2026,
       dist="fixed", low=200.0, high=999.0),

    _p("cost_analysis_bundle", 700.0, "$", "derived",
       note="One-time cost of the inputs this report models: ~$200 genotyping "
            "plus ~$500 for the laboratory panel. Sum of two market prices."
            " HELD AT ITS LIST PRICE IN THE PSA (2026-10-14): a list price has "
            "no sampling distribution, so it is varied by scenario between its "
            "registered low and high instead (HEMA 2026, 3.6.4; "
            "data/econ/uncertainty_register.json, U17).",
       source="Retail genotyping price plus US self-pay comprehensive "
              "laboratory panel price, retail observation",
       citation="https://www.questhealth.com/", year=2026,
       dist="fixed", low=300.0, high=1_500.0),

    _p("cost_genetic_counseling", 400.0, "$", "derived",
       note="Single US genetic-counseling session, self-pay; midpoint of the "
            "commonly quoted $200–600 range.",
       source="National Society of Genetic Counselors, patient FAQ on cost of "
              "genetic counseling",
       citation="https://www.nsgc.org/Policy-Research-and-Publications/"
                "Genetic-Testing-and-Counseling", year=2026,
       dist="gamma", low=200.0, high=600.0),

    _p("cost_partner_carrier_panel", 300.0, "$", "derived",
       note="Expanded carrier panel for one partner, self-pay list price."
            " HELD AT ITS LIST PRICE IN THE PSA (2026-10-14): a list price has "
            "no sampling distribution, so it is varied by scenario between its "
            "registered low and high instead (HEMA 2026, 3.6.4; "
            "data/econ/uncertainty_register.json, U17).",
       source="US expanded carrier screening self-pay list prices (Invitae, "
              "Myriad Foresight), retail observation",
       citation="https://www.invitae.com/en/providers/test-catalog", year=2026,
       dist="fixed", low=250.0, high=600.0),

    _p("cost_statin_10yr", 500.0, "$", "derived",
       note="Ten years of generic statin at US generic pricing (~$4/month "
            "cash price), excluding monitoring visits.",
       source="US generic statin cash prices (GoodRx atorvastatin), retail "
              "observation",
       citation="https://www.goodrx.com/atorvastatin", year=2026,
       dist="gamma", low=200.0, high=2_000.0),

    # F-PCSK9 (2026-11-28, review R2 item 7): the price and persistence of a PCSK9 inhibitor, read in the paper, for the PCSK9 gene anchor.
    _p("pcsk9i_annual_price", 7_200.0, "$ per year", "published",
       note="Annual direct-to-consumer LIST price (not a net price) of evolocumab, 2025 US dollars: 7,200. The same paper prints alirocumab at "
            "6,600 a year and inclisiran at 10,800 for year 1 and 7,200 a year after; the low bound is alirocumab's. Paired with the "
            "evolocumab trial in `pcsk9i_trial_hazard_ratio`.",
       source="Kellogg et al., JAMA Netw Open 2026;9(5):e2610707, Methods, Costs and Resources (owner-attested copy)",
       citation="doi:10.1001/jamanetworkopen.2026.10707", year=2026,
       dist="fixed", low=6_600.0, high=7_200.0, price_year=2025,
       price_year_basis="the paper states its prices in 2025 US dollars (Methods, Costs and Resources)"),

    _p("pcsk9i_annual_discontinuation", 0.07, "per year", "published",
       note="Share of patients who stop the drug each year, as the paper states it (its refs 8 and 9, the open-label extension studies); applied "
            "to the expected years on drug over the horizon.",
       source="Kellogg et al., JAMA Netw Open 2026;9(5):e2610707, Methods (owner-attested copy)",
       citation="doi:10.1001/jamanetworkopen.2026.10707", year=2026, dist="fixed"),

    _p("pcsk9i_trial_hazard_ratio", 0.80, "hazard ratio", "published",
       note="Evolocumab against placebo on a statin background, the key secondary end point (cardiovascular death, myocardial infarction or "
            "stroke), median follow-up 2.2 years, 27,564 patients with atherosclerotic cardiovascular disease and LDL cholesterol of 70 mg/dL "
            "or more: 816 events (5.9%) against 1013 (7.4%), hazard ratio 0.80 (95% CI 0.73 to 0.88). The primary end point, which adds "
            "unstable angina and revascularization, is 0.85 (0.79 to 0.92). A TRIAL-MEASURED effect, in a population with established disease "
            "on statins and not in carriers of an FH variant; not the derived 32% stroke reduction of the price paper.",
       source="Sabatine MS et al., N Engl J Med 2017;376:1713-1722 (FOURIER), abstract, read through PubMed on 2026-11-28",
       citation="PMID:28304224", year=2017, dist="fixed", low=0.73, high=0.88),

    _p("cost_dpp_program", 3_000.0, "$", "derived",
       note="Cost of delivering a year of the CDC-recognized Diabetes "
            "Prevention Program lifestyle intervention per participant; the "
            "DPP trial's own direct program cost, inflated to present-day "
            "dollars as an order-of-magnitude anchor.",
       source="Diabetes Prevention Program Research Group. Within-trial "
              "cost-effectiveness of lifestyle intervention or metformin for "
              "the primary prevention of type 2 diabetes. Diabetes Care",
       # PMID 12832381 opened an endometriosis paper; 12941712 is the paper this DOI belongs to (PubMed, 2026-11-19; L2-07)
       citation="PMID:12941712 doi:10.2337/diacare.26.9.2518", year=2003,
       dist="gamma", low=500.0, high=6_000.0,
       price_year_basis="NONE FOUND (D-039): the note says the trial's cost was already inflated to present-day dollars "
                        "without naming the year, so the source's own price year is not this figure's; the abstract states "
                        "none and the full text was not obtained. Used as typed; no engine path reads it."),

    # ── Effect sizes ──────────────────────────────────────────────────────
    # RE-SOURCED. This entry previously carried tier `published` against a
    # CTT citation that does not print its value: CTT 2012 reports RRR 0.21
    # overall per 1.0 mmol/L of LDL lowering, on a composite that adds
    # coronary revascularization to the MI-and-stroke endpoint the risk model
    # uses, over ~5 years rather than ten. Three transfers, two of which move
    # the number in opposite directions.
    #
    # USPSTF 2022 removes all three at once: it is primary prevention, it is
    # trial-arm (not per-mmol/L), and it reports the two components of the
    # endpoint SEPARATELY, so the revascularization-bearing composite can be
    # left alone. Its own composite (RR 0.72) is deliberately NOT used for
    # that reason.
    #
    # THE ARITHMETIC STEP, stated so it can be disagreed with: PREVENT's
    # 10-year ASCVD endpoint is myocardial infarction, coronary death and
    # stroke. A composite relative reduction over those components is an
    # incidence-weighted average of the component reductions, so whatever the
    # MI-to-stroke mix, it lies between them -- 0.22 and 0.33. This
    # repository registers no MI:stroke incidence split, so the midpoint is
    # taken and the full bound is carried as the interval. The interval is
    # therefore ENDPOINT-MIX uncertainty; trial sampling error is wider
    # (0.10-0.40 across the two confidence intervals) and is not carried here.
    _p("statin_rrr_primary", 0.275, "relative risk reduction", "derived",
       note="Midpoint of the two component reductions USPSTF 2022 reports "
            "for primary prevention: myocardial infarction RR 0.67 (RRR "
            "0.33) and stroke RR 0.78 (RRR 0.22). PREVENT's endpoint is MI, "
            "coronary death and stroke, so its composite reduction is an "
            "incidence-weighted average of those two and lies between them; "
            "no MI:stroke split is registered, so the midpoint is used and "
            "the component range is carried as the interval. USPSTF's own "
            "composite (RR 0.72) is deliberately not used because it "
            "includes coronary revascularization, which PREVENT's endpoint "
            "does not. Applied as a flat 10-year multiplier: the trials ran "
            "6 months to 6 years, so extrapolation to ten years is assumed "
            "and is not established by this source.",
       source="Chou R, Cantor A, Dana T, Wagner J, Ahmed AY, Fu R, Ferencik "
              "M. Statin Use for the Primary Prevention of Cardiovascular "
              "Disease in Adults: Updated Evidence Report and Systematic "
              "Review for the US Preventive Services Task Force. JAMA "
              "2022;328(8):754-771 (22 trials, N=90,624)",
       citation="PMID:35997724 doi:10.1001/jama.2022.12138", year=2022,
       dist="beta", se=0.03, low=0.22, high=0.33),

    _p("dpp_rrr", 0.58, "relative risk reduction", "published",
       note="Reduction in incidence of type 2 diabetes with intensive "
            "lifestyle intervention versus placebo over 2.8 years.",
       source="Knowler WC, Barrett-Connor E, Fowler SE, et al. Reduction in "
              "the incidence of type 2 diabetes with lifestyle intervention or "
              "metformin. N Engl J Med",
       citation="PMID:11832527 doi:10.1056/NEJMoa012512", year=2002,
       dist="beta", se=0.05, low=0.48, high=0.66),

    _p("prediabetes_progression_10yr", 0.35, "probability", "derived",
       note="Cumulative 10-year progression from prediabetes to type 2 "
            "diabetes, taken from the middle of the wide published range "
            "(annual conversion ~5–10%/yr compounds to roughly 0.25–0.50).",
       source="Tabák AG, Herder C, Rathmann W, Brunner EJ, Kivimäki M. "
              "Prediabetes: a high-risk state for diabetes development. Lancet",
       citation="PMID:22683128 doi:10.1016/S0140-6736(12)60283-9", year=2012,
       dist="beta", low=0.20, high=0.55),

    # ── Cost of illness ───────────────────────────────────────────────────
    _p("coi_mace", 85_000.0, "$ per case", "derived",
       note="Acute plus first-year care for a major adverse cardiovascular "
            "event, as an order-of-magnitude anchor spanning MI and stroke; "
            "national aggregate CVD costs divided across event counts rather "
            "than a per-case figure published as such.",
       source="Tsao CW, Aday AW, Almarzooq ZI, et al. Heart Disease and Stroke "
              "Statistics — 2023 Update. Circulation",
       citation="PMID:36695182 doi:10.1161/CIR.0000000000001123", year=2023,
       dist="gamma", low=40_000.0, high=150_000.0,
       price_year_basis="NONE STATED (D-039): Chapter 28 gives a data period, MEPS spending \"average annual 2018 to "
                        "2019\", with no inflation step and no price year (only the indirect costs are \"inflated to "
                        "2019\"). Used as typed, as docs/evidence/COI-ANCHOR-VERIFICATION.md rules. Read as 2019 dollars "
                        "it would be $101,057.66 (x1.18891; from 2018, $103,915.25): the owner's call. Full text read "
                        "(PMC12135016)."),

    _p("coi_t2d", 85_000.0, "$ per case", "derived",
       note="Excess lifetime medical cost attributable to type 2 diabetes; "
            "derived from annual per-capita excess expenditure (~$12k) carried "
            "over a typical post-diagnosis horizon, discounted.",
       source="Parker ED, Lin J, Mahoney T, et al. Economic Costs of Diabetes "
              "in the U.S. in 2022. Diabetes Care",
       citation="PMID:37909353 doi:10.2337/dci23-0085", year=2024,
       dist="gamma", low=40_000.0, high=180_000.0, price_year=2022,
       price_year_basis="Abstract: costs \"in 2022\", comparisons \"stated in 2022 dollars\"; the per-capita figure behind "
                        "this one, $12,022 attributable to diabetes, is a 2022 figure. Abstract read (PubMed)."),

    _p("coi_alzheimer", 200_000.0, "$ per case", "derived",
       note="Lifetime formal care cost of dementia, excluding the substantially "
            "larger unpaid-caregiving component, which is carried separately in "
            "the societal perspective.",
       source="Alzheimer's Association. 2023 Alzheimer's Disease Facts and "
              "Figures. Alzheimers Dement",
       citation="PMID:36918389 doi:10.1002/alz.13016", year=2023,
       dist="gamma", low=100_000.0, high=400_000.0, price_year=2022,
       price_year_basis="Use and Costs of Care: the lifetime cost of care is \"$392,874 in 2022 dollars\"; the methods "
                        "appendix: \"All cost estimates were inflated to year 2022 dollars\". Full report read."),

    _p("coi_depression", 55_000.0, "$ per case", "derived",
       note="Per-person share of the US major-depressive-disorder burden over "
            "a multi-year episode horizon; the source reports an aggregate "
            "national burden and a per-person annual figure, which is carried "
            "forward here rather than quoted directly.",
       source="Greenberg PE, Fournier AA, Sisitsky T, et al. The Economic "
              "Burden of Adults with Major Depressive Disorder in the United "
              "States (2010 and 2018). Pharmacoeconomics",
       citation="PMID:33950419 doi:10.1007/s40273-021-01019-4", year=2021,
       dist="gamma", low=20_000.0, high=120_000.0, price_year=2020,
       price_year_basis="Methods: \"Costs were adjusted to $US, year 2020 values, using the medical care index of the "
                        "Consumer Price Index.\" Full text read (PMC8097130)."),

    _p("coi_substance_use", 60_000.0, "$ per case", "derived",
       note="Per-person healthcare-sector share of excessive-alcohol and "
            "substance-use cost; the source reports national totals dominated "
            "by lost productivity, and only the healthcare share is taken here.",
       source="Sacks JJ, Gonzales KR, Bouchery EE, Tomedi LE, Brewer RD. 2010 "
              "National and State Costs of Excessive Alcohol Consumption. "
              "Am J Prev Med",
       citation="PMID:26477807 doi:10.1016/j.amepre.2015.05.031", year=2015,
       dist="gamma", low=20_000.0, high=150_000.0, price_year=2010,
       price_year_basis="Abstract: the 2006 cost components were \"projected to 2010\" by incidence and by \"price (e.g., "
                        "inflation rate in cost of medical care)\"; the total is \"$249.0 billion in 2010\". Abstract read; "
                        "full text not obtained."),

    _p("coi_autoimmune", 95_000.0, "$ per case", "derived",
       note="Multi-year direct medical cost of an established autoimmune "
            "condition, anchored on rheumatoid arthritis as the costed "
            "exemplar; the panel that routes here spans several conditions of "
            "differing cost, so this is a class-level anchor.",
       source="Birnbaum H, Pike C, Kaufman R, Marynchenko M, Kidolezi Y, "
              "Cifaldi M. Societal cost of rheumatoid arthritis patients in "
              "the US. Curr Med Res Opin",
       citation="PMID:19908947 doi:10.1185/03007990903422307", year=2010,
       dist="gamma", low=30_000.0, high=200_000.0, price_year=2005,
       price_year_basis="Abstract: societal costs are \"$19.3 billion and $39.2 billion (in 2005 dollars)\", and the "
                        "annual excess health care costs ($8.4 billion) are part of them. Abstract read; full text not "
                        "obtained."),

    _p("coi_urologic", 25_000.0, "$ per case", "assumption",
       note="Direct medical cost of recurrent stone disease and related "
            "urologic care over a multi-year horizon, meant to come from national "
            "urologic-disease expenditure per affected person.\n\n"
            "RETIERED FROM `derived` TO `assumption` (decision D-045; HEOR-RWE review 2026-11-18, L2-01): the $25,000 was not located in the cited edition (its "
            "stone-disease chapter is no longer posted), so no stated arithmetic leads to it. Its price year stays as "
            "D-039 set it.",
       scope_citation="https://www.niddk.nih.gov/about-niddk/strategic-plans-reports/urologic-diseases-in-america",
       scope_note="Litwin MS, Saigal CS (eds). Urologic Diseases in America. NIH Publication 12-7865, US Department of "
                  "Health and Human Services, 2012: the expenditure series the figure was meant to come from, and its "
                  "price year. The figure itself was not located there.",
       year=2012,
       dist="gamma", low=8_000.0, high=60_000.0, price_year=2009,
       price_year_basis="Chapter 15 (Methods) of the edition the publication number names, NIH Publication No. 12-7865: "
                        "\"All expenditures for medical and pharmacy services were reported in 2009 dollars\", by the BLS "
                        "CPI. Read in the chapter PDF on the NIDDK page. The $25,000 itself was not located: the edition's "
                        "stone-disease chapter is no longer posted there."),

    _p("coi_iron_overload", 40_000.0, "$ per case", "assumption",
       note="Lifetime cost of clinically expressed hereditary hemochromatosis "
            "including surveillance and phlebotomy; most C282Y homozygotes "
            "never express, which is handled by penetrance upstream, not here.\n\n"
            "RETIERED FROM `derived` TO `assumption` (decision D-045; HEOR-RWE review 2026-11-18, L2-01): the cited study is a screening-prevalence cohort and reports "
            "no costs, so it cannot source a dollar value.",
       scope_citation="PMID:15858186 doi:10.1056/NEJMoa041534",
       scope_note="Adams PC, Reboussin DM, Barton JC, et al. Hemochromatosis and iron-overload screening in a racially "
                  "diverse population. N Engl J Med 2005: how common the genotype this cost applies to is. It reports "
                  "no costs.",
       year=2005,
       dist="gamma", low=10_000.0, high=120_000.0,
       price_year_basis="NONE FOUND (D-039): the cited study is a screening-prevalence cohort and reports no costs "
                        "(abstract read), so it has no price year to lend this figure. Used as typed."),

    _p("coi_colorectal", 120_000.0, "$ per case", "derived",
       note="Direct medical cost of treated colorectal cancer across stages, "
            "as a stage-weighted anchor.",
       source="Mariotto AB, Enewold L, Zhao J, Zeruto CA, Yabroff KR. Medical "
              "Care Costs Associated with Cancer Survivorship in the United "
              "States. Cancer Epidemiol Biomarkers Prev",
       citation="PMID:32522832 doi:10.1158/1055-9965.EPI-19-1534", year=2020,
       dist="gamma", low=50_000.0, high=250_000.0, price_year=2019,
       price_year_basis="Methods: \"Costs are reported in 2019 US dollars\", inflated with the medical-care CPI-U. Full "
                        "text read (PMC9514601)."),

    _p("coi_breast_ovarian", 150_000.0, "$ per case", "derived",
       note="Direct medical cost of treated breast or ovarian cancer, "
            "stage-weighted; ovarian sits above and early-stage breast below "
            "this anchor.",
       source="Mariotto AB, Enewold L, Zhao J, Zeruto CA, Yabroff KR. Medical "
              "Care Costs Associated with Cancer Survivorship in the United "
              "States. Cancer Epidemiol Biomarkers Prev",
       citation="PMID:32522832 doi:10.1158/1055-9965.EPI-19-1534", year=2020,
       dist="gamma", low=60_000.0, high=300_000.0, price_year=2019,
       price_year_basis="Methods: \"Costs are reported in 2019 US dollars\", inflated with the medical-care CPI-U. Full "
                        "text read (PMC9514601)."),

    _p("coi_pathogenic_generic", 100_000.0, "$ per case", "assumption",
       note="Fallback anchor for an actionable monogenic finding whose gene is "
            "not individually costed; set near the middle of the costed "
            "ACMG-gene conditions above.\n\n"
            "RETIERED FROM `derived` TO `assumption` (decision D-045; HEOR-RWE review 2026-11-18, L2-01): the cited list is a gene list with no costs, the case "
            "`intervention_cost_monogenic` was retiered for, and the value is set between other anchors.",
       scope_citation="PMID:40568962",
       scope_note="ACMG SF v3.3 (Lee K, Abul-Husn NS, Amendola LM, et al., Genet Med 2025), the list in force, names "
                  "WHICH GENES this cost applies to; it superseded v3.2 (Miller DT et al., Genet Med 2023, PMID 37347242), "
                  "and the engine's actionable bucket still follows its older 48-gene map until the owner moves it (Lane B, "
                  "B7). It is a gene list and contains no costs.",
       year=2023,
       dist="gamma", low=30_000.0, high=300_000.0,
       price_year_basis="NONE FOUND (D-039): the cited list is a gene list with no costs (full text read: no dollar "
                        "figure), and the value is set between anchors of different price years. Used as typed."),

    # ── Utilities / QALY decrements ───────────────────────────────────────
    # ESTIMAND REPAIR. This note said "Discounted", and it was the only
    # qaly_loss_* that did. The engine discounts every one of them once at
    # the horizon midpoint (econ/engine.py: `qaly_gained = cases_averted *
    # qloss * disc`), so a value that arrived pre-discounted would be
    # discounted twice -- and a reader comparing this figure against its
    # siblings would be comparing a present value to five undiscounted ones
    # under one units string. See QALY_LOSS_ESTIMAND below.
    _p("qaly_loss_mace", 1.5, "QALYs per case", "derived",
       note="UNDISCOUNTED quality-adjusted life-years lost to a non-fatal "
            "major cardiovascular event, accrued over the expected years "
            "with disease inside the personal horizon, from the published "
            "post-event utility decrement. The engine applies the single "
            "discount; this figure must not carry one.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.5, high=4.0),

    _p("qaly_loss_t2d", 2.0, "QALYs per case", "derived",
       note="QALYs lost to type 2 diabetes over the modeled horizon, from the "
            "published per-year utility decrement applied across expected "
            "years with disease.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.8, high=5.0),

    # TIER REPAIR: "published" was false, and audibly so. Sullivan & Ghushchyan
    # Table 1 is STRATIFIED ONLY -- there is no overall total row, and no row
    # anywhere reports 0.85. The printed strata run 0.922 (age 18-29) down to
    # 0.736 (80+), with female 0.854, male 0.880 and white 0.867. 0.85 is a
    # rounded central estimate ACROSS those strata, which is a derivation, not
    # a quotation. Calling it "published" claimed a number the paper prints,
    # and it does not print this one.
    #
    # The note was wrong in a second, independent way: it said "adults without
    # the modeled condition", but the Table 1 population carries a mean of
    # 0.7-4.3 chronic conditions per person. So this well-state utility is
    # already net of background morbidity, which makes it CONSERVATIVE as a
    # healthy-state weight -- worth knowing, because it biases the model's
    # QALY gains downward rather than upward.
    _p("utility_healthy", 0.85, "utility weight", "derived",
       note="Well-state EQ-5D index weight, taken as a rounded central "
            "estimate across the published age and sex strata (0.922 at "
            "18-29 falling to 0.736 at 80+; female 0.854, male 0.880). The "
            "source reports no overall mean, so this is an average over its "
            "strata rather than a figure it prints. NOT condition-free: the "
            "source population carries 0.7-4.3 chronic conditions per person, "
            "so this weight already embeds background morbidity and is "
            "conservative as a well state. What would settle it is an "
            "age-standardized US EQ-5D mean for adults screened free of the "
            "modeled conditions.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="beta", low=0.78, high=0.92),

    _p("utility_post_event", 0.70, "utility weight", "derived",
       note="Well-state utility less the published decrement for established "
            "cardiovascular disease; used as the diseased state in the "
            "state-transition model.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="beta", low=0.55, high=0.82),

    # ── Per-condition QALY decrements ─────────────────────────────────────
    # These were briefly all pointing at qaly_loss_mace, which claimed a
    # non-fatal cardiovascular event's decrement for dementia, depression and
    # kidney stones alike. That is wrong on its face, and it also corrupted the
    # sensitivity analysis: one placeholder doing the work of seven conditions
    # dominated the tornado, so the report named it as the model's key driver
    # when it was really just the most overloaded constant.
    _p("qaly_loss_dementia", 4.0, "QALYs per case", "derived",
       note="Dementia carries a large utility decrement over a long course. "
            "Derived from the published EQ-5D decrement for dementia applied "
            "across expected years with disease — substantially larger than a "
            "cardiovascular event's, which is why it needs its own parameter.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=1.5, high=8.0),

    _p("qaly_loss_depression", 1.2, "QALYs per case", "derived",
       note="Recurrent major depression, from the published per-year utility "
            "decrement across an expected number of episode-years within the "
            "horizon rather than a lifetime total.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.4, high=3.5),

    _p("qaly_loss_autoimmune", 1.8, "QALYs per case", "derived",
       note="Established autoimmune disease, anchored on the rheumatoid-"
            "arthritis decrement as the costed exemplar; the panel routing "
            "here spans conditions of differing severity.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.5, high=4.5),

    _p("qaly_loss_substance_use", 1.5, "QALYs per case", "derived",
       note="Substance-use disorder over a multi-year course, from the "
            "published decrement for the condition class.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.4, high=4.0),

    _p("qaly_loss_urologic", 0.4, "QALYs per case", "derived",
       note="Recurrent stone disease and related urologic care: episodic and "
            "largely reversible, so the decrement is far smaller than the "
            "chronic conditions above. Kept distinct precisely because "
            "borrowing a cardiovascular figure here would overstate it "
            "several-fold.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.1, high=1.5),

    _p("qaly_loss_iron_overload", 1.0, "QALYs per case", "derived",
       note="Clinically expressed hemochromatosis with organ involvement; "
            "most carriers never express, which is handled by penetrance "
            "upstream rather than by shrinking this figure.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.2, high=3.0),

    _p("qaly_loss_cancer", 2.5, "QALYs per case", "derived",
       note="Treated solid-tumor cancer across stages, stage-weighted; "
            "applied to the colorectal and breast/ovarian anchors.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=0.8, high=6.0),

    _p("qaly_loss_pathogenic_generic", 2.2, "QALYs per case", "assumption",
       note="Fallback decrement for an actionable monogenic finding whose "
            "gene is not individually costed. The ACMG secondary-findings "
            "list is dominated by hereditary cancer and inherited cardiac "
            "conditions, so this sits between the two rather than borrowing "
            "either — a generic bucket should not silently inherit a "
            "specific condition's quality-of-life loss.\n\n"
            "RETIERED FROM `derived` TO `assumption` (decision D-045; HEOR-RWE review 2026-11-18, L2-01): a judgment between two anchors; the cited EQ-5D catalog has "
            "no row for a generic actionable finding.",
       scope_citation="doi:10.1177/0272989X06290495",
       scope_note="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores for Chronic Conditions in the United "
                  "States. Med Decis Making 2006: the catalog the neighboring anchors draw on. It has no row for this "
                  "bucket.",
       year=2006, dist="gamma", low=0.5, high=6.0),

    # ── Prospective yield of sequencing over a genotyping chip ────────────
    # These answer "what is sequencing likely to find that my chip did not",
    # which is a different question from "what did sequencing find" and the
    # only one that can be answered before buying it.
    _p("wgs_yield_acmg_secondary", 0.020, "probability", "derived",
       note="Probability that an unselected adult carries a reportable "
            "pathogenic variant in an ACMG secondary-findings gene. "
            "Population screening cohorts report roughly 1–3% depending on "
            "how many genes are returned; 2% sits in the middle of that "
            "range. Genotyping arrays detect almost none of these, because "
            "they type specific known positions rather than reading the gene.",
       source="Grzymski JJ, Elhanan G, Morales Rosado JA, et al. Population "
              "genetic screening efficiently identifies carriers of "
              "autosomal dominant diseases. Nat Med",
       citation="PMID:33020650 doi:10.1038/s41591-020-1093-z", year=2020,
       dist="beta", low=0.008, high=0.040),

    _p("chip_detection_share_monogenic", 0.10, "fraction", "derived",
       note="Share of pathogenic variants in a given actionable gene that a "
            "consumer genotyping array actually detects. Arrays type a fixed "
            "set of positions — the authorized consumer BRCA report covers "
            "three founder variants out of thousands of known pathogenic "
            "ones — so a negative chip result is close to uninformative for "
            "monogenic disease. This is the single biggest reason sequencing "
            "adds anything.",
       source="US Food and Drug Administration. FDA authorizes, with special "
              "controls, direct-to-consumer test for three BRCA1/BRCA2 "
              "breast cancer mutations (limitations of array-based reporting)",
       citation="https://www.fda.gov/news-events/press-announcements/"
                "fda-authorizes-special-controls-direct-consumer-test-"
                "reporting-three-mutations-brca-breast-cancer", year=2018,
       dist="beta", low=0.02, high=0.35),

    # REGISTERED SO IT IS AUDITABLE, NOT BECAUSE IT BECAME SOURCED.
    #
    # This lived in `econ/decision.py` as a bare `pgx_value_per_person =
    # 250.0` with the inline comment "modest, and mostly captured already".
    # Because it never went through this registry it carried no tier and
    # appeared in no parameter-coverage audit, while multiplying
    # `chip_pgx_coverage` below to price the entire pharmacogenomic
    # contribution at $37.50 per person. An invented number is bad; an
    # invented number invisible to the audit that exists to find invented
    # numbers is worse, and that is the part this fixes.
    #
    # Deliberately NO `citation`: there is no source, and supplying one
    # would defeat the purpose. `scope_citation` carries a reference that
    # BOUNDS the quantity without establishing it -- the only CYP2D6 CEA
    # with an explicit price year found genotyping not cost-effective at
    # EUR 190/test (ICER EUR 1,333,000/QALY, 2014 EUR, Dutch insurer,
    # 12-week horizon), which is evidence that a per-person PGx value of
    # this magnitude is optimistic rather than conservative.
    # REGISTERED SO THE BIA'S OFFSET IS AUDITABLE.
    #
    # This was `annual_offset_per_actionable: float = 900.0`, a bare default
    # in `econ/markov.py::budget_impact`. Two problems compounded. It was
    # outside this registry, so it carried no tier and no parameter audit
    # saw it -- while being the single term that decides whether the
    # published budget impact is a net cost or a net saving. And
    # `econ/decision.py::budget_impact` accepted a `per_person_offset`
    # argument that it never forwarded, so a caller's offset was silently
    # discarded and this default applied regardless: passing 0 and 5000
    # produced an identical maximum budget burden of 1,400,000.
    #
    # Deliberately NO `citation`: there is no source for 900, and the
    # registry refuses a citation on tier "assumption" anyway. What would
    # settle it is a payer-perspective annual cost offset per actionable
    # finding, with a stated price year and a stated condition mix -- the
    # mix matters, because an offset averaged over a cancer-heavy panel is
    # not the same quantity as one averaged over a PGx-heavy panel.
    _p("bia_annual_offset_per_actionable", 900.0, "USD/person/year",
       "assumption",
       note="Annual cost offset per actionable finding, used by the budget "
            "impact analysis and ramped over the first two years. UNSOURCED "
            "and no price year attaches to it. It is the term that decides "
            "whether the BIA reports a net cost or a net saving, so its "
            "status governs the status of that whole output. A payer-"
            "perspective offset study with a stated price year and condition "
            "mix would settle it; a per-test price would not, being a "
            "different quantity.",
       scope_citation="ISPOR BIA Task Force",
       scope_note="Bounds the METHOD, not the value: the Task Force sets the "
                  "BIA conventions this function follows (ramped offsets, "
                  "per-member-per-month reporting). It does not supply an "
                  "offset magnitude."),

    _p("pgx_value_per_person", 250.0, "USD/person", "assumption",
       note="Per-person value of pharmacogenomic information, before "
            "subtracting what a consumer array already captures. UNSOURCED: "
            "no published per-person PGx value underwrites this figure, and "
            "no price year attaches to it. What would settle it is a CEA "
            "reporting incremental value per person genotyped, with a stated "
            "price year and perspective -- not a per-test cost, which is a "
            "different quantity. Until then this is a judgment and the "
            "downstream `marginal_chip_to_wgs` figure inherits that status.",
       scope_citation="PMID 28033366",
       scope_note="Bounds rather than sources: a Dutch CYP2D6 CEA (2014 EUR) "
                  "found genotyping not cost-effective at EUR 190/test, "
                  "ICER EUR 1,333,000/QALY. Relevant because it suggests "
                  "this value is optimistic; it does not measure it."),

    _p("chip_pgx_coverage", 0.85, "fraction", "assumption",
       note="Share of the clinically actionable pharmacogenomic variation a "
            "consumer array already captures. The main CPIC star alleles sit "
            "at common typed positions, so sequencing adds comparatively "
            "little here — which matters, because pharmacogenomics is the "
            "highest-prevalence category and would otherwise dominate a "
            "prospective estimate of what sequencing is worth. Judgment: "
            "coverage varies by array and by gene, and CYP2D6 in particular "
            "is poorly resolved by both technologies.",
       dist="beta", low=0.50, high=0.98),

    _p("wgs_yield_carrier_expanded", 0.60, "probability", "derived",
       note="Probability that an individual carries at least one recessive "
            "condition on an expanded carrier panel. Reported for "
            "completeness only — reproductive findings are deliberately not "
            "monetized anywhere in this model, so this contributes nothing "
            "to the dollar figure.",
       source="Haque IS, Lazarin GA, Kang HP, Evans EA, Goldberg JD, Wapner "
              "RJ. Modeled Fetal Risk of Genetic Diseases Identified by "
              "Expanded Carrier Screening. JAMA",
       citation="PMID:27532916 doi:10.1001/jama.2016.11139", year=2016,
       dist="beta", low=0.30, high=0.90),

    # ── Decision-layer parameters ─────────────────────────────────────────
    # These sat as default arguments in econ_decision.py, where each one
    # decided the sign or the substance of a reported result while being
    # invisible to the provenance count, the tornado and EVPPI. By the standard
    # applied to the rest of the model they belong here.
    _p("inequality_aversion", 11.0, "Atkinson parameter", "assumption",
       note="Strength of preference for reducing health inequality in the "
            "distributional analysis. Values around this magnitude appear in "
            "the English distributional cost-effectiveness literature, which "
            "elicits far stronger aversion than economic intuition suggests; "
            "this is recorded as a judgment rather than cited because the "
            "figure is carried here from memory of that literature and has "
            "not been verified against a specific paper. The result is "
            "sensitive to it, so it is reported as an input.",
       dist="gamma", low=0.0, high=30.0),

    _p("subgroup_annual_incidence", 0.01, "probability per year", "assumption",
       note="Annual incidence used for the illustrative age-and-sex subgroup "
            "table. The table exists to show how competing mortality changes "
            "the value of prevention with age, which it does at any plausible "
            "incidence; it is not a personalized risk estimate and is labeled "
            "as illustrative in the report.",
       dist="beta", low=0.001, high=0.05),

    # ── Default finding parameters ────────────────────────────────────────
    # The entire benefit side of the pooled model runs on these two numbers.
    # They were bare literals in value_of_information._collect, which meant
    # they could not be varied in sensitivity analysis and never appeared in
    # any provenance count — the most load-bearing figures in the model were
    # also the least visible. Registering them as declared assumptions is the
    # honest description, and it lets the tornado report their influence.
    _p("baseline_event_probability", 0.20, "probability", "assumption",
       note="Probability, over the modeled horizon, that a person with an "
            "elevated-risk finding experiences the condition it points to, "
            "where no condition-specific estimate is available. A generic "
            "stand-in for a quantity that genuinely varies by condition, age "
            "and sex; it drives every dollar on the benefit side, so it is "
            "varied widely in sensitivity analysis rather than defended.",
       dist="beta", low=0.05, high=0.45),

    _p("baseline_event_probability_dementia", 0.15, "probability", "assumption",
       note="As above, for dementia specifically, set lower than the generic "
            "default to reflect that the horizon ends before most of the "
            "lifetime risk is realized. Judgment, not an epidemiological "
            "estimate.",
       dist="beta", low=0.03, high=0.35),

    _p("actionable_rrr", 0.30, "relative risk reduction", "assumption",
       note="Risk reduction achievable by acting on a genomic finding where "
            "no trial-specific effect is available. Chosen to sit near the "
            "measured statin primary-prevention effect (0.27) as a plausible "
            "order of magnitude for a well-executed preventive response. This "
            "is the single most influential assumption in the model; the "
            "range spans doing appreciably less and appreciably better than a "
            "statin.",
       dist="beta", low=0.05, high=0.55),

    # ── Condition-specific effect of acting ──────────────────────────────
    #
    # `actionable_rrr` below is one generic number applied to every condition
    # with no gene anchor, and it is the second-largest driver in the tornado
    # with no citation at all. Where a trial has measured the effect of the
    # action this model actually prices, that measurement is registered here
    # and used instead. The generic figure survives only as the last resort,
    # and each of these carries the trial's own confidence interval as its
    # sensitivity range rather than an invented one.

    _p("baseline_event_probability_parkinsons", 0.10, "probability",
       "derived",
       note="Ten-year probability of Parkinson's disease for an LRRK2 G2019S "
            "carrier. DERIVED from cumulative penetrance, and the choice of "
            "source is the whole point: clinic-ascertained families give 91% "
            "by age 80, while this UNSELECTED cohort gives 26% — the same "
            "variant, a threefold difference, and the higher figure is an "
            "artifact of how carriers were found. The cumulative 26% is "
            "apportioned across the roughly twenty-five years over which "
            "onset is concentrated, giving about a tenth per decade against "
            "the model's ten-year horizon. Replaces an uncited generic 0.20, "
            "which overstated it twofold. Range spans the 25-42.5% "
            "cross-population span of the cumulative estimate.",
       source="Marder K, Wang Y, Alcalay RN, et al. Age-specific penetrance "
              "of LRRK2 G2019S in the Michael J. Fox Ashkenazi Jewish LRRK2 "
              "Consortium. Neurology 2015;85:89-95",
       citation="PMID:26062626 doi:10.1212/WNL.0000000000001708", year=2015,
       dist="beta", low=0.04, high=0.20),

    _p("coi_parkinsons", 150_000.0, "$ per case", "derived",
       note="Multi-year direct medical cost of Parkinson's disease. The source "
            "reports $25.4bn of direct medical cost across roughly one million "
            "prevalent US cases — about $25,000 per patient-year — and this "
            "anchors that over a multi-year course. Excludes the indirect and "
            "non-medical burden the same source puts at $26.5bn, which does "
            "not belong in a healthcare-sector perspective. Range is wide "
            "because the course length, not the annual cost, is the "
            "uncertainty.",
       source="Yang W, Hamilton JL, Kopil C, et al. Current and projected "
              "future economic burden of Parkinson's disease in the U.S. "
              "npj Parkinsons Dis 2020;6:15",
       citation="PMID:32665974 doi:10.1038/s41531-020-0117-1", year=2020,
       dist="gamma", low=75_000.0, high=300_000.0, price_year=2017,
       price_year_basis="The burden is the 2017 burden ($25.4 billion direct medical cost \"in 2017\"), and the paper "
                        "states its projections \"in real 2017 dollars\". Full text read (PMC7347582)."),

    _p("qaly_loss_parkinsons", 3.0, "QALYs per case", "derived",
       note="Parkinson's disease carries a large utility decrement over a long "
            "motor and non-motor course. Derived the same way as the other "
            "decrements here: the published EQ-5D decrement applied across the "
            "expected years lived with the condition, rather than a single-"
            "year utility passed off as a lifetime loss.",
       source="Sullivan PW, Ghushchyan V. Preference-Based EQ-5D Index Scores "
              "for Chronic Conditions in the United States. Med Decis Making "
              "2006;26:410-20",
       citation="doi:10.1177/0272989X06290495", year=2006,
       dist="gamma", low=1.5, high=5.0),

    _p("actionable_rrr_t2d", 0.58, "relative risk reduction", "published",
       note="Structured lifestyle program (7% weight loss, 150 min/week "
            "activity) versus placebo, in adults with impaired glucose "
            "tolerance. This is the action the model prices for a T2D "
            "finding, so the trial's own effect is used rather than a "
            "generic one. Range is the published 95% CI.",
       source="Diabetes Prevention Program Research Group. Reduction in the "
              "incidence of type 2 diabetes with lifestyle intervention or "
              "metformin. N Engl J Med 2002;346:393-403",
       citation="PMID:11832527 doi:10.1056/NEJMoa012512", year=2002,
       dist="beta", low=0.48, high=0.66),

    _p("actionable_rrr_alzheimer", 0.11, "relative risk reduction",
       "published",
       note="Intensive systolic blood-pressure control (<120 mmHg) versus "
            "standard (<140), composite of mild cognitive impairment or "
            "probable dementia: HR 0.89 (95% CI 0.79-0.99). MUCH SMALLER "
            "than the generic 0.30 this replaces. Probable dementia alone "
            "did not reach significance, so the composite is used and the "
            "range is the published interval, which nearly touches no "
            "effect. Vascular risk management is the action an APOE finding "
            "leads to, and the honest effect size for it is modest.",
       source="SPRINT MIND Investigators. Effect of intensive vs standard "
              "blood pressure control on probable dementia: a randomized "
              "clinical trial. JAMA 2019;321:553-561",
       citation="PMID:30688979 doi:10.1001/jama.2018.21442", year=2019,
       dist="beta", low=0.01, high=0.21),

    _p("actionable_rrr_iron_overload", 0.70, "relative risk reduction",
       "derived",
       note="Phlebotomy begun before cirrhosis or diabetes develops. Survival "
            "in non-cirrhotic, non-diabetic patients was indistinguishable "
            "from the expected rate, so the effect of acting pre-symptomatically "
            "is large. DERIVED, not published: the source reports survival "
            "normalization in a cohort, not a randomized risk reduction for a "
            "named event, so the point estimate is a reading of that finding "
            "and the range is deliberately wide.",
       source="Niederau C, Fischer R, Purschel A, et al. Long-term survival "
              "in patients with hereditary hemochromatosis. "
              "Gastroenterology 1996;110:1107-19",
       citation="PMID:8613000 doi:10.1053/gast.1996.v110.pm8613000",
       year=1996,
       dist="beta", low=0.40, high=0.90),

    _p("intervention_cost_standard", 500.0, "$", "assumption",
       note="Cost of acting on a typical risk finding: additional clinical "
            "visits and monitoring over the horizon, at US self-pay office-"
            "visit prices. An order-of-magnitude anchor, not a costed pathway.",
       scope_citation="https://www.cms.gov/medicare/physician-fee-schedule/search",
       scope_note="The CMS Physician Fee Schedule is where this SHOULD be "
                  "sourced. The link is a SEARCH TOOL, not a rate: it names "
                  "no CPT code and no amount, so nobody can check $500 "
                  "against it. Closing this needs a named office/outpatient "
                  "E&M code, a visit count over the horizon, and the "
                  "national amount for a stated year.",
       year=2025, dist="gamma", low=100.0, high=2_000.0,
       price_year_basis="NONE FOUND (D-039): an assumption, and the linked search tool names no code and no amount. Used "
                        "as typed."),

    _p("intervention_cost_monogenic", 1_500.0, "$", "assumption",
       note="Cost of acting on an actionable monogenic finding: confirmatory "
            "testing, specialist referral and enhanced surveillance. Larger "
            "than the standard anchor because the clinical response is "
            "specified by guideline rather than discretionary.\n\n"
            "RETIERED FROM `derived` TO `assumption`. The citation was ACMG "
            "SF v3.2, now v3.3, which is a GENE LIST. It establishes which genes are "
            "in scope for reporting and contains no costs at all, so it "
            "cannot source a dollar value -- a source-genre mismatch that "
            "the registry's own audit could not see, because that audit "
            "marks a field resolvable whenever its entry carries a PMID and "
            "never asks whether a paper of that kind could hold a number of "
            "that kind. The list remains the right citation for SCOPE and is "
            "kept below for exactly that.",
       scope_citation="PMID:40568962",
       scope_note="ACMG SF v3.3 (Lee K, Abul-Husn NS, Amendola LM, et al., "
                  "Genet Med 2025), the list in force, names WHICH GENES this cost "
                  "applies to; it superseded v3.2 (Miller DT et al., Genet Med "
                  "2023, PMID 37347242), and the engine's actionable bucket still "
                  "follows its older 48-gene map until the owner moves it. It is "
                  "a gene list and contains no costs.",
       year=2023, dist="gamma", low=400.0, high=5_000.0,
       price_year_basis="NONE FOUND (D-039): an assumption, and its scope reference is a gene list with no costs. Used as "
                        "typed."),

    _p("intervention_cost_pgx", 100.0, "$", "derived",
       note="Cost of acting on a pharmacogenomic result: substituting or "
            "dose-adjusting a prescription, which is usually a change of drug "
            "rather than an added service.",
       source="US generic drug cash prices (GoodRx), retail observation",
       citation="https://www.goodrx.com/", year=2026,
       dist="gamma", low=0.0, high=600.0,
       price_year_basis="NONE STATED (D-039): the cited price-lookup site does not print this figure. Its observation "
                        "year, 2026, is the price year, so restating it would change nothing. Used as typed."),

    _p("intervention_cost_predicted_variant", 800.0, "$", "assumption",
       note="Cost of following up a computationally predicted pathogenic "
            "variant. No standard pathway exists — that is the point of the "
            "category — so this is a judgment about what a cautious "
            "confirmatory workup would cost.",
       dist="gamma", low=200.0, high=3_000.0,
       price_year_basis="NONE FOUND (D-039): an assumption with no source. Used as typed."),

    _p("predictor_ppv_no_clinvar", 0.20, "probability", "assumption",
       note="Probability that a variant flagged pathogenic by a sequence "
            "model, with no ClinVar assertion, is genuinely pathogenic. This "
            "is what separates a prediction from a finding: ACMG/AMP treats "
            "in-silico evidence as PP3 — supporting strength only, never "
            "sufficient alone to classify a variant — so a predictor call "
            "cannot carry the same weight as a curated assertion. Published "
            "predictor precision is measured on ClinVar-enriched benchmark "
            "sets; in opportunistic screening the prior that a rare missense "
            "in a disease gene is truly pathogenic is low, so the screening "
            "PPV sits well below benchmark precision. PPV also depends on the "
            "prior probability of pathogenicity in context, so any single "
            "fixed value is itself an assumption. No population-screening PPV "
            "is available to cite, so this is judgment, not an "
            "epidemiological estimate, and the range spans mostly-false-"
            "positive to near-even odds rather than defending the point "
            "value. It gates the entire predicted-variant pathway, so it is "
            "varied widely in sensitivity analysis.",
       dist="beta", low=0.05, high=0.50),

    # ── Penetrance / ascertainment ────────────────────────────────────────
    _p("ascertainment_shrinkage", 0.60, "multiplier on penetrance", "derived",
       note="Population-cohort penetrance for high-risk variants runs well "
            "below the figure from clinically ascertained families. A single "
            "shrinkage multiplier stands in for that gap where a gene-specific "
            "population estimate is unavailable; applied before the economics, "
            "not merely displayed.",
       source="Wright CF, West B, Tuke M, et al. Assessing the Pathogenicity, "
              "Penetrance, and Expressivity of Putative Disease-Causing "
              "Variants in a Population Setting. Am J Hum Genet",
       citation="PMID:30665703 doi:10.1016/j.ajhg.2018.12.015", year=2019,
       dist="beta", low=0.30, high=0.90),

    _p("brca2_penetrance_population", 0.69, "cumulative risk to age 80",
       "published",
       note="The figure the source prints: the cumulative breast-cancer risk to age 80 for BRCA2 carriers, 69% (95% CI 61 to 77) "
            "(Kuchenbaecker 2017, abstract read 2026-11-24). It is a CLINIC-ascertained figure, prospectively followed: 94% of the carriers "
            "were found through family clinics and 6% through population-based studies. It is NOT corrected for ascertainment, so "
            "`ascertainment_shrinkage` is applied to it, once, in `decision.wgs_marginal_value`, which uses it as the generic stand-in for "
            "one actionable monogenic finding (the effective 0.69 x 0.60 = 0.414 is a derived, labeled default, not a source's number). "
            "Until 2026-11-24 this record said 0.55 (range 0.45 to 0.65) and called it ascertainment-corrected; the source prints "
            "neither (A22, on the coordinator's ruling that no registered number disagrees with its own source).",
       source="Kuchenbaecker KB, Hopper JL, Barnes DR, et al. Risks of Breast, "
              "Ovarian, and Contralateral Breast Cancer for BRCA1 and BRCA2 "
              "Mutation Carriers. JAMA",
       citation="PMID:28632866 doi:10.1001/jama.2017.7112", year=2017,
       dist="beta", low=0.61, high=0.77),

    # ── Aggregation policy ────────────────────────────────────────────────
    _p("max_combined_rrr", 0.60, "relative risk reduction", "assumption",
       note="Ceiling on the combined risk reduction attributable to acting on "
            "all genomic findings for a single condition. No trial delivers "
            "elimination of a common complex disease, and without a cap the "
            "complement-of-products combination drifts toward 1.0 as findings "
            "accumulate. Set at roughly twice the best single-intervention "
            "effect in the model (statins, 0.27). Judgment, not a published "
            "figure — varied 0.4–0.8 in sensitivity analysis.",
       dist="beta", low=0.40, high=0.80),

    _p("correlated_signal_penalty", 0.50, "multiplier", "assumption",
       note="Second and subsequent findings routed to the same condition are "
            "largely re-measurements of one underlying liability — a polygenic "
            "score and a PheWAS biomarker for the same trait are not "
            "independent evidence. Each additional finding on a condition is "
            "down-weighted by this factor compounding, so the marginal "
            "contribution of the fifth CAD signal is small. Judgment; the "
            "alternative in use before this was implicit independence, which "
            "is certainly wrong in the anti-conservative direction.",
       dist="beta", low=0.25, high=0.80),

    _p("horizon_years_personal", 10.0, "years", "assumption",
       note="Reporting horizon for the personal economic summary. Chosen for "
            "interpretability rather than derived: long enough for prevention "
            "to accrue, short enough that the projection is not fantasy. The "
            "state-transition model runs to age 100 internally and is "
            "truncated to this window for display.",
       dist="fixed", low=5.0, high=30.0),

    _p("productivity_annual", 55_000.0, "$ per year", "derived",
       note="Annual civilian earnings used for the productivity arm of the "
            "societal perspective, from national median wage data. Reported "
            "separately in the impact inventory and never folded into the "
            "healthcare-sector result.",
       source="US Bureau of Labor Statistics, Occupational Employment and "
              "Wage Statistics, national median annual wage, all occupations",
       citation="https://www.bls.gov/oes/current/oes_nat.htm", year=2024,
       dist="gamma", low=35_000.0, high=90_000.0,
       price_year_basis="NONE FOUND (D-039): the cited table's all-occupation median is $23.80 an hour in May 2024 "
                        "(about $49,500 a year) and $50,980 a year in May 2025, not $55,000, so this figure is not the "
                        "table's and takes no year from it. Used as typed."),

    _p("caregiving_hours_annual_dementia", 1_500.0, "hours per year", "derived",
       note="Unpaid caregiving hours per person with dementia per year, from "
            "national aggregate caregiving hours divided by prevalent cases; "
            "valued at the replacement wage in the societal perspective only.",
       source="Alzheimer's Association. 2023 Alzheimer's Disease Facts and "
              "Figures. Alzheimers Dement",
       citation="PMID:36918389 doi:10.1002/alz.13016", year=2023,
       dist="gamma", low=800.0, high=2_500.0),

    _p("caregiver_replacement_wage", 17.0, "$ per hour", "derived",
       note="Replacement-cost valuation of unpaid caregiving, using the median "
            "wage for home health and personal care aides.",
       source="US Bureau of Labor Statistics, Occupational Employment and "
              "Wage Statistics, home health and personal care aides (31-1120)",
       citation="https://www.bls.gov/oes/current/oes311120.htm", year=2024,
       dist="gamma", low=12.0, high=28.0, price_year=2024,
       price_year_basis="BLS OEWS, May 2024 national estimates: the median hourly wage for 31-1120 is $16.78 (this is "
                        "that, rounded); OEWS wages are nominal for the May reference period. Read in the BLS release for "
                        "May 2024."),

    # ── Adherence (efficacy → effectiveness) ─────────────────────────────
    # Every effect size in this model is trial efficacy: what happens when a
    # protocol is followed. What a payer buys is effectiveness: what happens
    # in a population where roughly half of people stop. Running the model at
    # implicit 100% adherence overstated every benefit by the size of that gap.
    #
    # These scale BOTH the effect and the ongoing intervention cost (real-world
    # effectiveness framing), not the effect alone (intention-to-treat). People
    # who stop taking a statin stop paying for it. The consequence is the
    # interesting one: the fixed test cost does NOT scale, so it amortises over
    # fewer realized QALYs and the ICER worsens even though the intervention's
    # own cost per unit of benefit is roughly unchanged.

    _p("adherence_pharmacological", 0.50, "proportion", "published",
       note="Long-term persistence with preventive medication. Applied to "
            "conditions whose modeled intervention is chronic drug therapy "
            "(statins, metformin, antidepressants). The 50% figure is the "
            "headline finding of the WHO review and is consistent with the "
            "statin discontinuation literature; varied 0.35-0.70.",
       source="World Health Organization. Adherence to Long-Term Therapies: "
              "Evidence for Action. Geneva: WHO",
       citation="https://iris.who.int/handle/10665/42682", year=2003,
       dist="beta", low=0.35, high=0.70),

    _p("adherence_screening", 0.65, "fraction", "derived",
       note="Sustained uptake of a recommended screening or surveillance "
            "program over the horizon. The source measures 72.2% of US "
            "adults UP TO DATE with colorectal screening at a point in time; "
            "this is held BELOW that, because being current on one occasion "
            "is a weaker commitment than adhering to a program for ten "
            "years, and adopting the cross-sectional figure directly would "
            "have raised the modeled benefit on a technicality. Derived "
            "rather than published for exactly that reason: the number is "
            "read from the source, not taken from it.",
       source="Sabatino SA, Thompson TD, White MC, et al. Up-to-Date Breast, "
              "Cervical, and Colorectal Cancer Screening Test Use in the "
              "United States, 2021. Prev Chronic Dis 2023;20:E94",
       citation="PMID:37884318 doi:10.5888/pcd20.230071", year=2023,
       dist="beta", low=0.45, high=0.85),

    _p("adherence_lifestyle", 0.35, "fraction", "derived",
       note="Sustained behavior change — diet, exercise, alcohol reduction — "
            "maintained across the horizon. The lowest archetype because "
            "maintenance, not initiation, is the binding constraint: the "
            "source's intensive lifestyle arm achieved its weight target in "
            "about half of participants at one year and roughly a third by "
            "the end of follow-up, and that later figure is the one a "
            "ten-year horizon has to use.",
       source="Diabetes Prevention Program Research Group. Reduction in the "
              "incidence of type 2 diabetes with lifestyle intervention or "
              "metformin. N Engl J Med 2002;346:393-403",
       citation="PMID:11832527 doi:10.1056/NEJMoa012512", year=2002,
       dist="beta", low=0.20, high=0.55),

    _p("adherence_default", 0.5, "fraction", "derived",
       note="Fallback for a condition with no archetype assigned. Set equal to "
            "the pharmacological figure and read from the same source, so an "
            "unmapped condition is never treated more optimistically than a "
            "medicine somebody has to remember to take. A generous default "
            "would make a gap in the archetype map flattering, which is how a "
            "missing mapping stops being noticed.",
       source="Osterberg L, Blaschke T. Adherence to medication. "
              "N Engl J Med 2005;353:487-97",
       citation="PMID:16079372 doi:10.1056/NEJMra050100", year=2005,
       dist="beta", low=0.30, high=0.75),

    # ── Gut conditions (new anchors) ──────────────────────────────────────
    _p("coi_celiac", 14_000.0, "$ per case", "assumption",
       note="Ten-year cost of undiagnosed or poorly-managed celiac disease: "
            "repeat investigation of anemia and GI symptoms, iron and vitamin "
            "repletion, bone-density loss, and the documented gluten-free food "
            "premium once diagnosed. Much smaller than the cancer and cardiac "
            "anchors in this registry because the disease is managed by diet "
            "rather than by procedures or biologics. No single costing study is "
            "being followed, so this is declared as judgment.",
       dist="gamma", low=6_000.0, high=30_000.0),

    _p("qaly_loss_celiac", 0.6, "QALYs", "assumption",
       note="Quality-of-life decrement over the horizon from untreated celiac "
            "disease — fatigue, GI symptoms and the consequences of "
            "malabsorption. Set well below the cancer and dementia decrements "
            "because the condition is controllable once identified. Judgment.\n\n"
            "DISTRIBUTION CORRECTED beta -> gamma. A beta is bounded above "
            "at 1.0, so the declared upper bound of 1.5 was unreachable: no "
            "draw could ever land there. Worse, fitting a beta to this mean "
            "and spread gives both shape parameters below 1, which is a "
            "U-SHAPED density piling mass at the extremes -- the opposite of "
            "the intended spread around 0.6. Every other qaly_loss_* in this "
            "registry is gamma, which is what a right-skewed unbounded loss "
            "over a horizon should be.",
       dist="gamma", low=0.2, high=1.5),

    _p("penetrance_celiac_given_dq", 0.03, "proportion", "assumption",
       note="THE FIGURE THAT KEEPS THIS FINDING HONEST. Derived as population "
            "prevalence divided by carrier frequency: celiac disease affects "
            "about 1% of people of European ancestry, while roughly 30-40% "
            "carry an HLA-DQ2.5/DQ8 susceptibility haplotype. So the haplotype "
            "is necessary but nowhere near sufficient, and only a few percent "
            "of carriers ever convert. Applying a celiac cost of illness to "
            "every carrier — the error the raw curated figures make elsewhere "
            "in this model — would overstate the finding by more than an order "
            "of magnitude.\n\nTiered as an assumption, not derived: the "
            "reasoning is sound and the two input figures are widely reported, "
            "but neither is carried here with a verifiable identifier, and a "
            "tier claiming provenance it cannot show is worse than one that "
            "admits the gap. Sourcing this against a prevalence meta-analysis "
            "would move it to derived and lift the whole registry's sourced "
            "share.",
       dist="beta", low=0.01, high=0.08),


]

# ══════════════════════════════════════════════════════════════════════════
# The cohort simulator's scenario inputs (A9, 2026-11-23)
# ══════════════════════════════════════════════════════════════════════════
#: Every number `econ/methods/cohort_simulator.py` used to keep as a literal: how common each finding type is in its synthetic
#: customer population, who the customers are (age, ancestry), how adoption spreads (Bass), and how a genome's value grows as
#: interpretation improves. Each is an ASSUMPTION until the author sets its value: the prevalences name the literature they were
#: read from, but no figure here is carried with a verifiable identifier for its number. Registered APART from `_REGISTRY` on
#: purpose (decided by Lane A under the standing delegation, 2026-11-23, for the coordinator to confirm): they describe a synthetic population and a market
#: scenario, not any person's valuation, so counting them in `assumption_burden()` would move the sourced share every report
#: prints (70.1% to 52.4%, 54 sourced of 103) for inputs no valuation reads. They are looked up, overridden and validated like any parameter
#: (`PARAMS`, `get`, `value`, `base`, `validate_registry(COHORT_SCENARIO_INPUTS)`), never sampled (no distribution or range),
#: and every cohort figure that reaches a partner carries them in its limitations (`cohort_simulator.cohort_aggregates`).
_ANC = (" A share of the US consumer base by broad ancestry group, approximated from the US Census 2020 broad categories; "
        "consumer-genomics customer bases skew more European than the census.")
_COHORT_NOTE = "A scenario input of the synthetic cohort simulator, an assumption until the owner sets it."
COHORT_SCENARIO_INPUTS: list[Param] = [
    _p("cohort_prevalence_pgx_actionable", 0.95, "share of people", "assumption",
       note=_COHORT_NOTE + " Read from Van Driest et al. 2014 (Clin Pharmacol Ther) and Dunnenberger et al. 2015 (Annu Rev "
            "Pharmacol Toxicol): more than 90% of people carry at least one actionable pharmacogenomic variant."),
    _p("cohort_prevalence_acmg_secondary", 0.030, "share of people", "assumption",
       note=_COHORT_NOTE + " Population sequencing programs (for example Geisinger MyCode) report about 2% to 3.5% of "
            "unselected adults carrying a reportable pathogenic variant, counted against the ACMG secondary-findings lists "
            "current when they reported, which are older than v3.2. The list itself holds no prevalence: the figure was "
            "cited to ACMG SF v3.2 (Miller 2023), which is a gene list, and has not been recomputed for v3.3 (Lee K et al., "
            "Genet Med 2025, PMID 40568962; 84 genes). The registry's sequencing yield `wgs_yield_acmg_secondary` is 2% "
            "(Grzymski 2020); the two differ (HEOR-RWE review 2026-11-18, L2 P22) until the owner sets one value.",
       scope_citation="PMID:40568962",
       scope_note="ACMG SF v3.3 names the genes a reportable finding is in; it is a gene list and holds no prevalence."),
    _p("cohort_prevalence_recessive_carrier", 0.60, "share of people", "assumption",
       note=_COHORT_NOTE + " Read from Lazarin et al. 2013 (Genet Med): expanded carrier panels find a carrier state in "
            "most people, and the share rises with panel size."),
    _p("cohort_prevalence_apoe_e4", 0.25, "share of people", "assumption",
       note=_COHORT_NOTE + " Read from Farrer et al. 1997 (JAMA): about a quarter of people of European ancestry carry "
            "at least one APOE e4 allele; the share differs by ancestry and this input does not."),
    _p("cohort_prevalence_prs_high_decile", 0.10, "share of people", "assumption",
       note=_COHORT_NOTE + " True by construction for a score's own reference population (its top decile); in another "
            "population the share differs."),
    _p("cohort_prevalence_family_history", 0.30, "share of people", "assumption",
       note=_COHORT_NOTE + " Read from Scheuner et al. 1997 (Am J Med Genet) and CDC family-history surveillance: about a "
            "third of adults report a significant family history."),
    _p("cohort_age_mean", 45.0, "years", "assumption", note=_COHORT_NOTE + " Mean purchaser age, an approximate skew for "
       "direct-to-consumer genomics rather than the census."),
    _p("cohort_age_sd", 13.0, "years", "assumption", note=_COHORT_NOTE + " Standard deviation of purchaser age."),
    _p("cohort_age_min", 18.0, "years", "assumption", note=_COHORT_NOTE + " Youngest simulated purchaser."),
    _p("cohort_age_max", 80.0, "years", "assumption", note=_COHORT_NOTE + " Oldest simulated purchaser."),
    _p("cohort_ancestry_share_european", 0.62, "share of people", "assumption", note=_COHORT_NOTE + _ANC),
    _p("cohort_ancestry_share_hispanic_latino", 0.15, "share of people", "assumption", note=_COHORT_NOTE + _ANC),
    _p("cohort_ancestry_share_african", 0.12, "share of people", "assumption", note=_COHORT_NOTE + _ANC),
    _p("cohort_ancestry_share_east_asian", 0.06, "share of people", "assumption", note=_COHORT_NOTE + _ANC),
    _p("cohort_ancestry_share_south_asian", 0.05, "share of people", "assumption", note=_COHORT_NOTE + _ANC),
    _p("cohort_bass_innovation", 0.03, "per period", "assumption", note=_COHORT_NOTE + " Bass (1969) coefficient of "
       "innovation, p: a category average, not fitted to genomics."),
    _p("cohort_bass_imitation", 0.38, "per period", "assumption", note=_COHORT_NOTE + " Bass (1969) coefficient of "
       "imitation, q: a category average, not fitted to genomics."),
    _p("cohort_bass_market_size", 1_000_000.0, "people", "assumption", note=_COHORT_NOTE + " An illustrative number of "
       "potential adopters for the adoption curve's shape; not a market size."),
    _p("cohort_bass_behavioral_drag", 0.30, "share", "assumption", note=_COHORT_NOTE + " The share of the curve lost to "
       "inertia (people who would benefit but do not act); no source."),
    _p("cohort_data_asset_initial_value", 4_463.0, "$ per genome", "assumption", note=_COHORT_NOTE + " The default "
       "first-year value of a genome as a data asset in `data_asset_ltv` when no person's value is given. Unsourced: no "
       "derivation was found. A personal report passes the person's own value instead.",
       price_year_basis="NONE FOUND: unsourced; used as typed."),
    _p("cohort_data_asset_knowledge_growth", 0.07, "per year", "assumption", note=_COHORT_NOTE + " Yearly growth of a "
       "genome's interpretable value as knowledge accrues (new classifications, guidelines, scores); no source."),
    _p("cohort_data_asset_reanalysis_cost", 0.0, "$ per year", "assumption", note=_COHORT_NOTE + " Yearly cost of "
       "re-analysis, zero because the file is re-read locally; an assumption, not a measured cost.",
       price_year_basis="NONE FOUND: an assumption; used as typed."),
    _p("cohort_ltv_end_age", 85.0, "years", "assumption", note=_COHORT_NOTE + " The age the appreciation horizon runs to "
       "in the personalized panel (years = end age minus age, within the floor and cap below)."),
    _p("cohort_ltv_max_years", 20.0, "years", "assumption", note=_COHORT_NOTE + " Cap on the appreciation horizon: "
       "knowledge-growth projections beyond it are too speculative to report."),
    _p("cohort_ltv_min_years", 5.0, "years", "assumption", note=_COHORT_NOTE + " Floor on the appreciation horizon."),
    _p("cohort_value_sd_share", 0.30, "share of the value", "assumption", note=_COHORT_NOTE + " The spread used for a "
       "person's value when no interval is reported: 30% of the value, at least $1."),
]
_COHORT_KEYS = frozenset(c.key for c in COHORT_SCENARIO_INPUTS)


PARAMS: dict[str, Param] = {p.key: p for p in (*_REGISTRY, *COHORT_SCENARIO_INPUTS)}
if len(PARAMS) != len(_REGISTRY) + len(COHORT_SCENARIO_INPUTS):
    _seen: dict[str, int] = {}
    for _p_ in (*_REGISTRY, *COHORT_SCENARIO_INPUTS):
        _seen[_p_.key] = _seen.get(_p_.key, 0) + 1
    raise ValueError(f"duplicate parameter keys: "
                     f"{[k for k, n in _seen.items() if n > 1]}")


# ══════════════════════════════════════════════════════════════════════════
# Access + validation
# ══════════════════════════════════════════════════════════════════════════

def get(key: str) -> Param:
    """Look up a parameter, failing loudly on an unknown key."""
    try:
        return PARAMS[key]
    except KeyError:
        raise KeyError(
            f"unknown economic parameter {key!r}. Parameters must be "
            f"registered in econ_params.py with a tier and provenance before "
            f"they can reach the model; that is the point of the registry."
        ) from None


def value(key: str, default: float | None = None) -> float:
    """Return a parameter's value. ``default`` is honored only for keys that
    genuinely may be absent; an unregistered key is otherwise an error."""
    if default is not None and key not in PARAMS:
        return float(default)
    return float(get(key).value)


#: The price year of every dollar the engine reports: costs are restated to it with the BLS CPI-U medical-care index, and
#: `wtp_per_qaly` is stated in it. One year for the threshold and every cost is what makes net monetary benefit
#: (QALYs x threshold - cost) comparable across rows. Changing it restates every dollar by the same index and changes no
#: decision in real terms (decision D-038). A unit convention, not an economic parameter, so it is not in `PARAMS`.
PRICE_YEAR = 2026


#: ICER's US health-benefit price benchmarks, $100,000 to $150,000 per QALY (its 2020 framework update, kept since). ICER prints them
#: as fixed nominal figures applied in current dollars, not indexed to a price year, so they are used as printed in the price year
#: and are not restated (decision D-038). Benchmarks shown beside the registered threshold, never in its place.
ICER_BENCHMARK_RANGE: tuple[float, float] = (100_000.0, 150_000.0)


def price_year() -> int:
    """The price year of every dollar the engine reports."""
    return PRICE_YEAR


def price_year_label() -> str:
    """The price year as a reader sees it, for example "2026 USD"."""
    return f"{price_year()} USD"


def wtp_text() -> str:
    """The willingness to pay per QALY as a reader sees it, for example "$118,891"."""
    return f"${value('wtp_per_qaly'):,.0f}"


def wtp_grid(multiples: Sequence[float], *, as_float: bool = False) -> tuple[float, ...]:
    """Willingness-to-pay values as multiples of the registered threshold, so a threshold grid moves with it. A whole
    number comes back as an int (as the grids were written) unless `as_float`; a fraction is rounded to the cent."""
    lam = value("wtp_per_qaly")
    out: list[float] = []
    for m in multiples:
        x = round(lam * m, 2)
        out.append(float(x) if as_float else (int(x) if x == int(x) else x))
    return tuple(out)


def restatement_factor(key: str) -> float:
    """The factor that moves a dollar parameter from its source's price year (`Param.price_year`) to the engine's price year,
    by the one index (`currency.inflate_usd`, BLS CPI-U medical care); 1.0 for a parameter with no price year, which is used
    as typed (decision D-039)."""
    py = get(key).price_year
    if py is None:
        return 1.0
    # lazy: currency imports this module
    from econ.parameters import currency as _currency
    return _currency.inflate_usd(1.0, py)


def restate(amount: float, key: str) -> float:
    """`amount` in `key`'s stated dollars (its value, a draw, a bound) in the price year's dollars, restated once the way
    `currency.usd` restates any dated figure (to the cent); unchanged when `key` has no price year (decision D-039). The
    one place a registry dollar figure is restated, so an override, a draw and a bound move by the same factor."""
    py = get(key).price_year
    if py is None:
        return float(amount)
    # lazy: currency imports this module
    from econ.parameters import currency as _currency
    return _currency.usd(float(amount), py)


def restated(key: str) -> float:
    """A dollar parameter as the engine uses it: `value(key)` (the drawn value inside `overridden`) restated to the price
    year. Every reader of a parameter that carries a `price_year` goes through this, `restated_base` or `restate`
    (tests/structure/test_one_price_basis.py)."""
    return restate(value(key), key)


def restated_base(key: str) -> float:
    """`base(key)`, the declared value ignoring any override, restated to the price year."""
    return restate(base(key), key)


def base(key: str) -> float:
    """A parameter's DECLARED value, ignoring any sensitivity override.

    `value()` reads PARAMS, which `overridden` swaps during PSA, so it returns
    the drawn value. `_REGISTRY` is never swapped and still holds the declared
    one. Needed to express a quantity as a ratio of its registered anchor —
    scale by `value(k) / base(k)` and the quantity moves with the parameter
    across draws instead of sitting pinned at a literal.
    """
    for p in (*_REGISTRY, *COHORT_SCENARIO_INPUTS):
        if p.key == key:
            return float(p.value)
    raise KeyError(key)


def validate_registry(params: Sequence[Param] | None = None) -> list[str]:
    """Return every provenance problem across the registry (empty == clean)."""
    problems: list[str] = []
    for p in (params if params is not None else _REGISTRY):
        problems.extend(p.validate())
    return problems


class overridden:
    """Temporarily replace registry values, for sensitivity analysis.

    Probabilistic and one-way sensitivity analyses need to re-run the model
    with different parameter values. Doing that by passing overrides down
    through every call signature would be invasive and easy to get partially
    wrong — a parameter read from the registry somewhere deep would silently
    keep its base value and quietly narrow the reported uncertainty.

    Swapping the registry itself means every reader sees the drawn value, by
    construction. Restores on exit, including on exception.

        with overridden({"discount_rate": 0.05}):
            ...
    """

    def __init__(self, values: dict[str, float]):
        self._values = dict(values or {})
        self._saved: dict[str, Param] = {}

    def __enter__(self):
        import dataclasses
        for key, val in self._values.items():
            if key not in PARAMS:
                continue
            self._saved[key] = PARAMS[key]
            PARAMS[key] = dataclasses.replace(PARAMS[key], value=float(val))
        return self

    def __exit__(self, *exc):
        for key, param in self._saved.items():
            PARAMS[key] = param
        self._saved.clear()
        return False


def sampleable() -> list[Param]:
    """Parameters carrying enough information to be drawn from.

    A parameter with no distribution and no range is held fixed rather than
    given invented uncertainty — pretending to know a spread is the same error
    as pretending to know a value.

    THIS RULE CONFLICTS WITH ISPOR-SMDM TASK FORCE 6, AND THE CONFLICT IS
    UNRESOLVED ON PURPOSE. Best practice VI-8 forbids excluding a parameter
    from probabilistic analysis on the ground that it is unsourced, and
    requires a broad justified range instead. The reasoning above frames a
    choice between inventing precision and pinning; VI-8's position is that
    pinning is the option ruled out, because a fixed value asserts zero
    uncertainty, which is a stronger claim than a wide one.

    Two registered assumptions are affected, and each states in its own note
    that it decides whether its output is a net cost or a net saving:
    `bia_annual_offset_per_actionable` and `pgx_value_per_person`. Both carry
    `dist=""`, so both are excluded from every PSA. Making them visible to
    the audit did not make them uncertain.

    WHY THIS IS NOT FIXED HERE. Giving them a range would require `low`/
    `high`, which is read as a 95% confidence interval to derive a standard
    error. (It was also used to clamp draws back inside itself until
    2026-10-14, when the clamp was removed at the project's decision; the range
    now has that one role.) An ignorance range is not a confidence interval,
    so supplying one would have an SE inferred from it as though it were.

    So VI-8 compliance still has a prerequisite: an explicit ignorance-range
    field that no SE is derived from. Adding a range before that would replace
    one misrepresentation with another. See docs/evidence/PSA-SAMPLING-AUDIT.md.
    """
    return [p for p in _REGISTRY
            if p.dist in ("beta", "gamma", "lognormal")
            and (p.se is not None or (p.low is not None and p.high is not None))]


def draw(rng, param: Param) -> float:
    """One draw from a parameter's documented uncertainty.

    Distributions follow the usual health-economic conventions: beta for
    quantities bounded on [0, 1], gamma for costs and other non-negative
    unbounded quantities. Where only a range is published, it is read as an
    approximate 95% interval and converted to a standard error.
    """
    v = float(param.value)
    se = param.se
    if se is None and param.low is not None and param.high is not None:
        se = (float(param.high) - float(param.low)) / 3.92   # 95% CI -> SE
    if not se or se <= 0:
        return v

    if param.dist == "beta":
        if not (0.0 < v < 1.0):
            return v
        var = min(se ** 2, v * (1 - v) * 0.999)
        if var <= 0:
            return v
        common = v * (1 - v) / var - 1.0
        a, b = max(1e-6, v * common), max(1e-6, (1 - v) * common)
        out = rng.betavariate(a, b)
    elif param.dist == "gamma":
        if v <= 0:
            return v
        shape = max(1e-6, (v / se) ** 2)
        out = rng.gammavariate(shape, v / shape)
    elif param.dist == "lognormal":
        if v <= 0:
            return v
        sigma = (se / v)
        out = math.exp(rng.gauss(math.log(v), max(1e-9, sigma)))
    else:
        return v

    # NO CLAMP (removed 2026-10-14, the project's decision). Each draw used to be
    # clipped back into [low, high] after being drawn from a distribution
    # fitted as if [low, high] were a 95% interval, which turned the tails into
    # point masses on the bounds (8.75% of draws on average, 38.2% for cost_wgs;
    # docs/evidence/PSA-SAMPLING-AUDIT.md, D1/F1). The range now has one role,
    # the one this function's docstring always stated: an approximate 95%
    # interval. About 5% of draws fall outside it, as they should. Natural
    # support is kept by the families themselves: beta on (0, 1), gamma and
    # lognormal positive. Measured on the BRCA1 reference scenario: the mean
    # was unchanged and EVPI rose from about $9 to $22 per person, because the
    # clamp had been hiding more than half the decision uncertainty.
    return out


def sample_all(rng, keys: Sequence[str] | None = None) -> dict[str, float]:
    """A full parameter draw, for one probabilistic-sensitivity iteration."""
    pool = ([get(k) for k in keys] if keys is not None else sampleable())
    return {p.key: draw(rng, p) for p in pool}


def by_tier(tier: str) -> list[Param]:
    """All parameters at one provenance tier."""
    return [p for p in _REGISTRY if p.tier == tier]


def assumptions() -> list[Param]:
    """Parameters with no published anchor, for the report's declared-
    assumptions section."""
    return by_tier("assumption")


# ══════════════════════════════════════════════════════════════════════════
# Curated-table source resolution
# ══════════════════════════════════════════════════════════════════════════
# The per-finding tables in health_economics.py each carry a free-text ``src``
# like "Kazi et al. (2014) Ann Intern Med". Those are real attributions — the
# figures were not invented — but an author-year string cannot be resolved
# automatically, checked for existence, or followed by a reader without a
# search. This map upgrades them to PMIDs/DOIs in ONE place, keyed by the
# ``src`` string, so 300-odd table entries gain resolvable citations without
# editing 300-odd dictionaries.
#
# Only identifiers verified as matching the cited work appear here. An
# unlisted source is reported as "attributed, identifier not yet verified",
# which is the honest state and doubles as the work queue. A WRONG identifier
# would be worse than none: it sends a reader to the wrong paper while looking
# more rigorous, so guessing is not an option.
CURATED_SOURCE_IDS: dict[str, str] = {
    # ── Cost-effectiveness and trial evidence ──
    # Penetrance and surveillance cost come from different papers, and saying
    # so is the point. The cost half moved: the anchors used to charge a flat
    # $1,500 attributed to Ladabaum, and now read the per-gene lifetime figure
    # `econ/lynch_surveillance.py` already held from Kastrinos 2021, so the
    # citation follows the number rather than the number keeping an old
    # citation. Ladabaum remains a legitimate surveillance-cost source; it is
    # simply no longer the one these four entries use.
    "Dominguez-Valentin et al. (2020) Genet Med — PLSD carrier penetrance; surveillance cost per carrier from econ.lynch_surveillance (Kastrinos 2021, PMID 33839100)":
        "PMID:31337882 doi:10.1038/s41436-019-0596-9; PMID:33839100 doi:10.1053/j.gastro.2021.04.010",
    "ten Broeke et al. (2018) J Clin Oncol — PMS2 carrier penetrance; surveillance cost per carrier from econ.lynch_surveillance (Kastrinos 2021, PMID 33839100)":
        "PMID:30161022 doi:10.1200/JCO.2018.78.4777; PMID:33839100 doi:10.1053/j.gastro.2021.04.010",
    # Was PMID:25089860, which is a shoulder corticosteroid injection trial.
    # The CYP2C19 row then cited the TRIAL as the effect's source, resolved
    # here with Kazi's PMID because the src named Kazi as the thing that is NOT
    # the source. Since 2026-10-14 its src carries its own PMIDs (TAILOR-PCI
    # and Limdi 2020), as the thiopurine and abacavir rows' do, so none of the
    # three needs an entry; the CPIC thiopurine entry left with its src.
    "CTT Collaboration (2010) Lancet":
        "PMID:21067804 doi:10.1016/S0140-6736(10)61350-5",
    "DPP Research Group (2002) NEJM": "PMID:11832527 doi:10.1056/NEJMoa012512",
    "Knowler (2002) NEJM — DPP; Khera (2016) NEJM — PRS × lifestyle":
        "PMID:11832527 doi:10.1056/NEJMoa012512; "
        "PMID:27959714 doi:10.1056/NEJMoa1605086",
    "Yusuf et al. (2004) Lancet — INTERHEART":
        "PMID:15364185 doi:10.1016/S0140-6736(04)17018-9",
    # Mega is a post-hoc genetic substudy of statin trials and contains no
    # ICER, so it cannot source this row's costs and QALYs. The CEA that can
    # is registered alongside it.
    "Mujwara et al. (2022) J Am Heart Assoc — CAD-PRS as a risk enhancer (CEA); Mega et al. (2015) Lancet — statin benefit by genetic risk":
        "PMID:35699184 doi:10.1161/JAHA.121.025236; "
        "PMID:25748612 doi:10.1016/S0140-6736(14)61730-X",
    "Ngandu et al. (2015) Lancet — FINGER trial; Livingston (2020) Lancet "
    "— dementia prevention":
        "PMID:25771249 doi:10.1016/S0140-6736(15)60461-5; "
        "PMID:32738937 doi:10.1016/S0140-6736(20)30367-6",
    # Was PMID:29236091, a congenital limb malformation paper, and the journal
    # was wrong too. The verified CEA is JAMA Oncology.
    "Pashayan et al. (2018) JAMA Oncol — PRS-stratified screening CEA":
        "PMID:29978189 doi:10.1001/jamaoncol.2018.1901",

    # ── CPIC pharmacogenomic guidelines ──
    "Johnson et al. (2017) Clin Pharmacol Ther — CPIC warfarin guideline":
        "PMID:28198005 doi:10.1002/cpt.668",
    # (SLCO1B1's src now carries its PMIDs itself, 2026-10-15, so it needs no entry here)
    "Birdwell et al. (2015) Clin Pharmacol Ther — CPIC tacrolimus":
        "PMID:25801146 doi:10.1002/cpt.113",

    # ── GWAS and genetic-epidemiology anchors ──
    "Locke et al. (2015) Nature — BMI GWAS; NICE CG189 weight management":
        "PMID:25673413 doi:10.1038/nature14177",
    "Locke et al. (2015) Nature — BMI": "PMID:25673413 doi:10.1038/nature14177",
    "Okada et al. (2014) Nature — RA GWAS; Finckh (2006) Arthritis Rheum "
    "— early DMARD CEA": "PMID:24390342 doi:10.1038/nature12873",
    "Demenais et al. (2018) Nat Genet — asthma GWAS; GINA 2023 guidelines":
        "PMID:29273806 doi:10.1038/s41588-017-0014-7",
    "Howard et al. (2019) Nat Neurosci — MDD GWAS; Chisholm (2016) Lancet "
    "Psych — CBT CEA": "PMID:30718901 doi:10.1038/s41593-018-0326-7",
    "de Lange et al. (2017) Nat Genet — IBD GWAS; van der Valk (2016) IBD "
    "— IBD cost burden": "PMID:28067908 doi:10.1038/ng.3760",
    # Was PMID:8757135, a B-cell lymphopoiesis paper.
    "Samson et al. (1996) Nature — CCR5-Δ32": "PMID:8751444 doi:10.1038/382722a0",
    "Binder et al. (2008) JAMA Psych — FKBP5 × PTSD treatment response":
        "PMID:18349090 doi:10.1001/jama.299.11.1291",
    "Healy et al. (2008) Lancet Neurol — LRRK2 penetrance + PD trials":
        "PMID:18539534 doi:10.1016/S1474-4422(08)70117-0",
    "Adams et al. (2005) NEJM; Allen et al. (2008) NEJM — C282Y penetrance":
        "PMID:15858186 doi:10.1056/NEJMoa041534; "
        "PMID:18199861 doi:10.1056/NEJMoa073286",
    # Removed, not re-keyed: PMID:17634462 is a real identifier for a real
    # paper, but the paper is a vitamin D review and the entry it sourced
    # prices B12/folate/iron loci. Keeping the key would have held those
    # four figures in the resolvable count on the strength of a citation
    # that does not support them -- the identifier resolves, the claim does
    # not. The mismatch is now stated in the src text itself, which the
    # space-form "PMID 17634462" leaves readable without counting as
    # resolvable.
    # Re-attributed: PMID:12551878 is the CDC/AHA statement, first-authored by
    # Pearson. The paper was right; the surname on it was not.
    "Pearson et al. (2003) Circulation — CDC/AHA inflammation-marker statement":
        "PMID:12551878 doi:10.1161/01.CIR.0000053730.47739.3C",
}

_RESOLVABLE_RE = None


def resolve_curated_source(src: str) -> dict[str, str]:
    """Classify one curated-table ``src`` string and attach an identifier.

    Returns ``{"text", "identifier", "state"}`` where ``state`` is one of
    ``resolvable`` (carries a PMID/DOI/URL a reader can follow),
    ``attributed`` (a real citation whose identifier is not yet verified), or
    ``missing`` (no attribution at all — the only genuinely bad case).
    """
    global _RESOLVABLE_RE
    if _RESOLVABLE_RE is None:
        import re
        _RESOLVABLE_RE = re.compile(
            r"(PMID:\s*\d+|doi:\s*10\.\S+|ISBN:[\dX-]+|https?://\S+)", re.I)
    text = (src or "").strip()
    if not text:
        return {"text": "", "identifier": "", "state": "missing"}
    # A SOURCE THAT DECLARES ITS OWN MISMATCH IS NEVER RESOLVABLE, whatever
    # identifier form it quotes. Six refusals wrote the verified PMID in the
    # colon form this pattern accepts, so documenting a citation that cannot
    # support its number raised the coverage figure.
    if "SOURCE-GENRE MISMATCH" in text.upper():
        return {"text": text, "identifier": "", "state": "attributed"}
    if _RESOLVABLE_RE.search(text):
        return {"text": text, "identifier": text, "state": "resolvable"}
    ident = CURATED_SOURCE_IDS.get(text, "")
    if ident:
        return {"text": text, "identifier": ident, "state": "resolvable"}
    return {"text": text, "identifier": "", "state": "attributed"}



def _curated_tables(_he) -> list[tuple[str, dict]]:
    """Every curated per-finding table whose entries carry a free-text ``src``.

    Name-suffix discovery over ``health_economics`` alone used to be enough.
    It stopped being enough when the gene table moved into
    ``econ.gene_anchors``: the suffix filter did not match ``GENE_ANCHORS``, so
    51 curated figures — every gene citation in the model — silently left the
    provenance audit and the reported coverage rose because the denominator
    shrank. Discovery is explicit here so a table cannot leave the audit by
    being renamed or relocated.
    """
    out: list[tuple[str, dict]] = []
    for name in sorted(dir(_he)):
        if name.endswith("_ECONOMICS") or name.endswith("_COSTS"):
            out.append((name, getattr(_he, name, None)))
    try:
        from econ.parameters import gene_anchors as _ga
        out.append(("GENE_ANCHORS", _ga.GENE_ANCHORS))
        out.append(("NOT_VALUED_GENES", _ga.NOT_VALUED_GENES))
    except (ImportError, AttributeError):
        pass
    return out


def curated_entries(name: str, table: dict) -> list[tuple[str, dict]]:
    """The entries of one curated table as (key, fields) pairs.

    A table of entries is its dict-valued items. A FLAT table, one entry's fields written directly (`APOE_E4_ECONOMICS`,
    `VO2MAX_ECONOMICS`), has no dict values, and the audit used to skip it: its numbers were in no count, the same hole as the
    shortlist of names that hid 84 figures. Any value that is not a dict is gathered into one entry named for the table, so a
    figure written beside the entries counts too (A14, 2026-11-23).
    """
    entries = [(k, v) for k, v in table.items() if isinstance(v, dict)]
    flat = {k: v for k, v in table.items() if not isinstance(v, dict)}
    if flat:
        entries.append((name, flat))
    return entries


def audit_curated_tables() -> dict:
    """Provenance state of every numeric field in the curated econ tables.

    The registry covers the model's spine — method conventions, cost-of-illness
    anchors, effect sizes. This covers the other several hundred numbers, and
    reporting both is what stops the provenance section from being a flattering
    statement about a small corner of the model.
    """
    try:
        from econ.totals import health_economics as _he
    except ImportError:
        return {"available": False, "n_params": 0}
    # COUNT EVERY NUMERIC FIGURE, NOT A NAMED SHORTLIST.
    #
    # This was a seven-name tuple, and the omission was not theoretical: it
    # made 84 of 386 curated figures invisible, including all 48 in
    # CARRIER_ECONOMICS -- a live table (health_economics.py:1735, :1858,
    # mendelian_pathways.py:156) whose fields are named cost_affected,
    # qaly_carrier, prev_affected. It contributed zero to the denominator and
    # did not appear in the per-table breakdown at all. p_rx and p_adr were
    # also invisible, and p_rx is the probability the drug is ever prescribed
    # -- the conditional-value discount itself.
    #
    # This is the SAME defect the docstring above credits itself with fixing
    # when GENE_ANCHORS escaped by being renamed. It escaped a second time
    # through the FIELD names rather than the table name. A shortlist of what
    # to count fails exactly as a hand-maintained roster of tables did: the
    # figure most needing an audit is the one nobody remembered to name.
    #
    # Inverted: everything numeric counts, non-parameters are denied by name.
    NON_PARAMETER_KEYS = frozenset({
        "n", "count", "year", "version", "n_variants", "n_genes",
        "priority", "rank", "tier", "order",
    })

    def _numeric_fields(entry: dict) -> int:
        return sum(1 for k, v in entry.items()
                   if isinstance(v, (int, float))
                   and not isinstance(v, bool)
                   and k not in NON_PARAMETER_KEYS)

    # PER FIELD WHERE A FIELD MAP EXISTS (HEOR-RWE review 2026-11-18, L2-02). For `PGX_ECONOMICS` and `GENE_ANCHORS`,
    # crediting the entry's one `src` to every number in it counted 62 figures no source prints as resolvable, and the
    # report said 3.9% of the model rests on judgment. There a figure is resolvable only if its own source prints it
    # (`curated_field_sources`, the map the row builders read too), and every other figure is judgment ("missing": no
    # source gives this number). The other tables are still credited per entry, which is generous.
    from econ.parameters import curated_field_sources as _cfs

    counts = {"resolvable": 0, "attributed": 0, "missing": 0}
    unresolved: dict[str, int] = {}
    tables: list[dict] = []
    for name, table in _curated_tables(_he):
        if not isinstance(table, dict):
            continue
        t_counts = {"resolvable": 0, "attributed": 0, "missing": 0}
        for key, entry in curated_entries(name, table):
            if name in _cfs.BY_TABLE:
                for k, v in entry.items():
                    if not isinstance(v, int | float) or isinstance(v, bool) or k in NON_PARAMETER_KEYS:
                        continue
                    fs = _cfs.source_of(name, key, k, v)
                    state = "missing" if fs is None else resolve_curated_source(fs.id)["state"]
                    counts[state] += 1
                    t_counts[state] += 1
                continue
            n = _numeric_fields(entry)
            if not n:
                continue
            src = (entry.get("src") or entry.get("source")
                   or entry.get("evidence") or "")
            state = resolve_curated_source(src)["state"]
            counts[state] += n
            t_counts[state] += n
            if state == "attributed":
                unresolved[src] = unresolved.get(src, 0) + n
        if sum(t_counts.values()):
            tables.append({"table": name, **t_counts})
    total = sum(counts.values()) or 1
    return {
        "available": True,
        "n_params": sum(counts.values()),
        "n_resolvable": counts["resolvable"],
        "n_attributed": counts["attributed"],
        "n_missing": counts["missing"],
        "pct_resolvable": round(100.0 * counts["resolvable"] / total, 1),
        "pct_attributed_or_better": round(
            100.0 * (counts["resolvable"] + counts["attributed"]) / total, 1),
        "tables": tables,
        # Work queue, largest first: which unresolved sources would buy the
        # most coverage if someone verified their identifier next.
        "unresolved_sources": [
            {"source": s, "n_params": n}
            for s, n in sorted(unresolved.items(), key=lambda kv: -kv[1])],
    }


def count_unregistered_parameters() -> int:
    """How many load-bearing numbers still live outside the registry.

    The curated per-finding tables in ``health_economics`` (``PGX_ECONOMICS``,
    ``PHEWAS_CATEGORY_ECONOMICS``) and ``gene_anchors.GENE_ANCHORS`` each
    carry ``cost`` / ``outcome_value`` / ``prevalence`` / ``qaly_gain`` fields,
    and every one of them reaches a dollar figure. They are not in the registry
    yet. Counting them is what keeps :func:`assumption_burden` from reporting a
    flattering number about a small corner of the model — the registry covers
    method conventions, cost-of-illness anchors and effect sizes, which is the
    spine, not the whole skeleton.
    """
    try:
        from econ.totals import health_economics as _he
    except ImportError:
        return 0
    # COUNT EVERY NUMERIC FIGURE, NOT A NAMED SHORTLIST.
    #
    # This was a seven-name tuple, and the omission was not theoretical: it
    # made 84 of 386 curated figures invisible, including all 48 in
    # CARRIER_ECONOMICS -- a live table (health_economics.py:1735, :1858,
    # mendelian_pathways.py:156) whose fields are named cost_affected,
    # qaly_carrier, prev_affected. It contributed zero to the denominator and
    # did not appear in the per-table breakdown at all. p_rx and p_adr were
    # also invisible, and p_rx is the probability the drug is ever prescribed
    # -- the conditional-value discount itself.
    #
    # This is the SAME defect the docstring above credits itself with fixing
    # when GENE_ANCHORS escaped by being renamed. It escaped a second time
    # through the FIELD names rather than the table name. A shortlist of what
    # to count fails exactly as a hand-maintained roster of tables did: the
    # figure most needing an audit is the one nobody remembered to name.
    #
    # Inverted: everything numeric counts, non-parameters are denied by name.
    NON_PARAMETER_KEYS = frozenset({
        "n", "count", "year", "version", "n_variants", "n_genes",
        "priority", "rank", "tier", "order",
    })

    def _numeric_fields(entry: dict) -> int:
        return sum(1 for k, v in entry.items()
                   if isinstance(v, (int, float))
                   and not isinstance(v, bool)
                   and k not in NON_PARAMETER_KEYS)

    total = 0
    for name, table in _curated_tables(_he):
        if not isinstance(table, dict):
            continue
        total += sum(_numeric_fields(entry) for _key, entry in curated_entries(name, table))
    return total


def assumption_burden() -> dict[str, float]:
    """How much of the registry rests on judgment rather than literature.

    Reports registry coverage AND how much of the model the registry does not
    yet reach. Quoting only the first would be the same species of error the
    registry was built to fix: a true statement about a subset, phrased so it
    reads as a statement about the whole.
    """
    n = len(_REGISTRY) or 1
    counts = {t: len(by_tier(t)) for t in TIERS}
    curated = audit_curated_tables()
    unregistered = curated.get("n_params", 0) if curated.get("available") \
        else count_unregistered_parameters()
    total_known = n + unregistered

    # Whole-model view. Registry parameters are all sourced or explicitly
    # declared; curated-table parameters split by whether their attribution
    # carries a resolvable identifier.
    model_resolvable = (counts["published"] + counts["derived"]
                        + curated.get("n_resolvable", 0))
    model_attributed = curated.get("n_attributed", 0)
    model_unsourced = counts["assumption"] + curated.get("n_missing", 0)
    denom = total_known or 1
    return {
        "n_parameters": n,
        "n_published": counts["published"],
        "n_derived": counts["derived"],
        "n_assumption": counts["assumption"],
        "pct_sourced": round(100.0 * (counts["published"] + counts["derived"]) / n, 1),
        "pct_assumption": round(100.0 * counts["assumption"] / n, 1),
        # The honest denominator.
        "n_unregistered": unregistered,
        "n_total_known": total_known,
        "pct_of_model_registered": round(100.0 * n / denom, 1),
        # Whole-model provenance, which is the figure worth quoting.
        "n_curated_resolvable": curated.get("n_resolvable", 0),
        "n_curated_attributed": curated.get("n_attributed", 0),
        "n_curated_missing": curated.get("n_missing", 0),
        "model_pct_resolvable": round(100.0 * model_resolvable / denom, 1),
        "model_pct_attributed_or_better": round(
            100.0 * (model_resolvable + model_attributed) / denom, 1),
        "model_pct_unsourced": round(100.0 * model_unsourced / denom, 1),
        "n_unresolved_sources": len(curated.get("unresolved_sources", [])),
        "unresolved_sources": curated.get("unresolved_sources", [])[:12],
        "scope": ("Registered parameters cover method conventions, "
                  "cost-of-illness anchors, effect sizes and utilities. The "
                  "per-finding curated tables in health_economics.py are not "
                  "in the registry, but every one carries a literature "
                  "attribution; those whose identifier has been verified are "
                  "counted as resolvable, the rest as attributed. In the drug "
                  "and gene tables each figure is counted by its own source: a "
                  "figure no cited source prints counts as judgment."),
    }


def citation_list() -> list[dict[str, str]]:
    """De-duplicated reference list for the report, sorted by source."""
    seen: dict[str, dict[str, str]] = {}
    for p in _REGISTRY:
        if not p.sourced or not p.citation:
            continue
        seen.setdefault(p.citation, {
            "source": p.source, "citation": p.citation,
            "year": str(p.year or ""), "params": [],
        })
        seen[p.citation]["params"].append(p.key)
    out = sorted(seen.values(), key=lambda d: d["source"].lower())
    for d in out:
        d["params"] = ", ".join(sorted(d["params"]))
    return out


# Fail at import if the registry itself is malformed — a broken provenance
# record should never survive to the point of producing a dollar figure.
_PROBLEMS = validate_registry()
if _PROBLEMS:
    raise ValueError("econ_params registry has provenance problems:\n  " +
                     "\n  ".join(_PROBLEMS))


def draw_quantile(param: Param, u):
    """The value at quantile ``u`` (a float or a numpy array in (0, 1)) of the SAME distribution `draw` samples from.

    `draw` and this function fit identical families with identical moments, so a set of uniforms pushed through this function is a
    sample from the PSA's distributions; sharing one uniform across several parameters couples them perfectly (comonotonic), which is
    how the correlation bound in econ/hema.py is computed with common random numbers. Requires scipy."""
    import numpy as np
    from scipy import stats
    u = np.clip(np.asarray(u, dtype=float), 1e-12, 1.0 - 1e-12)
    v = float(param.value)
    se = param.se
    if se is None and param.low is not None and param.high is not None:
        se = (float(param.high) - float(param.low)) / 3.92
    if not se or se <= 0:
        return np.full_like(u, v)
    if param.dist == "beta":
        if not (0.0 < v < 1.0):
            return np.full_like(u, v)
        var = min(se ** 2, v * (1 - v) * 0.999)
        if var <= 0:
            return np.full_like(u, v)
        common = v * (1 - v) / var - 1.0
        return stats.beta.ppf(u, max(1e-6, v * common), max(1e-6, (1 - v) * common))
    if param.dist == "gamma":
        if v <= 0:
            return np.full_like(u, v)
        shape = max(1e-6, (v / se) ** 2)
        return stats.gamma.ppf(u, shape, scale=v / shape)
    if param.dist == "lognormal":
        if v <= 0:
            return np.full_like(u, v)
        return np.exp(np.log(v) + max(1e-9, se / v) * stats.norm.ppf(u))
    return np.full_like(u, v)
