# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One gene → economics mapping, and one stated contract per field.

WHY THIS MODULE EXISTS
----------------------
Two tables used to answer "what is a pathogenic variant in this gene worth":
``ACMG_GENE_ECONOMICS`` in ``health_economics`` (17 genes) and ``_gene_to_econ``
in ``value_of_information`` (8 genes). They disagreed on every gene they shared,
by a consistent factor of roughly two.

The disagreement was not two opinions about one number. ``qaly_gain`` in the
ACMG table had **no documented semantics** — the field-documentation block in
``health_economics`` describes ``PGX_ECONOMICS``, not this one — so each consumer
invented its own contract and each was internally consistent:

* the PGx consumer multiplied it through ``p_rx x p_adr x rrr``;
* the ACMG consumer passed it straight to ``add()`` with nothing applied;
* the value-of-information path multiplied its own copy by ``p_event x rrr``.

Each table had been tuned to its own consumer, so the stated values differed by
about the ``rrr`` that one consumer applied and the other did not. Unifying the
tables without unifying the consumers would have produced the mirror-image
error.

A field name is not a contract. Every field below states what it means and who
applies it, and ``test_every_gene_anchor_field_has_a_stated_contract`` fails if a
new one appears without one.

FIELD CONTRACTS
---------------
``coi_key``
    The condition anchor. Selects BOTH the cost of illness and the QALY
    decrement from the parameter registry via ``engine.COI_KEY_TO_PARAM``, so
    the decrement is registry-backed and tiered rather than a module literal.
    ``None`` means the gene is deliberately not monetized — see NOT_VALUED_GENES.

``penetrance``
    Probability that a carrier of a pathogenic variant in this gene develops
    the condition, from clinically ascertained families. NOT a population
    frequency. A consumer never uses it raw: it reads the gene's ONE penetrance
    through ``econ.parameters.penetrance_table.resolve`` (A18), which returns
    the gene's tabled estimate as published (genotype-first or
    ascertainment-adjusted, so not corrected again), or, for a gene with none,
    this figure times the registered ``ascertainment_shrinkage`` multiplier,
    labeled as the default it is.

``rrr``
    Relative risk reduction achieved by the surveillance or prophylaxis the
    finding indicates. Applied by the consumer, never pre-multiplied here.

``cost`` / ``outcome_value`` / ``clinical_benefit`` / ``src``
    Curated display economics for the report: what acting costs, the
    order-of-magnitude value of the averted outcome, the plain-language action,
    and the citation. ``outcome_value`` is a lifetime figure for one affected
    person; the consumer applies penetrance and effectiveness.

NOTE ON WHAT IS ABSENT
----------------------
There is deliberately no ``qaly_gain`` here. The QALY decrement comes from the
registry through ``coi_key``. A per-gene QALY literal is what allowed the two
tables to drift apart in the first place, and it never entered the provenance
count or the tornado.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.gene_anchors` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.gene_anchors"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "gene_anchors", _sys.modules[__name__])

from econ.parameters import fh_discovehr as _fh
from econ.pathways.cancer.lynch_surveillance import CEA as _LYNCH_CEA
from econ.pathways.cancer.lynch_surveillance import OPTIMAL as _LYNCH_OPTIMAL

# THE LYNCH COSTS ARE READ, NOT RETYPED. `econ/lynch_surveillance.py` already
# carries the published cost-effective protocol per gene, priced per carrier
# over a lifetime by the same model that produced the intervals it reports.
# This table used to charge a flat $1,500 for all four -- roughly one and a
# half colonoscopies at the $979.14 Medicare rate in that same module, against
# a protocol of annual scopes from age 25. Worse than the level error, the flat
# figure erased the gene: the four protocols differ almost fourfold precisely
# because the penetrances differ almost sixfold, which is the entire argument
# of the module it ignored.
_LYNCH_COST = {g: round(o.total_cost_per_carrier)
               for g, o in _LYNCH_OPTIMAL.items()}


def _breast_surveillance_floor(discount_rate: float = 0.03,
                               entry_age: int = 30) -> float:
    """Lifetime enhanced breast surveillance, per carrier, as a FLOOR.

    Built the way `hfe_iron_pathways.IRON_SURVEILLANCE_LAB_COST` is built: the
    repository's own CMS unit prices multiplied through a cited schedule,
    rather than a figure lifted from a foreign-currency model. It replaces a
    flat $2,000 that could not have covered the protocol its own
    `clinical_benefit` names.

    SCHEDULE: annual breast MRI from 30 to 49 and annual mammography from 40
    to 69 -- the NICE familial-breast-cancer surveillance arm, as recorded in
    `econ/monogenic_comparator.py` from Wei X et al., JAMA Netw Open 2024
    (PMID 38334999). Only the schedule is taken from there. Wei's own costs
    are UK NHS 2021 pounds discounted at 3.5% and that entry marks them "not
    rebased", so using them as dollars would be the transfer error the module
    exists to flag.

    UNIT PRICES: `cost_utility_registry.COSTS`, CMS 2024 national Medicare
    program payments, office place of service -- which matters, because the
    same mammography code pays 2.65x more in an office than in a facility.

    WHY IT IS A FLOOR, AND WHAT IS EXCLUDED. Risk-reducing mastectomy and
    salpingo-oophorectomy are absent, and they are the expensive half of what
    `clinical_benefit` promises. So are the office visits that order the
    imaging, the biopsies that follow a positive finding, ovarian surveillance
    for BRCA1/2, and everything after 69. A sourced floor beats an unsourced
    round number, PROVIDED it is labeled one -- which is the same condition
    the iron-surveillance figure carries.
    """
    from econ.parameters.cost_utility_registry import COSTS

    mri = float(COSTS["breast_mri_office"].value)
    mammography = float(COSTS["screening_mammography_office"].value)

    def _pv(unit: float, first: int, last: int) -> float:
        return sum(unit / ((1.0 + discount_rate) ** (age - entry_age))
                   for age in range(first, last + 1))

    return round(_pv(mri, 30, 49) + _pv(mammography, 40, 69), 2)


#: Discounted at the engine's 3%, entering at 30 — the age the schedule starts
#: and the age Wei's cohort enters. Undiscounted it is $6,846.60.
BREAST_SURVEILLANCE_FLOOR = _breast_surveillance_floor()
BREAST_SURVEILLANCE_FLOOR_IS_LOWER_BOUND = True

def _pcsk9i_cost_over_horizon() -> float:
    """What acting costs for a PCSK9 inhibitor over the personal horizon: the restated annual list price times the expected years on the drug.

    The anchor carried 3,000 USD as a "known floor" once over a lifetime (F-PCSK9, 2026-11-28, review R2: the list price is 6,600 to 7,200 USD
    A YEAR, so the figure was an order of magnitude short, and the comment said as much: correcting it "needs a repriced annual cost and a
    horizon, not a deletion"). It is now the same shape as the statin anchor beside it (`cost_statin_10yr`, ten years of drug): the
    registry's list price (`pcsk9i_annual_price`, 2025 dollars restated once to the price year), the paper's 7% a year discontinuation
    (`pcsk9i_annual_discontinuation`), and the personal horizon (`horizon_years_personal`, ten years): the expected years on the drug are
    the sum of (1 - 0.07) to the power t for t = 0 to 9, 7.37 years; undiscounted, because the consumer discounts a cost of acting itself
    (`personal_terms`). A LIST price, not a net price: nobody pays it who is covered, and the page says what it is."""
    from econ.parameters import params as _p

    annual = _p.restated("pcsk9i_annual_price")
    stay = 1.0 - _p.value("pcsk9i_annual_discontinuation")
    years_on_drug = sum(stay ** t for t in range(int(_p.value("horizon_years_personal"))))
    return round(annual * years_on_drug)


def _pcsk9i_trial_rrr() -> float:
    """The relative risk reduction the PCSK9 anchor applies: one minus the hazard ratio of the trial that measured the drug's effect on the
    end point the anchor's outcome stands for (FOURIER, evolocumab on a statin background: cardiovascular death, myocardial infarction or stroke,
    0.80), read from the registry (`pcsk9i_trial_hazard_ratio`). A TRIAL-MEASURED effect, not the 32% stroke reduction of the price paper, which
    that paper derives from a within-trial model and the LDL lowering of a network meta-analysis (F-PCSK9, 2026-11-28, review R2)."""
    from econ.parameters import params as _p

    return round(1.0 - _p.value("pcsk9i_trial_hazard_ratio"), 2)


#: The PCSK9 anchor's cost of acting, computed from the registry (see `_pcsk9i_cost_over_horizon`), and its effect (see `_pcsk9i_trial_rrr`).
PCSK9I_COST_OVER_HORIZON = _pcsk9i_cost_over_horizon()
PCSK9I_TRIAL_RRR = _pcsk9i_trial_rrr()

# Genes with a defensible registry-backed condition anchor.
#
# `penetrance` and `rrr` are carried over from the value-of-information table,
# which is the one whose consumer applied them correctly. `cost`,
# `outcome_value`, `clinical_benefit` and `src` are carried over from the ACMG
# table, which is the one that held curated display economics. Neither table
# "won": each supplied the quantity it actually had a contract for.
def _fh_src(gene: str) -> str:
    """The penetrance citation for an FH gene: the EVENT probability (printed odds ratio x cited US baseline), the lipid share kept beside it."""
    return (f"Penetrance is the EXCESS lifetime probability of a coronary artery disease event over the non-carrier baseline (what treatment can change), "
            f"Derived from published data and flagged; the carrier's absolute probability is context, in `carrier_event_probability`: "
            f"{_fh.event_probability_text(gene)}. Odds ratio (Published): {_fh.cad_odds_ratio_text(gene)}; {_fh.CITATION} (PMID {_fh.PMID}), "
            f"owner-attested full text (paywalled). Lipid-treatment decisions use a different figure, kept as `lipid_severe_share` "
            f"({_fh.derived_penetrance(gene):.1%}): the {_fh.band_text(gene)}; the paper prints {_fh.CARRIERS_SEVERE} of {_fh.CARRIERS_WITH_LDL} "
            f"carriers overall ({_fh.OVERALL_PENETRANCE:.1%}, Published) with maximum LDL cholesterol at or above {_fh.THRESHOLD_MG_DL:g} mg/dl, "
            f"which is a lipid level, not a cardiac event. Extract: {_fh.EXTRACT_FILE}.")


def _fh_absolute(gene: str) -> dict:
    """The carrier's ABSOLUTE lifetime event probability by sex, printed beside the excess the anchor prices, as context."""
    return {"m": _fh.lifetime_event_probability(gene, "m"), "f": _fh.lifetime_event_probability(gene, "f"),
            "baseline": dict(_fh.BASELINE_LIFETIME_CAD_RISK), "label": "Derived from published data"}


def _fh_odds(gene: str) -> dict:
    """The printed coronary artery disease odds ratio for an FH gene; PCSK9's is not in the extracted text, so the any-FH figure is borrowed, flagged."""
    key = gene if gene in _fh.CAD_ODDS_RATIOS else "ANY_FH"
    d = _fh.CAD_ODDS_RATIOS[key]
    return {"gene": key, "general": d["general"], "premature": d["premature"], "borrowed": key != gene, "label": "Published",
            "source": f"{_fh.CITATION} (PMID {_fh.PMID})"}


GENE_ANCHORS: dict[str, dict] = {
    # THE THREE BREAST GENES NOW CARRY A BUILT FLOOR, NOT A ROUND NUMBER.
    # $2,000 stood here against a `clinical_benefit` naming risk-reducing
    # surgery, which no mastectomy or salpingo-oophorectomy costs. There is
    # still no sourced figure for the SURGICAL half anywhere in this
    # repository, so none is invented: `BREAST_SURVEILLANCE_FLOOR` prices only
    # the imaging schedule, from this repo's own CMS unit costs, and says so.
    # It is a lower bound that is at least built from something, replacing a
    # lower bound that was not.
    "BRCA1": {
        "coi_key": "BreastOvarian", "penetrance": 0.60, "rrr": 0.45,
        "cost": BREAST_SURVEILLANCE_FLOOR, "outcome_value": 150_000,
        "clinical_benefit": "Enhanced screening + risk-reducing surgery option",
        "src": "Manchanda et al. (2015) J Natl Cancer Inst 107(1):380, PMID:25435542",
        "finding": "BRCA1 pathogenic variant",
    },
    "BRCA2": {
        "coi_key": "BreastOvarian", "penetrance": 0.55, "rrr": 0.45,
        "cost": BREAST_SURVEILLANCE_FLOOR, "outcome_value": 140_000,
        "clinical_benefit": "Enhanced screening + risk-reducing surgery",
        "src": "Manchanda et al. (2015) J Natl Cancer Inst 107(1):380, PMID:25435542",
        "finding": "BRCA2 pathogenic variant",
    },
    "PALB2": {
        "coi_key": "BreastOvarian", "penetrance": 0.40, "rrr": 0.40,
        "cost": BREAST_SURVEILLANCE_FLOOR, "outcome_value": 120_000,
        "clinical_benefit": "Enhanced screening; surgical discussion",
        "src": "Antoniou et al. (2014) NEJM — PALB2 breast-cancer risk",
        "finding": "PALB2 pathogenic variant",
    },
    "MLH1": {
        "coi_key": "Colorectal", "penetrance": 0.50, "rrr": 0.513,
        "cost": _LYNCH_COST["MLH1"], "outcome_value": 100_000,
        "clinical_benefit": "Annual colonoscopy from age 25 + aspirin",
        "src": "Dominguez-Valentin et al. (2020) Genet Med — PLSD carrier penetrance; surveillance cost per carrier from econ.lynch_surveillance (Kastrinos 2021, PMID 33839100)",
        "finding": "MLH1 Lynch syndrome variant",
    },
    "MSH2": {
        "coi_key": "Colorectal", "penetrance": 0.45, "rrr": 0.465,
        "cost": _LYNCH_COST["MSH2"], "outcome_value": 100_000,
        "clinical_benefit": "Annual colonoscopy + gynecologic surveillance",
        # the gynecologic part is a woman's decision (2026-09-27): a man's row
        # said "gynecologic surveillance"
        "clinical_benefit_male": "Annual colonoscopy",
        "src": "Dominguez-Valentin et al. (2020) Genet Med — PLSD carrier penetrance; surveillance cost per carrier from econ.lynch_surveillance (Kastrinos 2021, PMID 33839100)",
        "finding": "MSH2 Lynch syndrome variant",
    },
    "MSH6": {
        "coi_key": "Colorectal", "penetrance": 0.30, "rrr": 0.413,
        "cost": _LYNCH_COST["MSH6"], "outcome_value": 80_000,
        "clinical_benefit": "Enhanced colonoscopy + endometrial screening",
        "clinical_benefit_male": "Enhanced colonoscopy",
        "src": "Dominguez-Valentin et al. (2020) Genet Med — PLSD carrier penetrance; surveillance cost per carrier from econ.lynch_surveillance (Kastrinos 2021, PMID 33839100)",
        "finding": "MSH6 Lynch syndrome variant",
    },
    # LOOKUP, not a judgment: PMS2 is a Lynch mismatch-repair gene managed by
    # the same colonoscopy surveillance as MLH1/MSH2/MSH6, so it takes the
    # anchor those three already use. Its penetrance is set below the other MMR
    # genes on ten Broeke et al. (2015) J Clin Oncol, which found PMS2 carrier
    # risk substantially lower than MLH1/MSH2 — that is why its curated
    # outcome_value was already the smallest of the four. `src` now names ten
    # Broeke for that penetrance directly. The bare Ladabaum string it used to
    # carry attributed carrier penetrance to a cost-effectiveness analysis of
    # tumor-based screening in people who ALREADY HAVE colorectal cancer --
    # the paper's own title says so -- which is a different population
    # answering a different question. The resolution map matches source strings
    # literally, so penetrance and cost are registered together as one key.
    "PMS2": {
        "coi_key": "Colorectal", "penetrance": 0.20, "rrr": 0.413,
        "cost": _LYNCH_COST["PMS2"], "outcome_value": 60_000,
        "clinical_benefit": "Colonoscopy surveillance program",
        "src": "ten Broeke et al. (2018) J Clin Oncol — PMS2 carrier penetrance; surveillance cost per carrier from econ.lynch_surveillance (Kastrinos 2021, PMID 33839100)",
        "finding": "PMS2 Lynch syndrome variant",
    },
    "LDLR": {
        "coi_key": "CAD", "penetrance": _fh.lifetime_excess_probability("LDLR"), "carrier_event_probability": _fh_absolute("LDLR"), "lipid_severe_share": _fh.derived_penetrance("LDLR"), "rrr": 0.50,
        "cost": 500, "outcome_value": 200_000,
        "cad_odds_ratio": _fh_odds("LDLR"),
        "clinical_benefit": "High-intensity statin + cascade screening",
        # CITATION CORRECTED. Nherera 2011 (PMID 21685482) is a cascade
        # SCREENING cost-effectiveness analysis: its four arms differ in
        # who gets FOUND, and "all diagnosed individuals receiving
        # high-intensity statin treatment" holds management constant
        # across every arm. It therefore contains no gene-specific
        # penetrance and could not source the 0.50 this entry once held,
        # which Abul-Husn 2016 now replaces (`_fh_src`). The management counterpart by the same first author
        # is Nherera 2010 (PMID 20014994), high- vs low-intensity statin
        # in diagnosed FH at GBP 11,103/QALY.
        "src": _fh_src("LDLR") + " Pathway evidence: Nherera et al. "
               "(2010) Curr Med Res Opin (PMID 20014994) — FH statin-"
               "intensity MANAGEMENT CEA. Nherera 2011 (PMID 21685482) "
               "is cascade SCREENING and is not a management comparator.",
        "finding": "LDLR familial hypercholesterolemia",
    },
    "APOB": {
        "coi_key": "CAD", "penetrance": _fh.lifetime_excess_probability("APOB"), "carrier_event_probability": _fh_absolute("APOB"), "lipid_severe_share": _fh.derived_penetrance("APOB"), "rrr": 0.45,
        "cost": 500, "outcome_value": 180_000,
        "cad_odds_ratio": _fh_odds("APOB"),
        "clinical_benefit": "High-intensity statin therapy",
        "src": _fh_src("APOB") + " Pathway evidence: Nherera et al. "
               "(2010) Curr Med Res Opin (PMID 20014994) — FH statin-"
               "intensity MANAGEMENT CEA. Nherera 2011 (PMID 21685482) "
               "is cascade SCREENING and is not a management comparator.",
        "finding": "APOB familial hypercholesterolemia",
    },
    # LOOKUP, not a judgment: PCSK9 gain-of-function causes the same
    # autosomal-dominant familial hypercholesterolemia phenotype as LDLR and
    # APOB, treated on the same lipid-lowering pathway, so it takes the anchor
    # both already use.
    "PCSK9": {
        # THE EFFECT IS THE TRIAL'S (F-PCSK9, 2026-11-28): 0.50 was the statin effect the two FH anchors beside it use, set against a PCSK9 inhibitor's
        # price; the action here is the inhibitor on a statin background, whose measured effect is FOURIER's hazard ratio of 0.80 for cardiovascular
        # death, myocardial infarction or stroke (registry `pcsk9i_trial_hazard_ratio`, PMID 28304224): a reduction of 0.20, in patients with
        # established disease on statins and not in carriers of an FH variant.
        "coi_key": "CAD", "penetrance": _fh.lifetime_excess_probability("PCSK9"), "carrier_event_probability": _fh_absolute("PCSK9"), "lipid_severe_share": _fh.derived_penetrance("PCSK9"), "rrr": PCSK9I_TRIAL_RRR,
        "cad_odds_ratio": _fh_odds("PCSK9"),
        # THE COST IS REPRICED (F-PCSK9, 2026-11-28, review R2). It was 3,000 USD once over a lifetime, "a known floor ... left deliberately"
        # until a repriced annual cost and a horizon were available; they are now: the 2025 list price of evolocumab (7,200 USD a year,
        # Kellogg 2026), the paper's 7% a year discontinuation and the ten-year personal horizon, computed from the registry
        # (`_pcsk9i_cost_over_horizon`, about 54,000 USD in the price year). That is a LIST price over ten years, against the 500 USD of
        # ten years of generic statin on the anchors beside it.
        "cost": PCSK9I_COST_OVER_HORIZON, "outcome_value": 200_000,
        "clinical_benefit": "PCSK9 inhibitor + cascade screening",
        # MIS-CITATION CORRECTED. There is no Kazi 2017 JAMA Cardiology
        # cost-effectiveness analysis. The only Kazi DS paper in that
        # journal in 2017 is PMID 28903137, a research letter on Medicare
        # Part D coverage and cost-sharing for PCSK9 inhibitors -- not a
        # CEA, and not a penetrance source. The paper this almost
        # certainly meant is Kazi 2016 JAMA (PMID 27533159), which IS a
        # management CEA and reports heterozygous FH separately at
        # $503,000/QALY in 2015 USD against adding ezetimibe.
        #
        # That ICER is built on a 2015 wholesale PCSK9 inhibitor cost of
        # $14,350/year. List prices were cut sharply in 2018-19, so the
        # figure cannot be reused without repricing.
        "src": _fh_src("PCSK9") + " Price: Kellogg et al., JAMA Netw Open 2026 "
               "(doi 10.1001/jamanetworkopen.2026.10707), 2025 list price and 7% a "
               "year discontinuation. Effect: FOURIER, N Engl J Med 2017 "
               "(PMID 28304224), hazard ratio 0.80. Pathway evidence: Kazi et al. "
               "(2016) JAMA (PMID 27533159) — PCSK9 inhibitor MANAGEMENT "
               "CEA, HeFH $503,000/QALY at 2015 drug prices. The former "
               "citation to Kazi 2017 JAMA Cardiol was a mis-citation: "
               "that paper (PMID 28903137) is a Part D coverage letter.",
        "finding": "PCSK9 familial hypercholesterolemia",
    },
}


# Genes detected and reported clinically, deliberately NOT priced.
#
# Each of these has a real curated action and a real clinical meaning. What none
# of them has is a registry-backed cost-of-illness anchor for its condition, and
# the registry holds no entry for endocrine neoplasia, cardiac arrhythmia,
# hypertrophic cardiomyopathy, pediatric retinoblastoma, or a multi-site
# cancer syndrome.
#
# Assigning them an approximate anchor would have been easy and would have
# raised the headline number: RET carries the largest QALY figure in the old
# table. That is exactly why it is not done here. Substituting `coi_mace` for
# hypertrophic cardiomyopathy because both are cardiac, or picking the larger
# of two single-site cancer anchors for a multi-site syndrome, is the
# assumption-laundering the parameter registry exists to prevent — and doing it
# on the genes with the biggest numbers would put the model's least defensible
# figures in its most prominent position.
#
# The finding is still reported. Only the dollar figure is withheld.
#: Candidate documents for the penetrances that are still UNSOURCED.
#:
#: A LEAD IS NOT A SOURCE, and the two are kept apart deliberately. Nothing
#: here has been read and no value has been extracted from it; putting a PMID
#: next to a number is how an unsourced figure starts looking sourced. These
#: are recorded because a named next step is more useful than a dead end, and
#: because the alternative -- carrying the lead only in someone's memory --
#: is how the same literature search gets repeated.
#:
#: To promote one: read it, confirm it reports a gene-specific penetrance
#: from an appropriately ascertained cohort (not a clinically ascertained
#: family series, which overstates), extract the value with its cohort
#: definition, and move the citation into the entry's `src`.
PENETRANCE_SOURCING_LEADS: dict[str, dict] = {}
#: Empty since 2026-12-03: the three FH genes were read from Abul-Husn 2016 (`econ.parameters.fh_discovehr`).


NOT_VALUED_GENES: dict[str, dict] = {
    # ── refused because the genotype changes no management ────────────────
    #
    # A DIFFERENT REFUSAL FROM THE ONES BELOW. Every other entry here is
    # refused for a missing registry anchor -- an evidence gap that a cost
    # study could close. These three are refused because a professional
    # body examined the question and recommended AGAINST the testing, so
    # there is no management change to value however large the odds ratio.
    # An evidence gap might close; this does not.
    #
    # They are listed rather than omitted because this engine can compute
    # them TODAY: `homocysteine` is an ingestable analyte and MTHFR appears
    # seven times in `wellness/bloodwork.py`. Silence would be
    # indistinguishable from not having looked.
    "MTHFR": {
        "finding": "MTHFR C677T / A1298C genotype",
        "clinical_benefit": "None established",
        "reason": "ACMG recommends AGAINST MTHFR testing. The economically "
                  "decisive point is the comparator: because the guideline "
                  "says not to order the test, usual care is ZERO testing, "
                  "so neither of the two available claims survives -- there "
                  "is no avoided-testing value (nothing was going to be "
                  "ordered) and no improved-outcome value (no management "
                  "changes on the result). Hyperhomocysteinemia is treated "
                  "on the measured homocysteine, not on the genotype.",
        "src": "ACMG PMID 23288205; addendum PMID 32533132",
    },
    "F5": {
        "finding": "Factor V Leiden (F5 R506Q)",
        "clinical_benefit": "None beyond usual VTE management",
        "reason": "EGAPP recommends AGAINST testing. The reason is economic "
                  "rather than clinical: the benefit of secondary "
                  "prophylaxis is EQUAL with and without the variant, so "
                  "knowing the genotype changes no decision. A large "
                  "relative risk with no management consequence carries no "
                  "incremental value, which is why a big odds ratio here is "
                  "not evidence of worth.",
        "src": "EGAPP PMID 21150787",
    },
    "F2": {
        "finding": "Prothrombin G20210A (F2)",
        "clinical_benefit": "None beyond usual VTE management",
        "reason": "Same EGAPP recommendation and the same structure as F5: "
                  "prophylaxis benefit does not depend on carrier status, "
                  "so the result is not decision-relevant.",
        "src": "EGAPP PMID 21150787",
    },

    "RET": {
        "finding": "RET MEN2 variant",
        "clinical_benefit": "Prophylactic thyroidectomy + calcitonin monitoring",
        "reason": "No registry anchor exists for endocrine neoplasia. Pricing "
                  "this would mean inventing a cost of illness and a baseline "
                  "event probability for the gene that previously carried the "
                  "largest QALY figure in the model. Adult registry anchor: none; the gene is valued elsewhere, as a child's identification (multiple endocrine neoplasia type 2).",
        "src": "Wells et al. (2015) Thyroid; Brandi (2001) JCEM",
    },
    "SCN5A": {
        "finding": "SCN5A channelopathy",
        "clinical_benefit": "Cardiac monitoring + beta-blocker/ICD assessment",
        "reason": "No registry anchor exists for cardiac arrhythmia. `coi_mace` "
                  "is atherosclerotic and is a different disease. Adult registry anchor: none; the gene is valued elsewhere (long QT syndrome identified at 45, and long QT syndrome identified in a child).",
        "src": "Kaufman et al. (2014) Circ Cardiovasc Genet",
    },
    "KCNQ1": {
        "finding": "KCNQ1 long-QT syndrome",
        "clinical_benefit": "Beta-blocker + activity restriction",
        "reason": "No registry anchor exists for cardiac arrhythmia. Adult registry anchor: none; the gene is valued elsewhere (long QT syndrome identified at 45, and long QT syndrome identified in a child).",
        "src": "Kaufman et al. (2014) Circ Cardiovasc Genet",
    },
    "KCNH2": {
        "finding": "KCNH2 long-QT syndrome",
        "clinical_benefit": "Beta-blocker + QT-prolonging drug avoidance",
        "reason": "No registry anchor exists for cardiac arrhythmia. Adult registry anchor: none; the gene is valued elsewhere (long QT syndrome identified at 45, and long QT syndrome identified in a child).",
        "src": "Kaufman et al. (2014) Circ Cardiovasc Genet",
    },
    "MYH7": {
        "finding": "MYH7 hypertrophic cardiomyopathy",
        "clinical_benefit": "Echo surveillance + exercise restriction",
        "reason": "Hypertrophic cardiomyopathy is not atherosclerotic MACE. "
                  "The same order of magnitude is not the same disease. Adult registry anchor: none; the gene is valued elsewhere (hypertrophic cardiomyopathy identified at 45, and in a child).",
        "src": "Maron et al. (2014) Circulation — HCM guidelines",
    },
    "MYBPC3": {
        "finding": "MYBPC3 hypertrophic cardiomyopathy",
        "clinical_benefit": "Echo surveillance + cascade screening",
        "reason": "As MYH7 — no cardiomyopathy anchor exists. Adult registry anchor: none; the gene is valued elsewhere (hypertrophic cardiomyopathy identified at 45, and in a child).",
        "src": "Maron et al. (2014) Circulation",
    },
    "RB1": {
        "finding": "RB1 retinoblastoma variant",
        "clinical_benefit": "Pediatric eye exams + family screening",
        "reason": "`qaly_loss_cancer` is an adult, stage-weighted decrement. "
                  "Applying it to a pediatric ocular cancer would borrow a "
                  "figure derived from a different population. Adult registry anchor: none; the gene is valued elsewhere, as a child's identification (retinoblastoma).",
        "src": "Soliman et al. (2016) J AAPOS",
    },
    "TP53": {
        "finding": "TP53 Li-Fraumeni variant",
        "clinical_benefit": "Annual whole-body MRI (Toronto protocol)",
        "reason": "Li-Fraumeni is a multi-site cancer syndrome, so neither the "
                  "colorectal nor the breast/ovarian cost anchor describes it. "
                  "Choosing the larger of the two to avoid leaving a gap is the "
                  "failure this withholding exists to prevent. Adult registry anchor: none; the gene is valued elsewhere, as a child's identification (Li-Fraumeni syndrome).",
        "src": "Villani et al. (2016) Lancet Oncol",
    },
}


#: ACTIONABLE, VALUE NOT ESTABLISHED (2026-10-01). A gene whose finding changes
#: management, where the evidence was searched and does not support a
#: defensible person-specific economic estimate. This is not "refused because
#: no action follows" (NOT_VALUED_GENES) and not "not yet modeled": the
#: search was done and its result is the entry. A later validated model attaches
#: by registering a CarrierValue for the gene, which takes precedence.
VALUE_NOT_ESTABLISHED_GENES: dict[str, dict] = {
    "BTK": {
        "finding": "X-linked agammaglobulinemia (BTK pathogenic variant)",
        "clinical_action": ("immunoglobulin replacement therapy on confirmed "
                            "diagnosis, with prophylaxis and pulmonary "
                            "surveillance (Bonilla 2015 practice parameter, "
                            "PMID 26371839: replacement is indicated for "
                            "disorders with significantly impaired antibody "
                            "production, and delay can permit permanent "
                            "organ damage)"),
        "reason": ("Actionable; economic value not established. The "
                   "guideline supports starting immunoglobulin replacement "
                   "once the diagnosis is confirmed, and US immunoglobulin "
                   "costs are derivable. What a model needs and the "
                   "literature searched does not supply is the incremental "
                   "outcome of starting at confirmation instead of after the "
                   "first serious infection: the registry associations are "
                   "cross-sectional or come from cohorts treated early with "
                   "no delayed comparator (O'Toole 2022, PMID 35288819; "
                   "Quartier 1999, PMID 10228295; Plebani 2002, PMID "
                   "12217331), and available utilities are adult, non-XLA and "
                   "non-US. A figure would rest on an assumed effect, so none "
                   "is computed. The annual immunoglobulin cost and the "
                   "disease burden are not the value of knowing the genotype."),
        "src": "docs/pathways/EVIDENCE_LEDGER.md (XLA search 2026-10-01)",
    },
}


def value_not_established(gene: str) -> dict | None:
    return VALUE_NOT_ESTABLISHED_GENES.get((gene or "").upper())


def anchor_for(gene: str) -> dict | None:
    """The economics for `gene`, or None if it has no defensible anchor.

    None is a real answer, not a missing one: callers must report the finding
    and withhold the value rather than substitute a generic bucket. See
    NOT_VALUED_GENES for why each withheld gene is withheld.
    """
    return GENE_ANCHORS.get((gene or "").upper())


def not_valued_reason(gene: str) -> str:
    """Why `gene` carries no dollar figure, or "" if it does carry one."""
    return (NOT_VALUED_GENES.get((gene or "").upper()) or {}).get("reason", "")


def known_gene(gene: str) -> bool:
    g = (gene or "").upper()
    return g in GENE_ANCHORS or g in NOT_VALUED_GENES
