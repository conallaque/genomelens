# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Health Economics — Clinical & Payer ROI for Genomic Interventions
=================================================================

Translates the genomic findings already produced by the pipeline (PGx
phenotypes, polygenic-risk tiers, APOE genotype) into a health-economic
view: what does acting on each finding cost, what adverse outcome does it
avert, and what is the return on that spend — for an individual, for a
clinic, and for a payer (insurer) covering a large member population.

This module is **decision-support economics, not accounting**. Every
dollar figure is an order-of-magnitude estimate drawn from published
pharmacoeconomic and screening literature. Actual ROI varies enormously by
clinic, payer, patient adherence, drug mix, and local costs. The numbers
here are meant to size opportunity, not to bill against.

Input shape
-----------
``analyze_health_economics(findings, snps_df)`` consumes the same dict the
pipeline already persists to ``tier1_results.json`` — specifically the
``pgx_summary``, ``prs_summary`` and ``apoe_genotype`` keys — so it can be
run either inside the pipeline or, for testing, straight against that JSON.
``snps_df`` is accepted for SNP-level confirmation (APOE / ACTN3 via the
unified ``snp_registry``); it is optional and the module degrades
gracefully when a SNP is absent.

Output shape
------------
``{status, findings_with_economics, clinic_dashboard, payer_impact,
disclaimer, ...}`` — see ``analyze_health_economics`` for the contract.

A finding is suppressed (not an error) when its economics are unknown, when
the genotype is normal/indeterminate, or when the polygenic tier is not
elevated. Missing data never raises; it just yields fewer findings.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.health_economics` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import functools
import logging
import sys as _sys  # noqa: E402
from typing import TYPE_CHECKING, NamedTuple

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping
    from typing import Any

    from econ.contracts import EconomicsResult, PersonalEconomics
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.health_economics"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "health_economics", _sys.modules[__name__])

#: Why a registered arm may not certify a curated figure.
CORRECT_COUNTERFACTUAL_NOTE = (
    "the reported quantity is incremental against a DIFFERENT counterfactual from the registered arm's: it differences 'same drug, no genotype', while the registered arm differences a different drug strategy or testing policy")

from core.format import money as _money  # noqa: E402  (never a false zero: a non-zero amount below a dollar keeps its first digits)
from core.text_format import ordinal
import pandas as pd

from econ.qualification import finding_provenance as _provenance
from econ.qualification import identity as _identity

from econ.parameters import gene_anchors as _ga
from econ.parameters.currency import usd as _usd  # noqa: E402
from econ.parameters.params import wtp_grid as _wtp_grid  # noqa: E402
from econ.parameters.params import value as _param_value  # noqa: E402

try:
    from core import snp_registry  # optional SNP-level confirmation (APOE / ACTN3)
except ImportError:  # pragma: no cover - registry should always import
    snp_registry = None  # type: ignore

logger = logging.getLogger(__name__)


# ─── Economic model constants (documented assumptions) ─────────────────────
# All are estimates; surfaced in the disclaimer and editable in one place.

DISCOUNT_RATE = _param_value("discount_rate")  # the registry's real discount rate (3%)
NPV_HORIZON_YEARS = 3         # NPV evaluated over a 3-year window

# Clinic revenue model — a genomics-enabled clinic offering this as a
# subscription service. These are business-model assumptions, not clinical.
CLINIC_REVENUE_MONTHLY = 500.0   # $/patient/month subscription
CLINIC_GROSS_MARGIN = 0.85       # gross margin on that subscription

DEFAULT_CLINIC_PATIENTS = 100
DEFAULT_PAYER_MEMBERS = 100_000


# ─── Pharmacogenomic intervention economics (one-time test cost) ───────────
# Keyed by the CPIC gene as it appears in pgx_summary. Each entry:
#   cost            — $ for the PGx test + consult (one-time, upfront)
#   outcome_value   — $ health-economic value of the averted adverse event
#   clinical_benefit— plain-language description of what is prevented
#   prevalence      — fraction of a general population with an *actionable*
#                     (atypical) phenotype for this gene (payer scaling)
#   qaly_gain       — QALYs gained per averted event (cost-per-QALY)
# Sources: CPIC guidelines + published PGx cost-effectiveness analyses;
# rounded to order-of-magnitude. ROI is derived (outcome_value / cost).
# p_rx here is NOT SYNCED to the sourced ten-year values (2026-10-15). A research pass (docs/research/hema/prx_research.json) derived a
# ten-year probability of at least one prescription for each pair (clopidogrel 0.02, warfarin 0.015, simvastatin 0.04, CYP2D6's drug union
# 0.20, tacrolimus 0.003, irinotecan 0.0015, DPYD 0.005, thiopurines 0.006, abacavir 0.0004), and the value-of-information table, the key
# records and econ/exposure_semantics carry them. THESE ROWS KEEP THE OLD ROUND NUMBERS, which behave like lifetime figures with no source,
# because the sourced values would take every row's expected value per person to a few dollars or below, and this table rounds to whole
# dollars: most rows would print as $0, which reads as "no value" where the truth is "small". Syncing is the project's decision, with a
# display for small values. The divergence is declared by `pgx_cea_resolution.p_rx_divergences()` and pinned in
# tests/unit/test_pgx_p_rx_divergence.py and tests/unit/test_exposure_semantics.py (test_pgx_payoff_identity.py holds this table to the
# pathway registry's population_p_rx, which is the same round number, and does not pin the value-of-information table).
PGX_ECONOMICS: dict[str, dict] = {
    "CYP2C9": {
        "drug": "warfarin",
        "clinical_benefit": "Prevent major bleeding event from warfarin overdosing",
        "cost": 300, "p_rx": 0.08, "p_adr": 0.0101, "rrr": 0.76, "adr_cost": _usd(9_530.78, 2024),
        "prevalence": 0.35, "qaly_gain": 0.30,
        # EVENT-MATCHED 2026-10-15 (project: "apply both"). The row's event is a MAJOR BLEED, and its three inputs described three
        # different things: p_adr 0.25 (no source; a major-bleed rate in the trial was 1%), rrr 0.60 (the composite's reduction was
        # 0.27 and 0.60 is the CPIC guideline's) and an unsourced $15,000. Now, from GIFT (Gage 2017, PMID 28973620, abstract): the
        # clinically guided arm had 8 major bleeds in 789 patients, p_adr 8/789 = 0.0101 per patient over the trial's dosing period; the
        # genotype-guided arm had 2, RR 0.24 (95% CI 0.05-1.15), rrr 1 - 0.24 = 0.76 and NOT significant (a 2-versus-8 event contrast,
        # so this row stays a research gap, retained and flagged, not refuted). adr_cost $9,530.78 is the CY2024 Medicare payment for a
        # major bleed: the ARISTOTLE warfarin-arm site mix (125 intracranial at DRG 065 $9,913.60, 337 gastrointestinal and other
        # sites at DRG 378 $9,388.78) -- 0.0101 x 0.76 x $9,530.78 x p_rx 0.08 = $5.9 a carrier, where the unsourced inputs booked
        # $180. The qaly_gain per averted bleed, 0.30, is still unsourced (the registry has no major-bleed utility).
        # DENOMINATOR CAVEAT (review F12): 8/789 and RR 0.24 are per RANDOMIZED PATIENT, all genotypes, from a CYP2C9 + VKORC1 + CYP4F2
        # algorithm in arthroplasty patients over about 30 days; they are applied per CYP2C9 carrier here, the same per-patient versus
        # per-carrier issue corrected for TOPIC. The direction probably understates a carrier's risk.
        "src": "GIFT, Gage BF et al., JAMA 2017;318(12):1115-1124, PMID:28973620 (major bleeding 2 vs 8 events). Event cost: CY2024 "
               "Medicare MS-DRG 065 and 378 payments, ARISTOTLE site mix (Eliquis label). Johnson et al. (2017) CPIC warfarin guideline "
               "is a dosing guideline, not an economic source.",
    },
    "VKORC1": {
        "drug": "warfarin",
        "clinical_benefit": "Improve warfarin dosing accuracy, fewer INR excursions",
        "cost": 150, "p_rx": 0.08, "p_adr": 0.20, "rrr": 0.50, "adr_cost": 8_000,
        "prevalence": 0.37, "qaly_gain": 0.15,
        "src": "Johnson et al. (2017) Clin Pharmacol Ther — CPIC warfarin guideline",
    },
    "CYP2C19": {
        "drug": "clopidogrel",
        "clinical_benefit": "Avoid clopidogrel non-response / stent thrombosis (MACE)",
        # LIFETIME HORIZON 2026-10-15 (project-approved): adr_cost and qaly_gain are the composite's consequence per averted event --
        # CY2024 Medicare index-admission cost $23,847.18 and 1.9957 lifetime QALY (econ/pgx_pathways.CLOPIDOGREL_COMPONENTS); they were
        # Limdi's one-year $27,840 and 0.12.
        "cost": 250, "p_rx": 0.1, "p_adr": 0.059, "rrr": 0.34, "adr_cost": _usd(23_847.18, 2024),
        "prevalence": 0.30, "qaly_gain": 1.9957,
        # SYNCED 2026-10-14 TO econ/pgx_pathways.py, in every field that means
        # the same thing there. p_adr 0.059 is TAILOR-PCI's own rate in LOF
        # carriers on conventional clopidogrel (5.9% at 12 months as reported;
        # 54/946 is a crude 5.7%), the
        # population the 0.34 below is measured in; 0.20 matched no published
        # carrier risk. adr_cost $27,840 is an MI or stent thrombosis treated
        # with PCI (Limdi 2020, Table 2, 2016 USD; it was $30,000, unsourced).
        # qaly_gain 0.12 is Limdi's decrement over its one-year horizon (it was
        # an unsourced 0.35, while PGX_CEA carried 0.20).
        #
        # `cost` IS NOT SYNCED, because it means something else here: the
        # pathway's test price, which `shared_test_cost.pgx_booking` allocates.
        # The pathway's act cost is the drug-cost difference of switching to
        # ticagrelor ($4,200 over 12 months at Limdi's base case), which
        # neither surface reading this table models; the conditional model's
        # number for this pathway is withheld on its effect gate regardless.
        #
        # 0.34 IS THE OBSERVED EFFECT. It replaces 0.50, which was the
        # reduction TAILOR-PCI was DESIGNED to detect, not one it measured:
        # "The trial had 85% power to detect a minimum hazard ratio of 0.50."
        # Using a power calculation as an effect estimate inverts the trial's
        # meaning -- it asserts as found precisely the thing the trial looked
        # for and did not find.
        #
        #   observed: 4.0% (35/903) vs 5.9% (54/946) in CYP2C19 LOF carriers,
        #   HR 0.66 (95% CI 0.43-1.02), P=.06, at 12 months
        #   RRR = 1 - 0.66 = 0.34   (rates alone give 1 - 4.0/5.9 = 0.32)
        #
        # DENOMINATOR AND ENDPOINT BOTH MATCH, which is why this substitution
        # is legitimate rather than another estimand swap: the trial's primary
        # analysis is per LOF CARRIER, and this row's `p_adr` is conditioned on
        # an actionable genotype; the trial's endpoint is the MACE composite,
        # and this row's benefit is stated as MACE.
        #
        # NOT SIGNIFICANT, AND RETAINED ANYWAY. The interval crosses 1. That
        # is a reason to qualify the number, which
        # `econ/pgx_value_qualification.py` does, and not to delete it: the
        # trial was powered for 0.50 and observed 0.34, so it is not evidence
        # of no effect. Against a DIFFERENT comparator -- universal potent
        # P2Y12, POPular Genetics PMID 31479209 -- de-escalation is
        # significant at HR 0.78 (95% CI 0.61-0.98).
        "src": "TAILOR-PCI, Pereira NL et al., JAMA 2020;324(8):761-771, "
               "PMID:32840598 — observed HR 0.66 in CYP2C19 LOF carriers, "
               "and their 5.9% event rate. Event cost and utility: Limdi NA "
               "et al., Pharmacogenomics J 2020;20(5):724-735, PMID:32042096 "
               "(open access). Kazi et al. (2014) Ann Intern Med is a "
               "cost-effectiveness analysis and CONSUMES an effect, so it "
               "cannot be its source.",
    },
    # CYP2D6 informs TWO decisions (lane B, B17), one row each. This row is the OPIOID one and keeps the figures the lumped row carried; the tricyclic row is `PGX_EXTRA_DECISION_ROWS`.
    # The value of both stays withheld: the gene's qualification is `ESTIMAND_INVALID` (`pgx_value_qualification.py`: no trial estimates a single-gene effect), and the opioid figures
    # are not re-sourced here.
    "CYP2D6": {
        "drug": "codeine / tramadol",
        "clinical_benefit": "Avoid opioid toxicity or ineffective analgesia (codeine, tramadol)",
        "cost": 250, "p_rx": 0.15, "p_adr": 0.15, "rrr": 0.60, "adr_cost": 12_000,
        "prevalence": 0.30, "qaly_gain": 0.20,
        "src": "Crews et al. (2021) Clin Pharmacol Ther — CPIC opioids (PMID 33387367; the earlier codeine guideline, Crews 2014, PMID 24458010, is superseded); "
               "the figures are the lumped row's and are not re-sourced",
    },
    "CYP3A5": {
        "drug": "tacrolimus",
        "clinical_benefit": "Hit tacrolimus target faster, avoid rejection/toxicity",
        "cost": 250, "p_rx": 0.05, "p_adr": 0.30, "rrr": 0.55, "adr_cost": _usd(10_420.45, 2024),
        "prevalence": 0.40, "qaly_gain": 0.20,
        # adr_cost SOURCED 2026-10-15 (it was an unsourced $10,000): a kidney
        # rejection admission, MS-DRG 699, 2024 Medicare
        # (cost_utility_registry.kidney_rejection_admission). The pathway's
        # value is withheld on a measured null either way.
        "src": "Birdwell et al. (2015) Clin Pharmacol Ther — CPIC tacrolimus",
    },
    "TPMT": {
        "drug": "thiopurines (azathioprine / 6-MP)",
        "clinical_benefit": "Prevent serious myelosuppression from thiopurines",
        "cost": 200, "p_rx": 0.03, "p_adr": 0.229, "rrr": 0.89, "adr_cost": _usd(117.53, 2024),
        "adr_cost_label": ("a labeled default: 2024 Medicare unit prices for "
                           "an assumed visit and two blood counts; no source "
                           "gives a cost per reaction at TOPIC's endpoint"),
        "prevalence": 0.10, "qaly_gain": 0.033,
        # SYNCED 2026-10-14 TO econ/pgx_pathways.py (it carried p 0.35, rrr
        # 0.70, $25,000 and 0.40, cited to the CPIC guideline, which states no
        # cost or utility). p_adr 0.229 and rrr 0.89 are TOPIC's carriers on
        # standard dosing and its per-carrier RR 0.11: 20.4 points averted per
        # carrier against the trial's observed 22.9% - 2.6% = 20.3 (the old
        # product was 24.5). qaly_gain 0.033 is derived from Roberts 2025's
        # utilities for severe myelosuppression, an upper bound for TOPIC's
        # milder laboratory endpoint. adr_cost $117.53 is a LABELED DEFAULT
        # (the project's rule, 2026-10-15: everything has a cost): no source
        # gives a cost per reaction at TOPIC's endpoint -- Sluiter 2019, the
        # trial's own evaluation, reports costs by arm only and finds the
        # strategy cost-neutral -- so the reaction is costed as its likely
        # management, one office visit (CPT 99213, $85.37) and two blood counts
        # with draws (85025 + 36415, $16.08 each), at 2024 Medicare allowed
        # amounts with the counts assumed. A severe episode would be $3,121
        # (NUDT15's row). `cost` is the test price, as for CYP2C19.
        "src": "TOPIC, Coenen MJH et al., Gastroenterology 2015;149(4):907-17, "
               "PMID:26072396 (rate and per-carrier effect); utilities from "
               "Roberts C et al., Aliment Pharmacol Ther 2025;62(6):630-45, "
               "PMID:40548539. Event cost not established. CPIC (Relling 2019) "
               "is the dosing guideline.",
    },
    "NUDT15": {
        "drug": "thiopurines (azathioprine / 6-MP)",
        "clinical_benefit": "Prevent thiopurine-induced leukopenia (esp. East Asian ancestry)",
        "cost": 200, "p_rx": 0.03, "p_adr": 0.113, "rrr": 0.89, "adr_cost": _usd(3_121, 2024),
        "prevalence": 0.10, "qaly_gain": 0.033,
        # SYNCED 2026-10-14. p_adr 0.113 is NUDT15's own: severe
        # myelosuppression in 27 of 239 carriers (Roberts 2025). qaly_gain as
        # TPMT. adr_cost $3,121 is a severe episode's, this endpoint's own:
        # Roberts' 23.5% admitted x the 2024 Medicare payment for MS-DRG 809
        # (see econ/pgx_pathways.py). THE 0.89 IS TPMT'S, BORROWED: no trial has measured
        # NUDT15-guided dosing (TOPIC did not genotype it). It is carried here
        # as the labeled research gap `pgx_value_qualification` records,
        # because absence of a measurement is not a measured null; the evidence
        # surfaces refuse it -- `econ/pgx_pathways.py` marks the parameter
        # MISSING and the conditional model reads no effect for this gene.
        "src": "Roberts C et al., Aliment Pharmacol Ther 2025;62(6):630-45, "
               "PMID:40548539 (rate and utilities). Effect NOT MEASURED for "
               "this gene: TOPIC's TPMT figure, borrowed and labeled.",
    },
    "SLCO1B1": {
        "drug": "simvastatin",
        "clinical_benefit": "Prevent statin-induced myopathy / rhabdomyolysis",
        "cost": 150, "p_rx": 0.2, "p_adr": 0.10, "rrr": 0.50, "adr_cost": _usd(401.47, 2024),
        # qaly_gain 0.01 (review F4, 2026-10-15) is a LABELED DEFAULT for a muscle-symptom event, about a month at a 0.12 decrement; the
        # 0.15 it replaces is a myopathy or rhabdomyolysis scale, matched to neither the 10.5% rate nor the $401 cost (99.96% of muscle
        # events are managed as outpatients). No source gives a utility for statin muscle symptoms.
        "prevalence": 0.25, "qaly_gain": 0.01,
        # EVENT-MATCHED 2026-10-15 (project: "apply both"). p_adr 0.10 is a MUSCLE-SYMPTOM rate (10.5% of high-dose statin users, PRIMO,
        # PMID 16453090), so the cost is a muscle-symptom event's, not a rhabdomyolysis admission's ($6,000 was unsourced): a blend of
        # the outpatient episode ($398, 2016) and an admitted rhabdomyolysis (MS-DRG 558, $8,690.49) weighted by the share of events
        # admitted, 0.44 per 10,000 person-years hospitalized (Graham 2004, PMID 15572716) over 0.105 = 0.042%, = $401.47. The
        # numerator and denominator come from different cohorts and countries, and the effect (rrr 0.50) is still unestimated, so the
        # row stays a research gap.
        "src": "Ramsey et al. (2014) Clin Pharmacol Ther, CPIC simvastatin/SLCO1B1, PMID:24918167 (a dosing guideline). Event cost: Dong "
               "2020 (Value Health 23:61-73), PMID:31952675, and CY2024 Medicare MS-DRG 558; admitted share from Graham 2004, "
               "PMID:15572716, and PRIMO, PMID:16453090.",
    },
    "UGT1A1": {
        "drug": "irinotecan",
        "clinical_benefit": "Prevent severe irinotecan neutropenia / diarrhea",
        # p_adr and rrr MATCHED TO THE EVIDENCE THE QUALIFICATION CITES (review F7, 2026-10-15): Hulshof 2022 (Eur J Cancer, PMID 34998046),
        # a prospective genotype-guided study of poor metabolizers: febrile neutropenia 6.5% against 24% in historical controls, so
        # p_adr 0.24 and rrr 1 - 6.5/24 = 0.73. They were Innocenti 2009's 0.40 and 0.60 beside an event cost that was already a febrile
        # neutropenia admission. Booked $64 -> $46.
        "cost": 200, "p_rx": 0.02, "p_adr": 0.24, "rrr": 0.73, "adr_cost": _usd(13_282.31, 2024),
        "prevalence": 0.15, "qaly_gain": 0.30,
        # adr_cost SOURCED 2026-10-15 (it was an unsourced $14,000): a febrile
        # neutropenia admission, MS-DRG 809, the 2024 Medicare national
        # average total payment, with the cancer as the CC
        # (cost_utility_registry.febrile_neutropenia_admission).
        "src": "Hulshof EC et al., Eur J Cancer 2022, PMID:34998046 (p_adr and rrr); Innocenti et al. (2009) J Clin Oncol — UGT1A1 irinotecan dosing",
    },
    "DPYD": {
        "drug": "fluoropyrimidines (5-fluorouracil / capecitabine)",
        "clinical_benefit": "Prevent severe fluoropyrimidine toxicity, including treatment-related death, in DPD-deficient patients",
        "cost": _usd(174.42, 2020), "p_rx": 0.03, "p_adr": 0.73, "rrr": 0.466, "adr_cost": _usd(5_408.31, 2024),   # Brooks 2022 2020 USD ($174.42, $4,977) in 2024 USD, CPI-U medical x1.0867
        # prevalence 0.063 includes HapB3, which this panel cannot read, so it overstates the detectable carriers by roughly three times in
        # the cohort projection (review F8); the value of a row is per carrier and is not affected. Costs are Brooks's 2020 USD, not restated.
        "prevalence": 0.063, "qaly_gain": 0.179,
        # ADDED 2026-10-15 (project approved a production DPYD row; before it, `test_wiring_dpyd_books_no_economic_value` held DPYD at no
        # money by design, until a sourced effect and utility existed). Every figure is econ/pgx_pathways.py's, read from Brooks 2022
        # (Clin Colorectal Cancer, PMID 35668003, open access) Table 1: grade 3-4 toxicity in a variant carrier at the standard dose
        # 0.73, the reduced-dose row 0.39 so rrr 1 - 0.39/0.73 = 0.466 (a historical-control comparison, the same tier as UGT1A1);
        # event cost ($4,977 in 2020 USD, $5,408.31 in 2024 USD) and QALY loss 0.179 are derived from the same paper (see PGX_PATHWAY_AUDIT.md). `cost` is Brooks's $174.42 (2020 USD; $189.54 in 2024)
        # test fee, the test price as for the other rows (the pathway's own act cost is the declared $100). Only the actionable
        # phenotypes (poor and intermediate metabolizers) book; a Normal call is not a negative for HapB3, which this panel cannot read.
        "src": "Brooks GA et al., Clin Colorectal Cancer 2022, PMID:35668003 (a cost-effectiveness analysis, open access), Table 1, which "
               "takes 0.73 from Deenen 2016 (DPYD*2A carriers at the standard dose, historical controls, PMID:26573078) and 0.39 from "
               "Henricks 2018 (a prospective genotype-guided safety analysis, four variants, mostly HapB3, PMID:30348537)",
    },
    "HLA-B*57:01": {
        "drug": "abacavir",
        "clinical_benefit": "Prevent abacavir hypersensitivity reaction",
        # `cost` $169.90 = the confirmatory direct HLA typing, CLFS 81381 (project approved the CLFS price, 2026-10-15; it was an unsourced $150).
        # This pipeline calls HLA-B*57:01 by tag proxy, so a clinical-grade type is bought for this pathway alone and is not shared.
        "cost": _usd(169.90, 2025), "p_rx": 0.02, "p_adr": 0.479, "rrr": 1.0, "adr_cost": _usd(2_918.89, 2024),   # Schackman 2008 is in 2006 USD ($1,740.35): x1.6772 to 2024
        "prevalence": 0.06, "qaly_gain": 0.116,
        # CITATION REPAIR, two errors. The journal was wrong (AIDS, not Ann
        # Intern Med) and "cost-saving" INVERTED the paper's conclusion: it
        # reports $36,700/QALY and concludes testing is cost-effective ONLY IF
        # abacavir is as effective as and cheaper than tenofovir.
        #
        # SYNCED 2026-10-14 TO econ/pgx_pathways.py, which read the paper's
        # Table 1. p_adr 0.479 is the table's probability of an
        # immunologically confirmed reaction on abacavir if HLA-B*5701
        # positive -- PREDICT-1's 47.9% positive predictive value; the 0.55
        # it replaces was said to "track" that figure and did not equal it.
        # adr_cost $1,740 is severity-weighted from the same table, 0.585 x
        # $105 + 0.408 x $3,566 + 0.007 x $31,999; the $20,000 had no source.
        # rrr 1.0 is PREDICT-1's published effect, the reviewed value in
        # econ/intervention_effect.py (0% against 2.7%), replacing 0.95.
        #
        # qaly_gain 0.116 PER REACTION, derived from Table 1: 0.585 x 0.01/12
        # + 0.408 x 0.04/12 + 0.007 x (0.18/12 + 16.23), the monthly
        # decrements for one month plus, for the 0.7% that are fatal, the
        # 16.23 discounted QALYs the abacavir cohort is projected to have.
        # It replaces 0.123, derived by another route from the same paper --
        # 0.04 quality-adjusted months per person tested / 12 / PREDICT-1's
        # 0.027 averted confirmed reactions -- which credits every QALY the
        # strategy gains, unconfirmed reactions included, to the confirmed
        # ones. That route and the paper's own ICER bound the figure at
        # 0.111-0.123; 0.116 lies inside it and is the per-event quantity
        # this row needs, so the three tables now carry one number. (0.50,
        # before either, had no source.)
        #
        # THE ESTIMAND. This value is conditional on an ADR actually being
        # averted; the paper's is marginal per person tested. `_pgx_findings`
        # emits this row only when `_is_actionable_pgx` passes, so every
        # figure downstream is conditional on THIS PERSON BEING A CARRIER. Per
        # person tested it would carry a further factor of the 6% carrier
        # frequency.
        "src": "Schackman et al. (2008) AIDS 22(15):2025-33, PMID:18784465 — "
               "$36,700/QALY vs no testing; cost-effective CONDITIONALLY, not "
               "cost-saving. p_adr, adr_cost and qaly_gain from its Table 1 "
               "(qaly_gain 0.116 per averted reaction, derived; see note); "
               "effect from PREDICT-1, Mallal S et al., N Engl J Med 2008, "
               "PMID:18256392.",
    },
}

# Phenotype keywords that make a PGx result *actionable* (i.e. it would
# change prescribing). Normal-function / indeterminate results are not
# counted as realized economic findings.
_ACTIONABLE_PGX_KEYWORDS = (
    "poor", "intermediate", "rapid", "ultrarapid", "decreased",
    "increased", "non-expressor", "high warfarin sensitivity",
    "positive", "deficien",
)


#: A GENE'S SECOND (AND LATER) DECISIONS, one curated row each, for a gene that informs more than one declared decision (`pgx_pathways.SECONDARY_DECISIONS`). `PGX_ECONOMICS` holds a gene's
#: first decision and is keyed by the gene, so it cannot hold two; `_pgx_findings` emits a row for each. CYP2D6's tricyclic row (lane B, B17): the figures of the tree are None on purpose, because
#: no source for this drug group's probability tree has been read (the opioid row's figures are the lumped row's, not re-sourced), and a row with a missing tree parameter is reported unvalued,
#: naming what is missing, never priced on a constant. `cost` is 0 because a gene's assay is charged once, on the gene's first row (`PGX_ECONOMICS`), not once per decision; `prevalence` and
#: `qaly_gain` are the lumped row's and are unused while the tree is empty.
PGX_EXTRA_DECISION_ROWS: dict[str, tuple[dict, ...]] = {
    "CYP2D6": ({
        "drug": "tricyclic antidepressants",
        "clinical_benefit": "Avoid tricyclic toxicity or non-response (dose change or an alternative drug)",
        "condition": "tricyclic_toxicity",
        "cost": 0, "p_rx": None, "p_adr": None, "rrr": None, "adr_cost": None,
        "prevalence": 0.30, "qaly_gain": 0.20,
        "src": "Hicks et al. (2017) Clin Pharmacol Ther — CPIC CYP2D6 and CYP2C19 and tricyclic antidepressants, 2016 update (PMID 27997040; the 2013 guideline, PMID 23486447, is superseded). "
               "No probability tree is sourced for this drug group",
    },),
}


# ─── Polygenic / lifestyle intervention economics (recurring cost) ─────────
# Keyed by the PRS panel name in prs_summary (and APOE handled separately).
# Cost here is an *annual* program cost; outcome_value is the averted
# event's value. Triggered when the polygenic tier is Elevated or High.
PRS_ECONOMICS: dict[str, dict] = {
    "Coronary Artery Disease": {
        "finding": "Elevated coronary-artery-disease polygenic risk",
        "clinical_benefit": "Intensive lipid management (statin) to prevent MI",
        "intervention": "Intensive statin therapy + lipid monitoring",
        "cost": 500, "outcome_value": 250_000,
        "prevalence": 0.20, "qaly_gain": 1.50, "recurring": True,
        "src": "Mujwara et al. (2022) J Am Heart Assoc — CAD-PRS as a risk enhancer (CEA); Mega et al. (2015) Lancet — statin benefit by genetic risk",
    },
    "Type 2 Diabetes": {
        "finding": "Elevated type-2-diabetes polygenic risk",
        "clinical_benefit": "Prevent / delay T2D onset",
        "intervention": "CGM + lifestyle coaching",
        "cost": 3_600, "outcome_value": 50_000,
        "prevalence": 0.20, "qaly_gain": 0.80, "recurring": True,
        "src": "Knowler (2002) NEJM — DPP; Khera (2016) NEJM — PRS × lifestyle",
    },
    "BMI / Obesity Tendency": {
        "finding": "Elevated obesity-tendency polygenic risk",
        "clinical_benefit": "Prevent obesity-driven T2D via structured program",
        "intervention": "Structured weight-management program",
        "cost": 1_200, "outcome_value": 30_000,
        "prevalence": 0.20, "qaly_gain": 0.40, "recurring": True,
        "src": "Locke et al. (2015) Nature — BMI GWAS; NICE CG189 weight management",
    },
    "Breast Cancer": {
        "finding": "Elevated breast-cancer polygenic risk",
        "clinical_benefit": "Risk-stratified screening (annual MRI + mammography)",
        "intervention": "Enhanced breast screening program",
        "cost": 1_200, "outcome_value": 120_000,
        "prevalence": 0.12, "qaly_gain": 1.80, "recurring": True,
        "src": "Pashayan et al. (2018) JAMA Oncol — PRS-stratified screening CEA",
    },
    "Prostate Cancer": {
        "finding": "Elevated prostate-cancer polygenic risk",
        "clinical_benefit": "Risk-stratified PSA screening (earlier, more frequent)",
        "intervention": "Annual PSA + MRI surveillance",
        "cost": 800, "outcome_value": 80_000,
        "prevalence": 0.12, "qaly_gain": 1.20, "recurring": True,
        "src": "Callender et al. (2019) PLoS Med — PRS-informed PSA screening",
    },
    "Alzheimer's Disease": {
        "finding": "Elevated late-onset Alzheimer's polygenic risk",
        "clinical_benefit": "Intensive vascular risk management + cognitive reserve building",
        "intervention": "Multi-domain dementia prevention (FINGER-style)",
        "cost": 2_400, "outcome_value": 200_000,
        "prevalence": 0.15, "qaly_gain": 2.00, "recurring": True,
        "src": "Ngandu et al. (2015) Lancet — FINGER trial; Livingston (2020) Lancet — dementia prevention",
    },
    "Atrial Fibrillation": {
        "finding": "Elevated atrial-fibrillation polygenic risk",
        "clinical_benefit": "Proactive rhythm monitoring + stroke prevention",
        "intervention": "Annual ECG + pulse oximetry + anticoagulation if detected",
        "cost": 600, "outcome_value": 150_000,
        "prevalence": 0.08, "qaly_gain": 1.50, "recurring": True,
        "src": "Lubitz et al. (2017) Circ — PRS for AF; Hart (2007) Ann Intern Med — anticoagulation NNT",
    },
}

# ─── Expanded PGS Catalog economics (conditions beyond the core PRS panels) ──
# These map to conditions scored by pgs_catalog.py that are NOT already in
# PRS_ECONOMICS. Keyed by the condition LABEL, while analyze_expanded_pgs
# keys its panels by SLUG, so no production result matches today; every
# row is refused by the VOI polygenic policy regardless (see
# _expanded_pgs_findings).
EXPANDED_PGS_ECONOMICS: dict[str, dict] = {
    "Hypertension / Systolic BP": {
        "finding": "Elevated hypertension polygenic risk",
        "clinical_benefit": "Early antihypertensive therapy + lifestyle modification",
        "intervention": "Home BP monitoring + medication titration",
        "cost": 400, "outcome_value": 60_000,
        "prevalence": 0.30, "qaly_gain": 0.80, "recurring": True,
        "src": "Sun et al. (2021) JAMA Cardiol — PRS × BP treatment benefit",
    },
    "Ischemic Stroke": {
        "finding": "Elevated ischemic-stroke polygenic risk",
        "clinical_benefit": "Aggressive vascular risk-factor management",
        "intervention": "Antiplatelet + statin intensification + BP control",
        "cost": 600, "outcome_value": 180_000,
        "prevalence": 0.06, "qaly_gain": 2.00, "recurring": True,
        "src": "Abraham et al. (2019) Stroke — PRS for ischemic stroke",
    },
    "Chronic Kidney Disease": {
        "finding": "Elevated chronic-kidney-disease polygenic risk",
        "clinical_benefit": "Early nephroprotection (SGLT2i / ACEi) + monitoring",
        "intervention": "Annual eGFR + uACR screening + SGLT2 inhibitor if indicated",
        "cost": 1_800, "outcome_value": 100_000,
        "prevalence": 0.10, "qaly_gain": 1.20, "recurring": True,
        "src": "Wuttke et al. (2019) Nat Commun — CKD GWAS; Heerspink (2020) NEJM — SGLT2i",
    },
    "Major Depressive Disorder": {
        "finding": "Elevated major-depression polygenic risk",
        "clinical_benefit": "Proactive mental health screening + early CBT referral",
        "intervention": "Annual PHQ-9 screening + accessible therapy",
        "cost": 1_500, "outcome_value": 35_000,
        "prevalence": 0.15, "qaly_gain": 0.60, "recurring": True,
        "src": "Howard et al. (2019) Nat Neurosci — MDD GWAS; Chisholm (2016) Lancet Psych — CBT CEA",
    },
    "Inflammatory Bowel Disease": {
        "finding": "Elevated inflammatory-bowel-disease polygenic risk",
        "clinical_benefit": "Early gastroenterology referral + fecal calprotectin monitoring",
        "intervention": "Annual calprotectin + symptom surveillance",
        "cost": 500, "outcome_value": 45_000,
        "prevalence": 0.02, "qaly_gain": 0.80, "recurring": True,
        "src": "de Lange et al. (2017) Nat Genet — IBD GWAS; van der Valk (2016) IBD — IBD cost burden",
    },
    "Asthma": {
        "finding": "Elevated asthma polygenic risk",
        "clinical_benefit": "Environmental trigger reduction + early controller therapy",
        "intervention": "Allergen avoidance counseling + ICS if symptomatic",
        "cost": 600, "outcome_value": 25_000,
        "prevalence": 0.08, "qaly_gain": 0.40, "recurring": True,
        "src": "Demenais et al. (2018) Nat Genet — asthma GWAS; GINA 2023 guidelines",
    },
    "Rheumatoid Arthritis": {
        "finding": "Elevated rheumatoid-arthritis polygenic risk",
        "clinical_benefit": "Early rheumatology referral if joint symptoms emerge",
        "intervention": "Awareness + annual anti-CCP if symptomatic",
        "cost": 300, "outcome_value": 40_000,
        "prevalence": 0.02, "qaly_gain": 0.60, "recurring": True,
        "src": "Okada et al. (2014) Nature — RA GWAS; Finckh (2006) Arthritis Rheum — early DMARD CEA",
    },
}

# ─── HLA drug-hypersensitivity economics ────────────────────────────────────
# Keyed by allele name as it appears in hla_result["carrier_alleles"].
#
# ACTIONABLE, AND NOT VALUED. These rows used to book 45,000 / 35,000 /
# 60,000 USD and 0.40 / 0.35 / 0.50 QALY to every carrier. The figure was
# unconditional: nothing multiplied it by the probability the drug is ever
# started or by the carrier's reaction risk once it is. None of the three
# citations states it (source audit 2026-09-23, validation/hla_source_audit.md):
#
#   B*58:01  The cited "Stamp 2016 Intern Med J CEA" does not exist; Stamp &
#            Barclay 2018 (PMID 29272508) is a narrative review. The US
#            analysis, Jutkowitz 2017 (PMID 27916277), is per patient
#            initiating allopurinol and stratified by ancestry: cost-effective
#            for Asian and African American patients, not for White or
#            Hispanic patients.
#   A*31:01  Plumpton 2015 (PMID 26046144) is a UK ICER per patient tested,
#            GBP 12,808/QALY, driven by the alternative drug's efficacy.
#   B*15:02  The cited "Chen 2011 Pharmacogenomics CEA" does not exist. Chen
#            2011 (NEJM, PMID 21428768) is a Taiwanese screening cohort with
#            no costs. The US analysis, Choi 2019 (PMID 31158306), is per
#            patient screened, Asian ancestry only.
#
# The magnitudes are consistent with the consequences of one SJS/TEN event
# booked as though every carrier has one; Jutkowitz models SJS/TEN at 1/3,846
# to 1/336 per allopurinol initiator. That reading is an inference, since no
# source for the old figures could be found.
#
# THE FIX IS THE MODEL, NOT A SMALLER NUMBER. A per-carrier value is
#   P(drug started) x P(reaction | carrier, started) x (event cost + WTP x
#   QALY loss) x effect of avoiding the drug - incremental cost of the
#   alternative, within a declared ancestry stratum.
# `None` is the value, not 0, wherever those inputs are not sourced: the action
# is real and its worth is unknown. The clinical guidance is unchanged and still
# reported. HLA-B*57:01 is not here: it is priced through PGX_ECONOMICS'
# probability tree.
#
# B*58:01 NOW HAS ITS INPUTS, BEHIND THE STRATUM GATE (lane B, B13).
# `_hla_findings` receives the person's ancestry, and a carrier whose observed
# ancestry names one of Jutkowitz's three groups is valued from that group's
# published Table 1 and Table 2 (econ/pathways/pgx/hla_b5801_strata.py), times
# the engine's own chance of starting urate-lowering therapy. A carrier whose
# ancestry is missing, defaulted, ambiguous or outside those groups stays
# unvalued and the row says which. The table entry below keeps no value of its
# own: a value here would be charged to every genome again. No stratified US
# analysis supplies A*31:01 or B*15:02, so those two rows are unchanged.
_HLA_TREE_INPUTS = (
    "probability the drug is started over the horizon",
    "reaction risk in a carrier who starts the drug, by ancestry",
    "reaction event cost in USD with a price year",
    "QALY loss per reaction event",
    "incremental cost of the alternative drug",
    "the person's ancestry stratum, which _hla_findings does not receive",
)
#: What B*58:01 lacks when no stratum applies: every other input is sourced (`hla_b5801_strata`), so the stratum is the one thing missing.
_B5801_MISSING = ("the person's ancestry stratum: an observed ancestry that names one of the groups Jutkowitz modeled",)

HLA_ECONOMICS: dict[str, dict] = {
    "HLA-B*58:01": {
        "finding": "HLA-B*58:01 carrier — allopurinol hypersensitivity risk",
        "clinical_benefit": "Avoid allopurinol SJS/TEN (use febuxostat instead)",
        "drug": "allopurinol",
        "cost": None, "outcome_value": None, "qaly_gain": None,
        "prevalence": 0.05,
        "valuation_state": "actionable_but_unvalued",
        "action_basis": "CPIC Level A: avoid allopurinol in carriers",
        "missing_parameters": _B5801_MISSING,
        # Valued only inside a published ancestry stratum, per person at emission (`_hla_findings`); never from this table.
        "stratified_by": "ancestry",
        "evidence": ("allopurinol_jutkowitz", "allopurinol_park"),
        "src": "No per-carrier value is published; it is derived inside each ancestry stratum "
               "(econ/pathways/pgx/hla_b5801_strata.py). US CEA per patient "
               "initiating allopurinol, stratified by ancestry: Jutkowitz "
               "2017, PMID:27916277. Korean cost-consequence: Park 2015, "
               "PMID:25047754. The previously cited Stamp 2016 CEA does not "
               "exist (PMID:29272508 is a review). CPIC Level A",
    },
    "HLA-A*31:01": {
        "finding": "HLA-A*31:01 carrier — carbamazepine hypersensitivity risk",
        "clinical_benefit": "Avoid carbamazepine DRESS/SJS (use alternative anticonvulsant)",
        "drug": "carbamazepine",
        "cost": None, "outcome_value": None, "qaly_gain": None,
        "prevalence": 0.04,
        "valuation_state": "actionable_but_unvalued",
        "action_basis": "CPIC Level A: avoid carbamazepine in "
                        "carbamazepine-naive carriers",
        "missing_parameters": _HLA_TREE_INPUTS,
        "evidence": ("carbamazepine_plumpton",),
        "src": "No per-carrier value is published. UK ICER per patient "
               "tested, GBP 12,808/QALY: Plumpton 2015, PMID:26046144. "
               "CPIC Level A",
    },
    "HLA-B*15:02": {
        "finding": "HLA-B*15:02 carrier — carbamazepine/phenytoin SJS/TEN risk",
        "clinical_benefit": "Avoid aromatic anticonvulsants (SJS/TEN risk >1000×)",
        "drug": "carbamazepine/phenytoin",
        "cost": None, "outcome_value": None, "qaly_gain": None,
        "prevalence": 0.01,
        "valuation_state": "actionable_but_unvalued",
        "action_basis": "CPIC Level A and FDA boxed warning: avoid "
                        "carbamazepine in carriers",
        "missing_parameters": _HLA_TREE_INPUTS,
        "evidence": ("carbamazepine_b1502_choi",),
        "src": "No per-carrier value is published. US ICER per patient "
               "screened, Asian ancestry only: Choi 2019, PMID:31158306. "
               "The previously cited Chen 2011 CEA does not exist "
               "(PMID:21428768 is a screening cohort without costs). "
               "FDA boxed warning",
    },
}


# ─── Carrier-screening economics (per condition affected/carrier) ────────────
#
# FIELD CONTRACTS. Stated because a field name is not a contract, and this
# codebase has now been bitten by that three times: `qaly_gain` meant different
# things to two consumers and neither was documented; `prevalence` was read as
# though it were `p_event`; and the two fields below were read as though they
# answered "how likely is this person to develop the condition".
#
#   prev_carrier    — fraction of a GENERAL POPULATION carrying one copy.
#                     A population frequency for payer scaling. NOT
#                     P(condition | carrier), and not usable as `p_event`,
#                     which is this individual's penetrance given that they
#                     have already been found to carry the variant. For an
#                     identified carrier the population rate is the wrong
#                     question entirely: they are not a random draw.
#   prev_affected   — fraction of a general population who are homozygous
#                     affected. Also a population frequency, and likewise not
#                     a penetrance.
#   qaly_affected   — QALYs lost per affected case. A per-case decrement; the
#                     consumer applies probability and effectiveness.
#   qaly_carrier    — as above for a heterozygous carrier.
#   cost_*          — one-time cost of the action named in clinical_benefit_*.
#   outcome_*       — lifetime value of the averted outcome for ONE affected
#                     person. The consumer applies penetrance, not this table.
#
# There is deliberately no penetrance column: no condition-specific
# P(condition | carrier) is available for these entries, so findings from this
# table record `penetrance_basis="model_default_no_condition_specific_estimate"`
# rather than borrowing one of the frequencies above and calling it penetrance.
CARRIER_ECONOMICS: dict[str, dict] = {
    "Hereditary Hemochromatosis (HH, type 1)": {
        "finding_affected": "HFE C282Y homozygous — hemochromatosis monitoring",
        "finding_carrier": "HFE C282Y carrier — reproductive awareness",
        "clinical_benefit_affected": "Early phlebotomy prevents organ damage",
        "clinical_benefit_carrier": "Partner testing for reproductive risk assessment",
        "cost_affected": 200, "outcome_affected": 60_000, "qaly_affected": 1.50,
        "cost_carrier": 100, "outcome_carrier": 2_000, "qaly_carrier": 0.10,
        "prev_affected": 0.005, "prev_carrier": 0.10,
        "src": "Adams et al. (2005) NEJM — hemochromatosis screening; phlebotomy is curative",
    },
    "Venous Thromboembolism (VTE) Susceptibility": {
        "finding_affected": "Factor V Leiden / Prothrombin homozygous — VTE prevention",
        "finding_carrier": "Factor V Leiden / Prothrombin carrier — situational anticoagulation",
        "clinical_benefit_affected": "Avoid estrogen-containing contraceptives; prophylactic anticoagulation perioperatively",
        "clinical_benefit_carrier": "Awareness for high-risk situations (surgery, pregnancy, long flights)",
        "cost_affected": 300, "outcome_affected": 35_000, "qaly_affected": 0.80,
        "cost_carrier": 100, "outcome_carrier": 10_000, "qaly_carrier": 0.30,
        "prev_affected": 0.002, "prev_carrier": 0.05,
        "src": "Cohn et al. (2013) J Thromb Hemost — FVL screening; Rosendaal (2005) Lancet",
    },
    "Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility": {
        "finding_affected": "CHEK2 I157T homozygous — enhanced cancer surveillance",
        "finding_carrier": "CHEK2 I157T carrier — moderate cancer risk awareness",
        "clinical_benefit_affected": "Enhanced screening (mammography, colonoscopy)",
        "clinical_benefit_carrier": "Risk-aware screening schedule",
        "cost_affected": 800, "outcome_affected": 80_000, "qaly_affected": 1.20,
        "cost_carrier": 200, "outcome_carrier": 15_000, "qaly_carrier": 0.30,
        "prev_affected": 0.001, "prev_carrier": 0.05,
        "src": "Cybulski et al. (2011) J Clin Oncol — CHEK2 I157T cancer risks",
    },
    "Cystic Fibrosis": {
        "finding_affected": "CFTR homozygous/compound het — CF management",
        "finding_carrier": "CFTR carrier — reproductive genetic counseling",
        "clinical_benefit_affected": "Early modulator therapy (Trikafta)",
        "clinical_benefit_carrier": "Partner screening to assess 25% offspring risk",
        "cost_affected": 5_000, "outcome_affected": 300_000, "qaly_affected": 5.00,
        "cost_carrier": 250, "outcome_carrier": 5_000, "qaly_carrier": 0.15,
        "prev_affected": 0.0004, "prev_carrier": 0.04,
        "src": "Middleton et al. (2019) NEJM — Trikafta; ACOG — carrier screening CEA",
    },
    "Celiac Disease Susceptibility": {
        "finding_affected": "HLA-DQ2/DQ8 positive — celiac awareness",
        "finding_carrier": "HLA-DQ2/DQ8 carrier — celiac rule-out capability",
        "clinical_benefit_affected": "tTG-IgA testing if GI symptoms; early gluten-free diet",
        "clinical_benefit_carrier": "Negative DQ2/DQ8 rules out celiac",
        "cost_affected": 200, "outcome_affected": 15_000, "qaly_affected": 0.50,
        "cost_carrier": 50, "outcome_carrier": 3_000, "qaly_carrier": 0.10,
        "prev_affected": 0.01, "prev_carrier": 0.30,
        "src": "Green et al. (2015) Ann Intern Med — celiac screening; NICE NG20",
    },
    "Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')": {
        "finding_affected": "PTPN22 R620W — broad autoimmunity awareness",
        "finding_carrier": "PTPN22 R620W carrier — autoimmune screening awareness",
        "clinical_benefit_affected": "Anti-inflammatory lifestyle; thyroid + autoimmune panel monitoring",
        "clinical_benefit_carrier": "Awareness for autoimmune symptom clusters",
        "cost_affected": 400, "outcome_affected": 25_000, "qaly_affected": 0.60,
        "cost_carrier": 100, "outcome_carrier": 5_000, "qaly_carrier": 0.10,
        "prev_affected": 0.005, "prev_carrier": 0.08,
        "src": "Bottini et al. (2004) Nat Genet — PTPN22; general autoimmune CEA literature",
    },
}

# ─── Compound-interaction economics ──────────────────────────────────────────
#: Why no MTHFR genotype carries a value. Both rows booked a flat per-carrier
#: offset ($20,000 / 0.40 QALY and $8,000 / 0.15 QALY) on a citation that is
#: the guideline recommending AGAINST the test: $67.3M and 2,243 QALYs (677TT)
#: or $21.5M and 673 QALYs (1298CC) of the 100,000-member cohort projection.
#: The figures stay in the table, and beside the refusal on the row.
_MTHFR_NOT_VALUED = (
    "Reported without a dollar figure. The governing guideline recommends "
    "against ordering this test: the ACMG practice guideline (Hickey et al. "
    "2013, Genet Med, PMID 23288205) finds that MTHFR polymorphism testing "
    "has minimal clinical utility and should not be ordered as part of a "
    "routine thrombophilia evaluation, and randomized homocysteine lowering "
    "did not reduce myocardial infarction (Cochrane 2017, PMID 28816346: relative "
    "risk 1.02, 95 percent confidence interval 0.95 to 1.10). No cited source evaluates an action taken "
    "because of this genotype, so there is no value to book. The genotype "
    "and its interpretation are still reported.")

INTERACTION_ECONOMICS: dict[str, dict] = {
    "MTHFR C677T Homozygous (T/T)": {
        "finding": "MTHFR 677TT — methylfolate supplementation",
        "clinical_benefit": "Prevent hyperhomocysteinemia-driven cardiovascular / fertility risk",
        "cost": 300, "outcome_value": 20_000,
        "prevalence": 0.10, "qaly_gain": 0.40,
        "src": ("SOURCE-GENRE MISMATCH. Hickey et al. (2013) is in Genet Med, "
                "PMID 23288205, not J Inherit Metab Dis: the ACMG practice "
                "guideline 'lack of evidence for MTHFR polymorphism testing'. "
                "Klerk et al. (2002) JAMA, PMID 12387655, is a case-control "
                "meta-analysis of the 677TT genotype and coronary heart "
                "disease (OR 1.16, 95% CI 1.05-1.28; North America 0.87, "
                "0.73-1.05). Neither evaluates methylfolate, so neither can "
                "carry an outcome value or a QALY gain."),
        "not_valued_reason": _MTHFR_NOT_VALUED,
    },
    "MTHFR A1298C Homozygous (C/C)": {
        "finding": "MTHFR 1298CC — methylation support",
        "clinical_benefit": "BH4 pathway support; neurotransmitter synthesis optimization",
        "cost": 200, "outcome_value": 8_000,
        "prevalence": 0.08, "qaly_gain": 0.15,
        "src": ("SOURCE-GENRE MISMATCH. Weisberg et al. (2001) is in "
                "Atherosclerosis, PMID 11395038, not Mol Genet Metab (that "
                "paper is 1998, PMID 9719624). It measures enzyme activity in "
                "vitro and plasma homocysteine in 198 people, evaluates no "
                "intervention and reports no clinical outcome, cost or QALY, "
                "so it cannot carry an outcome value or a QALY gain."),
        "not_valued_reason": _MTHFR_NOT_VALUED,
    },
    "HFE C282Y Homozygous — Classical Hemochromatosis Risk": {
        "finding": "HFE C282Y/C282Y — hemochromatosis iron monitoring",
        "clinical_benefit": "Prevent iron-overload organ damage via therapeutic phlebotomy",
        "cost": 200, "outcome_value": 60_000,
        "prevalence": 0.005, "qaly_gain": 1.50,
        "src": "Adams et al. (2005) NEJM; Allen et al. (2008) NEJM — C282Y penetrance",
    },
}

# APOE ε4 carriers — high CAD/AD risk; same statin-style intervention as the
# CAD PRS path but driven by genotype. Kept separate so it can fire even
# when no CAD PRS panel is present.
APOE_E4_ECONOMICS = {
    "finding": "APOE ε4 carrier (elevated cardiovascular / Alzheimer's risk)",
    "clinical_benefit": "Intensive cardiovascular risk reduction (statin) to prevent MI",
    "intervention": "Intensive statin therapy + lipid monitoring",
    "cost": 500, "outcome_value": 250_000,
    "prevalence": 0.25, "qaly_gain": 1.50, "recurring": True,
    # A14 (2026-11-23): this table is FLAT (one entry's fields written directly), and the provenance audit skipped such tables, so
    # these four figures were in no count and carried no attribution. They are counted now, field by field, and none is credited.
    "src": ("NO SOURCE FOR THESE FIGURES. cost, outcome_value and qaly_gain are copied from the coronary artery disease row of "
            "PRS_ECONOMICS (the same statin intervention), whose citations, as that row gives them (Mujwara 2022, J Am Heart Assoc; "
            "Mega 2015, Lancet), concern polygenic risk and not APOE; prevalence 0.25 is the share carrying one or more epsilon-4 "
            "alleles, with no citation recorded."),
}

# Optional exercise / longevity inputs (only used if the caller supplies
# them in `findings`). Kept here so the economic assumptions live together.
VO2MAX_ECONOMICS = {
    "finding": "Low cardiorespiratory fitness (VO2max) capacity",
    "clinical_benefit": "Structured training to raise VO2max (all-cause mortality)",
    "intervention": "Supervised aerobic training program",
    "cost": 2_000, "outcome_value": 40_000,
    "prevalence": 0.30, "qaly_gain": 0.50, "recurring": True,
    # A14 (2026-11-23): flat table, counted field by field now, and none of its figures is credited a source (see APOE_E4_ECONOMICS).
    "src": ("NO SOURCE FOR THESE FIGURES. cost 2,000, outcome_value 40,000, prevalence 0.30 and qaly_gain 0.50 are round numbers "
            "with no citation recorded anywhere in the repository; the entry is used only when a caller supplies a low VO2max tier."),
}
# LONGEVITY_VALUE_PER_PERCENTILE was removed in the 2026-08-22 provenance pass.
# It priced a percentile of a composite longevity score at a flat $10,000 with
# no source, and because the composite re-aggregates variants valued elsewhere
# in this module, every dollar it produced was also a double count. The
# longevity signal is still reported; see _exercise_longevity_findings.


# ─── Addiction genetics economics (keyed by substance category) ────────────
ADDICTION_ECONOMICS: dict[str, dict] = {
    "Alcohol": {
        "finding": "Alcohol-metabolism susceptibility variant",
        "clinical_benefit": "Personalized AUD risk awareness + naltrexone/acamprosate matching",
        "cost": 200, "outcome_value": 25_000,
        "prevalence": 0.10, "qaly_gain": 0.80,
        "src": "Kranzler & Soyka (2018) JAMA — pharmacogenomics of AUD treatment",
    },
    "Opioid": {
        "finding": "Opioid-response pharmacogenomic variant",
        "clinical_benefit": "OPRM1-guided opioid dosing + naltrexone response prediction",
        "cost": 200, "outcome_value": 40_000,
        "prevalence": 0.05, "qaly_gain": 1.20,
        "src": "Crist et al. (2018) Mol Psychiatry — OPRM1 mu-opioid receptor PGx",
    },
    "Nicotine": {
        "finding": "Nicotine-dependence susceptibility variant",
        "clinical_benefit": "CHRNA5-guided smoking cessation (varenicline dosing)",
        "cost": 500, "outcome_value": 35_000,
        "prevalence": 0.15, "qaly_gain": 1.50,
        "src": "Chen et al. (2012) Am J Psychiatry — CHRNA5 × cessation pharmacotherapy",
    },
    "Cannabis": {
        "finding": "Cannabis-sensitivity variant (CNR1/FAAH)",
        "clinical_benefit": "Endocannabinoid system awareness for pain management",
        "cost": 100, "outcome_value": 5_000,
        "prevalence": 0.10, "qaly_gain": 0.10,
        "src": "Hindocha et al. (2019) Transl Psychiatry — FAAH rs324420",
    },
    "Stress": {
        "finding": "Stress-axis variant (CRHR1/FKBP5)",
        "clinical_benefit": "Trauma-informed care + HPA-axis-targeted therapy selection",
        "cost": 200, "outcome_value": 12_000,
        "prevalence": 0.12, "qaly_gain": 0.40,
        "src": "Binder et al. (2008) JAMA Psych — FKBP5 × PTSD treatment response",
    },
}

# ─── Metal/oxidative stress economics (keyed by gene) ──────────────────────
METAL_OXIDATIVE_ECONOMICS: dict[str, dict] = {
    "G6PD": {
        "finding": "G6PD deficiency — oxidative drug avoidance",
        "clinical_benefit": "Avoid primaquine/dapsone/rasburicase hemolytic crisis",
        "cost": 150, "outcome_value": 20_000,
        "prevalence": 0.05, "qaly_gain": 0.40,
        "src": "WHO G6PD testing guideline (2018); CPIC rasburicase",
    },
    "LRRK2": {
        "finding": "LRRK2 G2019S carrier — Parkinson's early intervention",
        "clinical_benefit": "Prodromal PD monitoring + neuroprotective trial eligibility",
        "cost": 500, "outcome_value": 100_000,
        "prevalence": 0.01, "qaly_gain": 2.00,
        "src": "Healy et al. (2008) Lancet Neurol — LRRK2 penetrance + PD trials",
    },
    # ATP7B DELIBERATELY ABSENT. The metal panel's ATP7B signal is rs1061472
    # (K832R), and the module that emits it says so in as many words: "It is
    # NOT the Wilson's disease diagnostic variant (H1069Q) — this SNP only
    # flags minor variation in copper handling", with the action "No action
    # from this SNP alone."
    #
    # This table used to price exactly that signal as "Wilson's disease copper
    # monitoring", with serum ceruloplasmin plus early chelation as the
    # benefit, a $50,000 averted outcome, 1.50 QALYs and a 0.003 prevalence —
    # Wilson's disease epidemiology and a Wilson's disease intervention,
    # attached to a common polymorphism the same repository describes as
    # research-grade and not actionable. On a real genome that produced a
    # $532 expected net benefit for a finding whose own module recommends
    # doing nothing.
    #
    # An economic value is the value of ACTING. Where there is no action there
    # is no value, so this gene is left out of the table rather than given a
    # smaller number. A genuinely pathogenic ATP7B genotype (H1069Q homozygous
    # or compound heterozygous) is a ClinVar-asserted finding and reaches the
    # economics through the clinical-variant path, which is where a real
    # Wilson's disease intervention belongs.
}

# ─── Mendelian randomization outcome costs (maps MR outcome → healthcare cost) ─
def _pm_usd(x: float, year: int) -> float:
    """A US dollar figure of `year` restated to the report's year by the one shared medical-care index."""
    from econ.parameters import currency as _cur
    return float(_cur.usd(x, year))


def _cost_factor(year: int) -> float:
    """The CPI-U medical-care factor from a price year's dollars to the report's year (the one shared index)."""
    from econ.parameters import currency as _cur
    return float(_cur.usd(1.0, year))


def _pm_cost_factor_2019() -> float:
    """The factor from 2019 dollars to the report's year."""
    return _cost_factor(2019)


MR_OUTCOME_COSTS: dict[str, dict] = {
    "CAD": {"cost": 85_000, "qaly_loss": 1.50, "baseline_10yr": 0.10,
            "src": "Heidenreich (2011) Circulation"},
    "T2D": {"cost": 85_000, "qaly_loss": 2.00, "baseline_10yr": 0.15,
            "src": "ADA (2018) Diabetes Care"},
    "Stroke": {"cost": 100_000, "qaly_loss": 2.50, "baseline_10yr": 0.05,
               "src": "Xu et al. (2019) JAHA"},
    "AD": {"cost": 200_000, "qaly_loss": 3.00, "baseline_10yr": 0.12,
           "src": "Hurd et al. (2013) NEJM"},
    "CKD": {"cost": 100_000, "qaly_loss": 1.20, "baseline_10yr": 0.10,
            "src": "Honeycutt et al. (2013) JASN"},
    "Breast Cancer": {"cost": 120_000, "qaly_loss": 1.80, "baseline_10yr": 0.12,
                      "src": "Blumen et al. (2016) JNCCN"},
    "Prostate Cancer": {"cost": 80_000, "qaly_loss": 1.20, "baseline_10yr": 0.12,
                        "src": "Mariotto et al. (2011) JNCI"},
    "Atrial Fibrillation": {"cost": 50_000, "qaly_loss": 1.00, "baseline_10yr": 0.08,
                            "src": "Kim et al. (2011) Circ Cardiovasc Qual"},
    # RC2 (2026-12-01): a cost-of-illness row for multiple sclerosis, ESTIMATED. Cost: $65,612 excess direct medical cost per person-year
    # (Bebo 2022, Neurology, PMID 35418457, 2019 dollars) over an assumed 30 years at 3% (annuity 19.60), restated to 2026 dollars. QALY loss:
    # Orme 2007 (Value Health, PMID 17261116) mean EDSS utility 0.491 against 0.870 at EDSS 0, over the same 30 discounted years; the
    # 7 life-years lost (Lunde 2017, PMID 28365589) are not counted. Baseline: the UK lifetime risk from birth, 5.3 per 1,000 in women and 2.3
    # per 1,000 in men (Alonso 2007, PMID 17896096), averaged to 0.0038, a US figure not being found: an upper bound for ten years.
    "MS": {"cost": round(65_612 * 19.60 * _pm_cost_factor_2019()), "qaly_loss": round((0.870 - 0.491) * 19.60, 2), "baseline_10yr": 0.0038,
           "src": "Bebo (2022) Neurology PMID 35418457; Orme (2007) Value Health PMID 17261116; Alonso (2007) J Neurol PMID 17896096 "
                  "(ESTIMATED: 30 years assumed; UK baseline; the 7 life-years lost are not counted)"},
    # M-22 (2026-12-03): a cost-of-illness row for esophageal and upper-GI cancers, ESTIMATED. Cost: the mean monthly cost by phase of care in SEER-Medicare
    # (Tramontano 2019, Cancer Medicine, PMID 31347306, 2018 dollars): staging $8,953 for one month, initial $7,731 a month, terminal $18,150 a month over the
    # six-month terminal phase the abstract states; the initial phase is ASSUMED to last six months (its length is not in the abstract), so the cost is
    # 8,953 + 6 x 7,731 + 6 x 18,150, restated to the report's year; stomach cancer is priced with the esophageal figure. Baseline: SEER lifetime risk
    # 0.5% (esophagus) + 0.8% (stomach), 2018-2021 data, https://seer.cancer.gov/statfacts/html/esoph.html and .../stomach.html, taken as the ten-year
    # figure: an upper bound. QALY loss: no US per-case figure was found, so 5.0 QALYs is a labeled default (the disease is usually found late).
    "Esophageal & Upper-GI Cancers": {
        "cost": round((8_953 + 6 * 7_731 + 6 * 18_150) * _cost_factor(2018)),
        "qaly_loss": 5.0, "baseline_10yr": 0.013,
        "src": "Tramontano (2019) Cancer Medicine PMID 31347306; SEER Cancer Stat Facts (esophagus 0.5%, stomach 0.8%, 2018-2021) "
               "(ESTIMATED: initial phase assumed six months; stomach cancer priced as esophageal; lifetime risk used as the ten-year figure; "
               "QALY loss is a default, no US per-case figure found)"},
}

#: The MR outcomes this table can describe, by exact name. The lookup was a
#: two-way substring match, so the key "AD" matched "Cardiovascular Mortality
#: (in iron-overload range)" through "overl-OAD": fixing the status check
#: would have priced an iron-to-cardiovascular-mortality estimate with
#: Alzheimer's disease's $200,000 cost of illness ($14,400 and 0.22 QALY for a
#: C282Y homozygote; $58.1M across 100,000 members). The producer's own names
#: are mapped here; any other outcome has no cost row.
_MR_OUTCOME_KEY: dict[str, str] = {
    "Multiple Sclerosis": "MS",
    "Coronary Artery Disease": "CAD",
    "Type 2 Diabetes": "T2D",
    "Prostate Cancer Risk": "Prostate Cancer",
    "Esophageal & Upper-GI Cancers": "Esophageal & Upper-GI Cancers",
}


def _mr_outcome_costs(outcome: str) -> dict | None:
    """The MR_OUTCOME_COSTS row for one outcome, by exact name, or None."""
    return MR_OUTCOME_COSTS.get(_MR_OUTCOME_KEY.get(outcome, outcome))


#: Why no MR projection carries a value.
#: The status `risk.mendelian_randomization.analyze_mr` gives a computed estimate (decision D-043). Both MR paths
#: below compared with "computed", which the producer never emits, so no MR finding ever reached the economics (found
#: 2026-11-12); `tests/unit/test_mr_economics_status.py` pins this to the producer.
_MR_STATUS_COMPUTED = "ok"

_MR_NOT_VALUED = (
    "Reported without a dollar figure. A Mendelian-randomization estimate is "
    "a population-level causal effect of a lifelong exposure, and the module "
    "that produces it states that it is educational only and not a clinical "
    "decision tool. The figure it would carry is (relative risk - 1) x a "
    "10-year baseline risk x a cost of illness: an attributable burden, with "
    "no intervention, no effect size for changing the exposure and no "
    "comparator, so it cannot carry an outcome value or a QALY gain.")

#: Producer-level refusal for a flat-constant table no production result
#: reaches today (UNREACHABLE_FLAT_TABLES_WITHOUT_A_PRODUCER_GUARD,
#: 2026-10-21): `analyze_phewas` emits tiers ("High marker score") that match
#: neither its own headline filter ("Very high") nor this producer's
#: ("Very High", "High"). Installed before any tier fix reaches it, like the
#: expanded-PGS and Mendelian-randomization refusals: the day a label is
#: aligned, the figure arrives already refused. The text restates what the
#: module's own docstring and comment say. The urologic table is NOT given
#: this guard here: two dedup regression tests use that route, unrefused, as
#: their priced fixture (see the disposition).
_PHEWAS_NOT_VALUED = (
    "Reported without a dollar figure. A PheWAS-style score is, in its own "
    "module's words, a research-grade summary of GWAS effect sizes and not "
    "clinical; its panels explain at most about 6% of a trait and most under "
    "1%, and it names no intervention. The per-category figure here is a flat "
    "constant with no study of that decision behind it, so it cannot carry an "
    "outcome value or a QALY gain.")

# ─── Neurochemistry economics (keyed by gene) ─────────────────────────────
NEUROCHEMISTRY_ECONOMICS: dict[str, dict] = {
    "COMT": {
        "finding": "COMT Val158Met — psychiatric medication optimization",
        "clinical_benefit": "COMT-guided SSRI/SNRI selection (catecholamine clearance)",
        "cost": 200, "outcome_value": 15_000,
        "prevalence": 0.25, "qaly_gain": 0.30,
        # Both citations were source-genre mismatches. COMT appears as a
        # related gene in exactly three guideline annotations in this repo's
        # own cpic_data -- the two CPIC opioid ones and the DPWG
        # methylphenidate one -- and in zero antidepressant ones. All three
        # decline to recommend, so the honest citation is a refusal.
        "src": "SOURCE-GENRE MISMATCH. CPIC's antidepressant guideline "
               "makes no COMT recommendation -- its genes are CYP2D6, "
               "CYP2C19, CYP2B6, SLC6A4 and HTR2A -- so it cannot source "
               "COMT-guided SSRI/SNRI selection. Lachman (1996) "
               "Pharmacogenetics 6(3):243-50 (PMID 8807664) describes the "
               "Val158Met functional polymorphism and reports no clinical "
               "outcome, so it cannot source an outcome value or a QALY "
               "gain. Every guideline that has assessed rs4680 for a drug "
               "declined to act: CPIC opioids, level C, no recommendation "
               "(PMID 33387367); DPWG methylphenidate, 'no interaction was "
               "found' (PMID 36509836).",
    },
    "BDNF": {
        "finding": "BDNF Val66Met — antidepressant response prediction",
        "clinical_benefit": "Exercise-first + BDNF-aware therapy selection",
        "cost": 200, "outcome_value": 10_000,
        "prevalence": 0.20, "qaly_gain": 0.25,
        "src": "Niitsu et al. (2013) J Affect Disord — BDNF × antidepressant",
    },
    "DRD2": {
        "finding": "DRD2/ANKK1 Taq1A — reward-pathway variant",
        "clinical_benefit": "Dopamine-aware addiction treatment + antipsychotic response",
        "cost": 200, "outcome_value": 18_000,
        "prevalence": 0.15, "qaly_gain": 0.40,
        "src": "Blum et al. (2014) J Genet Syndr Gene Ther — DRD2 reward deficiency",
    },
    "OPRM1": {
        "finding": "OPRM1 A118G — opioid/naltrexone response",
        "clinical_benefit": "OPRM1-guided analgesic dosing + AUD treatment matching",
        "cost": 200, "outcome_value": 25_000,
        "prevalence": 0.12, "qaly_gain": 0.60,
        # The journal was wrong and the endpoint was the wrong kind. Both
        # halves of this pathway are refuted rather than merely unsourced,
        # which is a stronger statement and needs the sources that make it.
        "src": "MISATTRIBUTED + SOURCE-GENRE MISMATCH. Kranzler et al. "
               "(2013) is Addiction Biology 18(1):193-201 (PMID 22784013), "
               "not Neuropsychopharmacology; its outcome is nighttime "
               "drinks moderated by same-day desire to drink on daily "
               "diary -- a within-person behavioral measure, not a "
               "clinical event -- so it cannot source an outcome value or "
               "a QALY gain. On the pathway itself both halves are "
               "refuted, not merely unsourced: CPIC lists naltrexone among "
               "the drugs with no OPRM1 dosing recommendation, level C "
               "(PMID 33387367), and the 7-RCT moderation meta-analysis is "
               "null -- relapse to heavy drinking OR 0.92, 95% CI "
               "0.52-1.64 (PMID 31961981).",
    },
}

#: Curated rows in DIFFERENT tables that describe ONE clinical decision.
#:
#: MEASURED, NOT SUSPECTED. A prostate polygenic tier and a urologic
#: prostate-risk variant both book "PRS-augmented PSA + MRI surveillance",
#: from two tables, off the SAME study -- and a probe of the production
#: aggregator returned both rows: 1.2 + 1.0 = 2.2 QALY for one prostate.
#:
#: They never collided because neither declared a canonical benefit id, so
#: the dedup fell back to display strings -- "Elevated prostate-cancer
#: polygenic risk" against "HOXB13 - Prostate-risk variant - early
#: screening", which key on different words and both survive. The engine
#: already stamped both rows `legacy_display_string` with the reason "this
#: row cannot be shown not to double-book". It was right; what it lacked was
#: the id.
#:
#: What hid it: the two rows cited the same 2019 Callender study under two
#: DIFFERENT journal names, one of which does not exist. Two journals made
#: one study look like two, and a duplicate that cites a different source
#: reads as corroboration.
#:
#: DECLARED, NOT INFERRED, following `SECONDARY_BENEFIT_IDS`. No rule over
#: table keys finds this: "Prostate Cancer" and "BPH/Prostate" share no
#: token, and tables that DO share tokens are often genuinely distinct
#: decisions. A person has one prostate and one screening schedule for it.
SHARED_BENEFIT_IDS: dict[tuple[str, str], str] = {
    ("PRS_ECONOMICS", "Prostate Cancer"): "benefit:screening:prostate",
    ("UROLOGIC_ECONOMICS", "BPH/Prostate"): "benefit:screening:prostate",
}


# ─── Urologic/genitourinary economics (keyed by category) ─────────────────
#: AUDITED 2026-10-09 against docs/research/urologic/PREREGISTRATION.md section 8 ("existing curated economic rows attached to category-E findings are
#: audited against this rule"). Result: every row below prices a COMMON-VARIANT SUSCEPTIBILITY finding as if it identified a person who would benefit from an
#: intervention, with cost, prevalence and QALY figures that no study of that decision supplies, and the framework found no validated economic model for any
#: of them. The rows are NOT REACHABLE from the product: the keys here ("Kidney Stones") never match the panel's own category names ("Kidney Stones
#: (Nephrolithiasis)"), so `_urologic_findings` has never produced a record from a real genome. They stay because tests/unit/test_benefit_identity.py and
#: tests/unit/test_flat_constants_refused_at_producers.py feed them synthetic findings to pin the double-booking guard. tests/registry/test_urologic_registry_consistency.py::
#: test_no_panel_finding_reaches_the_urologic_economics_rows pins that no real panel finding can reach them; aligning a key would fail that test and force the gating decision (these figures stay off) to be made.
UROLOGIC_ECONOMICS: dict[str, dict] = {
    "BPH/Prostate": {
        "finding": "Prostate-risk variant — early screening",
        "clinical_benefit": "PRS-augmented PSA + MRI surveillance",
        "cost": 600, "outcome_value": 60_000,
        "prevalence": 0.12, "qaly_gain": 1.00,
        # CITATION REPAIR. This read "Callender et al. (2019) Ann Intern Med",
        # a paper that does not exist. Callender 2019 is PLoS Med only
        # (PMID:31860675) — and PRS_ECONOMICS["Prostate Cancer"] already cites
        # it. Two journal names made one study look like two, which is how the
        # same intervention came to be priced twice under different numbers
        # ($800/$80,000/1.20 there, $600/$60,000/1.00 here). The overlap is
        # named here rather than quietly resolved: both rows describe
        # PRS-augmented PSA + MRI surveillance for one prostate.
        "src": "Callender et al. (2019) PLoS Med — PRS-informed PSA screening "
               "(PMID:31860675). SHARED SOURCE with PRS_ECONOMICS['Prostate "
               "Cancer']; see shares_source_with.",
        "shares_source_with": "PRS_ECONOMICS['Prostate Cancer']",
    },
    "Kidney Stones": {
        "finding": "Kidney-stone susceptibility variant",
        "clinical_benefit": "Dietary calcium/oxalate optimization + hydration protocol",
        "cost": 200, "outcome_value": 15_000,
        "prevalence": 0.10, "qaly_gain": 0.20,
        "src": "Curhan et al. (2004) JASN — nephrolithiasis prevention",
    },
    "OAB/Bladder": {
        "finding": "Overactive-bladder susceptibility variant",
        "clinical_benefit": "Anticholinergic PGx + behavioral therapy",
        "cost": 300, "outcome_value": 8_000,
        "prevalence": 0.15, "qaly_gain": 0.15,
        "src": "Irwin et al. (2009) BJU Int — OAB economic burden",
    },
    "Testicular": {
        "finding": "Testicular-cancer risk variant",
        "clinical_benefit": "Self-exam awareness + early ultrasound if symptomatic",
        "cost": 100, "outcome_value": 25_000,
        "prevalence": 0.01, "qaly_gain": 0.80,
        "src": "McGlynn & Cook (2009) JNCI — testicular cancer screening",
    },
}


def _qaly_decrement_for(coi_key: str) -> float:
    """Registry QALY decrement for a condition anchor, via COI_KEY_TO_PARAM.

    One source per quantity: the decrement is a registered, tiered parameter
    rather than a per-gene literal. Per-gene literals are what let the two
    gene tables drift apart, and they never entered the provenance count.
    """
    from econ.methods import engine as _ee
    from econ.parameters import params as _ep
    entry = _ee.COI_KEY_TO_PARAM.get(coi_key)
    return float(_ep.value(entry[1])) if entry else 0.0


def _pen_posterior(**kw) -> dict:
    """Ascertainment-corrected penetrance (see value_of_information)."""
    from econ.voi.value_of_information import analyze_penetrance_posterior
    return analyze_penetrance_posterior(**kw)


# ACMG_GENE_ECONOMICS lived here. It is superseded by econ.gene_anchors,
# which holds one gene -> economics mapping with a stated contract per
# field. The table disagreed with value_of_information._gene_to_econ on
# every shared gene because its `qaly_gain` had no documented semantics
# and each consumer applied a different weighting to it. The QALY
# decrement now comes from the parameter registry via the condition
# anchor, so it is tiered and appears in the tornado; the seven genes
# with no defensible anchor are listed in gene_anchors.NOT_VALUED_GENES
# with their reasons rather than priced off a generic bucket.

# ─── PheWAS extreme-tier category economics ───────────────────────────────
PHEWAS_CATEGORY_ECONOMICS: dict[str, dict] = {
    "Lipids": {"finding": "Extreme-tier lipid prediction", "cost": 500,
               "outcome_value": 30_000, "qaly_gain": 0.50,
               "clinical_benefit": "Lipid-lowering therapy",
               "src": "CTT Collaboration (2010) Lancet"},
    "Glucose/Diabetes": {"finding": "Extreme-tier glucose prediction", "cost": 1_200,
                         "outcome_value": 50_000, "qaly_gain": 0.80,
                         "clinical_benefit": "Diabetes prevention program",
                         "src": "DPP Research Group (2002) NEJM"},
    "Cardiovascular": {"finding": "Extreme-tier cardiovascular prediction", "cost": 800,
                       "outcome_value": 40_000, "qaly_gain": 0.60,
                       "clinical_benefit": "Cardiovascular risk management",
                       "src": "Yusuf et al. (2004) Lancet — INTERHEART"},
    "Kidney": {"finding": "Extreme-tier kidney prediction", "cost": 600,
               "outcome_value": 35_000, "qaly_gain": 0.40,
               "clinical_benefit": "Nephroprotection monitoring",
               "src": "Wuttke et al. (2019) Nat Commun"},
    "Inflammation": {"finding": "Extreme-tier inflammatory prediction", "cost": 400,
                     "outcome_value": 15_000, "qaly_gain": 0.30,
                     "clinical_benefit": "Anti-inflammatory lifestyle + monitoring",
                     "src": "Pearson et al. (2003) Circulation — CDC/AHA inflammation-marker statement"},
    "Liver": {"finding": "Extreme-tier liver prediction", "cost": 300,
              "outcome_value": 25_000, "qaly_gain": 0.40,
              "clinical_benefit": "Hepatoprotection + NAFLD monitoring",
              "src": "GBD (2020) J Hepatol"},
    "Hematology": {"finding": "Extreme-tier hematology prediction", "cost": 200,
                   "outcome_value": 8_000, "qaly_gain": 0.15,
                   "clinical_benefit": "Iron/B12/folate monitoring",
                   "src": "Kassebaum et al. (2014) Blood"},
    "Body Composition": {"finding": "Extreme-tier body composition prediction", "cost": 800,
                         "outcome_value": 20_000, "qaly_gain": 0.30,
                         "clinical_benefit": "Weight management program",
                         "src": "Locke et al. (2015) Nature — BMI"},
}

# ─── Immunogenetics economics (keyed by gene) ─────────────────────────────
IMMUNOGENETICS_ECONOMICS: dict[str, dict] = {
    "CCR5": {
        "finding": "CCR5-delta32 — HIV resistance",
        # 2026-09-26: the old text ("PrEP decision support") implied the
        # genotype should change PrEP use. It does not.
        "clinical_benefit": ("Informational: CCR5-delta32 does not change HIV "
                             "prevention or PrEP recommendations"),
        "no_change_reason": ("Valued at zero: the genotype does not change care. CDC/USPHS "
                             "PrEP clinical practice guideline, 2021 update: "
                             "PrEP is indicated by HIV exposure and "
                             "prevention preference, not by host genotype"),
        # RC2 (2026-12-01): the placeholder ($100, $30,000 x a 0.1 chance, 0.5 QALY) is REPLACED by sourced terms for a delta32
        # homozygote (the row exists only for a non-intermediate result): the medical cost saved per HIV infection averted ($229,800,
        # Schackman 2015, PMID 25710311, 2012 dollars, restated) and the QALYs lost per infection (6.20, the midpoint of Farnham 2013's
        # 4.45 to 7.95, PMID 23615000), weighted by the chance of that infection for a homozygote: the lifetime HIV risk of a white adult
        # (1 in 140 men, 1 in 941 women, Hess 2017, PMID 28325538, averaged, an upper bound for an adult) x 0.75 (a homozygote's odds
        # ratio 0.25 for acquisition, PMID 30426084). A heterozygote is not protected (OR 1.16) and has no row. Not in any total: the row
        # keeps its guideline no-change verdict.
        "cost": 0, "outcome_value": round(_pm_usd(229_800.0, 2012)),
        "prevalence": round(0.75 * (1 / 140 + 1 / 941) / 2, 6), "qaly_gain": 6.20,
        "value_src": ("Schackman 2015 (PMID 25710311); Farnham 2013 (PMID 23615000); Hess 2017 (PMID 28325538); homozygote OR 0.25 (PMID 30426084)"),
        "src": "Samson et al. (1996) Nature — CCR5-Δ32",
    },
    "IL28B": {
        "finding": "IL28B rs12979860 — HCV treatment response",
        "clinical_benefit": "IL28B-guided HCV DAA treatment selection",
        "cost": 200, "outcome_value": 50_000,
        "prevalence": 0.05, "qaly_gain": 1.00,
        "src": "SOURCE-GENRE MISMATCH. Ge et al. (2009) Nature, "
               "PMID:19684573, is a genome-wide association study showing "
               "IL28B variation predicts viral clearance on interferon-based "
               "treatment. It evaluates no testing strategy and reports no "
               "cost or QALY, so it cannot carry an outcome value or a QALY "
               "gain.",
    },
    "HbS": {
        "finding": "HbS sickle-cell trait — anesthesia/altitude awareness",
        "clinical_benefit": "Sickle-trait perioperative management protocol",
        "cost": 100, "outcome_value": 15_000,
        "prevalence": 0.08, "qaly_gain": 0.20,
        # UNREACHABLE TODAY: the producer emits gene "HBB", never "HbS", and
        # emits it for HbSS disease as well as for the trait, which this row
        # describes. The declared mismatch refuses it if an alias is added.
        "src": ("SOURCE-GENRE MISMATCH. Tsaras et al. (2009) Am J Med, PMID "
                "19393983, is a brief narrative review of complications "
                "associated with sickle cell trait. It reports that average "
                "life span with the trait is similar to the general "
                "population's, evaluates no perioperative or altitude "
                "protocol, and reports no cost or QALY, so it cannot carry an "
                "outcome value or a QALY gain."),
    },
}

# ─── Wellness prediction economics (keyed by category) ────────────────────
WELLNESS_ECONOMICS: dict[str, dict] = {
    "Nutrition": {
        "finding": "Nutrient-metabolism variant — deficiency prevention",
        "clinical_benefit": "Targeted supplementation (vitamin D/B12/folate/iron)",
        "cost": 300, "outcome_value": 8_000,
        "prevalence": 0.25, "qaly_gain": 0.15,
        # A narrative review of one of the four nutrients this entry
        # bundles, cited for all four. The B12 loci the pathway actually
        # reads are in wellness.core._w_vitamin_b12; Holick addresses
        # none of them, and a review carries no effect estimate anyway.
        "src": "SOURCE-GENRE MISMATCH. Holick (2007) NEJM 357(3):266-81 "
               "(PMID 17634462) is a narrative review of vitamin D "
               "deficiency. It covers one of the four nutrients this entry "
               "bundles and addresses neither the B12 loci the pathway "
               "actually reads (FUT2 rs602662, TCN2 rs1801198) nor folate "
               "(MTHFR C677T/A1298C) nor iron; and a narrative review "
               "carries no effect estimate, so it cannot source the "
               "outcome value or the QALY gain. 'WHO nutrition guidelines' "
               "names no document, year or identifier. On the action: ACMG "
               "finds MTHFR genotyping has minimal clinical utility "
               "(PMID 32533132) and USPSTF rates multivitamin "
               "supplementation I, insufficient evidence (PMID 35727271).",
    },
    "Fitness": {
        "finding": "Exercise-response variant — training optimization",
        "clinical_benefit": "Genotype-matched training program (injury prevention)",
        "cost": 600, "outcome_value": 12_000,
        "prevalence": 0.20, "qaly_gain": 0.20,
        "src": "SOURCE-GENRE MISMATCH. Bouchard et al. (2011) is in J "
               "Appl Physiol, PMID:21183627, not the journal previously "
               "cited: a genomic association study of the VO2max response "
               "to training in HERITAGE. It prices no training "
               "intervention, so it cannot carry an outcome value or a QALY "
               "gain.",
    },
    "Sleep": {
        "finding": "Sleep-architecture variant — chronotherapy",
        "clinical_benefit": "Chronotype-aligned schedule + sleep hygiene protocol",
        "cost": 200, "outcome_value": 6_000,
        "prevalence": 0.30, "qaly_gain": 0.10,
        "src": "SOURCE-GENRE MISMATCH. Jones et al. (2019) Nat Commun, "
               "PMID:30696823, is a genome-wide association study of "
               "chronotype. It evaluates no schedule or sleep-hygiene "
               "intervention, so it cannot carry an outcome value or a QALY "
               "gain.",
    },
}

# ─── Detoxification economics (keyed by gene) ─────────────────────────────
DETOX_ECONOMICS: dict[str, dict] = {
    "NAT2": {
        "finding": "NAT2 slow acetylator — occupational cancer risk awareness",
        "clinical_benefit": "Aromatic amine exposure monitoring + bladder screening",
        "cost": 400, "outcome_value": 35_000,
        "prevalence": 0.40, "qaly_gain": 0.60,
        # 35,000 USD and 0.60 QALY were booked to every slow acetylator --
        # 40% of people -- and carried 343 million USD of modeled savings
        # into the payer projection of a synthetic profile. The cited paper
        # measures a risk, not an intervention.
        "src": "SOURCE-GENRE MISMATCH. Garcia-Closas et al. (2005) Lancet "
               "366:649-59, PMID:16112301, is a case-control association "
               "study with meta-analyses: slow acetylators have an odds "
               "ratio of 1.4 (1.2-1.7) for bladder cancer, stronger in "
               "smokers. It evaluates no monitoring or screening "
               "intervention and reports no cost or QALY, so it cannot "
               "carry an outcome value or a QALY gain.",
    },
    "PON1": {
        "finding": "PON1 Q192R — organophosphate susceptibility",
        "clinical_benefit": "Pesticide exposure avoidance + cholinesterase monitoring",
        "cost": 200, "outcome_value": 15_000,
        "prevalence": 0.25, "qaly_gain": 0.30,
        "src": "SOURCE-GENRE MISMATCH. The PON1 review by Costa et al. "
               "(2013) is in Toxicology, PMID:22884923, not the journal "
               "previously cited; it reviews susceptibility to "
               "organophosphate toxicity and evaluates no avoidance or "
               "monitoring intervention, so it cannot carry an outcome "
               "value or a QALY gain.",
    },
    "GSTT1": {
        "finding": "GSTT1 null genotype — reduced glutathione conjugation",
        "clinical_benefit": "Cruciferous vegetable intake + antioxidant monitoring",
        "cost": 100, "outcome_value": 6_000,
        "prevalence": 0.20, "qaly_gain": 0.10,
        "src": "SOURCE-GENRE MISMATCH. Economopoulos & Sergentanis (2010) "
               "are meta-analyses of GST polymorphisms and cancer risk (for "
               "example PMID:21150818, PMID:20966642): associations only, "
               "with no dietary or monitoring intervention evaluated, so "
               "they cannot carry an outcome value or a QALY gain.",
    },
}

# ─── Family planning economics (partner testing ROI per gene) ──────────────
PARTNER_TESTING_COST = 300
GENETIC_COUNSELING_COST = 400
# ── RETIRED as an independent truth source ────────────────────────────────────
# DO NOT ADD TO THIS TABLE, AND DO NOT COPY ITS VALUES ELSEWHERE.
#
# Superseded by `econ/reproductive_canonical.py`, which carries each cost
# component separately with its own construct, citation, currency year,
# discount treatment and price basis. Retired for four reasons, all verified:
#
#   1. No citation, no currency year, no discounting, on any entry.
#   2. Its CF value ($300,000) and its hemochromatosis value ($60,000) are
#      byte-identical to `CARRIER_ECONOMICS[...].outcome_affected`, which does
#      carry a citation. Two identical pairs with one citation between them is
#      what copying looks like, and the copy is this table.
#   3. Pre-modulator vintage. CF, SMA and sickle cell all now have therapies
#      costing six to seven figures, so these magnitudes understate the
#      averted outcome by roughly 25x for CF.
#   4. It was DEAD CODE. Its consumer coerced `child_clinical_risk` with
#      `float(str(x))` while `risk/family_planning` emits a `(low, high)`
#      tuple, so every recessive record raised ValueError and was skipped.
#      Verified against a live CFTR G542X carrier: one `recessive_item` in,
#      zero records out. Nothing downstream ever saw these numbers.
#
# Kept only so the condition keys remain greppable while other genes are
# migrated. Values are frozen and unused.
_AFFECTED_CHILD_COST_RETIRED = {
    "Cystic Fibrosis": 300_000,
    "Sickle Cell Disease": 200_000,
    "Tay-Sachs Disease": 150_000,
    "Spinal Muscular Atrophy": 250_000,
    "Phenylketonuria": 80_000,
    "Hemochromatosis": 60_000,
    "Beta-Thalassemia": 180_000,
    "Congenital Adrenal Hyperplasia": 120_000,
}


DISCLAIMER = (
    "These are estimates based on published pharmacoeconomic literature, not "
    "guarantees. Actual value varies by clinic, payer, patient adherence, drug "
    "mix, and local costs. Intervention costs are one-time for pharmacogenomic "
    "tests and annual for lifestyle programs; outcome values are the modeled "
    "health-economic value of an averted adverse event. Figures size "
    "opportunity for decision support — they are not billing or actuarial values."
)


# ─── Core economic math ────────────────────────────────────────────────────

def calculate_roi(cost: float | None,
                  outcome_value: float | None) -> float | None:
    """ROI as a simple ratio (outcome value / cost).

    None when the ratio is undefined: a zero or absent cost, or -- the case
    this guard was missing -- a benefit that was never established. A real
    cost beside an unknown benefit previously raised a TypeError rather than
    declining, which took the whole economics section down with it.
    """
    if cost is None or outcome_value is None:
        return None
    if not cost or cost <= 0:
        return None
    return round(outcome_value / cost, 1)


def _live_discount_rate() -> float:
    """The discount rate, read at CALL time from the registry.

    NOT a default argument. `calculate_npv(rate: float = DISCOUNT_RATE)`
    bound 0.03 into `__defaults__` at function-definition time, so the
    number was frozen twice over: the module constant could not be patched
    and `ep.overridden` could not reach it either. Measured: the
    `npv_3year` figure rendered by `build_economics_html` (`report/pages/economics/tables.py`) did not move
    when `discount_rate` was multiplied by ten, while passing `rate=0.30`
    explicitly moved it 63% -- so the arithmetic was rate-sensitive and the
    PSA and tornado were blind to it anyway.
    """
    from econ.parameters import params as _ep
    return float(_ep.value("discount_rate"))


def _live_npv_horizon() -> int:
    """The personal sheet's horizon for `npv_personal_horizon`, read from the registry at CALL time (review Q10).

    The 3-year NPV set a lifetime event's value against three years of a recurring cost, on a sheet whose
    convention is 10. `npv_personal_horizon` is the NPV on the sheet's convention, and a horizon scenario
    reaches it; `npv_3year` stays the true 3-year figure its name says (decided by the coordinator on the
    project delegation, 2026-11-23)."""
    from econ.parameters import params as _ep
    return round(float(_ep.value("horizon_years_personal", NPV_HORIZON_YEARS)))


def calculate_payback_months(cost: float | None, outcome_value: float | None,
                             recurring_cost: bool = False,
                             rate: float | None = None) -> float | None:
    """None: no payback period can be computed on this convention (review Q10, 2026-11-22).

    The benefit is the value of preventing one event, booked ONCE at the
    horizon midpoint (audit round 9, P2), so every row the NPV repaid printed
    the same month, 18: a constant of the convention, not a measurement of the
    finding. A real payback needs a dated stream of benefit and cost, which no
    per-finding record carries. The signature is kept so every caller and the
    `payback_months` key stay as they were; the key now reads None.
    """
    return None


def calculate_npv(
    cost: float | None,
    outcome_value: float | None,
    recurring_cost: bool = False,
    horizon: int | None = None,
    rate: float | None = None,
) -> float | None:
    """Net present value over ``horizon`` years at ``rate``.

    Benefit (``outcome_value``) is booked once, at the horizon midpoint, and
    discounted. Cost is either a one-time upfront spend at t=0
    (pharmacogenomic tests) or a recurring annual spend discounted over the
    horizon (lifestyle programs). The default horizon is the 3-year window the
    `npv_3year` key names; the NPV on the personal sheet's convention passes
    ``horizon=_live_npv_horizon()`` (`npv_personal_horizon`, review Q10).

    Returns None when either side is unknown. A net present value computed
    from an absent cost or an absent benefit would be a confident statement
    about cash flows nobody established -- and rendered as "$0" it reads as
    the strongest possible claim: that the pathway is worth exactly nothing.
    `calculate_roi` and `calculate_payback_months` already decline this way.
    """
    if cost is None or outcome_value is None:
        return None
    # Benefit accrues ONCE, discounted to the horizon midpoint — not once per
    # year. ``outcome_value`` is the value of preventing one event over a
    # lifetime, and accruing it annually claimed the event was prevented again
    # every year: for APOE it turned a $250,000 prevented MI into a $705,739
    # three-year NPV. The ``recurring`` flag below was already applied to the
    # cost side only, which is what made the asymmetry hard to see. This is the
    # same midpoint treatment the individual sheet uses, so the two agree.
    rate = _live_discount_rate() if rate is None else rate
    horizon = NPV_HORIZON_YEARS if horizon is None else horizon
    benefit = outcome_value / (1 + rate) ** (horizon / 2.0)
    # Recurring spend is discounted over the horizon; a one-off cost lands at
    # t=0 and is undiscounted.
    spend = (sum(cost / (1 + rate) ** t for t in range(1, horizon + 1))
             if recurring_cost else cost)
    return round(benefit - spend, 2)


def _restate_personal_npv(rows: list[dict]) -> None:
    """Each row's NPV on the personal sheet's convention, from its final cost and benefit.

    The registry reprice and the shared PGx allocation rewrite `npv_3year` in place from the row's final
    `intervention_cost`, `outcome_value` and cost basis. Recomputed here, after them, from the same terms, the
    personal-horizon NPV stays on the row's final figures without touching those steps; a row whose 3-year NPV
    was withheld (None) withholds this one too.
    """
    h = _live_npv_horizon()
    for f in rows:
        f["npv_horizon_years"] = h
        f["npv_personal_horizon"] = (None if f.get("npv_3year") is None else
                                     calculate_npv(f.get("intervention_cost"), f.get("outcome_value"),
                                                   recurring_cost=f.get("cost_basis") == "annual", horizon=h))


def _pathway_ids(*, kind, gene, drug, phenotype, condition, variant,
                 finding, source, pool_hint) -> dict:
    """Semantic ids when the extractor supplied components; legacy slug if not."""
    if not (kind and (gene or drug or condition or variant)):
        legacy = _identity.legacy_pathway_id(finding, source, pool_hint)
        return {"economic_pathway_id": legacy, "finding_id": legacy,
                "action_id": "", "condition_id": _identity.condition_id(
                    condition) if condition else "",
                "pathway_id_is_legacy": True}
    return {
        "economic_pathway_id": _identity.economic_pathway_id(
            kind=kind, gene=gene, drug=drug, condition=condition,
            phenotype=phenotype, variant=variant),
        "finding_id": _identity.finding_id(
            kind=kind, gene=gene, phenotype=phenotype, variant=variant),
        "action_id": _identity.action_id(kind=kind, drug=drug),
        "condition_id": _identity.condition_id(condition) if condition else "",
        "pathway_id_is_legacy": False,
    }



def _pricing_path_hint(kind: str, source: str) -> str:
    """Which pricing path produced this record.

    `report/payload.py::PricingPath` documents that the curated per-finding
    table and the parametric VOI path "disagree" and were "never
    reconciled". Provenance has to know which one spoke.
    """
    k = f"{kind} {source}".lower()
    if "voi" in k or "parametric" in k:
        return "voi_parametric"
    return "curated_per_finding_table"


def _qualified_coverage_funnel(rows: list[dict]) -> dict:
    """The funnel §21 requires, each stage counted separately.

    A result whose qualification is anything other than EVIDENCE_QUALIFIED
    must NOT count toward fully-qualified coverage. That is the whole point:
    run 03's 0.0105-QALY headline read as "low-risk genome" when it actually
    meant "8 of 332 findings had any health-effect model at all", and a
    single coverage percentage is what made that possible.
    """
    from econ.qualification.economic_result import Dimension
    from econ.qualification.result_qualification import ResultQualification as _RQ

    stages = [d.value for d in Dimension if d is not
              Dimension.SURVIVAL_EVIDENCE]
    counts = {f"n_{stage}_established": 0 for stage in stages}
    for f in rows:
        detail = f.get("result_qualification_detail") or {}
        for d in detail.get("dimensions", ()):
            if d.get("established"):
                counts[f"n_{d['dimension']}_established"] = counts.get(
                    f"n_{d['dimension']}_established", 0) + 1

    by_status: dict[str, int] = {}
    for f in rows:
        q = f.get("result_qualification") or "unstated"
        by_status[q] = by_status.get(q, 0) + 1

    n = len(rows)
    fully = by_status.get(_RQ.EVIDENCE_QUALIFIED.value, 0)
    partial = by_status.get(_RQ.PARTIALLY_SUPPORTED.value, 0)
    return {
        "n_economic_rows": n,
        "result_qualification_counts": by_status,
        "qualified_coverage_funnel": {
            "findings_interpreted": n,
            **counts,
            "evidence_qualified_economics": fully,
        },
        "n_fully_qualified": fully,
        "n_partially_supported": partial,
        "n_not_bookable": sum(1 for f in rows
                              if not f.get("result_bookable")),
        "fully_qualified_coverage": round(fully / n, 4) if n else 0.0,
        "coverage_interpretation_rule": (
            "`fully_qualified_coverage` counts ONLY rows deriving to "
            "EVIDENCE_QUALIFIED. Partially-supported, assumption-driven, "
            "synthetic and unresolved rows are excluded by design. A low "
            "figure here does NOT mean a low-risk genome — it means few "
            "pathways are modeled end to end, and the two readings are "
            "not interchangeable."),
    }


def _row_result_qualification(f: dict):
    """Derive a RESULT-LEVEL qualification for one live economic row.

    THE CHOKEPOINT. The live call-graph audit
    (`docs/evidence/LIVE-ECON-CALL-GRAPH.md`) measured that
    `econ/result_qualification.py` had ZERO production consumers and that
    every user-visible economic figure carried either nothing or only
    `identity_qualification`. It also identified this row -- the one
    `_econ_record` builds and both report stacks read -- as the single
    highest-yield place to fix that, because it is the only point in
    production that already knows BOTH the provenance tier and the identity
    state.

    So this combines what the row already carries, under the weakest-link
    rule, and declares the dimensions it genuinely cannot establish rather
    than defaulting them to satisfied.

    TWO DIMENSIONS COME OUT UNESTABLISHED ON THIS PATH, and that is the
    honest answer rather than a defect in this function:

      comparator  -- no usual-care arm is modeled for these rows. The
                     curated PGX_ECONOMICS entry prices an averted adverse
                     event; it does not model what happens without
                     genotyping, so "changed relative to what?" has no
                     answer here.
      attribution -- nothing on this path establishes that the change is
                     attributable to the GENOME rather than to ordinary
                     care that would have reached the same decision. The
                     repository has an attribution model
                     (`econ/attribution_v2.py`) and this path does not
                     call it.

    Consequence, stated plainly: most PGx rows derive to UNRESOLVED. That is
    a truthful downgrade, not a regression -- these figures were previously
    rendered with no result-level statement at all.
    """
    from econ.qualification.economic_result import Dimension, DimensionStatus, Unestablished, derive

    ident = f.get("identity_state") or "unknown"
    dims = [
        DimensionStatus(
            Dimension.IDENTITY, established=ident != "unknown",
            tier=("published" if ident == "canonical"
                  else "legacy_display_identity"),
            detail=ident,
            unestablished_reason=(None if ident != "unknown"
                                  else Unestablished.MISSING)),
    ]

    # CLINICAL STATE -- a PGx row exists because a phenotype was called.
    # A PGx-SHAPED PROBE APPLIED TO EVERY ROW. It asks for a gene plus a
    # phenotype or a drug, which a monogenic ClinVar row never has -- so it
    # reported clinical_state MISSING on the rows whose clinical state is
    # the best-established thing about them: a Pathogenic classification
    # and a zygosity. The dimension was not unknown, it was being tested
    # outside its domain, and the false MISSING then pinned ten results at
    # UNRESOLVED on a blocker that was not real.
    _monogenic_state = bool(
        f.get("gene") and (f.get("clinvar_significance") or f.get("zygosity")))
    has_state = bool(
        f.get("gene") and (f.get("phenotype") or f.get("drug"))
    ) or _monogenic_state
    dims.append(DimensionStatus(
        Dimension.CLINICAL_STATE, established=has_state,
        tier="derived" if has_state else "missing",
        detail=str(f.get("phenotype")
                   or f.get("clinvar_significance")
                   or f.get("zygosity") or ""),
        unestablished_reason=None if has_state else Unestablished.MISSING))

    # DECISION -- is there an action this changes?
    decision = f.get("clinical_benefit") or f.get("decision") or ""
    dims.append(DimensionStatus(
        Dimension.DECISION, established=bool(decision),
        tier="definitional" if decision else "missing",
        detail=str(decision)[:80],
        unestablished_reason=None if decision else Unestablished.MISSING))

    # COMPARATOR -- now consulted rather than assumed absent.
    #
    # THIS PATH USED TO HARDCODE "unestablished" FOR EVERY ROW, and that
    # was honest when nothing modeled a usual-care arm. Registries now
    # do: published comparators exist for several gene-drug decisions
    # and for the breast-ovarian management pathway. Continuing to
    # report them as unmodelled would be the mirror of the defect this
    # project keeps finding -- not a value invented where none exists,
    # but evidence ignored where it does.
    #
    # The lookup is by GENE, and a miss stays unestablished. A registry
    # that cannot name the comparator for a row must not be allowed to
    # establish the dimension for it by proximity.
    comp_src, comp_detail = _registered_comparator(f)

    # A REGISTERED COMPARATOR IS NECESSARY AND NOT SUFFICIENT.
    #
    # AND THE FIRST STATEMENT OF WHY WAS WRONG. This comment used to say
    # the curated figure is a GROSS averted-event value. It is not:
    # `p_adr x rrr x adr_cost` is precisely a between-arm difference in
    # expected event cost. Measuring it settled the point.
    #
    # What is actually wrong is subtler and is the defensible objection.
    # The figure IS incremental -- against a counterfactual of "same
    # drug, no genotype" -- while the registered arm differences
    # something else entirely, a different drug strategy or a testing
    # policy. A comparator licenses a quantity only when the quantity is
    # the difference AGAINST THAT COMPARATOR. Two increments taken
    # against two different baselines are not interchangeable, and the
    # published arm can point the opposite way from the number it is
    # being asked to certify.
    incremental = bool(f.get("comparator")) or bool(
        f.get("incremental_basis"))
    established = bool(comp_src) and incremental
    if not comp_src:
        # A DECISION NEEDS A REASON, including the negative one. An
        # empty string is not a decision, it is a row nobody asked
        # about, and those are indistinguishable in a count.
        comp_detail = ("no comparator arm is registered for this "
                       "pathway, so no counterfactual is registered to "
                       "compute a difference against; a usual-care "
                       "comparator named in this row's calculated "
                       "estimate is the estimate's own and is not a "
                       "registered arm")
    if comp_src and not incremental:
        comp_detail = (f"a published comparator EXISTS for this pathway "
                       f"({comp_src}) and " + CORRECT_COUNTERFACTUAL_NOTE)
    dims.append(DimensionStatus(
        Dimension.COMPARATOR, established=established,
        tier="published" if established else "missing",
        detail=comp_detail,
        unestablished_reason=None if established
        else Unestablished.NOT_MODELLED))

    # HEALTH EFFECT -- the curated entry's effect size, at its own tier.
    tier = (f.get("provenance_tier") or "missing").lower()
    has_effect = f.get("outcome_value") is not None or \
        f.get("qaly_gain") is not None
    dims.append(DimensionStatus(
        Dimension.HEALTH_EFFECT, established=has_effect,
        tier=tier if has_effect else "missing",
        detail=str(f.get("provenance_basis") or "")[:80],
        unestablished_reason=None if has_effect else Unestablished.MISSING))

    # ATTRIBUTION -- a comparator is necessary and NOT sufficient.
    #
    # A FIRST ATTEMPT DERIVED THIS STRAIGHT FROM THE COMPARATOR AND WAS
    # WRONG, in a way worth recording because it looked like progress.
    # Wiring comparators made six lipid-disorder rows bookable, which
    # contradicts this project's own finding about them: therapy is
    # indicated on the lipid phenotype at or above a threshold
    # concentration WITHOUT any risk calculation, so the variant crosses
    # no threshold the phenotype has not already crossed.
    #
    # Attribution asks whether the change is due to the GENOME rather
    # than to ordinary care that would have reached the same decision.
    # For those genes the answer is established and it is NO. That is a
    # REFUSAL, not an open question, and it must not be readable as
    # "attributable" merely because a comparator now exists.
    void = _attribution_structurally_void(f)
    if void:
        dims.append(DimensionStatus(
            Dimension.ATTRIBUTION, established=False, tier="missing",
            detail=void,
            unestablished_reason=Unestablished.POLICY_REFUSAL))
    else:
        # FOLLOWS THE ESTABLISHED COMPARATOR, NOT A REGISTERED ONE.
        # Attribution asks whether a change is due to the genome rather
        # than to care that would have happened anyway. That needs an
        # INCREMENT to attribute. A registered arm the quantity was not
        # computed against gives nothing to attribute, so attribution
        # cannot be established on it either.
        dims.append(DimensionStatus(
            Dimension.ATTRIBUTION, established=established,
            tier="derived" if established else "missing",
            detail=(f"incremental against {comp_src}" if established
                    else "no incremental quantity, so there is nothing "
                         "to attribute"),
            unestablished_reason=None if established
            else Unestablished.NOT_MODELLED))

    # PROVENANCE -- already resolved by `_provenance.resolve_tier`.
    resolved = tier not in ("", "missing", "unresolved")
    dims.append(DimensionStatus(
        Dimension.PROVENANCE, established=resolved, tier=tier,
        detail=str(f.get("provenance_basis") or "")[:120],
        unestablished_reason=None if resolved else Unestablished.MISSING))

    return derive(dims)


def _econ_record(
    finding: str,
    clinical_benefit: str,
    cost: float,
    outcome_value: float,
    confidence: str,
    *,
    recurring: bool = False,
    source: str = "",
    pool_hint: str = "",
    prevalence: float = 0.0,
    qaly_gain: float = 0.0,
    evidence: str = "",
    kind: str = "",
    gene: str = "",
    drug: str = "",
    phenotype: str = "",
    condition: str = "",
    penetrance_horizon_note: str = "",
    clinvar_significance: str = "",
    zygosity: str = "",
    variant: str = "",
    not_valued_reason: str = "",
    pgx_basis: str = "",
    intervention_cost_basis: str = "",
    # The DECLARED cost-of-illness anchor. Sentinel semantics matter, and are
    # why the default is "" rather than None:
    #     ""    no key declared -- caller has not opted in, so the legacy
    #           display-string scan still applies
    #     None  a key WAS declared and it is explicitly "no anchor exists";
    #           routing must terminate rather than fall through
    #     "..." the declared anchor
    # Collapsing the last two would make an explicit refusal indistinguishable
    # from silence, which is the defect this field exists to close.
    declared_coi_key: str | None = "",
    # The curated entry's own citation, carried onto the record. It was
    # only ever in the table, so nothing downstream could act on a source
    # that declares itself unable to support the figure beside it.
    src: str = "",
) -> dict:
    """Assemble one finding's economics record with derived metrics."""
    return {
        "src": src,
        # Empty when no conversion was attempted; carries the refusal and
        # its reason when one was. Present so a reader can see that a
        # cumulative-risk-to-an-age figure is being priced over a shorter
        # window, which was previously invisible.
        "penetrance_horizon_note": penetrance_horizon_note,
        "clinvar_significance": clinvar_significance,
        "zygosity": zygosity,
        # The join key. Both downstream pricing paths read this same record —
        # the value-of-information path takes `finding`, the curated path takes
        # `clinical_benefit` — so emitting the id here is what lets the two
        # dollar figures for one finding finally be compared. Identity only:
        # nothing below this line changed when it was added.
        # THE JOIN KEY. Both pricing paths read this same record — the
        # parametric path takes `finding`, the curated path takes
        # `clinical_benefit` — so emitting semantic ids here is what finally
        # lets their two dollar figures be compared. Built from components,
        # never from display text: rewording a finding must not change its id.
        # Extractors that do not yet supply components fall back to a slug,
        # flagged `legacy:` and asserted against in the tests.
        **_pathway_ids(kind=kind, gene=gene, drug=drug, phenotype=phenotype,
                       condition=condition, variant=variant,
                       finding=finding, source=source, pool_hint=pool_hint),
        # FINDING-LEVEL PROVENANCE. Declared in report/payload.py since it
        # was written and never set by anything, so run 03 shipped 34
        # findings with an empty tier while the public README claimed every
        # parameter carries one. Derived here from signals the pricing path
        # already records -- a citation-shaped source, a registered fallback,
        # a parametric path -- and `unresolved` when none of them establish
        # a tier. Nothing is invented: an unsourced finding says so.
        **dict(zip(("provenance_tier", "provenance_basis"),
                   _provenance.resolve_tier(
                       source=source,
                       # All five signals, not two. Passing only `source`
                       # left every fallback-priced finding indistinguishable
                       # from an unsourced one, so `assumption` -- the tier
                       # that exists to mark a registered default -- could
                       # never be assigned.
                       pricing_path=_pricing_path_hint(kind, source),
                       pgx_basis=pgx_basis,
                       intervention_cost_basis=intervention_cost_basis,
                       not_valued_reason=not_valued_reason), strict=False)),
        "finding": finding,
        "clinical_benefit": clinical_benefit,
        "intervention_cost": cost,
        # A CADENCE IS A CLAIM ABOUT A PRICE. An unpriced row previously still
        # announced "one-time", describing the timing of a cost that was never
        # established.
        "cost_basis": ("" if cost is None
                       else ("annual" if recurring else "one-time")),
        "outcome_value": outcome_value,
        "roi": calculate_roi(cost, outcome_value),
        "payback_months": calculate_payback_months(cost, outcome_value,
                                                    recurring_cost=recurring),
        "npv_3year": calculate_npv(cost, outcome_value, recurring_cost=recurring),
        # THE NPV ON THE PERSONAL SHEET'S CONVENTION, beside the true 3-year one
        # (review Q10; decided by the coordinator on the project's delegation,
        # 2026-11-23). The table prints it; `_restate_personal_npv` recomputes it
        # after every step that rewrites `npv_3year` in place.
        "npv_personal_horizon": calculate_npv(cost, outcome_value, recurring_cost=recurring,
                                              horizon=_live_npv_horizon()),
        "npv_horizon_years": _live_npv_horizon(),
        "confidence": confidence,
        "category": source,
        # Explicit pooling target, when the producing code knows two records
        # describe one course of action.
        "pool_hint": pool_hint,
        "prevalence": prevalence,
        "qaly_gain": qaly_gain,
        "evidence": evidence,
        # STRUCTURED IDENTITY. These were accepted as parameters and then
        # dropped: the signature took `gene`, `condition` and `variant`, and the
        # returned record carried none of them. Identity died at the first hop,
        # so every consumer downstream recovered it by parsing display text —
        # `_classify_category` matched category strings, pathway ids were
        # slugified from finding names. That single omission is the cause behind
        # the section mis-routing, the duplicate per-gene valuations, the
        # collapsed cost side and the NOT_VALUED bypass: four symptoms of one
        # field that was never emitted.
        "gene": gene,
        "condition": condition,
        "variant": variant,
        "drug": drug,
        "phenotype": phenotype,
        "kind": kind,
        "not_valued_reason": not_valued_reason,
        # Present ONLY when a caller declared one. `""` means "not opted in",
        # so the key is omitted entirely and the legacy display-string route
        # still applies for callers that have not migrated. A declared None IS
        # included, because "no anchor exists" is a positive statement that
        # must terminate routing.
        **({"declared_coi_key": declared_coi_key}
           if declared_coi_key != "" else {}),
    }


# ─── Finding extractors ────────────────────────────────────────────────────


# The condition each pharmacogenomic pathway acts on. Declared rather than
# parsed out of `clinical_benefit`, which is prose and may be reworded — an
# identifier that moves when wording changes is not an identifier.
PGX_CONDITION = {
    "CYP2C19": "mace", "CYP2C9": "bleeding", "VKORC1": "bleeding",
    "CYP2D6": "opioid_toxicity", "CYP3A5": "graft_rejection",
    "TPMT": "myelosuppression", "NUDT15": "myelosuppression",
    "SLCO1B1": "myopathy", "UGT1A1": "neutropenia",
    "HLA-B*57:01": "hypersensitivity", "HLA-B*58:01": "sjs_ten",
    "HLA-B*15:02": "sjs_ten", "HLA-A*31:01": "dress",
    "DPYD": "fluoropyrimidine_toxicity",
}

#: PHENOTYPES THAT DO NOT CHANGE THE DECISION THIS ROW PRICES (2026-09-26).
#: `_is_actionable_pgx` admits every non-normal phenotype, so a CYP2C19 rapid
#: metabolizer was emitted under "Avoid clopidogrel non-response / stent
#: thrombosis" -- the loss-of-function pathway it does not have -- and a
#: CYP3A5 non-expresser under the expresser's dose increase. Each is $0 with
#: its guideline reason, a zero decision delta rather than a missing value.
PGX_NO_DECISION_DELTA: dict[str, tuple[tuple[str, ...], str, str]] = {
    "CYP2C19": (("rapid", "ultrarapid", "ultra-rapid"),
                "Standard clopidogrel dose: a rapid or ultrarapid metabolizer "
                "forms normal or increased active metabolite",
                "CPIC CYP2C19-clopidogrel 2022 update (Lee CR et al., Clin "
                "Pharmacol Ther 2022, PMID 35034351): standard dose for RM/UM"),
    "UGT1A1": (("intermediate",),
               "Standard irinotecan dose: a UGT1A1 *1/*28 intermediate metabolizer needs no dose change; a lower starting dose applies to "
               "poor metabolizers (*28/*28)",
               "DPWG irinotecan guidance (vendored cpic_data/PA166104951.json): no action is needed for *1/*28 (intermediate) or normal function"),
    "CYP3A5": (("poor",),
               "Standard tacrolimus starting dose: a CYP3A5 non-expresser "
               "(*3/*3) is the population label dosing was set in; the dose "
               "increase applies to expressers",
               "CPIC CYP3A5-tacrolimus (Birdwell KA et al., Clin Pharmacol "
               "Ther 2015, PMID 25801146): standard starting dose for "
               "non-expressers"),
}

#: Genes whose phenotypes feed ONE prescribing decision: the row names the
#: decision, and the modeled total values it once (econ.modeled_total
#: DECISIONS["warfarin"]; GIFT and Meckley 2010).
PGX_JOINT_DECISION = {
    "CYP2C9": "Genotype-guided warfarin dosing (VKORC1, CYP2C9, CYP4F2 "
              "together): one prescribing decision, valued once when warfarin "
              "is started",
    "VKORC1": "Genotype-guided warfarin dosing (VKORC1, CYP2C9, CYP4F2 "
              "together): one prescribing decision, valued once when warfarin "
              "is started",
}


def _estimated_actionable_pgx(info: Mapping[str, Any] | None) -> bool:
    """E-274: a call CPIC will not translate, whose ESTIMATE beside it is actionable (a UGT1A1 *80 carrier, E-455).

    `_is_actionable_pgx` refuses every Indeterminate phenotype, which is right for pricing and wrong for silence:
    with no row at all, `technically_unresolved_pgx` never ran and EXCL_UGT1A1_TAG_ONLY never stated why the finding
    was not priced. Such a row is emitted UNVALUED, with its reason, and the exclusion then states the zero."""
    info = info or {}
    return (str(info.get("phenotype_code") or "") == "IND"
            and str(info.get("estimated_phenotype_code") or "") in ("PM", "IM", "UM", "RM", "POS"))


def _is_actionable_pgx(phenotype: str) -> bool:
    p = (phenotype or "").lower()
    if not p or "indeterminate" in p or "normal" in p:
        # "Normal Warfarin Sensitivity" etc. — not actionable.
        return False
    return any(k in p for k in _ACTIONABLE_PGX_KEYWORDS)


def _pathway_effect_missing(gene: str) -> bool:
    """True where `econ/pgx_pathways` records this gene's effect as not measured (parameter_fit MISSING)."""
    try:
        from econ.pathways.pgx.pgx_pathways import DRUG_GENE_PATHWAYS, ParameterFit
    except ImportError:
        return False
    want = (gene or "").strip().upper()
    return any(pw.gene.strip().upper() == want and pw.parameter_fit is ParameterFit.MISSING for pw in DRUG_GENE_PATHWAYS)


def _pgx_decision_rows(pgx_summary: dict):
    """(gene, its summary, one curated row) for every declared decision of every gene in the summary: the gene's `PGX_ECONOMICS` row, then its `PGX_EXTRA_DECISION_ROWS`."""
    for gene, info in (pgx_summary or {}).items():
        first = PGX_ECONOMICS.get(gene)
        if first is None:
            continue
        for econ in (first, *PGX_EXTRA_DECISION_ROWS.get(gene, ())):
            yield gene, info, econ


def _ugt1a1_zero_shown_value(info: Mapping[str, Any] | None) -> dict:
    """The calculated value registered for a UGT1A1 intermediate-metabolizer irinotecan row: $0.00 expected cost averted, on the DPWG guidance for *1/*28 (the basis the tag-implied estimate used), labeled Estimated with the
    pair's probability when the phenotype comes from a most-likely pair or from sites read as reference, and Calculated from published data when the pair was observed. Kept out of every total."""
    from core import provenance_labels as _pl
    info = info or {}
    pair, share = info.get("estimated_pair"), info.get("estimated_pair_share")
    estimated = bool(info.get("phenotype_estimated"))
    how = ""
    if estimated:
        how = (f" The call rests on the most likely pair, {pair}" + (f" ({float(share) * 100:.0f}% likely)" if share is not None else "") + ", not on an observed diplotype."
               if pair else " The call rests on defining sites read as reference, not confirmed.")
    return {"label": _pl.ESTIMATED if estimated else _pl.CALCULATED_FROM_PUBLISHED,
            "text": ("The expected cost averted is $0.00: the DPWG irinotecan guidance needs no action for an intermediate metabolizer, so this genotype does not change the dose." + how),
            "basis": ("the DPWG irinotecan guidance for *1/*28 (intermediate) and normal function (vendored cpic_data/PA166104951.json). Kept out of every total, because a zero changes no dose"
                      + ("; the genotype is an estimate" if estimated else ""))}


def _pgx_findings(pgx_summary: dict) -> list[dict]:
    out: list[dict] = []
    for gene, info, econ in _pgx_decision_rows(pgx_summary):
        phenotype = (info or {}).get("phenotype", "")
        _estimated = _estimated_actionable_pgx(info)
        if not _is_actionable_pgx(phenotype) and not _estimated:
            continue
        # Decomposed PGx valuation aligned with PGX_CEA in value_of_information:
        #   expected_benefit = p_rx × p_adr × rrr × adr_cost
        # where p_rx = probability patient is ever prescribed this drug,
        # p_adr = probability of ADR given Rx + actionable genotype,
        # rrr = relative risk reduction from genotype-guided prescribing.
        #
        # A MISSING TREE PARAMETER IS REPORTED, NOT PRICED OFF A CONSTANT
        # (PGX_TREE_SILENT_PARAMETER_DEFAULTS, 2026-10-21). These four reads
        # used to fall back to 0.10 / 0.15 / 0.50 / $10,000, so a row that
        # lost a key was priced on numbers nobody sourced and looked like any
        # other row. Every current row declares all four, so nothing changes
        # today; a row that does not is now emitted unvalued, naming what is
        # missing (below), through the same typed state the HLA rows use.
        p_rx, p_adr, rrr = econ.get("p_rx"), econ.get("p_adr"), econ.get("rrr")
        adr_cost = econ.get("adr_cost")
        # NOT ESTABLISHED IS NOT ZERO. A thiopurine reaction has no sourced
        # US cost, so the pathway claims no averted cost (0 in the chain,
        # which runs against the intervention) -- but printed, a 0 here reads
        # as "$0 averted", a modeled estimate. The row keeps its QALY value
        # and carries no dollar offset, so ROI, NPV and payback decline too.
        _cost_known = econ.get("adr_cost_established", True)
        # AN EFFECT NO ONE MEASURED BOOKS NOTHING (review F1, 2026-10-15). `econ/pgx_pathways` holds NUDT15's effect at 0.0 with
        # `parameter_fit` MISSING and the qualification record says the row books nothing, but this table carries TPMT's 0.89 for it,
        # labeled borrowed, and a NUDT15-only carrier (the East Asian case, TPMT normal) had no sibling to deduplicate against, so it
        # booked $9. The pathway registry is the authority: a MISSING fit prices nothing here either.
        _effect_missing = _pathway_effect_missing(gene)
        # THE SAME RULE, BY VARIANT (lane B, B9): DPYD's value is Brooks's average over four variants, and for HapB3 ALONE the dose reduction
        # was not shown to reduce toxicity (Henricks 2018: relative risk 1.69 against 1.72), so a genotype resting on HapB3 alone books
        # nothing, as NUDT15 books nothing for want of a measured effect. The call stands clinically; every other DPYD genotype books as
        # before. The row also says how HapB3 was called (from a tag) and where Brooks's cost thresholds lie.
        _variant_why, _dpyd_notes = "", []
        if gene == "DPYD":
            from econ.pathways.pgx.pgx_pathways import dpyd_cost_thresholds, dpyd_value_basis
            from pgx.dpyd import HAPB3_RSID, HAPB3_TAG_DISCLOSURE
            _carried = (info or {}).get("carried_rsids")
            _books, _variant_why = dpyd_value_basis(_carried)
            _effect_missing = _effect_missing or not _books
            if HAPB3_RSID in (_carried or ()):
                _dpyd_notes.append(HAPB3_TAG_DISCLOSURE)
            _dpyd_notes.append(dpyd_cost_thresholds()["statement"])
        if _effect_missing:
            _cost_known = False
        _tree_missing = [k for k, v in (("p_rx", p_rx), ("p_adr", p_adr),
                                        ("rrr", rrr)) if v is None]
        if _cost_known and adr_cost is None:
            _tree_missing.append("adr_cost")
        conditional_value = (round(p_rx * p_adr * rrr * adr_cost)
                             if _cost_known and not _tree_missing else None)
        # PROMOTED TO THE CANONICAL IDENTITY. `econ/pgx_pathways.py` already
        # declares a benefit id for each drug-gene pair, keyed on the DRUG
        # (its own docstring explains that keying on the gene would
        # double-count someone carrying both TPMT and NUDT15). This producer
        # never attached it, so every PGx row reached the live dedup with no
        # id and was keyed on its rendered label instead.
        # THE PRODUCER'S OWN CONFIDENCE, not a constant. `confidence="high"`
        # was hardcoded here while `pgx/core._analyze_gene` computes a real
        # one, and `pipeline.py` discarded it on the way. A CYP2C19 call
        # resolved from 1 of 2 callable variants carries the producer's
        # "moderate" and was advertised as high confidence in the report's
        # top-interventions list.
        #
        # ABSENT IS NOT HIGH. A caller that supplies no confidence has told
        # us nothing, and the fail-closed reading of nothing is not the best
        # available grade. `moderate` is the floor for a row that is still
        # priced; a row whose evidence is worse than that is excluded by
        # `_is_actionable_pgx` above, which refuses every Indeterminate
        # phenotype.
        _pgx_conf = str((info or {}).get("confidence") or "").strip().lower()
        if _pgx_conf not in ("high", "moderate", "low"):
            _pgx_conf = "moderate"
        _nd = PGX_NO_DECISION_DELTA.get(gene)
        _no_delta = bool(_nd and any(k in phenotype.lower() for k in _nd[0]))
        # A row with an incomplete tree is unvalued unless its genotype does not change care at all (then the tree is not needed and
        # the row is the typed zero decision delta set below).
        _tree_reason = (
            f"Clinically actionable and not valued: this pathway's probability tree records no {', '.join(_tree_missing)}, and a constant "
            f"is not substituted for a missing parameter. Reported without a figure, which is not a figure of zero."
            if _tree_missing and not _no_delta else "")
        rec = _econ_record(
            finding=f"{gene} {phenotype} ({econ['drug']})",
            clinical_benefit=(_nd[1] if _no_delta
                              else PGX_JOINT_DECISION.get(gene,
                                                          econ["clinical_benefit"])),
            cost=econ["cost"], outcome_value=conditional_value,
            confidence=_pgx_conf, source="Pharmacogenomics",
            kind="pgx", gene=gene, drug=econ["drug"], phenotype=phenotype,
            condition=econ.get("condition") or PGX_CONDITION.get(gene, "adverse_drug_event"),
            prevalence=econ["prevalence"],
            qaly_gain=(None if _effect_missing or _tree_missing
                       else round(p_rx * p_adr * rrr * econ["qaly_gain"], 4)),
            evidence=(f"{gene} phenotype: {phenotype} — not valued: no recorded {', '.join(_tree_missing)}"
                      if _tree_missing else
                      f"{gene} phenotype: {phenotype} — "
                      f"p_rx={p_rx} × p_adr={p_adr} × rrr={rrr} × "
                      + (f"${adr_cost:,}" if _cost_known
                         else ("an effect not measured for this variant" if _variant_why else "an effect not measured for this gene")
                         if _effect_missing
                         else "an event cost not established")),
            not_valued_reason=_tree_reason,
        )
        if _estimated:
            # E-274: never priced on an inferred genotype, never silent either. The row carries the estimate it rests
            # on and its reason; `technically_unresolved_pgx` then excludes it from every total, stating the same.
            rec.update({"registry_basis": "actionable-unvalued",
                        "valuation_state": "actionable_but_unvalued",
                        "clinically_actionable": True,
                        "estimated_genotype": True,
                        "estimated_phenotype": str((info or {}).get("estimated_phenotype") or ""),
                        "not_valued_reason": (
                            f"Not valued: the {gene} call rests on a tag, not on the allele it stands in for, so CPIC "
                            f"assigns no phenotype to it. The report shows the phenotype the tag implies "
                            f"({(info or {}).get('estimated_phenotype') or 'an estimate'}) and how often the tag is "
                            "right; no dollar value is booked on an inferred genotype.")})
            # D3 (project: "estimate, don't refuse", "nothing should remain hidden"): the calculated expectation is SHOWN beside the
            # exclusion, labeled Estimated with its basis, and booked nowhere. It was the figure the row carried before E-455 made the
            # call Indeterminate (about $48.91 against $100 to act on rc19's carriers), and clearing the booked fields hid it.
            if (info or {}).get("estimated_phenotype_code") == "IM":
                # A HETEROZYGOUS tag implies an intermediate metabolizer, for whom the DPWG irinotecan guidance needs no action
                # (`modeled_total.PHENOTYPE_ZERO`), so the estimate is a zero with that reason, not the poor-metabolizer tree.
                from core import provenance_labels as _pl
                _im = str((info or {}).get("estimated_phenotype") or "an intermediate metabolizer")
                rec["shown_values"] = [{
                    "label": _pl.ESTIMATED,
                    "text": (f"If the tag carries the allele it stands in for ({_im}), the expected cost averted is $0.00: the DPWG "
                             "irinotecan guidance needs no action for an intermediate metabolizer, so this genotype does not change the dose"),
                    "basis": ("the DPWG irinotecan guidance for *1/*28 (intermediate) and normal function, on the genotype the tag implies "
                              "and not on one the panel read. Kept out of every total, because the call rests on a tag and CPIC assigns "
                              "it no phenotype")}]
            elif conditional_value is not None and not _tree_missing:
                from core import provenance_labels as _pl
                _est = str((info or {}).get("estimated_phenotype") or "an estimate")
                rec["shown_values"] = [{
                    "label": _pl.ESTIMATED,
                    "text": (f"If the tag carries the allele it stands in for ({_est}), the expected {econ.get('condition') or 'adverse drug event'}"
                             f" cost averted is about ${p_rx * p_adr * rrr * adr_cost:,.2f} (p_rx {p_rx:g} × p_adr {p_adr:g} × rrr {rrr:g} × "
                             f"${adr_cost:,.2f} per event), against ${econ['cost']:,.0f} to act"),
                    "basis": ("the program's own decision tree for this gene and drug, on the genotype the tag implies and not on one "
                              "the panel read; " + str(econ.get("src") or "").rstrip(".")
                              + ". Kept out of every total, because the call rests on a tag and CPIC assigns it no phenotype")}]
            for _k in ("qaly_gain", "outcome_value", "expected_benefit", "net_monetary_benefit"):
                if _k in rec:
                    rec[_k] = None
        if _tree_reason:
            # `actionable-unvalued` and a typed reason, and deliberately NO `econ_status`: the dedup below lets a gated record displace
            # an ungated one, and an unvalued NUDT15 row must not displace TPMT's valued row (they share the thiopurine decision).
            rec.update({"registry_basis": "actionable-unvalued",
                        "valuation_state": "actionable_but_unvalued",
                        "clinically_actionable": True,
                        "missing_parameters": list(_tree_missing)})
        if _effect_missing:
            rec["effect_not_measured"] = True
            rec["cost_offset_state"] = "NOT_ESTABLISHED"
            rec["cost_offset_reason"] = (
                _variant_why + " No cost offset and no health gain is claimed for it." if _variant_why else
                "the effect of acting on this gene's result has not been "
                "measured (econ/pgx_pathways parameter_fit MISSING; the "
                "borrowed thiopurine effect is not used), so neither a cost "
                "offset nor a health gain is claimed")
        elif not _cost_known:
            rec["cost_offset_state"] = "NOT_ESTABLISHED"
            rec["cost_offset_reason"] = (
                "no US cost per event is published, so no averted cost is "
                "claimed; the pathway's value is its health gain alone")
        elif econ.get("adr_cost_label") and not _tree_missing:
            # A DEFAULT IS PRICED AND SAYS SO (the project's rule: everything has
            # a cost, defaults labeled).
            rec["cost_offset_state"] = "LABELLED_DEFAULT"
            rec["cost_offset_reason"] = (f"event cost ${adr_cost:,.2f}: "
                                         f"{econ['adr_cost_label']}")
            rec["evidence"] = f"{rec['evidence']} ({econ['adr_cost_label']})"
        if _no_delta:
            rec["not_valued_reason"] = (
                "Valued at zero: the genotype does not change care. " + _nd[2])
            rec["decision_state"] = "ZERO_DECISION_DELTA"
            if gene == "UGT1A1":
                rec["shown_values"] = [_ugt1a1_zero_shown_value(info)]
        # CARRIED, so a reader can see how much of the gene was actually
        # read. A phenotype from 1 of 2 variants and one from 5 of 5 were
        # indistinguishable on the row.
        for key in ("callability_pct", "callable_variants", "total_variants",
                    "confidence_note"):
            if (info or {}).get(key) is not None:
                rec[key] = info[key]
        # WHAT QUALIFIES THIS FIGURE, CARRIED ON THE ROW. Attached to every
        # PGx row including the ones whose value is later withheld, because
        # "the arithmetic ran and the number is withheld" and "the finding
        # was never produced" are different facts and the report must be able
        # to tell them apart. The withholding itself happens in the
        # correction loop, with the other registry rewrites, so that a zeroed
        # row cannot be re-valued by a later pass.
        if _dpyd_notes:
            rec["evidence"] = f"{rec['evidence']} {' '.join(_dpyd_notes)}"
            rec["dpyd_basis_notes"] = list(_dpyd_notes)
        from econ.pathways.pgx.pgx_value_qualification import resolve_cea_status
        if (_qual := resolve_cea_status(gene)) is not None:
            rec["cea_effect_status"] = _qual.tier.value
            rec["cea_parameter_status"] = _qual.parameter_status
            rec["cea_review_status"] = _qual.status.value
            rec["cea_reason"] = _qual.reason
            rec["cea_effect_source"] = _qual.effect_source
            rec["cea_canonically_wired"] = _qual.canonically_wired
            if _qual.external_cea:
                rec["cea_external_evaluation"] = _qual.external_cea
        bid = _canonical_pgx_benefit_id(gene, econ["drug"])
        if bid:
            rec["canonical_benefit_id"] = bid
            rec["detection_route"] = "pgx_summary"
        out.append(rec)

    return out


def _identity_assertion_coverage(rows: list[dict]) -> dict:
    """What share of booked value carries a verified identity assertion.

    Counts three states rather than two, because "declared and refused"
    and "never declared" are different facts and only the second is an
    unstated assumption:

      * ``verified``      -- an allowlisted `identity_status`;
      * ``declared_other`` -- some other declared status, which
        `economic_refusal` now refuses;
      * ``unasserted``    -- no `identity_status` field at all.
    """
    from econ.pathways.pathway import identity_permits_value

    n = {"verified": 0, "declared_other": 0, "unasserted": 0}
    val = {"verified": 0.0, "declared_other": 0.0, "unasserted": 0.0}
    qaly = {"verified": 0.0, "declared_other": 0.0, "unasserted": 0.0}
    for f in rows or []:
        declared = f.get("identity_status")
        if declared in (None, ""):
            bucket = "unasserted"
        elif identity_permits_value(declared):
            bucket = "verified"
        else:
            bucket = "declared_other"
        n[bucket] += 1
        try:
            val[bucket] += float(f.get("outcome_value") or 0.0)
            qaly[bucket] += float(f.get("qaly_gain") or 0.0)
        except (TypeError, ValueError):
            pass
    total_val = sum(val.values())
    total_qaly = sum(qaly.values())
    return {
        "n_rows": {k: v for k, v in n.items()},
        "outcome_value": {k: round(v, 2) for k, v in val.items()},
        "qaly_gain": {k: round(v, 4) for k, v in qaly.items()},
        "pct_value_unasserted": (round(100.0 * val["unasserted"] / total_val, 1)
                                 if total_val else 0.0),
        "pct_qaly_unasserted": (round(100.0 * qaly["unasserted"] / total_qaly, 1)
                                if total_qaly else 0.0),
        "note": ("`unasserted` rows carry no identity_status field. Twenty "
                 "of the twenty-one finding producers in this module emit "
                 "none, so they are not gated on identity; their evidence "
                 "is the curated table's own correctness. Reported rather "
                 "than refused -- refusing would zero the output on a "
                 "judgment this engine cannot ground."),
    }


def _canonical_pgx_benefit_id(gene: str, drug: str) -> str:
    """The declared id for this gene's DRUG DECISION, or "" if none is declared.

    Looked up from `econ/pathways/pgx/pgx_pathways.py` (`benefit_id_for`)
    rather than rebuilt here: a second construction of the same id is how two
    spellings of one benefit appear. Returns "" rather than inventing an id
    for a pair the registries do not cover -- an undeclared row is honestly
    legacy, and a fabricated id would be worse than the display string it
    replaced.

    RESOLVED BY GENE AND DRUG (2026-11-22, lane B, B2). This matched the gene,
    returned the first pathway found, then fell back to a gene-keyed table, so
    a second decision for a mapped gene (CYP2C19 with voriconazole, CYP2D6
    with tamoxifen) would have been booked under the first one's id. It had
    been moved off the drug because the captions disagree -- `PGX_ECONOMICS`
    says "thiopurines (azathioprine / 6-MP)", the pathway registry says
    "6-mercaptopurine" -- and a substring match on one caption failed on the
    other. The drug is now matched on the words each decision declares
    (`DECISION_DRUG_TERMS`), so both captions resolve and an unrelated drug
    does not. TPMT and NUDT15 still reach ONE thiopurine id, and CYP2C9 and
    VKORC1 one warfarin id: they are one decision each.
    """
    try:
        from econ.pathways.pgx.pgx_pathways import benefit_id_for
    except ImportError:
        return ""
    return benefit_id_for(gene, drug)


def _voi_not_valued(category: str) -> str:
    """The value-of-information policy text for a category it declines.

    ONE POLICY, READ WHERE IT IS STATED. `value_of_information.NOT_VALUED`
    declines both polygenic categories -- no stratum gate, no costed
    management change, a tier built on a synthetic null -- and the cohort
    projection and the canonical ledger priced the same rows anyway: $223.3M
    and 5,697 QALYs across 100,000 members for a synthetic male genome with
    every panel elevated, $155.3M of it one flat constant (obesity). Read,
    not copied, so the producer and VOI cannot drift. A renamed category
    raises inside the extractor loop, which fails closed.
    """
    from econ.voi.value_of_information import NOT_VALUED
    return NOT_VALUED[category]


def _prs_superpopulation(ancestry: Any) -> str | None:
    """The 1000 Genomes superpopulation the CAD score's percentile may be placed within (A19): the person's ancestry attribute, only when it is an
    OBSERVATION whose label names one of the five groups. `_ancestry_for_economics` returns unknown for a suppressed or an ambiguous call, and a model
    default or a label outside the five (Ashkenazi, Mediterranean) is never used: the percentile then stays European-centered."""
    if ancestry is None:
        return None
    get = ancestry.get if hasattr(ancestry, "get") else (lambda k, d=None: getattr(ancestry, k, d))
    if not bool(get("is_observation", False)):
        return None
    from risk.prs_ancestry import normalize_population

    return normalize_population(get("value"))


def _prs_findings(prs_summary: dict, ancestry: str | None = None) -> list[dict]:
    """The polygenic rows. `ancestry` is the 1000 Genomes superpopulation the ancestry module named with a call it stands behind (or
    None): for a panel with a within-ancestry table the tier and percentile are then the genome's place among ITS group (`risk/prs_ancestry.py`: the CAD panel since A19, review
    B1 step 3, and the other six panels since A34), because the engine's percentile is European-centered and fills the top of the groups very unevenly (the outcome ledger
    and `prs_panel_fit.json` hold the shares). It needs the panel's `z_score` in `prs_summary`, which a real run does not carry yet (E-165, decided for batch 5).
    The row's `prs_percentile_basis` is the engine's own statement of what its percentile is a percentile OF (`percentile_basis`, E-103, A30);
    a result from before E-103 has none and keeps the label of the normal curve it was read from."""
    out: list[dict] = []
    for panel, info in (prs_summary or {}).items():
        econ = PRS_ECONOMICS.get(panel)
        if econ is None:
            continue
        tier = (info or {}).get("tier")
        pct = (info or {}).get("percentile")
        pct_basis = str((info or {}).get("percentile_basis") or "") or "European-centered normal curve (the engine's analytic percentile)"
        z = (info or {}).get("z_score")
        # a percentile the ancestry calibration made is the person's rank among their nearest reference people already (risk/prs_calibration.py): it is not placed in a group's table again
        if ancestry and z is not None and not (info or {}).get("calibrated"):
            from risk.prs_ancestry import has_table, reference_size, within_ancestry_percentile
            wp = within_ancestry_percentile(z, ancestry, panel) if has_table(panel) else None
            if wp is not None:
                pct = round(wp, 1)
                tier = "High" if wp >= 95 else "Elevated" if wp >= 80 else "Average or below"
                pct_basis = f"within-ancestry: {ancestry} among {reference_size(ancestry, panel)} 1000 Genomes phase 3 samples"
        if tier not in ("Elevated", "High"):
            continue
        ev = f"{panel} polygenic tier: {tier}"
        if pct is not None:
            ev += f" ({ordinal(pct, 'g')} percentile{', ' + pct_basis if pct_basis.startswith('within') else ''})"
        # SEMANTIC IDENTITY, NOT DISPLAY TEXT. Without these the pathway id was
        # derived from `finding`, so rewording "Elevated type-2-diabetes
        # polygenic risk" would silently move the id and break every join that
        # points at it. `panel` is the key `prs_summary` is already keyed on, so
        # it is stable by construction — the same argument that moved the
        # pharmacogenomics extractor off display text.
        rec = _econ_record(
            finding=econ["finding"],
            clinical_benefit=f"{econ['clinical_benefit']} — {econ['intervention']}",
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="moderate", source="Polygenic Risk", recurring=econ["recurring"],
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=ev,
            kind="prs", condition=panel, phenotype=panel,
            # NOT VALUED, BY THE POLICY VOI ALREADY STATES, and refused here
            # rather than in rendering: every consumer reads
            # `economic_refusal`, so the cohort, the ledger and the personal
            # sheet all decline the row. The curated figures stay in the
            # table and are kept beside the refusal by the registry loop.
            not_valued_reason=_voi_not_valued("Polygenic Risk"),
            src=econ.get("src", ""),
        )
        bid = SHARED_BENEFIT_IDS.get(("PRS_ECONOMICS", panel))
        if bid:
            rec["canonical_benefit_id"] = bid
            rec["detection_route"] = "prs_summary"
        # THE NUMERIC PERCENTILE TRAVELS WITH THE ROW (final audit, 2026-10-21, finding C1): the decision this score prices is
        # "when a top-decile score lifts ...", and the percentile existed only inside the display string, so nothing could gate on it
        rec["prs_percentile"] = pct
        rec["prs_percentile_basis"] = pct_basis
        out.append(rec)
    return out


# REMOVED: `_apoe_genotype_from_snps`.
#
# It read rs429358 ALONE and returned "e4-carrier (rs429358 C)" whenever the
# caller supplied no genotype. On WGS benchmark run 02 the canonical path
# returned "not determined" (rs7412 sat under a gVCF reference block), FHIR
# emitted nothing, and this fallback booked an e4 carrier at 0.01773 QALY /
# $1,419 -- one run, three mutually exclusive APOE claims, every artifact
# internally valid.
#
# APOE needs BOTH sites. Economics does not get to reconstruct it from one.
# The canonical state is `core.apoe_state.APOEState`, resolved once in
# `analyze.tier1_lookup` and passed down. If it is unresolved, economics books
# nothing and says so -- an unresolved locus is not a negative result.


def _apoe_findings(apoe_genotype: str | None, snps_df) -> list[dict]:
    geno = apoe_genotype
    confirm = ""
    if not geno or ("4" not in str(geno) and "e4" not in str(geno).lower()):
        return []
    e = APOE_E4_ECONOMICS
    return [_econ_record(
        finding=e["finding"],
        clinical_benefit=f"{e['clinical_benefit']} — {e['intervention']}",
        cost=e["cost"], outcome_value=e["outcome_value"],
        confidence="moderate", source="Genotype", recurring=e["recurring"],
        prevalence=e["prevalence"], qaly_gain=e["qaly_gain"],
        evidence=f"APOE genotype: {geno}{confirm}",
        # SEMANTIC COMPONENTS, so the id survives a reword. Without these the
        # pathway keyed on a slug of the display text, and renaming the finding
        # would have silently minted a new pathway that no longer joined to its
        # own history.
        kind="genotype", gene="APOE", condition="Alzheimer",
        variant=str(geno or ""),
    )]


def _public_input() -> bool:
    """A declared public research genome (core.input_provenance). Public
    reports carry no personal-mode content: no composite signal about the
    donor, no reference to blood-work inputs (release review, 2026-09-28)."""
    try:
        from core.input_provenance import PUBLIC_BENCHMARK, current
        return current().kind == PUBLIC_BENCHMARK
    except (ImportError, AttributeError):     # no provenance module, or a recorded object without `kind`
        return False


def _exercise_longevity_findings(findings: dict) -> list[dict]:
    """Optional findings the caller may supply: low VO2max tier, and a
    longevity percentile to quantify improvement headroom."""
    out: list[dict] = []
    vo2 = str(findings.get("vo2max_tier", "")).lower()
    if vo2 in ("low", "poor", "below average"):
        e = VO2MAX_ECONOMICS
        out.append(_econ_record(
            finding=e["finding"],
            clinical_benefit=f"{e['clinical_benefit']} — {e['intervention']}",
            cost=e["cost"], outcome_value=e["outcome_value"],
            confidence="moderate", source="Exercise / Lifestyle",
            recurring=e["recurring"], prevalence=e["prevalence"],
            qaly_gain=e["qaly_gain"], evidence=f"VO2max tier: {vo2}",
        ))
    pct = findings.get("longevity_percentile")
    # NOT FOR A PUBLIC DONOR (release review, 2026-09-28; CORRECTIONS_LOG
    # C15): the composite is an uncalibrated score, not a finding (18 of 20
    # public genomes read "below median"), and it is valued nowhere; a public
    # report does not print it about an identifiable research participant
    if isinstance(pct, int | float) and 0 <= pct < 50 and not _public_input():
        headroom = 50 - pct  # percentiles of achievable improvement to median
        # NOT MONETIZED, deliberately. This used to be valued at a flat
        # $10,000 per percentile of headroom, which made it the single largest
        # line in the report — on one measured genome it produced $431,000 of
        # claimed benefit and 54% of the entire modeled total. Two independent
        # reasons to stop:
        #
        #   1. The longevity percentile is a COMPOSITE of variants that are
        #      already valued individually elsewhere in this module. Valuing it
        #      too counts the same genotypes a second time.
        #   2. The $10,000/percentile rate had no source. A percentile of a
        #      composite score is not a disease, has no cost of illness, and no
        #      published dose-response converts one into dollars.
        #
        # It stays in the report as a signal worth acting on — it just no
        # longer carries a number the model can be wrong about.
        out.append(_econ_record(
            finding="Below-median longevity composite (improvement headroom)",
            clinical_benefit=(
                f"~{headroom:g} percentile points of headroom to the population "
                f"median. Reported as a signal, not monetized — the composite "
                f"aggregates variants already valued individually above."),
            # A SIGNAL, SO NO FIGURE -- not a figure of zero. Emitted as 0/0
            # it printed "$0 one-time $0" and an expected cost offset of $0
            # beside a caption saying it is not monetized.
            cost=None, outcome_value=None,
            confidence="low", source="Longevity", recurring=False,
            prevalence=0.0, qaly_gain=None,
            evidence=f"Longevity percentile: {pct:g} (not monetized)",
            not_valued_reason=(
                "Reported as a signal, not monetized: the composite "
                "aggregates variants already valued individually, so "
                "valuing it again would count them twice."),
        ))
    return out


def _expanded_pgs_findings(expanded_pgs_result: dict | None) -> list[dict]:
    """Findings from expanded PGS catalog conditions not already in PRS_ECONOMICS."""
    out: list[dict] = []
    if not expanded_pgs_result or not expanded_pgs_result.get("panels"):
        return out
    already_keyed = set(PRS_ECONOMICS.keys())
    for panel_name, info in expanded_pgs_result["panels"].items():
        if panel_name in already_keyed:
            continue
        econ = EXPANDED_PGS_ECONOMICS.get(panel_name)
        if econ is None:
            continue
        tier = (info.get("result") or info).get("tier")
        if tier not in ("Elevated", "High"):
            continue
        pct = (info.get("result") or info).get("percentile")
        ev = f"{panel_name} expanded PGS tier: {tier}"
        if pct is not None:
            ev += f" ({ordinal(pct, 'g')} percentile)"
        out.append(_econ_record(
            finding=econ["finding"],
            clinical_benefit=f"{econ['clinical_benefit']} — {econ['intervention']}",
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="low", source="Expanded Polygenic Score",
            recurring=econ["recurring"], prevalence=econ["prevalence"],
            qaly_gain=econ["qaly_gain"], evidence=ev,
            # UNREACHABLE TODAY, REFUSED ANYWAY. `analyze_expanded_pgs` keys
            # `panels` by condition SLUG ("major_depressive_disorder") while
            # this table is keyed by LABEL, so no production result matches.
            # Re-keying by `info["label"]` is a one-line change and would
            # publish four flat constants ($301.1M across 100,000 members);
            # the refusal is installed first.
            not_valued_reason=_voi_not_valued("Expanded Polygenic Score"),
            src=econ.get("src", ""),
            # SEMANTIC IDENTITY, as `_prs_findings` carries it: the panel key
            # the table is keyed on, not a slug of the finding's prose.
            kind="prs", condition=panel_name, phenotype=panel_name,
        ))
    return out


def _hla_unvalued_reason(econ: dict, gate_reason: str = "", shown: dict | None = None) -> str:
    """Why an actionable HLA row carries no figure, naming what would. `gate_reason` is why no ancestry stratum applied, for a row that is valued per stratum.
    `shown` is the published strata laid side by side when none can be chosen (`hla_b5801_strata.published_strata`): said in words, applied to nobody."""
    why = (f"the published figures are stratified by ancestry and {gate_reason}" if gate_reason
           else "no published source gives a per-carrier expected value")
    from_strata = ""
    if shown:
        from econ.pathways.pgx import hla_b5801_strata as _strata
        from_strata = " " + _strata.unapplied_strata_sentence(shown)
    return (f"Clinically actionable ({econ.get('action_basis') or 'guideline'}"
            f") and not valued: {why}. Valuing it needs "
            f"{'; '.join(econ.get('missing_parameters') or _HLA_TREE_INPUTS)}. "
            f"Reported without a figure, which is not a figure of zero.{from_strata}")


def _hla_unapplied_strata(allele: str, person: Mapping[str, Any] | None) -> dict | None:
    """The published strata side by side for a carrier whose own stratum is not established, or None for an allele that has no stratified analysis. Applied to nobody."""
    if allele != "HLA-B*58:01":
        return None
    from econ.pathways.pgx import hla_b5801_strata as _strata
    from econ.pathways.pgx.pgx_pathways import ABACAVIR_HLA_TYPING_CLFS_81381 as _typing_fee

    p = person or {}
    return _strata.published_strata(age=p.get("age"), sex=p.get("sex"), typing_fee=_typing_fee)


def _hla_stratified_value(allele: str, ancestry: Any, person: Mapping[str, Any] | None) -> tuple[dict | None, str]:
    """(the valuation inside the person's published ancestry stratum, "") or (None, why no stratum applies).

    Only HLA-B*58:01 has a stratified US analysis behind it (Jutkowitz 2017). The confirmatory typing is the CLFS fee for CPT 81381, the price the abacavir row uses."""
    if allele != "HLA-B*58:01":
        return None, ""
    from econ.pathways.pgx import hla_b5801_strata as _strata
    from econ.pathways.pgx.pgx_pathways import ABACAVIR_HLA_TYPING_CLFS_81381 as _typing_fee

    choice = _strata.choose_stratum(ancestry)
    p = person or {}
    return _strata.valuation(choice, age=p.get("age"), sex=p.get("sex"), typing_fee=_typing_fee), choice.reason


def _hla_stratified_evidence(allele: str, drug: str, v: dict) -> str:
    """One sentence for the row, in USD words (a rendered dollar sign must trace to a payload value). It says which drug price the figure rests on."""
    pc = v["per_carrier"]
    net = pc["net_extra_cost_per_carrier"]
    cost_words = f"a net saving of {-net:,.0f} USD" if net < 0 else f"a net cost of {net:,.0f} USD"
    price_words = ("generic febuxostat at CMS NADAC prices of 2026-11-18" if pc["drug_price"]["id"] == "generic_nadac_2026" else "the paper's 2016 brand prices")
    be = v["scenario_cardiovascular_switch_harm"]["breakeven_by_price"]
    # THE SENSITIVITY IS ON THE ROW (the coordinator's ruling, 25 November 2026): the value is about three times higher at the generic price than at the paper's brand price, so the cardiovascular harm that
    # would cancel it is too. Written as deaths per 100 carriers (the same number as a percentage, which the parity audit would read as an unanchored ratio); both numbers are in the payload.
    harm = (f" Not modeled: febuxostat's cardiovascular mortality (CARES and FAST disagree). The carrier's value would be canceled by {be['generic_nadac_2026'] * 100:.2f} extra deaths per 100 carriers "
            f"over the time on treatment at today's generic price ({be['brand_2016'] * 100:.2f} per 100 at the paper's brand price); this books nothing.")
    return (f"{allele} carrier — avoid {drug}; {pc['label']} stratum of Jutkowitz 2017 (PMID 27916277): {pc['qaly_per_carrier']:.3f} QALY and "
            f"{cost_words} per carrier who starts allopurinol (the switch priced as {price_words}, the avoided SJS/TEN hospital cost netted off), "
            "weighted by the chance of starting within the horizon (carried in the payload as p_start)." + harm)


def _hla_findings(hla_result: dict | None, ancestry: Any = None, person: Mapping[str, Any] | None = None) -> list[dict]:
    """Drug-hypersensitivity findings from HLA typing (beyond HLA-B*57:01
    which is already in PGX_ECONOMICS via the PGx pathway).

    A row whose table entry carries no value is emitted with None in every
    monetary and health field and a typed state, so each consumer refuses it
    through `economic_refusal` rather than reading an absent value as zero.

    `ancestry` is the person's ancestry (a `core.person_attribute.PersonAttribute` or its dict) and `person` the observed age and sex. A row whose
    table entry says `stratified_by` "ancestry" is valued only when the ancestry is observed and names a published group; otherwise it stays
    unvalued and says why (`econ.pathways.pgx.hla_b5801_strata`).
    """
    from core.hla_state import canonical_hla_benefit_id
    from econ.pathways.pathway import EconStatus

    out: list[dict] = []
    if not hla_result:
        return out
    carrier_alleles = hla_result.get("carrier_alleles", [])
    for allele in carrier_alleles:
        econ = HLA_ECONOMICS.get(allele)
        if econ is None:
            continue
        v, gate_reason = ((None, "") if econ.get("stratified_by") != "ancestry"
                          else _hla_stratified_value(allele, ancestry, person))
        unvalued = v is None and econ.get("outcome_value") is None
        shown = _hla_unapplied_strata(allele, person) if unvalued and econ.get("stratified_by") == "ancestry" else None
        reason = _hla_unvalued_reason(econ, gate_reason, shown) if unvalued else ""
        rec = _econ_record(
            finding=econ["finding"],
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"] if v is None else v["cost"],
            outcome_value=econ["outcome_value"] if v is None else v["outcome_value"],
            confidence="high" if v is None else "moderate", source="HLA Pharmacogenomics",
            prevalence=econ["prevalence"] if v is None else v["per_carrier"]["carrier_frequency"],
            qaly_gain=econ["qaly_gain"] if v is None else v["qaly_gain"],
            evidence=(f"{allele} carrier — avoid {econ['drug']}" if v is None
                      else _hla_stratified_evidence(allele, econ["drug"], v)),
            # Identity, so this stops keying on its own display text. It
            # arrived as `legacy:hla_a_31_01:hla_a_31_01_carrier_carbamaze...`
            # with gene and condition both empty — the same defect fixed on
            # APOE, the celiac haplotype, the wellness traits and the carrier
            # panel, found here only because no synthetic sample carries an
            # HLA risk allele.
            kind="pgx", gene=allele, drug=econ.get("drug", ""),
            not_valued_reason=reason, src=econ.get("src", ""),
        )
        # Keyed on allele AND drug, so the two carbamazepine alleles stay
        # two benefits, and one allele typed two ways stays one.
        rec["canonical_benefit_id"] = canonical_hla_benefit_id(
            allele, econ.get("drug", ""))
        if unvalued:
            rec.update({
                "registry_basis": "actionable-unvalued",
                "valuation_state": econ.get("valuation_state",
                                            "actionable_but_unvalued"),
                "econ_status": EconStatus.ECON_MISSING_PARAMETER.value,
                "econ_eligible": False,
                "econ_exclusion_reason": reason,
                "clinically_actionable": True,
                "actionability": econ.get("action_basis", ""),
                "missing_parameters": list(econ.get("missing_parameters")
                                           or _HLA_TREE_INPUTS),
                "external_evidence": list(econ.get("evidence", ())),
            })
            if shown is not None:
                # SHOWN, NOT APPLIED: each published stratum's figure, labeled, for a person whose stratum no ancestry establishes. The row's own value fields stay None.
                rec["published_strata_not_applied"] = shown
        elif v is not None:
            # VALUED INSIDE A PUBLISHED STRATUM. The row says which, how the value was derived, the paper's own range, the drug price it rests on (today's US generic price, with the
            # paper's brand price as a labeled scenario) and the one unmodeled change (febuxostat's cardiovascular mortality, where CARES and FAST disagree), carried and not booked.
            rec.update({
                "valuation_state": "valued_in_ancestry_stratum",
                "clinically_actionable": True,
                "actionability": econ.get("action_basis", ""),
                "ancestry_stratum": v["stratum"],
                "stratum_basis": v["stratum_reason"],
                "published_evaluation": "allopurinol_jutkowitz",
                "external_evidence": list(econ.get("evidence", ())),
                "expected_net_monetary_benefit": v["expected_nmb"],
                "hla_stratified_valuation": v,
            })
        out.append(rec)
    return out


def _withheld_value(f: dict) -> tuple[float | None, float | None]:
    """The (outcome_value, qaly_gain) a REFUSED row carries in place of its value.

    None, because the state is "not valued" and a 0 would claim a modeled zero (`EconStatus`: every non-modeled state is distinct
    from zero; `report/validate._check_unvalued_is_not_zero` holds the published surface to the same rule). The withheld figure is
    kept beside it as `curated_outcome_value` / `curated_qaly_gain` where the branch records one. Zero only where the row types its
    own zero, the two `LEGITIMATE_ZERO` states of `econ/monetization_state.py`: ZERO_DECISION_DELTA (the genotype does not change
    care) and a MEASURED_NULL effect (a trial measured it and found none). Not called for `guideline-no-change`, which is declared
    "valued at no change in care ($0)"."""
    if (f.get("decision_state") == "ZERO_DECISION_DELTA"
            or f.get("cea_effect_status") == "MEASURED_NULL"):
        return 0, 0.0
    return None, None


# Actions whose value is a reproductive decision. NOT_VALUED forbids pricing
# these — attaching a figure to an affected birth prices a prospective child —
# but enforcement used to key on the CATEGORY STRING, and a carrier record
# reaches the model labeled "Carrier Screening", not "Family Planning". So the
# HFE C282Y record, whose priced action is partner testing, carried $2,247 and
# nothing objected: the policy was real, the check was looking at the wrong
# field, and the finding routed around it.
#
# Keyed on the action actually being priced, which is the thing the policy is
# about. Detectable only now that identity survives to this point.
_REPRODUCTIVE_ACTION_TOKENS = ("partner testing", "partner screening",
                               "offspring risk", "reproductive risk")


def _is_reproductive_action(clinical_benefit: str) -> bool:
    b = (clinical_benefit or "").lower()
    return any(t in b for t in _REPRODUCTIVE_ACTION_TOKENS)


# Entries in CARRIER_ECONOMICS that are NOT recessive carrier states, and so
# must not be emitted by the carrier panel.
#
# HLA-DQ2/DQ8 is a susceptibility haplotype, not a carrier result — celiac is
# not a recessive condition and there is no such thing as a celiac carrier.
# The gut module already models this haplotype, with the serology decision it
# actually bears on and a semantic pathway id. Emitting it here as well put the
# SAME haplotype on the page twice with byte-identical economics (NMB -$122,
# $361 averted, $500 to act), differing only in how the two tables spell the
# gene — "HLA-DQA1" against "HLA-DQA1/HLA-DQB1", which is precisely why the
# one-gene-one-finding check could not see it.
# Matched by PREFIX: risk/carrier.py also emits "Celiac Disease Susceptibility
# (second-most-common allele)", which is the same haplotype under a second
# variant and must be excluded on the same grounds.
_NOT_A_CARRIER_STATE = ("Celiac Disease Susceptibility",)


def _is_carrier_state(disease: str) -> bool:
    """False for entries that are susceptibility haplotypes, not carrier states."""
    d = (disease or "").strip()
    return not any(d.startswith(x) for x in _NOT_A_CARRIER_STATE)


def _carrier_findings(carrier_result: Mapping[str, Any] | None) -> list[dict]:
    """Carrier economics, entered through exactly one eligibility gate.

    WHAT CHANGED. This used to read the `affected` / `carriers` buckets --
    which encode nothing but allele count -- look the disease string up in
    `CARRIER_ECONOMICS`, and emit a priced record. Zygosity chose between two
    curated columns and nothing else about the biology was consulted, so:

      * a susceptibility allele (PTPN22 R620W) drew a disease anchor and
        $3,705 in BOTH zygosities, identically;
      * a moderate-penetrance missense below the surveillance threshold
        (CHEK2 I157T) drew the generic pathogenic anchor at $3,900, in both;
      * an identity conflict could not block anything, because identity was
        never an input.

    Now every record carries a declared clinical state, actionability, route
    owner, parameter fit and identity status from
    `risk/carrier_clinical.py`, and `EconEligibility.resolve()` decides.
    Arithmetic happens only after that returns eligible. A refused finding
    stays VISIBLE with its status and reason attached -- refused is not zero.
    """
    out: list[dict] = []
    if not carrier_result:
        return out
    for bucket in ("affected", "carriers"):
        for record in (carrier_result.get(bucket) or []):
            if record.get("clinical_state_basis") != "declared":
                # Unmigrated row: no declaration exists, so there is nothing
                # to gate on. `test_no_declared_row_uses_the_legacy_fallback`
                # asserts this is unreachable for the current 50-row panel.
                out.append(_unsupported_carrier_record(
                    record, record.get("disease", "")))
                continue
            for ctx in (record.get("clinical_contexts") or []):
                out.append(_carrier_context_record(record, ctx))
    return out


def _carrier_context_record(record: dict, ctx: dict) -> dict:
    """One (record x clinical context) priced, or refused with a reason."""
    from core.clinical_state import Actionability, ClinicalState, ParameterFit, PathwayOwner
    from econ.pathways.pathway import EconEligibility

    disease = ctx.get("disease", "")
    econ = CARRIER_ECONOMICS.get(disease) or {}
    state = ctx.get("clinical_state", "")
    # WHICH CURATED COLUMN, chosen by ZYGOSITY -- because that is what
    # `CARRIER_ECONOMICS` is actually keyed on. Its two columns are named
    # "affected"/"carrier" but read as homozygous/heterozygous: the VTE
    # "affected" row is literally "Factor V Leiden / Prothrombin homozygous".
    # Selecting on the clinical-state CATEGORY instead sent a dominant
    # homozygote to the heterozygous column, because DOMINANT_RISK_HET is not
    # a recessive-affected state, and silently halved the preserved figure.
    #
    # A hemizygous X-linked call counts as the affected column at one copy,
    # which is the whole point of tracking ploidy.
    dose = record.get("dosage") or 0
    affected = (dose >= 2
                or state == "x_linked_hemizygous_affected")
    suffix = "affected" if affected else "carrier"

    elig = EconEligibility(
        finding_id=ctx.get("context_id", ""),
        identity_status=ctx.get("identity_status", "identity_unknown"),
        evidence_state=str(record.get("evidence_state") or ""),
        clinical_state=ClinicalState(state) if state else ClinicalState.UNCERTAIN,
        actionability=Actionability(ctx.get("actionability", "not_assessed")),
        parameter_fit=ParameterFit(ctx.get("parameter_fit", "not_applicable")),
        owner=PathwayOwner(ctx.get("pathway_owner", "none")),
        evaluating_route=PathwayOwner.CARRIER,
        clinically_actionable=bool(ctx.get("clinically_actionable")),
        canonical_benefit_id=ctx.get("canonical_benefit_id", ""),
        zygosity=("hemi" if state == "x_linked_hemizygous_affected"
                  else "hom" if dose >= 2 else "het"),
        policy_exclusion=(
            "superseded by the gene-level compound state "
            + repr(ctx["superseded_by"])
            + ": valuing this allele separately would count one condition "
              "twice" if ctx.get("superseded_by") else ""),
    )
    eligible, status, reason = elig.resolve()

    # Curated figures are PRESERVED whether or not they are booked. Zeroing a
    # value and erasing the evidence that one was ever computed are different
    # acts, and only the first is intended.
    curated_value = econ.get("outcome_" + suffix)
    curated_qaly = econ.get("qaly_" + suffix)
    cost = econ.get("cost_" + suffix, 0) or 0

    rec = _econ_record(
        finding=(econ.get("finding_" + suffix)
                 or (disease + " " + ("affected" if affected else "carrier")
                     + " -- " + state)),
        clinical_benefit=(econ.get("clinical_benefit_" + suffix)
                          or ctx.get("actionability_basis", "")),
        # NOT ELIGIBLE MEANS NO PRICE, NOT A PRICE OF ZERO. Coercing to 0.0
        # here is what made a heterozygous carrier render as "$0 -- one-time --
        # $0", which asserts that the intervention costs nothing and is worth
        # nothing. The engine's actual conclusion is that no personal-health
        # pathway exists to price; None carries that through to the renderer,
        # which prints an em dash.
        cost=cost if eligible else None,
        outcome_value=(curated_value or 0) if eligible else None,
        confidence=("high" if affected else "moderate") if eligible else "n/a",
        source="Carrier Screening",
        kind="carrier", gene=record.get("gene", ""),
        variant=record.get("variant", ""), condition=disease,
        declared_coi_key=(_carrier_coi_key(disease) if eligible else None),
        prevalence=econ.get("prev_" + suffix, 0.0) or 0.0,
        qaly_gain=(curated_qaly or 0.0) if eligible else None,
        evidence=(record.get("gene", "?") + " " + record.get("variant", "")
                  + " -- " + state),
        not_valued_reason=("" if eligible else reason),
    )
    # The canonical economic contract, carried on the record so no downstream
    # step has to re-derive it -- or, as happened before, override it from a
    # display string.
    rec.update({
        "econ_status": status.value,
        "econ_eligible": eligible,
        "econ_exclusion_reason": reason,
        "canonical_benefit_id": ctx.get("canonical_benefit_id", ""),
        "clinical_state": state,
        "actionability": ctx.get("actionability", ""),
        "pathway_owner": ctx.get("pathway_owner", ""),
        "parameter_fit": ctx.get("parameter_fit", ""),
        "identity_status": ctx.get("identity_status", ""),
        "canonical_variant_id": ctx.get("canonical_variant_id", ""),
        "clinical_context_id": ctx.get("context_id", ""),
        "clinically_actionable": bool(ctx.get("clinically_actionable")),
        "superseded_by": ctx.get("superseded_by", ""),
        "curated_outcome_value": curated_value,
        "curated_qaly_gain": curated_qaly,
        "unmet_requirements": list(ctx.get("unmet_requirements") or []),
        # An explicit unmodeled state is NOT an estimate of zero.
        "is_zero_estimate": status.is_zero_estimate,
    })
    return rec


def _carrier_coi_key(disease: str):
    """The DECLARED economic anchor for a carrier condition.

    Read from `risk.carrier.CARRIER_COI_KEY` rather than inferred from the
    finding's display text. Substring-scanning a human-readable label is how a
    record its own extractor had refused to price came back valued, because the
    label happened to contain "cystic fibrosis".
    """
    try:
        from risk.carrier import coi_key_for_disease
        return coi_key_for_disease(disease)
    except (ImportError, KeyError):     # KeyError: an undeclared disease, which the caller records as unsupported
        return None


def _unsupported_carrier_record(record: dict, disease: str) -> dict:
    """A visible record for a carrier condition with no economic anchor.

    Carries `not_valued_reason`, so the registry guard added for the
    reproductive leak keeps it at zero and records why. Unsupported is a
    stated position here, not an absence of output.
    """
    # PRESERVE ANY CURATED FIGURE, even here. A disease can have a
    # CARRIER_ECONOMICS entry and still arrive on this path when its row is
    # unmigrated, and dropping the curated figure would erase the evidence
    # that a value was ever computed -- the same defect fixed in c5ec421 for
    # the no-declared-anchor branch.
    _econ = CARRIER_ECONOMICS.get(disease) or {}
    _suffix = "affected" if (record.get("dosage") or 0) >= 2 else "carrier"
    return _econ_record(
        finding=f"{disease} carrier — no economic anchor",
        clinical_benefit=("Reported clinically; no cost-of-illness anchor is "
                          "declared for this condition"),
        cost=0.0, outcome_value=0.0, qaly_gain=0.0,
        confidence="n/a", source="Carrier Screening",
        variant=record.get("variant", ""), condition=disease,
        declared_coi_key=None,
        not_valued_reason=(
            f"No economic anchor is declared for {disease!r}. This is an "
            f"explicit unmodeled state, not an estimate of zero: no "
            f"cost-of-illness parameter in the closed vocabulary applies, so "
            f"no defensible value can be computed."),
        evidence=f"{record.get('gene', '')} {record.get('variant', '')}".strip(),
    ) | {"curated_outcome_value": _econ.get("outcome_" + _suffix),
         "curated_qaly_gain": _econ.get("qaly_" + _suffix)}


# WHICH CANONICAL BENEFIT EACH INTERACTION TITLE DETECTS.
#
# Declared, because the alternative was measured and it double-counted. One
# HFE C282Y homozygote produced two economic records -- $1,560 from the
# carrier route and $1,560 from here -- and the deduplication keyed on
# `finding.lower().split("-")[0]`, so "hfe c282y homozygous" and
# "hfe c282y/c282y" never collided. Both routed to the same 'IronOverload'
# anchor and both were booked: $3,120 for one genotype.
#
# The fix is not to normalize the two strings. Two routes detecting one
# clinical benefit must SAY they are describing one benefit, and a display
# label is not an identifier. `pgx/interactions.py` fires on any C282Y
# homozygote and both rsIDs are standard chip content, so this was reachable
# rather than theoretical.
INTERACTION_BENEFIT_IDS: dict[str, str] = {
    "HFE C282Y Homozygous — Classical Hemochromatosis Risk":
        "benefit:ctx:HFE-HH1:recessive_affected",
    "HFE Compound Heterozygous (C282Y/H63D)":
        "benefit:compound:HFE:HFE:p.C282Y+HFE:p.H63D",
}


def _interaction_findings(interactions_result: dict | None) -> list[dict]:
    """Economic findings from compound multi-variant interactions."""
    out: list[dict] = []
    if not interactions_result:
        return out
    for finding in (interactions_result.get("findings") or []):
        title = finding.get("title", "")
        econ = INTERACTION_ECONOMICS.get(title)
        if econ is None:
            continue
        rec = _econ_record(
            finding=econ["finding"],
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="moderate" if finding.get("severity") == "high" else "low",
            source="Compound Interaction",
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=f"{title} (severity: {finding.get('severity', 'unknown')})",
            # Carried, so the registry loop can read what the source declares
            # about itself and the consumers can read a declared refusal.
            # Neither left the table before, so nothing could act on them.
            src=econ.get("src", ""),
            not_valued_reason=econ.get("not_valued_reason", ""),
            # SEMANTIC IDENTITY: the table key the economics are looked up by.
            # No `gene`: the two MTHFR genotypes are two pathways, and a gene
            # symbol alone would give the ledger one key for both.
            kind="interaction", condition=title,
        )
        bid = INTERACTION_BENEFIT_IDS.get(title, "")
        if bid:
            # Detection is welcome; a second benefit for the same clinical
            # state is not. The dedup below collapses on this id and keeps the
            # record that came through the canonical eligibility gate.
            rec["canonical_benefit_id"] = bid
            rec["detection_route"] = "compound_interaction"
        out.append(rec)
    return out


# Addiction and top-drug findings are surfaced as HYPOTHETICAL / AWARENESS
# rather than counted as value. See _addiction_findings for why.
HYPOTHETICAL_SOURCES = ("Addiction Genetics", "Top-Drugs PGx Screen")


def _match_econ_category(table: dict, category: str) -> dict | None:
    """Resolve a module's verbose category label against a short econ key.

    THE BUG THIS FIXES. The lookup was exact. ``ADDICTION_ECONOMICS`` is keyed
    "Alcohol", "Opioid", "Nicotine"; the module emits
    "Alcohol — Metabolism & Dependence", "Opioid & Endogenous-reward",
    "Nicotine & Stimulant". Every lookup returned None and the whole panel
    produced nothing — while being fully plumbed at every other layer, right
    down to a registered condition anchor and an evidence haircut. Nothing
    failed; a wired module was simply silent, which is why no test caught it.
    """
    if not category:
        return None
    if category in table:
        return table[category]
    head = category.split("—")[0].split("&")[0].strip()
    for key, val in table.items():
        if key.lower() == head.lower() or head.lower().startswith(key.lower()):
            return val
    return None


def _addiction_findings(addiction_result: dict | None) -> list[dict]:
    """Addiction-panel economics, reported as hypothetical rather than valued.

    This panel was dead: three independent string mismatches (the category
    lookup above, an impact filter expecting "clinically_useful" against the
    module's "clinically-relevant", and a tier filter in the personal path).
    Repairing them resurrects real findings — but most of what they support is
    *awareness*, not a costed intervention: a CRHR1 stress-reactivity locus has
    no genotype-contingent action, and CHRNA5 cannot condition on smoking status
    because the module takes none.

    So the records are emitted with ``basis="hypothetical"`` and a zero
    contribution to every dollar total. They appear in the report, labeled, so
    the panel stops being invisible without inflating anything.
    """
    out: list[dict] = []
    if not addiction_result or not addiction_result.get("available"):
        return out
    seen_cats: set = set()
    for finding in (addiction_result.get("findings") or []):
        # Accept both spellings. The hyphenated form is what the module emits.
        if str(finding.get("impact", "")).replace("-", "_") not in (
                "susceptible", "clinically_useful", "clinically_relevant"):
            continue
        cat = finding.get("category", "")
        if not cat or cat in seen_cats:
            continue
        econ = _match_econ_category(ADDICTION_ECONOMICS, cat)
        if econ is None:
            continue
        seen_cats.add(cat)
        gene = finding.get("gene", "")
        rec = _econ_record(
            finding=f"{gene} — {econ['finding']}",
            clinical_benefit=econ["clinical_benefit"],
            # Zeroed on purpose: surfaced, not valued.
            cost=econ["cost"], outcome_value=0,
            confidence="moderate" if finding.get("confidence") == "high" else "low",
            source="Addiction Genetics",
            # Identity carried, not left to be parsed back out of
            # the display name downstream.
            kind="addiction", gene=gene,
            prevalence=econ["prevalence"], qaly_gain=0.0,
            evidence=f"{gene} {finding.get('genotype', '')} — {finding.get('verdict', '')}",
        )
        # THE PANEL'S CURATED MODEL STAYS ON THE ROW, NEVER IN A DOLLAR TOTAL (project, 2026-11-29: "fix ALL hidden values that are
        # calculated"; inventory HV-44). Every other refusal branch keeps the figure it withholds (`curated_outcome_value`, `curated_qaly_gain`)
        # so the report can show what the model computes beside the reason it is not counted; this one zeroed the figures where the record is
        # emitted, so nothing downstream could, and page 4 told the reader there was "no model yet" for a panel that holds one per category.
        # The row stays `hypothetical` with no outcome value of its own; these keys are read only by the projected-value layer, which shows
        # the value as a held model, never summed.
        rec["curated_outcome_value"] = econ["outcome_value"]
        rec["curated_qaly_gain"] = econ["qaly_gain"]
        rec["curated_source"] = econ["src"]
        out.append(rec)
    return out


#: Markers a curated entry uses to declare that its own citation cannot
#: support the figure beside it. Matched on the `src` field, which is
#: where the declaration lives.
_GENRE_MISMATCH_MARKERS = ("SOURCE-GENRE MISMATCH", "MISATTRIBUTED")


def _src_declares_genre_mismatch(finding: dict) -> bool:
    """Does this finding's own source say it cannot carry this value?"""
    src = str(finding.get("src") or finding.get("source_citation") or "")
    return any(m in src.upper() for m in _GENRE_MISMATCH_MARKERS)


def _g6pd_not_valued() -> str:
    """Why the curated G6PD figure is not published, in the modeled total's
    own words (DRD2_BDNF_G6PD_FLAT_CONSTANTS_UNADJUDICATED, 2026-10-21).

    DRD2, BDNF and LRRK2 reach a guideline no-change refusal in the registry
    loop; G6PD, the one flat constant left on this panel, reached the ledger
    as an EXPECTED_COST_OFFSET of the raw $20,000 and the report as a 133:1
    ROI. `econ.modeled_total.UNANCHORED_ACTIONABLE` already records that no
    economic evaluation of G6PD-guided prescribing is registered and the chance
    of exposure is not sourced; read, not copied, so the two cannot drift.
    """
    from econ.totals.modeled_total import UNANCHORED_ACTIONABLE
    return ("Reported without a dollar figure. The curated per-carrier figure "
            "is a flat constant applied to every carrier, with no exposure "
            "probability and no effect size, and the repository's own "
            "decision model records the gap: " + UNANCHORED_ACTIONABLE["G6PD"]
            + ".")


def _metal_oxidative_findings(metal_oxidative_result: dict | None) -> list[dict]:
    out: list[dict] = []
    if not metal_oxidative_result:
        return out
    seen_genes: set = set()
    for pred in (metal_oxidative_result.get("predictions") or []):
        gene = ""
        cv = pred.get("clinical_variant")
        if cv:
            gene = cv.get("gene", "")
        if not gene:
            gene = pred.get("econ_gene", "")
        # CARRIAGE GATE. This used to recover the gene by substring-matching
        # the priced-gene names against the trait DISPLAY STRING, which is
        # emitted for every genotype. A non-carrier therefore resolved to the
        # gene and was handed a row headed "LRRK2 G2019S carrier" (and, for
        # G6PD, a live $20,000 benefit). metal_oxidative.py already states the
        # rule -- "Only attached when the risk allele is actually present, so
        # negative calls ... are never exported" -- and this consumer was the
        # path that ignored it. Price carriage, never prose.
        dose = pred.get("risk_allele_dose")
        if dose is None and cv:
            dose = cv.get("dose")
        if not gene or gene in seen_genes:
            continue
        if dose is None or dose < 1:
            continue
        econ = METAL_OXIDATIVE_ECONOMICS.get(gene)
        if econ is None:
            continue
        seen_genes.add(gene)
        out.append(_econ_record(
            finding=econ["finding"],
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="moderate" if pred.get("confidence") == "high" else "low",
            source="Metal/Oxidative",
            # Identity carried, not left to be parsed back out of
            # the display name downstream.
            kind="metal", gene=gene,
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=f"{pred.get('trait', '')} — {pred.get('result', '')}",
            not_valued_reason=_g6pd_not_valued() if gene == "G6PD" else "",
        ))
    return out


def _mr_findings(mr_result: dict | None) -> list[dict]:
    """Economic findings from Mendelian randomization: causal risk → cost.

    ONE ROW PER OUTCOME, AND IT IS THE LARGEST (E-368, 2026-11-26). The outcome's slot was taken when a row was first SEEN, before the
    ``avoidable_cost < 100`` test, so an exposure barely above RR 1.0 that then failed that test still held the slot and hid every later
    row for the outcome. On a public genome whose LDL to coronary artery disease row moved from RR 0.55 (skipped before the slot was taken)
    to RR 1.01 (excess cost $85, under $100), BMI to coronary artery disease (RR 1.14, $1,190) left the economic findings while the
    report's own MR table still printed it: a silent drop. First come was arbitrary too (the library lists LDL before BMI, so a row of
    RR 1.05 beat a later one of RR 1.14). A row now takes the slot only if it passes every test, and the row with the largest avoidable
    cost keeps it (a tie goes to the earlier row), whatever order the library lists the exposures in. The rows come out in the order
    their exposures appear in the findings. No row is valued from here (`_MR_NOT_VALUED`), so no priced figure moves with this choice.
    """
    out: list[dict] = []
    findings = (mr_result or {}).get("findings") or []
    for position, b in sorted(mr_attributable_burdens(mr_result).items()):
        if not b.get("kept"):
            continue                                         # no cost row, under $100, or a larger row of the outcome keeps the slot
        f = findings[position]
        outcome, exposure, rr = b["outcome"], b["exposure"], b["rr"]
        excess_risk, avoidable_cost, qaly = b["excess_risk"], b["burden"], b["qaly"]
        # THE WORDS FOLLOW THE SIGN OF THE PERSON'S EXPOSURE SCORE (E-108, 2026-11-26). Every row used to say "elevated {exposure}" and "Reduce {exposure} exposure", but an exposure with a NEGATIVE
        # MR effect (SHBG to type 2 diabetes, coffee consumption to coronary artery disease) has RR above 1 only when the genetic score is LOW (z -1.01 for SHBG, RR 1.50), so the sentence said the
        # opposite of the data. The producer's signed `exposure_z` decides; a row without one (a synthetic or older row) falls back on the sign of the MR effect, and a row with neither stays "elevated".
        z = f.get("exposure_z")
        low = z < 0 if isinstance(z, int | float) else (f.get("mr_beta") or 0) < 0
        row = _econ_record(
            finding=f"MR: {'low' if low else 'elevated'} {exposure} → {outcome} (RR {rr:.2f})",
            clinical_benefit=(f"Raise {exposure} exposure toward the average to lower {outcome} risk" if low
                              else f"Reduce {exposure} exposure to lower {outcome} risk"),
            cost=500, outcome_value=avoidable_cost,
            confidence="moderate", source="Mendelian Randomization",
            prevalence=b["baseline_10yr"], qaly_gain=qaly,
            # The provenance and the refusal were installed before this loop
            # could admit a production finding (it compared with "computed",
            # which `analyze_mr` never emits, until 2026-11-13), so an
            # attributable burden is never published as an averted cost.
            src=b["src"], not_valued_reason=_MR_NOT_VALUED,
            evidence=(f"{exposure} → {outcome}: RR {rr:.2f}, "
                      f"excess 10yr risk {excess_risk:.3f} ({f.get('n_used', 0)} instruments)"),
            # SEMANTIC IDENTITY: the outcome (one row per outcome, see `kept`)
            # and the exposure, not a slug of "MR: elevated ... (RR 1.40)",
            # which moved with the relative risk printed in it.
            kind="mr", condition=outcome, phenotype=exposure,
        )
        row["mr_excess_risk"] = round(excess_risk, 6)        # the chance inside the burden (E-128): a projection must not weight it again
        out.append(row)
    return out


def mr_attributable_burdens(mr_result: dict | None) -> dict[int, dict]:
    """Every computed MR row's attributable burden, keyed by the position of its finding, and which row the economic findings keep (HV-67).

    For an "ok" row with RR above 1 whose outcome has a cost row: the burden `(RR - 1) x 10-year baseline risk x cost of illness`, its QALY
    loss, and `kept` for the one row per outcome that `_mr_findings` lists (the largest with any burden, a tie to the earlier row, E-368; R-07 removed the $100 floor). A row
    whose outcome has no cost row carries `no_cost_row`. Rows of one outcome overlap and are not additive; only the listed row reaches the
    projected layer (a term of its labeled total), and the others reach no total. The MR
    page shows each one with its label (project, 2026-11-29: "fix ALL hidden values that are calculated"); before, the smaller rows of a shared outcome were computed and dropped, and an outcome with no cost row got nothing said.
    """
    out: dict[int, dict] = {}
    for position, f in enumerate((mr_result or {}).get("findings") or []):
        if f.get("status") != _MR_STATUS_COMPUTED:
            continue
        if f.get("economic_row") is False:
            continue                                         # a pair the library lists for information only (E-114: iron status and coronary disease, a borderline estimate for an exposure nobody is advised to raise)
        rr = f.get("outcome_relative_risk")
        if rr is None or rr <= 1.0:
            continue
        b = {"outcome": f.get("outcome", ""), "exposure": f.get("exposure", ""), "rr": rr}
        # EXACT NAME, NOT A SUBSTRING: see `_MR_OUTCOME_KEY`.
        oc = _mr_outcome_costs(b["outcome"])
        if oc is None:
            out[position] = {**b, "no_cost_row": True}
            continue
        excess_risk = (rr - 1.0) * oc["baseline_10yr"]
        out[position] = {**b, "excess_risk": excess_risk, "burden": round(excess_risk * oc["cost"]), "qaly": round(excess_risk * oc["qaly_loss"], 2),
                         "baseline_10yr": oc["baseline_10yr"], "cost": oc["cost"], "qaly_loss": oc["qaly_loss"], "src": oc.get("src", ""),
                         "kept": False}
    best: dict[str, int] = {}
    for position, b in out.items():                          # positions ascend, so a tie keeps the earlier row
        if b.get("no_cost_row") or (b["burden"] <= 0 and not b["qaly"]):       # R-07: no $100 floor; a row with any burden or QALY loss is listed
            continue
        if b["outcome"] not in best or out[best[b["outcome"]]]["burden"] < b["burden"]:
            best[b["outcome"]] = position
    for position in best.values():
        out[position]["kept"] = True
    return out


def _neurochemistry_findings(neurochemistry_result: dict | None) -> list[dict]:
    """Economics for the neurochemistry panel.

    THREE STRING BUGS LIVED HERE, all silent. (1) The ``impact`` guard below
    read a key the module never emitted, so it never fired and a wild-type
    genotype reporting "None specific." was priced at the gene's full value.
    (2) The table lookup was exact, so the DRD2 entry never matched: the module
    emits the gene as "DRD2/ANKK1" (the Taq1A locus spans both) while the table
    is keyed "DRD2", meaning that finding was never priced at all. (3) The
    ``evidence`` line read ``verdict`` — a real key on *addiction_genetics*
    findings, from which this block was copy-pasted, but never emitted by
    neurochemistry. Every evidence string was silently truncated to
    "COMT AG — ". The neurochemistry equivalent is ``phenotype``.

    Fixing (1) took two passes: adding the field caught DRD2 and OPRM1, whose
    reference genotype asks for nothing, but COMT and BDNF kept defaulting to
    "informative" and stayed priced on the reference genotype. See ``_find``
    in neurochemistry.py for the discriminator.

    None of the three failed loudly. Two inflated the total, one suppressed a
    line, and the only way to see any of them was to compare the table's keys
    against the strings the module actually produces.
    """
    out: list[dict] = []
    if not neurochemistry_result or not neurochemistry_result.get("available"):
        return out
    seen: set = set()
    for finding in (neurochemistry_result.get("findings") or []):
        if finding.get("impact") in ("neutral",):
            continue
        gene = finding.get("gene", "")
        if not gene or gene in seen:
            continue
        # Match on the primary symbol so a compound locus label still resolves.
        econ = NEUROCHEMISTRY_ECONOMICS.get(gene) or NEUROCHEMISTRY_ECONOMICS.get(
            gene.split("/")[0].strip())
        if econ is None:
            continue
        seen.add(gene)
        out.append(_econ_record(
            finding=f"{gene} {finding.get('name', '')} — {econ['finding']}",
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="low", source="Neurochemistry",
            src=econ.get("src", ""),
            # Identity carried, not left to be parsed back out of
            # the display name downstream.
            kind="neurochem", gene=gene,
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=f"{gene} {finding.get('genotype', '')} — "
                     f"{finding.get('phenotype', '')}",
        ))
    return out


def _urologic_findings(urologic_result: dict | None) -> list[dict]:
    out: list[dict] = []
    if not urologic_result or not urologic_result.get("available"):
        return out
    seen_cats: set = set()
    for finding in (urologic_result.get("findings") or []):
        if finding.get("impact") in ("normal", "typical"):
            continue
        cat = finding.get("category", "")
        if not cat or cat in seen_cats:
            continue
        econ = UROLOGIC_ECONOMICS.get(cat)
        if econ is None:
            continue
        seen_cats.add(cat)
        rec = _econ_record(
            finding=f"{finding.get('gene', '')} — {econ['finding']}",
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="low" if finding.get("confidence") != "high" else "moderate",
            source="Urologic/GU",
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=f"{finding.get('trait', '')} — {finding.get('result', '')}",
        )
        bid = SHARED_BENEFIT_IDS.get(("UROLOGIC_ECONOMICS", cat))
        if bid:
            rec["canonical_benefit_id"] = bid
            rec["detection_route"] = "urologic"
        out.append(rec)
    return out


def _clinical_variant_findings(clinical_variants_result: Mapping[str, Any] | None,
                               observed_age: float | None = None,
                               sex: str | None = None
                               ) -> list[dict]:
    """Economics for ClinVar P/LP variants in ACMG actionable genes."""
    out: list[dict] = []
    if not clinical_variants_result or not clinical_variants_result.get("available"):
        return out
    seen_genes: set = set()
    for v in (clinical_variants_result.get("findings") or []):
        sig = (v.get("significance") or "").lower()
        if "pathogenic" not in sig:
            continue
        gene = (v.get("gene") or "").upper()
        if not gene or gene in seen_genes:
            continue
        anchor = _ga.anchor_for(gene)
        if anchor is None:
            # No defensible condition anchor. The finding is reported by the
            # clinical-variant panel either way; what is withheld is the dollar
            # figure. Previously an unmapped gene silently produced nothing here
            # and a generic-bucket figure elsewhere.
            continue
        seen_genes.add(gene)
        zyg = v.get("zygosity", "heterozygous")

        # PENETRANCE AND EFFECTIVENESS, APPLIED.
        #
        # This block used to pass the curated `qaly_gain` straight through with
        # `prevalence=0.005` attached, and the parallel block in
        # analyze_personal_economics passed the same field through with no
        # weighting at all. Two consumers of one undocumented field, 200x apart
        # on the same gene in the same run — 4.0 QALYs raw against 4.0 x 0.005.
        #
        # Both were wrong in opposite directions. 0.005 is a POPULATION
        # frequency (the field documentation calls it "payer scaling"), and
        # multiplying one identified carrier's benefit by the population rate of
        # carrying the finding answers a question nobody asked. The other omitted
        # penetrance and effectiveness entirely, so it answered "QALYs if you
        # have the disease and treatment is perfect".
        #
        # What an identified carrier's expected benefit actually needs:
        #   penetrance (ascertainment-corrected) x effectiveness x decrement
        # The decrement comes from the registry via the condition anchor, so it
        # is tiered and appears in the tornado.
        # THE SAME INPUTS AS THE POOLED ENGINES (audit round 7, A5): the
        # window's own verified quote for the person's sex where one exists,
        # not the anchor's figure, and no second ascertainment correction on
        # a quote that is already the incidental-carrier risk.
        # ONE BASIS PER GENE (A18): the gene's tabled estimate as published, else the anchor's literature figure times the
        # registered ascertainment multiplier; the same resolver as the pooled engines and the value-of-information collector
        from econ.methods.pool_inputs import refusal_reason as _pool_refusal
        from econ.parameters import penetrance_table as _pt
        _res = _pt.resolve(gene, sex, literature=float(anchor["penetrance"]))
        p_corr = float(_res.value)
        p_lit = float(_res.literature) if _res.literature is not None else p_corr
        _refused = _pool_refusal(gene, anchor["coi_key"], sex, observed_age)

        # HORIZON CONVERSION, WIRED. `econ/penetrance_horizon.py` was built
        # to stop a cumulative-risk-to-an-age figure being priced as the
        # probability of the event over a 10-30 year window, and nothing
        # called it -- so the defect it fixes was still live. This is the
        # same shape as the ledger gene gate: a capability with no path
        # reaching it changes no number.
        #
        # It converts only where the quoted age was VERIFIED at the primary
        # record and a real age is available. PALB2 and the four Lynch
        # genes qualify; BRCA1, BRCA2, LDLR, APOB and PCSK9 do not, and
        # they keep the unconverted figure with the reason recorded rather
        # than a guessed window. Refusing to convert leaves the previous
        # behavior in place, which is why the reason is carried forward.
        # NO AGE REACHES THIS FUNCTION, and that is the honest state rather
        # than an oversight to route around. The conversion needs a real
        # age, a model default must not produce a person-specific risk, and
        # `_acmg_findings` is not given one. So the conversion REFUSES here
        # and says so on the record -- which is the point of wiring it: the
        # module was correct and uncalled, so the defect it describes was
        # invisible. Called and refusing, the defect is on the page.
        _person_age = observed_age
        _pen_window_note = ""
        _h_personal = personal_horizon_years()
        try:
            from econ.methods.penetrance_horizon import to_horizon as _to_horizon
            _p_h, _why = _to_horizon(gene, p_corr,
                                     _h_personal, _person_age)
            if _p_h is not None:
                _pen_window_note = (
                    f"penetrance {p_corr:.3f} quoted to an age, converted "
                    f"to {_p_h:.3f} over {_h_personal:g}y "
                    f"({_why[:80]})")
                p_corr = _p_h
            else:
                _pen_window_note = (
                    f"penetrance NOT converted to the model horizon: "
                    f"{_why}. The figure is a cumulative risk to an age "
                    f"and is priced over "
                    f"{_h_personal:g} years, which overstates "
                    f"the events reachable in that window.")
        except (ImportError, TypeError, ValueError, ArithmeticError):     # inputs it cannot use: not a number, a risk of 1
            _pen_window_note = ""
        # THE SAME PREPARATION AS THE ENGINES (audit round 8, F and L): the
        # risk over the protocol's years inside the window and the cost of
        # those procedures, or the same refusal. This table priced the
        # lifetime protocol ($40,784 "one-time" for MLH1 at 40) beside a
        # reference case that charged ten years of it.
        _cost = anchor["cost"]
        _cost_basis = ""
        if not _refused:
            from econ.methods.pool_inputs import prepare as _prep
            _k, _x, _ = _prep([{"kind": "coi", "label": gene, "gene": gene,
                                "coi_key": anchor["coi_key"],
                                "p_event": float(anchor["penetrance"])}],
                              sex=sex, age=observed_age,
                              horizon=_h_personal)
            if _x:
                _refused = _x[0]["reason"]
            elif _k and not _k[0].get("pool_unconverted"):
                p_corr = float(_k[0]["p_event"])
                _pen_window_note = _k[0].get("penetrance_note", _pen_window_note)
                if _k[0].get("intervention_basis") == "protocol_schedule_in_window":
                    _cost = float(_k[0]["intervention"])
                    _cost_basis = _k[0].get("intervention_note", "")
        rrr = float(anchor["rrr"])
        decrement = _qaly_decrement_for(anchor["coi_key"])
        zyg_factor = 0.50 if "homo" in str(zyg).lower() else 0.25

        # A SEX-SPECIFIC PART OF THE ACTION IS NAMED FOR THE SEX IT FITS
        # (2026-09-27): a man's MSH2 row read "Annual colonoscopy +
        # gynecologic surveillance". With sex unresolved both are named.
        _cb = anchor["clinical_benefit"]
        _sx = str(sex or "").strip().lower()[:1]
        if anchor.get("clinical_benefit_male"):
            if _sx == "m":
                _cb = anchor["clinical_benefit_male"]
            elif _sx != "f":
                _cb = (f"{anchor['clinical_benefit_male']} (and the "
                       f"gynecologic part if female: {anchor['clinical_benefit']})")
        _rec = _econ_record(
            finding=f"{anchor['finding']} ({zyg})",
            clinical_benefit=_cb,
            cost=_cost,
            outcome_value=anchor["outcome_value"] * zyg_factor,
            # THE CITATION WAS ALREADY THERE AND WAS NOT PASSED. Each gene
            # anchor carries `src` -- BRCA1 is Manchanda et al. (2015) J
            # Natl Cancer Inst (PMID:25435542) -- and this call sent the
            # bare string "Clinical Variant (ClinVar)", which
            # `finding_provenance` reads as a
            # curated row with no citation and tiers "unresolved". That
            # string is absent from TIER_CEILING, so it fell through to
            # UNRESOLVED and dragged health_effect down with it despite
            # being established. One unthreaded field, two dimensions.
            confidence="high",
            source=(anchor.get("src") or "Clinical Variant (ClinVar)"),
            clinvar_significance=str(v.get("significance") or ""),
            zygosity=str(zyg or ""),
            penetrance_horizon_note=_pen_window_note,
            # Refused for THIS person by the rule the pooled engines apply,
            # so no curated twin survives the refusal downstream.
            not_valued_reason=(f"Not priced for this person: {_refused}."
                               if _refused else ""),
            prevalence=p_corr * rrr,
            qaly_gain=decrement,
            gene=gene, condition=anchor["coi_key"],
            variant=f"{v.get('ref', '')}{v.get('pos', '')}",
            # `kind` is what makes _pathway_ids emit a SEMANTIC id
            # ("monogenic:mlh1:colorectal") instead of a slug of the display
            # name. Without it the curated record and its parametric twin got
            # different ids for the same variant, so the payload could not join
            # them and rendered one gene as two monetized findings.
            kind="monogenic",
            pool_hint=gene,
            evidence=(f"{gene} {v.get('ref', '')}{v.get('pos', '')} → ClinVar "
                      f"{sig}; penetrance "
                      + (f"{p_corr:.2f} as published ({_res.basis.value}; the anchor's {p_lit:.2f} is not used)"
                         if _res.multiplier is None
                         else f"{p_lit:.2f} corrected to {p_corr:.2f} ({_res.basis.value})")
                      + f" "
                      f"× RRR {rrr:.2f} × {decrement:.2f} QALY "
                      f"({anchor['coi_key']} registry decrement)"),
        )
        # The QALY figure is the loss per case AVOIDED (the registry
        # decrement), not the expected gain; say so where it is shown.
        _rec["qaly_per_case"] = True
        if _cost_basis:
            # a present value of the procedures in the window, not a
            # one-time charge (round 8, L); the schedule is carried beside
            _rec["cost_basis"] = f"{_h_personal:g}-year schedule, present value"
            _rec["intervention_cost_basis"] = _cost_basis
        out.append(_rec)
    return out


def _phewas_findings(phewas_result: dict | None) -> list[dict]:
    """Economics for extreme-tier PheWAS biomarker predictions."""
    out: list[dict] = []
    if not phewas_result:
        return out
    seen_cats: set = set()
    for h in (phewas_result.get("headline") or []):
        cat = h.get("category", "")
        if not cat or cat in seen_cats:
            continue
        econ = PHEWAS_CATEGORY_ECONOMICS.get(cat)
        if econ is None:
            continue
        tier = h.get("tier", "")
        if tier not in ("Very High", "Very Low", "High", "Low"):
            continue
        seen_cats.add(cat)
        out.append(_econ_record(
            finding=f"{h.get('trait', cat)} — {econ['finding']}",
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="low", source="PheWAS Biomarker",
            prevalence=0.10, qaly_gain=econ["qaly_gain"],
            evidence=(f"{h.get('trait', '')} predicted {h.get('predicted_value', '')} "
                      f"{h.get('unit', '')} (p{h.get('percentile', '')} — {tier})"),
            not_valued_reason=_PHEWAS_NOT_VALUED,
            # SEMANTIC IDENTITY: the category (one row per category, see
            # `seen_cats`), a stable key into PHEWAS_CATEGORY_ECONOMICS.
            kind="phewas", condition=cat, phenotype=cat,
        ))
    return out


def _immunogenetics_findings(immunogenetics_result: dict | None) -> list[dict]:
    out: list[dict] = []
    if not immunogenetics_result or not immunogenetics_result.get("available"):
        return out
    seen: set = set()
    for finding in (immunogenetics_result.get("findings") or []):
        if finding.get("impact") in ("intermediate", "neutral"):
            continue
        gene = finding.get("gene", "")
        if not gene or gene in seen:
            continue
        econ = IMMUNOGENETICS_ECONOMICS.get(gene)
        if econ is None:
            continue
        seen.add(gene)
        out.append(_econ_record(
            finding=f"{gene} — {econ['finding']}",
            not_valued_reason=econ.get("no_change_reason") or "",
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence="moderate" if finding.get("confidence") == "high" else "low",
            source="Immunogenetics",
            # Identity carried, not left to be parsed back out of
            # the display name downstream.
            kind="immune", gene=gene,
            # Carried, so the registry loop can read what the source
            # declares about itself.
            src=econ.get("src", ""),
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=(f"{gene} {finding.get('genotype', '')} — {finding.get('verdict', '')}"
                      + (f"; value from {econ['value_src']}" if econ.get("value_src") else "")),
        ))
    return out


def _wellness_findings(wellness_result: dict | None) -> list[dict]:
    out: list[dict] = []
    if not wellness_result:
        return out
    seen_cats: set = set()
    for pred in (wellness_result.get("predictions") or []):
        cat = pred.get("category", "")
        if not cat or cat in seen_cats:
            continue
        econ = WELLNESS_ECONOMICS.get(cat)
        if econ is None:
            continue
        result_text = (pred.get("result") or "").lower()
        if any(k in result_text for k in ("reduced", "impaired", "low", "poor",
                                           "slow", "deficien", "elevated risk")):
            seen_cats.add(cat)
            out.append(_econ_record(
                finding=f"{pred.get('trait', cat)} — {econ['finding']}",
                clinical_benefit=econ["clinical_benefit"],
                cost=econ["cost"], outcome_value=econ["outcome_value"],
                confidence="low", source="Wellness Prediction",
                src=econ.get("src", ""),
                prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
                evidence=f"{pred.get('trait', '')} — {pred.get('result', '')}",
                # No gene to key on, so the category — a stable key into
                # WELLNESS_ECONOMICS — carries the identity instead of a slug
                # of the trait's prose. `condition` satisfies the semantic-id
                # guard and keeps the pathway stable across rewording.
                kind="wellness_trait", phenotype=cat, condition=cat,
            ))
    return out


def _detox_findings(detox_result: dict | None) -> list[dict]:
    out: list[dict] = []
    if not detox_result or not detox_result.get("available"):
        return out
    seen: set = set()
    for finding in (detox_result.get("findings") or []):
        gene = finding.get("gene", "")
        if not gene or gene in seen:
            continue
        econ = DETOX_ECONOMICS.get(gene)
        if econ is None:
            continue
        result_text = (finding.get("result") or "").lower()
        # THE PRODUCER'S OWN PHENOTYPE DECIDES, NOT A KEYWORD (2026-09-26):
        # the NAT2 intermediate text reads "Intermediate NAT2 acetylator (one
        # slow allele)", so the word "slow" labeled every intermediate
        # acetylator a SLOW one in the economics -- 27 of 27 public genomes.
        impact = str(finding.get("impact") or "").lower()
        qualifies = (impact not in ("intermediate", "typical", "protective")
                     and not result_text.startswith("intermediate")
                     and any(k in result_text for k in (
                         "reduced", "slow", "null", "deficien", "impaired",
                         "absent")))
        if qualifies:
            seen.add(gene)
            out.append(_econ_record(
                finding=f"{gene} — {econ['finding']}",
                clinical_benefit=econ["clinical_benefit"],
                cost=econ["cost"], outcome_value=econ["outcome_value"],
                confidence="low" if finding.get("confidence") != "high" else "moderate",
                source="Detoxification",
                # Identity carried, not left to be parsed back out of
                # the display name downstream.
                kind="detox", gene=gene,
                # Carried, so the registry loop can read what the source
                # declares about itself.
                src=econ.get("src", ""),
                prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
                evidence=f"{finding.get('trait', '')} — {finding.get('result', '')}",
            ))
    return out


def _family_planning_findings(family_planning_result: dict | None) -> list[dict]:
    """Partner testing ROI from reproductive genetics — cost of test vs
    expected cost of affected offspring."""
    out: list[dict] = []
    if not family_planning_result or not family_planning_result.get("available"):
        return out
    for item in (family_planning_result.get("recessive_items") or []):
        disease = item.get("disease", "")
        p_carrier = item.get("partner_carrier_freq")
        p_child = item.get("child_clinical_risk")
        if not p_carrier or not p_child:
            continue
        try:
            p_carrier = float(str(p_carrier).rstrip("%")) / (
                100.0 if "%" in str(item.get("partner_carrier_freq", "")) else 1.0)
        except (ValueError, TypeError):
            continue
        try:
            p_child = float(str(p_child).rstrip("%")) / (
                100.0 if "%" in str(item.get("child_clinical_risk", "")) else 1.0)
        except (ValueError, TypeError):
            continue
        # REFUSED, VISIBLY, rather than silently producing nothing.
        #
        # This path used to compute a partner-testing ROI from
        # `_AFFECTED_CHILD_COST` with an uncited $150,000 generic fallback. It
        # never actually ran -- the coercion above raises on the tuple that
        # `risk/family_planning` emits -- so it produced no records while
        # appearing to. It also weighted cost by `p_carrier x p_child` and
        # QALYs by `p_child` alone in the same record, inflating the implied
        # QALY value by `1/p_carrier`: 25x at a 4% carrier frequency.
        #
        # Reproductive value is now computed in
        # `econ/reproductive_canonical.py` and reported as its own arm with a
        # scenario range, never summed into the individual net benefit. A
        # record is still emitted here so the finding remains VISIBLE with a
        # stated reason, which is the difference between a documented policy
        # and a silent gap.
        out.append(_econ_record(
            finding=f"{disease} carrier — reproductive planning",
            clinical_benefit=(f"Partner carrier testing for {disease}; "
                              f"valued in the reproductive arm"),
            cost=PARTNER_TESTING_COST + GENETIC_COUNSELING_COST,
            outcome_value=0.0,
            confidence="moderate", source="Family Planning",
            pool_hint=f"reproductive:{disease}",
            prevalence=p_carrier, qaly_gain=0.0,
            not_valued_reason=(
                "Reproductive value is reported in its own componentized arm "
                "with a scenario range, not as a single figure here. The "
                "benefit accrues to a prospective child, and the evidence "
                "supports a range rather than a point estimate."),
            evidence=(f"{item.get('gene', '')} carrier; partner frequency "
                      f"{p_carrier:.3f}. See econ/reproductive_canonical.py"),
        ))
    return out


def _clip_sentence(text: str, n: int) -> str:
    """Clip to a sentence boundary where possible, else on a word."""
    t = " ".join(str(text or "").split())
    if len(t) <= n:
        return t
    cut = t[:n]
    stop = cut.rfind(". ")
    if stop > n // 2:
        return cut[:stop + 1]
    sp = cut.rfind(" ")
    return (cut[:sp] if sp > 0 else cut).rstrip(",;:") + "\u2026"


def _top_drugs_findings(top_drugs_result: dict | None) -> list[dict]:
    """High-value PGx findings from the top-prescribed-drugs screen:
    for drugs that are genotype-actionable, the p_rx is effectively 1.0
    because these are commonly prescribed medications the patient is
    likely to encounter."""
    out: list[dict] = []
    if not top_drugs_result or not top_drugs_result.get("available"):
        return out
    seen_genes: set = set()
    for drug_info in (top_drugs_result.get("actionable") or []):
        # THE BUG. This read drug_info["gene"] and drug_info["drug"]; the module
        # emits `genes` (a LIST) and `generic`/`brand`. Every entry fell through
        # the `continue` below, so the screen produced nothing at all — silently,
        # while fully plumbed. A second defect sat behind it: the anti-double-
        # count guard compared against econ["outcome_value"], a key no
        # PGX_ECONOMICS entry has, so it compared against 0 and never fired.
        genes = drug_info.get("genes") or (
            [drug_info["gene"]] if drug_info.get("gene") else [])
        drug_name = (drug_info.get("drug") or drug_info.get("generic")
                     or drug_info.get("brand") or "")
        # THE LABEL MUST NAME A GENE THAT ACTUALLY QUALIFIED.
        #
        # `any_actionable` in pgx.top_drugs is a UNION across the drug's
        # genes: the drug is admitted when ANY one of them is actionable.
        # This then picked the label by first match over PGX_ECONOMICS --
        # alphabetical order, minus whatever a previous drug had claimed.
        # The two are unrelated, so the row could name a gene whose own
        # phenotype is Normal Metabolizer under a heading reading
        # "top-drug actionable", with an evidence string asserting a
        # "<gene> actionable phenotype". On HG002 that produced
        # "CYP2D6 - sertraline" and "CYP2C9 - warfarin"; CPIC assigns
        # sertraline to CYP2C19/CYP2B6 and rates the CYP2D6 pair level C,
        # usedForRecommendation=No, so the row asserted a gene-drug action
        # the guideline explicitly declines to make. `data/drug_database
        # .json` already held the refusal -- that record carries zero
        # phenotypes and the sentence "There are currently no dosing
        # recommendations for sertraline based on CYP2D6 genotypes."
        #
        # `gene_phenotypes` (pgx/top_drugs.py) carries the per-gene call
        # that settles it and was never read here. Gating on the SAME
        # predicate `_pgx_findings` uses also establishes the invariant the
        # zeroed cost below depends on: a top-drug row now exists only
        # where a Pharmacogenomics row exists for the same gene.
        # Gate on `code` when present: that is the exact field
        # pgx.top_drugs used to decide the drug was actionable at all
        # (`code in _ACTIONABLE_CODES`, i.e. PM/IM/UM/RM/POS), so reusing
        # it reproduces the producer's own per-gene verdict rather than
        # re-deriving one from prose. `_is_actionable_pgx` is the fallback
        # for callers that send a phenotype string and no code.
        #
        # FAIL CLOSED on absence. A caller that supplies no per-gene
        # phenotype cannot tell us which gene qualified, and guessing is
        # what produced the mislabelled rows -- so no row is emitted
        # rather than one naming an arbitrary gene.
        _ACTIONABLE_PHENO_CODES = ("PM", "IM", "UM", "RM", "POS")
        _qualified = set()
        for gp in (drug_info.get("gene_phenotypes") or []):
            _g = str(gp.get("gene") or "").strip()
            if not _g:
                continue
            _code = str(gp.get("code") or "").strip().upper()
            if _code:
                if _code in _ACTIONABLE_PHENO_CODES:
                    _qualified.add(_g)
            elif _is_actionable_pgx(str(gp.get("phenotype") or "")):
                _qualified.add(_g)
        gene = next((g for g in (str(x).strip() for x in genes)
                     if g and g in PGX_ECONOMICS and g not in seen_genes
                     and g in _qualified), "")
        if not gene:
            continue
        econ = PGX_ECONOMICS.get(gene)
        if econ is None:
            continue
        seen_genes.add(gene)
        # THE ACTION MUST BE ABOUT THE DRUG IN THE NAME.
        #
        # This took `clinical_benefit` from PGX_ECONOMICS[gene], which is
        # written for that gene's CANONICAL drug — so the row read "CYP2C19 —
        # top-drug actionable (amitriptyline)" with the action "Avoid
        # clopidogrel non-response". Right gene, wrong drug against wrong
        # action, and the same mismatch on CYP2D6 (atomoxetine vs opioid
        # toxicity), SLCO1B1 (atorvastatin vs simvastatin myopathy) and CYP2C9
        # (fluvastatin vs warfarin bleeding). A pharmacogenomics reader spots
        # it immediately.
        #
        # CPIC guidance for the actual drug is already on this record. It is
        # keyed per DRUG rather than per (drug, gene), though — fluvastatin's
        # text is about SLCO1B1 while the gene selected here is CYP2C9 — so it
        # is only used when it names the gene, and a neutral statement of the
        # decision is used when it does not. Nothing is asserted about a
        # gene-drug pair the source does not cover.
        # A DECISION LABEL, NOT THE GUIDELINE TEXT. Putting the CPIC prose here
        # filled a column headed by the decision with "The Dutch
        # Pharmacogenetics Working Group Guideline for atomoxetine states for
        # CYP2D6 ultrarapid metabolizers..." — evidence FOR a decision, in the
        # place the decision goes, in a column that is scanned rather than read.
        #
        # Classifying that prose into a verb was tried and abandoned: an
        # ordered substring scan mapped four of six guidelines to "Consider an
        # alternative", because most of them mention one somewhere. One label
        # for everything is not a summary. The decision the reader actually
        # faces is the same in every case — this drug's dose or choice turns on
        # this genotype — so that is what the column says, and the guideline
        # text stays in the evidence field where its detail is readable.
        _dosing = " ".join(str(drug_info.get("dosing") or "").split())
        _benefit = (f"Genotype-guided prescribing decision for "
                    f"{drug_name or 'this drug'} ({gene})")
        out.append(_econ_record(
            finding=f"{gene} — top-drug actionable ({drug_name})",
            clinical_benefit=_benefit,
            # Zero. This screen is a p_rx REFINEMENT of a record _pgx_findings
            # already emits for the same gene — resurrecting it as its own
            # valued line would double-count the pharmacogenomic benefit. It is
            # surfaced as awareness that a commonly-prescribed drug touches a
            # gene already flagged, which is genuinely useful and worth $0.
            #
            # THE COST IS ZERO FOR THE SAME REASON. That double-count
            # argument applies verbatim to the cost: the test was already
            # charged on this gene's Pharmacogenomics row, which the gate
            # above now guarantees exists. Charging it twice while counting
            # the benefit once made the cohort views book a pure negative --
            # at DEFAULT_PAYER_MEMBERS the five top-drug rows alone carried
            # $20,525,000 of intervention cost against $0 averted, and
            # `_cohort_totals` reported net_cash -$20,525,000 inside a card
            # labeled "Net cash". The payload path already published
            # intervention_cost 0.0 for these rows, so three consumers gave
            # two answers; zeroing here is what makes them agree.
            cost=0, outcome_value=0,
            confidence="high", source="Top-Drugs PGx Screen",
            # Identity carried, not left to be parsed back out of
            # the display name downstream.
            kind="pgx", gene=gene, drug=str(drug_name or "").lower(),
            prevalence=econ["prevalence"], qaly_gain=0.0,
            evidence=(f"High-prevalence drug {drug_name} × {gene} actionable "
                      f"phenotype — awareness only; the benefit is already "
                      f"counted once under Pharmacogenomics."
                      + (f" {_clip_sentence(_dosing, 240)}"
                         if _dosing and gene.upper() in _dosing.upper()
                         else "")),
        ))
    return out


# ─── Scaling ───────────────────────────────────────────────────────────────


# ── Gut health ────────────────────────────────────────────────────────────
# The gut-health module produced insight and no economics until now. Of its six
# traits only one earns a dollar figure, and the reasons the other five do not
# are worth stating rather than leaving as an absence:
#
#   Celiac (HLA-DQ2.5/DQ8)  VALUED. There is a real chain: the haplotype
#                            informs a serology decision, a positive serology
#                            gives a diagnosis, and the diet prevents anemia,
#                            bone loss and the small-bowel complications of
#                            untreated disease. Valued through the registry's
#                            Celiac anchor, with the conversion rate applied —
#                            30-40% of Europeans carry a permissive haplotype
#                            and only about 1% develop the disease.
#   NOD2 (Crohn's)           SIGNAL ONLY. The risk association is strong and
#                            old, but there is no proven preventive
#                            intervention for an asymptomatic carrier. Pricing
#                            it would mean inventing a risk reduction. High
#                            risk with no costed prevention is a real finding,
#                            not a gap to fill with a number.
#   IL23R (protective)       SIGNAL ONLY. Nothing to act on.
#   FUT2 secretor            SIGNAL ONLY. Shapes the microbiome; no costed
#                            intervention follows.
#   Lactase non-persistence  SIGNAL ONLY, deliberately — see the note on the
#                            routing table above. Worth roughly $250 and 0.05
#                            QALYs, which is not worth two unsourced registry
#                            parameters.
#   Histamine / DAO          SIGNAL ONLY. Dietary, weakly evidenced.
GUT_ECONOMICS: dict[str, dict] = {
    "Celiac HLA-DQ2.5 / DQ8 Risk": {
        "finding": "Celiac-permissive HLA haplotype (DQ2.5/DQ8) — serology decision",
        "clinical_benefit": ("tTG-IgA serology if symptomatic, before any gluten "
                             "withdrawal; diagnosis prevents the anemia, bone "
                             "loss and malabsorption of untreated celiac disease"),
        "cost": 150,             # serology plus the consultation that orders it
        "outcome_value": 0,      # unused: valued through the Celiac anchor
        "prevalence": 0.35,      # permissive-haplotype carrier frequency
        "qaly_gain": 0.0,        # unused: valued through the Celiac anchor
        "src": ("Valued through the registry Celiac anchor rather than a "
                "hand-written figure, with penetrance_celiac_given_dq applied"),
    },
}


def _gut_findings(gut_health_result: dict | None) -> list[dict]:
    """Economics for the gut-health module's one costable trait.

    Only the celiac haplotype is priced, and only when it is actually carried.
    A negative call is clinically useful — it very nearly rules the disease out —
    but ruling something out that you were never going to treat has no modeled
    economic value, and claiming one would be the same overreach as pricing NOD2.
    """
    preds = ((gut_health_result or {}).get("predictions") or [])
    out: list[dict] = []
    for p in preds:
        econ = GUT_ECONOMICS.get(p.get("trait", ""))
        if econ is None:
            continue
        # Only a POSITIVE call is actionable. The module words the positive case
        # as "Carries a celiac-permissive HLA haplotype tag".
        if "carries a celiac-permissive" not in str(p.get("result", "")).lower():
            continue
        out.append(_econ_record(
            finding=econ["finding"],
            clinical_benefit=econ["clinical_benefit"],
            cost=econ["cost"], outcome_value=econ["outcome_value"],
            confidence=p.get("confidence", "moderate"),
            source="Gut Health",
            prevalence=econ["prevalence"], qaly_gain=econ["qaly_gain"],
            evidence=str(p.get("evidence") or ""),
            # The HLA class II haplotype is the finding; keying on the display
            # text meant "— serology decision" was load-bearing identity.
            kind="haplotype", gene="HLA-DQA1/HLA-DQB1", condition="Celiac",
            variant=str(p.get("trait") or ""),
        ))
    return out


# ══════════════════════════════════════════════════════════════════════════
# Curated finding -> condition anchor
# ══════════════════════════════════════════════════════════════════════════
#
# THE DEFECT THIS ADDRESSES. The curated tables carry two incompatible kinds of
# ``outcome_value``. Ten pharmacogenomic entries are decomposed and already
# conditional — p_rx x p_adr x rrr x adr_cost, which for warfarin comes to about
# $180. Seventy others carry a flat figure, and thirty-six of those are >= $50k
# because they are the RAW lifetime cost of the event: APOE at $250,000 is the
# cost of a myocardial infarction, not the expected value of preventing one.
#
# Applying a raw event cost to every carrier skips the two steps that make it an
# expected value: the probability the event happens at all, and the share of it
# the intervention actually prevents. The pooled engine has always done this
# correctly -- cases_averted = p_event x rrr, then cost_averted = cases_averted x
# cost_of_illness, with all three read from the provenance registry. The cohort
# views had no such step, which is why one plan member appeared to save $16,174.
#
# Routing a finding to a condition anchor here makes it use the registry values
# instead of its hand-written figure. Findings with no anchor keep the curated
# figure and are counted separately, so the share of the total still on the old
# basis is reported rather than hidden.
_COI_ROUTES: tuple[tuple[str, str], ...] = (
    # (lowercase substring of the finding text, condition anchor)
    # ── cardiometabolic ────────────────────────────────────────────────────
    ("coronary-artery-disease", "CAD"),
    ("ischemic-stroke", "CAD"),
    ("hypertension polygenic", "CAD"),
    ("atrial-fibrillation", "CAD"),
    ("ldlr", "CAD"), ("pcsk9", "CAD"), ("apob", "CAD"),
    ("scn5a", "CAD"), ("kcnq1", "CAD"), ("kcnh2", "CAD"),
    ("myh7", "CAD"), ("mybpc3", "CAD"),
    ("extreme-tier lipid", "CAD"),
    ("extreme-tier cardiovascular", "CAD"),
    ("factor v leiden", "CAD"),
    # ── metabolic ─────────────────────────────────────────────────────────
    ("type-2-diabetes", "T2D"),
    ("extreme-tier glucose", "T2D"),
    # ── neurodegenerative ─────────────────────────────────────────────────
    # APOE before Alzheimer, deliberately. The APOE finding text names both
    # cardiovascular and Alzheimer risk, but the intervention the table
    # actually prices is a statin to prevent an MI, so CAD is the anchor whose
    # cost of illness and effect size apply.
    ("apoe", "CAD"),
    ("alzheimer", "Alzheimer"),
    # ── oncology ──────────────────────────────────────────────────────────
    ("brca1", "BreastOvarian"), ("brca2", "BreastOvarian"),
    ("breast-cancer", "BreastOvarian"),
    ("mlh1", "Colorectal"), ("msh2", "Colorectal"),
    ("msh6", "Colorectal"), ("pms2", "Colorectal"),
    ("lynch", "Colorectal"),
    ("tp53", "Pathogenic"), ("ret ", "Pathogenic"), ("rb1", "Pathogenic"),
    ("chek2", "Pathogenic"),
    ("cystic fibrosis", "Pathogenic"),
    # No anchor of their own. Both are serious chronic conditions, and creating
    # a dedicated cost-of-illness and decrement for each would have cost four
    # unsourced registry parameters and dropped the model under its own
    # 75%-sourced gate. The generic pathogenic-finding anchor is a declared
    # simplification and, at $100k against their raw $100k-$180k figures run
    # through an expected-value calculation, a conservative one.
    ("chronic-kidney-disease", "Pathogenic"),
    ("atp7b", "Pathogenic"), ("wilson", "Pathogenic"),
    # ── iron ──────────────────────────────────────────────────────────────
    ("hemochromatosis", "IronOverload"),
    ("hfe c282y", "IronOverload"),
    # ── urologic ──────────────────────────────────────────────────────────
    ("prostate", "Urologic"),
    ("kidney-stone", "Urologic"),
    ("overactive-bladder", "Urologic"),
    # ── gut (new anchors, see registry) ───────────────────────────────────
    ("celiac", "Celiac"), ("celiac", "Celiac"),
    # Lactase non-persistence is deliberately NOT routed. It is genuinely
    # actionable but worth roughly $250 and 0.05 QALYs, and anchoring it would
    # have cost two unsourced registry parameters to move the total by a
    # rounding error — dropping the model under its own sourcing gate. It is
    # reported as a signal instead, which is the honest place for it.
)


# Findings with a real risk signal and NO proven preventive intervention for an
# asymptomatic carrier. Anchoring these would mean inventing a risk reduction,
# so they are reported and valued at zero. "High risk, nothing proven to do
# about it yet" is a finding; a fabricated effect size is not.
_COI_SIGNAL_ONLY: tuple[str, ...] = (
    "lrrk2",        # Parkinson's — no disease-modifying therapy exists
    "parkinson",
    "nod2",         # Crohn's — no preventive intervention for a carrier
    "il23r",        # protective variant; nothing to act on
    "fut2",         # microbiome shaping; no costed intervention
    "ccr5",         # HIV resistance; not an intervention decision
)


def is_signal_only(finding: str, category: str = "") -> bool:
    """True when a finding is reported but deliberately carries no dollar value."""
    hay = f"{finding} {category}".lower()
    return any(n in hay for n in _COI_SIGNAL_ONLY)


def coi_key_for_finding(finding: str, category: str = "") -> str:
    """Condition anchor for a curated finding, or "" if it has none.

    Matching is on explicit substrings rather than a general gene regex: a
    regex for gene-shaped words reads "MI", "MACE" and "B12" as genes, which is
    the mistake the correlated-target pooling already had to unlearn.
    """
    hay = f"{finding} {category}".lower()
    for needle, key in _COI_ROUTES:
        if needle in hay:
            return key
    return ""


def _not_projected_per_member(i: dict) -> dict:
    """A cohort item left out of the qualified projection, with its own corrected per-member figure (HV-65), never multiplied by the membership."""
    from core import provenance_labels as _pl
    net = float(i.get("net") or 0.0)
    return {"shown_values": [{
        "label": _pl.CALCULATED_FROM_PUBLISHED,
        "basis": ("the cohort model's corrected terms for one affected member (marginal cost share, midpoint discount, adherence); not "
                  "multiplied by the membership, in no cohort figure"),
        "text": (f"Per affected member: about {'-' if net < 0 else ''}${abs(net):,.0f} net; share of members affected "
                 f"{float(i.get('prevalence') or 0):g}")}]}


def _corrected_cohort_items(findings_econ: dict) -> tuple[list[dict], dict]:
    """Put the raw curated finding list through the same corrections the
    individual sheet applies, so the cohort views are a *view* of one
    computation rather than a second, larger one.

    The raw list is the un-corrected upstream of the individual sheet, not a
    parallel model. Section 2 applies four things to it and the cohort views
    applied none: the marginal-cost fraction, midpoint discounting, real-world
    adherence, and correlated-target pooling. Reported as before-and-after so
    the size of the correction is visible rather than banked.

    Returns ``(items, correction)``.
    """
    from econ.pathways.pathway import economic_refusal

    raw = findings_econ.get("findings_with_economics") or []

    items: list[dict] = []
    # EVERY exit from this loop appends here, and the reported exclusion count
    # is this list's length. The count used to be a SECOND expression -- a
    # separate comprehension over `raw` testing `category in COHORT_NOT_VALUED
    # or not_valued_reason` -- which is one policy written twice. It drifted
    # exactly as you would expect: the loop grew refusal routes the count
    # never learned, so a document that declined to price five findings
    # reported that it had excluded none of them. Two expressions cannot
    # disagree if there is only one.
    excluded: list[dict] = []

    def _decline(f: dict, reason: str) -> None:
        excluded.append({"finding": f.get("finding", ""),
                         "category": f.get("category", ""),
                         "reason": reason})
        # NO PER-PERSON FIGURE HERE (E-133, 2026-11-30): this view is built before the decision models run, so it cannot see the
        # one verdict that decides whether the personal projected table prints a figure; `projected_value.with_declined_figures` attaches
        # it from the report's own projected entries (the payload and the cohort page apply it)

    for f in raw:
        cat = f.get("category", "")
        # THE REFUSAL DECIDED UPSTREAM DECIDES HERE TOO.
        #
        # `econ.pathway.economic_refusal` is the canonical predicate, and
        # `value_of_information.py` was the only consumer honoring it. This
        # loop re-implemented a subset of it inline -- three hand-written
        # gates that between them read `not_valued_reason` and
        # `econ_status`/`econ_eligible`, and never read `registry_basis`.
        # Four of the six bases in `NOT_PRICED_BASES` are assigned ONLY as
        # `registry_basis`, so four refusals arrived here unrecognized.
        #
        # What that cost, measured on a live `analyze_health_economics` run
        # with the addiction panel populated: five rows the extractor had
        # marked `hypothetical` reached the cohort carrying zeroed benefit
        # and their FULL intervention cost, booking -$4,865,000 of pure
        # negative across 100,000 members -- one of them exactly -$700,000 --
        # while `n_excluded_not_valued` reported that nothing had been
        # excluded. `hypothetical` is in `SUPPRESSED_FROM_PRICED_LIST`: the
        # declared policy is that those rows must not appear at all.
        #
        # Charging the intervention and withholding the benefit is not the
        # conservative direction. It is a claim that the plan spends money on
        # an action this report is declining to recommend, and it is exactly
        # as unsupported as the inflated benefit would have been. The
        # equivalent VOI branch already reasons this way.
        #
        # ON DROPPING RATHER THAN ZEROING. `SUPPRESSED_FROM_PRICED_LIST`
        # separates "may not be priced" from "may not appear", and that
        # distinction governs the individual sheet's PRICED LIST, which is a
        # list of findings a reader reads. This is not that list: `items`
        # feeds cohort arithmetic and one table ranked by benefit and
        # truncated at twenty, where a retained zero sorts to the bottom,
        # informs nobody, and asserts "this finding is worth nothing" -- a
        # stronger claim than "this report declines to price it". Every
        # declined row is recorded in `excluded_not_valued` with its name,
        # category and reason, and that ledger is rendered, so dropping here
        # hides nothing.
        refusal = economic_refusal(f)
        if refusal:
            _decline(f, refusal)
            continue
        if cat in COHORT_NOT_VALUED:
            # Declined a price elsewhere in the same document; scaling it here
            # would monetize by the back door.
            _decline(f, f"category {cat} is not valued in cohort views")
            continue
        # THE SAME PRINCIPLE, APPLIED PER RECORD RATHER THAN PER CATEGORY.
        # `COHORT_NOT_VALUED` gates on the category string, but the individual
        # sheet's refusal is decided per record by `_is_reproductive_action`,
        # which writes `not_valued_reason` -- now read by the canonical
        # predicate above, and once read by nothing here, so that
        # a record the individual view withholds on principle was admitted
        # and multiplied across the membership. Measured on the two carrier
        # records that trip it -- HFE C282Y and CFTR -- that was $41.1M and
        # $39.7M of a $80.8M leak, arriving with `registry_anchored=True` and
        # priced as though it were a disease finding, while
        # `n_excluded_not_valued` reported zero.
        #
        # Neither record has a mappability excuse: both loci measure 100% of
        # reads at MQ>=50 on a real 30x-equivalent alignment. The sequencing
        # supports the finding; the policy declines to price it. Those are
        # different statements and only the second one applies.
        if "econ_status" in f and not f.get("econ_eligible"):
            # Same rule as the registry loop. This loop reaches
            # `coi_key_for_finding()` on a display string further down, so
            # without this a refused finding could be re-anchored here and
            # multiplied across the membership.
            #
            # Kept even though `economic_refusal` above is broader, because
            # it is not a superset: a row may declare `ECON_MODELED` and
            # still fail its category's eligibility check, and only this
            # gate sees that.
            _decline(f, "failed the economic-eligibility check")
            continue
        adh = _adherence_for_category(cat)
        prev = max(0.0, min(1.0, float(f.get("prevalence") or 0.0)))
        if prev <= 0.0:
            continue

        # ── expected value, not raw event cost ────────────────────────────
        # A finding routed to a condition anchor is valued the way the pooled
        # engine values it: the probability the event happens at all, times the
        # share of it the intervention prevents, times the registry's cost of
        # illness. Without those two probabilities a $250,000 myocardial
        # infarction was charged in full to every carrier, which is what made
        # one plan member appear to save $16,174.
        if is_signal_only(str(f.get("finding") or ""), cat):
            # Reported elsewhere in the report; contributes no economics.
            _decline(f, "signal-only finding: no clinical action is claimed")
            continue
        coi_key = coi_key_for_finding(str(f.get("finding") or ""), cat)
        anchored = False
        if coi_key:
            try:
                from econ.methods import engine as _eng
                from econ.parameters import params as _ep
                cost_param, qaly_param = _eng.COI_KEY_TO_PARAM[coi_key]
                p_event = _ep.value("baseline_event_probability")
                rrr = _ep.value("actionable_rrr")
                # Celiac is the case that proves the point: the HLA haplotype
                # is necessary but only a few percent of carriers convert, so
                # the conversion rate replaces the generic event probability.
                if coi_key == "Celiac":
                    p_event = _ep.value("penetrance_celiac_given_dq")
                cases = p_event * rrr
                raw_avoided = cases * _ep.restated(cost_param)
                raw_qaly = cases * _ep.value(qaly_param)
                anchored = True
            # An unknown key or parameter, a value that is not a number, or the price index's file unreadable.
            except (ImportError, KeyError, TypeError, ValueError, OSError):
                anchored = False
        if not anchored:
            raw_avoided = float(f.get("outcome_value") or 0.0)
            raw_qaly = float(f.get("qaly_gain") or 0.0)

        # Cash side: only the marginal share of an average cost is freed, and
        # the event lands at an unmodeled point inside the horizon.
        _md = _midpoint_discount()     # read at call time (review Q10)
        avoided = raw_avoided * _marginal_cost_fraction() * _md * adh
        qaly = raw_qaly * _md * adh
        spend = float(f.get("intervention_cost") or 0.0) * adh
        items.append({
            "finding": f.get("finding", ""),
            # The id the canonical set gives this row, so the projection can
            # admit exactly the findings the ledger credits.
            "benefit_id": _row_benefit_id(f),
            "category": cat,
            "prevalence": prev,
            "adherence": round(adh, 3),
            "avoided": avoided,
            "qaly": qaly,
            "qaly_value": qaly * VALUE_PER_QALY,
            "intervention": spend,
            "net": avoided + qaly * VALUE_PER_QALY - spend,
            "confidence": f.get("confidence", "moderate"),
            "pool_hint": f.get("pool_hint", ""),
            "coi_key": coi_key,
            "registry_anchored": anchored,
        })

    # Correlated-target pooling: the same gene surfacing through two panels is
    # one course of action. Same vocabulary the individual sheet uses.
    n_before = len(items)
    pooled_targets: list[str] = []
    try:
        from econ.methods import engine as _ee
        _vocab = frozenset(_ee.DEFAULT_GENE_VOCABULARY) | frozenset(
            k.split("*")[0].split(":")[0].upper()
            for d in (_ga.GENE_ANCHORS, _ga.NOT_VALUED_GENES,
                      PGX_ECONOMICS, HLA_ECONOMICS,
                      NEUROCHEMISTRY_ECONOMICS, METAL_OXIDATIVE_ECONOMICS,
                      IMMUNOGENETICS_ECONOMICS, DETOX_ECONOMICS)
            for k in d
            if k.replace("-", "").replace("*", "").replace(":", "").isalnum())
        items = _ee.deduplicate_by_target(items, value_key="net",
                                         text_key="finding",
                                         fallback_key="category",
                                         vocabulary=_vocab)
        pooled_targets = sorted({i["pool_target"] for i in items
                                 if i.get("pool_rank", 0) > 0})
        pooling_applied = True
    except Exception as exc:     # the engine's target pooling is a large subsystem: logged, not narrowed
        logger.warning("pooling correlated targets failed (%s: %s); the findings are summed without pooling",
                       type(exc).__name__, exc)
        pooling_applied = False

    correction = {
        "marginal_cost_fraction": _marginal_cost_fraction(),
        "midpoint_discount": round(_midpoint_discount(), 4),
        # NO MEAN OVER NO FINDINGS (E-134): an empty basis has no mean adherence; 1.0 read as "everyone adheres" on the cohort note
        "mean_adherence": (round(sum(i["adherence"] for i in items)
                                 / len(items), 3) if items else None),
        # ONE expression, and it is the loop's own record. See `excluded`.
        "n_excluded_not_valued": len(excluded),
        "excluded_not_valued": excluded,
        "pooling_applied": pooling_applied,
        "n_pooled_targets": len(pooled_targets),
        "pooled_targets": pooled_targets,
        "n_findings_before_pooling": n_before,
        # How much of the total still rests on a hand-written figure rather
        # than on the registry. Reported rather than hidden: the routing table
        # does not yet cover every condition (chronic kidney disease,
        # Parkinson's, Wilson's disease and prostate cancer have no anchor), and
        # those findings keep their curated value.
        "n_registry_anchored": sum(1 for i in items if i.get("registry_anchored")),
        "n_curated_basis": sum(1 for i in items if not i.get("registry_anchored")),
        "anchored_conditions": sorted({i["coi_key"] for i in items
                                       if i.get("coi_key")}),
        "note": ("Cohort figures apply the marginal-cost fraction, midpoint "
                 "discounting, adherence-adjusted scenario values and "
                 "correlated-target "
                 "pooling that the individual sheet applies. Earlier versions "
                 "of this block applied none of them and reported an "
                 "undiscounted, unpooled, full-adherence sum."),
    }
    return items, correction


def _row_benefit_id(f: dict) -> str:
    """The canonical benefit id of one `findings_with_economics` row."""
    from econ.qualification.qualified_surface import pgx_row_identity
    return pgx_row_identity(f)[0]


def _cohort_credited_ids(findings_econ: dict) -> frozenset:
    """Benefit ids the canonical ledger credits among this genome's rows.

    A credited id is a qualified ADDITIVE row: evidence-qualified, on the
    individual-health arm, with a creditable identity, and listed as a
    contribution by the reconciliation. Read from the canonical set, never
    re-decided here.
    """
    from econ.qualification.qualified_surface import collect
    rec = collect(economics_result=findings_econ).reconciliation()
    return frozenset(c["benefit_id"] for c in rec["contributions"]
                     if c.get("benefit_id"))


#: Why a finding is left out of the cohort projection when it is not
#: credited in the canonical set.
NOT_PROJECTED_REASON = (
    "not projected: this finding's figure is not an evidence-qualified, "
    "credited result in the canonical set, and a cohort projection built "
    "from it would publish an unqualified cross-item total")


def _cohort_totals(findings_econ: dict, n: int, *,
                   qualified_only: bool = True) -> dict:
    """The cohort projection, from QUALIFIED ADDITIVE ROWS ONLY.

    Per-affected value times the number of members who carry the finding,
    summed across findings: a cross-item total. So it admits only findings
    whose canonical result the ledger credits, at most one per credited id,
    and every other corrected item is listed in `not_projected` with the
    reason. When nothing is admitted the totals are None, not 0.

    WHAT THIS CLOSED. Built from every corrected curated item, the projection
    scaled UNRESOLVED per-finding figures -- flat per-carrier constants among
    them -- across 100,000 members: on the synthetic reference scenario the
    CYP2C19 row alone became $3,000,000 of cost, $1,590,000 averted and 30.0
    QALYs at $47,000 per QALY, in the payload of a personal run.

    `qualified_only=False` is the correction arithmetic without the gate. It
    is never published; it exists so the corrections themselves stay tested,
    and the permissive form has to be asked for by name.

    THE LEGACY BLOCK IS RETIRED. It summed intervention cost over every raw
    row, refused rows included, while their benefit and QALYs were zeroed, so
    its "old cost per QALY" divided two different bases -- a mixed figure that
    moved as more rows were refused, not as the economics changed.
    """
    items, correction = _corrected_cohort_items(findings_econ)
    not_projected: list[dict] = []
    if qualified_only:
        credited = _cohort_credited_ids(findings_econ)
        admitted: list[dict] = []
        taken: set[str] = set()
        for i in items:
            bid = i.get("benefit_id") or ""
            if bid and bid in credited and bid not in taken:
                taken.add(bid)
                admitted.append(i)
            else:
                not_projected.append({
                    "finding": i["finding"], "benefit_id": bid,
                    "reason": ("not projected: its canonical result is "
                               "already credited through another finding"
                               if bid in taken else NOT_PROJECTED_REASON),
                    **({} if bid in taken else _not_projected_per_member(i))})
        items = admitted

    # Same structure, corrected per-affected values, admitted items only.
    cost = benefit = qalys = 0.0
    events = 0
    per_finding: list[dict] = []
    for i in items:
        affected = n * i["prevalence"]
        events += round(affected)
        c = affected * i["intervention"]
        b = affected * i["avoided"]
        q = affected * i["qaly"]
        cost += c
        benefit += b
        qalys += q
        row = {
            "finding": i["finding"], "affected_members": round(affected),
            "adherence": i["adherence"],
            "total_cost": round(c), "total_benefit": round(b),
            "total_qalys": round(q, 2),
        }
        per_finding.append(row)

    # Members, not intervention-events. Independent prevalences sum past 1.0,
    # so the event count is not a headcount. The previous version capped the
    # COUNT at plan size and left the MONEY uncapped — which is why the report
    # said "100,000 of 100,000 members affected" while still summing benefit
    # over every finding as though they were different people.
    unique_members = min(events, n)

    # Incremental cost, not gross spend: the cash the interventions free off
    # sets what they cost. Only then is a cost-per-QALY meaningful.
    inc_cost = cost - benefit
    dominant = inc_cost < 0 and qalys > 0
    cost_per_qaly = (round(inc_cost / qalys) if qalys > 0 and not dominant
                     else None)
    # NOTHING PROJECTED IS NOT A PROJECTION OF ZERO. With no admitted item
    # the sums above are 0.0 over an empty set; publishing them stated a
    # modeled $0 cohort that nobody computed.
    valued = bool(items)

    def _v(x):
        return x if valued else None

    return {
        "cohort_size": n,
        # WHICH COHORT THIS IS. Two different things get called "cohort
        # scaling" and they answer different questions. This one is a
        # POPULATION cohort: each finding is scaled by its own prevalence, so
        # the result describes n people drawn from a population, not n copies
        # of the sequenced person. `econ/cohort_pilot.py` is the other kind --
        # many REAL genomes run individually and aggregated. Naming the basis
        # here stops a reader importing the wrong interpretation into a
        # figure that looks the same either way.
        "cohort_basis": "population_with_genotype_prevalence",
        "cohort_basis_note": (
            "Each finding is multiplied by its own prevalence across n "
            "members. This is NOT n clones of the sequenced individual: a "
            "clone cohort would carry every one of this person's findings n "
            "times and would be an upper bound, not an estimate."),
        "projection_basis": ("qualified_additive_rows_only" if qualified_only
                             else "unqualified_correction_audit"),
        "n_findings": len(items),
        "intervention_events": events,
        "unique_members_affected": unique_members,
        "prevalence_sum_exceeds_cohort": events > n,
        "total_intervention_cost": _v(round(cost)),
        "total_cost_averted": _v(round(benefit)),
        "total_qalys": _v(round(qalys, 1)),
        "incremental_cost": _v(round(inc_cost)),
        "dominant": _v(dominant),
        "cost_per_qaly": cost_per_qaly if valued else None,
        "cost_per_qaly_note": (
            "not projected: no finding is credited in the canonical set"
            if not valued else
            "suppressed — the strategy is modeled as dominant (frees more "
            "cash than it costs), and a ratio in that quadrant is ambiguous"
            if dominant else "incremental cost per QALY gained"),
        "net_cash": _v(round(benefit - cost)),
        "per_finding": sorted(per_finding,
                              key=lambda r: -r["total_benefit"])[:20],
        "not_projected": not_projected,
        # ── retired: a sum over mixed bases (see the docstring) ──
        "legacy": None,
        "benefit_reduction": None,
        "benefit_reduction_pct": None,
        "legacy_retired_reason": (
            "the pre-correction cohort sum charged the intervention cost of "
            "refused rows while their benefit was zeroed, so it mixed two "
            "bases; it is not stated"),
        "correction": correction,
    }


def scale_to_clinic(findings_econ: dict,
                    patient_count: int = DEFAULT_CLINIC_PATIENTS) -> dict:
    """Cohort view at clinic scale, on the corrected per-person economics."""
    if not (findings_econ.get("findings_with_economics") or []):
        return {"patient_count": patient_count, "n_findings": 0,
                "note": "No actionable findings with economics for this profile."}
    t = _cohort_totals(findings_econ, patient_count)
    # None when nothing is projected: every figure below is a ratio or a
    # share of the projection, and a ratio of an absent total is absent.
    valued = t["total_intervention_cost"] is not None
    per_patient_cost = (t["total_intervention_cost"] / patient_count
                        if valued else None)
    per_patient_benefit = (t["total_cost_averted"] / patient_count
                           if valued else None)
    return {
        "patient_count": patient_count,
        **{k: v for k, v in t.items() if k != "cohort_size"},
        "avg_cost_per_patient": (round(per_patient_cost, 2) if valued
                                 else None),
        "avg_benefit_per_patient": (round(per_patient_benefit, 2) if valued
                                    else None),
        # Established key names retained so every consumer keeps working — the
        # values behind them are the corrected ones. Renaming would have left
        # the report rendering blanks where the numbers used to be, which is a
        # worse failure than a wrong number because nobody notices it.
        "total_cost": (round(t["total_intervention_cost"], 2) if valued
                       else None),
        "total_benefit": (round(t["total_cost_averted"], 2) if valued
                          else None),
        "avg_roi": (calculate_roi(per_patient_cost, per_patient_benefit)
                    if valued else None),
        "value_to_cost_ratio": (
            calculate_roi(per_patient_cost, per_patient_benefit)
            if valued else None),
        "payback_period_months": (
            round(per_patient_cost / (CLINIC_REVENUE_MONTHLY * CLINIC_GROSS_MARGIN), 1)
            if valued and CLINIC_REVENUE_MONTHLY * CLINIC_GROSS_MARGIN
            else None),
        "revenue_model_monthly": CLINIC_REVENUE_MONTHLY,
        "gross_margin": CLINIC_GROSS_MARGIN,
        # The subscription model is a BUSINESS assumption and is reported on its
        # own. Dividing an intervention cost by a subscription margin and
        # printing the result beside a health-value ratio put two different
        # numerators under one "ROI" heading — the same cost-saving vs.
        # cost-effective conflation corrected elsewhere in this model.
        "revenue_model": {
            "monthly_per_patient": CLINIC_REVENUE_MONTHLY,
            "gross_margin": CLINIC_GROSS_MARGIN,
            "monthly_margin_per_patient": round(
                CLINIC_REVENUE_MONTHLY * CLINIC_GROSS_MARGIN, 2),
            "note": ("Business-model assumption, not a clinical or economic "
                     "result. Kept separate from the health-value figures "
                     "above: they have different numerators and combining them "
                     "into one ratio is not meaningful."),
        },
        "summary": (_cohort_summary_unvalued(t, f"{patient_count} patients")
                    if not t.get("n_findings") else (
            f"Across {patient_count} patients: intervention cost "
            f"${t['total_intervention_cost']:,}, cost averted "
            f"${t['total_cost_averted']:,}, {t['total_qalys']:,} QALYs, from "
            f"the {t['n_findings']} finding(s) credited in the canonical set."
        )),
    }


def _cohort_summary_unvalued(t: dict, scope: str) -> str:
    """The cohort line when no finding was admitted with a value.

    "Cost averted $0" would state a modeled zero. The actual state is that
    every finding declined a value, and the exclusion ledger says why.
    """
    n = len((t.get("correction") or {}).get("excluded_not_valued") or [])
    m = len(t.get("not_projected") or [])
    return (f"Across {scope}: not valued. No finding carried a qualified "
            f"value to project; {n} declined a value and {m} "
            f"{'carries' if m == 1 else 'carry'} a figure that is not "
            f"evidence-qualified, and each is listed with its reason.")


def scale_to_payer(findings_econ: dict,
                   member_population: int = DEFAULT_PAYER_MEMBERS) -> dict:
    """Cohort view at payer scale, on the corrected per-person economics."""
    if not (findings_econ.get("findings_with_economics") or []):
        return {"member_population": member_population, "affected_members": 0,
                "note": "No actionable findings with economics for this profile."}
    t = _cohort_totals(findings_econ, member_population)
    return {
        "member_population": member_population,
        # WHAT THIS BLOCK ACTUALLY COMPUTES. Not a real plan. It takes ONE
        # person's findings and asks what a cohort of this size would look like
        # if each member carried these same variants at their population
        # frequencies. That is why it is exactly 1,000x the 100-patient clinic
        # block: both scale the same per-affected values by the same
        # prevalences, so the two are proportional by construction.
        "scope": (f"{member_population:,} members with this genomic profile, "
                  f"each finding weighted by its population frequency"),
        "scope_note": (
            "This is a projection from one genome, not a plan actuarial "
            "estimate: a real plan's members carry different variants. It "
            "answers 'what would a cohort like this person look like', which is "
            "the question a payer asks about a screening program, and it is "
            "proportional to the clinic block above by design."),
        "intervention_events_note": (
            f"{t['intervention_events']:,} intervention-events across "
            f"{t['unique_members_affected']:,} members: each finding is counted "
            f"once per member who carries it, and one member can carry several. "
            f"The prevalences sum past 1.0, so the event count exceeds the "
            f"headcount — it is a count of actions, not of people."),
        **{k: v for k, v in t.items() if k != "cohort_size"},
        "affected_members": t["unique_members_affected"],
        "total_cost": (None if t["total_intervention_cost"] is None
                       else round(t["total_intervention_cost"], 2)),
        "total_benefit": (None if t["total_cost_averted"] is None
                          else round(t["total_cost_averted"], 2)),
        "roi": (None if t["total_intervention_cost"] is None
                else calculate_roi(t["total_intervention_cost"],
                                   t["total_cost_averted"])),
        "net_savings": t["net_cash"],
        "summary": (_cohort_summary_unvalued(
            t, f"{member_population:,} members")
                    if not t.get("n_findings") else (
            f"Across {member_population:,} members: "
            f"{t['unique_members_affected']:,} members affected across "
            f"{t['intervention_events']:,} intervention-events, cost "
            f"${t['total_intervention_cost']:,}, cost averted "
            f"${t['total_cost_averted']:,}, {t['total_qalys']:,} QALYs, from "
            f"the {t['n_findings']} finding(s) credited in the canonical set."
        )),
    }


# ─── Markdown summary ──────────────────────────────────────────────────────

def generate_economics_summary(findings_econ: dict) -> str:
    """Human-readable markdown for the HTML report.

    NO PRODUCTION CONSUMER. Nothing in the pipeline calls this; the HTML is
    built by ``report.renderers.build_economics_html``. Recorded here so a
    passing test of this function is not mistaken for production coverage.
    The defects below were real and are fixed rather than left in a function
    that might be wired up later with a crash already inside it.
    """
    from econ.pathways.pathway import economic_refusal

    findings = findings_econ.get("findings_with_economics", [])
    if not findings:
        return ("## Health Economics\n\nNo actionable genomic findings with "
                "modeled economics for this profile.\n")

    # Main summary shows only high-confidence findings; if none are
    # high-confidence we fall back to the best available with a note so the
    # summary is never silently empty.
    high_conf = findings_econ.get("high_confidence") or [
        f for f in findings if f.get("confidence") == "high"
    ]
    # A REFUSED ROW IS NOT AN INTERVENTION, so it does not belong in a list
    # ranked by return on one. The fallback below is what exposed this: with
    # no high-confidence findings, `main` becomes every finding, refusals
    # sort in at `roi or 0`, and on a document where most rows are refused
    # they fill the top three -- advertising as this report's best
    # interventions the findings it has declined to price at all.
    priced = [f for f in findings if not economic_refusal(f)]
    main = high_conf if high_conf else priced
    if not main:
        return ("## Health Economics\n\nEvery finding on this profile is "
                "reported without an economic value. No intervention can be "
                "ranked by return, because none is being claimed.\n")
    top = sorted(main, key=lambda f: (f.get("roi") or 0), reverse=True)[:3]
    lines = ["## Health Economics — Clinical & Payer ROI", ""]
    heading = ("### Top high-confidence interventions by ROI" if high_conf
               else "### Top interventions by ROI (no high-confidence findings)")
    lines.append(heading)

    def _n(v, spec: str = ",") -> str:
        """`None` means not computed, and must not be formatted as a number.

        `f"${None:,.0f}"` raises TypeError and took the whole summary down
        with it -- the same shape as the non-numeric lab value that aborted
        the clinical panel. Every refusal branch in this module sets `roi`,
        `npv_3year` and `payback_months` to None deliberately, so the values
        this hit were the intended ones.
        """
        if v is None:
            return "not computed"
        try:
            return format(float(v), spec)
        except (TypeError, ValueError):
            return str(v)

    for f in top:
        lines.append(
            f"- **{f.get('finding', '')}** — {f.get('clinical_benefit', '')}. "
            f"Cost ${_n(f.get('intervention_cost'))} "
            f"({f.get('cost_basis', 'unstated basis')}), "
            f"value ${_n(f.get('outcome_value'))}, "
            f"**ROI {f.get('roi') if f.get('roi') is not None else 'not computed'}:1**, "
            f"NPV({f.get('npv_horizon_years') or 'horizon not stated'}y) ${_n(f.get('npv_personal_horizon'), ',.0f')}."
        )

    clinic = findings_econ.get("clinic_dashboard", {})
    if clinic.get("n_findings"):
        lines += ["", "### Clinic dashboard", clinic.get("summary", ""),
                  f"- Avg cost/patient: ${clinic['avg_cost_per_patient']:,} · "
                  f"avg benefit/patient: ${clinic['avg_benefit_per_patient']:,} · "
                  f"avg ROI {clinic['avg_roi']}:1",
                  f"- Subscription revenue ${clinic['revenue_model_monthly']:,.0f}/mo "
                  f"at {int(clinic['gross_margin']*100)}% margin · "
                  f"payback {clinic['payback_period_months']} mo"]

    payer = findings_econ.get("payer_impact", {})
    if payer.get("affected_members"):
        lines += ["", "### Payer impact", payer.get("summary", ""),
                  f"- Cost per QALY: "
                  f"${payer['cost_per_qaly']:,}" if payer.get("cost_per_qaly")
                  else "- Cost per QALY: n/a",
                  f"- Net modeled savings: ${payer['net_savings']:,}"]

    lines += ["", f"_{DISCLAIMER}_"]
    return "\n".join(lines)


# ─── Master analyzer ───────────────────────────────────────────────────────

def _produce_econ_findings(findings: dict, snps_df: pd.DataFrame,
                            expanded_pgs_result: dict | None = None,
                            hla_result: Mapping[str, Any] | None = None,
                            carrier_result: Mapping[str, Any] | None = None,
                            interactions_result: Mapping[str, Any] | None = None,
                            addiction_result: dict | None = None,
                            metal_oxidative_result: dict | None = None,
                            mr_result: dict | None = None,
                            neurochemistry_result: Mapping[str, Any] | None = None,
                            urologic_result: dict | None = None,
                            clinical_variants_result: Mapping[str, Any] | None = None,
                            phewas_result: Mapping[str, Any] | None = None,
                            immunogenetics_result: Mapping[str, Any] | None = None,
                            wellness_result: dict | None = None,
                            detox_result: dict | None = None,
                            family_planning_result: Mapping[str, Any] | None = None,
                            top_drugs_result: dict | None = None,
                            gut_health_result: dict | None = None,
                            person: dict | None = None,
                            ancestry: Any = None) -> tuple[list[dict], dict | None]:
    """Run every finding producer in order; the error result names the first producer that fails."""
    econ_findings: list[dict] = []
    # One producer's failure stops the whole sheet (a partial sheet would read as complete), and the error names the
    # producer, so the cause is found without a debugger.
    producers = (
        ("_pgx_findings", lambda: _pgx_findings(findings.get("pgx_summary", {}))),
        ("_prs_findings", lambda: _prs_findings(findings.get("prs_summary", {}), ancestry=_prs_superpopulation(ancestry))),
        ("_apoe_findings", lambda: _apoe_findings(findings.get("apoe_genotype"), snps_df)),
        ("_exercise_longevity_findings", lambda: _exercise_longevity_findings(findings)),
        ("_expanded_pgs_findings", lambda: _expanded_pgs_findings(expanded_pgs_result)),
        ("_hla_findings", lambda: _hla_findings(hla_result, ancestry=ancestry, person=person)),
        ("_carrier_findings", lambda: _carrier_findings(carrier_result)),
        ("_interaction_findings", lambda: _interaction_findings(interactions_result)),
        ("_addiction_findings", lambda: _addiction_findings(addiction_result)),
        ("_metal_oxidative_findings", lambda: _metal_oxidative_findings(metal_oxidative_result)),
        ("_mr_findings", lambda: _mr_findings(mr_result)),
        ("_neurochemistry_findings", lambda: _neurochemistry_findings(neurochemistry_result)),
        ("_urologic_findings", lambda: _urologic_findings(urologic_result)),
        ("_clinical_variant_findings", lambda: _clinical_variant_findings(
            clinical_variants_result, observed_age=(person or {}).get("age"), sex=(person or {}).get("sex"))),
        ("_phewas_findings", lambda: _phewas_findings(phewas_result)),
        ("_immunogenetics_findings", lambda: _immunogenetics_findings(immunogenetics_result)),
        ("_wellness_findings", lambda: _wellness_findings(wellness_result)),
        ("_detox_findings", lambda: _detox_findings(detox_result)),
        ("_family_planning_findings", lambda: _family_planning_findings(family_planning_result)),
        ("_top_drugs_findings", lambda: _top_drugs_findings(top_drugs_result)),
        ("_gut_findings", lambda: _gut_findings(gut_health_result)),
    )
    for producer, produce in producers:
        try:
            econ_findings += produce()
        except Exception as e:  # never raise from the pipeline
            return econ_findings, {"status": "error", "error": f"{producer}: {type(e).__name__}: {e}",
                    "findings_with_economics": [], "disclaimer": DISCLAIMER}
    return econ_findings, None


def _declare_monogenic_benefit_id(f: dict) -> str:
    """Return the row's canonical benefit id, declaring a per-gene one for a monogenic row that has none."""
    bid = f.get("canonical_benefit_id") or ""

    # DECLARE A CANONICAL ID FOR MONOGENIC ROWS RATHER THAN LETTING
    # THEM FALL BACK TO A DISPLAY STRING.
    #
    # This is the same defect that once collapsed these rows in the
    # aggregation layer, fixed there and not here, so their IDENTITY
    # kept degrading to a rendered label. A label is not an identity:
    # two spellings of one clinical action do not collide, so a row
    # keyed on one cannot be shown not to double-book.
    #
    # KEYED ON THE GENE, NOT THE PATHWAY, and the distinction cost a
    # correction. This field serves two masters: it establishes
    # IDENTITY and it is the key the dedup loop collapses on. Keying
    # it on the pathway made the three lipid-disorder genes one
    # BOOKING -- correct -- but also one FINDING, which is not: a
    # person carrying all three has three genomic findings and one
    # clinical decision, and the row count fell from 36 to 32.
    #
    # So identity is per gene and the shared decision is expressed
    # where it belongs, in the economic pathway map, which the
    # aggregation layer already consults. One clinical outcome still
    # receives one economic credit; three findings still exist.
    if not bid and f.get("gene") and f.get("kind") == "monogenic":
        from econ.pathways.gene_to_pathway import pathway_for_gene
        if pathway_for_gene(str(f["gene"])):
            bid = f"benefit:monogenic:{str(f['gene']).lower()}"
            f["canonical_benefit_id"] = bid
            f["pathway_id_is_legacy"] = False
    return bid


def _stamp_identity_state(f: dict, bid: str, key: str, fallback_keys: list[dict]) -> None:
    """Stamp canonical or display-string identity on the row and log a display-string key."""
    # STAMP THE IDENTITY STATE ON THE ROW ITSELF, not just on a summary.
    # A counter at the end of the payload tells a reader how many rows
    # were affected; it does not stop any individual row being read as
    # authoritative. Putting the state on the record means a consumer
    # that asks "may I book this?" gets an answer.
    if bid:
        f["identity_state"] = "canonical"
        f["identity_qualification"] = "evidence_qualified"
    else:
        f["identity_state"] = "legacy_display_string"
        f["identity_qualification"] = "legacy_unqualified"
        f["identity_downgrade_reason"] = (
            "no canonical_benefit_id was declared, so this row's "
            "identity is a RENDERED LABEL. A display string is not an "
            "identity: two spellings of one clinical action do not "
            "collide, so this row cannot be shown not to double-book. "
            "The arithmetic may be sound; the claim that this is one "
            "benefit is what is unsupported.")
        fallback_keys.append({
            "finding": f.get("finding", ""),
            "category": f.get("category", ""),
            "display_key": key,
            "risk": ("two spellings of this finding would land in two "
                     "buckets and both would be booked"),
        })


def _stamp_result_qualification(f: dict) -> None:
    """Stamp the result-level qualification on the row, once its identity is known."""
    # RESULT-LEVEL QUALIFICATION, on every row, after identity is known.
    # The call-graph audit measured that no user-visible economic figure
    # carried one -- `[k for k in result if "qualif" in k]` returned []
    # at the result level. This is the fix, applied at the one point in
    # production that already knows both the provenance tier and the
    # identity state. It DOWNGRADES most rows to UNRESOLVED, because the
    # comparator and attribution dimensions genuinely are not
    # established here; see `_row_result_qualification`.
    _rq = _row_result_qualification(f)
    f["result_qualification"] = _rq.status.value
    f["result_bookable"] = _rq.bookable
    f["result_qualification_reason"] = (
        _rq.reasons[0] if _rq.reasons else "")
    f["result_unresolved_dimensions"] = list(_rq.unresolved_inputs)
    f["result_qualification_detail"] = _rq.as_dict()


def _collapse_duplicate(deduped: list[dict], idx: int, f: dict) -> None:
    """Collapse a second route to one benefit: keep the gated, priced or measured record and log the dropped route."""
    kept, dropped = deduped[idx], f
    if f.get("econ_status") and not kept.get("econ_status"):
        # The gated record wins regardless of which arrived first.
        kept, dropped = f, kept
        deduped[idx] = f
    elif (not f.get("econ_status") and not kept.get("econ_status")
          and kept.get("not_valued_reason")
          and not f.get("not_valued_reason")):
        # A ROUTE ITS PRODUCER DECLINED TO PRICE DOES NOT WITHHOLD
        # ANOTHER ROUTE'S VALUE. The prostate PRS row now carries the
        # VOI polygenic refusal and shares one benefit id with the
        # urologic screening row; keeping whichever arrived first let
        # a refusal of one route delete the other route's figure.
        # Neither is gated, so this changes no gated decision.
        kept, dropped = f, kept
        deduped[idx] = f
    elif kept.get("effect_not_measured") and not f.get("effect_not_measured"):
        # A ROW WHOSE EFFECT NO ONE MEASURED DOES NOT DISPLACE ITS SIBLING (review F1): NUDT15 shares the thiopurine decision with
        # TPMT, so a carrier of both must book TPMT's row whichever gene was read first.
        kept, dropped = f, kept
        deduped[idx] = f
    collapsed = kept.setdefault("duplicate_routes_collapsed", [])
    collapsed.append({
        "finding": dropped.get("finding"),
        "category": dropped.get("category"),
        "detection_route": dropped.get("detection_route", ""),
        "withheld_outcome_value": dropped.get("outcome_value"),
    })


def _dedupe_econ_findings(econ_findings: list[dict]) -> tuple[list[dict], list[dict]]:
    """Deduplicate rows on the canonical benefit id (else a display string); return them and the display keys."""
    # Deduplicate: when the same condition appears from both carrier and
    # interaction extractors (e.g. HFE C282Y), keep the higher-value one.
    # ── deduplicate on the CANONICAL BENEFIT where one is declared ────────
    #
    # The old key was `finding.lower().split("-")[0].strip()` -- a display
    # string. Two routes describing one clinical benefit collided only if they
    # happened to spell it the same way, and for HFE C282Y homozygosity they
    # did not: "hfe c282y homozygous" against "hfe c282y/c282y", $1,560 booked
    # twice.
    #
    # The tie-break changed too. Keeping the HIGHER value is precisely how a
    # duplicate wins, so the survivor is now the record that came through the
    # canonical eligibility gate -- the one whose route owns the pathway and
    # whose identity, actionability and parameter fit were all checked. The
    # collapsed routes are recorded on the survivor so the detection is not
    # lost, only its second price.
    seen_conditions: dict[str, int] = {}
    deduped: list[dict] = []
    # THE ONLY DEDUP THAT RUNS IN A REPORT BUILD, and the weakest of the six
    # in this repository. The four typed sites -- cross_modal.BenefitClaim,
    # ValueLedger.add, value_mechanism.resolve_overlaps and
    # gateway.resolve_economic_pathway -- are unreachable from pipeline.py.
    # This one keys on the benefit id ALONE (no arm, no beneficiary, no
    # mechanism) and falls back to a DISPLAY STRING when no canonical id was
    # declared.
    #
    # That fallback is the exact mechanism `econ/cross_modal.py` records
    # costing $1,560: one HFE homozygote booked twice because the carrier
    # table spelled the genotype "HFE C282Y homozygous" and the interaction
    # table spelled it "HFE C282Y/C282Y". Removing it would be worse -- an
    # undeclared record would then never dedup at all -- so it stays, and
    # every use of it is now counted and reported instead of silent.
    fallback_keys: list[dict] = []
    for f in econ_findings:
        bid = _declare_monogenic_benefit_id(f)
        key = bid or ("display:" + f["finding"].lower().split("—")[0].strip())
        _stamp_identity_state(f, bid, key, fallback_keys)
        _stamp_result_qualification(f)
        if key in seen_conditions:
            idx = seen_conditions[key]
            _collapse_duplicate(deduped, idx, f)
            continue
        seen_conditions[key] = len(deduped)
        deduped.append(f)
    return deduped, fallback_keys


def _base_result(econ_findings: list[dict], fallback_keys: list[dict]) -> dict:
    """Build the result dict: status, ranked rows, deduplication provenance and the coverage funnel."""
    result: dict = {
        "status": "success" if econ_findings else "no_findings",
        "n_findings": len(econ_findings),
        "findings_with_economics": econ_findings,
        # `identity_assertion_coverage` is assigned near the RETURN, not
        # here: the loop below still rewrites `outcome_value` from the
        # registry, and a coverage figure computed at this point measured
        # the pre-correction curated numbers. Measured wrong first --
        # $250,300 against rows that actually book $2,550.
        #
        # HOW MUCH OF THE MONEY RESTS ON AN UNASSERTED IDENTITY.
        #
        # The production reachability audit found that of twenty-one finding
        # producers in this module, exactly one -- `_carrier_findings` --
        # constructs an `EconEligibility` and therefore consults the
        # identity gate. A traced `analyze.py` run calls
        # `EconEligibility.resolve` once. On a PGx/APOE-shaped profile,
        # which is what the first traced run produced, **100% of booked
        # value came from rows carrying no identity assertion at all**:
        # $2,850 and 1.5035 QALYs.
        #
        # Refusing those rows would zero essentially the whole output on a
        # judgment this engine cannot ground -- a PGx phenotype's identity
        # rests on the curated rsID-to-star-allele mapping, which is real
        # evidence even though no per-row contract states it. So the gap is
        # COUNTED rather than closed: a reader can see what share of the
        # total carries an identity assertion, and a future producer that
        # starts declaring one moves the number without anyone editing a
        # document. A number can be argued with; an unstated assumption
        # cannot.

        "high_confidence": [f for f in econ_findings if f["confidence"] == "high"],
        "disclaimer": DISCLAIMER,
        # Deduplication provenance, so a display-string key is visible as a
        # weakness rather than passing as an identity.
        "dedup_keyed_on_display_string": fallback_keys,
        "n_dedup_display_fallbacks": len(fallback_keys),
        "n_canonical_identity": sum(
            1 for f in econ_findings
            if f.get("identity_state") == "canonical"),
        # ── RESULT-LEVEL QUALIFICATION SUMMARY, and the coverage funnel ──
        # Reported as separate numerators, never collapsed into one
        # "economic coverage" figure. A single percentage cannot distinguish
        # "we priced it and the evidence is complete" from "we priced it and
        # the comparator is imaginary", and the second is what this
        # repository actually has.
        **_qualified_coverage_funnel(econ_findings),
        "identity_contract_note": (
            "Every economic row carries `identity_state` and "
            "`identity_qualification`. Rows resolved from a display string "
            "are LEGACY_UNQUALIFIED and are not bookable as a distinct "
            "benefit, however well-sourced their arithmetic is — the "
            "unsupported claim is that they are one benefit, not that the "
            "numbers are wrong."),
        "dedup_note": (
            "Deduplication here keys on `canonical_benefit_id` where one is "
            "declared and on a display string otherwise. A display key is "
            "not an identity: two spellings of one clinical action do not "
            "collide and both survive. Records listed under "
            "`dedup_keyed_on_display_string` are the ones exposed to that."),
    }
    return result


def _withheld_by_source(f: dict, cat: str) -> bool:
    """Settle a row its producer declared unvalued, or withhold a hypothetical, genre-mismatched or guideline-no-change one; True if handled."""
    if f.get("registry_basis") == "actionable-unvalued":
        # DECLARED BY THE PRODUCER, AND FINAL. Every branch below
        # withholds the value it refuses (None, `_withheld_value`); this
        # row never had one, and a 0 would claim the action is worth
        # nothing.
        return True
    if cat in HYPOTHETICAL_SOURCES:
        # Surfaced, labeled, and contributing nothing. These panels were
        # silently dead; they are now visible without being counted.
        f["registry_basis"] = "hypothetical"
        f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
        f["roi"] = None
        f["npv_3year"] = None
        f["payback_months"] = None
        return True
    # A SOURCE THAT CANNOT CARRY THE ESTIMAND MAY NOT CARRY THE MONEY.
    #
    # Three curated entries declare "SOURCE-GENRE MISMATCH" in their own
    # `src` -- a narrative review with no clinical outcome, a guideline
    # that makes no recommendation for the gene, a paper about a
    # different intervention. A test already names all three and
    # correctly refuses to count them toward citation coverage. Nothing
    # stopped the dollars: COMT alone contributed $94.5m and 3,235 QALYs
    # to the cohort totals, and $4,170 to the personal sheet.
    #
    # Documenting a broken citation lowered the coverage statistic and
    # left the value standing. The refusal now reaches the money.
    #
    # The finding stays visible -- these are real genotypes and the
    # curated figures are preserved beside them -- it simply carries
    # nothing, like every other refused row.
    if _src_declares_genre_mismatch(f):
        f["registry_basis"] = "source-genre-mismatch"
        f["curated_outcome_value"] = f.get("outcome_value")
        f["curated_qaly_gain"] = f.get("qaly_gain")
        f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
        f["roi"] = None
        f["npv_3year"] = None
        f["payback_months"] = None
        return True
    # A GUIDELINE THAT SAYS CARE DOES NOT CHANGE (audit round 9, P6).
    # The modeled total prices these genes at $0 under their guideline
    # (ISPG 2019 for DRD2/BDNF, ACMG/NSGC for APOE, ...); this table,
    # page one and the pooled reference case priced the same finding
    # again from a curated entry (DRD2: $18,000 on Blum 2014, a narrative
    # paper). One valuation, read from one table.
    from econ.totals.modeled_total import guideline_no_change as _gl_nc
    _gl = "" if f.get("not_valued_reason") else _gl_nc(f)
    if _gl:
        f["not_valued_reason"] = _gl
        f["registry_basis"] = "guideline-no-change"
        f["curated_outcome_value"] = f.get("outcome_value")
        f["curated_qaly_gain"] = f.get("qaly_gain")
        f["outcome_value"] = 0
        f["qaly_gain"] = 0.0
        f["roi"] = None
        f["npv_3year"] = None
        f["payback_months"] = None
        return True
    return False


def _withheld_cea_refuted(f: dict) -> bool:
    """Withhold both sides of a PGx row whose CEA review status the declared predicate refuses; True if handled."""
    # DEMONSTRATED-INVALID PHARMACOGENOMIC VALUE. Zeroed, not dropped.
    # Only `ACTUALLY_UNSUPPORTED` reaches here: a pathway whose effect was
    # measured in the right currency and not found. A pathway whose
    # provenance is merely missing from the canonical CEA registry keeps
    # its value and states so on the row, because absence from a registry
    # is bookkeeping and not evidence about worth.
    # THE PREDICATE, NOT A STRING COMPARE. `economic_value_must_be_refused`
    # is the declared enforcement point, and a bare equality test against
    # a status name would silently stop matching if a member is renamed --
    # which already happened once during this work, when
    # NEEDS_EVIDENCE_REVIEW became RESEARCH_GAP. An unrecognized status
    # fails OPEN, because refusing a value on a string this module does
    # not understand would delete money for a typo.
    if (_cea_st := f.get("cea_review_status")):
        from econ.pathways.pgx.pgx_value_qualification import (
            ValueQualification,
            economic_value_must_be_refused,
        )
        try:
            _cea_status = ValueQualification(_cea_st)
        except ValueError:
            _cea_status = None
        if _cea_status is not None and economic_value_must_be_refused(
                _cea_status):
            f["registry_basis"] = "cea-refuted"
            f["curated_outcome_value"] = f.get("outcome_value")
            f["curated_qaly_gain"] = f.get("qaly_gain")
            f["curated_intervention_cost"] = f.get("intervention_cost")
            f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
            # BOTH SIDES, as `pathway.SUPPRESSED_FROM_PRICED_LIST`'s own
            # docstring promises for an inert row. Charging the test and
            # withholding the benefit is not the conservative direction:
            # it asserts the plan spends money on an action this report
            # is declining to credit. The original is kept for audit.
            f["intervention_cost"] = 0
            f["roi"] = None
            f["npv_3year"] = None
            f["payback_months"] = None
            return True
    return False


def _withheld_by_gate(f: dict, name: str, cat: str) -> bool:
    """Withhold a signal-only, eligibility-gated or policy-refused row; True if handled."""
    if is_signal_only(name, cat):
        f["registry_basis"] = "signal-only"
        f["curated_outcome_value"] = f.get("outcome_value")
        f["curated_qaly_gain"] = f.get("qaly_gain")
        f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
        f["roi"] = None
        f["npv_3year"] = None
        f["payback_months"] = None
        return True
    if "econ_status" in f:
        # THE CANONICAL GATE, AND IT IS FINAL.
        #
        # A record carrying `econ_status` has already been through
        # `EconEligibility.resolve()`, which considered identity, evidence,
        # clinical state, route ownership, actionability and parameter fit
        # in that order. Nothing below may revisit it -- and everything
        # below used to. `coi_key_for_finding()` substring-scans the
        # finding's DISPLAY STRING against `_COI_ROUTES`, which is how a
        # reasoned policy refusal got repriced to $3,900 on the words
        # "cystic fibrosis".
        #
        # Placed above every other branch so display text cannot outrank a
        # declared decision.
        if not f.get("econ_eligible"):
            f["registry_basis"] = "eligibility-refused"
            f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
            f["roi"] = None
            f["npv_3year"] = None
            f["payback_months"] = None
        else:
            f["registry_basis"] = "eligible-declared"
        return True
    if f.get("not_valued_reason"):
        # AN EXPLICIT POLICY REFUSAL, HONORED.
        #
        # The two guards above zero a value by CATEGORY. Neither covers an
        # extractor that deliberately declined to price a specific finding
        # and said so. Without this branch the loop fell through to
        # `coi_key_for_finding`, which substring-scans the finding's
        # human-readable DISPLAY STRING against `_COI_ROUTES`. That routed
        # "Cystic Fibrosis carrier -- reproductive planning" to the
        # 'Pathogenic' anchor on the word "cystic fibrosis" and recomputed
        # $3,900 and 2.2 QALYs -- while `not_valued_reason` remained set on
        # the very same record.
        #
        # What made it costly is that the refusal was correct and reasoned:
        # `_family_planning_findings` documents that pricing a reproductive
        # decision here inflates the implied QALY value by 1/p_carrier,
        # which is 25x at a 4% carrier frequency, and moves the value to
        # `econ/reproductive_canonical.py` as its own arm. A prose match on
        # a label reversed that.
        #
        # The curated figure is preserved beside the zero, as the
        # signal-only branch does, so the policy is auditable rather than
        # invisible.
        f["registry_basis"] = "not-valued-by-policy"
        f["curated_outcome_value"] = f.get("outcome_value")
        f["curated_qaly_gain"] = f.get("qaly_gain")
        f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
        f["roi"] = None
        f["npv_3year"] = None
        f["payback_months"] = None
        return True
    return False


def _registry_key(f: dict, name: str, cat: str):
    """Return the cost-of-illness key for the row, or None after marking a row that has none."""
    if "declared_coi_key" in f:
        # A DECLARED key wins over any prose match, and a declared None
        # terminates routing rather than falling through to the substring
        # scan. Falling through is what let a display label choose a
        # cost-of-illness anchor.
        declared = f.get("declared_coi_key")
        if not declared:
            f["registry_basis"] = "no-declared-anchor"
            # PRESERVE THE WITHHELD FIGURE, as the two zeroing branches
            # above do. Omitting this discarded the curated value without
            # a trace -- most consequentially for cystic fibrosis, which
            # declares no registry anchor and so lost its curated $300,000
            # with nothing recorded. Zeroing a value and erasing the
            # evidence that a value was ever computed are different acts,
            # and only the first is intended here.
            f["curated_outcome_value"] = f.get("outcome_value")
            f["curated_qaly_gain"] = f.get("qaly_gain")
            f["outcome_value"], f["qaly_gain"] = _withheld_value(f)
            f["roi"] = None
            f["npv_3year"] = None
            f["payback_months"] = None
            return None
        key = declared
    else:
        key = coi_key_for_finding(name, cat)
    if not key:
        f["registry_basis"] = "curated"
        return None
    return key


def _reprice_from_registry(f: dict, key) -> None:
    """Recompute the row's value from the registry anchor the pooled engine uses; curated on any failure."""
    try:
        from econ.methods import engine as _eng
        from econ.parameters import params as _ep
        cost_param, qaly_param = _eng.COI_KEY_TO_PARAM[key]
        p_event = (_ep.value("penetrance_celiac_given_dq")
                   if key == "Celiac"
                   else _ep.value("baseline_event_probability"))
        # Adherence too, so the table and the pooled analysis agree
        # exactly rather than differing by a factor nobody can see. Without
        # it the table read 0.09 QALYs against the pooled 0.05, and a
        # reader would have no way to tell which was wrong.
        adh = _eng.adherence_for(key)
        cases = p_event * _ep.value("actionable_rrr") * adh
        # Every new value is computed into a local first and written to the row only once all of them exist, so a
        # failure in a later step (a calculator) leaves the row exactly as it was, apart from its label.
        _curated_outcome = f.get("outcome_value")
        _curated_qaly = f.get("qaly_gain")
        _outcome = round(cases * _ep.restated(cost_param))
        # PER-CASE, matching the field contract at the top of this file
        # ("qaly_gain - QALYs gained per averted event"). This line used to
        # store `cases * anchor` - an EXPECTED value - which
        # `value_of_information._collect` then read as per-case and handed
        # on as `qaly_override`, so `evaluate_pools` multiplied by
        # cases_averted a second time. Costs never had the fault because
        # `ConditionPool.coi_cost()` has no override path at all, so the
        # cost stream reconciled to the dollar while every QALY ran low by
        # the same factor.
        #
        # PREFER THE FINDING-SPECIFIC FIGURE. `qaly_param` is a
        # condition-level bucket -- `qaly_loss_pathogenic_generic` is 2.2
        # QALYs, the decrement of a manifest pathogenic condition. Charging
        # that to a Factor V Leiden HETEROZYGOTE whose action is situational
        # anticoagulation overstates the finding sevenfold; the curated
        # table carries 0.30 for exactly that carrier row. The anchor is the
        # fallback for findings the curated sheet never priced, not the
        # default. An explicit zero-test, not `or`: the Celiac row stores
        # 0.0 and is documented "unused: valued through the Celiac anchor",
        # so it must fall through -- but relying on falsiness would silently
        # do the same to any genuinely zero-value finding.
        _curated_per_case = _curated_qaly
        _per_case = (_ep.value(qaly_param)
                     if _curated_per_case in (None, 0, 0.0)
                     else float(_curated_per_case))
        _basis = ("condition_anchor"
                  if _curated_per_case in (None, 0, 0.0)
                  else "curated_finding_specific")
        _recurring = f.get("cost_basis") == "annual"
        _roi = calculate_roi(f["intervention_cost"], _outcome)
        _payback = calculate_payback_months(f["intervention_cost"], _outcome, recurring_cost=_recurring)
        _npv = calculate_npv(f["intervention_cost"], _outcome, recurring_cost=_recurring)
        f["curated_outcome_value"] = _curated_outcome
        f["curated_qaly_gain"] = _curated_qaly
        f["adherence"] = round(adh, 3)
        f["outcome_value"] = _outcome
        f["qaly_gain"] = _per_case
        f["qaly_basis"] = _basis
        f["expected_qaly_gain"] = round(cases * _per_case, 4)
        f["coi_key"] = key
        f["registry_basis"] = "registry"
        f["roi"] = _roi
        f["payback_months"] = _payback
        f["npv_3year"] = _npv
    except Exception as exc:     # documented "curated on any failure": the registry, the price index and three calculators
        logger.warning("repricing %r from the registry failed (%s: %s); the row is labeled curated",
                       key, type(exc).__name__, exc)
        f["registry_basis"] = "curated"


def _gate_row_value(f: dict) -> None:
    """Route one row through the withholding gates, then reprice it from the registry when it has a key."""
    name, cat = str(f.get("finding") or ""), f.get("category", "")
    if (_withheld_by_source(f, cat) or _withheld_cea_refuted(f)
            or _withheld_by_gate(f, name, cat)):
        return
    key = _registry_key(f, name, cat)
    if key:
        _reprice_from_registry(f, key)


def _allocate_pgx_shared_cost(econ_findings: list[dict], result: dict) -> None:
    """Book the shared PGx reading cost once over the surviving PGx rows and record the allocation."""
    # ── SHARED ACQUISITION COST, BOOKED ONCE, OVER THE SURVIVORS ───────
    # Each PGx row's `cost` is what that pathway would charge ON ITS OWN.
    # Summed they charged $1,250 of testing to one person for information
    # that arrived in a single sequencing run: every model locally right and
    # the portfolio wrong, which is why nothing caught it.
    #
    # ALLOCATED HERE, NOT IN THE PRODUCER, and the position is the point.
    # Deduplication and the evidence withholding both run upstream of this
    # line, so the producer does not yet know which rows will book. Splitting
    # the shared cost there sent $89 of $200 to rows that then vanished --
    # under-booking a shared cost is the same class of error as
    # double-booking it, just in the flattering direction.
    # SURVIVORS BY THE CANONICAL PREDICATE, not by one basis string. A row
    # refused on any other ground kept `cea_review_status`, took a share of
    # the shared cost it will never book, and -- since the refusal wrote 0
    # over its benefit -- would publish an NPV of minus that share.
    from econ.pathways.pathway import economic_refusal as _refused
    _pgx_live = [f for f in econ_findings
                 if f.get("cea_review_status")
                 and f.get("registry_basis") != "cea-refuted"
                 and not _refused(f)]
    if _pgx_live:
        from econ.parameters.shared_test_cost import CONFIRMATORY_REQUIRED, pgx_booking
        # A GENE IS BOOKED ONCE, however many decisions it informs (lane B, B17: CYP2D6 informs two). The genes are distinct here, and a gene's
        # booking is split over its surviving rows below, so a second row of one gene neither adds an assay nor drops out of the total.
        _live_genes = sorted({f["gene"] for f in _pgx_live})
        _booking, _alloc = pgx_booking(
            _live_genes,
            {g: (PGX_ECONOMICS.get(g, {}) or {}).get("cost", 0) for g in _live_genes})
        # A CONFIRMATORY TEST IS BOUGHT ONLY WHEN THE DRUG IS IN PLAY (review F3, 2026-10-15). The row's benefit is scaled by p_rx, the
        # chance the drug is prescribed at all, so the typing that is bought only then costs p_rx of its price in expectation: charging
        # it in full beside a benefit scaled by 2% showed the one pathway whose effect gate passes as loss-making (NPV -$153.64), an
        # artifact. `econ/decision_registry.py` already conditions both sides on exposure; this makes the production row agree.
        for g in _booking:
            if g in CONFIRMATORY_REQUIRED:
                _booking[g] = _booking[g] * float((PGX_ECONOMICS.get(g, {}) or {}).get("p_rx", 1.0))
        _rows_of = {g: [f for f in _pgx_live if f["gene"] == g] for g in _live_genes}
        _row_cost: dict[int, float] = {}
        for g, _rows in _rows_of.items():
            if len(_rows) == 1:
                _row_cost[id(_rows[0])] = round(_booking[g], 2)
                continue
            # whole cents, the remainder one cent at a time, so the gene's booking is preserved exactly (the rule `pgx_booking` states for the pathways)
            _base, _extra = divmod(round(_booking[g] * 100), len(_rows))
            for i, _row in enumerate(_rows):
                _row_cost[id(_row)] = (_base + (1 if i < _extra else 0)) / 100.0
        for f in _pgx_live:
            f["standalone_intervention_cost"] = f.get("intervention_cost")
            f["intervention_cost"] = _row_cost[id(f)]
            f["intervention_cost_basis"] = (
                "confirmatory test, bought for this pathway only if the drug is prescribed (price x p_rx)"
                if f["gene"] in CONFIRMATORY_REQUIRED
                else "allocated share of one shared genome reading")
            if len(_rows_of[f["gene"]]) > 1:
                f["intervention_cost_basis"] += "; this gene's one assay, split over the decisions it informs"
            f["roi"] = calculate_roi(f["intervention_cost"],
                                     f.get("outcome_value"))
            # EVERY FIGURE THAT NETS THE COST, NOT ONLY THE RATIO. The NPV
            # and payback were left at the standalone price, so a row booked
            # at $66.67 still netted $250 in its NPV: across three pathways
            # the NPVs charged $700 against a $200 shared reading, the
            # $500 double count this allocation exists to remove.
            _annual = f.get("cost_basis") == "annual"
            f["payback_months"] = calculate_payback_months(
                f["intervention_cost"], f.get("outcome_value"),
                recurring_cost=_annual)
            f["npv_3year"] = calculate_npv(
                f["intervention_cost"], f.get("outcome_value"),
                recurring_cost=_annual)
        result["pgx_shared_cost_allocation"] = {
            "context": _alloc.context.value,
            "counterfactual": ("the genome already exists and is not bought "
                               "to produce this report, so acquisition is "
                               "sunk and only reading it is chargeable"),
            "naive_per_pathway_total": _alloc.naive_per_pathway_total,
            "shared_portfolio_cost": _alloc.portfolio_cost,
            "confirmatory_per_pathway": {
                g: (PGX_ECONOMICS.get(g, {}) or {}).get("cost", 0)
                for g in _booking if g in CONFIRMATORY_REQUIRED},
            "booked_total": round(sum(_booking.values()), 2),
            "double_counting_removed": round(
                _alloc.naive_per_pathway_total - sum(_booking.values()), 2),
        }


def _record_valuation_counts(econ_findings: list[dict], result: dict) -> None:
    """Record how many rows each valuation basis covers and what the PGx refusals withheld."""
    result["n_registry_valued"] = sum(
        1 for f in econ_findings if f.get("registry_basis") == "registry")
    result["n_curated_valued"] = sum(
        1 for f in econ_findings if f.get("registry_basis") == "curated")
    result["n_signal_only"] = sum(
        1 for f in econ_findings if f.get("registry_basis") == "signal-only")
    _refuted = [f for f in econ_findings
                if f.get("registry_basis") == "cea-refuted"]
    result["n_pgx_value_withheld"] = len(_refuted)
    result["pgx_dollars_withheld"] = round(sum(
        f.get("curated_outcome_value") or 0 for f in _refuted))
    result["pgx_qaly_withheld"] = round(sum(
        f.get("curated_qaly_gain") or 0 for f in _refuted), 4)
    result["pgx_value_withheld"] = [{
        "finding": f.get("finding"),
        "withheld_outcome_value": f.get("curated_outcome_value"),
        "withheld_qaly_gain": f.get("curated_qaly_gain"),
        "evidence_tier": f.get("cea_effect_status"),
        "effect_source": f.get("cea_effect_source"),
        "reason": f.get("cea_reason"),
    } for f in _refuted]
    result["n_hypothetical"] = sum(
        1 for f in econ_findings if f.get("registry_basis") == "hypothetical")


def analyze_health_economics(findings: dict | None, snps_df: pd.DataFrame,
                             expanded_pgs_result: dict | None = None,
                             hla_result: Mapping[str, Any] | None = None,
                             carrier_result: Mapping[str, Any] | None = None,
                             interactions_result: Mapping[str, Any] | None = None,
                             addiction_result: dict | None = None,
                             metal_oxidative_result: dict | None = None,
                             mr_result: dict | None = None,
                             neurochemistry_result: Mapping[str, Any] | None = None,
                             urologic_result: dict | None = None,
                             clinical_variants_result: Mapping[str, Any] | None = None,
                             phewas_result: Mapping[str, Any] | None = None,
                             immunogenetics_result: Mapping[str, Any] | None = None,
                             wellness_result: dict | None = None,
                             detox_result: dict | None = None,
                             family_planning_result: Mapping[str, Any] | None = None,
                             top_drugs_result: dict | None = None,
                             gut_health_result: dict | None = None,
                             person: dict | None = None,
                             ancestry: Any = None) -> EconomicsResult:
    """Compute clinical & payer ROI for genomic interventions.

    Stage 17 (`pipeline/stages/health_economics.py`). Inputs: `findings` (the
    pipeline's summary findings: PGx, PRS, APOE, exercise) with `snps_df`, plus each
    module's result; a module that did not run passes None. `person` carries OBSERVED
    sex and age only (never a model default); the ClinVar producer uses them to refuse
    and convert exactly as the pooled engines do (econ.pool_inputs, audit round 7, A5).
    `ancestry` is the person's ancestry as a `core.person_attribute.PersonAttribute`: a value stratified by ancestry
    at its source (HLA-B*58:01 and allopurinol) is booked only for an observed ancestry inside a published group, and an
    observed ancestry that names one of the five 1000 Genomes superpopulations (a call the ancestry module made and stands
    behind) places the CAD polygenic score among the person's own group (A19).

    Accepts results from all pipeline analysis modules and produces economic findings
    for every data source that has a valuation pathway: the producers run in order
    (one failure returns an error result naming it), the rows are deduplicated on their
    canonical benefit, ranked by ROI, gated and repriced from the registry, ranked
    again, and the shared PGx reading cost is booked once. Output: the economics result
    (rows under `findings_with_economics`, counts, coverage, clinic and payer scaling).
    """
    findings = findings or {}
    econ_findings, error = _produce_econ_findings(
        findings, snps_df, expanded_pgs_result=expanded_pgs_result, hla_result=hla_result,
        carrier_result=carrier_result, interactions_result=interactions_result,
        addiction_result=addiction_result, metal_oxidative_result=metal_oxidative_result,
        mr_result=mr_result, neurochemistry_result=neurochemistry_result,
        urologic_result=urologic_result, clinical_variants_result=clinical_variants_result,
        phewas_result=phewas_result, immunogenetics_result=immunogenetics_result,
        wellness_result=wellness_result, detox_result=detox_result,
        family_planning_result=family_planning_result, top_drugs_result=top_drugs_result,
        gut_health_result=gut_health_result, person=person, ancestry=ancestry)
    if error is not None:
        return error

    econ_findings, fallback_keys = _dedupe_econ_findings(econ_findings)

    # Rank by ROI (highest first); keep None ROIs last.
    econ_findings.sort(key=lambda f: (f.get("roi") or 0), reverse=True)

    result = _base_result(econ_findings, fallback_keys)
    # the called warfarin genotypes, read from the per-gene summary this function already receives (E-885): the person-level warfarin value reads them from here
    from econ.totals.warfarin_genotype import genotypes_from_summary as _warfarin_genotypes
    if (_wg := _warfarin_genotypes((findings or {}).get("pgx_summary"))):
        result["warfarin_genotypes"] = _wg
    # ── Gate the per-finding table behind the registry ────────────────────
    # The aggregate corrections landed but the TABLE still printed the raw
    # curated figures, so APOE showed a 1.5-QALY gain and a $250,000 outcome
    # value in Section 3 while the pooled analysis two pages earlier reported
    # 0.05 QALYs for the same variant. One document, one variant, two answers
    # thirty-fold apart. Where a finding routes to a condition anchor, the
    # displayed value is now recomputed from the registry the same way the
    # pooled engine computes it, and the curated figure is kept beside it so
    # the correction is visible rather than banked.
    for f in econ_findings:
        _gate_row_value(f)

    econ_findings.sort(key=lambda f: (f.get("roi") or 0), reverse=True)
    _allocate_pgx_shared_cost(econ_findings, result)
    _restate_personal_npv(econ_findings)     # after every step that rewrites npv_3year in place

    _record_valuation_counts(econ_findings, result)
    # AFTER every loop that rewrites a value. Computed at the point the
    # result dict is built, this summed the curated figures the registry
    # correction had not yet replaced.
    result["identity_assertion_coverage"] = _identity_assertion_coverage(
        econ_findings)
    result["clinic_dashboard"] = scale_to_clinic(result)
    result["payer_impact"] = scale_to_payer(result)
    return result


# ══════════════════════════════════════════════════════════════════════════
# PERSONAL ECONOMIC-IMPACT ANALYSIS (standalone economic_analysis.html)
# ══════════════════════════════════════════════════════════════════════════
#
# Models the individual's 10-year modeled economic impact of ACTING on their
# results — expected medical-cost avoidance + monetized quality-of-life (QALY)
# gains, net of intervention cost — across genomic (PGx / carrier / PRS) and
# blood-work (PREVENT cardiovascular risk, prediabetes, biological age)
# findings. All figures are population-average model estimates, not a promise
# for any individual; the disclaimer is surfaced prominently in the report.

VALUE_PER_QALY = _wtp_grid((1.0,))[0]          # the registered willingness to pay per QALY


def personal_horizon_years() -> float:
    """The personal sheet's horizon in years: the registry's `horizon_years_personal`, read at CALL time.

    It was the module constant `PERSONAL_HORIZON_YEARS = 10`, a second copy of the registry value frozen at
    import, so a horizon scenario that moved the engine could not move this sheet (P1; review Q10,
    2026-11-22)."""
    from econ.parameters import params as _ep
    return float(_ep.value("horizon_years_personal"))


def _years_text(h) -> str:
    """A horizon in years as a person reads it: 10, not 10.0 (the registry holds it as a float)."""
    return f"{h:g}" if isinstance(h, int | float) else str(h)


def _midpoint_discount() -> float:
    """The present-value factor at the personal horizon's midpoint, from the registry's discount rate and horizon at CALL time.

    Expected event costs below are one-time amounts realized at some point inside the horizon, not annual
    flows, so they are discounted to present value at the horizon midpoint: the standard simplification when
    event timing within a window is unmodeled. Without this the report labels its output "Over 10 years" while
    summing undiscounted future dollars as if they were present dollars, which overstates the benefit. It was
    `_MIDPOINT_DISCOUNT`, frozen at import from the module's `DISCOUNT_RATE` (P1)."""
    from econ.parameters import params as _ep
    return 1.0 / (1.0 + float(_ep.value("discount_rate"))) ** (personal_horizon_years() / 2.0)


_ANALYSIS_COST = 700
"""One-time cost of acquiring the information: ~$200 consumer genome plus
~$500 lab panel, US list prices, order-of-magnitude.

NOW LOAD-BEARING. This used to feed only a display ROI. It is subtracted in
`cash_perspectives` to produce the full-program figure, and that figure
decides whether the program is called cost-saving. A run whose downstream
cash impact falls between 0 and $700 flips verdict on this number alone, so
it is an assumption the report has to state rather than bury."""

# Cost-of-illness / intervention assumptions (US, order-of-magnitude, 10-yr).
# RETIRED COPIES, bound to the registry rather than restated.
#
# These were hardcoded duplicates of parameters that are already registered
# with tiers and citations, and the code read the copies. Measured: zeroing
# `statin_rrr_primary` in the registry left the booked avoided cost unchanged
# at $3,895.76, so the probabilistic sensitivity analysis and the tornado
# were structurally blind to every pathway that used these. The values were
# numerically identical, which is exactly why it went unnoticed -- a copy
# only diverges once someone corrects one of them.
#
# Their sole consumer was the PREVENT economic block below, which is now
# gated (see PREVENT_EVIDENCE_STATE). They are kept, and bound, so that a
# future consumer picks up a registered parameter rather than a literal.
# Accessors, not constants: `params` is imported lazily throughout this
# module to avoid a circular import, so a module-level `_ep.value(...)`
# cannot run here. Functions also mean a registry override at runtime is
# picked up, which a module-level snapshot would freeze out -- and being
# frozen out of the registry is the whole defect.
def _mace_cost() -> float:
    from econ.parameters import params as _ep
    return float(_ep.restated("coi_mace"))


def _mace_qaly() -> float:
    from econ.parameters import params as _ep
    return float(_ep.value("qaly_loss_mace"))


def _statin_rrr() -> float:
    from econ.parameters import params as _ep
    return float(_ep.value("statin_rrr_primary"))


_STATIN_COST_10YR = 500           # no registered twin; see the evidence queue

#: Why PREVENT-derived economics are not booked. THE REASON CHANGED, AND THE
#: ANSWER DID NOT.
#:
#: This gate originally said the 40 AHA PREVENT 2023 coefficients had been
#: transcribed from a third-party package rather than the paper they cite,
#: so they could not be checked against their own citation. That is no
#: longer true. All 40 were verified against Khan SS et al. Circulation
#: 2024;149:430-449, Supplemental Table S12.A, by exact float equality, and
#: `prevent_ascvd_10yr` reproduces the worked example in Supplemental
#: Appendix 4 to every printed digit. The two behaviors that reach the
#: dollars -- age protective on 5.2% of a 15,360-profile covariate grid, and
#: a statin RAISING the estimate above ~163 mg/dL non-HDL-C -- are now known
#: to be properties of the published equation, not transcription errors.
#: docs/evidence/PREVENT-PRIMARY-SOURCE.md.
#:
#: The monetization stays blocked, because it was never the equation that
#: was missing. `econ/prevent_chain.py` measures the eight links between a
#: risk percentage and a dollar; verifying link 1 moved the weakest link to
#: link 2 and left the endpoint unbookable. Three links are unverified for
#: reasons independent of the coefficients: no reclassification analysis
#: exists in this repository, the 7.5% threshold is unregistered, and
#: relative-to-absolute composition is an assumption. A correct risk
#: equation does not make the dollars hanging off it correct.
#:
#: The risk percentage is still displayed. Only the monetization is blocked.
#: See docs/evidence/PREVENT-AUDIT.md Part 3.
PREVENT_EVIDENCE_STATE = "RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"
_T2D_COST = 85_000                # lifetime excess medical cost of T2D
_T2D_QALY = 2.0
# THE EFFECT AT THE HORIZON IT IS APPLIED OVER. 0.58 is the DPP trial's
# lifestyle effect at a mean 2.8 years (Knowler 2002, PMID 11832527); this row
# applies the effect to a 10-year progression probability, and over 10 years
# since randomization the reduction was 34% (DPPOS, Knowler 2009, PMID
# 19878986). The other DPP constants remain unsourced.
_DPP_RRR = 0.34                   # lifestyle-program incidence reduction, 10 yr
_DPP_COST_10YR = 3_000
_PREDIAB_PROGRESSION_10YR = 0.35  # prediabetes → diabetes over ~10 yr

# Shared with value_of_information: averting a case frees the MARGINAL cost of that
# case, not its AVERAGE lifetime cost (fixed capacity persists whether or not one
# case is prevented). ONE SOURCE OF TRUTH, THE REGISTRY (A2, 2026-11-22): the
# fallback was a typed 0.60. `_marginal_cost_fraction()` reads the registry's
# `marginal_cost_fraction` at call time; the constant is its value at import.
_MARGINAL_COST_FRACTION = _param_value("marginal_cost_fraction")


def _marginal_cost_fraction() -> float:
    """The registry's marginal cost fraction (0.60, an assumption since D-045), read at CALL time (A2)."""
    from econ.parameters import params as _ep
    return float(_ep.value("marginal_cost_fraction"))




# Personal-economics categories mapped to the same three adherence archetypes
# the pooled engine uses. Keyed on what acting on the finding asks of the
# person — a daily tablet, an appointment you attend, or a habit you keep —
# because that, not the disease, is what predicts whether they keep doing it.
# Anything unmapped falls back to ``adherence_default`` rather than to 1.0, so
# a gap in this table shows up as a discount rather than as a flattering
# silence.
_CATEGORY_ADHERENCE: dict[str, str] = {
    "Pharmacogenomic / genomic": "adherence_pharmacological",
    "HLA Pharmacogenomics":      "adherence_pharmacological",
    "Neurochemistry":            "adherence_pharmacological",
    "Cardiovascular":            "adherence_pharmacological",
    "Clinical Variant":          "adherence_screening",
    "Carrier Screening":         "adherence_screening",
    "PheWAS Biomarker":          "adherence_screening",
    "Expanded Polygenic Score":  "adherence_screening",
    "Mendelian Randomization":   "adherence_screening",
    "Compound Interaction":      "adherence_screening",
    "Metabolic":                 "adherence_lifestyle",
    "Addiction Genetics":        "adherence_lifestyle",
    "Wellness Genetics":         "adherence_lifestyle",
    "Biological aging":          "adherence_lifestyle",

    # The curated per-finding tables use a second, different vocabulary for the
    # same idea (``source=`` on _econ_record rather than the category passed to
    # add()). Both are mapped here so one table governs adherence everywhere;
    # keeping two would let the cohort view drift from the individual view,
    # which is the defect this consolidation exists to remove.
    "Pharmacogenomics":          "adherence_pharmacological",
    "Top-Drugs PGx Screen":      "adherence_pharmacological",
    "Genotype":                  "adherence_pharmacological",
    "Polygenic Risk":            "adherence_pharmacological",
    "Clinical Variant (ClinVar)": "adherence_screening",
    "Immunogenetics":            "adherence_screening",
    "Urologic/GU":               "adherence_lifestyle",
    "Metal/Oxidative":           "adherence_lifestyle",
    "Detoxification":            "adherence_lifestyle",
    "Exercise / Lifestyle":      "adherence_lifestyle",
    "Longevity":                 "adherence_lifestyle",
    "Family Planning":           "adherence_screening",
}

# Categories the rest of the model has decided not to monetize. Section 1 keeps
# them in value_of_information.NOT_VALUED and Section 2 lists them under
# ``not_monetized``; the cohort views below scaled them anyway, so one document
# both declined to price a finding and multiplied it across 100,000 members.
# Longevity only. Its composite re-aggregates variants that are already priced
# individually, so giving it a value would double-count by construction — and it
# already emits zeros, so excluding it changes no number. Family Planning is NOT
# here: partner-testing value is a genuine, separately-derived benefit stream
# (partner carrier frequency x child clinical risk x cost of an affected child),
# and it is now POOLED against the carrier-screening line that prices the same
# reproductive decision at a flat $2,000, rather than dropped. Pooling keeps the
# better-derived estimate and discounts the other; dropping it lost real value.
COHORT_NOT_VALUED = ("Longevity",)


def personal_terms(category: str, avoided: float, qaly: float, intervention: float, *, itt_effect: bool = False) -> dict:
    """The personal sheet's arithmetic for one item: marginal cost, midpoint discount and the category's adherence, applied to the
    cash, the QALYs and the cost of acting alike. One function, used by the sheet and by econ/projected_value.py, so a projected
    figure is exactly what this sheet would have printed."""
    # an effect measured intention-to-treat (the DPPOS 10-year reduction) already contains its trial's non-adherence; multiplying
    # the category's adherence in again counts it twice (final audit M6, econ/engine.EFFECT_ALREADY_NET_OF_ADHERENCE)
    adh = 1.0 if itt_effect else _adherence_for_category(category)
    _md = _midpoint_discount()
    avoided = avoided * _marginal_cost_fraction() * _md * adh
    qv = qaly * VALUE_PER_QALY * _md * adh
    return {"avoided": round(avoided), "qaly": round(qaly * adh, 2), "qaly_value": round(qv),
            "intervention": round(intervention * adh), "net": round(avoided + qv - intervention * adh), "adherence": round(adh, 3),
            # the three multipliers the figure applies, so the printed inputs reproduce it (D-A-123)
            "marginal_cost_share": round(_marginal_cost_fraction(), 4), "midpoint_discount": round(_md, 4), "value_per_qaly": round(VALUE_PER_QALY)}


def curated_projection(row: dict) -> dict | None:
    """What the curated per-condition model computes for a row the audit refused (2026-10-21, owner: "we should still show them what
    GenomeLens computes"): the averted outcome and the QALY gain times the curated prevalence, through `personal_terms`. None when
    the row carries no curated figure. The prevalence is a population quantity standing in for the chance the outcome arises for this
    person; the caller labels it as the assumption it is."""
    outcome, q = row.get("curated_outcome_value"), row.get("curated_qaly_gain")
    try:
        outcome, q = float(outcome or 0), float(q or 0)
        prev, cost = float(row.get("prevalence") or 0), float(row.get("intervention_cost") or row.get("cost") or 0)
    except (TypeError, ValueError):
        return None
    if outcome <= 0 and q <= 0:
        return None
    if row.get("kind") == "mr" and row.get("mr_excess_risk") is not None:
        # A MENDELIAN-RANDOMIZATION ROW'S FIGURE IS ALREADY AN EXPECTATION (E-128, 2026-11-29): `_mr_findings` stores the attributable burden,
        # (RR - 1) x the 10-year baseline risk x the cost of illness, and the QALY loss on the same excess risk, so the chance is inside the
        # figure. Weighting it by the baseline risk again (its `prevalence`) cut BMI to type 2 diabetes at RR 1.20 from $2,550 to a seventh.
        t = personal_terms(row.get("category") or "Pharmacogenomic / genomic", outcome, q, cost)
        return {**t, "inputs": {"attributable burden over 10 years (USD)": outcome, "attributable QALY loss": q,
                                "excess 10-year risk (already inside the burden)": float(row["mr_excess_risk"]), "cost of acting (USD)": cost}}
    # A GENOTYPE'S OWN CHANCE REPLACES THE POPULATION PREVALENCE where the row registers one (D-A-109): the person's penetrance or conditional risk,
    # labeled as such, so the scenario is not a payer quantity. No curated row registers one today; the field is read when a row carries it.
    own = row.get("personal_chance")
    try:
        own = None if own is None else float(own)
    except (TypeError, ValueError):
        own = None
    if own is not None:
        t = personal_terms(row.get("category") or "Pharmacogenomic / genomic", outcome * own, q * own, cost)
        return {**t, "inputs": {"outcome if it occurs (USD)": outcome, "QALY gain if it occurs": q,
                                "chance it arises (this genotype's own risk)": own, "cost of acting (USD)": cost}}
    t = personal_terms(row.get("category") or "Pharmacogenomic / genomic", outcome * prev, q * prev, cost)
    return {**t, "inputs": {"outcome if it occurs (USD)": outcome, "QALY gain if it occurs": q, "chance it arises (curated prevalence)": prev,
                            "cost of acting (USD)": cost}}


def _adherence_for_category(category: str) -> float:
    """Adherence multiplier for a personal-economics category.

    Empirical where the literature measures adherence directly; an assumption
    where it stands in for screening uptake or behavioral maintenance. The
    output is an adherence-adjusted SCENARIO, not an observed real-world
    figure, and §37 asks that the difference be stated rather than blurred.
    """
    try:
        from econ.parameters import params as _ep
        return float(_ep.value(
            _CATEGORY_ADHERENCE.get(category, "adherence_default")))
    except (ImportError, KeyError, TypeError, ValueError):     # no registry, an unknown key, or not a number
        # The page must still produce a number if the registry is missing. It
        # then produces the older, undiscounted one — which is the reason the
        # item carries its adherence factor, so the report can say which.
        return 1.0


def cash_perspectives(total_avoided: float, total_intervention: float,
                      testing_cost: float, total_net: float,
                      has_items: bool) -> dict:
    """The two cash figures and the verdict that keys on the honest one.

    TWO PERSPECTIVES, AND THE WHOLE PROGRAM IS THE HONEST ONE.

    `downstream` asks what happens to spending AFTER the test is already paid
    for: a management question, and the perspective under which most
    genotype-guided care looks good. `full_program` subtracts the cost of
    testing, which is the perspective of whoever is deciding whether to run
    GenomeLens at all.

    They routinely disagree in sign, and reporting only the first is how a
    program gets called "cost-saving" when buying the information costs more
    than the spending it avoids. So the verdict keys on the full-program
    figure and the downstream figure is reported beside it with its
    perspective named, rather than dropped.

    Pulled out of `analyze_personal_economics` so the rule can be tested
    directly instead of through a reconstructed economics input -- a test
    that rebuilt this arithmetic would pass whatever production did.
    """
    downstream = total_avoided - total_intervention
    full_program = downstream - (testing_cost or 0.0)
    if not has_items:
        # NOTHING WAS EVALUATED. Reading `total_net <= 0` here would conclude
        # "not cost-effective" from a figure that is zero because nothing was
        # measured, not because findings were weighed and found wanting. On
        # the public genome that printed "not cost-effective at this
        # threshold" beside a reference case of $3,593.
        verdict = "not evaluated - no findings carried a monetizable pathway"
    elif full_program > 0:
        verdict = "cost-saving"                        # genuine money back
    elif downstream > 0:
        # The management side returns cash; buying the information costs more
        # than it returns. Naming the perspective is the whole point -- this
        # used to render as a plain "cost-saving".
        verdict = ("cost-saving from the downstream-management perspective "
                   "only; including the cost of testing, the program adds cost")
    elif total_net > 0:
        verdict = "cost-effective (adds cost, worth it per QALY)"
    else:
        verdict = "not cost-effective at this threshold"
    return {
        "downstream_cash_impact": downstream,
        "full_program_cash_impact": full_program,
        "verdict": verdict,
        "is_cost_saving": full_program > 0,
        "is_cost_saving_downstream_only": downstream > 0 and full_program <= 0,
    }


def _add_personal_item(items: list[dict], category: str, finding: str, avoided: float,
                       qaly: float, intervention: float, confidence: str, basis: str,
                       economic_pathway_id: str = "", pathway_id_is_legacy: bool = True,
                       gene: str = "", condition: str = "", variant: str = "",
                       action: str = "", itt_effect: bool = False) -> None:
    """Append one priced item to the personal sheet, adjusted by `personal_terms`."""
    # IDENTITY, CARRIED NOT RE-DERIVED. `add` used to take no gene, so every
    # record it emitted reached the payload with gene="" and condition_id=""
    # and downstream code recovered identity by sniffing display text —
    # `_classify_category` matched category strings, pathway ids were
    # slugified from finding names. That is why a monogenic surveillance
    # finding was routed to the medication section, why one gene resolved to
    # two anchors, and why a reproductive finding escaped NOT_VALUED: each
    # consumer guessed identity from a label rather than being told it.
    #
    # Silent defaults on identity fields are more dangerous than silent
    # defaults on values: a wrong number is one wrong number, whereas a
    # wrong identity selects a different parameter set and yields a figure
    # that is internally consistent and about the wrong thing.
    # REAL-WORLD ADHERENCE. Everything below is trial efficacy: the benefit
    # if the person does the thing. The pooled payer analysis in
    # value_of_information already charges the efficacy-to-effectiveness
    # gap; this page was still reporting the undiscounted figure, so one
    # report described the same genome two ways. Same three archetypes,
    # keyed on what acting actually asks of the person.
    # MARGINAL vs AVERAGE: the per-condition cost constants here (_MACE_COST,
    # _T2D_COST, the lifetime COI figures) are AVERAGE costs. Averting one case
    # frees only the marginal cost — a large share of average cost is fixed
    # capacity that persists. Scale the cash side down accordingly; this only
    # ever reduces the claimed saving. See _marginal_cost_fraction (the registry's value).
    # Discount to present value over the stated horizon (see
    # _midpoint_discount) so "over N years" describes the arithmetic.
    # Benefit and ongoing cost are scaled by the same factor: someone who
    # stops taking the statin stops paying for it. Scaling only the benefit
    # would be as wrong in the other direction. (All in `personal_terms`.)
    _t = personal_terms(category, avoided, qaly, intervention, itt_effect=itt_effect)
    items.append({
        # Empty for items this function synthesizes from module results
        # that never passed through _econ_record; those have no counterpart
        # on the other pricing path, so there is nothing to reconcile.
        "economic_pathway_id": economic_pathway_id,
        "pathway_id_is_legacy": pathway_id_is_legacy,
        "category": category, "finding": finding,
        "gene": gene, "condition": condition, "variant": variant,
        "avoided": _t["avoided"], "qaly": _t["qaly"],
        "qaly_value": _t["qaly_value"], "intervention": _t["intervention"],
        "net": _t["net"],
        "confidence": confidence, "basis": basis,
        # THE DECISION THIS FINDING BEARS ON, as opposed to `basis`, which
        # describes the METHOD used to value it. Page 2 renders the decision
        # in its middle column; with only `basis` available it fell through
        # to an em-dash on 42 of 43 findings, so the column that answers
        # "what would I do about this" was blank for everything.
        "action": action,
        "adherence": _t["adherence"],
    })


# ── HLA drug-hypersensitivity — VALUED UPSTREAM, NOT HERE ──
#
# SECOND HLA PATH COLLAPSED, for the same reason the carrier path below it
# was. `_hla_findings` already emits every carried allele into
# findings_with_economics, where the parametric path prices it. This block
# priced each one AGAIN off `outcome_value * 0.15` — a bare multiplier with
# no stated meaning — and passed the full `qaly_gain` through without
# conditioning on whether the drug is ever prescribed.
#
# It surfaced on the first real genome the engine has run. HLA-A*31:01
# carbamazepine hypersensitivity came out at $16,379 here against $210 from
# the parametric path — 78x apart, which tripped the reconciliation gate and
# blocked the PDF. The parametric figure is the defensible one: it
# multiplies by the probability the drug is actually prescribed, and most
# people never take carbamazepine. Valuing avoided harm from a drug nobody
# is taking is the same error as pricing a finding nobody can act on.

# ── Carrier screening (personal) — VALUED UPSTREAM, NOT HERE ──
#
# SECOND CARRIER PATH COLLAPSED. This block valued every carrier result a
# second time, in parallel with `_carrier_findings`, using different
# multipliers (0.30 / 0.05 against that function's prevalence weighting) and
# passing neither gene nor pathway id. So one HFE C282Y carrier result was
# simultaneously withheld by `_carrier_findings` — which correctly marks
# partner testing as a reproductive action NOT_VALUED forbids pricing — and
# priced at $5,576 here, arriving in the payload with gene='' and no
# pathway id, therefore unlinkable to the record that had refused it.
#
# The general shape, and this is its fourth instance in this file: a policy
# enforced at a call site is bypassed by the next path that reaches
# monetization. `_carrier_findings` emits into findings_with_economics like
# every other extractor and is now the single carrier valuation path.

# ── Seven second paths, COLLAPSED like the HLA and carrier paths above ──
#
# Each block below used to price a finding that its upstream producer
# already emits into findings_with_economics. It multiplied a curated figure
# by a bare constant (0.25, 0.10, 0.12, 0.08, 0.3) and bypassed every refusal
# the registry loop applies. COMT and OPRM1 are source-genre mismatches
# there, Addiction Genetics is a hypothetical source, and the vitamin D
# wellness row is refused; all four were booked here anyway. On a synthetic
# reference profile these blocks made up 100% of the personal total
# ($89,250), and none of it carried a pathway id.
#
# The upstream row is the single valuation. Where the upstream producer,
# run on this same item, emits nothing, the finding is reported here
# without a value and with the reason -- never dropped.
def _second_path_unvalued(not_monetized: list[dict], category: str, label: str,
                          decision: str, upstream: object) -> None:
    """Report a finding without a value when its upstream producer emits no row for it."""
    if upstream:
        return
    not_monetized.append({
        "withheld_by_policy": False,
        "category": category,
        "finding": label,
        "decision": decision or "Reported without a value.",
        "indicative_cost": None,
        "reason": _second_path_reason(label),
    })


def _second_path_reason(label: str) -> str:
    """The one verdict of a second-path finding (E-211): a finding whose label names a gene with a guideline no-change ("Stress Resilience
    (BDNF) — ...", ISPG 2019) is valued at zero by that guideline, in the reconcile layer's own words for a static route (the modeled
    total's one table, read by `per_finding_reconcile._row_genes`: one gene, one verdict), so this list and the projected table say the same
    zero; every other one is not priced."""
    from econ.qualification.per_finding_reconcile import _row_genes
    from econ.totals.modeled_total import guideline_no_change, resolve_gene_route
    for g in sorted(_row_genes({"finding": label})):
        rt = resolve_gene_route(g)
        if rt and rt[0] == "ZERO_DECISION_DELTA" and guideline_no_change({"gene": g, "finding": label}):
            return rt[1]
    return ("Not priced: no economic model covers this finding, and no "
            "figure is assigned in its place.")


def _genomic_refused(f: dict, label: str, _ident: dict, not_monetized: list[dict]) -> bool:
    """Route a genomic finding its producer refused to `not_monetized`; True when it was routed."""
    # REFUSE, DO NOT DEFAULT. This read `f.get("prevalence", 0.15)` and
    # `f.get("cost", 200)`, so a record that omitted either was priced
    # off a constant instead of being reported as unvaluable. The
    # failure was invisible by construction: every record missing both
    # produced the SAME plausible-looking figure, so seven findings
    # across four genes all reported $2,579 averted, 0.004 QALY and
    # $100 to act, and nothing looked broken enough to check.
    #
    # This is also the mechanism by which "findings without a
    # registry-backed pathway are reported without a value rather than
    # assigned one" stopped being true — the default WAS the value.
    # A finding the producing extractor marked unvaluable. Checked
    # before the completeness gate because "we decline to price this"
    # is a different statement from "this record is malformed", and
    # the reader deserves the real reason.
    # ANY REFUSAL, NOT ONLY A STATED REASON. A row refused by its own
    # source (registry_basis "source-genre-mismatch": COMT, OPRM1,
    # nutrition, detox) carries no `not_valued_reason`, so it fell
    # through to the branch below and was told "the parametric figure
    # is the report's answer" -- of a figure the refusal withheld.
    from econ.pathways.pathway import economic_refusal as _refusal
    _why = f.get("not_valued_reason") or _refusal(f)
    _route_state = None
    if _why and str(_why).startswith("hypothetical source panel"):
        # A panel row whose gene the modeled total already decides
        # says so (2026-09-26), rather than "hypothetical".
        from econ.totals.modeled_total import resolve_gene_route
        _rt = resolve_gene_route(f.get("gene", ""), f.get("drug"))
        if _rt is not None:
            _route_state, _why = _rt
    if _why:
        not_monetized.append({
            **_ident,
            # POLICY, not a data gap. This record was refused a value
            # on principle; the block below refuses one because an
            # input was missing. Only the first is a contradiction if
            # another path prices the same gene.
            "withheld_by_policy": True,
            "category": f.get("category") or "Carrier Screening",
            "finding": label,
            "decision": f.get("clinical_benefit")
            or "Reported without a value.",
            # NO PRICE FOR A REFUSED ACTION. The cost on a refused
            # record belongs to the record the refusal declined: it
            # printed "Indicative cost of acting: $400" beside a
            # source that does not support the action, and $300
            # beside a guideline that advises against it. The
            # reproductive route states its own sourced prices.
            "indicative_cost": None,
            "reason": _why,
            **({"state": _route_state or f.get("per_finding_state")}
               if (_route_state or f.get("per_finding_state")) else {}),
        })
        return True
    return False


def _genomic_unpriced(f: dict, label: str, _ident: dict, not_monetized: list[dict]) -> bool:
    """Route a genomic finding the curated model does not price to `not_monetized`; True when routed."""
    # ROUTED DELIBERATELY, NOT BY A KEY THAT NEVER MATCHED.
    #
    # `_econ_record` emits the cost of acting as `intervention_cost`;
    # this gate asked for `cost`. No record from that producer carries
    # `cost`, so `missing` was `["cost"]` for EVERY genomic finding and
    # the `continue` below fired unconditionally — the curated pricing
    # path was unreachable, and 28 fully-costed findings (BRCA1, LDLR,
    # APOB, APOE, CYP2C19 among them) were published as "Unvaluable —
    # incomplete economics" citing a missing input none of them lacked.
    #
    # Making the path reachable is not the fix. When it is reached, the
    # reconciliation gate rejects nine findings outright: BRCA1 curated
    # -$41 against parametric $17,308 (422x), APOB -$5 against $6,658
    # (1,332x), NAT2 $9,642 against $90 (107x). A model nobody could
    # run is a model nobody maintained, and publishing it would put two
    # irreconcilable figures on one finding.
    #
    # So records from `_econ_record` — the ones the parametric path
    # already prices — are routed away from the curated model on
    # purpose and told the truth about why. Records supplied with
    # `cost` by other producers still go through it; `add()` and its
    # arithmetic stay live and tested.
    if f.get("intervention_cost") is not None and f.get("cost") is None:
        not_monetized.append({
            **_ident,
            "withheld_by_policy": False,
            # Valued by the parametric path, whose row carries the
            # canonical cost of acting; the ledger must not print a
            # second, curated one beside it.
            "valued_upstream": True,
            "category": f.get("category") or "Pharmacogenomic / genomic",
            "finding": label,
            "decision": f.get("clinical_benefit")
            or "Reported as a genomic finding.",
            "indicative_cost": f.get("intervention_cost"),
            "reason": (
                "No second, curated dollar figure is published for "
                "this finding. The curated per-condition model is not "
                "reconciled with the parametric one — where both can "
                "be computed they disagree by two to three orders of "
                "magnitude — so the parametric figure is the report's "
                "answer, and where that is absent no figure is "
                "invented."),
        })
        return True

    missing = [k for k in ("prevalence", "cost") if f.get(k) is None]
    if missing:
        not_monetized.append({
            **_ident,
            "withheld_by_policy": False,
            "category": "No economic pathway routed",
            "finding": label,
            "decision": "Reported as a genomic finding; no dollar "
                        "figure attached.",
            "indicative_cost": None,
            "reason": (
                f"The source record reached the valuation step without "
                f"{' and without '.join(missing)}. Pricing it would "
                f"mean substituting a constant for the missing input, "
                f"which is how this path previously produced identical "
                f"figures for unrelated findings. The finding is "
                f"reported; the value is not invented."),
        })
        return True

    if f.get("gene"):
        # AN OBSERVED GENOTYPE IS NOT SCALED BY ITS PREVALENCE
        # (2026-09-26): prevalence is a payer quantity; for the person
        # sequenced the genotype is known. No genomic record reaches
        # this branch today; this keeps it that way.
        not_monetized.append({
            **_ident, "withheld_by_policy": True,
            "category": f.get("category") or "Genomic finding",
            "finding": label,
            "decision": f.get("clinical_benefit") or "Reported as a genomic finding.",
            "indicative_cost": None,
            "reason": ("priced in the modeled total by the clinical "
                       "decision it changes; the curated per-condition "
                       "model scales by population prevalence, which "
                       "does not apply to an observed genotype")})
        return True
    return False


def _personal_genomic_items(economics_result: Mapping[str, Any] | None, add: Callable[..., None],
                            not_monetized: list[dict]) -> None:
    """Price the curated genomic findings, routing every one it cannot price to `not_monetized`."""
    # ── Genomic actionable findings (reuse the curated per-condition econ) ──
    # outcome_value from _pgx_findings is already conditional (p_rx × p_adr ×
    # rrr × adr_cost), so we do NOT apply an additional 0.30 discount — that
    # was a bare constant standing in for the decomposition that is now explicit.
    if economics_result:
        for f in economics_result.get("findings_with_economics", []):
            outcome = f.get("outcome_value") or f.get("benefit") or 0
            # THE FINDING NAMES THE FINDING. `clinical_benefit` is the ACTION
            # the finding bears on, and it led this precedence — so every
            # record that fell through to `not_monetized` was titled with its
            # own action. On the sample that printed "Enhanced screening +
            # risk-reducing surgery option" as a finding in its own right,
            # two pages after BRCA1 was valued at $18,808 for that same action.
            # An action is an attribute of a finding, never a sibling of one.
            label = (f.get("finding") or f.get("drug")
                     or f.get("clinical_benefit") or "Genomic finding")
            # Identity travels with the row so the payload can tell that this
            # unvaluable record and a priced record are the same finding.
            _ident = {
                "economic_pathway_id": f.get("economic_pathway_id", ""),
                "pathway_id_is_legacy": f.get("pathway_id_is_legacy", True),
                "gene": f.get("gene", ""),
                "condition": f.get("condition", ""),
                "variant": f.get("variant", ""),
                "action": f.get("clinical_benefit", ""),
            }
            if _genomic_refused(f, label, _ident, not_monetized):
                continue
            if _genomic_unpriced(f, label, _ident, not_monetized):
                continue
            prev = float(f["prevalence"])
            qaly = (f.get("qaly_gain") or f.get("qaly") or 0) * prev
            cost = float(f["cost"])
            avoided = outcome * prev
            if avoided <= 0 and qaly <= 0:
                continue
            add(f.get("category") or "Pharmacogenomic / genomic",
                label, avoided, qaly, cost,
                f.get("confidence", "moderate"),
                "Avoided adverse event × probability of relevant exposure "
                "(curated per-condition model).",
                economic_pathway_id=f.get("economic_pathway_id", ""),
                pathway_id_is_legacy=f.get("pathway_id_is_legacy", True),
                gene=f.get("gene", ""), condition=f.get("condition", ""),
                variant=f.get("variant", ""),
                action=f.get("clinical_benefit", ""))


def _personal_bloodwork_items(bloodwork_result: Mapping[str, Any] | None, add: Callable[..., None],
                              not_monetized: list[dict]) -> dict:
    """Add the bloodwork rows (PREVENT withheld, prediabetes) and return the biological-age block."""
    # ── Blood-work derived ──
    adv = ((bloodwork_result or {}).get("clinical") or {}).get("advanced") or {}
    prevent = next((i["value"] for i in adv.get("indices", [])
                    if i.get("id") == "prevent_ascvd"), None)
    if prevent is not None:
        # WITHHELD BY POLICY, not by a missing input. The risk percentage is
        # still computed and still shown on the bloodwork page; what is
        # refused is converting it into dollars and QALYs through an
        # unverifiable coefficient table. Routed to `not_monetized` so the
        # refusal is visible as a choice rather than looking like an
        # omission -- and note the row was ALREADY silently absent in
        # production whenever eGFR could not be derived, so every downstream
        # consumer already survives its absence.
        not_monetized.append({
            "withheld_by_policy": True,
            "category": "Cardiovascular",
            "finding": f"10-yr ASCVD risk {prevent:.1f}% "
                       f"— risk-factor management",
            "decision": ("Discuss statin and blood-pressure management "
                         "against this estimate; the estimate itself is "
                         "unchanged and still shown."),
            "indicative_cost": _STATIN_COST_10YR,
            "evidence_state": PREVENT_EVIDENCE_STATE,
            "reason": (
                "The risk equation itself is verified: all 40 AHA PREVENT "
                "2023 coefficients match Khan et al. Circulation "
                "2024;149:430-449 Supplemental Table S12.A exactly, and the "
                "published worked example reproduces to every printed digit. "
                "What is not verified is the chain from that percentage to a "
                "dollar. Three of its eight links carry no evidence: no "
                "risk-reclassification analysis exists in this repository, "
                "the 7.5% treatment threshold is unregistered, and composing "
                "a relative risk reduction onto an absolute risk is an "
                "assumption. Monetization is withheld until those are "
                "resolved, not until the equation is rechecked. Risk display "
                "is unaffected. See docs/evidence/PREVENT-PRIMARY-SOURCE.md "
                "and econ/prevent_chain.py."),
        })

    # Prediabetes → T2D (from biological-age input glucose or an HbA1c flag)
    bio = adv.get("biological_age") or {}
    glucose = (bio.get("inputs") or {}).get("glucose")
    a1c_flag = any("HbA1c" in (fl.get("name", "")) or "Glucose" in (fl.get("name", ""))
                   for fl in (((bloodwork_result or {}).get("clinical") or {}).get("flags") or []))
    prediabetic = (glucose is not None and 100 <= glucose < 126) or a1c_flag
    if prediabetic:
        avoided = _PREDIAB_PROGRESSION_10YR * _T2D_COST * _DPP_RRR
        qaly = _PREDIAB_PROGRESSION_10YR * _T2D_QALY * _DPP_RRR
        add("Metabolic", "Prediabetes flagged — intensive lifestyle (DPP)",
            avoided, qaly, _DPP_COST_10YR, "low",              # F6 (2026-11-28): "high" sat beside a basis that names four unsourced constants
            # THE ASSUMPTIONS ARE NAMED BEFORE THE ARITHMETIC (and first, so the
            # canonical result's 200-character provenance carries them). No
            # source is attached to the progression risk, the lifetime cost,
            # the QALY loss or the program cost on this row; only the 10-year
            # effect is a published figure (see `_DPP_RRR`). No amount is
            # printed beyond the ones the sheet already prints.
            "ASSUMPTIONS, no source on this row: the progression risk, the "
            "lifetime cost, the QALY loss per case and the program cost. "
            f"~{_PREDIAB_PROGRESSION_10YR:.0%} 10-yr progression risk × ${_T2D_COST:,} lifetime "
            f"T2D cost × {_DPP_RRR:.0%} reduction from a diabetes-prevention program "
            "(the 10-year DPPOS effect, PMID 19878986).", itt_effect=True)
    return bio


def _personal_interaction_pgs_paths(interactions_result: Mapping[str, Any] | None,
                                    expanded_pgs_result: dict | None,
                                    _second_path: Callable[..., None]) -> None:
    """Report compound-interaction and expanded-PGS findings no upstream row values."""
    # ── Compound interactions (personal) — VALUED UPSTREAM, NOT HERE ──
    if interactions_result:
        for finding in (interactions_result.get("findings") or []):
            econ = INTERACTION_ECONOMICS.get(finding.get("title", ""))
            if econ is not None:
                _second_path("Compound Interaction", econ["finding"],
                             econ.get("clinical_benefit", ""),
                             _interaction_findings({"findings": [finding]}))

    # ── Expanded PGS (personal) — VALUED UPSTREAM, NOT HERE ──
    if expanded_pgs_result:
        for panel_name, info in (expanded_pgs_result.get("panels") or {}).items():
            econ = EXPANDED_PGS_ECONOMICS.get(panel_name)
            if panel_name in PRS_ECONOMICS or econ is None:
                continue
            if (info.get("result") or info).get("tier") not in ("Elevated",
                                                                "High"):
                continue
            _second_path("Expanded Polygenic Score", econ["finding"],
                         econ.get("clinical_benefit", ""),
                         _expanded_pgs_findings({"panels": {panel_name: info}}))


def _personal_aging_item(bio: dict, add: Callable[..., None], not_monetized: list[dict]) -> None:
    """Book a measured, older PhenoAge clock; report any other clock without a value."""
    # Biological aging — grounded in the PhenoAge clock's own validated 10-year
    # mortality output (mortality-calibrated; each year of acceleration ≈ 9%
    # higher all-cause mortality, HR 1.09/yr, Levine 2018). We compare the
    # person's modeled 10-yr mortality risk against the baseline risk for their
    # chronological age (PhenoAge = age), and value the excess/deficit in QALYs.
    accel = bio.get("accel")
    mort_pct = bio.get("mortality_10yr_pct")
    chrono = bio.get("chronological")
    if accel is not None and mort_pct is not None and chrono is not None:
        import math
        # 10-yr mortality for PhenoAge == chronological age (inverse of the clock)
        L = (chrono - 141.50225) * 0.090165
        base_m = 1.0 - math.exp(-math.exp(L) / 0.00553)
        cur_m = mort_pct / 100.0
        excess = cur_m - base_m                      # >0 if biologically older
        remaining_qalys = 15.0                        # discounted remaining healthspan
        qaly = abs(excess) * remaining_qalys
        avoided = abs(excess) * 40_000               # excess lifetime medical cost fraction
        intervention = 1_500 if excess > 0 else 0    # lifestyle cost to reverse
        from econ.totals.row_estimates import PHENOAGE_INFORMATION_ONLY, PHENOAGE_NOT_MEASURED, phenoage_label
        label = phenoage_label(accel, chrono, excess * 100 if excess > 0 else abs(excess) * 100, younger=excess <= 0)
        # WHAT MAY BE BOOKED HERE. Only a MEASURED PhenoAge, and only when
        # the person is biologically older. A younger clock asks for no
        # action, so there is no decision to value: crediting the value
        # "already banked" booked being healthy as a benefit of acting, and
        # rewarded a lower mortality risk with a larger headline. A result
        # computed from synthetic placeholder labs exercises the calculation
        # and measures nobody. Absent state is not measured.
        from wellness.phenoage_inputs import PHENOAGE_MEASURED
        _pa_state = bio.get("provenance_status")
        if _pa_state != PHENOAGE_MEASURED:
            not_monetized.append({
                "withheld_by_policy": False, "category": "Biological aging",
                "finding": label, "decision": "Reported, not valued.",
                "indicative_cost": None,
                "reason": (f"{PHENOAGE_NOT_MEASURED} (state {_pa_state or 'not stated'}); only a measured result is valued."),
            })
        elif excess <= 0:
            not_monetized.append({
                "withheld_by_policy": False, "category": "Biological aging",
                "finding": label, "decision": "No action indicated.",
                "indicative_cost": None,
                "reason": PHENOAGE_INFORMATION_ONLY + " (a biological age at or below the chronological one asks for no intervention)",
            })
        elif qaly > 0.001 or avoided > 1:
            add("Biological aging", label, avoided, qaly, intervention, "low",        # F6 (2026-11-28): it said "high" beside a basis that begins "ASSUMPTIONS, none sourced"
                # Named first, as on the prediabetes row. The remaining-QALY
                # count, the lifetime-cost multiplier, the program cost and
                # the reversibility are literals in this block with no source;
                # no amount is printed, so none needs a price allowance.
                "ASSUMPTIONS, none sourced: the remaining healthy QALYs, the "
                "lifetime-cost multiplier on the excess risk, the lifestyle "
                "program cost and full reversibility by lifestyle. "
                "Derived from your PhenoAge 10-year mortality risk vs the baseline for your "
                "chronological age. PhenoAge is a mortality-calibrated clock — each year of "
                "acceleration ≈ 9% higher all-cause mortality (HR 1.09/yr; Levine, Aging 2018).")


def _personal_module_paths(addiction_result: dict | None,
                           neurochemistry_result: Mapping[str, Any] | None,
                           mr_result: dict | None, _second_path: Callable[..., None]) -> None:
    """Report addiction, neurochemistry and Mendelian-randomization findings no upstream row values."""
    # ── Addiction genetics (personal) — VALUED UPSTREAM, NOT HERE ──
    if addiction_result and addiction_result.get("available"):
        composite = addiction_result.get("composite", {})
        for cat_name, econ in ADDICTION_ECONOMICS.items():
            tier = composite.get(f"{cat_name.lower()}_tier",
                                composite.get("overall_tier", ""))
            if tier in ("elevated", "high", "Elevated", "High"):
                _second_path("Addiction Genetics",
                             f"{cat_name} susceptibility — {econ['finding']}",
                             econ.get("clinical_benefit", ""),
                             _addiction_findings(addiction_result))
                break

    # ── Neurochemistry (personal) — VALUED UPSTREAM, NOT HERE ──
    if neurochemistry_result and neurochemistry_result.get("available"):
        comt = (neurochemistry_result.get("composite") or {}).get(
            "comt_class", "")
        econ = NEUROCHEMISTRY_ECONOMICS.get("COMT", {})
        if comt and comt not in ("middle", "unknown") and econ:
            _second_path(
                "Neurochemistry", f"COMT {comt} — {econ['finding']}",
                econ.get("clinical_benefit", ""),
                [r for r in _neurochemistry_findings(neurochemistry_result)
                 if str(r.get("gene", "")).split("/")[0].strip() == "COMT"])

    # ── Mendelian randomization (personal) — VALUED UPSTREAM, NOT HERE ──
    if mr_result:
        for f in (mr_result.get("findings") or [])[:3]:
            rr = f.get("outcome_relative_risk")
            if f.get("status") != _MR_STATUS_COMPUTED or rr is None or rr <= 1.05:
                continue
            outcome = f.get("outcome", "")
            if not any(k.lower() in outcome.lower() for k in MR_OUTCOME_COSTS):
                continue
            _second_path("Mendelian Randomization",
                         f"MR: {f.get('exposure', '')} → {outcome} "
                         f"(RR {rr:.2f})", "",
                         _mr_findings({"findings": [f]}))


def _personal_family_planning(family_planning_result: Mapping[str, Any] | None,
                              not_monetized: list[dict]) -> None:
    """Report the reproductive carrier decision without a value, with the partner-test price."""
    # ── Clinical variants (personal) — VALUED UPSTREAM, NOT HERE ──
    #
    # SUB-PATH COLLAPSED. This block valued ACMG genes a second time,
    # independently of `_acmg_findings`, and the two disagreed by 200x on the
    # same gene in the same run: this one passed the curated `qaly_gain`
    # through raw, the other multiplied it by a hardcoded 0.005 population
    # frequency. Neither applied penetrance or effectiveness, so both were
    # wrong — in opposite directions, which is how they partially masked each
    # other in the aggregate and why one gene appeared twice with unrelated
    # values.
    #
    # `_acmg_findings` is now the single ACMG valuation path. It applies
    # ascertainment-corrected penetrance, effectiveness, and the registry QALY
    # decrement selected by the gene's condition anchor, and its records arrive
    # here through `findings_with_economics` like every other source. Valuing
    # them again would be the double-count that
    # `test_one_gene_resolves_to_one_monetized_finding` now forbids.

    # ── Family planning (personal) — NOT MONETIZED ──
    # This block used to add $5,000 and 0.1 QALY per carrier condition. That
    # contradicted the policy stated in value_of_information.NOT_VALUED, which
    # says reproductive findings are deliberately never given a dollar value —
    # two parts of the same report were answering the same question
    # differently, and the one with a number was winning.
    #
    # The reasoning in NOT_VALUED holds here: attaching a figure to an affected
    # birth prices a prospective child, and the $5,000 rate embedded an uptake
    # assumption that is really a reproductive preference. The finding is
    # surfaced as a decision to consider, and the carrier-panel recommendation
    # driven by runs of homozygosity is reported categorically alongside it.
    if family_planning_result and family_planning_result.get("available"):
        n_actionable = family_planning_result.get("n_actionable", 0)
        _fp_genes = {str(x.get("gene") or "").upper() for x in
                     list(family_planning_result.get("recessive_items") or ())
                     + list(family_planning_result.get("dominant_items") or ())
                     if x.get("child_two_copy_risk") or x in
                     (family_planning_result.get("dominant_items") or ())}
        _fp_cftr = "CFTR" in _fp_genes
        _fp_other = max(0, int(n_actionable) - (1 if _fp_cftr else 0))
        if n_actionable > 0:
            not_monetized.append({
                "withheld_by_policy": True,
                "category": "Family Planning",
                "finding": f"Reproductive genetics — {n_actionable} carrier "
                           f"condition(s) where partner testing would be "
                           f"informative",
                "decision": "Consider partner carrier testing and genetic "
                            "counseling before conception.",
                # THE PARTNER'S TEST, NOT THIS ONE (2026-09-26). The carrier
                # result is already paid for (the sequencing is sunk and is
                # charged nowhere); partner testing is a future cost, spent
                # only if chosen, and is deducted from no figure. The old
                # $700 (300 test + 400 counseling) was uncited; the price
                # shown is the sourced US partner test.
                # ONE PRICE PER GENE (release review round 2, 2026-09-28):
                # CPT 81220 is the CFTR partner test, the one sourced US
                # price; it is not printed for another gene's carrier
                "indicative_cost": (556.60 if _fp_cftr else None),
                "cost_note": (("partner CFTR carrier test, CMS Clinical Laboratory "
                               "Fee Schedule 2025, CPT 81220"
                               + (f"; the partner tests for the other {_fp_other} "
                                  "condition(s) are not priced (no sourced US price)"
                                  if _fp_other else "")
                               + "; counseling not priced; spent only if chosen; "
                                 "deducted from no figure") if _fp_cftr else
                              ("partner-test price not sourced for these genes; the "
                               "one sourced US price, CPT 81220, is the CFTR test")),
                "reason": "Reproductive decision information: what partner "
                          "testing would resolve is listed per condition "
                          "(partner carrier probability, tests per at-risk "
                          "couple found, residual risk after a negative "
                          "test). No outcome is valued: valuing one would "
                          "price a prospective child and embed one set of "
                          "reproductive preferences as if it were universal.",
            })


def _personal_phewas_wellness_paths(phewas_result: Mapping[str, Any] | None,
                                    wellness_result: dict | None,
                                    _second_path: Callable[..., None]) -> None:
    """Report PheWAS and wellness findings no upstream row values."""
    # ── PheWAS extreme predictions (personal) — VALUED UPSTREAM, NOT HERE ──
    if phewas_result:
        for h in (phewas_result.get("headline") or [])[:3]:
            econ = PHEWAS_CATEGORY_ECONOMICS.get(h.get("category", ""))
            if econ is None:
                continue
            _second_path("PheWAS Biomarker",
                         f"{h.get('trait', h.get('category', ''))} extreme "
                         f"prediction ({h.get('tier', '')})",
                         econ.get("clinical_benefit", ""),
                         _phewas_findings({"headline": [h]}))

    # ── Wellness predictions (personal) — VALUED UPSTREAM, NOT HERE ──
    # The pooled row here charged a flat assumed figure per variant, which its
    # own basis text called an assumption rather than an estimate.
    if wellness_result:
        for pred in (wellness_result.get("predictions") or []):
            result_text = (pred.get("result") or "").lower()
            if any(k in result_text for k in ("reduced", "impaired", "low",
                                               "poor", "deficien")):
                _second_path("Wellness Genetics",
                             f"{pred.get('trait', '')} — {pred.get('result', '')}",
                             pred.get("action", ""),
                             _wellness_findings({"predictions": [pred]}))


def _dedupe_personal_items(items: list[dict]) -> list[dict]:
    """Keep the highest-net item among items whose findings share a leading label."""
    seen_keys: dict[str, int] = {}
    deduped_items: list[dict] = []
    for item in items:
        key = item["finding"].lower().split("—")[0].strip()
        if key in seen_keys:
            idx = seen_keys[key]
            if item["net"] > deduped_items[idx]["net"]:
                deduped_items[idx] = item
            continue
        seen_keys[key] = len(deduped_items)
        deduped_items.append(item)
    items = deduped_items
    return items


def _pool_personal_items(items: list[dict]) -> tuple[list[dict], list, bool]:
    """Pool correlated targets; return the items, the pooled targets and whether pooling ran."""
    # CORRELATED-TARGET POOLING. The exact-key dedup above only catches items
    # that are literally identical. It does not catch the same genotype
    # surfacing through two different panels — a COMT line from the
    # neurochemistry module and a COMT-guided-prescribing line from the
    # pharmacogenomics module were both counted in full, which on one measured
    # genome valued that single variant at $16,550. Same for a carrier result
    # appearing once as a carrier finding and again as symptom awareness.
    #
    # Rank the lines that share a target, keep the strongest at full value and
    # discount the rest. The discount is recorded on the item rather than
    # applied invisibly, so the report can show which lines were reduced.
    try:
        from econ.methods import engine as _ee
        # Match against the gene symbols THIS module actually emits, rather
        # than a regex for gene-shaped words — the latter reads "MI", "MACE"
        # and "B12" as genes and invents targets that do not exist.
        _vocab = frozenset(_ee.DEFAULT_GENE_VOCABULARY) | frozenset(
            k.split("*")[0].split(":")[0].upper()
            for d in (_ga.GENE_ANCHORS, _ga.NOT_VALUED_GENES,
                      PGX_ECONOMICS, HLA_ECONOMICS,
                      NEUROCHEMISTRY_ECONOMICS, METAL_OXIDATIVE_ECONOMICS,
                      IMMUNOGENETICS_ECONOMICS, DETOX_ECONOMICS)
            for k in d
            if k.replace("-", "").replace("*", "").replace(":", "").isalnum())
        items = _ee.deduplicate_by_target(items, value_key="net",
                                          text_key="finding",
                                          fallback_key="category",
                                          vocabulary=_vocab)
        items = [i for i in items if i.get("net", 0) or i.get("qaly", 0)]
        pooled_targets = sorted({i["pool_target"] for i in items
                                 if i.get("pool_rank", 0) > 0})
    except Exception as exc:     # the engine's target pooling is a large subsystem: logged, not narrowed
        # The economics must still produce a number if the engine is missing;
        # it just produces the older, higher one, and says so via the flag.
        logger.warning("pooling correlated targets on the personal sheet failed (%s: %s); its lines are summed "
                       "without pooling", type(exc).__name__, exc)
        pooled_targets = []
        _pooling_applied = False
    else:
        _pooling_applied = True
    return items, pooled_targets, _pooling_applied


class _PersonalTotals(NamedTuple):
    """The personal sheet's sums, cash perspectives and record count."""
    total_avoided: float
    total_qaly: float
    total_qaly_value: float
    total_intervention: float
    total_net: float
    gross_benefit: float
    roi: float | None
    cash: dict
    downstream_cash_impact: float
    full_program_cash_impact: float
    net_cash: float
    cash_roi: float | None
    value_to_cost_ratio: float | None
    verdict: str
    efficacy_net: float
    n_considered: int


def _personal_totals(items: list[dict], not_monetized: list[dict]) -> _PersonalTotals:
    """Sum the items (before they are sorted) and count the records considered."""
    total_avoided = sum(i["avoided"] for i in items)
    total_qaly = sum(i["qaly"] for i in items)
    total_qaly_value = sum(i["qaly_value"] for i in items)
    total_intervention = sum(i["intervention"] for i in items)
    total_net = sum(i["net"] for i in items)
    gross_benefit = total_avoided + total_qaly_value
    roi = round((total_net) / _ANALYSIS_COST, 1) if _ANALYSIS_COST else None

    # COST-SAVING vs COST-EFFECTIVE (honesty split).
    # total_net is NET MONETARY BENEFIT — dominated by monetized QALYs (health value
    # you'd pay for), NOT cash returned. Calling total_net/cost "ROI" implies money
    # back. Separate the two: the CASH side is averted cost minus what you spend;
    # only if THAT is positive is the analysis genuinely cost-saving. Most prevention
    # is cost-effective (great value per QALY) but cost-adding (net cash out), and the
    # report must not blur the two.
    # Both cash perspectives and the verdict, from the shared rule above.
    _cash = cash_perspectives(total_avoided, total_intervention,
                              _ANALYSIS_COST, total_net, bool(items))
    downstream_cash_impact = _cash["downstream_cash_impact"]
    full_program_cash_impact = _cash["full_program_cash_impact"]
    net_cash = downstream_cash_impact          # retained name, downstream view
    cash_roi = (round(downstream_cash_impact / _ANALYSIS_COST, 1)
                if _ANALYSIS_COST else None)
    value_to_cost_ratio = roi                              # NMB per $ — mostly health
    verdict = _cash["verdict"]

    # The counterfactual is "these findings, pooled the same way, with everyone
    # following through" — so it is derived from the post-pooling net rather
    # than from a figure captured before the correlated-target discount, which
    # would fold the pooling correction into the adherence one.
    _efficacy_net = sum(i["net"] / (i.get("adherence") or 1.0) for i in items)

    # On `efficacy_net` and `adherence_drag` in `_personal_result`:
    # §37. ADHERENCE-ADJUSTED SCENARIO, not "real-world figures". The
    # multipliers come from adherence literature, but screening uptake and
    # behavioral maintenance are assumptions layered on top of them, and
    # calling the result "real-world" implies all three were observed.
    # Reported rather than applied invisibly. The
    # efficacy figure is what this page used to headline; keeping both
    # means the discount is visible instead of just making the number
    # smaller for no stated reason.

    # SCOPE OF THE TOTAL, STATED AS A NUMBER.
    #
    # The headline on this sheet reads "$X of acting on your results", and on
    # the GIAB trio that phrase was doing real damage: HG002/HG003/HG004
    # returned an IDENTICAL $5,937 off 22, 28 and 18 economic records
    # respectively, because every record from `_econ_record` is routed to
    # `not_monetized` by the gate above (parametric is canonical; the curated
    # model is not published where the two disagree by 107x-1,332x). What
    # survived was two module-synthesized low-confidence items -- a COMT
    # genotype and a pooled wellness line -- so the total described those two
    # and nothing else while claiming to describe "your results".
    #
    # The refusal is deliberate and stays. What was missing is that the total
    # never said how little of the genome it covers, so a reader could not
    # tell a person-specific figure from a floor that two common variants buy
    # anybody. These fields make the ratio explicit and are asserted on
    # directly by tests/unit/test_individual_arm_scope.py -- deliberately a
    # first-class output rather than prose inside the HTML, so the disclosure
    # cannot be reworded out of existence without a test noticing.
    #
    # "records", not "findings": `not_monetized` also carries policy withholds
    # that are not genomic findings (the PREVENT ASCVD row, family planning),
    # so with bloodwork supplied the denominator legitimately exceeds the
    # finding count. Calling it "of M findings" would replace one overreaching
    # label with another.
    # On `scope_disclosure` in `_personal_result`:
    # The trailing clause is gated on something actually having been
    # withheld. At N == M nothing was, and "reflects 1 of 1 records --
    # not a person-specific total" does not follow from its own first
    # half; a disclosure that contradicts itself invites a rewrite of
    # the whole sentence. Unreachable on a real genome, because every
    # `_econ_record` finding lands in `not_monetized`, but reachable
    # from a hand-built input.
    _n_considered = len(items) + len(not_monetized)
    return _PersonalTotals(total_avoided, total_qaly, total_qaly_value, total_intervention,
                           total_net, gross_benefit, roi, _cash, downstream_cash_impact,
                           full_program_cash_impact, net_cash, cash_roi, value_to_cost_ratio,
                           verdict, _efficacy_net, _n_considered)


def _personal_result(items: list[dict], not_monetized: list[dict], pooled_targets: list,
                     _pooling_applied: bool, totals: _PersonalTotals) -> PersonalEconomics:
    """Assemble the personal sheet from the sorted items, the ledger and the totals."""
    (total_avoided, total_qaly, total_qaly_value, total_intervention, total_net, gross_benefit,
     roi, _cash, downstream_cash_impact, full_program_cash_impact, net_cash, cash_roi,
     value_to_cost_ratio, verdict, _efficacy_net, _n_considered) = totals
    return {
        "available": bool(items),
        "n_items": len(items),
        "horizon_years": personal_horizon_years(),
        "items": items,
        "not_monetized": _with_states(not_monetized),
        "n_not_monetized": len(not_monetized),
        "n_records_considered": _n_considered,
        "scope_disclosure": (
            f"Reflects {len(items)} of {_n_considered} modeled economic "
            f"records"
            + (" \u2014 not a person-specific total."
               if len(items) < _n_considered else ".")
            if items else
            f"None of the {_n_considered} modeled economic records could be "
            f"monetized."
            if _n_considered else
            "No economic records were modeled for this profile."),
        "adherence_applied": any(i.get("adherence", 1.0) < 1.0 for i in items),
        "efficacy_net": round(_efficacy_net),
        "adherence_drag": round(_efficacy_net - total_net),
        "mean_adherence": (
            round(sum(i.get("adherence", 1.0) for i in items) / len(items), 3)
            if items else None),     # E-134: no findings, no mean
        # Correlated-target pooling, reported rather than applied invisibly.
        "pooling_applied": _pooling_applied,
        "pooled_targets": pooled_targets,
        "n_pooled_targets": len(pooled_targets),
        "total_avoided": round(total_avoided),
        "total_qaly": round(total_qaly, 2),
        "total_qaly_value": round(total_qaly_value),
        "total_intervention": round(total_intervention),
        "total_net": round(total_net),
        # AN ILLUSTRATIVE BAND, NOT A SENSITIVITY ANALYSIS. These are the
        # point estimate times 0.5 and 1.5. No parameter is varied, no
        # distribution is sampled, and the width carries no information about
        # which inputs are uncertain -- calling it a "plausible range"
        # implied a confidence interval that was never computed. The PSA
        # machinery in econ/psa.py is where a real interval would come from.
        "net_low": round(total_net * 0.5),
        "net_high": round(total_net * 1.5),
        "range_basis": "illustrative_multiplier",
        "range_note": (
            "Illustrative +/-50% of the point estimate. Not a confidence "
            "interval: no parameter was varied and no distribution sampled."),
        "gross_benefit": round(gross_benefit),
        # Cash side, kept explicitly separate from monetized health value,
        # and split by PERSPECTIVE. `downstream` is spending after the test is
        # already paid for; `full_program` includes the cost of buying the
        # information. They disagree in sign routinely, and `is_cost_saving`
        # keys on the full program because that is the claim a reader hears.
        "net_cash": round(net_cash),                     # == downstream
        "downstream_cash_impact": round(downstream_cash_impact),
        "full_program_cash_impact": round(full_program_cash_impact),
        "testing_cost": _ANALYSIS_COST,
        "cash_roi": cash_roi,
        "value_to_cost_ratio": value_to_cost_ratio,
        "is_cost_saving": _cash["is_cost_saving"],
        "is_cost_saving_downstream_only": _cash["is_cost_saving_downstream_only"],
        "cash_perspective_note": (
            "Downstream-management impact excludes the cost of testing; "
            "full-program impact includes it. A program is only called "
            "cost-saving when the full-program figure is positive."),
        "verdict": verdict,
        "top_preventable": (max(items, key=lambda i: i["avoided"])["finding"]
                            if items else None),
        "analysis_cost": _ANALYSIS_COST,
        # §43. NOT A RETURN ON INVESTMENT, and the label mattered. The
        # numerator is total_net, which is dominated by monetized QALYs --
        # health you would pay for, not money that comes back. Dividing that
        # by the cost of the analysis and calling it ROI invites the reader to
        # expect cash. The cash ratio is `cash_roi`, which uses
        # `downstream_cash_impact` and is a different number entirely.
        "roi": roi,                         # retained key, legacy consumers
        "value_per_analysis_dollar": roi,
        "value_per_analysis_dollar_label":
            "health-economic value per $ of analysis",
        "value_per_analysis_dollar_basis": (
            "numerator: net monetary benefit (monetized QALYs plus medical "
            "costs avoided, minus intervention cost). denominator: the "
            f"${_ANALYSIS_COST:,.0f} cost of acquiring the information. "
            "Mostly health value, not cash returned."),
        "value_per_qaly": VALUE_PER_QALY,
        "disclaimer": DISCLAIMER,
    }


def analyze_personal_economics(economics_result: Mapping[str, Any] | None = None,
                               bloodwork_result: Mapping[str, Any] | None = None,
                               genetic_age_result: dict | None = None,
                               meta: dict | None = None,
                               carrier_result: Mapping[str, Any] | None = None,
                               hla_result: Mapping[str, Any] | None = None,
                               interactions_result: Mapping[str, Any] | None = None,
                               expanded_pgs_result: dict | None = None,
                               addiction_result: dict | None = None,
                               neurochemistry_result: Mapping[str, Any] | None = None,
                               mr_result: dict | None = None,
                               clinical_variants_result: Mapping[str, Any] | None = None,
                               family_planning_result: Mapping[str, Any] | None = None,
                               phewas_result: Mapping[str, Any] | None = None,
                               wellness_result: dict | None = None) -> PersonalEconomics:
    """Build the personal 10-year economic-impact model from the run's results.

    Stage 20 of the pipeline, after `analyze_health_economics`. Inputs: the economics result
    (`findings_with_economics`, priced here by the curated per-condition model only where the
    parametric path has not already priced the finding), the bloodwork result (PREVENT, glucose
    and PhenoAge), and the module results whose findings an upstream producer values (each is
    reported here without a value when that producer emits no row). `genetic_age_result`, `meta`,
    `carrier_result`, `hla_result` and `clinical_variants_result` are accepted and not read.

    Output: the `PersonalEconomics` sheet. Priced items are deduplicated, pooled by correlated
    target and sorted by net value; every finding not priced is kept in `not_monetized` with its
    reason; the totals carry the cash perspectives, the adherence drag and the scope disclosure.
    """
    items: list[dict] = []
    # Findings that carry a real decision but deliberately no dollar figure.
    # Kept as a first-class output rather than dropped, so "not monetized" is
    # visible in the report as a choice instead of looking like an omission.
    not_monetized: list[dict] = []
    add = functools.partial(_add_personal_item, items)
    _second_path = functools.partial(_second_path_unvalued, not_monetized)

    _personal_genomic_items(economics_result, add, not_monetized)
    bio = _personal_bloodwork_items(bloodwork_result, add, not_monetized)
    _personal_interaction_pgs_paths(interactions_result, expanded_pgs_result, _second_path)
    _personal_aging_item(bio, add, not_monetized)
    _personal_module_paths(addiction_result, neurochemistry_result, mr_result, _second_path)
    _personal_family_planning(family_planning_result, not_monetized)
    _personal_phewas_wellness_paths(phewas_result, wellness_result, _second_path)

    items = _dedupe_personal_items(items)
    items, pooled_targets, _pooling_applied = _pool_personal_items(items)
    totals = _personal_totals(items, not_monetized)

    items.sort(key=lambda i: -i["net"])
    return _personal_result(items, not_monetized, pooled_targets, _pooling_applied, totals)


def build_cost_consequence_analysis(econ: dict | None) -> dict:
    """**Cost-consequence analysis (CCA)** — the disaggregated table.

    *In plain English:* a cost-effectiveness analysis crushes everything into one
    number (cost per QALY). A cost-consequence analysis deliberately does not: it
    lays out each cost and each consequence side by side, in its own natural units,
    and lets the reader weigh them. Nothing is hidden inside a ratio.

    NICE prefers this format for digital health precisely because such tools produce
    several different kinds of benefit (some monetary, some health, some neither),
    and collapsing them into a single ICER discards information the decision-maker
    needs. It is also the honest format when the evidence is too thin to justify a
    confident single number — which is the case here.

    Deliberately reports NO summary ratio: that is the point of the format.
    Ref: NICE Evidence Standards Framework for digital health technologies;
    cost-consequence analysis (health-economics-metrics topic).
    """
    if not econ or not econ.get("available"):
        return {"available": False,
                "reason": "No curated personal-sheet items; the decision models "
                          "value the findings separately."}

    items = econ.get("items", [])
    # Disaggregated consequences, each in its OWN unit — never summed together.
    rows = [
        {"kind": "Cost", "measure": "Testing / analysis cost",
         "value": econ.get("analysis_cost", 0), "unit": "$ one-off",
         "note": "What you pay to obtain the information."},
        {"kind": "Cost", "measure": "Downstream intervention cost",
         "value": econ.get("total_intervention", 0), "unit": f"$ over {_years_text(econ.get('horizon_years','—'))} yr",
         "note": "Screening, prophylaxis, lifestyle programs triggered by findings."},
        {"kind": "Consequence", "measure": "Medical costs averted (marginal)",
         "value": econ.get("total_avoided", 0), "unit": f"$ over {_years_text(econ.get('horizon_years','—'))} yr",
         "note": "Marginal, not average, cost of the cases avoided."},
        {"kind": "Consequence", "measure": "Quality-adjusted life-years gained",
         "value": econ.get("total_qaly", 0), "unit": "QALYs",
         "note": "Health gain in its own unit — deliberately NOT converted here."},
        {"kind": "Consequence", "measure": "Actionable findings identified",
         "value": len(items), "unit": "findings",
         "note": "Count of distinct modeled findings driving the analysis."},
        {"kind": "Consequence", "measure": "High-confidence findings",
         "value": sum(1 for i in items if i.get("confidence") == "high"),
         "unit": "findings",
         "note": "Subset resting on stronger evidence."},
    ]
    # The cash bottom line is reported as a fact, still not blended with QALYs.
    net_cash = econ.get("net_cash", 0)
    return {
        "available": True,
        "rows": rows,
        "net_cash": net_cash,
        "total_qaly": econ.get("total_qaly", 0),
        "verdict": econ.get("verdict", ""),
        "horizon_years": econ.get("horizon_years"),
        "plain_english": (
            f"Over {_years_text(econ.get('horizon_years','—'))} years this profile models "
            f"{econ.get('total_qaly', 0)} quality-adjusted life-years gained and a net "
            f"cash position of {_money(net_cash)}, from {len(items)} findings. Costs and "
            f"consequences are listed separately, in their own units, rather than "
            f"collapsed into a single cost-per-QALY figure — so you can weigh them "
            f"yourself instead of trusting one ratio."),
        "why_this_format": (
            "Cost-consequence analysis is NICE's preferred presentation for digital "
            "health technologies: it keeps monetary and non-monetary consequences "
            "visible side by side instead of hiding them inside an ICER. It is also "
            "the appropriate format when the underlying parameters are illustrative."),
        "caveat": ("No summary ratio is given by design. Figures are modeled on "
                   "illustrative parameters — not measurements, not medical advice."),
    }


def _with_states(rows: list[dict]) -> list[dict]:
    """Attach the method state (econ.monetization_state) to each row, so the
    page says WHY there is no figure rather than the same line for all."""
    from econ.qualification import monetization_state as _ms
    for r in rows:
        if r.get("decision_state"):
            r.setdefault("state", r["decision_state"])
        r.setdefault("state", _ms.classify_legacy(r).value)
    return rows


def _registered_comparator(f: dict) -> tuple[str, str]:
    """Find a published usual-care arm for this row, or nothing.

    Keyed on GENE. A miss returns empty and the dimension stays
    unestablished -- a registry that cannot name the comparator for a
    row must not establish it by proximity to one that can.
    """
    gene = str(f.get("gene") or "").upper()
    if not gene:
        return "", ""
    try:
        from econ.parameters.external_cea import EXTERNAL_CEAS
        from econ.pathways.gene_to_pathway import pathway_for_gene
    except ImportError:
        return "", ""
    pathway = pathway_for_gene(gene)
    if pathway:
        for c in EXTERNAL_CEAS.values():
            if c.pathway == pathway:
                return (f"{c.source.split(',')[0]} (PMID {c.pmid})",
                        f"usual care: {c.comparator}"[:160])

    # MONOGENIC MANAGEMENT ARMS are registered separately, because they
    # answer a different question from the pharmacogenomic ones: what a
    # known carrier should receive, not which drug to choose. Only
    # MANAGEMENT arms qualify -- a screening analysis prices finding the
    # carrier, and this engine's carrier is already found.
    try:
        from econ.pathways.cancer.monogenic_comparator import arms_for_gene
    except ImportError:
        return "", ""
    arms = [a for a in arms_for_gene(gene)
            if a.prices_a_management_decision]
    if arms:
        a = arms[0]
        return (f"{a.source.split('.')[0]} (PMID {a.pmid})",
                f"usual care: {a.comparator}"[:160])
    return "", ""


def _attribution_structurally_void(f: dict) -> str:
    """Genes whose genomic increment is established to be zero.

    Not "unevidenced" -- established. Treatment follows from the
    phenotype without a risk calculation, so the finding changes no
    decision. Returning a reason here routes the row to REFUSED rather
    than leaving it to look like an open question a comparator could
    close.
    """
    # KEYED ON THE PATHWAY, NEVER THE GENE. A first attempt keyed this
    # on gene and suppressed the lipid-disorder MANAGEMENT pathway using
    # a finding about the RISK-EQUATION attribution pathway -- two
    # different economic questions that happen to share genes.
    from econ.attribution.attribution_status import verdict_for
    v = verdict_for(f.get("canonical_benefit_id") or "")
    return v.reason if v else ""
