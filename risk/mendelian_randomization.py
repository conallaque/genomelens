# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Mendelian Randomization Inference
=================================

Uses pre-defined exposure → outcome MR effect estimates from large
published studies, personalized by the user's own polygenic score for
the exposure trait. The output is "if your genetics predict X is shifted
by ΔSD, the literature-derived causal effect on outcome Y is approximately Z".
ΔSD is the shift in the EXPOSURE ITSELF, in standard deviations of the
exposure, that the person's alleles predict: Σ weight × (dose − 2 × frequency),
each weight being the allele's effect in SD of the exposure. It is NOT the
person's z-score on the genetic score, which is in SD of the SCORE: a few
variants explain a few percent of an exposure's variance, so one SD of the
score is only 0.05 to 0.2 SD of the exposure, and applying the published per-SD
effect to it overstated every projection 4 to 19 times (ledger E-113).

An entry says what its source says, and where the source does not support a projection the program withholds it and states why (ledger E-114). A withheld entry
(`"projection": "withheld"`) carries `source_finding`, what the source found, and `withheld_reason`, why no number follows; its finding has the status
`projection_withheld`, no relative risk, and the report prints both texts. Since 2026-11-29 (project: every calculated value is shown, marked) it also keeps the person's own score and
carries `personal_projection`: the figure the source's own result gives them, with a provenance label (`core.provenance_labels`), or the plain reason there is none; it is never a
relative risk the program stands behind and feeds no finding row or total. `MR_SOURCES` holds each entry's source as PubMed gives it, and a test ties the entries to it.

Conceptual basis:
    MR uses genetic variants as natural-experiment instrumental variables.
    Because variant assignment at conception is independent of confounders
    (a Mendelian randomization), it provides causal — not merely
    correlational — estimates of an exposure's effect on an outcome.

Our implementation is a simplification: we take a published MR causal
estimate (β_MR per SD increase in exposure), score the user's exposure
PRS from phewas-style weights, and compute the projected outcome shift.

Limitations:
    * MR assumes the genetic instruments affect the outcome only through
      the exposure (no pleiotropy). Real published MR papers test this;
      our simplified module trusts the published estimates.
    * Population-level causal estimates may not translate one-to-one to
      individual phenotypes — these are projections, not predictions.
    * Educational only — not a clinical decision tool.
"""

from __future__ import annotations

from math import erf, exp, log, sqrt

import pandas as pd

from core import provenance_labels as _pl


def _norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + erf(z / sqrt(2.0)))


def _dose(snps_df: pd.DataFrame, rsid: str, allele: str) -> int | None:
    """Effect-allele dosage via the canonical accessor.

    THIS COUNTED LETTERS IN A GENOTYPE STRING, and on a block-compressed
    callset most instrument loci carry no string at all -- they are
    homozygous reference inside a reference block, so every one of them
    returned None and dropped out of the instrument. What survived was the
    explicitly recorded, mostly NON-REFERENCE rows, so the exposure score was
    computed over an ascertainment-biased subset and the causal estimate
    inherited that bias upward.

    `risk/prs.py` documents having fixed exactly this for polygenic panels;
    this is the same defect on the Mendelian-randomization instrument, where
    it ends in a confident causal relative risk rather than a percentile.

    Note this adds no variant to the instrument. It resolves the instrument's
    own loci correctly -- more sequence does not strengthen the evidence, but
    losing half the instrument to a representation quirk certainly weakens it.
    """
    from core.locus_resolution import allele_dose
    obs = allele_dose(snps_df, rsid, allele)
    # `dose` is never a quiet zero: an uncallable locus reports None, so a
    # dropped instrument SNP stays distinguishable from a true hom-reference.
    return obs.dose if obs.callable else None


def _score_exposure_detail(snps_df, exposure_snps):
    """Score the user's exposure PRS: `(z, instruments used, shift)`, or `(None, 0, None)` when nothing can be scored.

    `z` is the person's place on the genetic SCORE in SD of the score (their rank among people: `exposure_percentile`). `shift` is the change in the EXPOSURE the person's alleles
    predict, in SD of the exposure: the score's deviation from its expectation, `Σ weight × (dose − 2 × frequency)`, because each weight is the allele's effect in SD of the
    exposure. The published MR effect is per SD of the exposure, so it is `shift`, never `z`, that it multiplies (E-113): z overstates the exposure by 1 / SD of the score
    (4 to 19 times for the library's instruments)."""
    raw = exp_mean = exp_var = 0.0
    n_used = 0
    for rsid, ea, beta, af in exposure_snps:
        d = _dose(snps_df, rsid, ea)
        if d is None:
            continue
        raw += beta * d
        exp_mean += beta * 2.0 * af
        exp_var += (beta ** 2) * 2.0 * af * (1.0 - af)
        n_used += 1
    if n_used == 0 or exp_var <= 0:
        return None, 0, None
    return (raw - exp_mean) / sqrt(exp_var), n_used, raw - exp_mean


def _score_exposure(snps_df, exposure_snps):
    """Score the user's exposure PRS — return (z, callability); z is in SD of the score (see `_score_exposure_detail` for the shift in the exposure)."""
    z, n_used, _shift = _score_exposure_detail(snps_df, exposure_snps)
    return z, n_used


#: The status of a finding whose outcome projection the program withholds (E-114): the source's own result and the reason are shown, and no relative risk is given.
STATUS_WITHHELD = "projection_withheld"


def _withheld_reason(entry: dict, snps_df: pd.DataFrame) -> str | None:
    """Why this person's projection for the entry is withheld, or None when it is computed.

    A pair is withheld for everyone (`"projection": "withheld"`, with its `withheld_reason`), or for one genotype the source's analysis does not cover (`scope_excludes`: each item
    names an rsID, an effect allele, the dose from which the source does not apply, and why)."""
    if entry.get("projection") == "withheld":
        return entry["withheld_reason"]
    for rule in entry.get("scope_excludes", ()):
        dose = _dose(snps_df, rule["rsid"], rule["allele"])
        if dose is not None and dose >= rule["dose"]:
            return rule["why"]
    return None


# ─── MR causal-effect catalog ──────────────────────────────────────────────
# Each entry:
#   exposure: name + SNPs for scoring the user's exposure PRS
#   outcome: name + literature MR causal estimate (β_MR per SD increase in exposure)
#   units: human description of effect

MR_LIBRARY: list[dict] = [
    {
        "exposure": "Genetically predicted LDL cholesterol",
        "outcome": "Coronary Artery Disease",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "Ference 2012 (J Am Coll Cardiol)",
        "pmid": "23083789",
        "doi": "10.1016/j.jacc.2012.09.017",
        # E-115: the entry gave 0.50 log-OR per 1 SD higher LDL, cited to a consensus statement that prints its Mendelian-randomization estimate per mmol/L and no per-SD figure. The meta-analysis that prints that estimate with
        # its interval (and which the entry now cites) gives it per mmol/L too, so a per-SD value would be derived, and the program derives none.
        "projection": "withheld",
        "source_finding": (
            "In a meta-analysis of Mendelian randomization studies combining nonoverlapping data from 312,321 participants, long-term exposure to lower LDL cholesterol was associated with a 54.5% reduction in the risk of "
            "coronary heart disease for each mmol/L (38.7 mg/dL) lower LDL cholesterol (95% confidence interval 48.8% to 59.5%)."
        ),
        "withheld_reason": (
            "The source prints its estimate per mmol/L of LDL cholesterol, not per standard deviation, so a per-standard-deviation effect would have to be derived; the entry's earlier value (0.50 per standard deviation) could not be "
            "matched to a figure in the sources it cited. The program shows the source's result and no relative risk."
        ),
        "explanation": (
            "In a meta-analysis of Mendelian randomization studies combining nonoverlapping data from 312,321 participants, long-term exposure to lower LDL cholesterol was associated with a 54.5% reduction in the risk of "
            "coronary heart disease for each mmol/L (38.7 mg/dL) lower LDL cholesterol (95% confidence interval 48.8% to 59.5%)."
        ),
        "exposure_snps": [
            ("rs6511720", "T", -0.21, 0.10),
            ("rs646776", "T", 0.10, 0.78),
            ("rs693", "A", 0.10, 0.51),
            ("rs11591147", "T", -0.50, 0.02),
        ],
    },
    {
        "exposure": "Genetically predicted Lp(a)",
        "outcome": "Coronary Artery Disease",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "Burgess 2018 (JAMA Cardiology)",
        "pmid": "29926099",
        "doi": "10.1001/jamacardio.2018.1470",
        # E-115: the entry gave 0.30 log-OR per 1 SD higher Lp(a); the source prints its estimate per 10 mg/dL and gives no standard deviation, so a per-SD value would be derived, and the program derives none.
        "projection": "withheld",
        "source_finding": (
            "A 10-mg/dL lower genetically predicted Lp(a) concentration was associated with a 5.8% lower coronary heart disease risk: odds ratio 0.942, 95% confidence interval 0.933 to 0.951."
        ),
        "withheld_reason": (
            "The source prints its estimate per 10 mg/dL of Lp(a) and gives no standard deviation for it, so a per-standard-deviation effect would have to be derived; "
            "the program shows the source's result and no relative risk."
        ),
        "explanation": (
            "A 10-mg/dL lower genetically predicted Lp(a) concentration was associated with a 5.8% lower coronary heart disease risk: odds ratio 0.942, 95% confidence interval 0.933 to 0.951."
        ),
        "exposure_snps": [
            ("rs10455872", "G", 0.55, 0.07),
            ("rs3798220", "C", 0.50, 0.02),
        ],
    },
    {
        "exposure": "Genetically predicted BMI",
        "outcome": "Type 2 Diabetes",
        # E-115: the entry gave 0.85 (odds ratio 2.34) from a conversion of Holmes 2014's per-kg/m2 figure that neither paper states; Dale 2017 prints the per-SD figure the entry is stated in.
        "mr_beta": log(1.98),
        "mr_unit": "log-OR per 1 SD higher BMI",
        "reference": "Dale 2017 (Circulation)",
        "pmid": "28500271",
        "doi": "10.1161/CIRCULATIONAHA.116.026560",
        "explanation": (
            "In the cited Mendelian-randomization analysis (97 variants for body mass index), each 1 SD higher BMI (about 4.6 kg/m²) carried an odds ratio of 1.98 "
            "(95% confidence interval 1.41 to 2.78) for type 2 diabetes mellitus."
        ),
        "exposure_snps": [
            ("rs9939609", "A", 0.10, 0.42),
            ("rs1421085", "C", 0.10, 0.42),
            ("rs17782313", "C", 0.07, 0.24),
        ],
    },
    {
        "exposure": "Genetically predicted 25-OH Vitamin D",
        "outcome": "Multiple Sclerosis",
        # E-115: the entry gave -0.50, outside the printed interval; the source prints a 2.0-fold increase in the odds per SD LOWER (1.7 to 2.5), so the same estimand per SD higher is its inverse, -log(2.0).
        "mr_beta": -log(2.0),
        "mr_unit": "log-OR per 1 SD higher vitamin D",
        "reference": "Mokry 2015 (PLoS Medicine)",
        "pmid": "26305103",
        "doi": "10.1371/journal.pmed.1001866",
        "explanation": (
            "Each genetically determined one-standard-deviation decrease in log-transformed 25-hydroxyvitamin D level conferred a 2.0-fold increase in the odds of multiple sclerosis "
            "(95% confidence interval 1.7 to 2.5): an odds ratio of 2.00 (1.70 to 2.50) per SD lower, so 0.50 per SD higher."
        ),
        "exposure_snps": [
            ("rs2282679", "G", -0.13, 0.28),
            ("rs10741657", "G", -0.10, 0.62),
        ],
    },
    {
        "exposure": "Genetically predicted 25-OH Vitamin D",
        "outcome": "Bone Mineral Density",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "Trajanoska 2018 (BMJ)",
        "pmid": "30158200",
        "doi": "10.1136/bmj.k3225",
        # E-114: the entry said "MR supports a causal effect of vitamin D status on BMD" at +0.20 SD per SD; the cited study reports no effect of vitamin D on fracture
        "projection": "withheld",
        "source_finding": (
            "Genetic predisposition to lower vitamin D levels was not associated with fracture risk, and vitamin D levels showed no evidence for an effect on fracture."
        ),
        "withheld_reason": (
            "The earlier value (+0.20 SD of bone mineral density per SD of vitamin D) could not be matched to a result in that study, which found no effect on fracture, "
            "so the program makes no bone-density projection."
        ),
        "explanation": (
            "Genetic predisposition to lower vitamin D levels was not associated with fracture risk, and vitamin D levels showed no evidence for an effect on fracture."
        ),
        "exposure_snps": [
            ("rs2282679", "G", -0.13, 0.28),
            ("rs10741657", "G", -0.10, 0.62),
        ],
    },
    {
        "exposure": "Genetically predicted serum testosterone (men)",
        "outcome": "Prostate Cancer Risk",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "Mohammadi-Shemirani 2020 (eLife)",
        "pmid": "33063668",
        "doi": "10.7554/eLife.58914",
        "applies_to": "male",
        # E-114: the entry gave +0.20 log-OR per SD of testosterone; the source's exposure is FREE testosterone, while this score is built from variants at the SHBG gene
        "projection": "withheld",
        "source_finding": (
            "Mendelian randomization of free testosterone in 161,268 men of the UK Biobank found that lifelong higher free testosterone increased the risk of prostate cancer."
        ),
        "withheld_reason": (
            "The source's exposure is free testosterone, and this entry scores testosterone with variants at the SHBG gene, which change total and free testosterone in different directions, "
            "so the source's effect cannot be applied to this score. A projection returns when a source on total testosterone is found."
        ),
        "explanation": (
            "Mendelian randomization of free testosterone in 161,268 men of the UK Biobank found that lifelong higher free testosterone increased the risk of prostate cancer."
        ),
        "exposure_snps": [
            ("rs727428", "C", 0.10, 0.50),
            ("rs1799941", "A", 0.10, 0.27),
            ("rs6259", "A", -0.08, 0.12),
        ],
    },
    {
        "exposure": "Genetically predicted coffee consumption",
        "outcome": "Coronary Artery Disease",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "Kwok 2016 (Sci Rep)",
        "pmid": "27845333",
        "doi": "10.1038/srep36500",
        # E-114: the entry said "MR suggests modest cardio-protective effect" with a log-OR of -0.05; the source found no association, so it is stated as the null result it is.
        "projection": "withheld",
        "source_finding": (
            "Genetically predicted coffee consumption was not associated with ischemic heart disease: odds ratio 0.96, 95% confidence interval 0.80 to 1.14."
        ),
        "withheld_reason": (
            "A confidence interval that includes no effect gives no direction to project, so the program shows the source's result and no relative risk."
        ),
        "explanation": (
            "Genetically predicted coffee consumption was not associated with ischemic heart disease: odds ratio 0.96, 95% confidence interval 0.80 to 1.14."
        ),
        "exposure_snps": [
            ("rs762551", "A", 0.10, 0.65),
        ],
    },
    {
        "exposure": "Genetically predicted alcohol consumption (ADH1B-driven)",
        "outcome": "Esophageal & Upper-GI Cancers",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "Lewis and Davey Smith 2005 (Cancer Epidemiol Biomarkers Prev)",
        "pmid": "16103445",
        "doi": "10.1158/1055-9965.EPI-05-0196",
        # E-116: the entry scored the alleles that LOWER drinking (ALDH2*2, ADH1B) and projected a lower risk for a carrier (log-OR 0.80 per SD of alcohol), while its own sentence says carriers of slow ALDH2 are at higher risk
        # and the meta-analysis it should cite finds heterozygotes at odds ratio 3.19; its citation "Lewis 2018 + Yokoyama 2003" matched no paper that gives its value
        "projection": "withheld",
        "source_finding": (
            "A meta-analysis of studies of the ALDH2 genotype and esophageal cancer found risk reduced among *2*2 homozygotes (odds ratio 0.36, 95% confidence interval 0.16 to 0.80) "
            "and increased among heterozygotes (odds ratio 3.19, 95% confidence interval 1.86 to 5.47), relative to *1*1 homozygotes."
        ),
        "withheld_reason": (
            "The entry scored the alleles that lower drinking (ALDH2*2 and ADH1B), so it projected a lower risk for a carrier, where the source finds heterozygous carriers at higher risk: "
            "acetaldehyde, not intake, carries the effect, so these variants cannot stand in for drinking. The entry's earlier value (0.80 per SD of alcohol) is in neither paper it cited. "
            "No projection is made."
        ),
        "explanation": (
            "A meta-analysis of studies of the ALDH2 genotype and esophageal cancer found risk reduced among *2*2 homozygotes (odds ratio 0.36, 95% confidence interval 0.16 to 0.80) "
            "and increased among heterozygotes (odds ratio 3.19, 95% confidence interval 1.86 to 5.47), relative to *1*1 homozygotes."
        ),
        "exposure_snps": [
            ("rs1229984", "T", -0.20, 0.03),
            ("rs671", "A", -0.30, 0.002),
        ],
    },
    {
        "exposure": "Genetically predicted iron status (normal range)",
        "outcome": "Coronary Artery Disease",
        "mr_beta": log(0.94),
        "mr_unit": "log-OR per 1 SD higher iron status",
        "reference": "Gill 2017 (Arterioscler Thromb Vasc Biol)",
        "pmid": "28684612",
        "doi": "10.1161/ATVBAHA.117.309757",
        # E-114: the entry said iron overload raises cardiovascular mortality (+0.10); the source studied coronary disease within the normal range of iron status and found higher iron PROTECTIVE
        "economic_row": False,
        "scope_excludes": [{
            "rsid": "rs1800562", "allele": "A", "dose": 2,
            "why": (
                "You carry two copies of the HFE C282Y allele, which predisposes to iron overload. The source studied variation within the normal range of iron status "
                "and says nothing about iron overload, so no projection is made here."
            ),
        }],
        "source_finding": (
            "Higher iron status was protective against coronary artery disease in a Mendelian randomization of three iron-status variants: odds ratio 0.94 per SD "
            "(95% confidence interval 0.88 to 1.00)."
        ),
        "explanation": (
            "A Mendelian randomization with three iron-status variants (HFE rs1800562 and rs1799945, TMPRSS6 rs855791) found higher iron status protective against coronary artery disease: "
            "odds ratio 0.94 per SD of iron (95% confidence interval 0.88 to 1.00, P=0.039); log-transformed ferritin 0.85 (0.73 to 0.98), transferrin saturation 0.95 (0.91 to 0.99), "
            "and transferrin 1.08 (1.01 to 1.16). The estimate is small and its interval reaches 1.00. It describes variation within the normal range of iron status and says nothing "
            "about iron overload. This entry scores the two HFE variants."
        ),
        "exposure_snps": [
            ("rs1800562", "A", 0.30, 0.06),
            ("rs1799945", "G", 0.10, 0.16),
        ],
    },
    {
        "exposure": "Genetically predicted SHBG",
        "outcome": "Type 2 Diabetes",
        "mr_beta": log(0.28),
        "mr_unit": "log-OR per 1 SD higher SHBG",
        "reference": "Ding 2009 (N Engl J Med)",
        "pmid": "19657112",
        "doi": "10.1056/NEJMoa0804381",
        # E-114: the entry gave -0.40 (odds ratio 0.67 per SD) under this citation; the source prints 0.28 per SD for women (log -1.27) and 0.29 for men
        "explanation": (
            "A Mendelian randomization with two SHBG variants (rs6259 and rs6257) in the Women's Health Study predicted an odds ratio of type 2 diabetes per SD higher plasma SHBG of "
            "0.28 (95% confidence interval 0.13 to 0.58) among women and 0.29 (0.15 to 0.58) among men. The interval is wide. The entry uses the women's estimate and scores "
            "rs6259 and rs1799941."     # analyze_mr names the men's estimate for a male input (D-A-510)
        ),
        "exposure_snps": [
            ("rs1799941", "A", 0.20, 0.27),
            ("rs6259", "A", 0.16, 0.12),
        ],
    },
    {
        "exposure": "Genetically predicted CRP (chronic inflammation)",
        "outcome": "Coronary Artery Disease",
        "mr_beta": None,
        "mr_unit": None,
        "reference": "CCGC 2011 (BMJ)",
        "pmid": "21325005",
        "doi": "10.1136/bmj.d548",
        # E-114: the entry gave +0.05 log-OR per SD from IL6 and IL6R variants; the source used four variants in the CRP gene and found no effect
        "projection": "withheld",
        "source_finding": (
            "Using four variants in the CRP gene, the risk ratio for coronary heart disease was 1.00 (95% confidence interval 0.90 to 1.13) per 1 SD higher "
            "genetically raised natural-log CRP, against 1.33 (1.23 to 1.43) per SD of circulating CRP in prospective studies."
        ),
        "withheld_reason": (
            "The source found no effect, and this entry's variants are in IL6 and IL6R, not the CRP-gene variants the source used, "
            "so a projection from them would not be the source's."
        ),
        "explanation": (
            "Using four variants in the CRP gene, the risk ratio for coronary heart disease was 1.00 (95% confidence interval 0.90 to 1.13) per 1 SD higher "
            "genetically raised natural-log CRP, against 1.33 (1.23 to 1.43) per SD of circulating CRP in prospective studies."
        ),
        "exposure_snps": [
            ("rs1800795", "C", 0.10, 0.43),
            ("rs2228145", "C", -0.06, 0.43),   # C is Asp358Ala: it LOWERS CRP (Swerdlow 2012, PMID 22421340); E-169, 2026-11-27 (it was +0.06)
        ],
    },
    {
        "exposure": "Genetically predicted BMI",
        "outcome": "Coronary Artery Disease",
        # E-115: the entry gave 0.40 (odds ratio 1.49), inside the printed interval but not the printed value.
        "mr_beta": log(1.36),
        "mr_unit": "log-OR per 1 SD higher BMI",
        "reference": "Dale 2017 (Circulation)",
        "pmid": "28500271",
        "doi": "10.1161/CIRCULATIONAHA.116.026560",
        "explanation": (
            "In the cited Mendelian-randomization analysis (97 variants for body mass index), each 1 SD higher BMI (about 4.6 kg/m²) carried an odds ratio of 1.36 "
            "(95% confidence interval 1.22 to 1.52) for coronary heart disease."
        ),
        "exposure_snps": [
            ("rs9939609", "A", 0.10, 0.42),
            ("rs1421085", "C", 0.10, 0.42),
        ],
    },
]


#: Each entry's source as PubMed gives it (checked 2026-11-27): the citation the page prints, its DOI and PMID, and the result the entry is held to. `result` is the printed estimate with its
#: 95% interval and what it is per; `None` when the abstract gives no number the entry's value could be pinned to. `pins_beta` is True when the entry's `mr_beta` must equal the log of
#: the estimate. A source whose interval includes 1 cannot carry a projection: `tests/unit/test_mr_entries_say_what_their_sources_say_e114.py` holds the entries to this table.
MR_SOURCES: dict[tuple[str, str], dict] = {
    ("Genetically predicted coffee consumption", "Coronary Artery Disease"): {
        "citation": "Kwok 2016 (Sci Rep)", "doi": "10.1038/srep36500", "pmid": "27845333",
        "result": {"estimate": 0.96, "ci_low": 0.80, "ci_high": 1.14, "scale": "odds ratio", "per": "genetically predicted coffee consumption", "outcome": "ischemic heart disease", "where": "abstract"},
        "verified": True,
        "pins_beta": False,
    },
    ("Genetically predicted LDL cholesterol", "Coronary Artery Disease"): {
        "citation": "Ference 2012 (J Am Coll Cardiol)", "doi": "10.1016/j.jacc.2012.09.017", "pmid": "23083789",
        "result": {"estimate": 54.5, "ci_low": 48.8, "ci_high": 59.5, "scale": "percent reduction in risk", "per": "1 mmol/L (38.7 mg/dL) lower LDL cholesterol", "outcome": "coronary heart disease",
                   "where": "abstract (Results)"},      # printed per mmol/L, as a percent reduction; no standard deviation is printed, so the entry is withheld (E-115)
        # the entry's earlier source, a consensus statement: its full text (read on PubMed Central, 2026-11-29) prints the same quantity per mmol/L (54% over 40 years of exposure in the note of its Table 2, and about 50 to 55% in
        # its text) and no standard deviation, so it pins no per-SD value either
        "also_read": {"citation": "Ference 2017 (Eur Heart J)", "doi": "10.1093/eurheartj/ehx144", "pmid": "28444290"},
        "verified": True, "pins_beta": False,
    },
    ("Genetically predicted Lp(a)", "Coronary Artery Disease"): {
        "citation": "Burgess 2018 (JAMA Cardiology)", "doi": "10.1001/jamacardio.2018.1470", "pmid": "29926099",
        "result": {"estimate": 0.942, "ci_low": 0.933, "ci_high": 0.951, "scale": "odds ratio", "per": "10 mg/dL lower genetically predicted Lp(a)", "outcome": "coronary heart disease",
                   "where": "abstract (Results)"},      # printed per 10 mg/dL; no standard deviation is given, so the entry is withheld (E-115)
        "verified": True, "pins_beta": False,
    },
    ("Genetically predicted BMI", "Type 2 Diabetes"): {
        "citation": "Dale 2017 (Circulation)", "doi": "10.1161/CIRCULATIONAHA.116.026560", "pmid": "28500271",
        "result": {"estimate": 1.98, "ci_low": 1.41, "ci_high": 2.78, "scale": "odds ratio", "per": "1 SD higher BMI (about 4.6 kg/m2)", "outcome": "type 2 diabetes mellitus",
                   "where": "abstract (Results)"},
        "also_read": {"citation": "Holmes 2014 (Am J Hum Genet)", "doi": "10.1016/j.ajhg.2013.12.014", "pmid": "24462370"},   # prints the odds ratio per kg/m2 (1.27, 1.18 to 1.36), not per SD: the entry's earlier source (E-115)
        "verified": True, "pins_beta": True,
    },
    ("Genetically predicted 25-OH Vitamin D", "Multiple Sclerosis"): {
        "citation": "Mokry 2015 (PLoS Medicine)", "doi": "10.1371/journal.pmed.1001866", "pmid": "26305103",
        "result": {"estimate": 2.0, "ci_low": 1.7, "ci_high": 2.5, "scale": "odds ratio", "per": "1 SD decrease in log-transformed 25OHD", "outcome": "multiple sclerosis",
                   "where": "abstract (Methods and findings)"},
        "per_direction": "lower",            # the printed estimate is per SD LOWER, so the beta per SD higher is -log(estimate)
        "verified": True, "pins_beta": True,
    },
    ("Genetically predicted alcohol consumption (ADH1B-driven)", "Esophageal & Upper-GI Cancers"): {
        "citation": "Lewis and Davey Smith 2005 (Cancer Epidemiol Biomarkers Prev)", "doi": "10.1158/1055-9965.EPI-05-0196", "pmid": "16103445",
        "result": {"estimate": 3.19, "ci_low": 1.86, "ci_high": 5.47, "scale": "odds ratio", "per": "ALDH2 *1*2 heterozygotes against *1*1 homozygotes", "outcome": "esophageal cancer", "where": "abstract"},
        "result_homozygotes": {"estimate": 0.36, "ci_low": 0.16, "ci_high": 0.80},
        "also_read": {"citation": "Yokoyama and Omori 2003 (Jpn J Clin Oncol)", "doi": "10.1093/jjco/hyg026", "pmid": "12672787"},
        "verified": True, "pins_beta": False,
        "note": "the entry's earlier citation, 'Lewis 2018 + Yokoyama 2003', matched no paper that gives its value; the nearest are these two, which report risks by genotype, not per SD of alcohol",
    },
    ("Genetically predicted BMI", "Coronary Artery Disease"): {
        "citation": "Dale 2017 (Circulation)", "doi": "10.1161/CIRCULATIONAHA.116.026560", "pmid": "28500271",
        "result": {"estimate": 1.36, "ci_low": 1.22, "ci_high": 1.52, "scale": "odds ratio", "per": "1 SD higher BMI (about 4.6 kg/m2)", "outcome": "coronary heart disease",
                   "where": "abstract (Results)"},
        "verified": True, "pins_beta": True,
    },
    ("Genetically predicted 25-OH Vitamin D", "Bone Mineral Density"): {
        "citation": "Trajanoska 2018 (BMJ)", "doi": "10.1136/bmj.k3225", "pmid": "30158200",
        "result": None,                      # the abstract reports no effect of vitamin D on fracture and gives no number for it
        "verified": True,
        "pins_beta": False,
    },
    ("Genetically predicted serum testosterone (men)", "Prostate Cancer Risk"): {
        "citation": "Mohammadi-Shemirani 2020 (eLife)", "doi": "10.7554/eLife.58914", "pmid": "33063668",
        "result": None,                      # the abstract gives no effect size for prostate cancer
        "exposure_in_source": "free testosterone",
        "verified": True,
        "pins_beta": False,
    },
    ("Genetically predicted SHBG", "Type 2 Diabetes"): {
        "citation": "Ding 2009 (N Engl J Med)", "doi": "10.1056/NEJMoa0804381", "pmid": "19657112",
        "result": {"estimate": 0.28, "ci_low": 0.13, "ci_high": 0.58, "scale": "odds ratio", "per": "1 SD higher plasma SHBG", "outcome": "type 2 diabetes", "group": "women", "where": "abstract"},
        "result_men": {"estimate": 0.29, "ci_low": 0.15, "ci_high": 0.58},
        "instruments": ("rs6259", "rs6257"),                                       # the two variants the abstract names
        "verified": True,
        "pins_beta": True,
    },
    ("Genetically predicted iron status (normal range)", "Coronary Artery Disease"): {
        "citation": "Gill 2017 (Arterioscler Thromb Vasc Biol)", "doi": "10.1161/ATVBAHA.117.309757", "pmid": "28684612",
        "result": {"estimate": 0.94, "ci_low": 0.88, "ci_high": 1.00, "scale": "odds ratio", "per": "1 SD higher iron status", "outcome": "coronary artery disease", "where": "abstract"},
        "verified": True,
        "pins_beta": True,
    },
    ("Genetically predicted CRP (chronic inflammation)", "Coronary Artery Disease"): {
        "citation": "CCGC 2011 (BMJ)", "doi": "10.1136/bmj.d548", "pmid": "21325005",
        "result": {"estimate": 1.00, "ci_low": 0.90, "ci_high": 1.13, "scale": "risk ratio", "per": "1 SD higher genetically raised natural-log CRP", "outcome": "coronary heart disease", "where": "abstract"},
        "instruments": ("rs3093077", "rs1205", "rs1130864", "rs1800947"),         # the four CRP-gene tagging variants the abstract names
        "verified": True,
        "pins_beta": False,
    },
}


#: THE PERSON'S OWN FIGURE FOR AN ENTRY THAT HAS NO PER-SD PROJECTION (project, 2026-11-29, "fix ALL hidden values that are calculated"; inventory HV-31, 49, 50, 59, 63).
#: A withheld entry used to show the source's sentence and nothing of the person; it now also shows where the person's alleles place them, and the figure the source's own result
#: gives for them, labeled with its provenance (`core.provenance_labels`). None of it enters a relative risk, a finding row or a total: `outcome_relative_risk` stays None and the
#: status stays `projection_withheld`, so no economic row, no ranking and no headline moves.
#:
#: ALDH2 and esophageal cancer: the source prints the odds ratio BY GENOTYPE (Lewis and Davey Smith 2005, PMID 16103445, abstract), so the person's figure is a lookup of their own genotype,
#: never a per-SD projection (that is what E-116 withheld: it scored the alleles that lower drinking and so projected a LOWER risk for a carrier, the opposite of the source). The sign is the
#: source's: *1/*2 carriers are at higher risk, *2/*2 at lower, both against *1/*1.
GENOTYPE_LOOKUPS: dict[tuple[str, str], dict] = {
    ("Genetically predicted alcohol consumption (ADH1B-driven)", "Esophageal & Upper-GI Cancers"): {
        "gene": "ALDH2", "rsid": "rs671", "allele": "A",
        "by_dose": {0: ("*1/*1", 1.00, None, None), 1: ("*1/*2", 3.19, 1.86, 5.47), 2: ("*2/*2", 0.36, 0.16, 0.80)},
        "reference": "*1/*1 homozygotes",
        "scope": "A case-control meta-analysis, mostly of East Asian studies; the effect depends on drinking. Research tier, not clinically supported.",
    },
}

#: mg/dL of LDL cholesterol per mmol/L (the molar mass of cholesterol, 386.65 g/mol).
MG_DL_PER_MMOL_L_LDL = 38.67
#: nmol/L of Lp(a) per mg/dL: an approximate conversion, assumed. The true factor depends on apolipoprotein(a) isoform size (D-A-510).
LPA_NMOL_PER_MG = 2.4
#: Lp(a) is strongly right-skewed, so one standard deviation is a poor yardstick for it; this is the published distribution the conversion above should be read against.
LPA_SKEW_NOTE = ("Lp(a) is strongly skewed: in 460,506 UK Biobank participants the median was 19.6 nmol/L (25th to 75th percentile 7.6 to 74.8; "
                 "Patel et al. 2021, PMID 33115266), so a shift in standard deviations is an approximate yardstick and this is an estimate")


def _profile_sd(trait: str) -> float:
    """The population SD the biomarker profile holds for a trait (`risk.phewas.PHEWAS_TRAITS`, rough population values, uncited): the
    one SD the program uses for that trait (D-A-510)."""
    from risk.phewas import PHEWAS_TRAITS
    return float(PHEWAS_TRAITS[trait]["sd"])


#: LDL cholesterol to coronary disease: the source prints its estimate per mmol/L lower LDL cholesterol (Ference 2012: 54.5% lower risk, 95% CI 48.8% to 59.5%), and the person's predicted
#: shift is in standard deviations of LDL cholesterol. The conversion needs one standard deviation, which the source does not print and the library does not record for these weights, so it is
#: an ASSUMPTION, stated as one and never as a cited figure: about 1 mmol/L (38.7 mg/dL), the unit the source itself uses. The projection is DERIVED from the source's printed estimate by that
#: one step. (A cited population standard deviation would replace the assumption; none was found.)
ASSUMED_EXPOSURE_SD: dict[tuple[str, str], dict] = {
    ("Genetically predicted LDL cholesterol", "Coronary Artery Disease"): {
        "sd": _profile_sd("LDL cholesterol") / MG_DL_PER_MMOL_L_LDL, "unit": "mmol/L", "mg_dl": _profile_sd("LDL cholesterol"),
        "text": (f"uses the biomarker profile's population standard deviation of LDL cholesterol, {_profile_sd('LDL cholesterol'):g} mg/dL "
                 f"({_profile_sd('LDL cholesterol') / MG_DL_PER_MMOL_L_LDL:.2f} mmol/L; a rough value the program holds, not a cited one)"),
    },
}

#: Why an entry's source gives no figure for the person even by a stated step: one plain sentence each, shown where a projection would be.
NO_PROJECTION_POSSIBLE: dict[tuple[str, str], str] = {
    ("Genetically predicted 25-OH Vitamin D", "Bone Mineral Density"):
        "The source found no effect on fracture and prints no estimate to scale to your predicted shift.",
    ("Genetically predicted serum testosterone (men)", "Prostate Cancer Risk"):
        "The source's exposure is free testosterone, and this score is built from variants at the SHBG gene that move total and free testosterone in different directions, so the source's "
        "estimate cannot be applied to this score.",
    ("Genetically predicted coffee consumption", "Coronary Artery Disease"):
        "The source's full text (Kwok 2016, Sci Rep, PMID 27845333, open access) measures coffee in cups per day among coffee drinkers (its Table 1) but prints the odds ratio "
        "without a stated per-cup unit, and the interval (0.80 to 1.14: the estimate without pleiotropic SNPs in one of its two heart-disease studies; its pooled estimate is "
        "1.02, 0.92 to 1.13) includes no effect, so there is no direction to scale to your predicted shift.",
}


def _scaled_interval(entry: dict, shift: float) -> tuple[float, float] | None:
    """The source's printed 95% interval, scaled to the person's predicted shift: exp(log(bound) x shift), in the direction the entry's `mr_beta` is stated.

    It is the SOURCE'S interval carried to the person's shift (a stated step), not a prediction interval for the person. An entry with no printed interval, or no `mr_beta`, has none."""
    src = MR_SOURCES.get((entry["exposure"], entry["outcome"])) or {}
    res = {**(src.get("result") or {}), **(src.get("result_men") or {})} if entry.get("estimate_group") == "men" else (src.get("result") or {})
    est, lo, hi, beta = res.get("estimate"), res.get("ci_low"), res.get("ci_high"), entry.get("mr_beta")
    if beta is None or not (isinstance(est, int | float) and isinstance(lo, int | float) and isinstance(hi, int | float)) or min(est, lo, hi) <= 0:
        return None
    if (log(est) >= 0) != (beta >= 0):      # stated per SD lower in the source, per SD higher in the entry (vitamin D to MS): the same interval, inverted
        lo, hi = 1.0 / hi, 1.0 / lo
    a, b = exp(log(lo) * shift), exp(log(hi) * shift)
    return round(min(a, b), 2), round(max(a, b), 2)


def _personal_projection(entry: dict, shift: float | None, snps_df: pd.DataFrame, withheld_why: str | None) -> dict | None:
    """The figure the source's own result gives the person for a withheld entry, with its provenance label, or the reason there is none.

    Returns `{"kind", "label", "basis", ...}` for a figure and `{"kind": "none", "inability": ...}` for a reason; the figure never carries a dollar and is not a relative risk the
    program stands behind (the entry stays withheld)."""
    key = (entry["exposure"], entry["outcome"])
    src = MR_SOURCES.get(key) or {}
    cite = f'{src.get("citation", entry.get("reference", ""))}, PMID {src.get("pmid", entry.get("pmid", ""))}'
    look = GENOTYPE_LOOKUPS.get(key)
    if look:
        dose = _dose(snps_df, look["rsid"], look["allele"])
        if dose is None:
            return {"kind": "none", "inability": f"Your {look['gene']} genotype ({look['rsid']}) could not be read in this file, so the source's genotype-specific odds ratio cannot be matched to you."}
        g, rr, lo, hi = look["by_dose"][min(max(int(dose), 0), 2)]
        return {"kind": "genotype", "label": _pl.PUBLISHED, "basis": f"{cite}: {look['gene']} {g} against {look['reference']}", "genotype": g, "rsid": look["rsid"],
                "rr": rr, "rr_low": lo, "rr_high": hi, "scope": look["scope"]}
    if withheld_why and entry.get("scope_excludes"):
        return {"kind": "none", "inability": withheld_why}
    if shift is None:
        return {"kind": "none", "inability": "None of this entry's variants could be read in your data."}
    res = src.get("result") or {}
    if key in ASSUMED_EXPOSURE_SD and res.get("estimate"):
        a = ASSUMED_EXPOSURE_SD[key]
        per_lower = 1.0 - float(res["estimate"]) / 100.0           # the printed percent reduction per mmol/L lower, as a risk ratio
        lo_r, hi_r = 1.0 - float(res["ci_high"]) / 100.0, 1.0 - float(res["ci_low"]) / 100.0
        s_unit = shift * a["sd"]                                    # the predicted shift in mmol/L (positive: higher LDL)
        rr = exp(-log(per_lower) * s_unit)
        b1, b2 = exp(-log(lo_r) * s_unit), exp(-log(hi_r) * s_unit)
        return {"kind": "derived", "label": _pl.DERIVED_FROM_PUBLISHED,
                "basis": f"{cite}: {res['estimate']:g}% lower risk per mmol/L lower LDL cholesterol, applied to your predicted shift of {s_unit:+.2f} mmol/L; {a['text']}",
                "rr": round(rr, 2), "rr_low": round(min(b1, b2), 2), "rr_high": round(max(b1, b2), 2), "shift_unit": a["unit"], "shift_in_unit": round(s_unit, 3)}
    if key == ("Genetically predicted Lp(a)", "Coronary Artery Disease") and res.get("estimate"):
        # D-A-510: the source prints its odds ratio per 10 mg/dL lower; the shift is in SD of Lp(a), which the biomarker profile holds in nmol/L
        sd_nmol = _profile_sd("Lipoprotein(a)")
        sd_mg = sd_nmol / LPA_NMOL_PER_MG
        s_mg = shift * sd_mg                                        # the predicted shift in mg/dL (positive: higher Lp(a))
        per_mg = -log(float(res["estimate"])) / 10.0                # log-OR per mg/dL HIGHER
        b1, b2 = (exp(-log(float(res[k])) / 10.0 * s_mg) for k in ("ci_low", "ci_high"))
        return {"kind": "derived", "label": _pl.DERIVED_FROM_PUBLISHED,
                "basis": (f"{cite}: odds ratio {res['estimate']:g} per 10 mg/dL lower Lp(a), applied to your predicted shift of {s_mg:+.1f} mg/dL; uses the biomarker "
                          f"profile's population standard deviation of Lp(a), {sd_nmol:g} nmol/L (a rough value the program holds, not a cited one), converted at an "
                          f"assumed {LPA_NMOL_PER_MG:g} nmol/L per mg/dL (the true factor depends on apolipoprotein(a) isoform size). {LPA_SKEW_NOTE}"),
                "rr": round(exp(per_mg * s_mg), 2), "rr_low": round(min(b1, b2), 2), "rr_high": round(max(b1, b2), 2), "shift_unit": "mg/dL", "shift_in_unit": round(s_mg, 2)}
    if res.get("scale") == "risk ratio" and "1 SD" in str(res.get("per", "")) and key[0].startswith("Genetically predicted CRP"):
        est, lo, hi = float(res["estimate"]), float(res["ci_low"]), float(res["ci_high"])
        b1, b2 = exp(log(lo) * shift), exp(log(hi) * shift)
        return {"kind": "scaled", "label": _pl.CALCULATED_FROM_PUBLISHED,
                "basis": f"{cite}: risk ratio {est:.2f} ({lo:.2f} to {hi:.2f}) per SD, scaled to your predicted shift of {shift:+.2f} SD using this entry's IL6 and IL6R variants; the source used four "
                         "variants in the CRP gene, so the variants here are not the source's own instrument",
                "rr": round(exp(log(est) * shift), 2), "rr_low": round(min(b1, b2), 2), "rr_high": round(max(b1, b2), 2)}
    return {"kind": "none", "inability": NO_PROJECTION_POSSIBLE.get(key, "The source gives no figure that can be scaled to your predicted shift.")}


def _for_sex(entry: dict, sex: str | None) -> dict:
    """The entry with the source's estimate for the person's sex where the source prints one for each (D-A-510: SHBG used the women's estimate
    for a man): the men's estimate for a male input, the women's otherwise, and the explanation names which."""
    src = MR_SOURCES.get((entry["exposure"], entry["outcome"])) or {}
    men = src.get("result_men")
    if not men or entry.get("mr_beta") is None:
        return entry
    if sex == "male":
        return {**entry, "mr_beta": log(float(men["estimate"])), "estimate_group": "men",
                "explanation": entry["explanation"].replace("The entry uses the women's estimate", "For a male input the entry uses the men's estimate")}
    return {**entry, "estimate_group": "women"}


def analyze_mr(snps_df: pd.DataFrame, sex: str | None = None) -> dict:
    """Compute personalized MR projections for each exposure-outcome pair."""
    findings: list[dict] = []
    for entry in (_for_sex(e, sex) for e in MR_LIBRARY):
        if entry.get("applies_to") == "male" and sex == "female":
            continue
        if entry.get("applies_to") == "female" and sex == "male":
            continue
        z, n_used, shift = _score_exposure_detail(snps_df, entry["exposure_snps"])
        if z is None:
            # an entry whose variants cannot be read is still listed with what its source found (inventory HV-59); an ALDH2 genotype lookup needs only one variant of its own
            findings.append({
                **entry,
                "exposure_z": None,
                "exposure_percentile": None,
                "exposure_shift_sd": None,
                "outcome_shift_log_or": None,
                "outcome_relative_risk": None,
                "personal_projection": (_personal_projection(entry, None, snps_df, None) if entry.get("projection") == "withheld" else None),
                "n_used": 0,
                "status": "insufficient_data",
            })
            continue
        reason = _withheld_reason(entry, snps_df)
        if reason is not None:
            # No relative risk is given (E-114): the page states the source's result and the reason. Since 2026-11-29 (inventory HV-50) the person's own score is kept and shown with its
            # provenance label, and `personal_projection` carries the figure the source's result gives them, or why there is none; neither is a relative risk or enters a finding row
            findings.append({
                **entry,
                "withheld_reason": reason,
                "exposure_z": round(z, 2),
                "exposure_percentile": round(_norm_cdf(z) * 100, 1),
                "exposure_shift_sd": round(shift, 3),
                "outcome_shift_log_or": None,
                "outcome_relative_risk": None,
                "personal_projection": _personal_projection(entry, shift, snps_df, reason),
                "n_used": n_used,
                "status": STATUS_WITHHELD,
            })
            continue
        # Projected outcome shift = mr_beta (per SD of the EXPOSURE) × the shift in the exposure the person's alleles predict, in SD of the exposure (E-113: it was multiplied by
        # the score's z, which is in SD of the score and 4 to 19 times larger)
        outcome_log_or = entry["mr_beta"] * shift
        rr = round(2.71828 ** outcome_log_or, 2)
        findings.append({
            **entry,
            "exposure_z": round(z, 2),
            "exposure_percentile": round(_norm_cdf(z) * 100, 1),
            "exposure_shift_sd": round(shift, 3),
            "outcome_shift_log_or": round(outcome_log_or, 3),
            "outcome_relative_risk": rr,
            # the source's own printed interval carried to this person's shift (inventory HV-32): a stated step, not a prediction interval
            "outcome_relative_risk_interval": _scaled_interval(entry, shift),
            "n_used": n_used,
            "status": "ok",
        })

    return {
        "findings": findings,
        "n_total": len(findings),
        "n_computed": sum(1 for f in findings if f["status"] == "ok"),
    }
