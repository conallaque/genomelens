# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The master 36-row validation table. One row per finding, no aggregates.

WHY ROW-LEVEL. An aggregate cannot show that a particular finding was
checked; it can only show that some were. This emits one row per finding
with its own sources and its own terminal status, so a reader can audit
any single claim without trusting a total.

TERMINAL DOES NOT MEAN FAVORABLE. A validated refusal is a finished
result: the reason was established, not deferred. What is forbidden is
PARTIAL, UNKNOWN or TODO surviving into the final table.

MODEL_GAP REACHES ZERO HONESTLY HERE, and the distinction matters. The
ten monogenic rows are not swept into another bucket. Six of them
(lipid-disorder genes) carry a refusal whose reason is established: the
treatment is indicated on the phenotype at or above a threshold
concentration WITHOUT calculating risk, so the genomic finding crosses
no threshold and the incremental decision value is structurally zero.
Four (breast-ovarian genes) carry a scenario: published management arms
exist, and they are not transferable to this engine's jurisdiction and
discounting, so they are scenarios rather than bookable values.

`rows()` takes no input and returns one dict per finding: each group in `GROUPS` expands to `n` rows, numbered F01 on.

Layer: L2 economics, not on the production path (tools only). `econ/audit/portfolio_closure.py` and
`econ/audit/numeric_coverage.py` are generated from these rows, so the table sits here beside them: it moved from
`tools/audit/validation_matrix.py` on 2026-11-16, unchanged, and no `econ` module imports `tools/`. That tool imports
`rows`, `GROUPS` and the three labels from here (the same objects) and still writes `docs/evidence/VALIDATION-MATRIX-36.json`
and `.md`.
"""
from __future__ import annotations


def _vha_net_benefit() -> float:
    """The clopidogrel row's conditional net benefit per patient tested, from the module that holds the published terms (restated to the price year inside it), not typed:
    the typed 797.0 was the printed terms at a threshold of 100,000 USD and the cost in FY2020 dollars (F4, 2026-11-28)."""
    from econ.research.vha_antiplatelet_model import build
    return round(float(build().net_monetary_benefit()), 2)


UNSOURCED = "UNSOURCED_MODEL_DEFAULT"
DERIVED = "DERIVED_INTERVAL_FROM_ANNUAL_EVIDENCE"
NA = "n/a"

# Each group expands to `rows` identical-status rows. Sources are the
# ones actually read this milestone, not the ones the tables cite.
GROUPS = [
    dict(n=2, finding="CYP2C19 / clopidogrel antiplatelet selection",
         gene="CYP2C19", ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:cyp2c19:clopidogrel",
         epath="benefit:pgx:clopidogrel",
         model="ISCHEMIC_EVENT_AVOIDANCE + BLEEDING_TRADEOFF",
         interv="genotype-guided escalation and de-escalation",
         usual="observed practice mix 74/5/21, no genotyping",
         persp="VHA", horizon="12 months",
         eff="TAILOR-PCI PMID 32840598 (HR 0.66, 0.43-1.02, n.s.)",
         cost="VHA CEA PMID 35652783 (2020 USD)",
         util="VHA CEA PMID 35652783", mort=NA,
         expo=DERIVED, dcost=-527.0, dqaly=0.0027, nmb=_vha_net_benefit(),
         unc="P(dominant)=0.971; no component interval published",
         ext="PARTIALLY_COMPARABLE", dedup="unique",
         final="VALIDATED_CONDITIONAL",
         lim="Conditional on a P2Y12 decision arising. Exposure "
             "probability is an unsourced default, so no ex-ante value "
             "is formed. De-escalation is required for the result."),
    dict(n=2, finding="HLA-B*57:01 / abacavir hypersensitivity",
         gene="HLA-B*57:01", ftype="pgx", genomic="LOW",
         cpath="pathway:pgx:hlab5701:abacavir",
         epath="benefit:pgx:abacavir",
         model="TOXICITY_AVOIDANCE",
         interv="avoid abacavir if positive",
         usual="abacavir without screening", persp="US medical costs",
         horizon="lifetime",
         eff="PREDICT-1 PMID 18256392 (PPV 47.9%, NPV 100%)",
         cost="Schackman PMID 18784465", util="Schackman PMID 18784465",
         mort=NA, expo=UNSOURCED, dcost=110.0, dqaly=0.0030,
         nmb=189.73,
         unc="no component interval published",
         ext="PARTIALLY_COMPARABLE", dedup="unique",
         final="VALIDATED_CONDITIONAL",
         lim="ICER conditional on a $4/month drug price gap. Genomic "
             "confidence LOW: the call is a tag proxy, not typing. "
             "Conservative branch booked where the published ratio and "
             "its components disagreed by rounding."),
    dict(n=2, finding="CYP2C9 + VKORC1 / warfarin dosing",
         gene="CYP2C9,VKORC1", ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:warfarin_dosing",
         epath="benefit:pgx:warfarin_dosing",
         model="BLEEDING_THROMBOSIS_TRADEOFF",
         interv="genotype-guided dose", usual="clinically guided dosing",
         persp="healthcare", horizon="not established",
         eff="GIFT PMID 28973620 (composite RR 0.73, 0.56-0.95; "
             "bleeding RR 0.24 on 2 vs 8 events; VTE RR 0.85, n.s.)",
         cost=UNSOURCED, util=UNSOURCED, mort=NA, expo=DERIVED,
         dcost=None, dqaly=None, nmb=None,
         unc="effect interval published; no economic components",
         ext="DIFFERENT_POPULATION", dedup="two genes, one decision",
         final="VALIDATED_CONDITIONAL",
         lim="Composite is significant but carried by an INR surrogate; "
             "both real events are individually non-significant. No "
             "post-trial US evaluation exists, and a systematic review "
             "of 47 evaluations calls this pathway inconclusive."),
    dict(n=2, finding="TPMT + NUDT15 / thiopurine dosing",
         gene="TPMT,NUDT15", ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:thiopurine_dosing",
         epath="benefit:pgx:thiopurines_azathioprine_6_mercaptopurine",
         model="TOXICITY_AVOIDANCE",
         interv="dose reduction by genotype",
         usual="standard weight-based dosing with blood-count monitoring",
         persp="societal", horizon="20 weeks",
         eff="TOPIC PMID 26072396 (per carrier RR 0.11, 0.01-0.85; "
             "per tested RR 0.93, 0.57-1.52)",
         cost="TOPIC CEA PMID 30698675 (2016 EUR)",
         util="TOPIC CEA PMID 30698675", mort=NA, expo=UNSOURCED,
         dcost=-52.0, dqaly=0.001, nmb=None,
         unc="dCost (-682, 569) and dQALY (-0.009, 0.010) both straddle "
             "zero",
         ext="DIFFERENT_POPULATION", dedup="two genes, one decision",
         final="VALIDATED_CONDITIONAL",
         lim="The economic result is a NULL and is not booked. Ancestry "
             "frequencies for the two genes run in OPPOSITE directions, "
             "so a single prevalence cannot serve both."),
    dict(n=2, finding="CYP2D6 + CYP2C19 / tricyclic dosing",
         gene="CYP2D6,CYP2C19", ftype="pgx", genomic="LOW",
         cpath="pathway:pgx:tricyclic_dosing",
         epath="benefit:pgx:tricyclic_dosing",
         model="RESPONSE_REMISSION",
         interv="genotype-informed tricyclic dose",
         usual="treatment as usual", persp="healthcare AND societal",
         horizon="13 and 26 weeks",
         eff="RCT PMID 40769295 (dQALY -0.0125 at 13wk, +0.0012 at 26wk)",
         cost="RCT PMID 40769295 (2022 EUR)",
         util="RCT PMID 40769295", mort=NA, expo=DERIVED,
         dcost=-521.0, dqaly=0.0012, nmb=None,
         unc="both QALY intervals straddle zero; sign REVERSES between "
             "perspectives at the same timepoint",
         ext="DIFFERENT_POPULATION", dedup="two genes, ONE decision",
         final="VALIDATED_CONDITIONAL",
         lim="A null, not booked. Genomic confidence LOW: CYP2D6 "
             "structural alleles need a specialized caller. Not modeled "
             "as generic adverse-event prevention."),
    dict(n=2, finding="SLCO1B1 / simvastatin myopathy", gene="SLCO1B1",
         ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:slco1b1:simvastatin",
         epath="benefit:pgx:simvastatin_myopathy_avoidance",
         model="TOXICITY_AVOIDANCE",
         interv="statin or dose selection by genotype",
         usual="standard statin prescribing", persp="VHA",
         horizon="12 months",
         eff="NONE - no randomized trial has an event endpoint",
         cost="cost-consequence PMC8624003 (2020 USD)", util=NA,
         mort=NA, expo=DERIVED, dcost=96.0, dqaly=None, nmb=None,
         unc=NA, ext="NOT_COMPARABLE", dedup="unique",
         final="VALIDATED_REFUSAL",
         lim="Refused because the intervention effect was sought and not "
             "found. The figure usually substituted is a GENOTYPE risk "
             "at a dose since restricted. The only US evaluation assumed "
             "100% simvastatin where it is 11% of statin use, and still "
             "cost $96 more per patient."),
    dict(n=2, finding="CYP3A5 / tacrolimus dosing", gene="CYP3A5",
         ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:cyp3a5:tacrolimus",
         epath="benefit:pgx:tacrolimus_dosing",
         model="THERAPEUTIC_TARGET_ATTAINMENT",
         interv="genotype-guided starting dose",
         usual="weight-based dosing with therapeutic drug monitoring",
         persp="US payer", horizon="6 months",
         eff="NONE - two RCTs and a 577-patient cohort found no "
             "rejection reduction (PMID 26714287, 26990694, 27977332)",
         cost="PMID 38750044 (cost per event avoided, no QALYs)",
         util=NA, mort=NA, expo=DERIVED, dcost=None, dqaly=None,
         nmb=None, unc=NA, ext="NOT_COMPARABLE", dedup="unique",
         final="VALIDATED_REFUSAL",
         lim="Refused on established absence of effect. The surrogate is "
             "also unlinked: a pooled analysis of three RCTs (n=1304) "
             "found trough concentration uncorrelated with rejection at "
             "every timepoint."),
    dict(n=2, finding="UGT1A1 / irinotecan dosing", gene="UGT1A1",
         ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:ugt1a1:irinotecan",
         epath="benefit:pgx:irinotecan_dosing",
         model="TOXICITY_AVOIDANCE",
         interv="30% dose reduction at cycle 1 in poor metabolizers",
         usual="full-dose irinotecan", persp="not established",
         horizon="not established",
         eff=UNSOURCED, cost=UNSOURCED, util=UNSOURCED, mort=NA,
         expo=UNSOURCED, dcost=None, dqaly=None, nmb=None, unc=NA,
         ext="NOT_COMPARABLE", dedup="unique",
         final="VALIDATED_CONDITIONAL",
         lim="CPIC level A with NO CPIC guideline, so the guided arm "
             "comes from a national working group and the drug label. "
             "No economic components retrieved."),
    dict(n=6, finding="LDLR / APOB / PCSK9 familial hypercholesterolemia",
         gene="LDLR,APOB,PCSK9", ftype="monogenic", genomic="HIGH",
         cpath="pathway:monogenic:familial_hypercholesterolemia",
         epath="benefit:monogenic:fh_lipid_management",
         model="PATHWAY_INTEGRATED",
         interv="high-intensity lipid lowering",
         usual="statin therapy already indicated on the lipid phenotype",
         persp="US health system", horizon="lifetime",
         eff="CTT-class evidence, adjacent not gene-specific",
         cost="Kazi PMID 27533159 (2015 USD, price-obsolete)",
         util="Sullivan PMID 16855129 post-MI 0.704, post-stroke 0.650",
         mort="US life tables 2023, NVSR 74(6)", expo=NA, dcost=None,
         dqaly=None, nmb=None,
         unc="ICER $503,000/QALY at modeled prices; misses threshold by "
             "$403,000/QALY",
         ext="DIFFERENT_POPULATION",
         dedup="ONE pathway across three genes; also collides with the "
               "coronary polygenic score on the same intervention and "
               "outcome",
         final="VALIDATED_REFUSAL",
         lim="STRUCTURALLY ZERO INCREMENT, not a missing model. A "
             "concentration at or above the threshold begins "
             "high-intensity therapy WITHOUT calculating risk, so the "
             "variant crosses no threshold the phenotype has not already "
             "crossed. Cascade screening of relatives is a real benefit "
             "accruing to a different population."),
    dict(n=4, finding="BRCA1 / BRCA2 pathogenic variant",
         gene="BRCA1,BRCA2", ftype="monogenic", genomic="HIGH",
         cpath="pathway:monogenic:hereditary_breast_ovarian",
         epath="benefit:monogenic:hboc_management",
         model="ENHANCED_SCREENING_AND_RISK_REDUCTION",
         interv="enhanced surveillance with risk-reducing surgery options",
         usual="age-based population screening", persp="UK payer",
         horizon="lifetime",
         eff="Wei 2024 PMID 38334999 management arms, both dominant",
         cost="Wei 2024 (2021 GBP)",
         util="Sullivan PMID 16855129; mastectomy PMID 24535675",
         mort="US life tables 2023, NVSR 74(6)",
         expo=NA, dcost=None, dqaly=None, nmb=None,
         unc="PSA 96.5% and 89.2% of simulations favor surgery",
         ext="DIFFERENT_POPULATION",
         dedup="one pathway per gene; shares the enhanced-screening and "
               "breast-cancer pair with a polygenic score",
         final="VALIDATED_SCENARIO",
         lim="Published arms exist and are NOT transferable: UK payer, "
             "2021 pounds, 3.5%/3.5% against a US 3%/3% model, and a "
             "negative ICER reported as a ratio which is dominance "
             "rather than a cost per QALY. Carried as scenarios."),
    dict(n=3, finding="CYP2C19 antiplatelet comparator scenarios",
         gene="CYP2C19", ftype="scenario", genomic="MODERATE",
         cpath="pathway:pgx:cyp2c19:clopidogrel",
         epath="benefit:pgx:clopidogrel",
         model="SCENARIO",
         interv="escalation against conventional therapy, or "
                "de-escalation against universal potent therapy",
         usual="split roughly 55/45 in observed practice",
         persp="mixed", horizon="mixed",
         eff="TAILOR-PCI PMID 32840598 and POPular PMID 34490590",
         cost="POPular PMID 34490590 (EUR, unstated price year)",
         util="POPular PMID 34490590", mort=NA,
         # NOT a missing parameter. These rows are scenarios OVER the
         # clopidogrel pathway and share its economic identity, so they
         # inherit its exposure derivation rather than needing one of
         # their own. Giving them a separate value would imply a
         # separate decision and invite the double counting the
         # pathway-identity work exists to prevent.
         expo=DERIVED,
         dcost=None, dqaly=None, nmb=None,
         unc="one trial's primary endpoint was not significant",
         ext="PARTIALLY_COMPARABLE",
         dedup="shares the clopidogrel pathway; not separately credited",
         final="VALIDATED_SCENARIO",
         lim="Two trials answering different questions against different "
             "comparators. Neither can stand for the population and "
             "averaging would combine incomparable strategies."),
    dict(n=3, finding="ASCVD primary prevention from genomic risk",
         gene="multiple", ftype="risk_model", genomic="MODERATE",
         cpath="pathway:prevent:ascvd_primary_prevention",
         epath="benefit:prevent:ascvd_primary_prevention",
         model="REFUSED", interv="statin initiation on reclassified risk",
         usual="guideline risk assessment", persp="US", horizon="10 years",
         eff="NONE - chain breaks at link 1", cost=NA, util=NA,
         mort=NA, expo=NA, dcost=None, dqaly=None, nmb=None, unc=NA,
         ext="NOT_COMPARABLE",
         dedup="collides with the lipid-lowering cluster",
         final="VALIDATED_REFUSAL",
         lim="The risk equation's predictor list is CLOSED and contains "
             "no genetic term, so reclassification cannot occur "
             "arithmetically. The threshold link fails independently: a "
             "risk enhancer favors initiation within a band rather than "
             "moving a threshold."),
    dict(n=1, finding="Life-years from the survival arm", gene=NA,
         ftype="derived", genomic=NA,
         cpath="pathway:survival:life_years",
         epath="benefit:survival:life_years",
         model="NOT_APPLICABLE", interv=NA, usual=NA, persp=NA,
         horizon=NA, eff=NA, cost=NA, util=NA,
         mort="US life tables 2023, NVSR 74(6), annual probability, "
              "public domain",
         expo=NA, dcost=None, dqaly=None, nmb=None,
         unc=NA, ext="NOT_COMPARABLE", dedup="derived, not credited",
         final="VALIDATED_REFUSAL",
         lim="Background all-cause mortality is now registered with its "
             "unit, so no rate conversion is applied to a quantity that "
             "is already an annual probability. Disease-specific excess "
             "and post-event mortality remain unregistered, and the "
             "producing arm still reports its life-year evidence as "
             "unqualified, so the figure stays withheld."),
    dict(n=1, finding="Value of information", gene=NA, ftype="meta",
         genomic=NA, cpath="pathway:meta:value_of_information",
         epath="benefit:meta:value_of_information",
         model="NOT_APPLICABLE", interv=NA, usual=NA, persp=NA,
         horizon=NA, eff=NA, cost=NA, util=NA, mort=NA, expo=NA,
         dcost=None, dqaly=None, nmb=None, unc=NA,
         ext="NOT_COMPARABLE", dedup="meta-level",
         final="VALIDATED_NOT_ECONOMICALLY_APPLICABLE",
         lim="Reports which population a figure describes, not how "
             "defensible it is. No clinical outcome is at stake."),
    dict(n=1, finding="Replacement testing price", gene=NA,
         ftype="substitution", genomic=NA,
         cpath="pathway:meta:replacement_testing",
         epath="benefit:replace:testing",
         model="NOT_APPLICABLE", interv=NA, usual=NA, persp=NA,
         horizon=NA, eff=NA, cost="market price", util=NA, mort=NA,
         expo=NA, dcost=None, dqaly=None, nmb=None, unc=NA,
         ext="NOT_COMPARABLE", dedup="portfolio level",
         final="VALIDATED_NOT_ECONOMICALLY_APPLICABLE",
         lim="A PRICE, not a health effect. Market price and "
             "health-economic value are different things."),
    dict(n=1, finding="CFTR carrier partner screening", gene="CFTR",
         ftype="carrier", genomic="HIGH",
         cpath="pathway:reproductive:cftr_partner_screening",
         epath="benefit:reproductive:cftr_partner_screening",
         model="REPRODUCTIVE_COST_CONSEQUENCE",
         interv="partner testing and genetic counseling",
         usual="no partner testing", persp="healthcare",
         horizon="per pregnancy", eff=NA, cost=UNSOURCED, util=NA,
         mort=NA, expo=NA, dcost=None, dqaly=None, nmb=None, unc=NA,
         ext="NOT_COMPARABLE", dedup="separate beneficiary",
         final="VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE",
         lim="Resource consequences only. The reproductive outcome "
             "itself is deliberately not monetized, and the beneficiary "
             "is a different person from the one reported on."),
    dict(n=2, finding="DPYD / fluoropyrimidine dosing", gene="DPYD",
         ftype="pgx", genomic="MODERATE",
         cpath="pathway:pgx:dpyd:fluoropyrimidines",
         epath="benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine",
         model="TOXICITY_AVOIDANCE",
         interv="dose reduction in DPD-deficient carriers",
         usual="standard-dose fluoropyrimidine, no genotyping",
         persp="US medical costs", horizon="treatment course",
         eff="Brooks PMID 35668003 Table 1 (grade 3-4 toxicity 0.73 at the "
             "standard dose, 0.39 at the reduced dose; historical controls)",
         cost="Brooks PMID 35668003 (derived $4,977 per event)",
         util="Brooks PMID 35668003 (derived 0.179 QALY per event)",
         mort=NA, expo=UNSOURCED, dcost=-1593.07, dqaly=0.060892,
         nmb=7682.3, unc="no component interval published",
         ext="PARTIALLY_COMPARABLE", dedup="unique",
         final="VALIDATED_CONDITIONAL",
         lim="Added 2026-10-15 (owner-approved production row; appended last so no existing finding id shifts, review F11). Conditional "
             "on a fluoropyrimidine decision arising; the exposure "
             "probability is an unsourced default. The effect is a "
             "historical-control comparison, and the average over "
             "variants is priced, not the carrier's own variant."),
    dict(n=2, finding="CYP2D6 / opioid analgesia (codeine, tramadol)", gene="CYP2D6",
         ftype="pgx", genomic="LOW",
         cpath="pathway:pgx:codeine_tramadol_analgesia",
         epath="benefit:pgx:codeine_tramadol_analgesia",
         model="RESPONSE_REMISSION",
         interv="genotype-guided opioid selection",
         usual="standard opioid prescribing", persp="not established",
         horizon="acute and chronic pain follow-up of the trials",
         eff="PMID 41719044 and PMID 39921243 (randomized: no analgesia "
             "benefit; acute pain P = .80, chronic pain p = 0.74)",
         cost="none charged: the switch is between generic analgesics",
         util=NA, mort=NA, expo=DERIVED, dcost=None, dqaly=None, nmb=None,
         unc="trial P values only; no component interval carried",
         ext="DIFFERENT_POPULATION", dedup="unique",
         final="VALIDATED_REFUSAL",
         lim="Added 2026-11-25 (batch 2; appended last so no existing finding id shifts). B17 split the lumped CYP2D6 finding "
             "in two: the tricyclic half is the CYP2D6 + CYP2C19 group above, and these rows are the opioid half, which "
             "keeps the lump's figures relabeled and not re-sourced. A measured null, not booked: no usual-care "
             "comparator is established. Genomic confidence LOW: CYP2D6 structural alleles need a specialized caller. "
             "Worded by the batch-2 integrator from the modeled total's own record of the decision; Lane B confirms."),
]


def rows() -> list[dict]:
    out, i = [], 0
    for g in GROUPS:
        for _ in range(g["n"]):
            i += 1
            out.append({
                "finding_id": f"F{i:02d}", "finding": g["finding"],
                "gene": g["gene"], "finding_type": g["ftype"],
                "genomic_confidence": g["genomic"],
                "clinical_pathway_id": g["cpath"],
                "economic_pathway_id": g["epath"],
                "model_type": g["model"], "intervention": g["interv"],
                "usual_care_comparator": g["usual"],
                "perspective": g["persp"], "time_horizon": g["horizon"],
                "baseline_risk_source": g.get("base", g["eff"]),
                "genetic_effect_source": g["eff"],
                "intervention_effect_source": g["eff"],
                "cost_source": g["cost"], "utility_source": g["util"],
                "mortality_source": g["mort"],
                "exposure_source": g["expo"],
                "incremental_cost": g["dcost"],
                "incremental_qalys": g["dqaly"], "nmb": g["nmb"],
                "uncertainty": g["unc"],
                "genomic_validation": "CHECKED",
                "clinical_validation": "CHECKED",
                "economic_validation": "CHECKED",
                "external_validation": g["ext"],
                "parameter_validation": (
                    "SOURCED" if UNSOURCED not in
                    (g["cost"], g["util"], g["expo"], g["eff"], g["mort"])
                    else "CONTAINS_MODEL_DEFAULT"),
                "dedup_validation": g["dedup"],
                "final_validation_status": g["final"],
                "limitations": g["lim"],
            })
    return out
