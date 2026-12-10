# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Personalized Supplement Stack
=============================

Generates a ranked, evidence-tagged supplement plan from the genetic profile.

Inputs (any may be None — the module gracefully degrades):
  • snps_df          — raw genotype DataFrame indexed by rsID
  • pgx_result       — output of pgx.analyze_pgx
  • wellness_result  — output of wellness.analyze_wellness
  • carrier_result   — output of carrier.analyze_carriers
  • phewas_result    — output of phewas.analyze_phewas
  • bloodwork_result — output of bloodwork.compare_bloodwork

Output:
  {
    status,
    tiers: {essential: [...], recommended: [...], optional: [...]},
    avoid: [...],
    total_estimated_cost_usd_monthly,
    n_supplements,
  }

Each supplement entry:
  {name, dose, timing, form, reasoning, snps, tier,
   monthly_cost_usd, interactions, category}
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING

import pandas as pd

from core import snp_registry  # V7: single source of truth for rsID metadata + strand-aware dose
from wellness import lab_units as _lab_units
from wellness import vitamin_d_dosing as _vdd

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

logger = logging.getLogger(__name__)

# ── Low-level genotype helpers ──────────────────────────────────────────────
#
# `_risk_dose` previously lived here as a strand-aware dose helper. It now
# delegates to `snp_registry.risk_dose_from_df`, which is the canonical
# implementation used across all migrated modules. The local function is
# kept as a thin shim so external callers (and existing internal call-sites)
# don't break — but the rsID must now be in the registry, which forces every
# downstream rule to declare its variant metadata in one place.

def _baseline_offer(rule: str, items: list[dict]) -> list[dict]:
    """Mark the products of a rule in `BASELINE_OFFER_RULES` as baseline offers, with the product's own evidence tier beside the
    label. Anything else (a note, another rule's product) is returned unchanged, and no key is added to it."""
    if rule not in BASELINE_OFFER_RULES:
        return items
    out = []
    for item in items:
        if isinstance(item, dict) and item.get("decision") == "genotype_suggested":
            tier = str(item.get("evidence_tier", "")).replace("_", " ")
            item = {**item, "baseline_offer": True,
                    "baseline_offer_label": f"{BASELINE_OFFER_LABEL}. Evidence tier: {tier}."}
        out.append(item)
    return out


def _gt(snps_df: pd.DataFrame | None, rsid: str) -> str | None:
    """Allele string, block-aware.

    Every supplement rule keys off this, and the gap list is built from
    `_gt(...) is None`. On a whole-genome callset a hom-reference locus has
    no genotype string -- it is silence inside a reference block -- so each
    one returned None and was reported as a gap the input supposedly could
    not see, on a genome sequenced 30 times over. `resolve_locus` reads the
    block form and builds the allele string from the canonical GRCh38
    reference base; it is never written back into the frame.
    """
    from core.locus_resolution import resolve_locus
    if snps_df is None:
        return None
    # NO `rsid in index` GUARD: on a variant-only WGS VCF a hom-reference
    # locus has no row, and only the resolver may say whether a callable
    # region mask or reference block establishes it.
    if rsid in snps_df.index and snps_df.index.duplicated().any():
        snps_df = snps_df[~snps_df.index.duplicated(keep="first")]
    gt = resolve_locus(snps_df, rsid).genotype
    # an indel code (II, DD, DI) or any other non-nucleotide string at an SNV locus is not a reading: it must not fire a rule
    if gt is not None and (len(str(gt)) != 2 or set(str(gt).upper()) - set("ACGT")):
        return None
    return gt


def _dose(snps_df: pd.DataFrame | None, rsid: str, allele: str) -> int | None:
    """Effect-allele dosage via the canonical orientation-aware accessor (None when the locus is not an A/C/G/T reading)."""
    from core.locus_resolution import allele_dose
    if _gt(snps_df, rsid) is None:
        return None
    return allele_dose(snps_df, rsid, allele).dose


def _risk_dose(
    snps_df: pd.DataFrame | None,
    rsid: str,
    risk_allele: str | None = None,
    ref_allele: str | None = None,
) -> int | None:
    """
    Strand-aware risk-allele dosage. **Delegates to the unified SNP registry.**

    Behavior invariants (covered by tests/unit/test_supplements.py and
    tests/registry/test_snp_registry.py):

      * Returns 0/1/2 regardless of whether the chip reports on + or − strand.
      * Returns None for missing rsID, no-call ("--"), or single-char hemizygous
        Y-chromosome calls.
      * If ``risk_allele`` / ``ref_allele`` are omitted, the registry's
        canonical assignments are used (preferred — single source of truth).
    """
    if snps_df is not None and _gt(snps_df, rsid) is None:
        return None
    return snp_registry.risk_dose_from_df(
        snps_df, rsid,
        risk_allele=risk_allele, ref_allele=ref_allele,
    )


def _chip_gap(rsid: str, gene_label: str, what_it_would_say: str,
              assay_kind: str = "unknown", reason: str = "",
              covered: bool | None = None) -> dict:
    """A rule that could not be evaluated, and an honest account of why.

    TWO DIFFERENT FAILURES SHARE THIS SLOT and must not share wording. Either
    the assay never interrogated the position -- true of an array, and the
    only case where "not tested" is accurate -- or it did and GenomeLens
    cannot read it, because the GRCh38 coordinate is unvalidated, the panel
    rule is undefined, or the variant class sits outside what a reference
    block can speak to. Telling someone a locus "is not on your chip" when it was
    sequenced to full depth blames the genome for a gap that is ours.
    """
    from core import assay as _assay
    kind = _assay.normalize(assay_kind)
    # WHOSE GAP IS IT. Decided from the resolver's TYPED state, never by
    # matching its prose -- a basis string is for humans and rewording one
    # would silently flip the classification.
    ours = bool(covered)
    if kind == _assay.WGS:
        headline = "[Not evaluated]"
        if ours:
            why = (f"{rsid} ({gene_label}) was sequenced, but GenomeLens cannot "
                   f"interpret it: {reason}.")
        else:
            why = (f"{rsid} ({gene_label}) is not covered by this sequencing, so "
                   f"the rule can be neither ruled in nor out.")
        why += " The sample is whole-genome data, so this is a coverage or "\
               "knowledge-base limit rather than a genotyping-array limit."
    else:
        headline = "[Not tested]"
        why = (f"This rule was skipped because {rsid} ({gene_label}) is not on "
               f"your chip — the chip can neither rule it in nor out. Imputation "
               f"or a different chip might cover it.")
    return {
        "name": f"{headline} {gene_label}",
        "dose": "—", "timing": "—", "form": "—",
        "category": _assay.gap_category(kind),
        "tier": "chip_gap",
        "reasoning": f"{why} {what_it_would_say}",
        "snps": [f"{rsid} ({gene_label}) — {_assay.not_covered(kind).lower()}"],
        "monthly_cost_usd": 0,
        "interactions": "",
        "gap_kind": "knowledge_base" if ours else "assay_coverage",
        "gap_reason": reason or "",
        "assay": kind,
    }


# ── Supplement catalog ─────────────────────────────────────────────────────
#
# Each `_rule_*` function inspects a slice of the genetic data and returns one
# or more supplement dicts (or None / []). Rules are kept short and explicit.

CATEGORY_METHYL = "Methylation & B-vitamins"
CATEGORY_VITAMIN = "Vitamins & Minerals"
CATEGORY_HORMONE = "Hormones & Endocrine"
CATEGORY_INFLAM = "Inflammation & Recovery"
CATEGORY_DETOX = "Detox & Antioxidants"
CATEGORY_NEURO = "Neuro & Mood"
CATEGORY_FITNESS = "Performance & Recovery"
CATEGORY_GUT = "Gut & Digestion"

TIER_ESSENTIAL = "essential"
TIER_RECOMMENDED = "recommended"
TIER_OPTIONAL = "optional"
#: a genotype note that recommends NO product: the genotype is associated with a biomarker, but no trial shows that
#: supplementing by genotype helps, so the old dose/product was removed (see RULE_EVIDENCE)
TIER_INFORMATIONAL = "informational"
#: the whole-gene safety layer (wellness/supplement_safety.py)
TIER_AVOID = "avoid"
TIER_CAUTION = "caution"
TIER_INDICATED = "indicated"

#: the positive, self-supplement tiers: the only ones counted in `n_supplements` and the monthly cost
POSITIVE_TIERS = (TIER_ESSENTIAL, TIER_RECOMMENDED, TIER_OPTIONAL)

# ── Evidence tier of every single-SNP rule ──────────────────────────────────
#
# THE EVIDENCE BEHIND EVERY SINGLE-SNP RULE. A trial in which choosing or dosing a supplement BY GENOTYPE improved an outcome
# would make a rule "trial_supported"; none of the rules below has one. Each rests on an association between the genotype and a
# biomarker or trait (or, for VDR, not even that). From 2026-10-09 to 2026-10-10 that made every rule a note with no product; the
# owner reversed it (see "Genotype-selected products" below): the product is shown again, at the catalog dose and cost, and this
# table supplies the label, the association statement and the sources that every product card carries. No effect size is
# stated, because none was measured for supplementation by genotype.

EV_ASSOCIATION = "association_only"
EV_NO_ASSOCIATION = "no_established_association"
EV_TRIAL = "trial_supported"           # genotype-guided supplement trial with an outcome; no rule here qualifies

RULE_EVIDENCE: dict[str, dict] = {
    "mthfr_c677t": {
        "genes": "MTHFR C677T (rs1801133)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "Reduced enzyme activity and higher homocysteine; no established clinical consequence that genotype testing improves.",
        "sources": [{"pmid": "23288205", "citation": "Hickey SE et al. ACMG Practice Guideline: lack of evidence for MTHFR polymorphism testing. Genet Med 2013."},
                    {"pmid": "37526713", "citation": "USPSTF. Folic acid supplementation to prevent neural tube defects: reaffirmation. JAMA 2023."}],
        "note": "ACMG advises against MTHFR polymorphism testing; folic acid 0.4-0.8 mg daily is recommended for anyone who could become pregnant regardless of genotype.",
        "former": "methylfolate product (removed in audit round 9)"},
    "mthfr_a1298c": {
        "genes": "MTHFR A1298C (rs1801131)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "Smaller effect on enzyme activity than C677T; no established clinical consequence on its own.",
        "sources": [{"pmid": "23288205", "citation": "Hickey SE et al. ACMG Practice Guideline. Genet Med 2013."}],
        "note": "ACMG advises against MTHFR polymorphism testing.", "former": "methyl-B-complex product (removed in audit round 9)"},
    "comt": {
        "genes": "COMT Val158Met (rs4680)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "A functional polymorphism: the Met allele has lower COMT enzyme activity.",
        "sources": [{"pmid": "8807664", "citation": "Lachman HM et al. Human catechol-O-methyltransferase pharmacogenetics. Pharmacogenetics 1996."}],
        "note": "No trial shows that magnesium or SAM-e chosen by COMT genotype helps.", "former": "magnesium glycinate (Met/Met) or SAM-e (Val/Val)"},
    "vitamin_d": {
        "genes": "CYP2R1 (rs10741657), GC/VDBP (rs2282679)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "Genome-wide associations with serum 25-hydroxyvitamin D concentration.",
        "sources": [{"pmid": "20541252", "citation": "Wang TJ et al. Common genetic determinants of vitamin D insufficiency: a GWAS. Lancet 2010."},
                    {"pmid": "20418485", "citation": "Ahn J et al. Genome-wide association study of circulating vitamin D levels. Hum Mol Genet 2010."}],
        "note": "Measured 25(OH)D, not genotype, is the basis for a vitamin D decision.", "former": "vitamin D3 + K2 at 1000-4000 IU scaled by genotype"},
    "vdr": {
        "genes": "VDR FokI (rs2228570), TaqI (rs731236)", "evidence_tier": EV_NO_ASSOCIATION, "genotype_guided_trial": None,
        "association": "VDR is not among the loci associated with 25(OH)D concentration at genome-wide significance (GC, DHCR7, CYP2R1, CYP24A1).",
        "sources": [{"pmid": "20541252", "citation": "Wang TJ et al. Lancet 2010."}],
        "note": "The FokI genotype no longer raises any vitamin D dose.", "former": "FokI f allele escalated vitamin D to 4000 IU 'essential'"},
    "b12": {
        "genes": "FUT2 (rs602662), TCN2 (rs1801198)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "FUT2 variants are associated with plasma vitamin B12; TCN2 776C>G with lower holotranscobalamin, with conflicting results for one-carbon markers.",
        "sources": [{"pmid": "18776911", "citation": "Hazra A et al. Common variants of FUT2 are associated with plasma vitamin B12 levels. Nat Genet 2008."},
                    {"pmid": "28814397", "citation": "Oussalah A et al. TCN2 rs1801198 and markers of one-carbon metabolism: meta-analysis. Am J Clin Nutr 2017."}],
        "note": "A serum B12 (or methylmalonic acid) measurement, not genotype, is the basis for B12 supplementation.", "former": "methylcobalamin 1000 mcg"},
    "tmprss6": {
        "genes": "TMPRSS6 (rs855791)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "Associated with iron status, erythrocyte volume and hemoglobin.",
        "sources": [{"pmid": "19820699", "citation": "Benyamin B et al. Common variants in TMPRSS6 are associated with iron status and erythrocyte volume. Nat Genet 2009."},
                    {"pmid": "19820698", "citation": "Chambers JC et al. GWAS identifies variants in TMPRSS6 associated with hemoglobin levels. Nat Genet 2009."}],
        "note": "Ferritin, not genotype, is the basis for an iron decision.", "former": "ferrous bisglycinate 18-25 mg"},
    "fads1": {
        "genes": "FADS1 (rs174547)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": ("The minor C allele of rs174547 is associated with lower delta-5 and delta-6 desaturase activity and lower arachidonic acid "
                        "(meta-analysis of 11 studies, 3,713 people); the FADS1-FADS2-FADS3 region is associated with plasma polyunsaturated fatty acids."),
        "sources": [{"pmid": "33331250", "citation": "Wang Y et al. Association between FADS1 rs174547 and levels of long-chain PUFA: a meta-analysis. Br J Nutr 2021."},
                    {"pmid": "19148276", "citation": "Tanaka T et al. GWAS of plasma polyunsaturated fatty acids in the InCHIANTI Study. PLoS Genet 2009."}],
        "note": "No trial shows that EPA/DHA dosed by FADS1 genotype improves an outcome.", "former": "EPA/DHA 1.5-2 g"},
    "shbg": {
        "genes": "SHBG (rs1799941)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "The A allele is associated with higher serum SHBG and lower free testosterone (obese young men).",
        "sources": [{"pmid": "31370189", "citation": "Castellano-Castillo D et al. Effects of SHBG rs1799941 on free testosterone. J Clin Med 2019."}],
        "note": "No trial shows that zinc chosen by SHBG genotype changes free testosterone.", "former": "zinc picolinate 15 mg"},
    "il6": {
        "genes": "IL6 -174G/C (rs1800795)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "The -174 polymorphism alters IL-6 transcription in vitro and plasma IL-6 levels.",
        "sources": [{"pmid": "9769329", "citation": "Fishman D et al. The effect of novel polymorphisms in the IL-6 gene on IL-6 transcription and plasma IL-6 levels. J Clin Invest 1998."}],
        "note": "No trial shows that curcumin chosen by IL6 genotype (or by a genetic CRP prediction) helps.", "former": "curcumin 500-1000 mg"},
    "glutathione": {
        "genes": "GSTP1 Ile105Val (rs1695), NRF2 -617C/A (rs6721961)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "GSTP1 105Val is associated with lower lung-tissue GST activity; NRF2 -617A with lower promoter activity and acute lung injury risk.",
        "sources": [{"pmid": "9498276", "citation": "Watson MA et al. Human GSTP1 polymorphisms: relationship to lung tissue enzyme activity. Carcinogenesis 1998."},
                    {"pmid": "17384144", "citation": "Marzec JM et al. Functional polymorphisms in NRF2 increase the risk of acute lung injury. FASEB J 2007."}],
        "note": "No trial shows that NAC chosen by GSTP1/NRF2 genotype helps.", "former": "N-acetyl cysteine 600-1200 mg"},
    "cyp1a2": {
        "genes": "CYP1A2 -163C>A (rs762551)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "The polymorphism changes CYP1A2 inducibility measured with caffeine.",
        "sources": [{"pmid": "10233211", "citation": "Sachse C et al. Functional significance of a C-->A polymorphism in intron 1 of CYP1A2 tested with caffeine. Br J Clin Pharmacol 1999."}],
        "note": "No trial shows that L-theanine paired by CYP1A2 genotype helps.", "former": "L-theanine 100-200 mg"},
    "actn3": {
        "genes": "ACTN3 R577X (rs1815739)", "evidence_tier": EV_ASSOCIATION, "genotype_guided_trial": None,
        "association": "Associated with elite athletic (sprint/power) performance.",
        "sources": [{"pmid": "12879365", "citation": "Yang N et al. ACTN3 genotype is associated with human elite athletic performance. Am J Hum Genet 2003."}],
        "note": "No trial shows that creatine response depends on ACTN3 genotype.", "former": "creatine 3-5 g ('recommended' for R carriers)"},
}


# ── Genotype-selected products (restored 2026-10-10, project decision) ──────────────────────────────────────────
#
# WHY PRODUCTS ARE BACK. On 2026-10-09 every single-SNP rule became a note with no product, dose or cost, so a normal
# genome (and normal labs) printed "0 items (~$0/mo)". The author rejected that output ("it used to read 118/m now nothing
# renders"), as he rejected the empty economic headline on 2026-09-24: every finding is shown and priced, and whatever has
# no source is labeled as such. So each rule that fires gives its product again, at the catalog dose and price it had
# before fc99d1f, and the card carries STRUCTURAL labels (test-enforced, never copy-only): basis="genotype_association",
# evidence_tier from RULE_EVIDENCE, basis_label, dose_basis, cost_basis. The evidence statement and its sources stay on
# the card; the reasoning no longer claims a benefit that no trial measured.
#
# Two corrections to the old catalog are kept on purpose: the VDR FokI genotype no longer raises the vitamin D dose
# (VDR has no genome-wide association with 25(OH)D), and magnesium is capped at the 350 mg/day upper limit for
# SUPPLEMENTAL magnesium (NASEM 1997; the old 300-400 mg range crossed it). MTHFR still gives no product (ACMG).

BASIS_GENOTYPE = "genotype_association"
BASIS_LAB = "measured_lab"

GENOTYPE_BASIS_LABEL = "Genotype association only: no genotype-guided supplement trial"
LAB_BASIS_LABEL = "Measured deficiency in your bloodwork, at a cited guideline's dose"
LAB_COMPUTED_BASIS_LABEL = "Measured deficiency in your bloodwork; dose computed from your level and BMI"
NONCARRIER_BASIS_LABEL = "Studied variant NOT carried: catalog default product, no genotype basis and no genotype-guided trial"

# BASELINE OFFERS (D9b, 2026-11-24). A rule that suggests its product to nearly everyone does not tell people apart, however it is
# worded: creatine is suggested for every ACTN3 genotype that reads, vitamin D for anyone with a CYP2R1, GC or VDR result, and
# B12 and curcumin on an allele most people carry. Measured on 2,590 unrelated public 1000 Genomes founders
# (`docs/evidence/SUPPLEMENT-RULE-FIRING-RATES.json`, built by `tools/benchmark/validate_supplement_rules.py`): creatine 100%,
# vitamin D 100%, curcumin 95%, B12 93%; the other rules 18% to 69%. The coordinator ruled, on the project's delegation, that such a
# rule stays but must not look genotype-driven: its card says so, beside its evidence tier, and `NONCARRIER_BASIS_LABEL` is
# unchanged. THE THRESHOLD is 80%: a rule that fires for more than four people in five is a baseline offer. The rule set below is
# derived from the committed table, and a test fails when the two disagree, so the label follows the measured rate.
BASELINE_OFFER_THRESHOLD = 0.80
BASELINE_OFFER_RULES = frozenset({"b12", "creatine", "curcumin", "vitamin_d"})
BASELINE_OFFER_LABEL = "Baseline offer: suggested to nearly everyone, not specific to your genotype"
CATALOG_DOSE_BASIS = "GenomeLens catalog dose (as before 2026-10-09); not set by a genotype-guided trial"
CATALOG_COST_BASIS = "GenomeLens catalog retail estimate (default assumption, not sourced)"

#: product_id -> the catalog entry. Name, dose, timing, form, cost and interaction text are the pre-fc99d1f catalog's.
PRODUCTS: dict[str, dict] = {
    "vitamin_d3_k2": {
        "name": "Vitamin D3 + K2 (MK-7)", "family": "vitamin_d", "category": CATEGORY_VITAMIN,
        # IOM 2011 (Ross, PMID 21118827): levels above 50 ng/mL (125 nmol/L) should raise concern -- no product at or above it
        "requires_below": {"marker": "vitamin_d", "value": 50.0, "unit": "ng/mL",
                           "basis": "IOM 2011: 25(OH)D above 50 ng/mL should raise concern about harm (PMID 21118827)",
                           "unit_note": "Check the unit: a 25(OH)D reported in nmol/L must be divided by 2.5 (75 nmol/L = 30 ng/mL), or labeled \"vitamin_d (nmol/L)\" in the bloodwork file, or it is read as ng/mL."},
        "timing": "With fattiest meal of the day", "timing_slot": "with_largest_meal",
        "form": "Cholecalciferol (D3) with menaquinone-7", "monthly_cost_usd": 12,
        # the old "avoid high-dose D without K2 (calcium routing)" had no source: K2 changes neither the vitamin D dose nor its upper limit
        "interactions": "Vitamin K2 can blunt warfarin: do not take it with warfarin without the prescriber. Stay at or below "
                        "4,000 IU/day of vitamin D from all sources (the adult upper limit)."},
    "methylcobalamin_b12": {
        # "avoid cyanocobalamin" dropped: the coenzyme forms are not superior to cyanocobalamin (Obeid 2015, PMID 25820384)
        "name": "Methylcobalamin B12", "family": "b12", "category": CATEGORY_METHYL, "dose": "1000 mcg sublingual",
        "timing": "Morning", "timing_slot": "morning", "form": "Methylcobalamin or cyanocobalamin (neither form is superior)", "monthly_cost_usd": 10,
        "interactions": "Vegans and PPI/metformin users need higher doses; recheck serum B12 yearly.",
        "nutrients": [{"nutrient": "vitamin_b12", "unit": "mcg", "low": 1000, "high": 1000}]},
    "iron_bisglycinate": {
        "name": "Gentle Iron (bisglycinate)", "family": "iron", "category": CATEGORY_VITAMIN, "dose": "18-25 mg elemental",
        # "with vitamin C" dropped: the BSG 2021 iron-deficiency guideline (PMID 34497146) does not recommend adding vitamin C to oral iron
        "timing": "Empty stomach, away from coffee/tea", "timing_slot": "empty_stomach_morning",
        "form": "Ferrous bisglycinate (lower GI side-effects)", "monthly_cost_usd": 8,
        "interactions": "Calcium, magnesium, zinc compete for absorption — separate by 2h. Only supplement if ferritin is below 50 ng/mL: test first.",
        # the catalog's own rule (pre-fc99d1f text: "Only supplement if ferritin <50 ng/mL"): a measured ferritin at or above it removes the product
        "requires_below": {"marker": "ferritin", "value": 50.0, "unit": "ng/mL", "value_male": 30.0,
                           "basis": ("GenomeLens catalog rule (pre-fc99d1f): iron only if ferritin is below 50 ng/mL; for a man, below 30 (the deficiency "
                                     "threshold): men rarely need iron supplements and iron overload is the larger risk. Not a guideline threshold.")},
        "nutrients": [{"nutrient": "iron", "unit": "mg", "low": 18, "high": 25}]},
    "epa_dha": {
        "name": "EPA/DHA (fish or algal oil)", "family": "omega3", "category": CATEGORY_INFLAM,
        "timing": "With largest meal", "timing_slot": "with_largest_meal",
        "form": "Triglyceride-form fish oil or algal oil (vegetarian)", "monthly_cost_usd": 22,
        "interactions": "Mild anticoagulant; check with physician if on warfarin/DOACs."},
    "zinc_picolinate": {
        "name": "Zinc Picolinate", "family": "zinc", "category": CATEGORY_HORMONE, "dose": "15 mg",
        "timing": "Evening with food", "timing_slot": "evening", "form": "Picolinate or bisglycinate", "monthly_cost_usd": 7,
        "interactions": "Long-term high zinc depletes copper — keep dose ≤25 mg/day.",
        "nutrients": [{"nutrient": "zinc", "unit": "mg", "low": 15, "high": 15}]},
    "curcumin": {
        "name": "Curcumin (with piperine or phytosome)", "family": "curcumin", "category": CATEGORY_INFLAM,
        "dose": "500-1000 mg curcuminoids", "timing": "With meals 1-2× daily", "timing_slot": "with_largest_meal",
        "form": "Meriva / Longvida / BCM-95 or curcumin + 5-10 mg piperine", "monthly_cost_usd": 20,
        "interactions": "Mild antiplatelet; pause 1 week pre-surgery; can interact with tacrolimus. Turmeric/curcumin products "
                        "have been linked to rare liver injury: stop if you notice dark urine or yellowing.",
        "nutrients": [{"nutrient": "curcuminoids", "unit": "mg", "low": 500, "high": 1000}]},
    "nac": {
        "name": "N-Acetyl Cysteine (NAC)", "family": "nac", "category": CATEGORY_DETOX, "dose": "600-1200 mg",
        "timing": "Empty stomach 1-2× daily", "timing_slot": "empty_stomach_morning", "form": "NAC capsule", "monthly_cost_usd": 15,
        # the old text said NAC "can blunt nitroglycerin response"; it is the reverse (Horowitz 1988 PMID 3127076; Ardissino 1997 PMID 9120179)
        "interactions": "Smells of sulfur. NAC strengthens nitroglycerin's effect (low blood pressure, severe headache): do not combine "
                        "them without the prescriber.",
        "nutrients": [{"nutrient": "nac", "unit": "mg", "low": 600, "high": 1200}]},
    "l_theanine": {
        "name": "L-Theanine", "family": "theanine", "category": CATEGORY_NEURO, "dose": "100-200 mg with caffeine",
        "timing": "Paired with morning coffee", "timing_slot": "morning", "form": "Suntheanine or generic L-theanine",
        "monthly_cost_usd": 9, "interactions": "Generally well tolerated; mildly hypotensive in large doses.",
        "nutrients": [{"nutrient": "l_theanine", "unit": "mg", "low": 100, "high": 200}]},
    "creatine": {
        "name": "Creatine Monohydrate", "family": "creatine", "category": CATEGORY_FITNESS, "dose": "3-5 g daily",
        "timing": "Any time, consistency > timing", "timing_slot": "any", "form": "Micronized monohydrate (skip exotic forms)",
        "monthly_cost_usd": 8, "interactions": "Very safe; transient water-weight gain; hydrate well. Creatine raises serum creatinine, which "
                                               "can make a kidney test (eGFR) look worse: tell the clinician before blood tests.",
        "nutrients": [{"nutrient": "creatine", "unit": "g", "low": 3, "high": 5}]},
    "magnesium_glycinate": {
        "name": "Magnesium Glycinate", "family": "magnesium", "category": CATEGORY_NEURO, "dose": "300-350 mg elemental",
        "timing": "Evening (calming)", "timing_slot": "bedtime", "form": "Glycinate or threonate", "monthly_cost_usd": 14,
        # the old "methyl-donors drive anxiety in slow-COMT carriers" had no source and is dropped
        "interactions": "Separate from tetracycline/quinolone antibiotics, levothyroxine and bisphosphonates. Do not take magnesium "
                        "supplements with kidney failure (it can accumulate).",
        "dose_basis": "GenomeLens catalog dose capped at the 350 mg/day upper limit for supplemental magnesium (NASEM 1997)",
        "nutrients": [{"nutrient": "magnesium_supplemental", "unit": "mg", "low": 300, "high": 350}]},
    "sam_e": {
        "name": "SAM-e (optional)", "family": "sam_e", "category": CATEGORY_NEURO, "dose": "200-400 mg",
        "timing": "Morning, empty stomach", "timing_slot": "empty_stomach_morning", "form": "Enteric-coated S-adenosyl-methionine",
        "monthly_cost_usd": 28, "interactions": "Do not combine with SSRIs/MAOIs without physician.",
        "nutrients": [{"nutrient": "sam_e", "unit": "mg", "low": 200, "high": 400}]},
}

#: the laboratory test that confirms or rules out each genotype product's premise: (bloodwork marker id or None, test name)
_CONFIRMING_LAB = {
    "vitamin_d": ("vitamin_d", "25(OH)D"), "vdr": ("vitamin_d", "25(OH)D"), "b12": ("vitamin_b12", "serum B12 (with MMA if borderline)"),
    "tmprss6": ("ferritin", "ferritin"), "mthfr_c677t": (None, "none: ACMG advises against MTHFR testing"), "mthfr_a1298c": (None, "none: ACMG advises against MTHFR testing"),
    "comt": (None, "no validated test"), "fads1": ("omega3_index", "omega-3 index (not part of routine labs)"), "shbg": (None, "serum zinc is unreliable"),
    "il6": (None, "no validated test"), "glutathione": (None, "no validated test"), "cyp1a2": (None, "no test needed"), "actn3": (None, "no test needed"),
}


def _product(product_id: str, rule_id: str, tier: str, snps: list[str], genotype_reading: str, **over) -> dict:
    """A genotype-selected product card: the catalog entry, the genotype reading and the evidence labels (structural fields)."""
    p = {**PRODUCTS[product_id], **over}
    ev = RULE_EVIDENCE[rule_id]
    cites = "; ".join(f"{s['citation']} PMID {s['pmid']}" for s in ev["sources"])
    marker, test = _CONFIRMING_LAB.get(rule_id, (None, "no validated test"))
    return {
        "name": p["name"], "dose": p["dose"], "timing": p["timing"], "form": p["form"], "category": p["category"], "tier": tier,
        "reasoning": (f"{genotype_reading} {ev['association']} Evidence tier: {ev['evidence_tier'].replace('_', ' ')}; no "
                      f"genotype-guided supplement trial, so this product is shown at the GenomeLens catalog dose as a genotype "
                      f"suggestion, not a measured need. {ev['note']}"),
        "snps": [s for s in snps if s], "monthly_cost_usd": p["monthly_cost_usd"],
        "interactions": f"{p['interactions']} Sources: {cites}.",
        "rule_id": rule_id, "product_id": product_id, "family": p["family"], "basis": BASIS_GENOTYPE, "requires_below": p.get("requires_below"),
        "evidence_tier": ev["evidence_tier"], "genotype_guided_trial": ev["genotype_guided_trial"], "sources": ev["sources"],
        "decision": "genotype_suggested",
        "basis_label": GENOTYPE_BASIS_LABEL if p.get("variant_carried", True) else NONCARRIER_BASIS_LABEL,
        "dose_basis": p.get("dose_basis", CATALOG_DOSE_BASIS), "cost_basis": CATALOG_COST_BASIS,
        "nutrients": [dict(n) for n in p.get("nutrients", [])], "timing_slot": p["timing_slot"], "variant_carried": p.get("variant_carried", True),
        "lab_confirmation": {"marker": marker, "test": test, "state": "not_measured" if marker else "no_test",
                             "text": (f"Confirm with {test}." if marker else f"Confirming test: {test}.")},
    }


def _note(rule_id: str, name: str, category: str, snps: list[str], genotype_reading: str) -> dict:
    """An informational genotype card: what the genotype is associated with, its evidence tier and source, and no product."""
    ev = RULE_EVIDENCE[rule_id]
    cites = "; ".join(f"{s['citation']} PMID {s['pmid']}" for s in ev["sources"])
    return {
        "name": name, "dose": "—", "timing": "—", "form": "—", "category": category, "tier": TIER_INFORMATIONAL,
        "reasoning": (f"{genotype_reading} {ev['association']} Evidence tier: {ev['evidence_tier'].replace('_', ' ')}; no "
                      f"genotype-guided supplement trial, so no product or dose is recommended from this genotype. {ev['note']}"),
        "snps": snps, "monthly_cost_usd": 0, "interactions": f"Sources: {cites}.",
        "rule_id": rule_id, "evidence_tier": ev["evidence_tier"], "genotype_guided_trial": ev["genotype_guided_trial"],
        "sources": ev["sources"], "decision": "informational", "former_recommendation": ev["former"],
    }


# ── Methylation / B-vitamin rules ────────────────────────────────────────────

def _rule_mthfr(snps_df) -> list[dict]:
    """No supplement is recommended on an MTHFR genotype (audit round 9, P7).

    This rule told a 677T heterozygote -- about 47% of people -- to swap
    folic-acid multivitamins for 5-MTHF, and a homozygote to avoid folic acid. The ACMG practice guideline advises against MTHFR
    polymorphism testing (Hickey 2013, PMID 23288205); B-vitamin homocysteine
    lowering did not prevent vascular events; and folic acid is the form with
    the neural-tube-defect evidence, recommended at 0.4-0.8 mg daily for anyone
    who could become pregnant regardless of genotype (USPSTF 2023, PMID
    37526713). The genotype is still reported by the wellness panel with that
    guidance; it no longer generates a product recommendation. Its evidence
    tier is recorded in RULE_EVIDENCE["mthfr_c677t"].
    """
    return []


def _rule_mthfr_a1298c(snps_df) -> list[dict]:
    """No supplement on MTHFR A1298C either; see `_rule_mthfr`. Its effect on
    enzyme activity is smaller than C677T's and has no established clinical
    consequence on its own."""
    return []


def _rule_comt(snps_df) -> list[dict]:
    # COMT Val158Met (rs4680) — G→A; risk = A (Met, slow) on + strand or T on − strand.
    met_dose = _risk_dose(snps_df, "rs4680", "A", "G")
    gt = _gt(snps_df, "rs4680")
    if met_dose is None or gt is None or met_dose == 1:
        return []
    label = "Met/Met" if met_dose == 2 else "Val/Val"
    snps = [f"rs4680 (COMT Val158Met) {gt} — {label}"]
    if met_dose == 2:
        return [_product("magnesium_glycinate", "comt", TIER_ESSENTIAL, snps, "COMT Met/Met (slower catecholamine clearance).")]
    return [_product("sam_e", "comt", TIER_OPTIONAL, snps, "COMT Val/Val (faster catecholamine clearance).")]


# ── Vitamin metabolism rules ────────────────────────────────────────────────

def _rule_vitamin_d(snps_df, wellness, phewas) -> list[dict]:
    cyp2r1 = _dose(snps_df, "rs10741657", "G")
    gc = _dose(snps_df, "rs2282679", "G")   # plus G = low-25(OH)D allele
    vdr_taq = _gt(snps_df, "rs731236")
    vdr_fok = _gt(snps_df, "rs2228570")
    out = []
    snps_used: list[str] = []
    if cyp2r1 is not None:
        snps_used.append(f"rs10741657 (CYP2R1) dose {cyp2r1}")
    if gc is not None:
        snps_used.append(f"rs2282679 (GC/VDBP) dose {gc}")
    vdr = [s for s in (f"rs2228570 (VDR FokI) {vdr_fok}" if vdr_fok else "",
                       f"rs731236 (VDR TaqI) {vdr_taq}" if vdr_taq else "") if s]
    if snps_used or vdr:
        n = (cyp2r1 or 0) + (gc or 0)
        # the pre-fc99d1f dose ladder on the CYP2R1 + GC low-25(OH)D allele count (VDR FokI no longer escalates it)
        if n >= 3:
            dose, tier, iu = "4000 IU", TIER_ESSENTIAL, (4000, 4000)
        elif n >= 2:
            dose, tier, iu = "2000-3000 IU", TIER_RECOMMENDED, (2000, 3000)
        elif n >= 1:
            dose, tier, iu = "1000-2000 IU", TIER_RECOMMENDED, (1000, 2000)
        else:
            dose, tier, iu = "1000 IU", TIER_OPTIONAL, (1000, 1000)
        reading = (f"{n} low-25(OH)D allele(s) across the CYP2R1/GC loci read." if snps_used
                   else "The CYP2R1/GC loci were not read; standard maintenance dose.")
        extra = ({"dose_basis": CATALOG_DOSE_BASIS + "; 4,000 IU is the adult upper limit for TOTAL vitamin D intake, food included: take no "
                                                     "other vitamin D (multivitamin, fortified drinks) with it"} if iu[1] >= 4000 else {})
        out.append(_product("vitamin_d3_k2", "vitamin_d", tier, snps_used + vdr, reading, variant_carried=n >= 1, **extra,
                            dose=f"{dose} D3 / 100-200 mcg K2",
                            nutrients=[{"nutrient": "vitamin_d", "unit": "IU", "low": iu[0], "high": iu[1]},
                                       {"nutrient": "vitamin_k2", "unit": "mcg", "low": 100, "high": 200}]))
    if vdr:
        out.append(_note("vdr", "VDR FokI/TaqI: genotype note", CATEGORY_VITAMIN, vdr,
                         "VDR genotype read. It does not change the vitamin D product above."))
    return out


def _rule_b12(snps_df) -> list[dict]:
    # FUT2 rs602662 (plus strand G/A; c.772G>A p.Gly258Ser). Hazra 2008 Table 1: Ser/Ser (A/A) had the HIGHEST plasma B12 (488 pg/mL),
    # Gly carriers about 413 -- the G allele marks lower B12. The pre-fc99d1f rule fired on "A"; corrected 2026-10-10 (hostile review F8).
    fut2 = _gt(snps_df, "rs602662")
    tcn2 = _gt(snps_df, "rs1801198")
    fut2_g = _dose(snps_df, "rs602662", "G")
    tcn2_g = _dose(snps_df, "rs1801198", "G")
    needs = []
    if fut2 and fut2_g:
        needs.append(f"rs602662 (FUT2) {fut2} — {fut2_g} copy/copies of the G (Gly258) allele")
    if tcn2 and tcn2_g:
        needs.append(f"rs1801198 (TCN2) {tcn2}")
    if not needs:
        return []
    return [_product("methylcobalamin_b12", "b12", TIER_RECOMMENDED, needs,
                     "A FUT2 and/or TCN2 allele associated with lower B12 markers is carried.")]


def _rule_iron(snps_df, carrier) -> list[dict]:
    """TMPRSS6 genotype note. Iron AVOIDANCE is no longer decided here: the old rule told every HFE carrier, H63D included,
    to avoid iron. That is now the whole-gene HFE reading in `supplement_safety` (C282Y homozygosity, AASLD 2011)."""
    tmprss6 = _dose(snps_df, "rs855791", "A")
    if tmprss6 is None or tmprss6 < 1:
        return []
    return [_product("iron_bisglycinate", "tmprss6", TIER_OPTIONAL, [f"rs855791 (TMPRSS6) dose {tmprss6}"],
                     f"{tmprss6} copy/copies of the allele associated with lower iron markers.")]


def _rule_omega3(snps_df) -> list[dict]:
    # FADS1 rs174547 (plus strand T/C; GRCh38 reference T). The MINOR C allele carries the lower delta-5/delta-6 desaturase
    # activity (Wang 2021 meta-analysis, PMID 33331250). The pre-fc99d1f rule counted T -- the major, efficient allele -- and so
    # gave 2 g "essential" to TT and nothing to CC; corrected 2026-10-10 (hostile review F7). Effect = C (+) / G (−).
    c_dose = _risk_dose(snps_df, "rs174547", "C", "T")
    gt = _gt(snps_df, "rs174547")
    if c_dose is None or gt is None or c_dose < 1:
        return []
    g = 2.0 if c_dose == 2 else 1.5
    return [_product("epa_dha", "fads1", TIER_ESSENTIAL if c_dose == 2 else TIER_RECOMMENDED,
                     [f"rs174547 (FADS1) {gt} — C-allele dose {c_dose}"], f"{c_dose} C allele(s) (lower desaturase activity).",
                     dose=f"{g:g} g EPA+DHA", nutrients=[{"nutrient": "epa_dha", "unit": "g", "low": g, "high": g}])]


# ── Hormones / inflammation rules ───────────────────────────────────────────

def _rule_zinc_dhea(snps_df) -> list[dict]:
    shbg = _gt(snps_df, "rs1799941")
    if not (shbg and shbg.count("A") >= 1):
        return []
    return [_product("zinc_picolinate", "shbg", TIER_OPTIONAL, [f"rs1799941 (SHBG) {shbg}"], "An A allele is carried.")]


def _rule_curcumin(snps_df, phewas) -> list[dict]:
    # IL6 -174 G/G (rs1800795 CC on - strand reported as GG). A genetic CRP *prediction* no longer triggers anything.
    il6 = _gt(snps_df, "rs1800795")
    if not (il6 and "G" in il6):
        return []
    return [_product("curcumin", "il6", TIER_RECOMMENDED, [f"rs1800795 (IL6) {il6}"], "A -174G allele is carried.")]


def _rule_glutathione(snps_df, tier1) -> list[dict]:
    gstp = _gt(snps_df, "rs1695")
    nrf2 = _gt(snps_df, "rs6721961")
    if not (gstp and "G" in gstp) and not (nrf2 and "T" in nrf2):
        return []
    snps = [s for s in (f"rs1695 (GSTP1) {gstp}" if gstp else "", f"rs6721961 (NRF2) {nrf2}" if nrf2 else "") if s]
    return [_product("nac", "glutathione", TIER_RECOMMENDED, snps, "A GSTP1 105Val or NRF2 -617A allele is carried.")]


# ── Drug-metabolism awareness ───────────────────────────────────────────────

def _rule_caffeine(snps_df) -> list[dict]:
    # CYP1A2 rs762551 — *1F (C) reduces inducibility → slow metabolizer.
    # Risk = C (+) / G (−); ancestral = A (+) / T (−).
    c_dose = _risk_dose(snps_df, "rs762551", "C", "A")
    gt = _gt(snps_df, "rs762551")
    if c_dose is None or gt is None or c_dose == 0:
        return []
    return [_product("l_theanine", "cyp1a2", TIER_OPTIONAL, [f"rs762551 (CYP1A2) {gt}"], f"{c_dose} C allele(s) (slower caffeine clearance).")]


def _rule_creatine(snps_df, wellness) -> list[dict]:
    # ACTN3 R577X (rs1815739) — C (+) / G (−) is R-allele (power); T (+) / A (−) is X.
    r_dose = _risk_dose(snps_df, "rs1815739", "C", "T")
    actn3 = _gt(snps_df, "rs1815739")
    if r_dose is None or actn3 is None:
        return []
    return [_product("creatine", "actn3", TIER_RECOMMENDED if r_dose >= 1 else TIER_OPTIONAL, [f"rs1815739 (ACTN3) {actn3}"],
                     f"{r_dose} R allele(s).", variant_carried=r_dose >= 1)]


# ── Interlocks: a safety block removes a product, it does not just add a card ──

#: product family → name/text markers. A positive-tier entry whose name matches a blocked family is removed; advice text in a
#: kept entry that would steer toward it ("take with vitamin C") is replaced.
_FAMILY_MARKERS = {
    "vitamin_d": ("vitamin d", "cholecalciferol", "d3"),
    "calcium": ("calcium",),
    "iron": ("iron", "ferrous", "ferric"),
    "b12": ("b12", "cobalamin"),
    "zinc": ("zinc",),
    "vitamin_c_supplement": ("vitamin c", "ascorb"),
    "vitamin_c_gram_dose": ("vitamin c", "ascorb"),
}


def _families(rec: dict) -> set[str]:
    """Product families a card belongs to: its declared `family` plus every family its name marks (a name match is kept so a
    card without the field, or a combination product such as "Vitamin D3 + K2", is still caught by a block)."""
    name = (rec.get("name") or "").lower()
    fams = {f for f, marks in _FAMILY_MARKERS.items() if any(m in name for m in marks)}
    if rec.get("family"):
        fams.add(rec["family"])
    return fams


_BLOCK_TEXT = {
    "vitamin_d": "CYP24A1 safety result above: do not take vitamin D supplements.",
    "iron": "HFE safety result above: do not take iron supplements.",
    "calcium": "Safety result above: do not take calcium supplements.",
    "vitamin_c_supplement": "HFE safety result above: do not take vitamin C supplements.",
    "vitamin_c_gram_dose": "G6PD safety result above: do not take gram-dose vitamin C.",
}


def as_withheld_note(r: dict, why: str) -> dict:
    """A genotype product that a safety result blocks (or a gate withholds) is not dropped silently: it becomes a note, with
    the dose and the cost removed, that keeps its genotype reading, its evidence label and the reason it is withheld."""
    return {**r, "tier": TIER_INFORMATIONAL, "dose": "—", "timing": "—", "form": "—", "monthly_cost_usd": 0, "nutrients": [],
            "decision": "withheld_by_safety", "withheld_product": r.get("name"), "name": f"{r.get('name')}: withheld",
            "reasoning": f"{r.get('reasoning', '')} {why}".strip()}


def apply_safety_blocks(recs: list[dict], blocks: list[str], safety: dict | None = None) -> tuple[list[dict], list[dict]]:
    """(kept, removed). Removes every POSITIVE-tier product a block covers and strips steering text from the rest."""
    blocked = set(blocks or ())
    if not blocked:
        return recs, []
    kept, removed = [], []
    for r in recs:
        if r.get("tier") in POSITIVE_TIERS and _families(r) & blocked:
            removed.append({**r, "removed_by": sorted(_families(r) & blocked)})
            continue
        if r.get("tier") in POSITIVE_TIERS and blocked & {"vitamin_c_supplement", "vitamin_c_gram_dose"} \
                and "vitamin c" in (r.get("timing") or "").lower():
            # a kept product must not steer toward a blocked product ("take with vitamin C")
            r = {**r, "timing": "Empty stomach, away from coffee/tea (no vitamin C supplement: see the safety result above)"}
        if not r.get("safety_layer"):
            if r.get("rule_id") in ("vitamin_d", "vdr") and "vitamin_d" in blocked:
                r = {**r, "reasoning": r["reasoning"] + " CYP24A1 safety result above: do not take vitamin D supplements."}
            if r.get("rule_id") == "tmprss6" and "iron" in blocked:
                r = {**r, "reasoning": r["reasoning"] + " HFE safety result above: do not take iron supplements."}
        kept.append(r)
    return kept, removed


# ── Lab-driven recommendations (a MEASURED deficiency) and genotype suggestions ──────────────────────────────────────────────
#
# A lab card exists because a laboratory value in the user's own bloodwork file is below a published deficiency threshold. The measurement, not a genotype, is its basis;
# the whole-gene layer can only BLOCK it (CYP24A1 for vitamin D, HFE for iron). Doses are the ranges a cited guideline gives for the general adult (vitamin D is computed from the measured level and BMI instead when body size is known); a measured deficiency
# is repleted at a clinician's dose, which the card says. Each rule skips a marker whose unit it does not recognize. The monthly cost is the catalog estimate for the same
# product family, labeled as a default assumption. A lab card REPLACES the genotype product of its family (a measurement outranks an association), and a measured
# toxic-high value (`above`) removes that family's products and adds an AVOID card.

LAB_RULES: dict[str, dict] = {
    "vitamin_d": {
        "marker": "vitamin_d", "unit": "ng/mL", "below": 20.0, "name": "Vitamin D3 (cholecalciferol) for a measured low 25(OH)D", "tier": TIER_RECOMMENDED,
        "dose": "1,500-2,000 IU (37.5-50 mcg) daily", "timing": "with a meal containing fat", "form": "cholecalciferol (D3)", "category": CATEGORY_VITAMIN, "block": "vitamin_d",
        "family": "vitamin_d", "product_id": "lab_vitamin_d3", "monthly_cost_usd": 12, "timing_slot": "with_largest_meal",
        # the dose is computed from the measured level and BMI (wellness/vitamin_d_dosing.py); the fixed fields here are the fallback
        "dosing": "vitamin_d",
        "nutrients": [{"nutrient": "vitamin_d", "unit": "IU", "low": 1500, "high": 2000}],
        "above": 100.0, "above_name": "AVOID vitamin D supplements: measured 25(OH)D above 100 ng/mL",
        "above_why": ("The Endocrine Society treats 100 ng/mL as the upper limit of the safe range; supplementing above it risks hypercalcemia. Stop vitamin D and ask a clinician to recheck calcium and 25(OH)D. "
                      "Check the unit: a 25(OH)D reported in nmol/L must be divided by 2.5 (75 nmol/L = 30 ng/mL), or labeled \"vitamin_d (nmol/L)\" in the bloodwork file, or it is read as ng/mL."),
        "basis": "25(OH)D below 20 ng/mL is deficiency by the Endocrine Society and inadequate for bone health by the Institute of Medicine.",
        "dose_note": ("Endocrine Society 2011 gives 1,500-2,000 IU/day for maintenance and higher repletion regimens (for example 6,000 IU/day, or 50,000 IU weekly for 8 weeks) that a clinician "
                      "chooses; the Institute of Medicine's upper limit is 4,000 IU/day. Re-measure after about 3 months."),
        "caveat": "The 2024 Endocrine Society guideline advises against routine testing in healthy adults; this applies only because a level was measured and is low.",
        "sources": [{"pmid": "21646368", "citation": "Holick MF et al. Endocrine Society guideline on vitamin D deficiency. J Clin Endocrinol Metab 2011."},
                    {"pmid": "21118827", "citation": "Ross AC et al. The 2011 IOM report on dietary reference intakes for calcium and vitamin D. J Clin Endocrinol Metab 2011."},
                    {"pmid": "38828931", "citation": "Demay MB et al. Vitamin D for the prevention of disease: Endocrine Society guideline. J Clin Endocrinol Metab 2024."}]},
    "vitamin_b12": {
        "marker": "vitamin_b12", "unit": "pg/mL", "below": 200.0, "name": "Vitamin B12 (oral) for a measured low B12", "tier": TIER_RECOMMENDED,
        "dose": "1,000 mcg daily by mouth", "timing": "any time", "form": "cyanocobalamin or methylcobalamin", "category": CATEGORY_METHYL, "block": "b12",
        "family": "b12", "product_id": "lab_b12_oral", "monthly_cost_usd": 10, "timing_slot": "morning",
        "nutrients": [{"nutrient": "vitamin_b12", "unit": "mcg", "low": 1000, "high": 1000}],
        "basis": "Serum B12 below about 200 pg/mL (148 pmol/L) is the usual deficiency threshold.",
        "dose_note": ("A Cochrane review found oral B12 at 1,000-2,000 mcg daily corrected low serum B12 about as well as injections. Find the cause (diet, absorption, pernicious anemia), "
                      "and have a clinician decide if there are nerve symptoms or anemia, which need injections and urgent care."),
        "caveat": "Do not treat folate deficiency without checking B12: folate can hide the anemia while the nerve damage progresses.",
        # 200 to 300 pg/mL inclusive: a measurement that cannot settle the question, so the card asks for the next test instead of a product
        "borderline": {
            "low": 200.0, "high": 300.0, "decision": "measure_before_product",
            "name": "Vitamin B12 in the 200-300 pg/mL band: measure methylmalonic acid (MMA) before any product",
            "dose": "none until methylmalonic acid (MMA) is measured",
            "why": ("A total serum B12 of 200 to 300 pg/mL does not settle whether tissue B12 is short. Ask for a serum methylmalonic acid (MMA) test, "
                    "which measures B12 activity more directly (AAFP 2017) and is the second-line test in the BSH 2014 guideline; a clinician then "
                    "decides on treatment. NICE NG239 (2024) calls 180 to 350 ng/L (the same unit as pg/mL) indeterminate and says to consider a "
                    "further MMA test when there are symptoms or signs (1.3.12). A B12 supplement taken before the blood draw can raise the "
                    "result, and the combined oral contraceptive can lower it (NICE 1.3.8). The 200-300 band is GenomeLens's choice; NICE's own band is wider."),
            "sources": [{"url": "https://www.nice.org.uk/guidance/ng239/chapter/Recommendations",
                         "citation": "NICE. Vitamin B12 deficiency in over 16s: diagnosis and management (NG239). 2024, Table 1 and recommendations 1.3.8, 1.3.12."},
                        {"pmid": "28925645", "citation": "Langan RC, Goodbred AJ. Vitamin B12 deficiency: recognition and management. Am Fam Physician 2017;96(6):384-9."},
                        {"pmid": "24942828", "citation": "Devalia V et al. BSH guidelines for cobalamin and folate disorders. Br J Hematol 2014."}]},
        "sources": [{"pmid": "23301732", "citation": "Stabler SP. Vitamin B12 deficiency. N Engl J Med 2013."},
                    {"pmid": "29543316", "citation": "Wang H et al. Oral versus intramuscular vitamin B12 for B12 deficiency. Cochrane Database Syst Rev 2018."},
                    {"pmid": "24942828", "citation": "Devalia V et al. BSH guidelines for cobalamin and folate disorders. Br J Hematol 2014."}]},
    "folate": {
        "marker": "folate", "unit": "ng/mL", "below": 3.0, "name": "Folate deficiency: clinician-directed folic acid", "tier": TIER_INDICATED,
        "dose": "set by a clinician", "timing": "—", "form": "folic acid", "category": CATEGORY_METHYL, "block": "folate", "family": "folate",
        "basis": "Serum folate below about 3 ng/mL is the usual deficiency threshold.",
        "dose_note": ("The BSH guideline treats measured deficiency with a prescribed course of folic acid after B12 deficiency has been excluded; 0.4-0.8 mg daily is the general intake for anyone "
                      "who could become pregnant (USPSTF), whatever the genotype."),
        "caveat": "Check B12 first.",
        "sources": [{"pmid": "24942828", "citation": "Devalia V et al. BSH guidelines for cobalamin and folate disorders. Br J Hematol 2014."},
                    {"pmid": "37526713", "citation": "USPSTF. Folic acid supplementation to prevent neural tube defects. JAMA 2023."}]},
    "ferritin": {
        "marker": "ferritin", "unit": "ng/mL", "below": 30.0, "name": "Low ferritin: find the cause before taking iron", "tier": TIER_INDICATED,
        "dose": "set by a clinician", "timing": "—", "form": "iron (only after evaluation)", "category": CATEGORY_VITAMIN, "block": "iron", "family": "iron",
        "above": "clinical_high", "above_name": "AVOID iron supplements: measured ferritin above the reference range",
        "above_why": "Ferritin above the reference range can mean iron overload (or inflammation). Do not take iron or iron-containing multivitamins until a clinician has checked transferrin saturation.",
        "basis": "Ferritin below 30 ng/mL indicates depleted iron stores.",
        "dose_note": ("In an adult man, or a woman who does not menstruate, iron deficiency needs its cause found (the AGA guideline recommends gastrointestinal evaluation) before iron is taken, "
                      "because iron can mask ongoing blood loss."),
        "caveat": "A whole-gene HFE result that blocks iron overrides this card.",
        # kept OUT of dose_note on purpose: a blocked card prints dose_note, and it must not show iron dosing to someone whose gene result blocks iron
        "clinician_note": {
            "text": ("Alternate-day dosing is one option a clinician may weigh. In a crossover absorption trial of 19 women with iron-deficiency anemia "
                     "(ferrous sulfate 100 or 200 mg, isotope-labeled), the fraction of iron absorbed was 40-50% higher on a dose given every other day "
                     "than on the next consecutive day. It measured absorption, not hemoglobin or ferritin recovery, and its authors say long-term trials "
                     "with clinical endpoints are still needed. It is a choice for a clinician, not a dose to start alone."),
            "sources": [{"pmid": "31413088", "citation": "Stoffel NU et al. Iron absorption from supplements is greater with alternate day than with consecutive day dosing in iron-deficient anemic women. Hematologica 2020;105(5):1232-9."}]},
        "sources": [{"pmid": "32810434", "citation": "Ko CW et al. AGA guideline on the gastrointestinal evaluation of iron deficiency anemia. Gastroenterology 2020."},
                    {"pmid": "25946282", "citation": "Camaschella C. Iron-deficiency anemia. N Engl J Med 2015."}]},
    "magnesium": {
        "marker": "magnesium", "unit": "mg/dL", "below": 1.7, "name": "Magnesium (oral) for a measured low serum magnesium", "tier": TIER_RECOMMENDED,
        "dose": "300-350 mg elemental daily", "timing": "evening, with food", "form": "magnesium glycinate or citrate", "category": CATEGORY_VITAMIN, "block": None,
        "family": "magnesium", "product_id": "lab_magnesium", "monthly_cost_usd": 14, "timing_slot": "bedtime",
        "above": "clinical_high", "above_name": "AVOID magnesium supplements: measured magnesium above the reference range",
        "above_why": "Serum magnesium above the reference range: do not take magnesium supplements (or magnesium antacids/laxatives); ask a clinician to check kidney function.",
        "prompt_below": 1.2, "prompt_name": "Magnesium below 1.2: check the unit, then get prompt care",
        "prompt_why": ("If this is mg/dL it is severely low and needs prompt medical care, not a supplement. If your report uses mmol/L, 0.7-1.0 "
                       "is NORMAL (1 mmol/L = 2.43 mg/dL): check the unit on the report and enter the value in mg/dL."),
        "nutrients": [{"nutrient": "magnesium_supplemental", "unit": "mg", "low": 300, "high": 350}],
        "basis": "Serum magnesium below 1.7 mg/dL is below the reference range (hypomagnesemia).",
        "dose_note": ("The adult upper limit for SUPPLEMENTAL magnesium is 350 mg/day (NASEM); diarrhea is the first sign of too much. Low magnesium has causes "
                      "(diuretics, proton-pump inhibitors, alcohol, gut losses) that a clinician should look for, and a level below 1.2 mg/dL needs prompt care."),
        "caveat": "Serum magnesium is a weak measure of body stores; a normal value does not exclude depletion. Do not take magnesium supplements with kidney failure.",
        "sources": [{"url": "https://ods.od.nih.gov/factsheets/Magnesium-HealthProfessional/", "citation": "NIH Office of Dietary Supplements. Magnesium: fact sheet for health professionals."},
                    {"url": "https://www.ncbi.nlm.nih.gov/books/NBK109825/", "citation": "Institute of Medicine. Dietary Reference Intakes for Calcium, Phosphorus, Magnesium, Vitamin D, and Fluoride. 1997."}]},
    "omega3_index": {
        "marker": "omega3_index", "unit": "%", "below": 4.0, "name": "EPA/DHA for a measured low omega-3 index", "tier": TIER_RECOMMENDED,
        "dose": "1 g EPA+DHA daily", "timing": "with the largest meal", "form": "fish oil or algal oil", "category": CATEGORY_INFLAM, "block": None,
        "family": "omega3", "product_id": "lab_epa_dha", "monthly_cost_usd": 22, "timing_slot": "with_largest_meal",
        "nutrients": [{"nutrient": "epa_dha", "unit": "g", "low": 1.0, "high": 1.0}],
        "basis": "An omega-3 index below 4% is the high-risk band its authors defined (8% or more is the low-risk band).",
        "dose_note": ("About 1 g/day of EPA+DHA raises a low index over 3-4 months; re-measure then. Large trials of fish oil in the general population (VITAL) "
                      "did not lower cardiovascular events, so this corrects a measured low level rather than promising an outcome."),
        "caveat": "Fish oil adds to the bleeding effect of anticoagulants and antiplatelet drugs.",
        "sources": [{"pmid": "15208005", "citation": "Harris WS, von Schacky C. The Omega-3 Index: a new risk factor for death from coronary heart disease? Prev Med 2004."},
                    {"pmid": "30415637", "citation": "Manson JE et al. Marine n-3 fatty acids and prevention of cardiovascular disease and cancer (VITAL). N Engl J Med 2019."}]},
}


def _lab_markers(bloodwork_result: Mapping[str, Any] | None) -> dict[str, dict]:
    out: dict[str, dict] = {}
    clinical = (bloodwork_result or {}).get("clinical") or {}
    if clinical.get("available"):                    # the clinical layer stands alone: it does not need the genotype-prediction comparison (status may be no_phewas)
        for sysrow in clinical.get("systems", []) or []:
            for m in sysrow.get("markers", []) or []:
                out[m.get("id")] = m
    return out


def _run_intelligence(positive, current_drugs, planned_drugs, pgx_result, sex, age, pregnant) -> dict:
    try:
        from wellness import supplement_intelligence as _intel
        return _intel.analyze_stack(positive, current_drugs=current_drugs, planned_drugs=planned_drugs, pgx_result=pgx_result,
                                    sex=sex, age=age, pregnant=pregnant)
    except ImportError:
        return {"status": "unavailable", "reason": "the stack-intelligence module is not installed"}
    except Exception as e:                       # the stack must render even if the analysis layer fails; the failure is named
        return {"status": "failed", "reason": f"{type(e).__name__}: {e}"}


def _cost_number(x: float) -> float | int:
    """A cost as an int when it is whole (the log and tiles print ~$118, not ~$118.0), else to the cent."""
    x = round(float(x or 0), 2)
    return int(x) if x == int(x) else x


def _cites(sources: list[dict]) -> str:
    return "; ".join(f"{x['citation']} " + (f"PMID {x['pmid']}" if x.get("pmid") else x.get("url", "")) for x in sources)


def _vitamin_d_reasoning(r: dict, name: str, val: float, plan: dict, shown: str | None = None) -> str:
    """The reasoning text of the vitamin D lab card: the measurement, then whether the dose was computed (the working is in
    `dose_summary` and `dose_computation`, printed on the card) or why the fixed range stands. `shown` is the measurement as
    printed, with the value the report gave when it was converted."""
    if shown is None:
        shown = f"{val:g} {r['unit']}"
    head = f"Measured {name} is {shown} (threshold {r['below']:g}). {r['basis']} "
    if plan["computed"]:
        body = ("The dose is computed from your measured level and BMI, not read from a table; the working is under 'How the dose was computed'. "
                "Re-measure after about 3 months. ")
    else:
        body = f"The dose is the fixed guideline range because {plan['reason']}. {r['dose_note']} "
    return head + body + r["caveat"]


def _apply_vitamin_d_plan(card: dict, plan: dict) -> None:
    """Put the computed dose (or the reason there is none) on the vitamin D lab card. `dose_basis` stays a string every renderer prints;
    `dose_computation` carries the same facts as data. A stated current dose already at the upper limit gives no product at all."""
    card["dose_summary"] = _vdd.summary_lines(plan)
    card["dose_basis_short"] = _vdd.short_basis_text(plan)
    if not plan["computed"]:
        card["dose_basis"] = _vdd.fixed_basis_text(plan["reason"])
        return
    if plan["dose_iu_per_day"] is None:
        card.update({"tier": TIER_INDICATED, "dose": "clinician-directed repletion", "monthly_cost_usd": 0, "safety_layer": True,
                     "decision": "clinician_directed", "dose_basis": _vdd.basis_text(plan), "basis_label": LAB_COMPUTED_BASIS_LABEL})
        for k in ("product_id", "cost_basis", "nutrients", "timing_slot"):
            card.pop(k, None)
        return
    iu = plan["dose_iu_per_day"]
    card.update({"dose": _vdd.dose_text(iu), "dose_basis": _vdd.basis_text(plan), "basis_label": LAB_COMPUTED_BASIS_LABEL,
                 "nutrients": [{"nutrient": "vitamin_d", "unit": "IU", "low": iu, "high": iu}]})
    if plan["capped"]:
        card["clinician_directed_remainder"] = True


def lab_driven(bloodwork_result: Mapping[str, Any] | None, blocks: list[str] | tuple = (), weight_kg: float | None = None,
               height_cm: float | None = None) -> tuple[list[dict], list[dict]]:
    """(lab cards, one status row per lab rule).

    A positive card exists only for a measured value below the rule's threshold in the rule's unit and not blocked by the gene layer; a
    value above the rule's toxic-high limit gives an AVOID card instead (state "high"). The lab block it implies is read by
    `build_supplement_stack` from the AVOID card's `lab_block`.

    A rule with a `borderline` band (vitamin B12) gives a "measure before a product" card inside the band. The vitamin D card is
    DOSED from the measured level and BMI (`weight_kg`/`height_cm`, or a BMI reported in the labs); without a BMI it keeps its fixed
    range and says why.

    UNITS. A marker's value is converted to the rule's unit by `wellness.lab_units`, and a unit that table does not know
    for the marker is "unit_not_recognised", never evaluated. The bloodwork layer records a value it refused for its unit
    (`clinical["unit_problems"]`), which is "unit_not_recognised" too, not "not_measured"; and a value it converted
    (`clinical["unit_conversions"]`) carries what the report said as `as_reported`, printed on the card."""
    markers = _lab_markers(bloodwork_result)
    clinical = (bloodwork_result or {}).get("clinical") or {}
    refused = {p.get("id"): p for p in clinical.get("unit_problems") or []}
    reported = {c.get("id"): c for c in clinical.get("unit_conversions") or []}
    cards, status = [], []
    for rid, r in LAB_RULES.items():
        m = markers.get(r["marker"])
        converted = None if m is None else _lab_units.convert(r["marker"], float(m["value"]), m.get("unit", ""), r["unit"])
        if converted is None:
            if m is None and r["marker"] not in refused:
                status.append({"rule": rid, "marker": r["marker"], "state": "not_measured"})
            else:
                unit = m.get("unit") if m is not None else refused[r["marker"]].get("unit")
                status.append({"rule": rid, "marker": r["marker"], "state": "unit_not_recognised", "unit": unit})
            continue
        val = converted
        as_reported = None
        if r["marker"] in reported:
            as_reported = {"value": reported[r["marker"]]["from_value"], "unit": reported[r["marker"]]["from_unit"]}
        elif _lab_units.normalize_unit(m.get("unit")) != _lab_units.normalize_unit(r["unit"]):
            as_reported = {"value": float(m["value"]), "unit": m.get("unit")}
        reported_note = f"reported as {as_reported['value']:g} {as_reported['unit']}" if as_reported else ""
        shown = f"{val:g} {r['unit']}" + (f" ({reported_note})" if reported_note else "")
        measured = {"value": val, "unit": r["unit"], **({"as_reported": as_reported} if as_reported else {})}
        low = val < r["below"]
        above = r.get("above")
        if above == "clinical_high":
            # the bloodwork page's own (sex-specific) grading decides "high", so the two pages never disagree
            above = m.get("clinical_high")
            high = bool(above is not None and not low and m.get("status") in ("high", "critical_high"))
        else:
            # at or above the limit, as the bloodwork page grades it (25(OH)D of exactly 100 is "Critical high" there)
            high = bool(above is not None and not low and val >= float(above))
        band = r.get("borderline")
        in_band = bool(band and not low and not high and band["low"] <= val <= band["high"])
        state = "low" if low else ("high" if high else ("borderline" if in_band else "not_deficient"))
        row = {"rule": rid, "marker": r["marker"], "state": state, "value": val, "unit": r["unit"], "threshold": r["below"]}
        if as_reported:
            row["as_reported"] = as_reported
        if above is not None:
            row["upper"] = float(above)
        if band:
            row["band"] = [band["low"], band["high"]]
        status.append(row)
        name = m.get("name", r["marker"])
        if high:
            cards.append({"name": r["above_name"], "dose": "—", "timing": "—", "form": "—", "category": r["category"], "tier": TIER_AVOID,
                          "reasoning": f"Measured {name} is {shown} (upper limit {float(above):g}). {r['above_why']}", "snps": [],
                          "monthly_cost_usd": 0, "interactions": f"Sources: {_cites(r['sources'])}.", "rule_id": f"lab_{rid}_high",
                          "family": r.get("family"), "lab_block": r.get("block") or r.get("family"), "basis": BASIS_LAB,
                          "evidence_tier": "measured_excess", "genotype_guided_trial": None, "sources": r["sources"],
                          "decision": "avoid_by_measurement", "measured": measured, "safety_layer": True})
            continue
        if in_band:
            cards.append({"name": band["name"], "dose": band["dose"], "timing": "—", "form": "—", "category": r["category"], "tier": TIER_INDICATED,
                          "reasoning": f"Measured {name} is {shown}. {band['why']}", "snps": [], "monthly_cost_usd": 0,
                          "interactions": f"Sources: {_cites(band['sources'])}.", "rule_id": f"lab_{rid}_borderline", "family": r.get("family"),
                          "basis": BASIS_LAB, "evidence_tier": "measured_borderline", "genotype_guided_trial": None, "sources": band["sources"],
                          "decision": band["decision"], "measured": measured, "safety_layer": True})
            continue
        if not low:
            continue
        if r.get("prompt_below") is not None and val < r["prompt_below"]:
            # severe, or a value in another unit: never a self-supplement product
            row["check_unit"] = True
            cards.append({"name": r["prompt_name"], "dose": "set by a clinician", "timing": "—", "form": "—", "category": r["category"],
                          "tier": TIER_INDICATED, "reasoning": f"Measured {name} is {val:g} (read as {r['unit']}{', ' + reported_note if reported_note else ''}). {r['prompt_why']}", "snps": [],
                          "monthly_cost_usd": 0, "interactions": f"Sources: {_cites(r['sources'])}.", "rule_id": f"lab_{rid}_prompt",
                          "family": r.get("family"), "basis": BASIS_LAB, "evidence_tier": "measured_deficiency", "genotype_guided_trial": None,
                          "sources": r["sources"], "decision": "clinician_directed", "measured": measured, "safety_layer": True})
            continue
        blocked = bool(r["block"] and r["block"] in set(blocks or ()))
        reasoning = (f"Measured {name} is {shown} (threshold {r['below']:g}). {r['basis']} {r['dose_note']} {r['caveat']}")
        if blocked:
            reasoning = f"Measured {name} is {shown}, but a whole-gene result above blocks this product; a clinician must decide. " + r["dose_note"]
        positive = r["tier"] in POSITIVE_TIERS and not blocked
        plan = None
        if r.get("dosing") == "vitamin_d":
            dctx = ((bloodwork_result or {}).get("clinical") or {}).get("dosing_context") or {}
            vdc = dctx.get("vitamin_d") or {}
            plan = _vdd.plan(val, _vdd.body_inputs(weight_kg, height_cm, dctx.get("reported_bmi")),
                             current_iu=vdc.get("current_dose_iu_per_day"), points=vdc.get("points"))
            if not blocked:
                reasoning = _vitamin_d_reasoning(r, name, val, plan, shown)
        elif r.get("clinician_note") and not blocked:
            reasoning += f" Clinician note: {r['clinician_note']['text']}"
        card = {"name": r["name"], "dose": "—" if blocked else r["dose"], "timing": r["timing"], "form": r["form"], "category": r["category"],
                "tier": TIER_CAUTION if blocked else r["tier"], "reasoning": reasoning, "snps": [],
                "monthly_cost_usd": r.get("monthly_cost_usd", 0) if positive else 0, "interactions": f"Sources: {_cites(r['sources'])}.",
                "rule_id": f"lab_{rid}", "family": r.get("family"), "basis": BASIS_LAB, "evidence_tier": "measured_deficiency",
                "genotype_guided_trial": None, "sources": r["sources"],
                "decision": "recommended_by_measurement" if not blocked else "blocked_by_gene_result", "measured": measured,
                # a positive lab card is a product (dose and cost shown); an indicated or blocked one is a safety-layer card
                "safety_layer": not positive}
        if r.get("clinician_note") and not blocked:
            card["clinician_note"] = dict(r["clinician_note"])
            card["sources"] = list(r["sources"]) + list(r["clinician_note"]["sources"])
        if positive:
            card.update({"product_id": r["product_id"], "basis_label": LAB_BASIS_LABEL,
                         "dose_basis": "Dose from the cited guideline for a measured deficiency (a clinician may choose a repletion regimen)",
                         "cost_basis": "GenomeLens catalog retail estimate for this product family (default assumption, not sourced)",
                         "nutrients": [dict(n) for n in r.get("nutrients", [])], "timing_slot": r.get("timing_slot", "any"),
                         "lab_confirmation": {"marker": r["marker"], "test": name, "state": "low",
                                              "text": f"Measured {val:g} {r['unit']}: below {r['below']:g}. Re-measure after about 3 months."}})
        if plan is not None:
            # the dosed vitamin D card carries its computation structurally (dose_basis string + dose_computation dict), whatever the outcome
            card["dose_computation"] = ({**plan, "computed": False, "reason": "a whole-gene result blocks vitamin D, so no dose is given"}
                                        if blocked else plan)
            if not blocked:
                _apply_vitamin_d_plan(card, plan)
        cards.append(card)
    return cards, status


def dosing_summary(result: dict | None) -> str:
    """One line for the run log about how the vitamin D lab card was dosed (states only: no body size, no values)."""
    for t in ("recommended", "essential", "optional", "indicated", "caution"):
        for c in ((result or {}).get("tiers") or {}).get(t, []):
            if c.get("rule_id") != "lab_vitamin_d" or not isinstance(c.get("dose_computation"), dict):
                continue
            dc = c["dose_computation"]
            if dc.get("computed"):
                line = "computed from the measured 25(OH)D and BMI (BMI from " + str((dc.get("bmi") or {}).get("source")) + ")"
                line += "; capped at the upper limit, the rest clinician-directed" if dc.get("capped") or dc.get("dose_iu_per_day") is None else ""
            else:
                line = "fixed range, not computed (" + str(dc.get("reason_code")) + ")"
            pr = dc.get("personal_response") or {}
            if pr.get("status") == "estimated":
                line += f"; personal estimate from {pr.get('n_points')} points shown"
            return line
    return ""


def reconcile_with_labs(recs: list[dict], lab_cards: list[dict], lab_status: list[dict], sex: str | None = None) -> tuple[list[dict], list[dict]]:
    """Fold the measurements into the genotype products. Returns (cards, superseded genotype products).

    - a positive or indicated lab card of the same family REPLACES the genotype product (the measurement outranks the association);
      the genotype reading is kept on the lab card;
    - a measured toxic-high value removes the family's genotype product (its AVOID card is in `lab_cards`);
    - a measured not-deficient value KEEPS the product, labeled, and moves it to "optional" (the premise was checked and not met);
    - no measurement leaves the product as it is, with "Confirm with <test>"."""
    by_marker = {st["marker"]: st for st in lab_status}
    lab_by_family: dict[str, dict] = {}
    for c in lab_cards:
        if c.get("family") and c.get("tier") in POSITIVE_TIERS + (TIER_INDICATED, TIER_AVOID):
            lab_by_family.setdefault(c["family"], c)
    out, superseded = [], []
    for r in recs:
        if r.get("basis") != BASIS_GENOTYPE or r.get("tier") not in POSITIVE_TIERS:
            out.append(r)
            continue
        lab = lab_by_family.get(r.get("family"))
        if lab is not None:
            superseded.append({**r, "superseded_by": lab["name"]})
            if lab.get("tier") != TIER_AVOID:
                lab["snps"] = list(dict.fromkeys(list(lab.get("snps") or []) + list(r.get("snps") or [])))
                lab["reasoning"] += f" Your genotype also selected {r['name']} for this; the measured value takes precedence."
            continue
        conf = dict(r.get("lab_confirmation") or {})
        st = by_marker.get(conf.get("marker")) if conf.get("marker") else None
        if st is not None:
            conf["state"] = st["state"]
            req = r.get("requires_below")
            lim = None
            if req:
                lim = req.get("value_male", req["value"]) if str(sex or "").lower() == "male" else req["value"]
            if (st["state"] == "not_deficient" and req and req.get("marker") == conf.get("marker")
                    and str(st.get("unit", "")).lower() == str(req.get("unit", "")).lower() and st["value"] >= lim):
                superseded.append({**r, "superseded_by": (f"measured {conf.get('test')} {st['value']:g} {st['unit']} (the product needs it below {lim:g})"
                                                          + (f". {req['unit_note']}" if req.get("unit_note") else "")),
                                   "stop_line_basis": req.get("basis", "")})
                continue
            if st["state"] == "not_deficient":
                conf["value"], conf["unit"] = st["value"], st["unit"]
                conf["text"] = (f"Measured {st['value']:g} {st['unit']}: not deficient (at or above {st['threshold']:g}), so this genotype "
                                "suggestion is probably not needed; it is kept as optional.")
                r = {**r, "tier": TIER_OPTIONAL if r["tier"] in POSITIVE_TIERS else r["tier"],
                     "reasoning": r["reasoning"] + " " + conf["text"]}
            elif st["state"] == "unit_not_recognised":
                conf["text"] = f"{conf.get('test')} was measured, but its unit ({st.get('unit')}) is not recognized, so it could not confirm this."
        r = {**r, "lab_confirmation": conf}
        out.append(r)
    return out, superseded


def _product_evidence() -> dict:
    """data/supplements/product_evidence.json (researched general-population evidence and sourced prices), or {} when absent."""
    import json
    from pathlib import Path
    path = Path(__file__).resolve().parent.parent / "data" / "supplements" / "product_evidence.json"
    try:
        return json.loads(path.read_text(encoding="utf-8")).get("products", {}) or {}
    except (OSError, ValueError, AttributeError):
        return {}


#: the evidence sentence for a vitamin D card whose dose was COMPUTED: the researched summary describes the fixed catalog dose
COMPUTED_DOSE_EVIDENCE_SUMMARY = (
    "Grade A is for treating a measured deficiency; here the DOSE is model-computed, not the guideline's. A 25(OH)D below 20 ng/mL is vitamin D deficiency in the Endocrine Society's deficiency guideline, which treats it with clinician-directed "
    "regimens (50,000 IU weekly or 6,000 IU daily for 8 weeks, then 1,500-2,000 IU a day). This card's dose is not the guideline's: it is computed "
    "from your measured level and BMI and capped at the 4,000 IU/day upper limit (see Dose basis). Large RCTs have not shown fewer fractures from "
    "correcting mild deficiency.")


def _price_at_dose(price: dict, iu: float) -> tuple[float, float, float] | None:
    """(median, low, high) monthly USD for buying the researched listings as WHOLE units of their own strength at `iu` IU/day, or None
    when a listing's strength or price cannot be read (the card then keeps the catalog-dose price and says so)."""
    import math
    import re
    vals = []
    for src in price.get("sources") or []:
        m = re.search(r"([\d,]+)\s*IU", str(src.get("per_unit", "")))
        n_units, cost = src.get("count"), src.get("price_usd")
        if not m or not isinstance(n_units, (int, float)) or not isinstance(cost, (int, float)) or n_units <= 0 or cost <= 0:
            return None
        unit_iu = float(m.group(1).replace(",", ""))
        if unit_iu <= 0:
            return None
        vals.append(cost / n_units * math.ceil(iu / unit_iu) * 30)
    if not vals:
        return None
    vals.sort()
    mid = len(vals) // 2
    med = vals[mid] if len(vals) % 2 else (vals[mid - 1] + vals[mid]) / 2
    return med, vals[0], vals[-1]


def _price_d3_only(card: dict, evidence: dict | None = None) -> dict | None:
    """The D3-only card that replaces D3 + K2 for someone on a vitamin K antagonist is priced as D3 itself (the researched lab_vitamin_d3
    listings bought as whole units at the card's top IU dose), not at the D3 + K2 price it was copied from; None keeps the copy's price."""
    ev_all = _product_evidence() if evidence is None else evidence
    price = (ev_all.get("lab_vitamin_d3") or {}).get("price") or {}
    iu = max([n.get("high") or 0 for n in card.get("nutrients") or [] if n.get("nutrient") == "vitamin_d"] or [0])
    at = _price_at_dose(price, iu) if iu and price.get("sourced") else None
    if at is None:
        return None
    return {"catalog_monthly_cost_usd": card.get("monthly_cost_usd"), "monthly_cost_usd": _cost_number(at[0]), "price_sources": price.get("sources", []),
            "cost_basis": (f"US retail median of {len(price.get('sources') or [])} D3-only listing(s), bought as whole units for {iu:,} IU/day, "
                           f"accessed {price.get('accessed', '2026-10-10')} (range ${at[1]:.2f}-${at[2]:.2f}/mo)")}


def attach_product_evidence(recs: list[dict], evidence: dict | None = None) -> list[dict]:
    """Add each product's general-population evidence grade and, where a researched retail price exists, replace the catalog
    estimate with it (cost_basis says which). Never changes a tier. A card with a COMPUTED dose gets the evidence sentence for that
    and a price for whole units at that dose, not the catalog-dose figures."""
    ev_all = _product_evidence() if evidence is None else evidence
    out = []
    for r in recs:
        ev = ev_all.get(r.get("product_id") or "") if r.get("tier") in POSITIVE_TIERS else None
        if not ev:
            out.append(r)
            continue
        r = dict(r)
        gp = ev.get("general_population_evidence") or {}
        dc = r.get("dose_computation") if isinstance(r.get("dose_computation"), dict) else {}
        computed_iu = dc.get("dose_iu_per_day") if dc.get("computed") else None
        if gp.get("grade"):
            r["general_population_evidence"] = {"grade": gp.get("grade"), "summary": COMPUTED_DOSE_EVIDENCE_SUMMARY if computed_iu else gp.get("summary", ""),
                                                "population": gp.get("population", ""), "sources": gp.get("sources", [])}
        price = ev.get("price") or {}
        med = price.get("monthly_usd_median")
        if computed_iu and price.get("sourced"):
            at_dose = _price_at_dose(price, computed_iu)
            if at_dose is not None:
                r["catalog_monthly_cost_usd"] = r.get("monthly_cost_usd")
                r["monthly_cost_usd"] = _cost_number(at_dose[0])
                r["cost_basis"] = (f"US retail median of {len(price.get('sources') or [])} listing(s), bought as whole units for this card's computed dose of "
                                   f"{computed_iu:,} IU/day, accessed {price.get('accessed', '2026-10-10')} (range ${at_dose[1]:.2f}-${at_dose[2]:.2f}/mo)")
                r["price_sources"] = price.get("sources", [])
                out.append(r)
                continue
        if price.get("sourced") and isinstance(med, (int, float)) and med > 0:
            r["catalog_monthly_cost_usd"] = r.get("monthly_cost_usd")
            r["monthly_cost_usd"] = _cost_number(med)
            n = len(price.get("sources") or [])
            r["cost_basis"] = (f"US retail median of {n} listing(s) for this product at the catalog dose, accessed {price.get('accessed', '2026-10-10')}"
                               + (f" (range ${price['monthly_usd_range'][0]:g}-${price['monthly_usd_range'][1]:g}/mo)"
                                  if isinstance(price.get("monthly_usd_range"), list) and len(price["monthly_usd_range"]) == 2 else ""))
            r["price_sources"] = price.get("sources", [])
        out.append(r)
    return out


_READ_STATES = {"explicit_alt", "explicit_hom_ref", "reference_block_hom_ref", "mask_confident_hom_ref"}


def _locus_reading(snps_df, rsid: str) -> dict:
    """What the genome file says at one locus, for a chip or a whole genome alike: the genotype if the file read it, else why not."""
    if snps_df is None:
        return {"rsid": rsid, "read": False, "text": f"{rsid}: no genome was read"}
    try:
        from core.locus_resolution import resolve_locus
        obs = resolve_locus(snps_df, rsid)
        state = getattr(obs, "state", "missing")
    except Exception as exc:
        logger.warning("resolving %s failed (%s: %s); "
                       "the locus is reported as not read by this file", rsid, type(exc).__name__, exc)
        state = "missing"
    gt = _gt(snps_df, rsid)
    if state in _READ_STATES and gt:
        return {"rsid": rsid, "read": True, "genotype": gt, "text": f"{rsid}: {gt}"}
    return {"rsid": rsid, "read": False, "text": f"{rsid}: not read by this file"}


def genetic_suggestions(notes: list[dict], lab_status: list[dict], snps_df=None, superseded: list[dict] | None = None) -> list[dict]:
    """One row for EVERY genotype rule, whatever the file (chip or whole genome): what the file says at its loci, the product the rule
    selects (shown above, labeled association-only), the test that decides it, and the lab result. `notes` is every genotype card
    (products and notes); `superseded` the products a measurement replaced or removed."""
    import re as _re
    fired: dict[str, dict] = {}
    for n in list(notes) + list(superseded or []):
        if n.get("rule_id") in RULE_EVIDENCE:
            fired.setdefault(n["rule_id"], n)
    gone = {n.get("rule_id"): n for n in (superseded or [])}
    by_marker = {s["marker"]: s for s in lab_status}
    out = []
    for rid, ev in RULE_EVIDENCE.items():
        loci = [_locus_reading(snps_df, r) for r in _re.findall(r"rs\d+", ev["genes"])]
        marker, lab_name = _CONFIRMING_LAB.get(rid, (None, "no validated test"))
        st = by_marker.get(marker) if marker else None
        if st is None:
            measured = "no confirming test exists" if marker is None else f"{lab_name} not in your bloodwork file"
        elif st["state"] == "low":
            measured = f"measured {st['value']:g} {st['unit']}: LOW, so the lab-driven card above applies and replaces the genotype product"
        elif st["state"] == "high":
            measured = (f"measured {st['value']:g} {st['unit']}: ABOVE the upper limit {st.get('upper', 0):g}, so the product is removed and an AVOID "
                        "card is shown")
        elif st["state"] == "borderline":
            lo, hi = (st.get("band") or [st["threshold"], st["threshold"]])
            measured = (f"measured {st['value']:g} {st['unit']}: in the {lo:g}-{hi:g} band that cannot settle the question, so the card above asks for a "
                        "methylmalonic acid (MMA) test and the genotype product is replaced by it")
        elif st["state"] == "not_deficient":
            measured = (f"measured {st['value']:g} {st['unit']}: not deficient (at or above {st['threshold']:g}), so the genotype product is marked optional; "
                        "the bloodwork page grades it against the full reference range")
        else:
            measured = f"{lab_name} not in your bloodwork file" if st["state"] == "not_measured" else "measured, unit not recognized"
        n = fired.get(rid)
        if n is not None and n.get("basis") == BASIS_GENOTYPE:
            carried = "variant carried" if n.get("variant_carried", True) else "studied variant not carried"
            would = f"{n['name']}, {n['dose']}" + (f" (replaced or removed by your lab result: {gone[rid].get('superseded_by')})" if rid in gone else "")
        elif n is not None:
            carried, would = "variant carried", "a note only (no product)"
        elif all(l["read"] for l in loci) and loci:
            carried, would = "studied variant not carried", "nothing"
        elif any(l["read"] for l in loci):
            carried, would = "some loci not read", "cannot say from this file"
        else:
            carried, would = "loci not read by this file", "cannot say from this file"
        out.append({"rule_id": rid, "genes": ev["genes"], "your_file": "; ".join(l["text"] for l in loci), "carried": carried, "would_suggest": would,
                    "evidence_tier": ev["evidence_tier"], "confirm_with": lab_name, "lab_result": measured,
                    "status": ("association only: no product" if n is None or n.get("basis") != BASIS_GENOTYPE
                               else "association only: product replaced or removed by your lab result" if rid in gone
                               else f"association only: product withheld ({str(n.get('decision', '')).replace('withheld_by_', '').replace('_', ' ')}), see its card"
                               if str(n.get("decision", "")).startswith("withheld")
                               else "association only: product shown above at the catalog dose, labeled")})
    return out


# ── Aggregator ──────────────────────────────────────────────────────────────

_TIER_ORDER = {
    TIER_ESSENTIAL: 0, TIER_RECOMMENDED: 1, TIER_OPTIONAL: 2, TIER_INDICATED: 3,
    TIER_AVOID: 4, TIER_CAUTION: 5, TIER_INFORMATIONAL: 6, "chip_gap": 7,
}

# Rules whose absence from a chip should be surfaced explicitly to the user.
# Each entry: (rsid, gene_label, what_it_would_inform).
_KEY_RULE_SNPS: list[tuple] = [
    ("rs1801133", "MTHFR C677T",       "Evidence table only (ACMG advises against MTHFR testing)."),
    ("rs1801131", "MTHFR A1298C",      "Evidence table only (ACMG advises against MTHFR testing)."),
    ("rs4680",    "COMT Val158Met",    "Magnesium / SAM-e product (genotype-selected)."),
    ("rs10741657","CYP2R1 (vit D)",    "Vitamin D3 + K2 dose (genotype-selected)."),
    ("rs2282679", "GC/VDBP (vit D)",   "Vitamin D3 + K2 dose (genotype-selected)."),
    ("rs2228570", "VDR FokI",          "VDR genotype note (no product change)."),
    ("rs602662",  "FUT2 (B12 absorp)", "B12 product (genotype-selected)."),
    ("rs1801198", "TCN2 (B12 transp)", "B12 product (genotype-selected)."),
    ("rs855791",  "TMPRSS6 (iron)",    "Iron product (genotype-selected, test ferritin first)."),
    ("rs174547",  "FADS1 (omega-3)",   "EPA/DHA product (genotype-selected)."),
    ("rs1799941", "SHBG",              "Zinc product (genotype-selected)."),
    ("rs1800795", "IL6 promoter",      "Curcumin product (genotype-selected)."),
    ("rs1695",    "GSTP1 (detox)",     "NAC product (genotype-selected)."),
    ("rs6721961", "NRF2",              "NAC product (genotype-selected)."),
    ("rs762551",  "CYP1A2 (caffeine)", "L-theanine product (genotype-selected)."),
    ("rs1815739", "ACTN3 (power)",     "Creatine product (genotype-selected)."),
]


def build_supplement_stack(
    snps_df: pd.DataFrame | None = None,
    pgx_result: Mapping[str, Any] | None = None,
    wellness_result: dict | None = None,
    carrier_result: Mapping[str, Any] | None = None,
    phewas_result: Mapping[str, Any] | None = None,
    tier1_results: Sequence[Mapping[str, Any]] | None = None,
    bloodwork_result: Mapping[str, Any] | None = None,
    gene_detection_result: dict | None = None,
    safety_detection_result: dict | None = None,
    inferred_sex: str | None = None,
    current_drugs: list[str] | None = None,
    planned_drugs: list[str] | None = None,
    age: float | None = None,
    pregnant: bool | None = None,
    weight_kg: float | None = None,
    height_cm: float | None = None,
) -> dict:
    """Run every rule and consolidate into a tiered, deduplicated stack.

    `weight_kg` and `height_cm` (typed by the operator) give the BMI that doses the vitamin D lab card from the measured 25(OH)D; a BMI
    reported in the bloodwork file is the fallback. Without a BMI the card keeps its fixed range and says why.

    `gene_detection_result` is the report's own gene-detection run (HFE, G6PD); `safety_detection_result` is
    `supplement_safety.screen_safety_genes` (CYP24A1, BTD). Without them each of those genes is REFUSED, never clear.
    """
    from core import assay as _assay
    from wellness import supplement_safety as _safety
    all_recs: list[dict] = []
    chip_gaps: list[dict] = []
    kind = _assay.assay_of(snps_df)
    safety = _safety.assess_supplement_safety(gene_detection_result, safety_detection_result, carrier_result,
                                              snps_df=snps_df, assay=kind, inferred_sex=inferred_sex)
    if snps_df is not None:
        all_recs.extend(_baseline_offer("mthfr", _rule_mthfr(snps_df)))
        all_recs.extend(_baseline_offer("mthfr_a1298c", _rule_mthfr_a1298c(snps_df)))
        all_recs.extend(_baseline_offer("comt", _rule_comt(snps_df)))
        all_recs.extend(_baseline_offer("vitamin_d", _rule_vitamin_d(snps_df, wellness_result, phewas_result)))
        all_recs.extend(_baseline_offer("b12", _rule_b12(snps_df)))
        all_recs.extend(_baseline_offer("iron", _rule_iron(snps_df, carrier_result)))
        all_recs.extend(_baseline_offer("omega3", _rule_omega3(snps_df)))
        all_recs.extend(_baseline_offer("zinc_dhea", _rule_zinc_dhea(snps_df)))
        all_recs.extend(_baseline_offer("curcumin", _rule_curcumin(snps_df, phewas_result)))
        all_recs.extend(_baseline_offer("glutathione", _rule_glutathione(snps_df, tier1_results)))
        all_recs.extend(_baseline_offer("caffeine", _rule_caffeine(snps_df)))
        all_recs.extend(_baseline_offer("creatine", _rule_creatine(snps_df, wellness_result)))

        # Surface chip gaps for rules whose defining SNP is missing — gives
        # the user an auditable "we checked but couldn't see this" rather
        # than a silent skip indistinguishable from "checked and ancestral".
        from core.locus_resolution import resolve_locus, MISSING as _LR_MISSING
        for rsid, label, hint in _KEY_RULE_SNPS:
            if _gt(snps_df, rsid) is None:
                obs = resolve_locus(snps_df, rsid) if snps_df is not None else None
                # `is_observed` is the typed fact: the genome made a statement
                # about this position. Anything else means it never did.
                chip_gaps.append(_chip_gap(
                    rsid, label, hint, kind,
                    (obs.basis if obs is not None else "no parsed genome"),
                    covered=bool(obs is not None and obs.state != _LR_MISSING)))
    genotype_cards = list(all_recs)
    lab_cards, lab_status = lab_driven(bloodwork_result, safety["blocks"], weight_kg=weight_kg, height_cm=height_cm)
    lab_blocks = sorted({c["lab_block"] for c in lab_cards if c.get("lab_block")})
    # a measurement outranks the genotype association: it replaces, keeps-as-optional, or removes the family's product
    all_recs, superseded = reconcile_with_labs(all_recs, lab_cards, lab_status, sex=inferred_sex)
    all_recs.extend(safety["cards"])
    all_recs.extend(lab_cards)
    all_recs, removed = apply_safety_blocks(all_recs, safety["blocks"], safety)
    # IRON NEEDS A READ HFE. Iron given to someone with undiagnosed hemochromatosis adds to the overload, so a genotype-selected
    # iron product is offered only when the whole-gene HFE reading ran and found nothing (not when HFE is refused or unresolved).
    hfe_state = ((safety.get("genes") or {}).get("HFE") or {}).get("state")
    gated = []
    hfe_ents = [e for k in ("affected", "carriers") for e in ((carrier_result or {}).get(k) or []) if (e or {}).get("gene") == "HFE"]
    # C282Y/H63D compound heterozygote, any homozygote, or an "affected" HFE call (chip carrier panel): no iron product either
    hfe_risky = (any(e in ((carrier_result or {}).get("affected") or []) for e in hfe_ents) or len(hfe_ents) >= 2
                 or any(str((e or {}).get("dosage")) == "2" for e in hfe_ents))
    if hfe_state != "not_triggered" or hfe_risky:
        keep = []
        for r in all_recs:
            if r.get("basis") == BASIS_GENOTYPE and r.get("family") == "iron" and r.get("tier") in POSITIVE_TIERS:
                gated.append(r)
            else:
                keep.append(r)
        all_recs = keep
    for r in removed:
        if r.get("basis") == BASIS_GENOTYPE:
            reasons = safety.get("block_reasons") or {}
            all_recs.append(as_withheld_note(r, " ".join(" ".join(reasons.get(b) or [_BLOCK_TEXT.get(b, "A safety result above blocks this product.")])
                                                          for b in r.get("removed_by", []))))
    for r in gated:
        why = ("Your HFE genotype (C282Y/H63D, from the carrier panel) means an iron product is not offered: iron adds to iron overload."
               if hfe_risky else
               "HFE was not read as clear in this file, so an iron product is not offered: iron can harm someone with undiagnosed "
               "hemochromatosis. Read HFE, or test ferritin and transferrin saturation, first.")
        all_recs.append({**as_withheld_note(r, why), "decision": "withheld_by_hfe", "hfe_basis": "genotype" if hfe_risky else "unread"})
    if age is not None and float(age) < 18:
        # every dose here is an ADULT dose (4,000 IU vitamin D, 300-350 mg magnesium and 15 mg zinc exceed children's upper limits)
        kept = []
        for r in all_recs:
            if r.get("tier") in POSITIVE_TIERS:
                kept.append({**as_withheld_note(r, f"Stated age {float(age):g}: the doses on this page are adult doses and are not offered "
                                                   "under 18. A pediatrician decides any supplement."), "decision": "withheld_by_age"})
            else:
                kept.append(r)
        all_recs = kept
    all_recs = attach_product_evidence(all_recs)

    # Deduplicate by name, keeping the highest-priority entry
    by_name: dict[str, dict] = {}
    for rec in all_recs:
        key = rec["name"]
        if key not in by_name or _TIER_ORDER[rec["tier"]] < _TIER_ORDER[by_name[key]["tier"]]:
            by_name[key] = rec
    final = list(by_name.values())

    # Sort within each tier by category
    final.sort(key=lambda r: (_TIER_ORDER[r["tier"]], r["category"], r["name"]))

    tiers: dict[str, list[dict]] = {t: [] for t in _TIER_ORDER if t != "chip_gap"}
    tiers["chip_gap"] = chip_gaps
    for r in final:
        tiers[r["tier"]].append(r)

    # Bloodwork: a measurement is reported beside the genotype note it concerns. It no longer promotes a product: a measured
    # high CRP was promoting curcumin to "essential", and no trial supports that either.
    bloodwork_notes: list[str] = []
    if bloodwork_result and bloodwork_result.get("status") == "ok":
        for row in bloodwork_result.get("rows", []):
            if row["trait"] == "C-Reactive Protein" and row["actual_tier"] in ("Very high", "Above average"):
                bloodwork_notes.append("Measured CRP is above average. This report does not recommend a supplement for it; "
                                       "discuss the cause with a clinician.")
            if row["trait"] == "25-OH Vitamin D" and row["actual_tier"] in ("Very low", "Below average"):
                blockers = [g for g, st in safety["genes"].items() if _safety.BLOCK_VITAMIN_D in st["blocks"]]
                if blockers == ["CYP24A1"]:
                    msg = ("Measured 25(OH)D is low, but the CYP24A1 result above means vitamin D supplements should not be "
                           "self-started; a clinician must decide.")
                elif blockers:
                    msg = (f"Measured 25(OH)D is low, but the {'/'.join(blockers)} result above replaces the self-selected vitamin D product "
                           "with a clinician-directed treatment; a clinician must decide.")
                else:
                    msg = ("Measured 25(OH)D is low. That measurement, not the genotype, is the basis for a vitamin D decision; "
                           "discuss the dose with a clinician.")
                bloodwork_notes.append(msg)
                for r in final:
                    if r.get("rule_id") == "vitamin_d":
                        r["reasoning"] += f" [{msg}]"

    positive = [r for r in final if r["tier"] in POSITIVE_TIERS]
    monthly_cost = _cost_number(sum(r.get("monthly_cost_usd", 0) or 0 for r in positive))
    by_basis = {b: {"n": sum(1 for r in positive if r.get("basis") == b),
                    "monthly_usd": _cost_number(sum(r.get("monthly_cost_usd", 0) or 0 for r in positive if r.get("basis") == b))}
                for b in (BASIS_LAB, BASIS_GENOTYPE)}
    stack_summary = {
        "n_items": len(positive), "monthly_total_usd": monthly_cost, "by_basis": by_basis,
        "cost_basis_note": ("Monthly costs are GenomeLens catalog retail estimates (default assumptions, not sourced) unless a card names a "
                            "researched retail median. Genotype-selected products rest on associations only; lab-driven ones on a measured deficiency."),
    }
    intelligence = _run_intelligence(positive, current_drugs, planned_drugs, pgx_result, inferred_sex, age, pregnant)
    # A DRUG THE PERSON STATED CAN WITHHOLD A PRODUCT. "avoid" pairs (K2 with warfarin, SAM-e with an SSRI/MAOI, ...) are applied to
    # the stack itself, not only printed beside it: K2 is dropped from the vitamin D product, anything else becomes a withheld note.
    avoid = [d for d in (intelligence.get("drug_interactions") or []) if d.get("severity") == "avoid"]
    # a "caution" pair keeps the product and puts the warning on its card, where it is read
    for d in (intelligence.get("drug_interactions") or []):
        if d.get("severity") == "caution":
            for t in POSITIVE_TIERS:
                for r in tiers[t]:
                    if r["name"] == d.get("supplement") and str(d.get("action", "")) not in r["reasoning"]:
                        r["reasoning"] += f" CAUTION, you listed {d.get('drug') or d.get('drug_class')}: {d.get('action', '')}"
                        r["drug_caution"] = True
    withheld_for_drugs = [dict(d) for d in avoid]
    if avoid:
        changed = False
        for t in POSITIVE_TIERS:
            new_t = []
            for r in tiers[t]:
                hits = [d for d in avoid if d.get("supplement") == r["name"]]
                if not hits:
                    new_t.append(r)
                    continue
                changed = True
                drugs = ", ".join(sorted({str(d.get("drug") or d.get("drug_class") or "a stated drug") for d in hits}))
                # the D3 + K2 product clashes with warfarin through its vitamin K only: keep the D3, drop the K2
                k2_only = r.get("product_id") == "vitamin_d3_k2" and all(
                    "vitamin k" in (str(d.get("mechanism", "")) + " " + str(d.get("action", ""))).lower() for d in hits)
                if k2_only:
                    # name and id carry no "K2" token: the stack-intelligence layer matches substances by name and id, and a
                    # "without K2" name would still read as a K2 product (and re-raise the warfarin interaction)
                    d3 = {**r, "name": "Vitamin D3 (cholecalciferol) only", "dose": r["dose"].split(" / ")[0],
                          "form": "Cholecalciferol (D3) alone", "product_id": "vitamin_d3_only",
                          "nutrients": [n for n in r.get("nutrients", []) if n.get("nutrient") != "vitamin_k2"],
                          "reasoning": r["reasoning"] + f" K2 is left out because you listed {drugs}: vitamin K changes the INR.",
                          "interactions": "Vitamin D itself does not interact with warfarin; keep the vitamin K in your diet steady."}
                    _repriced = _price_d3_only(d3)
                    if _repriced:
                        d3.update(_repriced)
                    new_t.append(d3)
                else:
                    tiers[TIER_INFORMATIONAL].append({**as_withheld_note(r, f"Withheld because you listed {drugs}: "
                                                                           + " ".join(str(d.get("action", "")) for d in hits)),
                                                      "decision": "withheld_by_drug"})
            tiers[t] = new_t
        if changed:
            final = [r for t in _TIER_ORDER if t != "chip_gap" for r in tiers[t]]
            positive = [r for r in final if r["tier"] in POSITIVE_TIERS]
            monthly_cost = _cost_number(sum(r.get("monthly_cost_usd", 0) or 0 for r in positive))
            for b in (BASIS_LAB, BASIS_GENOTYPE):
                by_basis[b] = {"n": sum(1 for r in positive if r.get("basis") == b),
                               "monthly_usd": _cost_number(sum(r.get("monthly_cost_usd", 0) or 0 for r in positive if r.get("basis") == b))}
            stack_summary.update({"n_items": len(positive), "monthly_total_usd": monthly_cost, "by_basis": by_basis})
            intelligence = _run_intelligence(positive, current_drugs, planned_drugs, pgx_result, inferred_sex, age, pregnant)

    from core import assay as _assay_out
    out = {
        "status": "ok" if final or chip_gaps or snps_df is not None else "no_data",
        "assay": _assay_out.assay_of(snps_df),
        "tiers": tiers,
        "avoid": tiers[TIER_AVOID],
        "caution": tiers[TIER_CAUTION],
        "indicated": tiers[TIER_INDICATED],
        "informational": tiers[TIER_INFORMATIONAL],
        "chip_gaps": chip_gaps,
        "safety": safety["genes"],
        "safety_blocks": safety["blocks"],
        "removed_by_safety": removed,
        "rule_evidence": RULE_EVIDENCE,
        "bloodwork_notes": bloodwork_notes,
        "lab_status": lab_status,
        "genetic_suggestions": genetic_suggestions([r for r in final if r.get("basis") == BASIS_GENOTYPE or r["tier"] == TIER_INFORMATIONAL],
                                                   lab_status, snps_df, superseded),
        "superseded_by_labs": superseded,
        "superseded_by_lab": superseded,          # the dashboard's key for the same list
        "withheld_for_drugs": withheld_for_drugs,  # the "avoid" pairs applied to the stack (they no longer appear in intelligence, whose product is gone)
        "lab_blocks": lab_blocks,
        "stack_summary": stack_summary,
        "intelligence": intelligence,
        "n_supplements": len(positive),
        "n_essential": len(tiers[TIER_ESSENTIAL]),
        "n_recommended": len(tiers[TIER_RECOMMENDED]),
        "n_optional": len(tiers[TIER_OPTIONAL]),
        "n_avoid": len(tiers[TIER_AVOID]),
        "n_caution": len(tiers[TIER_CAUTION]),
        "n_indicated": len(tiers[TIER_INDICATED]),
        "n_informational": len(tiers[TIER_INFORMATIONAL]),
        "n_safety_refused": safety["n_refused"],
        "n_chip_gaps": len(chip_gaps),
        "rule_loci": {"total": len(_KEY_RULE_SNPS), "read": (len(_KEY_RULE_SNPS) - len(chip_gaps)) if snps_df is not None else 0},
        "total_estimated_cost_usd_monthly": monthly_cost,
        "notes": (
            "Every genotype rule that fires shows its product at the GenomeLens catalog dose and a retail cost estimate. Each card is labeled: the single-SNP "
            "genotypes rest on associations only (no genotype-guided supplement trial), and the costs are default assumptions unless a card names a researched price. "
            "A MEASURED value in your bloodwork outranks the genotype: a deficiency replaces the product with a lab-driven one (a cited guideline's range, or for vitamin D a dose computed from your level and BMI), a normal value marks it optional, "
            "and a value above the safe limit removes it. The whole-gene safety screen (CYP24A1, HFE, G6PD, BTD and the genes of vitamin-treatable conditions) can block any product. Confirm with a physician; "
            "pregnant/breastfeeding/under-18 users should not self-supplement without clinical guidance."
        ),
    }
    # the health-economic layer (test-first cost comparisons, priced decisions): read-only over the finished stack, never summed into it
    from wellness import supplement_economics as _econ
    out["economics"] = _econ.price_stack(out, sex=inferred_sex, age=age)
    return out


# ── HTML rendering ───────────────────────────────────────────────────────────

def _esc(s) -> str:
    s = "" if s is None else str(s)
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


_SUPP_CSS = """
<style>
.sp-wrap { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
           color:#222; max-width: 1100px; margin: 24px auto; padding: 0 16px; }
.sp-wrap h1 { font-size: 1.6em; border-bottom: 2px solid #333; padding-bottom: 6px; }
.sp-wrap h2 { font-size: 1.2em; margin-top: 28px; padding-bottom:4px;
              border-bottom: 1px solid #eee; }
.sp-summary { display:flex; gap:14px; flex-wrap:wrap; margin: 18px 0; }
.sp-stat { background:#f6f6f7; border:1px solid #ddd; border-radius:8px;
           padding:10px 14px; min-width:120px; }
.sp-stat .v { font-size:1.5em; font-weight:600; }
.sp-stat .l { font-size:0.8em; color:#666; text-transform:uppercase; letter-spacing:0.05em; }
.sp-card { background:#fcfcfd; border:1px solid #e2e2e6; border-radius:10px;
           padding:14px 16px; margin:10px 0; }
.sp-card.sp-essential { border-left: 5px solid #2c7a30; }
.sp-card.sp-recommended { border-left: 5px solid #b48a00; }
.sp-card.sp-optional { border-left: 5px solid #5a6772; }
.sp-card.sp-avoid { border-left: 5px solid #a32a2a; background:#fdf2f2; }
.sp-card.sp-chip_gap { border-left: 5px solid #888; background:#f4f4f6;
                       color:#555; font-style:italic; }
.sp-name { font-size:1.1em; font-weight:600; }
.sp-meta { color:#555; font-size:0.9em; margin-top:4px; }
.sp-snps { font-size:0.85em; color:#666; font-family:Menlo, monospace; margin-top:6px; }
.sp-reason { margin-top:6px; }
.sp-inter { font-size:0.85em; color:#883333; margin-top:6px; }
.sp-card.sp-caution { border-left: 5px solid #c2620a; background:#fdf6ee; }
.sp-card.sp-indicated { border-left: 5px solid #1d5fa8; }
.sp-card.sp-informational { border-left: 5px solid #aab; background:#f8f8fa; }
.sp-ev { font-size:0.8em; color:#555; margin-top:6px; }
.sp-safety { border-collapse:collapse; font-size:0.9em; margin:8px 0 14px; }
.sp-safety td, .sp-safety th { border:1px solid #ddd; padding:4px 8px; text-align:left; vertical-align:top; }
.sp-labels { font-size:0.82em; color:#444; margin-top:6px; }
.sp-badge { display:inline-block; border:1px solid #ccd; border-radius:10px; padding:1px 8px; margin:2px 4px 2px 0; background:#f3f4f8; }
.sp-b-genotype_association { border-color:#c9a227; background:#fbf6e6; }
.sp-b-measured_lab { border-color:#2c7a30; background:#eef7ee; }
</style>
"""


def _render_card(r: dict) -> str:
    snps = [s for s in r.get("snps", []) if s]
    return f"""
<div class="sp-card sp-{r['tier']}">
  <div class="sp-name">{_esc(r['name'])}
    <span style="color:#5f6670;font-weight:400;font-size:0.85em">— {_esc(r['category'])}</span></div>
  {'' if (r.get('safety_layer') or r['tier'] == TIER_INFORMATIONAL) else
   f"""<div class="sp-meta"><strong>{_esc(r['dose'])}</strong> · {_esc(r['timing'])} · {_esc(r['form'])}
    · <strong>~${r.get('monthly_cost_usd', 0)}/mo</strong></div>"""}
  {_label_line(r)}
  <div class="sp-reason">{_esc(r['reasoning'])}</div>
  {f'<div class="sp-snps">SNPs: {"; ".join(_esc(s) for s in snps)}</div>' if snps else ''}
  {_evidence_line(r)}
  {f'<div class="sp-inter">⚠ {_esc(r["interactions"])}</div>' if r.get("interactions") else ''}
</div>
""".strip()


def _priority_word(tier: str, r: dict) -> str:
    """The priority word shown under a product's name: its rule's tier, or "Candidate" where its evidence is an association."""
    from core import evidence_hierarchy as _eh
    return _eh.display_priority(tier, tier, _eh.grade_supplement(r))


def _grade_badge(r: dict) -> str:
    """The report-wide evidence grade of one product or safety card (`core.evidence_hierarchy`), from the tier the card records."""
    from core import evidence_hierarchy as _eh
    return _eh.badge_html(_eh.grade_supplement(r))


def _label_line(r: dict) -> str:
    """The structural labels of a product card, always visible: basis, dose basis, cost basis and the lab confirmation."""
    if r.get("tier") not in POSITIVE_TIERS or not r.get("basis"):
        return ""
    conf = (r.get("lab_confirmation") or {}).get("text", "")
    gp = (r.get("general_population_evidence") or {})
    return ('<div class="sp-labels">'
            f'<span class="sp-badge sp-b-{_esc(r["basis"])}">{_esc(r.get("basis_label", ""))}</span>'
            + (f' <span class="sp-badge sp-b-baseline">{_esc(r["baseline_offer_label"])}</span>' if r.get("baseline_offer_label") else "")
            + (f' <span class="sp-badge">General-population evidence grade {_esc(gp["grade"])}</span>' if gp.get("grade") else "")
            + f'<div>Dose basis: {_esc(r.get("dose_basis", ""))}. Cost basis: {_esc(r.get("cost_basis", ""))}.</div>'
            + (f'<div>How the dose was computed: {_esc(" ".join(r["dose_summary"]))}</div>' if r.get("dose_summary") else "")
            + (f'<div>Lab check: {_esc(conf)}</div>' if conf else "") + "</div>")


def _evidence_line(r: dict) -> str:
    """Every card that is a decision or a genotype note states its evidence tier and sources."""
    if not r.get("evidence_tier"):
        return ""
    srcs = [s.get("citation", "") + (f" PMID {s['pmid']}" if s.get("pmid") else "") + (f" {s['url']}" if s.get("url") else "")
            for s in r.get("sources", [])]
    dec = (r.get("decision") or "").replace("_", " ")
    return (f'<div class="sp-ev">{_grade_badge(r)}Decision: {_esc(dec)} · Evidence tier: {_esc(r["evidence_tier"].replace("_", " "))}'
            + (f' · Sources: {"; ".join(_esc(x) for x in srcs)}' if srcs and not r.get("rule_id") else "") + "</div>")


_STATE_TEXT = {"triggered": "Rule met", "caution": "Unresolved: product blocked pending a test",
               "not_triggered": "Read; rule not met", "refused": "Not assessed (refused)"}


def _render_evidence_table(evidence: dict) -> str:
    """Every single-SNP rule with its evidence tier, shown whether or not it fired (MTHFR never produces a card)."""
    rows = "".join(
        f"<tr><td>{_esc(ev['genes'])}</td><td>{_esc(ev['evidence_tier'].replace('_', ' '))}</td>"
        f"<td>{_esc(ev['former'])}</td><td>{_esc(ev['note'])}</td>"
        f"<td>{_esc(', '.join('PMID ' + x['pmid'] for x in ev['sources']))}</td></tr>"
        for ev in (evidence or {}).values())
    return ("<h2 style='color:#666'>Evidence tier of every single-SNP rule</h2><p style='color:#666;font-size:0.9em'>No rule "
            "below has a trial showing that choosing or dosing a supplement by the genotype helps; each rests on an association "
            "(VDR not even that). Their products are shown above at the catalog dose and labeled association-only; the MTHFR "
            "rules give no product (ACMG advises against MTHFR testing).</p>"
            "<table class='sp-safety'><tr><th>Genes</th><th>Evidence tier</th><th>Product (shown, labeled) or former recommendation</th>"
            f"<th>Note</th><th>Sources</th></tr>{rows}</table>")


def _render_lab_status(rows: list[dict]) -> str:
    def cell(r):
        text = _cell(r)
        rep = r.get("as_reported")
        return text + (f" (your report: {rep['value']:g} {rep['unit']})" if rep else "")

    def _cell(r):
        st = r["state"]
        if st == "not_measured":
            return "not in your bloodwork file"
        if st == "unit_not_recognised":
            return f"unit {r.get('unit')} not recognized: not evaluated"
        if st == "low":
            return f"{r['value']:g} {r['unit']}: BELOW {r['threshold']:g}" + (" (check the unit; see the card above)" if r.get("check_unit") else "")
        if st == "high":
            return f"{r['value']:g} {r['unit']}: ABOVE the upper limit {r.get('upper', 0):g}; the product is removed and an AVOID card is shown"
        if st == "borderline":
            lo, hi = (r.get("band") or [r["threshold"], r["threshold"]])
            return f"{r['value']:g} {r['unit']}: in the {lo:g}-{hi:g} band; measure methylmalonic acid (MMA) before any product"
        return f"{r['value']:g} {r['unit']}: not deficient (at or above {r['threshold']:g}); the bloodwork page grades it against the full reference range"
    body = "".join(f"<tr><td>{_esc(r['marker'].replace('_', ' '))}</td><td>{_esc(cell(r))}</td></tr>" for r in rows)
    return ("<h2>Lab-driven checks</h2><p style='color:#666;font-size:0.9em'>These measurements start, keep or stop a product here: a value below its deficiency "
            f"threshold gives a lab-driven card above (a guideline range, or for vitamin D a dose computed from your level and BMI), a normal value keeps the genotype product as optional, and a value above the safe limit removes it. The threshold is the deficiency cut-off, not the reference range, so a value can be 'not deficient' here and 'low' on the bloodwork page.</p><table class='sp-safety'><tr><th>Marker</th><th>Your result</th></tr>{body}</table>")


def _render_genetic_suggestions(rows: list[dict]) -> str:
    body = "".join(f"<tr><td>{_esc(r['genes'])}</td><td>{_esc(r['your_file'])}</td><td>{_esc(r['carried'])}</td><td>{_esc(r['would_suggest'])}</td>"
                   f"<td>{_esc(r['confirm_with'])}</td><td>{_esc(r['lab_result'])}</td></tr>" for r in rows)
    return ("<h2>What the genetic data would suggest</h2><p style='color:#666;font-size:0.9em'>Every genotype rule, read from your file whether it is a consumer chip or a whole genome. "
            "Association only: no trial shows that choosing a supplement by these genotypes helps, so each product above carries that label. Each row says what your file shows, the "
            "product the rule selects, and the test that decides whether it is needed; a low measurement replaces the product with a lab-driven card (a guideline range, or for vitamin D a computed dose), a normal one marks it "
            f"optional.</p><table class='sp-safety'><tr><th>Gene and locus</th><th>Your file</th><th>Result</th><th>Genotype suggests</th><th>Confirm with</th>"
            f"<th>Your lab result</th></tr>{body}</table>")


def _render_safety_table(safety: dict) -> str:
    rows = "".join(f"<tr><td><strong>{_esc(g)}</strong></td><td>{_esc(_STATE_TEXT.get(s['state'], s['state']))}</td>"
                   f"<td>{_esc(s['why'])}</td></tr>" for g, s in (safety or {}).items())
    return (f"<h2>Whole-gene safety screen ({len(safety or {})} genes)</h2><p style='color:#666;font-size:0.9em'>Each gene is read from the whole "
            "genome by the gene-detection engine. 'Not assessed' never means clear.</p>"
            f"<table class='sp-safety'><tr><th>Gene</th><th>State</th><th>Why</th></tr>{rows}</table>")


def render_supplements_html(result: dict, file_label: str = "") -> str:
    """The supplements page: the dashboard renderer when installed, else the classic page below (kept as the fallback)."""
    try:
        from wellness import supplement_dashboard as _dash
    except ImportError:
        _dash = None
    if _dash is not None:
        try:
            return _dash.render_dashboard_html(result, file_label=file_label)
        except Exception:                        # never lose the page: fall back to the classic renderer, and say so in the log
            import logging
            logging.getLogger(__name__).exception("supplement dashboard failed; serving the classic page")
    return render_classic_html(result, file_label)


def render_classic_html(result: dict, file_label: str = "") -> str:
    if not result or result.get("status") != "ok":
        body = "<p>No supplement recommendations could be generated (insufficient genetic data).</p>"
    else:
        sections = []
        if result.get("safety"):
            sections.append(_render_safety_table(result["safety"]))
        for tier_key, tier_label in [
            (TIER_AVOID, "Avoid"),
            (TIER_CAUTION, "Caution"),
            (TIER_INDICATED, "Indicated under clinical care"),
        ]:
            items = result["tiers"].get(tier_key, [])
            if items:
                sections.append(f"<h2>{tier_label} ({len(items)})</h2>")
                sections.extend(_render_card(r) for r in items)
        for tier_key, tier_label in [
            (TIER_ESSENTIAL, "Essential"),
            (TIER_RECOMMENDED, "Recommended"),
            (TIER_OPTIONAL, "Optional"),
        ]:
            items = result["tiers"].get(tier_key, [])
            if not items:
                continue
            sections.append(f"<h2>{tier_label} ({len(items)})</h2>")
            sections.extend(_render_card(r) for r in items)
        notes = result["tiers"].get(TIER_INFORMATIONAL, [])
        if notes:
            sections.append(f"<h2>Genotype notes: no supplement recommended ({len(notes)})</h2>"
                            "<p style='color:#666;font-size:0.9em'>These genotypes are associated with a biomarker or trait, but "
                            "no trial shows that choosing or dosing a supplement by them helps, so no product or dose is given.</p>")
            sections.extend(_render_card(r) for r in notes)
        for msg in result.get("bloodwork_notes", []):
            sections.append(f"<p class='sp-ev'>{_esc(msg)}</p>")
        if result.get("lab_status"):
            sections.append(_render_lab_status(result["lab_status"]))
        if result.get("genetic_suggestions"):
            sections.append(_render_genetic_suggestions(result["genetic_suggestions"]))
        if result.get("rule_evidence"):
            sections.append(_render_evidence_table(result["rule_evidence"]))
        gaps = result.get("chip_gaps") or result["tiers"].get("chip_gap", [])
        if gaps:
            from core import assay as _assay_r
            _kind = _assay_r.normalize(result.get("assay"))
            if _kind == _assay_r.WGS:
                _n_ours = sum(1 for g in gaps if g.get("gap_kind") == "knowledge_base")
                _blurb = (
                    f"These loci could not be evaluated. "
                    + (f"{_n_ours} of them were sequenced but fall outside what "
                       f"GenomeLens can currently interpret — an unvalidated "
                       f"GRCh38 coordinate, an undefined panel rule, or a variant "
                       f"class a reference block cannot speak to. " if _n_ours else "")
                    + "That is a limit of this tool, not of your sequencing.")
            else:
                _blurb = ("These SNPs are not on your chip, so the corresponding "
                          "recommendation could not be checked. Imputation "
                          "(<code>--impute</code>) or a different chip may cover them.")
            sections.append(
                f"<h2 style='color:#666'>{_assay_r.gap_heading(_kind)} — "
                f"couldn't evaluate ({len(gaps)})</h2>"
                f"<p style='color:#666;font-size:0.9em'>{_blurb}</p>"
            )
            sections.extend(_render_card(r) for r in gaps)
        from core import assay as _assay_tile
        _gap_tile_label = _assay_tile.gap_heading(result.get("assay"))
        body = f"""
          <div class="sp-summary">
            <div class="sp-stat"><div class="v">{result['n_supplements']}</div>
              <div class="l">Total</div></div>
            <div class="sp-stat"><div class="v" style="color:#2c7a30">{result['n_essential']}</div>
              <div class="l">Essential</div></div>
            <div class="sp-stat"><div class="v" style="color:#b48a00">{result['n_recommended']}</div>
              <div class="l">Recommended</div></div>
            <div class="sp-stat"><div class="v" style="color:#5a6772">{result['n_optional']}</div>
              <div class="l">Optional</div></div>
            <div class="sp-stat"><div class="v" style="color:#a32a2a">{result.get('n_avoid', 0)}</div>
              <div class="l">Avoid</div></div>
            <div class="sp-stat"><div class="v" style="color:#c2620a">{result.get('n_caution', 0)}</div>
              <div class="l">Caution</div></div>
            <div class="sp-stat"><div class="v">~${result['total_estimated_cost_usd_monthly']}</div>
              <div class="l">Est. monthly</div></div>
            <div class="sp-stat"><div class="v">{(result.get('stack_summary') or {}).get('by_basis', {}).get(BASIS_LAB, {}).get('n', 0)}</div>
              <div class="l">From measured labs</div></div>
            <div class="sp-stat"><div class="v">{(result.get('stack_summary') or {}).get('by_basis', {}).get(BASIS_GENOTYPE, {}).get('n', 0)}</div>
              <div class="l">Genotype association</div></div>
            <div class="sp-stat"><div class="v" style="color:#5f6670">{result.get('n_chip_gaps', 0)}</div>
              <div class="l">{_gap_tile_label}</div></div>
          </div>
          {''.join(sections)}
        """
    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Personalized Supplement Stack{(' — ' + _esc(file_label)) if file_label else ''}</title>
{_SUPP_CSS}</head><body><div class="sp-wrap">
<h1>Personalized Supplement Stack</h1>
<p style="color:#666">{_esc(result.get('notes',''))}</p>
{body}
<p style="margin-top:30px;color:#5f6670;font-size:0.85em">
Not medical advice. Genotype-selected doses are the GenomeLens catalog's general adult
ranges, not doses a genotype-guided trial set; lab-driven doses come from the cited
guidelines. Individual response varies. Confirm with serum labs before sustained
high-dose supplementation, and discuss with a physician if pregnant, breastfeeding,
under 18, or taking prescription medications.
</p>
</div></body></html>"""


# ── The supplement section of the MAIN report (report.html is the page a run opens) ─────────────────────────────

def render_report_section(result: dict, link: str = "supplements.html") -> str:
    """A compact section for report.html: the dashboard's when installed, else the classic one below. Always has id="supplements"."""
    try:
        from wellness import supplement_dashboard as _dash
        sec = _dash.render_report_section(result, link=link)
        if sec and 'id="supplements"' in sec:
            return sec
        if sec:
            return f'<div id="supplements">{sec}</div>'
    except Exception:
        import logging
        logging.getLogger(__name__).exception("supplement dashboard section failed; serving the classic section")
    return render_classic_report_section(result, link)


def render_classic_report_section(result: dict, link: str = "supplements.html") -> str:
    if not result or result.get("status") != "ok":
        why = f" ({_esc(result.get('reason'))})" if (result or {}).get("reason") else ""
        return ('<section class="supp-section" id="supplements"><h2>Supplement Stack</h2>'
                f'<p>No supplement stack could be built for this input{why}. That is not a finding that you need nothing.</p></section>')
    ss = result.get("stack_summary") or {}
    bb = ss.get("by_basis") or {}
    rows = []
    for t in POSITIVE_TIERS:
        for r in result["tiers"].get(t, []):
            conf = (r.get("lab_confirmation") or {}).get("text", "")
            rows.append(f"<tr><td><strong>{_esc(r['name'])}</strong><br><span style='color:#666;font-size:.85em'>{_esc(_priority_word(t, r))}</span></td>"
                        f"<td>{_esc(r['dose'])}<br><span style='color:#666;font-size:.85em'>{_esc(r['timing'])}</span>"
                        f"<br><span style='color:#5f6670;font-size:.8em'>Dose basis: {_esc(r.get('dose_basis', ''))}</span></td>"
                        f"<td>{_grade_badge(r)}{_esc(r.get('basis_label', ''))}"
                        + (f"<br><strong>{_esc(r['baseline_offer_label'])}</strong>" if r.get("baseline_offer_label") else "")
                        + f"<br><span style='color:#666;font-size:.85em'>{_esc(conf)}</span></td>"
                        f"<td>~${_esc(r.get('monthly_cost_usd', 0))}/mo<br><span style='color:#666;font-size:.8em'>{_esc(r.get('cost_basis', ''))}</span></td></tr>")
    warn = "".join(f"<li><strong>{_esc(r['name'])}</strong>: {_esc(r['reasoning'][:300])}</li>"
                   for t in (TIER_AVOID, TIER_CAUTION, TIER_INDICATED) for r in result["tiers"].get(t, []))
    sg = result.get("safety") or {}
    shown = {g: s for g, s in sg.items() if s["state"] != "not_triggered" or s.get("reading") == "carrier"}
    safety = (", ".join(f"{_esc(g)}: {_esc(_STATE_TEXT.get(s['state'], s['state']))}" for g, s in shown.items())
              + f" ({len(sg)} genes read; the others were read and the rule was not met)") if sg else ""
    return f"""<section class="supp-section" id="supplements" style="margin:28px 0">
<h2>Supplement Stack</h2>
<p style="color:#555">{result.get('n_supplements', 0)} product(s), about ${_esc(result.get('total_estimated_cost_usd_monthly', 0))}/month:
{bb.get(BASIS_LAB, {}).get('n', 0)} from measured labs, {bb.get(BASIS_GENOTYPE, {}).get('n', 0)} selected by genotype association (labeled on each row).
Whole-gene safety screen: {safety or 'not run'}. <a href="{_esc(link)}">Open the full supplement page →</a></p>
{f'<ul style="color:#8a1f1f">{warn}</ul>' if warn else ''}
{('<table style="border-collapse:collapse;width:100%;font-size:.92em"><tr><th align=left>Product</th><th align=left>Dose / timing</th>'
  '<th align=left>Basis</th><th align=left>Cost</th></tr>' + ''.join(rows) + '</table>') if rows else '<p>No products.</p>'}
<p style="color:#5f6670;font-size:.82em">{_esc(ss.get('cost_basis_note', ''))} Not medical advice; confirm with labs and a physician.</p>
</section>"""


def inject_report_section(report_html: str, result: dict | None, link: str = "supplements.html") -> str:
    """Put the supplement section into report.html: before the APOE section (near the top), else before </body>; and a
    Quick Navigation link. A report without the section reads as "no supplements", so a failure here still adds a stub."""
    if not result:
        return report_html
    try:
        sec = render_report_section(result, link)
    except Exception as e:                                       # pragma: no cover - defensive
        sec = f'<section id="supplements"><h2>Supplement Stack</h2><p>The section failed to render ({_esc(type(e).__name__)}); see {_esc(link)}.</p></section>'
    i = report_html.find('<section class="apoe-section')
    if i < 0:
        i = report_html.rfind("</body>")
    out = report_html + sec if i < 0 else report_html[:i] + sec + "\n" + report_html[i:]
    nav = "<a href='#quality-control' class='nl nl-pro'>Data quality and callability</a>"   # the main report's contents label (report/assemble.py)
    if nav in out and "href='#supplements'" not in out:
        out = out.replace(nav, nav + "\n  <a href='#supplements' class='nl nl-v5'>Supplement Stack</a>", 1)
    return out
