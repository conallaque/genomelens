# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Compound Heterozygosity & Gene-Gene Risk Amplification
------------------------------------------------------

Detects clinically meaningful multi-variant patterns that change risk
qualitatively beyond what any single variant implies:

  * MTHFR C677T + A1298C compound heterozygosity (methylation impairment)
  * HFE C282Y / H63D compound (atypical iron-overload risk)
  * Factor V Leiden + Prothrombin G20210A (additive thrombophilia)
  * Multiple 9p21 risk alleles + Lp(a) (compound CAD risk)
  * APOE-ε4 carriage × TOMM40 haplotype
  * Multi-hit Crohn's (NOD2 + ATG16L1 + IL23R)
  * Slow NAT2 + Null GSTM1 (carcinogen handling deficit)
  * High aromatase + Slow COMT (estrogen-driven cancer profile)
  * MTHFR + CBS + Folate / B12 cycle profile
  * Slow caffeine (CYP1A2 rs762551 CC) + Anxiety-prone ADORA2A
  * Slow ALDH2 + Fast ADH1B (acetaldehyde accumulation)
  * IL23R + IL6 + TNF anti-inflammatory consideration

Each finding combines specific risk-allele dosages and emits a clinical
interpretation with action items.
"""


import logging
from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    from pgx.contracts import InteractionsResult

logger = logging.getLogger(__name__)


def _gt(snps_df: pd.DataFrame, rsid: str) -> str | None:
    """Allele string via the canonical resolver, block-aware.

    THIS READ THE RAW COLUMN. On a block-compressed callset a homozygous-
    reference locus carries no genotype string -- it is silence inside a
    reference block -- so every wild-type locus in this panel read as
    untested. Every rule here is a *combination* rule: it fires only when
    two or more loci are jointly observed, so a single hidden wild-type
    locus suppresses the whole interaction. Suppressing an interaction
    warning is the failure direction that matters.

    Every locus in this module is a single-base substitution (checked
    against data/rsid_grch38_coordinates.tsv), so counting a letter inside
    the allele string is meaningful here; the resolver would return
    `genotype=None` for an indel and the callers treat that as untested.
    """
    if snps_df is None:
        return None
    from core.locus_resolution import resolve_locus
    try:
        obs = resolve_locus(snps_df, rsid)
    except Exception as exc:     # the locus resolver is a large subsystem: logged, not narrowed
        logger.warning("resolving %s failed (%s: %s); the locus is read as untested", rsid, type(exc).__name__, exc)
        return None
    s = str(obs.genotype or "").upper().replace(" ", "").replace("-", "")
    return s or None


def _dose(snps_df: pd.DataFrame, rsid: str, allele: str) -> int | None:
    # See core.allele_calls: the denylist admitted every two-character
    # no-call spelling, and NA/AN scored one copy of the A allele.
    from core.allele_calls import dose as _canonical_dose
    return _canonical_dose(_gt(snps_df, rsid), allele)


#: Whole-gene deletions this module has rules for but cannot call. The proxy
#: rsID is a LINKED MARKER, not the deletion: it can be in linkage
#: disequilibrium with the null allele in some populations and tells you
#: nothing about copy number in an individual.
_CNV_DEPENDENT_GENES = {
    "GSTM1": ("rs366631", "whole-gene deletion; the common null allele is the "
                          "absence of the gene, not a base change in it"),
    "GSTT1": ("rs4630", "whole-gene deletion; same class as GSTM1"),
}


def gene_copy_number(snps_df: pd.DataFrame, gene: str) -> tuple[None, str]:
    """Copy number for a deletion-defined gene, which is always unavailable.

    ALWAYS None, and that is the point. This module previously wrote
    `_dose(snps_df, "rs366631", "DEL")` to stand in for a GSTM1 null call.
    `_dose` counts a letter inside a two-character genotype string, so
    `"AG".count("DEL")` is 0 -- structurally, for every possible genotype.
    The value could never be anything but 0 or None, and the compound rule
    gated on `>= 1` was therefore dead code that had never fired.

    That is a benign failure only by accident. Had the expression worked as
    its author intended, it would have asserted a whole-gene deletion from a
    linked proxy SNP, which is precisely the unsupportable negative-to-
    positive leap the capability layer exists to prevent. `core.capabilities`
    already records CNVs as UNSUPPORTED; the defect was that this module
    encoded that fact as an arithmetic accident instead of consulting it.

    Returns (None, reason) so a caller cannot take the falsy value for a
    measured zero without also receiving the reason it is not one.
    """
    from core.capabilities import BY_NAME
    proxy, why = _CNV_DEPENDENT_GENES.get(gene, ("", "not a CNV-defined gene"))
    cap = BY_NAME.get("CNVs")
    state = cap.state.value if cap is not None else "unsupported"
    return None, (
        f"{gene} copy number is not assayed. The clinically relevant allele "
        f"is a {why}, and copy-number calling is {state} in this pipeline. "
        f"{proxy} is a linked proxy marker and cannot establish a deletion "
        f"in an individual." if proxy else why)


def detect_interactions(snps_df: pd.DataFrame) -> "InteractionsResult":
    """Detect the multi-variant patterns in one genotype table, one rule family at a time.

    Input: `snps_df`, the genotype table indexed by rsID. Each locus is read
    through `_dose`, which is block-aware and counts GRCh38 plus-strand
    letters; it returns None for a locus it cannot read.

    Output: a dict (`InteractionsResult`) with a list of finding-records,
    each describing a multi-variant pattern detected in the genotype data:
    `findings`, the rules that fired (title, severity, variants,
    interpretation, action), in the order the helpers below are called;
    `withheld`, the rules asked and not answerable because an input is not
    assayed (title, reason, resolved_inputs, missing_input,
    what_would_resolve_it); and the counts `n_withheld`, `n_findings`,
    `high_severity_count` and `moderate_severity_count`.
    """
    findings: list[dict] = []
    withheld: list[dict] = []

    # EVERY LETTER BELOW IS THE GRCh38 PLUS-STRAND ALLELE. `_dose` counts a
    # letter inside a plus-strand genotype and is not strand-aware. Five were
    # coding-strand letters on minus-strand genes until 2026-09-26 (MTHFR 677
    # and 1298, F5 Leiden, ADH1B His48, CYP1B1 Val432), so carriers read as
    # zero copies and CYP1B1 counted the Leu allele as "Val".

    c677t = _mthfr_findings(snps_df, findings)
    _hfe_findings(snps_df, findings)
    _thrombophilia_findings(snps_df, findings)
    _coronary_9p21_lpa_findings(snps_df, findings)
    _crohns_findings(snps_df, findings)
    gstm1, gstm1_why = _nat2_findings(snps_df, findings)
    _estrogen_metabolism_findings(snps_df, findings)
    _alcohol_findings(snps_df, findings)
    _caffeine_findings(snps_df, findings)
    _methylation_detox_findings(c677t, gstm1, gstm1_why, findings, withheld)
    _apoe_findings(snps_df, findings)

    return {
        "findings": findings,
        # Questions asked and not answerable. Distinct from findings that
        # were evaluated and did not fire: those are negatives, these are
        # not-assessed, and merging them manufactures reassurance.
        "withheld": withheld,
        "n_withheld": len(withheld),
        "n_findings": len(findings),
        "high_severity_count": sum(1 for f in findings if f["severity"] == "high"),
        "moderate_severity_count": sum(1 for f in findings if f["severity"] == "moderate"),
    }


def _mthfr_findings(snps_df: pd.DataFrame, findings: list[dict]) -> int | None:
    """MTHFR 677/1298 genotypes, reported at low severity, not actioned; returns the C677T dose."""
    # ── MTHFR 677 / 1298 ──────────────────────────────────────────────────────
    # REPORTED, NOT ACTIONED. These rules could not fire until the 2026-09-26
    # strand repair, and the advice they carried (methylfolate, B12, B2, P5P
    # doses; "high" severity) is not evidence-based: the ACMG practice
    # guideline recommends against MTHFR polymorphism testing (Hickey et al.
    # 2013, Genet Med, PMID 23288205), and randomized homocysteine lowering did
    # not reduce myocardial infarction (Cochrane 2017, PMID 28816346). The
    # genotype is reported at low severity with that guidance; the economics
    # already refuse it (econ.health_economics._MTHFR_NOT_VALUED).
    _MTHFR_ACTION = (
        "No genotype-specific action is recommended. The ACMG practice "
        "guideline (Hickey 2013, PMID 23288205) advises against MTHFR "
        "polymorphism testing, and lowering homocysteine with B vitamins did "
        "not reduce heart attacks in randomized trials (Cochrane 2017, PMID "
        "28816346). Standard folic acid advice before and during pregnancy "
        "applies to everyone regardless of genotype. A clinician may measure "
        "plasma homocysteine if there is a clinical reason.")
    c677t = _dose(snps_df, "rs1801133", "A")   # C677T; plus-strand G>A (gene on minus)
    a1298c = _dose(snps_df, "rs1801131", "G")  # A1298C; plus-strand T>G (gene on minus)
    if c677t is not None and a1298c is not None:
        if c677t == 2:
            findings.append({
                "title": "MTHFR C677T Homozygous (T/T)",
                "severity": "low",
                "variants": ["rs1801133 (677TT; plus strand AA)"],
                "interpretation": (
                    "Homozygous MTHFR 677TT lowers enzyme activity and can "
                    "raise plasma homocysteine modestly. Its association with "
                    "coronary disease is small (OR 1.16 in a meta-analysis, "
                    "null in North America) and it is not a thrombophilia "
                    "marker."
                ),
                "action": _MTHFR_ACTION,
            })
        elif a1298c == 2:
            findings.append({
                "title": "MTHFR A1298C Homozygous (C/C)",
                "severity": "low",
                "variants": ["rs1801131 (1298CC; plus strand GG)"],
                "interpretation": (
                    "Homozygous MTHFR 1298CC has a smaller effect on enzyme "
                    "activity than 677TT and no established clinical "
                    "consequence on its own."
                ),
                "action": _MTHFR_ACTION,
            })
        elif c677t >= 1 and a1298c >= 1:
            findings.append({
                "title": "MTHFR Compound Heterozygosity (C677T +/- + A1298C +/-)",
                "severity": "low",
                "variants": ["rs1801133", "rs1801131"],
                "interpretation": (
                    "One copy each of MTHFR C677T and A1298C. Enzyme activity "
                    "is reduced somewhat; no clinical outcome has been shown "
                    "to depend on this combination."
                ),
                "action": _MTHFR_ACTION,
            })
    return c677t


def _hfe_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """HFE C282Y homozygote, or the C282Y/H63D compound heterozygote."""
    # ── HFE compound heterozygosity ───────────────────────────────────────────
    c282y = _dose(snps_df, "rs1800562", "A")    # C282Y
    h63d = _dose(snps_df, "rs1799945", "G")     # H63D
    if c282y is not None and h63d is not None:
        if c282y == 2:
            findings.append({
                "title": "HFE C282Y Homozygous — Classical Hemochromatosis Risk",
                "severity": "high",
                "variants": ["rs1800562 (A/A)"],
                "interpretation": (
                    "Homozygous C282Y is the canonical hemochromatosis genotype. "
                    "Penetrance is incomplete — ~25–60% of homozygotes develop "
                    "iron overload symptoms; men more often than women. Untreated "
                    "iron overload damages liver, heart, joints, pancreas, "
                    "endocrine glands."
                ),
                "action": (
                    "Test serum ferritin and transferrin saturation NOW. If "
                    "elevated (ferritin >300 men / >200 women, TSat >45%), "
                    "see hematology or gastroenterology — therapeutic phlebotomy "
                    "is definitive treatment. Avoid iron supplements and high-dose "
                    "vitamin C with iron-rich meals. Limit alcohol (synergistic "
                    "liver toxicity). Periodic monitoring even if labs initially "
                    "normal."
                ),
            })
        elif c282y == 1 and h63d == 1:
            findings.append({
                "title": "HFE Compound Heterozygote (C282Y/H63D)",
                "severity": "moderate",
                "variants": ["rs1800562 (heterozygous)", "rs1799945 (heterozygous)"],
                "interpretation": (
                    "Compound heterozygosity carries mild-to-moderate iron loading "
                    "risk, particularly with co-factors (alcohol, hepatitis, "
                    "metabolic syndrome). Most carriers do NOT develop clinical "
                    "hemochromatosis but a meaningful minority do."
                ),
                "action": (
                    "Test serum ferritin and transferrin saturation. Periodic "
                    "monitoring (every 2–3 years) if normal; phlebotomy if "
                    "elevated. Limit alcohol; avoid iron supplements."
                ),
            })


def _thrombophilia_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """Factor V Leiden with prothrombin G20210A (multi-variant), or a Leiden heterozygote."""
    # ── Factor V Leiden + Prothrombin G20210A ─────────────────────────────────
    fvl = _dose(snps_df, "rs6025", "T")          # Factor V Leiden; plus-strand C>T
    prothrombin = _dose(snps_df, "rs1799963", "A")  # F2 G20210A
    if fvl is not None and prothrombin is not None and fvl + prothrombin > 0:
        if fvl == 2 or prothrombin == 2 or (fvl >= 1 and prothrombin >= 1):
            findings.append({
                "title": "Multi-Variant Thrombophilia (Factor V Leiden + Prothrombin G20210A)",
                "severity": "high",
                "variants": [
                    f"rs6025 (Factor V Leiden, dosage {fvl})",
                    f"rs1799963 (Prothrombin G20210A, dosage {prothrombin})",
                ],
                "interpretation": (
                    "Carriers of both Factor V Leiden and Prothrombin G20210A "
                    "have multiplicative VTE risk — heterozygote+heterozygote "
                    "is ~20× baseline VTE risk vs ~5× for FVL alone. Homozygous "
                    "FVL alone is ~80× baseline."
                ),
                "action": (
                    "INFORM ALL HEALTHCARE PROVIDERS — especially before any "
                    "surgery, pregnancy, or estrogen-containing hormone therapy "
                    "(birth control, HRT). Avoid prolonged immobilization "
                    "(long flights — compression stockings, hydration, walking). "
                    "See a hematologist to discuss prophylactic anticoagulation "
                    "in high-risk situations (post-surgery, pregnancy). NOT a "
                    "reason to take chronic anticoagulation in absence of clinical events."
                ),
            })
        elif fvl == 1:
            findings.append({
                "title": "Factor V Leiden Heterozygote",
                "severity": "moderate",
                "variants": ["rs6025 (A/G, dosage 1)"],
                "interpretation": (
                    "Single-copy Factor V Leiden — ~5–7× VTE risk vs background. "
                    "Most carriers never have a VTE event."
                ),
                "action": (
                    "Inform providers before surgery, pregnancy, hormonal "
                    "contraceptives. Compression stockings + hydration on long "
                    "flights. Discuss with hematologist if any VTE history "
                    "(personal or first-degree family)."
                ),
            })


#: THE 9p21 LOCUS IS ONE SIGNAL, NOT THREE (ledger E-101; the coordinator's ruling of 25 November 2026 on the project's delegation, the same defect class as E-061). rs10757278, rs1333049 and rs2383206 are
#: in strong linkage disequilibrium (an aggregate r2 of 0.5 or more in the European group of 1000 Genomes: `data/validation/prs_ld_clusters.json`), so adding their doses counted one locus three times,
#: and "three or more of six risk alleles" is a state about seven in ten people of European ancestry are in, the same as carrying one copy. The locus is read once: the copies (0 to 2) of the risk
#: allele at the lead SNP, or, when the lead SNP is not genotyped, at the first proxy that is.
_9P21_LEAD = ("rs1333049", "C")
_9P21_PROXIES = (("rs10757278", "G"), ("rs2383206", "G"))
_COPIES_IN_WORDS = {0: "no copy", 1: "one copy", 2: "two copies"}


def _chr9p21_copies(snps_df: pd.DataFrame) -> tuple[int | None, str | None]:
    """(copies of the 9p21 coronary risk allele, 0 to 2, and the rsID they were read at), or (None, None) when none of the locus's SNPs is genotyped."""
    for rsid, allele in (_9P21_LEAD, *_9P21_PROXIES):
        copies = _dose(snps_df, rsid, allele)
        if copies is not None:
            return copies, rsid
    return None, None


def _coronary_9p21_lpa_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """Two copies of the 9p21 risk allele together with an LPA risk allele are a compound coronary risk; one copy with an LPA allele is an informational line that says so."""
    copies, read_at = _chr9p21_copies(snps_df)
    lpa_a = _dose(snps_df, "rs10455872", "G")
    lpa_b = _dose(snps_df, "rs3798220", "C")
    lpa_total = sum(x for x in [lpa_a, lpa_b] if x is not None)
    if copies is None or lpa_total < 1:
        return
    variants = [f"{read_at} (9p21, {_COPIES_IN_WORDS[copies]})", "rs10455872/rs3798220 (LPA)"]
    if copies >= 2:
        findings.append({
            "title": "9p21 + Lp(a): Compound Coronary Risk",
            "severity": "high",
            "variants": variants,
            "interpretation": (
                "Two copies of the 9p21 coronary risk allele together with at least "
                "one LPA risk allele combine two of the strongest common-variant "
                "CAD pathways (9p21 vascular biology + Lp(a) atherogenicity). "
                "Effect on lifetime CAD risk is substantial and largely independent "
                "of LDL-C. The 9p21 locus is counted once: its correlated markers "
                "are one signal, not three."
            ),
            "action": (
                "Get a one-time Lp(a) blood test (mass or molar). If Lp(a) is "
                "elevated (>50 mg/dL or >125 nmol/L), aggressive control of all "
                "modifiable risk factors: ApoB <80 mg/dL, BP <120/80, no smoking, "
                "≥150 min aerobic + 2 resistance sessions/week. Consider coronary "
                "artery calcium scan at age 40–45. Emerging Lp(a)-lowering "
                "therapies (siRNA, antisense) are in late-stage trials."
            ),
        })
    elif copies == 1:
        findings.append({
            "title": "9p21 + Lp(a): one 9p21 risk copy with an LPA risk allele (informational)",
            "severity": "low",
            "variants": variants,
            "interpretation": (
                "You carry one copy of the 9p21 coronary risk allele together with at "
                "least one LPA risk allele. One 9p21 copy is a common state (about "
                "seven in ten people of European ancestry carry at least one), so it "
                "does not make the compound coronary finding, which needs two copies. "
                "This line is shown because the LPA allele is worth knowing about on "
                "its own."
            ),
            "action": (
                "A one-time Lp(a) blood test (mass or molar) is the useful next step "
                "for an LPA risk allele, whatever the 9p21 copy count. Standard "
                "risk-factor care applies; this line adds nothing beyond it."
            ),
        })


def _crohns_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """NOD2 and ATG16L1 risk alleles without the protective IL23R allele (multi-hit Crohn's)."""
    # ── Multi-hit Crohn's risk ────────────────────────────────────────────────
    nod2 = _dose(snps_df, "rs2066844", "T")
    atg16 = _dose(snps_df, "rs2241880", "G")
    il23r = _dose(snps_df, "rs11209026", "A")  # protective allele
    crohn_pos = (nod2 or 0) + (atg16 or 0)
    crohn_protect = (il23r or 0)
    if crohn_pos >= 2 and crohn_protect == 0:
        findings.append({
            "title": "Multi-Variant Crohn's Disease Risk (NOD2 + ATG16L1, no IL23R protection)",
            "severity": "moderate",
            "variants": ["rs2066844 (NOD2)", "rs2241880 (ATG16L1)", "rs11209026 (IL23R protective absent)"],
            "interpretation": (
                "Carriage of multiple Crohn's-susceptibility variants in "
                "innate-immune / autophagy pathways without the protective "
                "IL23R R381Q allele represents an elevated polygenic Crohn's "
                "background. Penetrance is low — most carriers never develop IBD."
            ),
            "action": (
                "Do NOT smoke (strongest modifiable Crohn's risk — smokers have "
                "~2× incidence and worse prognosis). Watch for chronic GI symptoms "
                "(diarrhea >4 weeks, blood, weight loss, perianal disease) — see "
                "gastroenterology promptly. Maintain healthy gut microbiome "
                "(fiber, fermented foods, limit unnecessary antibiotics). "
                "Mediterranean-style diet."
            ),
        })


def _nat2_findings(snps_df: pd.DataFrame, findings: list[dict]) -> tuple[None, str]:
    """NAT2 slow acetylator; returns the GSTM1 copy number (not assayed, so None) and why."""
    # ── Slow NAT2 + GSTM1/GSTT1 null ──────────────────────────────────────────
    nat2 = _dose(snps_df, "rs1495741", "A")  # A = fast acetylator allele; G/G = slow
    gstm1, gstm1_why = gene_copy_number(snps_df, "GSTM1")
    if nat2 is not None and nat2 == 0:  # G/G slow acetylator
        findings.append({
            "title": "NAT2 Slow Acetylator Phenotype",
            "severity": "moderate",
            "variants": ["rs1495741 (slow acetylator genotype)"],
            "interpretation": (
                "Slow NAT2 acetylation prolongs exposure to aromatic amines "
                "(from cigarette smoke, charred meat, certain industrial chemicals, "
                "hair dyes, sulfonamide drugs, isoniazid). Increases bladder "
                "cancer risk in smokers and altered drug metabolism (especially "
                "isoniazid for TB treatment, sulfonamide antibiotics)."
            ),
            "action": (
                "Do NOT smoke. Minimize charred/grilled meat. Mention slow-"
                "acetylator status if ever prescribed isoniazid (peripheral "
                "neuropathy risk; B6 supplementation) or sulfonamide antibiotics. "
                "Avoid aromatic-amine occupational exposures."
            ),
        })
    return gstm1, gstm1_why


def _estrogen_metabolism_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """COMT Met/Met (slow) with an active CYP1B1 allele (estrogen-metabolism profile)."""
    # ── Estrogen metabolism profile (Slow COMT + Active CYP1B1) ───────────────
    comt = _dose(snps_df, "rs4680", "A")          # Met allele (slow)
    cyp1b1_a = _dose(snps_df, "rs1056836", "C")   # Val allele (active); plus G=Leu, C=Val
    if comt is not None and comt == 2 and (cyp1b1_a or 0) >= 1:
        findings.append({
            "title": "Estrogen-Metabolism Profile: Slow COMT + Active CYP1B1",
            "severity": "moderate",
            "variants": ["rs4680 COMT Met/Met (slow)", "rs1056836 CYP1B1 (active)"],
            "interpretation": (
                "This combination favors accumulation of 4-hydroxyestrogens "
                "(from CYP1B1) and slow methylation/clearance (by COMT). 4-OH "
                "estrogens can generate DNA-damaging quinones. Of greatest "
                "interest for estrogen-driven cancer risk (breast, endometrial) "
                "in women; relevant for hormonal balance in men too."
            ),
            "action": (
                "Cruciferous vegetables (broccoli, Brussels sprouts, cabbage, kale) "
                "favor 2-OH over 4-OH estrogen pathways. DIM (diindolylmethane) "
                "from cruciferous vegetables. Limit alcohol (raises estrogen). "
                "Adequate magnesium and B-vitamin cofactors for COMT. Maintain "
                "healthy body composition. For women with strong breast-cancer "
                "family history, this profile is one of several inputs into "
                "screening intensity decisions."
            ),
        })


def _alcohol_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """ALDH2 deficiency, severe or partial, noting a fast ADH1B allele."""
    # ── ALDH2 + ADH1B (East Asian alcohol profile) ────────────────────────────
    aldh2 = _dose(snps_df, "rs671", "A")     # Lys/Lys = severe deficiency
    adh1b = _dose(snps_df, "rs1229984", "T") # His/His = fast first step; plus T=His, C=Arg
    if aldh2 is not None and aldh2 >= 1:
        findings.append({
            "title": (
                f"ALDH2 Deficiency — {'Severe (homozygous)' if aldh2 == 2 else 'Partial (heterozygous)'}"
                + (" + Fast ADH1B" if adh1b and adh1b >= 1 else "")
            ),
            "severity": "high" if aldh2 == 2 else "moderate",
            "variants": [
                f"rs671 ALDH2 (dosage {aldh2})",
                f"rs1229984 ADH1B (dosage {adh1b})" if adh1b is not None else "rs1229984 not called",
            ],
            "interpretation": (
                "ALDH2*2 carriers accumulate acetaldehyde — a known carcinogen — "
                "after alcohol consumption. Heterozygotes who drink have ~5× "
                "esophageal squamous cell carcinoma risk vs non-carriers; "
                "homozygotes typically cannot tolerate alcohol at all. Fast ADH1B "
                "accelerates ethanol→acetaldehyde, worsening the burden."
            ),
            "action": (
                "Homozygotes (A/A): essentially abstain from alcohol — flushing, "
                "tachycardia, nausea, and substantially elevated upper-GI cancer "
                "risk. Heterozygotes (G/A) who drink: minimize quantity and "
                "frequency; the cancer-risk premium for any-drinking is real. "
                "Avoid acetaldehyde-rich foods/drinks (some fermented products). "
                "Get screened for upper-GI symptoms."
            ),
        })


def _caffeine_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """CYP1A2 slow metabolizer with an anxiety-prone ADORA2A allele (caffeine profile)."""
    # ── Slow caffeine + anxiety-prone ADORA2A ─────────────────────────────────
    cyp1a2 = _dose(snps_df, "rs762551", "C")   # C = slow allele
    adora = _dose(snps_df, "rs5751876", "T")   # T = anxiety-prone
    if cyp1a2 is not None and cyp1a2 == 2 and adora is not None and adora >= 1:
        findings.append({
            "title": "Caffeine Profile: Slow Metabolizer + Anxiety-Prone Adenosine Receptor",
            "severity": "moderate",
            "variants": ["rs762551 CYP1A2 CC (slower)", f"rs5751876 ADORA2A (dosage {adora})"],
            "interpretation": (
                "Slow caffeine clearance (~50% slower than normal) combined with "
                "an anxiety-sensitive A2A adenosine receptor genotype increases "
                "risk of caffeine-induced anxiety, insomnia, palpitations, and "
                "in some studies elevated MI risk in slow metabolizers consuming "
                "high coffee intake."
            ),
            "action": (
                "Limit caffeine to <200 mg/day (~2 cups of brewed coffee). NONE "
                "after noon. Consider switching to decaf or tea. L-theanine "
                "200 mg can blunt caffeine-related anxiety in those who continue "
                "coffee. Note that pregnancy further slows CYP1A2 — caffeine "
                "metabolism becomes dramatically slower."
            ),
        })


def _methylation_detox_findings(c677t: int | None, gstm1: int | None, gstm1_why: str,
                                findings: list[dict], withheld: list[dict]) -> None:
    """MTHFR C677T with a GSTM1 null: withheld while GSTM1 copy number is not assayed."""
    # ── Methylation × Heavy Metal compound risk ───────────────────────────────
    # WITHHELD, NOT ABSENT. This rule needs a GSTM1 copy number and there is
    # none. It is recorded rather than skipped so the report can say the
    # question was asked and could not be answered -- silence here would read
    # as "no compound risk found", which is a claim nothing supports.
    if gstm1 is None and c677t is not None and c677t >= 1:
        withheld.append({
            "title": "Methylation × Detox Compound — MTHFR + GST Activity",
            "reason": gstm1_why,
            "resolved_inputs": [f"rs1801133 (MTHFR C677T) dose {c677t}"],
            "missing_input": "GSTM1 copy number",
            "what_would_resolve_it": (
                "a copy-number assay for GSTM1 — PCR or a read-depth CNV "
                "caller — reporting 0, 1 or 2 copies"),
        })
    if c677t and c677t >= 1 and (gstm1 or 0) >= 1:
        findings.append({
            "title": "Methylation × Detox Compound — MTHFR + GST Activity Concerns",
            "severity": "moderate",
            "variants": ["rs1801133 (MTHFR C677T)", "rs366631 (GSTM1 proxy)"],
            "interpretation": (
                "Combined impaired methylation (MTHFR) and reduced phase II "
                "conjugation (GSTM1 null) reduces both arsenic methylation/"
                "excretion and electrophile clearance. Together this is a less "
                "favorable detox profile for environmental toxin exposure."
            ),
            "action": (
                "Methylation support (methylfolate, methyl-B12, riboflavin). "
                "Phase II support — cruciferous vegetables daily (broccoli "
                "sprouts are particularly rich in sulforaphane). NAC 600 mg "
                "twice/day for glutathione precursor. Filter drinking water "
                "(activated carbon for organics; ideally also reverse osmosis "
                "if arsenic / heavy metals are a concern in your local water)."
            ),
        })


def _apoe_findings(snps_df: pd.DataFrame, findings: list[dict]) -> None:
    """APOE e4/e4, the highest-risk Alzheimer's genotype."""
    # ── APOE-ε4 carriage flag ─────────────────────────────────────────────────
    apoe_e4 = _dose(snps_df, "rs429358", "C")
    apoe_e2 = _dose(snps_df, "rs7412", "T")
    if apoe_e4 is not None and apoe_e2 is not None and apoe_e4 == 2:
        findings.append({
            "title": "APOE ε4/ε4 — Highest-Risk Alzheimer's Genotype",
            "severity": "high",
            "variants": ["rs429358 (C/C)", "rs7412 (C/C)"],
            "interpretation": (
                "~2% of the population carries two ε4 alleles, with ~8–12× "
                "lifetime Alzheimer's risk vs ε3/ε3. Also elevates cardiovascular "
                "risk and LDL cholesterol. ε4/ε4 does NOT mean Alzheimer's is "
                "certain — many carriers never develop it — but prevention "
                "is unusually high-value."
            ),
            "action": (
                "Daily aerobic exercise (≥150 min/week; reduces amyloid burden "
                "in trials). Mediterranean or MIND diet. 7–9 h sleep (deep "
                "sleep clears amyloid). Treat hypertension and dyslipidemia "
                "aggressively (BP <120/80, ApoB <80). Treat hearing loss "
                "early (hearing loss is a top modifiable AD risk). Avoid "
                "head trauma. Consider consulting a behavioral neurologist "
                "or AD-prevention clinic for personalized risk-reduction. "
                "Clinical trials of prevention agents are ongoing — eligible "
                "for some."
            ),
        })
