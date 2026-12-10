# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Urologic common-variant markers (research use only)
===================================================

A genotype-based panel of COMMON variants that have been studied in association
studies of urologic traits. Coverage:

  • Overactive bladder (OAB) — ADRB3 Trp64Arg
  • Benign prostatic hyperplasia (BPH) & prostate cancer — SRD5A2 (V89L, A49T),
    8q24 (rs1447295, rs6983267), MSMB (rs10993994)
  • Kidney stones — CLDN14, SLC34A1, CASR
  • Testicular germ-cell cancer — KITLG (rs995030), SPRY4 (rs4324715)
  • Androgen binding — SHBG (rs1799941)
  • Bladder cancer and smoking — NAT2 slow acetylator (re-interpreted from
    detox.py for the urologic lens)

WHAT THIS PANEL IS NOT. The inherited conditions of the urinary tract, including
HOXB13 G84E (prostate cancer risk), cystinuria, hereditary kidney cancer and
polycystic kidney disease, are read from the whole genome by gene, against
ClinVar and a source-checked reading, in the "Urinary Tract Genetics" section
(risk/gene_detection, data/urologic). A common variant never makes a finding.

What changed on 2026-10-10 (docs/research/urologic/dossiers/g9_common_variants/notes.md,
the pre-registration's category-E rules):
  • CHRM3 rs2229870 is gone: dbSNP withdrew that rsID in 2016 and no study of it exists.
  • HOXB13 G84E is gone from this panel: it is read, with its sources, by the gene-level section.
  • The "PKD1 rs2072499" entry is gone: the registry places that variant in SLC25A44 on
    chromosome 1, not in PKD1 (chromosome 16).
  • No sentence of this panel states an effect size, a probability, a drug response, or an
    action keyed to a genotype, and no genotype is called protective. A
    published association is described as an association, in a named direction at most.
  • The loci other than ADRB3 have not yet been audited against the literature one by
    one (the audit of the ADRB3 and CHRM3 claims is in the g9 notes); their text is limited to
    what the registry and textbook physiology support and says so.

The output follows the same shape as ``metal_oxidative.py`` / ``gut_health.py``
(``{category, trait, gene, rsid, genotype, result, action, confidence, impact}``),
so it plugs into the existing renderer / cross-check tooling. Every SNP is
registered in the unified ``snp_registry``.
"""

from __future__ import annotations

import logging
import re as _re
from pathlib import Path as _Path

import pandas as pd

from core import snp_registry

logger = logging.getLogger(__name__)

CAT_BLADDER = "Bladder & Detrusor (OAB / continence)"
CAT_PROSTATE = "Prostate — BPH & Cancer Risk"
CAT_STONES = "Kidney Stones (Nephrolithiasis)"
CAT_TESTIS = "Testicular / Reproductive"
CAT_HORMONES = "Androgen & DHT Metabolism"

#: the one sentence every marker of this panel carries where an action used to be: a common-variant marker never has one
NOTE = ("No action follows from this marker. Common-variant markers have small effects, are not diagnostic, and do not predict "
        "what will happen to one person.")


def _gt(snps_df: pd.DataFrame, rsid: str) -> str | None:
    from core.locus_resolution import genotype_or_reference
    return genotype_or_reference(snps_df, rsid) or None


def _dose(snps_df, rsid, risk_allele, ref_allele):
    return snp_registry.risk_dose_from_df(
        snps_df, rsid, risk_allele=risk_allele, ref_allele=ref_allele)


def _finding(category, trait, gene, rsid, genotype, result, action,
             confidence, impact, evidence=""):
    return {
        "category": category, "trait": trait, "gene": gene, "rsid": rsid,
        "genotype": genotype or "—", "result": result, "action": action,
        "confidence": confidence, "impact": impact,
        "evidence": evidence or f"{rsid} genotype {genotype or '—'}",
    }


def _marker(category, trait, gene, rsid, snps, risk_allele, ref_allele, carried, common):
    """One marker: `carried` is the sentence when the studied allele is present, `common` when it is not. Impact is neutral either way (never a risk grade)."""
    d = _dose(snps, rsid, risk_allele, ref_allele)
    if d is None:
        return None
    gt = _gt(snps, rsid)
    return _finding(category, trait, gene, rsid, gt, carried if d >= 1 else common, NOTE, "low", "intermediate" if d >= 1 else "typical")


# ─── Bladder / OAB ────────────────────────────────────────────────────────────

def _adrb3_oab(snps):
    """ADRB3 Trp64Arg (rs4994, G = Arg64). Candidate-gene studies report an association with overactive-bladder symptoms; the results are inconsistent and no
    genome-wide study supports it (g9 notes, audit of the ADRB3 claims)."""
    return _marker(CAT_BLADDER, "ADRB3 Trp64Arg (overactive bladder, candidate gene)", "ADRB3", "rs4994", snps, "G", "A",
                   "Carries the ADRB3 Arg64 allele (rs4994 G). A few small candidate-gene studies have reported an association with overactive-bladder "
                   "symptoms, but the results are inconsistent and no genome-wide study has found it.",
                   "Common ADRB3 Trp64/Trp64 genotype at this marker.")


# ─── Prostate — BPH ───────────────────────────────────────────────────────────

def _srd5a2_bph(snps):
    """SRD5A2 V89L (rs523349, G = Leu89)."""
    return _marker(CAT_PROSTATE, "SRD5A2 V89L (5α-reductase-2)", "SRD5A2", "rs523349", snps, "G", "C",
                   "Carries the SRD5A2 Leu89 allele (rs523349 G). SRD5A2 encodes the enzyme that converts testosterone to DHT. This common variant has been "
                   "studied in association studies of prostate conditions; it is not a diagnostic marker.",
                   "Common SRD5A2 Val89 genotype at this marker.")


def _srd5a2_a49t(snps):
    """SRD5A2 A49T (rs9282858, A = Thr49). Rare."""
    return _marker(CAT_PROSTATE, "SRD5A2 A49T (5α-reductase-2)", "SRD5A2", "rs9282858", snps, "A", "G",
                   "Carries the SRD5A2 Thr49 allele (rs9282858 A), a rare variant of the enzyme that converts testosterone to DHT. It has been studied in "
                   "association studies of prostate cancer; it is not a diagnostic marker.",
                   "Common SRD5A2 Ala49 genotype at this marker.")


# ─── Prostate — Cancer ────────────────────────────────────────────────────────

def _prostate_8q24(snps):
    """8q24 rs1447295 (A) and rs6983267 (G): two common variants of a gene-poor region studied in prostate-cancer association studies."""
    d1 = _dose(snps, "rs1447295", "A", "C")   # A = studied allele
    d2 = _dose(snps, "rs6983267", "G", "T")   # G = studied allele
    if d1 is None and d2 is None:
        return None
    gt1 = _gt(snps, "rs1447295") or "—"
    gt2 = _gt(snps, "rs6983267") or "—"
    n = int((d1 or 0) + (d2 or 0))
    if n >= 2:
        result = ("Carries two of the 8q24 alleles studied in prostate-cancer association studies (rs1447295 A and/or rs6983267 G). These are common "
                  "variants of a region that holds no gene of its own, each with a small effect in those studies.")
    elif n == 1:
        result = ("Carries one of the 8q24 alleles studied in prostate-cancer association studies "
                  f"(rs1447295 {gt1}, rs6983267 {gt2}). These are common variants of a region that holds no gene of its own, each with a small effect in those studies.")
    else:
        result = "Carries neither of the two 8q24 alleles studied in prostate-cancer association studies at these markers."
    return _finding(CAT_PROSTATE, "8q24 prostate-cancer markers (rs1447295, rs6983267)", "8q24 region", "rs1447295", f"{gt1} / {gt2}",
                    result, NOTE, "low", "intermediate" if n >= 1 else "typical",
                    evidence=f"rs1447295 A-dose {d1}; rs6983267 G-dose {d2}")


def _msmb_prostate(snps):
    """MSMB rs10993994 (T): a common variant in the promoter of the MSMB gene."""
    return _marker(CAT_PROSTATE, "MSMB rs10993994 (prostate cancer, association studies)", "MSMB", "rs10993994", snps, "T", "C",
                   "Carries the MSMB rs10993994 T allele, a common variant in the promoter of the MSMB gene that has been studied in prostate-cancer "
                   "association studies.",
                   "Common MSMB genotype at this marker.")


# ─── Kidney stones ────────────────────────────────────────────────────────────

def _cldn14_stones(snps):
    """CLDN14 rs219780 (C)."""
    return _marker(CAT_STONES, "CLDN14 rs219780 (kidney stones, association studies)", "CLDN14", "rs219780", snps, "C", "T",
                   "Carries the CLDN14 rs219780 C allele. CLDN14 encodes claudin-14, a protein of the kidney's tight junctions that takes part in calcium "
                   "handling. This common variant has been reported in association studies of kidney stones.",
                   "Common CLDN14 genotype at this marker.")


def _slc34a1_stones(snps):
    """SLC34A1 rs4074995 (G)."""
    return _marker(CAT_STONES, "SLC34A1 rs4074995 (kidney traits, association studies)", "SLC34A1", "rs4074995", snps, "G", "A",
                   "Carries the SLC34A1 rs4074995 G allele. SLC34A1 encodes a phosphate transporter of the kidney's proximal tubule. This common variant "
                   "has been reported in association studies of kidney traits.",
                   "Common SLC34A1 genotype at this marker.")


def _casr_stones(snps):
    """CASR rs1042636 (Arg990Gly, G = Gly990)."""
    return _marker(CAT_STONES, "CASR R990G (kidney stones, association studies)", "CASR", "rs1042636", snps, "G", "A",
                   "Carries the CASR Gly990 allele (rs1042636 G). CASR encodes the calcium-sensing receptor. This common variant has been reported in "
                   "association studies of urinary calcium and kidney stones.",
                   "Common CASR Arg990 genotype at this marker.")


# ─── Testicular / reproductive ────────────────────────────────────────────────

def _kitlg_testicular(snps):
    """KITLG rs995030 (G)."""
    return _marker(CAT_TESTIS, "KITLG rs995030 (testicular germ-cell tumor, association studies)", "KITLG", "rs995030", snps, "G", "A",
                   "Carries the KITLG rs995030 G allele, a common variant reported in genome-wide association studies of testicular germ-cell tumor. "
                   "Such a tumor is uncommon, and this marker does not tell whether one will occur.",
                   "Common KITLG genotype at this marker.")


def _spry4_testicular(snps):
    """SPRY4 rs4324715 (C)."""
    return _marker(CAT_TESTIS, "SPRY4 rs4324715 (testicular germ-cell tumor, association studies)", "SPRY4", "rs4324715", snps, "C", "T",
                   "Carries the SPRY4 rs4324715 C allele, a common variant reported in genome-wide association studies of testicular germ-cell tumor. "
                   "This marker does not tell whether a tumor will occur.",
                   "Common SPRY4 genotype at this marker.")


# ─── Androgen / hormone metabolism ────────────────────────────────────────────

def _shbg_variant(snps):
    """SHBG rs1799941 (A)."""
    return _marker(CAT_HORMONES, "SHBG rs1799941 (sex-hormone-binding globulin)", "SHBG", "rs1799941", snps, "A", "G",
                   "Carries the SHBG rs1799941 A allele, a common variant that has been associated with higher blood levels of sex-hormone-binding "
                   "globulin (SHBG) in association studies. A blood test measures the level directly.",
                   "Common SHBG rs1799941 genotype at this marker.")


# ─── Bladder-cancer smoking amplifier (cross-referenced from detox) ───────────

def _nat2_bladder(snps):
    """NAT2 slow acetylator (*5/*6/*7), predicted from three common variants. Reused from detox.py for the urologic lens."""
    a5 = _dose(snps, "rs1801280", "C", "T")
    a6 = _dose(snps, "rs1799930", "A", "G")
    a7 = _dose(snps, "rs1799931", "A", "G")
    if a5 is None and a6 is None and a7 is None:
        return None
    slow = (a5 or 0) + (a6 or 0) + (a7 or 0)
    if slow >= 2:
        result = ("Predicted SLOW NAT2 acetylator, from three common NAT2 variants. NAT2 helps the body process aromatic amines, chemicals found in "
                  "tobacco smoke and some industrial dyes. In association studies, slow acetylator status has been linked to bladder cancer, mainly among "
                  "smokers. That is a population-level association, not a prediction for one person.")
        impact = "intermediate"
    elif slow == 1:
        result = "Intermediate NAT2 acetylator, between fast and slow, predicted from three common NAT2 variants."
        impact = "intermediate"
    else:
        result = "Predicted FAST or normal NAT2 acetylator, from three common NAT2 variants."
        impact = "typical"
    return _finding(CAT_BLADDER, "NAT2 acetylator status (bladder cancer, association studies)",
                    "NAT2", "rs1801280", _gt(snps, "rs1801280") or "—",
                    result, NOTE, "low", impact,
                    evidence=f"*5:{a5}, *6:{a6}, *7:{a7}")


# ─── Master analyzer ──────────────────────────────────────────────────────────

CATEGORY_ORDER = [CAT_BLADDER, CAT_PROSTATE, CAT_STONES, CAT_TESTIS, CAT_HORMONES]


def analyze_urologic(snps_df: pd.DataFrame) -> dict:
    analyzers = [
        _adrb3_oab, _nat2_bladder,
        _srd5a2_bph, _srd5a2_a49t, _prostate_8q24, _msmb_prostate,
        _cldn14_stones, _slc34a1_stones, _casr_stones,
        _kitlg_testicular, _spry4_testicular,
        _shbg_variant,
    ]
    findings: list[dict] = []
    for a in analyzers:
        try:
            r = a(snps_df)
            if r is not None:
                findings.append(r)
        except Exception as exc:
            logger.warning("the urologic analyzer %s failed (%s: %s); "
                           "its finding is left out", getattr(a, "__name__", a), type(exc).__name__, exc)
            continue

    by_category: dict[str, list[dict]] = {}
    for f in findings:
        by_category.setdefault(f["category"], []).append(f)

    # a common-variant marker is never "flagged": no impact word of this panel is a risk grade (kept so the keys other modules read stay)
    n_flagged = sum(1 for f in findings if f["impact"] in
                    ("reduced", "reduced-clearance", "higher-load"))
    return {
        "available": bool(findings),
        "n_findings": len(findings),
        "n_flagged": n_flagged,
        "findings": findings,
        "by_category": by_category,
        "categories": [c for c in CATEGORY_ORDER if c in by_category],
    }


# ── Registry cross-check ─────────────────────────────────────────────────────

def _scan_rsids_referenced() -> list[str]:
    src = _Path(__file__).read_text()
    return sorted(set(_re.findall(r'"(rs\d+)"', src)))


def audit_against_registry() -> dict[str, list[str]]:
    registered, missing = [], []
    for rsid in _scan_rsids_referenced():
        (registered if snp_registry.get(rsid) is not None else missing).append(rsid)
    return {"registered": registered, "missing": missing}
