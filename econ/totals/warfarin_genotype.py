# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The person-level value of genotype-guided warfarin dosing for one VKORC1 x CYP2C9 genotype, with CYP4F2 as a modifier (E-885, the project's "person level values", 2026-12-06).

Layer: L1 economics (totals). Consumers: `row_estimates.build` (kind "warfarin_person") and `projected_value.entry_for`, which shows it as the row's value, labeled Estimated, in no total. Economics
only: no dosing or recommendation text is read or written; the dose below is the published IWPC algorithm's prediction, used only as a measure of how far a genotype's dose sits from the usual one.

WHAT THE LITERATURE GIVES AND DOES NOT. No study prints a cost-effectiveness result or a QALY gain by VKORC1 x CYP2C9 genotype (Meckley 2010, Eckman 2009, Patrick 2009, You 2009/2012, Verhoef 2016 are all
averages over genotypes). What IS printed by genotype: (1) the warfarin dose each genotype needs (the IWPC algorithm, Klein 2009, PMID 19228618, whose coefficients CPIC prints in its 2017 supplement); (2) the time in therapeutic range (TTR) gain
of genotype-guided dosing against a clinical algorithm, STRATIFIED by how far the genotype's predicted dose is from the clinical algorithm's: GIFT (Gage 2017, PMID 28973620): +7.0 points (95% CI 3.4 to 10.6) where
the gap is 1.0 mg/day or more, +0.9 (-2.2 to 4.0) where it is under 1.0; COAG (Kimmel 2013, PMID 24251361): -1.1 (-6.2 to 4.0) and +0.5 (-3.7 to 4.8). So the benefit sits in the genotypes whose dose is far
from the usual one, which is also where the bleeding risk sits (ENGAGE AF-TIMI 48, Mega 2015, PMID 25769357: bleeding on warfarin, hazard ratio against normal responders 1.31 for sensitive and 2.66 for highly sensitive).

THE DOSE IS INTERNAL. The predicted dose only places a genotype in its gap stratum; no dose figure is printed or returned for display, and the row names only the larger-gap or smaller-gap stratum.

THE ESTIMATE. The published average value of the strategy (Meckley 2010, PMID 20014877: +0.003 QALY and +$162 including the test, 2007 USD, restated to 2026 dollars; the test, sunk for a sequenced genome, is removed as the
engine's `warfarin` decision does) is ALLOCATED over the genotypes in proportion to the pooled TTR gain of the genotype's gap stratum, so the average over the population's genotypes is exactly the published average:
value(g) = average x tau(g) / E[tau], tau = the inverse-variance pooled GIFT and COAG gain for the genotype's stratum (the standard errors come from the printed 95% intervals), then x the ten-year chance of a warfarin
prescription. EU-PACT is not pooled (its comparator was a fixed loading regimen, which flatters the gain). The gap is measured, as the trials measured it, between the genotype's predicted dose and the mean predicted dose over the ancestry's genotype
distribution (Hardy-Weinberg from CPIC's published allele frequencies), for a reference adult (65 years, 175 cm, 85 kg, no enzyme inducer or amiodarone); a CYP4F2 T carrier's dose is raised 8.3% (Danese 2012, PMID 23132553; CPIC rates the 5-10% increase optional). A missing gene is averaged over its
distribution and flagged. This is an allocation by stated assumption, not a measured result by genotype: the flag says so, and the population average is context only, never the person's figure.
"""
from __future__ import annotations

import itertools
import math
from typing import Any

from core import provenance_labels as pl

#: the IWPC pharmacogenetic algorithm (Klein 2009, PMID 19228618; coefficients as CPIC prints them in its 2017 supplement): square root of the weekly dose = 5.6044 - 0.2614 x age (decades) + 0.0087 x height (cm) + 0.0128 x weight (kg)
#: - the VKORC1 -1639 term - the CYP2C9 term (- 0.1092 for Asian ancestry). The reference adult below reproduces the 4.56 mg/day an independent calculation gets for VKORC1 A/G with CYP2C9 *1/*1 (age 65, 175 cm, 85 kg).
_IWPC_BASE = 5.6044 - 0.2614 * 6.5 + 0.0087 * 175 + 0.0128 * 85
_IWPC_VK = {"GG": 0.0, "GA": 0.8677, "AA": 1.6974}
_IWPC_C9 = {"*1/*1": 0.0, "*1/*2": 0.5211, "*1/*3": 0.9357, "*2/*2": 1.0616, "*2/*3": 1.9206, "*3/*3": 2.3312}
_IWPC_ASIAN = 0.1092
_CELLS = tuple(_IWPC_C9)
#: VKORC1's phenotype code in this program to the -1639 genotype it is made from (one A allele lowers expression: PM = AA, IM = GA, NM = GG)
VKORC1_FROM_CODE = {"PM": "AA", "IM": "GA", "NM": "GG"}
#: CPIC's allele frequencies by population (CPIC API population_frequency_view, weighted, 2026-12-06): CYP2C9 *2, *3 and VKORC1 -1639A
_FREQ = {"european": (0.1273, 0.0755, 0.4133), "east_asian": (0.0021, 0.0376, 0.8665)}
#: printed TTR gains, in percentage points with their 95% intervals, by the stratum of the predicted-dose gap (>= 1.0 mg/day, under 1.0)
_TTR = {"GIFT": {"high": (7.0, 3.4, 10.6), "low": (0.9, -2.2, 4.0)}, "COAG": {"high": (-1.1, -6.2, 4.0), "low": (0.5, -3.7, 4.8)}}
GAP_MG = 1.0
CYP4F2_DOSE_UP = 0.083
SOURCES = ("Meckley 2010 (PMID 20014877); GIFT, Gage 2017 (PMID 28973620); COAG, Kimmel 2013 (PMID 24251361); IWPC algorithm, Klein 2009 (PMID 19228618) as printed in the CPIC 2017 supplement (PMID 28198005); "
           "CYP4F2 adjustment, Danese 2012 (PMID 23132553); ENGAGE AF-TIMI 48, Mega 2015 (PMID 25769357)")


def predicted_dose(vk: str, c9: str, asian: bool = False) -> float:
    """The IWPC algorithm's predicted maintenance dose in mg/day for the reference adult."""
    return max(_IWPC_BASE - _IWPC_VK[vk] - _IWPC_C9[c9] - (_IWPC_ASIAN if asian else 0.0), 0.0) ** 2 / 7.0


def _hwe(q: float) -> tuple[float, float, float]:
    return (1 - q) ** 2, 2 * q * (1 - q), q * q


def _vk_dist(a: float) -> dict[str, float]:
    gg, ga, aa = _hwe(a)
    return {"GG": gg, "GA": ga, "AA": aa}


def _c9_dist(q2: float, q3: float) -> dict[str, float]:
    p = {"*1": 1 - q2 - q3, "*2": q2, "*3": q3}
    out = {c: 0.0 for c in _CELLS}
    for x, y in itertools.product(p, p):
        key = "/".join(sorted((x, y)))
        out[key] += p[x] * p[y]
    return out


def pooled_tau(stratum: str) -> tuple[float, float, float]:
    """The inverse-variance pooled TTR gain (points) of GIFT and COAG for a stratum, with its 95% interval."""
    num = den = 0.0
    for trial in _TTR.values():
        est, lo, hi = trial[stratum]
        se = (hi - lo) / 3.92
        num += est / se ** 2
        den += 1 / se ** 2
    m, se = num / den, math.sqrt(1 / den)
    return m, m - 1.96 * se, m + 1.96 * se


def _normalize(diplotype: str | None) -> str | None:
    if not diplotype or not isinstance(diplotype, str):
        return None
    a = sorted(str(diplotype).replace(" ", "").split("/"))
    return "/".join(a) if len(a) == 2 else None


#: CYP2C9's activity score to the diplotypes that carry it among the cells this module covers (CPIC's allele function: *1 = 1, *2 = 0.5, *3 = 0)
_C9_BY_SCORE = {2.0: ("*1/*1",), 1.5: ("*1/*2",), 1.0: ("*1/*3", "*2/*2"), 0.5: ("*2/*3",), 0.0: ("*3/*3",)}
_VK_BY_WORDS = (("high", "AA"), ("intermediate", "GA"), ("normal", "GG"))


def genotypes_from_summary(pgx_summary: dict | None) -> dict:
    """The called warfarin genotypes from the economics' own input (`findings["pgx_summary"]`, the per-gene projection the economics already reads): VKORC1 from its phenotype name
    (High, Intermediate, Normal Warfarin Sensitivity = AA, GA, GG), CYP2C9 from its activity score (the diplotypes that carry it). A gene that is Indeterminate, uncalled or outside the
    cells covered is absent. CYP4F2 is not in this summary: it is added where the program types it."""
    out: dict = {}
    vk = (pgx_summary or {}).get("VKORC1") or {}
    ph = str(vk.get("phenotype") or "").lower()
    if vk.get("callable_variants") and not vk.get("indeterminate") and "sensitivity" in ph:
        g = next((v for w, v in _VK_BY_WORDS if ph.startswith(w)), None)
        if g:
            out["VKORC1"] = g
    c9 = (pgx_summary or {}).get("CYP2C9") or {}
    score = c9.get("activity_score")
    if c9.get("callable_variants") and not c9.get("indeterminate") and score is not None:
        x = float(score) * 2
        cands = _C9_BY_SCORE.get(round(x) / 2) if abs(x - round(x)) < 1e-9 else None      # only the half-steps the covered diplotypes carry
        if cands:
            out["CYP2C9"] = cands
    return out


def start_value_usd(wtp: float) -> tuple[float, str]:
    """The strategy's published average per patient starting warfarin, test removed (sunk), in 2026 dollars: the engine's own `warfarin` decision."""
    from econ.totals.modeled_total import DECISIONS, restated_dcost
    d = DECISIONS["warfarin"]
    v = d.dqaly * wtp - restated_dcost(d)
    return v, (f"{d.dqaly:g} QALY x ${wtp:,.0f} per QALY plus the ${-restated_dcost(d):,.2f} of other cost saved (+$162 with the test, less the test's assumed $400, 2007 USD, restated to 2026 dollars)")


def person_value(*, vkorc1: str | None, cyp2c9: str | None, cyp4f2: str | None = None, ancestry: str | None = None, wtp: float,
                 p_rx: float | None = None) -> dict[str, Any] | None:
    """The person-level estimate for this genotype, or None where the label table does not cover it (a CYP2C9 allele other than *1, *2, *3; African ancestry; both genes uncalled).

    `vkorc1` is GG, GA or AA (or None); `cyp2c9` a diplotype such as "*1/*3" (or None); `cyp4f2` a diplotype or None. `p_rx` is the ten-year chance of a warfarin prescription (the engine's sourced figure when None)."""
    if p_rx is None:
        from econ.methods.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
        p_rx = float(PROPOSED_TEN_YEAR_P_RX["warfarin_dosing"])
    anc = str(ancestry or "european").lower().replace(" ", "_").replace("-", "_")
    flags: list[str] = [] if ancestry else ["ancestry is not stated: European allele frequencies stand in for the population average and the stratum"]
    if anc.startswith("african") or anc in ("black", "afr"):
        return None
    if anc not in _FREQ:
        flags.append(f"ancestry {ancestry} is not modeled: European allele frequencies stand in")
        anc = "european"
    q2, q3, qa = _FREQ[anc]
    c9d, vkd = _c9_dist(q2, q3), _vk_dist(qa)
    cands = [c for c in (_normalize(x) for x in ((cyp2c9,) if isinstance(cyp2c9, str) else tuple(cyp2c9 or ()))) if c]
    if any(c not in _CELLS for c in cands):
        return None
    dip = cands[0] if len(cands) == 1 else None
    if vkorc1 is not None and vkorc1 not in _IWPC_VK:
        return None
    if not cands and vkorc1 is None:
        return None
    carrier = bool(cyp4f2) and "*3" in str(cyp4f2).split("/") and True
    shift = 1 + CYP4F2_DOSE_UP if carrier else 1.0
    asian = anc == "east_asian"
    mean = sum(vkd[v] * c9d[c] * predicted_dose(v, c, asian) for v in _IWPC_VK for c in _CELLS)
    tau = {"high": pooled_tau("high"), "low": pooled_tau("low")}

    def tau_of(v: str, c: str, shifted: bool) -> float:
        dose = predicted_dose(v, c, asian) * (shift if shifted else 1.0)
        return tau["high" if abs(dose - mean) >= GAP_MG else "low"][0]

    mean_tau = sum(vkd[v] * c9d[c] * tau_of(v, c, False) for v in _IWPC_VK for c in _CELLS)
    vs = {vkorc1: 1.0} if vkorc1 else vkd
    if len(cands) > 1:               # the activity score fits more than one diplotype: weighted by their population frequency, flagged
        w = sum(c9d[c] for c in cands)
        cs = {c: c9d[c] / w for c in cands}
        flags.append("the CYP2C9 activity score fits " + " or ".join(cands) + ", so those diplotypes are weighted by their population frequency")
    else:
        cs = {dip: 1.0} if dip else c9d
    if vkorc1 is None:
        flags.append("VKORC1 is not called: its genotypes are averaged over the population distribution")
    if not cands:
        flags.append("CYP2C9 is not called: its diplotypes are averaged over the population distribution")
    t = sum(pv * pc * tau_of(v, c, True) for v, pv in vs.items() for c, pc in cs.items())
    start, start_basis = start_value_usd(wtp)
    value = start * p_rx * t / mean_tau
    if dip and vkorc1:
        dose = predicted_dose(vkorc1, dip, asian) * shift
        cls = "high" if abs(dose - mean) >= GAP_MG else "low"
        geno = (f"VKORC1 {vkorc1} with CYP2C9 {dip}: " + ("the larger-gap" if cls == "high" else "the smaller-gap") + " stratum (GIFT/COAG's stratification of genotypes by their distance from the usual)"
                + ("; CYP4F2 *3 carrier adjustment applied" if carrier else ""))
    else:
        geno = "the genotype averaged over what is not pinned down (an uncalled gene, or a CYP2C9 activity score that fits more than one diplotype)"
    tau_hi, tau_lo = tau["high"][0], tau["low"][0]
    flags.append("an allocation of the published average by stated assumption: no study prints a result by VKORC1 x CYP2C9 genotype, and COAG's own gain in the larger-gap stratum was not above zero "
                 f"(-1.1 points, 95% CI -6.2 to 4.0) while GIFT's was +7.0 (3.4 to 10.6); the pooled gains used are {tau_hi:.1f} and {tau_lo:.1f} points")
    flags.append("a cost-effectiveness result for this genotype does not exist; the population average (Meckley 2010) is context only and is not this person's figure")
    text = (f"Estimated person-level value of genotype-guided warfarin therapy for this genotype: about ${value:,.2f} "
            f"(${start:,.2f} per patient starting warfarin x {t / mean_tau:.2f} for this genotype's gap stratum x a {p_rx:g} ten-year chance of a warfarin prescription)")
    basis = (f"{geno}. Published average: {start_basis}; the average is allocated across genotypes by the pooled time-in-range gain of the genotype's gap stratum "
             f"(GIFT and COAG, inverse-variance pooled, {tau_hi:.1f} points in the larger-gap stratum, {tau_lo:.1f} in the smaller); allele frequencies from CPIC ({anc.replace('_', ' ')}). "
             f"Sources: {SOURCES}. FLAG: " + "; ".join(flags) + ". Not in any total")
    return {"kind": "warfarin_person", "genes": ["CYP2C9", "VKORC1"], "label": pl.ESTIMATED, "value_usd": round(value, 2), "start_value_usd": round(start, 2), "p_prescription_10y": p_rx,
            "relative_weight": round(t / mean_tau, 4), "text": text, "basis": basis, "flag": "; ".join(flags),
            "genotype": {"VKORC1": vkorc1, "CYP2C9": dip, "CYP4F2_star3_carrier": carrier}, "called": bool(cands and vkorc1)}


__all__ = ["VKORC1_FROM_CODE", "genotypes_from_summary", "person_value", "pooled_tau", "start_value_usd"]
