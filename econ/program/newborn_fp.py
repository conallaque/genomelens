# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The parents' quality-of-life burden of a false-positive newborn screen, on one footing across the eight models (P2.6, 2026-12-03).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the eight models (`newborn_mcad` ... `newborn_scid`), their PSA (`newborn_psa`) and the second-tier
optimizer (`second_tier`). A model counts "false positives" its own way (MCAD: screen positives that are not MCAD; PKU: positives less cases,
which includes mild hyperphenylalaninemia; SCID: presumptive positives; CF: positives less the cases found, carriers among them), and only
two of the eight charged the parents anything for one (Pompe 0.0005 QALY; MCAD zero, as Hamers did). This module puts them on one footing:

    referrals per 100,000 births  =  (cases the screen found + false positives) / N x 100,000      the infants sent for confirmatory testing
    extra QALY loss of an arm     =  false positives x max(0, parents x value per parent - the QALY loss the model already charged)

so a model that already charges the value (Pompe, at 0.0005) is never charged twice, and the figure is added BESIDE each model's own result:
the models' arms, the eight models' checks and the independent checker's oracles read the models, not this layer.

THE VALUE. Base 0.0005 QALY per false positive for one parent: the only printed per-false-positive QALY loss used in newborn-screening
cost-effectiveness models (Prosser 2010, PMID 20123779; Richardson 2021 Table 1, PMID 33281187), which rests on the only primary preference
study of parents who had a false positive (Prosser 2008, PMID 18762606: time trade-off 3.7 months mean, 0 median, disutility 0.003).
FLAG: one primary study (US, metabolic MS/MS, 2004-2006); the duration behind 0.0005 is not printed (Wright 2015 infers about two months,
PMID 25995075); the unit conversion of a one-time trade-off into a duration is questionable. Range 0 (Prosser's median; Venditti 2003 and Hamers
2012 base cases) to 0.0075 (Venditti's upper bound, 0.03 for three months, PMID 14595039); 0.0125 (Tiwana 2012's upper bound, PMID 22867769) is
a scenario. A two-parent family doubles the value (a scenario switch, `parents=2`). The event reading of the trade-off (0.08 to 0.31 QALY per
parent) is outlier-driven and not used; it would only show where false positives start to decide a result.

THE WORK-UP is not charged here a second time: each model's confirmatory-testing cost (`c_confirm`, `c_diag_screen`, `c_presumptive`)
already pays for it. The table of visits and tests per false positive (`WORKLOAD`) is the public record of what that cost stands for.
"""
from __future__ import annotations

import importlib
from typing import Any

from core import provenance_labels as pl

PER_PARENT = 0.0005
PER_PARENT_HIGH = 0.0075
PER_PARENT_SCENARIO = 0.0125
LABEL = "Research model: the parents' quality-of-life burden of a false-positive newborn screen; not a finding about any person"
CITE = ("Prosser LA et al., Pediatrics 2010;125(2):e286 (PMID 20123779) and Richardson JS et al., Genet Med 2021;23(4):758, Table 1 (PMID 33281187): "
        "0.0005 QALY per false positive, from the time trade-off of Prosser 2008, Arch Pediatr Adolesc Med 162(9):870 (PMID 18762606)")
FLAG = ("one primary study (US, metabolic MS/MS, 2004-2006); the duration behind 0.0005 is not printed (Wright 2015, PMID 25995075, infers about two "
        "months); range 0 to 0.0075 (Venditti 2003, PMID 14595039), scenario 0.0125 (Tiwana 2012, PMID 22867769)")
LABEL_VALUE = pl.PUBLISHED
LABEL_RANGE = pl.ESTIMATED
MODELS = ("mcad", "sma", "pompe", "krabbe", "xald", "pku", "cf", "scid")

#: what each model means by a false positive (its own counted quantity, for the table beside the normalized one)
NATIVE = {
    "mcad": "screen positives that are not MCAD: 1 minus the MS/MS specificity (A1), plus the genome's allelic false positives",
    "sma": "qPCR false positives (zero in the base case), plus the genome's allelic false positives; its referrals count the presymptomatic cases found",
    "pompe": "enzyme-screen positives that are not infantile-onset Pompe (carriers, pseudodeficiency), plus the genome's",
    "krabbe": "two-tier screen false positives (laboratory errors in the program counted), plus the genome's",
    "xald": "single-tier screen positives that are not X-ALD boys, plus the genome's",
    "pku": "screen positives less PKU cases (mild hyperphenylalaninemia and false positives together), plus the genome's",
    "cf": "screen positives less the cases found (carriers and false positives), plus the genome's",
    "scid": "presumptive screen positives (every one is referred), plus the genome's",
}

#: visits and tests per false positive (public record of what the confirmatory-testing cost stands for; not charged again here)
WORKLOAD = {
    "mcad": {"visits": (2, 2, pl.ESTIMATED), "note": "primary care plus metabolic clinic; Hall 2020 / Texas ACT pathway; 4 confirmatory tests (Derived); 15% closed by a repeat card"},
    "sma": {"visits": (2, 2, pl.ESTIMATED), "note": "primary care plus pediatric neurology; Massachusetts and Utah case reports; 2 tests (repeat card, SMN1/SMN2)"},
    "pompe": {"visits": (1, 2, pl.ESTIMATED), "note": "metabolic or genetics clinic, cardiology where an echo is done; Illinois protocol; 4 tests plus cardiac imaging; 36% resolved by a repeat card (Pennsylvania)"},
    "krabbe": {"visits": (1, 2, pl.ESTIMATED), "note": "specialty center plus counseling; Kwon 2018 (PMID 29391017); 3 tests (GALC enzyme, GALC DNA, psychosine)"},
    "xald": {"visits": (2, 2, pl.PUBLISHED), "note": "genetic counseling plus pediatric neurology (Minnesota protocol); 2 tests (VLCFA, ABCD1); 86% of borderline screens resolved by a repeat heel stick"},
    "pku": {"visits": (1.05, 1.05, pl.DERIVED_FROM_PUBLISHED), "note": "a primary-care repeat draw for 95%, a metabolic visit for 5% (Georgia); 95% resolved by the repeat card"},
    "cf": {"visits": (1, 1, pl.ESTIMATED), "note": "CF center sweat test (1.17 sweat tests per false positive, Dutch, Published); carriers get counseling (70.3%, New York)"},
    "scid": {"visits": (1, 2, pl.ESTIMATED), "note": "immunology clinic for flow cytometry, a repeat visit for about two thirds (Dutch assumptions, non-US)"},
}


def module(model: str) -> Any:
    return importlib.import_module(f"econ.program.newborn_{model}")


def charged_in_model(model: str, p: dict[str, Any] | None = None) -> float:
    """The QALY loss per false positive the model already charges (zero where it has no such input)."""
    mod = module(model)
    key = "fp_disutility"
    if p and key in p:
        return float(p[key])
    try:
        return float(mod.val(key))
    except (KeyError, ValueError, AttributeError, StopIteration):
        return 0.0


def referrals_per_n(row: dict[str, Any], n: float, births: float) -> float:
    """Infants referred for confirmatory testing per `n` births, from a row computed per `births`: the cases the screen found plus its false
    positives (zero where nobody is screened)."""
    if row.get("arm") == "A0":
        return 0.0
    found = row.get("found_by_screening", row.get("presymptomatic"))        # SMA reports the presymptomatic cases (a screen-found case already symptomatic at referral is not counted)
    return (float(found or 0.0) + float(row.get("false_positives") or 0.0)) * n / births


def extra_qalys(model: str, row: dict[str, Any], per_parent: float = PER_PARENT, parents: int = 1, p: dict[str, Any] | None = None) -> float:
    """The QALY loss to add to an arm: its false positives times the value, less what the model already charged (never negative)."""
    return float(row.get("false_positives") or 0.0) * max(0.0, parents * per_parent - charged_in_model(model, p))


def arms(model: str, per_parent: float = PER_PARENT, parents: int = 1, p: dict[str, Any] | None = None) -> dict[str, dict[str, Any]]:
    """Every arm of a model with the burden beside it: referrals, the model's own false-positive count, the extra QALY loss, and QALYs with it."""
    mod = module(model)
    out = {}
    for a in mod.ARMS:
        r = dict(mod.arm(a, p) if p else mod.arm(a))
        extra = extra_qalys(model, r, per_parent, parents, p)
        out[a] = {**r, "fp_native": float(r.get("false_positives") or 0.0), "fp_referrals_per_100k": referrals_per_n(r, 100_000.0, float(mod.N)),
                  "fp_extra_qalys": extra, "qalys_with_fp": float(r["qalys"]) - extra}
    return out


def delta(model: str, a: str, b: str, per_parent: float = PER_PARENT, parents: int = 1) -> dict[str, float]:
    """Arm a against arm b, with the model's own QALY difference and the one with the false-positive burden."""
    rows = arms(model, per_parent, parents)
    own = float(rows[a]["qalys"]) - float(rows[b]["qalys"])
    with_fp = float(rows[a]["qalys_with_fp"]) - float(rows[b]["qalys_with_fp"])
    return {"delta_qalys_model": own, "delta_qalys_with_fp": with_fp, "fp_effect": with_fp - own,
            "delta_referrals_per_100k": rows[a]["fp_referrals_per_100k"] - rows[b]["fp_referrals_per_100k"]}


def breakeven_per_parent(model: str, a: str = "A1", b: str = "A0") -> float | None:
    """The QALY loss per false positive (per family) at which arm a stops beating arm b at the engine's lambda, holding the model's own result:
    v* = c + (lambda x dQALY - dCost) / (lambda x dFP), c the loss the model already charged. None where a has no more false positives than b;
    a negative value means a does not beat b even with no burden at all."""
    mod = module(model)
    ra, rb = mod.arm(a), mod.arm(b)
    d_fp = float(ra.get("false_positives") or 0.0) - float(rb.get("false_positives") or 0.0)
    if d_fp <= 0:
        return None
    lam = float(mod.val("wtp"))
    inmb = lam * (float(ra["qalys"]) - float(rb["qalys"])) - (float(ra["cost"]) - float(rb["cost"]))
    return charged_in_model(model) + inmb / (lam * d_fp)


def table(per_parent: float = PER_PARENT, parents: int = 1) -> list[dict[str, Any]]:
    """One row per model and arm: the native count and the normalized referrals side by side, and the QALY effect."""
    rows = []
    for m in MODELS:
        for a, r in arms(m, per_parent, parents).items():
            rows.append({"model": m, "arm": a, "native_definition": NATIVE[m], "false_positives_native": r["fp_native"],
                         "referrals_per_100k": r["fp_referrals_per_100k"], "already_charged_per_fp": charged_in_model(m),
                         "extra_qalys": r["fp_extra_qalys"]})
    return rows


__all__ = [
    "CITE",
    "FLAG",
    "LABEL",
    "MODELS",
    "NATIVE",
    "PER_PARENT",
    "PER_PARENT_HIGH",
    "PER_PARENT_SCENARIO",
    "WORKLOAD",
    "arms",
    "breakeven_per_parent",
    "charged_in_model",
    "delta",
    "extra_qalys",
    "referrals_per_n",
    "table",
]
