# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An economics consumer for the gene-detection screen: every one of its 62 conditions gets a labeled value or a specific reason (RC9 M-01, 2026-12-02).

Layer: L1 economics (totals). Producer: `risk.gene_detection.analyze_gene_detection` (stage 12, `gene_detection_result`). Consumers: the gene-detection
section's economics line (`report.gene_detection_html`) and the payload (`gene_detection_values`).

THE RULE: a condition is never silently dropped. For each key of `data/gene_detection/conditions.json` the answer is one of
  * VALUED: a condition with a detected pathogenic variant, whose gene the ClinGen table describes: the labeled estimate the ClinVar route would give the
    same gene and copy number (`econ.totals.unanchored_variants.estimate`), per the person's own zygosity, in no total;
  * VALUED_ELSEWHERE: the same finding is priced by another route of this report, named, and is not priced a second time here: a gene the ClinVar route
    already lists, and the two conditions supplement safety prices (HFE iron overload and G6PD deficiency);
  * REASON: the specific reason there is no value (not read in this run, nothing detected, only small benign variants, not fully assessed, no ClinGen
    relationship, a research-tier gene).
Nothing here is a total: every figure is a shown value, labeled, and added to nothing.
"""
from __future__ import annotations

import functools
import json
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

CONDITIONS_PATH = Path(__file__).resolve().parents[2] / "data" / "gene_detection" / "conditions.json"
VALUED, VALUED_ELSEWHERE, REASON = "valued", "valued_elsewhere", "reason"

#: the conditions the supplement-safety module prices (`wellness/supplement_safety.py`): never priced a second time here
SUPPLEMENT_SAFETY_CONDITIONS = {"hfe_hh": "iron supplementation is priced by supplement safety (iron overload risk)",
                                "g6pd_def": "oxidant-supplement and drug avoidance is priced by supplement safety (G6PD deficiency)"}
_DETECTED = ("pathogenic_detected", "genotype_detected")


@functools.cache
def condition_keys() -> tuple[str, ...]:
    """Every condition the screen reads, from its own data file: the 62 that each need a disposition."""
    return tuple(json.loads(CONDITIONS_PATH.read_text(encoding="utf-8"))["conditions"])


def clinvar_listed_genes(clinical_variants_result: Mapping[str, Any] | None) -> set[str]:
    """The genes the ClinVar route of this report lists with a finding (any bucket of the clinical-variants result): the guard against pricing a
    detected condition on the same gene a second time."""
    out: set[str] = set()
    for bucket in ((clinical_variants_result or {}).get("buckets") or {}).values():
        for f in bucket or ():
            if isinstance(f, Mapping) and f.get("gene"):
                out.add(str(f["gene"]).upper())
    return out


def _zygosity(c: Mapping[str, Any], row: Mapping[str, Any] | None) -> str | None:
    """The copy number to price: the variant row's own call, else what the condition's headline state and inheritance say."""
    z = str((row or {}).get("zygosity") or "").strip().lower()
    if z:
        return z
    state, inh = str(c.get("headline_state") or ""), str(c.get("inheritance") or "").upper()
    if state == "affected":
        return "homozygous" if inh.startswith("AR") else "hemizygous" if inh.startswith("XL") else "heterozygous"
    return "heterozygous" if state == "carrier" else None


def _reason(why: str) -> dict[str, Any]:
    return {"disposition": REASON, "reason": why}


def _value_for(c: Mapping[str, Any], wtp: float) -> dict[str, Any]:
    """The labeled estimate for one detected condition, or the reason it has none (the best figure over its detected variants)."""
    from econ.totals import unanchored_variants as uv
    table, defaults = uv._load(uv.INHERITANCE_PATH), uv._load(uv.DEFAULTS_PATH)
    if not table or not defaults:
        return _reason("the ClinGen inheritance table or the rare-disease defaults are not installed in this build, so no value is formed")
    rows = [r for r in c.get("attention") or () if isinstance(r, Mapping) and r.get("pathogenic")] or [None]
    best: dict[str, Any] | None = None
    reasons: list[str] = []
    for r in rows:
        gene = str((r or {}).get("gene") or "").upper() or next((str(g).upper() for g in c.get("genes") or ()), "")
        if not gene:
            continue
        est = uv.estimate(gene, table, defaults, wtp, zygosity=_zygosity(c, r))
        if est is None:
            continue
        if est.get("value_usd") is None:
            reasons.append(str(est.get("text") or ""))
        elif best is None or float(est["value_usd"]) > float(best["value_usd"]):
            best = est
    if best is not None:
        return {"disposition": VALUED, "label": best["label"], "value_usd": best["value_usd"], "text": best["text"], "basis": best["basis"],
                "flag": best.get("flag", "")}
    return _reason(reasons[0] if reasons else "no gene of this condition is described by the ClinGen table, so no value is formed")


def dispositions(gene_detection_result: Mapping[str, Any] | None, *, clinvar_genes: Iterable[str] = (), wtp: float | None = None) -> dict[str, dict]:
    """One disposition for every condition key, whatever the screen returned (it may be absent, unavailable or partial).

    `clinvar_genes` are the genes the ClinVar route of this report already lists with a finding: a detected condition on one of them is
    VALUED_ELSEWHERE, never priced twice."""
    if wtp is None:
        from econ.parameters import params
        wtp = float(params.value("wtp_per_qaly"))
    res = gene_detection_result or {}
    conds = res.get("conditions") or {}
    covered = {str(g).upper() for g in clinvar_genes}
    out: dict[str, dict] = {}
    for key in condition_keys():
        c = conds.get(key)
        if not res.get("available") or c is None:
            out[key] = _reason("not read in this run: " + str(res.get("reason") or "the gene-detection screen reads a variant file, and this run has none"
                                                              if not res.get("available") else "the screen returned no result for this condition"))
            continue
        status = str(c.get("status") or "")
        if status == "none_detected":
            out[key] = _reason("none detected, so there is no finding to value")
        elif status == "small_variants_only":
            out[key] = _reason("only small variants were read and none is pathogenic, so there is no finding to value")
        elif status == "not_assessed":
            out[key] = _reason("not fully assessed (" + str(c.get("not_assessed_reason") or "the file does not cover the gene") + "), so nothing is valued")
        elif status in _DETECTED:
            genes = {str(g).upper() for g in c.get("genes") or ()}
            if key in SUPPLEMENT_SAFETY_CONDITIONS:
                out[key] = {"disposition": VALUED_ELSEWHERE, "reason": SUPPLEMENT_SAFETY_CONDITIONS[key]}
            elif genes & covered:
                out[key] = {"disposition": VALUED_ELSEWHERE,
                            "reason": f"{', '.join(sorted(genes & covered))} is listed with its own value in the clinical-variants route of this report, so it is not priced twice"}
            else:
                out[key] = _value_for(c, wtp)
        else:
            out[key] = _reason(f"status {status or 'not stated'}: no value is formed")
        out[key]["status"] = status
    return out


__all__ = ["REASON", "SUPPLEMENT_SAFETY_CONDITIONS", "VALUED", "VALUED_ELSEWHERE", "clinvar_listed_genes", "condition_keys", "dispositions"]
