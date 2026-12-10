# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Compile the urologic dossiers into one machine-readable evidence table and apply the pre-registered gate mechanically.

Reads docs/research/urologic/dossiers/*/records.json (+ the ROBO2 research-only record, + category-E loci), writes
data/urologic/gene_disease_evidence.json and docs/research/urologic/EVIDENCE_MATRIX.md. The gate is PREREGISTRATION.md sections 2, 3 and 5; it is
code here so that no record can be promoted by hand. Usage:  python3 -m tools.compile_urologic_evidence
"""
from __future__ import annotations
# Restructure Phase 6: `tools.compile_urologic_evidence` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.compile_urologic_evidence"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "compile_urologic_evidence", _sys.modules[__name__])

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOSSIERS = ROOT / "docs" / "research" / "urologic" / "dossiers"
OUT = ROOT / "data" / "urologic" / "gene_disease_evidence.json"
MATRIX = ROOT / "docs" / "research" / "urologic" / "EVIDENCE_MATRIX.md"

GRADES = ("DEFINITIVE", "STRONG", "MODERATE", "LIMITED", "EMERGING", "DISPUTED", "REFUTED", "EXCLUDED_ANIMAL_ONLY")
PRODUCTION_GRADES = ("DEFINITIVE", "STRONG", "MODERATE")
URINARY_BINS = ("defining", "common", "occasional", "late-stage", "rare")
NEURO_OK_BINS = ("defining", "common", "late-stage")      # PREREGISTRATION 5(d)
NON_NEURO_OK_BINS = ("defining", "common")                # 5(c) for categories B and D; the occasional bin was withdrawn by the project ruling of 2026-10-13 (D8)
F_G_OK_BINS = ("defining", "common")                      # categories F and G follow PREREGISTRATION section 5 AS WRITTEN: occasional or rare is "NOT routed"
NO_ECONOMIC_MODEL = "NO VALIDATED ECONOMIC MODEL CURRENTLY AVAILABLE"
RECORD_FILES = ("g1_urofacial_cholinergic", "g2_smooth_muscle_megacystis", "g3_hnf1b_pax2", "g4_robo2_vur_cakut", "g5_syndromic_cakut", "g6_hsp", "g7_autonomic_neuropathy",
                # second wave, 2026-10-09 (deviation D3); a group without a records.json yet is skipped. g12_cakut_syndromic_additions is deliberately NOT listed:
                # its research stopped at 7 of about 25 planned genes, GLI3 (Pallister-Hall versus Greig) and LRP4 need a variant-POSITION rule the engine does not have,
                # and RET mixes gain-of-function (MEN2) with loss-of-function (Hirschsprung) variants that an any-pathogenic rule would file under a urologic heading.
                "g10a_stones_metabolic", "g10b_stones_tubular", "g11a_prostate_urothelial_testis", "g11b_renal_cancer_wilms",
                "g13a_neurourologic_additions", "g13b_renal_ciliopathy")
LOCI_FILES = ("g9_common_variants", "g9b_panel_loci")


def _bin(rec: dict) -> tuple[str | None, str]:
    b = rec.get("urinary_feature_bin")
    if isinstance(b, dict):
        return b.get("bin"), str(b.get("figure") or "")
    return (b if b in URINARY_BINS else None), str(rec.get("urinary_feature_figure") or "")


def _tri(v) -> str:
    if isinstance(v, dict):
        v = v.get("value")
    if v in (True, "true", "True"):
        return "true"
    if v in (False, "false", "False"):
        return "false"
    return "unknown"


def _quality(rec: dict) -> str | None:
    q = rec.get("evidence_quality")
    q = q.get("value") if isinstance(q, dict) else q
    m = str(q or "").strip().lower()
    for word in ("high", "moderate", "low"):
        if m.startswith(word):
            return word
    return None


def gate(rec: dict) -> tuple[str, list[str]]:
    """(route, reasons). Routes: production_eligible | research_only. A record is eligible only when every reason list entry below is empty."""
    why: list[str] = []
    grade = rec.get("validity")
    if grade not in PRODUCTION_GRADES:
        why.append(f"validity {grade} is below MODERATE")
    if grade == "MODERATE" and _quality(rec) == "low":
        why.append("MODERATE grade on low-quality evidence (deviation D1: a MODERATE pair with low evidence quality is research-only)")
    b, _ = _bin(rec)
    cat = rec.get("category")
    if cat == "C":
        if b not in NEURO_OK_BINS:
            why.append(f"neuro-urologic pair needs urinary involvement defining/common/late-stage in a cited cohort; bin is {b}")
    elif cat in ("B", "D"):
        if b not in NON_NEURO_OK_BINS:
            why.append(f"urinary feature bin is {b}; a documented, quantified urinary phenotype is required")
    elif cat in ("F", "G"):
        # Deviation D5 (2026-10-10, supersedes D4 for F and G): the new categories F (stones, tubular disease) and G (urologic cancer predisposition) follow PREREGISTRATION section 5
        # as written, which routes only defining and common bins. The author ruled on 2026-10-13 (D8) that the same applies to B and D, so the
        # code now matches section 5 for every category.
        if b not in F_G_OK_BINS:
            why.append(f"feature bin is {b}; PREREGISTRATION section 5 routes only defining or common stone, tubular or cancer features (the owner ruled on 2026-10-13, D8, that the occasional bin does not route for any category)")
    elif cat == "E":
        why.append("category E is susceptibility evidence only")
    return ("production_eligible" if not why else "research_only"), why


def normalize(rec: dict, group: str) -> dict:
    b, fig = _bin(rec)
    route, why = gate(rec)
    inh = rec.get("inheritance")
    return {
        "gene": rec["gene"], "hgnc_id": rec.get("hgnc_id"), "disease": rec["disease"], "mondo_id": rec.get("mondo_id"), "omim_phenotype": rec.get("omim_phenotype"),
        "category": rec.get("category"), "inheritance": inh, "inheritance_notes": rec.get("inheritance_notes"),
        # a reader-facing inheritance label, only where a record names one: the engine still reads `inheritance` (E-342, SLC7A9)
        **({"inheritance_label": rec["inheritance_label"]} if rec.get("inheritance_label") else {}),
        "validity": rec.get("validity"), "validity_basis": rec.get("validity_basis"), "clingen_status": rec.get("clingen_status"), "panelapp_status": rec.get("panelapp_status"),
        "validity_reasoning": rec.get("validity_reasoning"),
        "disease_mechanism": rec.get("disease_mechanism"), "variant_mechanism": rec.get("variant_mechanism"), "mechanism_notes": rec.get("mechanism_notes"),
        "cnv_dominant": _tri(rec.get("cnv_dominant")), "cnv_figure": rec.get("cnv_dominant_figure") or rec.get("cnv_figure") or (rec.get("cnv_dominant") or {}).get("figure") if isinstance(rec.get("cnv_dominant"), dict) else rec.get("cnv_dominant_figure") or rec.get("cnv_figure"),
        "penetrance": rec.get("penetrance"), "expressivity_notes": rec.get("expressivity_notes"), "age_of_onset": rec.get("age_of_onset"),
        "urinary_phenotype": rec.get("urinary_phenotype"), "urinary_feature_bin": b, "urinary_feature_figure": fig,
        "can_present_as_urinary_only": rec.get("can_present_as_urinary_only"),
        "structural_abnormalities_expected": rec.get("structural_abnormalities_expected"), "neurologic_findings_expected": rec.get("neurologic_findings_expected"),
        "systemic_phenotype": rec.get("systemic_phenotype"), "hpo_terms": rec.get("hpo_terms"), "carrier_phenotype": rec.get("carrier_phenotype"),
        "strongest_source": rec.get("strongest_source"), "key_pmids": rec.get("key_pmids"), "evidence_year": rec.get("evidence_year"), "evidence_quality": rec.get("evidence_quality"),
        "negative_evidence": rec.get("negative_evidence"), "claims": rec.get("claims"), "notes": rec.get("notes"),
        "route": route, "route_reasons": why,
        # AR pairs: one P/LP allele is a carrier finding (PREREGISTRATION 6) unless a cited heterozygous phenotype exists.
        "single_allele_routing": "carrier_insufficient" if inh == "AR" else ("het_consistent" if inh == "AD" else "per_record"),
        "economics": NO_ECONOMIC_MODEL, "dossier": group,
    }


def build() -> dict:
    recs, research_only_extra = [], []
    for g in RECORD_FILES:
        p = DOSSIERS / g / "records.json"
        if not p.exists():
            continue
        for r in json.loads(p.read_text(encoding="utf-8")):
            recs.append(normalize(r, g))
    robo2 = DOSSIERS / "g4_robo2_vur_cakut" / "robo2_full_record_NOT_FOR_PRODUCTION.json"
    if robo2.exists():
        d = json.loads(robo2.read_text(encoding="utf-8"))
        for r in (d if isinstance(d, list) else [d]):
            n = normalize(r, "g4_robo2_vur_cakut")
            n["route"], n["route_reasons"] = "research_only", n["route_reasons"] or ["dossier marked NOT_FOR_PRODUCTION"]
            recs.append(n)
    excluded = []
    import csv
    for g in RECORD_FILES:
        p = DOSSIERS / g / "excluded.csv"
        if p.exists():
            with p.open(newline="", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    row["dossier"] = g
                    excluded.append(row)
    loci: list = []
    for g in LOCI_FILES:
        loci_p = DOSSIERS / g / "susceptibility_loci.json"
        if loci_p.exists():
            loci += json.loads(loci_p.read_text(encoding="utf-8"))
    for r in recs:
        assert r["validity"] in GRADES, (r["gene"], r["validity"])
    return {
        "schema": "genomelens-urologic-evidence/1", "preregistration": "docs/research/urologic/PREREGISTRATION.md",
        "sources_fetched": "2026-10-05 (ClinGen gene-validity download, PanelApp panels 234/165/567/568/85/846/725, HPO hp/releases/2026-09-01)",
        "records": recs, "excluded": excluded, "susceptibility_loci": loci,
    }


def matrix(doc: dict) -> str:
    lines = ["# Urologic evidence matrix (generated by tools/compile_urologic_evidence.py; do not edit by hand)", "",
             "| gene | disease | cat | inh | validity (basis) | mechanism | urinary bin | CNV-dominant | route |", "|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(doc["records"], key=lambda x: (x["route"] != "production_eligible", x["category"] or "", x["gene"])):
        vm = r.get("variant_mechanism") or {}
        est = [k for k, v in vm.items() if v == "established"] if isinstance(vm, dict) else []
        lines.append(f"| {r['gene']} | {str(r['disease'])[:70]} | {r['category']} | {r['inheritance']} | {r['validity']} ({r['validity_basis']}) | {', '.join(est) or 'see record'} | {r['urinary_feature_bin']} | {r['cnv_dominant']} | {r['route']} |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    doc = build()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")
    MATRIX.write_text(matrix(doc), encoding="utf-8")
    elig = sum(r["route"] == "production_eligible" for r in doc["records"])
    print(f"{len(doc['records'])} records ({elig} production_eligible), {len(doc['excluded'])} excluded rows, {len(doc['susceptibility_loci'])} category-E loci")
