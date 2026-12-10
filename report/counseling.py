# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Genetic Counseling Triggers
---------------------------

Automated detection of findings that, in clinical genetics practice,
warrant referral to a board-certified genetic counselor or
medical-genetics specialist.

Triggers reflect ACMG / NSGC / ClinGen / NCCN guidance for when
chip-based findings cross from 'informative' into 'professional review
warranted'.
"""


from typing import TYPE_CHECKING

from report.dosage import carries_risk_copies as _carries
from report.dosage import unsettled_reading as _unsettled
from risk.clinvar_condition_names import condition_display

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any


#: R3, 2026-11-28 (Dean et al., Genet Med 2023;25:100945, PMID 37515473, p. 2: NCCN guidelines "continue to state there is insufficient evidence to recommend
#: RRSO and to manage based on family history" for ATM or CHEK2, and "consistently stated there is insufficient evidence to recommend CRRM or BRRM"). The
#: same paper cites a survey in which 52% of such carriers had a risk-reducing mastectomy and 37% had their ovaries and tubes removed: not new data, not used here.
_NCCN_NO_SURGERY_ON_THE_GENE_ALONE = (
    " NCCN guidance finds the evidence insufficient to recommend risk-reducing mastectomy or removal of the ovaries and tubes on a CHEK2 or ATM result alone, "
    "and care follows family history (Dean 2023, Genet Med, PMID 37515473)."
)


def evaluate_counseling_triggers(
    tier1_results: "Sequence[Mapping[str, Any]]",
    apoe_genotype: str,
    pgx_results: "Mapping[str, Any]",
    prs_results: "Mapping[str, Any]",
    carrier_results: "Mapping[str, Any]",
    interactions_results: "Mapping[str, Any]",
) -> dict:
    """Aggregate counseling triggers from all analyses."""
    triggers: list[dict] = []

    # ── APOE ε4/ε4 ───────────────────────────────────────────────────────────
    if apoe_genotype == "E4/E4":
        triggers.append({
            "trigger": "APOE ε4/ε4 — highest-risk Alzheimer's genotype",
            "urgency": "Discuss within 6 months",
            "specialist": "Neurologist or AD-prevention clinic; consider genetic counselor",
            "reason": (
                "Lifetime AD risk substantially elevated. Pre-symptomatic counseling "
                "can address risk-disclosure preferences, insurance implications, "
                "and prevention planning."
            ),
        })

    # ── Hemochromatosis homozygous ───────────────────────────────────────────
    for entry in carrier_results.get("affected", []):
        if "C282Y" in entry.get("variant", ""):
            triggers.append({
                "trigger": "HFE C282Y/C282Y — classical hemochromatosis genotype",
                "urgency": "Within 1–3 months",
                "specialist": "Hepatologist or hematologist",
                "reason": (
                    "Test serum ferritin and transferrin saturation. If elevated, "
                    "evaluation for therapeutic phlebotomy. Periodic monitoring "
                    "if currently normal."
                ),
            })

    # ── Multiple thrombophilia variants ─────────────────────────────────────
    for f in interactions_results.get("findings", []):
        if "Thrombophilia" in f["title"] and f["severity"] == "high":
            triggers.append({
                "trigger": f["title"],
                "urgency": "Before any surgery, pregnancy, or hormone therapy",
                "specialist": "Hematologist",
                "reason": (
                    "Multi-variant thrombophilia with multiplicative risk. "
                    "Decisions about prophylactic anticoagulation in high-risk "
                    "situations require hematology input."
                ),
            })

    # ── Cancer-susceptibility genes: from the ClinVar screen only (RC7 D-A-300, 2026-12-02) ─────────────────────────────────
    # A hard-coded rsID tuple used to fire "Moderate-penetrance cancer-susceptibility variant detected ... Within 6 months" on any
    # carried copy of CHEK2 I157T, ATM D1853N (rs1801516) or BRCA1 S1613G (rs1799966). ClinVar classes the last two Benign (common
    # polymorphisms, minor-allele frequency tens of percent; BRCA1 by the ENIGMA expert panel), so about one European in three was sent
    # to cancer genetics on a benign allele, while a reviewed P/LP finding in an ACMG gene got the weaker "confirm first". A
    # cancer-genetics referral now comes only from the ClinVar screen's P/LP findings (`with_screen_triggers`), with urgency by the
    # evidence there.
    # ── TREM2 R47H ────────────────────────────────────────────────────────────
    for r in tier1_results:
        if r["rsid"] == "rs75932628" and _carries(r):
            triggers.append({
                "trigger": "TREM2 R47H carrier",
                "urgency": "Within 6 months",
                "specialist": "Neurologist or AD-prevention clinic",
                "reason": (
                    "Rare moderately-penetrant Alzheimer's risk variant. Comparable "
                    "in effect size to one APOE-ε4 allele. Pre-symptomatic counseling "
                    "and prevention planning are appropriate."
                ),
            })
            break

    # ── Pharmacogenomic high-impact phenotypes ──────────────────────────────
    pgx_actionable = pgx_results.get("actionable_findings", [])
    high_impact_drugs = {"Clopidogrel (Plavix)", "Codeine, Tramadol",
                        "Azathioprine, 6-Mercaptopurine, Thioguanine", "Warfarin",
                        "Tamoxifen (endocrine breast cancer therapy)", "Abacavir (HIV)"}
    high_impact_pgx = [a for a in pgx_actionable if any(d in a["drug"] for d in high_impact_drugs)]
    if high_impact_pgx:
        unique_genes = sorted({a["gene"] for a in high_impact_pgx})
        triggers.append({
            "trigger": f"High-impact pharmacogenomic phenotypes: {', '.join(unique_genes)}",
            "urgency": "Before initiating relevant medications",
            "specialist": "Clinical pharmacist, prescriber, or pharmacogenomics-trained clinician",
            "reason": (
                "Detected PGx phenotypes substantially alter drug choice or dose for "
                "high-impact medications. SHARE this report with prescribing clinicians. "
                "For HLA-B*57:01 specifically, confirm with direct HLA typing before "
                "any abacavir consideration."
            ),
        })

    # ── High-PRS findings ───────────────────────────────────────────────────
    high_prs = []
    panels = prs_results.get("panels", {})
    for name, p in panels.items():
        if p.get("result", {}).get("tier") == "High":
            high_prs.append(name)
    if high_prs:
        triggers.append({
            "trigger": f"High polygenic risk: {'; '.join(high_prs)}",
            "urgency": "Discuss with primary care; consider preventive-specialist referral",
            "specialist": "Primary care + condition-specific specialist (cardiology, oncology)",
            "reason": (
                "Top-decile polygenic risk for one or more conditions justifies "
                "discussion of enhanced screening or earlier preventive intervention. "
                "Polygenic risk should be integrated with family history and "
                "established clinical risk factors."
            ),
        })

    # ── Multi-variant FH possibility ────────────────────────────────────────
    cad_panel = panels.get("Coronary Artery Disease", {}).get("result", {})
    if cad_panel.get("tier") in ("Elevated", "High"):
        # Check for personal-action triggers around lipids
        has_lpa = any(r["rsid"] in ("rs10455872", "rs3798220") and _carries(r)
                      for r in tier1_results)
        if has_lpa:
            triggers.append({
                "trigger": "Lp(a) elevation likely + elevated CAD PRS",
                "urgency": "Within 3–6 months",
                "specialist": "Preventive cardiologist or lipidologist",
                "reason": (
                    "Lp(a) is an independent CV risk factor not lowered by statins. "
                    "Measure Lp(a) once (mass or molar). If elevated, aggressive "
                    "non-Lp(a) risk-factor control + monitoring; emerging "
                    "Lp(a)-targeted therapies (siRNA, antisense) are in late "
                    "trials and may be eligible options in the next 1–3 years."
                ),
            })

    # ── HV-03: a trigger locus the file did not settle is named, never silent ──
    # Each locus above fires only on a confirmed carrying count. A row the file could not settle (an estimate, "not interpreted", no
    # genotype) fires nothing and, until 2026-11-29, said nothing: the reader could not tell "not a carrier" from "not answered".
    _would = {"rs75932628": "neurology / AD-prevention counseling"}
    if cad_panel.get("tier") in ("Elevated", "High"):
        _would.update({"rs10455872": "preventive cardiology (Lp(a))", "rs3798220": "preventive cardiology (Lp(a))"})
    not_assessed = []
    for r in tier1_results:
        if r.get("rsid") in _would and not _carries(r):
            reading = _unsettled(r)
            if reading:
                not_assessed.append({"variant": f"{r.get('gene', '')} {r.get('variant_name', '')}".strip(), "rsid": r["rsid"],
                                     "reading": reading, "would_trigger": _would[r["rsid"]]})

    return {
        "triggers": triggers,
        "not_assessed": not_assessed,
        "n_triggers": len(triggers),
        "urgent_count": sum(1 for t in triggers if _is_urgent(t)),
    }


#: The ClinVar-screen buckets that justify a specialist on their own (HV-07); `carrier` and `uncertain_inheritance` stay on their own pages.
_SCREEN_TRIGGER_BUCKETS = {"actionable": "ACMG secondary-findings gene", "affected": "two copies in a recessive gene",
                           "possible_compound_het": "two variants in a recessive gene, phase unknown",
                           "dominant_risk": "one copy in a dominant or dual-mode gene", "xlinked": "X-linked gene"}


def _is_urgent(t: dict) -> bool:
    """A trigger counted on the "urgent" tile: within three months, or before a planned procedure."""
    u = t.get("urgency", "")
    return "Within 1" in u or "Before any" in u or "Within 3 months" in u


def _screen_urgency(stars) -> str:
    """URGENCY FOLLOWS THE EVIDENCE (RC7 D-A-300). A P/LP record with two or more ClinVar review stars (multiple submitters without
    conflict, an expert panel, or a practice guideline) gets a timed referral once an accredited laboratory has confirmed the variant;
    one with fewer stars is confirmed first and timed after."""
    try:
        if int(stars) >= 2:
            return "Within 3 months, once an accredited laboratory confirms the variant"
    except (TypeError, ValueError):
        pass
    return "Confirm in an accredited lab before acting"


def with_screen_triggers(counseling: "Mapping[str, Any] | None", clinical_variants: "Mapping[str, Any] | None",
                         gene_detection: "Mapping[str, Any] | None") -> "dict | None":
    """`counseling` plus a trigger for each ClinVar-screen finding in a bucket that warrants a specialist and each gene-detection condition
    with a pathogenic call (HV-07). Both screens run after the counseling stage, so the report joins them here; a run with neither returns
    `counseling` unchanged. Each trigger carries the finding's own interpretation text and the label "ClinVar review stars, not a diagnosis"."""
    extra: list[dict] = []
    for bucket, why in _SCREEN_TRIGGER_BUCKETS.items():
        for f in ((clinical_variants or {}).get("buckets") or {}).get(bucket) or []:
            stars = f.get("stars")
            gene = f.get("gene", "?")
            extra.append({
                "trigger": (f"{gene} {f.get('chrom', '?')}:{f.get('pos', '?')} {f.get('ref', '')}>{f.get('alt', '')}"
                            f" ({f.get('zygosity') or 'zygosity not given'}): {why}"),
                "urgency": _screen_urgency(stars),
                "specialist": "Board-certified genetic counselor or medical geneticist",
                "reason": (str(f.get("interpretation") or "")
                           + f" Condition: {condition_display(f.get('condition'), f.get('gene'))}. ClinVar review stars, not a diagnosis"
                           + (f" ({stars} star{'s' if stars != 1 else ''})." if stars is not None else ".")
                           + (_NCCN_NO_SURGERY_ON_THE_GENE_ALONE if gene in ("CHEK2", "ATM") else "")),
                "source": "ClinVar screen",
            })
    for c in ((gene_detection or {}).get("conditions") or {}).values():
        if c.get("status") == "pathogenic_detected":
            extra.append({
                "trigger": f"{c.get('short') or c.get('name')}: {c.get('headline', '')}",
                "urgency": "Confirm in an accredited lab before acting",
                "specialist": "Board-certified genetic counselor or medical geneticist",
                "reason": (f"{c.get('name', '')} ({', '.join(c.get('genes') or [])}). ClinVar review stars, not a diagnosis; "
                           "a whole-genome screen from a consumer file is not a clinical test."),
                "source": "gene detection",
            })
    if not extra:
        return dict(counseling) if counseling else counseling
    out = dict(counseling or {"triggers": [], "not_assessed": [], "n_triggers": 0, "urgent_count": 0})
    out["triggers"] = list(out.get("triggers") or []) + extra
    out["n_triggers"] = len(out["triggers"])
    out["urgent_count"] = sum(1 for t in out["triggers"] if _is_urgent(t))
    out["n_screen_triggers"] = len(extra)
    return out
