# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Emergency Medical Genetics Card
===============================

A standalone one-page HTML document with ONLY the clinically actionable
findings an emergency clinician needs to know. Designed to:
  * Print on a wallet card
  * Be screenshotted on a phone
  * Display in landscape on a tablet
Print-friendly CSS optimized for laser/inkjet output.

Items shown (in priority order):
  1. Severe drug contraindications (HLA-B*57:01 → abacavir; B*15:02 → carbamazepine;
     B*58:01 → allopurinol; A*31:01 → carbamazepine; DPYD → 5-FU; BCHE → succinylcholine)
  2. Bleeding / clotting disorders (Factor V Leiden, Prothrombin G20210A)
  3. Malignant hyperthermia / anesthesia risks
  4. G6PD deficiency (hemolytic triggers)
  5. CYP extremes (PM/UM for codeine, tramadol, clopidogrel, warfarin)
  6. Hemochromatosis status
  7. APOE ε4/ε4 (Alzheimer's awareness — informational for clinicians)
  8. High-significance carrier findings
  9. CIViC cancer-treatment evidence for a variant of a germline gene read in this file, at evidence level A or B only (optional local pack; a pointer to the
     guideline, never what to do: core/pgx_display_policy.py words it)

Items NOT shown: complex disease PRS, traits, ancestry — these aren't
emergency-relevant.
"""

from __future__ import annotations

import datetime as _dt
from typing import TYPE_CHECKING

from core.pgx_display_policy import (
    CANCER_TREATMENT_CATEGORY,
    cancer_treatment_card,
    display_text,
    hla_clinical_text,
    program_dose_figure,
)

#: The card's own list of what a G6PD-deficient person avoids. It prints as the one display policy gives it (DRUG-HIDE-01: the
#: pointer to the guideline); the finding's title and category still print.
G6PD_AVOID_TEXT = "AVOID: sulfa drugs (sulfamethoxazole), primaquine, dapsone, nitrofurantoin, fava beans, naphthalene mothballs."

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any


def _esc(s):
    if s is None:
        return ""
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def _filter_emergency_findings(
    carrier_result: Mapping[str, Any] | None,
    pgx_result: Mapping[str, Any] | None,
    pgx_sim_result: dict | None,
    hla_result: dict | None,
    interactions_result: dict | None,
    apoe_genotype: str | None,
    cancer_treatment_evidence: Sequence[Mapping[str, Any]] | None = None,
) -> list[dict]:
    """Pull actionable, emergency-relevant findings."""
    items: list[dict] = []

    # ── HLA drug hypersensitivities ──
    if hla_result:
        for a in hla_result.get("alleles", []):
            if a["status"] not in ("carrier (heterozygous)", "homozygous"):
                continue
            for label, text in a.get("clinical", []):
                if label.startswith("Drug"):
                    items.append({
                        "priority": 1,
                        "category": "Drug Contraindication",
                        "title": f"{a['allele']} — {label}",
                        # DRUG-HIDE-01: the allele's drug text goes through the one display policy (core/pgx_display_policy.py)
                        "detail": hla_clinical_text(a["allele"], label, a["status"], text),
                    })

    # ── PGx extremes ──
    if pgx_result:
        for gene, r in pgx_result.get("per_gene", {}).items():
            code = r.get("phenotype_code")
            if code not in ("PM", "UM", "POS"):
                continue
            items.append({
                "priority": 2,
                "category": "PGx Extreme",
                "title": f"{gene} {r.get('phenotype', '')}",
                "detail": ", ".join(d["drug"] for d in r.get("drug_recs", []) if d.get(code)),
            })

    # ── Quantitative PGx simulation flags ──
    if pgx_sim_result and pgx_sim_result.get("drugs"):
        for ds in pgx_sim_result["drugs"]:
            if ds["combined_ae_rr"] >= 2.5 or ds["combined_dose_factor"] == 0:
                # DRUG-HIDE-01: the simulation's dosing notes go through the one display policy; one line where they print alike.
                # Its dose factor is the program's own dosing and prints no figure (program_dose_figure); the adverse-event risk stays.
                notes = dict.fromkeys(display_text(g["gene"], ds["drug"], g.get("phenotype_code") or "", g.get("note"))
                                      for g in ds["gene_findings"])
                dose = program_dose_figure(ds["combined_dose_factor"])
                items.append({
                    "priority": 2,
                    "category": "Drug Response Alert",
                    "title": ds["drug"],
                    "detail": (
                        f"AE risk {ds['combined_ae_rr']}×" + (f", dose factor {dose}" if dose else "") + ". " +
                        "; ".join(n for n in notes if n)
                    ),
                })

    # ── Thrombophilia (from carrier or compound interactions) ──
    if carrier_result:
        for c in carrier_result.get("carriers", []) + carrier_result.get("affected", []):
            disease = c.get("disease", "").lower()
            if "thromboembolism" in disease or "thrombophilia" in disease:
                items.append({
                    "priority": 1,
                    "category": "Clotting Disorder",
                    "title": f"{c['gene']} {c['variant']} carrier",
                    "detail": c.get("affected_implication") if c.get("dosage") == 2 else c.get("carrier_implication"),
                })
            elif "g6pd" in disease:
                items.append({
                    "priority": 1,
                    "category": "Hemolytic Risk (G6PD)",
                    "title": f"G6PD deficiency — {c['variant']}",
                    "detail": display_text("G6PD", "sulfamethoxazole, primaquine, dapsone, nitrofurantoin", str(c.get("variant") or ""), G6PD_AVOID_TEXT),
                })
            elif "hemochromatosis" in disease and c.get("dosage") == 2:
                items.append({
                    "priority": 3,
                    "category": "Iron Overload Risk",
                    "title": f"HFE {c['variant']} homozygous",
                    "detail": "May have iron-overload phenotype. Avoid iron supplements and high-dose vitamin C with iron-rich meals.",
                })

    if interactions_result:
        for f in interactions_result.get("findings", []):
            if f["severity"] == "high" and "thrombophilia" in f["title"].lower():
                items.append({
                    "priority": 1,
                    "category": "Clotting Disorder",
                    "title": f["title"],
                    "detail": f["action"],
                })

    # APOE ε4/ε4
    if apoe_genotype == "E4/E4":
        items.append({
            "priority": 4,
            "category": "Informational — Genetic AD Risk",
            "title": "APOE ε4/ε4",
            "detail": "Highest-risk APOE genotype for Alzheimer's. Inform any new neurologist; consider risk-reduction discussion."
        })

    # CIViC cancer-treatment evidence (optional local pack): a variant of a germline gene read in this file, at evidence level A or B. Only the gene, the variant, the drug names
    # and the level are used; the policy module words the entry (a pointer to the guideline, nothing about what to do).
    for ev in cancer_treatment_evidence or ():
        title, detail = cancer_treatment_card(ev.get("gene", ""), ev.get("variant", ""), ev.get("drugs") or (), ev.get("level", ""), level_word=ev.get("level_word", ""))
        if title:
            items.append({"priority": 4, "category": CANCER_TREATMENT_CATEGORY, "title": title, "detail": detail})

    # Sort by priority
    items.sort(key=lambda x: x["priority"])
    return items


def build_emergency_card(
    file_label: str,
    file_hash: str,
    version: str,
    apoe_genotype: str | None = None,
    carrier_result: Mapping[str, Any] | None = None,
    pgx_result: Mapping[str, Any] | None = None,
    pgx_sim_result: dict | None = None,
    hla_result: Mapping[str, Any] | None = None,
    interactions_result: Mapping[str, Any] | None = None,
    report_link: str = "report.html",
    cancer_treatment_evidence: Sequence[Mapping[str, Any]] | None = None,
) -> str:
    items = _filter_emergency_findings(
        carrier_result, pgx_result, pgx_sim_result,
        hla_result, interactions_result, apoe_genotype,
        cancer_treatment_evidence,
    )

    if not items:
        items_html = (
            '<div class="ec-none">No emergency-relevant genetic findings detected. '
            'Routine clinical care applies.</div>'
        )
    else:
        cards = []
        for it in items:
            cls = {
                1: "ec-crit",
                2: "ec-warn",
                3: "ec-info",
                4: "ec-info",
            }.get(it["priority"], "ec-info")
            cards.append(f"""
<div class="ec-finding {cls}">
  <div class="ec-cat">{_esc(it["category"])}</div>
  <div class="ec-title">{_esc(it["title"])}</div>
  <div class="ec-detail">{_esc(it["detail"])}</div>
</div>
""")
        items_html = "".join(cards)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Emergency Medical Genetics Card</title>
<style>
*,*::before,*::after{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
  background:#fff;color:#1f2328;line-height:1.45;font-size:13.5px;
  padding:14mm 12mm}}
.ec-header{{border-bottom:3px solid #cf222e;padding-bottom:10px;margin-bottom:14px;
  display:flex;justify-content:space-between;align-items:flex-end;gap:12px}}
.ec-banner{{font-size:11px;font-weight:800;letter-spacing:.8px;text-transform:uppercase;
  color:#cf222e;background:rgba(207,34,46,.08);padding:6px 12px;border-radius:4px;
  border:1.5px solid #cf222e;display:inline-block;margin-bottom:6px}}
.ec-title-main{{margin:0;font-size:22px;font-weight:800;letter-spacing:-.3px;color:#1f2328;line-height:1.25}}
.ec-sub{{font-size:11px;color:#57606a;margin-top:3px}}
.ec-disclaimer{{background:#fff7e6;border-left:3px solid #d29922;padding:8px 12px;
  margin-bottom:14px;font-size:11px;line-height:1.55;color:#57606a;border-radius:3px}}
.ec-list{{display:flex;flex-direction:column;gap:8px}}
.ec-finding{{border-radius:5px;padding:8px 12px;border-left:4px solid #999;
  background:#f6f8fa;page-break-inside:avoid}}
.ec-crit{{border-left-color:#cf222e;background:#fff5f5}}
.ec-warn{{border-left-color:#d29922;background:#fff8e6}}
.ec-info{{border-left-color:#0969da;background:#f0f7ff}}
.ec-cat{{font-size:9.5px;font-weight:800;color:#57606a;text-transform:uppercase;
  letter-spacing:.4px;margin-bottom:2px}}
.ec-crit .ec-cat{{color:#cf222e}}
.ec-warn .ec-cat{{color:#835800}}
.ec-info .ec-cat{{color:#0969da}}
.ec-title{{font-size:14px;font-weight:700;margin-bottom:3px;color:#1f2328}}
.ec-detail{{font-size:12px;color:#57606a;line-height:1.55}}
.ec-none{{padding:14px;background:#f6f8fa;border-radius:5px;color:#57606a;font-size:12px}}
.ec-footer{{margin-top:18px;padding-top:10px;border-top:1px solid #d0d7de;
  font-size:10px;color:#5f6670;display:flex;justify-content:space-between;gap:12px;
  flex-wrap:wrap}}
.ec-footer code{{font-family:"SF Mono",Consolas,monospace;font-size:9px}}
@media print {{
  body {{padding:8mm 8mm}}
  .ec-finding {{box-shadow:none;border:1px solid #999;border-left-width:4px}}
}}
</style>
</head>
<body>

<div class="ec-header">
  <div>
    <div class="ec-banner">⚠ Show to Emergency Medical Personnel</div>
    <h1 class="ec-title-main">Emergency Medical Genetics Card</h1>   <!-- E-326: the page's one h1, drawn as before -->
    <div class="ec-sub">Generated {_dt.datetime.now().strftime("%B %d, %Y")} · {_esc(version)}</div>
  </div>
  <div style="text-align:right;font-size:10px;color:#5f6670">
    See full report: <code>{_esc(report_link)}</code>
  </div>
</div>

<div class="ec-disclaimer">
<strong>Clinically actionable genetic findings only.</strong> This card is not a
substitute for clinical judgment. Pharmacogenomic and HLA proxies from a
consumer SNP array should be CONFIRMED by clinical testing before use in
prescribing — particularly for HLA-mediated drug hypersensitivity decisions.
</div>

<div class="ec-list">
{items_html}
</div>

<div class="ec-footer">
  <span>Source file: <code>{_esc(file_label)}</code></span>
  <span>File hash (SHA256, first 16): <code>{_esc(file_hash)}</code></span>
</div>

</body>
</html>"""
