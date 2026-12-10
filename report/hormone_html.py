# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HTML for the hormone section, rendered from the payload and nothing else.

Status: used by validation scripts only; not on the production path (`validation/production_reachability.json`).

The renderer takes one argument. It has no access to markers, genotypes or
the reconciler, so it cannot introduce a finding the JSON does not carry --
parity in that direction is structural rather than asserted. The other
direction, silent omission, is controlled by
``hormone_payload.SUPPRESSED_IN_HTML``.
"""
from __future__ import annotations

from html import escape

from wellness.hormone_payload import SUPPRESSED_IN_HTML


def render_hormone_html(payload: dict) -> str:
    p = payload
    out = ["<section class='hormones'>",
           f"<h2>Hormones and genetics — {escape(str(p['sample_id']))}</h2>",
           f"<p>Subject sex: {escape(str(p['subject_sex']))}</p>"]

    out.append("<h3>Measured markers</h3><table><tr><th>Marker</th>"
               "<th>Label</th><th>Value</th><th>Unit</th>"
               "<th>Reference</th><th>Status</th><th>Provenance</th></tr>")
    for m in p["measured_markers"]:
        ref = ("—" if m["reference_low"] is None
               else f"{m['reference_low']}–{m['reference_high']}")
        out.append(
            f"<tr data-marker=\"{escape(m['canonical_id'])}\">"
            f"<td>{escape(m['canonical_id'])}</td>"
            f"<td>{escape(m['original_label'])}</td>"
            f"<td>{m['value']}</td><td>{escape(m['unit'])}</td>"
            f"<td>{escape(ref)}</td>"
            f"<td>{escape(m['abnormal'])}</td>"
            f"<td>{escape(m['provenance'])}</td></tr>")
    out.append("</table>")

    out.append("<h3>Genotypes</h3><table><tr><th>rsID</th><th>Build</th>"
               "<th>Coordinate</th><th>REF</th><th>ALT</th><th>Zygosity</th>"
               "<th>Dose</th><th>Evidence</th></tr>")
    for g in p["genotypes"]:
        out.append(
            f"<tr data-genotype=\"{escape(g['rsid'])}\">"
            f"<td>{escape(g['rsid'])}</td><td>{escape(g['build'])}</td>"
            f"<td>{escape(g['coordinate'])}</td><td>{escape(g['ref'])}</td>"
            f"<td>{escape(g['alt'])}</td><td>{escape(g['zygosity'])}</td>"
            f"<td>{g['effect_allele_dose']}</td>"
            f"<td>{escape(g['evidence'])}</td></tr>")
        if g["dosage_ambiguous"]:
            out.append("<tr><td colspan='8'>Dosage ambiguous: hemizygous "
                       "call; per-copy effect sizes do not transfer.</td></tr>")
        if g["refusal_reason"]:
            out.append("<tr><td colspan='8'>Refused: "
                       f"{escape(g['refusal_reason'])}</td></tr>")
    out.append("</table>")

    out.append("<h3>Reconciliation</h3>")
    for r in p["reconciliation"]:
        # data-id and data-trait make this block addressable, so parity
        # can be checked PER FINDING. A whole-document substring search
        # cannot tell rs1->CONCORDANT / rs2->DISCORDANT from the same two
        # states swapped between the rows: every string is present either
        # way. Mis-attribution is the failure this section is most exposed
        # to, and it was the one the checker could not see.
        out.append(
            f"<div class='recon' data-id=\"{escape(r['rsid'])}\" "
            f"data-trait=\"{escape(r['trait'])}\">"
            f"<strong>{escape(r['rsid'])} — {escape(r['trait'])}</strong>"
            f"<div>State: {escape(r['state'])}</div>"
            f"<div>Effect allele: {escape(str(r['effect_allele']))} "
            f"Expected direction: {escape(str(r['expected_direction']))} "
            f"Evidence tier: {escape(str(r['evidence_tier']))} "
            f"Sex applicability: {escape(str(r['sex_applicability']))}</div>"
            f"<div>{escape(r['reason'])}</div>"
            f"<div>{escape(r['state_meaning'])}</div>")
        if r["interpretation_limit"]:
            out.append("<div class='limit'>This is "
                       f"{escape(r['interpretation_limit'])}.</div>")
        out.append("</div>")

    pa = p["phenoage"]
    out.append("<h3>Biological age</h3>"
               f"<div>Status: {escape(str(pa['status']))}</div>")
    if pa["missing_inputs"]:
        out.append("<div>Missing inputs: "
                   f"{escape(', '.join(pa['missing_inputs']))}</div>")
    if pa["phenotypic_age"] is not None:
        out.append(f"<div>Phenotypic age: {pa['phenotypic_age']}</div>"
                   f"<div>Age acceleration: {pa['age_acceleration']}</div>")
    if pa["synthetic_inputs"]:
        out.append("<div>Synthetic inputs: "
                   f"{escape(', '.join(pa['synthetic_inputs']))}</div>")

    if p["missing_measurements"]:
        out.append("<h3>High-information missing measurements</h3><ul>"
                   + "".join(f"<li>{escape(t)}</li>"
                             for t in p["missing_measurements"]) + "</ul>")
    if p["refusals"]:
        out.append("<h3>Refused</h3><ul>" + "".join(
            f"<li>{escape(r['rsid'])} — {escape(r['trait'])}: "
            f"{escape(r['reason'])}</li>" for r in p["refusals"]) + "</ul>")
    if p["limitations"]:
        out.append("<h3>Limitations</h3><ul>" + "".join(
            f"<li>{escape(x)}</li>" for x in p["limitations"]) + "</ul>")

    out.append(f"<!-- suppressed by policy: "
               f"{escape(', '.join(sorted(SUPPRESSED_IN_HTML)))} -->")
    out.append("</section>")
    return "\n".join(out)
