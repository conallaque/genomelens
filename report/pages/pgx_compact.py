# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacogenomics section's lead as one compact table, for the professional report (Lane E, E7; the coordinator's ruling of 2026-11-25).

Layer: L3 presentation. The full section runs to a third of the comprehensive report because its folds print open: a card for each of the genes, each
with a variant table and every drug's recommendation for every phenotype, then the drug-database list. The professional report meets the review's length
(20 to 40 pages) by changing how this section prints, never by dropping a finding: its lead is this table, one row for each finding of a gene (gene,
genotype read, phenotype, finding, verdict, evidence grade) and its folds stay in the page, collapsed in print.

Every row is read from the engine's own fields, never from the wording of a recommendation: a drug is "dosing may change" where the engine lists the pair
as an actionable finding, "not read" where the gene's call is indeterminate, and "no change listed" where the gene was read and the guideline lists none for
the person's phenotype (the same rule as the drug-by-gene grid, `drug_gene_cells`)."""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from core import evidence_hierarchy as _eh
from core.pgx_display_policy import display_text, guideline_citation, hidden_drug_text
from report.components.html import _confidence_badge, _esc
from report.components.provenance_label import label_html


def _genotype_cell(res: Mapping[str, Any]) -> str:
    """The defining variants read at this gene, with how many were typed (the whole list is in the gene's folded card)."""
    calls = [v for v in res.get("variant_calls") or [] if v.get("called")]
    typed = f"{res.get('callable_variants', len(calls))} of {res.get('total_variants', len(res.get('variant_calls') or []))} defining variants typed"
    if not calls:
        return f"none typed<br><small>{_esc(typed)}</small>"
    reads = []
    for v in calls:
        star = _esc(str(v.get("star_allele") or v.get("rsid") or "?"))
        dose = v.get("dosage")
        copies = "" if dose is None else f", {dose} cop{'y' if dose == 1 else 'ies'}"
        reads.append(f"{star}: {_esc(str(v.get('genotype') or ''))}{copies}")
    return "<br>".join(reads) + f"<br><small>{_esc(typed)}</small>"


def _phenotype_cell(res: Mapping[str, Any]) -> str:
    """The phenotype, its activity score, and the short flags of what the call does not cover (their full text is in the gene's folded card)."""
    pheno = f'<span class="pgx-pheno {_esc(str(res.get("phenotype_class") or ""))}">{_esc(str(res.get("phenotype") or "not assessed"))}</span>'
    if res.get("phenotype_estimated") and res.get("phenotype_label"):
        pheno += f" {label_html(str(res['phenotype_label']), 'CPIC definitions read at every defining site')}"
    if res.get("activity_score") is not None and not res.get("indeterminate"):
        pheno += f"<br><small>activity score {_esc(str(res['activity_score']))} (baseline {_esc(str(res.get('baseline_activity')))})</small>"
        if res.get("activity_score_source_line"):
            pheno += f"<br><small>{_esc(str(res['activity_score_source_line']))}</small>"
    flags = []
    if res.get("incomplete_note"):
        flags.append("incomplete call")
    if res.get("um_caveat"):
        flags.append("ultrarapid status not assessed")
    if res.get("structural_status") and res.get("structural_status") != "RESOLVED_FROM_READS":
        flags.append("copy number not assessed")
    if res.get("coverage_caveat"):
        flags.append("guideline alleles only partly typed")
    if flags:
        pheno += f"<br><small>{_esc('; '.join(flags))}</small>"
    # HV-09 and HV-04, printed in the table (the gene cards' folds do not print in this edition).
    if res.get("typed_sites_line"):
        pheno += (f"<br><small>{_esc(str(res['typed_sites_line']))}</small> "
                  f"{label_html(str(res.get('typed_sites_label')), str(res.get('typed_sites_basis') or ''))}")
    # The compact edition keeps each estimate's line and label with a short source; the full basis sentence is in the full PGx section's card (the compact section's print-page limit).
    if res.get("expected_activity_line"):
        pheno += (f"<br><small>{_esc(str(res['expected_activity_line']))}</small> "
                  f"{label_html(str(res.get('expected_activity_label')), 'CPIC allele function and frequency tables')}")
    # E-455: the estimate beside a diplotype CPIC declines to translate.
    for _k in ("estimated_activity", "tag_allele_chance"):
        if res.get(f"{_k}_line"):
            pheno += (f"<br><small>{_esc(str(res[f'{_k}_line']))}</small> "
                      f"{label_html(res[f'{_k}_label'], res.get(f'{_k}_basis'))}")
    if res.get("reference_estimate_line"):          # a call read from a variants-only whole-genome VCF: the estimate and why it is one
        pheno += f"<br><small>{_esc(str(res['reference_estimate_line']))}</small> {label_html(str(res.get('reference_estimate_label')), 'absent records read as reference')}"
    # E-272: the compact edition carries the masked score's arithmetic too, with its label and a short source.
    if res.get("masked_activity_line"):
        pheno += (f"<br><small>{_esc(str(res['masked_activity_line']))}</small> "
                  f"{label_html(str(res.get('masked_activity_label')), 'CPIC diplotype table')}")
    # E-273: the compact edition carries the unresolved-phase caveat and the chance of the rarer reading.
    if res.get("phase_caveat"):
        pheno += f"<br><small><strong>Phase not resolved.</strong> {_esc(str(res['phase_caveat']))}</small>"
        if res.get("phase_chance_line"):
            pheno += (f"<br><small>{_esc(str(res['phase_chance_line']))}</small> "
                      f"{label_html(str(res.get('phase_chance_label')), 'CPIC allele frequencies')}")
    if res.get("untested_chance_line"):
        pheno += (f"<br><small>{_esc(str(res['untested_chance_line']))}</small> "
                  f"{label_html(str(res.get('untested_chance_label')), 'CPIC allele frequency tables')}")
    if res.get("untested_line"):
        pheno += f"<br><small>{_esc(str(res['untested_line']))} Source: {_esc(str(res.get('untested_source') or ''))}</small>"
    return pheno


def _guideline_grade(guideline: str) -> str:
    return _eh.badge_html(_eh.Grade(_eh.GUIDELINE, "a pharmacogenomic guideline for your phenotype",
                                    f"the {guideline or 'CPIC or DPWG guideline'} applies to your phenotype"), show_basis=False)


def _not_read_grade(res: Mapping[str, Any]) -> str:
    return _eh.badge_html(_eh.Grade(_eh.INSUFFICIENT, "the gene could not be called from this file",
                                    str(res.get("confidence_note") or "no defining variant was typed")))


def _drug_phrase(drugs: list[str]) -> str:
    """Drug names set in a sentence: "A", "A and B", "A, B and C" (each name already escaped); "" for none."""
    return "".join(drugs) if len(drugs) <= 1 else ", ".join(drugs[:-1]) + " and " + drugs[-1]


def gene_rows(pgx: Mapping[str, Any]) -> list[dict[str, Any]]:
    """One dict per row of the table, grouped by gene: `gene`, `drugs` (the drugs of the row), `state` ("change", "none" or "unread"), `verdict`,
    `recommendations` (for a "change" row: the guideline text of the pair) and the gene's own `result`. Every drug of every gene appears in some row."""
    actionable: dict[str, list[Mapping[str, Any]]] = {}
    for a in pgx.get("actionable_findings") or []:
        actionable.setdefault(str(a.get("gene")), []).append(a)
    rows: list[dict[str, Any]] = []
    for gene, res in (pgx.get("per_gene") or {}).items():
        pairs = actionable.get(gene, [])
        changed = {str(a.get("drug")) for a in pairs}
        others = [str(r.get("drug")) for r in res.get("drug_recs") or [] if r.get("drug") and str(r.get("drug")) not in changed]
        for a in pairs:
            # DRUG-HIDE-01: the verdict is what the one display policy gives for the pair; its coverage caveat still prints
            rec = display_text(gene, str(a.get("drug")), str(a.get("phenotype") or ""), a.get("recommendation"), actionable=True)
            if a.get("coverage_caveat"):
                rec += f" {a['coverage_caveat']}"
            rows.append({"gene": gene, "result": res, "state": "change", "drugs": [str(a.get("drug"))], "verdict": rec,
                         "guideline": str(a.get("guideline") or res.get("cpic_guideline") or "")})
        if others or not pairs:
            unread = str(res.get("phenotype_code") or "") == "IND" or bool(res.get("indeterminate"))
            rows.append({"gene": gene, "result": res, "state": "unread" if unread else "none", "drugs": others, "verdict": "",
                         "guideline": str(res.get("cpic_guideline") or "")})
    return rows


def build_pgx_compact_table_html(pgx: Mapping[str, Any] | None) -> str:
    """The table, or "" when there is no pharmacogenomic result or no gene in it."""
    if not pgx or not pgx.get("per_gene"):
        return ""
    rows = gene_rows(pgx)
    _hide_cites = hidden_drug_text(pgx)[2]
    per_gene_rows: dict[str, int] = {}
    for r in rows:
        per_gene_rows[r["gene"]] = per_gene_rows.get(r["gene"], 0) + 1
    body, seen = [], set()
    for r in rows:
        res, gene = r["result"], r["gene"]
        lead = ""
        if gene not in seen:
            seen.add(gene)
            n = per_gene_rows[gene]
            lead = (f'<th scope="row" rowspan="{n}"><strong>{_esc(gene)}</strong></th><td rowspan="{n}">{_genotype_cell(res)}</td>'
                    f'<td rowspan="{n}">{_phenotype_cell(res)}</td>')
        drugs = _drug_phrase([_esc(d) for d in r["drugs"]])
        call = _esc(str(res.get("phenotype") or "not assessed"))
        if r["state"] == "change":
            finding = f"the guideline has a recommendation for <strong>{drugs}</strong>" if drugs else "the guideline has a recommendation for this gene"
            verdict = _esc(r["verdict"])
            grade = (_guideline_grade("") + f'<br><small>{_esc(display_text(gene, ", ".join(r["drugs"]), str(res.get("phenotype") or ""), r["guideline"]))}</small>'
                     + _confidence_badge(res.get("confidence")))
            cls = "pgx-ct-change"
        elif r["state"] == "unread":
            finding = (f"the gene was not read, so the guideline cannot be applied to {drugs}" if drugs
                       else "the gene was not read, and the guideline names no drug for it")
            verdict = f"no recommendation applies because the gene's call is {call}"
            grade = _not_read_grade(res)
            cls = "pgx-ct-unread"
        else:
            finding = f"the guideline lists no change for {drugs}" if drugs else "the guideline names no drug for this gene"
            verdict = "no action is listed for this phenotype"
            grade = f'<small>{_esc(guideline_citation(gene, r["guideline"], _hide_cites))}</small>' + _confidence_badge(res.get("confidence"))
            cls = "pgx-ct-none"
        body.append(f'<tr class="{cls}">{lead}<td>{finding}</td><td>{verdict}</td><td>{grade}</td></tr>')
    n_change = sum(1 for r in rows if r["state"] == "change")
    return ('<div class="pgx-ct-wrap"><h3>Your genes, calls and findings</h3>'
            f'<p class="ag-intro">One row for each finding of a gene ({len(pgx["per_gene"])} genes, {n_change} drug-gene findings with a guideline '
            'recommendation for your phenotype). Each row says one of three things about its drugs: the guideline has a recommendation for your phenotype (the verdict is its '
            'text); the gene was read and the guideline lists no change for them; or the gene was not read, so the guideline cannot be applied. The gene-by-gene cards, with every variant and every drug\'s recommendation for every phenotype, and the drug-database list follow, '
            'folded: they open on screen and do not print in this report.</p>'
            '<div class="tbl-wrap"><table class="pgx-tbl pgx-ct"><thead><tr><th>Gene</th><th>Genotype read</th><th>Phenotype</th>'
            '<th>Finding</th><th>Verdict</th><th>Evidence grade</th></tr></thead><tbody>' + "".join(body) + "</tbody></table></div></div>")
