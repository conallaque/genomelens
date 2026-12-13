# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for pharmacogenomics: drug-gene calls, interactions, medications, PharmGKB, top drugs.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

import re
from typing import TYPE_CHECKING

from core.pgx_display_policy import (
    display_text,
    guideline_citation,
    hidden_drug_text,
    program_dose_figure,
)
from pgx import drug_phenotypes
from pgx.cpic_tables import READ_NOT_PHENOTYPED as _CPIC_READ_NOT_PHENOTYPED
from pgx.cpic_tables import RESULT_CODES as _CPIC_RESULT_CODES
from report.components.html import (
    _confidence_badge,
    _esc,
)
from report.components.provenance_label import label_html

if TYPE_CHECKING:
    from pgx.contracts import PgxResult


def _build_novelty_panels_html(panels: list[dict]) -> str:
    if not panels:
        return ""
    section_blocks = ""
    for panel in panels:
        rows = ""
        for g in panel["genes"]:
            if g["tested"]:
                status = (
                    f'<span class="pgx-pheno pheno-nm">{_esc(g["genotype"])}</span>'
                )
            else:
                status = '<span class="pgx-na">Not tested</span>'
            rsid_cell = _esc(g["rsid"]) if g.get("rsid") else "—"
            rows += (
                f'<tr>'
                f'<td><strong>{_esc(g["gene"])}</strong></td>'
                f'<td class="rsid-cell">{rsid_cell}</td>'
                f'<td>{status}</td>'
                f'<td>{_esc(g["note"])}</td>'
                f'</tr>'
            )
        section_blocks += f"""
<div class="pgx-card">
  <div class="pgx-card-head">
    <div class="pgx-gene-name">{_esc(panel["section"])}</div>
    <div class="pgx-gene-long">{_esc(panel["description"])}</div>
  </div>
  <div class="tbl-wrap" style="margin-top:8px">
    <table class="pgx-tbl">
      <thead><tr><th>Gene</th><th>rsID</th><th>Genotype</th><th>Note</th></tr></thead>
      <tbody>{rows}</tbody>
    </table>
  </div>
</div>
"""
    return f"""
<div class="pgx-novelty" style="margin-top:24px">
  <h3>Exploratory Gene Panels <span style="font-size:0.75em">(for fun — non-clinical)</span></h3>
  <div class="pgx-caveat">
    <strong>Not a clinical finding.</strong> These panels are exploratory.
    Tested genotypes are shown without effect-size interpretation; rows
    marked "Not tested" lack a probe in the source data.
    Some symbols submitted to earlier versions of these panels were dropped
    because they were not HGNC-approved and had no validated assay.
    Do not use for medical decisions.
  </div>
  <div class="pgx-grid">{section_blocks}</div>
</div>
"""


#: The phenotype codes the engine treats as changing a drug's standard dosing (`pgx/core.py::analyze_pgx`, the same set).
_ACTIONABLE_CODES = frozenset({"PM", "IM", "UM", "RM", "POS"})


def drug_gene_cells(pgx: PgxResult) -> list[tuple[str, dict[str, tuple[str, str, str]]]]:
    """The drug-by-gene grid's rows: (drug, {gene: (state, code, recommendation)}), changes first. A state is read from
    the engine's own fields, never from a recommendation's wording: "change" where the engine lists the pair as an
    actionable finding, "unread" where the gene's call is indeterminate (`IND`), else "none" (the gene was read and the
    guideline lists no change for this phenotype)."""
    actionable = {(a.get("gene"), a.get("drug")) for a in pgx.get("actionable_findings") or []}
    rows: dict[str, dict[str, tuple[str, str, str]]] = {}
    for gene, result in (pgx.get("per_gene") or {}).items():
        code = str(result.get("phenotype_code") or "")
        for rec in result.get("drug_recs") or []:
            drug = rec.get("drug")
            if not drug:
                continue
            state = ("change" if (gene, drug) in actionable else "unread" if code == "IND" else "none")
            rows.setdefault(drug, {})[gene] = (state, code, str(rec.get(code) or ""))
    rank = {"change": 0, "none": 1, "unread": 2}
    return sorted(rows.items(), key=lambda kv: (min(rank[c[0]] for c in kv[1].values()), kv[0].lower()))


def build_hla_drug_calls_html(pgx: PgxResult | None) -> str:
    """The HLA drug-gene calls read from the alignment (RC9, `pgx.hla_drug_rows`): carried, not carried, or "not determined from reads", each labeled "direct typing from reads (T1K)" with its confidence floor; the tag SNP's call
    sits beside it where one exists and a disagreement is flagged. A carried row prints the allele's existing clinical text unchanged; an empty block when there is no typing."""
    rows = (pgx or {}).get("hla_drug_calls") or []
    if not rows:
        return ""
    words = {"carried": "Carried", "not_carried": "Not carried", "not_determined": "Not determined from reads"}
    body = []
    for r in rows:
        tag = ("no tag SNP exists for this allele" if not r.get("tag_exists") else f"tag SNP: {str(r.get('tag_result') or 'not read').replace('_', ' ')}")
        extra = f" <strong>{_esc(r['flag'])}.</strong>" if r.get("flag") else ""
        # DRUG-HIDE-01: the allele's drug text goes through the one display policy (core/pgx_display_policy.py)
        shown = display_text(str(r.get("allele") or ""), ", ".join(r.get("drugs") or ()), str(r.get("state") or ""), r.get("recommendation"))
        rec = f"<div class=\"ag-notes\">{_esc(shown)}</div>" if shown else ""
        val = f"<br><small>{_esc(r['validation'])}</small>" if r.get("validation") else ""
        body.append(f'<tr><th scope="row">{_esc(r["allele"])}</th><td>{_esc(", ".join(r["drugs"]))}</td><td class="ag-{"change" if r["state"] == "carried" else "unread" if r["state"] == "not_determined" else "none"}">'
                    f'{_esc(words[r["state"]])}</td><td>{_esc(r["label"])}. {_esc(r.get("confidence") or r.get("reason", ""))}{" " + _esc(r["reason"]) if r.get("confidence") else ""}<br><em>{_esc(tag)}.</em>{extra}{val}{rec}</td></tr>')
    return ('<div class="pgx-ataglance"><h3>HLA drug-gene calls from your reads</h3><p class="ag-intro">T1K types the HLA genes from the alignment. A gene typed below the stated confidence floor is '
            '<em>not determined from reads</em>, never "not carried". These are computational typings, not clinical laboratory results.</p>'
            f'<div class="tbl-wrap"><table class="ag-tbl"><thead><tr><th>Allele</th><th>Drugs</th><th>Call</th><th>Basis</th></tr></thead><tbody>{"".join(body)}</tbody></table></div></div>')


def build_drug_gene_grid_html(pgx: PgxResult | None) -> str:
    """Every drug a guideline here links to a typed gene, against your call at each gene (C9, 2026-11-23, the project's
    ideas of 2026-10-31): the lead of the pharmacogenomics section, with the lists it summarizes folded below it."""
    rows = drug_gene_cells(pgx) if pgx else []
    if not rows:
        return ""
    genes = [g for g in (pgx.get("per_gene") or {}) if any(g in cells for _, cells in rows)]
    label = {"change": "dosing may change", "none": "no change listed", "unread": "not read"}
    head = "".join(f"<th>{_esc(g)}</th>" for g in genes)
    body = []
    notes = []   # each cell's guideline text, printed under the grid (HV-58): it was only in the cell's tooltip
    for drug, cells in rows:
        tds = []
        for g in genes:
            if g not in cells:
                tds.append("<td></td>")
                continue
            state, code, rec = cells[g]
            # DRUG-HIDE-01 (public release): every cell, "no change listed" included, prints what the one display policy gives
            rec = display_text(g, drug, code, rec, actionable=state == "change")
            tip = f"{g} {code}: {label[state]}" + (f". {rec}" if rec else "")
            if rec:
                notes.append(f"<li><strong>{_esc(drug)}, {_esc(g)} {_esc(code or '?')}</strong> ({label[state]}): {_esc(rec)}</li>")
            tds.append(f'<td class="ag-{state}" title="{_esc(tip)}">{_esc(code or "?")}</td>')
        body.append(f'<tr><th scope="row">{_esc(drug)}</th>{"".join(tds)}</tr>')
    n_change = sum(any(c[0] == "change" for c in cells.values()) for _, cells in rows)
    return (f'<div class="pgx-ataglance"><h3>Your drugs and your genes at a glance</h3><p class="frame">These summarize published guidelines (CPIC, DPWG) for your genotype, for discussion with your prescriber or pharmacist. They are not instructions: do not start, stop or change a medicine based on them.</p>'
            f'<p class="ag-intro">Each row is a drug a guideline here links to one of these genes, and each cell your call '
            f'at that gene ({n_change} of {len(rows)} drugs with a change). The colors follow the analysis\'s own rule: '
            f'<span class="ag-key ag-change">dosing may change</span> where your phenotype has a guideline recommendation '
            f'for the drug (the actionable findings below), <span class="ag-key ag-none">no change listed</span> where the '
            f'gene was read and the guideline lists none for your phenotype, and <span class="ag-key ag-unread">not '
            f'read</span> where this file could not call the gene. The guideline text of each cell is listed under the grid.</p>'
            f'<div class="tbl-wrap"><table class="ag-tbl"><thead><tr><th>Drug</th>{head}</tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>'
            + (f'<ul class="ag-notes">{"".join(notes)}</ul>' if notes else "") + '</div>')


def build_pgx_html(pgx: PgxResult | None, *, compact: bool = False, second_opinion_html: str = "") -> str:
    """The pharmacogenomics section. `compact` (the professional report, E7) leads with one table, `report/pages/pgx_compact.py`, in place of the drug-by-gene
    grid and the actionable list, and marks the section `pgx-compact`, whose folds do not print; everything else is the same text, and the default is the
    section as it always was."""
    if not pgx:
        return ""

    _hide_pairs, _hide_recs, _hide_cites = hidden_drug_text(pgx)
    # Per-gene phenotype cards
    gene_cards = ""
    for gene_name, result in pgx["per_gene"].items():
        # Variant detail table
        var_rows = ""
        for v in result["variant_calls"]:
            if v["called"]:
                applied = v["applied_impact"]
                applied_txt = f"{applied:+.1f}" if applied != 0 else "0"
                var_rows += (
                    f'<tr>'
                    f'<td class="rsid-cell">{_esc(v["rsid"])}</td>'
                    f'<td><strong>{_esc(v["star_allele"])}</strong></td>'
                    f'<td>{_esc(v["name"])}</td>'
                    f'<td class="gt-cell">{_esc(v.get("genotype",""))}</td>'
                    f'<td>{v.get("dosage", "—")}</td>'
                    f'<td class="pgx-impact">{applied_txt}</td>'
                    f'</tr>'
                )
                # E-272: a copy whose impact was withdrawn says so on the page. Without this the row reads as a
                # called increased-function allele at 0 and the score cannot be reproduced from the table above.
                if v.get("masked_note"):
                    var_rows += (
                        f'<tr class="pgx-masked"><td></td><td colspan="5">'
                        f'<small>{_esc(v["star_allele"])} ({v["masked_impact"]:+.1f}): '
                        f'{_esc(v["masked_note"])}</small></td></tr>'
                    )
            else:
                var_rows += (
                    f'<tr class="pgx-uncalled">'
                    f'<td class="rsid-cell">{_esc(v["rsid"])}</td>'
                    f'<td>{_esc(v["star_allele"])}</td>'
                    f'<td>{_esc(v["name"])}</td>'
                    f'<td colspan="3" class="pgx-na">not on chip</td>'
                    f'</tr>'
                )
        if result.get("indeterminate"):
            # No defining variants typed — do NOT imply a phenotype/activity.
            score_row = (
                f'<div class="pgx-pheno {result["phenotype_class"]}">'
                f'{_esc(result["phenotype"])}</div>'
            )
            # HV-09: the typed sites' own score, beside the refusal and labeled, never in its place.
            if result.get("typed_sites_line"):
                score_row += (f'<div class="pgx-typed-sites">{_esc(result["typed_sites_line"])} '
                              f'{label_html(result["typed_sites_label"], result.get("typed_sites_basis"))}</div>')
            if result.get("expected_activity_line"):
                score_row += (f'<div class="pgx-typed-sites">{_esc(result["expected_activity_line"])} '
                              f'{label_html(result["expected_activity_label"], result.get("expected_activity_basis"))} '
                              f'<small>Source: {_esc(result.get("expected_activity_source", ""))}</small></div>')
            # E-455: a diplotype CPIC declines to translate still shows what the tag implies, and how often the tag is right.
            for _k in ("estimated_activity", "tag_allele_chance"):
                if result.get(f"{_k}_line"):
                    score_row += (f'<div class="pgx-typed-sites">{_esc(result[f"{_k}_line"])} '
                                  f'{label_html(result[f"{_k}_label"], result.get(f"{_k}_basis"))} '
                                  f'<small>Source: {_esc(result.get(f"{_k}_source", ""))}</small></div>')
        elif result.get("is_binary"):
            score_row = (
                f'<div class="pgx-score">'
                f'<span class="pgx-pheno {result["phenotype_class"]}">'
                f'{_esc(result["phenotype"])}</span>'
                f'</div>'
            )
        else:
            activity = result["activity_score"]
            baseline = result["baseline_activity"]
            score_row = (
                f'<div class="pgx-score">'
                f'<span class="pgx-activity-label">Activity score:</span> '
                f'<span class="pgx-activity">{"not computed (no scored panel site was typed; the phenotype is CPIC&#39;s, from the definitions)" if activity is None else activity}</span> '
                f'<span class="pgx-activity-base">(baseline {baseline})</span>'
                f'</div>'
                # E-272: where a copy's impact was withdrawn, the arithmetic is written out so it adds up.
                + (f'<div class="pgx-typed-sites">{_esc(result["masked_activity_line"])} '
                   f'{label_html(result["masked_activity_label"], result.get("masked_activity_basis"))} '
                   f'<small>Source: {_esc(result.get("masked_activity_source", ""))}</small></div>'
                   if result.get("masked_activity_line") else "")
                + f'<div class="pgx-pheno {result["phenotype_class"]}">'
                + f'{_esc(result["phenotype"])}'
                + (f' {label_html(result["phenotype_label"], "CPIC definitions read at every defining site")}' if result.get("phenotype_estimated") and result.get("phenotype_label") else "")
                + '</div>'
                # the activity score is the scored panel's where the phenotype is CPIC's from every defining site: said beside the score, so the two are not read as one source
                + (f'<div class="pgx-typed-sites">{_esc(result["activity_score_source_line"])}</div>' if result.get("activity_score_source_line") else "")
            )
        conf_badge = _confidence_badge(result.get("confidence"), result.get("confidence_note"))
        drug_rows = ""
        for drug in result["drug_recs"]:
            recs_inline = ""
            for k, v in drug.items():
                if k == "drug":
                    continue
                cls = ""
                if k == result["phenotype_code"]:
                    cls = "pgx-rec-active"
                # E-455: where CPIC gives no phenotype, the line the estimate points to is marked as the estimate's, not left bare.
                elif k == result.get("estimated_phenotype_code"):
                    cls = "pgx-rec-estimated"
                # DRUG-HIDE-01 (public release): every phenotype line of every drug, not only the line for this person's own phenotype,
                # prints what the one display policy gives in place of the program's wording; the phenotype and the marked line stay.
                v = display_text(gene_name, drug["drug"], k, v, actionable=(gene_name, drug["drug"]) in _hide_pairs and k == result["phenotype_code"])
                recs_inline += (
                    f'<div class="pgx-rec-line {cls}">'
                    f'<span class="pgx-rec-pheno">{_esc(k)}</span> '
                    f'<span class="pgx-rec-text">{_esc(v)}</span>'
                    f'</div>'
                )
            drug_rows += (
                f'<div class="pgx-drug-row">'
                f'<div class="pgx-drug-name">{_esc(drug["drug"])}</div>'
                f'{recs_inline}'
                f'</div>'
            )
        um_caveat = ""
        # E-273: THE PHASE CAVEAT IS A SAFETY STATEMENT AND LEADS. It was computed and never rendered, so a TPMT
        # genome heterozygous at both sites read "Intermediate Metabolizer" with no word that a poor metabolizer
        # could not be excluded -- a tenfold difference in a thiopurine dose. The published chance of the rarer
        # reading follows it, labeled, so the caveat is weighed rather than merely feared.
        if result.get("phase_caveat"):
            um_caveat += (f'<div class="pgx-caveat pgx-phase"><strong>Phase not resolved.</strong> '
                          f'{_esc(result["phase_caveat"])}</div>')
            if result.get("phase_chance_line"):
                um_caveat += (f'<div class="pgx-caveat">{_esc(result["phase_chance_line"])} '
                              f'{label_html(result["phase_chance_label"], result.get("phase_chance_basis"))} '
                              f'<small>Source: {_esc(result.get("phase_chance_source", ""))}</small></div>')
        if result.get("reference_estimate_line"):
            um_caveat += (f'<div class="pgx-caveat">{_esc(result["reference_estimate_line"])} '
                          f'{label_html(result["reference_estimate_label"], "absent records read as reference")}</div>')
        if result.get("um_caveat"):
            um_caveat += f'<div class="pgx-caveat">{_esc(result["um_caveat"])}</div>'
        # A ceiling call is not a negative for the bands above it. Rendered
        # beside the caveat rather than inside it, because this one is derived
        # from the model's own reachable range and only appears when the
        # reported phenotype IS the ceiling.
        if result.get("ceiling_disclosure"):
            um_caveat += (f'<div class="pgx-caveat">'
                          f'{_esc(result["ceiling_disclosure"])}</div>')
        if result.get("incomplete_note"):
            um_caveat += (f'<div class="pgx-caveat"><strong>Incomplete call.</strong> '
                          f'{_esc(result["incomplete_note"])}. Absence of a '
                          f'supported variant is not a normal result.</div>')
        if result.get("deletion_site_note"):
            um_caveat += (f'<div class="pgx-caveat"><strong>Deletion sites not '
                          f'read.</strong> {_esc(result["deletion_site_note"])}'
                          f'</div>')
        if result.get("structural_status") == "RESOLVED_FROM_READS":
            # A call made from the reads saw the copy number, the hybrids and the *3/*6 sites; say so instead of the single-base panel's "not assessed".
            um_caveat += f'<div class="pgx-caveat"><strong>Structural variation resolved.</strong> {_esc(result.get("read_call_statement") or "")}</div>'
        elif result.get("structural_status"):
            unresolved = "; ".join(result.get("structural_unresolved") or [])
            um_caveat += (
                '<div class="pgx-caveat"><strong>Structural variation not '
                'assessed.</strong> This call reads single-nucleotide and small '
                'variants only' + (f'; it cannot see {_esc(unresolved)}' if unresolved else "") + '. '
                'A copy-number-aware CYP2D6 result would be needed to state the '
                'full phenotype.</div>')
        # How much of the GUIDELINE this panel covers, which is not the same
        # question as how much of the panel was callable in this person. DPYD
        # reads 3 of 4 recommended alleles, and a Normal Metabolizer call on a
        # partial panel is not a negative for the allele it cannot read.
        if result.get("coverage_caveat"):
            um_caveat += (f'<div class="pgx-caveat">'
                          f'{_esc(result["coverage_caveat"])}</div>')
        # HV-04: the significant alleles this panel cannot test (pgx.state.PGX_CAPABILITY), for a gene that states no coverage sentence of its own.
        if result.get("untested_line"):
            um_caveat += (f'<div class="pgx-caveat"><strong>Not tested.</strong> {_esc(result["untested_line"])} '
                          f'<small>Source: {_esc(result.get("untested_source", ""))}</small></div>')
        # The chance one of those untested alleles is present, from the CPIC frequency tables (pgx.frequencies.untested_chance).
        if result.get("untested_chance_line"):
            um_caveat += (f'<div class="pgx-caveat">{_esc(result["untested_chance_line"])} '
                          f'{label_html(result["untested_chance_label"], result.get("untested_chance_basis"))} '
                          f'<small>Source: {_esc(result.get("untested_chance_source", ""))}</small></div>')

        gene_cards += f"""
<div class="pgx-card">
  <div class="pgx-card-head">
    <div class="pgx-gene-name">{_esc(gene_name)}</div>
    <div class="pgx-gene-long">{_esc(result["long_name"])}</div>
  </div>
  {score_row}
  {conf_badge}
  <div class="pgx-callability">
    Defining variants typed: {result['callable_variants']}/{result['total_variants']}
    ({result['callability_pct']}%)
  </div>
  <details class="pgx-details">
    <summary>Variant detail</summary>
    <div class="tbl-wrap" style="margin-top:8px">
      <table class="pgx-tbl">
        <thead><tr><th>rsID</th><th>Star</th><th>Variant</th><th>GT</th>
        <th>Dose</th><th>Δ activity</th></tr></thead>
        <tbody>{var_rows}</tbody>
      </table>
    </div>
  </details>
  <div class="pgx-drugs">
    <div class="pgx-drugs-title">Drug-by-drug recommendations</div>
    {drug_rows}
  </div>
  {um_caveat}
  <div class="pgx-guideline"><em>{_esc(guideline_citation(gene_name, result["cpic_guideline"], _hide_cites))}</em></div>
</div>
"""

    actionable = ""
    if pgx.get("actionable_findings"):
        items = ""
        for a in pgx["actionable_findings"]:
            # The anchor LEADS the tag so a per-entity slice taken from it
            # contains the row's own class and all of its content.
            _cov = ""
            if a.get("coverage_caveat"):
                _cov = (f'<div class="actionable-coverage">'
                        f'{_esc(a["coverage_caveat"])}</div>')
            items += (
                f'<li data-actionable-gene="{_esc(a["gene"])}" '
                f'class="actionable-item">'
                f'<div class="actionable-head">'
                f'<span class="pgx-pheno {a["phenotype_class"]}">{_esc(a["phenotype"])}</span> '
                f'<span class="actionable-gene">{_esc(a["gene"])}</span> &middot; '
                f'<span class="actionable-drug">{_esc(a["drug"])}</span></div>'
                f'<div class="actionable-rec">{_esc(display_text(a["gene"], a["drug"], a["phenotype"], a.get("recommendation"), actionable=True))}</div>'
                f'{_cov}'
                f'</li>'
            )
        actionable = (
            f'<div class="pgx-actionable">'
            f'<h3>Actionable Drug-Gene Findings ({len(pgx["actionable_findings"])})</h3>'
            f'<p class="frame">These summarize published guidelines (CPIC, DPWG) for your genotype, for discussion with your prescriber or pharmacist. They are not instructions: do not start, stop or change a medicine based on them.</p>'
            f'<ul class="actionable-list">{items}</ul>'
            f'</div>'
        )

    if compact:
        from report.pages.pgx_compact import build_pgx_compact_table_html
        lead_html = build_pgx_compact_table_html(pgx)
    else:
        lead_html = f"{build_drug_gene_grid_html(pgx)}\n{build_hla_drug_calls_html(pgx)}\n{actionable}"
    section_class = "pgx-section pgx-compact" if compact else "pgx-section"
    novelty_html = _build_novelty_panels_html(pgx.get("novelty_panels") or [])
    if compact and novelty_html.strip():     # the non-clinical panels stay in the page, folded (they do not print in the professional report)
        novelty_html = (f'<details class="pgx-fold"><summary>Non-clinical gene panels ({len(pgx.get("novelty_panels") or [])}): '
                        f'novelty, not pharmacogenomic findings</summary>{novelty_html}</details>')
    return f"""
<section class="{section_class}" id="pharmacogenomics">
<h2>Pharmacogenomic phenotypes <span class="pro-pill">PRO</span></h2>
<p class="pgx-intro">
Genotype-to-phenotype calls for {pgx['n_genes_tested']} clinically-actionable
genes, using the <strong>CPIC activity-score model</strong>. Each gene's
metabolizer phenotype (Poor / Intermediate / Normal / Rapid / Ultrarapid)
drives drug-specific dosing recommendations grounded in published CPIC
guidelines.
</p>
<div class="pgx-caveat">
<strong>Caveats:</strong> Star-allele calling from SNP arrays alone is
approximate — true clinical PGx panels also detect gene duplications/
deletions (most relevant for CYP2D6 ultrarapid metabolizers) and rare
alleles. HLA-B*57:01 calls from proxy SNPs MUST be confirmed by direct
HLA typing before any abacavir prescription. Phenotype-to-drug mapping
follows CPIC guideline structure but is not a substitute for prescriber
judgment.
</div>
{lead_html}
<details class="pgx-fold"><summary>Gene by gene: each call, the variants read and what the file covered
({len(pgx["per_gene"])} genes)</summary>
<div class="pgx-grid">{gene_cards}</div>
</details>{second_opinion_html}
{_drug_list_caveat_html(pgx)}
{_folded_drug_database(pgx)}
{novelty_html}
</section>
"""


def _folded_drug_database(pgx: dict) -> str:
    """The drug-database matches, folded under the grid (C9): the list is long, and the grid above summarizes it."""
    findings = pgx.get("database_findings") or []
    # D-A-308: the genes the report types markers for and has no gene card for are called from CPIC's own allele definitions; the drug rows read them as that genome's call. No recommendation text is involved.
    called = drug_phenotypes.as_per_gene(pgx)
    inner = _build_drug_database_html(findings, {**called, **(pgx.get("per_gene") or {})}, pgx.get("read_not_phenotyped"), cyp4f2=(pgx.get("drug_phenotypes") or {}).get("CYP4F2"))
    return (f'<details class="pgx-fold"><summary>Drug-database matches ({len(findings)}): the guideline entry for '
            f'each drug whose markers your genotype overlaps</summary>{inner}</details>') if inner.strip() else inner


def _drug_list_caveat_html(pgx: dict) -> str:
    """Which drug list this build shows, when the ClinPGx list is barred."""
    block = pgx.get("drug_database_license_block") or ""
    if not block:
        return ""
    if pgx.get("drug_database_source") == "cpic_cc0":
        return ('<div class="pgx-caveat"><strong>Drug-gene list: CPIC guidelines '
                'only (CC0).</strong> The ClinPGx annotations, which add DPWG and '
                'other non-CPIC guidelines, are withheld in this build: '
                + _esc(block) + '</div>')
    return ('<div class="pgx-caveat"><strong>Drug-gene list not shown '
            '(LICENSE_DISABLED).</strong> ' + _esc(block)
            + ' The gene-level guidance above is unaffected.</div>')


_GUIDE_HEAD = re.compile(r"^(CPIC guideline \([^)]*\)[^.]*\.)\s*")
_ENTRY = re.compile(r"^((?:[A-Z0-9*:-]+ [A-Za-z ()-]+?)(?: \+ [A-Z0-9*:-]+ [A-Za-z ()-]+?)*): (.+)$", re.S)


#: A guideline entry's phenotype name, keyed as `_pheno_key` writes it, to the code this program calls it (E-275).
_RESULT_CODES: dict[str, str] = {k.lower(): v for k, v in _CPIC_RESULT_CODES.items()}


def _pheno_key(text: str) -> str:
    """'Intermediate Metabolizer (IM)' and 'intermediate metabolizer' compare equal."""
    return re.sub(r"\s+", " ", re.sub(r"\([^)]*\)", "", text)).strip().lower()


def _split_recommendation(rec: str) -> tuple[str, list[tuple[list[tuple[str, str]], str]]]:
    """A database recommendation as (guideline line, [(gene-phenotype pairs, advice)]).

    The source joins one entry per phenotype with " | ". An entry that does not read
    "GENE Phenotype[ + GENE Phenotype]: advice" leaves the whole text unsplit."""
    head = ""
    m = _GUIDE_HEAD.match(rec)
    if m:
        head, rec = m.group(1), rec[m.end():]
    entries = []
    for part in rec.split(" | "):
        e = _ENTRY.match(part.strip())
        if not e:
            return head, []
        pairs = []
        for gp in e.group(1).split(" + "):
            gene, _, pheno = gp.partition(" ")
            pairs.append((gene, pheno))
        entries.append((pairs, e.group(2).strip()))
    return head, entries


#: The trailer `build_cpic_cc0_tables.py` writes when it caps the summary at six phenotype lines. Its presence means
#: the parsed entry list is INCOMPLETE, so "no entry covers this phenotype" cannot be said from it (E-278).
_TRUNCATED = re.compile(r"\d+ further phenotype rows: see the guideline")


def _entries_from_rows(rows: list[dict]) -> list[tuple[list[tuple[str, str]], str]]:
    """CPIC's own recommendation rows as (gene-phenotype pairs, advice): one entry per phenotype combination.

    THE POINT OF READING THESE AT ALL (E-278). The flattened `dosing_recommendation` is a summary capped at six
    phenotype lines, and the person's own line is the one a cap drops -- the sort puts poor-metabolizer rows first, so
    what survives is about phenotypes the reader does not have. These rows are the whole table. An indication that is
    not the general population keeps its name, and the classification stays on the advice, as the summary does."""
    by_pheno: dict[tuple[str, ...], list[str]] = {}
    for r in rows:
        labels = tuple(str(x) for x in (r.get("phenotypes") or []) if x)
        text = (r.get("text") or "").strip()
        if not labels or not text:
            continue
        pops = [p for p in (r.get("populations") or []) if p and p != "general"]
        cls = (r.get("classification") or "").strip()
        by_pheno.setdefault(labels, []).append(
            (f"[{', '.join(pops)}] " if pops else "") + text + (f" ({cls})" if cls else ""))
    out = []
    for labels, parts in by_pheno.items():
        pairs = [(gp.partition(" ")[0], gp.partition(" ")[2]) for gp in labels]
        out.append((pairs, " ; ".join(dict.fromkeys(parts))))
    return out


#: Card genes this report GENOTYPES elsewhere but does not phenotype for PGx, so no drug card can be told their CPIC
#: phenotype. They are never treated as untested ("No Result") and never assumed normal when an entry leaves them out.
#: ABCG2 is the case that made this necessary: rs2231142 (Q141K) is read for the uric-acid score and printed on the
#: page, and rosuvastatin's CPIC dose depends on it -- "ABCG2 Poor Function: prescribe <=20mg as a starting dose".
#: Treated as absent, a Q141K homozygote was shown "ABCG2 No Result + SLCO1B1 Normal Function: prescribe desired
#: starting dose" as their own row, a hidden dose cap and a claim of "no result" the same report contradicts.
#: Every card gene that is not a PGx gene card must be classified here or as unread; a test enforces it.
_READ_NOT_PHENOTYPED: dict[str, str] = _CPIC_READ_NOT_PHENOTYPED


def _entry_is_yours(pairs: list[tuple[str, str]], mine_keys: dict, mine_codes: dict, card_genes: list[str],
                    held: frozenset = frozenset(_READ_NOT_PHENOTYPED)) -> bool:
    """Whether one guideline entry is about THIS genome's call, across every gene the card names.

    Two halves, and the second is the one a six-line card never needed. Every gene the entry NAMES must carry that
    phenotype here -- matched on the code as well as the words, because the engine writes "Ultra-rapid Metabolizer
    (UM)" where the guideline writes "Ultrarapid Metabolizer" (E-275). And every gene the entry LEAVES OUT must be
    normal or undetermined here: the table builder strips a normal or indeterminate label from a row's name, so
    "CYP2D6 Intermediate Metabolizer" on a two-gene card means "CYP2C19 normal or undetermined, CYP2D6 intermediate",
    and it is not the row for a CYP2C19 rapid metabolizer who has one of their own further down the table.

    `held`: the genotyped-not-phenotyped genes this genome HAS a result for (D2). One it has none for is untested, and
    CPIC's own "No Result" row is that genome's; the default treats every such gene as held, the cautious reading."""
    named = {g for g, _ in pairs}
    for gene, pheno in pairs:
        key = _pheno_key(pheno)
        if mine_keys.get(gene) == key:
            continue
        if mine_codes.get(gene) and mine_codes.get(gene) == _RESULT_CODES.get(key):
            continue
        # A gene this panel never types, named as "No Result", is CPIC's own row for an untested gene -- which is
        # exactly what that gene is for this genome. Sertraline names CYP2B6 and rosuvastatin names ABCG2, and this
        # panel calls neither; without this a CYP2C19 or SLCO1B1 normal metabolizer matched no row at all, and was
        # told the table had none while it held "CYP2B6 No Result + CYP2C19 Normal Metabolizer". Only "No Result"
        # qualifies: an entry that names an untyped gene as Normal assumes a result this genome does not have.
        # A gene this report genotypes without phenotyping is NOT untested, so its "No Result" row is not this genome's.
        if gene not in mine_codes and gene not in held and key == "no result":
            continue
        return False
    # A gene this panel never reads is not part of this person's card and cannot contradict the entry. A gene called
    # INDETERMINATE is different: it is a gene the card does carry and could not resolve, and singling an entry out
    # over it would answer a question this genome did not settle. That stays refused, as it was before -- and so does
    # a gene the report reads but does not phenotype, whose result exists and is simply not known to this card.
    return all((g not in mine_codes and g not in held) or mine_codes.get(g) == "NM"
               for g in card_genes if g not in named)


def _no_entry_sentence(entries: list, mine_keys: dict, mine_codes: dict, card_genes: list[str],
                       undetermined: list[str], complete: bool, held: frozenset = frozenset(_READ_NOT_PHENOTYPED)) -> str:
    """What a drug card says when no guideline entry is singled out for the genome's call (escaped HTML text).

    THREE DIFFERENT THINGS, SAID DIFFERENTLY (E-279). Which applies is decided by what the table actually holds for the
    called phenotype, never by whether an entry happened to be singled out.
      1. A card gene the report genotypes but does not phenotype decides the dose (ABCG2, E-282): say so.
      2. Rows name this phenotype, but only alongside a gene this genome did not settle (untyped, or indeterminate):
         say WHICH gene, so the reader knows what would decide it.
      3. No row names this phenotype in any combination, and the list is whole: the plain sentence. Only here is it
         true -- once the build keeps CPIC's normal-label and No Recommendation rows (E-280), the table's silence is
         CPIC's silence. It still speaks for the table, not for CPIC.
      4. Anything else -- a capped list, or rows naming the phenotype in a combination that is not this genome's:
         send the reader to the entries.
    The plain sentence was first said off "nothing was singled out", and that was wrong twice: on a capped list, and
    again when all-normal rows came back naming genes this panel never types."""
    names_call = [pairs for pairs, _a in entries if any(
        g in mine_codes and (mine_keys.get(g) == _pheno_key(ph)
                             or (mine_codes.get(g) and mine_codes[g] == _RESULT_CODES.get(_pheno_key(ph))))
        for g, ph in pairs)]
    blocking = sorted({g for pairs in names_call for g, _ in pairs
                       if (g not in mine_codes and g not in held)
                       or mine_codes.get(g) in ("IND", "", None)} | set(undetermined))
    unphenotyped = sorted(g for g in card_genes if g in held and g not in mine_codes)
    if unphenotyped:
        sites = ", ".join(_READ_NOT_PHENOTYPED[g] for g in unphenotyped)
        return (f'{_esc(", ".join(unphenotyped))} is genotyped on this genome ({_esc(sites)}) but its CPIC phenotype '
                'is not called here, and this guideline\'s dose depends on it, so no entry is singled out.')
    if blocking:
        return f'{_esc(", ".join(blocking))} not determined on this genome, so no entry is singled out.'
    if complete and not names_call:
        return ('This guideline table lists no entry for the phenotype called on this genome; '
                'the entries it does list are below.')
    return 'No entry uses the phenotype name called on this genome; read the entries against the call above.'


def _basis_html(gene: str, basis: dict) -> str:
    """How a gene with no gene card was called (D-A-308): CPIC's allele definitions on the callset, with the diplotype or the pairs that fit and the alleles left out for want of a read."""
    dip = basis.get("diplotype") or ("; ".join(basis.get("alternatives") or ()) and "fits: " + ", ".join((basis.get("alternatives") or ())[:4]))
    left = basis.get("alleles_excluded_unread") or ()
    return (f'<div class="db-drug-basis">{_esc(gene)} called from the sequence with CPIC\'s allele definitions ({basis.get("n_positions_read")}/{basis.get("n_positions")} defining positions read'
            + (f"; {_esc(dip)}" if dip else "") + (f"; alleles needing a position that was not read, left out: {_esc(', '.join(left))}" if left else "") + ".</div>")


def _estimate_html(gene: str, res: dict) -> str:
    """The labeled estimate beside CPIC's Indeterminate on a drug row (project decision 2026-12-03, "Show the estimate"); CPIC's own line and recommendation are printed unchanged."""
    return (f'<div class="db-drug-estimate">{_esc(gene)}: {_esc(res["expected_activity_line"])} {label_html(res["expected_activity_label"], res.get("expected_activity_basis"))} '
            f'<small>Source: {_esc(res.get("expected_activity_source", ""))}</small></div>')


def _cyp4f2_dosing_html(entry: dict | None) -> str:
    """The CYP4F2 line under the warfarin row of a genome that carries *3 (E-883): the diplotype, the copies of *3 and the source, and in place of CPIC's
    one CYP4F2 warfarin sentence what the one display policy gives (`core/pgx_display_policy.py`: the pointer to the guideline). Empty otherwise, so
    every other genome's row is unchanged."""
    d = (entry or {}).get("cpic_dosing")
    if not d:
        return ""
    # DRUG-HIDE-01: CPIC's sentence goes through the one display policy; the diplotype, the copies of *3 and the source stay
    shown = display_text("CYP4F2", "warfarin", str(entry.get("diplotype") or ""), d["text"])
    return (f'<div class="db-drug-cyp4f2"><em>Your CYP4F2:</em> {_esc(entry.get("diplotype") or "")} ({d["star3_copies"]} {"copy" if d["star3_copies"] == 1 else "copies"} of *3, read at rs2108622). CPIC, {_esc(d["condition"])}: '
            f'{_esc(shown)} <small>Source: {_esc(d["citation"])}. Nothing here is applied to any dose.</small></div>')


def _build_drug_database_html(findings: list[dict], per_gene: dict | None = None,
                              read_sites: dict | None = None, cyp4f2: dict | None = None) -> str:
    """The drug-database matches: the person's own phenotype first, every other phenotype folded.

    The person's call is the gene card's phenotype; an entry is shown as theirs only when every
    gene it names carries exactly that phenotype here. Nothing is inferred across phenotype names."""
    if not findings:
        return ""
    per_gene = per_gene or {}
    # D2: which genotyped-not-phenotyped genes this genome has a result for; with no record of it, every one is held.
    held = frozenset(g for g in _READ_NOT_PHENOTYPED if (read_sites is None or read_sites.get(g)) and not (per_gene.get(g) or {}).get("basis"))
    rows = ""
    for f in findings:
        snp_bits = ", ".join(
            f'{_esc(m["rsid"])}={_esc(m["genotype"])}' for m in f.get("matched_snps", [])
        )
        genes = ", ".join(_esc(g) for g in f.get("genes", []))
        calls = [(g, (per_gene.get(g) or {}).get("phenotype") or "") for g in f.get("genes", []) if g in per_gene]
        call_html = ""
        if calls:
            call_html = ('<div class="db-drug-call"><em>Your call:</em> '
                         + "; ".join(f'{_esc(g)} {_esc(ph or "not called")}' for g, ph in calls) + '</div>')
            call_html += "".join(_estimate_html(g, per_gene[g]) for g, _ph in calls if (per_gene.get(g) or {}).get("expected_activity_range"))
            call_html += "".join(_basis_html(g, per_gene[g]["basis"]) for g, _ph in calls if (per_gene.get(g) or {}).get("basis"))
        if "warfarin" in str(f.get("drug", "")).lower():
            call_html += _cyp4f2_dosing_html(cyp4f2)
        rec = f.get("recommendation", "") or ""
        head, entries = _split_recommendation(rec)
        # THE WHOLE TABLE WHEREVER THERE IS ONE (E-278). `recommendation` is a summary capped at six phenotype lines,
        # and parsing it was how CPIC's row for the phenotype a person HAS went missing from their own card. The
        # structured rows carry every phenotype; the summary is the fallback for the ClinPGx database, which has none.
        if f.get("recommendations"):
            entries = _entries_from_rows(f["recommendations"])
        # Whole, so "no entry covers this phenotype" can be said at all: either these ARE the rows, or the summary
        # carries no cap trailer and so cut nothing.
        complete = bool(f.get("recommendations")) or not _TRUNCATED.search(rec)
        if entries:
            mine_keys = {g: _pheno_key(ph) for g, ph in calls if ph}
            # E-275: match on the phenotype CODE as well as the name. Matching on the name alone lost every CYP3A5
            # recommendation and CYP2C19's ultrarapid one, because the engine printed "Non-expressor (PM)" and
            # "Ultra-rapid Metabolizer (UM)" where the guideline says "Poor Metabolizer" and "Ultrarapid
            # Metabolizer". The names now come from CPIC's own table, and this is the belt to that braces.
            mine_codes = {g: (per_gene.get(g) or {}).get("phenotype_code") for g in mine_keys}
            card_genes = list(f.get("genes") or [])
            mine, other = [], []
            for pairs, advice in entries:
                own = _entry_is_yours(pairs, mine_keys, mine_codes, card_genes, held)
                label = " + ".join(f"{g} {ph}" for g, ph in pairs)
                # DRUG-HIDE-01: the guideline's text for each phenotype goes through the one display policy; the phenotype label stays
                shown = display_text([g for g, _ph in pairs], str(f.get("drug", "")), [ph for _g, ph in pairs], advice, actionable=own)
                item = f'<li><strong>{_esc(label)}:</strong> {_esc(shown)}</li>'
                (mine if own else other).append(item)
            rec_html = (f'<div class="db-drug-guide">{_esc(head)}</div>' if head else "")
            if mine:
                rec_html += ('<div class="db-drug-mine"><div class="db-drug-mine-h">For your phenotype</div>'
                             f'<ul class="db-drug-recs">{"".join(mine)}</ul></div>')
            elif calls:
                undetermined = [g for g, _ in calls if (per_gene.get(g) or {}).get("phenotype_code") in ("IND", "", None)]
                rec_html += ('<div class="db-drug-nomatch">'
                             + _no_entry_sentence(entries, mine_keys, mine_codes, card_genes, undetermined, complete, held)
                             + '</div>')
            if other:
                rec_html += ('<details class="db-drug-other"><summary>'
                             + ("Recommendations for other phenotypes" if mine else "Guideline entries by phenotype")
                             + f' ({len(other)})</summary><ul class="db-drug-recs">{"".join(other)}</ul></details>')
        else:
            phenos = ", ".join(_esc(p) for p in f.get("phenotypes", []))
            rec_html = ((f'<div class="db-drug-phenos"><em>Relevant phenotypes:</em> {phenos}</div>' if phenos else "")
                        + f'<div class="db-drug-rec">{_esc(display_text(list(f.get("genes") or ()), str(f.get("drug", "")), "", rec))}</div>')
        rows += (
            f'<li class="db-drug-item">'
            f'<div class="db-drug-head">'
            f'<span class="db-drug-name">{_esc(f["drug"])}</span> '
            f'<span class="db-drug-gene">{genes}</span> '
            f'<span class="db-drug-match">{f["n_matched"]}/{f["n_markers"]} markers</span>'
            f'</div>'
            f'<div class="db-drug-snps">{snp_bits}</div>'
            f'{call_html}'
            f'{rec_html}'
            f'</li>'
        )
    return (
        f'<div class="pgx-drug-database">'
        f'<h3>Drug-Database Matches ({len(findings)})</h3>'
        f'<p class="db-intro">Drugs in the curated database where your genotype '
        f'overlaps the listed pharmacogenomic SNP markers. Each drug shows the guideline entry for the '
        f'phenotype called on this genome first; entries for other phenotypes are folded below it.</p>'
        f'<ul class="db-drug-list">{rows}</ul>'
        f'</div>'
    )


def build_interactions_html(inter: dict | None) -> str:
    if not inter or not inter.get("findings"):
        return ""
    items = ""
    for f in inter["findings"]:
        sev_class = (
            "sev-high" if f["severity"] == "high" else
            "sev-mod" if f["severity"] == "moderate" else
            "sev-low"
        )
        var_chips = "".join(
            f'<code class="inter-var">{_esc(v)}</code>'
            for v in f.get("variants", [])
        )
        items += f"""
<div class="inter-finding">
  <div class="inter-head">
    <span class="inter-sev {sev_class}">{_esc(f["severity"].upper())}</span>
    <span class="inter-title">{_esc(f["title"])}</span>
  </div>
  <div class="inter-vars">{var_chips}</div>
  <div class="inter-body">
    <div class="inter-interp"><strong>Interpretation:</strong> {_esc(f["interpretation"])}</div>
    <div class="inter-action"><strong>Action:</strong> {_esc(f["action"])}</div>
  </div>
</div>
"""
    return f"""
<section class="inter-section" id="variant-interactions">
<h2>Variant Interactions & Compound Heterozygosity <span class="pro-pill">PRO</span></h2>
<p class="inter-intro">
Multi-variant patterns that change risk qualitatively beyond what any
single variant implies — the clinical interpretations most often missed
when SNPs are reported one at a time.
</p>
<div class="inter-stats">
{inter['high_severity_count']} high-severity &middot;
{inter['moderate_severity_count']} moderate-severity findings
</div>
<div class="inter-list">{items}</div>
</section>
"""


def build_pgx_sim_html(s: dict | None) -> str:
    if not s or not s.get("available") or not s.get("drugs"):
        return ""
    items = ""
    for d in s["drugs"]:
        ae = d["combined_ae_rr"]
        ae_color = "var(--red)" if ae > 2 else ("var(--ora)" if ae > 1.3 else "var(--grn)")
        # DRUG-HIDE-01: the dose factor is the program's own dosing; the one display policy prints no figure for it, so its tile and
        # its per-gene share are left out (core/pgx_display_policy.program_dose_figure). Clearance and adverse-event risk stay.
        dose = program_dose_figure(d["combined_dose_factor"])
        dose_tile = (f'<div class="sim-metric"><div class="sim-metric-name">Dose factor</div><div class="sim-metric-val">{_esc(dose)}</div></div>'
                     if dose else "")
        def _gene_metrics(g: dict) -> str:
            # Per-gene contribution to the combined estimate. For multi-gene
            # drugs (e.g. warfarin VKORC1×CYP2C9) the combined metrics are a
            # product of these; showing each gene's share makes the result
            # auditable. Values are computed by pgx_simulation, not shown until now.
            bits = []
            if g.get("clearance") is not None:
                bits.append(f'clearance {g["clearance"]}%')
            if g.get("dose_factor") is not None and (gene_dose := program_dose_figure(g["dose_factor"])):
                bits.append(f'dose {gene_dose}')
            if g.get("ae_rr") is not None:
                bits.append(f'AE risk ×{g["ae_rr"]}')
            return (
                f' <span class="sim-gene-metrics">({" · ".join(bits)})</span>'
                if bits
                else ""
            )

        gene_lines = "".join(
            f'<div class="sim-gene-line"><strong>{_esc(g["gene"])}</strong> '
            f'<span class="pgx-pheno {("pheno-pm" if g["phenotype_code"]=="PM" else "pheno-um" if g["phenotype_code"]=="UM" else "pheno-im" if g["phenotype_code"]=="IM" else "pheno-rm" if g["phenotype_code"]=="RM" else "pheno-nm")}">{_esc(g["phenotype_code"])}</span>'
            f'{_gene_metrics(g)} '
            # DRUG-HIDE-01: the simulation's dosing note goes through the one display policy
            f'{_esc(display_text(g["gene"], d["drug"], g["phenotype_code"], g.get("note", "")))}</div>'
            for g in d["gene_findings"]
        )
        ddi_lines = "".join(
            f'<li>{_esc(label)}: {_esc(display_text(d["primary_gene"], d["drug"], "", note))}</li>'
            for label, note in d.get("ddi_notes", [])
        )
        items += f"""
<div class="sim-drug">
  <div class="sim-head">
    <span class="sim-name">{_esc(d["drug"])}</span>
    <span class="sim-gene-pill">primary: {_esc(d["primary_gene"])}</span>
  </div>
  <div class="sim-metrics">
    <div class="sim-metric">
      <div class="sim-metric-name">Relative clearance</div>
      <div class="sim-metric-val">{d["combined_clearance_pct"]}%</div>
    </div>
    {dose_tile}
    <div class="sim-metric">
      <div class="sim-metric-name">Adverse-event relative risk</div>
      <div class="sim-metric-val" style="color:{ae_color}">×{ae}</div>
    </div>
  </div>
  <div class="sim-genes">{gene_lines}</div>
  {f'<details class="sim-ddi print-open"><summary>Drug-drug-gene interactions</summary><ul>{ddi_lines}</ul></details>' if ddi_lines else ''}
</div>
"""
    return f"""
<section class="sim-section" id="pgx-simulation">
<h2>Quantitative drug-response simulation <span class="pro-pill">V5</span></h2>
<p class="sim-intro">
For each major drug, your specific gene-phenotype profile is translated into
estimated clearance rate and side-effect relative
risk vs population average. <strong>These are illustrative simulations, not
prescriptions — actual dosing requires clinical assessment.</strong>
</p>
<div class="sim-list">{items}</div>
</section>
"""


def build_medications_html(med: dict | None, pgx: dict | None = None) -> str:
    _pairs, _hide_recs, _hide_cites = hidden_drug_text(pgx)
    if not med or not med.get("reviews"):
        return ""
    cards = ""
    for r in med["reviews"]:
        if r["status"] == "unknown_drug":
            cards += f"""
<div class="med-card med-unknown">
  <div class="med-head">
    <span class="med-drug">{_esc(r["input"])}</span>
    <span class="med-note">Not in PGx catalog</span>
  </div>
  <div class="med-msg">{_esc(r["message"])}</div>
</div>
"""
            continue
        findings_html = ""
        for f in r["findings"]:
            # DRUG-HIDE-01: the recommendation, the catalog's note on the drug and a drug-gene result's citation go through the one
            # display policy; the gene, phenotype and activity score stay. A note that prints as the recommendation does is not repeated.
            _drug, _code = str(r.get("generic") or r["input"]), str(f.get("phenotype_code") or f.get("phenotype") or "")
            _rec = display_text(f["gene"], _drug, _code, f.get("recommendation"), actionable=f.get("recommendation") in _hide_recs)
            _note = display_text(f["gene"], _drug, _code, f.get("pathway_note"))
            f = dict(f, recommendation=_rec, guideline=guideline_citation(f["gene"], f.get("guideline"), _hide_cites),
                     pathway_note="" if _note == _rec else _note)
            phen = _esc(f.get("phenotype") or "—")
            phen_cls = f.get("phenotype_class", "pheno-na")
            # HV-09: an unread gene has no recommendation because its phenotype is unknown, not because none exists.
            rec = _esc(f.get("recommendation") or (
                "Gene not read from this file, so no phenotype to look up: this is not a normal result; see the gene's card for what was typed."
                if f.get("phenotype_code") == "IND" else "No drug-specific recommendation; see gene's general profile."))
            findings_html += f"""
<div class="med-finding">
  <div class="med-finding-line">
    <span class="med-gene">{_esc(f["gene"])}</span>
    <span class="med-pheno {phen_cls}">{phen}</span>
    {f'<span class="med-as">activity {_esc(f["activity_score"])}</span>' if f.get("activity_score") is not None else ''}
  </div>
  {f'<div class="med-pathway"><em>{_esc(f["pathway_note"])}</em></div>' if f.get("pathway_note") else ''}
  <div class="med-rec">{rec}</div>
  {f'<div class="med-guide">{_esc(f.get("guideline",""))}</div>' if f.get("guideline") else ''}
</div>
"""
        cards += f"""
<div class="med-card">
  <div class="med-head">
    <span class="med-drug">{_esc(r["input"])}</span>
    {('<span class="med-generic">(' + _esc(r["generic"]) + ')</span>') if r["generic"] != r["input"].lower() else ''}
  </div>
  {findings_html}
</div>
"""
    return f"""
<section class="med-section" id="medication-review">
<h2>Medication Review <span class="pro-pill">V3</span></h2>
<p class="med-intro">
Cross-referenced {med['n_input']} medication{'s' if med['n_input'] != 1 else ''}
against your pharmacogenomic phenotypes. <strong>Educational only — discuss
with your prescriber before any medication change.</strong>
</p>
<div class="med-list">{cards}</div>
</section>
"""


def build_pharmgkb_html(pk: dict | None) -> str:
    """ClinPGx/PharmGKB clinical-annotation positions typed in this input.

    High-evidence (Level 1A/1B/2A/2B) positions are shown open; the weak,
    unreplicated Level 3/4 long tail is behind a collapsed, explicitly-labeled
    disclosure. Every row is framed as an *annotated position* (with the user's
    genotype), NOT a direction-of-effect call — the source table has no risk
    allele. See module docstring for the accuracy contract.
    """
    if not pk or not pk.get("available"):
        return ""

    # Stamped by `pgx/pharmgkb.py`; neutral when absent.
    _pk_assay = pk.get("assay_noun") or "input data"

    def _level_badge(lvl: str) -> str:
        cls = "pk-lvl-high" if lvl in ("1A", "1B", "2A", "2B") else "pk-lvl-low"
        return f'<span class="pk-lvl {cls}">{_esc(lvl)}</span>'

    def _rows(entries: list[dict]) -> str:
        out = ""
        for e in entries:
            pgx_note = (
                ' <span class="pk-pgx" title="Also analyzed at allele level in '
                'the Pharmacogenomics section">↗ PGx</span>'
                if e.get("pgx_gene")
                else ""
            )
            # One row per annotation (drug group) so every association is listed.
            for a in e["annotations"]:
                drugs = ", ".join(_esc(d) for d in a.get("drugs", [])) or "—"
                phen = ", ".join(_esc(p) for p in a.get("phenotypes", [])) or "—"
                out += (
                    f"<tr>"
                    f'<td class="rsid-cell">'
                    f'<a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(e["rsid"])}" '
                    f'target="_blank" rel="noopener">{_esc(e["rsid"])}</a></td>'
                    f'<td><strong>{_esc(e["gene"])}</strong>{pgx_note}</td>'
                    f'<td class="gt-cell">{_esc(e["genotype"])}</td>'
                    f"<td>{_level_badge(a.get('level',''))}</td>"
                    f"<td>{drugs}</td>"
                    f'<td>{_esc(a.get("type",""))}</td>'
                    f"<td>{phen}</td>"
                    f"</tr>\n"
                )
        return out

    def _table(entries: list[dict]) -> str:
        return (
            f'<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>'
            f"<th>rsID</th><th>Gene</th><th>Your genotype</th><th>Evidence</th>"
            f"<th>Drug(s)</th><th>Association</th><th>Phenotype</th>"
            f"</tr></thead><tbody>{_rows(entries)}</tbody></table></div>"
        )

    high_html = _table(pk["high"]) if pk.get("high") else ""
    low_html = ""
    if pk.get("low"):
        low_html = (
            f'<details class="pk-lowtail"><summary>Weak / unreplicated '
            f"annotations — ClinPGx Level 3 & 4 ({pk['n_low']} positions). "
            f"Single-study, case-report, in-vitro, or non-significant; shown "
            f"for completeness, not for action.</summary>{_table(pk['low'])}</details>"
        )

    return f"""
<section class="pk-section" id="pharmgkb-clinical">
<h2>Pharmacogenomic Variant Annotations <span class="pro-pill">ClinPGx</span></h2>
<p class="pk-intro">
Every variant in this {_pk_assay} cross-referenced against the
<strong>ClinPGx / PharmGKB clinical-variant annotation</strong> database
({pk.get('n_dataset_rsid_rows',0):,} annotated rsIDs). You carry a genotype at
<strong>{pk['n_typed_variants']}</strong> annotated positions
({pk['n_high']} high-evidence, {pk['n_low']} weak) spanning
{pk['n_drugs']} drugs, across {pk['n_annotation_rows']} annotation records.
</p>
<div class="pk-caveat">
<strong>Read this as "positions worth knowing about," not a phenotype call.</strong>
Evidence levels are the <a href="https://www.clinpgx.org/page/clinAnnLevels"
target="_blank" rel="noopener">ClinPGx/PharmGKB clinical-annotation levels</a>
(1A/1B strong & replicated → 3/4 weak/unreplicated) — <em>not</em> CPIC
guideline strength. The source table carries no risk allele or direction of
effect, so this panel flags that you have a genotype at an annotated position;
it does not tell you which way it pushes. For the clinically-actionable genes
(marked <span class="pk-pgx">↗ PGx</span>), the dedicated <a
href="#pharmacogenomics">Pharmacogenomics</a> section — with star-allele calls
and CPIC dosing — is authoritative.
</div>
<h3 class="pk-h3">High-evidence annotations (ClinPGx Level 1A / 1B / 2A / 2B)</h3>
{high_html or f'<p class="pk-none">No high-evidence annotated positions typed in this {_pk_assay}.</p>'}
{low_html}
</section>
"""


def build_top_drugs_html(td: dict | None) -> str:
    """Top-prescribed-medications pharmacogenomic screen.

    Four tiers: drugs your genotype may affect (open); PGx drugs where your
    relevant gene is typed and normal; PGx drugs where the gene is unresolved
    in this input; and drugs with no known PGx interaction — the last three
    collapsed. Gene phenotypes come from pgx.py; drug↔gene links and evidence
    levels from CPIC + ClinPGx/PharmGKB. Nothing here is a dosing instruction —
    the Pharmacogenomics section is authoritative for direction.
    """
    if td and not td.get("available") and td.get("reason_code") == "LICENSE_DISABLED":
        return ('<section class="pgx-section" id="top-drugs"><h2>Top drugs screen</h2>'
                '<div class="pgx-caveat"><strong>Not shown (LICENSE_DISABLED).</strong> '
                f'{_esc(td.get("reason", ""))} The drug list is not evaluated in this '
                'build, so nothing here means a drug has no pharmacogenomic '
                'interaction.</div></section>')
    if not td or not td.get("available"):
        return ""

    # Stamped by `pgx/top_drugs.py`; neutral when absent.
    _td_assay = td.get("assay_noun") or "input data"

    def _pheno_cell(e: dict) -> str:
        gp = e.get("gene_phenotypes") or []
        if not gp:
            return "—"
        return "<br>".join(
            f'{_esc(p["gene"])}: <strong>{_esc(p.get("phenotype") or p.get("code") or "")}</strong>'
            for p in gp
        )

    def _lvl(e: dict) -> str:
        cp = e.get("cpic_level")
        cl = e.get("clin_level")
        bits = []
        if cp:
            bits.append(f'<span class="td-lvl td-cpic">CPIC {_esc(cp)}</span>')
        if cl:
            bits.append(f'<span class="td-lvl td-clin">PharmGKB {_esc(cl)}</span>')
        return " ".join(bits) or "—"

    def _table(rows: list[dict], with_pheno: bool) -> str:
        body = ""
        for e in rows:
            genes = ", ".join(_esc(g) for g in e.get("genes", [])) or "—"
            pheno = f"<td>{_pheno_cell(e)}</td>" if with_pheno else ""
            body += (
                f"<tr><td><strong>{_esc(e['generic'])}</strong>"
                f'<div class="td-brand">{_esc(e.get("brand",""))}</div></td>'
                f"<td>{_esc(e.get('class',''))}</td>"
                f"<td>{genes}</td>"
                f"{pheno}"
                f"<td>{_lvl(e)}</td></tr>\n"
            )
        pheno_th = "<th>Your metabolizer status</th>" if with_pheno else ""
        return (
            f'<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>'
            f"<th>Drug</th><th>Class</th><th>PGx gene(s)</th>{pheno_th}"
            f"<th>Evidence</th></tr></thead><tbody>{body}</tbody></table></div>"
        )

    actionable_html = (
        _table(td["actionable"], True)
        if td.get("actionable")
        else '<p class="td-none">No top-prescribed drug maps to a gene where your '
             f"genotype is a non-normal metabolizer (given the genes "
             f"typed in this {_td_assay}).</p>"
    )
    tn = (
        f'<details class="td-fold"><summary>Relevant gene '
        f'typed & normal ({td["n_typed_normal"]})</summary>{_table(td["typed_normal"], True)}</details>'
        if td.get("typed_normal") else ""
    )
    pr = (
        f'<details class="td-fold"><summary>Pharmacogenomically relevant, but the '
        f'gene was not resolved in this {_td_assay} ({td["n_pgx_relevant"]}) — imputation '
        f'(--impute) would resolve many</summary>{_table(td["pgx_relevant"], True)}</details>'
        if td.get("pgx_relevant") else ""
    )
    npx = (
        f'<details class="td-fold"><summary>No known pharmacogenomic interaction '
        f'in the bundled CPIC/PharmGKB databases ({td["n_no_pgx"]})</summary>'
        f'{_table(td["no_pgx"], False)}</details>'
        if td.get("no_pgx") else ""
    )

    return f"""
<section class="td-section" id="top-drugs">
<h2>Top Prescribed Drugs — Pharmacogenomic Screen <span class="pro-pill">PGx</span></h2>
<p class="td-intro">
Each of the <strong>{td['n_screened']}</strong> most commonly prescribed
medications, screened against your genome using the bundled CPIC/DPWG drug
database and the ClinPGx/PharmGKB drug table.
<strong>{td['n_with_pgx']}</strong> have documented pharmacogenomic data;
<strong>{td['n_actionable']}</strong> map to a gene where your genotype is a
non-normal metabolizer and may warrant a dosing discussion.
</p>
<div class="td-caveat">
<strong>Not a prescription or dosing instruction.</strong> Drug↔gene links and
evidence levels are from CPIC and ClinPGx/PharmGKB; your metabolizer status is
from the star-allele calls in the <a href="#pharmacogenomics">Pharmacogenomics</a>
section, which is authoritative for direction and dosing. Drugs shown as "no
known interaction" simply have no entry in the bundled databases — absence of a
gene-drug pair here is not proof of safety. Always consult your prescriber or
pharmacist.
</div>
<h3 class="td-h3">Review with your prescriber — your genotype may change dosing ({td['n_actionable']})</h3>
{actionable_html}
{tn}
{pr}
{npx}
</section>
"""
