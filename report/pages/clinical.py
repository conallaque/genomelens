# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for clinical variants, the variant watchlist, novel variants, keratoconus, imputation and references.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING

from report import evidence_context as _ev
from report import mave_context as _mv
from report.components.html import (
    _allele,
    _esc,
)
from report.components.shared import (
    level_class,
)
from report.roh_context import homozygous_in_roh_html as _roh_context
from risk.clinvar_condition_names import condition_display

if TYPE_CHECKING:
    from risk.contracts import ClinicalVariantsResult

logger = logging.getLogger(__name__)


def build_references_html(refs: list[dict] | None) -> str:
    if not refs:
        return ""
    rows = ""
    cur_cat = None
    for r in refs:
        if r["category"] != cur_cat:
            cur_cat = r["category"]
            rows += f'<tr class="ref-cat-row"><td colspan="5"><strong>{_esc(cur_cat)}</strong></td></tr>'
        pmid_links = " ".join(
            f'<a href="https://pubmed.ncbi.nlm.nih.gov/{p}" target="_blank" '
            f'rel="noopener">PMID:{p}</a>'
            for p in r.get("pmids", [])
        ) or "<span class='ref-no-pmid'>—</span>"
        guidelines = ""
        if r.get("guidelines"):
            guidelines = "<br>" + "; ".join(_esc(g) for g in r["guidelines"])
        # ClinVar clinical-significance assertion, curated per reference but
        # previously dropped. Shown as a labeled tag in the evidence cell.
        clinvar = ""
        if r.get("clinvar"):
            clinvar = f'<br><span class="ref-clinvar">ClinVar: {_esc(r["clinvar"])}</span>'
        rows += f"""
<tr>
<td class="rsid-cell"><a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(r["rsid"])}" target="_blank" rel="noopener">{_esc(r["rsid"])}</a></td>
<td><strong>{_esc(r["gene"])}</strong> {_esc(r["variant_name"])}</td>
<td><span class="ref-level {level_class(r["evidence_level"])}">{_esc(r["evidence_level"])}</span></td>
<td class="sum-cell">{_esc(r["evidence_summary"])}{clinvar}{guidelines}</td>
<td class="ref-pmids">{pmid_links}</td>
</tr>
"""
    return f"""
<section class="ref-section" id="references">
<h2>References & evidence <span class="pro-pill">PRO</span></h2>
<p class="ref-intro">
Per-variant evidence levels and primary literature for the cataloged
findings in this report. Levels: <strong>CPIC A/B/C</strong> (pharmacogenomic
clinical practice guidelines), <strong>Clinical-Validated</strong> (single-
variant disease association at clinical-grade evidence), <strong>GWAS-A</strong>
(genome-wide significant, replicated in meta-analysis),
<strong>Population-Validated</strong> (population-genetic studies),
<strong>Cataloged</strong> (peer-reviewed GWAS or clinical literature; not
in this report's curated reference catalog).
</p>
<div class="tbl-wrap">
<table class="ref-tbl">
<thead><tr>
<th>rsID</th><th>Gene / Variant</th><th>Evidence Level</th>
<th>Summary</th><th>PMIDs</th>
</tr></thead>
<tbody>{rows}</tbody>
</table>
</div>
</section>
"""


# ── V3 section renderers ──────────────────────────────────────────────────────

def build_imputation_html(imp: dict | None) -> str:
    if not imp:
        return ""
    if not imp.get("available"):
        return (
            '<section class="impute-section" id="imputation">'
            '<h2>Imputation Status <span class="pro-pill">V3</span></h2>'
            f'<div class="impute-warn">Imputation not run — {_esc(imp.get("reason",""))}</div>'
            '</section>'
        )
    n_chip = imp.get("n_chip", 0)
    n_imp = imp.get("n_imputed", 0)
    pct_imp = 100 * n_imp / max(n_chip + n_imp, 1)
    return f"""
<section class="impute-section" id="imputation">
<h2>Statistical Imputation <span class="pro-pill">V3</span></h2>
<p class="impute-intro">
Genotypes were imputed using <strong>Beagle 5.4</strong> against the
<strong>1000 Genomes Phase 3</strong> reference panel. Imputation infers
likely genotypes at sites not directly typed by the chip, dramatically
expanding the variant set available for downstream polygenic scoring.
Each imputed variant carries a Beagle DR2 (R²) quality score; the report
filters at DR2 ≥ {_esc(imp.get('min_r2', 0.3))}.
</p>
<div class="impute-stats">
  <div class="impute-stat"><div class="impute-n">{n_chip:,}</div><div class="impute-l">Chip-typed variants</div></div>
  <div class="impute-stat impute-stat-imp"><div class="impute-n">{n_imp:,}</div><div class="impute-l">Imputed variants (DR2≥{imp.get('min_r2',0.3)})</div></div>
  <div class="impute-stat"><div class="impute-n">{pct_imp:.0f}%</div><div class="impute-l">of dataset from imputation</div></div>
  <div class="impute-stat"><div class="impute-n">{('cache' if imp.get('from_cache') else 'fresh')}</div><div class="impute-l">Source</div></div>
</div>
{f'<div class="impute-warn">Per-chromosome failures: {len(imp.get("failures",[]))}.</div>' if imp.get('failures') else ''}
</section>
"""


def build_keratoconus_html(ka: dict | None) -> str:
    """Eye Health: the person's keratoconus and brittle cornea syndrome assessment (econ/keratoconus_wgs.person_assessment, 2026-10-13).
    Reporting only; nothing here is priced."""
    if not ka:
        return ""
    bcs, pg = ka.get("brittle_cornea") or {}, ka.get("polygenic") or {}
    li = lambda xs: "".join(f"<li>{_esc(x)}</li>" for x in xs)
    rows = [f'<div><span class="prs-lab">Assessment:</span> <strong>{_esc(ka["headline"])}</strong></div>',
            f'<div><span class="prs-lab">Brittle cornea syndrome (ZNF469, PRDM5):</span> {_esc(bcs.get("meaning", ""))}</div>']
    if bcs.get("variants"):
        rows.append("<ul>" + li(f'{v["gene"]} {v["chrom"]}:{v["pos"]} {_allele(v["ref"])}>{_allele(v["alt"])} ({v["zygosity"]}, {v["significance"]}, '
                                f'{v["stars"]} star)' for v in bcs["variants"]) + "</ul>")
    if bcs.get("actions"):
        rows.append('<div><span class="prs-lab">What the result enables:</span></div><ul>' + li(bcs["actions"]) + "</ul>")
    rows.append(f'<div><span class="prs-lab">Polygenic keratoconus risk:</span> {_esc(pg.get("meaning", ""))}</div>')
    if pg.get("estimand_note"):
        rows.append(f'<div class="prs-na">{_esc(pg["estimand_note"])}</div>')
    if pg.get("window_note"):
        rows.append(f'<div class="prs-na">{_esc(pg["window_note"])}</div>')
    if ka.get("other_cornea_findings"):
        rows.append('<div><span class="prs-lab">Other cornea-linked findings (reported as their own condition, not keratoconus risk):</span></div><ul>'
                    + li(f'{f["gene"]}: {condition_display(f.get("condition"), f["gene"])} ({f.get("zygosity")}); evidence: {f["keratoconus_evidence"]}'
                         for f in ka["other_cornea_findings"]) + "</ul>")
    if ka.get("zero_star_noted"):
        rows.append('<div><span class="prs-lab">Seen, not reported as a risk (ClinVar 0 stars):</span></div><ul>'
                    + li(f'{z["gene"]} {z["chrom"]}:{z["pos"]} {_allele(z["ref"])}>{_allele(z["alt"])} ({z.get("zygosity")}; ClinVar: {condition_display(z.get("condition"), z["gene"])}). '
                         f'{z["why_not_reported"]}' for z in ka["zero_star_noted"]) + "</ul>")
    rows.append('<div><span class="prs-lab">What a genome cannot say:</span></div><ul>' + li(ka.get("cannot_say") or ()) + "</ul>")
    rows.append(f'<div class="prs-na">{_esc(ka.get("note", ""))}</div>')
    return ('<section class="epgs-section" id="keratoconus">'
            '<h2>Eye health: keratoconus and brittle cornea syndrome</h2>' + "".join(rows) + "</section>")


def _acmg_sf_badge(f: dict) -> str:
    """A finding's ACMG SF label (lane B, B7: `acmg_secondary`, `acmg_sf_version`): a badge when its gene is on the current
    list; nothing when it is not, or when the result predates the label."""
    if f.get("acmg_secondary") is not True or not f.get("acmg_sf_version"):
        return ""
    return (' <span class="acmg-sf-badge" style="font-size:.68em;font-weight:700;letter-spacing:.03em;color:#0b5394;'
            'background:#e8f0fb;border:1px solid #c4d7f2;border-radius:4px;padding:1px 6px;vertical-align:middle" '
            f'title="This gene is on the ACMG Secondary Findings list">ACMG SF v{_esc(str(f["acmg_sf_version"]))}</span>')


def _acmg_sf_note(f: dict) -> str:
    """Where a finding's ACMG SF label and its bucket disagree, the note lane B writes on it (`acmg_sf_note`)."""
    note = f.get("acmg_sf_note")
    return f'\n  <div class="acmg-sf-note" style="color:#8a6100;font-size:.8em;margin-top:3px">{_esc(str(note))}.</div>' \
        if note else ""


def _gene_attribution_text(f: dict) -> str:
    """E-409, E-413: what to say about the gene of a variant ClinVar lists on several. A variant whose gene a protein change or a canonical splice site decided ("hgvs"), or that has one gene ("single"), or
    that comes from an older result ("unknown"), has nothing to say. "listed_first": the program could not tell which listed gene the variant is on (a UTR or intron position is not taken as evidence), so the
    first listed is shown. "acmg_uncertain": an uncertain variant kept under its first listed ACMG gene, whose promoter or UTR it lies in, although another listed gene has a coding change."""
    listed = [g for g in (f.get("genes_listed") or []) if g]
    how = f.get("gene_attribution")
    if len(listed) < 2 or how not in ("listed_first", "acmg_uncertain"):
        return ""
    names = f"{len(listed)} genes for this variant ({_esc(', '.join(listed))})"
    if how == "listed_first":
        return (f"ClinVar lists {names}. The program could not tell from the variant's transcript names which of them it is on, so the first listed is shown: "
                "check the gene before relying on it.")
    return (f"ClinVar lists {names}. This uncertain variant is counted under {_esc(str(f.get('gene')))}, an ACMG gene, because it lies in that gene's promoter or UTR and no "
            "submitter currently describes it on the other gene's transcript; it cannot be acted on either way.")


def _gene_attribution_note(f: dict) -> str:
    """The note under a finding (see `_gene_attribution_text`); said on the finding, because a gene is what a reader acts on."""
    text = _gene_attribution_text(f)
    return f'\n  <div class="gene-attribution-note" style="color:#8a6100;font-size:.8em;margin-top:3px">{text}</div>' if text else ""


def _acmg_sf_intro(cv: dict, buckets: dict) -> str:
    """One line above the buckets, once the findings carry their ACMG SF label: what the label and the buckets each
    follow."""
    if not any("acmg_sf_version" in f for items in buckets.values() for f in items or []):
        return ""
    sf = cv.get("acmg_sf") or {}
    version = _esc(str(sf.get("version") or "3.3"))
    cite = f" (PMID {_esc(str(sf['pmid']))})" if sf.get("pmid") else ""
    return (f'<p class="acmg-sf-intro" style="color:#5b6673;font-size:.88em;margin:8px 0 2px">Each finding says whether its '
            f'gene is on the ACMG Secondary Findings list, version {version}{cite}. The buckets below still follow the '
            "engine's older gene map; where the two disagree, the finding says so.</p>")


def _structural_sentence(cv) -> str:
    """The line about structural variants: the blanket "not assessed" wording when no SV file was read; otherwise what the provider's calls say (G3 H-08, `risk/acmg_structural.py`)."""
    st = cv.get("structural")
    if not st:
        return ("Small variants only: structural and copy-number variants (for example a large deletion) are not assessed, so a gene with no finding here is not shown "
                "to have no pathogenic change.")
    from risk.acmg_structural import describe_hit
    callers = " and ".join(st["callers"])
    head = (f"Structural variants: the file's {_esc(callers)} calls ({st['n_events']} events passed the caller's filter"
            + (f", {st['n_filtered']} did not and are not counted" if st["n_filtered"] else "") + ") were read beside the small variants. ")
    if st["hits"]:
        body = ("These overlap an ACMG SF gene, each a call to review and not a classified finding, since overlapping a gene is not being a pathogenic variant of it: "
                + "; ".join(_esc(describe_hit(h)) for h in st["hits"]) + ". ")
    else:
        body = "None overlaps an ACMG SF gene. "
    return head + body + _esc(st["limit"]) + " A gene with no finding here is not shown to have no pathogenic change."


def build_clinical_variants_html(cv: ClinicalVariantsResult | None, build: str | None = None, roh_result: dict | None = None) -> str:
    """Phase-2 ClinVar rare/pathogenic screen. Deliberately conservative: strong
    framing, star-graded confidence, and a MANDATORY negative-result statement
    (shown whether findings are present or not) so an empty list is never read
    as 'clear'. `build` is the input's build (the screen's own coordinates are in it); the optional MaveDB assay scores are matched by GRCh38 allele, so
    a card shows one only when it is "grch38" and the pack is installed."""
    if not cv:
        return ""
    if not cv.get("available"):
        # Still render a short informational block so the section isn't silently
        # missing (e.g. ClinVar table not downloaded).
        reason = _esc(cv.get("reason", "not available"))
        return f"""
<section class="clinvar-section" id="clinical-variants">
<h2>Clinical variants (ClinVar) <span class="pro-pill">V6.22</span></h2>
<div class="anc-caveat">Rare/pathogenic-variant screening not run: {reason}</div>
<div class="anc-caveat" style="margin-top:8px">{_esc(cv.get('negative_disclaimer',''))}</div>
</section>"""

    def _stars(n):
        return "★" * n + "☆" * (4 - n)

    cat_meta = [
        # the bucket follows the engine's older gene map, not the ACMG SF list (lane B, B7): each finding carries its own label
        ("actionable", "🚨 Actionable (the engine's actionable-gene map)", "#b3261e"),
        ("affected", "Affected-consistent (recessive homozygous)", "#b3261e"),
        ("possible_compound_het", "Possible compound heterozygote (phase unknown)", "#d29922"),
        ("dominant_risk", "Dominant-gene risk variant", "#d29922"),
        ("xlinked", "X-linked variant", "#d29922"),
        ("carrier", "Carrier (recessive heterozygous)", "#2a9d8f"),
        ("uncertain_inheritance", "Pathogenic; inheritance not determined", "#5b6673"),
    ]
    buckets = cv.get("buckets", {})
    groups_html = ""
    mave_used = False
    for key, label, color in cat_meta:
        items = buckets.get(key) or []
        if not items:
            continue
        rows = ""
        for f in items:
            mave_line = _mv.allele_html(f, build)      # experimental functional-assay scores for this exact allele; "" unless the optional MaveDB pack is installed and the input is GRCh38
            mave_used = mave_used or bool(mave_line)
            rows += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid {color};border-radius:6px;
     padding:10px 13px;margin:7px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{_esc(f['gene'])}{_acmg_sf_badge(f)}
      <span style="font-weight:400;color:#8a94a3;font-size:.85em"> · {_esc(condition_display(f['condition'], f['gene']))}</span></span>
    <span style="font-size:.8em;color:{color};font-weight:700" title="ClinVar review confidence">{_stars(f['stars'])}</span>
  </div>
  <div style="color:#4a5560;line-height:1.5;font-size:.9em;margin-top:3px">{_esc(f['interpretation'])}</div>{_acmg_sf_note(f)}{_gene_attribution_note(f)}{_ev.finding_context_html(f['gene'], f)}{mave_line}{_roh_context(f, roh_result)}
  <div style="font-size:.74em;color:#9aa4b0;margin-top:3px">
    {_esc(f['chrom'])}:{f['pos']} {_esc(_allele(f['ref']))}&gt;{_esc(_allele(f['alt']))} · {_esc(f['significance'])} ·
    {_esc(f['zygosity'])} · inheritance {_esc(f.get('inheritance','unknown'))}</div>
</div>"""
        groups_html += f'<h3 style="margin:14px 0 4px;color:{color}">{label} ({len(items)})</h3>{rows}'
    groups_html = _acmg_sf_intro(cv, buckets) + groups_html if groups_html else groups_html
    if groups_html:
        groups_html += _ev.finding_sources_html(f for items in buckets.values() for f in items or [])      # the optional packs' source line; "" unless one supplied a line above
    if mave_used:
        groups_html += _mv.sources_html()

    vus_html = ""
    if cv.get("vus_in_acmg"):
        vus_rows = "".join(
            f"<li>{_esc(f['gene'])} — {_esc(condition_display(f['condition'], f['gene']))} "
            f"<span style='color:#9aa4b0'>({_esc(f['chrom'])}:{f['pos']}, {_stars(f['stars'])})</span>{_gene_attribution_note(f)}</li>"
            for f in cv["vus_in_acmg"])
        vus_html = f"""
<h3 style="margin:14px 0 4px;color:#5b6673">Variants of uncertain significance in actionable genes ({cv['n_vus_in_acmg']})</h3>
<p style="color:#8a94a3;font-size:.88em">Uncertain = <strong>not actionable</strong>. Listed only
because they fall in ACMG genes and may be reclassified in future ClinVar releases. Do not act on these.</p>
<ul style="margin:4px 0 0 18px;font-size:.9em">{vus_rows}</ul>"""

    none_found = cv["n_plp"] == 0
    headline = (
        '<div style="background:linear-gradient(135deg,#f2f9f4,#eef4fb);border:1px solid #cfe3d6;'
        'border-radius:10px;padding:14px 18px;margin:10px 0">'
        '<strong>No ClinVar-classified pathogenic variants matched.</strong> '
        'That is reassuring but limited — read the statement below.</div>'
        if none_found else
        f'<div style="background:linear-gradient(135deg,#fdf3f3,#f7f4fc);border:1px solid #f0cfcf;'
        f'border-radius:10px;padding:14px 18px;margin:10px 0">'
        f'<strong>{cv["n_plp"]}</strong> pathogenic / likely-pathogenic variant(s) matched — '
        f'{cv["n_actionable"]} actionable, {cv["n_carrier"]} carrier, {cv["n_affected"]} '
        f'affected-consistent'
        + (f', {cv["n_xlinked"]} X-linked' if cv.get("n_xlinked") else '')
        + '. <strong>These are screening signals, not diagnoses.</strong></div>')

    return f"""
<section class="clinvar-section" id="clinical-variants">
<h2>Clinical variants (ClinVar) <span class="pro-pill">V6.22</span></h2>
<p class="anc-intro">
Whole-genome/exome screen against <strong>ClinVar</strong> for known
pathogenic / likely-pathogenic variants — the sequencing-grade layer a chip
can't reach. Confidence is graded by ClinVar review stars (★); only ≥1★ P/LP
findings are shown. {cv['n_scanned']:,} VCF variants scanned.
</p>
{headline}
<div class="anc-caveat" style="margin-top:6px"><strong>Assay scope: {_esc(cv.get('assay_scope','UNKNOWN'))}.</strong>
{_esc(cv.get('assay_scope_note',''))}
<br>{_structural_sentence(cv)}{_ev.dosage_html((cv.get('structural') or {}).get('hits'))}</div>
<div style="background:#fff6e5;border-left:4px solid #d29922;border-radius:0 8px 8px 0;
     padding:12px 16px;margin:10px 0;line-height:1.55;font-size:.92em">
  ⚠️ <strong>{_esc(cv.get('negative_disclaimer',''))}</strong></div>
{groups_html}
{vus_html}
{_gene_status_html(cv)}
{_watchlist_html(cv)}
{_literature_dossier_html(cv)}
<div class="anc-caveat" style="margin-top:14px">{_esc(cv.get('disclaimer',''))}</div>
</section>
"""


_GENE_STATE_LABEL = {
    "PATHOGENIC_MATCHED": ("Pathogenic match", "#b42318"), "UNCERTAIN_ONLY": ("Uncertain only", "#8a6d00"),
    "CHECKED_NONE_FOUND": ("Checked, none found", "#1f7a3f"), "PARTLY_CHECKED": ("Partly checked", "#8a6d00"),
    "NOT_CHECKED": ("Not checked", "#5b6673"), "NO_KNOWN_SITES": ("No known sites", "#5b6673"),
    "READS_SHOW_ALLELE": ("Reads show an allele", "#b42318"),
}


def _sites_read_cell(r: dict) -> str:
    """Known sites read, with the source split when the alignment's reads were asked: "N / M" and, under it, "VCF a / BAM b"."""
    cell = f"{r['sites_read']:,} / {r['pathogenic_sites']:,}"
    if "sites_read_bam" in r:
        cell += (f"<br><span style='color:#8a94a3;font-size:.9em'>VCF {int(r['sites_read_vcf']):,} / "
                 f"BAM {int(r['sites_read_bam']):,}</span>")
    return cell


def _gene_status_html(cv: dict) -> str:
    """What was checked, gene by gene (risk/variant_watch.py): one row per ACMG secondary-findings gene, the share of its KNOWN
    pathogenic ClinVar sites this file reads, and the SMN1 copy-number statement. "Checked, none found" is about known sites only."""
    rows = cv.get("gene_status") or []
    smn = cv.get("smn_statement") or {}
    if not rows and not smn:
        return ""
    counts = {}
    for r in rows:
        counts[r["state"]] = counts.get(r["state"], 0) + 1
    summary = " · ".join(f"{_GENE_STATE_LABEL.get(k, (k, ''))[0]} {v}" for k, v in sorted(counts.items(), key=lambda kv: -kv[1]))
    body = "".join(
        f"<tr><td>{_esc(r['gene'])}</td>"
        f"<td style='color:{_GENE_STATE_LABEL.get(r['state'], ('', '#5b6673'))[1]};font-weight:600'>"
        f"{_esc(_GENE_STATE_LABEL.get(r['state'], (r['state'], ''))[0])}</td>"
        f"<td style='text-align:right'>{_sites_read_cell(r)}</td>"
        f"<td style='color:#5b6673'>{_esc(r['text'])}{(' — ' + _esc(r['caveat'])) if r.get('caveat') else ''}</td></tr>"
        for r in rows)
    smn_html = (f"<p style='margin:8px 0 0'><strong>SMN1 (spinal muscular atrophy):</strong> {_esc(smn.get('text', ''))}</p>"
                if smn else "")
    return f"""
<h3 style="margin:16px 0 4px;color:#2b3440">What was checked, gene by gene ({len(rows)} ACMG actionable genes)</h3>
<p style="color:#5b6673;font-size:.88em">{_esc(summary)}. Each row counts the gene's <strong>known</strong> pathogenic ClinVar sites
this file reads (an explicit call, a reference block of adequate depth for single-base sites, or a declared callable region){_reads_basis(cv)}. A variant
ClinVar has not yet classified is not covered by "checked". Every run saves a dated snapshot (<code>variant_watch.json</code>); after a
ClinVar update, re-run with <code>--compare</code> on the previous <code>tier1_results.json</code> to see which variants you carry ClinVar
has reclassified, in either direction.</p>
{_reads_show_html(rows)}{_partly_read_html(rows)}<details class="print-open" open><summary style="cursor:pointer;font-size:.9em">All {len(rows)} genes</summary>
<table style="width:100%;font-size:.85em;border-collapse:collapse;margin-top:6px">
<tr style="text-align:left;color:#5b6673"><th>Gene</th><th>Status</th><th style="text-align:right">Sites read</th><th>Detail</th></tr>
{body}</table></details>
{smn_html}"""


def _reads_basis(cv: dict) -> str:
    """The clause that says the alignment's reads were asked too, and by what rule, when they were (risk/variant_watch.py)."""
    reads = (cv.get("site_coverage") or {}).get("reads") or {}
    if not reads.get("available"):
        return ""
    caveat = (" The alignment's identity check was inconclusive, so these reads are matched to the variant file with that caveat."
              if reads.get("identity") == "inconclusive" else "")
    return (", or, where the file is silent, by the alignment given with --bam: the site is covered by at least 10 usable reads "
            "(mapping quality 50 or more, base quality 15 or more; 20 for an insertion or deletion), at least half its reads are "
            "confidently placed, and no known pathogenic allele there is carried by 3 or more reads making 15% or more of them "
            "(&ldquo;VCF a / BAM b&rdquo; under each count says which source read the site)" + _esc(caveat))


def _reads_show_html(rows: list) -> str:
    """Known pathogenic alleles the alignment's reads carry at sites the variant file is silent at, named above the table so they are
    never left inside it: each with its reads. Not findings: the callset did not call them, so a caller or a laboratory must confirm."""
    seen = [(r["gene"], s_, a) for r in rows for s_ in (r.get("reads_show_allele") or []) for a in s_.get("alleles") or []]
    if not seen:
        return ""
    items = "; ".join(f"{_esc(str(g))} {_esc(str(s_['chrom']))}:{int(s_['pos']):,} {_esc(a['ref'])}&gt;{_esc(a['alt'])} "
                      f"({_esc(a.get('reason', ''))})" for g, s_, a in seen[:12])
    more = f"; {len(seen) - 12} more in <code>variant_watch.json</code>" if len(seen) > 12 else ""
    return (f"<p style='font-size:.88em;color:#b42318'><strong>The reads show {len(seen)} known pathogenic allele(s) the variant file "
            f"did not call:</strong> {items}{more}. These are not findings: confirm each with a variant caller on this alignment or in an "
            "accredited laboratory before acting on it.</p>\n")


def _partly_read_html(rows: list) -> str:
    """HV-06: the ACMG genes this file read only part of, named in the text above the table, so a "nothing found" line shows its basis
    without opening anything: each gene with the known pathogenic sites read out of all of them."""
    part = [r for r in rows if int(r.get("sites_read") or 0) < int(r.get("pathogenic_sites") or 0)]
    if not part:
        return ""
    items = ", ".join(f"{_esc(str(r['gene']))} {int(r['sites_read']):,}/{int(r['pathogenic_sites']):,}" for r in part)
    return (f"<p style='font-size:.88em'><strong>Read only in part ({len(part)} of {len(rows)} genes, known pathogenic sites read/all):</strong> "
            f"{items}. A gene read in part can carry a known pathogenic variant at a site this file did not read.</p>\n")


def _literature_dossier_html(cv: dict) -> str:
    """Findings in genes that have no health-economic model get an evidence dossier (econ/literature_draft.py), read from disk: sentences
    of PubMed abstracts that state a number, each with its PMID, labeled DRAFT. No value is computed and none enters any total."""
    try:
        from econ.output.literature_draft import TOPIC_LABEL, dossier_rows
        rows = dossier_rows(cv)
    except Exception as exc:
        logger.warning("building the literature dossier rows failed (%s: %s); "
                       "the clinical page leaves the dossier list out", type(exc).__name__, exc)
        return ""
    if not rows:
        return ""
    blocks = []
    from report.calculated_total import gene_values_html
    for r in rows:
        d = r["dossier"]
        # THE SAME VALUES THE REST OF THE REPORT CARRIES FOR THE GENE (project, 2026-12-02): "no model" is said only where no labeled value exists
        calc = gene_values_html(r["gene"])
        if d is None:
            blocks.append(f"<li><strong>{_esc(r['gene'])}</strong> ({_esc(condition_display(r['condition'], r['gene']))}): "
                          + ("no draft dossier yet; no evidence-qualified model." if calc else "no model and no draft dossier yet.")
                          + calc + "</li>")
            continue
        topics = "".join(
            f"<li><em>{_esc(TOPIC_LABEL[t])}</em>: " + " ".join(
                f"&ldquo;{_esc(c['quote'])}&rdquo; <span style='color:#8a94a3'>(PMID {_esc(c['pmid'])}, {_esc(c.get('year') or '')})</span>"
                for c in cands[:2]) + "</li>"
            for t, cands in d["topics"].items() if cands)
        gaps = ", ".join(TOPIC_LABEL[g].lower() for g in d["gaps"])
        blocks.append(f"<li><strong>{_esc(r['gene'])}</strong> ({_esc(condition_display(r['condition'], r['gene']))}): evidence found for {_esc(d['readiness'])} "
                      f"topics" + (f"; none found for {_esc(gaps)}" if gaps else "") + f"<ul>{topics}</ul>{calc}</li>")
    return f"""
<h3 style="margin:16px 0 4px;color:#5b6673">Literature dossier (draft) for findings with no health-economic model</h3>
<p style="color:#8a94a3;font-size:.88em"><strong>DRAFT, UNVERIFIED.</strong> These genes have no evidence-qualified model here. Where the
program calculated a labeled value for a gene it is shown under the gene, in no total; where it did not, no cost or QALY is estimated. Each line is a sentence of a PubMed abstract that states a number, kept with its PMID, drafted beforehand from public
gene lists (nothing about your genome was sent anywhere). It is not a parameter and was not read in full; read the source before relying
on it.</p>
<ul style="font-size:.88em;line-height:1.5">{''.join(blocks)}</ul>"""


_WATCH_SHOWN = 200


def _watch_stars(n) -> str:
    n = int(n or 0)
    return "★" * n + "☆" * (4 - n)


def _watch_counts_sentence(kinds: dict) -> str:
    """The counts line of the variant watch as a sentence with its noun (ledger E-412: it read "{n} uncertain and {m} conflicting in ClinVar.", adjectives with nothing to modify)."""
    def variants(n: int, what: str) -> str:
        return f"{n:,} variant{'' if n == 1 else 's'} {what}"
    return f"{variants(kinds.get('uncertain', 0), 'of uncertain significance')} and {variants(kinds.get('conflicting', 0), 'with conflicting classifications')} in ClinVar."


def _watchlist_html(cv: dict) -> str:
    """Uncertain and conflicting ClinVar variants in ANY gene (risk/variant_watch.py): not findings and not actionable, kept so that a
    later reclassification of a variant the person carries is noticed. No coverage claim is made for these genes."""
    w = cv.get("watchlist") or {}
    if not w:
        return ""
    if not w.get("available"):
        return (f"<p style='color:#8a94a3;font-size:.85em;margin-top:12px'><strong>Variant watch, other genes:</strong> "
                f"{_esc(w.get('reason', 'not available'))}</p>")
    items = w["items"]
    kinds = w.get("by_kind") or {}
    n = len(items)

    def _row(h: dict) -> str:
        return (f"<tr><td>{_esc(h['gene'])}</td><td>{_esc(h['chrom'])}:{h['pos']} {_esc(_allele(h['ref']))}&gt;{_esc(_allele(h['alt']))}</td>"
                f"<td>{'uncertain' if h['kind'] == 'U' else 'conflicting'}</td><td>{_watch_stars(h['stars'])}</td><td>{_esc(h['zygosity'])}</td></tr>")

    # RC7 H-10: every row is printed (nothing computed is hidden), in pages of _WATCH_SHOWN rows
    pages = "".join(
        f'<details class="print-open"{" open" if lo == 0 else ""}><summary style="cursor:pointer;font-size:.9em">Rows {lo + 1:,} to {min(lo + _WATCH_SHOWN, n):,} of {n:,}</summary>'
        '<table style="width:100%;font-size:.84em;border-collapse:collapse;margin-top:6px">'
        '<tr style="text-align:left;color:#5b6673"><th>Gene</th><th>Variant</th><th>ClinVar</th><th>Review</th><th>Zygosity</th></tr>'
        + "".join(_row(h) for h in items[lo:lo + _WATCH_SHOWN]) + "</table></details>"
        for lo in range(0, n, _WATCH_SHOWN))
    return f"""
<h3 style="margin:16px 0 4px;color:#5b6673">Variant watch: uncertain or conflicting variants in other genes ({w['n']:,})</h3>
<p style="color:#8a94a3;font-size:.88em">{_watch_counts_sentence(kinds)}
<strong>Not actionable and not findings.</strong> {_esc(w.get('note', ''))} Listed most-reviewed first; no claim is made that these genes
were fully checked. All {n:,} are listed below, {_WATCH_SHOWN} to a page.</p>
{pages}"""


def _chromosomes_scored(nv: dict) -> str:
    """Which chromosomes the carried variants were queried on (RC7 D-A-200): the screen once stopped silently at 3 million, mid-chr14."""
    chroms = nv.get("chromosomes_scored") or []
    if not chroms:
        return ""
    return f", on {len(chroms)} chromosome{'s' if len(chroms) != 1 else ''} ({_esc(', '.join(chroms))}), every carried SNV in the file"


def _could_not_count_reason(nv: dict) -> str:
    """Why the novel-variant screen could not count, from the counters `risk.novel_variants` keeps (ledger E-873)."""
    queried = int(nv.get("n_queried") or 0)
    unrecognized = int(nv.get("n_unrecognized_class") or 0)
    if queried == 0:
        return "No carried single-base variant reached a predictor table."
    if unrecognized:
        return f"{unrecognized:,} predictor rows carried a class name this version does not recognize, so they could not be counted as damaging or not."
    return (f"{queried:,} carried variants were queried and none met a row of the predictor table, which points to a table or contig-naming problem "
            "and says nothing about risk.")


def _standard_note() -> str:
    from risk.novel_variants import STANDARD_INTERPRETATION
    return STANDARD_INTERPRETATION


def _card_note(f: dict) -> str:
    """What is the card's own in a finding's interpretation: the standard predictor sentence (printed once above the cards, RC7 G7 X-03) is left out, a multi-base note or anything else stays."""
    from risk.novel_variants import STANDARD_INTERPRETATION
    return str(f.get("interpretation") or "").replace(STANDARD_INTERPRETATION, "").strip()


def build_novel_variants_html(nv: dict | None) -> str:
    """Phase-3 computational novel/rare-variant screen. Every finding is a MODEL
    PREDICTION, not a clinical call — the framing, per-finding label, and mandatory
    disclaimers all say so. Never presented with ClinVar-style certainty."""
    if not nv:
        return ""
    if not nv.get("available"):
        reason = _esc(nv.get("reason", "not available"))
        return f"""
<section class="clinvar-section" id="novel-variants">
<h2>Novel &amp; Rare Variants (predicted) <span class="pro-pill">Phase 3</span></h2>
<div class="anc-caveat">Computational predictor screen not run: {reason}</div>
<div class="anc-caveat" style="margin-top:8px">{_esc(nv.get('negative_disclaimer',''))}</div>
</section>"""

    # THE PRODUCER'S BUCKETS (HV-02, ledger E-335). `risk.novel_variants._classify` writes these keys, labels and counts; this page read a
    # retired schema (`predicted_pathogenic_rare` ..., `n_predicted_pathogenic`), so it printed "none predicted damaging" and no rows while the
    # economics priced the same variants. Display order is the producer's: evidenced frequency states above unevidenced ones.
    from risk.novel_variants import B_ABSENT, B_COMMON, B_RARE, B_SPLICE, B_UNCERTAIN, B_UNRESOLVED
    order = ((B_SPLICE, "#b3261e"), (B_RARE, "#b3261e"), (B_ABSENT, "#b3261e"), (B_UNRESOLVED, "#8f5f15"), (B_COMMON, "#5b6673"),
             (B_UNCERTAIN, "#5b6673"))
    labels = nv.get("bucket_labels") or {}
    buckets = nv.get("buckets", {})
    # the scores are the predictors' own precomputed, published values (the project's provenance labels, 2026-11-29); the rarity is gnomAD's
    from core import provenance_labels as _pl
    from report.components.provenance_label import label_html
    _src = ", ".join(f"{p['name']} ({p['license']})" for p in nv.get("predictors_used", []) if isinstance(p, dict)) or "the predictors named above"
    _pub_scores = label_html(_pl.PUBLISHED, f"scores from the precomputed tables of {_src}")
    groups_html = ""
    mave_used = False
    for key, color in order:
        items = buckets.get(key) or []
        if not items:
            continue
        rows = ""
        for f in items:
            mave_line = _mv.allele_html(f, nv.get("input_build"))      # experimental functional-assay scores for this exact allele; "" unless the optional MaveDB pack is installed and the input is GRCh38
            mave_used = mave_used or bool(mave_line)
            gene = _esc(f.get("gene") or "gene not assigned")
            guess = (' <span style="font-weight:400;color:#5b6673;font-size:.85em">(gene from the position, a guess)</span>'
                     if f.get("gene_basis") == "coordinate_window" else "")
            strength = _esc(f.get("predictor_strength") or "")
            freq = _esc(f.get("frequency_basis") or "")
            rows += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid {color};border-radius:6px;
     padding:10px 13px;margin:7px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{gene}{guess}</span>
    <span style="font-size:.78em;color:#4a5560;font-weight:700">{strength}</span>
  </div>
  <div style="color:#4a5560;line-height:1.5;font-size:.9em;margin-top:3px">{_esc(_card_note(f))}
    <strong>Research tier, not clinically supported.</strong></div>
  <div style="font-size:.78em;color:#5b6673;margin-top:3px">
    {_esc(f['chrom'])}:{f['pos']} {_esc(_allele(f['ref']))}&gt;{_esc(_allele(f['alt']))} · {_esc(f.get('zygosity','?'))}{f' · {freq}' if freq else ''}<br>
    {_esc(f.get('evidence',''))}<br>{_pub_scores}</div>{mave_line}
</div>"""
        groups_html += f'<h3 style="margin:14px 0 4px;color:{color}">{_esc(labels.get(key, key))} ({len(items)})</h3>{rows}'
    if mave_used:
        groups_html += _mv.sources_html()

    n_pred = int(nv.get("n_predicted_damaging") or 0)
    parts = [(nv.get("n_confirmed_rare"), "confirmed rare in gnomAD"), (nv.get("n_absent_from_gnomad"), "not observed in gnomAD"),
             (nv.get("n_frequency_unresolved"), "frequency not established"), (nv.get("n_confirmed_common"), "common in gnomAD"),
             (len(buckets.get(B_SPLICE) or []), "predicted splice-disrupting")]
    breakdown = ", ".join(f"{int(n)} {w}" for n, w in parts if n)
    n_unc = int(nv.get("n_uncertain") or 0)
    unc = f" {n_unc} more had an uncertain predictor class and are listed last." if n_unc else ""
    scope = f" Screened: {_esc(nv['screen_scope'])}." if nv.get("screen_scope") else ""
    # ledger E-872: say WHY rarity was not tested, in words true for this genome (on GRCh37 a GRCh38 table is installed and was refused), and show the label the variants carry
    untested = ""
    if nv.get("frequency_screen_performed") is False and n_pred:
        why = _esc(nv.get("frequency_screen_reason") or "no gnomAD frequency table is installed")
        untested = f' <strong>Rarity was not tested:</strong> {why}, so none of these is described as rare; they are listed as "frequency not established".'
    if n_pred == 0 and nv.get("screen_counted") is False:
        # ledger E-873: a zero from a screen that could not read its tables is not a result, and the page does not reassure with it
        headline = (
            '<div style="background:linear-gradient(135deg,#fff6e5,#fdf3f3);border:1px solid #f0d9a8;'
            'border-radius:10px;padding:14px 18px;margin:10px 0">'
            '<strong>The screen could not count predicted-damaging variants in this file, so no result is given.</strong> '
            f'{_esc(_could_not_count_reason(nv))}{unc}{scope}</div>')
    elif n_pred == 0:
        headline = (
            '<div style="background:linear-gradient(135deg,#f2f9f4,#eef4fb);border:1px solid #cfe3d6;'
            'border-radius:10px;padding:14px 18px;margin:10px 0">'
            '<strong>No carried variant was predicted damaging by the available models.</strong> '
            f'Reassuring but limited: this is a computational screen; read the note below.{unc}{scope}</div>')
    else:
        headline = (
        f'<div style="background:linear-gradient(135deg,#fdf3f3,#f7f4fc);border:1px solid #f0cfcf;'
        f'border-radius:10px;padding:14px 18px;margin:10px 0">'
        f'<strong>{n_pred}</strong> carried variant{"s" if n_pred != 1 else ""} predicted damaging ({_esc(breakdown)}). '
        f'<strong>These are model predictions, not diagnoses</strong>; most predicted-damaging variants are '
        f'benign in reality.{unc}{scope}{untested}</div>')

    used = nv.get("predictors_used", [])
    pred_line = ", ".join(f"{p['name']} ({p['license']})" for p in used) or "none"
    safe_note = (" <span class='pro-pill'>commercial-safe</span>"
                 if nv.get("commercial_safe") else "")

    return f"""
<section class="clinvar-section" id="novel-variants">
<h2>Novel &amp; Rare Variants (predicted) <span class="pro-pill">Phase 3</span>{safe_note}</h2>
<p class="anc-intro">
Beyond ClinVar: every carried missense/splice SNV that is <em>not</em> a known
ClinVar hit is scored by offline computational predictors, and the
predicted-damaging, rare ones are surfaced. {nv.get('n_queried', 0):,} carried
variants queried{_chromosomes_scored(nv)}. <strong>Predictors used:</strong> {_esc(pred_line)}.
</p>
{headline}
<div style="background:#fff6e5;border-left:4px solid #d29922;border-radius:0 8px 8px 0;
     padding:12px 16px;margin:10px 0;line-height:1.55;font-size:.92em">
  ⚠️ <strong>{_esc(nv.get('negative_disclaimer',''))}</strong></div>
{('<p style="color:#4a5560;font-size:.9em;margin:8px 0"><strong>For every variant below:</strong> ' + _esc(_standard_note()) + '</p>') if groups_html else ''}
{groups_html}
<div class="anc-caveat" style="margin-top:14px">{_esc(nv.get('disclaimer',''))}</div>
</section>
"""
