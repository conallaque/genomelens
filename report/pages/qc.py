# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report section for genome quality control: call rate, sex check, panel callability.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from report.components.html import (
    _esc,
)

if TYPE_CHECKING:
    from core.contracts import QcResult


def _sex_provenance(qc: dict) -> str:
    """Where the sex came from (2026-09-26), in words, for the QC line."""
    ctx = qc.get("sex_context") or {}
    src, det = ctx.get("source"), ctx.get("detail")
    if src == "verified_public_metadata":
        out = f"(verified public metadata: {det})"
    elif src == "genomic_inference":
        ev = det if isinstance(det, dict) else {}
        out = ("(read from the DNA: non-PAR chrX heterozygous fraction "
               f"{ev.get('fraction')} of {ev.get('calls'):,} calls)"
               if ev.get("source") == "vcf_chrX_heterozygosity" and ev.get("calls")
               else "(read from the DNA's sex-chromosome calls)")
    elif src == "conflict_withheld":
        out = ("(SEX_UNRESOLVED: public metadata and the DNA disagree; "
               "sex-dependent pathways are withheld and shown for both sexes)")
    elif src == "operator_stated_unverified":
        out = "(stated with --sex, unverified; the DNA did not determine sex)"
    elif qc.get("sex_source") == "stated":
        out = "(stated with --sex; the DNA did not determine sex)"
    else:
        out = "(SEX_UNRESOLVED: sex-dependent values are shown for both sexes)"
    if ctx.get("conflict"):
        out += f" — CONFLICT recorded: {ctx['conflict']}"
    return out



def _callability_stat(qc: dict) -> str:
    """The callability figure. For an array, the share of its probes with a call. For a sequence callset the same share is of the
    file's records, 100% for any VCF, so it is named for what it is and printed beside how much of the genome the file actually read
    (`core.qc.callable_genome`, RC7 Q-03), or why that cannot be measured from this file."""
    cg = qc.get("callable_genome")
    if not cg:
        return f"Callability: <strong>{qc['callability_pct']}%</strong>"
    rate = f"Record call rate: <strong>{qc['callability_pct']}%</strong> <small>(records in the file with a genotype)</small>"
    if cg.get("pct") is not None:
        return (f"{rate} &nbsp;·&nbsp; Callable genome: <strong>{cg['pct']}%</strong> <small>({_esc(cg.get('text', ''))})</small>")
    if cg.get("bases_read") is not None:
        return f"{rate} &nbsp;·&nbsp; Callable genome: <small>{_esc(cg.get('text', ''))}</small>"
    return f"{rate} &nbsp;·&nbsp; Callable genome: <strong>not measurable</strong> <small>({_esc(cg.get('reason', ''))})</small>"


def _panel_callability_html(summary: dict | None) -> str:
    """Panel locus callability, rendered APART from the sequencing grade.

    The QC grade above answers "how good is this file". This answers "how
    much of what GenomeLens wanted to ask could the file answer". A 30x
    genome can be flawless input and still leave a panel half unanswered,
    because the gap sits in a coordinate table or a panel definition rather
    than in the sequencing -- so the two numbers are never added together or
    shown as one.
    """
    if not summary or not summary.get("panels"):
        return ""
    is_wgs = str(summary.get("source_type", "")).lower() == "wgs"
    likely = bool(summary.get("likely_reference"))
    rows = []
    for p in summary["panels"]:
        pct = p["callable_pct"]
        cls = ("qc-grade-excellent" if pct >= 95
               else "qc-grade-good" if pct >= 80
               else "qc-grade-fair" if pct >= 50 else "qc-grade-limited")
        rows.append(
            f"<tr><td>{_esc(p['panel'])}</td>"
            f"<td class='{cls}'><strong>{pct}%</strong></td>"
            f"<td>{p['called']} / {p['requested']}</td>"
            f"<td>{p['explicit']}</td><td>{p['block_resolved']}</td>"
            f"<td>{p['not_in_file'] if likely else p['sequencing_gaps']}</td><td>{p['our_gaps']}</td>"
            f"<td>{p['unsupported_class']}</td></tr>")
    gap_note = (
        ("<strong>Not in file</strong> means this variants-only VCF has no record at the locus; a variants-only "
         "file writes a record only where the genome differs from the reference, so these loci are most likely "
         "reference, but that is not confirmed &mdash; a gVCF would confirm them. " if likely else
         "<strong>Not covered</strong> means this input has nothing at the locus. ")
        + "<strong>Not addressable</strong> means GenomeLens lacks a "
        "validated coordinate or a panel definition for it &mdash; a limit of "
        "this tool, not of your "
        + ("sequencing" if is_wgs else "chip") + ".")
    table = "".join(rows)
    return (
        '\n<h3 class="qc-h3">Panel Locus Callability</h3>\n'
        '<p class="qc-note">Separate from the grade above, which scores the '
        'input file. This is the fraction of the loci GenomeLens <em>asked '
        'about</em> that this input could answer &mdash; the denominator is '
        'the requested panel, never the rows the file happened to contain. '
        + gap_note + '</p>\n'
        '<div class="tbl-wrap">\n<table class="qc-table">\n'
        '<thead><tr><th>Panel</th><th>Answered</th><th>Called / requested</th>'
        '<th>Explicit call</th><th>Reference block</th><th>'
        + ('<span class="qc-nif-head">Not in file: variants-only VCF, likely reference (not confirmed)</span>' if likely else 'Not covered') + '</th>'
        '<th>Not addressable</th><th>Variant class unsupported</th></tr></thead>\n'
        '<tbody>' + table + '</tbody>\n</table>\n</div>\n'
        '<p class="qc-note">Across all panels: <strong>'
        + f"{summary['total_called']} of {summary['total_requested']}"
        + '</strong> requested loci answered ('
        + f"{summary['answered_pct']}%" + ').</p>\n')

def build_qc_html(qc: QcResult | None) -> str:
    if not qc:
        return ""
    domain_rows = ""
    nif_note = ('<p class="qc-note"><span class="qc-var-nif">not in file</span> marks a locus with no record in this variants-only VCF: most likely reference, '
                'not confirmed. A gVCF would confirm it.</p>' if (qc.get("panel_callability") or {}).get("likely_reference") else "")
    for domain, info in qc["domain_coverage"].items():
        bar_pct = info["pct"]
        bar_class = "qc-bar-full" if bar_pct == 100 else (
            "qc-bar-good" if bar_pct >= 75 else (
                "qc-bar-fair" if bar_pct >= 50 else "qc-bar-poor"))
        called = info["called"]
        total = info["total"]
        var_chips = "".join(
            f'<span class="qc-var-{"on" if v["called"] else "nif" if v.get("basis") == "not_in_file" else "off"}" '
            f'title="{_esc(v["rsid"])} — {_esc(v["gene"])}">{_esc(v["gene"])}</span>'
            for v in info["variants"]
        )
        domain_rows += (
            f'<tr>'
            f'<td class="qc-domain-name">{_esc(domain)}</td>'
            f'<td class="qc-cov-cell">'
            f'  <div class="qc-bar-wrap"><div class="qc-bar {bar_class}" '
            f'style="width:{bar_pct}%"></div></div>'
            f'  <span class="qc-bar-label">{called}/{total} ({bar_pct}%)</span>'
            + (f' <span class="qc-nif-count">{info["not_in_file"]} not in file</span>' if info.get("not_in_file") else "")
            + f'</td>'
            f'<td class="qc-chips">{var_chips}</td>'
            f'</tr>\n'
        )

    # NOT FOUND IS NOT NOT CHECKED. A curated row that this genome file does not name by rsID, and that has no
    # genome position to look up, was never examined; without this line it only lowered the match count.
    unplaced = qc.get("tier1_unplaced") or []
    unplaced_html = ""
    if unplaced:
        names = ", ".join(f"{_esc(u.get('gene', ''))} {_esc(u.get('rsid', ''))}" for u in unplaced)
        unplaced_html = (
            f'\n    <div class="qc-grade-stats">'
            f'Not checked on this file: <strong>{len(unplaced)}</strong> curated '
            f'variant{"s" if len(unplaced) != 1 else ""} with no genome position '
            f'({names}). This file does not name them by rsID, so their absence '
            f'here is not a negative result.</div>')

    # A FILE ON THE OTHER STRAND IS SAID, NOT SILENTLY READ (E-173). A registered site whose genotype is made only of the complements of its
    # plus-strand letters was flipped when the file was parsed (`core/genotype_strand.py`); a run with none shows nothing here.
    flips = qc.get("strand_flips") or []
    strand_html = ""
    if flips:
        which = "; ".join(f"{_esc(f.get('gene', ''))} {_esc(f.get('rsid', ''))} typed {_esc(f.get('typed', ''))}, read as {_esc(f.get('read_as', ''))}" for f in flips)
        strand_html = (
            f'\n    <div class="qc-grade-stats">'
            f'Strand check: <strong>{len(flips)}</strong> genotype{"s" if len(flips) != 1 else ""} in this file '
            f'{"were" if len(flips) != 1 else "was"} written on the other strand and {"were" if len(flips) != 1 else "was"} read as the plus-strand complement '
            f'({which}). Every analysis uses the flipped letters. A site this check does not cover that is typed on the other strand is not scored, and its row says so.</div>')

    return f"""
<section class="qc-section" id="quality-control">
<h2>Data quality & callability</h2>
<div class="qc-grade-card">
  <div class="qc-grade {qc['grade_class']}">{_esc(qc['grade'])}</div>
  <div class="qc-grade-text">
    <div class="qc-grade-note">{_esc(qc['grade_note'])}</div>
    <div class="qc-grade-stats">
      Total SNPs: <strong>{qc['total_snps']:,}</strong> &nbsp;·&nbsp;
      {_callability_stat(qc)} &nbsp;·&nbsp;
      {f"No-calls: <strong>{qc['no_call_count']:,}</strong> &nbsp;·&nbsp;" if qc.get('no_call_count') is not None else ''}
      Input: <strong>{_esc(qc['file_format'])}</strong> &nbsp;·&nbsp;
      Sex: <strong>{_esc(qc['inferred_sex'])}</strong> <small>{_esc(_sex_provenance(qc))}</small>
      {f"&nbsp;·&nbsp; Avg domain callability: <strong>{qc['average_domain_callability']}%</strong>" if qc.get('average_domain_callability') is not None else ''}
    </div>
    <div class="qc-grade-stats">
      Autosomal: {qc['autosomal_count']:,} &nbsp;·&nbsp;
      X: {qc['x_count']:,} &nbsp;·&nbsp;
      Y: {qc['y_count']:,} &nbsp;·&nbsp;
      mtDNA: {qc['mt_count']:,}
    </div>
    <div class="qc-grade-stats">
      Database matches: <strong>{qc['tier1_match_count']}</strong> /
      {qc['db_size']} ({qc['tier1_match_pct']}%) &nbsp;·&nbsp;
      File hash: <code>{_esc(qc['file_hash'])}</code>
    </div>{unplaced_html}{strand_html}
  </div>
</div>
{_panel_callability_html(qc.get('panel_callability'))}
<h3 class="qc-h3">Per-Domain Variant Coverage</h3>
{nif_note}
<div class="tbl-wrap">
<table class="qc-tbl"><thead><tr>
<th>Clinical Domain</th><th>Coverage</th><th>Variants</th>
</tr></thead><tbody>{domain_rows}</tbody></table>
</div>
</section>
"""
