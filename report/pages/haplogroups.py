# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for Y-DNA and mtDNA haplogroups.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from core.provenance_labels import CALCULATED_FROM_PUBLISHED
from report.components.html import (
    _confidence_badge,
    _esc,
)
from report.components.provenance_label import label_html
from report.components.shared import (
    re,
)

if TYPE_CHECKING:
    from ancestry.contracts import MtResult, YResult


# ── Y-DNA HTML builder ────────────────────────────────────────────────────────

# Ancient-DNA reference summaries for major Y-DNA haplogroups. Used as a
# supplemental box in the Y-DNA section.
Y_ANCIENT_DNA_REFS: dict[str, str] = {
    "R1b": (
        "R1b is the dominant Y-DNA haplogroup in modern Western Europe. Ancient "
        "DNA evidence places R1b prominently in the <strong>Yamnaya culture</strong> "
        "(~5,000–4,500 years ago, Pontic-Caspian steppe) and the subsequent "
        "<strong>Bell Beaker culture</strong> (~4,500–4,000 years ago, Western Europe). "
        "In Britain, the Beaker migration replaced ~90% of the prior Neolithic Y-DNA "
        "in just a few centuries — one of the most dramatic genetic turnovers known."
    ),
    "R1a": (
        "R1a is associated with the <strong>Corded Ware culture</strong> (~5,000–4,000 "
        "years ago, Northern/Eastern Europe) and the Indo-Iranian expansion into South "
        "Asia. Ancient DNA from the <strong>Sintashta culture</strong> (~4,000 years ago, "
        "southern Urals) is dominated by R1a-Z93, the South Asian R1a branch."
    ),
    "I1": (
        "I1 represents the Mesolithic European hunter-gatherer Y-DNA legacy that "
        "survived through Neolithic and Bronze Age replacements, particularly in "
        "Scandinavia. Ancient I1 has been found in Mesolithic Scandinavian samples "
        "and is enriched in modern Nordic populations."
    ),
    "I2": (
        "I2 is the other major Mesolithic European Y-DNA lineage, particularly I2a, "
        "which is concentrated in the Western Balkans today. Cheddar Man (~10,000 "
        "years ago, Mesolithic Britain) carried I2a — making him a direct ancestral "
        "line representative for modern I2 carriers."
    ),
    "G2a": (
        "G2a was the dominant Y-DNA of <strong>Neolithic European farmers</strong> "
        "expanding from Anatolia ~8,000 years ago. Ötzi the Iceman (~5,300 years ago, "
        "Alpine Copper Age) carried G2a2b. G2a was largely replaced by R1b/R1a in "
        "the Bronze Age but persists at moderate frequencies in Sardinia, the "
        "Caucasus, and the Mediterranean."
    ),
    "N": (
        "N is the dominant Y-DNA across the Uralic-speaking peoples of northern "
        "Eurasia — Finns, Saami, Estonians, Hungarians, Yakuts, Nenets. N1c "
        "(N-M178) is found in ~60% of Finnish men. The expansion is associated "
        "with Bronze Age and Iron Age migrations across the northern forest belt."
    ),
    "Q": (
        "Q is the principal Y-DNA of the peopling of the Americas, carried across "
        "Beringia ~15,000–20,000 years ago by ancestors of Native Americans. "
        "Q-M242 and downstream Q-M3 dominate Native American Y-DNA. Q is also "
        "found in Central Asian (Kazakhs, some Mongolian groups) and small "
        "European populations (Ashkenazi Q1b)."
    ),
    "O": (
        "O is the dominant Y-DNA of East Asia and Southeast Asia. Ancient DNA "
        "shows O lineages expanding with the Neolithic agricultural transitions "
        "in the Yellow River and Yangtze River basins (~8,000–6,000 years ago) "
        "and subsequent expansions throughout Southeast Asia and Oceania."
    ),
    "T": (
        "T is rare in Europe today but has been identified in <strong>Neolithic Linear "
        "Pottery (LBK) and Cardial samples</strong> from central Europe and Iberia "
        "(~7,000 years ago), suggesting Neolithic farmer association. T is more "
        "common today in East Africa (Cushitic-speakers, Ethiopian Jews), the "
        "Levant, and parts of the Mediterranean."
    ),
}


def build_ydna_ancient_block(terminal_hg: str, path: list[dict]) -> str:
    """Return a small ancient-DNA reference box for the terminal haplogroup,
    falling back through ancestors if no entry matches the leaf."""
    # First try the terminal haplogroup, then walk up the path
    candidates = [terminal_hg] + [n.get("haplogroup", "") for n in reversed(path or [])]
    seen = set()
    for hg in candidates:
        base = hg.split("-")[0] if hg else ""
        if base in seen:
            continue
        seen.add(base)
        if base in Y_ANCIENT_DNA_REFS:
            return (
                '<div class="ydna-ancient">'
                '<div class="ydna-ancient-title">Ancient-DNA Comparisons</div>'
                f"<p>{Y_ANCIENT_DNA_REFS[base]}</p>"
                "</div>"
            )
    return ""


def _y_support_text(node: dict) -> str:
    """How many of a node's defining markers were derived, ancestral, unread and withheld (HV-53): what stands behind "Confirmed"."""
    parts = [f"{int(node.get('n_derived') or 0)} derived", f"{int(node.get('n_ancestral') or 0)} ancestral"]
    if node.get("n_unresolved_markers"):
        parts.append(f"{int(node['n_unresolved_markers'])} unread")
    if node.get("n_withheld"):
        parts.append(f"{int(node['n_withheld'])} withheld ({_esc(', '.join(node.get('withheld_markers') or []))})")
    return ", ".join(parts)


def _y_contradictions_html(y_result: dict) -> str:
    """The branches whose markers disagree, as the mitochondrial section already shows its own (HV-53)."""
    c = y_result.get("contradictions") or []
    if not c:
        return ""
    return (f'<div class="ydna-gap"><strong>Markers that disagree:</strong> at {", ".join(_esc(x) for x in c)} some defining markers read derived and others ancestral, '
            "so the call does not go below them on their evidence.</div>")


def build_ydna_html(y_result: YResult) -> str:
    """Render the Y-DNA haplogroup section for the HTML report."""
    status = y_result.get("status", "no_y_data")
    path = y_result.get("path", [])
    terminal = y_result.get("terminal_haplogroup", "Unknown")
    migration = y_result.get("terminal_migration") or ""
    further = y_result.get("further_testing") or ""
    chip_gaps = y_result.get("chip_gaps", [])
    not_tested = y_result.get("not_tested_branches", [])
    y_count = y_result.get("y_snp_count", 0)

    # ── Breadcrumb path visualization ──
    crumbs = ""
    for i, node in enumerate(path):
        confirmed = node.get("snp_status") == "confirmed"
        gt_txt = node.get("found_genotype", "")
        tooltip = (
            f"{node['snp_name']}: {gt_txt} ({'confirmed' if confirmed else 'inferred — not on chip'})"
        )
        cls = "crumb-ok" if confirmed else "crumb-gap"
        arrow = "" if i == 0 else '<span class="crumb-arrow">›</span>'
        crumbs += (
            f'{arrow}<span class="{cls}" title="{tooltip}">'
            f"{node['haplogroup']}"
            f'<span class="crumb-snp">{node["snp_name"]}</span>'
            f"</span>"
        )

    # ── Per-node marker table ──
    rows = ""
    for node in path:
        confirmed = node.get("snp_status") == "confirmed"
        gt = node.get("found_genotype", "–")
        snp_name = node["snp_name"]
        rsids = node.get("rsids", [])
        rsid_links = ", ".join(
            f'<a href="https://www.ncbi.nlm.nih.gov/snp/{r}" target="_blank" rel="noopener">{r}</a>'
            for r in rsids
        ) if rsids else "position-based / not assigned"
        pos = node.get("pos")
        pos_txt = f"chrY:{pos:,}" if pos else "—"
        status_badge = (
            '<span class="badge badge-low">Confirmed</span>'
            if confirmed else
            '<span class="badge badge-moderate">Inferred (not on chip)</span>'
        )
        rows += (
            f"<tr>"
            f'<td class="gt-cell">{node["haplogroup"]}</td>'
            f'<td class="rsid-cell">{snp_name}</td>'
            f"<td>{rsid_links}</td>"
            f"<td>{pos_txt}</td>"
            f'<td class="gt-cell">{gt}</td>'
            f"<td>{status_badge}</td>"
            f"<td>{_y_support_text(node)}</td>"
            f'<td class="sum-cell">{node.get("description", "")}</td>'
            f"</tr>\n"
        )

    marker_table = f"""
<div class="tbl-wrap" style="margin-top:16px">
<table class="snp-tbl">
<thead><tr>
  <th>Haplogroup</th><th>Marker</th><th>rsID(s)</th>
  <th>Chr Y Position</th><th>Genotype</th><th>Status</th><th>Support</th><th>Description</th>
</tr></thead>
<tbody>{rows}</tbody>
</table>
</div>
<div class="ydna-support-note">{label_html(CALCULATED_FROM_PUBLISHED, "each node's defining markers in the published Y tree, counted as your file reads them; withheld markers are known-wrong votes (E-258, E-260), counted and never voted")}</div>
{_y_contradictions_html(y_result)}""" if rows else ""

    # ── Chip gap notice ──
    gap_html = ""
    if chip_gaps:
        gap_list = ", ".join(f"<code>{g}</code>" for g in chip_gaps)
        gap_html = (
            f'<div class="ydna-gap">'
            f"<strong>Resolution limit:</strong> The following downstream markers "
            f"were not detected on your chip: {gap_list}. "
            f"Further refinement requires additional testing (see below)."
            f"</div>"
        )

    # ── Not-tested branches ──
    branch_html = ""
    if not_tested:
        items = "".join(
            f"<li><strong>{b['haplogroup']}</strong> ({b['snp_name']}): "
            f"{b['description']}. {b.get('further','')}</li>"
            for b in not_tested
        )
        branch_html = (
            f'<div class="ydna-branches">'
            f"<strong>Unresolved downstream branches</strong> "
            f"(markers not on chip):<ul>{items}</ul></div>"
        )

    # ── Migration narrative ──
    # Fall back through the path when the terminal clade has no migration prose
    # of its own. Twelve of the thirty-one tree nodes carry it and only the
    # terminal was read, so a deep call like T1a1a produced an EMPTY block and
    # the whole Migration History section vanished — discarding the CT, F, K and
    # T narratives that are on that very path. The ancient-DNA box beside this
    # one has always walked ancestors for exactly this reason; this now matches.
    migration_from = terminal
    if not migration:
        for node in reversed(path or []):
            if node.get("migration"):
                migration = node["migration"]
                migration_from = node.get("haplogroup", "")
                break

    migration_html = ""
    if migration:
        # Say whose story it is. Presenting an ancestral clade's migration under
        # the terminal label would imply a precision the data does not carry.
        attrib = ("" if migration_from == terminal else
                  f'<div class="ydna-migration-attrib" style="font-size:.82em;'
                  f'color:#8a94a3;margin-bottom:4px">Nearest branch point on your '
                  f'path with a documented migration record: '
                  f'<strong>{_esc(migration_from)}</strong>. Clades below it are '
                  f'younger than the events described here.</div>')
        migration_html = (
            f'<div class="ydna-migration">'
            f'<div class="ydna-migration-title">Migration History</div>'
            f"{attrib}<p>{migration}</p>"
            f"</div>"
        )

    # ── Ancient-DNA reference box ──
    ancient_html = build_ydna_ancient_block(terminal, path)

    # ── Further testing ──
    further_html = ""
    if further:
        # wrap newlines as paragraphs / bullet points
        further_fmt = re.sub(r"\n+•", "<br>•", further)
        further_html = (
            f'<div class="ydna-further">'
            f'<strong>Further testing (FTDNA Big Y-700 / dedicated panels):</strong>'
            f"<p>{further_fmt}</p>"
            f"</div>"
        )

    # ── Status badge for the section header ──
    if status == "no_y_data":
        header_badge = '<span class="ydna-badge ydna-badge-gray">No Y Data</span>'
    elif status == "resolved":
        header_badge = '<span class="ydna-badge ydna-badge-green">Resolved</span>'
    elif status == "not_k":
        header_badge = '<span class="ydna-badge ydna-badge-blue">Pre-K Haplogroup</span>'
    else:
        header_badge = '<span class="ydna-badge ydna-badge-amber">Partial (chip gaps)</span>'

    y_count_note = f" &nbsp;·&nbsp; {y_count:,} Y-chromosome SNPs in file" if y_count else ""
    conf_badge = _confidence_badge(y_result.get("confidence"), y_result.get("confidence_note"))
    coverage_note = ""
    if y_result.get("n_markers_on_path"):
        coverage_note = (
            f' &nbsp;&middot;&nbsp; {y_result.get("n_markers_confirmed", 0)}/'
            f'{y_result.get("n_markers_on_path")} path markers confirmed'
        )

    return f"""
<section class="ydna-section" id="y-haplogroup">
<h2>Y-DNA haplogroup {header_badge}</h2>

<div class="ydna-path-wrap">
  <div class="ydna-path-label">Haplogroup path</div>
  <div class="ydna-crumbs">{crumbs if crumbs else "<em>Could not determine path</em>"}</div>
  <div class="ydna-path-note">
    Terminal haplogroup: <strong>{terminal}</strong>{y_count_note}{coverage_note}
    &nbsp;&middot;&nbsp;
    <span class="crumb-ok" style="padding:2px 6px">&#9679; confirmed SNP</span>
    <span class="crumb-gap" style="padding:2px 6px">&#9675; inferred (not on chip)</span>
  </div>
  {conf_badge}
</div>

{marker_table}
{gap_html}
{branch_html}
{migration_html}
{ancient_html}
{further_html}
<div class="ydna-disclaimer">
<strong>Informational use only.</strong> Y-haplogroup assignment from a
genotyping array is limited by which markers the chip carries; terminal
(most-specific) subclades are frequently inferred across untyped positions
rather than directly confirmed. This is a genealogical/ancestral indicator,
not a medical or identity test.
</div>
</section>
"""


def _mt_reads_html(mt_result: MtResult) -> str:
    """Where the call came from when an alignment was attached, and the read scan's whole-genome haplogroup (decision D-040).
    Empty for a run without one, so that page is unchanged."""
    parts = []
    if mt_result.get("source") == "reads":
        parts.append(
            f"<strong>Called from your reads.</strong> The variant file could not call the maternal lineage (it lists only "
            f"positions that differ from the reference), so the panel's positions were read directly from your alignment "
            f"instead: {int(mt_result.get('positions_read') or 0)} of {mt_result.get('n_markers_expected', '—')} read.")
    full = mt_result.get("full_haplogroup") or {}
    if full.get("haplogroup"):
        q = full.get("quality")
        qual = f", match quality {q:.0%}" if isinstance(q, int | float) else ""
        tree = (full.get("tree") or "").replace("phylotree-rcrs@", "PhyloTree ")
        src = ", ".join(x for x in (full.get("tool"), tree) if x)
        line = (f"<strong>Whole mitochondrial genome, from the same reads:</strong> {_esc(full['haplogroup'])} "
                f"({_esc(src)}{qual}), a finer call than this marker panel can make.")
        panel = mt_result.get("haplogroup")
        within = full.get("within_call")
        if within is True:
            line += f" It falls within {_esc(panel)}."
        elif within is False:
            line += (f" <span style=\"color:#b03a2e\">It does not fall within {_esc(panel)}: the two calls disagree, "
                     f"so treat the panel call as uncertain.</span>")
        elif panel and panel != "Unknown" and mt_result.get("status") != "no_data":
            line += f" Whether it falls within {_esc(panel)} cannot be checked at this panel's depth."
        if full.get("contamination") == "YES":
            line += (" <span style=\"color:#b03a2e\">The contamination check found a possible mix of two mitochondrial "
                     "genomes, so this call may be wrong.</span>")
        parts.append(line)
    if mt_result.get("reported_note"):
        # Which call the headline shows and, when it is the panel's coarser one, why (2026-11-12).
        parts.append(f"<strong>Call shown above:</strong> {_esc(mt_result['reported_note'])}")
    return "".join(f'<div class="mtdna-evidence" style="margin-top:6px">{p}</div>' for p in parts)


# ── mtDNA HTML builder ────────────────────────────────────────────────────────

def build_mtdna_html(mt_result: MtResult) -> str:
    """Render the mtDNA haplogroup section for the HTML report."""
    # The assay this run used, stamped by `ancestry/mt_haplogroup.py`.
    # Every "on this chip" below named an assay a 30x run did not use.
    _assay = mt_result.get("assay_noun") or "input data"
    status = mt_result.get("status", "no_data")
    haplogroup = mt_result.get("haplogroup", "Unknown")
    confidence = mt_result.get("confidence", "low")
    matched = mt_result.get("matched_markers", [])
    migration = mt_result.get("migration", "")
    ancient_dna = mt_result.get("ancient_dna", "")
    further = mt_result.get("further_testing", "")
    n_mt_snps = mt_result.get("mt_snp_count", 0)
    path = mt_result.get("path", [])
    # The call this section headlines: the whole-genome call from the reads where `combine_with_reads` chose it (2026-11-12).
    whole_genome = mt_result.get("reported_from") == "whole_genome" and bool(mt_result.get("reported_haplogroup"))
    shown = mt_result.get("reported_haplogroup") if whole_genome else haplogroup

    if status == "no_data" and whole_genome:
        return (
            '<section class="mtdna-section" id="mt-haplogroup">'
            f'<h2>mtDNA haplogroup <span class="mtdna-badge mtdna-badge-gray">{_esc(shown)} (whole mitochondrial genome, '
            f'from the reads)</span></h2>'
            f'<div class="mtdna-result"><div class="mtdna-call">{_esc(shown)}</div>'
            f"<p>{_esc(mt_result.get('message') or '')}</p>"
            f"{_mt_reads_html(mt_result)}</div>"
            "</section>"
        )
    if status == "no_data":
        return (
            '<section class="mtdna-section" id="mt-haplogroup">'
            '<h2>mtDNA haplogroup <span class="mtdna-badge mtdna-badge-gray">No mtDNA Data</span></h2>'
            # `_no_data_message` already phrases this in terms of the
            # assay that ran; the renderer previously ignored it and
            # substituted its own chip-specific paragraph, so the fix in
            # the analysis module never reached the page.
            f"<p>{_esc(mt_result.get('message') or '')} "
            f"Dedicated maternal-lineage testing (a full mitochondrial "
            f"sequence) resolves the haplogroup directly.</p>"
            f"{_mt_reads_html(mt_result)}"
            "</section>"
        )

    conf_badge_cls = "mtdna-badge-pink" if confidence == "high" else "mtdna-badge-gray"
    conf_label = f"{haplogroup} ({confidence} confidence)"
    if whole_genome:
        conf_label = f"{shown} (whole mitochondrial genome; panel {haplogroup}, {confidence} confidence)"

    # DERIVED vs ANCESTRAL. mt_haplogroup computes this per marker and the table
    # dropped it, so an ancestral call rendered identically to a derived one —
    # "C7028T -> H" sat beside "the most common European haplogroup" while the
    # genotype was in fact the ancestral state, which is precisely WHY the call
    # is not H. Without the column the table reads as a list of assertions
    # rather than as evidence, and the reader cannot see that the majority of
    # rows are exclusions. Y-DNA's equivalent table has always shown status.
    matched_rows = ""
    for m in matched[:15]:
        derived = bool(m.get("is_derived"))
        badge = ('<span class="badge badge-low">derived</span>' if derived else
                 '<span class="badge badge-moderate">ancestral</span>')
        matched_rows += (
            f"<tr>"
            f'<td class="rsid-cell">'
            f'<a href="https://www.ncbi.nlm.nih.gov/snp/{m.get("rsid","")}" '
            f'target="_blank" rel="noopener">{m.get("rsid","")}</a></td>'
            f"<td>{m.get('haplogroup_marker','')}</td>"
            f'<td class="gt-cell">{m.get("genotype","")}</td>'
            f"<td>{badge}</td>"
            f"<td>{m.get('description','')}</td>"
            f"</tr>\n"
        )
    matched_table = ""
    if matched_rows:
        n_der = sum(1 for m in matched if m.get("is_derived"))
        matched_table = (
            '<div class="tbl-wrap" style="margin-top:14px"><table class="snp-tbl">'
            f'<caption style="caption-side:top;text-align:left;font-size:.84em;'
            f'color:#5b6673;padding:0 0 6px">'
            f'<strong>{n_der}</strong> of <strong>{len(matched)}</strong> matched '
            f'markers carry the derived state. An <em>ancestral</em> call is an '
            f'exclusion — it is why the lineage does NOT continue down that '
            f'branch, and it is as informative as a derived one.</caption>'
            "<thead><tr>"
            "<th>rsID</th><th>Marker</th><th>Genotype</th><th>State</th>"
            "<th>Haplogroup association</th>"
            "</tr></thead>"
            f"<tbody>{matched_rows}</tbody></table></div>"
        )

    migration_html = ""
    if migration:
        migration_html = (
            '<div class="mtdna-migration">'
            '<div class="mtdna-migration-title">Maternal-Line Migration History</div>'
            f"<p>{migration}</p>"
            "</div>"
        )

    ancient_html = ""
    if ancient_dna:
        ancient_html = (
            '<div class="mtdna-migration" style="background:linear-gradient(135deg,rgba(63,185,80,.06),rgba(88,166,255,.05));border-color:rgba(63,185,80,.25)">'
            '<div class="mtdna-migration-title" style="color:var(--grn)">Ancient-DNA Comparisons</div>'
            f"<p>{ancient_dna}</p>"
            "</div>"
        )

    further_html = ""
    if further:
        further_html = (
            '<div class="ydna-further">'
            "<strong>Further testing (FTDNA mtFull, full mitochondrial sequencing):</strong>"
            f"<p>{further}</p>"
            "</div>"
        )

    mt_count_note = (f" &nbsp;·&nbsp; {n_mt_snps:,} mtDNA SNPs available in "
                     f"this {_assay}") if n_mt_snps else ""
    if mt_result.get("source") == "reads":
        mt_count_note = ""                  # the positions were read from the alignment; _mt_reads_html says how many

    # ── Maternal lineage chain ──
    # A haplogroup is the end of a chain of branch points, not a bare label.
    # The Y-DNA section has always shown that chain; this shows the maternal
    # one on the same terms, including which links are confirmed by a marker
    # on the chip and which are inferred because no marker for them was typed.
    crumbs = ""
    for i, node in enumerate(path):
        confirmed = node.get("snp_status") == "confirmed"
        ev = ("; ".join(node.get("evidence") or [])
              or f"no marker for this branch in this {_assay}")
        tip = f"{node.get('snp_name','')}: {ev}"
        cls = "crumb-ok" if confirmed else "crumb-gap"
        arrow = "" if i == 0 else '<span class="crumb-arrow">&rsaquo;</span>'
        snp = (f'<span class="crumb-snp">{_esc(node["snp_name"])}</span>'
               if node.get("markers") is not False and node.get("snp_name")
               and node["snp_name"] != node["haplogroup"] else "")
        crumbs += (f'{arrow}<span class="{cls}" title="{_esc(tip)}">'
                   f'{_esc(node["haplogroup"])}{snp}</span>')
    n_conf = mt_result.get("n_confirmed_branch_points", 0)
    n_bp = mt_result.get("n_branch_points", 0)
    gaps = mt_result.get("chip_gaps") or []
    contradictions = mt_result.get("contradictions") or []
    mt_crumbs = ""
    if crumbs:
        gap_note = ""
        if gaps:
            gap_note = (f'<div class="mtdna-evidence" style="margin-top:5px">'
                        f'Grayed links ({", ".join(_esc(g) for g in gaps)}) are '
                        f'inferred rather than observed — no marker defining '
                        f'them is typed in this {_assay}, so they are implied by a '
                        f'confirmed branch further down.</div>')
        contra_note = ""
        if contradictions:
            c = contradictions[0]
            contra_note = (f'<div class="mtdna-evidence" style="margin-top:5px;'
                           f'color:#b03a2e"><strong>Conflicting markers at '
                           f'{_esc(c["at"])}:</strong> '
                           f'{", ".join(_esc(b) for b in c["branches"])} are '
                           f'mutually exclusive branches and cannot both be '
                           f'yours. This usually means a mis-called genotype '
                           f'rather than an interesting result.</div>')
        mt_crumbs = (f'<div class="crumbs" style="margin:8px 0">{crumbs}</div>'
                     f'<div class="mtdna-evidence">Your maternal line, root to '
                     f'branch tip &mdash; {n_conf} of {n_bp} branch points '
                     f'confirmed by a marker in this {_assay}.</div>'
                     f'{gap_note}{contra_note}')

    return f"""
<section class="mtdna-section" id="mt-haplogroup">
<h2>mtDNA haplogroup <span class="mtdna-badge {conf_badge_cls}">{conf_label}</span></h2>

<div class="mtdna-result">
  <div class="mtdna-call">{_esc(shown) if whole_genome else haplogroup}</div>
  {mt_crumbs}
  <div class="mtdna-evidence">
    Based on {mt_result.get('n_markers_derived', 0)} derived /
    {mt_result.get('n_markers_matched', len(matched))} matched markers
    (of {mt_result.get('n_markers_expected', '—')} on this panel){mt_count_note}.
    Note: a haplogroup called from this marker panel is approximate — full
    mitochondrial sequencing remains the gold standard. (Said of the panel,
    not the assay: this ran on {_assay}, and the panel is the binding limit
    on either.)
  </div>
  {_mt_reads_html(mt_result)}
  {_confidence_badge(confidence, mt_result.get('confidence_note',''))}
</div>

{matched_table}
{migration_html}
{ancient_html}
{further_html}
</section>
"""
