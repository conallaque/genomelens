# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The coverage block of page one: four separate questions about how far to trust this report (external review, 2026-11-24, P1-3).

Layer: L3 presentation. A consumer who reads the headline grade ("Fair") next to a 100% call rate may not learn that the program
could answer only 11% of the panel loci it asked about. The data-quality section explains that distinction, deep in the report. This
block puts it on page one and keeps four questions apart, because a good answer to one says nothing about the others:

    1  Input file quality       how good the file is, judged on the file alone (the QC grade and the share of rows with a call)
    2  Analytical coverage      how much of what the program asked about the file could answer (panel loci answered, panel by panel)
    3  Confidence in findings   how much evidence stands behind each recommendation line, by the report's one evidence hierarchy
    4  Clinical confirmation    what the reader must confirm in a clinical laboratory before any medical decision

Every number is one the run already records (the QC result and its panel callability, the grade each recommendation line carries, the
counts of the decision tiles). The four are never added into one score, and nothing here is new: it points to the sections that report
each in full."""
from __future__ import annotations

from collections.abc import Mapping
from html import escape as _esc

from core import evidence_hierarchy as _eh

#: what read the file, for the sentence on clinical confirmation (`qc["panel_callability"]["source_type"]`)
_SOURCE = {"array": "a consumer genotyping array", "wgs": "a whole-genome sequencing file"}


def _plural(n: int, one: str, many: str) -> str:
    return f"{n} {one if n == 1 else many}"


def _panel_rows(panels: list[Mapping]) -> str:
    rows = []
    for p in sorted(panels, key=lambda p: (-float(p.get("callable_pct") or 0), str(p.get("panel")))):
        pct = float(p.get("callable_pct") or 0)
        cls = ("qc-grade-excellent" if pct >= 95 else "qc-grade-good" if pct >= 80 else "qc-grade-fair" if pct >= 50
               else "qc-grade-limited")
        rows.append(f"<tr><td>{_esc(str(p.get('panel')))}</td><td class='{cls}'><strong>{pct:g}%</strong></td>"
                    f"<td>{int(p.get('called') or 0)} of {int(p.get('requested') or 0)}</td></tr>")
    return "".join(rows)


def _quality_row(qc: Mapping) -> str:
    grade = str(qc.get("grade") or "")
    bits = []
    if grade:
        bits.append(f'<span class="cov-chip {_esc(str(qc.get("grade_class") or ""))}">{_esc(grade)}</span>')
    if qc.get("callability_pct") is not None and qc.get("total_snps"):
        bits.append(f"{float(qc['callability_pct']):g}% of the {int(qc['total_snps']):,} rows in the file have a call")
    cg = qc.get("callable_genome") or {}
    if cg:       # sequence input: how much of the genome the file read, or why that is not measurable (RC7 Q-03)
        bits.append(f"; callable genome {cg['pct']:g}%" if cg.get("pct") is not None else
                    f"; callable genome: {_esc(cg.get('text', ''))}" if cg.get("bases_read") is not None else
                    f"; callable genome not measurable ({_esc(cg.get('reason', ''))})")
    value = " ".join(bits) or "not graded"
    note = _esc(str(qc.get("grade_note") or ""))
    return ("<tr><th scope='row'>1. Input file quality</th>"
            f"<td>{value}</td>"
            f"<td>How good the file is, judged on the file alone. {note}</td></tr>")


def answered_text(summary: Mapping | None) -> str:
    """The analytical-coverage answer in words ("31 of 250 requested panel loci answered (12.4%)"), or "" when it was not measured. The
    coverage row and the summary's fourth tile (`report/assemble.py::_decision_tiles`) both print it, so the two cannot disagree."""
    if not (summary and summary.get("total_requested")):
        return ""
    return (f"{int(summary['total_called'])} of {int(summary['total_requested'])} requested panel loci answered "
            f"({float(summary['answered_pct']):g}%)")


def _coverage_row(summary: Mapping | None) -> str:
    if summary and summary.get("total_requested"):
        value = (f'<span class="cov-n">{int(summary["total_called"])} of {int(summary["total_requested"])}</span> '
                 f"requested panel loci answered ({float(summary['answered_pct']):g}%)")
    else:
        value = "not measured for this run"
    return ("<tr><th scope='row'>2. Analytical coverage</th>"
            f"<td>{value}</td>"
            "<td>How much of what GenomeLens asked about this file could answer. A flawless file can still leave panels "
            "unanswered: the position may not be in the file, or GenomeLens may have no coordinate for it.</td></tr>")


def _confidence_row(counts: Mapping[str, int]) -> str:
    total = sum(counts.values())
    if total:
        # each grade name drawn as the grade itself (the class `core/evidence_hierarchy.badge_html` gives it), so the row is the legend
        value = " &middot; ".join(f'<span class="evi evi-{r.key}">{_esc(r.phrase)}</span> <strong>{int(counts.get(r.key, 0))}</strong>'
                                  for r in _eh.RUNGS)
        value = f"{_plural(total, 'recommendation line', 'recommendation lines')}: {value}"
    else:
        value = "no recommendation line on this file"
    return ("<tr><th scope='row'>3. Confidence in findings</th>"
            f"<td class='cov-legend'>{value}</td>"
            "<td>How much evidence stands behind each recommendation line below, on one five-step scale. Informational, "
            "Exploratory and Cannot assess do not direct any action.</td></tr>")


def _confirmation_row(confirm: Mapping[str, int], source: str) -> str:
    items = [(int(confirm.get("variants") or 0), "high-significance variant finding", "high-significance variant findings"),
             (int(confirm.get("drug_gene") or 0), "drug-gene finding with a guideline recommendation",
              "drug-gene findings with a guideline recommendation"),
             (int(confirm.get("specialist") or 0), "reason to see a specialist", "reasons to see a specialist")]
    shown = [_plural(n, one, many) for n, one, many in items if n]
    value = " &middot; ".join(shown) if shown else "nothing on this file calls for a decision"
    read = _SOURCE.get(source, "this file")
    return ("<tr><th scope='row'>4. Clinical confirmation</th>"
            f"<td>{value}</td>"
            f"<td>GenomeLens read {_esc(read)} as a research program, not a diagnostic test. Confirm any finding in a clinical "
            "laboratory, and talk with a clinician, before a medical decision.</td></tr>")


def build_coverage_html(qc: Mapping | None, *, grade_counts: Mapping[str, int] | None = None,
                        confirm: Mapping[str, int] | None = None, quality_section: bool = False) -> str:
    """The block, or "" without a QC result. `grade_counts`: recommendation lines per rung key; `confirm`: the decision-tile counts;
    `quality_section`: the report has the data-quality section to link to."""
    if not qc:
        return ""
    summary = qc.get("panel_callability") or {}
    panels = list(summary.get("panels") or [])
    table = ('<div class="tbl-wrap"><table class="cov-tbl"><thead><tr><th>Question</th><th>This file</th><th>What it tells you</th></tr>'
             "</thead><tbody>"
             + _quality_row(qc) + _coverage_row(summary) + _confidence_row(grade_counts or {})
             + _confirmation_row(confirm or {}, str(summary.get("source_type") or "")) + "</tbody></table></div>")
    per_panel = ""
    if panels:
        per_panel = ('<h3 class="cov-h3">Answered, panel by panel</h3><div class="tbl-wrap"><table class="cov-tbl"><thead><tr>'
                     "<th>Panel</th><th>Answered</th><th>Loci answered</th></tr></thead><tbody>"
                     + _panel_rows(panels) + "</tbody></table></div>")
    more = ('<p class="cov-more"><a href="#quality-control">The reasons loci went unanswered are in Data quality.</a></p>'
            if quality_section and panels else "")
    return ('<section class="cov-section" id="coverage"><h2>Coverage and confidence</h2>'
            '<p class="cov-intro">Four separate questions. A good answer to one says nothing about the others, so they are never '
            "added into one score.</p>" + table + per_panel + more + "</section>\n")
