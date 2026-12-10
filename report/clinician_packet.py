# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""clinician_packet.html: a printable hand-off for a clinician or a pharmacist, built from the content of the run's other pages (E40).

Layer: a page generator beside the pipeline, written by the documents stage after the pharmacogenomic cards. It runs no analysis and states nothing the run did not state. Every part is the same content the run's other
pages hold, by the same code:
  - the pharmacogenomic list and the wallet card are `report.pgx_cards.list_body` and `report.pgx_cards._wallet`, the very functions that write `pgx_pharmacist_list.html` and `pgx_wallet_card.html` (which stay byte-identical);
  - the coverage table is the coverage block's own row builders (`report.pages.coverage`), the first two of its four questions: how good the file is and how much of the panel it answered;
  - the top findings are the high-significance rows of `tier1_results.json` that the person carries (`report.dosage.carries_risk_copies`, the rule behind the main report's tile and its Key findings list: a row ranked high that the
    person does not carry, or that could not be assessed, is in neither), each with the evidence grade `core.evidence_hierarchy.grade_variant` gives it, graded the way the main report grades its recommendation lines, and each with its
    identity flag when the row carries one (the row's rsID is not the variant it names: the genotype shown is the rsID's).
The cards' rule holds for the whole packet: no name, file name, file hash or date of birth is printed. The name and date lines are blank, to be written by hand.

    python -m report.clinician_packet --run-dir DIR --pgx-json PGX_RESULT.json [--qc-json QC.json] [--clinvar-json CLINICAL_VARIANTS.json]

PRINTING. Letter-size pages with 10 mm margins (the cards' `@page`), one section to a page, the card faces at their true size (85.6 by 54 mm): print at 100%, not "fit to page". The page is meant for paper and is a white sheet on screen
in either color scheme, like the cards.
"""
from __future__ import annotations

import argparse
import html
import json
from collections.abc import Callable, Mapping
from pathlib import Path

from core import build_stamp
from core import evidence_hierarchy as eh
from core.artifact_emission import ArtifactKind, emit_text, establish, establishment
from report import pgx_cards as cards
from report.dosage import carries_risk_copies
from report.pages import coverage
from report.reader_text import reader_text

PAGE_NAME = "clinician_packet.html"
TOP_FINDINGS = 12
DISCLOSURES = ("This is a screening result from a DNA file. It is not a diagnosis and it is not a prescription.",
               "A clinical laboratory should confirm any result before a medicine is changed or a medical decision is made.",
               "Nothing here names the person: write the name and the date by hand.")

CSS = cards.CSS + """
.skip{position:absolute;left:-999px;top:4px;background:#fff;padding:6px 10px;border:1px solid #444}.skip:focus{left:8px}
.sheet header{margin-bottom:6px}.sheet main>section{margin:14px 0}.sheet main>section.page{break-before:page;page-break-before:always}
.sheet h2{margin:0 0 6px;font-size:16px}.sheet h3{margin:10px 0 3px;font-size:13px}
.box{border:1px solid #888;border-left-width:5px;padding:6px 12px;margin:6px 0;font-size:12px}.box ul{margin:0;padding-left:1.1em}
ol.toc{margin:4px 0 0;padding-left:1.3em;font-size:12px}ol.toc li{margin:3px 0}
.id-note{margin-top:4px;padding-left:6px;border-left:3px solid #000;font-size:10px;font-weight:700}
table.list td.n,table.list th.n{text-align:right;white-space:nowrap}.fine{font-size:10px;color:#333}
footer{margin-top:14px;border-top:1px solid #888;padding-top:4px;font-size:10px;color:#333}
@media print{.skip{display:none}.sheet main>section{margin:8px 0}table.list{break-inside:auto}table.list tr{break-inside:avoid}}
"""


def _e(x) -> str:
    return html.escape(str(x))


def grader(pgx: Mapping | None, clinical_variants: Mapping | None) -> Callable[[Mapping], eh.Grade]:
    """`grade(row)` for one tier-one row, the way the main report grades its recommendation lines: the records the run holds, never the wording."""
    from econ.totals.modeled_total import guideline_no_change
    pgx, cv = pgx or {}, clinical_variants or {}
    pgx_genes = {a.get("gene"): a.get("drug") for a in pgx.get("actionable_findings") or [] if a.get("gene")}
    clinvar_genes = {f.get("gene") for f in cv.get("findings") or [] if f.get("gene")}
    acmg_genes = {g.get("gene") for g in cv.get("gene_status") or [] if g.get("gene")}

    def grade(row: Mapping) -> eh.Grade:
        return eh.grade_variant(row, pgx_genes=pgx_genes, clinvar_genes=clinvar_genes, acmg_genes=acmg_genes, no_guideline_action=bool(guideline_no_change(dict(row))))
    return grade


def top_findings(tier1: Mapping, grade: Callable[[Mapping], eh.Grade], limit: int = TOP_FINDINGS) -> tuple[list[tuple[Mapping, eh.Grade]], int]:
    """The high-significance rows the person carries, with their grades, strongest evidence first (then gene, then variant name), at most `limit`; and how many more there are.
    A finding, to the main report, is a ranked variant the person carries (`carries_risk_copies`); taking every row ranked high put 13 here against the report's 9 on the synthetic chip (E-376, the E-450 defect)."""
    high = [(v, grade(v)) for v in tier1.get("variants") or [] if str(v.get("significance") or "").lower() == "high" and carries_risk_copies(v)]
    high.sort(key=lambda vg: (vg[1].rung.rank, str(vg[0].get("gene") or ""), str(vg[0].get("variant_name") or vg[0].get("rsid") or "")))
    return high[:limit], max(0, len(high) - limit)


def _counts(tier1: Mapping) -> dict[str, int]:
    """Findings by significance, counted as the main report counts them (a ranked variant the person carries), and the rows the file could not settle."""
    out = {"high": 0, "moderate": 0, "low": 0, "unresolved": 0}
    for v in tier1.get("variants") or []:
        sig = str(v.get("significance") or "").lower()
        if sig in out and carries_risk_copies(v):
            out[sig] += 1
        if v.get("unresolved") or v.get("strand_estimate"):   # a strand-estimated row is not settled either (E-181)
            out["unresolved"] += 1
    return out


def _coverage(qc: Mapping | None) -> str:
    if not qc:
        return '<p class="fine">The coverage record of this run was not given to the packet, so no coverage is shown. The main report states it on its first page.</p>'
    summary = qc.get("panel_callability") or {}
    table = ('<table class="list"><caption class="fine">Two of the coverage block\'s four questions; the other two are in the main report</caption>'
             "<thead><tr><th>Question</th><th>This file</th><th>What it tells you</th></tr></thead><tbody>"
             + coverage._quality_row(qc) + coverage._coverage_row(summary) + "</tbody></table>")
    panels = list(summary.get("panels") or [])
    per_panel = ('<h3>Answered, panel by panel</h3><table class="list"><thead><tr><th>Panel</th><th>Answered</th><th>Loci answered</th></tr></thead><tbody>'
                 + coverage._panel_rows(panels) + "</tbody></table>") if panels else ""
    return table + per_panel


def _identity_note(row: Mapping) -> str:
    """A curated row's identity flag, printed where the row is: `core/tier1.py` sets `identity_note` when the rsID is not the variant the row names, and a reader of the packet must see that the genotype shown is the rsID's (R8-05).
    It sits under the summary, outside any fold, and it prints."""
    note = row.get("identity_note")
    out = f'<div class="id-note" role="note">&#9888; {_e(note)}</div>' if note else ""
    if row.get("allele_flag"):        # P1.1c: the risk allele's weaker source, flagged and cited in small text
        out += f'<div class="allele-flag" role="note">&#9888; {_e(row["allele_flag"])} <small class="allele-cite">{_e(row.get("allele_citation") or "")}</small></div>'
    return out


def _findings(tier1: Mapping, grade: Callable[[Mapping], eh.Grade]) -> str:
    rows, more = top_findings(tier1, grade)
    counts = _counts(tier1)
    if not rows:
        body = "<p>No high-significance variant finding is recorded for this file.</p>"
    else:
        trs = "".join(f"<tr><td>{_e(v.get('gene') or '')}</td><td>{_e(v.get('variant_name') or v.get('rsid') or '')}</td><td>{_e(v.get('my_genotype') or '')}</td>"
                      f"<td><b>{_e(g.rung.phrase)}</b><div class=\"fine\">{_e(g.basis)}</div></td><td>{_e(v.get('summary') or '')}{_identity_note(v)}</td></tr>" for v, g in rows)
        body = ('<table class="list"><caption class="fine">High-significance variant findings, strongest evidence first</caption><thead><tr><th>Gene</th><th>Variant</th><th>Genotype</th>'
                f"<th>Evidence grade</th><th>What the curated record says</th></tr></thead><tbody>{trs}</tbody></table>")
    tail = f"<p>and {more} more high-significance findings are in the main report.</p>" if more else ""
    others = (f'<p class="fine">Not listed: {counts["moderate"]} moderate and {counts["low"]} low significance findings, and {counts["unresolved"]} the file could not settle. '
              "The evidence grade says how strong the evidence behind a finding is. It does not say the person will have an effect.</p>")
    return body + tail + others + _unsettled(tier1)


def _unsettled(tier1: Mapping) -> str:
    """The rows the file could not settle, named (HV-34): each with its genotype and why, and an estimate's expected count labeled as one.
    They were counted ("and N the file could not settle") and never named."""
    from report.dosage import strand_estimate_of
    rows = []
    for v in tier1.get("variants") or []:
        est = strand_estimate_of(v)
        if not (v.get("unresolved") or est is not None):
            continue
        if est is not None:
            from report.components.provenance_label import label_html
            from report.dosage import value_provenance
            what = (f"about {est['expected_copies']:.1f} copies, not a call. {label_html(value_provenance(est), est.get('basis') or None)} "
                    f"{_e(est.get('reason') or '')}")
        else:
            what = _e(v.get("unresolved_reason") or "no reason was recorded")
        rows.append(f"<tr><td>{_e(v.get('gene') or '')}</td><td>{_e(v.get('variant_name') or v.get('rsid') or '')}</td>"
                    f"<td>{_e(v.get('my_genotype') or '')}</td><td>{what}</td></tr>")
    if not rows:
        return ""
    return ('<table class="list"><caption class="fine">Variants the file could not settle: none of these is a result either way</caption>'
            f'<thead><tr><th>Gene</th><th>Variant</th><th>Genotype</th><th>Why, and any estimate</th></tr></thead><tbody>{"".join(rows)}</tbody></table>')


def render(pgx: Mapping | None, qc: Mapping | None, tier1: Mapping, grade: Callable[[Mapping], eh.Grade], *, date: str = "", table: Mapping[str, dict] | None = None, marker: str = "") -> str:
    """The packet for these inputs. Pure: the same inputs give the same page."""
    pgx = pgx or {}
    genes = cards.gene_rows(pgx)
    decisions, _others = cards.drug_rows(pgx, table)
    unread = [g for g in genes if not g.read]
    counts, summary = _counts(tier1), ((qc or {}).get("panel_callability") or {})
    answered = (f"{int(summary['total_called'])} of {int(summary['total_requested'])} panel loci answered" if summary.get("total_requested") else "coverage not given")
    contents = (
        f'<li><a href="#medicines">Medicines</a>: {len(genes) - len(unread)} genes read, {len(unread)} not read well, {len(decisions)} drug-gene results with published guidance.</li>'
        '<li><a href="#wallet">The wallet card</a>, to cut out: its front and its back.</li>'
        f'<li><a href="#coverage">Coverage</a>: how good the file is, and {_e(answered)}.</li>'
        f'<li><a href="#findings">Top findings</a>: {counts["high"]} high-significance variant findings, graded by the strength of their evidence.</li>')
    handoff = ('<section id="handoff" aria-labelledby="h-handoff"><h2 id="h-handoff">Read this first</h2><div class="box"><ul>'
               + "".join(f"<li>{_e(d)}</li>" for d in DISCLOSURES) + '</ul></div><p>Patient name: ______________________________ &nbsp; Date: ______________</p>'
               f'<h3>In this packet</h3><ol class="toc">{contents}</ol></section>')
    medicines = ('<section id="medicines" class="page" aria-labelledby="h-medicines"><h2 id="h-medicines">Medicines: genes read and drug-gene results with published guidance</h2>'
                 + cards.list_body(pgx, date, table, level=2, title=False) + "</section>")
    wallet = ('<section id="wallet" class="page" aria-labelledby="h-wallet"><h2 id="h-wallet">The wallet card</h2><p class="cut">Print at 100% (not "fit to page"). Cut along the dashed lines; '
              "the two faces are the front and the back.</p>" + cards._wallet(genes, decisions, date, level=3) + "</section>")
    cov = f'<section id="coverage" class="page" aria-labelledby="h-coverage"><h2 id="h-coverage">Coverage: how much this file could answer</h2>{_coverage(qc)}</section>'
    findings = f'<section id="findings" class="page" aria-labelledby="h-findings"><h2 id="h-findings">Top findings</h2>{_findings(tier1, grade)}</section>'
    footer = "Every part of this packet is the content of the run's other pages. It names no one. " + (f"Written by {_e(marker)}." if marker else "")
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Clinician hand-off packet</title>
<style>{CSS}</style>
</head>
<body>
<a class="skip" href="#handoff">Skip to the packet</a>
<div class="sheet">
<header><h1>Clinician hand-off packet</h1><p class="sub">A screening result from a DNA file, in the order a clinician or a pharmacist reads it.</p></header>
<main>
{handoff}
{medicines}
{wallet}
{cov}
{findings}
</main>
<footer>{footer}</footer>
</div>
</body>
</html>
"""


def write_packet(folder: Path, pgx: Mapping | None, qc: Mapping | None = None, *, clinical_variants: Mapping | None = None, date: str = "") -> Path:
    """Make the packet from a finished run's folder (its `tier1_results.json`) and the run's own results, and write it through the emission boundary."""
    folder = Path(folder)
    path = folder / "tier1_results.json"
    if not path.exists():
        raise FileNotFoundError(f"{path} not found: the packet is made from a finished run's tier-1 results")
    tier1 = json.loads(path.read_text(encoding="utf-8"))
    if establishment() is None:                      # called alone, outside a run: this folder is the private root
        establish(established_by="report.clinician_packet", private_roots=[folder])
    page = reader_text(render(pgx, qc, tier1, grader(pgx, clinical_variants), date=date, marker=build_stamp.build_stamp()["marker"]))      # no table: the list reads CPIC's level of each gene-drug pair (E-428)
    return emit_text(folder / PAGE_NAME, page, writer_id="report.clinician_packet", artifact_kind=ArtifactKind.HTML_REPORT)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run-dir", type=Path, required=True, help="a finished run's folder (it holds tier1_results.json)")
    ap.add_argument("--pgx-json", type=Path, required=True, help="the run's pgx_result, as JSON")
    ap.add_argument("--qc-json", type=Path, help="the run's qc_result, as JSON (for the coverage section)")
    ap.add_argument("--clinvar-json", type=Path, help="the run's clinical_variants_result, as JSON (for ClinVar-based grades)")
    ap.add_argument("--date", default="", help="a date to print on the cards (none by default)")
    args = ap.parse_args(argv)
    load = lambda p: json.loads(p.read_text(encoding="utf-8")) if p else None   # noqa: E731
    print(write_packet(args.run_dir, load(args.pgx_json), load(args.qc_json), clinical_variants=load(args.clinvar_json), date=args.date))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
