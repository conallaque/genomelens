# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PharmCAT second opinion inside the pharmacogenomics section: GenomeLens's call, PharmCAT's call and whether they agree, gene by gene. 2026-12-04.

Layer: L3 presentation. Display only (core/pharmcat_calls.py says why): the table never changes a call, a drug recommendation or a dose. Every gene either tool
reports gets a row; a row that cannot be compared says why. When PharmCAT did not run, the block says so in one line and nothing else on the page changes.
"""
from __future__ import annotations

from core import pharmcat_calls as PC
from core import pharmcat_lift37 as L37
from core import provenance_labels as _pl
from report.components.html import _esc
from report.components.provenance_label import label_html

FLAG_TEXT = {PC.AGREES: "Agrees", PC.DISAGREES: "Disagrees", PC.NOT_COMPARED: "Not compared"}

def _lift_html(lift: dict | None, gvcf: bool | None) -> str:
    """What the move from GRCh37 did, counted, and every position PharmCAT read as missing, by gene and reason (nothing is left out)."""
    if not lift:
        return ""
    miss = lift.get("missing") or []
    groups: dict[tuple[str, str], list[str]] = {}
    for m in miss:
        groups.setdefault((m.get("gene") or "no gene named", m.get("reason") or ""), []).append(m.get("rsid") or "")
    absent = (f' {lift.get("n_absent_read_as_ref", 0):,} positions this variants-only file does not list were read as the GRCh37 reference allele: '
              'a reading, not an observation, since a variants-only file does not list reference sites.' if lift.get("n_absent_read_as_ref") else "")
    fold = ""
    if groups:
        items = "".join(f'<li><strong>{_esc(g)}</strong> ({len(ids)}): {_esc(why)}. <small>{_esc(", ".join(i for i in ids if i))}</small></li>'
                        for (g, why), ids in sorted(groups.items()))
        fold = (f'<details class="pcat-missing print-open"><summary>Positions PharmCAT read as missing ({len(miss):,} of {lift.get("n_positions", 0):,}), '
                f'by gene</summary><ul>{items}</ul></details>')
    return (f'<p class="pcat-intro"><strong>{_esc(L37.LIFT_LABEL)}.</strong> PharmCAT reads GRCh38, so its {lift.get("n_positions", 0):,} positions '
            f'were moved from this GRCh37 file to GRCh38 through a table built from the UCSC chain between the two builds, whose terms allow '
            f'non-commercial use; {lift.get("n_written", 0):,} were written with a genotype. '
            f'Where the two builds\' reference bases differ ({lift.get("n_ref_converted", 0)} of the written positions here), a GRCh37 reference call was '
            f'written as the GRCh38 alternate allele it is.{absent}'
            + (' In a gVCF a position with no record is not covered, so it is read as missing.' if gvcf else "")
            + f' GenomeLens\'s own calls are not moved.</p>{fold}')


def build_pharmcat_html(pgx_result: dict | None, run: dict | PC.PharmcatRun | None) -> str:
    """The block, or "" when there is no PGx section to put it in."""
    if not pgx_result:
        return ""
    r = run.as_dict() if isinstance(run, PC.PharmcatRun) else (run or {"status": PC.NOT_RUN, "reason": PC.NOT_INSTALLED})
    head = ('<div class="pcat" id="pharmcat-second-opinion"><h3>Second opinion: PharmCAT</h3>'
            '<p class="pcat-intro">PharmCAT, the open pharmacogenomics caller from PharmGKB and Stanford, read the same file independently. '
            'This table puts its call beside GenomeLens\'s, gene by gene. It is a check only: a disagreement shows both calls and changes '
            'neither GenomeLens\'s call nor any drug guidance in this report.</p>')
    if r.get("status") != PC.RAN or not r.get("genes"):
        return f'{head}<p class="pcat-intro"><strong>PharmCAT {_esc(r.get("reason") or PC.NOT_INSTALLED)}.</strong></p></div>'
    rows = PC.compare(pgx_result, r)
    n = {f: sum(1 for x in rows if x["flag"] == f) for f in FLAG_TEXT}
    body = ""
    for x in rows:
        notes = "".join(f'<span class="pcat-note">{_esc(t)}</span>' for t in x["notes"])
        why = f'<span class="pcat-why">{_esc(x["reason"])}</span>' if x["reason"] else ""
        body += (f'<tr data-pcat-gene="{_esc(x["gene"])}" data-pcat-flag="{x["flag"]}"><th scope="row">{_esc(x["gene"])}</th>'
                 f'<td>{_esc(x["gl_call"]) or "—"}</td><td>{_esc(x["pc_call"]) or "—"}{notes}</td>'
                 f'<td><span class="pcat-flag pcat-{x["flag"]}">{FLAG_TEXT[x["flag"]]}</span>{why}</td></tr>')
    basis = (f'PharmCAT {r.get("pharmcat_version") or ""} (allele data {r.get("data_version") or "version not stated"}) matched this file to its '
             'published allele definitions')
    absent = (' Before matching, PharmCAT\'s preprocessor read every PGx position this file does not list as the reference allele '
              '(its <code>--absent-to-ref</code> option): a reading, not an observation, so a reference call there can hide an uncovered site.'
              if r.get("absent_to_ref") else "")
    if r.get("lift"):
        basis = basis.replace("matched this file", "matched the positions lifted from this file")
    return (f'{head}<p class="pcat-counts">{n[PC.AGREES]} agree · {n[PC.DISAGREES]} disagree · {n[PC.NOT_COMPARED]} not compared '
            f'({len(rows)} genes)</p>' + _lift_html(r.get("lift"), r.get("gvcf")) +
            '<div class="pcat-scroll" role="region" aria-label="PharmCAT and GenomeLens, gene by gene" tabindex="0">'
            '<table class="pcat-tbl"><thead><tr><th scope="col">Gene</th><th scope="col">GenomeLens call</th>'
            '<th scope="col">PharmCAT call</th><th scope="col">Agreement</th></tr></thead>'
            f'<tbody>{body}</tbody></table></div>'
            f'<p class="pcat-src">PharmCAT calls: {label_html(_pl.DERIVED_FROM_PUBLISHED, basis)}.{absent} '
            f'<small>Source: {_esc(PC.CITATION)}; <a href="{PC.CITATION_URL}">{PC.CITATION_URL}</a>. PharmCAT is MPL-2.0 software, run unmodified.</small></p>'
            '</div>')
