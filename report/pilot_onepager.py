# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pilot concept one-pager. A commercial/research description, not a result.

Status: imported by nothing; not on the production path (`validation/production_reachability.json`).

This page describes what a pilot WOULD be. It carries no cohort numbers,
because mixing a proposal with a result invites a reader to treat the result
as evidence for the proposal's claims. The synthetic cohort report is the
separate artifact that carries findings.
"""

from __future__ import annotations

from report.formatting import _e, _prose
from report.partner_report import CSS as _PARTNER_CSS

ONEPAGER_PAGES = 1
SHAREABLE_SYNTHETIC_PARTNER_DEMO = "SHAREABLE_SYNTHETIC_PARTNER_DEMO"
INTERNAL = "INTERNAL"

_CSS = """
.o-grid{display:grid;grid-template-columns:1fr 1fr;gap:5mm 7mm}
.o-b > h3{font:600 7.6pt/1.3 ui-sans-serif,system-ui;letter-spacing:.13em;
  text-transform:uppercase;color:var(--teal);margin:0 0 2mm}
.o-b p,.o-b li{font:400 7.8pt/1.5 ui-sans-serif,system-ui;color:var(--ink2);
  margin:0 0 1.5mm}
.o-b ul{margin:0;padding-left:4mm}
.o-flow{display:grid;grid-template-columns:repeat(5,auto);gap:0 2mm;
  align-items:center;justify-content:start;margin:0 0 4mm}
.o-flow .s{font:600 7.6pt/1.3 ui-sans-serif,system-ui;color:var(--ink);
  background:var(--mint);border:.6pt solid var(--line);border-radius:1mm;
  padding:2mm 3mm;text-align:center}
.o-flow .a{color:var(--line2);font-size:10pt}
.o-next{margin-top:4mm;padding:3.5mm 4mm;background:var(--mint);
  border-left:2pt solid var(--teal);border-radius:1.2mm}
.o-next b{font:600 8.4pt/1.35 ui-sans-serif,system-ui;color:var(--ink);
  display:block;margin-bottom:1.5mm}
.o-next p{font:400 8pt/1.5 ui-sans-serif,system-ui;color:var(--ink2);margin:0}
@media screen and (max-width:900px){.o-grid{grid-template-columns:1fr}
  .o-flow{grid-template-columns:1fr;gap:1.5mm 0}.o-flow .a{display:none}}
"""

CSS = _PARTNER_CSS + _CSS

_FLOW = ("WGS / VCF", "GenomeLens", "Decision pathways",
         "Economic qualification", "Cohort summary")

_BLOCKS = (
    ("Objective",
     "Evaluate whether GenomeLens can translate sequencing outputs into "
     "traceable, economically qualified decision pathways &mdash; and whether "
     "it reliably refuses to value the ones the evidence does not support.",
     ()),
    ("Input",
     "Deidentified whole-genome-derived variant data on a supported build, "
     "with a study identifier. Clinical context, laboratory values and "
     "medication history are optional and improve qualification where "
     "permitted and available.",
     ()),
    ("Output", "", (
        "a per-genome economic report",
        "a versioned machine-readable partner payload",
        "a cohort summary with reconciliation",
        "an evidence-gap map naming what would unlock each unvalued pathway")),
    ("Evaluation questions", "", (
        "what share of genomes yield a decision-relevant pathway",
        "which categories generate the most pathways",
        "how much value is qualified, expected, conditional, or unpriced",
        "how much survives comparison with usual care",
        "how completely each panel is callable, and where it is not",
        "which evidence gaps most often prevent valuation")),
    ("What success means", "", (
        "processing succeeds and failures are reported, not dropped",
        "every pathway carries complete economic semantics",
        "every valued pathway names a beneficiary and a comparator",
        "duplicate-benefit rate is zero",
        "unsupported findings produce no invented value",
        "the same biology in two file formats produces one answer")),
    ("Limitations", "", (
        "a research and product evaluation, not a clinical study",
        "not diagnostic, and not a payer or regulatory submission",
        "population-average parameters, not individual predictions",
        "no claim of population return on investment")),
)


def _block(title: str, body: str, bullets) -> str:
    inner = f"<p>{_prose(body)}</p>" if body else ""
    if bullets:
        inner += ("<ul>" + "".join(f"<li>{_prose(b)}</li>" for b in bullets)
                  + "</ul>")
    return f'<div class="o-b"><h3>{_e(title)}</h3>{inner}</div>'


def _banner(mode: str) -> str:
    if mode == SHAREABLE_SYNTHETIC_PARTNER_DEMO:
        return ('<div class="p-demo">PILOT CONCEPT &mdash; a description of a '
                'proposed evaluation. This page reports no results and makes '
                'no claim about outcomes, cost savings, or adoption.</div>')
    return ('<div class="p-demo">INTERNAL RENDER &mdash; not cleared for '
            'external distribution.</div>')


def render_pilot_onepager(*, mode: str = SHAREABLE_SYNTHETIC_PARTNER_DEMO) -> str:
    flow = ""
    for i, step in enumerate(_FLOW):
        if i:
            flow += '<div class="a">&rarr;</div>'
        flow += f'<div class="s">{_e(step)}</div>'

    body = (
        '<section class="sheet">'
        f'{_banner(mode)}'
        '<div class="p-hero">'
        '<div class="p-kicker">GenomeLens partner pilot</div>'
        '<h1>A defined evaluation of whether sequence data can be turned '
        'into decisions worth pricing.</h1>'
        '<p class="p-lede">GenomeLens is an economic intelligence layer for '
        'genome sequencing. This one-page protocol describes a narrow first '
        'pilot on a deidentified cohort: what goes in, what comes out, what '
        'is measured, and what the pilot deliberately does not attempt to '
        'prove.</p></div>'
        f'<div class="p-band"><h2>Pilot shape</h2>'
        f'<div class="o-flow">{flow}</div></div>'
        '<div class="p-band">'
        f'<div class="o-grid">{"".join(_block(*b) for b in _BLOCKS)}</div>'
        '</div>'
        '<div class="o-next"><b>Potential next step</b>'
        '<p>Evaluate GenomeLens on a deidentified sequencing cohort under a '
        'predefined pilot protocol, with success measured by traceability, '
        'coverage and economic qualification rather than by the size of any '
        'dollar figure produced.</p></div>'
        '</section>')
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>GenomeLens &mdash; Partner Pilot</title>'
            f'<style>{CSS}</style></head><body>{body}</body></html>')


__all__ = ["CSS", "ONEPAGER_PAGES", "render_pilot_onepager",
           "SHAREABLE_SYNTHETIC_PARTNER_DEMO", "INTERNAL"]
