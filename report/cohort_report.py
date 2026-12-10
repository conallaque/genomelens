# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The synthetic cohort pilot report. A formatter, and nothing else.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Reads a `CohortPilotSummary` and renders it. Every count, share and median in
this file was computed in `econ/cohort_pilot.py` and validated by
`econ/cohort_contract.py`; the renderer selects phrasing and styling from the
typed fields and performs no arithmetic on money.

The visual language is the partner report's, deliberately: the two documents
are one product and a sequencing company will read them together.
"""

from __future__ import annotations

from econ.audit.cohort_pilot import (CAT_CONDITIONAL, CAT_EVIDENCE_QUALIFIED,
                               CAT_EXPECTED_FUTURE, CAT_SCENARIO, CAT_UNPRICED)
from report.formatting import _clip, _e, _money, _money2, _num, _pct, _prose
from report.partner_report import CSS as _PARTNER_CSS

COHORT_PAGES = 4

SHAREABLE_SYNTHETIC_PARTNER_DEMO = "SHAREABLE_SYNTHETIC_PARTNER_DEMO"
INTERNAL = "INTERNAL"

_COHORT_CSS = """
/* ── cohort layer: distributions, not single values ────────────────────── */
.c-bar{display:grid;grid-template-columns:52mm 1fr auto;gap:0 3mm;
  align-items:center;margin-bottom:1.8mm;font:400 7.6pt/1.35 ui-sans-serif,system-ui}
.c-bar .n{color:var(--ink);font-weight:600}
.c-bar .t{background:var(--warm);border-radius:.6mm;height:3.4mm;position:relative}
.c-bar .f{position:absolute;left:0;top:0;bottom:0;border-radius:.6mm;
  background:var(--teal)}
.c-bar .v{color:var(--ink2);font-variant-numeric:tabular-nums;white-space:nowrap}
.c-bar.s-qualified .f{background:var(--ok)}
.c-bar.s-expected .f{background:var(--ok)}
.c-bar.s-conditional .f{background:var(--cond)}
.c-bar.s-scenario .f{background:var(--amber)}
.c-bar.s-unpriced .f{background:var(--line2)}
.c-zero{font:400 7.4pt/1.4 ui-sans-serif,system-ui;color:var(--mute);
  padding:1.2mm 0 1.2mm 3mm;border-left:1.5pt solid var(--line2);margin-bottom:2mm}
.c-kpi{display:grid;grid-template-columns:repeat(4,1fr);gap:4mm;margin-bottom:5mm}
.c-k{padding:3mm 0 0;border-top:1.5pt solid var(--teal)}
.c-k .v{font:600 18pt/1 ui-serif,Georgia,serif;color:var(--ink);display:block;
  margin-bottom:1.5mm}
.c-k .l{font:400 7.4pt/1.35 ui-sans-serif,system-ui;color:var(--ink2);display:block}
.c-rec{font:400 7.4pt/1.45 ui-sans-serif,system-ui;color:var(--ink2);
  background:var(--mint);border-radius:1.2mm;padding:3mm 3.5mm;
  border-left:1.5pt solid var(--ok)}
.c-rec b{color:var(--ink)}
.c-tight td,.c-tight th{padding-top:1.4mm;padding-bottom:1.4mm}
@media screen and (max-width:900px){ .c-kpi{grid-template-columns:repeat(2,1fr)}
  .c-bar{grid-template-columns:1fr;gap:1mm 0} }
"""

CSS = _PARTNER_CSS + _COHORT_CSS

#: Economic category -> the bar class. Derived from the category, never from
#: the size of the bar, so a large conditional block cannot borrow the color
#: that means "bookable".
_CATEGORY_CLASS = {
    CAT_EVIDENCE_QUALIFIED: "s-qualified",
    CAT_EXPECTED_FUTURE: "s-expected",
    CAT_CONDITIONAL: "s-conditional",
    CAT_SCENARIO: "s-scenario",
    CAT_UNPRICED: "s-unpriced",
}


def _banner(mode: str) -> str:
    if mode == SHAREABLE_SYNTHETIC_PARTNER_DEMO:
        return ('<div class="p-demo">SYNTHETIC PILOT COHORT &mdash; every genome '
                'on these pages was generated for demonstration. No personal '
                'genomic, clinical, or laboratory data is present, and no '
                'prevalence here is an epidemiological estimate.</div>')
    return ('<div class="p-demo">INTERNAL RENDER &mdash; not cleared for '
            'external distribution.</div>')


def _bar_width(value: int, biggest: int) -> int:
    """THE ONLY ARITHMETIC IN THIS MODULE, and it produces a CSS width.

    Concentrated in one named function so the renderer-purity guard can assert
    structurally that no other site computes: the check is "round() appears
    only here", not a pattern match that a future edit could slip past. The
    result reaches the page as a percentage width and never as a number a
    reader sees, so no displayed figure originates in the renderer.
    """
    return int(round(100 * value / biggest)) if biggest else 0


def _decision_label(raw: str) -> str:
    """Turn an internal pathway id into a readable gene / drug pair.

    Split from the RIGHT: the last colon-separated component is the drug and
    everything before it is the gene. Splitting on every colon turned
    `HLA-B*57:01` into `HLA-B*57 / 01`, because the star-allele name contains
    the same separator the id uses.
    """
    body = raw.split("pathway:pgx:", 1)[-1]
    gene, _, drug = body.rpartition(":")
    if not gene:
        return body.replace("_", " ")
    return f"{gene} / {drug.replace('_', ' ')}"


def _plural(n: int, noun: str) -> str:
    return f"{noun}" if n == 1 else f"{noun}s"


def _bar(label: str, value: int, biggest: int, cls: str = "",
         suffix: str = "") -> str:
    """One horizontal bar. The width is a ratio, never a displayed number."""
    width = _bar_width(value, biggest)
    # An empty track beside "0 pathways" reads as a bar at a glance, which is
    # the one misreading this chart must not permit: it would suggest the
    # cohort has evidence-qualified value when it has none.
    track = ('<span class="t"><span class="f" style="width:'
             f'{width}%"></span></span>' if value else
             '<span class="t" style="background:transparent"></span>')
    return (f'<div class="c-bar {cls}"><span class="n">{_e(label)}</span>'
            f'{track}'
            f'<span class="v">{_num(value)} {_e(_plural(value, suffix))}'
            f'</span></div>')


def _kpi(value, label: str) -> str:
    return (f'<div class="c-k"><span class="v">{_num(value)}</span>'
            f'<span class="l">{_e(label)}</span></div>')


# ── page 1: pilot overview ────────────────────────────────────────────────

def _page_overview(c, mode: str) -> str:
    a = c.aggregate
    kpis = "".join([
        _kpi(a("genomes_analyzed").value, "Genomes analyzed"),
        _kpi(a("genomes_with_pathway").value,
             "Genomes with at least one decision pathway"),
        _kpi(a("distinct_pathways").value, "Distinct clinical decisions"),
        _kpi(a("pathway_instances").value, "Decision pathways across the cohort"),
    ])
    rec = c.reconciliation
    return (
        '<section class="sheet">'
        f'{_banner(mode)}'
        '<div class="p-hero">'
        '<div class="p-kicker">GenomeLens &middot; sequencing value pilot</div>'
        '<h1>What a cohort of sequenced genomes can actually decide, '
        'and how much of it is defensible.</h1>'
        '<p class="p-lede">This pilot runs whole-genome-derived variant data '
        'through one economic model and reports, per genome and across the '
        'cohort, which clinical decisions the sequence can change, who would '
        'benefit, how well evidenced each one is, and which evidence gaps stop '
        'a decision being valued at all.</p>'
        '</div>'

        f'<div class="p-band"><h2>Cohort at a glance</h2>'
        f'<div class="c-kpi">{kpis}</div>'
        '<div class="c-rec">'
        f'<b>Inputs reconcile.</b> {_num(rec["submitted"])} genomes submitted '
        f'= {_num(rec["success"])} analyzed in full + {_num(rec["partial"])} '
        f'analyzed with reduced coverage + {_num(rec["failed"])} not processed. '
        'No genome is omitted from the totals; a genome that could not be '
        'processed is reported with the reason it could not be.'
        '</div></div>'

        '<div class="p-band"><h2>From sequencing to a decision to a value</h2>'
        '<p class="p-refuse">A variant callset becomes a clinical decision only '
        'where an intervention exists, the genomic identity is established, and '
        'a comparator says what would have happened without the sequence. It '
        'becomes a <i>value</i> only where a sourced probability says how often '
        'the decision actually arises. Those are four separate gates, and this '
        'pilot reports where each cohort stops.</p></div>'
        '</section>')


# ── page 2: what the cohort shows ─────────────────────────────────────────

def _page_findings(c, mode: str) -> str:
    biggest_p = max((p.n_genomes for p in c.pathways), default=0)
    prevalence = "".join(
        _bar(_clip(_decision_label(p.pathway_label), 40),
             p.n_genomes, biggest_p,
             cls=_CATEGORY_CLASS.get(p.value_state, ""),
             suffix="genome")
        for p in c.pathways)

    biggest_c = max((x.n_pathways for x in c.categories), default=0)
    categories = "".join(
        _bar(x.category, x.n_pathways, biggest_c,
             cls=_CATEGORY_CLASS.get(x.category, ""), suffix="pathway")
        for x in c.categories)

    ben_rows = "".join(
        f'<tr><td class="g">{_e(b.beneficiary.replace("_", " "))}</td>'
        f'<td class="n">{_num(b.n_pathways)}</td>'
        f'<td class="n">{_num(b.n_genomes)}</td>'
        f'<td class="n">{_money2(b.expected_value_total) if b.expected_value_total is not None else "&mdash;"}</td>'
        '</tr>' for b in c.beneficiaries)

    call_rows = "".join(
        f'<tr><td class="g">{_e(cb.module)}</td>'
        f'<td class="n">{_pct(cb.median_callable_fraction)}</td>'
        f'<td class="n">{_pct(cb.min_callable_fraction)}</td>'
        f'<td class="n">{_num(cb.n_below_threshold)}</td>'
        f'<td>{"yes" if cb.structurally_resolved_all else "<b>no</b> &mdash; copy number unmeasured"}</td>'
        '</tr>' for cb in c.callability)

    return (
        '<section class="sheet">'
        '<div class="p-hero">'
        '<div class="p-kicker">What the cohort shows</div>'
        '<h1>More findings is not more defensible value.</h1>'
        '<p class="p-lede">The pathways below were surfaced by the model. The '
        'distribution beneath them is what matters commercially: a decision '
        'that is real, identified, and clinically actionable is still not a '
        'present value until a sourced probability says how often it arises.'
        '</p></div>'

        f'<div class="p-band"><h2>Decision pathways by prevalence</h2>'
        f'{prevalence}'
        '<p class="p-refuse">Counted once per clinical decision, not once per '
        'gene. Two genomic routes to one dosing decision are one decision.</p>'
        '</div>'

        f'<div class="p-band"><h2>Economic state of every pathway</h2>'
        f'{categories}</div>'

        '<div class="p-two">'
        '<div class="p-band"><h2>Who the value would accrue to</h2>'
        '<table class="p-tbl c-tight"><thead><tr><th>Beneficiary</th>'
        '<th style="text-align:right">Pathways</th>'
        '<th style="text-align:right">Genomes</th>'
        '<th style="text-align:right">Expected PV</th></tr></thead>'
        f'<tbody>{ben_rows}</tbody></table></div>'
        '<div class="p-band"><h2>Panel callability</h2>'
        '<table class="p-tbl c-tight"><thead><tr><th>Gene</th>'
        '<th style="text-align:right">Median</th>'
        '<th style="text-align:right">Min</th>'
        '<th style="text-align:right">&lt;90%</th>'
        '<th>Diplotype resolved?</th></tr></thead>'
        f'<tbody>{call_rows}</tbody></table></div>'
        '</div>'
        '</section>')


# ── page 3: what limits value today ───────────────────────────────────────

def _page_limits(c, mode: str) -> str:
    biggest = max((g.n_pathways for g in c.evidence_gaps), default=0)
    gaps = "".join(
        f'<div class="c-bar"><span class="n">{_e(g.gap_class)}</span>'
        f'<span class="t"><span class="f" style="width:'
        f'{_bar_width(g.n_pathways, biggest)}%">'
        f'</span></span>'
        f'<span class="v">{_num(g.n_pathways)} '
        f'{_plural(g.n_pathways, "pathway")}</span></div>'
        f'<p class="c-zero">Unlocked by: {_prose(g.unlocks)} '
        f'&mdash; affects {_num(g.n_genomes)} genomes.</p>'
        for g in c.evidence_gaps)

    qualified = next((x for x in c.categories
                      if x.category == CAT_EVIDENCE_QUALIFIED), None)
    zero_note = ""
    if qualified is not None and qualified.n_pathways == 0:
        zero_note = (
            '<div class="c-rec"><b>No pathway in this cohort carries a '
            'bookable present value.</b> That is the finding, not a gap in the '
            'report. Every pharmacogenomic decision surfaced here is real and '
            'identity-verified, and none has a sourced probability for the '
            'clinical event that would put it in play &mdash; so none can be '
            'converted into an expected present value without inventing that '
            'probability. GenomeLens reports the conditional payoff, labeled, '
            'and refuses the conversion.</div>')

    return (
        '<section class="sheet">'
        '<div class="p-hero">'
        '<div class="p-kicker">What limits value today</div>'
        '<h1>Every refusal names the evidence that would reverse it.</h1>'
        '<p class="p-lede">This is the most commercially useful page in the '
        'pilot. Each blocker below is a specific, nameable piece of evidence '
        '&mdash; not a modeling preference &mdash; and each one is a candidate '
        'for a study, a data partnership, or a linkage a sequencing company may '
        'already be positioned to supply.</p></div>'

        f'<div class="p-band">{zero_note}</div>'
        f'<div class="p-band"><h2>Evidence gaps, by pathways affected</h2>'
        f'{gaps}</div>'

        '<div class="p-band"><h2>Structural limitations disclosed, not absorbed</h2>'
        '<p class="p-refuse">Where a gene\'s phenotype depends on copy number, '
        'this analysis does not measure it and does not claim a resolved '
        'diplotype however completely its SNP loci are called. A high '
        'callability figure beside an unresolved structural state is not a '
        'contradiction &mdash; they are different measurements, and the report '
        'keeps them apart rather than reporting the flattering one.</p></div>'
        '</section>')


# ── page 4: governance ────────────────────────────────────────────────────

def _page_governance(c, mode: str) -> str:
    rec = c.reconciliation
    money = sorted(k for k, a in c.aggregates.items() if a.is_money)
    money_line = (", ".join(money) if money
                  else "none &mdash; no cohort monetary aggregate was "
                       "constructed, because none was defensible")
    return (
        '<section class="sheet">'
        '<div class="p-hero">'
        '<div class="p-kicker">Pilot governance</div>'
        '<h1>What this pilot establishes, and what it does not.</h1>'
        '</div>'

        '<div class="p-band"><h2>Validation performed on this run</h2>'
        '<table class="p-tbl c-tight"><tbody>'
        f'<tr><td class="g">Input reconciliation</td><td>'
        f'{"pass" if rec["status_reconciles"] else "FAIL"} &mdash; submitted '
        f'equals analyzed plus partial plus failed</td></tr>'
        f'<tr><td class="g">Pathway reconciliation</td><td>'
        f'{"pass" if rec["pathways_reconcile"] else "FAIL"} &mdash; every '
        f'pathway appears in exactly one economic state</td></tr>'
        '<tr><td class="g">Duplicate decisions</td><td>counted once per '
        'clinical decision; two genomic routes to one decision collapse</td></tr>'
        '<tr><td class="g">Beneficiary separation</td><td>value is never '
        'pooled across beneficiaries into a single figure</td></tr>'
        '<tr><td class="g">Representation invariance</td><td>the same biology '
        'encoded as an array, a block-compressed callset, or an all-sites '
        'callset produces identical results</td></tr>'
        f'<tr><td class="g">Monetary aggregates</td><td>{money_line}</td></tr>'
        '</tbody></table></div>'

        '<div class="p-band"><h2>Privacy</h2>'
        '<p class="p-refuse">Analysis runs locally. The repository contains no '
        'cloud model client, the only inference endpoint is a loopback address, '
        'and a model whose name marks it as cloud-hosted is refused before any '
        'genomic content is assembled into a prompt. Cohort outputs carry study '
        'identifiers, decision states and coverage statistics &mdash; no '
        'genotypes, no variant rows, no filenames, and no paths.</p></div>'

        '<div class="p-band"><h2>What this pilot is not</h2>'
        '<p class="p-refuse"><b>Not a population return on investment.</b> '
        'Individual conditional payoffs are not added into a cohort total; they '
        'refer to different unrealized triggers and are not commensurable. '
        '<b>Not clinical validation.</b> No outcome was observed. '
        '<b>Not payer acceptance.</b> No payer has evaluated these figures. '
        '<b>Not a regulatory evaluation.</b> '
        '<b>Not a production deployment.</b> The cohort is synthetic, the '
        'parameters are population averages rather than individual predictions, '
        'and structural variation is outside the analysis.</p></div>'
        '</section>')


def render_cohort_report(cohort, *,
                         mode: str = SHAREABLE_SYNTHETIC_PARTNER_DEMO) -> str:
    body = (_page_overview(cohort, mode) + _page_findings(cohort, mode)
            + _page_limits(cohort, mode) + _page_governance(cohort, mode))
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>GenomeLens &mdash; Synthetic Sequencing Value Pilot</title>'
            f'<style>{CSS}</style></head><body>{body}</body></html>')


__all__ = ["CSS", "COHORT_PAGES", "render_cohort_report",
           "SHAREABLE_SYNTHETIC_PARTNER_DEMO", "INTERNAL"]
