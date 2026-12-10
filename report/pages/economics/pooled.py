# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pooled (payer) value-of-information economics: WGS decision, plain summary, decision layer, CEAC.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from functools import partial

from core.format import money as _money  # whole dollars, sign first, never a false zero
from econ.parameters.params import value as _param_value
from report.components.html import (
    _esc,
)
from report.components.provenance_label import label_html as _label_html


def _part_rows(w: dict, money) -> str:
    """The two parts of the expected value averaged over everyone, each under its provenance label and basis (HV-29). The pharmacogenomic
    part keeps its note that most of it is already on an array. A result without the two parts prints no part rows."""
    # the words live with the payload's fields; imported here, where they are used
    from report.payload import wgs_component_provenance
    prov = wgs_component_provenance(w)
    out = ""
    for key, name, note, value in (
            ("secondary_findings", "of which secondary findings", "", w.get("secondary_findings_value")),
            ("pharmacogenomics", "of which pharmacogenomics", " (mostly already on your array)", w.get("pgx_incremental_value"))):
        part = prov.get(key)
        if not part:
            continue
        out += f"""<tr style="border-bottom:1px solid #f0f2f5">
      <td style="padding:4px">&nbsp;&nbsp;{name}<span style="color:#8a94a3">{note}</span><br>
        &nbsp;&nbsp;{_label_html(part["label"], part["basis"])}</td>
      <td style="text-align:right;padding:4px">{money(value)}</td></tr>"""
    return out


def _render_wgs_decision(w: dict | None) -> str:
    """Whether sequencing is worth buying, and why the other figure says $0.

    The report shows a chip-to-sequencing marginal value that is structurally
    zero for anyone with array data. Left unexplained it reads as "sequencing
    would add nothing", which is not what it means and is not true.
    """
    if not w or not w.get("available"):
        return ""

    money = partial(_money, missing="&mdash;")

    accent = "#177a54" if w.get("worth_it") else "#b06a00"

    # When sequencing has ALREADY found something an array could not, that is
    # the headline — not the population probability of finding it. The card
    # previously surfaced the retrospective figure only when it was ZERO, so a
    # genome carrying two sequencing-only findings was shown a "1 in 56 chance"
    # of carrying one and nothing else: a forecast about a settled fact.
    realised_note = ""
    if w.get("realized"):
        realised_note = f"""
  <div style="border:1.5px solid #177a54;background:#f2faf6;border-radius:8px;
              padding:11px 13px;margin:10px 0;font-size:.88em;color:#14533b">
    <strong>&#9873; Flagged in this genome &mdash;
    {w.get('n_wgs_only_findings', 0)} sequencing-only finding(s),
    {money(w.get('retrospective_value'))} modeled net benefit.</strong><br>
    {_esc(w.get('realised_headline', ''))}</div>"""

    zero_note = ""
    if w.get("why_retrospective_is_zero"):
        zero_note = f"""
  <div style="border:1px solid #f0dcc0;background:#fffaf2;border-radius:8px;
              padding:10px 12px;margin:10px 0;font-size:.87em;color:#6b5330">
    <strong>Why the other sequencing figure on this page reads
    {money(w.get('retrospective_value'))}.</strong>
    {_esc(w['why_retrospective_is_zero'])}</div>"""

    return f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid {accent};
            border-radius:10px;padding:14px 16px;margin:14px 0;background:#fbfcfe">
  <div style="display:flex;justify-content:space-between;align-items:baseline;
              gap:12px;flex-wrap:wrap">
    <div style="font-weight:700;color:{accent}">
      {"Sequencing already found what an array could not"
        if w.get("realized") else "Is whole-genome sequencing worth buying?"}</div>
    <div style="font-size:.72em;color:#8a94a3;border:1px solid #dfe4ea;
                border-radius:20px;padding:2px 9px;white-space:nowrap">
      prospective &middot; before testing</div>
  </div>
  <div style="font-size:.95em;color:#2b3440;margin-top:8px">
    {_esc(w.get('plain',''))}</div>
  {realised_note}{zero_note}
  <table style="width:100%;border-collapse:collapse;font-size:.87em;margin-top:8px">
    <tr style="border-bottom:1px solid #f0f2f5">
      <td style="padding:4px">Chance of a serious actionable finding your array missed</td>
      <td style="text-align:right;padding:4px"><strong>1 in
        {w.get('number_needed_to_sequence') or '&mdash;'}</strong></td></tr>
    <tr style="border-bottom:1px solid #f0f2f5">
      <td style="padding:4px">Value if you are that person</td>
      <td style="text-align:right;padding:4px">{money(w.get('value_per_finding'))}</td></tr>
    <tr style="border-bottom:1px solid #f0f2f5">
      <td style="padding:4px">Expected value, averaged over everyone</td>
      <td style="text-align:right;padding:4px">{money(w.get('gross_expected_value'))}</td></tr>
    {_part_rows(w, money)}
    <tr style="border-bottom:1px solid #f0f2f5">
      <td style="padding:4px">Extra cost over an array</td>
      <td style="text-align:right;padding:4px">{money(w.get('incremental_cost'))}</td></tr>
    <tr><td style="padding:4px"><strong>Net expected value</strong></td>
      <td style="text-align:right;padding:4px;color:{accent}">
        <strong>{money(w.get('net_expected_value'))}</strong></td></tr>
  </table>
  <div style="font-size:.85em;color:#48545f;margin-top:9px">
    <strong>Where the value comes from.</strong> {_esc(w.get('biggest_driver',''))}</div>
  <div style="font-size:.84em;color:#8a94a3;margin-top:7px;font-style:italic">
    {_esc(w.get('caveat',''))}</div>
</div>"""


def _render_plain_summary(pl: dict | None) -> str:
    """The plain-English answer, placed before any of the technical output.

    Everything else in this section is correct and unreadable without training.
    This card carries the same conclusions in the order a person actually asks
    them — is it worth it, what do I get, what does it cost, how sure are we,
    what should I do, and what would change the answer — with the hedging
    attached to each sentence rather than exiled to a footnote.
    """
    if not pl or not pl.get("available"):
        return ""

    v = pl.get("verdict") or {}
    accent = {"positive": "#177a54", "negative": "#b03a2e"}.get(
        v.get("tone"), "#5b6673")
    conf = pl.get("confidence") or {}
    money = pl.get("money") or {}
    payback = pl.get("payback") or {}
    time_gain = pl.get("healthy_time") or {}

    actions = "".join(f"""
  <li style="margin-bottom:7px">
    <strong>{_esc(a.get('what',''))}</strong>
    <span style="color:#8a94a3">&mdash; {_esc(a.get('value',''))} of modeled value</span>
    <div style="color:#5b6673">{_esc(a.get('why',''))}</div>
    <div style="color:#8a94a3;font-size:.94em">{_esc(a.get('scale',''))}</div>
  </li>""" for a in (pl.get("actions") or []))

    nns = "".join(f"""
  <li style="margin-bottom:4px;color:#5b6673">{_esc(r.get('plain',''))}</li>"""
        for r in (pl.get("number_needed_to_screen") or [])[:5])

    return f"""
<div style="border:2px solid {accent};border-radius:12px;padding:16px 18px;
            margin:16px 0;background:#fcfdfe">
  <div style="display:flex;justify-content:space-between;align-items:baseline;
              gap:12px;flex-wrap:wrap">
    <div style="font-weight:700;color:{accent};font-size:1.1em">
      {_esc(v.get('headline',''))}</div>
    <div style="font-size:.72em;color:#8a94a3;border:1px solid #dfe4ea;
                border-radius:20px;padding:2px 9px;white-space:nowrap">
      in plain English</div>
  </div>

  <div style="font-size:.95em;color:#2b3440;margin-top:8px">
    {_esc(v.get('plain',''))}</div>

  <div style="display:flex;gap:12px;flex-wrap:wrap;margin:14px 0">
    <div style="flex:1;min-width:190px;background:#f7f9fb;border:1px solid #e3e7ec;
                border-radius:10px;padding:11px 13px">
      <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                  letter-spacing:.04em">What you get</div>
      <div style="font-size:.95em;color:#2b3440;margin-top:3px">
        {_esc(time_gain.get('plain',''))}</div>
    </div>
    <div style="flex:1;min-width:190px;background:#f7f9fb;border:1px solid #e3e7ec;
                border-radius:10px;padding:11px 13px">
      <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                  letter-spacing:.04em">What it costs</div>
      <div style="font-size:.95em;color:#2b3440;margin-top:3px">
        {_esc(money.get('plain',''))}</div>
    </div>
    <div style="flex:1;min-width:190px;background:#f7f9fb;border:1px solid #e3e7ec;
                border-radius:10px;padding:11px 13px">
      <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                  letter-spacing:.04em">When it pays for itself</div>
      <div style="font-size:.95em;color:#2b3440;margin-top:3px">
        {_esc(payback.get('plain',''))}</div>
    </div>
  </div>

  {f'''<div style="margin-top:4px">
    <div style="font-weight:600;color:#5b6673">How sure is this?</div>
    <div style="font-size:.92em;color:#48545f;margin-top:3px">
      {_esc(conf.get('plain',''))} {_esc(conf.get('range_plain',''))}</div>
  </div>''' if conf.get("available") else ""}

  {f'''<div style="margin-top:12px">
    <div style="font-weight:600;color:#5b6673">What to actually do, most valuable first</div>
    <ul style="font-size:.92em;margin:6px 0 0 18px;padding:0">{actions}</ul>
  </div>''' if actions else ""}

  {f'''<div style="margin-top:12px">
    <div style="font-weight:600;color:#5b6673">How often it makes a difference</div>
    <ul style="font-size:.9em;margin:6px 0 0 18px;padding:0">{nns}</ul>
    <div style="font-size:.85em;color:#8a94a3;margin-top:5px">
      {_esc(time_gain.get('caveat') or '')}</div>
  </div>''' if nns else ""}

  <div style="border:1px solid #f0dcc0;background:#fffaf2;border-radius:8px;
              padding:10px 12px;margin-top:13px;font-size:.88em;color:#6b5330">
    <strong>What would change this answer</strong><br>
    {_esc(pl.get('what_would_change_it',''))}</div>

  <div style="font-size:.82em;color:#9aa4b0;margin-top:10px;font-style:italic">
    {_esc(pl.get('disclaimer',''))}</div>
</div>"""


def _decision_voi_html(d: dict) -> str:
    """The value-of-information block (EVPI and per-parameter EVPPI), or "" when no EVPI is available."""
    money = _money
    blocks = ""

    # ── Value of information ──
    v = d.get("evpi") or {}
    pop = d.get("population_evpi") or {}
    if v.get("available"):
        # EVPPI BY REGRESSION ON THE SAME DRAWS AS EVPI (L1-04, 2026-11-19): the six highest of the sampled parameters, each
        # plus or minus its bootstrap standard error, then every parameter the PSA holds fixed, by name, never as $0
        _ev = d.get("evppi") or []
        _sampled = [r for r in _ev if r.get("sampled", True)]
        _shown = _sampled[:6] + [r for r in _ev if not r.get("sampled", True)]
        rows = "".join(f"""
<tr style="border-bottom:1px solid #f5f6f8">
  <td style="padding:3px 4px">{_esc(r['parameter'])}
    <span style="color:{'#b06a00' if r.get('tier') == 'assumption' else '#9aa4b0'};
                 font-size:.85em"> [{_esc(r.get('tier',''))}]</span></td>
  <td style="text-align:right;padding:3px 4px">{(money(r['evppi_per_person'])
      + (f" &plusmn; {money(r['se'])}" if r.get('se') is not None else '')) if r.get('sampled', True)
      else _esc(r.get('status') or 'not sampled')}</td>
</tr>""" for r in _shown)
        _es = d.get("evppi_summary") or {}
        _note = (f"Each by regression on the same {_es.get('n_draws') or 0:,} draws as the figure above, plus or minus one "
                 "bootstrap standard error"
                 + (f"; the other {len(_sampled) - 6} sampled parameters score no higher" if len(_sampled) > 6 else "")
                 + ". A parameter the PSA holds fixed is not sampled, so it has no value of information here."
                 if _es.get("available") else "")
        _n_s, _n_r = v.get("n_parameters_sampled"), v.get("n_parameters_registry")
        near_zero = (v.get("evpi_per_person") or 0) < 50
        blocks += f"""
<div style="margin-top:10px"><div style="font-weight:600;color:#5b6673">
  What is it worth to stop guessing?</div>
<div style="font-size:.85em;color:#5b6673;margin:5px 0">
  Perfect information about every sampled registry parameter{f" ({_n_s} of {_n_r})" if _n_s and _n_r else ""} would be worth
  <strong>{money(v.get('evpi_per_person'))}</strong> per person
  ({money(pop.get('population_evpi'))} across
  {pop.get('population', 0):,} people over {pop.get('years', 0)} years). The
  current recommendation is wrong in
  <strong>{v.get('p_current_choice_wrong', 0):.1%}</strong> of simulations.
  {"A figure this small does not mean the model is precise — it means the "
   "uncertainty does not straddle the decision. You would act the same way "
   "either way, so resolving it changes nothing you would do."
   if near_zero else ""}</div>
{f'''<table style="width:100%;border-collapse:collapse;font-size:.85em">
  <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
    <th style="padding:4px">Value of resolving this parameter alone</th>
    <th style="text-align:right">Per person</th></tr></thead>
  <tbody>{rows}</tbody></table>
<div style="font-size:.8em;color:#8a94a3;margin-top:4px">{_esc(_note)}</div>''' if rows else ""}</div>"""
    return blocks


def _decision_breakeven_html(d: dict) -> str:
    """The breakeven block: how far each assumption can move before the answer changes, or "" when none is available."""
    blocks = ""

    # ── Breakeven ──
    be = [b for b in (d.get("breakeven") or []) if b.get("available")]
    if be:
        items = "".join(f"""
<li style="margin-bottom:4px"><strong>{_esc(b['parameter'])}</strong>
  <span style="color:{'#b06a00' if b.get('tier') == 'assumption' else '#9aa4b0'};
               font-size:.85em">[{_esc(b.get('tier',''))}]</span> &mdash;
  <span style="color:{'#b03a2e' if b.get('crosses_within_range') else '#177a54'}">
  {_esc(b.get('interpretation',''))}</span></li>""" for b in be)
        blocks += f"""
<div style="margin-top:12px"><div style="font-weight:600;color:#5b6673">
  How wrong could each assumption be before the answer changes?</div>
<ul style="font-size:.85em;color:#5b6673;margin:5px 0 0 18px">{items}</ul></div>"""
    return blocks


def _decision_frontier_html(d: dict) -> str:
    """The efficiency-frontier block: which strategy wins once dominance is applied, or "" when no frontier is available."""
    money = _money
    blocks = ""

    # ── Efficiency frontier ──
    fr = d.get("frontier") or {}
    if fr.get("available"):
        srows = "".join(f"""
<tr style="border-bottom:1px solid #f5f6f8;
           color:{'#9aa4b0' if s['status'] != 'on frontier' else '#2b3440'}">
  <td style="padding:3px 4px">{_esc(s['name'])}</td>
  <td style="text-align:right;padding:3px 4px">{money(s['cost'])}</td>
  <td style="text-align:right;padding:3px 4px">{s['qaly']:.3f}</td>
  <td style="text-align:right;padding:3px 4px">{
      money(s['icer']) + '/QALY' if s.get('icer') is not None else '&mdash;'}</td>
  <td style="padding:3px 4px;font-size:.9em">{_esc(s['status'])}</td>
</tr>""" for s in fr.get("strategies", []))
        blocks += f"""
<div style="margin-top:12px"><div style="font-weight:600;color:#5b6673">
  Which strategy, not just whether to act</div>
<table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:4px">
  <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
    <th style="padding:4px">Strategy</th><th style="text-align:right">Cost</th>
    <th style="text-align:right">QALYs</th><th style="text-align:right">ICER</th>
    <th>Status</th></tr></thead><tbody>{srows}</tbody></table>
<div style="font-size:.8em;color:#8a94a3;margin-top:4px">
  Recommended at this threshold: <strong>{_esc(fr.get('recommended',''))}</strong>.
  Costs are net of averted cost, on the same basis as the incremental-cost
  figure above. {_esc(fr.get('note',''))}
  {f"<div style='margin-top:4px;color:#b06a00'>{_esc(fr['wgs_not_estimable'])}</div>"
   if fr.get('wgs_not_estimable') else ""}</div></div>"""
    return blocks


def _decision_budget_html(d: dict) -> str:
    """The one-line pointer to the payer budget-impact analysis reported further down, or "" when none is available."""
    blocks = ""

    # ── Budget impact ──
    # Deliberately NOT rendered here. The payer budget-impact analysis with
    # its per-member-per-month figures is already reported in the HEOR
    # deliverables block below, computed by markov_model under ISPOR
    # conventions. Showing a second one here gave the reader two answers to
    # one affordability question.
    # The pointer carries no figure of its own: the page prints one budget-impact analysis, and a peak quoted here from the
    # decision layer's run disagreed with the table it pointed to (L4-04).
    bi = d.get("budget_impact") or {}
    if bi.get("available"):
        blocks += """
<div style="margin-top:12px;font-size:.85em;color:#5b6673">
  <strong>Affordability</strong> is reported separately, under the payer
  budget-impact analysis further down. Cost-effectiveness and affordability are
  different questions and the conventions differ, so they are not merged.</div>"""
    return blocks


def _decision_subgroup_html(d: dict) -> str:
    """The subgroup block (best and worst net benefit, with the equity sentence when available), or "" when no subgroups are available."""
    money = _money
    blocks = ""

    # ── Subgroups + equity ──
    sub = d.get("subgroups") or {}
    dist = d.get("distributional") or {}
    if sub.get("available"):
        best, worst = sub.get("best") or {}, sub.get("worst") or {}
        eq = ""
        if dist.get("available"):
            eq = (f" Equity: the Gini coefficient of remaining health moves "
                  f"from {dist.get('gini_before')} to {dist.get('gini_after')}, "
                  f"so the program "
                  f"<strong>{'narrows' if dist.get('reduces_inequality') else 'slightly widens'}"
                  f"</strong> the gap.")
        blocks += f"""
<div style="margin-top:12px"><div style="font-weight:600;color:#5b6673">
  Does it work the same for everyone?</div>
<div style="font-size:.85em;color:#5b6673;margin:5px 0">
  Net benefit for {_esc(sub.get('condition',''))} ranges from
  <strong>{money(best.get('inmb'))}</strong> ({_esc(str(best.get('sex','')))},
  age {best.get('age','')}) down to <strong>{money(worst.get('inmb'))}</strong>
  ({_esc(str(worst.get('sex','')))}, age {worst.get('age','')}) &mdash; a spread of
  {money(sub.get('spread'))}. {_esc(sub.get('note',''))}{eq}</div></div>"""
    return blocks


def _render_decision_layer(d: dict | None) -> str:
    """Render value of information, breakeven, frontier, budget and equity.

    These answer the questions that follow a cost-effectiveness result rather
    than restating it: what is it worth to resolve the guesswork, how far can
    an assumption move before the recommendation changes, which option wins
    once dominance is applied properly, what it does to a budget, and whether
    the benefit lands evenly.

    Stage: report rendering, the economics page. Input: `d`, the payload's
    `decision` dict (`available`, `evpi`, `population_evpi`, `evppi`, `breakeven`,
    `frontier`, `budget_impact`, `subgroups`, `distributional`), or None.
    Output: one collapsible HTML block holding each section that is available,
    in that order, or "" when `d` is empty, unavailable, or no section has content.
    """
    if not d or not d.get("available"):
        return ""

    blocks = (_decision_voi_html(d) + _decision_breakeven_html(d) + _decision_frontier_html(d)
              + _decision_budget_html(d) + _decision_subgroup_html(d))

    if not blocks:
        return ""
    return f"""
<details open class="print-open" style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  Decision analysis &mdash; what to resolve, what to choose, what it costs</summary>
{blocks}</details>"""


def _ceac_svg(curve: list, width: int = 460, height: int = 170) -> str:
    """Inline SVG cost-effectiveness acceptability curve.

    The CEAC was reported as a table of thresholds, which is exactly the shape
    a reader cannot see. The curve's job is to show at a glance where the
    decision flips, and whether it flips steeply or barely at all — a flat line
    at 100% and a line crossing 50% between two thresholds read identically in
    a table and nothing like each other here.

    Drawn as inline SVG rather than a generated image: the report is one
    self-contained HTML file with no build step and no network, and that
    constraint is the point of the project rather than an inconvenience.
    """
    pts = [(float(c["wtp"]), float(c["p_cost_effective"])) for c in curve
           if c.get("wtp") is not None and c.get("p_cost_effective") is not None]
    if len(pts) < 2:
        return ""
    pad_l, pad_r, pad_t, pad_b = 42, 10, 12, 26
    x_max = max(x for x, _ in pts) or 1.0
    iw, ih = width - pad_l - pad_r, height - pad_t - pad_b

    def sx(x: float) -> float:
        return pad_l + iw * (x / x_max)

    def sy(y: float) -> float:
        return pad_t + ih * (1.0 - max(0.0, min(1.0, y)))

    line = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in pts)
    area = f"{sx(pts[0][0]):.1f},{pad_t + ih:.1f} " + line + \
           f" {sx(pts[-1][0]):.1f},{pad_t + ih:.1f}"

    grid = ""
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        y = sy(frac)
        grid += (f'<line x1="{pad_l}" y1="{y:.1f}" x2="{width - pad_r}" '
                 f'y2="{y:.1f}" stroke="#e8ecf1" stroke-width="1"/>'
                 f'<text x="{pad_l - 6}" y="{y + 3.5:.1f}" text-anchor="end" '
                 f'font-size="9" fill="#8a94a3">{frac:.0%}</text>')
    # The 50% line is where the decision actually changes, so it is drawn as a
    # reference rather than as one more gridline.
    y50 = sy(0.5)
    grid += (f'<line x1="{pad_l}" y1="{y50:.1f}" x2="{width - pad_r}" '
             f'y2="{y50:.1f}" stroke="#c8d0da" stroke-width="1" '
             f'stroke-dasharray="3 3"/>')

    ticks = ""
    for x, _ in pts:
        if x == 0 or x == x_max or abs(x - _param_value("wtp_per_qaly")) < 1:
            lbl = "0" if x == 0 else f"${x / 1000:.0f}k"
            ticks += (f'<text x="{sx(x):.1f}" y="{height - 8}" '
                      f'text-anchor="middle" font-size="9" fill="#8a94a3">'
                      f'{lbl}</text>')

    # A marker at the conventional US threshold, when the curve covers it.
    marker = ""
    at100 = next((p for p in pts if abs(p[0] - _param_value("wtp_per_qaly")) < 1), None)
    if at100:
        marker = (f'<circle cx="{sx(at100[0]):.1f}" cy="{sy(at100[1]):.1f}" '
                  f'r="3.5" fill="#1a7f37"/>')

    return f"""
<svg viewBox="0 0 {width} {height}" width="100%" height="{height}"
     role="img" xmlns="http://www.w3.org/2000/svg"
     aria-label="Cost-effectiveness acceptability curve: probability the
     strategy is cost-effective across willingness-to-pay thresholds">
  <rect x="{pad_l}" y="{pad_t}" width="{iw}" height="{ih}" fill="#fbfcfd"/>
  {grid}
  <polygon points="{area}" fill="#1a7f37" fill-opacity="0.10"/>
  <polyline points="{line}" fill="none" stroke="#1a7f37" stroke-width="2"
            stroke-linejoin="round"/>
  {marker}{ticks}
  <text x="{pad_l}" y="{pad_t - 3}" font-size="9" fill="#8a94a3">
    probability cost-effective</text>
  <text x="{width - pad_r}" y="{height - 8}" text-anchor="end" font-size="9"
        fill="#8a94a3">willingness to pay per QALY</text>
</svg>"""


def _assumption_dominance_note(tornado: list[dict]) -> str:
    """Say plainly when judgment calls, not evidence, drive the conclusion.

    A reader can work this out from the tornado table, but only by noticing
    the tier tags and doing the arithmetic. If most of the swing comes from
    declared assumptions, that is the single most important thing to know
    about the result and it should not be left as an exercise.
    """
    if not tornado:
        return ""
    total = sum(r.get("swing", 0) for r in tornado) or 1
    assumed = sum(r.get("swing", 0) for r in tornado
                  if r.get("tier") == "assumption")
    share = 100.0 * assumed / total
    if share < 25.0:
        return ""
    top = [r["parameter"] for r in tornado[:3] if r.get("tier") == "assumption"]
    named = ", ".join(f"<code>{_esc(t)}</code>" for t in top)
    return f"""
<div style="border:1px solid #f0dcc0;background:#fffaf2;border-radius:8px;
            padding:10px 12px;margin-top:8px;font-size:.85em;color:#6b5330">
  <strong>Judgment, not evidence, is driving this result.</strong>
  {share:.0f}% of the total swing in net benefit comes from parameters with no
  published anchor{f" &mdash; chiefly {named}" if named else ""}. The
  conclusion is therefore about as reliable as those judgments are, and a
  reader who disagrees with them should expect a materially different number.
  They are stated in full under parameter provenance below.</div>"""


def _condition_rows_html(p: dict) -> str:
    """Per-condition table rows, largest net benefit first, with each risk-reduction correction."""
    money = _money

    rows = ""
    for c in sorted(p.get("conditions") or [],
                    key=lambda r: r.get("inmb", 0), reverse=True):
        # Three tiers, in the order the corrections are applied: what naive
        # addition would have claimed, what the pooled trial evidence supports,
        # and what this cohort would actually realize. Showing only the last
        # would hide two judgment calls behind one number.
        naive = c.get("naive_additive_rrr", 0)
        eff = c.get("pooled_efficacy_rrr", c.get("combined_rrr", 0))
        pooled = c.get("combined_rrr", 0)
        stacked = c.get("n_findings", 0) > 1
        steps = ([f"{naive:.0%}"] if stacked else []) + [f"{eff:.0%}"]
        corr = (f'<span style="color:#b06a00">{" &rarr; ".join(steps)} &rarr; '
                f'<strong>{pooled:.0%}</strong></span>'
                if stacked or eff > pooled else f"{pooled:.0%}")
        srcs = ", ".join(c.get("sources") or []) or "&mdash;"
        rows += f"""
<tr style="border-bottom:1px solid #f0f2f5">
  <td style="padding:5px 4px"><strong>{_esc(c.get('condition',''))}</strong>
    <div style="font-size:.78em;color:#8a94a3">{_esc(srcs)}</div></td>
  <td style="text-align:right;padding:5px 4px">{c.get('n_findings',0)}</td>
  <td style="text-align:right;padding:5px 4px">{c.get('baseline_risk',0):.1%}</td>
  <td style="text-align:right;padding:5px 4px">{corr}</td>
  <td style="text-align:right;padding:5px 4px">{c.get('adherence', 1):.0%}
    <div style="font-size:.72em;color:#8a94a3">{_esc(
      (c.get('adherence_archetype') or '').replace('adherence_', ''))}</div></td>
  <td style="text-align:right;padding:5px 4px">{money(c.get('cost_averted'))}</td>
  <td style="text-align:right;padding:5px 4px">{c.get('qaly_gained',0):.3f}</td>
  <td style="text-align:right;padding:5px 4px">{money(c.get('inmb'))}</td>
</tr>"""
    return rows


def _correction_notes_html(p: dict, dc: dict, adh: dict) -> str:
    """The double-counting banner and the adherence card, each only when it changed the figures."""
    money = _money

    # ── The correction banner — only when it actually bit ──
    corr_html = ""
    if dc.get("inflation_removed", 0) > 0:
        corr_html = f"""
<div style="border:1px solid #f0dcc0;background:#fffaf2;border-radius:10px;
            padding:12px 14px;margin:12px 0">
  <div style="font-weight:700;color:#8a5a00">Double-counting correction applied</div>
  <div style="font-size:.87em;color:#6b5330;margin-top:5px">
    Adding every finding's risk reduction separately would have claimed
    <strong>{money(dc.get('naive_cost_averted'))}</strong> of avoided cost. Several
    findings speak to the same condition &mdash; a polygenic score, a biomarker and a
    causal estimate for one trait are re-measurements of one liability, not
    independent chances to prevent three separate events. Combining them on the risk
    scale and charging each condition's cost once gives
    <strong>{money(dc.get('pooled_cost_averted'))}</strong>, removing
    <strong>{money(dc.get('inflation_removed'))}</strong>
    ({dc.get('pct_removed', 0)}%).</div>
</div>"""

    # ── Efficacy vs. effectiveness ──
    if adh.get("qaly_lost_to_non_adherence", 0) > 0:
        # Only claim the cost per QALY moves when a ratio is actually being
        # reported. In the dominance quadrants the ICER is suppressed, and a
        # card explaining why a withheld number got worse is nonsense.
        _icer_clause = (
            " That is why the cost per QALY worsens even though the "
            "intervention's own value for money barely moves."
            if (p.get("cea") or {}).get("icer") is not None else
            " Because it is spread over fewer realized QALYs, it is the part "
            "of this analysis most sensitive to how many people follow through.")
        corr_html += f"""
<div style="border:1px solid #d8e2ee;background:#f7fafd;border-radius:10px;
            padding:12px 14px;margin:12px 0">
  <div style="font-weight:700;color:#2f5d8a">Adherence: trial efficacy vs. real-world
    effectiveness</div>
  <div style="font-size:.87em;color:#425468;margin-top:5px">
    Every effect size above is measured in people who followed a protocol. Roughly half
    of people stop long-term preventive medication, and sustained behavior change fares
    worse than that. Charged against the benefit, that gap costs
    <strong>{adh.get('qaly_lost_to_non_adherence', 0):.3f} QALYs</strong> and
    <strong>{money(adh.get('value_lost_to_non_adherence'))}</strong> of avoided cost
    &mdash; <strong>{adh.get('pct_of_benefit_lost', 0)}%</strong> of the health benefit
    the trials promise. The ongoing intervention cost is discounted by the same factor,
    because someone who stops taking a statin stops paying for it; the one-off
    {money(adh.get('fixed_test_cost'))} test cost is not.{_icer_clause}</div>
  <div style="font-size:.78em;color:#7b8794;margin-top:6px">
    {_esc(adh.get('src', ''))}. Screening uptake and behavioral maintenance are
    declared assumptions, varied in the sensitivity analysis.</div>
</div>"""
    return corr_html


def _headline_cards_html(cea: dict) -> str:
    """Headline cards with cost and QALYs kept apart, the ICER and net benefit, then the verdict."""
    money = _money

    icer = cea.get("icer")
    icer_txt = (money(icer) + "/QALY" if icer is not None
                else _esc(cea.get("icer_note") or "not applicable"))
    cards = f"""
<div style="display:flex;gap:12px;flex-wrap:wrap;margin:12px 0">
  <div style="flex:1;min-width:160px;background:#f7f9fb;border:1px solid #e3e7ec;
              border-radius:10px;padding:11px 13px">
    <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                letter-spacing:.04em">Incremental cost</div>
    <div style="font-size:1.3em;font-weight:700;color:#2b3440">
      {money(cea.get('incremental_cost'))}</div>
    <div style="font-size:.76em;color:#8a94a3">healthcare sector, negative = saves money</div>
  </div>
  <div style="flex:1;min-width:160px;background:#f7f9fb;border:1px solid #e3e7ec;
              border-radius:10px;padding:11px 13px">
    <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                letter-spacing:.04em">Incremental QALYs</div>
    <div style="font-size:1.3em;font-weight:700;color:#2b3440">
      {cea.get('incremental_qaly', 0):.3f}</div>
    <div style="font-size:.76em;color:#8a94a3">health gain, not monetized here</div>
  </div>
  <div style="flex:1;min-width:160px;background:#f7f9fb;border:1px solid #e3e7ec;
              border-radius:10px;padding:11px 13px">
    <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                letter-spacing:.04em">ICER</div>
    <div style="font-size:1.3em;font-weight:700;color:#2b3440">{icer_txt}</div>
    <div style="font-size:.76em;color:#8a94a3">cost per QALY gained</div>
  </div>
  <div style="flex:1;min-width:160px;background:#f7f9fb;border:1px solid #e3e7ec;
              border-radius:10px;padding:11px 13px">
    <div style="font-size:.76em;color:#8a94a3;text-transform:uppercase;
                letter-spacing:.04em">Net monetary benefit</div>
    <div style="font-size:1.3em;font-weight:700;color:#177a54">
      {money(cea.get('inmb'))}</div>
    <div style="font-size:.76em;color:#8a94a3">at {money(cea.get('wtp'))}/QALY</div>
  </div>
</div>
<div style="font-size:.87em;color:#48545f;margin:-2px 0 8px">
  <strong>Verdict:</strong> {_esc(cea.get('verdict',''))}</div>"""
    return cards


def _structural_html(p: dict) -> str:
    """The illustrative lifetime extrapolation of the top conditions; an empty string when none ran.

    An illustration, not a check (review Q10): it answers a lifetime question with one utility decrement
    for every condition, so it is titled as what it is and its inputs are listed from the records.
    """
    money = _money

    struct = [s for s in (p.get("structural") or []) if s.get("available")]
    struct_html = ""
    if struct:
        # the producer's title (econ.voi.value_of_information.STRUCTURAL_ILLUSTRATION_TITLE)
        _title = struct[0].get("title") or "Illustrative lifetime extrapolation (not the same decision)"
        _inputs = struct[0].get("inputs") or []
        _inputs_html = "".join(f"<li>{_esc(i)}</li>" for i in _inputs)
        srows = "".join(f"""
<tr style="border-bottom:1px solid #f0f2f5">
  <td style="padding:4px">{_esc(s.get('condition',''))}</td>
  <td style="text-align:right;padding:4px">{money(s.get('incremental_cost'))}</td>
  <td style="text-align:right;padding:4px">{s.get('incremental_qaly',0):.3f}</td>
  <td style="text-align:right;padding:4px">{s.get('life_years_gained',0):.3f}</td>
  <td style="text-align:right;padding:4px">{
      money(s['icer']) + '/QALY' if s.get('icer') is not None else '&mdash;'}</td>
</tr>""" for s in struct)
        struct_html = f"""
<details class="print-open" style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  {_esc(_title)} &mdash; cohort state-transition model</summary>
<div style="font-size:.85em;color:#5b6673;margin:7px 0">
  An illustration of event timing and competing mortality over a lifetime,
  not a re-estimate of the figures above. It runs the top conditions through a
  three-state Well/Diseased/Dead cohort model against US life-table mortality,
  but on different inputs and a different horizon, so it answers a different
  question; where the two disagree, neither is confirmed or refuted. Its inputs:
  <ul style="margin:4px 0 0 18px;padding:0">{_inputs_html}</ul></div>
<table style="width:100%;border-collapse:collapse;font-size:.85em">
  <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
    <th style="padding:4px">Condition</th><th style="text-align:right">Δ cost</th>
    <th style="text-align:right">Δ QALY</th><th style="text-align:right">Δ life-years</th>
    <th style="text-align:right">ICER</th></tr></thead>
  <tbody>{srows}</tbody></table></details>"""
    return struct_html


def _uncertainty_html(p: dict) -> str:
    """The PSA interval, acceptability curve and tornado table; an empty string without a PSA."""
    money = _money

    psa = p.get("psa") or {}
    unc_html = ""
    if psa.get("available"):
        curve = p.get("ceac") or []
        curve_html = ""
        if curve:
            pts = "".join(
                f"<tr><td style='padding:3px 4px'>{money(c['wtp'])}/QALY</td>"
                f"<td style='text-align:right;padding:3px 4px'>"
                f"{c['p_cost_effective']:.0%}</td></tr>" for c in curve)
            curve_html = f"""
<div style="margin-top:8px"><div style="font-weight:600;color:#5b6673">
  Probability cost-effective, by threshold</div>
{_ceac_svg(curve)}
<details class="print-open" style="margin-top:2px"><summary style="cursor:pointer;font-size:.82em;
  color:#8a94a3">the same curve as numbers</summary>
<table style="border-collapse:collapse;font-size:.85em;margin-top:4px">{pts}</table>
</details></div>"""

        trows = "".join(f"""
<tr style="border-bottom:1px solid #f5f6f8">
  <td style="padding:3px 4px">{_esc(t['parameter'])}
    <span style="color:{'#b06a00' if t['tier'] == 'assumption' else '#9aa4b0'};
                 font-size:.85em"> [{_esc(t['tier'])}]</span></td>
  <td style="text-align:right;padding:3px 4px;color:#8a94a3">
    {t['low_value']:g} &ndash; {t['high_value']:g}</td>
  <td style="text-align:right;padding:3px 4px"><strong>{money(t['swing'])}</strong></td>
</tr>""" for t in (p.get("tornado") or []))

        unc_html = f"""
<details style="margin-top:10px" open><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  Uncertainty &mdash; {psa.get('n_iterations', 0):,} simulations over
  {psa.get('n_parameters_varied', 0)} parameters</summary>
<div style="font-size:.85em;color:#5b6673;margin:7px 0">
  Each iteration draws every parameter with a documented spread from its own
  distribution and re-runs the model. Net monetary benefit
  <strong>{money(psa.get('mean_inmb'))}</strong>
  (95% interval {money(psa.get('inmb_ci_low'))} to
  {money(psa.get('inmb_ci_high'))}); cost-effective in
  <strong>{psa.get('p_cost_effective', 0):.0%}</strong> of simulations at
  {money(psa.get('wtp'))}/QALY, cost-<em>saving</em> in
  <strong>{psa.get('p_cost_saving', 0):.0%}</strong>.</div>
<div style="font-size:.8em;color:#8a94a3;font-style:italic">
  {_esc(psa.get('note', ''))}</div>
{curve_html}
<div style="margin-top:10px"><div style="font-weight:600;color:#5b6673">
  What drives the answer &mdash; swing in net benefit across each parameter's range</div>
<table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:4px">
  <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
    <th style="padding:4px">Parameter</th><th style="text-align:right">Range</th>
    <th style="text-align:right">Swing</th></tr></thead>
  <tbody>{trows}</tbody></table>
<div style="font-size:.8em;color:#8a94a3;margin-top:5px">
  A parameter high on this list is one the conclusion depends on. Anything
  tagged <span style="color:#b06a00">[assumption]</span> is a judgment call
  carrying real weight &mdash; worth disagreeing with first.</div>
{_assumption_dominance_note(p.get("tornado") or [])}</div></details>"""
    return unc_html


def _perspective_html(p: dict) -> str:
    """Healthcare-sector versus societal perspective with each societal addition itemized."""
    money = _money

    dp = p.get("dual_perspective") or {}
    dp_html = ""
    if dp:
        adds = "".join(f"""
<tr><td style="padding:3px 4px">{_esc(a.get('item',''))}</td>
  <td style="text-align:right;padding:3px 4px">{money(a.get('value'))}</td>
  <td style="padding:3px 4px;font-size:.9em;color:#8a94a3">{_esc(a.get('basis',''))}</td></tr>"""
            for a in (dp.get("societal_additions") or []))
        dp_html = f"""
<details class="print-open" style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  Perspective &mdash; healthcare sector vs societal</summary>
<div style="font-size:.85em;color:#5b6673;margin:7px 0">
  The reference case counts healthcare-sector costs only
  (<strong>{money((dp.get('healthcare_sector') or {}).get('cost_averted'))}</strong>
  averted). The societal perspective adds
  <strong>{money(dp.get('delta'))}</strong> more, itemized below so that a reader
  who rejects any one of these valuations can subtract it rather than having to
  discard the whole figure.</div>
<table style="width:100%;border-collapse:collapse;font-size:.85em">{adds}</table></details>"""
    return dp_html


def _impact_inventory_html(p: dict) -> str:
    """The impact inventory: what each perspective counts and what it leaves out."""
    inv = p.get("impact_inventory") or []
    inv_html = ""
    if inv:
        irows = "".join(f"""
<tr style="border-bottom:1px solid #f5f6f8">
  <td style="padding:3px 4px">{_esc(r.get('sector',''))}</td>
  <td style="padding:3px 4px">{_esc(r.get('item',''))}</td>
  <td style="padding:3px 4px;color:{'#177a54' if r.get('healthcare')=='included' else '#9aa4b0'}">
    {_esc(r.get('healthcare',''))}</td>
  <td style="padding:3px 4px;color:{'#177a54' if r.get('societal')=='included' else '#9aa4b0'}">
    {_esc(r.get('societal',''))}</td>
  <td style="padding:3px 4px;font-size:.9em;color:#8a94a3">{_esc(r.get('note',''))}</td>
</tr>""" for r in inv)
        inv_html = f"""
<details class="print-open" style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  Impact inventory &mdash; what is counted and what is not</summary>
<table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:6px">
  <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
    <th style="padding:4px">Sector</th><th>Item</th><th>Healthcare</th>
    <th>Societal</th><th>Note</th></tr></thead>
  <tbody>{irows}</tbody></table></details>"""
    return inv_html


def _validation_html(p: dict) -> str:
    """The model-validation checks and how many pass; an empty string when there are none."""
    checks = p.get("validation") or []
    val_html = ""
    if checks:
        n_pass = sum(1 for c in checks if c.get("pass"))
        crows = "".join(f"""
<tr style="border-bottom:1px solid #f5f6f8">
  <td style="padding:4px;color:{'#177a54' if c.get('pass') else '#b03a2e'};
             font-weight:700;white-space:nowrap">{'PASS' if c.get('pass') else 'FAIL'}</td>
  <td style="padding:4px">{_esc(c.get('check',''))}
    <div style="font-size:.85em;color:#8a94a3">{_esc(c.get('detail',''))}</div></td>
</tr>""" for c in checks)
        val_html = f"""
<details class="print-open" style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  Model validation &mdash; {n_pass}/{len(checks)} checks pass</summary>
<div style="font-size:.85em;color:#5b6673;margin:7px 0">
  Internal consistency checks plus one external cross-validation against
  published statin cost-effectiveness analyses. A model that has never been
  asked whether it obeys its own constraints is not validated by having a lot
  of methods in it.</div>
<table style="width:100%;border-collapse:collapse;font-size:.87em">{crows}</table></details>"""
    return val_html


def _provenance_html(p: dict, prov: dict) -> str:
    """Parameter provenance, the unverified-source queue, declared assumptions and references."""
    assums = "".join(f"""
<li style="margin-bottom:5px"><strong>{_esc(a.get('key',''))}</strong> =
  {_esc(str(a.get('value','')))} {_esc(a.get('units',''))}<br>
  <span style="color:#8a94a3">{_esc(a.get('note',''))}</span></li>"""
        for a in (p.get("declared_assumptions") or []))
    refs = "".join(f"""
<li style="margin-bottom:4px">{_esc(r.get('source',''))}
  <span style="color:#8a94a3">{_esc(r.get('citation',''))}</span>
  <span style="color:#b0b7c0;font-size:.9em"> &mdash; {_esc(r.get('params',''))}</span></li>"""
        for r in (p.get("references") or []))
    prov_html = f"""
<details class="print-open" style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">
  Parameter provenance &mdash; {prov.get('n_parameters', 0)} registered parameters,
  {prov.get('pct_sourced', 0)}% cited</summary>
<div style="font-size:.85em;color:#5b6673;margin:7px 0">
  Of the {prov.get('n_parameters', 0)} <em>registered</em> parameters &mdash; method
  conventions, cost-of-illness anchors, effect sizes and utilities &mdash;
  <strong>{prov.get('n_published', 0)}</strong> are read directly from a cited
  source, <strong>{prov.get('n_derived', 0)}</strong> are derived from one by a
  stated arithmetic step, and <strong>{prov.get('n_assumption', 0)}</strong> are
  judgment calls with no published anchor. The last group is listed in full
  rather than blended in with the others &mdash; they are the parts of this model
  most worth arguing with.</div>
<div style="border:1px solid #dfe7f0;background:#f7fafd;border-radius:8px;
            padding:10px 12px;margin:8px 0;font-size:.85em;color:#3f5266">
  <strong>Whole-model provenance.</strong> The percentage above describes the
  registry only. Counting the
  <strong>{prov.get('n_unregistered', 0)}</strong> per-finding figures in the
  curated module tables as well &mdash; cost, outcome value, prevalence and QALY
  fields &mdash; gives {prov.get('n_total_known', 0)} parameters in total, of which
  <strong>{prov.get('model_pct_resolvable', 0)}%</strong> carry a source you can
  follow directly (a PMID, a DOI or the payment file) and
  <strong>{prov.get('model_pct_attributed_or_better', 0)}%</strong> carry at least a
  named literature attribution.
  <strong>{prov.get('model_pct_unsourced', 0)}%</strong> rest on judgment alone: the
  {prov.get('n_assumption', 0)} declared assumptions listed below and
  {prov.get('n_curated_missing', 0)} figures in the curated drug and gene tables that no
  cited source prints, counted field by field.
  <div style="margin-top:6px">The remaining gap is
  <strong>{prov.get('n_curated_attributed', 0)}</strong> figures whose source is
  named but whose identifier has not been verified, across
  {prov.get('n_unresolved_sources', 0)} distinct sources. Most are real citations whose
  identifier has not been verified yet &mdash; named sources, not invented numbers. A few
  are worse than unverified: the entry names a source that cannot support the figure
  attached to it, such as a narrative review cited for an effect size or a guideline cited
  for a gene it does not cover. Those begin with their own defect label in the list below
  and are excluded from the resolvable count.</div></div>
<details class="print-open" style="margin-top:6px"><summary style="cursor:pointer;color:#8a94a3;
    font-size:.84em">Unverified sources, largest first &mdash; the work queue</summary>
<ul style="font-size:.82em;color:#6a7683;margin:5px 0 0 18px">{
  "".join(f"<li>{_esc(u.get('source',''))} "
          f"<span style='color:#b0b7c0'>&mdash; {u.get('n_params',0)} figures</span></li>"
          for u in (prov.get('unresolved_sources') or []))
}</ul></details>
<div style="font-weight:600;color:#5b6673;margin-top:8px">Declared assumptions</div>
<ul style="font-size:.85em;color:#5b6673;margin:5px 0 0 18px">{assums}</ul>
<div style="font-weight:600;color:#5b6673;margin-top:10px">References</div>
<ul style="font-size:.82em;color:#5b6673;margin:5px 0 0 18px">{refs}</ul></details>"""
    return prov_html


def _cheers_html(p: dict) -> str:
    """Where the CHEERS 2022 checklist is: one checklist, answered from the payload in the HEOR technical dossier (A4, 2026-11-22).

    The engine's free-text list rendered here contradicted the page it sat on ("no subgroup analysis" beside the subgroup
    block) and the dossier's own map; this section no longer carries a second copy."""
    if not p:
        return ""
    return ('<p style="margin-top:10px;font-size:.85em;color:#5b6673">The CHEERS 2022 reporting checklist for these results is '
            'answered item by item, from this report\'s payload, in the HEOR technical dossier.</p>')


def _render_pooled_economics(p: dict | None) -> str:
    """Render the pooled cost-effectiveness result.

    Four things this has to communicate that the old output did not: that
    findings bearing on one condition were combined rather than summed, that
    costs and quality-adjusted life-years are different objects reported
    separately, that the perspective is a choice with itemized consequences,
    and that a stated share of the model rests on judgment rather than
    literature.

    Stage: report rendering (layer L3), reached from `build_voi_html` on the value-of-information
    page. Input: `p`, the stage-18 value-of-information result's `pooled_economics` payload, or
    None. Output: the section's HTML, or an empty string when `p` is missing or not available.
    Each part is built by a helper above; this function reads the shared sub-dicts once, builds
    the parts and joins them in page order.
    """
    if not p or not p.get("available"):
        return ""

    cea = p.get("cea") or {}
    dc = p.get("risk_scale_composition") or {}
    adh = p.get("adherence") or {}
    prov = p.get("provenance") or {}

    rows = _condition_rows_html(p)
    corr_html = _correction_notes_html(p, dc, adh)
    cards = _headline_cards_html(cea)
    struct_html = _structural_html(p)
    unc_html = _uncertainty_html(p)

    dec_html = _render_decision_layer(p.get("decision") or {})
    plain_html = _render_plain_summary(p.get("plain") or {})
    wgs_html = _render_wgs_decision(p.get("wgs_decision") or {})

    dp_html = _perspective_html(p)
    inv_html = _impact_inventory_html(p)
    val_html = _validation_html(p)
    prov_html = _provenance_html(p, prov)
    cheers_html = _cheers_html(p)

    return f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #177a54;border-radius:10px;
            padding:14px 16px;margin:16px 0;background:#fbfcfe">
  <div style="display:flex;justify-content:space-between;align-items:baseline;
              gap:12px;flex-wrap:wrap">
    <div style="font-weight:700;color:#177a54">Pooled cost-effectiveness analysis</div>
    <div style="font-size:.72em;color:#8a94a3;border:1px solid #dfe4ea;border-radius:20px;
                padding:2px 9px;white-space:nowrap">costs and QALYs reported separately</div>
  </div>
  {plain_html}
  <div style="font-size:.87em;color:#48545f;margin-top:6px">
    Findings are grouped by the condition they bear on, combined on the risk
    scale rather than added, and each condition is charged its cost of illness
    once.</div>
  <div style="font-size:.83em;color:#6a7683;margin-top:6px;padding:8px 10px;
              background:#f4f7fa;border-radius:8px">
    <strong>Which number is the answer?</strong> This one. The report shows three
    totals because they answer three questions: this pooled analysis is the
    <em>reference case</em> &mdash; what acting on the findings costs and gains.
    The <em>value-of-information</em> figure above it prices something different:
    what it was worth knowing any of this, which is why it is smaller and why
    resolving one uncertain parameter can move it. The
    <em>personal economic-impact</em> page itemizes the same findings
    line-by-line for readability; its total runs higher because per-finding
    figures come from the curated module tables, which are not yet on the
    provenance registry.</div>
  {corr_html}
  {cards}
  <table style="width:100%;border-collapse:collapse;font-size:.88em;margin-top:4px">
    <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
      <th style="padding:5px 4px">Condition</th>
      <th style="text-align:right">Findings</th>
      <th style="text-align:right">Baseline risk</th>
      <th style="text-align:right">Risk reduction</th>
      <th style="text-align:right">Adherence</th>
      <th style="text-align:right">Cost averted</th>
      <th style="text-align:right">QALYs</th>
      <th style="text-align:right">NMB</th></tr></thead>
    <tbody>{rows}</tbody>
  </table>
  {wgs_html}{unc_html}{dec_html}{struct_html}{dp_html}{inv_html}{val_html}{prov_html}{cheers_html}
</div>"""
