# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value-of-information page: personalized and pooled sections.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from core import provenance_labels as _pl
from econ.parameters.params import value as _param_value
from report.components.html import (
    _esc,
    _th,
)
from report.components.provenance_label import label_html as _label_html
from report.components.shared import (
    _ILLUSTRATIVE_ATTR,
)
from report.pages.economics.pooled import (
    _render_pooled_economics,
)

if TYPE_CHECKING:
    from econ.contracts import VoiResult


def _build_personalized_voi_html(p: dict | None) -> str:
    """Individually-relevant HEOR panels for this genome: a personal cost-
    effectiveness frontier + CEAC, the genome as an appreciating data asset, and the
    person's percentile in the population value distribution. Market-level analyses
    are deliberately excluded — they belong in the separate business report."""
    if not p or not p.get("available"):
        return ""

    def _dm(v):
        try:
            return f"${round(float(v)):,}"
        except (TypeError, ValueError, OverflowError):
            return "—"

    fr = p.get("frontier") or {}
    ceac = p.get("ceac") or {}
    ltv = p.get("ltv") or {}
    frows = "".join(
        f"<tr><td>{_esc(o['name'])}</td>"
        f"<td style='text-align:right'>${o['cost']:.0f}</td>"
        f"<td style='text-align:right'>{o['qaly']:.3f}</td>"
        f"<td style='text-align:right'>{(_dm(o['icer_vs_previous']) + '/QALY') if o.get('icer_vs_previous') else '—'}</td>"
        f"<td>{_esc(o.get('status',''))}</td></tr>"
        for o in (fr.get("frontier") or []))
    ruled = ", ".join(fr.get("ruled_out") or []) or "none"
    winner = fr.get("recommended_strategy", "—")
    # Report the CONFIDENCE IN THE RECOMMENDED strategy (from the CEAC at $100k), so
    # the probabilistic panel is consistent with the point-estimate recommendation.
    _at100 = next((r for r in (ceac.get("ceac") or []) if r.get("wtp") == _param_value("wtp_per_qaly")), None)
    prob = (_at100 or {}).get("p_optimal", {}).get(winner)
    pct = p.get("population_percentile")
    return f"""
<div style="margin-top:14px;border:1px solid #cfe0d6;background:#f4faf6;border-radius:10px;padding:14px 16px">
  <div style="font-weight:700;color:#22683f;font-size:1.02em">For your genome specifically</div>
  <div style="font-size:.86em;color:#48545f;margin:4px 0 10px">{_esc(p.get('plain_english',''))}</div>
  <div style="display:flex;gap:14px;flex-wrap:wrap">
    <div style="flex:2;min-width:300px">
      <div style="font-weight:600;color:#5b6673;font-size:.9em;margin-bottom:4px">
        Your efficient testing choice (cost-effectiveness frontier)</div>
      <table style="width:100%;border-collapse:collapse;font-size:.84em">
        <thead><tr style="text-align:left;color:#8a94a3">
          <th>Option</th><th style="text-align:right">Cost</th>
          <th style="text-align:right">QALYs</th><th style="text-align:right">ICER</th>
          <th>Status</th></tr></thead>
        <tbody>{frows}</tbody></table>
      <div style="font-size:.8em;color:#9aa4b0;margin-top:4px">
        Ruled out as inefficient for you: {_esc(ruled)}.</div>
    </div>
    <div style="flex:1;min-width:180px">
      <div style="background:#fff;border:1px solid #e3e7ec;border-radius:8px;padding:10px 12px;margin-bottom:8px">
        <div style="font-size:1.3em;font-weight:700;color:#22683f">{_esc(winner)}</div>
        <div style="font-size:.78em;color:#8a94a3">efficient choice{f" · optimal in {prob:.0%} of simulations" if prob is not None else ""}</div>
      </div>
      <div style="background:#fff;border:1px solid #e3e7ec;border-radius:8px;padding:10px 12px;margin-bottom:8px">
        <div style="font-size:1.3em;font-weight:700;color:#22683f">{pct}<span style="font-size:.5em">{_th(pct)}</span></div>
        <div style="font-size:.78em;color:#8a94a3">percentile of population value</div>
      </div>
      <div style="background:#fff;border:1px solid #e3e7ec;border-radius:8px;padding:10px 12px">
        <div style="font-size:1.3em;font-weight:700;color:#22683f">+{(ltv.get('appreciation_premium') or 0):.0%}</div>
        <div style="font-size:.78em;color:#8a94a3">appreciation over {ltv.get('years', 10)}y (free re-analysis)</div>
      </div>
    </div>
  </div>
  <div style="font-size:.76em;color:#b0868a;margin-top:8px">{_esc(p.get('caveat',''))}</div>
</div>"""

def _personalized_block_html(p: dict | None, shown: bool) -> str:
    """The personalized panels, or the reason there are none. A block that vanished with no word was the hidden value (HV-14); the headline
    already states the inability where nothing is priced, so nothing is added there."""
    if not shown:
        return ""
    if p and p.get("available"):
        return _build_personalized_voi_html(p)
    why = (p or {}).get("reason") or "the model built no personal frontier for this genome"
    return f'<div class="anc-caveat" style="margin:10px 0">Personalized value of information: not computed ({_esc(why)}).</div>'


def build_voi_html(voi: VoiResult | None) -> str:
    """Value-of-Information health-economics section: the discipline-grade headline
    answering 'what is knowing your genome worth?'. Every number is illustrative +
    probabilistic; market PRICE is shown separately from health-economic VALUE.

    Stage: report rendering (layer L3), reached from the main report assembly. Input: the stage-18
    `voi_result` (`VoiResult`), or None. Output: the section's HTML, an empty string for None, or a
    short not-available section when nothing was modeled. Each panel is built by a helper below;
    this function computes the canonical value state once and joins the panels in page order."""
    from report import econ_anchor as _ea
    if not voi:
        return ""
    if not voi.get("available"):
        return f"""
<section class="clinvar-section" id="value-of-information">
<h2>Value of Information (health economics) <span class="pro-pill">VOI</span></h2>
<div class="anc-caveat">{_esc(voi.get('reason', 'not available'))}</div>
</section>"""

    # THE CANONICAL STATE, NOT THE RAW MEAN. Formatted from `voi_expost_mean`
    # this section led with "expected value of your genome -$599 (95% CI
    # -$599 - -$599)" for a genome with nothing priced. Every figure that
    # restates the value of information waits on `established`.
    from econ.qualification.qualified_surface import UNQUALIFIED_VOI
    from econ.qualification.qualified_surface import voi_state as _voi_state
    _vs = _voi_state(voi)
    _voi_ok = _vs["established"]
    # SHOWN, MARKED, NOT HIDDEN (project, 2026-11-29; the inventory's HV-14). A value of information that is priced but not evidence-qualified
    # is a model output, so its figures print under one caveat line that carries the provenance label and the state's reason. What stays
    # unprinted is the case with nothing to value (nothing priced, no model): that is an inability, said in words.
    _voi_shown = _voi_ok or _vs["reason"] == UNQUALIFIED_VOI
    mean = voi.get("voi_expost_mean", voi.get("voi_expost_point", 0))
    lo, hi = voi.get("voi_ci_low", 0), voi.get("voi_ci_high", 0)
    _vs_shown = _vs if _voi_ok else dict(_vs, value=mean, ci=((float(lo), float(hi)) if isinstance(lo, int | float) and isinstance(hi, int | float) and lo < hi else None))
    marginal = voi.get("marginal_chip_to_wgs", 0)
    p_ce = voi.get("prob_cost_effective", 0)
    var_95, cvar_95 = voi.get("var_95"), voi.get("cvar_95")

    rows = _nmb_rows_html(voi)

    ceac_svg = _ceac_svg_html(voi, _voi_shown)

    # ROH -> carrier-panel prior: the tier's recommendation and, since decision D-036, the labeled hypothetical value of
    # the panel decision it informs. Kept apart from the valued findings: the value is in no total. When ROH was not
    # assessed there is no tier and no F_ROH to print, only the population-expected value.
    cp = voi.get("carrier_panel_prior") or {}
    panel_html = roh_value_card(cp)

    pooled_html = _render_pooled_economics(voi.get("pooled_economics") or {})

    methods = "".join(f"<li><span{_ea.INPUT}>{_esc(m)}</span></li>"
                      for m in (voi.get("methods") or []))

    extended = _extended_framings_html(voi, _voi_shown)

    _decision_block = _decision_block_html(voi)
    _candidate_block = _candidate_block_html(voi)
    _voi_headline = _voi_headline_html(_vs_shown, _voi_ok, _voi_shown, p_ce, marginal, var_95, cvar_95)

    return f"""
<section class="clinvar-section" id="value-of-information">
<h2>Value of Information — Health Economics <span class="pro-pill">VOI</span></h2>
<p class="anc-intro">
The return-on-health question, in the author's discipline: <strong>what is knowing
your genome worth, in expectation?</strong> A decision-analytic model over every
actionable finding — discounted net monetary benefit, cost-of-illness averted, and
pharmacogenomic averted-adverse-reactions — with a Monte-Carlo sensitivity analysis.
</p>
{_voi_headline}
<table style="width:100%;border-collapse:collapse;font-size:.9em;margin-top:6px">
  <thead><tr style="text-align:left;color:#5b6673;border-bottom:1px solid #e3e7ec">
    <th>Finding</th><th style="text-align:right">ΔQALY</th><th style="text-align:right">Cost averted</th>
    <th style="text-align:right">Net monetary benefit</th><th>Conf.</th></tr></thead>
  <tbody>{rows}</tbody>
</table>
{ceac_svg}
{pooled_html}
{panel_html}
{_personalized_block_html(voi.get("personalized"), _voi_shown)}
{extended}
<p style="font-size:.86em;color:#5b6673;margin-top:10px">A market price is not a value. What these tests cost to buy is compared in the
commercial cost section, apart from every value on this page.</p>
{_decision_block}{_candidate_block}
<details style="margin-top:10px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">Methods &amp; assumptions</summary>
<ul style="font-size:.85em;color:#5b6673;margin:6px 0 0 18px">{methods}</ul></details>
<div class="anc-caveat" style="margin-top:12px">{_esc(voi.get('disclaimer',''))}</div>
</section>
"""


def _m(v):
    """Whole dollars, with the minus sign ahead of the dollar sign."""
    return f"-${abs(v):,.0f}" if v < 0 else f"${v:,.0f}"


def _nmb_rows_html(voi: VoiResult) -> str:
    """The net-monetary-benefit table rows, top 8 findings."""
    # NMB table (top 8 by NMB).
    rows = ""
    for r in (voi.get("nmb_rows") or [])[:8]:
        tag = ("<span style='color:#8a5cf6;font-size:.8em'> · WGS-only</span>"
               if r.get("wgs_only") else "")
        if r.get("econ_inert"):
            # A refused row's 0 is a withheld value, not a modeled one.
            rows += (f"<tr><td>{_esc(r['label'])}{tag}</td>"
                     "<td style='text-align:right'>&mdash;</td>"
                     "<td style='text-align:right'>&mdash;</td>"
                     "<td style='text-align:right;color:#8a94a3'>not valued "
                     "<span style='font-size:.8em;font-weight:700;letter-spacing:.04em'>"
                     "REFUSED</span>"
                     + (f"<div data-econ-illustrative=\"method\" style='font-size:.8em;color:#5b4a0a'>HYPOTHETICAL: "
                        f"GenomeLens projected {_m(r['hypothetical']['nmb'])}, based on assumptions</div>"
                        if (r.get("hypothetical") or {}).get("nmb") is not None else "")
                     + "</td>"
                     f"<td style='color:#8a94a3;font-size:.85em'>"
                     f"{_esc(r['confidence'])}</td></tr>")
            continue
        color = "#2a9d8f" if r["nmb"] >= 0 else "#b3261e"
        rows += (f"<tr><td>{_esc(r['label'])}{tag}</td>"
                 f"<td style='text-align:right'>{r['dqaly']:.2f}</td>"
                 f"<td style='text-align:right'>{_m(r['dcost_averted'])}</td>"
                 f"<td style='text-align:right;color:{color};font-weight:700'>{_m(r['nmb'])}</td>"
                 f"<td style='color:#8a94a3;font-size:.85em'>{_esc(r['confidence'])}</td></tr>")
    return rows


def _ceac_svg_html(voi: VoiResult, _voi_ok: bool) -> str:
    """The acceptability-curve SVG, shown only once the value of information is established."""
    # CEAC inline SVG -- the probability that the value of information is
    # positive, so it is a statement about that value and waits on it too.
    ceac = (voi.get("ceac") or []) if _voi_ok else []
    ceac_svg = ""
    if ceac:
        W, H, PL, PB = 520, 170, 44, 26
        pts = []
        _xmax = max(c["lam"] for c in ceac) or 2 * _param_value("wtp_per_qaly")
        _wtp_base = voi.get("wtp_base", _param_value("wtp_per_qaly"))
        for c in ceac:
            x = PL + (c["lam"] / _xmax) * (W - PL - 10)
            y = (H - PB) - c["prob"] * (H - PB - 10)
            pts.append(f"{x:.1f},{y:.1f}")
        base_x = PL + (_wtp_base / _xmax) * (W - PL - 10)
        ceac_svg = f"""
<svg viewBox="0 0 {W} {H}" style="width:100%;max-width:540px;margin:8px 0">
  <line x1="{PL}" y1="{H-PB}" x2="{W-6}" y2="{H-PB}" stroke="#c8d0d8"/>
  <line x1="{PL}" y1="10" x2="{PL}" y2="{H-PB}" stroke="#c8d0d8"/>
  <line x1="{base_x:.0f}" y1="10" x2="{base_x:.0f}" y2="{H-PB}" stroke="#d29922" stroke-dasharray="4 3"/>
  <polyline points="{' '.join(pts)}" fill="none" stroke="#2a6df4" stroke-width="2.5"/>
  <text x="{PL}" y="{H-8}" font-size="10" fill="#8a94a3">$0</text>
  <text x="{W-60}" y="{H-8}" font-size="10" fill="#8a94a3">${_xmax / 1000:,.0f}k/QALY</text>
  <text x="{PL-6}" y="16" font-size="10" fill="#8a94a3" text-anchor="end">1.0</text>
  <text x="{base_x:.0f}" y="8" font-size="9" fill="#d29922" text-anchor="middle">λ=${_wtp_base / 1000:,.0f}k</text>
</svg>
<div style="font-size:.8em;color:#8a94a3">Cost-effectiveness acceptability curve — P(net benefit &gt; 0) vs willingness-to-pay.</div>"""
    return ceac_svg


def _extended_framings_html(voi: VoiResult, _voi_ok: bool) -> str:
    """The extended economic framings panel, built only when one of its three anchor analyses is available."""
    # ── Extended economic framings: health capital, real options, risk-adjusted ──
    hc = voi.get("health_capital") or {}
    ro = voi.get("real_option") or {}
    ra = voi.get("risk_adjusted") or {}
    extended = ""
    if hc.get("available") or ro.get("available") or ra.get("available"):
        blocks = ""
        blocks += _capital_option_risk_blocks(hc, ro, ra, _voi_ok)
        blocks += _evpi_block(voi)
        blocks += _utility_block(voi, _voi_ok)
        blocks += _genomic_corrections_block(voi)
        blocks += _penetrance_evppi_behavioral_blocks(voi, _voi_ok)
        blocks += _longevity_markov_blocks(voi)
        blocks += _budget_welfare_blocks(voi, _voi_ok)
        ie_block = _information_economics_block(voi, _voi_ok)
        extended = f"""
<h3 style="margin:16px 0 6px;color:#5b6673">Extended economic framings</h3>
<div style="display:flex;gap:14px;flex-wrap:wrap">{blocks}</div>{ie_block}"""
    return extended


def _capital_option_risk_blocks(hc: dict, ro: dict, ra: dict, _voi_ok: bool) -> str:
    """Health-capital, real-option timing and risk-adjusted cards."""
    blocks = ""
    if hc.get("available"):
        defer = hc.get("years_floor_deferred")
        blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Health capital (Grossman 1972)</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Health is a stock that depreciates faster with age — δ rises from
    <strong>{hc.get('delta_at_age')}</strong> to <strong>{hc.get('delta_at_end')}</strong>/yr over the horizon.
    Information doesn't add health directly; it makes health <em>investment</em> more efficient, so its
    value compounds over the years you have left.</div>
  <div style="font-size:.86em;color:#177a54;margin-top:6px">
    Modeled gain: <strong>{hc.get('pv_health_capital_gain')}</strong> discounted health-capital-years
    {f"· morbidity threshold deferred ≈ <strong>{defer} yr</strong>" if defer else ""}</div>
</div>"""
    if ro.get("available") and _voi_ok:
        ov = ro.get("option_value_of_waiting", 0)
        blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Optimal timing (real options)</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Sequencing is irreversible, prices fall (~{ro.get('assumed_cost_decline',0):.0%}/yr) and interpretation
    improves (~{ro.get('assumed_knowledge_growth',0):.0%}/yr) — but the data is a permanent asset you can
    re-analyze free, so waiting only forfeits protection.</div>
  <div style="font-size:.86em;color:#177a54;margin-top:6px">
    Option value of waiting: <strong>{_m(ov)}</strong> → {_esc(ro.get('recommendation',''))}</div>
</div>"""
    if ra.get("available") and _voi_ok:
        blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Risk-adjusted view</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Return multiple <strong>{ra.get('roi_multiple')}×</strong> the test cost ·
    reward-to-variability <strong>{ra.get('reward_to_variability')}</strong> ·
    certainty equivalent <strong>{_m(ra.get('certainty_equivalent', 0))}</strong>
    (γ = {ra.get('risk_aversion_gamma')}).</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(ra.get('note',''))}</div>
</div>"""
    return blocks


def _evpi_block(voi: VoiResult) -> str:
    """The expected-value-of-perfect-information card, or its withheld-estimate note."""
    blocks = ""
    ev = voi.get("evpi") or {}
    if ev.get("available"):
        # AVAILABLE IS NOT THE SAME AS ESTIMATED. `analyze_evpi` returns
        # `available: True` with `evpi: None` when the licensed interval
        # shapes disagree at reporting precision -- the figure is
        # set-identified rather than point-estimated, and it withholds
        # the point deliberately. `.get('evpi', 0)` does not catch that:
        # the key is present and its value is None, so the default never
        # fires and the whole report used to die formatting None. Show
        # the producer's own stated reason instead of a number it
        # refused to give, and never substitute $0 for it.
        if ev.get("evpi") is None:
            _why = str(ev.get("evpi_withheld_because")
                       or "the estimate is not identified at reporting "
                          "precision")
            # NOT `_shorten`: that helper is local to `_decision_block_html`
            # and is not in scope here.
            if len(_why) > 240:
                _why = _why[:240].rsplit(" ", 1)[0] + "\u2026"
            blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Expected Value of Perfect Information</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    <strong>Not reported as a point estimate.</strong> {_esc(_why)}</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">A ceiling that cannot be
    pinned down at this precision is withheld rather than rounded into one.</div>
</div>"""
        else:
            blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Expected Value of Perfect Information</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    {("The ceiling on what <em>any</em> further research could be worth: "
      f"<strong>{_m(ev.get('evpi'))}</strong>. Current information already captures "
      f"<strong>{(ev.get('share_of_information_captured') or 0) * 100:.1f}%</strong> of the "
      "achievable benefit.") if float(ev.get('evpi') or 0) else
     ("Further research on these findings could change no priced decision here: "
      "nothing in the pooled analysis is uncertain enough to be worth resolving.")}</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(ev.get('interpretation',''))}</div>
</div>"""
    return blocks


def _utility_block(voi: VoiResult, _voi_ok: bool) -> str:
    """The Arrow-Pratt certainty-equivalent card."""
    blocks = ""
    ut = voi.get("utility") or {}
    if ut.get("available") and ut.get("by_gamma") and _voi_ok:
        gam_rows = " · ".join(
            f"γ={g['gamma']:.0f}: {_m(g['certainty_equivalent'])}"
            for g in ut["by_gamma"])
        blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Risk preferences (Arrow–Pratt)</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    A risk-averse person values variance reduction above the expected value. Certainty
    equivalents — {gam_rows}.</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">Health information is a
    variance-reducing asset; that is why insurance markets exist (Arrow 1963).</div>
</div>"""
    return blocks


def _genomic_corrections_block(voi: VoiResult) -> str:
    """The before-and-after table of statistical corrections applied to the genetics."""
    from report import econ_anchor as _ea
    blocks = ""
    gc = voi.get("genomic_corrections") or {}
    if gc.get("available"):
        # BEFORE -> AFTER per correction, not one descending column. The
        # three steps measure different quantities: the liability-threshold
        # row is the absolute risk of a 90th-percentile carrier, the
        # portability row rescales that same risk, and the competing-
        # mortality row corrects a lifetime penetrance. Stacking their final
        # values implied a single sequence that got smaller each time, and
        # the third value is LARGER than the second because it is not the
        # same number continued. Each correction is now shown against the
        # figure it replaced, which is how the rest of this report reports
        # corrections.
        _lt = gc.get("liability_threshold") or {}
        _po = gc.get("portability") or {}
        _ag = gc.get("age_dependent") or {}

        def _pct(v):
            try:
                return f"{float(v):.1%}"
            except (TypeError, ValueError):
                return "&mdash;"

        _rows = [
            ("Relative risk &rarr; absolute risk<br>"
             "<span style='color:#8a94a3'>Falconer liability threshold</span>",
             f"RR {_lt.get('relative_risk', '&mdash;')}&times;",
             _pct(_lt.get("absolute_risk")),
             "A relative risk with no base rate reads as alarming; the "
             "absolute risk is usually far smaller."),
            # A European-ancestry sample against a European-calibrated
            # score is a no-op, and saying "only 100% of the variance
            # transfers, so the risk is attenuated" over an unchanged pair
            # is nonsense. State that no adjustment was needed instead.
            ("European-calibrated &rarr; ancestry-adjusted<br>"
             f"<span style='color:#8a94a3'>portability, "
             f"{_esc(str(_po.get('ancestry', '')))}</span>",
             _pct(_po.get("risk_if_european_calibrated")),
             _pct(_po.get("risk_ancestry_adjusted")),
             ("No adjustment: the score is calibrated in this ancestry, so "
              "its full predictive variance transfers. This correction bites "
              "for non-European ancestries, where much of it does not."
              if float(_po.get("r2_retained_fraction") or 0) >= 0.999 else
              f"Only {_pct(_po.get('r2_retained_fraction'))} of the score's "
              f"variance transfers, so the risk it implies is attenuated.")),
            ("Naive survival &rarr; competing-risk<br>"
             "<span style='color:#8a94a3'>cumulative incidence</span>",
             _pct(_ag.get("naive_km_risk")),
             _pct(_ag.get("remaining_lifetime_risk")),
             "Ignoring the chance of dying of something else inflates a "
             "lifetime risk, and every dollar figure downstream of it."),
        ]
        _tbl = "".join(
            f'<tr style="border-bottom:1px solid #eef2f6">'
            f'<td style="padding:5px 4px">{lbl}</td>'
            f'<td style="text-align:right;padding:5px 4px;color:#8a94a3;'
            f'text-decoration:line-through">{before}</td>'
            f'<td style="text-align:right;padding:5px 4px;font-weight:700">'
            f'{after}</td>'
            f'<td style="padding:5px 8px;font-size:.92em;color:#5b6673">'
            f'{why}</td></tr>'
            for lbl, before, after, why in _rows)
        _inp = gc.get("inputs") or {}
        blocks += f"""
<div{_ea.ILLUSTRATIVE} style="flex:1 1 100%;background:#f7fafd;border:1px solid #d8e2ee;
     border-radius:10px;padding:12px 14px">
  <div style="font-size:.78em;font-weight:700;color:#7b8794">ILLUSTRATION: the
    corrections on illustrative inputs, not this genome's values; in no total.</div>
  <div style="font-weight:700;color:#2f5d8a">Statistical corrections applied to the
    genetics, before any economics</div>
  <div style="font-size:.85em;color:#425468;margin-top:4px">
    Three independent corrections, each shown against the figure it replaced.
    All three move risk <em>down</em>, which is why they matter: an inflated
    risk estimate inflates every dollar figure derived from it.</div>
  <table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:8px">
    <thead><tr style="text-align:left;color:#8a94a3;font-size:.92em">
      <th style="padding:3px 4px">Correction</th>
      <th style="text-align:right">Before</th>
      <th style="text-align:right">After</th>
      <th style="padding:3px 8px">Why</th></tr></thead>
    <tbody>{_tbl}</tbody>
  </table>
  <div style="font-size:.78em;color:#7b8794;margin-top:6px">
    {_esc(_inp.get("note", ""))}</div>
</div>"""
    return blocks


def _penetrance_evppi_behavioral_blocks(voi: VoiResult, _voi_ok: bool) -> str:
    """Penetrance-correction, EVPPI and behavioral cards."""
    blocks = ""
    pc = voi.get("penetrance_correction") or {}
    if pc.get("available"):
        blocks += f"""
<div style="flex:1;min-width:250px;background:#fdf9f3;border:1px solid #f0e2cf;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Penetrance used, and its basis ({_esc(pc.get('gene', ''))})</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Literature figure <strong>{pc.get('prior_literature_penetrance')}</strong> →
    used <strong>{pc.get('posterior_penetrance')}</strong>
    (×{pc.get('shrinkage_factor')}), <em>{_esc(pc.get('ascertainment_basis', ''))}</em>
    — {_esc(pc.get('src', ''))}.</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(pc.get('note',''))}</div>
</div>"""
    ep = voi.get("evppi") or {}
    if ep.get("available"):
        top_rows = " · ".join(f"{r['parameter'].replace('_',' ')}: {_m(r['evppi'])}"
                              for r in (ep.get("by_parameter") or [])[:3])
        blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Which uncertainty actually matters (EVPPI)</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">{_esc(top_rows)}</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(ep.get('interpretation',''))}</div>
</div>"""
    bh = voi.get("behavioral") or {}
    if bh.get("available") and _voi_ok:
        blocks += f"""
<div style="flex:1;min-width:250px;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Why people still don't test (behavioral)</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Normative value (3% exponential): <strong>{_m(bh.get('pv_exponential',0))}</strong> ·
    with present bias (β={bh.get('present_bias_beta')}): <strong>{_m(bh.get('pv_hyperbolic',0))}</strong> ·
    adoption gap <strong>{_m(bh.get('adoption_gap',0))}</strong>.</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(bh.get('interpretation',''))}</div>
</div>"""
    return blocks


def _longevity_markov_blocks(voi: VoiResult) -> str:
    """The life-expectancy scenario table and the illustrative Markov cohort model."""
    blocks = ""
    lon = voi.get("longevity") or {}
    if lon.get("available") and lon.get("scenarios"):
        lrows = "".join(
            f"<tr><td>{_esc(s['scenario'])}</td>"
            f"<td style='text-align:right'>{s['life_expectancy'] or '—'}</td>"
            f"<td style='text-align:right'>{s['blended']:.1%}</td>"
            f"<td style='text-align:right'>{(s['relative_uplift'] or 0):+.1%}</td></tr>"
            for s in lon["scenarios"])
        blocks += f"""
<div{_ILLUSTRATIVE_ATTR} style="flex:1 1 100%;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">If people live longer, this is worth more</div>
  <div style="font-size:.78em;font-weight:700;color:#8a4b00">SCENARIO: a life-expectancy sensitivity, in no total.</div>
  <table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:6px">
    <thead><tr style="text-align:left;color:#8a94a3"><th>Scenario</th>
      <th style="text-align:right">Life expectancy</th>
      <th style="text-align:right">Realized risk</th>
      <th style="text-align:right">vs today</th></tr></thead>
    <tbody>{lrows}</tbody></table>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(lon.get('direction',''))}</div>
</div>"""
    mk_ = voi.get("markov") or {}
    if mk_.get("available"):
        sc, gg = mk_.get("standard_care", {}), mk_.get("genomic_guided", {})
        icer_txt = (f"{_m(mk_['icer'])}/QALY" if mk_.get("icer") is not None
                    else "n/a")
        val = (mk_.get("validation") or {}).get("all_passed")
        blocks += f"""
<div{_ILLUSTRATIVE_ATTR} style="flex:1 1 100%;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Markov cohort model (state-transition CEA)</div>
  <div style="font-size:.78em;font-weight:700;color:#8a4b00">ILLUSTRATION: a generic cohort model, not this genome's value, in no total.</div>
  <table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:6px">
    <thead><tr style="text-align:left;color:#8a94a3"><th>Strategy</th>
      <th style="text-align:right">Cost</th><th style="text-align:right">QALYs</th>
      <th style="text-align:right">Life-years</th></tr></thead>
    <tbody>
      <tr><td>Standard care</td><td style="text-align:right">{_m(sc.get('total_cost',0))}</td>
        <td style="text-align:right">{sc.get('total_qaly',0):.3f}</td>
        <td style="text-align:right">{sc.get('total_life_years',0):.3f}</td></tr>
      <!-- NOT 'Genotype-guided'. Audited 2026-09-11: this arm contains no genomic mechanism at all -- no test cost, no yield, no carrier fraction -- and applies its 30% relative risk reduction to 100% of a generic hypothetical cohort. It is a treat-vs-no-treat management comparison, and labeling it genotype-guided asserted an attribution the arithmetic does not support. -->
      <tr><td>Intervention arm (management effect)</td><td style="text-align:right">{_m(gg.get('total_cost',0))}</td>
        <td style="text-align:right">{gg.get('total_qaly',0):.3f}</td>
        <td style="text-align:right">{gg.get('total_life_years',0):.3f}</td></tr>
      <tr style="font-weight:700;border-top:1px solid #e3e7ec">
        <td>Incremental (management, NOT genome-attributable)</td><td style="text-align:right">{_m(mk_.get('incremental_cost',0))}</td>
        <td style="text-align:right">{mk_.get('incremental_qaly',0):+.3f}</td>
        <td style="text-align:right">{mk_.get('incremental_life_years',0):+.3f}</td></tr>
    </tbody></table>
  <div style="font-size:.86em;color:#177a54;margin-top:6px">
    ICER <strong>{icer_txt}</strong> · NMB {_m(mk_.get('nmb_at_wtp',0))} ·
    <strong>{_esc(mk_.get('verdict',''))}</strong></div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:4px">
    Annual cycles · half-cycle correction · p = 1−e<sup>−rΔt</sup> · age-dependent competing
    mortality · both costs and QALYs discounted{' · structural validation passed' if val else ''}.</div>
</div>"""
    return blocks


def _pmpm(v) -> str:
    """A per-member-per-month figure, the minus sign ahead of the dollar sign (it printed "$-0.0238")."""
    return f"-${abs(v):.4f}" if v < 0 else f"${v:.4f}"


def _budget_sign_line(bi: dict) -> str:
    """Whether the horizon nets a saving, said as the condition it rests on: the cumulative net is linear in the annual offset per
    actionable member, an unsourced default, so the page states the offset at which it breaks even instead of a verdict (L4-04;
    it printed "becomes cost-saving" at a $300 test and the $900 default, $29 above break-even). "" for a result without it."""
    be = bi.get("break_even_offset_per_actionable")
    if be is None:
        return ""
    return (f'<div style="font-size:.86em;color:#5b6673;margin-top:4px">A net saving over the {bi.get("horizon_years", 5)} years only '
            f'if the cost offset per actionable member exceeds <strong>{_m(be)}</strong> a year. The {_m(bi.get("annual_offset_per_actionable", 0))} '
            f'used is {_esc(bi.get("offset_basis") or "an assumption")}; the test costs {_m(bi.get("test_cost", 0))}.</div>')


def _budget_welfare_blocks(voi: VoiResult, _voi_ok: bool) -> str:
    """The illustrative budget-impact table and the local-versus-centralized welfare card."""
    blocks = ""
    bi = voi.get("budget_impact") or {}
    if bi.get("available"):
        birows = "".join(
            f"<tr><td>Year {r['year']}</td>"
            f"<td style='text-align:right'>{r['uptake']:.0%}</td>"
            f"<td style='text-align:right'>{r['tested_cumulative']:,}</td>"
            f"<td style='text-align:right'>{_m(r['offsets'])}</td>"
            f"<td style='text-align:right'>{_m(r['net_budget_impact'])}</td>"
            f"<td style='text-align:right'>{_pmpm(r['pmpm'])}</td></tr>"
            for r in bi.get("rows", []))
        blocks += f"""
<div{_ILLUSTRATIVE_ATTR} style="flex:1 1 100%;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Budget impact — the payer's question</div>
  <div style="font-size:.78em;font-weight:700;color:#8a4b00">ILLUSTRATION: a generic payer model, not this genome's value, in no total.</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Plan of {bi.get('plan_members',0):,} members, {bi.get('eligible_population',0):,} eligible.
    Undiscounted, uptake phased in — <strong>PMPM</strong> is the decision metric.</div>
  <table style="width:100%;border-collapse:collapse;font-size:.85em;margin-top:6px">
    <thead><tr style="text-align:left;color:#8a94a3"><th>Year</th>
      <th style="text-align:right">Uptake</th><th style="text-align:right">Tested</th>
      <th style="text-align:right">Offsets</th><th style="text-align:right">Net impact</th>
      <th style="text-align:right">PMPM</th></tr></thead>
    <tbody>{birows}</tbody></table>
  <div style="font-size:.86em;color:#177a54;margin-top:6px">
    Peak PMPM <strong>{_pmpm(bi.get('peak_pmpm', 0))}</strong> (year {bi.get('peak_year')}) ·
    {bi.get('horizon_years', 5)}-year cumulative {_m(bi.get('cumulative_net',0))}</div>{_budget_sign_line(bi)}
</div>"""
    wf = voi.get("welfare") or {}
    if wf.get("available") and _voi_ok:
        verdict = ("local analysis preferred" if wf.get("local_preferred")
                   else "centralized would win at this breach risk")
        blocks += f"""
<div style="flex:1 1 100%;background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;padding:12px 14px">
  <div style="font-weight:700;color:#5b6673">Welfare: local vs centralized analysis</div>
  <div style="font-size:.86em;color:#5b6673;margin-top:4px">
    Conceding centralized platforms a <strong>+{wf.get('capability_premium_assumed',0):.0%}</strong>
    capability advantage (gap {_m(wf.get('capability_gap',0))}), local is preferred only if the
    expected privacy cost exceeds it. Expected privacy cost
    <strong>{_m(wf.get('expected_privacy_cost',0))}</strong>
    ({wf.get('prob_exposure_over_horizon',0):.0%} chance of exposure over the horizon — a genome
    cannot be revoked) → <strong>S<sub>local</sub> {_m(wf.get('surplus_local',0))}</strong> vs
    S<sub>central</sub> {_m(wf.get('surplus_central',0))}: <strong>{_esc(verdict)}</strong>.</div>
  <div style="font-size:.86em;color:#177a54;margin-top:6px">
    Break-even annual breach probability:
    <strong>{(wf.get('breakeven_annual_breach_prob') or 0):.2%}</strong> — below this, centralized
    analysis wins; above it, local does.</div>
  <div style="font-size:.78em;color:#9aa4b0;margin-top:6px">{_esc(wf.get('interpretation',''))}</div>
  <div style="font-size:.78em;color:#b0868a;margin-top:4px">{_esc(wf.get('caveat',''))}</div>
</div>"""
    return blocks


def _information_economics_block(voi: VoiResult, _voi_ok: bool) -> str:
    """The information-economics note shown under the framings."""
    ie = voi.get("information_economics") or {}
    ie_block = ""
    if ie.get("available") and _voi_ok:
        ie_block = f"""
<div style="background:#f7f9fb;border-left:4px solid #6b3fd1;border-radius:0 8px 8px 0;
     padding:12px 16px;margin-top:12px;font-size:.86em;color:#5b6673;line-height:1.5">
  <strong>Information economics.</strong> {_esc(ie.get('adverse_selection_note',''))}
  {_esc(ie.get('discrimination_note',''))}
  <em>{_esc(ie.get('privacy_as_economic_design',''))}</em>
</div>"""
    return ie_block


def _candidate_block_html(voi: VoiResult) -> str:
    """The additional-information-value block: what a measurement not yet taken would be worth."""
    # ── Additional information value ──────────────────────────────────────
    # Every other figure in this section prices information the person already
    # holds. This one prices a measurement they have not taken yet, which is a
    # different question and is kept visually separate for that reason.
    def _shorten_early(text: str, limit: int) -> str:
        """Word-boundary truncation, defined before its first use. The
        existing `_shorten` is local to `_decision_block_html` and is not in
        scope here."""
        t = " ".join(str(text or "").split())
        return t if len(t) <= limit else (
            t[:limit].rsplit(" ", 1)[0].rstrip(" ;,.-") + "\u2026")

    _cand_rows = ""
    for _c in (voi.get("candidate_information") or []):
        _evsi, _net = _c.get("evsi"), _c.get("net_information_value")
        _psw = _c.get("probability_decision_changes")
        if _evsi is None:
            _body = (f'<div style="color:#8a7f70">Not estimated. '
                     f'{_esc(_c.get("blocker") or "")}</div>')
        else:
            # NO BINARY VERDICT. This used to print "is worth more than it
            # costs to obtain" off the point estimate. That sign is not
            # stable: it reverses at both ends of the willingness-to-pay
            # range this model is run across, and again once the acquisition
            # costs the model itself names as excluded are priced. A verdict
            # a reader cannot see the fragility of is worse than no verdict,
            # so the figures are shown and the conclusion is withheld.
            def _m2(v):
                return "—" if v is None else f"${float(v):,.2f}"
            # "enumerated", not "simulated": these are weighted survey
            # respondents, counted exactly, not draws from a simulation.
            _prior = _c.get("prior_action")
            _dirn = (f' Before testing, the modeled action is '
                     f'<strong>{_esc(_prior)}</strong>, so that is the chance '
                     f'the result argues the other way.' if _prior else "")
            _body = (
                f'<div>Within this model, obtaining this test could change '
                f'the modeled decision in about <strong>{_psw:.0%}</strong> '
                f'of enumerated results.{_dirn}</div>'
                f'<div style="margin-top:6px;font-size:.9em;color:#5b6673">'
                f'Expected value of the information <strong>{_m2(_evsi)}</strong>'
                f' &middot; listed acquisition cost {_m2(_c.get("test_cost"))}'
                f' &middot; difference {_m2(_net)}</div>')
            if _c.get("decision_threshold_basis"):
                _body += (f'<div style="margin-top:6px;font-size:.82em;'
                          f'color:#8a7f70">'
                          f'{_esc(_shorten_early(_c["decision_threshold_basis"], 260))}'
                          f'</div>')
            if _c.get("risk_chain_caveat"):
                _body += (f'<div style="margin-top:4px;font-size:.82em;'
                          f'color:#8a7f70"><strong>Evidence state:</strong> '
                          f'{_esc(_shorten_early(_c["risk_chain_caveat"], 300))}'
                          f'</div>')
        _cand_rows += (
            f'<div style="border:1px solid #e6ded2;border-radius:8px;'
            f'padding:10px 12px;margin-top:8px">'
            f'<div style="font-weight:600">{_esc(_c.get("test",""))}</div>'
            f'{_body}</div>')
    _candidate_block = ("" if not _cand_rows else f"""
<h3 style="margin:18px 0 6px;color:#5b6673">Additional information value</h3>
<p class="anc-intro" style="margin-bottom:4px">What a measurement you have
<em>not</em> taken would be worth, as economics rather than as advice. A
positive figure means there is a meaningful modeled chance the result would
change the preferred decision; it is not a recommendation to obtain any test,
which is a clinical judgment this model does not make.</p>
{_cand_rows}""")
    return _candidate_block


def _decision_block_html(voi: VoiResult) -> str:
    """The decision-economics table and the list of decisions carrying no figure."""
    from report import econ_anchor as _ea
    def _shorten(text: str, limit: int) -> str:
        """Truncate on a word boundary, with no trailing separator left behind."""
        t = " ".join(str(text or "").split())
        if len(t) <= limit:
            return t
        return t[:limit].rsplit(" ", 1)[0].rstrip(" ;,.-") + "\u2026"

    # ── Decision economics ────────────────────────────────────────────────
    # Two columns that must never be added. For any decision the genome
    # changed, the intervention's benefit and the value of having known to
    # choose it are the same dollars counted from two directions.
    _da = voi.get("decision_analysis") or {}
    _dec_rows = ""
    for _d in (_da.get("decisions") or []):
        _av, _gv = _d.get("action_value_nmb"), _d.get("genomic_information_value")
        if _av is None and _gv is None:
            continue
        _dec_rows += (
            f'<tr><td style="padding:4px 8px">{_esc(_d.get("decision_name",""))}'
            f'<div style="font-size:.85em;color:#8a8275">'
            f'{_esc(_d.get("current_best_action") or "no action selected")}</div></td>'
            f'<td style="padding:4px 8px;text-align:right">{_m(_av)}</td>'
            f'<td style="padding:4px 8px;text-align:right">{_m(_gv)}</td>'
            f'<td style="padding:4px 8px;text-align:right">'
            f'{_m(_d.get("bloodwork_information_value"))}</td></tr>')
    _blocked_rows = ""
    for _d in (_da.get("decisions") or []):
        if _d.get("economic_status") == "modeled":
            continue
        # THE CEILING IS APPENDED FROM THE STRUCTURED FIELD, NOT READ OUT OF
        # THE PROSE. It used to be the tail of `status_detail`, which
        # `_shorten` cuts at 190 characters -- shorter than the HFE blocker
        # sentence on its own -- so this list silently dropped it on every
        # render. A CEILING IS NOT A VALUE: it is the most the unpriced step
        # could cost before the decision turns over, and it is worded that
        # way here for the same reason the reproductive page words it that
        # way. Where there is no ceiling, the reason is shown instead.
        _c = _d.get("cost_ceiling") or {}
        _ceil = ""
        if _c.get("amount") is not None:
            _pu = _c.get("per_unit") or {}
            # The denominator's wording comes from the decision layer, which
            # owns the source. Mousavi 2015 counts INDUCTION phlebotomies to
            # depletion, so a convenient "per session" here would claim more
            # than the count supports.
            _per = ""
            if _pu.get("amount") is not None:
                _per = (f' (${_pu["amount"]:,.2f}'
                        f'{" " + _esc(_pu["label"]) if _pu.get("label") else ""})')
            _ceil = (f' <span{_ea.ILLUSTRATIVE}><em>SCENARIO: '
                     f'{_esc(_c.get("label") or "Cost ceiling")}: '
                     f'${_c["amount"]:,.2f}'
                     f'{" per " + _esc(_c["unit"]) if _c.get("unit") else ""}'
                     f'{_per}. A bound on an unsourced price, not a value, '
                     f'and not added to any total.</em></span>')
        elif _c.get("unavailable_reason"):
            _ceil = (f' <em>No ceiling either: '
                     f'{_esc(_shorten(_c["unavailable_reason"], 120))}</em>')
        _blocked_rows += (
            f'<li>{_esc(_d.get("decision_name",""))} &mdash; '
            # 250, not 190: the HFE blocker sentence is 233 characters and
            # was being cut at "booked and its", losing the clause that says
            # why no net figure is published -- which is the whole point of
            # the sentence. The ceiling no longer competes for this budget.
            f'{_esc(_shorten(_d.get("status_detail") or "", 250))}'
            f'{_ceil}</li>')
    _decision_block = ("" if not _dec_rows else f"""
<h3 style="margin:18px 0 6px;color:#5b6673">What each decision was worth, and what changed it</h3>
<div class="anc-caveat" style="margin:0 0 8px"><strong>These columns are not
added together.</strong> {_esc(_da.get("additivity_note",""))}</div>
<table style="width:100%;border-collapse:collapse;font-size:.9em">
<tr style="text-align:left;color:#5b6673">
  <th style="padding:4px 8px">Decision and action taken</th>
  <th style="padding:4px 8px;text-align:right">Value of the action</th>
  <th style="padding:4px 8px;text-align:right">Your genome added</th>
  <th style="padding:4px 8px;text-align:right">Your bloodwork added</th></tr>
{_dec_rows}</table>
<p class="anc-intro" style="margin-top:6px;font-size:.85em">A zero in the genome
column is a result rather than a gap: the genome was consulted and correctly did
not change the decision. A dash means it could not be worked out.</p>""") + (
        "" if not _blocked_rows else f"""
<details style="margin-top:8px"><summary style="cursor:pointer;color:#5b6673;font-weight:600">Decisions carrying no figure, and why</summary>
<ul style="font-size:.85em;color:#5b6673;margin:6px 0 0 18px">{_blocked_rows}</ul></details>""")
    return _decision_block


def _voi_headline_html(_vs: dict, _voi_ok: bool, _voi_shown: bool, p_ce: float, marginal: int,
                      var_95: int | None, cvar_95: int | None) -> str:
    """The cards when the value is established, the same cards under one caveat line (the provenance label and the state's reason) when it is
    priced but not evidence-qualified, else one statement that there is nothing to value."""
    if _voi_shown:
        _caveat = ("" if _voi_ok else
                   '<div class="anc-caveat" style="margin:10px 0 0">' + _label_html(
                       _pl.CALCULATED_FROM_PUBLISHED, "a model output of the value-of-information analysis, shown because the program calculates it") + " "
                   + "<strong>" + _esc(_vs["statement"].split(" (")[0]) + "</strong> &mdash; " + _esc(_vs["reason"])
                   + '. These figures are never added to a total or read as a headline. <span class="econ-badge">NOT ESTABLISHED</span></div>')
        _voi_headline = _caveat + f"""<div style="display:flex;gap:14px;flex-wrap:wrap;margin:10px 0">
  <div style="flex:1;min-width:220px;background:linear-gradient(135deg,#eef7f1,#eef4fb);
       border:1px solid #cfe3d6;border-radius:12px;padding:16px">
    <div style="color:#5b6673;font-size:.85em">Expected value of your genome (net of test cost)</div>
    <div style="font-size:2em;font-weight:800;color:#177a54">{_m(_vs["value"])}</div>
    <div style="color:#8a94a3;font-size:.82em">{("95% CI " + _m(_vs["ci"][0]) + " – " + _m(_vs["ci"][1])) if _vs["ci"] else "interval not characterized"} · P(cost-effective @ $100k/QALY) = {p_ce:.0%}</div>
  </div>
  <div style="flex:1;min-width:220px;background:linear-gradient(135deg,#f3effe,#eef4fb);
       border:1px solid #ddd0f5;border-radius:12px;padding:16px">
    <div style="color:#5b6673;font-size:.85em">Marginal value of upgrading chip → whole genome</div>
    <div style="font-size:2em;font-weight:800;color:#6b3fd1">{_m(marginal)}</div>
    <div style="color:#8a94a3;font-size:.82em">added expected value the WGS-only findings unlock</div>
  </div>
{f'''  <div style="flex:1;min-width:220px;background:linear-gradient(135deg,#fdf3f3,#fdf7ee);
       border:1px solid #f0d9cf;border-radius:12px;padding:16px">
    <div style="color:#5b6673;font-size:.85em">Downside risk — a bad 1-in-20 outcome</div>
    <div style="font-size:2em;font-weight:800;color:#b3541e">{_m(cvar_95)}</div>
    <div style="color:#8a94a3;font-size:.82em">CVaR&#8329;&#8325; (expected shortfall) · VaR&#8329;&#8325; = {_m(var_95)} &mdash; the
      average and threshold of the worst 5% of simulated outcomes</div>
  </div>''' if var_95 is not None else ''}
</div>
"""
    else:
        # AN INABILITY, NOT A HIDDEN VALUE: with nothing priced (or no model) the only figure the analysis can compute is the test cost set
        # against nothing, so the mean, its interval, the chip-to-genome marginal and the downside tail would describe no value at all.
        _voi_headline = (
            '<div class="anc-caveat" style="margin:10px 0"><strong>'
            + _esc(_vs["statement"].split(" (")[0]) + '</strong> &mdash; '
            + _esc(_vs["reason"]) + '. There is no expected value, interval, '
            'chip-to-genome marginal or downside figure to state, and the '
            'framings built on them (real-option timing, risk-adjusted '
            'return, certainty equivalents, welfare and behavioral values) '
            'have nothing to describe. <span class="econ-badge">NOT AVAILABLE'
            '</span></div>')
    return _voi_headline


def _usd(x: float) -> str:
    return f"-${-x:,.2f}" if x < 0 else f"${x:,.2f}"


def roh_value_details_html(val: dict) -> str:
    """Every input behind the ROH value (decision D-037: "we need to show all of this"): the value of an averted birth
    and its parts, the uptake rates behind the averted share, what is counted and what is not, the acting breakeven, the
    published risk for related parents, and the inputs with their sources. Formats the engine's numbers; computes none."""
    pr = val["partner_relationship"]
    rr_lo, rr_hi = pr["relative_risk_range"]
    ab_lo, ab_hi = pr["absolute_range"]
    cell = 'style="padding:3px 8px;border-top:1px solid #eef1f4;vertical-align:top"'
    uptake = "".join(f"<tr><td {cell}>{_esc(n)}</td><td {cell}>{v:.0%}</td><td {cell}>{_esc(s)}</td></tr>"
                     for n, v, s in val["uptake"])
    inputs = "".join(f"<tr><td {cell}>{_esc(n)}</td><td {cell}>{'' if v is None else _esc(f'{v:,.6g}')}</td>"
                     f"<td {cell}>{_esc(s)}</td></tr>" for n, v, s in val["inputs"])
    notes = "".join(f"<li>{_esc(n)}</li>" for n in val["notes"])
    return f"""
<div style="font-size:.84em;color:#36414c;margin-top:10px">
  <div><strong>Value of one averted affected birth:</strong> {_usd(val["value_per_averted_birth"])} =
    treatment cost saved at the margin {_usd(val["treatment_cost_saved_per_averted_birth"])}
    (A{_usd(val["treatment_cost_saved_per_averted_birth_aud"])}, 2021-22; the expanded panel against the 3-gene panel) + {val["qaly_per_averted_birth"]:.3f} QALYs
    &times; the registry's willingness to pay ({_usd(val["qaly_value_per_averted_birth"])}).
    <div style="font-size:.88em;color:#57606a;margin-top:2px">The QALY figure: {_esc(val["qaly_per_averted_birth_flag"])}. {_esc(val["qaly_per_averted_birth_citation"])}.
    The all-conditions average treatment cost, {_usd(val["lifetime_cost_per_affected_child"])} (A{_usd(val["lifetime_cost_per_affected_child_aud"])}), is shown in the inputs and is not used.</div></div>
  <div style="margin-top:4px"><strong>Expected averted affected births for the couple:</strong>
    {val["expected_averted_births"]:.6f}. <strong>Benefit counted:</strong> {_esc(val["benefit_counted"])}.
    <strong>Not charged:</strong> {_esc(val["not_charged"])}; {_esc(val["acting_breakeven_note"])}.</div>
  <div style="margin-top:8px;font-weight:600">The uptake rates behind the averted share</div>
  <table style="border-collapse:collapse;width:100%;font-size:.95em">{uptake}</table>
  <div style="margin-top:8px"><strong>Related parents:</strong> for {_esc(pr["applies_to"])}, the published risk of
    {_esc(pr["outcome"])} is {pr["relative_risk"]:g} times that of unrelated parents (95% CI {rr_lo:g} to {rr_hi:g}),
    about {pr["absolute"]:.2%} ({ab_lo:.2%} to {ab_hi:.2%}) against {pr["baseline"]:.2%}. {_esc(pr["basis"])}. Not in the
    dollar value: its outcome is not the recessive conditions valued here.</div>
  <div style="margin-top:8px;font-weight:600">Every input and its source</div>
  <table style="border-collapse:collapse;width:100%;font-size:.95em">{inputs}</table>
  <ul style="margin:6px 0 0 18px;padding:0;color:#57606a">{notes}</ul>
</div>"""


def roh_value_card(cp: dict) -> str:
    """The carrier-panel card: the ROH tier's recommendation (when assessed) and the valuation beside its label."""
    val = cp.get("valuation") or {}
    if not val:
        return ""
    lo, hi = val["roh_value_range"]
    nlo, nhi = val["panel_net_range"]
    value_html = (
        f'<div style="font-size:.9em;margin-top:8px"><strong>Value of the ROH finding:</strong> {_usd(val["roh_value"])} '
        f'per couple (range {_usd(lo)} to {_usd(hi)}). <strong>Net value of an expanded panel:</strong> '
        f'{_usd(val["panel_net"])} (range {_usd(nlo)} to {_usd(nhi)}), after the extra panel cost of '
        f'{_usd(val["extra_panel_cost"])}.</div>'
        f'<div style="font-size:.78em;color:#6a7683;margin-top:4px"><strong>{_esc(val["label"])}</strong> &middot; '
        f'{_esc(val["caveat"])}. {_esc(val["basis"])}. In no total.</div>'
        + roh_value_details_html(val))
    if cp.get("available"):
        _accent = {"none": "#5b6673", "founder": "#2a6df4", "recent": "#8a5cf6"}.get(cp.get("tier"), "#5b6673")
        head = (f'<div style="font-size:1.05em;font-weight:600;margin:7px 0 4px">{_esc(cp["recommendation"])}</div>'
                f'<div style="font-size:.87em;color:#48545f">{_esc(cp["rationale"])}</div>'
                f'<div style="font-size:.8em;color:#6a7683;margin-top:8px"><strong>Decision this informs:</strong> '
                f'{_esc(cp["decision"])}</div>'
                f'<div style="font-size:.78em;color:#8a94a3;margin-top:6px">F<sub>ROH</sub> {cp["f_roh"]:.4f} &middot; '
                f'long-ROH {cp["f_roh_long"]:.4f} ({cp["n_long_runs"]} long run{"" if cp["n_long_runs"] == 1 else "s"})</div>')
        src = f'<div style="font-size:.72em;color:#9aa4b0;margin-top:5px">{_esc(cp["src"])}</div>'
    else:
        _accent = "#5b6673"
        head = ('<div style="font-size:.95em;font-weight:600;margin:7px 0 4px">ROH not assessed for this input</div>'
                '<div style="font-size:.85em;color:#48545f">There is no tier, so the value below is the population '
                'average, not a reading of your genome.</div>')
        src = ""
    return f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid {_accent};border-radius:10px;
            padding:14px 16px;margin:14px 0;background:#fbfcfe">
  <div style="font-weight:700;color:{_accent}">Carrier-panel prior (from runs of homozygosity)</div>
  {head}
  {value_html}
  <div style="font-size:.75em;color:#9aa4b0;margin-top:8px;font-style:italic">{_esc(cp.get("valuation_note", ""))}</div>
  {src}
</div>"""
