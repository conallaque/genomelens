# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The personal economic-analysis page (`economic_analysis.html`) and its blocks.

Layer: L3 presentation. Moved verbatim from the end of `econ/totals/health_economics.py`
(Phase 8, 2026-11-16) so the economics layer no longer imports `report`. It reads the
economics results the engine builds and renders them; it computes nothing new.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

# The shared formatter: whole dollars, sign first, never a false zero.
from core.format import money as _money
from econ.totals.health_economics import VALUE_PER_QALY, _public_input

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any


def _render_cca_html(cca: dict | None) -> str:
    """Render the cost-consequence table (NICE's preferred digital-health format)."""
    if not cca or not cca.get("available"):
        return ""
    rows = ""
    for r in cca["rows"]:
        is_cost = r["kind"] == "Cost"
        col = "#8a6100" if is_cost else "#1a7f37"
        val = r["value"]
        shown = _money(val) if str(r["unit"]).startswith("$") else f"{val}"
        rows += (
            f'<tr>'
            f'<td style="padding:6px 10px;color:{col};font-weight:600">{r["kind"]}</td>'
            f'<td style="padding:6px 10px">{_esc_econ(r["measure"])}</td>'
            f'<td style="padding:6px 10px;text-align:right;font-weight:700;'
            f'font-variant-numeric:tabular-nums">{shown}</td>'
            f'<td style="padding:6px 10px;color:#8a94a3">{_esc_econ(r["unit"])}</td>'
            f'<td style="padding:6px 10px;color:#5b6673;font-size:.92em">{_esc_econ(r["note"])}</td>'
            f'</tr>')
    return f"""
    <div style="margin:16px 0;border:1px solid #dbe3ec;border-radius:10px;padding:12px 14px">
      <div style="font-weight:700;color:#12467a">Cost-consequence analysis
        <span style="font-weight:400;color:#8a94a3;font-size:.85em">
        — costs and consequences, disaggregated</span></div>
      <div style="font-size:.86em;color:#5b6673;margin:4px 0 8px">
        {_esc_econ(cca['plain_english'])}</div>
      <table style="width:100%;border-collapse:collapse;font-size:.88em">
        <thead><tr style="text-align:left;color:#8a94a3;border-bottom:1px solid #dbe3ec">
          <th style="padding:6px 10px">Type</th><th style="padding:6px 10px">Measure</th>
          <th style="padding:6px 10px;text-align:right">Value</th>
          <th style="padding:6px 10px">Unit</th><th style="padding:6px 10px">Note</th>
        </tr></thead>
        <tbody>{rows}</tbody>
      </table>
      <div style="margin-top:8px;font-size:.82em;color:#6b5a1e;background:#fff8e6;
                  border:1px solid #f0e0a8;border-radius:6px;padding:8px 10px">
        <strong>No single cost-per-QALY figure is given, on purpose.</strong>
        {_esc_econ(cca['why_this_format'])} {_esc_econ(cca['caveat'])}
      </div>
    </div>"""


def _calculated_sums_html(s: dict | None) -> str:
    """The sheet's own cross-item sum, shown and marked (project, 2026-11-29; inventory HV-45: it was computed and never printed). `s` is
    `report.payload.calculated_sums_of(personal_econ)`, the one derivation the payload carries too.

    It is a sum across items that are each UNRESOLVED, so it is not a quantity the program stands behind: it sits in a container that opens with the
    provenance label and says so, it is in no headline, and it is never added to the reference-case result."""
    s = s or {}
    if not s or s.get("total_net") is None:
        return ""
    from core import provenance_labels as _pl
    from report.components.provenance_label import marked_html
    parts = [f"Sum across the {s.get('n_items')} personal-sheet items, before pooling: net {_money(s['total_net'])}"]
    if s.get("total_qaly_value") is not None and s.get("total_qaly") is not None:
        parts.append(f"health value {_money(s['total_qaly_value'])} ({s['total_qaly']:g} QALYs at the threshold)")
    if s.get("total_avoided") is not None:
        parts.append(f"medical cost avoided {_money(s['total_avoided'])}")
    if s.get("total_intervention") is not None:
        parts.append(f"cost of acting {_money(s['total_intervention'])}")
    if s.get("downstream_cash_impact") is not None and s.get("full_program_cash_impact") is not None and s.get("testing_cost") is not None:
        parts.append(f"cash impact {_money(s['downstream_cash_impact'])} after the test and {_money(s['full_program_cash_impact'])} with the {_money(s['testing_cost'])} test")
    if s.get("value_to_cost_ratio") is not None:
        parts.append(f"value per testing dollar {s['value_to_cost_ratio']:g}")
    rng = (f" The range {_money(s['net_low'])} to {_money(s['net_high'])} is an illustrative &plusmn;50% of the net, not a confidence interval."
           if s.get("net_low") is not None and s.get("net_high") is not None else "")
    body = ("; ".join(parts) + "." + rng
            + " Each item is UNRESOLVED, so this is not a quantity the program stands behind: it is in no headline and is never added to the reference-case result above.")
    return marked_html(_pl.CALCULATED_FROM_PUBLISHED, s.get("basis"), body, style="margin-top:8px;font-size:.84em;color:#42505f")


def _esc_econ(s) -> str:
    s = "" if s is None else str(s)
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _state_line(r: dict) -> str:
    from econ.qualification import monetization_state as _ms
    try:
        return _ms.PLAIN[_ms.State(r.get("state"))]
    except (ValueError, KeyError):
        return "no benefit figure attached"


def _render_not_monetized_html(rows: list[dict] | None) -> str:
    """Findings that carry a real decision but deliberately no dollar figure.

    Showing these matters. If a reproductive finding simply vanished from the
    economic page, the omission would look like an oversight; stated as a
    choice, with the reason attached, it reads as what it is.
    """
    if not rows:
        return ""
    items = "".join(f"""
      <div style="border-top:1px solid #eef1f4;padding:9px 0">
        <div style="font-weight:600;color:#2b3440">{_esc_econ(r.get('finding',''))}</div>
        <div style="font-size:.85em;color:#6a7683;margin-top:3px">
          {('Cost of acting: shown with this pathway&rsquo;s own figures'
            if r.get('valued_upstream') else
            'Indicative cost of acting: ' + (
                _money(r['indicative_cost'])
                if isinstance(r.get('indicative_cost'), (int, float))
                and r['indicative_cost'] > 0
                else 'not established')
            + (f" ({_esc_econ(r['cost_note'])})" if r.get('cost_note') else ''))}
          &middot; {_esc_econ(_state_line(r))}</div>
        <div style="font-size:.82em;color:#5b6673;margin-top:4px;font-style:italic">
          {_esc_econ(r.get('reason',''))}</div>
      </div>""" for r in rows)
    return f"""
    <div style="border:1px solid #e3e7ec;border-left:4px solid #8a5cf6;border-radius:10px;
                padding:13px 15px;margin:14px 0;background:#fbfcfe">
      <div style="display:flex;justify-content:space-between;align-items:baseline;
                  gap:12px;flex-wrap:wrap">
        <div style="font-weight:700;color:#6b3fd6">Reported without a dollar figure</div>
        <div style="font-size:.72em;color:#5b6673;border:1px solid #dfe4ea;
                    border-radius:20px;padding:2px 9px;white-space:nowrap">
          deliberately not monetized</div>
      </div>
      <div style="font-size:.86em;color:#48545f;margin-top:5px">
        These findings are excluded from every total on this page. That is a
        modeling decision, not a gap.</div>
      {items}
    </div>"""


def _mean_adherence_text(v: float | None) -> str:
    """The mean adherence as a percent, or what an empty list has instead of a mean (E-134)."""
    return "not defined (no items)" if v is None else f"{float(v):.0%}"


def _render_adherence_basis_html(econ: Mapping[str, Any]) -> str:
    """State that the totals above are effectiveness, not efficacy.

    Without this the page reports a smaller number than it used to with no
    stated reason, which is its own kind of dishonesty — and the pooled payer
    analysis elsewhere in the report would be describing the same genome on a
    different basis.
    """
    if not econ.get("adherence_applied"):
        return ""
    return f"""
    <div style="margin-top:10px;padding:9px 12px;background:#f7fafd;
                border:1px solid #d8e2ee;border-radius:8px;font-size:.85em;
                color:#42566b" data-econ-input="input">
      <strong>These are real-world figures, not trial figures.</strong>
      Every benefit above has been multiplied by the share of people who
      actually keep doing the thing — roughly half for daily preventive
      medication, less for sustained behavior change, more for a screening
      appointment you attend once. Ongoing intervention costs are discounted by
      the same factor, because someone who stops taking a statin stops paying
      for it. Mean adherence across these items is
      {_mean_adherence_text(econ.get('mean_adherence'))}; each item's own figure already
      carries its adherence, and no total across items is stated.
      <div style="font-size:.92em;color:#7b8794;margin-top:4px">
        WHO (2003), Adherence to Long-Term Therapies. Screening uptake and
        behavioral maintenance are declared assumptions.</div>
    </div>"""


def _canonical_econ_block(payload) -> str:
    """The genome-specific reference case, rendered above the curated subset.

    WHY THIS EXISTS AND WHY IT IS FIRST
    -----------------------------------
    `ReferenceCase` is documented in report/payload.py as "the canonical
    genome-specific deterministic result", and it demonstrably varies: on the
    GIAB trio at HEAD it returned $957 / $2,295 / $937 with ICERs of
    $27,734, undefined-because-dominant, and $8,286. The curated individual
    subset returned an identical $5,937 for all three. Until now the varying
    figure was computed, written to economics-payload.json, and rendered in no
    sheet at all -- so every human-readable artifact led with the one number
    that does not respond to the genome.

    This block does not change any arithmetic. It surfaces a quantity that was
    already being computed, and puts it above the curated subset because it is
    the genome-specific answer.

    FAIL-CLOSED
    -----------
    A missing reference case renders as an explicit refusal, never as $0.
    "Unsupported", "unresolved" and "not applicable" are not zero, and a $0
    headline would read as "acting on this genome is worth nothing" when the
    truth is that the model did not run. Dominance renders as DOMINANT rather
    than an undefined ICER, because `icer=None` formatted naively becomes
    "$0/QALY", which inverts the finding: dominant means cost-saving AND more
    effective, the strongest possible result.
    """
    if payload is None:
        return ""

    # THE SAME HEADLINE AS THE MAIN REPORT, FROM THE SAME RENDERER. This
    # block used to lead with the pooled NMB, which the canonical set
    # classifies as unresolved, while the main report led with the
    # reconciled qualified value: two artifacts, two headlines.
    from report.renderers import qualified_headline_parts, render_economic_categories
    _parts = qualified_headline_parts(payload)
    # THE CATEGORIES LEAD (2026-09-27): the same block as the main report, so
    # this sheet -- and economics.html, which is built from it -- shows every
    # modeled result the report shows; the headline line would repeat it
    _cats = render_economic_categories(payload)
    if _cats:
        _parts = dict(_parts, head_block=_cats)

    rc = getattr(payload, "reference_case", None)
    unc = getattr(payload, "uncertainty", None)
    pv = getattr(payload, "personal_view", None)
    meta = getattr(payload, "metadata", None)

    def _g(obj, name, default=None):
        return getattr(obj, name, default) if obj is not None else default

    nmb = _g(rc, "nmb")
    # THE ENGINE'S FLAG, NOT THE NUMBERS -- see the canonical summary, which
    # read "any nonzero field" the same way and took an empty pool's test
    # cost for a result.
    has_rc = rc is not None and bool(_g(rc, "available"))
    _why = _esc_econ(str(_g(rc, "unavailable_reason", "") or
                         "no pooled model was produced"))

    if not has_rc:
        return _parts["head_block"] + (f"""
        <div style="background:#fff8e6;border:1px solid #e8d9a8;border-radius:14px;
             padding:16px 20px;margin:14px 0">
          <div style="font-size:.8em;color:#5b6673;text-transform:uppercase;
               letter-spacing:.04em">Pooled ten-year reference case</div>
          <div style="font-weight:700;color:#8a5a00;margin-top:6px">
            Not available for this input &mdash; not $0.</div>
          <div style="color:#5b6673;font-size:.86em;margin-top:4px">
            The pooled ten-year reference case did not produce a result here:
            {_why}. That is a refusal, not a valuation: it does not mean
            acting on this genome is worth nothing{"; the findings are valued by their own decision models, by category above" if _cats else ""}. The curated
            subset below covers a narrow slice of records and must not be
            read as a whole-genome figure in its place.</div>
        </div>""")

    # P6: each figure is anchored to its canonical entity; the box below is
    # the row of the pooled results and the ratios that restate them.
    from report import econ_anchor as _ea
    _pn, _pc, _pq = (_ea.pooled(payload, "NMB"), _ea.pooled(payload, "ΔCost"),
                     _ea.pooled(payload, "ΔQALY"))
    _dr = {e.quantity: e for e in _ea.derived_entities(payload)}
    icer = _g(rc, "icer")
    dom = str(_g(rc, "dominance_status", "") or "")
    icer_note = str(_g(rc, "icer_note", "") or "")
    # DOMINANT is a result, not a missing number.
    if icer is None:
        icer_txt = ("<strong>DOMINANT</strong>" if "domin" in dom.lower()
                    else "not defined")
        icer_sub = _esc_econ(icer_note or dom)
    else:
        icer_txt = (_ea.ratio(_dr.get("ICER"), _money(icer), fmt="usd",
                              payload=payload)
                    + "<span style='font-size:.6em'>/QALY</span>")
        icer_sub = _esc_econ(dom)

    n_std = _g(pv, "n_findings_standardized")
    psa_n = _g(unc, "psa_iterations") or 0
    p_ce = _g(unc, "probability_cost_effective")
    p_cs = _g(unc, "probability_cost_saving")
    psa_mean = _g(unc, "psa_mean_nmb")

    def _pct(x, name):
        return (_ea.ratio(_dr.get(name), f"{x * 100:.1f}%", fmt="pct",
                          payload=payload)
                if isinstance(x, (int, float)) else "n/a")

    cells = [
        ("Incremental cost", _ea.anchor(_pc,
                                        _money(_g(rc, "incremental_cost")))),
        ("Incremental QALYs", _ea.anchor(
            _pq, f"{_g(rc, 'incremental_qalys') or 0:g}", fmt="num")),
        ("ICER", icer_txt),
        ("Medical cost averted", _ea.anchor(
            _pn, _money(_g(rc, "medical_cost_averted")),
            component="COST_AVERTED")),
    ]
    grid = "".join(
        f"""<div><div style="font-size:.78em;color:#8a94a3">{k}</div>
        <div style="font-size:1.3em;font-weight:700">{v}</div></div>"""
        for k, v in cells)

    # ON A POOLED RESULT THAT IS NOT EVIDENCE-QUALIFIED the shares are shown with the provenance label beside them (project, 2026-11-29)
    _p_lab = _ea.probability_label_html(payload)
    psa_line = (
        f"""<div style="margin-top:10px;padding-top:8px;
             border-top:1px solid #d7e3ef;font-size:.86em;color:#42505f">
          <strong>{psa_n:,}</strong> probabilistic simulations &middot;
          mean NMB {_ea.anchor(_pn, _money(psa_mean), component="PSA_MEAN_NMB")} <span class="econ-badge">UNRESOLVED</span> &middot;
          {(f'P(cost-effective) <strong>{_pct(p_ce, "P_COST_EFFECTIVE")}</strong> &middot; '
            f'P(cost-saving) {_pct(p_cs, "P_COST_SAVING")}'
            + (" " + _p_lab if _p_lab else ""))
           if not _ea.probability_claims_degenerate(payload) else
           ("probability of cost-effectiveness and of cost-saving " + _ea.PROBABILITY_INABILITY)}
          {__import__("report.uncertainty_report", fromlist=["x"]).pointer_html()}</div>"""
        if psa_n else
        """<div style="margin-top:10px;font-size:.86em;color:#8a5a00">
           No probabilistic analysis available for this input (not 0%
           uncertainty &mdash; uncharacterized uncertainty).</div>""")

    _box_row = _ea.row(_pn, _pc, _pq, _dr.get("ICER"),
                       _dr.get("P_COST_EFFECTIVE"), _dr.get("P_COST_SAVING"))
    return _parts["head_block"] + f"""
    <div style="background:linear-gradient(135deg,#eef4fb,#f2f9f4);
         border:1px solid #d7e3ef;border-radius:14px;padding:18px 22px;margin:14px 0"{_box_row}>
      <div style="font-size:.8em;color:#5b6673;text-transform:uppercase;
           letter-spacing:.04em">Genome-specific reference-case economics
           &mdash; a model output, not the headline</div>
      <div style="display:flex;gap:20px;flex-wrap:wrap;align-items:center;margin-top:8px">
        <div style="text-align:center;min-width:190px">
          <div style="font-size:1.6em;font-weight:800;color:#1a4f8f">{_ea.anchor(_pn, _money(nmb))}</div>
          <div style="color:#5b6673;font-size:.82em">reference-case net
            monetary benefit (pooled),
            {_esc_econ(str(_g(rc, 'strategy', '') or 'reference case'))}</div>
          <div style="color:#8a94a3;font-size:.78em">{icer_sub}</div>
          <div><span class="econ-badge">UNRESOLVED</span></div>
        </div>
        <div style="flex:1;min-width:260px;display:grid;
             grid-template-columns:1fr 1fr;gap:10px"{_ea.BLOCK}>{grid}</div>
      </div>
      {psa_line}
      <div style="margin-top:10px;font-size:.84em;color:#42505f">
        <strong>Standardized pathways: {n_std if n_std is not None else 'n/a'},
        each UNRESOLVED and not totaled.</strong> Their sum is not stated: a
        total across unresolved pathway values is not a quantity. This is a <strong>different quantity</strong> from the
        reference-case NMB above: the reference case pools overlapping findings
        and charges each condition one cost of illness, while the pathway sum
        adds the standardized pathways individually, before pooling. Both are
        genome-specific and both are correct. They are never summed or
        differenced.</div>
      <div style="margin-top:8px;font-size:.8em;color:#5b6673"{_ea.INPUT}>
        Perspective {_esc_econ(str(_g(meta, 'perspective', '') or 'n/a'))} &middot;
        threshold {_money(_g(rc, 'wtp'))}/QALY &middot;
        horizon {_g(rc, 'horizon_years') or 0:g} yr &middot;
        discount {(_g(rc, 'discount_rate') or 0) * 100:g}%. Modeled
        consequences under stated assumptions &mdash; not observed savings, not
        a reimbursement determination.</div>
      {_parts["pooled_state"]}
    </div>"""


def _years(h) -> str:
    """A horizon in years as printed, or "its own horizon" when the model did not say."""
    return f"{float(h):g} years" if isinstance(h, int | float) and h > 0 else "its own horizon"


def _horizon_clause(pooled_h, sheet_h) -> str:
    """The intro's horizon clause: the pooled disease model's, and the curated items' when the sheet shows them."""
    if sheet_h is None:
        return f"the pooled disease model, {_years(pooled_h)}"
    if _years(pooled_h) == _years(sheet_h):
        return f"the pooled disease model and the curated items below, {_years(pooled_h)}"
    return (f"the pooled disease model, {_years(pooled_h)}; the curated items below, "
            f"{_years(sheet_h)}")


def _public_curated_note(econ) -> str:
    """A public sheet's replacement for the curated per-finding table: its
    constants have no registered source, so only the findings reported
    without a dollar figure are listed, each with its reason (release pass 3,
    2026-09-28)."""
    # (release review, 2026-09-28: the per-finding list repeated pages 2 and
    # 4 and carried trait labels -- an APOE e4 risk label, addiction and
    # wellness panel rows -- that no economic result uses, about named public
    # donors; every finding is classed, with its reason, on those pages)
    return ('<p style="color:#667;font-size:.86em">Every finding without a dollar '
            'figure is classed, with its reason, on pages 2 and 4. The curated '
            'per-finding figures are not counted here; each one the audit refused is '
            'listed on page 4 under HYPOTHETICAL, labeled hypothetical, based on '
            'assumptions, and added to no total (owner, 2026-10-21).</p>')


def _research_block(payload) -> str:
    """The "Research models (not clinically supported)" section (project, Phase 9), from the payload's `research_models`: after the
    canonical block, before the curated items. A section that cannot be built says so and the sheet is still written."""
    if payload is None:
        return ""
    try:
        from report.pages.economics.research_models import render_research_models_section
        return render_research_models_section(getattr(payload, "research_models", None) or {})
    except Exception as e:      # never a blank sheet, never silent
        import logging
        logging.getLogger(__name__).warning("research-models section not built: %s: %s", type(e).__name__, e)
        return (f'<p class="disc">The research-models section could not be built ({_esc_econ(type(e).__name__)}); the '
                f'research values are in economics-payload.json.</p>')


def _audit_block(payload) -> str:
    """The model-audit appendix (`report.pages.model_audit`), after the research models: the complete private record prints every figure the
    public sheets and the main report's appendix print (project, 2026-12-02: each model-audit figure shown, labeled, in no total)."""
    entries = ((getattr(payload, "model_audit", None) or {}).get("entries") or ()) if payload is not None else ()
    if not entries:
        return ""
    from report.pages.model_audit import render_model_audit_appendix
    return render_model_audit_appendix(entries)


def render_economic_analysis_html(econ: Mapping[str, Any], file_label: str = "",
                                  payload=None) -> str:
    """Standalone economic-impact sheet (economic_analysis.html).

    `payload` is the report payload. When supplied, the genome-specific
    reference case is rendered above the curated subset; when absent the
    sheet degrades to its previous shape rather than inventing figures.
    """
    _canon = _canonical_econ_block(payload)
    _research = _research_block(payload) + _audit_block(payload)
    # THE HORIZONS THE MODELS RAN ON, NOT A WORD TYPED HERE (review Q10): the
    # intro said "ten years" whatever horizon was in force.
    _rc_h = getattr(getattr(payload, "reference_case", None), "horizon_years", None)
    _sheet_h = (econ or {}).get("horizon_years")
    _pooled_h = _rc_h if isinstance(_rc_h, int | float) and _rc_h else _sheet_h
    _bw_clause = "" if _public_input() else " (and on blood-work results, where supplied)"
    # THE NUMBER LEADS (project, release pass 3, 2026-09-28): five pages -- the
    # headline value with its decision and terms, every result in one ranked
    # table, the headline's calculation, what was not monetized, and why the
    # result is auditable -- then this sheet's detailed record, unchanged
    _pages = ""
    if payload is not None:
        try:
            from report.economic_opportunity import (
                render_economic_opportunity,
                render_hypothetical_value,
            )
            _pages = render_economic_opportunity(payload, file_label,
                                                 public=_public_input())
            # THE VALUE CHART ON EVERY REPORT (project, 2026-10-21): a genome
            # with no economic results still gets it, with its "none" lines
            if not _pages.strip():
                _pages = render_hypothetical_value(payload, standalone=True)
        except Exception as _pe:          # never silent, never a blank sheet
            _pages = (f'<p class="disc">The summary pages could not be built '
                      f'({_esc_econ(type(_pe).__name__)}); the detailed record '
                      f'follows.</p>')
    # A PUBLIC REPORT CARRIES NO UNSOURCED FIGURE (release pass 3): the curated
    # per-finding table's constants have no registered source, so a public
    # run shows only its list of findings reported without a figure
    _public_sheet = _public_input() and payload is not None
    if not econ or not econ.get("available"):
        # NOT "no modeled items" (audit 2026-09-27): this sheet's curated
        # subset is empty, while the decision models above may value the
        # findings; saying the profile had nothing modeled contradicted them
        body = ("<p>No curated personal-sheet items for this profile. The "
                "findings are valued, or given their reason, by the decision "
                "models above; this sheet's curated subset adds nothing to "
                "them.</p>"
                # The findings reported without a figure are still listed:
                # an empty sheet must not hide what was declined, and why.
                + _render_not_monetized_html((econ or {}).get("not_monetized")))
    else:
        from report import econ_anchor as _ea
        conf_col = {"high": "#1a7f37", "moderate": "#8a6100", "low": "#8a94a3"}
        # P6: each item's figures are anchored to its canonical NMB result,
        # built by the one converter the canonical set uses.
        _ient = {id(i): _ea.personal_item_entity(i) for i in econ["items"]}
        rows = ""
        for i in econ["items"]:
            c = conf_col.get(i["confidence"], "#8a94a3")
            net_col = "#1a7f37" if i["net"] >= 0 else "#b3261e"
            _e = _ient[id(i)]
            rows += f"""
            <tr{_ea.row(_e)}>
              <td><strong>{_esc_econ(i['finding'])}</strong>
                  <div style="color:#8a94a3;font-size:.82em">{_esc_econ(i['category'])} ·
                  <span class="econ-badge">UNRESOLVED</span> ·
                  <span style="color:{c}">{_esc_econ(i['confidence'])} confidence</span></div>
                  <div style="color:#9aa4b0;font-size:.78em"{_ea.INPUT}>{_esc_econ(i['basis'])}</div></td>
              <td style="text-align:right;font-variant-numeric:tabular-nums">{_ea.anchor(_e, _money(i['avoided']), component="COST_AVERTED")}</td>
              <td style="text-align:right;font-variant-numeric:tabular-nums">{i['qaly']:g}<br>
                  <span style="color:#8a94a3;font-size:.8em">{_ea.anchor(_e, _money(i['qaly_value']), component="QALY_VALUE")}</span></td>
              <td style="text-align:right;font-variant-numeric:tabular-nums;color:#8a6100">{_ea.anchor(_e, _money(i['intervention']), component="INTERVENTION_COST")}</td>
              <td style="text-align:right;font-variant-numeric:tabular-nums;font-weight:700;color:{net_col}">{_ea.anchor(_e, _money(i['net']))}</td>
            </tr>"""

        # SVG contribution chart — net value per finding (green +, red −)
        chart = ""
        ch_items = [i for i in econ["items"] if i["net"]]
        if ch_items:
            maxabs = max(abs(i["net"]) for i in ch_items) or 1
            barW, rowH, midX = 260, 26, 250
            svg_rows = ""
            for idx, i in enumerate(ch_items):
                y = idx * rowH + 4
                w = barW * abs(i["net"]) / maxabs
                col = "#2fae57" if i["net"] >= 0 else "#e0524a"
                x = midX if i["net"] >= 0 else midX - w
                lab = (i["finding"][:34] + "…") if len(i["finding"]) > 35 else i["finding"]
                svg_rows += (
                    f'<text x="{midX-8}" y="{y+15}" font-size="10.5" fill="#33404d" '
                    f'text-anchor="end">{_esc_econ(lab)}</text>'
                    f'<rect x="{x:.0f}" y="{y}" width="{w:.0f}" height="16" rx="3" fill="{col}"/>'
                    f'<text x="{(x+w+5) if i["net"]>=0 else (x-5):.0f}" y="{y+13}" font-size="10" '
                    f'fill="{col}" text-anchor="{"start" if i["net"]>=0 else "end"}">'
                    f'{_ea.anchor(_ient[id(i)], _money(i["net"]), tag="tspan")}</text>')
            H = len(ch_items) * rowH + 10
            # THE CHART STATES ITS BARS' STATE. Each bar is a canonical figure;
            # the badges sat in the table below it, not beside the bars.
            _cents = [_ient[id(i)] for i in ch_items]
            _clabels = sorted({_ea.state_label(e) for e in _cents if e})
            _cstate = (f' &middot; <span class="econ-badge">each '
                       f'{_esc_econ(_clabels[0])}</span>'
                       if len(_clabels) == 1 else "")
            chart = (
                f'<div style="margin:14px 0"{_ea.row(*_cents)}{_ea.BLOCK}>'
                f'<div style="font-weight:700;color:#12467a;'
                f'margin-bottom:4px">Net value by finding{_cstate}</div>'
                f'<svg viewBox="0 0 560 {H}" width="100%" style="max-width:640px" '
                f'xmlns="http://www.w3.org/2000/svg">'
                f'<line x1="{midX}" y1="0" x2="{midX}" y2="{H}" stroke="#dbe3ec"/>{svg_rows}</svg></div>')

        top_prev = (f'<div style="color:#8a94a3;font-size:.82em;margin-top:6px">'
                    f'Largest avoidable cost: <strong>{_esc_econ(econ.get("top_preventable",""))}</strong></div>'
                    if econ.get("top_preventable") else "")
        from report.payload import calculated_sums_of
        body = f"""
        {chart}
        <p style="color:#5b6673;font-size:.86em;margin:10px 0 4px">
          Each item below is shown with its own values and its own state. None
          is headline-eligible. Their sum is shown under the table, marked: a
          sum across these items is not a quantity this engine can qualify.</p>
        {_render_adherence_basis_html(econ)}
        {_render_not_monetized_html(econ.get("not_monetized"))}
        {top_prev}
        <table style="width:100%;border-collapse:collapse;font-size:.9em;margin-top:8px">
          <thead><tr style="background:#f7f9fb;text-align:right">
            <th style="text-align:left;padding:8px 10px">Finding</th>
            <th style="padding:8px 10px">Cost avoided</th>
            <th style="padding:8px 10px">QALY (value)</th>
            <th style="padding:8px 10px">Intervention</th>
            <th style="padding:8px 10px">Net value</th></tr></thead>
          <tbody>{rows}</tbody>
        </table>
        {_calculated_sums_html(calculated_sums_of(econ))}"""

    _curated_block = (_public_curated_note(econ) if _public_sheet else f"""<div class="disc">⚠️ <strong>Illustrative model, not financial or medical advice.</strong>
Figures use population-average cost-of-illness and risk-reduction estimates applied to the
SUBSET of records this sheet monetizes; individual outcomes vary widely. Quality-of-life gains
are monetized at the standard ${econ.get('value_per_qaly', VALUE_PER_QALY):,}/QALY threshold. Not a
guarantee of savings.
<div style="margin-top:6px"><strong>Curated per-finding items only:
{_esc_econ(econ.get('scope_disclosure', ''))}</strong>
{"The decision models value the findings separately, by category, above this box. " if payload is not None and getattr(payload, "modeled_total", None) else ""}On this sheet most findings are reported without a dollar figure (see “Reported without a
dollar figure” below), so its items can be identical for two people with very different
genomes and must not be read as a person-specific valuation.</div></div>
<h2 style="margin:22px 0 2px;font-size:1.15em">Additional individual-health model outputs</h2>
<p style="color:#667;font-size:.86em;margin:0 0 4px">Items from the curated
per-finding table, each UNRESOLVED: their constants have no registered source. They are a
different quantity from the reference case above, over a much narrower record
set, and are never summed with it or with each other.</p>
{body}""")
    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Economic-Impact Analysis{(' — ' + _esc_econ(file_label)) if file_label else ''}</title>
<style>
body{{font-family:-apple-system,"Segoe UI",Roboto,sans-serif;color:#1a1f26;max-width:1000px;
 margin:24px auto;padding:0 16px;line-height:1.5}}
h1{{font-size:1.7em;border-bottom:2px solid #12467a;padding-bottom:6px;color:#12467a}}
td,th{{padding:8px 10px;border-bottom:1px solid #eef1f4;vertical-align:top}}
.disc{{background:#fff8e6;border:1px solid #f0e0b0;border-radius:8px;padding:10px 14px;
 font-size:.85em;color:#6a5b2a;margin:12px 0}}
</style></head><body>
{_pages}
<h1>Economic-Impact Analysis{": detailed model record" if _pages else ""}</h1>
<p style="color:#667">A model of the economic impact of acting on the genomic results in
this report{_bw_clause}: quality-of-life gains valued at the stated threshold, less the change
in healthcare cost. Each value keeps its own model's horizon (the carrier and lifetime
decision models run over a lifetime; {_horizon_clause(_pooled_h, None if _public_sheet else _sheet_h)}).</p>
{_canon}
{_research}
{_curated_block}
<p style="color:#5b6673;font-size:.8em;margin-top:16px">{_esc_econ("Research and educational use only; this is not medical, clinical or financial advice. Figures are modeled health-economic values, not cash, billing or actuarial values.") if _public_sheet else _esc_econ(econ.get('disclaimer',''))}</p>
</body></html>"""
