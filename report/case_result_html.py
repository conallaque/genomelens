# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HTML for a case result (`econ.case_result.run_case`).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Self-contained: no external fonts, scripts or images, so it prints to PDF the
same way everywhere. Every string that came from a record is escaped; nothing
is interpolated into markup unescaped. It computes no figure: it formats the
result dict it is given.
"""
from __future__ import annotations

import html

from econ.parameters.params import price_year_label as _py_label

_E = html.escape

_CSS = """
:root{--ink:#1d2433;--mute:#5b6577;--line:#d6dae3;--bg:#fff;--soft:#f5f6f9;--warn:#fbf3e0;--warnline:#c9a24a}
@media (prefers-color-scheme:dark){:root{--ink:#e8ebf2;--mute:#a3acbe;--line:#3a4256;--bg:#14181f;--soft:#1c212b;--warn:#2a2415;--warnline:#8a6d2b}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
main{max-width:960px;margin:0 auto;padding:24px 16px 48px}
.notice{border:1px solid var(--warnline);background:var(--warn);padding:10px 12px;border-radius:6px;font-size:12.5px;margin-bottom:18px}
.notice p{margin:0 0 6px}.notice p:last-child{margin:0}
.kicker{letter-spacing:.08em;font-size:11px;color:var(--mute);text-transform:uppercase;margin:0}
h1{font-size:22px;line-height:1.25;margin:4px 0 6px}
h2{font-size:16px;margin:28px 0 8px;padding-top:6px;border-top:1px solid var(--line);break-after:avoid}
h3{font-size:14px;margin:20px 0 6px;break-after:avoid}
.sub{color:var(--mute);font-size:12.5px;margin:0 0 4px}
table{border-collapse:collapse;width:100%;margin:8px 0}
th,td{border:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{background:var(--soft);font-weight:600;font-size:12.5px}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
tr{break-inside:avoid}
tr.grp td{background:var(--soft);font-weight:600;font-size:12.5px}
.big{font-size:20px;font-weight:650}
.box{border:1px solid var(--line);background:var(--soft);border-radius:6px;padding:10px 12px;margin:10px 0}
.warn{border-color:var(--warnline);background:var(--warn)}
.chip{display:inline-block;padding:1px 7px;border-radius:10px;border:1px solid var(--line);font-size:11px;font-weight:600;white-space:nowrap}
.c-PROVIDED{background:#e3f1ff;color:#0b4a8a;border-color:#9cc6ee}
.c-PUBLISHED{background:#e3f6e6;color:#1b5e2a;border-color:#9bd0a4}
.c-PROXY{background:#fff0d9;color:#8a5200;border-color:#e7bf80}
.c-DERIVED{background:#ece8fb;color:#4a3a9c;border-color:#bdb2ee}
.c-ASSUMPTION{background:#fde6e6;color:#9a2222;border-color:#eaa7a7}
.c-MISSING{background:#eee;color:#444;border-color:#bbb}
.small{font-size:12px;color:var(--mute)}
.ok{color:#1b7a34;font-weight:600}.bad{color:#b3261e;font-weight:700}
code{font-family:ui-monospace,Menlo,monospace;font-size:12px}
.sheet,.sheet>tbody>tr>td,.sheet>tfoot>tr>td{border:0;padding:0;margin:0}
.sheet>tbody>tr{break-inside:auto}
.sheet>tfoot{display:table-footer-group}
.pagefoot{margin-top:28px;border-top:1px solid var(--line);padding-top:8px;font-size:11px;color:var(--mute)}
.pagefoot p{margin:0 0 4px}
@page{size:A4;margin:14mm}
@media print{
:root{--ink:#1d2433;--mute:#5b6577;--line:#d6dae3;--bg:#fff;--soft:#f5f6f9;--warn:#fbf3e0;--warnline:#c9a24a}
body{background:#fff;color:#1d2433}
main{max-width:none;padding:0}.notice{break-inside:avoid}
.pagefoot{margin-top:0;padding-top:2mm;color:#444;font-size:7pt;line-height:1.25}
}
"""

_CLS = {"PROVIDED": "PROVIDED", "PUBLISHED": "PUBLISHED", "PROXY": "PROXY",
        "DERIVED": "DERIVED", "MODEL ASSUMPTION": "ASSUMPTION",
        "MISSING · NOT IMPUTED": "MISSING"}

_DEFAULT_NOTICE = ("CONFIDENTIAL. Evaluation copy. Every economic figure here is "
                   "a modeled counterfactual, not a realized result.")


def _usd(x, *, signed: bool = False) -> str:
    if x is None:
        return "n/a"
    if round(x) == 0:
        return "$0"
    sign = "−" if x < 0 else ("+" if signed else "")
    return f"{sign}${abs(x):,.0f}"


def _notice(text: str) -> str:
    paras = [p.strip() for p in (text or _DEFAULT_NOTICE).split("\n\n") if p.strip()]
    return '<div class="notice">' + "".join(f"<p>{_E(p)}</p>" for p in paras) + "</div>"


def _chip(category: str, provider: str) -> str:
    label = (f"{provider.upper()}-PROVIDED FACT" if category == "PROVIDED"
             else category)
    return f'<span class="chip c-{_CLS.get(category, "MISSING")}">{_E(label)}</span>'


def _result_section(r: dict) -> str:
    p, h = r["pathway"], r.get("headline")
    head = ("<h2 id=\"result\">1. Result</h2>"
            f"<p>{_E(p['label'])}</p>"
            f"<p class=\"small\"><b>Comparator.</b> {_E(p['comparator'])} "
            f"<b>Intervention.</b> {_E(p['intervention'])} "
            f"It is {_E(p['kind'])}.</p>")
    if r["status"] == "not_computed" and h is None:
        return head + (
            '<div class="box warn"><p class="big">No incremental value computed</p>'
            f"<p>{_E(r['reason'])}</p>"
            f"<p class=\"small\">Engine code: <code>{_E(r['code'])}</code>. "
            "The finding is not discounted or dismissed; the model does not "
            "value an earlier start in this situation.</p></div>")
    if r["status"] == "not_computed":               # zero by construction
        return head + (
            '<div class="box warn"><p class="big">Net monetary benefit: $0 '
            "(zero by construction)</p>"
            f"<p>{_E(r['reason'])}</p>"
            '<p class="small">Incremental QALYs, incremental cost and the ICER '
            "are not computed and are not shown as zero.</p></div>")
    ic = h["icer"]
    icer_cell = (f"<b>{_usd(ic['icer'])} per QALY</b>" if ic["icer"] is not None
                 else "<b>No ratio reported</b>")
    rows = [
        ("Incremental health benefit", f"{h['incremental_qaly']:.4f} QALYs"),
        (f"Incremental cost, {_py_label()} (includes one counseling visit)",
         _usd(h["incremental_cost_2019"], signed=True)),
        (f"Net monetary benefit at ${h['wtp']:,.0f} per QALY",
         f"<b>{_usd(h['nmb'])}</b>"),
        ("ICER: incremental cost per QALY gained", icer_cell),
        ("Modeled delay in kidney failure", f"{h['delay_years']:.2f} years"),
        ("Evidence status", _E(f"{h['evidence_tier']} ({h['evidence_status'].lower()})")),
        ("Evidence-supported value",
         _usd(h["evidence_supported_value"]) if h["evidence_supported_value"] is not None
         else "<b>Not summed.</b> " + _E(str(h.get("evidence_supported_value_not_summed") or ""))),
    ]
    body = "".join(f"<tr><th>{_E(a)}</th><td>{b}</td></tr>" for a, b in rows)
    return head + (
        f"<table>{body}</table>"
        '<div class="box warn"><p><b>Not a realized saving.</b> This is a modeled '
        "counterfactual of earlier RAAS blockade against usual care. It does not "
        "establish that earlier treatment would produce this outcome for this "
        "patient. The net monetary benefit values QALY gains at the threshold "
        "above and subtracts cost; it is not cash, not a saving to any payer and "
        "not a price.</p></div>"
        f'<div class="box"><p><b>The ICER.</b> {_E(ic["meaning"])} '
        f"Verdict by the engine's rule: {_E(ic['verdict'])}.</p>"
        f'<p class="small">{_E(ic["scope_note"])} {_E(ic["same_evidence_as_nmb"])}</p></div>'
        + _uncertainty_html(r.get("uncertainty")))


def _uncertainty_html(u: dict | None) -> str:
    """The uncertainty the model supports, and what it does not establish. It
    formats the block `econ.case_result.uncertainty_block` returns and computes
    nothing; no interval is drawn from the one-way ranges."""
    if not u:
        return ""
    head = '<h3 id="uncertainty">Uncertainty: what the model supports</h3>'
    if not u.get("available"):
        return head + f'<div class="box warn"><p>{_E(u.get("reason") or "")}</p></div>'
    rd, tr = u["readings"], u["trial_interval_one_way"]
    be, pb = u["break_even_hazard_ratio"], u["p_hazard_ratio_below_1"]
    readings = (
        "<table><tr><th>Reading of the trial's hazard ratio</th>"
        '<th class="n">Net monetary benefit</th></tr>'
        f"<tr><td>Base: slower progression, carried to kidney failure "
        f"(the headline)</td><td class=\"n\">{_usd(rd['base_progression'])}</td></tr>"
        f"<tr><td>Lower bound: effect only until usual care would start, no "
        f"carry-over</td><td class=\"n\">{_usd(rd['lower_bound_no_carry_over'])}</td></tr>"
        "</table>")
    bounds = "".join(
        f"<tr><td>{_E(b['label'])}</td><td class=\"n\">{b['hazard_ratio']:g}</td>"
        f"<td class=\"n\">{_usd(b['nmb'])}</td></tr>" for b in tr["rows"])
    one_way = "".join(
        f"<tr><td>{_E(x['case'])}</td><td class=\"n\">{_usd(x['nmb'])}</td></tr>"
        for x in u["one_way_sensitivity"]["rows"])
    nots = "".join(f"<li>{_E(t)}</li>" for t in u["not_established"])
    be_txt = (f"{be['value']:g}" if be["value"] is not None else "not defined")
    return (
        head
        + f"<p>{_E(rd['text'])}</p>" + readings
        + f"<p>{_E(tr['text'])}</p>"
        + "<table><tr><th>Hazard ratio taken</th>"
          '<th class="n">Value</th><th class="n">Net monetary benefit</th></tr>'
        + bounds + "</table>"
        + f"<p><b>{_E(u['sign']['text'])}</b></p>"
        + f"<p><b>Break-even hazard ratio {be_txt}.</b> {_E(be['text'])}</p>"
        + (f"<p><b>P(hazard ratio below 1): {pb['trial_interval']:.2f}</b> under the "
           f"trial's interval, {pb['bayesian_synthesis']:.2f} under the Bayesian "
           f"synthesis. {_E(pb['text'])}</p>")
        + '<div class="box warn"><p><b>Not established, and not reported.</b></p>'
          f"<ul>{nots}</ul></div>"
        + "<details open><summary>One-way sensitivity, each row varying one input "
          "(engine dollars)</summary>"
          '<table><tr><th>Case</th><th class="n">Net monetary benefit</th></tr>'
        + one_way + "</table>"
        + f'<p class="small">{_E(u["one_way_sensitivity"]["text"])}</p></details>')


def _proteinuria_section(r: dict) -> str:
    p = r["proteinuria"]
    return ('<h2 id="proteinuria">2. Proteinuria status</h2>'
            f'<div class="box"><p><b>{_E(p["title"])}</b></p><p>{_E(p["text"])}</p></div>')


def _timing_section(r: dict) -> str:
    pt = r.get("payer_timing")
    if not pt:
        return ('<h2 id="timing">3. Payer timing</h2><p class="small">Not computed: '
                "there is no incremental value to spread over time.</p>")
    rows = "".join(
        f"<tr><td>{_E(x['label'])}</td>"
        f"<td class=\"n\">{_usd(x['discounted_2019'], signed=True)}</td>"
        f"<td class=\"n\">{_usd(x['undiscounted_2019'], signed=True)}</td></tr>"
        for x in pt["rows"])
    c = pt["convention"]
    return (
        '<h2 id="timing">3. Payer timing: cumulative difference in health-care spending</h2>'
        f"<p>{_E(pt['sign'])} Stated in {_E(pt['unit'])}.</p>"
        "<table><tr><th>Horizon from identification</th>"
        '<th class="n">Discounted (3% present value)</th>'
        '<th class="n">Undiscounted (constant dollars)</th></tr>'
        f"{rows}</table>"
        f"<p><b>Discounted.</b> {_E(c['discounted'])}<br>"
        f"<b>Undiscounted.</b> {_E(c['undiscounted'])}<br>{_E(c['common'])}</p>"
        f"<p>Discounted: {_E(pt['pattern']['discounted'])} "
        f"Undiscounted: {_E(pt['pattern']['undiscounted'])}</p>"
        f'<p class="small">{_E(pt["costs_basis"])} {_E(pt["not_a_saving"])} '
        "The table shows the net of all modeled flows (earlier and longer "
        "treatment and pre-failure care, kidney-failure care incurred later or "
        "not at all within the horizon); it does not separate them.</p>")


def _param_section(r: dict, provider: str) -> str:
    out = ['<h2 id="parameters">4. Every parameter and assumption</h2>',
           "<p>Patient facts, published evidence, proxy values, derived values and "
           "model assumptions, kept apart. A proxy is a measured value taken from "
           "another population, setting or state. A model assumption is a value no "
           "source gives.</p>",
           "<table><tr><th>Parameter</th><th>Value</th><th>Type</th><th>Role</th>"
           "<th>Source and note</th></tr>"]
    group = None
    for p in r["parameters"]:
        if p["group"] != group:
            group = p["group"]
            out.append(f'<tr class="grp"><td colspan="5">{_E(group)}</td></tr>')
        note = f'<br><span class="small">{_E(p["note"])}</span>' if p["note"] else ""
        out.append(
            f"<tr><td>{_E(p['label'])}</td><td>{_E(p['value'])}</td>"
            f"<td>{_chip(p['category'], provider)}</td><td>{_E(p['role'])}</td>"
            f"<td>{_E(p['source'])}{note}</td></tr>")
    out.append("</table>")
    return "".join(out)


def _not_computed_section(r: dict) -> str:
    rows = "".join(f"<tr><td>{_E(x['item'])}</td><td>{_E(x['status'])}</td>"
                   f"<td>{_E(x['text'])}</td></tr>" for x in r["not_computed"])
    return ('<h2 id="notcomputed">5. What this run does not compute</h2>'
            "<table><tr><th>Item</th><th>Status</th><th>What it means</th></tr>"
            f"{rows}</table>")


def _repro_section(r: dict) -> str:
    checks = "".join(
        f"<tr><td>{_E(c['name'])}</td><td>{'<span class=ok>passed</span>' if c['ok'] else '<span class=bad>FAILED</span>'}</td>"
        f"<td>{_E(c['detail'])}</td></tr>" for c in r.get("checks") or ())
    eng, hs = r["engine"], r["hashes"]
    chk = (f"<table><tr><th>Internal check</th><th>Result</th><th>Detail</th></tr>{checks}</table>"
           if checks else "")
    note = f'<p class="bad">{_E(eng["note"])}</p>' if eng.get("note") else ""
    return ('<h2 id="repro">6. Reproducibility</h2>' + chk +
            f"<p class=\"small\">Engine commit <code>{_E(eng['commit'])}</code> "
            f"({_E(eng['working_tree'])} working tree). Schema <code>{_E(r['schema'])}</code>. "
            f"Input SHA-256 <code>{_E(hs['inputs_sha256'])}</code>. "
            f"Result SHA-256 <code>{_E(hs['result_sha256'])}</code> "
            "(over the record and every figure above, not the commit or date). "
            "The same input on the same code gives the same hash.</p>" + note)


def _footer(text: str) -> str:
    """Markup for a footer printed on every page, or "". The project's restriction
    wording is printed verbatim, escaped and never altered.

    It lives in the `<tfoot>` of a wrapper table: a browser repeats a table
    footer at the bottom of every printed page and reserves its space, so the
    body can never run under it. A fixed-position box was tried first and was
    rejected: it is placed against the content area, not the sheet, and either
    clipped the last row of a table or, offset into the margin, landed at the
    TOP of every page but the first (seen in a rendered PDF)."""
    paras = [p.strip() for p in (text or "").split("\n\n") if p.strip()]
    if not paras:
        return ""
    return '<div class="pagefoot">' + "".join(f"<p>{_E(p)}</p>" for p in paras) + "</div>"


def render_case_html(result: dict, *, provider: str = "Partner",
                     prepared: str = "", notice: str = "", footer: str = "") -> str:
    """The case result as one self-contained HTML document. `notice` is printed
    at the top and `footer` on every printed page, both verbatim."""
    foot = _footer(footer)
    rec = result["record"]
    sub = " &middot; ".join(x for x in (
        f"Prepared {_E(prepared)}" if prepared else "",
        f"Case {_E(rec['label'])}",
        f"engine {_E(result['engine']['commit'])} ({_E(result['engine']['working_tree'])})",
        f"input {_E(result['hashes']['inputs_sha256'][:12])}",
        f"result {_E(result['hashes']['result_sha256'][:12])}") if x)
    head = ("<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">"
            f"<title>GenomeLens case result</title><style>{_CSS}</style></head><body>")
    main = "<main>" + "".join([
        _notice(notice),
        '<p class="kicker">GenomeLens case result</p>',
        "<h1>X-linked Alport (COL4A5): earlier identification and RAAS blockade</h1>",
        f'<p class="sub">{sub}</p>',
        _result_section(result), _proteinuria_section(result),
        _timing_section(result), _param_section(result, provider),
        _not_computed_section(result), _repro_section(result)]) + "</main>"
    if foot:
        main = ('<table class="sheet"><tbody><tr><td>' + main
                + "</td></tr></tbody><tfoot><tr><td>" + foot + "</td></tr></tfoot></table>")
    return head + main + "</body></html>"
