# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PRE-FREEZE ADDITIONS TO THE AUDIENCE EDITIONS (2026-10-23): action versus inaction, value by age, the validation record, a payer
budget-impact sketch and the genomics coverage panel. Each renders from the payload alone (the engine's own record), never from a
number computed here: a money figure is the payload's value, anchored, or sits in an ILLUSTRATIVE container that says so.
"""
from __future__ import annotations

from econ.parameters.params import price_year_label as _py_label
from econ.parameters.params import wtp_text as _wtp_text

from . import econ_anchor as _ea
from . import economic_opportunity as eo
from . import economic_views as V

_E = eo._esc
WTP = V.WTP


def lead(m: dict):
    """The item the charts show: the headline, else the first modeled value with a stored health and cost term."""
    h = m.get("headline")
    if h and h.get("dq") is not None and h.get("dc") is not None and h.get("ent") is not None:
        return h
    return next((i for i in m.get("items") or () if i["cls"] in (eo.PRIMARY, eo.STANDARDIZED) and i.get("ent") is not None
                 and i.get("dq") is not None and i.get("dc") is not None and i.get("value") is not None), None)


# ── action versus inaction ────────────────────────────────────────────────────────────────────────────────────────────────────
def action_inaction_html(m: dict, fig_no: int) -> str:
    """Acting on the finding against not acting, per person, in net monetary benefit: the health gain valued at the threshold, the
    change in cost, and what is left. Not acting is zero by definition (the comparator is the reference). The bars are drawn to scale
    from the stored terms; the numbers are in the table beside them, anchored."""
    h = lead(m)
    if h is None:
        return ""
    dq, dc, nmb = float(h["dq"]), float(h["dc"]), float(h["value"])
    gain = dq * WTP
    cost_counted = h.get("dc_counted", True) and not eo._person(h)
    bars = [("Health gain, valued at the threshold", gain, "#108061"),
            ("Change in cost (a saving counts for)" if dc < 0 else "Change in cost (counts against)", -dc if cost_counted else 0.0,
             "#2a78d6" if -dc >= 0 else "#8a2846"),
            ("Net monetary benefit of acting", nmb, "#41505c")]
    span = max(abs(b[1]) for b in bars) or 1.0
    W, rowh, left, right = 560, 40, 218, 24
    x0 = left + (W - left - right) * (0.5 if min(b[1] for b in bars) < 0 else 0.04)
    scale = (W - left - right) * (0.46 if min(b[1] for b in bars) < 0 else 0.92) / span
    out = [f'<svg viewBox="0 0 {W} {rowh * len(bars) + 46}" width="100%" role="img" aria-label="Acting against not acting, per person">']
    out.append(f'<line x1="{x0:.1f}" y1="6" x2="{x0:.1f}" y2="{rowh * len(bars) + 10}" stroke="#41505c" stroke-width="1.4"/>')
    out.append(f'<text x="{x0:.1f}" y="{rowh * len(bars) + 26}" font-size="10" fill="#5a6b74" text-anchor="middle">'
               'Not acting: zero, the reference</text>')
    for k, (lab, v, col) in enumerate(bars):
        y = 10 + k * rowh
        w = abs(v) * scale
        x = x0 if v >= 0 else x0 - w
        out.append(f'<text x="{left - 8}" y="{y + 16}" font-size="11" fill="#2b3440" text-anchor="end">{_E(lab)}</text>')
        out.append(f'<rect x="{x:.1f}" y="{y}" width="{max(w, 1.5):.1f}" height="24" rx="2" fill="{col}"/>')
    out.append("</svg>")
    tbl = ('<table class="ev-t" style="margin-top:6px"><colgroup><col style="width:46%"><col style="width:54%"></colgroup>'
           '<thead><tr><th>Term, acting against not acting</th><th style="text-align:right">Per person</th></tr></thead><tbody>'
           f'<tr><td>Health gain</td><td class="n">{_E(eo._dq_txt(h["dq"]))}</td></tr>'
           f'<tr><td>Change in cost</td><td class="n">{eo._dc_html(h)}</td></tr>'
           f'<tr><td>Net monetary benefit at {_wtp_text()} per QALY</td>'
           f'<td class="n">{_ea.anchor(h["ent"], eo._m(h["value"]))} <span class="er-badge">{_E(h["badge"])}</span></td></tr></tbody></table>')
    return (f'<div class="ev-fig"{_ea.row(h["ent"])}><div class="ev-figh"><h3>Acting on the finding against not acting</h3><span class="no">Figure {fig_no}</span></div>'
            + "".join(out) + tbl
            + f'<p class="ev-cap">{_E(str(h["finding"]))}: {_E(V.cap(V.ctx(h).get("intervention") or h.get("decision") or ""))}, against '
              f'{_E(str(h.get("comparator") or "its comparator"))}. End totals only: '
              + ("a transferred published result has no per-year course, and none is drawn."
                 if str((V.decision_record(m, h) or {}).get("model_basis") or "") == "PUBLISHED" else
                 "the per-year course, where the model keeps one, is in its record and is not drawn here.") + '</p></div>')


# ── value by age at identification ────────────────────────────────────────────────────────────────────────────────────────────
def value_by_age_html(m: dict, fig_no: int) -> str:
    """The lead decision's value if the carrier is identified at each age (the model run at every age), from the decision record's own
    series; the stated age marked. Axis numbers carry no currency sign: they are scale marks, not results."""
    h = lead(m)
    if h is None:
        return ""
    series = [(float(a), float(v)) for a, v in (V.decision_record(m, h).get("by_age") or ())]
    if len(series) < 3:
        return ""
    ages = [a for a, _ in series]
    vals = [v for _, v in series]
    lo, hi = min(0.0, min(vals)), max(vals)
    top = max(10000.0, hi) * 1.08
    W, H, L, R, T, B = 560, 200, 52, 14, 12, 34
    X = lambda a: L + (a - min(ages)) / ((max(ages) - min(ages)) or 1.0) * (W - L - R)
    Y = lambda v: H - B - (v - lo) / ((top - lo) or 1.0) * (H - T - B)
    step = 50000 if top > 120000 else 25000 if top > 60000 else 10000
    out = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" aria-label="Value by age at identification">']
    t = 0.0
    while t <= top:
        out.append(f'<line x1="{L}" y1="{Y(t):.1f}" x2="{W - R}" y2="{Y(t):.1f}" stroke="#e3e8ec"/>'
                   f'<text x="{L - 5}" y="{Y(t) + 3.5:.1f}" font-size="9.5" fill="#5a6b74" text-anchor="end">{t / 1000:,.0f}k</text>')
        t += step
    for a in range(int(min(ages)) // 10 * 10, int(max(ages)) + 1, 10):
        if min(ages) <= a <= max(ages):
            out.append(f'<text x="{X(a):.1f}" y="{H - B + 14}" font-size="9.5" fill="#5a6b74" text-anchor="middle">{a}</text>')
    pts = " ".join(f"{X(a):.1f},{Y(v):.1f}" for a, v in series)
    out.append(f'<polyline points="{pts}" fill="none" stroke="#108061" stroke-width="2"/>')
    age = eo.standardized_age(m.get("sc") or {})
    if age:
        a_ = float(age)
        near = min(series, key=lambda s: abs(s[0] - a_))
        out.append(f'<circle cx="{X(near[0]):.1f}" cy="{Y(near[1]):.1f}" r="4.5" fill="#fff" stroke="#108061" stroke-width="2"/>'
                   f'<text x="{X(near[0]):.1f}" y="{Y(near[1]) - 9:.1f}" font-size="10" fill="#108061" text-anchor="middle" '
                   f'font-weight="700">age {near[0]:g}, this report</text>')
    out.append(f'<text x="{W - R}" y="{H - 2}" font-size="9.5" fill="#5a6b74" text-anchor="end">Age at identification, years</text>'
               f'<text x="10" y="{T + (H - T - B) / 2:.0f}" font-size="9.5" fill="#5a6b74" text-anchor="middle" '
               f'transform="rotate(-90 10 {T + (H - T - B) / 2:.0f})">NMB, thousands of USD</text></svg>')
    return (f'<div class="ev-fig"><div class="ev-figh"><h3>The same decision, by age at identification</h3><span class="no">Figure {fig_no}</span></div>'
            + "".join(out)
            + '<p class="ev-cap">'
            + "The model is run at each age from the published inputs."
            + ' The curve is the value of the decision per person if the finding were made at that age.</p></div>')


# ── the validation record ────────────────────────────────────────────────────────────────────────────────────────────────────
def _usd(x: float) -> str:
    """Source-quoted money, written 'N USD' (a quotation, never an engine result)."""
    return f"{x:,.0f} USD".replace("-", "−")


def validation_html(payload) -> tuple:
    """What the engine's models have been checked against, at the strength each check has (econ/validation_record.py), from the payload."""
    ec = getattr(payload, "external_checks", None) or {}
    if not ec:
        return "", ""
    c = ec.get("counts") or {}
    tiles = "".join(f'<div class="ev-stat"><span class="v">{v}</span><span class="k">{_E(k)}</span></div>' for v, k in (
        (c.get("printed_arithmetic_recomputed", 0), "published table recomputed from its printed totals"),
        (c.get("reproduced_against_source_outputs", 0), "model reproduces its source's printed outputs"),
        (c.get("cross_checked_against_a_model_by_others", 0), "model cross-checked against a model by others"),
        (c.get("externally_validated_against_observed_outcomes", 0), "models externally validated against observed outcomes")))
    tr = (ec.get("published_comparisons") or [{}])[0]

    def _cell(x: dict) -> str:
        if x.get("nmb_at_wtp") is None:
            return '<td class="n">none: the optimal strategy is the reference</td>'
        return (f'<td class="n">{_usd(x["nmb_at_wtp"])}<span class="s">{x["dqaly"]:+.3f} QALYs, {x["dcost_2019"]:+,.0f} USD (2019, as printed)</span></td>'
                .replace("-", "−"))

    rows_t = "".join(
        f'<tr><td><b>{_E(r["gene"])}</b><span class="s">{_E(r["optimal"])}</span></td>'
        f'{_cell(r["against_next_efficient"])}{_cell(r["against_least_intensive"])}</tr>' for r in tr.get("rows") or ())
    hf = (ec.get("reproductions") or [{}])[0]
    rows_h = "".join(
        f'<tr><td>{_E(r["quantity"])}</td><td class="n">{r["published"]:,.3f}</td><td class="n">{r["reproduced"]:,.3f}</td>'
        f'<td class="n">{r["difference_percent"]:+.2f}%</td></tr>' for r in hf.get("rows") or ())
    cc = (ec.get("cross_checks") or [{}])[0]
    rows_c = "".join(
        f'<tr><td><b>{_E(g)}</b></td><td class="n">{v["rank_correlation_of_incidence"]:.2f}</td>'
        f'<td class="n">{v["mean_abs_difference_points"]:.1f}</td><td class="n">{v["engine_higher_in"]} of {v["strategies"]}</td>'
        f'<td class="n">{v["published_dqaly_gain_best_strategy"]:+.3f} / {v["engine_dqaly_gain_same_strategy"]:+.3f}</td></tr>'
        for g, v in (cc.get("genes") or {}).items())
    mb = ec.get("model_basis") or {}
    first = (f'<div class="ev-stats" style="grid-template-columns:repeat(4,1fr)">{tiles}</div>'
             '<div class="er-h3">Secondary published-strategy comparison: colonoscopy schedules among known Lynch carriers</div>'
             '<table class="ev-t"><colgroup><col style="width:40%"><col style="width:30%"><col style="width:30%"></colgroup><thead><tr>'
             '<th>Gene and the source\'s optimal strategy (Kastrinos 2021, Table 2)</th>'
             '<th style="text-align:right">Net monetary benefit against the next efficient strategy</th>'
             '<th style="text-align:right">Net monetary benefit against the least intensive strategy</th></tr></thead>'
             f'<tbody>{rows_t}</tbody></table>'
             f'<p class="ev-cap">{_E(tr.get("reading") or "")}</p>'
             '<div class="er-h3">The engine\'s own model, set beside it</div>'
             '<table class="ev-t"><colgroup><col style="width:16%"><col style="width:20%"><col style="width:22%"><col style="width:18%">'
             '<col style="width:24%"></colgroup><thead><tr><th>Gene</th><th style="text-align:right">Rank correlation</th>'
             '<th style="text-align:right">Mean gap, points</th><th style="text-align:right">Engine higher</th>'
             f'<th style="text-align:right">QALYs: source / engine</th></tr></thead><tbody>{rows_c}</tbody></table>'
             f'<p class="ev-cap">{_E(cc.get("reading") or "")}</p>')
    # COMPARED WITH OBSERVED OUTCOMES (A5, 2026-11-23; review Q6): each comparison the outcome-targets ledger records, with its
    # result as found; the ledger's test recomputes them, and none is tuned toward its target
    obs = ec.get("observed_outcomes") or []
    rows_o = "".join(f'<tr><td><b>{_E(r["label"])}</b><span class="s">{_E(r["source"])}</span></td><td>{_E(r["target"])}</td>'
                     f'<td>{_E(r["model"])}</td><td><b>{_E(r["result"])}</b></td></tr>' for r in obs)
    obs_html = ('<div class="er-h3">Compared with observed outcomes, recorded as found and never tuned</div>'
                '<table class="ev-t"><colgroup><col style="width:30%"><col style="width:30%"><col style="width:28%"><col style="width:12%">'
                '</colgroup><thead><tr><th>Model output, and the source of the target</th><th>Observed target</th><th>The model</th>'
                f'<th>Result</th></tr></thead><tbody>{rows_o}</tbody></table>') if obs else ""
    second = ('<div class="er-h3">A model that reproduces its source</div>'
              '<table class="ev-t"><colgroup><col style="width:58%"><col style="width:14%"><col style="width:14%"><col style="width:14%">'
              '</colgroup><thead><tr><th>Quantity (de Graaff 2017, hemochromatosis)</th><th style="text-align:right">Published</th>'
              f'<th style="text-align:right">Reproduced</th><th style="text-align:right">Gap</th></tr></thead><tbody>{rows_h}</tbody></table>'
              f'<p class="ev-cap">{_E(hf.get("reading") or "")}</p>' + obs_html +
              '<div class="er-h3">Which values rest on a published model</div>'
              f'<p class="er-p">{_E(mb.get("statement") or "")}</p>'
              '<div class="er-note"><b>Not established.</b> No model here has been validated against observed outcomes in a population'
              + (': each comparison above misses, or is only consistent with a comparator that is not the same construct. ' if obs else '. ')
              + 'A cross-check shows how two models agree, not which is right; a reproduction shows the arithmetic matches the source, '
              'not that the source\'s model predicts well.</div>')
    return first, second


# ── payer budget-impact sketch ───────────────────────────────────────────────────────────────────────────────────────────────
def budget_html(m: dict) -> str:
    """Per 1,000 members who each have this finding, the lead's own stored terms times 1,000: an illustration of scale, not a forecast,
    not this genome's value, and carrying no carrier rate (none is stored, and none is invented)."""
    h = lead(m)
    if h is None or not h.get("dc_counted", True) or eo._person(h):
        return ""
    n = 1000
    dq, dc, nmb = float(h["dq"]) * n, float(h["dc"]) * n, float(h["value"]) * n
    verb = "saves" if dc < 0 else "adds"
    return (f'<div{_ea.ILLUSTRATIVE_SCALE}><div class="er-h3">Budget-impact sketch, per 1,000 members who each have this finding</div>'
            '<p class="er-p"><b>ILLUSTRATION:</b> the lead value\'s own stored terms, multiplied by 1,000 members. It is a scale for a payer to '
            'reason with, not a forecast and not this genome\'s value. It rests on one assumption, that every member has the finding. The lead '
            'value is already per carrier (a carrier prevalence used to restate a published result is part of that value); the sketch applies no '
            'carrier rate, uptake, adherence or time-to-budget. The model\'s perspective, horizon and discounting are the lead value\'s own, '
            'and a lifetime, discounted total is not an annual budget.</p>'
            '<table class="ev-t"><colgroup><col style="width:60%"><col style="width:40%"></colgroup><thead><tr><th>Per 1,000 members with '
            f'the finding</th><th style="text-align:right">Illustrative total</th></tr></thead><tbody>'
            f'<tr><td>Health gain</td><td class="n">{dq:+,.1f} QALYs</td></tr>'
            f'<tr><td>Change in health-care cost (the model {verb} money over its horizon, discounted; a total, not an annual budget)</td>'
            f'<td class="n">{eo._m(dc)}</td></tr></tbody></table>'
            f'<p class="ev-cap">{_E(str(h["finding"]))}: {_E(V.cap(V.ctx(h).get("intervention") or h.get("decision") or ""))}. Costs in '
            f'{_py_label()}, discounted as the source model discounts them.</p></div>')


# ── the genomics coverage panel ──────────────────────────────────────────────────────────────────────────────────────────────
_STATE = {"CHECKED_NONE_FOUND": "Checked, none found", "PARTLY_CHECKED": "Partly checked", "NOT_CHECKED": "Not checked",
          "PATHOGENIC_MATCHED": "Pathogenic variant matched", "UNCERTAIN_ONLY": "Uncertain variant only",
          "NO_KNOWN_SITES": "No known sites in the table", "READS_SHOW_ALLELE": "Reads show an allele the callset did not call"}


def coverage_html(payload) -> str:
    """What this callset reads, gene by gene. These are whole-genome sequences: the sequencing reaches the genes, so what limits a statement
    about a gene is the CALLSET (a variants-only file records only where a person differs from the reference, so silence there is not
    evidence of a reference sequence). The panel names the genes the file does not settle and which of them the engine prices a decision
    for; the sample's gVCF (reference blocks) or a callable-regions file for it would settle them."""
    gc = getattr(payload, "gene_coverage", None) or {}
    genes = gc.get("genes") or []
    if not genes:
        return ('<p class="er-p">Gene-by-gene coverage was not read in this run (the ClinVar table was not loaded), so what this callset '
                'settles for each gene is not stated here.</p>')
    priced = set(gc.get("priced_decision_genes") or ())
    counts: dict = {}
    for g in genes:
        counts[g["state"]] = counts.get(g["state"], 0) + 1
    tiles = "".join(f'<div class="ev-stat"><span class="v">{counts.get(k, 0)}</span><span class="k">{_E(_STATE[k])}</span></div>'
                    for k in ("CHECKED_NONE_FOUND", "PARTLY_CHECKED", "NOT_CHECKED", "PATHOGENIC_MATCHED"))
    gaps = [g for g in genes if g["state"] in ("READS_SHOW_ALLELE", "PARTLY_CHECKED", "NOT_CHECKED")]
    gaps.sort(key=lambda g: (g["state"] != "READS_SHOW_ALLELE", g["gene"] not in priced, g["state"] != "NOT_CHECKED", g["gene"]))
    rows = "".join(
        f'<tr><td><b>{_E(g["gene"])}</b></td><td>{_E(_STATE[g["state"]])}</td>'
        f'<td class="n">{g["sites_read"]:,} of {g["pathogenic_sites"]:,}'
        + (f'<br><span class="ev-cap">VCF {int(g["sites_read_vcf"]):,} / BAM {int(g["sites_read_bam"]):,}</span>'
           if g.get("sites_read_bam") is not None else '') + '</td>'
        f'<td>{"a decision is priced for this gene" if g["gene"] in priced else "no priced decision"}</td></tr>' for g in gaps[:22])
    gain = [g for g in gaps if g["gene"] in priced]
    return (f'<div class="ev-stats" style="grid-template-columns:repeat(4,1fr)">{tiles}</div>'
            '<p class="er-p">These are whole-genome sequences, so the sequencing reaches these genes. What limits a statement about a gene is '
            'the callset: a variants-only file records only where a person differs from the reference, so silence in it is not evidence of a '
            'reference sequence. The count is of the American College of Medical Genetics (ACMG) secondary-findings genes. '
            '&ldquo;Checked, none found&rdquo; means most of the gene\'s <b>known</b> pathogenic sites were read, by an explicit call, a '
            'reference block or a callable-regions file, and none carries a pathogenic allele; a variant ClinVar has not yet classified is '
            'not covered.'
            + (' Where the file is silent, the alignment given with --bam read the site: at least 10 usable reads (mapping quality 50 or '
               'more; 20 reads for an insertion or deletion), at least half of them confidently placed, and no known pathogenic allele '
               'carried by 3 or more reads making 15% or more of them. &ldquo;VCF / BAM&rdquo; under a count says which source read it.'
               if gc.get("reads_available") else '') + '</p>'
            + ('<div class="er-h3">Genes this callset does not settle</div>'
               '<table class="ev-t"><colgroup><col style="width:14%"><col style="width:24%"><col style="width:24%"><col style="width:38%">'
               '</colgroup><thead><tr><th>Gene</th><th>State</th><th style="text-align:right">Known sites read</th><th>For the economic '
               f'engine</th></tr></thead><tbody>{rows}</tbody></table>'
               + (f'<p class="ev-cap">{len(gain)} of these {len(gaps)} genes have a decision the engine prices, so a finding there would '
                  'carry a modeled value that this callset cannot yet rule in or out. '
                  + ('The alignment\'s reads were asked too: a site they leave unread is thinly covered or poorly mapped there, and an allele they '
                     'show is not a finding until a variant caller or an accredited laboratory confirms it.'
                     if gc.get("reads_available") else
                     'The sample\'s gVCF with reference blocks, or a callable-regions file for it, settles each; no further sequencing '
                     'is needed.') + '</p>' if gaps else "")
               if gaps else '<p class="er-p">Every gene with known pathogenic sites in the table was read.</p>'))
