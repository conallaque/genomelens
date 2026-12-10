# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""uncertainty.html: the HEMA 2026 uncertainty outputs for the pooled reference case, in three layers (HEMA report 2, 6.3, Appendix A).

  Layer 1  plain-language summary   what the result means, in familiar terms (6.7)
  Layer 2  decision brief           what a decision maker needs: expected net benefit, the probability each option is best and the
                                    expected loss of choosing it, population EVPI, what is outside the analysis, scenarios (Table 6.1)
  Layer 3  technical report         the uncertainty assessment, curves across thresholds, stability, the deterministic comparison,
                                    correlations, the EVPI reconciliation and reassessment triggers

ONE SET OF NUMBERS. Every figure is formatted once (econ/hema.py) and every number printed in layers 1 and 2 also appears in layer 3;
tests/unit/test_uncertainty_report.py checks both. Nothing is computed here.

THE PROBABILITY LABEL (project, 2026-11-29, "fix ALL hidden values that are calculated"; this was a gate that printed "not stated" until then).
The probability that each option is best, the expected losses, EVPI and every statement built on them are probability claims about the pooled
result. They are always printed; when that result is not evidence-qualified (`uncertainty.probability_claims_qualified`, the predicate every
other economics page obeys) each block of them carries the provenance label "Calculated from published data" and its basis, beside the
figures. Expected net health benefit stays visible as a labeled model output, as net monetary benefit does.
"""
from __future__ import annotations

import html as _html

from core import provenance_labels as _pl
from econ.methods import hema as H
from report.components.provenance_label import label_html as _label_html

#: What the label's basis says on an unqualified pool (the same words `report.econ_anchor.PROBABILITY_BASIS` carries on the other pages).
_CLAIM_BASIS = "a simulation over the model's published and assumed inputs, on a pooled result that is not evidence-qualified; it is not a decision rule"

#: The pointer the other economics pages print beside their probability of cost-effectiveness, so a reader can find this page.
#: No numbers: the pages it sits on run a parity audit over every figure they print, and this sentence adds none.
DECISION_RULE_NOTE = ("A probability of cost-effectiveness is not a decision rule on its own. What could change this result, and "
                      "what is at stake if the choice made on current evidence turns out wrong, are set out on the uncertainty page.")
UNCERTAINTY_PAGE = "uncertainty.html"


def pointer_html() -> str:
    """The note with its link, for the main report's economics block and the economic analysis sheet."""
    return (f'<p class="econ-uncertainty-pointer" style="font-size:.86em;color:#42505f;margin:8px 0 0">'
            f'{_e(DECISION_RULE_NOTE)} <a href="{UNCERTAINTY_PAGE}">Open the uncertainty page</a>.</p>')

_CSS = """<style>
:root{--fg:#1f2328;--bg:#fff;--dim:#59636e;--line:rgba(128,128,128,.35);--warn:#9a6700;--band:rgba(128,128,128,.07)}
@media (prefers-color-scheme:dark){:root{--fg:#e6edf3;--bg:#0d1117;--dim:#9198a1;--line:rgba(200,200,200,.25);--warn:#d29922;--band:rgba(255,255,255,.05)}}
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;color:var(--fg);background:var(--bg);margin:0;padding:24px 16px;line-height:1.5}
main{max-width:980px;margin:0 auto}h1{font-size:1.5em;margin:0 0 4px}h2{font-size:1.2em;margin:28px 0 8px;border-bottom:1px solid var(--line);padding-bottom:4px}
h3{font-size:1.02em;margin:18px 0 6px}.dim{color:var(--dim);font-size:.92em}.layer{border:1px solid var(--line);border-radius:10px;padding:4px 16px 12px;margin:18px 0}
.tag{display:inline-block;font-size:.78em;border:1px solid var(--line);border-radius:10px;padding:1px 8px;margin-left:6px;color:var(--dim)}
table{border-collapse:collapse;width:100%;font-size:.9em;margin:6px 0 12px;display:block;overflow-x:auto}th,td{border:1px solid var(--line);padding:5px 8px;text-align:left;vertical-align:top}
th{background:var(--band)}.withheld{color:var(--warn)}ul{margin:6px 0 6px 20px;padding:0}
</style>"""


def _e(x) -> str:
    return _html.escape("" if x is None else str(x))


def _gate(qualified: bool, text: str) -> str:
    """A probability claim is always stated; on a pool that is not evidence-qualified its block carries the label (`_note`)."""
    return _e(text)


def _label(qualified: bool) -> str:
    return "" if qualified else _label_html(_pl.CALCULATED_FROM_PUBLISHED, _CLAIM_BASIS)


def _note(qualified: bool) -> str:
    """The label line above a block of probability claims on a pooled result that is not evidence-qualified; empty on a qualified one."""
    return "" if qualified else f"<p class='claim-note'>{_label(qualified)}</p>"


def _opt(o: str) -> str:
    return {"testing": "Testing and acting on the findings", "no_testing": "No testing"}.get(o, o)


_PLAIN_BY_CATEGORY = {
    "assumption": "some values in the model are judgments rather than measurements, and some were held fixed instead of varied",
    "transferability": "the evidence was gathered in other people, often of European ancestry, and is applied here to one person",
    "omission": "some effects are not counted, for example insurance consequences and time spent on care",
    "change_over_time": "the evidence can change, for example when a genetic variant is reclassified",
    "extrapolation": "only the next several years are counted, so effects further ahead are left out",
}


def layer1(h: dict, qualified: bool) -> str:
    pp, t = h["per_person"], h["text"]
    inhb = pp["mean_inhb_qalys"]
    gain = H.fmt_healthy_days(abs(inhb))
    verb = "gain" if inhb >= 0 else "lose"
    lead = (f"On average, testing and acting on the findings is expected to {verb} {gain} for each person tested, after "
            f"allowing for the health that the same money could have bought if spent on other care.")
    state = ("" if qualified else
             " This average comes from a model whose main result is not yet backed by enough evidence to rely on; the economics "
             "pages mark it as unresolved.")
    freq = (f"The analysis was run many times, each time with different plausible values for the things that are not known "
            f"exactly. Testing came out as the better use of the money available in {t['testing_best_frequency']} of those runs.")
    cats = []
    for r in h.get("register") or []:
        c = r.get("category")
        if r.get("representation") in ("not_represented", "scenario") and c in _PLAIN_BY_CATEGORY and _PLAIN_BY_CATEGORY[c] not in cats:
            cats.append(_PLAIN_BY_CATEGORY[c])
    left_out = "".join(f"<li>{_e(c[0].upper() + c[1:])}.</li>" for c in cats)
    return (
        '<section class="layer" id="layer-1"><h2>What this means<span class="tag">plain-language summary</span></h2>'
        f"<p>{_e(lead)}{_e(state)}</p>"
        f"<p>{_e(freq)}{' ' + _label(qualified) if not qualified else ''}</p>"
        "<p>These figures are about value for money: whether the health gained is greater than the health the same money would "
        "produce if spent on other care. They are not the chance that acting on a result will help you personally.</p>"
        f"<h3>What the figures leave out</h3><ul>{left_out}</ul>"
        "<p>Uncertain means the size of the effect is not known exactly. It does not mean that acting on the findings fails to help.</p>"
        "<p>Whether to offer this test to people who have not yet been tested is a separate question from what your own results "
        "mean. The decision brief sets out the options for that question.</p>"
        "<p class='dim'>A decision that rests on these figures should be revisited when the evidence changes; the technical layer "
        "lists what would prompt that.</p></section>")


def _core_table(h: dict) -> str:
    pp, t = h["per_person"], h["text"]
    det = {r["quantity"]: r for r in (h.get("deterministic_comparison") or {}).get("rows") or []}

    def detv(q, f):
        r = det.get(q)
        return f(r["deterministic"]) if r else "not computed"
    icer = (H.fmt_money(pp["icer"]) + " per QALY") if pp.get("icer") is not None else pp.get("icer_note") or "not computed"
    rows = [
        ("Expected incremental cost per person", H.fmt_money(pp["mean_incremental_cost"]), detv("incremental cost", H.fmt_money)),
        ("Expected incremental health per person", H.fmt_qaly(pp["mean_incremental_qaly"]), detv("incremental QALYs", H.fmt_qaly)),
        ("Incremental cost-effectiveness ratio", icer, ""),
        (f"Expected incremental net health benefit per person, at {H.fmt_money(h['wtp'])} per QALY", t["mean_inhb_per_person"],
         ""),
        ("Expected incremental net health benefit, population", t["population_inhb"], t["population_basis"]),
    ]
    body = "".join(f"<tr><td>{_e(a)}</td><td>{_e(b)}</td><td class='dim'>{_e(c)}</td></tr>" for a, b, c in rows)
    return "<table><tr><th>Quantity</th><th>Probabilistic mean</th><th>Deterministic result, or basis</th></tr>" + body + "</table>"


def _decision_table(h: dict, qualified: bool) -> str:
    pp, t = h["per_person"], h["text"]
    dec = [
        ("Probability that testing is the option with the highest net benefit", _gate(qualified, f"{pp['p_best']['testing']:.3f}")),
        ("Probability that no testing is", _gate(qualified, f"{pp['p_best']['no_testing']:.3f}")),
        ("Expected loss from choosing testing", _gate(qualified, t["expected_loss_testing"])),
        ("Expected loss from choosing no testing", _gate(qualified, t["expected_loss_no_testing"])),
        ("EVPI per person (the smaller expected loss)", _gate(qualified, t["evpi_per_person"])),
        ("Population EVPI", _gate(qualified, t["population_evpi"])),
    ]
    dbody = "".join(f"<tr><td>{_e(a)}</td><td>{b}</td></tr>" for a, b in dec)
    return _note(qualified) + "<table><tr><th>Measure</th><th>Value</th></tr>" + dbody + "</table>"


def _scenario_table(h: dict, qualified: bool) -> str:
    scen = "".join(
        f"<tr><td>{_e(s['title'])}</td><td>{_e(H.fmt_money(s['mean_inmb']))}</td><td>{_e(H.fmt_money(s.get('deterministic_inmb')))}</td>"
        f"<td>{_e(H.fmt_qaly(s['mean_inhb_qalys']))}</td>"
        f"<td>{_gate(qualified, format(s['p_best']['testing'], '.3f'))}</td><td>{_gate(qualified, H.fmt_money(s['evpi_dollars']))}</td>"
        f"<td>{_e(_opt(s['option_with_highest_expected_net_benefit']))}</td></tr>" for s in h.get("scenarios") or [])
    return (_note(qualified) + "<table><tr><th>Scenario</th><th>Mean INMB</th><th>Deterministic INMB</th><th>Mean INHB</th>"
            "<th>Probability testing is best</th><th>EVPI per person</th><th>Option with highest expected net benefit</th></tr>"
            + scen + "</table>")


def _price_table(h: dict, qualified: bool, full: bool) -> str:
    pr = h.get("price_range") or {}
    if not pr.get("points"):
        return ""
    head = ("<tr><th>Test price</th><th>Mean INMB</th><th>Probability testing is best</th><th>Expected loss, testing</th>"
            + ("<th>Expected loss, no testing</th><th>EVPI per person</th>" if full else "")
            + "<th>Option with highest expected net benefit</th></tr>")
    rows = "".join(
        f"<tr><td>{_e(H.fmt_money(x['price']))}</td><td>{_e(H.fmt_money(x['mean_inmb']))}</td>"
        f"<td>{_gate(qualified, format(x['p_best']['testing'], '.3f'))}</td>"
        f"<td>{_gate(qualified, H.fmt_money(x['expected_loss_dollars']['testing']))}</td>"
        + (f"<td>{_gate(qualified, H.fmt_money(x['expected_loss_dollars']['no_testing']))}</td>"
           f"<td>{_gate(qualified, H.fmt_money(x['evpi_dollars']))}</td>" if full else "")
        + f"<td>{_e(_opt(x['option_with_highest_expected_net_benefit']))}</td></tr>" for x in pr["points"])
    return (f"<h3>Across the test's price range (HEMA 6.6 item 3)</h3><p class='dim'>{_e(pr.get('param'))} from "
            f"{_e(H.fmt_money(pr.get('low')))} to {_e(H.fmt_money(pr.get('high')))}: {_e(pr.get('basis'))}.</p>"
            f"{_note(qualified)}<table>{head}{rows}</table>")


def _components_table(h: dict) -> str:
    cc = h.get("cost_components") or {}
    if not cc.get("available"):
        return ""
    rows = "".join(f"<tr><td>{_e(r['component'])}</td><td>{_e(H.fmt_money(r['mean']))}</td><td>{_e(H.fmt_money(r['sd']))}</td>"
                   f"<td>{_e(format(r['variance_share'], '.3f'))}</td></tr>" for r in cc["rows"])
    return ("<h3>Cost components (HEMA 6.6 item 4)</h3><table><tr><th>Component</th><th>Mean</th><th>Standard deviation</th>"
            "<th>Share of the variance in incremental cost</th></tr>" + rows + "</table>"
            f"<p class='dim'>Main contributor to the cost uncertainty: {_e(cc.get('main_contributor'))}. Components sum to the "
            f"incremental cost to within {_e(H.fmt_money(cc.get('identity_max_abs_error_dollars')))} per draw. {_e(cc.get('note'))}</p>")


def _correlation_html(h: dict, qualified: bool) -> str:
    cb = h.get("correlation_bound") or {}
    if not cb:
        return ""
    rows = "".join(
        f"<tr><td>{_e(name)}</td><td>{_e(H.fmt_money(a['mean_inmb']))}</td>"
        f"<td>{_gate(qualified, format(a['p_best']['testing'], '.3f'))}</td><td>{_gate(qualified, H.fmt_money(a['evpi_dollars']))}</td>"
        f"<td>{_e(_opt(a['option_with_highest_expected_net_benefit']))}</td></tr>"
        for name, a in (("Independent (as the PSA samples)", cb["independent"]), ("Each group moving together", cb["comonotonic"])))
    return ("<h3>Correlation bound (HEMA 4.4)</h3>" + _note(qualified) + "<table><tr><th>Arm</th><th>Mean INMB</th><th>Probability testing is best</th>"
            "<th>EVPI per person</th><th>Option with highest expected net benefit</th></tr>" + rows + "</table>"
            + ("<p>Coupling changes nothing here: no group has two parameters that both move this genome's result.</p>"
               if cb.get("coupling_changes_nothing") else "")
            + f"<p class='dim'>{_e(cb.get('label'))}. {_e(cb.get('basis'))}</p>")


#: How each kind the populations register assigns reads inside a sentence: (when one parameter is of it, when several are).
_POPULATION_KINDS: dict[str, tuple[str, str]] = {
    "stated in the citation": ("has a citation that names a population or setting", "have a citation that names a population or setting"),
    "not stated in the citation": ("has a citation that names none", "have a citation that names none"),
    "assumption": ("is recorded as an assumption", "are recorded as assumptions"),
    "method or scope reference": ("cites only a method or scope reference", "cite only a method or scope reference"),
}


def _kind_phrase(kind: str, n: int) -> str:
    one, many = _POPULATION_KINDS.get(kind) or (f"is recorded as '{kind}'", f"are recorded as '{kind}'")
    return one if n == 1 else many


def _population_paragraph(ev: dict) -> tuple[str, bool]:
    """The opening paragraph of "Who the evidence comes from" as whole sentences, and whether the list of other populations follows it (E-412).

    It read "Of 74 registered parameters: assumption: 23; ...; stated in the citation: 31. 29 name a US setting.": a count, a colon and fragments
    inside a sentence that already had a colon, "1 registered parameters" for one, and a printed zero for none. Now a kind with none is left out,
    one, two and all of them have their own wording, every sentence ends with a period, and a colon appears nowhere in the paragraph."""
    counts = {k: v for k, v in (ev.get("counts") or {}).items() if v}
    n = ev.get("n_registered")
    n = sum(counts.values()) if n is None else n
    if not n:
        return "No parameters are registered.", False
    sentences = [f"The registry holds {n} parameter{'' if n == 1 else 's'}."]
    kinds = [k for k in (*_POPULATION_KINDS, *sorted(set(counts) - set(_POPULATION_KINDS))) if k in counts]
    if len(kinds) == 1 and counts[kinds[0]] == n:
        sentences.append(f"It {_kind_phrase(kinds[0], 1)}." if n == 1 else f"{'Both' if n == 2 else f'All {n}'} {_kind_phrase(kinds[0], n)}.")
    elif kinds:
        clauses = [f"{counts[k]} {_kind_phrase(k, counts[k])}" for k in kinds]
        listed = clauses[0] if len(clauses) == 1 else ", ".join(clauses[:-1]) + " and " + clauses[-1]
        sentences.append(f"Of the {n}, {listed}.")
    us, other = len(ev.get("us_setting") or []), len(ev.get("other_stated") or {})
    named = us + other
    group = "parameters whose citation names a population or setting"
    if named == 1:
        sentences.append(f"The one parameter whose citation names a population or setting {'names' if us else 'does not name'} a US setting.")
    elif us == named and named:
        sentences.append(f"{'Both' if named == 2 else f'All {named}'} {group} name a US setting.")
    elif named and us == 0:
        sentences.append(f"{'Neither of the 2' if named == 2 else f'None of the {named}'} {group} names a US setting.")
    elif named:
        sentences.append(f"Of the {named} {group}, {'one names' if us == 1 else f'{us} name'} a US setting.")
    if other:
        sentences.append("The population or setting other than the US that a citation names is listed below." if other == 1 else
                         "The populations and settings other than the US that a citation names are listed below.")
    return " ".join(sentences), bool(other)


def _populations_html(h: dict) -> str:
    r = next((x for x in h.get("register") or [] if x.get("auto") == "evidence_populations"), {})
    ev = r.get("populations") or {}
    if not ev:
        return ""
    paragraph, listed = _population_paragraph(ev)
    other = "".join(f"<li><strong>{_e(k)}</strong>: {_e(v)}</li>" for k, v in sorted((ev.get("other_stated") or {}).items()))
    return ("<h3>Who the evidence comes from (HEMA 3.2)</h3>"
            f"<p>{_e(paragraph)}</p>"
            + (f"<ul>{other}</ul>" if listed else "")
            + f"<p class='dim'>Parameters whose citation names no population: {_e(', '.join(ev.get('not_stated') or []))}. "
            "Nothing is inferred where a citation is silent, and no direction of difference is assumed.</p>"
            + (f"<p>The curated per-finding tables: {_e((ev.get('curated') or {}).get('n_with_a_named_population'))} of "
               f"{_e((ev.get('curated') or {}).get('n_numeric_fields'))} numeric fields carry an attribution that names a population or "
               "setting; the rest name an author, a journal and a topic only.</p>" if (ev.get("curated") or {}).get("available") else ""))


def _vbp_line(h: dict) -> str:
    vbp = h.get("value_based_test_price") or {}
    return (f"The test price at which expected net benefit is zero, at {H.fmt_money(vbp.get('wtp'))} per QALY: "
            f"{H.fmt_money(vbp.get('price'))}. It applies to {vbp.get('applies_to')}" if vbp.get("available")
            else f"Zero-net-benefit test price: {vbp.get('reason', 'not computed')}")


def _menu_html(h: dict, qualified: bool) -> str:
    m = h.get("decision_menu") or {}
    if not m:
        return ""
    if not qualified:
        # A READING IS A VERDICT, NOT A FIGURE: "Offer testing at the current price: indicated" recommends an action on the pooled result,
        # so it stays unassessed until that result is evidence-qualified (ruling (c) of 2026-11-29 keeps verdicts out of an unqualified
        # result). The figures the options turn on, the expected net benefit and the zero-benefit price, are printed above with their label.
        return ("<h3>Decision options (HEMA 5.2)</h3><p class='withheld'>Not assessed: the options rest on the pooled result, which is "
                "not evidence-qualified, so no option is called indicated or not indicated. The figures they turn on are printed above "
                "with their provenance label.</p>")
    word = {True: "indicated", False: "not indicated", None: "not assessed"}
    rows = "".join(f"<tr><td>{_e(o['option'])}</td><td>{_e(word[o['indicated'] if o['indicated'] in (True, False) else None])}</td>"
                   f"<td>{_e(o['turns_on'])}</td></tr>" for o in m.get("options") or [])
    sw = m.get("decision_swings_in_scenarios") or []
    swing = ("The option with the highest expected net benefit changes in: " + "; ".join(s["title"] for s in sw) + "."
             if sw else "No scenario changes the option with the highest expected net benefit.")
    irr = m.get("irrecoverable") or {}
    return ("<h3>Decision options (HEMA 5.2)</h3>"
            f"<p class='dim'>{_e(m.get('framing'))}</p>"
            "<table><tr><th>Option</th><th>Reading</th><th>What it turns on</th></tr>" + rows + "</table>"
            f"<p>{_e(swing)} {_e(m.get('not_computed'))}</p>"
            "<h3>What cannot be recovered if the decision is wrong (HEMA 5.1)</h3><ul>"
            f"<li><strong>If testing is offered and should not have been.</strong> {_e(irr.get('wrong_yes'))}</li>"
            f"<li><strong>If testing is withheld and should not have been.</strong> {_e(irr.get('wrong_no'))}</li></ul>")


def layer2(h: dict, qualified: bool) -> str:
    out = h.get("outside_psa") or {}
    outside = "".join(f"<li><strong>{_e(r['id'])}</strong> {_e(r['title'])} <span class='dim'>({_e(r['direction'])})</span></li>"
                      for k in ("not_represented", "scenario_only") for r in out.get(k) or [])
    fix = "".join(f"<li><strong>{_e(r['id'])}</strong> {_e(r['title'])}</li>" for r in out.get("method_problems_to_correct") or [])
    fix += "".join(f"<li><strong>{_e(r['id'])}</strong> {_e(r['title'])}</li>" for r in out.get("corrected") or [])
    st = h.get("stability") or {}
    return (
        '<section class="layer" id="layer-2"><h2>Decision brief<span class="tag">for a decision maker</span></h2>'
        + _core_table(h) +
        "<h3>Decision uncertainty and its consequences</h3>" + _decision_table(h, qualified) +
        "<p class='dim'>The probability alone is not a decision rule (HEMA 6.2). The expected loss says how much is at stake if the "
        "option chosen on current evidence turns out not to be best.</p>"
        f"<h3>Uncertainties outside the probabilistic analysis</h3><ul>{outside}</ul>"
        f"<h3>Problems to correct, not uncertainties</h3><ul>{fix}</ul>"
        "<h3>Scenarios, each with the analysis rerun inside it</h3>" + _scenario_table(h, qualified) +
        f"<p>Stability: {_e('stable' if st.get('stable') else 'not demonstrated')} ({_e(st.get('n_draws'))} draws; "
        f"{_e(st.get('rule'))})</p>"
        f"<p>{_e(_vbp_line(h))}</p>" + _price_table(h, qualified, full=False) + _menu_html(h, qualified) + "</section>")


def _comparison_html(h: dict) -> str:
    rows = []
    for c in h.get("model_comparisons") or []:
        g, p = c.get("genomelens"), c.get("published") or {}
        if g:
            rows.append(f"<tr><td>{_e(c['decision'])}</td><td>{_e(H.fmt_qaly(g['delta_qaly_per_person_tested']))}; "
                        f"{_e(H.fmt_money(g['delta_cost_per_person_tested']))}</td><td>{_e(H.fmt_qaly(p.get('delta_qaly_per_person_tested')))}; "
                        f"{_e(H.fmt_money(p.get('delta_cost_per_person_tested')))}; {_e(p.get('icer'))}<br><span class='dim'>"
                        f"{_e(p.get('source'))}, PMID {_e(p.get('pmid'))}</span></td><td>{_e(c.get('rescaling'))} {_e(c.get('reading'))}</td></tr>")
        else:
            rows.append(f"<tr><td>{_e(c['decision'])}</td><td>no model</td><td>{_e(p.get('icer'))}<br><span class='dim'>"
                        f"{_e(p.get('source'))}, PMID {_e(p.get('pmid'))}</span></td><td>{_e(c.get('reading'))}</td></tr>")
    if not rows:
        return ""
    return ("<h3>Against published models of the same decision (HEMA 4.5)</h3><table><tr><th>Decision</th>"
            "<th>GenomeLens, per person tested</th><th>Published</th><th>Reading</th></tr>" + "".join(rows) + "</table>")


def _table51_html(h: dict) -> str:
    rows = "".join(f"<tr><td>{_e(b['category'])}</td><td>{_e(', '.join(b['rows']))}</td><td>{_e(b['indicated'])}</td></tr>"
                   for b in (h.get("decision_menu") or {}).get("by_source_of_uncertainty") or [])
    return ("<h3>From source of uncertainty to indicated option (HEMA Table 5.1)</h3><table><tr><th>Source</th><th>Register rows</th>"
            "<th>Indicated option(s) in HEMA's reasoning</th></tr>" + rows + "</table>") if rows else ""


def layer3(h: dict, qualified: bool) -> str:
    pp, t = h["per_person"], h["text"]
    reg_rows = []
    cats = {}
    try:
        from econ.methods import uncertainty_register as R
        d = R.load()
        cats, reps = d.get("categories") or {}, d.get("representations") or {}
    except (ImportError, OSError, ValueError, AttributeError):  # the labels are a convenience; the ids and fields below are complete without them
        reps = {}
    for r in h.get("register") or []:
        obs = "; ".join(f"{o['title']}: mean INMB changes by {H.fmt_money(o['change_in_mean_inmb'])}"
                        + (", and the option with the highest expected net benefit changes" if o["option_changes"] else "")
                        for o in r.get("observed") or [])
        reg_rows.append(
            f"<tr><td>{_e(r['id'])}</td><td>{_e(cats.get(r['category'], r['category']))}</td><td><strong>{_e(r['title'])}</strong>"
            f"<br><span class='dim'>{_e(r['why'])}</span></td><td>{_e(r['affects'])}</td><td>{_e(r['direction'])}"
            + (f"<br><span class='dim'>Observed: {_e(obs)}</span>" if obs else "")
            + f"</td><td>{_e(reps.get(r['representation'], r['representation']))}</td><td>{_e(r['resolvability'])}: "
            f"{_e(r['evidence_needed'])}</td></tr>")
    curve = "".join(
        f"<tr><td>{_e(H.fmt_money(c['wtp']))}</td><td>{_gate(qualified, format(c['p_best']['testing'], '.3f'))}</td>"
        f"<td>{_gate(qualified, H.fmt_money(c['expected_loss_dollars']['testing']))}</td>"
        f"<td>{_gate(qualified, H.fmt_money(c['expected_loss_dollars']['no_testing']))}</td>"
        f"<td>{_gate(qualified, H.fmt_money(c['evpi_dollars']))}</td></tr>" for c in h.get("curves") or [])
    st = h.get("stability") or {}
    dc = h.get("deterministic_comparison") or {}
    def _f(q, x):
        return H.fmt_qaly(x) if q == "incremental QALYs" else H.fmt_money(x)
    drows = "".join(f"<tr><td>{_e(r['quantity'])}</td><td>{_e(_f(r['quantity'], r['deterministic']))}</td>"
                    f"<td>{_e(_f(r['quantity'], r['probabilistic_mean']))}</td><td>{_e(_f(r['quantity'], r['difference']))} "
                    f"({_e('material' if r['material'] else 'not material')})</td></tr>" for r in dc.get("rows") or [])
    corr = next((r for r in h.get("register") or [] if r.get("auto") == "correlation_groups"), {})
    groups = "".join(f"<li>{_e(', '.join(g['parameters']))} <span class='dim'>({_e(g['citation'])})</span></li>"
                     for g in corr.get("groups") or [])
    rec = h.get("evpi_reconciliation") or {}
    plain = [("Layer 1 health gain per person", H.fmt_healthy_days(pp["mean_inhb_qalys"])),
             ("Layer 1 frequency testing came out ahead", _gate(qualified, t["testing_best_frequency"]))]
    plain_rows = "".join(f"<tr><td>{_e(a)}</td><td>{b if a.endswith('ahead') else _e(b)}</td></tr>" for a, b in plain)
    nums = [("Mean INMB per person", t["mean_inmb_per_person"]), ("Mean INHB per person", t["mean_inhb_per_person"]),
            ("Population INHB", t["population_inhb"]), ("Population basis", t["population_basis"])]
    num_rows = "".join(f"<tr><td>{_e(a)}</td><td>{_e(b)}</td></tr>" for a, b in nums)
    trig = "".join(f"<li>{_e(x)}</li>" for x in h.get("reassessment_triggers") or [])
    pos = "".join(f"<li><strong>{_e(k.replace('_', ' '))}.</strong> {_e(v)}</li>" for k, v in (h.get("positions") or {}).items())
    return (
        '<section class="layer" id="layer-3"><h2>Technical report<span class="tag">for analysts and reviewers</span></h2>'
        "<h3>Results</h3>" + _core_table(h) + _decision_table(h, qualified) +
        "<h3>Scenarios (HEMA 4.5: the analysis rerun inside each, with common random numbers)</h3>" + _scenario_table(h, qualified) +
        f"<p>{_e(_vbp_line(h))} Mean test cost across the draws: "
        f"{_e(H.fmt_money((h.get('value_based_test_price') or {}).get('mean_test_cost_in_draws')))}.</p>"
        + _price_table(h, qualified, full=True) + _components_table(h)
        + (f"<p><strong>Model averaging (HEMA 4.5).</strong> {_e((h.get('model_average') or {}).get('reason') or (h.get('model_average') or {}).get('basis'))}</p>"
           if h.get("model_average") else "") +
        "<h3>Uncertainty assessment (HEMA 3.5)</h3><table><tr><th>Id</th><th>Source</th><th>Uncertainty</th><th>Affects</th>"
        "<th>Direction</th><th>Representation</th><th>Can it be reduced</th></tr>" + "".join(reg_rows) + "</table>"
        "<h3>Across thresholds (HEMA 6.4, Figure 6.1)</h3>" + _note(qualified) + "<table><tr><th>Threshold per QALY</th><th>Probability testing is best</th>"
        "<th>Expected loss, testing</th><th>Expected loss, no testing</th><th>EVPI per person</th></tr>" + curve + "</table>"
        "<h3>Figures used in the other layers</h3>" + _note(qualified) + "<table><tr><th>Figure</th><th>Value</th></tr>" + num_rows + plain_rows + "</table>"
        f"<h3>Stability (HEMA 6.6 item 6)</h3>{_note(qualified)}<p>{_e(st.get('n_draws'))} draws; Monte Carlo standard error of mean INMB "
        f"{_e(H.fmt_money(st.get('mcse_mean_inmb_dollars')))}; batch-means standard error of EVPI "
        f"{_gate(qualified, H.fmt_money(st.get('mcse_evpi_dollars')))}; every batch points to the same option: "
        f"{_e(st.get('every_batch_points_to_the_same_option'))}. {_e(st.get('rule'))}</p>"
        "<h3>Probabilistic mean and deterministic result (HEMA 6.6 item 2)</h3><table><tr><th>Quantity</th><th>Deterministic</th>"
        "<th>Probabilistic mean</th><th>Difference</th></tr>" + drows + f"</table><p class='dim'>{_e(dc.get('explanation'))}</p>"
        f"<h3>Inputs sampled independently that share a source (HEMA 4.4)</h3><ul>{groups}</ul>"
        + _correlation_html(h, qualified) + _populations_html(h) +
        "<h3>Every EVPI on these pages, and why they differ (HEMA 6.3)</h3>" + _note(qualified) + "<table><tr><th>EVPI</th><th>Per person</th>"
        "<th>Where it is printed</th><th>Basis</th></tr>"
        f"<tr><td>This page</td><td>{_gate(qualified, t['evpi_per_person'])}</td><td>here</td><td>{_e(rec.get('this_block'))}</td></tr>"
        f"<tr><td>Decision layer</td><td>{_gate(qualified, H.fmt_money(rec.get('decision_layer_evpi_per_person')))}</td>"
        f"<td>{_e(rec.get('decision_layer_where'))}</td><td>{_e(rec.get('decision_layer_iterations'))} draws: "
        f"{_e(rec.get('decision_layer_basis'))}</td></tr>"
        f"<tr><td>Per finding</td><td>{_gate(qualified, H.fmt_money(rec.get('per_finding_evpi')) if rec.get('per_finding_evpi') is not None else 'not reported as a point estimate') if rec.get('per_finding_available') else 'not computed'}"
        f"</td><td>{_e(rec.get('per_finding_where'))}</td><td>{_e(rec.get('per_finding_basis'))}"
        + (f" Withheld because: {_e(rec.get('per_finding_withheld_because'))}" if rec.get('per_finding_withheld_because') else "")
        + f"</td></tr></table><p class='dim'>{_e(rec.get('why_they_differ'))} All three carry the same label "
        "as every other probability claim on this page.</p>"
        + _table51_html(h) + _comparison_html(h) +
        "<h3>HEMA minimum reporting expectations (6.6)</h3><table><tr><th>Item</th><th>Expectation</th><th>Status</th><th>Where</th></tr>"
        + "".join(f"<tr><td>{_e(m['item'])}</td><td>{_e(m['expectation'])}</td><td>{_e(m['status'])}</td><td>{_e(m['where'])}</td></tr>"
                  for m in h.get("minimum_reporting") or []) + "</table>"
        "<h3>Value-of-information reporting</h3><p>CHEERS 2022 items 20 (characterizing uncertainty) and 24 (effect of "
        "uncertainty) are answered, with the rest of the checklist, from this report's payload in the HEOR technical "
        "dossier.</p>"
        f"<h3>Reassessment triggers</h3><ul>{trig}</ul><h3>Positions taken</h3><ul>{pos}</ul>"
        f"<p class='dim'>Method: {_e(h.get('source'))}.</p></section>")


def build_layers(h: dict, qualified: bool) -> dict[str, str]:
    return {"layer1": layer1(h, qualified), "layer2": layer2(h, qualified), "layer3": layer3(h, qualified)}


def render(h: dict | None, qualified: bool) -> str:
    head = ("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
            "<title>Economic Uncertainty</title>" + _CSS + "</head><body><main>"
            "<h1>Uncertainty in the economic result</h1>"
            "<p class='dim'>The pooled reference case, reported the way the Health Economics Methods Advisory (HEMA, convened by ICER, "
            "NICE and CDA-AMC) recommends: what is uncertain, how likely it is that another choice would be better, and what is at "
            "stake if it is. Three layers, one set of numbers.</p>")
    if not h or not h.get("available"):
        reason = (h or {}).get("reason") or "the pooled analysis did not run"
        return head + f"<p>Not produced for this run: {_e(reason)}. That is not a finding about the genome.</p></main></body></html>"
    L = build_layers(h, qualified)
    return head + L["layer1"] + L["layer2"] + L["layer3"] + "</main></body></html>"


def render_uncertainty_report(payload) -> str:
    """The page, from the economics report payload (report.payload.EconomicsReportPayload)."""
    u = getattr(payload, "uncertainty", None)
    return render(getattr(u, "hema", None) or {}, bool(getattr(u, "probability_claims_qualified", False)))
