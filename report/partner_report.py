# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Layer A — the partner executive overview. A formatter, and nothing else.

WHAT THIS IS. Two pages written for a sequencing company, a genomics platform,
a diagnostic startup, or an HEOR/payer team. It answers three questions: what
GenomeLens does to a genome, how much economic structure it recovers, and where
it refuses to go.

WHAT THIS IS NOT. It is not a second economics engine. Every number rendered
here comes from `econ/partner_summary.py::build_partner_summary`, which in turn
reads only `econ/audit/report_payload.py::build_payload` — the same payload that
drives the detailed Layer B report (tests and tools only; the production report's payload is
`report/payload.py::build_report_payload`). There is no arithmetic in this module.
If a partner-facing quantity does not exist yet, it is computed in `econ/`,
stamped with its semantics, validated, and only then rendered here.

PHRASING IS SELECTED, NOT WRITTEN. Second-person address is chosen by
`Metric.permits_second_person`, and the presentation class by
`Metric.css_class` — a pure function of `realization_state`. Neither is a
judgment call made while writing copy, because copy gets reworded and a
lookup does not.

A PERSON'S RUN (Phase 9). Every run writes `partner_summary.html` beside its
reports (stage 26), from the summary `econ/adapters/partner.py` builds over
the partner model gated to the genes that run read. Its `provenance` marks it,
and the page then takes a run's wording: it is labeled a separate model
surface, a second source of truth beside the run's own economics; it keeps the
INTERNAL RENDER banner and refuses the synthetic-demonstration mode; its title
names a partner-model record, not the genomics partner summary edition; it
shows what kind of zero each zero is and this run's partner export in counts
and states. The demonstration pages above are unchanged.
"""

from __future__ import annotations

from econ.adapters.partner import NONE as ZERO_NONE
from econ.adapters.partner import PERSON_RUN
from econ.partner import partner_summary as ps
from report.formatting import CSS as _BASE_CSS
from report.formatting import _clip, _e, _money, _money2, _num, _pct, _prose

PARTNER_PAGES = 2

#: Stage 33. The only mode in which this report may leave the building.
#: Anything else is an internal render and says so on its face.
SHAREABLE_SYNTHETIC_PARTNER_DEMO = "SHAREABLE_SYNTHETIC_PARTNER_DEMO"
INTERNAL = "INTERNAL"

POSITIONING = ("GenomeLens is an economic intelligence layer for genome "
               "sequencing. It turns sequence data into measurable decision "
               "and economic value.")

RUNNING_FOOTER_TEXT = ("Synthetic demonstration data. Modeled economic output, "
                       "not a diagnosis, a price quote, or a financial projection.")

_PARTNER_CSS = """
/* ── Layer A: partner executive overview ─────────────────────────────────
   A different rhythm from the detailed report: fewer objects per page,
   larger type, and one idea per band. The color tokens are inherited
   unchanged so the two layers read as one product. */
.p-hero{padding:0 0 4mm;border-bottom:1.5pt solid var(--line2);margin-bottom:5mm}
.p-kicker{font:600 8pt/1.3 ui-sans-serif,system-ui;letter-spacing:.16em;
  text-transform:uppercase;color:var(--teal);margin-bottom:3mm}
.p-hero h1{font:600 19pt/1.2 ui-serif,Georgia,serif;color:var(--ink);
  margin:0 0 2.5mm;letter-spacing:-.01em;max-width:150mm}
.p-lede{font:400 10pt/1.5 ui-serif,Georgia,serif;color:var(--ink2);
  max-width:150mm;margin:0}
.p-band{margin:0 0 5mm}
.p-band > h2{font:600 8pt/1.3 ui-sans-serif,system-ui;letter-spacing:.14em;
  text-transform:uppercase;color:var(--mute);margin:0 0 3mm;
  padding-bottom:1.5mm;border-bottom:.6pt solid var(--line)}
.p-counts{display:grid;grid-template-columns:repeat(4,1fr);gap:4mm}
.p-count{padding:3.5mm 0 0;border-top:1.5pt solid var(--teal)}
.p-count .v{font:600 19pt/1 ui-serif,Georgia,serif;color:var(--ink);
  display:block;margin-bottom:1.5mm}
.p-count .l{font:400 7.6pt/1.35 ui-sans-serif,system-ui;color:var(--ink2);
  display:block}
.p-money{display:grid;grid-template-columns:1fr 1fr 1fr;gap:4mm}
.p-m{padding:3mm 3.5mm;border-radius:1.2mm;border:.6pt solid var(--line)}
.p-m .v{font:600 15pt/1.1 ui-serif,Georgia,serif;display:block;margin-bottom:1mm}
.p-m .l{font:600 7.6pt/1.3 ui-sans-serif,system-ui;color:var(--ink);display:block;
  margin-bottom:1.5mm}
.p-m .who{font:600 6.8pt/1.3 ui-sans-serif,system-ui;letter-spacing:.05em;
  text-transform:uppercase;display:block;margin-bottom:1.5mm}
.p-m .q{font:400 6.8pt/1.38 ui-sans-serif,system-ui;color:var(--ink2);display:block}
/* Presentation class is a pure function of realization_state. Never of size. */
.m-conditional{background:var(--cond-bg);border-color:var(--cond)}
.m-conditional .v,.m-conditional .who{color:var(--cond)}
.m-expected{background:var(--ok-bg);border-color:var(--ok)}
.m-expected .v,.m-expected .who{color:var(--ok)}
.m-realized{background:var(--warm);border-color:var(--line2)}
.m-realized .v,.m-realized .who{color:var(--ink2)}
.m-count{background:var(--mint);border-color:var(--line)}
.m-count .v,.m-count .who{color:var(--ink)}
.p-flag{border:.8pt solid var(--line2);border-radius:1.2mm;overflow:hidden}
.p-flag .hd{background:var(--mint);padding:2.5mm 4mm;border-bottom:.6pt solid var(--line);
  font:600 8.4pt/1.3 ui-sans-serif,system-ui;color:var(--ink)}
.p-flag .bd{padding:4mm}
.p-chain{display:grid;grid-template-columns:repeat(7,auto);gap:0 3mm;
  align-items:center;justify-content:center;margin-bottom:4mm}
.p-chain .step{text-align:center}
.p-chain .step .n{font:600 13pt/1.1 ui-serif,Georgia,serif;color:var(--ink);display:block}
.p-chain .step .c{font:400 6.8pt/1.3 ui-sans-serif,system-ui;color:var(--mute);display:block;
  margin-top:1mm;max-width:30mm}
.p-chain .arw{font:400 11pt/1 ui-sans-serif,system-ui;color:var(--line2);
  text-align:center;padding-bottom:3mm}
.p-tbl{width:100%;border-collapse:collapse;font:400 7.8pt/1.4 ui-sans-serif,system-ui}
.p-tbl th{text-align:left;font:600 6.8pt/1.3 ui-sans-serif,system-ui;letter-spacing:.09em;
  text-transform:uppercase;color:var(--mute);padding:0 3mm 1.8mm 0;
  border-bottom:.6pt solid var(--line2)}
.p-tbl td{padding:1.7mm 3mm 1.7mm 0;border-bottom:.5pt solid var(--line);
  vertical-align:top;color:var(--ink2)}
.p-tbl td.g{color:var(--ink);font-weight:600;white-space:nowrap}
.p-tbl td.n{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
.p-refuse{font:400 7.4pt/1.42 ui-sans-serif,system-ui;color:var(--ink2)}
.p-refuse li{margin-bottom:1.5mm}
.p-refuse b{color:var(--ink);font-weight:600}
.p-two{display:grid;grid-template-columns:1fr 1fr;gap:6mm}
.p-note{font:400 7.2pt/1.42 ui-sans-serif,system-ui;color:var(--ink2);
  padding:3mm 3.5mm;background:var(--mint);border-radius:1.2mm;
  border-left:1.5pt solid var(--teal)}
.p-demo{background:var(--amber-bg);border:.8pt solid var(--amber);color:var(--amber);
  font:600 7.2pt/1.3 ui-sans-serif,system-ui;padding:2mm 3.5mm;border-radius:1.2mm;
  margin-bottom:4mm;letter-spacing:.03em}
@media screen and (max-width:900px){
  .p-counts{grid-template-columns:repeat(2,1fr)}
  .p-money,.p-two{grid-template-columns:1fr}
  .p-chain{grid-template-columns:1fr;gap:2mm 0}
  .p-chain .arw{display:none}
  .p-chain .step .c{max-width:none}
}
"""

CSS = _BASE_CSS + _PARTNER_CSS


# ── phrasing selection ────────────────────────────────────────────────────

def phrase_for(metric, second_person: str, third_person: str) -> str:
    """Choose address from the metric's beneficiary scope.

    A multi-arm total mixes money accruing to a payer, a relative and a
    prospective child. Calling it "your value" is a false statement about who
    gets paid, not a stylistic informality — so the choice is made by lookup.
    """
    return second_person if metric.permits_second_person else third_person


def _count_cell(m) -> str:
    return (f'<div class="p-count"><span class="v">{_num(m.value)}</span>'
            f'<span class="l">{_e(m.label)}</span></div>')


def _money_cell(m) -> str:
    """Render one money metric. Class and beneficiary come from the stamp."""
    q = (f'<span class="q">{_prose(m.qualification)}</span>'
         if m.qualification else "")
    return (f'<div class="p-m {m.css_class}">'
            f'<span class="l">{_e(m.label)}</span>'
            f'<span class="v">{_money(m.value)}</span>'
            f'<span class="who">{_e(m.beneficiary_label)}</span>'
            f'{q}</div>')


def _demo_banner(mode: str) -> str:
    if mode == SHAREABLE_SYNTHETIC_PARTNER_DEMO:
        return ('<div class="p-demo">SYNTHETIC DEMONSTRATION — every figure on '
                'these pages was produced from a synthetic genome. No personal '
                'genomic, clinical, or laboratory data is present.</div>')
    return ('<div class="p-demo">INTERNAL RENDER — not cleared for external '
            'distribution.</div>')


# ── page 1: what GenomeLens does ──────────────────────────────────────────

def _flag_chain(f) -> str:
    """The worked example's chain: identity, payoff if triggered, probability, expected value. Formatting only."""
    return (
        '<div class="p-chain">'
        f'<div class="step"><span class="n">{_e(f["gene"])}</span>'
        f'<span class="c">identity {_e(f["identity"])}</span></div>'
        '<div class="arw">&rarr;</div>'
        f'<div class="step"><span class="n">{_money(f["conditional_payoff"])}</span>'
        '<span class="c">payoff if the drug decision arises</span></div>'
        '<div class="arw">&times;</div>'
        f'<div class="step"><span class="n">{_pct(f["trigger_probability"])}</span>'
        '<span class="c">probability that decision arises</span></div>'
        '<div class="arw">=</div>'
        f'<div class="step"><span class="n">{_money2(f["expected_value"])}</span>'
        '<span class="c">expected present value</span></div>'
        '</div>')


def _page_overview(s, mode: str) -> str:
    counts = "".join(_count_cell(s.metric(k)) for k in (
        "pathways_evaluated", "mechanisms_evaluated",
        "beneficiary_classes", "pathways_blocked"))

    money = "".join(_money_cell(s.metric(k)) for k in (
        "conditional_payoff", "expected_individual", "expected_payer"))
    mgmt = s.metric("management_total")
    genomic = s.metric("expected_individual")

    f = s.flagship
    if f:
        chain = _flag_chain(f)
        flagship = (
            '<div class="p-flag">'
            f'<div class="hd">Worked example &mdash; {_e(f["gene"])} / '
            f'{_e(f["drug"])}</div>'
            f'<div class="bd">{chain}'
            f'<p class="p-refuse">{_prose(f["consequence"])} '
            f'{_prose(f["action"])}</p>'
            '<p class="p-refuse">Both numbers are true and they are not '
            'interchangeable. A platform that reports the first as value '
            'delivered is overstating its product by roughly two orders of '
            'magnitude. GenomeLens reports both, labeled, and lets the '
            'buyer choose the one their question needs.</p>'
            '</div></div>')
    else:
        flagship = ""

    return (
        '<section class="sheet">'
        f'{_demo_banner(mode)}'
        '<div class="p-hero">'
        '<div class="p-kicker">Economic intelligence for genome sequencing</div>'
        '<h1>A sequenced genome is evidence. '
        'GenomeLens turns it into a decision, and prices the decision.</h1>'
        f'<p class="p-lede">{_prose(POSITIONING)} It reads a variant callset '
        'and returns the clinical decisions that callset can change, who '
        'benefits from each one, what each is worth, and — explicitly — which '
        'ones it refuses to price.</p>'
        '</div>'

        '<div class="p-band"><h2>What the model recovered from one genome</h2>'
        f'<div class="p-counts">{counts}</div></div>'

        '<div class="p-band"><h2>The value, separated by kind and by who receives it</h2>'
        f'<div class="p-money">{money}</div>'
        '<p class="p-note">These three numbers are not comparable and are not '
        'additive. The first is a payoff conditional on an event that has not '
        'happened, pooled across people who are not the same person. The second '
        'and third are probability-weighted present values, each scoped to a '
        'single beneficiary. Color encodes which kind a number is, never how '
        f'large it is. For scale, {_money2(mgmt.value)} of management value is '
        'modeled in total &mdash; the worth of the correct treatment however it '
        f'is reached &mdash; of which {_money2(genomic.value)} is attributed to '
        'the genome. GenomeLens books the attributable share, never the '
        'whole.</p></div>'

        f'<div class="p-band"><h2>How a payoff becomes a value</h2>{flagship}</div>'
        '</section>')


# ── page 2: how the number is disciplined ─────────────────────────────────

def _mechanism_rows(s) -> str:
    rows = []
    for m in s.mechanisms:
        val = _money(m["value"]) if m["value"] is not None else "&mdash;"
        rows.append(
            f'<tr><td class="g">{_e(_unslug(m["mechanism"]))}</td>'
            f'<td>{_e(m["beneficiary_label"])}</td>'
            f'<td class="n">{_num(m["n_pathways"])}</td>'
            f'<td class="n">{val}</td>'
            f'<td>{_e(m["status"])}</td></tr>')
    return "".join(rows)


def _unslug(s: str) -> str:
    return str(s or "").replace("_", " ")


def _blocked_stage(r) -> str:
    """Say WHICH step the blocker stopped, selected from the payload's own flag.

    An earlier version of this function wrote "was available to claim and was
    not claimed" under every frontier payoff. That was false: the six priced
    frontier entries ARE the headline conditional total, to the cent. What the
    named blocker prevents is the next step -- turning a conditional payoff
    into a bookable expected present value. The sentence is therefore selected
    from `payoff_in_conditional_total`, not written by hand.
    """
    if r["withheld_payoff"] is None:
        return " <i>No payoff claimed at any confidence.</i>"
    money = _money(r["withheld_payoff"])
    if r["payoff_in_conditional_total"]:
        return (f' <i>{money} conditional payoff reported; the expected '
                'present value is what is blocked.</i>')
    booked = r.get("booked_expected_value")
    if booked is not None:
        # THE THIRD STATE, and the reason it exists. A payoff sits outside
        # the conditional total for one of two opposite reasons: it was
        # booked as an expected present value, or it was withheld. Before
        # this branch existed, a booked pathway fell through to the
        # withheld sentence and the page said value "was not claimed" about
        # money it had just claimed. What remains unresolved for such a row
        # is a different question -- here, its genomic attribution.
        return (f' <i>{money} conditional payoff, reported as an expected '
                f'present value of {_money(booked)}; what remains '
                'unresolved is stated above.</i>')
    return f' <i>{money} was available to claim and was not claimed.</i>'


def _refusal_items(s) -> str:
    items = []
    for r in s.refusals_shown:
        # The full refusal text runs to several hundred characters and lives in
        # the detailed report. An executive page carries the named blocker, not
        # the whole argument.
        items.append(
            f'<li><b>{_e(_unslug(r["mechanism"]))} &mdash; {_e(r["status"])}.</b> '
            f'{_prose(_clip(r["reason"], 130))}{_blocked_stage(r)}</li>')
    return "".join(items)


def _refusal_remainder(s) -> str:
    """Disclose what the cap left off. Silence here would be a quiet edit."""
    if not s.refusals_not_shown:
        return ""
    return (f'<p class="p-refuse" style="margin-top:2mm;color:var(--mute)">'
            f'{_num(s.refusals_not_shown)} further blocked pathways are '
            'itemized in the detailed economic report. These are the least '
            'material blockers, not the least defensible ones.</p>')


def _page_discipline(s, mode: str) -> str:
    realized = s.metric("realized_to_date")
    evaluated = s.metric("mechanisms_evaluated")
    priced = s.metric("mechanisms_priced")
    declined = s.metric("pathways_blocked")
    unbookable = s.metric("pathways_priced_but_unbookable")

    return (
        '<section class="sheet">'
        '<div class="p-hero">'
        '<div class="p-kicker">Method and discipline</div>'
        '<h1>What GenomeLens refuses to price is the reason to trust '
        'what it does price.</h1>'
        f'<p class="p-lede">Across {_num(evaluated.value)} economic mechanisms '
        f'evaluated on this genome, {_num(priced.value)} resolved to a '
        f'defensible number and {_num(declined.value)} pathways are blocked '
        f'on a named evidence gap. {_num(unbookable.value)} of those still '
        'carry a conditional payoff that is reported in the headline; what is '
        'blocked is the step that would turn it into a bookable expected '
        'present value. Each names the parameter, identity, or attribution '
        'problem responsible.</p>'
        '</div>'

        '<div class="p-band"><h2>Value separated by mechanism and beneficiary</h2>'
        '<table class="p-tbl"><thead><tr>'
        '<th>Mechanism</th><th>Beneficiary</th><th style="text-align:right">Pathways</th>'
        '<th style="text-align:right">Conditional payoff</th><th>State</th>'
        f'</tr></thead><tbody>{_mechanism_rows(s)}</tbody></table>'
        '<p class="p-note">Beneficiary separation is structural, not editorial. '
        'A payer does not receive reproductive value and an individual does not '
        'receive cascade value, so the model never pools them into a single '
        'figure attributed to one party.</p></div>'

        '<div class="p-band"><h2>Pathways blocked on a named evidence gap</h2>'
        f'<ul class="p-refuse">{_refusal_items(s)}</ul>{_refusal_remainder(s)}</div>'

        '<div class="p-band"><h2>What a partner should take from this</h2>'
        '<div class="p-two">'
        '<div class="p-note"><b>Realized value is reported honestly.</b> '
        f'Value realized to date on this genome is {_money(realized.value)}, '
        'because nothing has triggered yet. A platform that cannot show a '
        'zero is not measuring realization.</div>'
        '<div class="p-note"><b>The arithmetic reconciles.</b> Every figure '
        'traces to a named parameter with a source, and cross-arm totals are '
        'checked against the headline at build time. The detailed economic '
        'report carries the full ledger, the model framework, the validation '
        'checks, and the declared limitations.</div>'
        '</div></div>'
        '</section>')


# ── a person's run (Phase 9): the same two pages, worded for one run ──────
#
# Stage 26 writes this page beside a person's reports, from the summary the
# partner adapter builds (`econ/adapters/partner.py`), whose `provenance`
# marks the run and carries the gating, the price year, the run's export
# record and what kind of zero each zero is. The page is a SECOND SOURCE OF
# TRUTH beside the run's own economics, so it says so first, keeps the
# INTERNAL RENDER banner, never takes the synthetic-demonstration mode, and
# never prints a bare $0. Still formatting only: every count, figure and
# reason comes from the summary.

RUN_TITLE = ("GenomeLens partner-model record of one run (internal; a separate "
             "model surface)")

#: The run's one addition to the stylesheet: the separate-surface note.
_RUN_CSS = """
.p-surface{border:.8pt solid var(--line2);border-left:2pt solid var(--amber);
  border-radius:1.2mm;padding:2mm 3.5mm;margin:-2mm 0 4mm;color:var(--ink2);
  font:400 7pt/1.4 ui-sans-serif,system-ui}
.p-surface b{color:var(--ink);font-weight:600}
"""

#: The partner export's decision states, as the page names them.
_STATE_WORDS = (("evidence_qualified", "evidence-qualified"),
                ("expected_future", "with an expected future value"),
                ("conditional", "conditional on a trigger"),
                ("scenario_only", "illustrative only"),
                ("unpriced", "surfaced but not priced"))


def _provenance(s) -> dict:
    return dict(getattr(s, "provenance", None) or {})


def is_person_run(summary) -> bool:
    """Whether the partner adapter built this summary for a person's run."""
    return _provenance(summary).get("surface") == PERSON_RUN


def _surface_note(p: dict) -> str:
    return ('<div class="p-surface"><b>A separate model surface.</b> This page '
            f'renders the partner model: {_e(p.get("scope", ""))}. It is a second '
            "source of truth beside this run's economics, not a part of them: its "
            "figures are not this run's modeled values (economic_analysis.html and "
            "economics.html carry those), nothing on it is added to any total or "
            "headline, and the personal report neither shows nor links to it. Its "
            "expected values apply population trigger probabilities, which the "
            "partner export does not apply to one person; the export lists such a "
            "decision as conditional, so the two can differ.</div>")


def _run_money_cell(m, zero) -> str:
    """One money metric of a person's run. A zero says what kind of zero it is."""
    kind, why = (zero or {}).get("kind", ""), (zero or {}).get("why", "")
    if kind == ZERO_NONE:
        shown, note = "None", why
    elif kind:
        shown, note = _money(m.value), f"A modeled zero. {why}"
    else:
        shown, note = _money(m.value), m.qualification
    q = f'<span class="q">{_prose(note)}</span>' if note else ""
    return (f'<div class="p-m {m.css_class}">'
            f'<span class="l">{_e(m.label)}</span>'
            f'<span class="v">{_e(shown)}</span>'
            f'<span class="who">{_e(m.beneficiary_label)}</span>'
            f'{q}</div>')


def _run_money_note(s, p: dict) -> str:
    """The note under the money band; its scale sentence only when both figures exist."""
    zeros = p.get("zero_words") or {}
    mgmt, genomic = s.metric("management_total"), s.metric("expected_individual")
    scale = ("" if "management_total" in zeros or "expected_individual" in zeros else
             f" For scale, {_money2(mgmt.value)} of management value is modeled "
             "for these pathways &mdash; the worth of the correct treatment however "
             f"it is reached &mdash; of which {_money2(genomic.value)} is attributed "
             "to the genome: the model books the attributable share, never the whole.")
    return ('<p class="p-note">These three figures are not comparable and are not '
            "additive. The first is a payoff conditional on an event that has not "
            "happened, across beneficiaries who are not the same person; the second "
            "and third are probability-weighted present values, each for one "
            "beneficiary. Color encodes which kind a figure is, never its size."
            f"{scale} Every figure is in {_num(p.get('price_year'))} US dollars.</p>")


def _run_flagship(s, p: dict) -> str:
    f = s.flagship
    if not f:
        return ""
    whose = ("This run's own call puts the decision in play."
             if f.get("gene") in (p.get("pgx_in_play") or ()) else
             "It is not a finding of this genome: this run's own call does not "
             "put the decision in play.")
    return ('<div class="p-flag">'
            f"<div class=\"hd\">The partner model's worked example &mdash; "
            f'{_e(f["gene"])} / {_e(f["drug"])}</div>'
            f'<div class="bd">{_flag_chain(f)}'
            f'<p class="p-refuse">{_prose(f["consequence"])} '
            f'{_prose(f["action"])}</p>'
            '<p class="p-refuse">Every run shows this example, to show how a '
            "payoff becomes a value; its probability is a population figure, not "
            f"this person's. {whose}</p>"
            '</div></div>')


def _page_run_overview(s, mode: str) -> str:
    p = _provenance(s)
    zeros = p.get("zero_words") or {}
    counts = "".join(_count_cell(s.metric(k)) for k in (
        "pathways_evaluated", "mechanisms_evaluated",
        "beneficiary_classes", "pathways_blocked"))
    money = "".join(_run_money_cell(s.metric(k), zeros.get(k)) for k in (
        "conditional_payoff", "expected_individual", "expected_payer"))
    return (
        '<section class="sheet">'
        f'{_demo_banner(mode)}{_surface_note(p)}'
        '<div class="p-hero">'
        '<div class="p-kicker">Partner-model record of one run</div>'
        '<h1>What the partner model reads from this genome, and what it '
        'declines to price.</h1>'
        "<p class=\"p-lede\">Written beside this run's reports for internal "
        "review. The counts and figures below are the partner model's, for the "
        "pathways it evaluates on the genes this run read. The decisions this "
        "run's own calls put in play are in the partner export, summarized on "
        "the next page.</p>"
        '</div>'
        '<div class="p-band"><h2>What the partner model evaluated for this run</h2>'
        f'<div class="p-counts">{counts}</div></div>'
        '<div class="p-band"><h2>The value, separated by kind and by who receives it</h2>'
        f'<div class="p-money">{money}</div>{_run_money_note(s, p)}</div>'
        f'<div class="p-band"><h2>How a payoff becomes a value</h2>{_run_flagship(s, p)}</div>'
        '</section>')


def _run_export_band(p: dict) -> str:
    """This run's partner export, in counts and states only."""
    r = p.get("run") or {}
    by = r.get("by_state") or {}
    states = ", ".join(f"{_num(by[k])} {w}" for k, w in _STATE_WORDS if by.get(k))
    tail = f": {states}" if states else ""
    why = f" ({_prose(r['status_reason'])})" if r.get("status_reason") else ""
    return (
        "<div class=\"p-band\"><h2>This run's partner export</h2>"
        f'<p class="p-refuse"><b>Analysis {_e(r.get("status", ""))}</b>{why}. '
        f'Genome build {_e(r.get("genome_build", ""))}, {_e(r.get("source_type", ""))} '
        f'input. {_num(r.get("n_decisions"))} decision(s) from '
        f'{_num(r.get("n_findings"))} pharmacogenomic finding(s){tail}. Each '
        "decision carries its state, beneficiary, expected value and conditional "
        "payoff, kept apart, beside each gene's callability; the export holds no "
        "genotype, per-gene call, variant identifier or file name.</p></div>")


def _page_run_discipline(s, mode: str) -> str:
    p = _provenance(s)
    realized = s.metric("realized_to_date")
    rz = (p.get("zero_words") or {}).get("realized_to_date") or {}
    evaluated, priced, declined, unbookable = (s.metric(k) for k in (
        "mechanisms_evaluated", "mechanisms_priced", "pathways_blocked",
        "pathways_priced_but_unbookable"))
    refusals = (f'<ul class="p-refuse">{_refusal_items(s)}</ul>{_refusal_remainder(s)}'
                if s.refusals_shown else
                '<p class="p-refuse">No pathway evaluated for this run is blocked '
                'on a named evidence gap.</p>')
    return (
        '<section class="sheet">'
        '<div class="p-hero">'
        '<div class="p-kicker">Method and discipline</div>'
        '<h1>What the partner model declines to price for this run, and why.</h1>'
        f'<p class="p-lede">Of the {_num(evaluated.value)} economic mechanisms the '
        f'partner model evaluates, {_num(priced.value)} resolved to a defensible '
        f'number for this run, and {_num(declined.value)} of the pathways '
        f'evaluated are blocked on a named evidence gap; {_num(unbookable.value)} '
        'of those still carry a conditional payoff, which the first page reports. '
        'Each names the parameter, identity, or attribution problem responsible.</p>'
        '</div>'
        '<div class="p-band"><h2>Value separated by mechanism and beneficiary</h2>'
        '<table class="p-tbl"><thead><tr>'
        '<th>Mechanism</th><th>Beneficiary</th><th style="text-align:right">Pathways</th>'
        '<th style="text-align:right">Figure</th><th>State of the figure</th>'
        f'</tr></thead><tbody>{_mechanism_rows(s)}</tbody></table></div>'
        f'<div class="p-band"><h2>Pathways blocked on a named evidence gap</h2>{refusals}</div>'
        f'{_run_export_band(p)}'
        '<div class="p-band"><h2>How to read this record</h2>'
        '<div class="p-two">'
        f'<div class="p-note"><b>Realized value.</b> {_e(_money(realized.value))} '
        f'on this run: a modeled zero. {_prose(rz.get("why", ""))}</div>'
        '<div class="p-note"><b>Two partner records, apart from the reports.</b> '
        "partner_export.json is the versioned partner contract: this run's "
        "decisions, from its own calls. This page is the partner model's summary "
        "over the same genes. Neither is this run's economics, nothing in either is "
        "added to them, and the personal report links to neither.</div>"
        '</div></div>'
        '</section>')


def render_partner_report(summary, *, mode: str = INTERNAL) -> str:
    """Assemble Layer A. Formatting only.

    A summary the partner adapter built for a person's run gets that run's
    wording (`is_person_run`), and the synthetic-demonstration mode is refused
    for it: that mode says every figure came from a synthetic genome."""
    if is_person_run(summary):
        if mode == SHAREABLE_SYNTHETIC_PARTNER_DEMO:
            raise ValueError("a person's run is never rendered in the synthetic "
                             "partner-demonstration mode")
        body = _page_run_overview(summary, mode) + _page_run_discipline(summary, mode)
        title, css = _e(RUN_TITLE), CSS + _RUN_CSS
    else:
        body = _page_overview(summary, mode) + _page_discipline(summary, mode)
        title, css = "GenomeLens &mdash; Economic intelligence for genome sequencing", CSS
    return (f'<!DOCTYPE html><html lang="en"><head>'
            f'<meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{title}</title>'
            f'<style>{css}</style></head><body>{body}</body></html>')


__all__ = ["CSS", "PARTNER_PAGES", "POSITIONING", "RUNNING_FOOTER_TEXT", "RUN_TITLE",
           "SHAREABLE_SYNTHETIC_PARTNER_DEMO", "INTERNAL",
           "is_person_run", "render_partner_report", "phrase_for"]
