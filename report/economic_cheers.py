# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One CHEERS 2022 checklist, and the reference-case alignment table, read from the payload (A4, 2026-11-22; review Q7).

Layer: L3 presentation. It replaces three checklists that disagreed with each other and with the pages beside them: the
engine's free-text list (`econ.methods.engine.cheers_checklist`, deleted), the static map typed into
`report.economic_views` (deleted), and the value-of-information elements of `econ.methods.hema.cheers_voi`, whose facts
are folded into items 20 and 24.

The 28 items are numbered and named as CHEERS 2022 prints them (Husereau D, Drummond M, Augustovski F, et al., 2022,
table 1), in American spelling. Each answer is read from the report payload and names the fields it read; an item says
"addressed" only when those fields exist for the run, and says what is missing otherwise. Items 4, 21, 25, 27 and 28 carry
the author's statements, set on the project's delegation on 2026-11-23; he may revise them.

The alignment table sets each element of this report's method beside the reference cases of ICER, NICE and the Second
Panel. Each of their cells was traced to a text read for it, listed in `ALIGNMENT_SOURCES`; a cell no text supports says
"not checked". The GenomeLens column is read from the payload, and each deviation names what it rests on.
"""
from __future__ import annotations

from collections import Counter

from report import economic_opportunity as eo

ADDRESSED, PARTLY, NOT_REPORTED, NOT_APPLICABLE, AWAITING = (
    "addressed", "partly", "not reported", "not applicable", "awaiting the owner")
STATUSES = (ADDRESSED, PARTLY, NOT_REPORTED, NOT_APPLICABLE, AWAITING)

#: CHEERS 2022, table 1: (number, section, item), as published.
ITEMS = (
    (1, "Title", "Title"),
    (2, "Abstract", "Abstract"),
    (3, "Introduction", "Background and objectives"),
    (4, "Methods", "Health economic analysis plan"),
    (5, "Methods", "Study population"),
    (6, "Methods", "Setting and location"),
    (7, "Methods", "Comparators"),
    (8, "Methods", "Perspective"),
    (9, "Methods", "Time horizon"),
    (10, "Methods", "Discount rate"),
    (11, "Methods", "Selection of outcomes"),
    (12, "Methods", "Measurement of outcomes"),
    (13, "Methods", "Valuation of outcomes"),
    (14, "Methods", "Measurement and valuation of resources and costs"),
    (15, "Methods", "Currency, price date, and conversion"),
    (16, "Methods", "Rationale and description of model"),
    (17, "Methods", "Analytics and assumptions"),
    (18, "Methods", "Characterizing heterogeneity"),
    (19, "Methods", "Characterizing distributional effects"),
    (20, "Methods", "Characterizing uncertainty"),
    (21, "Methods", "Approach to engagement with patients and others affected by the study"),
    (22, "Results", "Study parameters"),
    (23, "Results", "Summary of main results"),
    (24, "Results", "Effect of uncertainty"),
    (25, "Results", "Effect of engagement with patients and others affected by the study"),
    (26, "Discussion", "Study findings, limitations, generalizability, and current knowledge"),
    (27, "Other relevant information", "Source of funding"),
    (28, "Other relevant information", "Conflicts of interest"),
)

#: The items only the author can answer: an analysis plan, engagement (approach and effect), funding and conflicts.
OWNER_ITEMS = frozenset({4, 21, 25, 27, 28})

#: The author's statements for those items (decided by the coordinator on the project's delegation, 2026-11-23; the author may
#: revise them). Item 4 names "the project's decision log" where the statement named its repository path, because no report
#: prints a repository path. An item without a statement here reads "awaiting the author".
OWNER_STATEMENTS = {
    4: ("No analysis plan was registered before the analyses. Every analytic choice made while building the models is "
        "recorded as a dated owner decision (D-001 onward, in the project's decision log), and each parameter's source and "
        "tier are in the registry.", ADDRESSED),
    21: ("No patients or other people affected were engaged in designing the models.", ADDRESSED),
    25: ("Not applicable: no engagement took place.", NOT_APPLICABLE),
    27: ("None. The work is self-funded by its author; no sponsor had any role in design, analysis or reporting.", ADDRESSED),
    28: ("The author developed and owns GenomeLens and may license it commercially. No other interests are declared.", ADDRESSED),
}


def _pos(x) -> float | None:
    """A positive number, or None for a missing, zero or non-numeric field (a stripped payload carries zeros)."""
    return float(x) if isinstance(x, int | float) and not isinstance(x, bool) and x > 0 else None


def _facts(payload) -> dict:
    """The fields the answers read, gathered once."""
    md = getattr(payload, "metadata", None)
    mt = dict(getattr(payload, "modeled_total", None) or {})
    unc = getattr(payload, "uncertainty", None)
    adv = getattr(payload, "advanced", None)
    m = eo.opportunity_items(payload) or {}
    decisions = [d for d in (mt.get("decisions") or ()) if isinstance(d, dict)]
    ctx = [dict(d.get("model_context") or {}) for d in decisions]
    valued = [i for i in m.get("items") or () if i.get("ent") is not None and i.get("value") is not None
              and i.get("cls") != eo.TRUE_ZERO]
    return {
        "label": str(getattr(md, "input_label", "") or ""),
        "input_type": str(getattr(md, "input_type", "") or ""),
        "synthetic": bool(getattr(md, "is_synthetic", False)),
        "perspective": str(getattr(md, "perspective", "") or ""),
        "horizon": _pos(getattr(md, "analysis_horizon_years", None)) or _pos(mt.get("horizon_years")),
        "rate": _pos(getattr(md, "discount_rate", None)) or _pos(mt.get("discount_rate")),
        "wtp": _pos(getattr(md, "willingness_to_pay", None)) or _pos(mt.get("wtp")),
        "alt_wtp": _pos((mt.get("at_alt_wtp") or {}).get("wtp")),
        "currency": str(getattr(md, "currency", "") or ""),
        "price_year": mt.get("price_year") if isinstance(mt.get("price_year"), int) else None,
        "decisions": decisions,
        "ctx": ctx,
        "valued": valued,
        "inputs": eo.shown_inputs(m),
        "sex_branches": dict(mt.get("sex_branches") or {}),
        "age_basis": dict(mt.get("age_basis") or {}),
        "payer_view": list(mt.get("payer_view") or ()),
        "societal": dict(getattr(adv, "societal", None) or {}),
        "psa": bool(getattr(unc, "psa_available", False)),
        "psa_n": int(getattr(unc, "psa_iterations", 0) or 0),
        "psa_k": int(getattr(unc, "n_parameters_varied", 0) or 0),
        "ceac": list(getattr(unc, "ceac", None) or ()),
        "tornado": list(getattr(unc, "tornado", None) or ()),
        "evpi": dict(getattr(unc, "evpi", None) or {}),
        "evppi": dict(getattr(unc, "evppi", None) or {}),
        "psa_note": str(getattr(unc, "note", "") or ""),
    }


def _named(f: dict, key: str) -> list[str]:
    """The distinct non-empty values one model-context field takes across the decisions, in order of first appearance."""
    out: list[str] = []
    for c in f["ctx"]:
        v = str(c.get(key) or "").strip()
        if v and v not in out:
            out.append(v)
    return out


def _share(f: dict, key: str) -> tuple[int, int]:
    """(decisions whose model context names `key`, decisions)."""
    return sum(1 for c in f["ctx"] if str(c.get(key) or "").strip()), len(f["ctx"])


def _answer(n: int, f: dict) -> tuple[str, str, str]:
    """(answer, status, payload fields read) for item `n`."""
    if n in OWNER_ITEMS:
        if n in OWNER_STATEMENTS:
            text, status = OWNER_STATEMENTS[n]
            return text, status, "author statement"
        return "Awaiting the owner's answer.", AWAITING, ""
    nd = len(f["decisions"])
    if n == 1:
        who = f" ({f['label']})" if f["label"] else ""
        return (f"The documents' titles name the economic analysis and the genome{who}; they do not name the interventions "
                "compared.", PARTLY, "metadata.input_label")
    if n == 2:
        if not f["valued"]:
            return "No modeled value in this genome, so page 1 has no result to summarize.", NOT_REPORTED, "modeled_total.decisions"
        return ("Page 1 of the six-page report summarizes the lead modeled value with its decision and terms; it is not a "
                "structured abstract of context, methods, results and alternative analyses.", PARTLY, "modeled_total.decisions")
    if n == 3:
        k, _ = _share(f, "comparator")
        if not nd:
            return "The dossier states the objective; no modeled value, so no model card states a decision.", PARTLY, \
                "modeled_total.decisions"
        return (f"The dossier states the objective. Model cards stating their decision and its comparator: {k} of {nd}.",
                ADDRESSED if k == nd else PARTLY, "modeled_total.decisions[].model_context.comparator")
    if n == 5:
        k, _ = _share(f, "population")
        age = f["age_basis"]
        age_txt = ("an observed age" if age.get("value") is not None and not age.get("stated_assumption") else
                   "an assumed age" if age.get("value") is not None else "no observed age")
        what = f"One genome ({f['input_type'] or 'input type not stated'}{', synthetic' if f['synthetic'] else ''}), with {age_txt}"
        if not nd:
            return what + "; no modeled value, so no source population is named.", PARTLY, "metadata.input_type, modeled_total.age_basis"
        return (what + f". Model cards naming the source population their model was built on: {k} of {nd}.",
                ADDRESSED if k == nd else PARTLY, "metadata.input_type, modeled_total.age_basis, model_context.population")
    if n == 6:
        k, _ = _share(f, "setting")
        settings = ", ".join(_named(f, "setting")) or "not named"
        cur = f" Costs are in {f['currency']}." if f["currency"] else ""
        if not nd:
            return "No modeled value, so no setting is named." + cur, PARTLY, "model_context.setting, metadata.currency"
        return (f"Model cards naming their source's setting: {k} of {nd} ({settings}).{cur}",
                ADDRESSED if k == nd else PARTLY, "model_context.setting, metadata.currency")
    if n == 7:
        k, _ = _share(f, "comparator")
        ex = "; ".join(_named(f, "comparator")[:3])
        if not nd:
            return "No modeled value, so no comparator is named.", PARTLY, "model_context.comparator"
        return (f"Decisions naming their comparator: {k} of {nd}" + (f" (for example: {ex})" if ex else "") + ".",
                ADDRESSED if k == nd else PARTLY, "model_context.comparator")
    if n == 8:
        if not f["perspective"]:
            return "The perspective is not stated in this payload.", PARTLY, "metadata.perspective"
        extra = (" A payer view of costs is shown beside it." if f["payer_view"] else "") + \
                (" A partial societal view is reported apart." if f["societal"] else "")
        return (f"{f['perspective'].capitalize()}: the Second Panel's health care sector reference case.{extra}",
                ADDRESSED, "metadata.perspective, modeled_total.payer_view, advanced.societal")
    if n == 9:
        src = _named(f, "source_horizon")
        tail = f" Source models keep their own horizon where used ({', '.join(src)})." if src else ""
        if f["horizon"] is None:
            return "The pooled reference case's horizon is not stated in this payload." + tail, PARTLY, \
                "metadata.analysis_horizon_years, model_context.source_horizon"
        return (f"{f['horizon']:g} years for the pooled reference case, chosen for interpretability rather than derived "
                f"(the parameter registry's note).{tail}", ADDRESSED,
                "metadata.analysis_horizon_years, model_context.source_horizon")
    if n == 10:
        rates = sorted({float(c["source_discount_rate"]) for c in f["ctx"]
                        if isinstance(c.get("source_discount_rate"), int | float)})
        tail = (" Source models keep their own rate where used (" + ", ".join(f"{r:.1%}" for r in rates) + ")."
                if rates else "")
        if f["rate"] is None:
            return "The reference case's discount rate is not stated in this payload." + tail, PARTLY, \
                "metadata.discount_rate, model_context.source_discount_rate"
        return (f"{f['rate']:.0%} a year for costs and effects in the reference case, the Second Panel's rate.{tail}",
                ADDRESSED, "metadata.discount_rate, model_context.source_discount_rate")
    if n == 11:
        if f["wtp"] is None:
            return ("QALYs and costs, combined as net monetary benefit; the threshold is not stated in this payload.",
                    PARTLY, "metadata.willingness_to_pay")
        alt = f", and at ${f['alt_wtp']:,.0f} beside it" if f["alt_wtp"] else ""
        return (f"QALYs and costs, combined as net monetary benefit at ${f['wtp']:,.0f} per QALY{alt}.", ADDRESSED,
                "metadata.willingness_to_pay, modeled_total.at_alt_wtp")
    if n == 12:
        return ("Health effects are each source model's own; none is measured in this genome.", PARTLY,
                "modeled_total.decisions[].sources")
    if n == 13:
        return ("QALYs are valued as each source values them; there is no preference elicitation for this report.", PARTLY,
                "modeled_total.decisions[].sources")
    if n == 14:
        py = f" to {f['price_year']} dollars" if f["price_year"] else ""
        return (f"Costs are each source's, restated{py}; resource use is each source's own and is not enumerated here.",
                PARTLY, "modeled_total.price_year")
    if n == 15:
        k, _ = _share(f, "source_price_year")
        if not f["price_year"]:
            return ("The price year is not stated in this payload.", PARTLY, "modeled_total.price_year")
        return (f"{f['currency'] or 'US dollars'} at {f['price_year']} prices: each cost is restated once from its source's "
                f"price year by the BLS CPI-U medical-care index (decisions D-038 and D-039). Model cards stating their source's "
                f"price year: {k} of {nd}.", ADDRESSED if k == nd else PARTLY,
                "modeled_total.price_year, model_context.source_price_year")
    if n == 16:
        what = ("Each model card names its method and its source study" if any(d.get("method") for d in f["decisions"])
                else "No modeled value, so no model is described")
        return (what + "; no structural diagram is shown, and the report does not say whether the model is publicly "
                "available.", PARTLY, "modeled_total.decisions[].method")
    if n == 17:
        c = Counter(str(x.get("provenance_tier") or "") for x in f["inputs"])
        if not f["inputs"]:
            return ("No modeled value has itemized inputs; validation is described in the dossier's verification section.",
                    PARTLY, "modeled_total.decisions[].inputs")
        return (f"{len(f['inputs'])} inputs behind the modeled values, each with its evidence tier: "
                f"{c.get('published', 0)} published, {c.get('derived', 0)} derived, {c.get('assumption', 0)} assumptions. "
                "What was verified, and what was not, is in the dossier.", ADDRESSED, "modeled_total.decisions[].inputs")
    if n == 18:
        nb = len(f["sex_branches"])
        gap = " The decision layer's subgroup analysis is not carried in the payload, so it is not reported here."
        if not nb:
            return "No result is reported by subgroup." + gap, NOT_REPORTED, "modeled_total.sex_branches"
        return (f"Values are given for each sex where a model is sex-specific ({nb} sex branches).{gap}", PARTLY,
                "modeled_total.sex_branches")
    if n == 19:
        return ("Not reported: no analysis by an equity-relevant group is carried in the payload. The pooled section's "
                "age-based Atkinson figure describes how remaining health is spread across age bands; it is not an equity "
                "analysis.", NOT_REPORTED, "")
    if n == 20:
        voi = []
        if f["evpi"]:
            voi.append("EVPI")
        if f["evppi"]:
            voi.append("EVPPI by regression on the same draws")
        if not f["psa"]:
            why = f" ({f['psa_note']})" if f["psa_note"] else ""
            return (f"No probabilistic analysis in this run{why}. Per-carrier values carry their sources' printed ranges where "
                    "stored.", PARTLY, "uncertainty.psa_available, uncertainty.note")
        tail = (", " + " and ".join(voi)) if voi else ""
        return (f"Probabilistic analysis of the pooled reference case ({f['psa_n']:,} draws over {f['psa_k']} registry "
                f"parameters), a one-way tornado{tail}. Per-carrier values carry their sources' printed ranges where stored. "
                "No research study is proposed, so EVSI is not computed.", ADDRESSED,
                "uncertainty.psa_iterations, uncertainty.n_parameters_varied, uncertainty.tornado, uncertainty.evpi, "
                "uncertainty.evppi")
    if n == 22:
        if not f["inputs"]:
            return "No modeled value has itemized inputs to tabulate.", PARTLY, "modeled_total.decisions[].inputs"
        return (f"The inputs tables give every input of each modeled value with its value, tier and source ({len(f['inputs'])} "
                "in this report).", ADDRESSED, "modeled_total.decisions[].inputs")
    if n == 23:
        if not f["valued"]:
            return "No modeled value in this genome; each result is classed with its reason.", PARTLY, "modeled_total.decisions"
        return (f"Page 1 and the cost-effectiveness plane: each of the {len(f['valued'])} modeled values with its QALY "
                "change, its cost change and its net monetary benefit.", ADDRESSED, "modeled_total.decisions")
    if n == 24:
        have = (["an acceptability curve"] if f["ceac"] else []) + (["EVPI"] if f["evpi"] else [])
        lead = (f"For the pooled reference case: {' and '.join(have)}. " if have and f["psa"] else "")
        return (lead + "The effect of the discount rate and the time horizon on the per-carrier values is not reported.",
                PARTLY, "uncertainty.ceac, uncertainty.evpi")
    if n == 26:
        return ("The limitations page: research-grade genomic calls, an assumed age where none is observed, and the findings "
                "not assessed.", ADDRESSED, "")
    raise ValueError(f"no CHEERS 2022 item {n}")


def checklist(payload) -> list[dict]:
    """The 28 items for this payload: number, section, item, answer, status and the payload fields the answer read."""
    f = _facts(payload)
    out = []
    for n, section, item in ITEMS:
        answer, status, reads = _answer(n, f)
        out.append({"n": n, "section": section, "item": item, "answer": answer, "status": status, "reads": reads})
    return out


def counts(payload) -> dict[str, int]:
    """How many of the 28 items carry each status, every status present (zero when none)."""
    c = Counter(r["status"] for r in checklist(payload))
    return {s: c.get(s, 0) for s in STATUSES}


def _e(s) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


_STATUS_CLASS = {ADDRESSED: "a", PARTLY: "p", NOT_REPORTED: "n", NOT_APPLICABLE: "p", AWAITING: "o"}


def checklist_html(payload, items: range | None = None) -> str:
    """The checklist as the dossier prints it: number, item, what this report does, status (`items`, a range of numbers, for one sheet)."""
    rows = [r for r in checklist(payload) if items is None or r["n"] in items]
    body = "".join(
        f'<tr><td class="n" style="text-align:left;font-weight:700">{r["n"]}</td><td><b>{_e(r["item"])}</b></td>'
        f'<td>{_e(r["answer"])}</td><td class="st"><span class="ev-st {_STATUS_CLASS[r["status"]]}">{_e(r["status"])}'
        f'</span></td></tr>' for r in rows)
    return ('<table class="ev-t ev-chk" style="font-size:10px"><colgroup><col style="width:4%"><col style="width:22%">'
            '<col style="width:55%"><col style="width:19%"></colgroup><thead><tr><th>#</th><th>CHEERS 2022 item</th>'
            '<th>What this report does (read from its payload)</th><th>Status</th></tr></thead>'
            f'<tbody>{body}</tbody></table>')


# ── the reference-case alignment table ────────────────────────────────────────────────────────────────────────────
NOT_CHECKED = "not checked"

#: The texts each external cell was traced to.
ALIGNMENT_SOURCES = (
    "ICER: ICER's Reference Case for Economic Evaluations (2026), table 1; ICER 2023 Value Assessment Framework, section 3.4.",
    "NICE: health technology evaluations manual (PMG36), table 4.1, sections 4.4, 4.5, 4.7 and 4.12, and chapter 6.",
    "Second Panel: Sanders GD, et al., JAMA 2016 (abstract); its discount rate as the parameter registry cites it; its "
    "recommendation on unrelated costs as CHEERS 2022 summarizes it.",
)


def alignment(payload) -> list[dict]:
    """One row per element: ICER, NICE and the Second Panel as their texts set it; GenomeLens from the payload; the deviation."""
    f = _facts(payload)
    gl_persp = (f"{f['perspective'].capitalize() or 'Not stated'}"
                + ("; a payer view of costs beside it" if f["payer_view"] else "")
                + ("; a partial societal view reported apart" if f["societal"] else ""))
    gl_h = (f"{f['horizon']:g} years (the pooled reference case)" if f["horizon"] else "Not stated in this payload") + \
        ("; each source model's own where used" if _named(f, "source_horizon") else "")
    gl_r = f"{f['rate']:.0%} a year" if f["rate"] else "Not stated in this payload"
    gl_w = (f"${f['wtp']:,.0f} per QALY" + (f", and ${f['alt_wtp']:,.0f} beside it" if f["alt_wtp"] else "")
            if f["wtp"] else "Not stated in this payload")
    gl_u = (f"Probabilistic analysis of the pooled reference case ({f['psa_n']:,} draws), a one-way tornado"
            + (", EVPI" if f["evpi"] else "") if f["psa"] else "No probabilistic analysis in this run")
    py = f" to {f['price_year']}" if f["price_year"] else ""
    return [
        {"element": "Perspective",
         "icer": "Health care system (default); societal as a scenario, or as a co-base case when societal effects are large",
         "nice": "Costs: NHS and personal social services. Outcomes: all health effects, for patients and, when relevant, carers",
         "second_panel": "Two reference cases, health care sector and societal, with an impact inventory",
         "genomelens": gl_persp,
         "deviation": "No full societal reference case: the societal view is partial. Reason not recorded."},
        {"element": "Time horizon",
         "icer": "Lifetime (default)",
         "nice": "Long enough to reflect all important differences in costs or outcomes; usually lifetime",
         "second_panel": NOT_CHECKED,
         "genomelens": gl_h,
         "deviation": "The pooled reference case is shorter than lifetime: chosen for interpretability rather than derived "
                      "(the parameter registry's note on the horizon)."},
        {"element": "Discount rate",
         "icer": "3% a year for costs and outcomes",
         "nice": "3.5% a year for costs and health effects (1.5% in specific circumstances)",
         "second_panel": "3% a year for costs and effects",
         "genomelens": gl_r,
         "deviation": ("Matches ICER and the Second Panel; NICE's rate is the UK's." if f["rate"] == 0.03 else
                       "Differs from the 3% of ICER and the Second Panel. Reason not recorded." if f["rate"] else
                       "Not stated in this payload.")},
        {"element": "Outcome measure",
         "icer": "QALYs and equal value life-years gained (evLYG)",
         "nice": "QALYs; EQ-5D preferred for adults, valued by a representative sample of the UK population",
         "second_panel": NOT_CHECKED,
         "genomelens": "QALYs, as each source model values them",
         "deviation": "No evLYG; utilities are each source's own. Reason not recorded."},
        {"element": "Threshold",
         # a source's amounts are written in USD without a dollar sign, which is reserved for the engine's own money
         "icer": "Threshold analyses at USD 50,000, 100,000, 150,000 and 200,000 per QALY and per evLYG",
         "nice": "£25,000 to £35,000 per QALY; net health benefit presented at £25,000 and £35,000",
         "second_panel": NOT_CHECKED,
         "genomelens": gl_w,
         "deviation": "One threshold in 2026 dollars (decision D-038), not ICER's four-value grid."},
        {"element": "Inflation index",
         "icer": "Personal consumption expenditures, health care services (PCE-H)",
         "nice": NOT_CHECKED,
         "second_panel": NOT_CHECKED,
         "genomelens": f"BLS CPI-U medical care{py}",
         "deviation": "Differs from ICER's PCE-H; the index is decision D-038."},
        {"element": "Future unrelated medical costs",
         "icer": "Included: future related and unrelated health care costs",
         "nice": "Related costs in added years of life included; unrelated costs excluded",
         "second_panel": "Related and unrelated costs in added years of life included",
         "genomelens": "Not counted: the engine's impact inventory has no row for them",
         "deviation": "Matches NICE; differs from ICER and the Second Panel. Reason not recorded."},
        {"element": "Uncertainty",
         "icer": "Probabilistic analysis, one-way sensitivity with tornado diagrams, scenario analyses",
         "nice": "Probabilistic analysis preferred; deterministic analyses and tornado diagrams to find the influential "
                 "parameters",
         "second_panel": NOT_CHECKED,
         "genomelens": gl_u,
         "deviation": "Per-carrier values carry their sources' printed ranges, not a joint probabilistic analysis."},
        {"element": "Equity",
         "icer": "Reports the Health Improvement Distribution Index (HIDI); applies no distributional equity weights",
         "nice": "A QALY weighs the same whoever gains it, except in specific circumstances; distributional analysis only as "
                 "supporting evidence",
         "second_panel": NOT_CHECKED,
         "genomelens": "No analysis by an equity-relevant group (CHEERS item 19)",
         "deviation": "Not reported."},
    ]


def alignment_html(payload) -> str:
    """The alignment table as the dossier and the payer brief print it, with its sources beneath."""
    cols = (("element", "Element"), ("icer", "ICER"), ("nice", "NICE"), ("second_panel", "Second Panel"),
            ("genomelens", "GenomeLens (this report)"), ("deviation", "Deviation, and what it rests on"))
    head = "".join(f"<th>{_e(t)}</th>" for _, t in cols)
    body = "".join("<tr>" + "".join(f"<td>{'<b>' + _e(r[k]) + '</b>' if k == 'element' else _e(r[k])}</td>"
                                    for k, _ in cols) + "</tr>" for r in alignment(payload))
    return ('<table class="ev-t ev-align" style="font-size:9.5px"><colgroup><col style="width:11%"><col style="width:17%">'
            '<col style="width:17%"><col style="width:15%"><col style="width:20%"><col style="width:20%"></colgroup>'
            f'<thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>'
            '<p class="ev-cap">' + _e(" ".join(ALIGNMENT_SOURCES)) + " A cell marked “not checked” was not traced to "
            "a text read for this table.</p>")


def counts_sentence(payload) -> str:
    """The six-page report's reporting-standard sentence, from `counts` (a project item still awaiting him is named as such)."""
    c = counts(payload)
    parts = [f"this report addresses {c[ADDRESSED]}", f"addresses {c[PARTLY]} in part",
             f"does not report {c[NOT_REPORTED]}"]
    if c[NOT_APPLICABLE]:
        parts.append(f"finds {c[NOT_APPLICABLE]} not applicable")
    tail = f"; {c[AWAITING]} await the owner" if c[AWAITING] else ""
    return f"CHEERS 2022: of its 28 items, {', '.join(parts[:-1])}, and {parts[-1]}{tail}."
