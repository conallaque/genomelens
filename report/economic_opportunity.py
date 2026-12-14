# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pages 1-5 of the individual economic report (release pass 3, 2026-09-28).

WHY THIS EXISTS. The economic sheet led with audit statements ("None
supported", "Not established with available context") and printed a
defensible modeled value, such as a Lynch syndrome surveillance NMB, only in
its section B. The project's standard for the public product: commercially
legible first, scientifically qualified immediately afterward. The caveat
sits next to the claim; it does not replace it.

    page 1  the headline: finding, decision pathway, modeled value, its
            health and cost terms, the other modeled values (never added),
            and one qualification line
    page 2  every economic result of the genome in one ranked table
    page 3  how the headline value is calculated, step by step
    page 4  what was not monetized, and why
    page 5  why the result is auditable
    then    the detailed model record (the category sections, unchanged)

PRESENTATION ONLY. No arithmetic is done here. Every figure is a canonical
result's own value, anchored to its entity (report/econ_anchor.py) inside a
row that carries its state badge, so tools/econ_parity checks these pages as
it checks the category sections. The classification reads the category
sections' own row groups (`economic_category_parts(...)["groups"]`), so the
two views cannot disagree about what a row is.

HEADLINE ELIGIBILITY. A value is headlined only when the report can trace
finding -> decision -> health consequence -> economic consequence: a
positive expected value today (or, when there is none, per person once the
decision arises), with a QALY term, a cost whose price year is known, and no
measured null. Carrier status without a decision, an unquantified or
technically unresolved finding, an alternative model and a value to
relatives never headline.
"""
from __future__ import annotations

import html as _html
import re

from econ.parameters.params import price_year as _price_year
from econ.parameters.params import price_year_label as _py_label
from econ.parameters.params import value as _param_value
from econ.parameters.params import wtp_text as _wtp_text
from report import econ_anchor as _ea
from report.components.provenance_label import shown_values_html as _shown_values_html
from report.model_grade_line import html_for_result as _grade_html

#: the public classes, in the order the ranked table lists them
PRIMARY, STANDARDIZED, ALTERNATIVE, FAMILY, CONDITIONAL, NEGATIVE = (
    "PRIMARY MODELED", "STANDARDIZED MODELED", "ALTERNATIVE MODELED",
    "FAMILY / CASCADE-TESTING VALUE", "CONDITIONAL", "NEGATIVE")
TRUE_ZERO, UNQUANTIFIED, UNRESOLVED = ("TRUE ZERO", "UNQUANTIFIED",
                                       "TECHNICALLY UNRESOLVED")
#: a finding with no counted value that shows a labeled, flagged estimate (E-894): never "not quantified" and never added to a total
ESTIMATED = "ESTIMATED (NOT IN TOTALS)"
#: a testing-strategy average (the value of testing everyone, per person
#: tested) is never a personal genomic value (project, 2026-09-28)
TESTING = "TESTING-STRATEGY / POPULATION-LEVEL VALUE"
CLASS_ORDER = (PRIMARY, STANDARDIZED, ALTERNATIVE, FAMILY, TESTING, CONDITIONAL,
               NEGATIVE, TRUE_ZERO, ESTIMATED, UNQUANTIFIED, UNRESOLVED)

#: one line per class, for the ranked table's legend
CLASS_MEANING = {
    PRIMARY: "the selected model's expected value today, counted",
    STANDARDIZED: "the value per person once the decision arises; not an "
                  "expected value today, because the chance it arises is not "
                  "sourced or not yet reached",
    ALTERNATIVE: "another supported model or strategy for the same decision; "
                 "a sensitivity scenario, never added",
    FAMILY: "accrues to relatives through targeted testing; a different "
            "beneficiary, never added to the individual's value",
    TESTING: "the average value of a testing strategy per person tested, from a "
             "population model; it does not apply to this genotype as a personal "
             "value, and is never added",
    CONDITIONAL: "holds only if a stated clinical circumstance applies; "
                 "never added",
    NEGATIVE: f"modeled, and costs exceed the health gain valued at {_wtp_text()} "
              "per QALY",
    TRUE_ZERO: "the evidence supports no incremental benefit from the decision (a measured null in a trial, or a guideline that holds "
               "care does not change), so no incremental value",
    ESTIMATED: "no counted value, but a labeled estimate is shown beside the finding, calculated from published figures and flagged where "
               "uncertain; it is in no total, and the row is neither unquantified nor $0",
    UNQUANTIFIED: "the pathway may matter, but no economic evidence supports "
                  "a figure; not $0",
    UNRESOLVED: "the genomic input cannot support the call the decision "
                "needs; not $0",
}

#: THE EVIDENCE HIERARCHY (presentation, 2026-10-22): every class a reader can meet, in order, with the engine class (or badge) it is read
#: from. Definitions only; no classification is made or changed here.
HIERARCHY = (
    ("Evidence-supported", "every model input is sourced and the value does not rest on an age that is stated rather than observed (badge EVIDENCE-QUALIFIED)"),
    ("Primary modeled", "the selected economic model for a decision; it may depend on the stated assumptions shown beside it"),
    ("Once the decision arises", "the value per person if the decision arises; not an expected value today"),
    ("Alternative modeled", "a competing model or sensitivity scenario for the same decision; never added to the primary result"),
    ("Conditional", "valid only if a stated clinical or treatment condition holds; never added"),
    ("Family / cascade-testing", "accrues to relatives or another beneficiary; never in the individual's personal total"),
    ("Population / testing strategy", "a value per person screened or tested in a population, not this person's value; never added"),
    ("Hypothetical / projected", "an exploratory scenario on stated assumptions, not an observed or established benefit; in no total"),
    ("Negative", f"modeled, and the costs exceed the health gain valued at {_wtp_text()} per QALY; shown, never hidden"),
    ("True zero", "the evidence supports no incremental benefit or change in care within the defined decision"),
    ("Estimated, in no total", "no counted value, but a labeled estimate calculated from published figures is shown beside the finding; flagged where uncertain, never added"),
    ("Unquantified", "potentially relevant, but the evidence is insufficient for a monetary value; not $0"),
    ("Technically unresolved", "the genomic evidence cannot reliably support the interpretation the decision needs; not $0"),
    ("Not applicable", "the model or intervention does not apply to the assessed context (sex, age or setting); not $0"),
)

_ASSESSED_UNRESOLVED = ("TECHNICALLY_UNRESOLVED", "NOT_ASSESSABLE")


BASIS_PHRASE = {"PUBLISHED": "a published model's printed outputs, restated by stated arithmetic where the source prints another unit",
                "HYPOTHETICAL": "hypothetical: built from published components and stated assumptions, not a published model's result"}


def persp_stated(setting, bare: bool = False) -> str:
    """A setting as the PERSPECTIVE row of a card prints it: the perspective and the cost basis it states, without the sentence that describes the
    model ("; engine lifetime model from published inputs"), which is not a perspective (third review, 2026-10-24). `bare` also drops the word
    "perspective" for a row that is already labeled "Perspective"."""
    t = re.sub(r";\s*engine lifetime model from published inputs", "", str(setting or "").strip()).strip(" ,;")
    if bare:
        t = re.sub(r"\s+perspective\b", "", t).strip(" ,;")
    return t or "not stated"


def persp_label(setting) -> str:
    """The perspective a setting states, short ("US, health-care sector"), without the model description that may follow it: a setting reads
    'US, health-care sector perspective (Medicare-based costs); engine lifetime model from published inputs', and printing all of it after
    "perspective:" called the model description a perspective (second reading, 2026-10-23)."""
    t = str(setting or "").strip()
    if not t:
        return "not stated"
    t = re.sub(r"\s*\(Medicare-based costs\)", "", t).replace("; engine lifetime model from published inputs", "")
    return re.sub(r"\s+perspective\b", "", t).strip(" ,;") or "not stated"


def _comparator_note(m: dict, h: dict) -> str:
    """A short form of the decision's own statement that its comparator is an assumption, for the lead card (report.economic_views)."""
    from report import economic_views as V
    t = V.comparator_assumption(m, h)
    return (t[:1].lower() + t[1:]) if t else ""


def _icer_cell(h: dict) -> str:
    """The lead's cost per QALY gained, calculated from its own incremental cost and QALYs, or why there is none (a value that gains
    health at lower cost dominates its comparator, so none is needed); report.economic_views."""
    from report import economic_views as V
    return V.icer_cell_html(h)


def _secondary_of(m: dict, h: dict):
    """The labeled secondary published-strategy comparison of the headline decision, or None (report.economic_views)."""
    from report import economic_views as V
    return V.secondary_comparison(m, h)


def _basis_html(m: dict, h: dict) -> str:
    """The model basis of the headline value, in plain words, on the page itself: a reader can tell a published result from an
    assumption-based scenario without opening a model card."""
    key = str(((h.get("row") or {}).get("context") or {}).get("decision") or "")
    mt = (m or {}).get("mt") or {}
    for d in list(mt.get("decisions") or ()) + list(mt.get("alternatives") or ()):
        if str(d.get("decision") or "") == key and d.get("model_basis") in BASIS_PHRASE:
            return f'<div class="gl-path">Model basis: {_esc(BASIS_PHRASE[d["model_basis"]])}.</div>'
    return ""


def standardized_age(sc: dict) -> str:
    """The standardized assumed age, as printed, when the run's age is a stated assumption; "" when the age is observed."""
    if str((sc or {}).get("provenance") or "") != "stated_assumption" or (sc or {}).get("age") is None:
        return ""
    return f"{float(sc['age']):g}"


def evidence_dimensions(it: dict, sc: dict) -> tuple[str, str]:
    """(model evidence quality, donor applicability) of a result, read from its own ledger context and the run's scenario record: two
    separate questions (brief 2026-10-22, section 5). Text only; nothing is derived."""
    ctx = ((it or {}).get("row") or {}).get("context") or {}
    model = str(ctx.get("model_evidence") or "").strip()
    donor = str(ctx.get("donor_context") or (sc or {}).get("donor_context") or "").strip()
    if not model:
        model = ("every material input sourced" if str(it.get("badge") or "").startswith("EVIDENCE-QUALIFIED")
                 else "rests on the stated assumptions listed with it")
    if not donor:
        donor = "established for this input" if not standardized_age(sc) else "not established: the age is assumed, not observed"
    return model, donor

#: the statement of model selection the author approved for public use
#: (release pass 3, PART XI): methodology, never the ranking order
SELECTION_STATEMENT = (
    "Where multiple economic models are available, GenomeLens evaluates "
    "evidence relevance, population applicability, intervention comparability, "
    "parameter provenance, and uncertainty. Alternative supported models may be "
    "retained as sensitivity scenarios.")


def _esc(x) -> str:
    return _html.escape(str(x if x is not None else ""))


def _m(v) -> str:
    """The category sections' own money format (the parity audit reads both)."""
    from report.renderers import _never_false_zero
    v = float(v)
    z = _never_false_zero(v, 2)
    if z:
        return z
    f = ",.2f" if 0 < abs(v) < 10 else ",.0f"
    return f"-${abs(v):{f}}" if v < 0 else f"${v:{f}}"


def _short(text: str, n: int = 118) -> str:
    """The first clause of a reason, cut at a word boundary."""
    t = re.sub(r"\s+", " ", str(text or "")).strip()
    t = re.sub(r"^(valued at zero|not priced|actionable finding with no "
               r"economic anchor(?: yet| for this gene)?)\s*[:;,-]?\s*", "", t,
               flags=re.I)
    for sep in ("; ", ". ", " (PMID", " — "):
        i = t.find(sep)
        while 25 < i < n and t[:i].count("(") > t[:i].count(")"):      # a cut inside a parenthesis would leave it open ("(TOPIC, PMID 26072396")
            i = t.find(sep, i + 1)
        if 25 < i < n:
            t = t[:i]
            break
    if len(t) > n:
        t = t[:n].rsplit(" ", 1)[0].rstrip(",;:") + " …"
    if t.count("(") > t.count(")"):                                    # an open parenthesis at the end of a cut text goes, with what it holds
        t = t[:t.rfind("(")].rstrip(" ,;:") + " …"
    return t[:1].upper() + t[1:] if t else ""


def _comps(r) -> dict:
    return {c.get("quantity"): c.get("value") for c in r.get("components") or ()}


def _split_label(label: str) -> tuple[str, str]:
    """('Lynch syndrome carrier identified', 'colonoscopy surveillance')."""
    s = str(label or "")
    if ": " in s:
        a, b = s.split(": ", 1)
        return a.strip(), b.strip()
    return s.strip(), ""


def _phenotype(mt: dict, genes) -> str:
    """A pharmacogenomic decision's finding: the gene's called phenotype, from
    the finding rows the decision prices ("CYP2C19 Intermediate Metabolizer")."""
    for g in genes or ():
        for e in list(mt.get("excluded") or ()) + list(mt.get("routed_out") or ()):
            lab = str(e.get("label") or "")
            m_ = re.match(rf"^{re.escape(str(g))}\s+([A-Z][A-Za-z -]*?(?:Metabolizer|"
                          rf"Function|Expresser|Acetylator|Sensitivity))\b", lab)
            if m_:
                return f"{g} {m_.group(1)}"
    return ""


def _zero_cls(r, modeled_cls):
    """THE LEDGER DECIDES WHAT A ZERO IS (project, 2026-10-22: qualified_economics.results is authoritative): a $0 is a true zero (a
    measured null) only when its ledger row says so -- state TRUE_ZERO or an evidence-qualified row; any other zero is a modeled zero
    under its assumptions, kept in its modeled class."""
    r = r if isinstance(r, dict) else {}
    return TRUE_ZERO if (r.get("economic_state") == "TRUE_ZERO" or r.get("qualification") == "evidence_qualified") else modeled_cls


def _true_zero_why(r: dict) -> str:
    """Why a modeled row is a true zero, by its own kind: a measured null (a trial or meta-analysis found no significant outcome difference; a
    guideline may still advise a drug-level change, as CPIC does for CYP3A5 and tacrolimus) or a guideline that holds care does not change."""
    first = str((r.get("reasons") or [""])[0] if isinstance(r.get("reasons"), (list, tuple)) else "").upper()
    if first.startswith("MEASURED NULL"):
        return "a measured null: the evidence finds no significant outcome difference"
    if first.startswith("NO CHANGE IN CARE"):
        return "no change in care: a guideline holds that care does not change at this genotype"
    return "the evidence supports no incremental benefit"


_MODELED_ZERO_WHY = "a modeled zero: the modeled decision changes neither health nor cost under its assumptions; not a measured null"

_STEP_IN_REF = re.compile(r"fitted (\d\.\d+) \(3-yearly\), 0\.05 lower per year shorter")
_EVERY_N_YEARS = re.compile(r"colonoscopy every (\d+) years")


def _effect_assumption(mt: dict, key: str) -> str:
    """THE ASSUMED STEP BEHIND A SHORTER SURVEILLANCE INTERVAL, STATED AS ONE (final review R9 M8, 2026-10-24): the value of colonoscopy every
    2 years rests on a hazard ratio of 0.535, which is the fitted 3-yearly 0.585 less the source's stated assumption of 0.05 for each year
    shorter, about 12% more risk reduction than the fit; the page listed the age, the timing and the comparator and not this. The text is read
    from the decision's own input, so a 3-yearly row (the fitted value itself) says nothing."""
    d = next((x for x in mt.get("decisions") or () if str(x.get("decision")) == key), None) or {}
    for i in d.get("inputs") or ():
        m, n = _STEP_IN_REF.search(str(i.get("ref") or "")), _EVERY_N_YEARS.search(str(i.get("name") or ""))
        if m and n and int(n.group(1)) < 3 and str(i.get("name") or "").startswith("hazard ratio"):
            _which = "yearly" if int(n.group(1)) == 1 else f"{n.group(1)}-yearly"
            return (f"the {_which} effect (hazard ratio {float(i['value']):g}) is the source's assumption: "
                    f"{0.05 * (3 - int(n.group(1))):.2f} below its fitted 3-yearly {m.group(1)}")
    return ""


def decision_record(m: dict, it: dict) -> dict:
    """The modeled-total decision (or alternative) record a ledger row was built from, by its decision id; {} when none."""
    ctx = ((it.get("row") or {}).get("context") or {}) if isinstance(it.get("row"), dict) else {}
    key = str(ctx.get("decision") or "")
    if not key:
        return {}
    mt = m.get("mt") or {}
    for d in list(mt.get("decisions") or ()) + list(mt.get("alternatives") or ()):
        if str(d.get("decision") or "") == key:
            return d
    base = re.sub(r"_after_10y$", "", key)
    for d in mt.get("decisions") or ():
        if str(d.get("decision") or "") == base:
            return d
    return {}


def shown_inputs(m: dict) -> list:
    """What a page's provenance sentence speaks for (A3, 2026-11-22): every itemized input of each modeled value with
    a figure, with its evidence tier and its source, as records `econ.qualification.finding_provenance.gated_claim`
    checks."""
    out: list = []
    for it in (m or {}).get("items") or ():
        if it.get("ent") is None or it.get("value") is None or it.get("cls") == TRUE_ZERO:
            continue
        for x in decision_record(m, it).get("inputs") or ():
            out.append({"display_name": str(x.get("name") or "?"), "provenance_tier": str(x.get("tier") or ""),
                        "source": str(x.get("citation") or "")})
    return out


def opportunity_items(payload) -> dict:
    """Every economic result of the genome, classed for the public pages."""
    from report.renderers import economic_category_badge, economic_category_parts
    parts = economic_category_parts(payload) or {}
    g = parts.get("groups")
    if not g:
        return {}
    mt, ments = g["mt"], g["ments"]
    dec_idx = {str(d.get("decision") or ""): i
               for i, d in enumerate(mt.get("decisions") or ())}
    items = []

    def _base(r, cls, *, value, ent, dq=None, dc=None, dc_counted=True,
              unit="", why="", dc_comp_ent=None):
        ctx = r.get("context") or {} if isinstance(r, dict) else {}
        finding, decision = (_tidy_cut(x) for x in _split_label(ctx.get("label") or r.get("source_finding") or ""))
        genes = ", ".join(ctx.get("genes") or ()) or str(r.get("source_finding") or "")
        if not decision:
            # a decision row names the decision, not the finding: the finding
            # is the gene's phenotype, and the decision is the pathway
            decision = finding
            finding = (_phenotype(mt, ctx.get("genes") or ())
                       or (f"{genes} finding" if genes and len(genes) <= 30 else ""))
            if not finding:
                finding, decision = decision, ""
        limits = [str(d.get("detail") or "") for d in
                  (r.get("qualification_detail") or {}).get("dimensions") or ()
                  if d.get("status") != "evidence_qualified" and d.get("detail")]
        _eff = _effect_assumption(mt, str(ctx.get("decision") or ""))
        if _eff:
            limits.append(_eff)
        c = _comps(r)
        decision = _tidy_cut(ctx.get("intervention")) or decision
        _th = str(r.get("time_horizon") or "")
        if (_th.startswith(("the next 10 years", "after the first 10 years")) and decision
                and cls != STANDARDIZED):
            decision = f"{decision} ({_th})"          # a window of one decision
        return {"cls": cls, "row": r, "ent": ent, "value": value,
                "badge": economic_category_badge(ent) if ent is not None else "",
                "finding": finding, "decision": decision,
                "genes": genes, "dq": dq, "dc": dc, "dc_counted": dc_counted,
                "dc_ent": dc_comp_ent if dc_comp_ent is not None else ent,
                "dly": c.get("DELTA_LY"),
                # a person-perspective row's insurer cost and full-cost NMB (F1, 2026-10-09)
                "pc": c.get("PAYER_COST_2019_USD") if ent is not None
                and "PAYER_COST_2019_USD" in dict(ent.components) else None,
                # never the headline (project, 2026-10-09; econ.modeled_total.NOT_HEADLINED)
                "headline_refused": str(ctx.get("headline_refused") or ""),
                # a figure's own draws only: the once-arises value's entity has
                # none, and the expected row's range is another quantity's
                "p5": c.get("PSA_P05") if ent is not None and "PSA_P05" in dict(ent.components) else None,
                "p95": c.get("PSA_P95") if ent is not None and "PSA_P95" in dict(ent.components) else None,
                "unit": unit, "why": why, "limits": limits,
                # A LOW-CONFIDENCE CALL NEVER SITS INVISIBLY UNDER A HEADLINE
                # (project, 2026-09-28): carried to page 1, the tiles and the summary
                "low_conf": any("low confidence" in x for x in limits),
                "conditions": [str(x) for x in r.get("conditions") or ()],
                "horizon": str(r.get("time_horizon") or ctx.get("source_horizon") or ""),
                "setting": str(ctx.get("setting") or r.get("perspective") or ""),
                "population": str(ctx.get("population") or ""),
                "per": str(ctx.get("per") or ""),
                "comparator": str(ctx.get("comparator") or r.get("comparator") or ""),
                "price_year": ctx.get("cost_price_year") or r.get("price_year"),
                "sources": [str(s) for s in ctx.get("sources") or r.get("provenance") or ()],
                "decision_key": str(ctx.get("decision_key") or ctx.get("decision") or ""),
                "stage": str(ctx.get("stage") or ""),
                "other_estimand": str(ctx.get("other_estimand") or ""),
                "measured_null": any(str(d.get("detail") or "").startswith("measured null")
                                     for d in (r.get("qualification_detail") or {}).get("dimensions") or ()
                                     if d.get("dimension") == "health_effect")}

    # the expected value today: sections S, A and B; and, beside a value
    # weighted by the chance its decision arises, the value once it does
    # (one per decision: its two windows carry the same per-person value)
    _once = set()
    for r in list(g["s"]) + list(g["a"]) + list(g["b"]):
        v = r.get("value")
        if v is None:
            continue
        _cx = r.get("context") or {}
        _xi = dec_idx.get(str(_cx.get("decision") or "")) if _cx.get("list") == "decisions" else None
        _xe = ments.get(_ea.modeled_row_key("IFEXPOSED", _xi)) if _xi is not None else None
        _base_key = re.sub(r"_after_10y$", "", str(_cx.get("decision") or ""))
        if (_xe is not None and _cx.get("value_if_exposed") is not None
                and _cx.get("exposure") not in (None, 1, 1.0) and _base_key not in _once):
            _once.add(_base_key)
            _hx = _cx.get("health_if_exposed") or {}
            _vx = float(_cx["value_if_exposed"])
            _it = _base(r, STANDARDIZED if _vx > 0 else NEGATIVE if _vx < 0 else _zero_cls(r, STANDARDIZED),
                        value=_vx, ent=_xe, dq=_hx.get("dqaly"), dc=_hx.get("dcost_2019"),
                        dc_counted=_hx.get("dcost_counted", True),
                        unit=str(_cx.get("if_exposed_label") or "per person for whom it arises"),
                        why=("once the decision arises; its expected value today, weighted "
                             "by the chance it arises, is the primary row"))
            items.append(_it)
        c = _comps(r)
        ctx = r.get("context") or {}
        v = float(v)
        cls = PRIMARY if v > 0 else NEGATIVE if v < 0 else _zero_cls(r, PRIMARY)
        it = _base(r, cls, value=v, ent=_ea.result_entity(r),
                   dq=c.get("DELTA_QALY"), dc=c.get("DELTA_COST_2019_USD"),
                   dc_counted=ctx.get("dcost_counted", True),
                   why=("counted: the selected model's expected value" if v > 0 else
                        f"counted: costs exceed the health gain at {_wtp_text()} per QALY"
                        if v < 0 else _true_zero_why(r) if cls == TRUE_ZERO else _MODELED_ZERO_WHY))
        items.append(it)
    # not calculated today: the value once the decision arises (STANDARDIZED)
    for r in g["e"]:
        ctx = r.get("context") or {}
        xi = dec_idx.get(str(ctx.get("decision") or "")) if ctx.get("list") == "decisions" else None
        xe = ments.get(_ea.modeled_row_key("IFEXPOSED", xi)) if xi is not None else None
        vx = ctx.get("value_if_exposed")
        if xe is None or vx is None:
            items.append(_base(r, UNQUANTIFIED, value=None, ent=None,
                               why=_short(ctx.get("today_reason") or "not calculated")))
            continue
        hx = ctx.get("health_if_exposed") or {}
        vx = float(vx)
        items.append(_base(
            r, STANDARDIZED if vx > 0 else NEGATIVE if vx < 0 else _zero_cls(r, STANDARDIZED),
            value=vx, ent=xe, dq=hx.get("dqaly"), dc=hx.get("dcost_2019"),
            dc_counted=hx.get("dcost_counted", True),
            unit=str(ctx.get("if_exposed_label") or "per person for whom it arises"),
            why=("once the decision arises; the chance that it arises is not "
                 "sourced, so no expected value today")))
    # alternatives and the value to relatives
    alt_why = g["alt_why"]
    for r in g["d"]:
        role = str((r.get("identity") or {}).get("aggregation_role") or "")
        lab = str(r.get("source_finding") or r.get("label") or "")
        v = r.get("value")
        if v is None:
            continue
        c = _comps(r)
        if role == "BENCHMARK_ALTERNATE":
            model = lab in alt_why
            it = _base(r, ALTERNATIVE, value=float(v), ent=_ea.result_entity(r),
                       dq=c.get("DELTA_QALY"), dc=c.get("DELTA_COST_2019_USD"),
                       why=("not counted: " + alt_why[lab]) if model else
                       "not counted: an alternative strategy for the same decision")
            it["alt_model"] = model
            if model:
                it["alt_rank"] = list(alt_why).index(lab)           # the selection record lists candidates best-first
        else:
            it = _base(r, FAMILY, value=float(v), ent=_ea.result_entity(r),
                       dq=c.get("DELTA_QALY"), dc=c.get("DELTA_COST_2019_USD"),
                       why="accrues to relatives; a different beneficiary, not added")
        items.append(it)
    for r in g["c"]:
        v = r.get("value")
        if v is None:
            continue
        c = _comps(r)
        it = _base(r, CONDITIONAL, value=float(v), ent=_ea.result_entity(r),
                   dq=c.get("DELTA_QALY"), dc=c.get("DELTA_COST_2019_USD"))
        _only = [x for x in it["conditions"] if x.lower().startswith("only if")]
        it["why"] = ("holds " + _short(_only[0], 170)[:1].lower() + _short(_only[0], 170)[1:]
                     if _only else "holds only in a stated clinical context")
        items.append(it)
    # the findings not monetized, each with its reason
    for lab, why in g["f_items"]:
        items.append({"cls": TRUE_ZERO, "finding": lab, "decision": "", "value": None,
                      "ent": None, "badge": "", "why": _short(why) or
                      "Care does not change for this genotype",
                      "why_long": _short(why, 260) or "Care does not change for this genotype",
                      "genes": ""})
    # the values an excluded finding still shows (the source's printed result, or the model's own calculation), each under its label
    _shown = {str(e.get("label") or ""): e["shown_values"] for e in mt.get("excluded") or () if e.get("shown_values")}
    _pvs = dict(getattr(payload, "projected_values", None) or {})
    for key, lab, why in g["e_reasons"]:
        _est = _estimate_shown(_pvs, lab) or [v for v in _shown.get(str(lab)) or () if isinstance(v, dict) and v.get("estimate")]
        cls = UNRESOLVED if key in _ASSESSED_UNRESOLVED else ESTIMATED if _est else UNQUANTIFIED
        items.append({"cls": cls, "finding": lab, "decision": "", "value": None,
                      "ent": None, "badge": "",
                      "why": ("a labeled estimate is shown beside it, in no total; " if cls == ESTIMATED else "") + (_short(why) or key.replace("_", " ").capitalize()),
                      "why_long": _short(why, 260) or key.replace("_", " ").capitalize(),
                      "genes": "", "shown": _shown.get(str(lab)) or (_est or None)})
    # TESTING-STRATEGY VALUES (closure pass, 2026-09-28): the source's average
    # per patient tested; listed and counted, never a personal value, never
    # anchored as one, never added
    for t in mt.get("testing_strategy") or ():
        gs = ", ".join(t.get("genes") or ())
        items.append({"cls": TESTING, "finding": t.get("finding") or (f"{gs} finding" if gs else "Pharmacogenomic finding"),
                      "decision": str(t.get("label") or ""), "value": None, "ent": None,
                      "badge": "", "genes": gs, "ts": t,
                      "why": ("a population testing-strategy average per patient tested, not this "
                              "genotype's value; its figures are under Population testing strategy")})
    # ONE LIFETIME VALUE PER WINDOWED DECISION (closure pass, 2026-09-28): a
    # decision's two windows are parts of one lifetime expected value; page 1
    # headlines and tiles that value, the windows shown as its parts, never
    # one window alone
    for n, base in enumerate(_ea.lifetime_bases(mt)):
        ws = [i for i in items if i["cls"] in (PRIMARY, NEGATIVE, TRUE_ZERO) and i.get("row")
              and str(((i["row"] or {}).get("context") or {}).get("lifetime_base") or "") == base
              and ((i["row"] or {}).get("context") or {}).get("lifetime_nmb") is not None]
        lent = ments.get(_ea.modeled_row_key("LIFETIME", n))
        if len(ws) < 2 or lent is None:
            continue
        cx = (ws[0]["row"] or {}).get("context") or {}
        v = float(cx["lifetime_nmb"])
        lh = cx.get("lifetime_health") or {}
        m_ = dict(ws[0])
        m_.update(cls=PRIMARY if v > 0 else NEGATIVE if v < 0 else _zero_cls(ws[0].get("row"), PRIMARY), value=v, ent=lent,
                  badge=economic_category_badge(lent), dq=lh.get("dqaly"), dc=lh.get("dcost_2019"),
                  dc_ent=lent, p5=None, p95=None,
                  decision=re.sub(r" \((the next 10 years|after the first 10 years[^)]*)\)$", "",
                                  str(ws[0]["decision"] or "")),
                  horizon="lifetime (the next 10 years and the years after)",
                  windows=[(w["horizon"], w["value"], w["ent"], w.get("badge") or "") for w in ws],
                  low_conf=any(w.get("low_conf") for w in ws),
                  limits=sorted({x for w in ws for x in w.get("limits") or ()}),
                  why="counted: the decision's lifetime expected value (its two windows added once)")
        items = [i for i in items if i not in ws] + [m_]
    # A VALUED ROW WITH NO AGGREGATION ROLE (project, 2026-10-22: flag, never infer): listed with its own value and state, never
    # headlined, and not described as "counted" (its own decision row is; the further-limited modeled total includes it)
    for it in items:
        r = it.get("row")
        if (it["cls"] in (PRIMARY, STANDARDIZED, NEGATIVE) and isinstance(r, dict) and r.get("value") is not None
                and not (r.get("identity") or {}).get("aggregation_role")):
            it["role_absent"] = True
            it["why"] = ROLE_ABSENT_WHY
    for it in items:
        it["headline_ok"] = bool(
            it["cls"] in (PRIMARY, STANDARDIZED) and it.get("value") and it["value"] > 0
            and it.get("dq") is not None and not it.get("measured_null")
            and str(it.get("price_year")) != "unknown" and it.get("ent") is not None
            and not it.get("headline_refused") and not it.get("role_absent"))
    order = {c: i for i, c in enumerate(CLASS_ORDER)}
    # ALTERNATIVE MODELS IN THE SELECTION RECORD'S ORDER, best-ranked first, not by size (second reading, 2026-10-23: the demoted Bennette value led
    # every list of alternatives because it is the largest, although the engine ranks the Guzauskas row above it)
    items.sort(key=lambda i: (order[i["cls"]], i.get("alt_rank", 10 ** 6) if i["cls"] == ALTERNATIVE else 0,
                              -(i["value"] or 0) if i["value"] is not None else 0))
    # a modeled zero is listed, never headlined
    heads = [i for i in items if i["cls"] == PRIMARY and i["headline_ok"] and (i["value"] or 0) > 0] or \
            [i for i in items if i["cls"] == STANDARDIZED and i["headline_ok"] and (i["value"] or 0) > 0]
    headline = max(heads, key=lambda i: i["value"]) if heads else None
    return {"items": items, "headline": headline, "sc": g["sc"], "mt": mt, "ments": ments, "hypothetical": hypothetical_items(payload),
            "reproductive": dict(getattr(payload, "reproductive_risk_costs", None) or {}),
            "projected": dict(getattr(payload, "projected_values", None) or {})}


def hypothetical_items(payload) -> list[dict]:
    """HYPOTHETICAL VALUES (project, 2026-10-21): each refused finding's figure on the model's own assumptions, listed apart."""
    hyp = [dict(h) for h in (getattr(payload, "hypothetical_rows", None) or ())]
    _named = {h["finding"].strip().lower() for h in hyp}
    hyp += [{"finding": str(getattr(f, "display_name", "") or ""), "kind": "model", **f.hypothetical}
            for f in (getattr(payload, "findings", None) or ())
            if getattr(f, "hypothetical", None) and str(getattr(f, "display_name", "")).strip().lower() not in _named]
    hyp.sort(key=lambda h: -float(h.get("value", h.get("nmb")) or 0))
    return hyp


# ── rendering ───────────────────────────────────────────────────────────────

CSS = """
.gl-page{break-after:page;page-break-after:always;margin:0 0 18px}
.gl-kicker{font-size:11px;letter-spacing:.12em;text-transform:uppercase;color:#5b6673;font-weight:700;margin:0}
.gl-title{font-size:24px;font-weight:800;color:#12325a;margin:2px 0 2px}
.gl-sub{font-size:12.5px;color:#5b6673;margin:0 0 10px}
.gl-hero{border:1px solid #d6dee8;border-radius:12px;padding:18px 22px;margin:12px 0 10px}
.gl-cls{font-size:12.5px;font-weight:800;letter-spacing:.08em;color:#12325a;text-transform:uppercase}
.gl-big{font-size:48px;font-weight:800;color:#12325a;line-height:1.02;margin:4px 0 2px}
.gl-cond{font-size:19px;font-weight:700;color:#1a1f26;margin:4px 0 0}
.gl-path{font-size:14px;color:#33404d;margin:2px 0 0}
.gl-metrics{display:grid;grid-template-columns:repeat(4,1fr);gap:8px;margin:14px 0 0}
.gl-metric{background:#f4f7fa;border-radius:7px;padding:8px 10px}
.gl-metric .v{display:block;font-size:17px;font-weight:700;color:#1a1f26}
.gl-metric .k{font-size:10.5px;color:#5b6673;text-transform:uppercase;letter-spacing:.05em}
.gl-meta{font-size:11.5px;color:#5b6673;margin:8px 0 0}
.gl-rolenote{font-size:10.5px;color:#6b4a00;font-style:italic}.gl-badge{display:inline-block;font-size:10px;font-weight:700;letter-spacing:.05em;color:#5b4a0a;background:#fbf3d6;border-radius:4px;padding:1px 6px;margin-left:4px}
.gl-others{display:grid;grid-template-columns:1fr 1fr;gap:10px;margin:8px 0 0}
.gl-tile{border:1px solid #e1e7ee;border-radius:9px;padding:10px 14px}
.gl-mid{font-size:24px;font-weight:800;color:#33404d;line-height:1.1}
.gl-tcls{font-size:10.5px;font-weight:800;letter-spacing:.07em;color:#33404d;text-transform:uppercase}
.gl-tnote{font-size:11.5px;color:#4a5562;margin:3px 0 0}
.gl-strip{font-size:11.5px;color:#5b6673;border-top:1px solid #e1e7ee;padding-top:8px;margin-top:14px}
.gl-counts{display:grid;grid-template-columns:repeat(4,1fr);gap:8px;margin:12px 0 0}
.gl-count{background:#f4f7fa;border-radius:7px;padding:8px 10px}
.gl-count .v{display:block;font-size:20px;font-weight:800;color:#12325a}
.gl-count .k{font-size:10.5px;color:#5b6673;text-transform:uppercase;letter-spacing:.05em}
table.gl-t{width:100%;border-collapse:collapse;font-size:11.5px;margin:6px 0 0}
table.gl-t th{text-align:left;background:#f4f7fa;padding:6px 8px;font-size:10.5px;text-transform:uppercase;letter-spacing:.04em;color:#33404d}
table.gl-t td{padding:6px 8px;border-bottom:1px solid #eef1f4;vertical-align:top}
.gl-num{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums;font-weight:700}
.gl-chain{margin:10px 0 0}
.gl-step{border-left:3px solid #12325a;padding:6px 0 8px 14px;margin:0 0 2px}
.gl-step .k{font-size:10.5px;text-transform:uppercase;letter-spacing:.06em;color:#5b6673;font-weight:700}
.gl-step .v{font-size:15px;color:#1a1f26}
.gl-result{font-size:30px;font-weight:800;color:#12325a}
.gl-list{margin:4px 0 10px;padding-left:18px;font-size:12px}
.gl-list li{margin:0 0 5px}
.gl-h{font-size:15px;font-weight:800;color:#12325a;margin:14px 0 2px}
.gl-dims{display:grid;grid-template-columns:1fr 1fr;gap:8px;margin:10px 0 0;font-size:12px;color:#1a1f26}
.gl-dims>div{border:1px solid #d6dee8;border-radius:7px;padding:7px 10px}
.gl-dims .k,.gl-strict .k{display:block;font-size:10.5px;font-weight:800;letter-spacing:.06em;text-transform:uppercase;color:#5b6673;margin:0 0 2px}
.gl-strict{border:1px dashed #9aa5b1;border-radius:8px;padding:8px 12px;margin:12px 0 0;font-size:12px;color:#33404d}
"""


def _dims_html(h: dict, sc: dict) -> str:
    """The two dimensions of the lead value, side by side, in words."""
    model, donor = evidence_dimensions(h, sc)
    return ('<div class="gl-dims"><div><span class="k">Model evidence</span>' + _esc(model[:1].upper() + model[1:])
            + '</div><div><span class="k">Donor applicability</span>' + _esc(donor[:1].upper() + donor[1:]) + '</div></div>')


#: the "Other modeled values" line of a genome with no modeled value at all (project, 2026-11-08: the block always comes first)
NO_OTHER_VALUES = ("None in this genome: no finding carries a modeled value, so none is shown here; each finding is classed with "
                   "its reason in the table of all economically relevant findings.")


def strict_value_html(m: dict) -> str:
    """THE STRICT EVIDENCE-SUPPORTED RESULT, IN ITS OWN LABELED BOX (brief 2026-10-22, s.1): stated in words, never as a $0 that reads
    as a measured null, and never in place of the modeled values above."""
    sc = m.get("sc") or {}
    if not sc:
        return ""
    if sc.get("value") is not None:
        # a supported value exists: stated as the strict test's own result, anchored, beside (never added to) the modeled values;
        # a supported $0 is a measured null at that age, not an unknown
        ent = (m.get("ments") or {}).get("d:SCENARIO_AT_STATED_AGE")
        if ent is None:
            return ""
        from report.renderers import economic_category_badge
        v = float(sc.get("value") or 0)
        _h = m.get("headline")
        if v and _h and _h.get("value") is not None and abs(v - float(_h["value"])) < 0.5:
            # the same value as the headline: not a second, stricter figure (third review, 2026-10-24)
            return (f'<div class="gl-strict"{_ea.row(ent)}><span class="k">Supported calculation at the assumed age</span>'
                    f'<b>{_ea.anchor(ent, _m(v))}</b> <span class="gl-badge">{_esc(economic_category_badge(ent))}</span> &mdash; the same value as '
                    'the headline: every model input of its decision is sourced except the stated age, so it is not a second value and nothing is '
                    'added to it.</div>')
        return (f'<div class="gl-strict"{_ea.row(ent)}><span class="k">Supported calculation at the assumed age</span>'
                f'{_esc(str(sc.get("label") or "Modeled net monetary benefit at the assumed age"))}: '
                f'<b>{_ea.anchor(ent, _m(v))}</b> <span class="gl-badge">{_esc(economic_category_badge(ent))}</span> &mdash; '
                'the supported calculation at the assumed age: only decisions whose every model input is sourced'
                + (' (here a measured null, which does not depend on the age: the supported decisions show no measured effect on health, and no cost of acting is charged, which is not an unknown)'
                   if not v else '')
                + '. A stricter test, not a total of the values above, and it does not replace them.</div>')
    why = str(sc.get("none_supported_reason") or "no decision has every model input sourced").strip()
    return ('<div class="gl-strict"><span class="k">Supported calculation at the assumed age</span><b>None supported</b> &mdash; '
            + _esc(why[:1].upper() + why[1:]) + '. This strict section admits only decisions whose every input is sourced'
            + (f' at the standardized age of {standardized_age(sc)}' if standardized_age(sc) else '')
            + '; it does not replace the modeled values shown with their own classification.</div>')


def hierarchy_html(present: set) -> str:
    """The full evidence hierarchy, the classes present in this genome marked."""
    return ('<div class="gl-h">The evidence hierarchy</div><ul class="gl-list">'
            + "".join(f'<li><strong>{_esc(k)}</strong>: {_esc(v)}' + (' <span class="gl-badge">in this genome</span>' if k in present else '')
                      + '</li>' for k, v in HIERARCHY) + '</ul>')


_CLS_TO_HIER = {PRIMARY: "Primary modeled", STANDARDIZED: "Once the decision arises", ALTERNATIVE: "Alternative modeled",
                FAMILY: "Family / cascade-testing", TESTING: "Population / testing strategy", CONDITIONAL: "Conditional",
                NEGATIVE: "Negative", TRUE_ZERO: "True zero", ESTIMATED: "Estimated, in no total", UNQUANTIFIED: "Unquantified",
                UNRESOLVED: "Technically unresolved"}


def present_hierarchy(m: dict) -> set:
    out = {_CLS_TO_HIER[i["cls"]] for i in m.get("items") or () if i["cls"] in _CLS_TO_HIER}
    if any(str(i.get("badge") or "").startswith("EVIDENCE-QUALIFIED") and (i.get("value") or 0) for i in m.get("items") or ()):
        out.add("Evidence-supported")
    if m.get("hypothetical") or (m.get("projected") or {}).get("entries"):
        out.add("Hypothetical / projected")
    return out


def _metric(value_html: str, key: str) -> str:
    return f'<div class="gl-metric"><span class="v">{value_html}</span><span class="k">{_esc(key)}</span></div>'


def _dq_txt(dq) -> str:
    return f"{float(dq):+.4g} QALYs" if dq is not None else "not reported"


def _person(it) -> bool:
    """A person-perspective row whose own entity carries the insurer's cost."""
    return (it.get("pc") is not None and it.get("ent") is not None
            and "PAYER_COST_2019_USD" in dict(it["ent"].components))


def _person_terms(it) -> str:
    from report.renderers import person_cost_terms
    return person_cost_terms(it["ent"], dict(it["ent"].components), _m)


def _person_div(it) -> str:
    """The line every surface prints under a person-perspective value (F1)."""
    if not _person(it):
        return ""
    from report.renderers import PERSON_VALUE_TEXT
    return (f'<div style="font-weight:400;font-size:10.5px;color:#5b6673">'
            f'{_esc(PERSON_VALUE_TEXT[:1].upper() + PERSON_VALUE_TEXT[1:])}; '
            f'{_person_terms(it)}.</div>')


def _dc_html(it) -> str:
    if _person(it):
        return _person_terms(it)
    dc = it.get("dc")
    if dc is None:
        return "inside the source's estimate"
    if not it.get("dc_counted", True):
        return "not counted"
    comp = _ea.anchor(it["dc_ent"], _m(dc), component="DELTA_COST_2019_USD")
    # A ZERO COST THAT IS AN ASSUMPTION SAYS SO BESIDE IT (release pass 3):
    # the familial hypercholesterolemia cost is held at the test price,
    # which is not charged; a reader must not take $0 for a measured zero
    if abs(float(dc)) < 0.5 and any(("test price" in str(x) or "cost per person screened" in str(x))
                                    for x in (it.get("limits") or []) + (it.get("conditions") or [])):
        return comp + ' <span style="font-size:10.5px;font-weight:400">(assumed: held at the test price, not charged)</span>'
    return ("+" if float(dc) > 0 else "") + comp


def _person_value_text() -> str:
    from report.renderers import PERSON_VALUE_TEXT
    return PERSON_VALUE_TEXT


def _price_note(it) -> str:
    py = it.get("price_year")
    if str(py) == "unknown":
        return "cost price year not printed by the source, not restated"
    return f"costs in {_price_year()} US dollars"


LOW_CONF_TEXT = ("Genotype called with low confidence: this value rests on a call the variant "
                 "caller marked low-confidence; it would need clinical confirmation first.")


#: the ledger records no aggregation role for the row, while the engine's modeled total with further limitations includes it
#: (presentation_fix/LEDGER_FIELD_AUDIT.md F1): stated as both, resolved by neither
ROLE_ABSENT_NOTE = "role in a total not recorded"
def _tidy_cut(t) -> str:
    """A label the engine stored cut short (an unclosed parenthesis or a trailing operator: owner flag F4) ends in an ellipsis, so the
    reader sees the cut instead of a dangling fragment. Whole labels pass unchanged."""
    t = str(t or "").rstrip()
    if t.count("(") > t.count(")"):
        return t[:t.rfind("(")].rstrip(" ,;:-\u2014+") + "\u2026"
    if t.endswith(("+", ",", ";", ":", " -", "\u2014")):
        return t.rstrip(" ,;:-\u2014+") + "\u2026"
    return t


def no_lead_reason(i: dict) -> str:
    """Why a result with a figure does not lead, tested in the order of the headline rule (`headline_ok`), so the reader is given the
    rule the result actually fails and never a guessed one."""
    c = i["cls"]
    if i.get("role_absent"):
        return "their role in a total is not recorded"
    if c == TRUE_ZERO or i.get("measured_null"):
        return "they are measured nulls"
    if c == CONDITIONAL:
        return "they hold only in a stated clinical context"
    if c == NEGATIVE or (i.get("value") or 0) < 0:
        return "they are negative"
    if c in (ALTERNATIVE, FAMILY):
        return "they are alternatives or accrue to relatives"
    if c == TESTING:
        return "they are population testing averages"
    if c in (PRIMARY, STANDARDIZED):
        if not i.get("value"):
            return "they are modeled zeros"
        if i.get("headline_refused"):
            return "a gene-therapy value to the person, which nets no insurer's cost, is never headlined"
        if str(i.get("price_year")) == "unknown":
            return "the source's cost price year is not printed"
        if i.get("dq") is None:
            return "their models state no QALY change, which a headline requires"
        if i.get("ent") is None:
            return "they are not traced to one canonical result"
    return "they do not meet the headline rule"


ROLE_ABSENT_WHY = ("its role in a total is not recorded for this result, so it is not headlined; it is included in the modeled value "
                   "with further limitations")


def _role_label(it, label: str) -> str:
    return f"{label} ({ROLE_ABSENT_NOTE})" if it.get("role_absent") else label


def _tile(it, label: str, note: str) -> str:
    if it.get("low_conf"):
        note = note.rstrip(".") + ". Genotype called with low confidence"
    return (f'<div class="gl-tile"{_ea.row(it["ent"])}>'
            f'<div class="gl-tcls">{_esc(label)} <span class="gl-badge">{_esc(it["badge"])}</span></div>'
            f'<div class="gl-mid">{_ea.anchor(it["ent"], _m(it["value"]))}</div>'
            + _grade_html(it.get("row"), "10.5px")
            + _person_div(it)
            + f'<div class="gl-tnote"><strong>{_esc(it["finding"])}</strong>'
            + (f' &rarr; {_esc(it["decision"])}' if it.get("decision") else "")
            # a label that ends in its own ellipsis (cut short, F4) or stop takes no second one
            + f'{"" if str(it.get("decision") or it["finding"] or "").rstrip().endswith(("…", ".")) else "."} {_esc(note)}</div></div>')


def _page1(m: dict, file_label: str, public: bool, compact: bool = False) -> str:
    """compact: the findings-first overview sheet, whose next sheet is the table of every result, leaves out the class counts
    (the table carries them) so the sheet fits its fixed page."""
    h, items, sc = m["headline"], m["items"], m["sc"] or {}
    age = sc.get("age")
    age_txt = (f"Assumed age {float(age):g}" if age is not None and public else
               f"Age {float(age):g}" if age is not None else "Age not stated")
    kicker = '<p class="gl-kicker">GenomeLens &middot; Individual genomic economic analysis</p>'
    _gid = re.split(r"[._]", str(file_label or ""))[0]
    title = (f'<div class="gl-title">Modeled economic impact</div>'
             f'<p class="gl-sub">Genome {_esc(_gid)}</p>')
    if compact:         # the sheet's masthead and the cover already carry both
        kicker, title = "", '<div class="gl-title">Modeled economic impact</div>'
    strip_bits = ["Research and educational use only; not medical, clinical or financial advice."]
    if sc.get("title"):
        strip_bits.append(str(sc["title"]).rstrip(".") + ".")
    if sc.get("calls_disclaimer"):
        strip_bits.append(str(sc["calls_disclaimer"]))
    if not h:
        counts = {c: sum(1 for i in items if i["cls"] == c) for c in CLASS_ORDER}
        valued = [i for i in items if i.get("ent") is not None and i.get("value") is not None]
        why = sorted({no_lead_reason(i) for i in valued})
        lead = ("No primary modeled value to headline: this genome's modeled values are shown "
                "above with their class, because " + "; ".join(why) + ". Every other finding "
                "is classed with its reason in the table of all economically relevant findings."
                if valued else
                "GenomeLens assessed every finding with an economic pathway. None "
                "carries a modeled value; each is classed with its reason in the table of all "
                "economically relevant findings, and none is zero by default.")
        shown = [c for c in CLASS_ORDER if counts[c]][:8]
        hero = ('<div class="gl-hero"><div class="gl-cls">No headline value in this '
                f'genome</div><div style="font-size:14px;margin:4px 0 0">{_esc(lead)}</div>'
                '<div class="gl-counts">'
                + "".join(f'<div class="gl-count"><span class="v">{counts[c]}</span>'
                          f'<span class="k">{_esc(c.title())}</span></div>'
                          for c in shown)
                + '</div></div>')

        def _why(i):
            w = i["why"][:1].upper() + i["why"][1:]
            if str(i.get("price_year")) == "unknown":
                w += "; the source's cost price year is not printed, so it is not headlined"
            if i.get("headline_refused"):
                w += "; " + i["headline_refused"]
            return w
        # OTHER MODELED VALUES COME FIRST (project, 2026-11-08: "Other modeled values" must always come before "no headline value" in
        # the program's results for every run): the values a genome has lead the page, and the no-headline statement follows them
        body = ('<div class="gl-h">Other modeled values (shown separately, never added)</div>'
                + ('<div class="gl-others">' + "".join(
                    _tile(i, _role_label(i, i["cls"].capitalize() if i["cls"] != FAMILY else
                                         "Family / cascade-testing value"), _why(i))
                    for i in valued[:4]) + '</div>' if valued else
                   f'<p class="gl-sub">{_esc(NO_OTHER_VALUES)}</p>')
                + hero)
        body += strict_value_html(m)
        return (f'<div class="gl-page">{kicker}{title}{body}'
                f'<p class="gl-strip"{_ea.INPUT}>{_esc(" ".join(strip_bits))}</p></div>')
    _std = standardized_age(sc)
    cls_label = (f"{h['cls']} net monetary benefit" if h["cls"] == PRIMARY else
                 f"{h['cls']} net monetary benefit, once the decision arises")
    if _std:
        # brief 2026-10-22 s.5: a value at an assumed age is a standardized scenario, never the donor's established benefit
        cls_label += f" under the standardized age-{_std} scenario"
    if _person(h):
        cls_label = f"{h['cls']} value to the person (the insurer's cost not netted)"
    unit = (f" &middot; {_esc(h['unit'])}" if h["cls"] == STANDARDIZED and h.get("unit") else "")
    metrics = "".join((
        _metric(_esc(_dq_txt(h["dq"])), "Health gain"),
        _metric(_dc_html(h), "Incremental cost"),
        _metric(_esc(age_txt), "Scenario"),
        _metric(f"{_wtp_text()} / QALY", "Threshold")))
    meta = "; ".join(x for x in (
        f"perspective: {persp_label(h['setting'])}" if h.get("setting") else "",
        f"horizon: {h['horizon']}" if h.get("horizon") else "",
        _price_note(h),
        (f"5th to 95th percentile of the draws (parameter uncertainty only) {_ea.anchor(h['ent'], _m(h['p5']), component='PSA_P05')}"
         f" to {_ea.anchor(h['ent'], _m(h['p95']), component='PSA_P95')}")
        if h.get("p5") is not None and h.get("p95") is not None
        and _m(h["p5"]) != _m(h["p95"]) else "") if x)
    _base = lambda k: re.sub(r"_after_10y$", "", str(k or ""))
    twin = next((i for i in items if i["cls"] == STANDARDIZED and i is not h
                 and _base((i.get("row") or {}).get("context", {}).get("decision"))
                 == _base((h.get("row") or {}).get("context", {}).get("decision"))
                 and (i.get("value") or 0) > 0), None)
    twin_html = (f'<div class="gl-path"{_ea.row(twin["ent"])}><strong>'
                 f'{_ea.anchor(twin["ent"], _m(twin["value"]))}</strong> once the decision arises '
                 f'({_esc(twin["unit"])}) <span class="gl-badge">{_esc(twin["badge"])}</span>; the '
                 f'expected value above weights it by the chance that the decision arises.</div>'
                 if twin is not None and h["cls"] == PRIMARY else "")
    hero = (f'<div class="gl-hero"{_ea.row(h["ent"])}>'
            f'<div class="gl-kicker">Modeled net monetary benefit (scenario)</div>'
            f'<div class="gl-big">{_ea.anchor(h["ent"], _m(h["value"]))}</div>'
            f'<div class="gl-cls">{_esc(cls_label)}{unit} '
            f'<span class="gl-badge">{_esc(h["badge"])}</span></div>'
            f'<div class="gl-cond">{_esc(h["finding"])}'
            + (f' ({_esc(h["genes"])})' if h.get("genes") and h["genes"] not in h["finding"] else "")
            + '</div>'
            + ((f'<div class="gl-path">Primary decision-relevant comparison: {_esc(h["decision"])}'
                + (f', against {_esc(h["comparator"])}' if h.get("comparator") else "")
                + (f' (an assumed comparator: {_esc(_comparator_note(m, h))})' if _comparator_note(m, h) else "")
                + '. The secondary published-strategy comparison is on the methodology page.</div>')
               if h.get("decision") and _secondary_of(m, h) else
               f'<div class="gl-path">Modeled decision pathway: {_esc(h["decision"])}</div>' if h.get("decision") else "")
            + _basis_html(m, h)
            + twin_html
            + ((f'<div class="gl-path">Lifetime value = '
                + " + ".join(f'<span{_ea.row(w[2])}>{_ea.anchor(w[2], _m(w[1]))} ({_esc(w[0])}) '
                             f'<span class="gl-badge">{_esc(w[3])}</span></span>' for w in h["windows"])
                + ': the two windows of one decision, each counted once.</div>')
               if h.get("windows") else "")
            + (f'<div class="gl-path" style="color:#8a4b00;font-weight:700">{_esc(LOW_CONF_TEXT)}</div>'
               if h.get("low_conf") else "")
            + f'<div class="gl-metrics">{metrics}</div>'
            + _dims_html(h, sc)
            + (f'<div class="gl-meta">Net monetary benefit: the QALYs gained valued at {_wtp_text()} each, less the '
               'change in healthcare cost; a health-economic value, not cash saved.</div>'
               if not _person(h) else
               f'<div class="gl-meta">This figure is the {_esc(_person_value_text())}. '
               "The insurer's cost and the NMB at full cost are under Incremental cost.</div>")
            + f'<div class="gl-meta">{meta}.</div>'
            + f'<div class="gl-meta"><strong>Cost-effectiveness:</strong> {_icer_cell(h)}.</div>'
            + (f'<div class="gl-meta"><strong>Estimand:</strong> {_esc(h["stage"])}. '
               f'{_esc(_cited(h["other_estimand"][:1].upper() + h["other_estimand"][1:]))}.</div>'
               if h.get("other_estimand") else
               f'<div class="gl-meta"><strong>Estimand:</strong> {_esc(h["stage"])}.</div>'
               if h.get("stage") else "")
            + '</div>')
    # the other modeled values, each labeled, never added
    others = []
    same = [i for i in items if i["cls"] == ALTERNATIVE and i.get("alt_model")
            and i["decision_key"] == h["decision_key"] and (i["value"] or 0) > 0]
    alt = same or [i for i in items if i["cls"] == ALTERNATIVE and i.get("alt_model")
                   and (i["value"] or 0) > 0]
    if alt:
        # the alternative the selection record ranks first (evidence and fit to the person, never the size of its value)
        a = min(alt, key=lambda i: (i.get("alt_rank", 10 ** 6), -i["value"]))
        others.append(_tile(a, "Alternative modeled scenario",
                            "Not included in the primary value; " + a["why"][len("not counted: "):]
                            if a["why"].startswith("not counted: ") else a["why"]))
    fam = [i for i in items if i["cls"] == FAMILY and (i["value"] or 0) > 0]
    if fam:
        f = max(fam, key=lambda i: i["value"])
        others.append(_tile(f, "Family / cascade-testing value",
                            "Different beneficiary (relatives); not additive to the "
                            "individual value"))
    cond = [i for i in items if i["cls"] == CONDITIONAL and (i["value"] or 0) > 0]
    if cond:
        c = max(cond, key=lambda i: i["value"])
        others.append(_tile(c, "Conditional value", c["why"][:1].upper() + c["why"][1:]
                            + "; never added"))
    stdz = [i for i in items if i["cls"] == STANDARDIZED and i is not h and i["headline_ok"]
            and i is not twin]
    for s_ in sorted(stdz, key=lambda i: -i["value"])[:max(0, 4 - len(others))]:
        others.append(_tile(s_, _role_label(s_, "Once the decision arises"), s_["unit"][:1].upper()
                            + s_["unit"][1:] + "; not an expected value today"))
    prim = [i for i in items if i["cls"] == PRIMARY and i is not h and (i["value"] or 0) > 0]
    for p in sorted(prim, key=lambda i: -i["value"])[:max(0, 4 - len(others))]:
        others.append(_tile(p, _role_label(p, "Other primary modeled value"), ROLE_ABSENT_WHY[:1].upper() + ROLE_ABSENT_WHY[1:]
                            if p.get("role_absent") else "Its own decision or window, valued once"
                            + ("; the source's cost price year is not printed"
                               if str(p.get("price_year")) == "unknown" else "")))
    # the fixed findings-first sheet: a headline with its extra lines leaves room for two tiles; the rest are in the table that follows
    _cap = 2 if compact and (twin_html or h.get("windows")) else len(others)
    _more = len(others) - _cap
    others = others[:_cap]
    other_html = (('<div class="gl-h">Other modeled values (shown separately, never '
                   'added)</div><div class="gl-others">' + "".join(others) + '</div>'
                   + (f'<p class="gl-sub">{_more} further modeled value{"s are" if _more > 1 else " is"} in the table that follows, '
                      'each with its class.</p>' if _more > 0 else ''))
                  if others else "")
    # THE COMPACT LEAD SHEET DROPS ITS POINTER TO THE NEXT PAGE (final correction, 2026-10-23): the assumed-comparator note added a line, and the
    # next sheet's heading ("All economically relevant findings") says what it holds
    other_html = (("" if compact else opportunity_summary(items, h)) + other_html + strict_value_html(m))
    _age = f"{float(age):g}" if age is not None else ""
    own = [c for c in h["conditions"] if not c.startswith("at the stated age")
           and not (_age and c.strip() == f"if identified at {_age}")]
    strip = (" ".join(strip_bits) + (f" This value: {'; '.join(own)}." if own else "")
             + " Its assumptions are listed under Economic methodology.")
    return (f'<div class="gl-page">{kicker}{title}{hero}{other_html}'
            f'<p class="gl-strip"{_ea.INPUT}>{_esc(strip)}</p></div>')


#: the page-1 economic-opportunity summary (project, 2026-09-28): one genome,
#: several distinct economic interpretations, counted by class, never summed
SUMMARY_TILES = (("Quantified pathways", None), ("Other primary modeled", PRIMARY),
                 ("Once the decision arises", STANDARDIZED), ("Conditional", CONDITIONAL),
                 ("Alternative scenarios", ALTERNATIVE), ("Family / cascade", FAMILY),
                 ("Testing-strategy (population)", TESTING), ("Negative", NEGATIVE),
                 ("True zero", TRUE_ZERO), ("Estimated, in no total", ESTIMATED), ("Unquantified / unresolved", UNQUANTIFIED))


def opportunity_counts(items, h=None) -> dict:
    n = {}
    for lab, cls in SUMMARY_TILES:
        if cls is None:
            n[lab] = sum(1 for i in items if i.get("value") is not None and i.get("ent") is not None)
        elif cls == UNQUANTIFIED:
            n[lab] = sum(1 for i in items if i["cls"] in (UNQUANTIFIED, UNRESOLVED))
        else:
            n[lab] = sum(1 for i in items if i["cls"] == cls and i is not h)
    return n


def opportunity_summary(items, h=None) -> str:
    n = opportunity_counts(items, h)
    return ('<div class="gl-h">Economic-opportunity summary (counts; values are never added)</div>'
            '<div class="gl-counts" style="grid-template-columns:repeat(5,1fr)">'
            + "".join(f'<div class="gl-count"><span class="v">{v}</span><span class="k">{_esc(k)}</span></div>'
                      for k, v in n.items()) + '</div>')


def _value_cell(it) -> str:
    if it.get("ent") is not None and it.get("value") is not None:
        return (_ea.anchor(it["ent"], _m(it["value"]))
                + (f'<div style="font-weight:400;font-size:10.5px;color:#5b6673">'
                   f'{_esc(it["unit"])}</div>' if it.get("unit") else "")
                + _person_div(it))
    return {TRUE_ZERO: "valued at zero", ESTIMATED: "estimated, in no total", UNQUANTIFIED: "not quantified",
            UNRESOLVED: "not assessable",
            TESTING: "per patient tested"}.get(it["cls"], "not calculated")


def page2_rows(m: dict) -> list:
    """One table row per economic result (the ranked table), for a caller that paginates."""
    rows = []
    for it in m["items"]:
        rowattr = _ea.row(it["ent"]) if it.get("ent") is not None else ""
        cls = (_esc(it["cls"]) + (f' <span class="gl-badge">{_esc(it["badge"])}</span>'
                                  if it.get("badge") else "")
               + (f'<br><span class="gl-rolenote">{ROLE_ABSENT_NOTE}</span>' if it.get("role_absent") else ""))
        rows.append(f'<tr{rowattr}><td><strong>{_esc(it["finding"])}</strong>{_grade_html(it.get("row"), "10.5px", True)}</td>'
                    f'<td>{_esc(it.get("decision") or "")}</td>'
                    f'<td class="gl-num">{_value_cell(it)}</td>'
                    f'<td>{cls}</td><td>{_esc(it["why"][:1].upper() + it["why"][1:])}</td></tr>')
    return rows


PAGE2_TITLE = "All economically relevant findings"
PAGE2_SUB = "Every economic result of this genome, ranked within its class. Values in different classes are never added."
PAGE2_HEAD = ('<thead><tr><th>Finding</th><th>Decision pathway</th><th style="text-align:right">Modeled NMB</th>'
              '<th>Evidence classification</th><th>Key limitation</th></tr></thead>')
PAGE2_RULE = ("Unknown is not $0. Unquantified is not $0. Technically unresolved is not $0. No supported estimate is not a measured "
              "zero. Negative is not zero. An alternative is never added.")


def _page2(m: dict) -> str:
    rows = page2_rows(m)
    return (f'<div class="gl-page"><p class="gl-kicker">Page 2</p>'
            f'<div class="gl-title">{PAGE2_TITLE}</div>'
            f'<p class="gl-sub">{PAGE2_SUB}</p>'
            f'<table class="gl-t">{PAGE2_HEAD}<tbody>{"".join(rows)}</tbody></table>'
            + hierarchy_html(present_hierarchy(m))
            + f'<p class="gl-sub">{PAGE2_RULE}</p></div>')


def _page3(m: dict) -> str:
    h = m["headline"]
    if not h:
        return ""
    steps = []

    def step(k, v):
        steps.append(f'<div class="gl-step"><div class="k">{_esc(k)}</div>'
                     f'<div class="v">{v}</div></div>')
    step("Finding", _esc(h["finding"]) + (f" ({_esc(h['genes'])})" if h.get("genes")
                                          and h["genes"] not in h["finding"] else ""))
    from report import economic_views as _V
    sec = _V.secondary_comparison(m, h)
    step("Primary decision-relevant comparison" if sec else "Decision / intervention", _esc(h.get("decision") or "the decision the finding changes")
         + (f"; compared with {_esc(h['comparator'])}" if h.get("comparator") else ""))
    _model, _donor = evidence_dimensions(h, m.get("sc") or {})
    step("Model evidence", _esc(_model[:1].upper() + _model[1:]))
    step("Donor applicability", _esc(_donor[:1].upper() + _donor[1:])
         + (f"; the figure is the standardized age-{standardized_age(m.get('sc') or {})} scenario, a standardized calculation, "
            "not a clinical prediction for this person" if standardized_age(m.get("sc") or {}) else ""))
    step("Change in health outcome", _esc(_dq_txt(h["dq"]))
         + (f"; {float(h['dly']):+.4g} life-years, undiscounted" if h.get("dly") is not None else "")
         + (f" ({_esc(h['unit'])})" if h.get("unit") else ""))
    step("Change in cost", _dc_html(h) + ("" if _person(h) else
                                          f" ({_esc(_price_note(h))}; positive is more spending)"))
    calc = ""
    if _person(h):
        # the person's value nets no insurer cost: the identity is stated as such (F1)
        calc = (f"{float(h['dq']):.5f} QALYs times {_wtp_text()} per QALY, less the person's own cost; "
                "the insurer's cost above is not netted, so this is not a cost-effectiveness result"
                if h.get("dq") is not None else "")
    elif h.get("dq") is not None and h.get("dc") is not None and h.get("dc_counted", True):
        # the identity is printed only where the stored terms reproduce the value
        if abs(float(h["dq"]) * _param_value("wtp_per_qaly") - float(h["dc"]) - float(h["value"])) <= 5.0:
            calc = (f"{float(h['dq']):.5f} QALYs times {_wtp_text()} per QALY, minus "
                    f"the change in cost of {_ea.anchor(h['dc_ent'], _m(h['dc']), component='DELTA_COST_2019_USD')}")
    if calc:
        step("Economic calculation", calc)
    steps.append(f'<div class="gl-step"><div class="k">Result</div>'
                 f'<div class="gl-result">{_ea.anchor(h["ent"], _m(h["value"]))} '
                 f'<span class="gl-badge">{_esc(h["badge"])}</span></div>'
                 f'<div class="v">{_esc(h["cls"].capitalize())} '
                 + ("value to the person (the insurer's cost not netted)" if _person(h)
                    else "net monetary benefit") + '</div></div>')
    frame = "; ".join(x for x in (
        f"population: {h['population']}" if h.get("population") else "",
        f"valued per: {h['per']}" if h.get("per") else "",
        f"setting: {persp_stated(h['setting'])}" if h.get("setting") else "",
        f"horizon: {h['horizon']}" if h.get("horizon") else "",
        "sources: " + ", ".join(h["sources"]) if h.get("sources") else "") if x)
    _conds = [c for c in h.get("conditions") or ()]
    # "if identified at 45" only restates the stated age printed in the bullet before it; the page had room for the assumed-step line
    # only without it (final review R9 M8, 2026-10-24: one more bullet overflowed the sheet by 26 px)
    if any(str(c).startswith("at the stated age of") for c in _conds):
        _conds = [c for c in _conds if not re.fullmatch(r"if identified at \d+(?:\.\d+)?", str(c))]
    assumptions = _conds + list(h.get("limits") or ())
    return (f'<div class="gl-page"><p class="gl-kicker">Page 3</p>'
            f'<div class="gl-title">Economic methodology: how the primary modeled value is calculated</div>'
            f'<div class="gl-chain"{_ea.row(h["ent"])}>{"".join(steps)}</div>'
            f'<div class="gl-h">Source and scope</div>'
            f'<p class="gl-sub"{_ea.INPUT}>{_esc(frame)}. Net monetary benefit is '
            f'the QALYs gained valued at {_wtp_text()} each, less the change in '
            f'healthcare cost, discounted at 3% a year unless the row names its '
            f'source\'s own rate.</p>'
            + (f'<div class="gl-h">Key assumptions</div><ul class="gl-list"{_ea.INPUT}>'
               + "".join(f"<li>{_esc(a)}</li>" for a in assumptions) + "</ul>"
               if assumptions else "")
            + (f'<div class="gl-h">Secondary published-strategy comparison</div><p class="gl-sub"{_ea.INPUT}>'
               f'{_esc(_V.secondary_comparison_text(sec))}</p>' if sec else "")
            + f'<p class="gl-sub"{_ea.INPUT}>{_esc(SELECTION_STATEMENT)}</p></div>')


def _page4(m: dict) -> str:
    groups = [(TRUE_ZERO, "True zero: the evidence supports no incremental economic value"),
              (ESTIMATED, "Estimated (not in totals): a labeled estimate is shown; no counted value"),
              (UNQUANTIFIED, "Unquantified: the pathway may matter, but the economic "
                             "evidence is insufficient"),
              (UNRESOLVED, "Technically unresolved: the genomic input cannot support "
                           "the conclusion"),
              (CONDITIONAL, "Conditional: a value exists only if a future clinical "
                            "circumstance occurs")]
    out = []
    for cls, head in groups:
        its = [i for i in m["items"] if i["cls"] == cls]
        if not its:
            continue
        lis = []
        for i in its[:12]:
            # a finding that shows values of its own shows them as its projected side; a chip saying "no model yet" would contradict them
            _chips = _shown_values_html(i.get("shown")) or "".join(projected_chip(e) for e in match_entries(
                m.get("projected") or {}, name=str(i.get("finding") or ""), genes=i.get("genes") or ())[:2]) or NO_MATCH_CHIP
            if i.get("ent") is not None and i.get("value") is not None:
                lis.append(f'<li{_ea.row(i["ent"])}><strong>{_esc(i["finding"])}</strong>: '
                           f'{_ea.anchor(i["ent"], _m(i["value"]))} '
                           f'<span class="gl-badge">{_esc(i["badge"])}</span> &mdash; '
                           f'{_esc(i["why"])}{_grade_html(i.get("row"), "10.5px")}{_person_div(i)}{_chips}</li>')
            else:
                lis.append(f'<li><strong>{_esc(i["finding"])}</strong> &mdash; '
                           f'{_esc(i.get("why_long") or i["why"])}{_chips}</li>')
        more = (f'<li>and {len(its) - 12} more, each in the table of all economically relevant findings</li>'
                if len(its) > 12 else "")
        out.append(f'<div class="gl-h">{_esc(head)}</div><ul class="gl-list">'
                   f'{"".join(lis)}{more}</ul>')
    ts = [i["ts"] for i in m["items"] if i["cls"] == TESTING and i.get("ts")]
    if not out and not ts:
        out.append('<p class="gl-sub">Every economic pathway of this genome is '
                   'monetized above.</p>')
    out.append(hypothetical_block(m.get("hypothetical") or [], m.get("reproductive") or {}, projected=m.get("projected")))
    if ts:
        lis = []
        for t in ts:
            # a value computed for one age says so, with the verdict at the person's age beside it (L4-02)
            per = f"{t['value_age']:g}-year-old screened" if t.get("value_age") is not None else "patient tested"
            fig = (f' Per {per}: {float(t["dqaly"]):+.4g} QALYs and '
                   f'{("+" if float(t["dcost_2019"]) > 0 else "")}{_m(t["dcost_2019"])} (restated to {_py_label()}); '
                   f'net monetary benefit {_m(t["nmb_per_patient_tested"])} per {per} at {_wtp_text()} per QALY.'
                   + (f' {t["age_verdict"]}' if t.get("age_verdict") else "")
                   if t.get("nmb_per_patient_tested") is not None else
                   f' No net monetary benefit is computed here: {t.get("why_no_nmb")}.')
            lis.append(f'<li><strong>{_esc(t.get("label"))}</strong> &mdash; {_esc(t.get("printed"))}.'
                       f'{_esc(fig)}</li>')
        out.append(f'<div{_ea.ILLUSTRATIVE}><div class="gl-h">POPULATION TESTING STRATEGY: the '
                   f'value of testing everyone, per patient tested, not this genome\'s value; '
                   f'hypothetical, based on assumptions</div>'
                   f'<ul class="gl-list">{"".join(lis)}</ul><p class="gl-sub">These averages come '
                   f'from models of testing whole patient groups; they report no result by genotype, '
                   f'so they are not assigned to this genotype as a personal value and are never '
                   f'added to any total.</p></div>')
    return (f'<div class="gl-page"><p class="gl-kicker">Page 4</p>'
            f'<div class="gl-title">What GenomeLens did not monetize</div>'
            f'<p class="gl-sub">A result GenomeLens declines to price is reported with '
            f'its reason. Unknown, unquantified and technically unresolved are not $0.</p>'
            f'{"".join(out)}</div>')



_DOLLAR_IN_TEXT = re.compile(r"(-?)(?:US)?\$(\d[\d,]*(?:\.\d+)?)")


def _cited(t) -> str:
    """A figure quoted inside free text (a source, a benefit description, a reason) is written "N USD": the dollar sign is
    reserved for money the engine computed and put in the payload (econ/reproductive_value.AVERT_COST_UNSOURCED, CITATION FORMAT)."""
    return _DOLLAR_IN_TEXT.sub(lambda m: f"{m.group(1)}{m.group(2)} USD", str(t or ""))


def _hyp_finding_li(h: dict) -> str:
    h = {k: (_cited(v) if k in ("benefit", "source", "why_not_counted") else v) for k, v in h.items()}
    h["assumptions"] = [{**x, "value": _cited(x["value"])} if isinstance(x.get("value"), str) else x for x in h.get("assumptions") or ()]
    h["inputs"] = [{**x, "value": _cited(x["value"])} if isinstance(x.get("value"), str) else x for x in h.get("inputs") or ()]
    if h.get("kind") == "curated":
        ins = "; ".join(f'{x["name"]} {x["value"]}' for x in h.get("assumptions") or ())
        _cost = next((x["value"] for x in h.get("assumptions") or () if x["name"].startswith("cost of acting")), None)
        return (f'<li><strong>{_esc(h["finding"])}</strong>: {_esc(_m(h["value"]))} of benefit if it occurred'
                + (f' ({float(h["qaly"]):+.3g} QALYs)' if isinstance(h.get("qaly"), (int, float)) else "")
                + (f', against a {_esc(_m(_cost))} cost of acting' if isinstance(_cost, (int, float)) else "")
                + (f', for {_esc(h["benefit"])}.' if h.get("benefit") else ".")
                + (f' Assumptions: {_esc(ins)}.' if ins else "")
                + (f' Source: {_esc(h["source"])}.' if h.get("source") else "")
                + f' <em>Not counted because: {_esc(h["why_not_counted"])}</em></li>')
    ins = "; ".join(f'{x["name"]} {x["value"]:g}' if isinstance(x["value"], (int, float)) else f'{x["name"]} {x["value"]}'
                    for x in h.get("inputs") or ())
    dflt = (f' Generic defaults used: {", ".join(h["defaults_used"])}.' if h.get("defaults_used") else "")
    return (f'<li><strong>{_esc(h["finding"])}</strong>: {_esc(_m(h["nmb"]))} net monetary benefit '
            f'(QALYs {float(h["dqaly"]):+.4g}, cost averted {_esc(_m(h["dcost_averted"]))}, cost of acting '
            f'{_esc(_m(h["intervention"]))}, at ${float(h["wtp"]):,.0f} per QALY). Assumptions: {_esc(ins)}.{_esc(dflt)}'
            + (f' Source of the inputs: {_esc(h["source"])}.' if h.get("source") else "")
            + f' <em>Not counted because: {_esc(h["why_not_counted"])}</em></li>')


def _odds(p) -> str:
    try:
        p = float(p)
    except (TypeError, ValueError):
        return "not stated"
    if p <= 0:
        return "0"
    return "every pregnancy" if p >= 1 else f"1 in {round(1 / p):,}"


def _mz(v, zero: str = "zero") -> str:
    """Money, or a word where it rounds to nothing: an unanchored "$0" is a false zero to the parity gate (tools/econ_gates.py),
    so a computed zero on these tables is written out."""
    try:
        return zero if round(float(v), 2) == 0 else _m(v)
    except (TypeError, ValueError):
        return "&mdash;"


def _range(lo, hi) -> str:
    return _mz(lo, "no therapy cost") if hi is None else f"{_mz(lo)} to {_m(hi)}"


AT_MOST_BASIS = ("the chance a child inherits the variant times the cost of the condition if it develops; it assumes every carrier develops "
                 "it, which overstates the cost, and no penetrance is registered for this allele; research tier, in no total")


def at_most_html(r: dict) -> str:
    """The most one pregnancy could cost on this source, for a dominant or undeclared allele whose expected cost is withheld (HV-30), under
    its provenance label. Empty for a row with no upper bound. Never an expected cost, never in a total."""
    lo = r.get("expected_cost_at_most")
    if lo is None:
        return ""
    from core import provenance_labels as _pl
    from report.components.provenance_label import marked_html as _marked
    hi = r.get("expected_cost_at_most_high")
    text = f"At most {_m(lo)} per pregnancy" + (f" (up to {_m(hi)} at the higher cost estimate)" if hi is not None else "")
    return _marked(_pl.CALCULATED_FROM_PUBLISHED, AT_MOST_BASIS, _esc(text), tag="span")


def reproductive_risk_li(r: dict) -> str:
    """One identified reproductive risk with its cost, read from the payload row (econ/reproductive_risk_costs.py)."""
    r = {k: (_cited(v) if k in ("test_basis", "cost_basis", "child_cost_missing", "child_cost_meaning", "value_meaning") else v)
         for k, v in r.items()}
    _b = re.sub(r"\s+", " ", str(r.get("cost_basis") or "")).strip()
    if len(_b) > 260:          # a source note can run to a paragraph; the payload keeps it whole
        r["cost_basis"] = _b[:260].rsplit(" ", 1)[0].rstrip(",;:") + " … (full note in the payload)"
    r["assumptions"] = [_cited(a) for a in r.get("assumptions") or ()]
    r["p_terms"] = [_cited(a) for a in r.get("p_terms") or ()]
    head = (f'<strong>{_esc(r.get("gene"))} {_esc(r.get("variant"))}</strong> ({_esc(r.get("disease"))}; '
            f'{_esc(r.get("inheritance") or r.get("inheritance_class"))}; {_esc(r.get("status"))}) '
            f'<span class="gl-badge">{_esc(r.get("label"))}</span>: ')
    chance = (f'{_esc(r.get("p_meaning") or "chance of an affected child per pregnancy")} {_esc(_odds(r.get("p_child")))} '
              f'({_esc("; ".join(r.get("p_terms") or ()))}). ')
    test = ("No partner test is priced: there is no risk for it to resolve. " if r.get("no_risk_to_resolve") else
            f'{_esc(r.get("test_what")).capitalize()}: {_esc(_m(r.get("test_cost")))} ({_esc(r.get("test_basis"))}). ')
    if r.get("child_cost") is None:
        _miss = str(r.get("child_cost_missing") or "")
        cost = f'{_esc(_miss[:1].upper() + _miss[1:])}. '
    else:
        # A SOURCE THAT PRINTS NO QALY LOSS is stated as missing, never as "0 QALYs" (E-174, 2026-11-28: the maple syrup urine disease cost)
        _q = (f'{float(r["child_qaly"]):.3g} ' if r.get("child_qaly") is not None else "") + _esc(r.get("child_qaly_meaning"))
        _ev = (f'or {_esc(_m(r.get("expected_value_per_pregnancy")))} counting {_esc(r.get("value_meaning"))}. '
               if r.get("expected_value_per_pregnancy") is not None else f'{_esc(r.get("value_meaning"))}. ')
        cost = (f'Cost of the child\'s condition: {_esc(_range(r.get("child_cost"), r.get("child_cost_high")))} '
                f'({_esc(r.get("child_cost_meaning"))}; {_q}); '
                + (f'expected per pregnancy {_esc(_range(r.get("expected_cost_per_pregnancy"), r.get("expected_cost_per_pregnancy_high")))}, '
                   f'{_ev}'
                   if r.get("expected_cost_per_pregnancy") is not None else
                   f'Expected cost per pregnancy not stated: {_esc(r.get("expected_withheld") or "no expected cost is available")}. '
                   + (at_most_html(r) + " " if r.get("expected_withheld") else ""))
                + f'Source: {_esc(r.get("cost_basis"))}. ')
    ass = (f'Assumptions: {_esc("; ".join(r.get("assumptions") or ()))}.' if r.get("assumptions") else "")
    return f'<li>{head}{chance}{cost}{test}{ass}</li>'


#: the scenario side's wording for each state (econ/projected_value.STATES)
_PV_HEAD = {"computed_zero": "on its curated assumptions, which the evidence contradicts",
            "assumption_based": "on its curated assumptions",
            "call_not_established": "if the genotype call is right",
            "population_average": "a population average applied to this genotype",
            "person_estimate": "a person-level estimate allocated from stratified trial results; never summed",
            "valued_by_decision": "valued once, by a decision model of this report",
            "counted_elsewhere": "counted under another row",
            "reproductive": "costed in the reproductive table",
            "no_model_yet": "no model yet",
            "held_not_supported": "a GenomeLens model held as not clinically supported; never summed"}


def _norm(t) -> str:
    return re.sub(r"[^a-z0-9*]+", " ", str(t or "").lower()).strip()


def _estimate_shown(pvs: dict, label) -> list:
    """The labeled estimates (`econ.totals.row_estimates`) shown for the finding of exactly this label, by its own projected entry (E-894); [] when none."""
    n = _norm(label)
    for e in (pvs or {}).get("entries") or ():
        if n and _norm(e.get("finding")) == n:
            return [v for v in e.get("shown_values") or () if isinstance(v, dict) and v.get("estimate")]
    return []


def match_entries(pvs: dict, *, name: str = "", genes=()) -> list:
    """The projected entries for one item of another surface: its name first, then its genes."""
    es = list((pvs or {}).get("entries") or ())
    n = _norm(name)
    hit = [e for e in es if n and (_norm(e.get("finding")) == n or (len(n) > 12 and (n in _norm(e.get("finding"))
                                                                                     or _norm(e.get("finding")) in n)))]
    if hit:
        return hit
    from econ.totals.projected_value import _base_genes
    # the item's genes, or the gene symbols its name carries ("OPRM1 finding", "HLA-DQA1", "CYP3A5 Non-expressor (PM)")
    g = _base_genes(list(genes or ()) + [t for t in re.findall(r"\b[A-Z][A-Z0-9]+(?:-[A-Z0-9]+)*\b", str(name or ""))
                                         if any(ch.isdigit() for ch in t) or t == "COMT"])
    hit = [e for e in es if g and g & _base_genes(str(e.get("gene") or "").replace(",", "/").split("/"))]
    if hit:
        return hit
    # a gene-less wellness trait ("B12 (at age 30)" and "Vitamin B12 Status — ..."), keyed as econ.modeled_total keys it
    from econ.totals.modeled_total import WELLNESS_NULLS
    k = next((w for w in WELLNESS_NULLS if w in n), None)
    return [e for e in es if k and k in _norm(e.get("finding"))]


NO_MATCH_CHIP = (f'<span{_ea.ILLUSTRATIVE} style="display:block;font-size:.85em;color:#5b4a0a">HYPOTHETICAL: no GenomeLens '
                 f'projection is matched to this item; its findings, if any, are in the base case and scenario table.</span>')


def _pl_published() -> str:
    from core import provenance_labels as pl
    return pl.PUBLISHED


def projected_chip(e: dict) -> str:
    """Both sides in one line, for an item on another surface: the base case, then GenomeLens's assumption scenario."""
    from econ.totals.projected_value import INPUT_QUALITY, input_quality
    st = str(e.get("state") or "")
    base = (f'zero ({e.get("sound_text", "").split("(")[-1].rstrip(")") or "published evidence"})' if e.get("sound_value") is not None
            else (INPUT_QUALITY.get(st) or ("Not estimable",))[0].lower())
    if _public() and st == "call_not_established":
        scn = "not estimable (conditional on a genotype call this input cannot establish)"
    elif st == "computed_zero":
        # PROJECT DECISION 2026-12-02 ("Show it, labeled"): the figure the evidence contradicts is printed beside the zero, said to be contradicted
        scn = (f'{_mz(e["projected_value"])} (contradicted by a measured null; never summed)'
               if e.get("projected_value") is not None and not _public() else "not projected (the evidence supports no incremental benefit)")
    elif st == "held_not_supported" and e.get("projected_value") is not None:
        scn = f'{_mz(e["projected_value"])} (a GenomeLens model held as not clinically supported; never summed)'
    elif e.get("projected_value") is not None:
        scn = f'{_mz(e["projected_value"])} ({input_quality(e)[1].lower()})'
    elif st == "valued_by_decision" and e.get("decision_value") is not None:
        scn = f'{_mz(e["decision_value"])} (its decision model\'s row)'
    else:
        scn = _PV_HEAD.get(st, "no model yet")
    # THE LINE READS THE SAME VALUES THE ROW CARRIES (project, 2026-12-02): it said "no model yet" beside a labeled estimate and "placeholder
    # estimate (assumption)" beside a sourced one. Where the row carries a labeled estimate the line says so and points to it; a figure that
    # is still a curated placeholder keeps its words, and nothing here moves a sum.
    if any(v.get("label") != _pl_published() for v in e.get("shown_values") or ()) and st != "computed_zero":
        _pv = e.get("projected_value")
        scn = ("a labeled estimate, shown below (not summed)" if _pv is None else
               f'{_mz(_pv)} (the curated figure; a labeled, sourced estimate is shown below)')
    return (f'<span{_ea.ILLUSTRATIVE} style="display:block;font-size:.85em;color:#5b4a0a">HYPOTHETICAL: base case '
            f'{_esc(base)} &middot; scenario (GenomeLens assumptions) {_esc(scn)}; not from published data for this genome.</span>'
            + _shown_values_html(e.get("shown_values"), tag="span"))       # a measured null's printed result (HV-28)


PVT_CSS = ("#hypothetical-value{break-before:page;page-break-before:always}table.pvt tr{break-inside:avoid}"
           "table.pvt{width:100%;border-collapse:collapse;font-size:11px;line-height:1.4;margin:4px 0 12px;table-layout:fixed}"
           "table.pvt th{background:#12325a;color:#fff;text-align:left;padding:5px 6px;font-size:9.5px;letter-spacing:.04em;"
           "text-transform:uppercase;vertical-align:bottom}table.pvt td{padding:5px 6px;border-bottom:1px solid #e3e8ee;vertical-align:top;"
           "overflow-wrap:anywhere}table.pvt td.num{text-align:right;font-weight:700;font-variant-numeric:tabular-nums}"
           "table.pvt td.scn{background:#fffaf0}table.pvt tr.tot td{background:#eef2f7;font-weight:700;border-top:2px solid #12325a}"
           ".pvt-q{display:block;font-size:9.5px;color:#5b6673;font-weight:600;margin-top:2px;white-space:normal;text-align:left}.pvt-id{font-weight:700;color:#12325a}"
           ".pvt-note{font-size:11px;color:#4a5562;margin:2px 0 6px}")

#: the input-quality grade printed under each figure (econ/projected_value.INPUT_QUALITY)
def _quality(state: str, side: int, e: dict | None = None) -> str:
    from econ.totals.projected_value import INPUT_QUALITY, input_quality
    return (input_quality(e) if e is not None and e.get("state") == state else INPUT_QUALITY.get(state) or ("", ""))[side]


def _quality_public(state: str) -> str:
    """The scenario column's grade in a PUBLIC report: a row whose genotype call is not established shows no figure, so it carries no
    "placeholder estimate" grade either."""
    if state == "call_not_established":
        return "Conditional on a genotype call this input cannot establish; no figure is shown"
    return _quality(state, 1)


def _public() -> bool:
    from report.public_export import is_public
    return is_public()


def _public_sources(text) -> str:
    from report.public_export import public_sources
    return public_sources(text)


def _ancestry_phrase(reproductive: dict | None) -> str:
    """The partner ancestry the reproductive table used, and where it came from (E-26: "ancestry used: European" never said it was a default)."""
    r = reproductive or {}
    a = r.get("ancestry") or "not stated"
    if r.get("ancestry") and str(r.get("ancestry_provenance") or "model_default") != "observed":
        return f"{a}, the model's default: the partner's ancestry is not declared, so the carrier frequencies are for this ancestry"
    return str(a)


def _public_parts(rows: list, rrows: list, ancestry: str) -> dict:
    """The PUBLIC appraisal: the same results and reproductive tables without the assumption-ID column, and no assumptions log (the
    numbered assumptions, with the values each scenario rests on, stay in the private report)."""
    strip = lambda r: re.sub(r'<td class="pvt-id">.*?</td>', "", r, flags=re.S).replace('colspan="5"', 'colspan="4"').replace('colspan="7"', 'colspan="6"')
    return {
        "findings_head": ('<colgroup><col style="width:26%"><col style="width:15%"><col style="width:16%"><col style="width:43%">'
                          '</colgroup><tr><th>Finding</th><th>Base case (published evidence)</th>'
                          '<th>Scenario (GenomeLens assumptions)</th><th>Why the base case is what it is</th></tr>'),
        "findings_rows": [strip(r) for r in rows],
        "repro_head": ('<colgroup><col style="width:21%"><col style="width:10%"><col style="width:16%"><col style="width:14%">'
                       '<col style="width:13%"><col style="width:26%"></colgroup><tr><th>Reproductive risk</th>'
                       '<th>Chance</th><th>Cost of the child\'s condition</th><th>Expected cost</th>'
                       '<th>Test that resolves it</th><th>Source of the cost</th></tr>'),
        "repro_rows": [strip(r) for r in rrows],
        "log_head": "", "log_rows": [], "ancestry": ancestry,
    }


def _composition(t: dict) -> str:
    """What the hypothetical column's sum is made of, in plain words (a sum is shown only as a sum of hypothetical rows, never as a total).
    The sum has three terms (econ.projected_value.projected_values): the evidence-supported value, the decision models' research rows, and
    each projected finding once; every other figure the column prints is marked 'not summed' on its own row."""
    n = int(t.get("n_projected_findings") or 0)
    ev = _mz(t.get("evidence_supported") or 0, "")
    research = _mz(t.get("research_rows") or 0, "")
    projected = _mz(t.get("projected_findings") or 0, "")
    parts = [f"{ev} evidence-supported" if ev else "no evidence-supported value",
             f"{research} from decision models that are not evidence-qualified" if research
             else "no value from decision models that are not evidence-qualified"]
    parts.append(f"{projected} from {n} projected finding(s)" if n and projected else
                 "no projected finding is summed (a placeholder on its own row is not added)" if not n else
                 f"no value from {n} projected finding(s)")
    return "; ".join(parts) + "; figures marked 'not summed', reproductive values and payer values are excluded"


def _carrier_zero_cell(e: dict) -> str | None:
    """The base-case cell of a recessive carrier's own-health row: "$0 (a carrier of one copy; no effect expected)" where its shown
    estimate says the evidence (every ClinGen curation autosomal recessive) expects no effect (coordinator, 2026-12-03); else None."""
    for sv in e.get("shown_values") or ():
        if sv.get("estimate") == "carrier_health" and sv.get("carrier_unaffected") and sv.get("cell"):
            return str(sv["cell"])
    return None


def appraisal_parts(hyp: list, reproductive: dict | None, projected: dict | None) -> dict:
    """The value chart as an assessment report lays it out (project, 2026-10-21): a results table with the base case from the
    published evidence beside GenomeLens's assumption scenario, each figure graded by its inputs; the reproductive risks; and a
    numbered assumptions log with each assumption's likely effect. Rows only; the caller wraps and paginates them."""
    from econ.totals.projected_value import assumption_effect
    log: dict[str, str] = {}

    def _ids(texts) -> str:
        out = []
        for t in texts or ():
            t = _cited(t).strip()
            if not t:
                continue
            if t not in log:
                log[t] = f"A{len(log) + 1}"
            out.append(log[t])
        return ", ".join(dict.fromkeys(out)) or "&mdash;"

    pvs = projected or {}
    # THE ASSESSMENT STATE DECIDES WHAT A ZERO MEANS (final audit M3): when the engine calls the assessment incomplete, a base-case
    # total of zero is "not established", never "Zero"
    incomplete = str(pvs.get("assessment_state") or "").startswith("INCOMPLETE")
    entries = list(pvs.get("entries") or ())
    named = {str(e.get("finding") or "").strip().lower() for e in entries}
    rows = []
    t = pvs.get("total") or {}
    if t.get("value") is not None:
        rows.append(f'<tr class="tot"><td>This genome, to the person sequenced (each finding once)</td>'
                    f'<td class="num">{_esc(_mz(t.get("evidence_supported") or 0, "Zero") if not incomplete else (_mz(t.get("evidence_supported")) if t.get("evidence_supported") else "Not established"))}'
                    f'<span class="pvt-q">{"Incomplete assessment: not zero" if incomplete else "Evidence-supported total"}</span></td>'
                    f'<td class="num scn">{_esc(_mz(t["value"], "None projected" if not t.get("research_rows") and not t.get("n_projected_findings") else "Zero"))}'
                    f'<span class="pvt-q">Sum of the rows not marked \'not summed\': model and scenario values, never this person\'s total</span></td>'
                    f'<td>{_esc(_composition(t))}</td>'
                    f'<td>&mdash;</td></tr>')
    for e in entries:
        st = str(e.get("state") or "")
        _czero = _carrier_zero_cell(e)
        base = (_czero if _czero else _mz(e["sound_value"], "Zero") if e.get("sound_value") is not None else
                {"valued_by_decision": "See its decision row", "counted_elsewhere": "Counted elsewhere",
                 "reproductive": "Separate arm", "conditional": "Conditional",
                 "held_not_supported": "Not clinically supported"}.get(st, "Not estimable"))
        if st == "computed_zero":
            # PROJECT DECISION 2026-12-02 ("Show it, labeled"), reversing the 2026-10-24 ruling that kept this figure off the page: the curated
            # figure the evidence contradicts is printed beside the zero, said to be contradicted, and never summed (`computed_zero` is not a term)
            # (the public edition keeps its rule: the scenario inputs and figures stay private there)
            scn = (f'{_mz(e["projected_value"])}' if e.get("projected_value") is not None and not _public() else "Not projected")
        elif _public() and st == "call_not_established":
            scn = "Not estimable"                  # PUBLIC: a figure conditional on a call this input cannot establish is not shown
        elif e.get("projected_value") is not None:
            scn = _mz(e["projected_value"])
        elif st == "valued_by_decision" and e.get("decision_value") is not None:
            scn = _mz(e["decision_value"])
        elif st == "conditional":
            scn = "Not estimable"
        else:
            scn = {"counted_elsewhere": "Not repeated", "reproductive": "See reproductive table"}.get(st, "No model yet")
        # A FINDING WITH A LABELED ESTIMATE NEVER READS "No model yet" (project, 2026-12-02): the estimate stands in this cell, under its label,
        # beside the verdict and added to nothing (it is not `projected_value`, so no sum moves)
        _est_in_cell = scn == "No model yet" and bool(e.get("shown_values"))
        # A FIGURE THAT IS NOT A TERM OF THE SUM SAYS SO (final correction, 2026-10-24: the cell said "Sum of this column" beside a population
        # average, a placeholder the private edition keeps and a decision row's figure, none of which is added to it)
        not_summed = (st not in ("assumption_based", "conditional") and scn[:1] in "$-\u2212(" and scn != "Not projected")
        # A FINDING WITH NO MODEL YET GIVES ITS OWN REASON (R6 M3, 2026-10-24): the table said the generic "no GenomeLens model of this finding yet"
        # where the report's earlier page gave the specific reason a figure is withheld; the same reason stands on both
        _own = str(e.get("why") or "")
        # the engine's own routing words and raw state constants are not a reader's reason (third review, 2026-10-24: "Routed in the modeled total
        # (ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR): ..." reached the table on genomes with a finding no model values)
        _own = re.sub(r"^Routed in the modeled total \([A-Z][A-Z0-9_]*\):\s*", "", _own)
        _own = re.sub(r"\s*\([A-Z][A-Z0-9]*(?:_[A-Z0-9]+)+\)", "", _own)
        why = (e.get("pointer") if st in ("valued_by_decision", "counted_elsewhere", "reproductive", "conditional")
               else (_own if _own and not re.match(r"\s*Reported without a dollar figure", _own) else e.get("pointer")) if st == "no_model_yet"
               else e.get("why"))
        from econ.qualification.per_finding_reconcile import MARK as _MARK
        why = str(why or "").replace(_MARK, "").strip()
        # THE BASE CASE'S REASON, NOT THE ROW'S: "Reported without a dollar figure." beside a scenario figure read as a contradiction (final
        # correction, 2026-10-23); the sentence is about the base case, so it says so
        why = re.sub(r"^Reported without a dollar figure\b", "No base-case figure", why)
        # THE READER'S WORDS BEFORE THE CUT (final correction, 2026-10-23: the cut below ran on the engine's wording and the page-writing boundary
        # then rewrote what was left, so a truncated NAT2 reason said "three markers ... the three-marker panel's three-marker" twice)
        from report.reader_text import reader_text as _reader_text
        why = _reader_text(why)
        if e.get("shown_values") or e.get("projected_terms"):
            from report.calculated_total import fresh_reason
            why = fresh_reason(why)          # beside a calculated value, "no figure exists" sentences are made exact or dropped
        ins = "; ".join(f"{k} {v:g}" if isinstance(v, (int, float)) else f"{k} {v}"
                        for k, v in ((e.get("projected_terms") or {}).get("inputs") or {}).items())
        _t = e.get("projected_terms") or {}
        if ins and _t.get("adherence") is not None and _t.get("midpoint_discount") is not None:
            # THE MULTIPLIERS THE FIGURE APPLIES (D-A-123): without them the printed inputs reproduce none of the scenario figures
            ins += (f"; applied: marginal-cost share {_t['marginal_cost_share']:g}, midpoint discount {_t['midpoint_discount']:g}, adherence "
                    f"{_t['adherence']:g}, ${_t['value_per_qaly']:,} per QALY")
        if _public():
            # PUBLIC: the reason in the report's words and the citable source only; the scenario's inputs stay private
            _src = _public_sources(e.get("source"))
            # A SOURCE THE ENGINE FLAGGED AS THE WRONG KIND OF EVIDENCE is not printed as support (final correction, 2026-10-23: the NAT2
            # association study sat under "Source:" beside a figure it cannot carry)
            _flagged = bool(re.match(r"\s*(?:MISATTRIBUTED\b|SOURCE-GENRE MISMATCH)", str(e.get("source") or ""), re.I))
            _src_label = (("Sources reviewed" if st == "computed_zero" else "Sources reviewed, none of which carries a figure")
                          if _flagged else "Source")
            basis = f'{_esc(_short(_cited(why), 170))}' + (f'<span class="pvt-q">{_src_label}: {_esc(_src)}</span>' if _src else "")
        else:
            basis = (f'{_esc(_short(_cited(why), 170))}' + (f'<span class="pvt-q">Inputs: {_esc(ins)}</span>' if ins else "")
                     + (f'<span class="pvt-q">Source: {_esc(_short(_cited(e.get("source")), 120))}</span>' if e.get("source") and ins else ""))
        # A MEASURED NULL SHOWS WHAT ITS ZERO FOLLOWS FROM (HV-28): the source's printed result under its label, in every edition (a citable
        # published figure); the scenario cell still prints no figure the evidence contradicts
        if not _est_in_cell:
            basis += _shown_values_html(e.get("shown_values"))
        rows.append(f'<tr><td><strong>{_esc(e.get("finding"))}</strong></td>'
                    f'<td class="num">{_esc(base)}<span class="pvt-q">{_esc(_quality(st, 0))}</span></td>'
                    f'<td class="num scn">{_shown_values_html(e.get("shown_values"), tag="span") if _est_in_cell else _esc(scn)}'
                    f'<span class="pvt-q">{_esc("Labeled estimate (not summed)" if _est_in_cell else "Contradicted by a measured null; never summed" if (st == "computed_zero" and e.get("projected_value") is not None and not _public()) else _quality_public(st) if _public() else _quality(st, 1, e))}{" (not summed)" if (not_summed and not (st == "computed_zero" and not _public())) else ""}</span></td>'
                    f'<td>{basis}</td><td class="pvt-id">{_ids(() if st == "computed_zero" else e.get("assumptions"))}</td></tr>')
    for h in hyp:
        if h.get("kind") == "curated" or str(h.get("finding") or "").strip().lower() in named:
            continue
        rows.append(f'<tr><td><strong>{_esc(h.get("finding"))}</strong></td><td class="num">Not estimable<span class="pvt-q">'
                    f'Not estimable</span></td><td class="num scn">{_esc(_m(h.get("nmb")))}<span class="pvt-q">Engine model, on '
                    f'generic defaults (not summed)</span></td><td>{_esc(_short(_cited(h.get("why_not_counted")), 170))}</td>'
                    f'<td class="pvt-id">{_ids(["generic defaults used: " + ", ".join(h.get("defaults_used") or ())] if h.get("defaults_used") else [])}</td></tr>')
    if len(rows) <= (1 if t.get("value") is not None else 0):
        rows.append('<tr><td colspan="5">No finding of this genome is left uncounted, so none needs a projected value.</td></tr>')
    rrows = []
    for r in (reproductive or {}).get("rows") or ():
        r2 = {k: (_cited(v) if isinstance(v, str) else v) for k, v in r.items()}
        child = ("Not available" if r2.get("child_cost") is None else _range(r2.get("child_cost"), r2.get("child_cost_high")))
        exp = (("Not stated" + at_most_html(r2)) if r2.get("expected_withheld") else "&mdash;" if r2.get("expected_cost_per_pregnancy") is None
               else _esc(_range(r2.get("expected_cost_per_pregnancy"), r2.get("expected_cost_per_pregnancy_high"))))
        src = (_public_sources(r.get("cost_basis")) or "GenomeLens registered estimate") if _public() else _short(r2.get("cost_basis") or "", 120)
        rrows.append(f'<tr><td><strong>{_esc(r2.get("gene"))} {_esc(r2.get("variant"))}</strong><span class="pvt-q">'
                     f'{_esc(r2.get("disease"))}; {_esc(r2.get("inheritance_class"))}; {_esc(r2.get("status"))}</span></td>'
                     f'<td class="num">{_esc(_odds(r2.get("p_child")))}<span class="pvt-q">{_esc("of an affected child, per pregnancy" if r2.get("inheritance_class") in ("recessive", "x-linked") else "that a child inherits it, per pregnancy")}</span></td>'
                     f'<td class="num scn">{_esc(child)}<span class="pvt-q">{_esc(r2.get("child_cost_meaning") or r2.get("child_cost_missing") or "")}</span></td>'
                     f'<td class="num scn">{exp}<span class="pvt-q">per pregnancy</span></td>'
                     + (f'<td class="num">&mdash;<span class="pvt-q">No test priced: no risk to resolve</span></td>' if r2.get("no_risk_to_resolve") else
                        f'<td class="num">{_esc(_mz(r2.get("test_cost")))}<span class="pvt-q">{_esc(r2.get("test_what"))}</span></td>')
                     + f'<td>{_esc(src) or "&mdash;"}</td><td class="pvt-id">{_ids(r2.get("assumptions"))}</td></tr>')
    if not rrows:
        rrows.append('<tr><td colspan="7">No reproductive risk was identified by the carrier screen of this input, so none is costed.</td></tr>')
    lrows = [f'<tr><td class="pvt-id">{i}</td><td>{_esc(txt[:1].upper() + txt[1:])}</td><td>{_esc(assumption_effect(txt))}</td></tr>'
             for txt, i in log.items()] or ['<tr><td colspan="3">No assumption is used on this genome.</td></tr>']
    if _public():
        return _public_parts(rows, rrows, _ancestry_phrase(reproductive))
    return {
        "findings_head": ('<colgroup><col style="width:24%"><col style="width:13%"><col style="width:14%"><col style="width:41%">'
                          '<col style="width:8%"></colgroup><tr><th>Finding</th><th>Base case (published evidence)</th>'
                          '<th>Scenario (GenomeLens assumptions)</th><th>Why the base case is what it is; scenario inputs</th>'
                          '<th>Assump&shy;tions</th></tr>'),
        "findings_rows": rows,
        "repro_head": ('<colgroup><col style="width:19%"><col style="width:9%"><col style="width:15%"><col style="width:13%">'
                       '<col style="width:11%"><col style="width:25%"><col style="width:8%"></colgroup><tr><th>Reproductive risk</th>'
                       '<th>Chance</th><th>Cost of the child\'s condition</th><th>Expected cost</th>'
                       '<th>Test that resolves it</th><th>Source of the cost</th><th>Assump&shy;tions</th></tr>'),
        "repro_rows": rrows,
        "log_head": ('<colgroup><col style="width:7%"><col style="width:60%"><col style="width:33%"></colgroup>'
                     '<tr><th>ID</th><th>Assumption</th><th>Likely effect on the value</th></tr>'),
        "log_rows": lrows,
        "ancestry": _ancestry_phrase(reproductive),
    }


APPRAISAL_HEADING = ("HYPOTHETICAL: base case and GenomeLens assumption scenario, by finding (hypothetical, based on assumptions)")
INCOMPLETE_NOTE = ("This genome's assessment is incomplete (a finding is actionable but unquantified, technically unresolved, or "
                   "lacks the evidence to value): that is not a conclusion that the genome has no further economic value.")
APPRAISAL_INTRO = ("Base case: the value the published evidence supports for this genome, or \u201cnot estimable\u201d with the reason. "
                   "Scenario: what GenomeLens computes on its own assumptions, graded by the quality of its inputs, with each "
                   "assumption numbered in the log below. Scenario figures are not from published data for this genome and are not "
                   "the evidence headline; the reproductive costs belong to a prospective child and are in no personal total. A row valued by its own "
                   "decision model repeats that model's value as a pointer; the model's basis (published, or hypothetical) is stated beside the "
                   "headline.")


def hypothetical_block(hyp: list, reproductive: dict | None = None, *, heading_class: str = "gl-h",
                       projected: dict | None = None) -> str:
    """THE VALUE CHART ON EVERY REPORT (project, 2026-10-21), in the appraisal layout: Table 1 results by finding (base case beside
    the assumption scenario), Table 2 the reproductive risks, Table 3 the assumptions log. ILLUSTRATIVE, badged HYPOTHETICAL, never
    added to the evidence headline; an empty genome prints its "none" rows."""
    a = appraisal_parts(hyp, reproductive, projected or {})
    return (f'<div id="hypothetical-value"{_ea.ILLUSTRATIVE}><style>{PVT_CSS}</style>'
            f'<div class="{heading_class}">{_esc(APPRAISAL_HEADING)}</div><p class="pvt-note">{_esc(APPRAISAL_INTRO)}{(" " + _esc(INCOMPLETE_NOTE)) if str((projected or {}).get("assessment_state") or "").startswith("INCOMPLETE") else ""}</p>'
            f'<p class="gl-sub"><strong>Table 1. Results by finding</strong></p>'
            f'<table class="pvt">{a["findings_head"]}{"".join(a["findings_rows"])}</table>'
            f'<p class="gl-sub"><strong>Table 2. Reproductive risks identified, with their cost</strong> (per pregnancy, for a '
            f'prospective child; ancestry used: {_esc(a["ancestry"])})</p>'
            f'<table class="pvt">{a["repro_head"]}{"".join(a["repro_rows"])}</table>'
            f'<p class="gl-sub"><strong>Table 3. Assumptions log</strong></p>'
            f'<table class="pvt">{a["log_head"]}{"".join(a["log_rows"])}</table></div>')


def render_hypothetical_value(payload, *, standalone: bool = False) -> str:
    """The value chart for a surface that does not carry pages 1-5 (the main report, the findings-first sheets, a sheet whose
    genome has no economic results). `standalone` adds this module's CSS."""
    if payload is None:
        return ""
    blk = hypothetical_block(hypothetical_items(payload), dict(getattr(payload, "reproductive_risk_costs", None) or {}),
                             projected=dict(getattr(payload, "projected_values", None) or {}))
    return ((f'<style>{CSS}</style>' if standalone else "")
            + f'<section class="econ-section" id="hypothetical-values"{_ea.SCOPE}><div class="gl-page">{blk}</div></section>')


def _page5(public: bool, inputs=None) -> str:
    # the provenance line passes the overclaim gate on the inputs it speaks for first (A3, 2026-11-22)
    from econ.qualification.finding_provenance import gated_claim
    pts = [
        "Every modeled value keeps its terms (the QALY change, the cost change, "
        "the threshold), so its arithmetic can be recomputed independently.",
        "Every figure on these pages is tied to one canonical result, and the "
        "same result is checked for agreement wherever it appears.",
        gated_claim(inputs, "Each input carries its source; each assumption is named on its row.", noun="inputs",
                    require_sources=True),
        "Alternative models and strategies are kept and shown separately; they "
        "are never added to the primary value.",
        "Values to relatives and values that hold only in a stated clinical "
        "context are kept apart from the individual's value.",
        "A finding that cannot be priced is classed (true zero, unquantified or "
        "technically unresolved) with its reason: unknown is not $0.",
    ]
    if public:
        pts.append("Public-genome context is stated: the age is assumed, and the "
                   "genomic calls come from research datasets, not a clinical "
                   "laboratory. In this proof of concept the arithmetic and the "
                   "agreement across report formats were checked on this exact "
                   "report, and the engine's corrections are regression-tested on "
                   "the production route that generates it; see the package's "
                   "validation summary.")
    return (f'<div class="gl-page"><p class="gl-kicker">Page 5</p>'
            f'<div class="gl-title">Why this result is auditable</div>'
            f'<ul class="gl-list" style="font-size:12.5px">'
            + "".join(f"<li>{_esc(p)}</li>" for p in pts if p)
            + f'</ul><p class="gl-sub">{_esc(SELECTION_STATEMENT)}</p>'
            f'<p class="gl-sub">The detailed model record follows: every result by '
            f'category, with its inputs, conditions and sources.</p></div>')


def render_economic_opportunity(payload, file_label: str = "", *, public: bool = False) -> str:
    """Pages 1-5, or "" when the genome has no economic results."""
    m = opportunity_items(payload)
    if not m or not m.get("items"):
        return ""
    return (f'<style>{CSS}</style><section class="econ-section" id="economic-opportunity"'
            f'{_ea.SCOPE}>'
            + _page1(m, file_label, public) + _page2(m) + _page3(m) + _page4(m)
            + _page5(public, shown_inputs(m)) + '</section>')
