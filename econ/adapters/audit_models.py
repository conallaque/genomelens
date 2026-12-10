# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Model audits for the main report's appendix: attribution, comparators, eligibility, grades, printed arithmetic, precision, PSA, checks, sources.

Layer: L2 economics. Phase 9 batch B4 (the twelfth audit, the printed arithmetic of a published evaluation, is A45's, ledger E-378). Twelve audits that describe GenomeLens's models and sources, not the person; each is one adapter
over one `econ/audit/` module, so a failing module becomes one "not computed" entry and the others still run. Every count
printed is computed here from the module's own tables, never copied from a docstring. Only one entry shows a dollar figure (the
willingness to pay, in the price year, with the model-audit badge): a table cell never holds a dollar (`AuditTable` refuses
one), so a dollar a source prints is replaced by the words "a dollar figure in the source".

This file also holds the helpers the two other audit families (`audit_coverage.py`, `audit_pgx.py`) share: `entry`, `table`,
`count`, `share`, `plain`, `words` and `us` (the audit modules' prose is British in places; the report is American English).
"""
from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    AUDIT_COUNT,
    AUDIT_SCOPES,
    AUDIT_SHARE,
    AUDIT_USD_MODEL,
    Adapter,
    Applicability,
    AuditEntry,
    AuditFigure,
    AuditTable,
    Budget,
    price_year,
)

MODEL_SCOPE, RUN_SCOPE = AUDIT_SCOPES

#: Whether an audit entry prints a model-level dollar (with the "MODEL AUDIT:" badge, in the price year, in no total). ON (project, 2026-12-02,
#: "nothing hidden, every figure shown, labeled"): the entries that have a dollar (A2, A13, A21) print it beside their counts. Phase 9 had it
#: OFF while two tests forbade a dollar in the appendix; they now require the label instead, and the private sheet prints the appendix too, so
#: every public dollar is one the private record prints. The dollar code is tested with the flag on and with it off.
SHOW_MODEL_DOLLARS = True
NO_DOLLAR = " No dollar figure is shown in this appendix."

#: British spellings the audit modules use, as whole words only (a stem match would damage "organism" or "characteristic")
_ISE_STEMS = ("monetis", "utilis", "organis", "randomis", "standardis", "generalis", "minimis", "maximis", "characteris",
              "optimis", "prioritis", "summaris", "recognis", "normalis", "categoris")
_ISE_ENDINGS = ("e", "es", "ed", "ing", "ation", "ations")
_US_WORDS = {f"{st}{en}": f"{st[:-2]}iz{en}" for st in _ISE_STEMS for en in _ISE_ENDINGS}
_US_WORDS.update({"modelled": "modeled", "modelling": "modeling", "analysable": "analyzable", "labelled": "labeled",
                  "favour": "favor", "favours": "favors", "favoured": "favored", "favourable": "favorable",
                  "behaviour": "behavior", "behaviours": "behaviors", "centre": "center", "centres": "centers",
                  "programme": "program", "programmes": "programs", "colour": "color", "colours": "colors",
                  "judgement": "judgment", "judgements": "judgments"})
_US_RE = re.compile(r"\b(" + "|".join(sorted(_US_WORDS, key=len, reverse=True)) + r")\b", re.I)
_DOLLAR = re.compile(r"(?:US)?\$\s?\d[\d,]*(?:\.\d+)?(?:\s?(?:million|billion|k|M|B))?")


def _swap(m: re.Match[str]) -> str:
    word = m.group(0)
    american = _US_WORDS[word.lower()]
    return american.upper() if word.isupper() else american.capitalize() if word[0].isupper() else american


def us(text: Any) -> str:
    """`text` in American English (the audit modules' own prose is partly British), by whole word."""
    return _US_RE.sub(_swap, str(text if text is not None else ""))


def plain(text: Any, limit: int = 220) -> str:
    """A table cell: American English, one line, no dollar figure (a source's dollar is replaced by words), capped."""
    s = _DOLLAR.sub("a dollar figure in the source", us(text)).replace("$", "")
    s = " ".join(s.split())
    return s if len(s) <= limit else s[: limit - 3].rstrip() + "..."


def words(key: Any) -> str:
    """An identifier as a label: `benefit:pgx:abacavir` -> `abacavir`, `CROSSES_NULL` -> `crosses null`."""
    return us(str(getattr(key, "name", key)).split(":")[-1].replace("_", " ").lower())


def locator_words(locator: str) -> str:
    """A code locator as a label: its last two parts, `econ.pathway.EconEligibility.resolve` -> `econeligibility resolve`."""
    return words(" ".join(str(locator).split(".")[-2:]))


def pl(n: int, noun: str) -> str:
    """`1 finding`, `2 findings`."""
    return f"{int(n)} {noun}" + ("" if int(n) == 1 else "s")


def count(label: str, n: float) -> AuditFigure:
    return AuditFigure(AUDIT_COUNT, label, int(n))


def share(label: str, x: float) -> AuditFigure:
    return AuditFigure(AUDIT_SHARE, label, float(x))


def table(columns: Sequence[str], rows: Iterable[Sequence[Any]], caption: str = "") -> AuditTable:
    return AuditTable(columns=tuple(columns), rows=tuple(tuple(plain(c) for c in r) for r in rows),
                      caption=plain(caption, 160))


def entry(adapter: str, module: str, title: str, summary: str, figures: Sequence[AuditFigure] = (),
          tbl: AuditTable | None = None, scope: str = MODEL_SCOPE) -> AuditEntry:
    """A computed entry for one audit module: the summary is one or two plain sentences, the figures are counts, the table is
    collapsible."""
    return AuditEntry(adapter=adapter, source_module=module, title=title, summary=us(summary), figures=tuple(figures),
                      table=tbl, scope=scope, modules=(module,), modules_used=(module,))


def models(_facts: RunFacts) -> Applicability:
    """These audits describe the models and apply to every run."""
    return Applicability(True)


def adapter(key: str, module: str, title: str, compute: Any, *, applies: Any = models, heavy: bool = False) -> Adapter:
    """One audit adapter over one module."""
    return Adapter(key=key, tier="audit", title=title, modules=(module,), applies=applies, compute=compute, heavy=heavy)


#: plain-English figure labels for the keys of the audit modules' tallies; a key not listed reads "<label>: <key as words>"
#: and a key mapped to None is left out (another figure already says it)
PHRASES: dict[str, str | None] = {
    "ESTABLISHED": "pathways with attribution established", "PARTIAL": "pathways with attribution partly established",
    "REFUTED": "pathways with attribution refuted", "UNESTABLISHED": "pathways with attribution not established",
    "DIFFERENT_COMPARATOR": "arms with a different comparator", "DIFFERENT_POPULATION": "arms with a different population",
    "NOT_COMPARABLE": "arms not comparable", "NULL_RESULT": None,
    "CROSSES_NULL": "estimates whose interval crosses no effect", "TIGHT": "estimates with a tight interval",
    "WIDE_BUT_DIRECTIONAL": "estimates with a wide but directional interval",
    "SPARSE_EVENT_EVIDENCE": "estimates resting on few events", "UNCHARACTERIZED": "estimates with no interval",
    "GUIDELINE_NO_EFFECT_ESTIMATE": "parameters from a guideline with no effect estimate",
    "NOT_ESTABLISHED": "parameters whose effect is not established", "SCENARIO_ONLY": "parameters usable as a scenario only",
    "VALID_EFFECT": "parameters with a valid effect", "EVIDENCE_GAP": "pathways with an evidence gap",
    "VALIDATED_REFUSAL": "pathways with a validated refusal", "VALIDATED_SCENARIO": "pathways with a validated scenario",
    "NEEDS_CALLER": "rows needing a caller", "NOT_PRICEABLE": "rows not priceable",
    "PRICEABLE_ALL_SOURCED": "rows priceable with every input sourced",
    "PRICEABLE_ONE_NAMED_ASSUMPTION": "rows priceable with one named assumption",
    "ZERO_BY_EVIDENCE": "rows valued at zero by evidence",
}


def by(counter: Mapping[str, int], label: str) -> tuple[AuditFigure, ...]:
    """One count figure per key of `counter`, each labeled as a plain phrase (`PHRASES`) or `<label>: <key>`."""
    out = []
    for k, n in sorted(counter.items()):
        phrase = PHRASES.get(str(k), f"{label}: {words(k)}")
        if phrase is not None:
            out.append(count(phrase, n))
    return tuple(out)


def few(n: int, singular: str, plural: str) -> str:
    """A count that leads a verb: `none is`, `1 is`, `3 are` (pass the two verb phrases)."""
    return f"none {singular}" if n == 0 else f"{n} {singular}" if n == 1 else f"{n} {plural}"


def yn(flag: Any) -> str:
    return "yes" if flag else "no"


# ── A1 attribution_decision ──────────────────────────────────────────────────────────────────────────────────────────────

def _attribution_decision(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import attribution_decision as ad
    a = ad.audit()
    rows = [(words(d.economic_pathway_id), words(d.state), yn(d.management_change), yn(d.health_effect_change),
             yn(d.economic_effect_change), d.reason) for d in ad.DECISIONS.values()]
    states = ", ".join(f"{n} {words(k)}" for k, n in sorted(a["by_state"].items()))
    summary = (f"{a['pathways_analysed']} pathways are scored on whether the genome, not the comparison, changes the "
               f"outcome: {states}. {few(a['permitting_a_headline'], 'permits', 'permit')} a headline.")
    figs = (count("pathways analyzed", a["pathways_analysed"]), count("pathways that permit a headline", a["permitting_a_headline"]),
            count("refuted while the comparison is valid", len(a["refuted_while_comparator_valid"])),
            *by(a["by_state"], "pathways by attribution state"))
    return [entry("audit.attribution_decision", ad.__name__, "Attribution decided apart from the comparison", summary, figs,
                  table(("Pathway", "Attribution", "Management changes", "Health changes", "Cost changes", "Why"), rows,
                        "One row per pathway."))]


# ── A3 attribution_v2 ────────────────────────────────────────────────────────────────────────────────────────────────────

def _attribution_v2(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import attribution_v2 as av
    registered = [v for v in vars(av).values() if isinstance(v, av.AttributionV2)]
    computable = [v for v in registered if v.computable[0]]
    gate = av.AttributionV2(pathway_id="none", discovery=av.DiscoveryModel(), effect=av.InterventionEffect())
    why = gate.computable[1]
    summary = ("Attribution from lead time (two simulated trajectories, genomic and usual care) is built but "
               + ("prices nothing: no pathway registered with sourced inputs." if not computable
                  else f"prices {pl(len(computable), 'registered pathway')}.")
               + f" Its own gate refuses an empty registration ({why}).")
    figs = (count("pathways registered with inputs", len(registered)), count("pathways it can price", len(computable)))
    return [entry("audit.attribution_v2", av.__name__, "Attribution from lead time", summary, figs)]


# ── A6 comparator_admissibility ──────────────────────────────────────────────────────────────────────────────────────────

def _comparator(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import comparator_admissibility as ca
    a = ca.audit()
    rows = [(c.arm_id, words(c.pathway), words(ca.classify(k)), ", ".join(c.mismatches) or "none", yn(c.is_null),
             yn(c.sign_flips_by_perspective), yn(c.rebasing_validated)) for k, c in ca.CHECKS.items()]
    summary = (f"{a['arms_checked']} published comparison arms are checked for whether they can certify a number here; "
               f"{few(len(a['may_promote_strongest']), 'may', 'may')} be promoted to a validated number, and "
               f"{len(a['null_results'])} {'is a null result' if len(a['null_results']) == 1 else 'are null results'}.")
    figs = (count("arms checked", a["arms_checked"]), count("arms that may be promoted", len(a["may_promote_strongest"])),
            count("arms with a null result", len(a["null_results"])),
            count("arms whose sign flips by perspective", len(a["sign_flipping"])), *by(a["by_status"], "arms by status"))
    return [entry("audit.comparator_admissibility", ca.__name__, "May a published comparison certify this number", summary,
                  figs, table(("Arm", "Pathway", "Status", "Differs in", "Null result", "Sign flips", "Rebasing validated"),
                              rows, "One row per arm."))]


# ── A8 eligibility_surfaces ──────────────────────────────────────────────────────────────────────────────────────────────

def _eligibility(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import eligibility_surfaces as es
    problems = es.audit()
    rows = es.table()
    deciding = [r for r in rows if r["decides_economics"]]
    retired = [r for r in rows if r["disposition"] == "retire"]
    summary = (f"One code surface decides whether dollars are bookable ({len(deciding)} of {len(rows)} listed); "
               f"{len(retired)} retired surfaces keep only a clinical meaning. The audit finds {len(problems)} violations.")
    figs = (count("surfaces listed", len(rows)), count("surfaces that decide bookable dollars", len(deciding)),
            count("retired surfaces", len(retired)), count("violations", len(problems)))
    body = [(locator_words(r["locator"]), yn(r["decides_economics"]), words(r["disposition"]), r["reinterpreted_as"] or "none")
            for r in rows]
    return [entry("audit.eligibility_surfaces", es.__name__, "Which code may decide that dollars are bookable", summary, figs,
                  table(("Surface", "Decides economics", "Disposition", "Now means"), body, "One row per surface."))]


# ── A9 evidence_grade ────────────────────────────────────────────────────────────────────────────────────────────────────

def _evidence_grade(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import evidence_grade as eg
    from econ.methods.exposure_semantics import PRX_SEMANTICS
    graded = {k: eg.grade_pgx_pathway(k) for k in PRX_SEMANTICS}
    rows = [(words(k), words(g.overall.value), words(g.binding_constraint.dimension) if g.binding_constraint else "none",
             str(len(g.genre_mismatches))) for k, g in graded.items()]
    tally = Counter(words(g.overall.value) for g in graded.values())
    summary = (f"{len(graded)} pharmacogenomic models are graded on their weakest component, not their average: "
               + ", ".join(f"{n} {k}" for k, n in sorted(tally.items())) + ".")
    figs = (count("models graded", len(graded)), *by(tally, "models graded"),
            count("components citing the wrong kind of study", sum(len(g.genre_mismatches) for g in graded.values())))
    return [entry("audit.evidence_grade", eg.__name__, "Grade a model on its weakest component", summary, figs,
                  table(("Model", "Grade", "Weakest component", "Components citing the wrong kind of source"), rows,
                        "One row per model."))]


# ── A19 precision_gate ───────────────────────────────────────────────────────────────────────────────────────────────────

def _precision(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import precision_gate as pg
    a = pg.audit()
    rows = [(p.parameter, "none" if p.point is None else f"{p.point:g}",
             "none" if not p.ci else f"{p.ci[0]:g} to {p.ci[1]:g}", words(pg.assess(k)))
            for k, p in pg.ASSESSMENTS.items()]
    summary = (f"{a['parameters_assessed']} published effect estimates are classed by precision: "
               f"{pl(len(a['crossing_null']), 'estimate')} cross{'es' if len(a['crossing_null']) == 1 else ''} no effect, "
               f"{len(a['sparse'])} rest{'s' if len(a['sparse']) == 1 else ''} on few events, and "
               f"{len(a['supporting_a_robust_claim'])} support{'s' if len(a['supporting_a_robust_claim']) == 1 else ''} a robust claim. A published number is not a precise one.")
    figs = (count("estimates assessed", a["parameters_assessed"]), *by(a["by_precision"], "estimates by precision"),
            count("estimates resting on sparse events", len(a["sparse"])))
    return [entry("audit.precision_gate", pg.__name__, "Published is not precise", summary, figs,
                  table(("Estimate", "Point", "Interval", "Precision"), rows, "One row per estimate."))]


# ── A20 psa_eligibility ──────────────────────────────────────────────────────────────────────────────────────────────────

def _psa(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import psa_eligibility as pe
    a = pe.audit()
    rows = [(words(k), yn(v.has_published_component_uncertainty), yn(v.has_effect_interval),
             yn(v.effect_crosses_no_effect), v.verdict) for k, v in pe.ELIGIBILITY.items()]
    adds = "information" if a["psa_would_add_information"] else "no information"
    summary = (f"A probabilistic sensitivity analysis may only propagate uncertainty a source published: of "
               f"{a['pathways_examined']} pathways, {len(a['analysable'])} can be analyzed and "
               f"{len(a['monetised_but_not_analysable'])} carry a value but publish no dispersion, so it would add {adds} "
               "today.")
    figs = (count("pathways examined", a["pathways_examined"]), count("pathways that can be analyzed", len(a["analysable"])),
            count("pathways analyzable but already null", len(a["analysable_but_already_null"])),
            count("pathways with a value that cannot be analyzed", len(a["monetised_but_not_analysable"])))
    return [entry("audit.psa_eligibility", pe.__name__, "Propagate published uncertainty only", summary, figs,
                  table(("Pathway", "Published component uncertainty", "Effect interval", "Crosses no effect", "Verdict"),
                        rows, "One row per pathway. This table answers one question, whether the published uncertainty can be sampled; "
                              "the state of the decision itself is the ledger's, which values it once."))]


# ── A21 report_checks ────────────────────────────────────────────────────────────────────────────────────────────────────

def _live_framework(framework: Sequence[tuple[str, str]]) -> tuple[list[tuple[str, str]], list[str]]:
    """The module's framework lines, with the horizon and the discount rate read from the live parameters. The module was
    written for the test-only `econ_report.py`, so a line that no longer matches this analysis is replaced and said so. The
    willingness-to-pay line becomes a pointer, because a table cell holds no dollar."""
    from econ.parameters import params
    horizon, rate = float(params.value("horizon_years_personal")), float(params.value("discount_rate"))
    live = {"Time horizon": f"{horizon:g} years", "Discounting": f"{rate * 100:g}%, applied to costs and QALYs"}
    out, changed = [], []
    for k, v in framework:
        if k in live and live[k] != v:
            changed.append(f"{k.lower()}: the module says {v}, this analysis uses {live[k]}")
            v = live[k]
        if k == "Willingness to pay":
            v = "stated in the figure above, per QALY, in the price year" if SHOW_MODEL_DOLLARS else "not shown in this appendix"
        out.append((k, v))
    return out, changed


def _report_checks(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import report_checks as rc
    from econ.parameters import params
    checks = rc.validation_checks()
    framework, changed = _live_framework(rc.model_framework())
    passed = sum(1 for _, s in checks if s == rc.PASS)
    rows = [(f"Check: {n}", s) for n, s in checks] + [(f"Framework: {k}", v) for k, v in framework]
    summary = (f"{passed} of {len(checks)} consistency checks of the reference economic report pass, and the model framework "
               "(perspective, comparison, horizon, discounting) is declared in the table."
               + (f" Corrected here: {'; '.join(changed)}." if changed else "") + ("" if SHOW_MODEL_DOLLARS else NO_DOLLAR))
    figs = (count("consistency checks", len(checks)), count("checks passing", passed),
            count("checks not passing", len(checks) - passed))
    if SHOW_MODEL_DOLLARS:
        figs += (AuditFigure(AUDIT_USD_MODEL, "willingness to pay per QALY", round(float(params.value("wtp_per_qaly")), 2),
                             price_year()),)
    return [entry("audit.report_checks", rc.__name__, "Consistency checks of the reference economic report", summary, figs,
                  table(("Item", "Result"), rows, "Each check and each framework declaration."))]


# ── A23 research_grade ───────────────────────────────────────────────────────────────────────────────────────────────────

def _research_grade(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import research_grade as rg
    s = rg.summary()
    c = s["counts"]
    rows = [(words(g), str(len(names)), ", ".join(sorted(names)) or "none") for g, names in s["models"].items()]
    total = sum(c.values())
    summary = (f"None of the {total} pediatric models is validated: {c.get(rg.RESEARCH_GRADE, 0)} reach research grade, "
               f"{c.get(rg.UNVALIDATED, 0)} are research grade without a validation, and {c.get(rg.DEVELOPMENTAL, 0)} are "
               "developmental.")
    figs = (count("models graded", total), count("models at research grade", c.get(rg.RESEARCH_GRADE, 0)),
            count("models at research grade, not validated", c.get(rg.UNVALIDATED, 0)),
            count("developmental models", c.get(rg.DEVELOPMENTAL, 0)),
            count("parameters still in an older price year", s["unrestated_2025_2026_params"]))
    return [entry("audit.research_grade", rg.__name__, "Research grade of the pediatric models", summary, figs,
                  table(("Grade", "Models", "Which"), rows, "One row per grade."))]


# ── A24 rrr_audit ────────────────────────────────────────────────────────────────────────────────────────────────────────

def _rrr(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import rrr_audit as ra
    a = ra.audit()
    rows = [(words(r.pathway_id), r.gene, r.drug, r.source_genre.split(":")[0], words(r.status), yn(r.significant))
            for r in ra.AUDIT]
    summary = (f"Each of {a['parameters']} registered relative-risk reductions, across {a['unique_pathways']} pathways, is "
               f"traced to the study that produced it: {a['usable_in_a_base_case']} can be used in a base case, and "
               f"{a['registered_matching_published']} of the registered values match their published source.")
    figs = (count("parameters traced", a["parameters"]), count("pathways covered", a["unique_pathways"]),
            count("parameters usable in a base case", a["usable_in_a_base_case"]),
            count("parameters whose registered value matches the published source", a["registered_matching_published"]),
            *by(a["by_status"], "parameters by status"))
    return [entry("audit.rrr_audit", ra.__name__, "Every registered relative-risk reduction traced to a source", summary, figs,
                  table(("Pathway", "Gene", "Drug", "Registered source is", "Status", "Significant"), rows,
                        "One row per parameter."))]


# ── A27 validation_profile ───────────────────────────────────────────────────────────────────────────────────────────────

def _validation_profile(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import validation_profile as vp
    a = vp.audit()
    rows = [(words(p.economic_pathway_id), f"{p.gates_passed} of 6", words(p.terminal_status),
             ", ".join(words(g) for g in p.binding_gates) or "none", yn(p.headline_eligible)) for p in vp.all_profiles()]
    summary = (f"{a['pathways']} pathways are scored on six independent gates (attribution, comparison, effect, precision, "
               f"transportability, completeness); {few(a['headline_eligible'], 'is', 'are')} eligible for a headline.")
    figs = (count("pathways scored", a["pathways"]), count("pathways eligible for a headline", a["headline_eligible"]),
            *by(a["terminal"], "pathways by terminal status"))
    return [entry("audit.validation_profile", vp.__name__, "Six independent verdicts per pathway", summary, figs,
                  table(("Pathway", "Gates passed", "Terminal status", "Binding gates", "Headline eligible"), rows,
                        "One row per pathway. This table counts evidence gates only; the state of the decision itself is the ledger's, "
                        "which values it once."))]


# ── A45 fh_screening_printed (ledger E-378) ──────────────────────────────────────────────────────────────────────────────

#: the three totals the printed evaluation subtracts, as labeled in a cell
_FH_TOTALS = {"cost": "cost", "qalys": "QALYs", "life_years": "life years"}
#: the scenarios of the printed evaluation, in words that carry no dollar (an appendix cell holds none): the two lower test prices, the PCSK9 scenario and the societal perspective
_FH_SCENARIOS = {"price_150": "the first alternative test price", "price_100": "the second alternative test price", "pcsk9": "the PCSK9 scenario", "societal": "the societal perspective"}


def _fh_printed(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    """The printed arithmetic of one published evaluation, as the module checks it: a pass or a fail per check, never a dollar (a cell holds none) and never a claim that the source's model was reproduced."""
    from econ.audit import fh_screening_printed as fp
    rows = [(f"Age {age} cohort: the printed incremental {_FH_TOTALS[k]} equals the total with the test minus the total without it", yn(ok))
            for age, d in sorted(fp.totals_subtract_to_the_printed_increments().items()) for k, ok in d.items()]
    rows += [(f"Age {age} cohort: the printed cost-effectiveness ratio lies inside the range its rounded cost and QALYs allow", yn(r["inside"]))
             for age, r in sorted(fp.base_icer_checks().items())]
    rows += [(f"Age {fp.SCENARIOS[k]['age']} cohort, {_FH_SCENARIOS[k.rsplit('_age', 1)[0]]}: the printed ratio lies inside the range its rounded figures allow", yn(r["inside"]))
             for k, r in fp.scenario_icer_checks().items()]
    rows += [(f"Age {age} cohort: the printed incremental cost is the test price times the cohort, to the rounding", yn(r["zero_is_inside"]))
             for age, r in sorted(fp.downstream_net_cost().items())]
    passed = sum(1 for _, v in rows if v == "yes")
    defects = fp.printed_defects()
    summary = (f"{passed} of {len(rows)} checks of the arithmetic printed in a US evaluation of population genomic screening for familial hypercholesterolemia pass: the totals subtract to the printed increments, "
               "each printed cost-effectiveness ratio lies inside the range the rounding of its printed cost and QALYs allows, and the printed cost is the test price times the cohort to the rounding. "
               f"{pl(len(defects), 'misprint')} in the source's Table 2 {'is' if len(defects) == 1 else 'are'} recorded as found. A pass is the consistency of a source's own figures, not a reproduction of its model and not a validation.")
    figs = (count("checks of the printed arithmetic", len(rows)), count("checks passing", passed), count("checks not passing", len(rows) - passed),
            count("misprints recorded in the source's Table 2", len(defects)))
    return [entry("audit.fh_screening_printed", fp.__name__, "Printed arithmetic of a published screening evaluation", summary, figs,
                  table(("Check", "Passes"), rows, "One row per check."))]


ADAPTERS = (
    adapter("audit.attribution_decision", "econ.audit.attribution_decision", "Attribution decided apart from the comparison",
            _attribution_decision),
    adapter("audit.attribution_v2", "econ.audit.attribution_v2", "Attribution from lead time", _attribution_v2),
    adapter("audit.comparator_admissibility", "econ.audit.comparator_admissibility", "Comparator admissibility", _comparator),
    adapter("audit.eligibility_surfaces", "econ.audit.eligibility_surfaces", "Eligibility surfaces", _eligibility),
    adapter("audit.evidence_grade", "econ.audit.evidence_grade", "Evidence grade", _evidence_grade),
    adapter("audit.fh_screening_printed", "econ.audit.fh_screening_printed", "Printed arithmetic of a published screening evaluation", _fh_printed),
    adapter("audit.precision_gate", "econ.audit.precision_gate", "Precision gate", _precision),
    adapter("audit.psa_eligibility", "econ.audit.psa_eligibility", "PSA eligibility", _psa),
    adapter("audit.report_checks", "econ.audit.report_checks", "Report checks", _report_checks),
    adapter("audit.research_grade", "econ.audit.research_grade", "Research grade", _research_grade),
    adapter("audit.rrr_audit", "econ.audit.rrr_audit", "Relative-risk reduction sources", _rrr),
    adapter("audit.validation_profile", "econ.audit.validation_profile", "Validation profile", _validation_profile),
)

#: every econ module this family calls (`tests/structure/test_econ_reach_coverage.py` reads it)
MODULES = tuple(m for a in ADAPTERS for m in a.modules)
